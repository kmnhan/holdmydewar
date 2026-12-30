//! Couple the finite element problem to the existing thermal network.
//! The condensed matrix is in W/K. Constant properties need one reduction.
//! Otherwise freeze secant conductances, then test the original equations.
use super::coupled::{Kernel, Timers, View};
use super::interface::{Interface, Layout};
use super::{Contact, Mesh, State, Study, Surface, Target};
use crate::mesh::{basis, Edge, Operator, Solid, PAIRS};
use crate::{Material, Solution};
use anyhow::{ensure, Context, Result};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::atomic::Ordering::Relaxed;

const NAME: &str = "contact assembly";

struct Body<'a> {
    index: usize,
    material: &'a Material,
    dof: Vec<usize>,
    // Unit-conductivity Laplacian. Sum shared edges once per solid.
    edges: Vec<Edge>,
}

fn merge(edges: &mut Vec<Edge>) {
    for e in edges.iter_mut() {
        if e.a > e.b {
            std::mem::swap(&mut e.a, &mut e.b);
        }
    }
    edges.sort_unstable_by_key(|e| (e.a, e.b));
    edges.dedup_by(|next, prev| {
        if (next.a, next.b) == (prev.a, prev.b) {
            prev.g += next.g;
            true
        } else {
            false
        }
    });
    edges.retain(|e| e.g != 0.);
}

fn conduction(m: &Mesh, dof: &[usize]) -> Result<Vec<Edge>> {
    let mut edges = Vec::with_capacity(3 * m.tetrahedra.len());
    for (number, tet) in m.tetrahedra.iter().enumerate() {
        let (v, grad) = basis(tet.map(|i| m.vertices_m[i]), number)?;
        for (i, j) in PAIRS {
            let (a, b) = (dof[tet[i]], dof[tet[j]]);
            let g = -v * grad[i].dot(&grad[j]);
            if a != b && g != 0. {
                edges.push(Edge { a, b, g });
            }
        }
    }
    merge(&mut edges);
    Ok(edges)
}

struct System<'a> {
    bodies: Vec<Body<'a>>,
    patch_mesh: Vec<usize>,
    joints: Vec<Interface>,
    radiation: Kernel,
    timers: Option<&'a Timers>,
    optical_ports: BTreeSet<String>,
    fixed_boundaries: bool,
    names: Vec<String>,
    op: Operator,
    tolerance: f64,
    max_iterations: usize,
    nonlinear: bool,
    limits: Vec<(f64, f64)>,
}

impl<'a> System<'a> {
    fn new(
        study: &Study,
        inputs: &'a [Mesh],
        group: &Group,
        optics: Option<View<'a>>,
    ) -> Result<Self> {
        let timers = optics.and_then(View::timers);
        let _time = timers.map(|p| p.assembly.start());
        let meshes: Vec<_> = group.meshes.iter().map(|&i| &inputs[i]).collect();
        let mut surfaces = HashSet::new();
        let mut ports = BTreeSet::new();
        let mut take = |s: &Surface| {
            ensure!(
                surfaces.insert((s.mesh.clone(), s.patch.clone())),
                "repeated contact surface {}.{}",
                s.mesh,
                s.patch
            );
            Ok(())
        };
        for c in &group.contacts {
            take(&c.from)?;
            match &c.to {
                Target::Surface(s) => take(s)?,
                Target::Node { node } => {
                    ports.insert(node.clone());
                }
            }
        }
        let mut cells = Vec::new();
        let mut free = 0;
        let mut dof = Vec::new();
        let mut tolerance = 1_f64;
        let mut max_iterations = usize::MAX;
        for &m in &meshes {
            ensure!(
                m.tolerance > 0. && m.tolerance < 1. && m.max_iterations > 0,
                "invalid mesh solver options for {}",
                m.name
            );
            tolerance = tolerance.min(m.tolerance);
            max_iterations = max_iterations.min(m.max_iterations);
            m.material.validate()?;
            ensure!(
                m.vertices_m.iter().flatten().all(|x| x.is_finite()),
                "nonfinite vertex in {}",
                m.name
            );
            cells.push(m.surface_cells().with_context(|| m.name.clone())?);
            let mut local = HashSet::new();
            let mut v = vec![usize::MAX; m.vertices_m.len()];
            for p in &m.ports {
                ensure!(
                    !p.node.trim().is_empty()
                        && local.insert(p.node.as_str())
                        && !p.vertices.is_empty(),
                    "empty or duplicate port '{}' on {}",
                    p.node,
                    m.name
                );
                ports.insert(p.node.clone());
                for &i in &p.vertices {
                    ensure!(
                        i < v.len() && v[i] == usize::MAX,
                        "invalid or overlapping port vertex {i} in {}",
                        m.name
                    );
                    v[i] = 0;
                }
            }
            for p in &m.patches {
                ensure!(
                    !p.node().trim().is_empty() && local.insert(p.node()),
                    "empty or duplicate patch '{}' on {}",
                    p.node(),
                    m.name
                );
            }
            for q in &mut v {
                if *q == usize::MAX {
                    *q = free;
                    free += 1;
                }
            }
            dof.push(v);
        }
        let mut optical_ports = BTreeSet::new();
        if let Some(view) = optics {
            view.boundaries(&group.meshes, &mut surfaces, &mut optical_ports, inputs);
            optical_ports.retain(|n| !ports.contains(n));
            ports.extend(optical_ports.iter().cloned());
        }
        let floating = ports.is_empty();
        if floating {
            // A gauge for an assembly attached only through distributed loads.
            // The first patch supplies its mean temperature after the solve.
            free -= 1;
        }
        let mut names: Vec<_> = ports.into_iter().collect();
        // A unit excitation on a highly conducting solid can swamp the weak
        // contact current in the residual. Use an actual clamp as the zero
        // potential when possible, leaving the bath on the right-hand side.
        let clamps: HashSet<_> = meshes
            .iter()
            .flat_map(|m| m.ports.iter().map(|p| &p.node))
            .collect();
        names.sort_by_key(|name| (!clamps.contains(name), optical_ports.contains(name)));
        let terminal: BTreeMap<_, _> = names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.clone(), free + i))
            .collect();
        let count = names.len().max(1);
        let size = free + count;
        let mut patches = Vec::new();
        let mut patch_mesh = Vec::new();
        let mut seen: BTreeSet<_> = names.iter().cloned().collect();
        let mut occupied = HashSet::new();
        for (k, (m, d)) in meshes.iter().zip(&mut dof).enumerate() {
            for p in &m.ports {
                for &i in &p.vertices {
                    d[i] = terminal[&p.node];
                }
            }
            let loads = m.validated_distributions(d, size)?;
            for (p, w) in m.patches.iter().zip(loads) {
                if surfaces.contains(&(m.name.clone(), p.node().to_owned())) {
                    if let super::super::Patch::Surface { triangles, .. } = p {
                        for &face in triangles {
                            let mut key = face;
                            key.sort_unstable();
                            ensure!(
                                occupied.insert((k, key)),
                                "overlapping contact facet {key:?} on {}",
                                m.name
                            );
                        }
                    }
                } else {
                    ensure!(
                        seen.insert(p.node().into()),
                        "distributed terminal '{}' must be unique",
                        p.node()
                    );
                    names.push(p.node().to_owned());
                    patches.push(w);
                    patch_mesh.push(group.meshes[k]);
                }
            }
        }
        ensure!(
            names.len() >= 2 || (optics.is_some() && names.len()==1),
            "contact assembly needs at least two external terminals, or one anchored bath for a passive radiating assembly. Check for disconnected or unsampled boundaries"
        );
        for n in &names {
            ensure!(
                study.network.nodes.iter().any(|p| &p.name == n),
                "unknown network terminal '{n}'"
            );
        }
        let layout = Layout {
            meshes: &meshes,
            cells: &cells,
            dof: &dof,
            ports: &terminal,
        };
        let joints = group
            .contacts
            .iter()
            .map(|c| Interface::build(c, &layout).with_context(|| format!("contact {}", c.name)))
            .collect::<Result<Vec<_>>>()?;
        let radiation = optics
            .map(|view| view.bind(&group.meshes, inputs, &dof, &terminal))
            .unwrap_or_default();
        drop(cells);
        let mut bodies = Vec::new();
        let mut limits = vec![(0.0_f64, f64::INFINITY); size];
        for ((&m, dof), &index) in meshes.iter().zip(dof).zip(&group.meshes) {
            let (lo, hi) = m.material.limits();
            for &i in &dof {
                limits[i] = (lo.max(limits[i].0), hi.min(limits[i].1));
            }
            let edges = conduction(m, &dof)?;
            bodies.push(Body {
                index,
                material: &m.material,
                edges,
                dof,
            });
        }
        for c in &joints {
            c.restrict(&mut limits);
        }
        ensure!(
            limits.iter().all(|(lo, hi)| lo <= hi),
            "incompatible material or contact temperature ranges"
        );
        let nonlinear = bodies
            .iter()
            .any(|b| !matches!(b.material, Material::Constant { .. }))
            || joints.iter().any(|c| c.nonlinear)
            || radiation.active();
        // If all temperatures are prescribed there is no response matrix
        // for the network to use. Solve only the actual boundary loading.
        let fixed_boundaries = radiation.active()
            && !floating
            && patches.is_empty()
            && names.len() > 1
            && names.iter().all(|name| {
                study
                    .network
                    .nodes
                    .iter()
                    .any(|n| &n.name == name && n.fixed_k.is_some())
            });
        let op = Operator {
            edges: vec![],
            elements: vec![],
            diag: vec![0.; free],
            dof: vec![],
            ports: count,
            patches,
            floating,
            volume: 0.,
        };
        if let Some(p) = timers {
            p.max_ports.fetch_max(names.len(), Relaxed);
            p.max_edges.fetch_max(radiation.edge_count(), Relaxed);
        }
        Ok(Self {
            timers,
            patch_mesh,
            bodies,
            joints,
            radiation,
            optical_ports,
            fixed_boundaries,
            names,
            op,
            tolerance,
            max_iterations,
            nonlinear,
            limits,
        })
    }

    fn seed(&self, study: &Study, old: Option<&State>) -> Vec<f64> {
        let mut t = vec![0.; self.limits.len()];
        let mut sum = 0.;
        let mut count = 0;
        for name in &self.names {
            let n = study
                .network
                .nodes
                .iter()
                .find(|n| &n.name == name)
                .unwrap();
            if self.optical_ports.contains(name) {
                continue;
            }
            if let Some(v) = n.fixed_k.or(n.initial_k) {
                sum += v;
                count += 1;
            }
        }
        t.fill(if sum > 0. { sum / count as f64 } else { 1. });
        if self.radiation.active() && !self.op.floating {
            for (i, name) in self.names.iter().take(self.op.ports).enumerate() {
                let n = study
                    .network
                    .nodes
                    .iter()
                    .find(|n| &n.name == name)
                    .unwrap();
                if let Some(v) = n.fixed_k.or(n.initial_k) {
                    t[self.op.diag.len() + i] = v;
                }
            }
        }
        if let Some(old) = old {
            for body in &self.bodies {
                let values = &old.temperature[body.index];
                for (&d, &v) in body.dof.iter().zip(values) {
                    t[d] = v;
                }
            }
            if !self.op.floating {
                for (i, name) in self.names.iter().take(self.op.ports).enumerate() {
                    t[self.op.diag.len() + i] = old.solution.nodes[name].temperature_k;
                }
            }
        }
        for (v, &(lo, hi)) in t.iter_mut().zip(&self.limits) {
            *v = v.clamp(lo, hi);
        }
        t
    }

    fn freeze(&mut self, t: &[f64]) -> Result<()> {
        let _time = self.timers.map(|p| p.assembly.start());
        let op = &mut self.op;
        op.edges.clear();
        for body in &self.bodies {
            let m = body.material;
            for &Edge { a, b, g } in &body.edges {
                let k = match m {
                    Material::Constant { k_w_mk } => *k_w_mk,
                    // At two zero endpoints the exact integral vanishes for
                    // any frozen slope. Use a positive reference coefficient
                    // to keep a zero-load equilibrium solvable when k(0)=0.
                    Material::Power { k_ref_w_mk, .. } if t[a] == 0. && t[b] == 0. => *k_ref_w_mk,
                    _ if t[a] == t[b] => m.k(t[a]),
                    _ => m.integrate(t[b], t[a]) / (t[a] - t[b]),
                };
                op.edges.push(Edge { a, b, g: g * k });
            }
        }
        let mut contact_edges = Vec::new();
        for c in &self.joints {
            c.add_edges(t, &mut contact_edges);
        }
        merge(&mut contact_edges);
        op.edges.extend(contact_edges);
        self.radiation.freeze(t, &mut op.edges);
        op.diag.fill(0.);
        for &Edge { a, b, g } in &op.edges {
            for i in [a, b] {
                if let Some(d) = op.diag.get_mut(i) {
                    *d += g;
                }
            }
        }
        ensure!(
            op.diag.iter().all(|&v| v > 0. && v.is_finite()),
            "invalid assembled diagonal. Check mesh and material variation"
        );
        Ok(())
    }

    fn reduce(&self, name: &str) -> Result<Response> {
        if self.names.len() == 1 || self.fixed_boundaries {
            // One bath implies uniform temperature. With all baths fixed
            // their reactions are recovered directly after the circuit solve.
            return Ok(Response {
                solid: Solid {
                    name: name.into(),
                    reference: self.names[0].clone(),
                    ports: vec![],
                    shape_m: vec![],
                    material: Material::constant(1.),
                },
                unit: None,
                residual: 0.,
            });
        }
        let _time = self.timers.map(|p| {
            p.reductions.fetch_add(1, Relaxed);
            p.linear.start()
        });
        let r = self
            .op
            .condense(&self.names, self.tolerance, self.max_iterations)?;
        let solid = Solid {
            name: name.into(),
            material: Material::constant(1.),
            reference: self.names[0].clone(),
            ports: self.names[1..].to_vec(),
            shape_m: r.shape_m,
        };
        Ok(Response {
            solid,
            unit: r.unit,
            residual: r.residual,
        })
    }

    fn recover(&self, response: &Response, solution: &Solution, guess: &[f64]) -> Result<Trial> {
        let _time = self.timers.map(|p| p.linear.start());
        let op = &self.op;
        let name = &response.solid.name;
        let anchor = solution.nodes[&self.names[0]].temperature_k;
        if self.names.len() == 1 {
            return Ok(Trial {
                heat: vec![0.],
                t: vec![anchor; self.limits.len()],
                residual: 0.,
            });
        }
        let boundary = self
            .names
            .iter()
            .take(op.ports)
            .map(|n| solution.nodes[n].temperature_k - anchor)
            .collect::<Vec<_>>();
        if self.fixed_boundaries {
            if let Some(p) = self.timers {
                p.direct_solves.fetch_add(1, Relaxed);
            }
            let mut state = op.solve_from(
                &boundary,
                &[],
                self.tolerance,
                self.max_iterations,
                Some((guess, anchor)),
            )?;
            for v in &mut state.potential {
                *v += anchor;
            }
            let mut heat = state.reactions;
            // Use the same reference reaction as condensation. Its full
            // local residual is checked independently in System::residual.
            heat[0] = -heat[1..].iter().sum::<f64>();
            return Ok(Trial {
                t: state.potential,
                heat,
                residual: state.relative_residual,
            });
        }
        let mut heat: Vec<_> = (0..self.names.len() - 1)
            .map(|i| solution.links[&format!("{name}[{i}]")].heat_w)
            .collect();
        heat.insert(0, -heat.iter().sum::<f64>());
        let mut residual = response.residual;
        let mut t = if let Some(unit) = &response.unit {
            let factor = if op.ports == 2 { boundary[1] } else { heat[1] };
            unit.iter().map(|x| x * factor).collect()
        } else {
            let state = op.solve_loaded(
                &boundary,
                &heat[op.ports..],
                self.tolerance,
                self.max_iterations,
            )?;
            residual = residual.max(state.relative_residual);
            state.potential
        };
        for v in &mut t {
            *v += anchor;
        }
        for (i, p) in op.patches.iter().enumerate() {
            let name = &self.names[i + op.ports - usize::from(op.floating)];
            let target = solution.nodes[name].temperature_k;
            ensure!(
                (p.mean(&t) - target).abs() <= 1e-7 * target.max(1.),
                "temperature mismatch on assembly patch {name}"
            );
        }
        Ok(Trial { t, heat, residual })
    }
}

impl System<'_> {
    /// Reconstruct the net clamp reaction of each separate part. A clamp
    /// may span several bodies or receive a fraction of an applied flux.
    /// Separate those contributions before comparing with the local
    /// optical tally. Work only on the final iterate of a pooled solve.
    fn budgets(&self, state: &mut State, trial: &Trial, group: &Group, meshes: &[Mesh]) {
        let free = if self.op.floating {
            trial.t.len()
        } else {
            self.op.diag.len()
        };
        let mut held = vec![0.; trial.t.len()];
        held[free..].fill(1.);
        for body in &self.bodies {
            let b = &mut state.budgets[body.index];
            for &Edge { a: i, b: j, g } in &body.edges {
                // Edges internal to the free set or the clamp cancel.
                if held[i] != held[j] {
                    b.clamp_w +=
                        (held[i] - held[j]) * g * body.material.integrate(trial.t[j], trial.t[i]);
                }
            }
        }
        let clamps = if self.op.floating { 0 } else { self.op.ports };
        for ((&mesh, p), &q) in self
            .patch_mesh
            .iter()
            .zip(&self.op.patches)
            .zip(&trial.heat[clamps..])
        {
            let b = &mut state.budgets[mesh];
            b.distributed_w += q;
            b.clamp_w -= q * p.mean(&held);
        }
        let index = |name: &str| {
            group
                .meshes
                .iter()
                .copied()
                .find(|&i| meshes[i].name == name)
                .unwrap()
        };
        for (joint, c) in self.joints.iter().zip(&group.contacts) {
            let (a, b) = joint.clamped(&trial.t, &held);
            let q = state.contacts[&joint.name].heat_w;
            let from = &mut state.budgets[index(&c.from.mesh)];
            from.contact_w -= q;
            from.clamp_w += a;
            if let Target::Surface(s) = &c.to {
                let to = &mut state.budgets[index(&s.mesh)];
                to.contact_w += q;
                to.clamp_w -= b;
            }
        }
    }
}

struct Response {
    solid: Solid,
    residual: f64,
    unit: Option<Vec<f64>>,
}

struct Trial {
    t: Vec<f64>,
    heat: Vec<f64>,
    residual: f64,
}

impl System<'_> {
    // Reassemble at the candidate temperatures, independent of any frozen
    // coefficients. Check the free equations and the recovered reactions.
    fn residual(&self, trial: &Trial) -> f64 {
        let op = &self.op;
        let mut r = vec![0.; trial.t.len()];
        op.apply(&trial.t, &mut r);
        let clamps = if op.floating { 0 } else { op.ports };
        for (p, &q) in op.patches.iter().zip(&trial.heat[clamps..]) {
            p.add(&mut r, -q);
        }
        for (i, q) in trial.heat[..clamps].iter().enumerate() {
            r[op.diag.len() + i] -= q;
        }
        if r.iter().any(|x| !x.is_finite()) {
            return f64::INFINITY;
        }
        r.iter().map(|x| x.abs()).fold(0., f64::max)
    }

    fn bound_violation(&self, trial: &Trial) -> f64 {
        // A passive solid with no distributed extraction cannot be colder
        // than every imposed temperature. Reverse the bound for cooling.
        if self.op.floating {
            return 0.;
        }
        let clamps = &trial.t[self.op.diag.len()..];
        let loads = &trial.heat[self.op.ports..];
        let mut excess = 0.0_f64;
        if loads.iter().all(|&q| q >= 0.) {
            let lo = clamps.iter().copied().fold(f64::INFINITY, f64::min);
            for &t in &trial.t {
                excess = excess.max(lo - t);
            }
        }
        if loads.iter().all(|&q| q <= 0.) {
            let hi = clamps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            for &t in &trial.t {
                excess = excess.max(t - hi);
            }
        }
        excess
    }
}

// Only face pairs couple internal finite element unknowns. A shared clamp
// or cold stage couples independent reductions through the network instead.
// This gives each disjoint solid assembly its own reference temperature.
#[derive(Default)]
struct Group<'a> {
    meshes: Vec<usize>,
    contacts: Vec<&'a Contact>,
}

fn groups<'a>(
    study: &'a Study,
    meshes: &[Mesh],
    optics: Option<View<'_>>,
) -> Result<Vec<Group<'a>>> {
    let mut ids = BTreeMap::new();
    for (i, m) in meshes.iter().enumerate() {
        ensure!(
            !m.name.trim().is_empty() && ids.insert(m.name.as_str(), i).is_none(),
            "empty or duplicate mesh name '{}'",
            m.name
        );
        ensure!(
            !study.network.solids.iter().any(|s| s.name == m.name),
            "mesh '{}' also appears in network.solids. Remove the duplicate heat path",
            m.name
        );
    }
    let index = |s: &Surface| {
        ids.get(s.mesh.as_str())
            .copied()
            .with_context(|| format!("unknown contact mesh '{}'", s.mesh))
    };
    let mut neighbors = vec![vec![]; meshes.len()];
    let mut names = HashSet::new();
    for c in &study.contacts {
        ensure!(
            !c.name.trim().is_empty() && names.insert(&c.name),
            "empty or duplicate contact name '{}'",
            c.name
        );
        let a = index(&c.from)?;
        if let Target::Surface(s) = &c.to {
            let b = index(s)?;
            neighbors[a].push(b);
            neighbors[b].push(a);
        }
    }
    if let Some(view) = optics {
        view.connect(&mut neighbors);
    }
    let mut owner = vec![usize::MAX; meshes.len()];
    let mut result = vec![];
    for root in 0..meshes.len() {
        if owner[root] != usize::MAX {
            continue;
        }
        let mut group = Group::default();
        let mut stack = vec![root];
        while let Some(i) = stack.pop() {
            if owner[i] == usize::MAX {
                owner[i] = result.len();
                group.meshes.push(i);
                stack.extend(&neighbors[i]);
            }
        }
        group.meshes.sort_unstable();
        result.push(group);
    }
    for c in &study.contacts {
        result[owner[index(&c.from)?]].contacts.push(c);
    }
    Ok(result)
}

struct Component<'a> {
    system: System<'a>,
    guess: Vec<f64>,
    prior: Option<Vec<f64>>,
    previous_step: Option<(Vec<f64>, f64)>,
    response: Response,
}

struct Checked {
    trial: Trial,
    change_k: f64,
    residual_w: f64,
    balanced: bool,
}

impl<'a> Component<'a> {
    fn new(
        study: &Study,
        meshes: &'a [Mesh],
        group: &Group,
        old: Option<&State>,
        name: &str,
        optics: Option<View<'a>>,
    ) -> Result<Self> {
        let mut system = System::new(study, meshes, group, optics)?;
        let guess = system.seed(study, old);
        let prior = old.map(|_| guess.clone());
        system.freeze(&guess)?;
        let response = system.reduce(name)?;
        Ok(Self {
            system,
            guess,
            prior,
            previous_step: None,
            response,
        })
    }

    fn recover(&mut self, study: &Study, solution: &Solution, iteration: usize) -> Result<Checked> {
        let system = &mut self.system;
        let mut trial = system.recover(&self.response, solution, &self.guess)?;
        let mut delta = 0.0_f64;
        let mut inside = true;
        for ((v, &prev), &(lo, hi)) in trial.t.iter_mut().zip(&self.guess).zip(&system.limits) {
            let slack = 32. * f64::EPSILON * v.abs().max(1.);
            ensure!(v.is_finite(), "nonfinite assembled temperature");
            if *v < lo - slack || *v > hi + slack {
                // An unconstrained frozen solve may overshoot a feasible root.
                // Never evaluate properties there or report a clipped solution.
                ensure!(
                    system.nonlinear && iteration < study.options.max_material_iterations,
                    "{v} K outside assembled material or contact range [{lo}, {hi}] K"
                );
                inside = false;
            } else {
                *v = v.clamp(lo, hi);
            }
            if system.nonlinear {
                delta = delta.max((*v - prev).abs());
            }
        }
        if !inside {
            return Ok(Checked {
                trial,
                change_k: delta,
                residual_w: f64::INFINITY,
                balanced: false,
            });
        }
        if system.nonlinear {
            system.freeze(&trial.t)?;
        }
        let mismatch = system.residual(&trial);
        let scale = trial.heat.iter().map(|q| q.abs()).fold(0., f64::max);
        let allowed = study
            .network
            .options
            .unwrap_or_default()
            .tolerance_w
            .max(scale * (100. * system.tolerance).clamp(1e-8, 1e-6));
        // A large nonlinear residual is a reason to iterate. Failure of a
        // linear component is independent of the material update.
        ensure!(
            mismatch.is_finite() && (mismatch <= allowed ||
                (system.nonlinear && (delta > 0. || system.tolerance > 1e-13))),
            "field residual {mismatch:.4e} W exceeds {allowed:.4e} W. Check mesh or linear tolerance");
        Ok(Checked {
            trial,
            change_k: delta,
            residual_w: mismatch,
            balanced: mismatch <= allowed,
        })
    }

    fn update(&mut self, trial: &Trial, tighten: bool) -> Result<()> {
        if self.system.nonlinear {
            // Vector Aitken relaxation damps steep contact laws and accelerates
            // nearly constant properties. Bound the change to one local
            // temperature scale and project only the next coefficient guess.
            let step: Vec<_> = trial
                .t
                .iter()
                .zip(&self.guess)
                .map(|(v, g)| v - g)
                .collect();
            // A full first update lets a prescribed, weakly radiating
            // problem reuse the entire previous field as its CG guess.
            let mut alpha = if self.system.fixed_boundaries {
                1.0_f64
            } else {
                0.7_f64
            };
            if let Some((prev, last)) = &self.previous_step {
                let (mut num, mut den) = (0., 0.);
                for (a, b) in prev.iter().zip(&step) {
                    num += a * (b - a);
                    den += (b - a).powi(2);
                }
                let factor = -last * num / den;
                if factor.is_finite() && factor > 0. {
                    alpha = factor.clamp(0.05, 1.);
                }
            }
            for (d, g) in step.iter().zip(&self.guess) {
                if d.abs() > g.max(1.) {
                    alpha = alpha.min(g.max(1.) / d.abs());
                }
            }
            let mut moved = false;
            for ((g, d), &(lo, hi)) in self.guess.iter_mut().zip(&step).zip(&self.system.limits) {
                let next = (*g + alpha * d).clamp(lo, hi);
                moved |= next != *g;
                *g = next;
            }
            if tighten {
                // A unit clamp solution can meet relative tolerance yet
                // amplify its residual across a wide temperature span.
                // Tighten only when the nonlinear update has settled and
                // the true heat equations still fail their original check.
                self.system.tolerance *= 0.1;
            }
            if !moved && !tighten {
                // Another component can still change this group's terminal temperatures.
                return Ok(());
            }
            self.previous_step = Some((step, alpha));
            self.system.freeze(&self.guess)?;
            self.response = self.system.reduce(&self.response.solid.name)?;
        }
        Ok(())
    }

    fn record(&self, state: &mut State, trial: &Trial) -> Result<()> {
        let sys = &self.system;
        if sys.fixed_boundaries {
            // Only fixed baths are affected. Record the same port flows
            // and signs as a condensed block, exactly once at convergence.
            let sol = &mut state.solution;
            for (k, name) in sys.names.iter().enumerate() {
                let node = sol.nodes.get_mut(name).unwrap();
                let q = trial.heat[k];
                node.load_w -= q;
                node.removed_w = node.load_w;
                ensure!(node.load_w.is_finite(), "nonfinite reaction at {name}");
                if k > 0 {
                    let id = format!("{}[{}]", self.response.solid.name, k - 1);
                    ensure!(!sol.links.contains_key(&id), "duplicate assembly link {id}");
                    sol.links.insert(
                        id,
                        crate::Flow {
                            from: name.clone(),
                            to: sys.names[0].clone(),
                            heat_w: q,
                        },
                    );
                }
            }
            sol.imbalance_w = sol
                .nodes
                .values()
                .map(|n| n.applied_w - n.removed_w - n.stored_w)
                .sum();
        }
        state.bound_violation_k = state.bound_violation_k.max(sys.bound_violation(trial));
        state.max_relative_residual = state.max_relative_residual.max(trial.residual);
        for c in &sys.joints {
            if let Some(prev) = &self.prior {
                state
                    .redistribution
                    .insert(c.name.clone(), c.redistribution(prev, &trial.t));
            }
            state.contacts.insert(c.name.clone(), c.report(&trial.t)?);
        }
        for body in &sys.bodies {
            state.temperature[body.index] = body.dof.iter().map(|&i| trial.t[i]).collect();
        }
        Ok(())
    }
}

pub(super) fn solve(
    study: &Study,
    meshes: &[Mesh],
    old: Option<&State>,
    optics: Option<View<'_>>,
) -> Result<State> {
    let groups = groups(study, meshes, optics)?;
    let optical_links = optics.map(|v| v.links()).unwrap_or_default();
    let mut components = Vec::new();
    for (i, group) in groups.iter().enumerate() {
        let name = if groups.len() == 1 {
            NAME.to_string()
        } else {
            format!("{NAME} {i}")
        };
        components
            .push(Component::new(study, meshes, group, old, &name, optics).with_context(|| name)?);
    }
    let opt = study.network.options.unwrap_or_default();
    let tolerance_k = opt
        .tolerance_k
        .min(0.01 * study.options.temperature_tolerance_k);
    for iteration in 1..=study.options.max_material_iterations {
        let mut network = study.network.clone();
        network.links.extend(optical_links.iter().cloned());
        network.solids.extend(
            components
                .iter()
                .filter(|c| !c.response.solid.ports.is_empty())
                .map(|c| c.response.solid.clone()),
        );
        let solution = {
            let _time = optics.and_then(View::timers).map(|p| p.network.start());
            network
                .solve()
                .with_context(|| format!("assembly solve {iteration}"))?
        };
        let mut delta = 0.0_f64;
        let mut mismatch = 0.0_f64;
        let mut balanced = true;
        let mut trials = Vec::new();
        for c in &mut components {
            let check = c.recover(study, &solution, iteration)?;
            balanced &= check.balanced;
            delta = delta.max(check.change_k);
            mismatch = mismatch.max(check.residual_w);
            let tighten = !check.balanced
                && check.change_k <= tolerance_k
                && check.residual_w.is_finite()
                && c.system.tolerance > 1e-13;
            trials.push((check.trial, tighten));
        }
        if delta <= tolerance_k && balanced {
            let mut state = State {
                budgets: if optics.is_some_and(|v| v.pooled()) {
                    vec![Default::default(); meshes.len()]
                } else {
                    vec![]
                },
                solution,
                temperature: vec![Vec::new(); meshes.len()],
                contacts: BTreeMap::new(),
                bound_violation_k: 0.,
                material_iterations: iteration,
                max_relative_residual: 0.,
                field_residual_w: mismatch,
                redistribution: BTreeMap::new(),
            };
            for ((c, (t, _)), group) in components.iter().zip(&trials).zip(&groups) {
                c.record(&mut state, t)?;
                if !state.budgets.is_empty() {
                    c.system.budgets(&mut state, t, group, meshes);
                }
            }
            return Ok(state);
        }
        ensure!(
            iteration < study.options.max_material_iterations,
            "material iteration limit. Change {delta:.3e} K, field residual {mismatch:.3e} W"
        );
        for (c, (trial, tighten)) in components.iter_mut().zip(&trials) {
            c.update(trial, *tighten)?;
        }
    }
    unreachable!("positive iteration limit")
}
