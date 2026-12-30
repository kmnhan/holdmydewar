//! Calculate steady and transient heat balances for a thermal network.
use crate::law::Kernel;
use crate::material::{check_table, interpolate, table_integral, CompiledMaterial};
use crate::{nonnegative, positive, CoolerMap, Enclosure, Law, LoadMap, Material};
use anyhow::{bail, ensure, Context, Result};
use nalgebra::{DMatrix, DVector};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::OnceLock;

mod balance;
mod cases;
mod linear;
mod state;
use balance::Equations;
pub(crate) use cases::SteadyCases;
use state::State;

/// Heat capacity of a node in J/K. For a table, supply pairs of temperature and heat capacity.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Capacity {
    Constant(f64),
    Table(Vec<[f64; 2]>),
}

impl Capacity {
    fn validate(&self) -> Result<()> {
        match self {
            Self::Constant(c) => positive("capacity", *c),
            Self::Table(p) => check_table(p, true),
        }
    }
    fn storage(&self, prev: f64, t: f64, prev_low: f64, low: f64) -> (f64, f64) {
        let change = (t - prev) + (low - prev_low);
        match self {
            Self::Constant(c) => (change * c, *c),
            Self::Table(p) => {
                let c = interpolate(p, t).0;
                let start = interpolate(p, prev).0;
                let first = p.partition_point(|v| v[0] <= t.min(prev));
                // Use the full precision of the step when the capacity is
                // linear across it. Split the integral at interior knots.
                let energy = if first < p.len() && p[first][0] < t.max(prev) {
                    table_integral(p, prev, t) + (low * c - prev_low * start)
                } else {
                    change * (0.5 * start + 0.5 * c)
                };
                (energy, c)
            }
        }
    }
}

/// A part at a single temperature, a cooler stage or a fixed boundary.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Node {
    pub name: String,
    /// Fixed boundary temperature in K. For a load map, use [`Node::stage`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fixed_k: Option<f64>,
    /// Initial estimate for a steady state or initial temperature for a transient, in K.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub initial_k: Option<f64>,
    /// Applied power in W. A positive value adds heat to the node.
    #[serde(default)]
    pub power_w: f64,
    /// Cooling capacity curve of the stage as `[K, W]` pairs.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cooler: Option<Vec<[f64; 2]>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capacity_j_per_k: Option<Capacity>,
}

impl Node {
    /// Specify the temperature of a boundary in K.
    pub fn fixed(name: &str, t: f64) -> Self {
        Self {
            name: name.into(),
            fixed_k: Some(t),
            initial_k: None,
            power_w: 0.,
            cooler: None,
            capacity_j_per_k: None,
        }
    }
    /// Specify the initial temperature of a node in K.
    pub fn free(name: &str, guess_k: f64) -> Self {
        Self {
            fixed_k: None,
            initial_k: Some(guess_k),
            ..Self::fixed(name, guess_k)
        }
    }

    /// Make a stage that gets its temperature from a [`LoadMap`].
    pub fn stage(name: &str) -> Self {
        Self {
            fixed_k: None,
            ..Self::fixed(name, 0.)
        }
    }
}

/// A heat path between two nodes. Positive power flows from `from` to `to`.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Link {
    pub name: String,
    pub from: String,
    pub to: String,
    pub law: Law,
}

impl Link {
    pub fn new(name: &str, from: &str, to: &str, law: Law) -> Self {
        Self {
            name: name.into(),
            from: from.into(),
            to: to.into(),
            law,
        }
    }
}

/// A set of thermal nodes, heat paths and cooling conditions.
///
/// Use [`Network::solve`] for one steady state. For a transient, use
/// [`Network::compile`] and [`Solver::transient`].
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Network {
    pub nodes: Vec<Node>,
    /// Settings for [`Network::solve`]. A direct call to [`Solver::solve`] uses its own settings.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub options: Option<SolverOptions>,
    #[serde(default)]
    pub links: Vec<Link>,
    #[serde(default)]
    pub enclosures: Vec<Enclosure>,
    #[serde(default)]
    pub responses: Vec<Response>,
    #[serde(default)]
    pub solids: Vec<crate::mesh::Solid>,
    /// Cooling capacities at specified pairs of stage temperatures.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cooler_maps: Vec<CoolerMap>,
    /// Stage temperatures at specified pairs of heat loads.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub load_maps: Vec<LoadMap>,
}

/// A condensed linear part with one reference node. Its port temperatures
/// satisfy T - T_ref = R Q, where Q is power entering the part at each port.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Response {
    pub name: String,
    pub reference: String,
    pub ports: Vec<String>,
    pub k_per_w: Vec<Vec<f64>>,
}

struct Block {
    name: String,
    reference: usize,
    ports: Vec<usize>,
    g: DMatrix<f64>,
    material: Option<CompiledMaterial>,
}

impl Block {
    fn slope(&self, t: f64) -> f64 {
        self.material.as_ref().map_or(1., |m| m.k(t))
    }
}

impl Response {
    fn conductance(&self) -> Result<DMatrix<f64>> {
        let n = self.ports.len();
        ensure!(
            n > 0 && self.k_per_w.len() == n && self.k_per_w.iter().all(|r| r.len() == n),
            "expected a {n} × {n} port resistance matrix"
        );
        let r = DMatrix::from_fn(n, n, |i, j| self.k_per_w[i][j]);
        ensure!(
            r.iter().all(|v| v.is_finite()) && (&r - r.transpose()).amax() <= 1e-9 * r.amax(),
            "response must be finite and symmetric"
        );
        let chol = r
            .clone()
            .cholesky()
            .context("response must be positive definite")?;
        let g = chol.inverse();
        ensure!(
            g.iter().all(|v| v.is_finite()),
            "nonfinite conductance matrix"
        );
        ensure!(
            (&r * &g - DMatrix::identity(n, n)).amax() < 1e-6,
            "ill-conditioned resistance matrix, remove redundant ports"
        );
        Ok(g)
    }
}

/// Temperature and heat balance of a node. All power values are in W.
#[derive(Clone, Debug, Serialize)]
pub struct NodeResult {
    pub temperature_k: f64,
    pub applied_w: f64,
    /// Applied power plus incoming power minus outgoing power, before refrigeration or storage.
    pub load_w: f64,
    /// A positive value removes heat. A negative value supplies heat.
    pub removed_w: f64,
    /// Rate of change of stored energy. Zero at steady state.
    pub stored_w: f64,
    /// Heat balance error, `load_w - removed_w - stored_w`.
    pub residual_w: f64,
}

/// Net heat flow in W. A positive value supplies heat to `to`.
#[derive(Clone, Debug, Serialize)]
pub struct Flow {
    pub from: String,
    pub to: String,
    pub heat_w: f64,
}

/// Temperatures and heat flows at steady state or at the end of one time step.
#[derive(Clone, Debug, Serialize)]
pub struct Solution {
    pub nodes: BTreeMap<String, NodeResult>,
    pub links: BTreeMap<String, Flow>,
    pub iterations: usize,
    /// Largest absolute heat balance error at a node, in W.
    pub max_residual_w: f64,
    /// Sum of applied power minus heat removal and energy storage rates across all nodes.
    pub imbalance_w: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time_s: Option<f64>,
}

/// Limits for the heat balance calculation.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SolverOptions {
    /// Maximum heat balance error and maximum stage load correction in W.
    pub tolerance_w: f64,
    /// Maximum permitted temperature correction in K.
    pub tolerance_k: f64,
    /// Maximum number of Newton iterations per steady solution or time step.
    pub max_iterations: usize,
}

impl SolverOptions {
    fn validate(self) -> Result<()> {
        positive("power tolerance", self.tolerance_w)?;
        positive("temperature tolerance", self.tolerance_k)
    }
}

impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            tolerance_w: 1e-11,
            tolerance_k: 1e-8,
            max_iterations: 100,
        }
    }
}

struct Edge {
    name: String,
    a: usize,
    b: usize,
    law: Kernel,
}

/// A thermal network ready for a steady or transient calculation.
pub struct Solver {
    nodes: Vec<Node>,
    edges: Vec<Edge>,
    blocks: Vec<Block>,
    cooler_maps: Vec<([usize; 2], CoolerMap)>,
    load_maps: Vec<([usize; 2], LoadMap)>,
    // For these columns Newton solves for refrigeration in watts.
    load_stage: Vec<bool>,
    // Free nodes occupy [0, unknowns).
    unknowns: usize,
    bounds: Vec<(f64, f64)>,
    initial: State,
    // Transients can be isolated. Check connectivity on the first steady
    // solve and share the result across concurrent solves of this network.
    disconnected: OnceLock<Option<usize>>,
}

impl Network {
    /// Calculate the steady heat balance with the network settings.
    ///
    /// # Errors
    ///
    /// Returns an error if the model is invalid or the heat balance does not converge.
    pub fn solve(&self) -> Result<Solution> {
        self.compile()?.solve(self.options.unwrap_or_default())
    }

    /// Validate the model and prepare a [`Solver`] for one or more calculations.
    ///
    /// # Errors
    ///
    /// Returns an error for inconsistent connections, invalid material data or starting temperatures outside their limits.
    pub fn compile(&self) -> Result<Solver> {
        ensure!(!self.nodes.is_empty(), "at least one node is required");
        let mut nodes = self.nodes.clone();
        nodes.sort_by_key(|n| n.fixed_k.is_some());
        let unknowns = nodes.iter().take_while(|n| n.fixed_k.is_none()).count();
        let mut ids = HashMap::new();
        let mut bounds = vec![(0.0_f64, f64::INFINITY); nodes.len()];
        let mut initial = State {
            t: Vec::with_capacity(nodes.len()),
            powers: Vec::with_capacity(self.load_maps.len()),
            low_k: vec![0.; nodes.len()],
            low_w: vec![[0.; 2]; self.load_maps.len()],
        };
        let mut load_t = HashMap::new();
        for map in &self.load_maps {
            map.validate()
                .with_context(|| format!("load map for {:?}", map.nodes))?;
            let power = map.initial();
            initial.powers.push(power);
            let temperatures = map.temperatures_with_remainder(power, [0.; 2]);
            for (name, t) in map.nodes.iter().zip(temperatures) {
                ensure!(
                    load_t.insert(name.as_str(), t).is_none(),
                    "multiple load maps for '{name}'"
                );
            }
        }
        let mut load_stage = vec![false; nodes.len()];
        for (i, n) in nodes.iter().enumerate() {
            ensure!(
                !n.name.trim().is_empty() && ids.insert(n.name.as_str(), i).is_none(),
                "empty or duplicate node name '{}'",
                n.name
            );
            let t = if let Some(&(t, low)) = load_t.get(n.name.as_str()) {
                ensure!(
                    n.fixed_k.is_none() && n.initial_k.is_none() && n.cooler.is_none(),
                    "load map stage '{}' cannot have fixed_k, initial_k or cooler. Use initial_w on the load map",
                    n.name
                );
                load_stage[i] = true;
                initial.low_k[i] = low;
                t
            } else {
                ensure!(
                    n.fixed_k.is_some() ^ n.initial_k.is_some(),
                    "node {} requires exactly one of fixed_k or initial_k unless supplied by a load map",
                    n.name
                );
                n.fixed_k.or(n.initial_k).unwrap()
            };
            nonnegative("temperature", t).with_context(|| n.name.clone())?;
            initial.t.push(t);
            ensure!(n.power_w.is_finite(), "nonfinite power at {}", n.name);
            if let Some(p) = &n.cooler {
                ensure!(
                    i < unknowns,
                    "{}: cooling curve requires a free node",
                    n.name
                );
                check_table(p, false).with_context(|| n.name.clone())?;
                ensure!(
                    p.windows(2).all(|pair| pair[1][1] > pair[0][1]),
                    "{}: cooler power must increase with temperature",
                    n.name
                );
                bounds[i] = (p[0][0], p[p.len() - 1][0]);
            }
            if let Some(cap) = &n.capacity_j_per_k {
                cap.validate().with_context(|| n.name.clone())?;
            }
        }
        let lookup = |k: &str| {
            ids.get(k)
                .copied()
                .with_context(|| format!("unknown node '{k}'"))
        };
        let mut cooler_maps = Vec::new();
        let mut mapped = HashSet::new();
        let mut load_maps = Vec::new();
        for map in &self.load_maps {
            let pair = [lookup(&map.nodes[0])?, lookup(&map.nodes[1])?];
            mapped.extend(pair);
            load_maps.push((pair, map.clone()));
        }
        for map in &self.cooler_maps {
            map.validate()
                .with_context(|| format!("cooler for {:?}", map.nodes))?;
            let pair = [lookup(&map.nodes[0])?, lookup(&map.nodes[1])?];
            for (i, axis) in pair.into_iter().zip([&map.first_k, &map.second_k]) {
                ensure!(
                    i < unknowns,
                    "{}: cooler map requires a free node",
                    nodes[i].name
                );
                ensure!(
                    nodes[i].cooler.is_none() && mapped.insert(i),
                    "{}: choose a single cooling curve or map",
                    nodes[i].name
                );
                bounds[i] = (axis[0], axis[axis.len() - 1]);
            }
            cooler_maps.push((pair, map.clone()));
        }
        let mut edges = Vec::new();
        let mut names = HashSet::new();
        let mut add = |name: &str, a: usize, b: usize, k: Kernel| -> Result<()> {
            ensure!(
                !name.trim().is_empty() && names.insert(name.to_owned()),
                "empty or duplicate link name '{name}'"
            );
            ensure!(a != b, "link {name} connects a node to itself");
            let (min, max) = k.limits();
            for i in [a, b] {
                bounds[i] = (bounds[i].0.max(min), bounds[i].1.min(max));
            }
            edges.push(Edge {
                name: name.into(),
                a,
                b,
                law: k,
            });
            Ok(())
        };
        for link in &self.links {
            let law = link
                .law
                .compile()
                .with_context(|| format!("link {}", link.name))?;
            add(&link.name, lookup(&link.from)?, lookup(&link.to)?, law)?;
        }
        let mut enclosure_names = HashSet::new();
        for enc in &self.enclosures {
            ensure!(
                !enc.name.trim().is_empty() && enclosure_names.insert(&enc.name),
                "empty or duplicate enclosure name '{}'",
                enc.name
            );
            let areas = enc
                .exchange_areas()
                .with_context(|| format!("enclosure {}", enc.name))?;
            let ix: Vec<usize> = enc
                .surfaces
                .iter()
                .map(|s| lookup(&s.node))
                .collect::<Result<_>>()?;
            for (i, row) in areas.iter().enumerate() {
                for (j, &area) in row.iter().enumerate().skip(i + 1) {
                    if area > 0. && ix[i] != ix[j] {
                        let k = Law::EffectiveRadiation {
                            exchange_area_m2: area,
                        }
                        .compile()?;
                        add(&format!("{}[{i},{j}]", enc.name), ix[i], ix[j], k)?;
                    }
                }
            }
        }
        let mut blocks = vec![];
        let mut add_block = |name: &str,
                             reference: &str,
                             ports: &[String],
                             g: DMatrix<f64>,
                             material: Option<Material>|
         -> Result<()> {
            ensure!(!name.trim().is_empty(), "empty response name");
            let reference = lookup(reference)?;
            let ports = ports
                .iter()
                .map(|p| lookup(p))
                .collect::<Result<Vec<_>>>()?;
            let mut used = HashSet::from([reference]);
            for (i, &p) in ports.iter().enumerate() {
                ensure!(
                    used.insert(p),
                    "{}: duplicate terminal {}",
                    name,
                    nodes[p].name
                );
                ensure!(
                    names.insert(format!("{name}[{i}]")),
                    "duplicate response flow {name}[{i}]"
                );
            }
            if let Some(m) = &material {
                let (min, max) = m.limits();
                for i in used {
                    bounds[i] = (bounds[i].0.max(min), bounds[i].1.min(max));
                }
            }
            blocks.push(Block {
                name: name.into(),
                reference,
                ports,
                g,
                material: material.map(CompiledMaterial::new),
            });
            Ok(())
        };
        for b in &self.responses {
            add_block(
                &b.name,
                &b.reference,
                &b.ports,
                b.conductance().with_context(|| b.name.clone())?,
                None,
            )?;
        }
        for s in &self.solids {
            add_block(
                &s.name,
                &s.reference,
                &s.ports,
                s.matrix().with_context(|| s.name.clone())?,
                Some(s.material.clone()),
            )?;
        }
        for (i, &t) in initial.t.iter().enumerate() {
            let (lo, hi) = bounds[i];
            if load_stage[i] {
                ensure!(
                    (lo..=hi).contains(&t),
                    "{}: load map gives {t} K outside material range [{lo}, {hi}] K. Supply data covering this stage or choose feasible initial_w",
                    nodes[i].name
                );
            }
            ensure!(
                (lo..=hi).contains(&t),
                "{}: {t} K outside material or cooler range [{lo}, {hi}] K",
                nodes[i].name
            );
        }
        Ok(Solver {
            nodes,
            edges,
            blocks,
            cooler_maps,
            load_maps,
            load_stage,
            unknowns,
            bounds,
            initial,
            disconnected: OnceLock::new(),
        })
    }
}

#[derive(Clone, Copy)]
struct Step<'a> {
    old: &'a [f64],
    old_low: &'a [f64],
    dt: f64,
    time: f64,
}

// One workspace per solve. A transient reuses it for all time steps.
struct Workspace {
    equations: Equations,
    trial: State,
    delta: DVector<f64>,
    delta_low: Vec<f64>,
}

impl Workspace {
    fn new(solver: &Solver) -> Self {
        Self {
            equations: Equations::new(solver),
            trial: solver.initial.clone(),
            delta: DVector::zeros(solver.unknowns),
            delta_low: vec![0.; solver.unknowns],
        }
    }
}

impl Solver {
    /// Positive heat paths must connect every floating steady component to a
    /// fixed temperature or a cooling curve. Isolated transients are allowed.
    fn disconnected_node(&self) -> Option<usize> {
        if self.unknowns == 0 {
            return None;
        }
        let mut seen = vec![false; self.nodes.len()];
        let mut stack = vec![];
        let mut adjacency = vec![vec![]; self.nodes.len()];
        for e in self.edges.iter().filter(|e| e.law.active()) {
            adjacency[e.a].push(e.b);
            adjacency[e.b].push(e.a);
        }
        for b in &self.blocks {
            for &p in &b.ports {
                adjacency[p].push(b.reference);
                adjacency[b.reference].push(p);
            }
        }
        for (i, n) in self.nodes.iter().enumerate() {
            if n.fixed_k.is_some() || n.cooler.is_some() {
                stack.push(i);
                seen[i] = true;
            }
        }
        for pair in self
            .cooler_maps
            .iter()
            .map(|(p, _)| p)
            .chain(self.load_maps.iter().map(|(p, _)| p))
        {
            for &i in pair {
                stack.push(i);
                seen[i] = true;
            }
        }
        while let Some(i) = stack.pop() {
            for &j in &adjacency[i] {
                if !seen[j] {
                    seen[j] = true;
                    stack.push(j);
                }
            }
        }
        seen.iter().position(|v| !*v)
    }

    /// Calculate a steady heat balance with the specified tolerances.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid tolerances or an isolated group of free nodes.
    /// If the calculation fails to converge, the error identifies the node with the largest heat balance error.
    pub fn solve(&self, options: SolverOptions) -> Result<Solution> {
        self.solve_in(options, &mut None)
    }

    fn solve_in(
        &self,
        options: SolverOptions,
        buffers: &mut Option<(State, Workspace)>,
    ) -> Result<Solution> {
        options.validate()?;
        if let Some(i) = *self.disconnected.get_or_init(|| self.disconnected_node()) {
            bail!(
                "no thermal path from '{}' to a fixed temperature or cooler",
                self.nodes[i].name
            );
        }
        // A disconnected model needs no dense matrix. In a study a later
        // case can restore the missing path and allocate the buffers then.
        let (state, workspace) = match buffers {
            Some(pair) => {
                pair.0.reset(&self.initial);
                pair
            }
            None => buffers.insert((self.initial.clone(), Workspace::new(self))),
        };
        let iterations = self.iterate(state, &self.bounds, None, options, workspace)?;
        workspace.equations.report(self, &state.t, None, iterations)
    }

    /// Calculate the heat balance at the end of each time step.
    ///
    /// Supply the time step in seconds and the heat capacity of each free node.
    /// For load map stages, the initial loads set the initial temperatures.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid time settings, tolerances or heat capacity data.
    /// If a time step fails, the error identifies the step and time in seconds.
    pub fn transient(
        &self,
        dt_s: f64,
        steps: usize,
        options: SolverOptions,
    ) -> Result<Vec<Solution>> {
        self.transient_where(dt_s, steps, options, |_| true)
    }

    /// Advance and validate every step. Only allocate the selected reports.
    pub(crate) fn transient_where(
        &self,
        dt_s: f64,
        steps: usize,
        options: SolverOptions,
        mut keep: impl FnMut(usize) -> bool,
    ) -> Result<Vec<Solution>> {
        positive("time step", dt_s)?;
        options.validate()?;
        ensure!(
            steps > 0 && (dt_s * steps as f64).is_finite(),
            "invalid duration"
        );
        let mut bounds = self.bounds.clone();
        let mut state = self.initial.clone();
        for (i, range) in bounds.iter_mut().take(self.unknowns).enumerate() {
            let n = &self.nodes[i];
            let cap = n
                .capacity_j_per_k
                .as_ref()
                .with_context(|| format!("{} needs capacity_j_per_k for a transient", n.name))?;
            if let Capacity::Table(p) = cap {
                range.0 = range.0.max(p[0][0]);
                range.1 = range.1.min(p[p.len() - 1][0]);
                ensure!(
                    (range.0..=range.1).contains(&state.t[i]),
                    "{} outside heat capacity data",
                    n.name
                );
            }
        }
        let mut workspace = Workspace::new(self);
        let mut old = vec![0.; self.unknowns];
        let mut old_low = vec![0.; self.unknowns];
        let mut results = Vec::new();
        for k in 1..=steps {
            old.copy_from_slice(&state.t[..self.unknowns]);
            old_low.copy_from_slice(&state.low_k[..self.unknowns]);
            let step = Step {
                old: &old,
                old_low: &old_low,
                dt: dt_s,
                time: k as f64 * dt_s,
            };
            let context = || format!("step {k} at {} s", step.time);
            let iterations = self
                .iterate(&mut state, &bounds, Some(step), options, &mut workspace)
                .with_context(context)?;
            if keep(k - 1) {
                results.push(
                    workspace
                        .equations
                        .report(self, &state.t, Some(step.time), iterations)
                        .with_context(context)?,
                );
            } else {
                workspace
                    .equations
                    .check_step(self, &state.t)
                    .with_context(context)?;
            }
        }
        Ok(results)
    }

    #[cold]
    fn diagnostic(
        &self,
        state: &State,
        bounds: &[(f64, f64)],
        worst: usize,
        norm: f64,
        it: usize,
    ) -> String {
        let (t, powers) = (&state.t, &state.powers);
        let mut info = format!(
            "{}: {:.5e} W residual at {:.8} K after {it} iterations",
            self.nodes[worst].name, norm, t[worst]
        );
        for i in 0..self.unknowns {
            if t[i] == bounds[i].0 || t[i] == bounds[i].1 {
                info.push_str(&format!(
                    ". {} reached its {} K limit",
                    self.nodes[i].name, t[i]
                ));
            }
        }
        for ((pair, map), w) in self.load_maps.iter().zip(powers.iter()) {
            for ((&i, &q), axis) in pair.iter().zip(w).zip(map.axes()) {
                info.push_str(&format!(
                    ". {} load {q:.6} W in [{}, {}] W, temperature range [{}, {}] K",
                    self.nodes[i].name,
                    axis[0],
                    axis[axis.len() - 1],
                    bounds[i].0,
                    bounds[i].1
                ));
            }
        }
        format!("{info}. Check heat loads, cooling capacity and material ranges")
    }

    fn iterate(
        &self,
        state: &mut State,
        bounds: &[(f64, f64)],
        step: Option<Step>,
        opt: SolverOptions,
        workspace: &mut Workspace,
    ) -> Result<usize> {
        let n = self.unknowns;
        let Workspace {
            equations,
            trial,
            delta,
            delta_low,
        } = workspace;
        let mut norm = equations.evaluate(self, state, step)?;
        for it in 0..=opt.max_iterations {
            if norm == 0. {
                return Ok(it);
            }
            let worst = equations.worst_node();
            let problem = || self.diagnostic(state, bounds, worst, norm, it);
            // At zero kelvin, a whole set of connected nodes can have no
            // first-order path to the bath even when every diagonal is
            // positive. If the true tangent is singular, give the zero-K
            // unknowns a trial slope only for computing a search direction.
            // The line search and reported heat flows use the original laws.
            let trial_slope = !equations.solve(delta, delta_low);
            if trial_slope {
                ensure!(
                    equations.solve_from_zero(self, state, step, delta, delta_low)?,
                    "singular thermal Jacobian: {}",
                    problem()
                );
            }
            ensure!(
                delta.iter().all(|v| v.is_finite()),
                "nonfinite Newton step: {}",
                problem()
            );
            let (change, power_change) = state.correction_norms(self, delta.as_slice());
            // Roundoff in a stiff joint can make the artificial diagonal
            // large compared with the physical slope of a very weak sink.
            // Never use that modified correction to certify convergence.
            // A small nonzero load still transfers or stores energy. Always
            // apply the first correction before testing the absolute limits.
            let converged = it > 0
                && norm <= opt.tolerance_w
                && power_change <= opt.tolerance_w
                && change <= opt.tolerance_k
                && (!trial_slope || (0..n).all(|i| state.t[i] != 0. || delta[i] == 0.));
            if converged
                && (it == opt.max_iterations || trial_slope || !equations.needs_refinement(self))
            {
                return Ok(it);
            }
            ensure!(
                it < opt.max_iterations,
                "iteration limit, {change:.3e} K correction: {}",
                problem()
            );
            let mut scale = 1.;
            loop {
                if state.trial(self, bounds, delta.as_slice(), delta_low, scale, trial) {
                    if let Ok(next) = equations.evaluate(self, trial, step) {
                        if next < norm
                            || (!converged && next <= opt.tolerance_w && norm <= opt.tolerance_w)
                        {
                            norm = next;
                            std::mem::swap(state, trial);
                            break;
                        }
                    }
                }
                scale *= 0.5;
                if converged && (scale <= 1e-14 || state == trial) {
                    // Rejected trials overwrite the heat flows. Restore the
                    // accepted state if no smaller step improves the balance.
                    equations.evaluate(self, state, step)?;
                    return Ok(it);
                }
                ensure!(scale > 1e-14, "no decreasing step: {}", problem());
            }
        }
        unreachable!()
    }
}
