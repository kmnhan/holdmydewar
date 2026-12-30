//! Local heat accounting uses the actual nonlinear temperatures. Evaluate
//! each optical deposit directly, independent of moment compression and
//! the frozen matrix used by the linear solver.
use super::{
    kernel::{bary, slope},
    Data, Method,
};
use crate::mesh::contact::{
    self,
    interface::{trace, NONLINEAR},
    Change, Options, State, StopReason,
};
use crate::{mesh::Mesh, SIGMA};
use anyhow::{ensure, Result};
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Debug, Serialize)]
pub struct Report {
    #[serde(flatten)]
    pub thermal: contact::Report,
    pub radiation: RadiationReport,
}
impl std::ops::Deref for Report {
    type Target = contact::Report;
    fn deref(&self) -> &Self::Target {
        &self.thermal
    }
}
impl Report {
    pub fn require_converged(&self) -> Result<&Self> {
        ensure!(
            self.converged,
            "coupled solve stopped at {:?}. {}",
            self.stop_reason,
            self.radiation.diagnostic
        );
        Ok(self)
    }
}

/// Signed contributions to a mesh. Positive power enters the solid.
/// Ideal clamp reactions exclude heat already counted at another boundary.
#[derive(Debug, Default, Clone, Serialize)]
pub struct PartBalance {
    pub radiation_w: f64,
    pub contact_w: f64,
    pub distributed_w: f64,
    pub clamp_w: f64,
    pub imbalance_w: f64,
}

#[derive(Debug, Serialize)]
pub struct RadiationReport {
    pub part_balances: BTreeMap<String, PartBalance>,
    pub boundary_scope: &'static str,
    pub method: Method,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub profile: Option<super::Profile>,
    pub surfaces: BTreeMap<String, SurfaceResult>,
    /// Positive into the indicated network node.
    pub terminal_heat_w: BTreeMap<String, f64>,
    pub imbalance_w: f64,
    /// Exterior triangles omitted from the optical scene, including contacts.
    pub omitted_faces: BTreeMap<String, usize>,
    pub pairs: Vec<PairResult>,
    pub sampling: SamplingResult,
    pub diagnostic: String,
}

impl RadiationReport {
    /// Independently tallied powers must close as well as the nodal equations.
    /// A large number of small residuals could otherwise pass the nodal test
    /// while exceeding a specified heat budget on one part.
    pub(super) fn check_balances(&self, state: &State, opt: &Options) -> Result<()> {
        let check = |name: &str, mismatch: f64, scale: f64| -> Result<()> {
            let allowed = opt.heat_tolerance_w + opt.relative_heat_tolerance * scale;
            ensure!(
                mismatch.abs() <= allowed,
                "{name} heat imbalance {mismatch:.4e} W exceeds {allowed:.4e} W. Check boundary powers and tighten the linear or network tolerance"
            );
            Ok(())
        };
        for (name, b) in &self.part_balances {
            let scale = b
                .radiation_w
                .abs()
                .max(b.contact_w.abs())
                .max(b.distributed_w.abs())
                .max(b.clamp_w.abs());
            check(name, b.imbalance_w, scale)?;
        }
        let optical = self
            .surfaces
            .values()
            .map(|s| s.heating_w + s.cooling_w)
            .chain(self.terminal_heat_w.values().map(|q| q.abs()))
            .fold(0., f64::max);
        check("optical exchange", self.imbalance_w, optical)?;
        let mut network = 0.0_f64;
        for (name, node) in &state.solution.nodes {
            let scale = node.applied_w.abs().max(node.removed_w.abs());
            check(name, node.residual_w, scale)?;
            network = network.max(scale);
        }
        check("thermal network", state.solution.imbalance_w, network)
    }
}

#[derive(Debug, Default, Serialize)]
pub struct SurfaceResult {
    pub area_m2: f64,
    pub triangles: usize,
    pub mean_k: f64,
    pub minimum_k: f64,
    pub maximum_k: f64,
    /// Spatial standard deviation over the surface, distinct from sampling error.
    pub standard_deviation_k: f64,
    /// Gross exchange powers estimated with the reciprocal sample weights.
    pub absorbed_w: f64,
    pub emitted_w: f64,
    /// Independent integral of εσT⁴, including all emitted directions.
    pub integrated_emission_w: f64,
    pub net_w: f64,
    pub heating_w: f64,
    pub cooling_w: f64,
    pub heating_centroid_m: Option<[f64; 3]>,
    pub cooling_centroid_m: Option<[f64; 3]>,
    /// Same order as the final surface patch, positive into the solid.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub flux_w_m2: Vec<f64>,
}

#[derive(Debug, Serialize)]
pub struct PairResult {
    pub from: String,
    pub to: String,
    pub forward_m2: f64,
    pub reverse_m2: Option<f64>,
    pub forward_se_m2: Option<f64>,
    pub reverse_se_m2: Option<f64>,
    pub unseen_regions: usize,
    pub unseen_region_upper_95_w: f64,
    pub exchange_m2: f64,
    pub positive_histories: usize,
    pub effective_histories: f64,
    pub exchange_se_m2: Option<f64>,
    pub unseen_upper_95_w: Option<f64>,
}

#[derive(Debug, Default, Serialize)]
pub struct SamplingResult {
    pub rays_per_side: usize,
    /// Seed of the final production estimate, including any budget increases.
    pub production_seed: Option<u64>,
    pub batches: usize,
    pub histories: usize,
    pub total_histories: usize,
    pub reused_histories: usize,
    pub deposits: usize,
    pub merged_returns: usize,
    pub hits: u64,
    pub guided: u64,
    pub guided_origins: u64,
    pub stratified_window: bool,
    pub max_temperature_se_k: Option<f64>,
    /// Largest absolute signed jackknife bias estimate over the nodes and fields.
    pub max_temperature_bias_k: Option<f64>,
    pub limiting_temperature: Option<String>,
    pub max_heat_se_w: Option<f64>,
    pub max_heat_bias_w: Option<f64>,
    pub limiting_heat: Option<String>,
    pub node_temperature_se_k: BTreeMap<String, f64>,
    pub node_temperature_bias_k: BTreeMap<String, f64>,
    pub node_load_se_w: BTreeMap<String, f64>,
    pub node_load_bias_w: BTreeMap<String, f64>,
    pub node_removed_se_w: BTreeMap<String, f64>,
    pub node_removed_bias_w: BTreeMap<String, f64>,
    pub contact_heat_se_w: BTreeMap<String, f64>,
    pub contact_heat_bias_w: BTreeMap<String, f64>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub field_se_k: BTreeMap<String, Vec<f64>>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub field_bias_k: BTreeMap<String, Vec<f64>>,
    pub surface_heat_se_w: BTreeMap<String, f64>,
    pub surface_heat_bias_w: BTreeMap<String, f64>,
    pub undersampled_heat_w: BTreeMap<String, f64>,
    pub unresolved_bound_w: f64,
    pub temperature_ceiling_k: f64,
    pub unseen_region_upper_95_w: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub validation_failure: Option<String>,
    pub unseen_upper_95_w: f64,
    pub validation_solves: usize,
    pub pilot_histories: usize,
    pub attempts: usize,
}

impl Data {
    pub(super) fn temperature(
        &self,
        meshes: &[Mesh],
        state: &State,
        i: usize,
        f: u32,
        uv: [f64; 2],
    ) -> f64 {
        if let Some(s) = self.cat.skin(i) {
            trace(
                &state.temperature[s.mesh],
                s.triangles(meshes)[f as usize],
                bary(uv),
            )
        } else {
            state.solution.nodes[self.cat.nodes[i].as_ref().unwrap()].temperature_k
        }
    }

    /// Each endpoint receives a signed load. When endpoints share a surface,
    /// both contributions still matter for the distribution and centroid.
    fn visit(
        &self,
        meshes: &[Mesh],
        state: &State,
        old: Option<&State>,
        mut add: impl FnMut(Load),
    ) {
        for (index, b) in self.blocks.iter().enumerate() {
            let i = b.source;
            for p in &b.samples {
                let j = p.target as usize;
                let temps = |s| {
                    (
                        self.temperature(meshes, s, i, p.a, p.origin),
                        self.temperature(meshes, s, j, p.b, p.hit),
                    )
                };
                let (a, c) = temps(state);
                let flow = |(x, y)| p.weight * slope(x, y) * (x - y);
                let q = flow((a, c));
                let (delta, da, dc) = old.map_or((0., 0., 0.), |s| {
                    let (u, v) = temps(s);
                    (
                        (q - flow((u, v))).abs(),
                        flow((a, u)).abs(),
                        flow((c, v)).abs(),
                    )
                });
                let aa = SIGMA * p.weight * a.powi(4);
                let bb = SIGMA * p.weight * c.powi(4);
                add(Load {
                    block: index,
                    history: p.history,
                    side: i,
                    face: p.a as usize,
                    uv: p.origin,
                    net: -q,
                    delta,
                    incoming_change: dc,
                    outgoing_change: da,
                    incoming: bb,
                    outgoing: aa,
                });
                add(Load {
                    block: index,
                    history: p.history,
                    side: j,
                    face: p.b as usize,
                    uv: p.hit,
                    net: q,
                    delta,
                    incoming_change: da,
                    outgoing_change: dc,
                    incoming: aa,
                    outgoing: bb,
                });
            }
        }
    }

    // Store only point loads from the independent coarse solve. Their
    // magnitudes guide all local bisections. Production batches determine
    // thermal convergence, never which individual regions to mark.
    pub(super) fn pilot_points(&self, meshes: &[Mesh], state: &State) -> Pilot {
        let mut rows = vec![vec![]; self.cat.skins.len()];
        self.visit(meshes, state, None, |p| {
            if self.cat.skin(p.side).is_some() {
                rows[p.side - 1].push(PilotPoint {
                    face: p.face as u32,
                    uv: p.uv,
                    net: p.net,
                });
            }
        });
        rows
    }

    pub(in super::super) fn compare(
        &mut self,
        meshes: &[Mesh],
        state: &State,
        old: Option<&State>,
        change: Option<&mut Change>,
        opt: &Options,
    ) -> Result<()> {
        let mut support = self.coverage.local(&self.cat, meshes);
        self.marked = meshes
            .iter()
            .map(|m| vec![false; m.vertices_m.len()])
            .collect();
        let mut local: Vec<_> = self
            .cat
            .skins
            .iter()
            .map(|s| vec![[0.; 4]; s.triangles(meshes).len()])
            .collect();
        let mut changes = vec![SurfaceChange::default(); self.cat.skins.len()];
        if let Some(pilot) = &self.pilot {
            for (row, points) in local.iter_mut().zip(pilot) {
                for p in points {
                    score_load(&mut row[p.face as usize], p.net, p.uv);
                }
            }
        }
        self.visit(meshes, state, old, |p| {
            if self.cat.skin(p.side).is_none() {
                return;
            }
            let i = p.side - 1;
            if let Some(cells) = support.get_mut(i) {
                if p.net != 0. && !cells.is_empty() {
                    cells[p.face].observe(p.block, p.history, p.net.abs());
                }
            }
            let c = &mut changes[i];
            c.delta += p.delta;
            c.absolute += p.net.abs();
            c.incoming += p.incoming;
            c.outgoing += p.outgoing;
            c.incoming_change += p.incoming_change;
            c.outgoing_change += p.outgoing_change;
            if self.plane.is_some() {
                score_load(&mut local[i][p.face], p.net, p.uv);
            }
        });
        self.coverage.assess(&self.cat, support, opt);
        let mut change = change;
        for (i, s) in self.cat.skins.iter().enumerate() {
            let v = &changes[i];
            ensure!(
                v.absolute.is_finite()
                    && v.delta.is_finite()
                    && v.incoming.is_finite()
                    && v.outgoing.is_finite(),
                "nonfinite optical heat"
            );
            if let Some(c) = change.as_deref_mut() {
                let name = &self.cat.names[i + 1];
                c.redistributed_w = c.redistributed_w.max(v.delta);
                c.power(opt, "radiation redistribution", name, v.delta, v.absolute);
                c.power(
                    opt,
                    "absorbed radiation",
                    name,
                    v.incoming_change,
                    v.incoming,
                );
                c.power(
                    opt,
                    "emitted radiation",
                    name,
                    v.outgoing_change,
                    v.outgoing,
                );
            }
            let score = |x: &[f64; 4]| x[0].abs().max(x[1].abs()).max(x[2].abs()) + 0.05 * x[3];
            let peak = local[i].iter().map(score).fold(0., f64::max);
            for (tri, x) in s.triangles(meshes).iter().zip(&local[i]) {
                if score(x) >= 0.1 * peak {
                    for &v in tri {
                        self.marked[s.mesh][v] = true;
                    }
                }
            }
        }
        Ok(())
    }

    pub(in super::super) fn lacks_support(&self) -> bool {
        self.coverage.retry
    }

    pub(super) fn report(
        &self,
        meshes: &[Mesh],
        state: &State,
        include: bool,
    ) -> Result<RadiationReport> {
        let mut parts = Vec::new();
        let mut budgets = state.budgets.clone();
        let clamped = meshes
            .iter()
            .map(|m| {
                let mut held = vec![false; m.vertices_m.len()];
                for p in &m.ports {
                    for &j in &p.vertices {
                        held[j] = true;
                    }
                }
                held
            })
            .collect::<Vec<_>>();
        let mut moments = vec![[[0.; 3]; 2]; self.cat.skins.len()];
        let mut terminal_heat_w = BTreeMap::new();
        for s in &self.cat.skins {
            let faces = s.triangles(meshes);
            let mut r = SurfaceResult {
                triangles: faces.len(),
                area_m2: s.area,
                ..Default::default()
            };
            let t = &state.temperature[s.mesh];
            let reference = t[faces[0][0]];
            r.minimum_k = reference;
            let (mut area, mut moment, mut second) = (0., 0., 0.);
            for &tri in faces {
                let [a, b, c] = tri.map(|v| nalgebra::Vector3::from(meshes[s.mesh].vertices_m[v]));
                let ar = 0.5 * (b - a).cross(&(c - a)).norm();
                area += ar;
                let dt = tri.map(|j| {
                    r.minimum_k = r.minimum_k.min(t[j]);
                    r.maximum_k = r.maximum_k.max(t[j]);
                    t[j] - reference
                });
                let sum = dt.iter().sum::<f64>();
                moment += ar * sum / 3.;
                second += ar * (sum * sum + dt.iter().map(|x| x * x).sum::<f64>()) / 12.;
                for (u, w) in NONLINEAR {
                    r.integrated_emission_w +=
                        SIGMA * s.emissivity * w * ar * trace(t, tri, u).powi(4);
                }
                if include {
                    r.flux_w_m2.push(0.);
                }
            }
            ensure!(
                (area - s.area).abs() < 1e-8 * s.area,
                "radiation area changed under refinement"
            );
            r.mean_k = reference + moment / area;
            r.standard_deviation_k = (second / area - (moment / area).powi(2)).max(0.).sqrt();
            parts.push(r);
        }
        self.visit(meshes, state, None, |p| {
            if let Some(s) = self.cat.skin(p.side) {
                let i = p.side - 1;
                let r = &mut parts[i];
                let tri = s.triangles(meshes)[p.face];
                let budget = &mut budgets[s.mesh];
                budget.radiation_w += p.net;
                for (j, u) in tri.into_iter().zip(bary(p.uv)) {
                    if clamped[s.mesh][j] {
                        budget.clamp_w -= u * p.net;
                    }
                }
                let [a, b, c] = tri.map(|v| nalgebra::Vector3::from(meshes[s.mesh].vertices_m[v]));
                let pos = a + p.uv[0] * (b - a) + p.uv[1] * (c - a);
                r.net_w += p.net;
                r.absorbed_w += p.incoming;
                r.emitted_w += p.outgoing;
                r.heating_w += p.net.max(0.);
                r.cooling_w += (-p.net).max(0.);
                for k in 0..3 {
                    moments[i][usize::from(p.net < 0.)][k] += p.net.abs() * pos[k];
                }
                if include {
                    r.flux_w_m2[p.face] += p.net;
                }
            } else {
                *terminal_heat_w
                    .entry(self.cat.nodes[p.side].as_ref().unwrap().clone())
                    .or_insert(0.) += p.net;
            }
        });
        let mut surfaces = BTreeMap::new();
        let mut imbalance_w = terminal_heat_w.values().sum::<f64>();
        for (i, mut r) in parts.into_iter().enumerate() {
            let s = &self.cat.skins[i];
            let center = |j: usize, q: f64| (q > 0.).then(|| moments[i][j].map(|v| v / q));
            r.heating_centroid_m = center(0, r.heating_w);
            r.cooling_centroid_m = center(1, r.cooling_w);
            for (q, tri) in r.flux_w_m2.iter_mut().zip(s.triangles(meshes)) {
                let [a, b, c] = tri.map(|v| nalgebra::Vector3::from(meshes[s.mesh].vertices_m[v]));
                *q /= 0.5 * (b - a).cross(&(c - a)).norm();
            }
            imbalance_w += r.net_w;
            surfaces.insert(self.cat.names[i + 1].clone(), r);
        }
        ensure!(imbalance_w.is_finite(), "invalid optical balance");
        let mut part_balances = BTreeMap::new();
        for (mesh, mut b) in meshes.iter().zip(budgets) {
            b.imbalance_w = b.radiation_w + b.contact_w + b.distributed_w + b.clamp_w;
            ensure!(
                b.imbalance_w.is_finite(),
                "nonfinite part balance on {}",
                mesh.name
            );
            part_balances.insert(mesh.name.clone(), b);
        }
        Ok(RadiationReport {
            part_balances,
            boundary_scope:"Only exchanges involving a mesh surface or finite body are included. Prescribed black surroundings do not exchange with one another.",
            profile: None,
            method: if self.plane.is_some() {
                Method::Quadrature
            } else {
                Method::Rays
            },
            surfaces,
            terminal_heat_w,
            imbalance_w,
            omitted_faces: self.cat.omitted.clone(),
            pairs: Vec::new(),
            sampling: SamplingResult::default(),
            diagnostic: String::new(),
        })
    }
}

#[derive(Clone, Default)]
struct SurfaceChange {
    delta: f64,
    absolute: f64,
    incoming: f64,
    outgoing: f64,
    incoming_change: f64,
    outgoing_change: f64,
}

pub(super) type Pilot = Vec<Vec<PilotPoint>>;
#[derive(Clone)]
pub(super) struct PilotPoint {
    pub face: u32,
    pub uv: [f64; 2],
    net: f64,
}

fn score_load(x: &mut [f64; 4], net: f64, uv: [f64; 2]) {
    // Residual of each virtual edge-midpoint load against a uniform
    // distribution of the same watts. The midpoint basis on a split
    // triangle is 2 min(λᵢ,λⱼ) and has area mean 1/3.
    x[3] += net.abs();
    let u = bary(uv);
    for k in 0..3 {
        x[k] += net * (2. * u[k].min(u[(k + 1) % 3]) - 1. / 3.);
    }
}

struct Load {
    incoming_change: f64,
    outgoing_change: f64,
    block: usize,
    history: u32,
    side: usize,
    face: usize,
    uv: [f64; 2],
    net: f64,
    delta: f64,
    incoming: f64,
    outgoing: f64,
}

pub(super) fn reason_text(reason: StopReason) -> &'static str {
    match reason {
        StopReason::Converged => "All requested spatial and optical checks passed.",
        StopReason::MaxLevels => {
            "Increase max_levels or resolve steep gradients in the input mesh."
        }
        StopReason::MaxTetrahedra => "Increase max_tetrahedra or improve the input mesh.",
        StopReason::MaxDeposits => "Raise max_deposits or reduce the optical scene.",
        StopReason::MaxRays => "Increase max_rays. Inspect the limiting uncertainty.",
        StopReason::InsufficientCoverage => {
            "Too few independent histories. Improve guidance or increase max_rays."
        }
        StopReason::Truncation => "Increase max_bounces or lower min_weight.",
        StopReason::UnresolvedRadiation => {
            "Inspect unobserved pairs, improve guidance or increase max_rays."
        }
    }
}
