//! Calculate local heat flow through thermal joints.
//!
//! Connect a contact patch to a network node or to a second surface.
//! Use [`Study::run`] to refine the mesh. Before you use the result,
//! call [`Report::require_converged`] to confirm convergence.
use super::{basis, Mesh};
use crate::{nonnegative, positive, ContactTemperature, Network, Solution};
use anyhow::{ensure, Context, Result};
use nalgebra::Vector3;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

mod assembly;
pub mod coupled;
mod interface;
mod refine;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub mesh: String,
    pub patch: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
pub enum Target {
    Surface(Surface),
    Node { node: String },
}

/// A joint between a mesh surface and a second surface or isothermal node.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Contact {
    pub name: String,
    pub from: Surface,
    pub to: Target,
    /// Differential contact conductance per unit area at the reference temperature.
    pub h_w_m2k: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<ContactTemperature>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Refinement {
    /// Refine cells at the contacts and conform the surrounding mesh.
    Contact,
    /// Refine every cell, including those well away from the contacts.
    Uniform,
}

/// Mesh refinement limits and tolerances for temperature and power.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    pub temperature_tolerance_k: f64,
    pub heat_tolerance_w: f64,
    pub relative_heat_tolerance: f64,
    /// Number of consecutive passes required after the initial mesh.
    pub required_passes: usize,
    /// Includes the input mesh.
    pub max_levels: usize,
    /// Maximum total number of cells across all parts at a level.
    pub max_tetrahedra: usize,
    pub refinement: Refinement,
    pub max_material_iterations: usize,
    /// Retain the final mesh, its vertex temperatures and element fluxes.
    pub include_fields: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            temperature_tolerance_k: 1e-3,
            heat_tolerance_w: 1e-6,
            relative_heat_tolerance: 1e-3,
            required_passes: 2,
            max_levels: 5,
            max_tetrahedra: 500_000,
            refinement: Refinement::Contact,
            max_material_iterations: 60,
            include_fields: false,
        }
    }
}

/// A network and one or more meshed parts with thermal joints.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Study {
    /// External thermal circuit. Do not also insert the meshes as reduced solids.
    pub network: Network,
    pub meshes: Vec<Mesh>,
    pub contacts: Vec<Contact>,
    #[serde(default)]
    pub options: Options,
}

/// Heat flow, area mean temperatures and flux limits for one joint.
#[derive(Clone, Debug, Serialize)]
pub struct ContactResult {
    pub area_m2: f64,
    pub triangles: usize,
    /// Positive from the named source surface toward the target.
    pub heat_w: f64,
    /// Nonnegative integrals in each direction. Their difference is heat_w.
    pub forward_w: f64,
    pub reverse_w: f64,
    pub from_mean_k: f64,
    pub to_mean_k: f64,
    pub minimum_flux_w_m2: f64,
    pub maximum_flux_w_m2: f64,
}

/// Volume and temperatures of a part on the last mesh.
#[derive(Debug, Serialize)]
pub struct PartResult {
    pub minimum_k: f64,
    pub maximum_k: f64,
    pub minimum_at_m: [f64; 3],
    pub maximum_at_m: [f64; 3],
    pub volume_mean_k: f64,
    pub volume_m3: f64,
}

#[derive(Debug, Serialize)]
pub struct PartField {
    pub mesh: Mesh,
    pub temperature_k: Vec<f64>,
    pub heat_flux_w_m2: Vec<[f64; 3]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum StopReason {
    Converged,
    MaxLevels,
    MaxTetrahedra,
    MaxRays,
    MaxDeposits,
    Truncation,
    InsufficientCoverage,
    UnresolvedRadiation,
}

#[derive(Debug, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Location {
    Node {
        name: String,
    },
    Vertex {
        mesh: String,
        index: usize,
        position_m: [f64; 3],
    },
}

#[derive(Debug, Serialize)]
pub struct PowerLimit {
    pub quantity: &'static str,
    pub name: String,
    pub change_w: f64,
    pub tolerance_w: f64,
}

#[derive(Debug, Serialize, Default)]
pub struct Change {
    /// Maximum over all circuit nodes and old and newly inserted vertices.
    pub temperature_k: f64,
    pub temperature_at: Option<Location>,
    /// Largest absolute change among powers. Each has its own relative test.
    pub heat_w: f64,
    /// Largest integral of the absolute local flux change on a single joint.
    pub redistributed_w: f64,
    /// Largest change divided by that quantity's absolute + relative tolerance.
    pub heat_ratio: f64,
    pub limiting_heat: Option<PowerLimit>,
}

#[derive(Debug, Serialize)]
pub struct Level {
    /// How this level was reached. None identifies the input mesh.
    pub refinement: Option<Refinement>,
    pub vertices: usize,
    pub tetrahedra: usize,
    pub contact_triangles: usize,
    pub temperatures_k: BTreeMap<String, f64>,
    pub contact_heat_w: BTreeMap<String, f64>,
    pub max_relative_residual: f64,
    pub field_residual_w: f64,
    pub max_residual_w: f64,
    pub imbalance_w: f64,
    pub material_iterations: usize,
    pub bound_violation_k: f64,
    pub change: Option<Change>,
    pub consecutive_passes: usize,
}

/// Temperatures, joint powers and mesh convergence history.
#[derive(Debug, Serialize)]
pub struct Report {
    pub converged: bool,
    pub stop_reason: StopReason,
    pub levels: Vec<Level>,
    pub solution: Solution,
    pub contacts: BTreeMap<String, ContactResult>,
    pub parts: BTreeMap<String, PartResult>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub fields: BTreeMap<String, PartField>,
}

impl Report {
    /// Return an error if the mesh does not meet the convergence criteria.
    pub fn require_converged(&self) -> Result<&Self> {
        ensure!(self.converged,
            "contact refinement stopped at {:?} after {} levels. Inspect changes and bounds, then increase the budget or improve the mesh",
            self.stop_reason, self.levels.len());
        Ok(self)
    }
}

struct State {
    budgets: Vec<coupled::PartBalance>,
    solution: Solution,
    contacts: BTreeMap<String, ContactResult>,
    // Vertex values per solid. While refining, prolongate to the next grid.
    temperature: Vec<Vec<f64>>,
    material_iterations: usize,
    max_relative_residual: f64,
    field_residual_w: f64,
    redistribution: BTreeMap<String, (f64, f64)>,
    bound_violation_k: f64,
}

impl Change {
    fn power(
        &mut self,
        options: &Options,
        quantity: &'static str,
        name: &str,
        difference: f64,
        scale: f64,
    ) {
        let allowed = options.heat_tolerance_w + options.relative_heat_tolerance * scale;
        let ratio = difference / allowed;
        if ratio > self.heat_ratio {
            self.heat_ratio = ratio;
            self.limiting_heat = Some(PowerLimit {
                quantity,
                name: name.to_string(),
                change_w: difference,
                tolerance_w: allowed,
            });
        }
    }
}

impl State {
    fn change(&self, old: &Self, options: &Options, meshes: &[Mesh]) -> Result<Change> {
        let mut result = Change::default();
        let mut powers = |quantity, name: &str, a: f64, b: f64| {
            let d = (a - b).abs();
            result.heat_w = result.heat_w.max(d);
            result.power(options, quantity, name, d, a.abs().max(b.abs()));
        };
        for (name, node) in &self.solution.nodes {
            let previous = &old.solution.nodes[name];
            powers("load", name, node.load_w, previous.load_w);
            powers("removed", name, node.removed_w, previous.removed_w);
        }
        for (name, link) in &self.solution.links {
            powers(
                "link",
                name,
                link.heat_w,
                old.solution.links.get(name).map_or(0., |l| l.heat_w),
            );
        }
        for (name, link) in &old.solution.links {
            if !self.solution.links.contains_key(name) {
                powers("link", name, 0., link.heat_w);
            }
        }
        for (name, c) in &self.contacts {
            let before = &old.contacts[name];
            ensure!(
                (c.area_m2 - before.area_m2).abs() <= 1e-8 * before.area_m2,
                "contact area changed during refinement of {name}"
            );
            powers("contact", name, c.heat_w, before.heat_w);
        }
        for (name, &(change, scale)) in &self.redistribution {
            result.redistributed_w = result.redistributed_w.max(change);
            result.power(options, "redistribution", name, change, scale);
        }
        for (name, node) in &self.solution.nodes {
            let diff = (node.temperature_k - old.solution.nodes[name].temperature_k).abs();
            if diff > result.temperature_k {
                result.temperature_k = diff;
                result.temperature_at = Some(Location::Node { name: name.clone() });
            }
        }
        for ((new, prior), mesh) in self.temperature.iter().zip(&old.temperature).zip(meshes) {
            debug_assert_eq!(new.len(), prior.len());
            let worst = new
                .iter()
                .zip(prior)
                .enumerate()
                .map(|(i, (x, y))| (i, (x - y).abs()))
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap();
            if worst.1 > result.temperature_k {
                result.temperature_k = worst.1;
                result.temperature_at = Some(Location::Vertex {
                    mesh: mesh.name.clone(),
                    index: worst.0,
                    position_m: mesh.vertices_m[worst.0],
                });
            }
        }
        Ok(result)
    }

    fn report(
        self,
        meshes: Vec<Mesh>,
        levels: Vec<Level>,
        stop_reason: StopReason,
        include: bool,
    ) -> Result<Report> {
        let mut parts = BTreeMap::new();
        let mut fields = BTreeMap::new();
        for (mesh, t) in meshes.into_iter().zip(self.temperature) {
            let mut volume = 0.;
            let mut sum = 0.;
            let mut fluxes = Vec::new();
            for (i, tet) in mesh.tetrahedra.iter().enumerate() {
                let (vol, grad) = basis(tet.map(|v| mesh.vertices_m[v]), i)?;
                volume += vol;
                sum += vol * tet.iter().map(|&v| 0.25 * t[v]).sum::<f64>();
                if include {
                    let mut flux = Vector3::zeros();
                    for j in 1..4 {
                        flux += mesh.material.integrate(t[tet[j]], t[tet[0]]) * grad[j];
                    }
                    ensure!(
                        flux.iter().all(|x| x.is_finite()),
                        "nonfinite heat flux in {}",
                        mesh.name
                    );
                    fluxes.push(flux.into());
                }
            }
            ensure!(
                (sum / volume).is_finite(),
                "nonfinite mean temperature in {}",
                mesh.name
            );
            let cold = (0..t.len()).min_by(|&i, &j| t[i].total_cmp(&t[j])).unwrap();
            let hot = (0..t.len()).max_by(|&i, &j| t[i].total_cmp(&t[j])).unwrap();
            parts.insert(
                mesh.name.clone(),
                PartResult {
                    minimum_k: t[cold],
                    maximum_k: t[hot],
                    minimum_at_m: mesh.vertices_m[cold],
                    maximum_at_m: mesh.vertices_m[hot],
                    volume_mean_k: sum / volume,
                    volume_m3: volume,
                },
            );
            if include {
                fields.insert(
                    mesh.name.clone(),
                    PartField {
                        mesh,
                        temperature_k: t,
                        heat_flux_w_m2: fluxes,
                    },
                );
            }
        }
        Ok(Report {
            converged: stop_reason == StopReason::Converged,
            stop_reason,
            levels,
            solution: self.solution,
            contacts: self.contacts,
            parts,
            fields,
        })
    }
}

struct Outcome {
    state: State,
    meshes: Vec<Mesh>,
    levels: Vec<Level>,
    reason: StopReason,
}

impl Outcome {
    fn report(self, include: bool) -> Result<Report> {
        self.state
            .report(self.meshes, self.levels, self.reason, include)
    }
}

impl Study {
    /// Refine the mesh until the temperatures and heat flows meet the tolerances.
    /// If refinement reaches a limit, the report contains the last solution with
    /// `converged = false`. A failure to solve the heat balance returns an error.
    pub fn run(&self) -> Result<Report> {
        self.validate(false)?;
        self.levels(None)?.report(self.options.include_fields)
    }

    fn validate(&self, radiation: bool) -> Result<()> {
        let opt = &self.options;
        positive("temperature_tolerance_k", opt.temperature_tolerance_k)?;
        positive("heat_tolerance_w", opt.heat_tolerance_w)?;
        nonnegative("relative_heat_tolerance", opt.relative_heat_tolerance)?;
        ensure!(
            opt.required_passes > 0 && opt.max_levels > 0 && opt.max_material_iterations > 0,
            "required_passes, max_levels and max_material_iterations must be positive"
        );
        ensure!(
            !self.meshes.is_empty() && (radiation || !self.contacts.is_empty()),
            "supply meshes and contacts"
        );
        ensure!(
            self.meshes
                .iter()
                .map(|m| m.tetrahedra.len())
                .sum::<usize>()
                <= opt.max_tetrahedra,
            "input exceeds max_tetrahedra"
        );
        Ok(())
    }

    fn levels(&self, mut optics: Option<&mut coupled::Data>) -> Result<Outcome> {
        let opt = &self.options;
        let mut meshes = self.meshes.clone();
        let mut previous: Option<State> = None;
        let mut levels = Vec::new();
        let mut passes = 0;
        let mut refinement = None;
        loop {
            if let Some(data) = optics.as_deref_mut() {
                data.prepare();
            }
            let mut state = assembly::solve(
                self,
                &meshes,
                previous.as_ref(),
                optics.as_deref().map(|d| d.view()),
            )
            .with_context(|| format!("contact level {}", levels.len() + 1))?;
            let mut change = previous
                .as_ref()
                .map(|p| state.change(p, opt, &meshes))
                .transpose()?;
            if let Some(data) = optics.as_deref_mut() {
                data.compare(&meshes, &state, previous.as_ref(), change.as_mut(), opt)?;
            }
            if change.as_ref().is_some_and(|c| {
                c.temperature_k <= opt.temperature_tolerance_k && c.heat_ratio <= 1.
            }) && state.bound_violation_k <= opt.temperature_tolerance_k
            {
                passes += 1;
            } else {
                passes = 0;
            }
            levels.push(Level {
                refinement,
                vertices: meshes.iter().map(|m| m.vertices_m.len()).sum(),
                tetrahedra: meshes.iter().map(|m| m.tetrahedra.len()).sum(),
                contact_triangles: state.contacts.values().map(|c| c.triangles).sum(),
                temperatures_k: state
                    .solution
                    .nodes
                    .iter()
                    .map(|(n, v)| (n.clone(), v.temperature_k))
                    .collect(),
                contact_heat_w: state
                    .contacts
                    .iter()
                    .map(|(n, c)| (n.clone(), c.heat_w))
                    .collect(),
                max_relative_residual: state.max_relative_residual,
                field_residual_w: state.field_residual_w,
                max_residual_w: state.solution.max_residual_w,
                imbalance_w: state.solution.imbalance_w,
                material_iterations: state.material_iterations,
                bound_violation_k: state.bound_violation_k,
                change,
                consecutive_passes: passes,
            });
            // A sequence refining only the skin can stagnate at an inaccurate
            // bulk solution. Always challenge the last pass on the whole mesh.
            let mode = if passes + 1 >= opt.required_passes {
                Refinement::Uniform
            } else {
                opt.refinement
            };
            let reason = if optics.as_ref().is_some_and(|d| d.lacks_support()) {
                StopReason::InsufficientCoverage
            } else if passes >= opt.required_passes {
                StopReason::Converged
            } else if levels.len() >= opt.max_levels {
                StopReason::MaxLevels
            } else {
                match refine::next(
                    &meshes,
                    self,
                    mode,
                    &mut state.temperature,
                    optics.as_deref_mut(),
                )? {
                    refine::Step::Ready(next) => {
                        meshes = next;
                        refinement = Some(mode);
                        previous = Some(state);
                        continue;
                    }
                    refine::Step::Limit(reason) => reason,
                }
            };
            return Ok(Outcome {
                state,
                meshes,
                levels,
                reason,
            });
        }
    }
}
