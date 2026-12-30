//! Radiation at local surface temperatures with conduction and thermal contacts.
//!
//! Use [`Study::run`] for one calculation. Use [`Study::prepare`] and
//! [`Prepared::run`] to compare thermal cases with the same optical geometry.
use super::{Contact, Mesh, Options, Study as Thermal};
use crate::{
    rays::{ApertureSampling, Geometry},
    Network,
};
use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};
use std::path::Path;

mod kernel;
mod optics;
#[cfg(test)]
pub(crate) use optics::reciprocal;
mod planar;
mod profile;
pub use profile::Profile;
pub(super) use profile::Timers;
mod results;
mod solve;
mod transfer;
mod uncertainty;
pub(super) use kernel::Kernel;
pub(super) use optics::{Data, View};
pub use results::*;

/// A thermal network, volume meshes and a radiation model.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Study {
    pub network: Network,
    pub meshes: Vec<Mesh>,
    #[serde(default)]
    pub contacts: Vec<Contact>,
    #[serde(default)]
    pub options: Options,
    pub radiation: Radiation,
}

/// Optical surfaces, surroundings and sampling settings.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Radiation {
    /// A black background for rays that leave the scene. Without it, the scene must be closed.
    pub environment: Option<Environment>,
    /// Fixed black surroundings. Exchange between these is excluded.
    #[serde(default)]
    pub reservoirs: Vec<Reservoir>,
    /// Finite isothermal surfaces, emitting on both sides.
    #[serde(default)]
    pub bodies: Vec<Body>,
    pub surfaces: Vec<Surface>,
    #[serde(default)]
    pub sampling: Sampling,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Environment {
    pub node: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reservoir {
    pub node: String,
    pub geometry: Geometry,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Body {
    pub node: String,
    pub geometry: Geometry,
    pub emissivity: f64,
    #[serde(default)]
    pub specular: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub mesh: String,
    pub patch: String,
    pub emissivity: f64,
    #[serde(default)]
    pub specular: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    Auto,
    Quadrature,
    Rays,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Sampling {
    pub method: Method,
    /// Include the elapsed time for each part of the calculation.
    pub profile: bool,
    /// Initial number of histories for each emitting side.
    pub rays: usize,
    /// Limit on histories per side for one estimate. The default is four times `rays`.
    pub max_rays: Option<usize>,
    pub batches: usize,
    pub seed: u64,
    pub max_deposits: usize,
    /// Keep the first absorption per target, then sample repeated returns by weight.
    pub compact_reflections: bool,
    pub max_bounces: usize,
    pub min_weight: f64,
    pub epsilon_m: f64,
    pub aperture_sampling: ApertureSampling,
    /// Limit on both jackknife standard error and absolute estimated bias.
    pub temperature_se_k: Option<f64>,
    /// Applied separately to each heat output, including stage loads.
    pub heat_se_w: Option<f64>,
    pub min_positive_histories: usize,
    /// Upper temperature in K for the limit on heat from unobserved paths.
    /// Include the hot surroundings in this limit.
    pub temperature_ceiling_k: Option<f64>,
}

impl Default for Sampling {
    fn default() -> Self {
        Self {
            method: Method::Auto,
            profile: false,
            rays: 100_000,
            max_rays: None,
            batches: 8,
            seed: 0,
            max_deposits: 4_000_000,
            compact_reflections: true,
            max_bounces: 256,
            min_weight: 1e-8,
            epsilon_m: 1e-10,
            aperture_sampling: ApertureSampling::default(),
            temperature_se_k: None,
            heat_se_w: None,
            min_positive_histories: 8,
            temperature_ceiling_k: None,
        }
    }
}

impl Study {
    /// Calculate the temperatures and heat flows. Call [`Report::require_converged`] before you use the result.
    pub fn run(&self) -> Result<Report> {
        self.run_in(Path::new("."))
    }
    /// Calculate the result with STL paths relative to `base`.
    pub fn run_in(&self, base: &Path) -> Result<Report> {
        let p = self.prepare_in(base)?;
        solve::run(&p.thermal, &p.rad, &p.cat, &p.scene, None)
    }
    /// Fix geometry and finishes for repeated thermal load cases.
    pub fn prepare(&self) -> Result<Prepared> {
        self.prepare_in(Path::new("."))
    }
    /// Prepare a comparison with STL paths relative to `base`.
    pub fn prepare_in(&self, base: &Path) -> Result<Prepared> {
        let mut model = Thermal {
            network: self.network.clone(),
            meshes: self.meshes.clone(),
            contacts: self.contacts.clone(),
            options: self.options.clone(),
        };
        model.validate(true)?;
        let rad = &self.radiation;
        ensure!(
            !rad.surfaces.is_empty(),
            "supply at least one radiating mesh surface"
        );
        let (cat, scene) = optics::Catalog::build(&mut model, rad, base)?;
        Ok(Prepared {
            thermal: model,
            rad: rad.clone(),
            cat,
            scene,
            cache: solve::Cache::default(),
        })
    }
}

/// A change to the network or the material of one or more parts.
/// Each case starts with the original study.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Case {
    pub network: Option<Network>,
    pub materials: std::collections::BTreeMap<String, crate::Material>,
}

/// A fixed optical scene for different thermal cases.
/// If the geometry or surface finish changes, prepare a new study.
pub struct Prepared {
    thermal: Thermal,
    rad: Radiation,
    cat: optics::Catalog,
    scene: crate::rays::spatial::Scene,
    cache: solve::Cache,
}
impl Prepared {
    /// For numeric thermal changes only. All names, connections, surfaces
    /// and the mesh geometry remain fixed. Retry decisions must be local
    /// to the sample, even when two samples use the same ray histories.
    pub(crate) fn run_sample(
        &mut self,
        network: Network,
        contacts: Vec<Contact>,
        materials: Vec<crate::Material>,
    ) -> Result<Report> {
        ensure!(
            materials.len() == self.thermal.meshes.len(),
            "expected one material per mesh"
        );
        self.thermal.network = network;
        self.thermal.contacts = contacts;
        for (mesh, material) in self.thermal.meshes.iter_mut().zip(materials) {
            mesh.material = material;
        }
        self.cache.restart_each_case = true;
        solve::run(
            &self.thermal,
            &self.rad,
            &self.cat,
            &self.scene,
            Some(&mut self.cache),
        )
    }

    /// Calculate one thermal case with the prepared optical scene.
    pub fn run(&mut self, case: &Case) -> Result<Report> {
        use anyhow::Context;
        let mut thermal = self.thermal.clone();
        if let Some(network) = &case.network {
            thermal.network = network.clone();
            for (i, node) in self.cat.nodes.iter().enumerate() {
                if let Some(node) = node {
                    let n = network
                        .nodes
                        .iter()
                        .find(|n| &n.name == node)
                        .with_context(|| format!("missing radiation terminal '{node}' in case"))?;
                    if i == 0
                        || (self.cat.skins.len() + 1..=self.cat.skins.len() + self.cat.boundaries)
                            .contains(&i)
                    {
                        ensure!(
                            n.fixed_k.is_some(),
                            "black reservoir '{node}' needs fixed_k"
                        );
                    }
                }
            }
        }
        for (name, law) in &case.materials {
            let m = thermal
                .meshes
                .iter_mut()
                .find(|m| &m.name == name)
                .with_context(|| format!("unknown mesh '{name}' in case material override"))?;
            m.material = law.clone();
        }
        solve::run(
            &thermal,
            &self.rad,
            &self.cat,
            &self.scene,
            Some(&mut self.cache),
        )
    }
}
