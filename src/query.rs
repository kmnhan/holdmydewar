//! Inputs shared by individual calculations and parameter studies.
use crate::{nonnegative, sum::CompensatedSum, Material, Network, Solution, SolverOptions};
use anyhow::{ensure, Context, Result};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Transient {
    pub network: Network,
    pub dt_s: f64,
    pub steps: usize,
    #[serde(default)]
    pub options: Option<SolverOptions>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FieldQuery {
    pub mesh: crate::mesh::Mesh,
    pub port_k: std::collections::BTreeMap<String, f64>,
    pub patch_w: Option<std::collections::BTreeMap<String, f64>>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MaterialQuery {
    pub material: crate::Material,
    pub temperatures_k: Vec<f64>,
    pub reference_k: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct MaterialPoint {
    pub temperature_k: f64,
    pub k_w_mk: f64,
    pub integral_w_m: f64,
}

impl MaterialQuery {
    /// Return conductivity and signed integrals in the order of the input temperatures.
    pub fn sample(&self) -> Result<Vec<MaterialPoint>> {
        let first = *self
            .temperatures_k
            .first()
            .context("temperatures_k is empty")?;
        let anchor = self.reference_k.unwrap_or(first);
        let m = &self.material;
        m.validate()?;
        m.check_temperature(anchor)?;
        let mut points = Vec::with_capacity(self.temperatures_k.len());
        for &temperature_k in &self.temperatures_k {
            m.check_temperature(temperature_k)?;
            let k_w_mk = m.k(temperature_k);
            nonnegative("conductivity", k_w_mk)?;
            points.push(MaterialPoint {
                temperature_k,
                k_w_mk,
                integral_w_m: 0.,
            });
        }
        if matches!(m, Material::Table { .. }) && points.len() > 1 {
            // Traverse each interval only once. Start at the reference in
            // both directions so small intervals never subtract two large
            // cumulative integrals. Sorting references preserves input order.
            let mut sorted: Vec<_> = points.iter_mut().collect();
            sorted.sort_unstable_by(|a, b| a.temperature_k.total_cmp(&b.temperature_k));
            let split = sorted.partition_point(|p| p.temperature_k < anchor);
            let (below, above) = sorted.split_at_mut(split);
            below.reverse();
            for side in [below, above] {
                let mut integral = CompensatedSum::default();
                let mut previous = anchor;
                for p in side {
                    integral.add(m.integrate(previous, p.temperature_k));
                    p.integral_w_m = integral.total();
                    previous = p.temperature_k;
                }
            }
        } else {
            for p in &mut points {
                p.integral_w_m = m.integrate(anchor, p.temperature_k);
            }
        }
        ensure!(
            points.iter().all(|p| p.integral_w_m.is_finite()),
            "nonfinite conductivity integral"
        );
        Ok(points)
    }
}

impl Transient {
    /// Return one solution at the end of each time step.
    pub fn run(&self) -> Result<Vec<Solution>> {
        self.run_where(|_| true)
    }

    pub(crate) fn run_where(&self, keep: impl FnMut(usize) -> bool) -> Result<Vec<Solution>> {
        let options = self.options.or(self.network.options).unwrap_or_default();
        self.network
            .compile()?
            .transient_where(self.dt_s, self.steps, options, keep)
    }
}

impl FieldQuery {
    /// Calculate vertex temperatures and heat flux in each element.
    pub fn run(&self) -> Result<crate::mesh::Field> {
        match &self.patch_w {
            Some(power) => self.mesh.field_with_loads(&self.port_k, power),
            None => self.mesh.field(&self.port_k),
        }
    }
}
