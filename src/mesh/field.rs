//! Recover the interior solution at prescribed or previously solved port temperatures.
use super::{basis, Mesh};
use crate::Material;
use anyhow::{ensure, Context, Result};
use nalgebra::Vector3;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::BTreeMap;

/// Temperatures at vertices, heat fluxes in elements and powers at terminals.
#[derive(Debug, Serialize)]
pub struct Field {
    /// One value per mesh vertex, in input order.
    pub temperature_k: Vec<f64>,
    /// Heat flux vector in W/m² for each tetrahedron, in model coordinates.
    pub heat_flux_w_m2: Vec<[f64; 3]>,
    /// Positive heat enters the part at this port.
    pub port_heat_w: BTreeMap<String, f64>,
    /// Temperature corresponding to each mean patch potential.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub patch_k: BTreeMap<String, f64>,
    /// Mean of the interpolated vertex temperatures, weighted by area or volume.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub patch_mean_k: BTreeMap<String, f64>,
    /// Volume average of the piecewise linear interpolant of vertex temperatures.
    pub volume_mean_k: f64,
    pub imbalance_w: f64,
    pub iterations: usize,
    pub relative_residual: f64,
}

impl Mesh {
    /// Calculate the field from all port temperatures and effective patch temperatures in K.
    pub fn field(&self, port_k: &BTreeMap<String, f64>) -> Result<Field> {
        self.field_impl(port_k, None)
    }

    /// Calculate the field from port temperatures in K and patch powers in W.
    ///
    /// For a mesh without ports, specify the effective temperature of the first
    /// patch and the powers of the other patches. The heat balance gives the
    /// power of the first patch.
    pub fn field_with_loads(
        &self,
        port_k: &BTreeMap<String, f64>,
        patch_w: &BTreeMap<String, f64>,
    ) -> Result<Field> {
        self.field_impl(port_k, Some(patch_w))
    }

    fn field_impl(
        &self,
        port_k: &BTreeMap<String, f64>,
        patch_w: Option<&BTreeMap<String, f64>>,
    ) -> Result<Field> {
        let op = self.assemble()?;
        let names = self.names();
        let given = if patch_w.is_some() {
            op.ports
        } else {
            names.len()
        };
        ensure!(
            port_k.len() == given,
            "expected {given} named terminal temperatures"
        );
        let t = names[..given]
            .iter()
            .map(|key| {
                port_k
                    .get(key)
                    .copied()
                    .with_context(|| format!("missing temperature for {key}"))
            })
            .collect::<Result<Vec<_>>>()?;
        let low = t.iter().copied().fold(f64::INFINITY, f64::min);
        let high = t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let potentials = t
            .iter()
            .map(|&v| self.material.integral(low, v))
            .collect::<Result<Vec<_>>>()?;
        let full = self.material.integral(low, high)?;
        ensure!(low == high || full > 0., "degenerate conductivity integral");
        let powers = if let Some(w) = patch_w {
            ensure!(
                w.len() == names.len() - given,
                "supply power for every independent patch"
            );
            names[given..]
                .iter()
                .map(|k| {
                    let q = *w
                        .get(k)
                        .with_context(|| format!("missing patch load for {k}"))?;
                    ensure!(q.is_finite(), "nonfinite patch load for {k}");
                    Ok(q)
                })
                .collect::<Result<Vec<_>>>()?
        } else if self.patches.is_empty() {
            vec![]
        } else {
            let reduction = self.reduce_with(&op)?;
            let relative = nalgebra::DVector::from_iterator(
                names.len() - 1,
                potentials[1..].iter().map(|u| u - potentials[0]),
            );
            let q = reduction.solid.matrix()? * relative;
            q.as_slice()[op.ports - 1..].to_vec()
        };
        let mut s = op.solve_loaded(
            &potentials[..op.ports],
            &powers,
            self.tolerance,
            self.max_iterations,
        )?;
        s.reactions.extend_from_slice(&powers);
        let imbalance_w = s.reactions.iter().sum::<f64>();
        let scale = s.reactions.iter().map(|w| w.abs()).fold(0., f64::max);
        ensure!(
            scale.is_finite() && imbalance_w.abs() <= scale * 1e-6,
            "reaction imbalance {imbalance_w} W, refine mesh or tighten tolerance"
        );
        let port_heat_w = names.into_iter().zip(s.reactions).collect();

        let range = Range::for_field(
            &self.material,
            low,
            high,
            full,
            &s.potential,
            !self.patches.is_empty(),
        )?;
        // Only the true isothermal terminal values are known at each vertex.
        // A numerical gauge used for a floating solid is a free vertex here.
        let dof_k = s
            .potential
            .par_iter()
            .enumerate()
            .map(|(i, &u)| {
                if !op.floating && i >= op.diag.len() {
                    return Ok(t[i - op.diag.len()]);
                }
                range
                    .invert(&self.material, u)
                    .with_context(|| format!("temperature at degree of freedom {i}"))
            })
            .collect::<Result<Vec<_>>>()?;
        let temperature_k = op.dof.iter().map(|&i| dof_k[i]).collect::<Vec<_>>();
        let mut patch_k = BTreeMap::new();
        let mut patch_mean_k = BTreeMap::new();
        for (i, (p, w)) in self.patches.iter().zip(&op.patches).enumerate() {
            let u = w.mean(&s.potential);
            if patch_w.is_none() {
                let target = potentials[self.ports.len() + i];
                ensure!(
                    (u - target).abs() <= 1e-6 * full,
                    "patch '{}' has an inconsistent mean potential. Check mesh conditioning and convergence",
                    p.node()
                );
            }
            patch_k.insert(p.node().to_owned(), range.invert(&self.material, u)?);
            patch_mean_k.insert(p.node().to_owned(), w.mean(&dof_k));
        }
        drop(dof_k);

        // Form differences before multiplying by basis gradients to avoid
        // cancellation in nearly isothermal tetrahedra.
        let mut heat_flux_w_m2 = Vec::with_capacity(self.tetrahedra.len());
        let mut weighted = 0.;
        for (number, tet) in self.tetrahedra.iter().enumerate() {
            let (volume, grad) = basis(tet.map(|v| self.vertices_m[v]), number)?;
            let u = tet.map(|v| s.potential[op.dof[v]]);
            let mut flux = Vector3::zeros();
            for j in 1..4 {
                flux += (u[0] - u[j]) * grad[j];
            }
            ensure!(
                flux.iter().all(|q| q.is_finite()),
                "nonfinite flux at element {number}"
            );
            heat_flux_w_m2.push(flux.into());
            weighted += volume * tet.iter().map(|&v| 0.25 * temperature_k[v]).sum::<f64>();
        }
        let volume_mean_k = weighted / op.volume;
        ensure!(volume_mean_k.is_finite(), "nonfinite mean temperature");
        Ok(Field {
            temperature_k,
            heat_flux_w_m2,
            port_heat_w,
            patch_mean_k,
            patch_k,
            volume_mean_k,
            imbalance_w,
            iterations: s.iterations,
            relative_residual: s.relative_residual,
        })
    }
}

// Temperature bracket and potential relative to the coldest specified
// terminal. A nonuniform patch or internal source can exceed both terminal
// extrema, so use the material domain to bracket the additional range.
struct Range {
    anchor: f64,
    a: f64,
    b: f64,
    lower: f64,
    upper: f64,
    slack: f64,
}

// Prolong a linear Kirchhoff element along an edge during refinement. The
// arithmetic temperature midpoint is wrong, for example, when k is linear in T.
pub(super) fn midpoint(material: &Material, a: f64, b: f64) -> Result<f64> {
    if a == b || matches!(material, Material::Constant { .. }) {
        return Ok(0.5 * a + 0.5 * b);
    }
    let (lo, hi) = (a.min(b), a.max(b));
    let full = material.integrate(lo, hi);
    Range::for_field(material, lo, hi, full, &[], false)?.invert(material, 0.5 * full)
}

impl Range {
    fn for_field(
        m: &Material,
        low: f64,
        high: f64,
        full: f64,
        field: &[f64],
        distributed: bool,
    ) -> Result<Self> {
        let mut a = low;
        let mut b = high;
        let mut lower = 0.;
        let mut upper = full;
        let slack = 1e-8 * field.iter().map(|v| v.abs()).fold(full, f64::max);
        if distributed {
            let (min, max) = m.limits();
            if field.iter().any(|&u| u < -slack) {
                a = min;
                lower = m.integral(low, a)?;
            }
            let peak = field.iter().copied().fold(full, f64::max);
            if peak > full + slack {
                if max.is_finite() {
                    b = max;
                    upper = m.integral(low, b)?;
                } else {
                    while upper < peak {
                        b = 2. * b.max(1.);
                        upper = m.integral(low, b)?;
                    }
                }
            }
        }
        Ok(Self {
            anchor: low,
            a,
            b,
            lower,
            upper,
            slack,
        })
    }

    fn invert(&self, m: &Material, u: f64) -> Result<f64> {
        ensure!(
            u >= self.lower - self.slack && u <= self.upper + self.slack,
            "thermal potential {u} W/m outside [{}, {}] W/m. Check material range, heating and mesh quality",
            self.lower, self.upper
        );
        if u <= self.lower {
            return Ok(self.a);
        }
        if u >= self.upper {
            return Ok(self.b);
        }
        if let Material::Constant { k_w_mk } = m {
            return Ok(self.anchor + u / k_w_mk);
        }
        let mut t = self.a + (self.b - self.a) * ((u - self.lower) / (self.upper - self.lower));
        let (mut a, mut b) = (self.a, self.b);
        for _ in 0..80 {
            let error = m.integrate(self.anchor, t) - u;
            if error == 0. {
                return Ok(t);
            }
            if error > 0. {
                b = t;
            } else {
                a = t;
            }
            let dt = error / m.k(t);
            let close = 8. * f64::EPSILON * t.max(1.);
            if dt.abs() <= close || b - a <= close {
                return Ok(t);
            }
            let next = t - dt;
            t = if next > a && next < b {
                next
            } else {
                a + 0.5 * (b - a)
            };
        }
        anyhow::bail!("could not invert thermal potential within [{a}, {b}] K")
    }
}
