//! Diffuse-gray radiosity for an arbitrary closed enclosure.
use crate::{fraction, positive};
use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};

/// An isothermal diffuse gray surface in an [`Enclosure`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub node: String,
    pub area_m2: f64,
    pub emissivity: f64,
}

impl Surface {
    pub fn new(node: &str, area_m2: f64, emissivity: f64) -> Self {
        Self {
            node: node.into(),
            area_m2,
            emissivity,
        }
    }
}

/// A closed set of surfaces that exchange radiation through specified view factors.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Enclosure {
    pub name: String,
    pub surfaces: Vec<Surface>,
    /// `view_factors[i][j]` gives the fraction from surface i that first reaches j. Include self-view.
    pub view_factors: Vec<Vec<f64>>,
}

impl Enclosure {
    /// Calculate reciprocal exchange areas in m², including reflections.
    /// For each pair, multiply the area by `σ (Tᵢ⁴ − Tⱼ⁴)` to get the heat flow in W.
    pub fn exchange_areas(&self) -> Result<Vec<Vec<f64>>> {
        const EPS: f64 = 1e-9;
        let n = self.surfaces.len();
        ensure!(
            n > 1
                && self.view_factors.len() == n
                && self.view_factors.iter().all(|row| row.len() == n),
            "expected square view-factor matrix for {n} surfaces"
        );
        for (i, s) in self.surfaces.iter().enumerate() {
            positive("surface area", s.area_m2)?;
            fraction("emissivity", s.emissivity)?;
            let row = &self.view_factors[i];
            for (j, &v) in row.iter().enumerate() {
                fraction("view factor", v)?;
                let a = s.area_m2 * v;
                let b = self.surfaces[j].area_m2 * self.view_factors[j][i];
                ensure!(
                    (a - b).abs() <= EPS * a.max(b),
                    "view factors {i},{j} break reciprocity: A_i F_ij={a}, A_j F_ji={b} m²"
                );
            }
            let total = row.iter().sum::<f64>();
            ensure!(
                (total - 1.).abs() <= EPS,
                "view-factor row {i} sums to {total}, expected 1 (include openings as surfaces)"
            );
        }
        // Use J_i as an intermediate potential. Its space links to J_j
        // have conductance A_i F_ij. Its surface link to blackbody potential
        // E_i has conductance A_i epsilon_i / (1 - epsilon_i). A black face
        // is already clamped to E_i. Self-view has no potential drop.
        //
        // Only keep the strict lower triangle. Eliminate radiosities by
        // star-mesh transformations. Every update adds positive conductances,
        // avoiding the loss of absorptance in I - (I - epsilon) F.
        let mut g: Vec<Vec<f64>> = (0..n).map(|i| vec![0.; i]).collect();
        let mut radiosity = Vec::with_capacity(n);
        for (i, s) in self.surfaces.iter().enumerate() {
            if s.emissivity == 1. {
                radiosity.push(i);
            } else {
                let mut row = vec![0.; g.len()];
                row[i] = s.area_m2 * s.emissivity / (1. - s.emissivity);
                ensure!(row[i].is_finite(), "nonfinite surface conductance at {i}");
                radiosity.push(g.len());
                g.push(row);
            }
        }
        for (i, &a) in radiosity.iter().enumerate() {
            for (j, &b) in radiosity[..i].iter().enumerate() {
                let x = self.surfaces[i].area_m2 * self.view_factors[i][j];
                let y = self.surfaces[j].area_m2 * self.view_factors[j][i];
                g[a.max(b)][a.min(b)] = 0.5 * x + 0.5 * y;
            }
        }
        let mut neighbors = Vec::with_capacity(g.len());
        while g.len() > n {
            let row = g.pop().unwrap();
            let total: f64 = row.iter().sum();
            ensure!(
                total > 0. && total.is_finite(),
                "singular radiosity matrix (closed, perfectly reflecting sub-enclosure or invalid area scale)"
            );
            neighbors.clear();
            for (i, &a) in row.iter().enumerate() {
                if a == 0. {
                    continue;
                }
                for &(j, b) in &neighbors {
                    g[i][j] += a.min(b) * (a.max(b) / total);
                }
                neighbors.push((i, a));
            }
        }
        let mut result = vec![vec![0.; n]; n];
        for (i, row) in g.into_iter().enumerate() {
            for (j, s) in row.into_iter().enumerate() {
                ensure!(s.is_finite(), "nonfinite exchange area for {i},{j}");
                result[i][j] = s;
                result[j][i] = s;
            }
        }
        Ok(result)
    }
}
