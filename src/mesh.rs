//! Steady heat conduction in a homogeneous, isotropic solid.
//!
//! Use [`Mesh::reduce`] to add a part to a thermal network. Use
//! [`Mesh::field`] for known terminal temperatures or [`Mesh::field_with_loads`]
//! for specified surface or volume loads. Other boundaries are insulated.
use crate::{positive, Material};
use anyhow::{ensure, Context, Result};
use nalgebra::{DMatrix, Vector3};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashSet};

pub mod contact;
mod field;
mod patch;
mod topology;
pub use field::Field;
use patch::Distribution;
pub use patch::Patch;

/// An isothermal set of mesh vertices at a network node.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Port {
    pub node: String,
    pub vertices: Vec<usize>,
}

/// A volume mesh with linear tetrahedra, isothermal ports and distributed loads.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mesh {
    pub name: String,
    pub vertices_m: Vec<[f64; 3]>,
    pub tetrahedra: Vec<[usize; 4]>,
    /// Each port has a different set of vertices. The first port sets the reference.
    #[serde(default)]
    pub ports: Vec<Port>,
    /// Distributed surface or volume inputs paired with mean potentials.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub patches: Vec<Patch>,
    pub material: Material,
    #[serde(default = "default_tol")]
    pub tolerance: f64,
    #[serde(default = "default_steps")]
    pub max_iterations: usize,
}

fn default_tol() -> f64 {
    1e-10
}
fn default_steps() -> usize {
    5000
}

impl Default for Mesh {
    fn default() -> Self {
        Self {
            name: "solid".into(),
            vertices_m: vec![],
            tetrahedra: vec![],
            ports: vec![],
            patches: vec![],
            material: Material::constant(1.),
            tolerance: default_tol(),
            max_iterations: default_steps(),
        }
    }
}

/// A solid for [`crate::Network::solids`]. The shape matrix has units of meters.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Solid {
    pub name: String,
    pub reference: String,
    pub ports: Vec<String>,
    pub shape_m: Vec<Vec<f64>>,
    pub material: Material,
}

impl Solid {
    pub(crate) fn matrix(&self) -> Result<DMatrix<f64>> {
        self.material.validate()?;
        let n = self.ports.len();
        ensure!(
            n > 0 && self.shape_m.len() == n && self.shape_m.iter().all(|r| r.len() == n),
            "expected a {n} × {n} shape factor matrix"
        );
        let s = DMatrix::from_fn(n, n, |i, j| self.shape_m[i][j]);
        ensure!(
            s.iter().all(|v| v.is_finite()) && (&s - s.transpose()).amax() <= 1e-9 * s.amax(),
            "shape matrix must be finite and symmetric"
        );
        ensure!(
            s.clone().cholesky().is_some(),
            "shape matrix must be positive definite"
        );
        Ok(s)
    }
}

/// The solid, its dimensions and the numerical checks for the reduction.
#[derive(Debug, Serialize)]
pub struct Reduction {
    pub solid: Solid,
    pub volume_m3: f64,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub surface_area_m2: BTreeMap<String, f64>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub heated_volume_m3: BTreeMap<String, f64>,
    pub free_vertices: usize,
    pub iterations: Vec<usize>,
    pub max_relative_residual: f64,
    pub relative_reciprocity_error: f64,
    pub relative_balance_error: f64,
}

const PAIRS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

struct Element {
    index: [usize; 4],
    // Negative off-diagonal entries of the P1 Laplace stiffness matrix.
    conductance: [f64; 6],
}

// A signed off-diagonal weight. The product uses differences so that even
// a nearly isothermal assembly has an exact constant null vector.
#[derive(Clone, Copy)]
struct Edge {
    a: usize,
    b: usize,
    g: f64,
}

struct Operator {
    edges: Vec<Edge>,
    elements: Vec<Element>,
    diag: Vec<f64>,
    // Maps original vertex order onto free unknowns, then shared port values.
    dof: Vec<usize>,
    ports: usize,
    patches: Vec<Distribution>,
    floating: bool,
    volume: f64,
}

struct State {
    potential: Vec<f64>,
    reactions: Vec<f64>,
    iterations: usize,
    relative_residual: f64,
}

/// Element volume and the four gradients of the linear shape functions.
fn basis(points: [[f64; 3]; 4], number: usize) -> Result<(f64, [Vector3<f64>; 4])> {
    let [a, b, c, d] = points.map(Vector3::from);
    let (u, v, w) = (b - a, c - a, d - a);
    let det = u.dot(&v.cross(&w));
    let scale = u.norm().max(v.norm()).max(w.norm());
    ensure!(
        det.is_finite() && det.abs() > 64. * f64::EPSILON * scale.powi(3),
        "nonfinite or degenerate tetrahedron {number}"
    );
    let (g1, g2, g3) = (v.cross(&w) / det, w.cross(&u) / det, u.cross(&v) / det);
    Ok((det.abs() / 6., [-(g1 + g2 + g3), g1, g2, g3]))
}

impl Mesh {
    fn assemble(&self) -> Result<Operator> {
        ensure!(!self.name.trim().is_empty(), "empty solid name");
        self.material.validate()?;
        positive("relative tolerance", self.tolerance)?;
        ensure!(
            self.tolerance < 1. && self.max_iterations > 0,
            "invalid conjugate gradient options"
        );
        ensure!(
            self.ports.len() + self.patches.len() >= 2,
            "need two or more terminals across ports and patches"
        );
        let n = self.vertices_m.len();
        ensure!(n > 0, "empty vertex list");
        let mut dof = vec![usize::MAX; n];
        let mut used = HashSet::new();
        let mut free = n;
        for (i, p) in self.ports.iter().enumerate() {
            ensure!(
                !p.node.trim().is_empty() && used.insert(p.node.as_str()),
                "empty or duplicate port name"
            );
            ensure!(!p.vertices.is_empty(), "empty port {}", p.node);
            for &v in &p.vertices {
                ensure!(
                    v < n && dof[v] == usize::MAX,
                    "invalid or overlapping port vertex {v}"
                );
                dof[v] = i;
                free -= 1;
            }
        }
        for p in &self.patches {
            ensure!(
                !p.node().trim().is_empty() && used.insert(p.node()),
                "empty or duplicate patch name '{}'",
                p.node()
            );
        }
        let floating = self.ports.is_empty();
        if floating {
            dof[0] = 0;
            free -= 1;
        }
        let ports = self.ports.len().max(1);
        let mut next = 0;
        for v in &mut dof {
            if *v == usize::MAX {
                *v = next;
                next += 1;
            } else {
                *v += free;
            }
        }

        let patches = self.distributions(&dof, free + ports)?;
        let mut elements = Vec::with_capacity(self.tetrahedra.len());
        let mut diag = vec![0.; free];
        let mut volume = 0.;
        for (number, &tet) in self.tetrahedra.iter().enumerate() {
            let (vol, grad) = basis(tet.map(|v| self.vertices_m[v]), number)?;
            volume += vol;
            let index = tet.map(|v| dof[v]);
            for i in 0..4 {
                if index[i] < free {
                    diag[index[i]] += vol * grad[i].norm_squared();
                }
            }
            let conductance = PAIRS.map(|(i, j)| -vol * grad[i].dot(&grad[j]));
            elements.push(Element { index, conductance });
        }
        positive("mesh volume", volume)?;
        ensure!(
            diag.iter().all(|x| x.is_finite() && *x > 0.),
            "invalid diagonal stiffness"
        );
        Ok(Operator {
            edges: Vec::new(),
            elements,
            diag,
            dof,
            ports,
            patches,
            floating,
            volume,
        })
    }

    /// Calculate the shape factors of a solid for a thermal network.
    pub fn reduce(&self) -> Result<Reduction> {
        let op = self.assemble()?;
        self.reduce_with(&op)
    }

    fn names(&self) -> Vec<String> {
        self.ports
            .iter()
            .map(|p| p.node.clone())
            .chain(self.patches.iter().map(|p| p.node().to_owned()))
            .collect()
    }

    fn reduce_with(&self, op: &Operator) -> Result<Reduction> {
        let names = self.names();
        let Condensed {
            shape_m,
            iterations,
            residual,
            balance,
            reciprocity,
            ..
        } = op.condense(&names, self.tolerance, self.max_iterations)?;
        let solid = Solid {
            name: self.name.clone(),
            reference: names[0].clone(),
            ports: names.into_iter().skip(1).collect(),
            shape_m,
            material: self.material.clone(),
        };
        solid.matrix()?;
        let mut surface_area_m2 = BTreeMap::new();
        let mut heated_volume_m3 = BTreeMap::new();
        for (p, w) in self.patches.iter().zip(&op.patches) {
            let totals = match p {
                Patch::Surface { .. } => &mut surface_area_m2,
                Patch::Volume { .. } => &mut heated_volume_m3,
            };
            totals.insert(p.node().to_owned(), w.measure);
        }
        Ok(Reduction {
            surface_area_m2,
            heated_volume_m3,
            solid,
            volume_m3: op.volume,
            free_vertices: op.diag.len(),
            iterations,
            max_relative_residual: residual,
            relative_balance_error: balance,
            relative_reciprocity_error: reciprocity,
        })
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

struct Condensed {
    shape_m: Vec<Vec<f64>>,
    iterations: Vec<usize>,
    residual: f64,
    balance: f64,
    reciprocity: f64,
    // Reuse a single excitation to recover a two-terminal assembly field.
    unit: Option<Vec<f64>>,
}

impl Operator {
    fn condense(
        &self,
        names: &[String],
        tolerance: f64,
        max_iterations: usize,
    ) -> Result<Condensed> {
        let d = self.ports - 1;
        let p = self.independent().len();
        let n = d + p;
        let mut columns = (0..n)
            .into_par_iter()
            .map(|i| {
                let mut boundary = vec![0.; self.ports];
                let mut power = vec![0.; p];
                if i < d {
                    boundary[i + 1] = 1.;
                } else {
                    power[i - d] = 1.;
                }
                let state = self
                    .solve_loaded(&boundary, &power, tolerance, max_iterations)
                    .with_context(|| format!("port {}", names[i + 1]))?;
                let q = &state.reactions;
                let scale = q
                    .iter()
                    .chain(&power)
                    .copied()
                    .map(f64::abs)
                    .fold(0., f64::max);
                positive("reaction power", scale)?;
                let balance = q.iter().chain(&power).sum::<f64>().abs() / scale;
                let values = q[1..]
                    .iter()
                    .copied()
                    .chain(self.independent().iter().map(|w| w.mean(&state.potential)))
                    .collect::<Vec<_>>();
                let unit = (n == 1 && !self.edges.is_empty()).then_some(state.potential);
                Ok((
                    values,
                    state.iterations,
                    state.relative_residual,
                    balance,
                    unit,
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let mut balance = 0.0_f64;
        let mut residual = 0.0_f64;
        let mut iterations = vec![];
        for (_, steps, err, b, _) in &columns {
            balance = balance.max(*b);
            residual = residual.max(*err);
            iterations.push(*steps);
        }
        let mixed = DMatrix::from_fn(n, n, |i, j| columns[j].0[i]);
        let (s, reciprocity) = patch::condense(mixed, d)?;
        ensure!(
            balance <= 1e-6 && reciprocity <= 1e-6,
            "reduction imbalance {balance:.3e}, reciprocity error {reciprocity:.3e}. Tighten convergence or improve the mesh"
        );
        let shape_m = (0..n)
            .map(|i| (0..n).map(|j| 0.5 * (s[(i, j)] + s[(j, i)])).collect())
            .collect();
        Ok(Condensed {
            shape_m,
            unit: columns[0].4.take(),
            iterations,
            residual,
            balance,
            reciprocity,
        })
    }

    fn apply(&self, x: &[f64], out: &mut [f64]) {
        out.fill(0.);
        for &Edge { a, b, g } in &self.edges {
            let q = g * (x[a] - x[b]);
            out[a] += q;
            out[b] -= q;
        }
        for e in &self.elements {
            for ((i, j), g) in PAIRS.into_iter().zip(e.conductance) {
                let (a, b) = (e.index[i], e.index[j]);
                let q = g * (x[a] - x[b]);
                out[a] += q;
                out[b] -= q;
            }
        }
    }

    // Matrix-free conjugate gradients with Jacobi preconditioning. The last
    // entries of the search vector are always zero (prescribed boundaries).
    fn solve(&self, boundary: &[f64], load: &[f64], tol: f64, max: usize) -> Result<State> {
        self.solve_from(boundary, load, tol, max, None)
    }

    /// Start from a previous field when available. Keep the residual scale
    /// of the zero-start problem, even if the new correction is very small.
    fn solve_from(
        &self,
        boundary: &[f64],
        load: &[f64],
        tol: f64,
        max: usize,
        guess: Option<(&[f64], f64)>,
    ) -> Result<State> {
        let n = self.diag.len();
        let size = n + self.ports;
        let mut x = vec![0.; size];
        let mut p = vec![0.; size];
        let mut y = vec![0.; size];
        x[n..].copy_from_slice(boundary);
        let residual = |x: &[f64], y: &mut [f64]| {
            self.apply(x, y);
            for (v, w) in y.iter_mut().zip(load) {
                *v -= w;
            }
        };
        residual(&x, &mut y);
        let mut r = y[..n].iter().map(|v| -v).collect::<Vec<_>>();
        let initial = dot(&r, &r).sqrt();
        if initial == 0. {
            return Ok(State {
                potential: x,
                reactions: y[n..].to_vec(),
                iterations: 0,
                relative_residual: 0.,
            });
        }
        if let Some((t, reference)) = guess {
            for (z, &v) in x[..n].iter_mut().zip(t) {
                *z = v - reference;
            }
            residual(&x, &mut y);
            let norm = dot(&y[..n], &y[..n]).sqrt();
            if norm <= tol * initial {
                return Ok(State {
                    potential: x,
                    reactions: y[n..].to_vec(),
                    iterations: 0,
                    relative_residual: norm / initial,
                });
            }
            if norm < initial {
                for (z, &v) in r.iter_mut().zip(&y) {
                    *z = -v;
                }
            } else {
                x[..n].fill(0.);
            }
        }
        let mut prev = 0.;
        let mut restarts = 0;
        for step in 1..=max {
            let rz = r
                .iter()
                .zip(&self.diag)
                .map(|(v, d)| v * v / d)
                .sum::<f64>();
            let beta = if prev == 0. { 0. } else { rz / prev };
            for i in 0..n {
                p[i] = r[i] / self.diag[i] + beta * p[i];
            }
            self.apply(&p, &mut y);
            let denom = dot(&p[..n], &y[..n]);
            positive("search curvature", denom)?;
            let alpha = rz / denom;
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * y[i];
            }
            prev = rz;
            if dot(&r, &r).sqrt() <= tol * initial {
                residual(&x, &mut y);
                let err = dot(&y[..n], &y[..n]).sqrt() / initial;
                // The recursive residual can drift on thin or highly
                // conducting parts. Restart from the explicit equations
                // without resetting the iteration budget or relaxing tol.
                if err > tol {
                    ensure!(restarts < 4, "true relative residual {err:.3e} exceeds tolerance {tol:.3e} after {restarts} restarts");
                    for i in 0..n {
                        r[i] = -y[i];
                    }
                    prev = 0.;
                    restarts += 1;
                    continue;
                }
                ensure!(err.is_finite(), "nonfinite true relative residual");
                return Ok(State {
                    potential: x,
                    reactions: y[n..].to_vec(),
                    iterations: step,
                    relative_residual: err,
                });
            }
        }
        anyhow::bail!(
            "failed to converge in {max} steps (relative residual {:.3e})",
            dot(&r, &r).sqrt() / initial
        )
    }
}
