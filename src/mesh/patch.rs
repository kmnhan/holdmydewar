//! Mixed isothermal and distributed heat terminals for a homogeneous mesh.
use super::{basis, Mesh, Operator, State};
use crate::{positive, rays::Geometry};
use anyhow::{ensure, Context, Result};
use nalgebra::{DMatrix, Vector3};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};

/// A region with a uniform heat input per unit area or volume.
/// Specify the total power in W for each patch.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Patch {
    /// Exterior mesh facets, identified by vertex triples in either winding.
    Surface {
        node: String,
        triangles: Vec<[usize; 3]>,
    },
    /// Zero-based tetrahedron indices. Without `elements`, the patch covers the full volume.
    Volume {
        node: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        elements: Option<Vec<usize>>,
    },
}
impl Patch {
    pub fn node(&self) -> &str {
        match self {
            Self::Surface { node, .. } | Self::Volume { node, .. } => node,
        }
    }
}

pub(super) struct Distribution {
    pub measure: f64,
    weights: Vec<(usize, f64)>,
}
impl Distribution {
    pub fn mean(&self, field: &[f64]) -> f64 {
        self.weights.iter().map(|&(i, w)| field[i] * w).sum()
    }
    pub(super) fn add(&self, load: &mut [f64], power: f64) {
        for &(i, w) in &self.weights {
            load[i] += w * power;
        }
    }
}

impl Mesh {
    pub(super) fn surface_cells(&self) -> Result<HashMap<[usize; 3], usize>> {
        let mut requested = HashMap::new();
        for p in &self.patches {
            if let Patch::Surface { node, triangles } = p {
                let mut unique = HashSet::new();
                for &face in triangles {
                    let mut key = face;
                    key.sort_unstable();
                    ensure!(
                        unique.insert(key),
                        "duplicate facet {face:?} on patch {node}"
                    );
                    requested.insert(key, usize::MAX);
                }
            }
        }
        self.topology(|key, i| {
            if let Some(cell) = requested.get_mut(&key) {
                *cell = i;
            }
        })?;
        if let Some(key) = requested
            .iter()
            .filter_map(|(k, &v)| (v == usize::MAX).then_some(k))
            .min()
        {
            anyhow::bail!("patch facet {key:?} is not an exterior tetrahedron face");
        }
        Ok(requested)
    }

    /// Get the outward-facing triangles for each named surface patch.
    /// Use the returned geometry in a radiation scene.
    pub fn surface_geometries(&self) -> Result<BTreeMap<String, Geometry>> {
        Ok(self
            .oriented_surfaces()?
            .into_iter()
            .map(|(node, triangles)| {
                let vertices_m = triangles
                    .into_iter()
                    .map(|face| face.map(|v| self.vertices_m[v]))
                    .collect();
                (node, Geometry::Triangles { vertices_m })
            })
            .collect())
    }

    pub(super) fn oriented_surfaces(&self) -> Result<BTreeMap<String, Vec<[usize; 3]>>> {
        let cells = self.surface_cells()?;
        let mut result = BTreeMap::new();
        for p in &self.patches {
            let Patch::Surface { node, triangles } = p else {
                continue;
            };
            ensure!(
                !node.trim().is_empty() && !result.contains_key(node),
                "empty or duplicate surface name '{node}'"
            );
            ensure!(!triangles.is_empty(), "empty surface {node}");
            let mut oriented = Vec::with_capacity(triangles.len());
            for &face in triangles {
                let mut key = face;
                key.sort_unstable();
                let tet = self.tetrahedra[cells[&key]];
                let other = tet
                    .into_iter()
                    .find(|v| !face.contains(v))
                    .expect("verified exterior face");
                let [a, b, c] = face.map(|v| Vector3::from(self.vertices_m[v]));
                let side = (b - a)
                    .cross(&(c - a))
                    .dot(&(Vector3::from(self.vertices_m[other]) - a));
                ensure!(
                    side.is_finite() && side != 0.,
                    "invalid cell at facet {face:?}"
                );
                let mut points = face;
                if side > 0. {
                    points.swap(1, 2);
                }
                oriented.push(points);
            }
            result.insert(node.clone(), oriented);
        }
        Ok(result)
    }

    pub(super) fn distributions(&self, dof: &[usize], size: usize) -> Result<Vec<Distribution>> {
        self.surface_cells()?;
        self.validated_distributions(dof, size)
    }

    pub(super) fn validated_distributions(
        &self,
        dof: &[usize],
        size: usize,
    ) -> Result<Vec<Distribution>> {
        let mut buf = vec![0.; if self.patches.is_empty() { 0 } else { size }];
        let mut result = Vec::with_capacity(self.patches.len());
        for p in &self.patches {
            let mut measure = 0.;
            let mut touched = Vec::new();
            let mut distribute = |vertices: &[usize], amount: f64| {
                measure += amount;
                let w = amount / vertices.len() as f64;
                for &v in vertices {
                    let i = dof[v];
                    if buf[i] == 0. {
                        touched.push(i);
                    }
                    buf[i] += w;
                }
            };
            match p {
                Patch::Surface { triangles, .. } => {
                    for face in triangles {
                        let [a, b, c] = face.map(|v| Vector3::from(self.vertices_m[v]));
                        let area = 0.5 * (b - a).cross(&(c - a)).norm();
                        positive("patch area", area)?;
                        distribute(face, area);
                    }
                }
                Patch::Volume { elements, .. } => {
                    let mut add = |i: usize| -> Result<()> {
                        let tet = self
                            .tetrahedra
                            .get(i)
                            .with_context(|| format!("invalid patch element {i}"))?;
                        distribute(tet, basis(tet.map(|v| self.vertices_m[v]), i)?.0);
                        Ok(())
                    };
                    if let Some(ids) = elements {
                        let mut seen = HashSet::new();
                        for &i in ids {
                            ensure!(seen.insert(i), "duplicate patch element {i}");
                            add(i)?;
                        }
                    } else {
                        for i in 0..self.tetrahedra.len() {
                            add(i)?;
                        }
                    }
                }
            }
            positive("patch area or volume", measure).with_context(|| p.node().to_owned())?;
            let weights = touched
                .into_iter()
                .map(|i| {
                    let w = buf[i] / measure;
                    buf[i] = 0.;
                    (i, w)
                })
                .collect();
            result.push(Distribution { weights, measure });
        }
        Ok(result)
    }
}

impl Operator {
    // Without any clamps the first patch is the reference. A single gauge
    // vertex removes the constant nullspace. All loads must then sum to zero.
    pub(super) fn independent(&self) -> &[Distribution] {
        &self.patches[usize::from(self.floating)..]
    }

    pub(super) fn solve_loaded(
        &self,
        boundary: &[f64],
        watts: &[f64],
        tolerance: f64,
        max_iterations: usize,
    ) -> Result<State> {
        let mut load = Vec::new();
        if !watts.is_empty() {
            load.resize(self.diag.len() + self.ports, 0.);
            for (&q, p) in watts.iter().zip(self.independent()) {
                if q != 0. {
                    p.add(&mut load, q);
                }
            }
            if self.floating {
                self.patches[0].add(&mut load, -watts.iter().sum::<f64>());
            }
        }
        let clamp = if self.floating { &[0.][..] } else { boundary };
        let mut state = self.solve(clamp, &load, tolerance, max_iterations)?;
        if self.floating {
            let zero = self.patches[0].mean(&state.potential);
            for u in &mut state.potential {
                *u += boundary[0] - zero;
            }
            // Reactions at the gauge should vanish to solver tolerance.
            // Keep this tiny residual in the reference for the balance check.
            state.reactions[0] -= watts.iter().sum::<f64>();
        }
        Ok(state)
    }
}

/// Unit trials give q_D = S u_D - Cᵀ q_P and u_P = C u_D + R q_P.
/// Isothermal ports D specify potential and measure reaction power. Patches
/// P specify total applied power and measure the weighted mean potential.
/// Solve for both sets of powers to recover a conventional shape matrix.
pub(super) fn condense(mixed: DMatrix<f64>, d: usize) -> Result<(DMatrix<f64>, f64)> {
    let n = mixed.nrows();
    let p = n - d;
    let mut shape = DMatrix::zeros(n, n);
    let mut reciprocity = 0.0_f64;
    let mut symmetric = |start, size| {
        let block = mixed.view((start, start), (size, size));
        let scale = block.amax();
        if scale > 0. {
            reciprocity = reciprocity.max((block - block.transpose()).amax() / scale);
        }
        (block + block.transpose()) * 0.5
    };
    if d > 0 {
        shape.view_mut((0, 0), (d, d)).copy_from(&symmetric(0, d));
    }
    if p > 0 {
        let r = symmetric(d, p);
        let inverse = r
            .clone()
            .cholesky()
            .context("dependent patches, check overlapping or clamped load footprints")?
            .inverse();
        ensure!(
            inverse.iter().all(|v| v.is_finite())
                && (&r * &inverse - DMatrix::identity(p, p)).amax() < 1e-6,
            "ill-conditioned heat patches. Remove redundant or clamped load footprints"
        );
        if d > 0 {
            let c = mixed.view((d, 0), (p, d));
            let minus_ct = mixed.view((0, d), (d, p));
            reciprocity = reciprocity.max((c + minus_ct.transpose()).amax() / c.amax().max(1.));
            let transfer = (c - minus_ct.transpose()) * 0.5;
            let cross = -&inverse * &transfer;
            shape.view_mut((0, d), (d, p)).copy_from(&cross.transpose());
            shape.view_mut((d, 0), (p, d)).copy_from(&cross);
            let update = transfer.transpose() * cross;
            for i in 0..d {
                for j in 0..d {
                    shape[(i, j)] -= update[(i, j)];
                }
            }
        }
        shape.view_mut((d, d), (p, p)).copy_from(&inverse);
    }
    Ok((shape, reciprocity))
}
