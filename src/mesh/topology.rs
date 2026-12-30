//! Check the volume connectivity before collapsing any isothermal terminals.
//! Sharing only a vertex or an edge cannot carry finite heat through a 3D body.
use super::Mesh;
use anyhow::{ensure, Result};
use nalgebra::Vector3;
use rayon::prelude::*;

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

impl Mesh {
    /// Visit exterior faces and their sole adjacent cell, in vertex order. Unlike an
    /// all-faces hash map, the temporary array costs just 64 bytes per cell.
    pub(super) fn topology(&self, mut exterior: impl FnMut([usize; 3], usize)) -> Result<()> {
        let n = self.tetrahedra.len();
        ensure!(n > 0, "mesh has no tetrahedra");
        ensure!(
            n <= u32::MAX as usize && self.vertices_m.len() <= u32::MAX as usize,
            "mesh exceeds 32-bit connectivity storage"
        );
        let mut faces = Vec::with_capacity(4 * n);
        let mut used = vec![false; self.vertices_m.len()];
        for (i, &tet) in self.tetrahedra.iter().enumerate() {
            for v in tet {
                ensure!(v < used.len(), "invalid vertex in tetrahedron {i}");
                used[v] = true;
            }
            let mut corners = tet.map(|v| v as u32);
            corners.sort_unstable();
            let [a, b, c, d] = corners;
            ensure!(
                a < b && b < c && c < d,
                "repeated vertex in tetrahedron {i}"
            );
            let t = i as u32;
            faces.extend([[a, b, c, t], [a, b, d, t], [a, c, d, t], [b, c, d, t]]);
        }
        ensure!(used.iter().all(|v| *v), "mesh has unused vertices");
        faces.par_sort_unstable();
        let mut parents = (0..n).collect::<Vec<_>>();
        let xyz = |v: usize| Vector3::from(self.vertices_m[v]);
        for adjacent in faces.chunk_by(|p, q| p[..3] == q[..3]) {
            let [a, b, c, i] = adjacent[0].map(|u| u as usize);
            let facet = [a, b, c];
            if adjacent.len() == 1 {
                exterior(facet, i);
                continue;
            }
            ensure!(
                adjacent.len() == 2,
                "non-manifold face {facet:?} belongs to more than two cells"
            );
            let j = adjacent[1][3] as usize;
            let normal = (xyz(b) - xyz(a)).cross(&(xyz(c) - xyz(a)));
            let side = |cell: usize| {
                let opposite = self.tetrahedra[cell]
                    .into_iter()
                    .find(|v| !facet.contains(v))
                    .expect("four distinct vertices");
                normal.dot(&(xyz(opposite) - xyz(a)))
            };
            let (p, q) = (side(i), side(j));
            ensure!(
                p.is_finite()
                    && q.is_finite()
                    && p != 0.
                    && q != 0.
                    && p.is_sign_positive() != q.is_sign_positive(),
                "duplicate, overlapping or degenerate tetrahedra {i} and {j} at face {facet:?}"
            );
            let r = root(&mut parents, i);
            parents[r] = root(&mut parents, j);
        }
        let first = root(&mut parents, 0);
        ensure!(
            (1..n).all(|i| root(&mut parents, i) == first),
            "mesh has disconnected parts. Cells must be connected through shared faces"
        );
        Ok(())
    }
}
