//! A nested bisection preserves the physical surface and the ray sample.
//! Transform in reference coordinates, avoiding world-space searches or
//! a second intersection with thin, nearly coincident surfaces.
use super::Data;
use crate::mesh::Mesh;
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;

struct Child {
    start: [f64; 2],
    inverse: [[f64; 2]; 2],
}
impl Child {
    fn new([a, b, c]: [[f64; 2]; 3]) -> Self {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let (ex, ey) = (c[0] - a[0], c[1] - a[1]);
        let det = dx * ey - dy * ex;
        Self {
            start: a,
            inverse: [[ey / det, -ex / det], [-dy / det, dx / det]],
        }
    }
    fn local(&self, uv: [f64; 2]) -> Option<[f64; 2]> {
        let [u, v] = self
            .inverse
            .map(|r| r[0] * (uv[0] - self.start[0]) + r[1] * (uv[1] - self.start[1]));
        let eps = 32. * f64::EPSILON;
        if u >= -eps && v >= -eps && u + v <= 1. + eps {
            let u = u.clamp(0., 1.);
            Some([u, v.clamp(0., 1. - u)])
        } else {
            None
        }
    }
}

struct Transfer {
    offsets: Vec<usize>,
    children: Vec<Child>,
}

impl Transfer {
    fn build(
        old: &[[usize; 3]],
        new: &[[usize; 3]],
        n: usize,
        parents: &[[usize; 2]],
    ) -> Result<Self> {
        let mut offsets = Vec::with_capacity(old.len() + 1);
        let mut children = Vec::with_capacity(new.len());
        for face in old {
            offsets.push(children.len());
            let local = |v| {
                face.iter()
                    .position(|&k| k == v)
                    .map(|i| [[0., 0.], [1., 0.], [0., 1.]][i])
            };
            let coords = |v: usize| -> Option<[f64; 2]> {
                if v < n {
                    return local(v);
                }
                let [i, j] = parents[v - n];
                let (a, b) = (local(i)?, local(j)?);
                Some([(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5])
            };
            // Split::children appends each parent's children contiguously.
            while let Some(child) = new.get(children.len()) {
                let [Some(a), Some(b), Some(c)] = child.map(coords) else {
                    break;
                };
                children.push(Child::new([a, b, c]));
            }
            ensure!(
                children.len() > *offsets.last().unwrap(),
                "lost a radiating face during refinement"
            );
        }
        offsets.push(children.len());
        ensure!(
            children.len() == new.len() && new.len() < u32::MAX as usize,
            "invalid optical subdivision"
        );
        Ok(Self { offsets, children })
    }
    fn move_point(&self, face: &mut u32, uv: &mut [f64; 2]) -> Result<()> {
        let i = *face as usize;
        // First child in the deterministic bisection order owns an edge hit.
        let (k, p) = (self.offsets[i]..self.offsets[i + 1])
            .find_map(|k| self.children[k].local(*uv).map(|p| (k, p)))
            .context("optical point outside refined parent")?;
        *face = k as u32;
        *uv = p;
        Ok(())
    }
}

impl Data {
    pub(in super::super) fn is_radiating(&self, i: usize, mesh: &Mesh, name: &str) -> bool {
        self.cat
            .skins
            .iter()
            .any(|s| s.mesh == i && mesh.patches[s.patch].node() == name)
    }

    pub(in super::super) fn advance(
        &mut self,
        meshes: &[Mesh],
        next: &[Mesh],
        parents: &[Vec<[usize; 2]>],
    ) -> Result<bool> {
        let _time = self.timers.as_ref().map(|p| p.transfer.start());
        if let Some(p) = &self.plane {
            // Exact angular integrals can use a fresh spatial quadrature.
            let Some(data) = p.integrate(self.cat.clone(), next)? else {
                return Ok(false);
            };
            drop(_time);
            let timers = self.timers.take();
            *self = data;
            self.timers = timers;
            return Ok(true);
        }
        let maps = self
            .cat
            .skins
            .iter()
            .map(|s| {
                Transfer::build(
                    s.triangles(meshes),
                    s.triangles(next),
                    meshes[s.mesh].vertices_m.len(),
                    &parents[s.mesh],
                )
            })
            .collect::<Result<Vec<_>>>()?;
        if let Some(points) = &mut self.pilot {
            for (map, row) in maps.iter().zip(points) {
                for p in row {
                    map.move_point(&mut p.face, &mut p.uv)?;
                }
            }
        }
        self.blocks
            .par_iter_mut()
            .try_for_each(|block| -> Result<()> {
                let src = maps.get(block.source - 1);
                for p in &mut block.samples {
                    if let Some(m) = src {
                        m.move_point(&mut p.a, &mut p.origin)?;
                    }
                    if let Some(m) = maps.get((p.target as usize).wrapping_sub(1)) {
                        m.move_point(&mut p.b, &mut p.hit)?;
                    }
                }
                Ok(())
            })?;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn edge_ties_and_all_four_children_preserve_the_point() {
        let cells = [[0, 3, 4], [3, 1, 5], [4, 5, 2], [3, 5, 4]];
        let p = [
            [0., 0.],
            [1., 0.],
            [0., 1.],
            [0.5, 0.],
            [0., 0.5],
            [0.5, 0.5],
        ];
        let t = Transfer::build(&[[0, 1, 2]], &cells, 3, &[[0, 1], [0, 2], [1, 2]]).unwrap();
        for i in 0..=16 {
            for j in 0..=16 - i {
                let orig = [i as f64 / 16., j as f64 / 16.];
                let mut uv = orig;
                let mut f = 0;
                t.move_point(&mut f, &mut uv).unwrap();
                let [a, b, c] = cells[f as usize].map(|i| p[i]);
                assert_eq!(
                    orig,
                    std::array::from_fn(|k| a[k] + uv[0] * (b[k] - a[k]) + uv[1] * (c[k] - a[k]))
                );
            }
        }
    }
}
