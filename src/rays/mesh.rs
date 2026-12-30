//! Ray intersections and area-weighted sampling of triangle meshes.
mod rims;
use super::bvh::{Bounded, Bounds, Tree};
use super::geometry::{vector, Hit, Ray, Site, V};
use anyhow::{ensure, Context, Result};
use fastrand::Rng;
use std::fs::File;
use std::io::BufReader;
use std::path::Path;

struct Triangle {
    // Input order, retained across the BVH's in-place permutation.
    face: usize,
    a: V,
    e1: V,
    e2: V,
    n: V,
    center: V,
}

impl Triangle {
    fn new(face: usize, a: V, b: V, c: V) -> Result<Self> {
        let (e1, e2) = (b - a, c - a);
        let n = e1.cross(&e2);
        ensure!(
            n.norm_squared() > 0. && n.norm_squared().is_finite(),
            "degenerate or nonfinite triangle"
        );
        Ok(Self {
            face,
            a,
            e1,
            e2,
            n: n.normalize(),
            center: (a + b + c) / 3.,
        })
    }

    #[inline]
    fn hit<P: Site>(&self, ray: &Ray, max: f64) -> Option<Hit<P>> {
        let p = ray.dir.cross(&self.e2);
        let det = self.e1.dot(&p);
        if det == 0. {
            return None;
        }
        let d = ray.origin - self.a;
        let u = d.dot(&p) / det;
        if !(0.0..=1.).contains(&u) {
            return None;
        }
        let q = d.cross(&self.e1);
        let v = ray.dir.dot(&q) / det;
        if v < 0. || u + v > 1. {
            return None;
        }
        let t = self.e2.dot(&q) / det;
        (t > ray.min && t < max).then_some((t, self.n, P::on_face(self.face, u, v)))
    }
}

impl Bounded for Triangle {
    fn center(&self) -> V {
        self.center
    }
    fn include(&self, bounds: &mut Bounds) {
        for p in [self.a, self.a + self.e1, self.a + self.e2] {
            bounds.extend(p);
        }
    }
}

pub(super) struct Mesh {
    tree: Tree<Triangle>,
    // Use input order for sampling, independent of the BVH partition.
    by_face: Vec<usize>,
}

impl Mesh {
    pub fn triangles(input: &[[[f64; 3]; 3]]) -> Result<Self> {
        let triangles = input
            .iter()
            .enumerate()
            .map(|(i, &[a, b, c])| {
                Triangle::new(i, vector(a)?, vector(b)?, vector(c)?)
                    .with_context(|| format!("triangle {i}"))
            })
            .collect::<Result<_>>()?;
        Self::build(triangles)
    }

    pub fn stl(path: &Path, scale: f64, offset: V) -> Result<Self> {
        let mut file = BufReader::new(
            File::open(path).with_context(|| format!("opening {}", path.display()))?,
        );
        let mut triangles = Vec::new();
        for (i, triangle) in stl_io::create_stl_reader(&mut file)?.enumerate() {
            let [a, b, c] = triangle?
                .vertices
                .map(|v| V::from(v.0.map(f64::from)) * scale + offset);
            triangles.push(
                Triangle::new(i, a, b, c)
                    .with_context(|| format!("{} triangle {i}", path.display()))?,
            );
        }
        Self::build(triangles)
    }

    fn build(triangles: Vec<Triangle>) -> Result<Self> {
        ensure!(!triangles.is_empty(), "empty mesh");
        let tree = Tree::new(triangles);
        let mut by_face = vec![0; tree.items.len()];
        for (index, triangle) in tree.items.iter().enumerate() {
            by_face[triangle.face] = index;
        }
        Ok(Self { tree, by_face })
    }

    fn in_input_order(&self) -> impl ExactSizeIterator<Item = &Triangle> {
        self.by_face.iter().map(|&i| &self.tree.items[i])
    }

    // Draw from the same area distribution even if roundoff changes a median split.
    pub fn cumulative_area(&self) -> Vec<f64> {
        let mut area = 0.;
        self.in_input_order()
            .map(|tri| {
                area += 0.5 * tri.e1.cross(&tri.e2).norm();
                area
            })
            .collect()
    }

    /// Barycentric coordinates centered at (1/2, 1/2) allow the same
    /// position sampler on tilted, disconnected and differently wound faces.
    pub fn charts(&self) -> impl Iterator<Item = (V, V, V, V, f64)> + '_ {
        self.in_input_order().map(|t| {
            let jac = t.e1.cross(&t.e2).norm();
            let du = t.e2.cross(&t.n) / jac;
            let dv = t.n.cross(&t.e1) / jac;
            (t.a + 0.5 * (t.e1 + t.e2), t.n, du, dv, jac)
        })
    }

    pub fn coordinates(&self, cdf: &[f64], rng: &mut Rng) -> (usize, f64, f64) {
        let last = cdf.len() - 1;
        let pick = rng.f64() * cdf[last];
        let i = cdf.partition_point(|&area| area <= pick).min(last);
        let (mut u, mut v) = (rng.f64(), rng.f64());
        if u + v > 1. {
            u = 1. - u;
            v = 1. - v;
        }
        (i, u, v)
    }

    pub fn point(&self, i: usize, u: f64, v: f64) -> (V, V) {
        let tri = &self.tree.items[self.by_face[i]];
        (tri.a + u * tri.e1 + v * tri.e2, tri.n)
    }

    pub fn sample(&self, cdf: &[f64], rng: &mut Rng) -> (V, V) {
        let (i, u, v) = self.coordinates(cdf, rng);
        self.point(i, u, v)
    }

    pub fn bounds(&self) -> Bounds {
        self.tree.bounds()
    }

    #[cfg(feature = "embree")]
    pub fn triangle_bounds(&self) -> impl ExactSizeIterator<Item = (V, V)> + '_ {
        self.tree.items.iter().map(|t| {
            let b = t.a + t.e1;
            let c = t.a + t.e2;
            (t.a.inf(&b).inf(&c), t.a.sup(&b).sup(&c))
        })
    }

    #[cfg(feature = "embree")]
    #[inline]
    pub fn candidate<P: Site>(&self, index: usize, ray: &Ray, max: f64) -> Option<Hit<P>> {
        self.tree.items[index].hit(ray, max)
    }

    #[inline(never)]
    pub fn hit<P: Site>(&self, ray: &Ray, max: f64) -> Option<Hit<P>> {
        let mut nearest = None;
        self.tree.traverse(ray, max, |triangles, mut far| {
            for tri in triangles {
                if let Some(hit) = tri.hit(ray, far) {
                    far = hit.0;
                    nearest = Some(hit);
                }
            }
            far
        });
        nearest
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mesh_sampling_uses_input_faces_independently_of_search_order() {
        // Eight right triangles of decreasing area force a BVH split.
        let faces: Vec<_> = (1..=8)
            .rev()
            .map(|i| {
                let x = 2. * f64::from(i);
                [[x, 0., 0.], [x + 1., 0., 0.], [x, x, 0.]]
            })
            .collect();
        let mesh = Mesh::triangles(&faces).unwrap();
        assert_eq!(
            mesh.cumulative_area(),
            [8., 15., 21., 26., 30., 33., 35., 36.]
        );
        for (i, (center, _, _, _, jacobian)) in mesh.charts().enumerate() {
            let [a, b, c] = faces[i].map(V::from);
            assert_eq!(mesh.point(i, 0., 0.).0, a);
            assert_eq!(center, (b + c) * 0.5);
            assert_eq!(jacobian, 2. * (8 - i) as f64);
        }
    }
}
