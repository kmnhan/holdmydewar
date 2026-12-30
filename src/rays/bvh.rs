//! Median split over the longest centroid span, shared by the scene and
//! each triangle mesh. Near-first traversal allocates no memory per ray.
#[cfg(feature = "embree")]
mod embree;

use super::geometry::{Ray, Site, V};
use super::{Finish, Primitive};
use anyhow::{bail, Result};

type Object = (Primitive, [Finish; 2]);
type Hit<P> = (usize, f64, V, P);

#[derive(Clone, Copy)]
pub(super) struct Bounds {
    lo: V,
    hi: V,
}

impl Bounds {
    fn new() -> Self {
        Self {
            lo: V::repeat(f64::INFINITY),
            hi: V::repeat(f64::NEG_INFINITY),
        }
    }

    pub fn around(center: V, radius: V) -> Self {
        Self {
            lo: center - radius,
            hi: center + radius,
        }
    }

    pub fn extend(&mut self, p: V) {
        self.lo = self.lo.inf(&p);
        self.hi = self.hi.sup(&p);
    }

    fn entry(&self, ray: &Ray, mut far: f64) -> Option<f64> {
        let mut near = ray.min;
        for i in 0..3 {
            let d = ray.dir[i];
            let x = ray.origin[i];
            if d == 0. {
                if x < self.lo[i] || x > self.hi[i] {
                    return None;
                }
            } else {
                let a = (self.lo[i] - x) / d;
                let b = (self.hi[i] - x) / d;
                near = near.max(a.min(b));
                far = far.min(a.max(b));
                if near > far {
                    return None;
                }
            }
        }
        Some(near)
    }
}

enum Children {
    Leaf(usize, usize),
    Pair(usize, usize),
}
struct Branch {
    bounds: Bounds,
    children: Children,
}

pub(super) trait Bounded {
    fn center(&self) -> V;
    fn include(&self, bounds: &mut Bounds);
}

pub(super) struct Tree<T> {
    pub items: Vec<T>,
    nodes: Vec<Branch>,
}

impl<T: Bounded> Tree<T> {
    pub fn new(items: Vec<T>) -> Self {
        let n = items.len();
        assert!(n > 0);
        let mut tree = Tree {
            items,
            nodes: Vec::new(),
        };
        tree.split(0, n);
        tree
    }

    pub fn bounds(&self) -> Bounds {
        self.nodes[0].bounds
    }

    fn split(&mut self, start: usize, end: usize) -> usize {
        let mut bounds = Bounds::new();
        let mut centers = Bounds::new();
        let slice = &mut self.items[start..end];
        for item in slice.iter() {
            centers.extend(item.center());
            item.include(&mut bounds);
        }
        // A planar box may have zero thickness. Include the rounding
        // uncertainty in reconstructing vertices and projecting onto axes.
        let margin = V::repeat(32. * f64::EPSILON * bounds.lo.amax().max(bounds.hi.amax()));
        bounds.lo -= margin;
        bounds.hi += margin;
        let i = self.nodes.len();
        self.nodes.push(Branch {
            bounds,
            children: Children::Leaf(start, end),
        });
        if slice.len() > 6 {
            let axis = (centers.hi - centers.lo).iamax();
            let mid = slice.len() / 2;
            slice.select_nth_unstable_by(mid, |a, b| a.center()[axis].total_cmp(&b.center()[axis]));
            let left = self.split(start, start + mid);
            let right = self.split(start + mid, end);
            self.nodes[i].children = Children::Pair(left, right);
        }
        i
    }

    /// Each leaf tightens the distance limit and keeps its closest hit
    /// in the caller's local accumulator.
    pub fn traverse(&self, ray: &Ray, max: f64, mut visit: impl FnMut(&[T], f64) -> f64) {
        if self.bounds().entry(ray, max).is_some() {
            self.visit(0, ray, max, &mut visit);
        }
    }

    fn visit(&self, i: usize, ray: &Ray, max: f64, leaf: &mut impl FnMut(&[T], f64) -> f64) -> f64 {
        match self.nodes[i].children {
            Children::Leaf(start, end) => leaf(&self.items[start..end], max),
            Children::Pair(a, b) => {
                let ea = self.nodes[a].bounds.entry(ray, max);
                let eb = self.nodes[b].bounds.entry(ray, max);
                let (first, second, distance) = match (ea, eb) {
                    (None, None) => return max,
                    (Some(_), None) => return self.visit(a, ray, max, leaf),
                    (None, Some(_)) => return self.visit(b, ray, max, leaf),
                    (Some(x), Some(y)) if x <= y => (a, b, y),
                    (Some(x), Some(_)) => (b, a, x),
                };
                let limit = self.visit(first, ray, max, leaf);
                if distance < limit {
                    self.visit(second, ray, limit, leaf)
                } else {
                    limit
                }
            }
        }
    }
}

struct Instance {
    index: usize,
    bounds: Bounds,
}

impl Bounded for Instance {
    fn center(&self) -> V {
        0.5 * self.bounds.lo + 0.5 * self.bounds.hi
    }
    fn include(&self, bounds: &mut Bounds) {
        bounds.extend(self.bounds.lo);
        bounds.extend(self.bounds.hi);
    }
}

#[derive(Default)]
pub(super) struct Index {
    native: Native,
    #[cfg(feature = "embree")]
    accelerated: Option<embree::Accelerator>,
}

impl Index {
    pub fn build(objects: &[Object]) -> Result<Self> {
        let backend = std::env::var("HOLDMYDEWAR_RAY_BACKEND");
        let backend = match backend.as_deref() {
            Ok(value @ ("auto" | "rust" | "embree")) => value,
            Err(std::env::VarError::NotPresent) => "auto",
            _ => bail!("set HOLDMYDEWAR_RAY_BACKEND to auto, embree or rust"),
        };
        let meshes = objects
            .iter()
            .any(|(shape, _)| matches!(shape, Primitive::Mesh(_)));
        #[cfg(feature = "embree")]
        let accelerated = match (meshes, backend) {
            (true, "embree") => Some(embree::Accelerator::build(objects)?),
            (true, "auto") => embree::Accelerator::build(objects).ok(),
            _ => None,
        };
        #[cfg(not(feature = "embree"))]
        if meshes && backend == "embree" {
            bail!("this build does not include Embree");
        }
        Ok(Self {
            native: Native::build(objects, |_| true),
            #[cfg(feature = "embree")]
            accelerated,
        })
    }

    #[cfg(test)]
    pub fn has_native_tree(&self) -> bool {
        self.native.tree.is_some()
    }

    pub fn enabled(&self) -> bool {
        #[cfg(feature = "embree")]
        if self.accelerated.is_some() {
            return true;
        }
        self.native.tree.is_some()
    }

    pub fn nearest<P: Site>(&self, ray: &Ray, objects: &[Object]) -> Option<Hit<P>> {
        #[cfg(feature = "embree")]
        if let Some(scene) = &self.accelerated {
            if let Ok(hit) = scene.nearest(ray, objects) {
                return hit;
            }
        }
        self.native.nearest(ray, objects)
    }
}

/// Keep object identifiers independent of the median-split ordering.
/// Infinite panels are tested separately. Small scenes use a direct scan.
#[derive(Default)]
struct Native {
    tree: Option<Tree<Instance>>,
    direct: Vec<usize>,
}

impl Native {
    fn build(objects: &[Object], include: impl Fn(&Primitive) -> bool) -> Self {
        let mut direct = Vec::new();
        let mut finite = Vec::new();
        for (index, (shape, _)) in objects.iter().enumerate() {
            if !include(shape) {
                continue;
            }
            if let Some(bounds) = shape.bounds() {
                finite.push(Instance { index, bounds });
            } else {
                direct.push(index);
            }
        }
        let tree = if finite.len() > 8 {
            Some(Tree::new(finite))
        } else {
            direct.extend(finite.into_iter().map(|item| item.index));
            direct.sort_unstable();
            None
        };
        Self { tree, direct }
    }

    #[inline]
    fn nearest<P: Site>(&self, ray: &Ray, objects: &[Object]) -> Option<Hit<P>> {
        let mut index = usize::MAX;
        let mut best = f64::INFINITY;
        let mut normal = V::zeros();
        let mut site = P::default();
        let mut consider = |i: usize, limit: f64| {
            if let Some((t, n, point)) = objects[i].0.hit(ray, limit) {
                if t < best || (t == best && i < index) {
                    (index, best, normal, site) = (i, t, n, point);
                }
                // Distances are positive. Allow an exact tie in a later
                // branch so the earlier object in input order always wins.
                best.next_up()
            } else {
                limit
            }
        };
        let mut limit = f64::INFINITY;
        for &i in &self.direct {
            limit = consider(i, limit);
        }
        if let Some(tree) = &self.tree {
            tree.traverse(ray, limit, |items, mut far| {
                for item in items {
                    far = consider(item.index, far);
                }
                far
            });
        }
        best.is_finite().then_some((index, best, normal, site))
    }
}

#[cfg(test)]
fn scan(
    ray: &Ray,
    objects: &[(super::Primitive, [super::Finish; 2])],
) -> Option<(usize, f64, V, ())> {
    let mut best = f64::INFINITY;
    let mut result = None;
    for (i, (shape, _)) in objects.iter().enumerate() {
        if let Some((t, normal, ())) = shape.hit(ray, best) {
            result = Some((i, t, normal, ()));
            best = t;
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rays::{mesh::Mesh, Finish, Frame, Primitive, Shape};
    use fastrand::Rng;

    const FINISH: [Finish; 2] = [Finish {
        source: 0,
        epsilon: 0.5,
        specular: 0.,
    }; 2];

    #[test]
    fn hierarchy_matches_full_scan_for_mixed_objects() {
        let mut rng = Rng::with_seed(14448);
        let random = |r: &mut Rng| V::new(r.f64() - 0.5, r.f64() - 0.5, r.f64() - 0.5);
        let mut objects = vec![];
        for i in 0..125 {
            let c = random(&mut rng);
            let axis = random(&mut rng).normalize();
            let f = Frame::new(c.into(), axis.into(), None).unwrap();
            let shape = match i % 5 {
                0 => Primitive::Plane(
                    f,
                    Some(Shape::Rectangle {
                        width_m: 0.2,
                        height_m: 0.08,
                    }),
                    vec![],
                ),
                1 => Primitive::Cylinder(c, axis, 0.03, 0.08),
                2 => Primitive::Sphere(c, 0.064),
                3 => Primitive::Plane(f, Some(Shape::Disk { radius_m: 0.08 }), vec![]),
                _ => Primitive::Mesh(
                    Mesh::triangles(&[[
                        c.into(),
                        (c + 0.12 * f.x).into(),
                        (c - 0.14 * f.y).into(),
                    ]])
                    .unwrap(),
                ),
            };
            objects.push((shape, FINISH));
        }
        let index = Index::build(&objects).unwrap();
        assert!(index.native.tree.is_some());
        #[cfg(feature = "embree")]
        if std::env::var_os("HOLDMYDEWAR_RAY_BACKEND").is_none() {
            assert!(index.accelerated.is_some());
        }
        let mut hits = [false; 5];
        for _ in 0..16000 {
            let ray = Ray {
                origin: random(&mut rng) * 1.6,
                dir: random(&mut rng).normalize(),
                min: 1e-12,
            };
            let direct = scan(&ray, &objects);
            assert_eq!(index.nearest(&ray, &objects), direct);
            if let Some((id, _, _, ())) = direct {
                hits[id % 5] = true;
            }
        }
        assert!(hits.iter().all(|&v| v));
    }

    #[test]
    fn parallel_slab_rays_and_exact_ties_keep_input_order() {
        let panel = |size: Option<f64>| {
            (
                Primitive::Plane(
                    Frame::new([0., 0., 1.], [0., 0., 1.], None).unwrap(),
                    size.map(|radius_m| Shape::Disk { radius_m }),
                    vec![],
                ),
                FINISH,
            )
        };
        let mut objects = vec![panel(Some(1.)), panel(None)];
        for i in 0..25 {
            objects.push(panel(Some(1. + i as f64)));
        }
        for _ in 0..2 {
            let index = Index::build(&objects).unwrap();
            assert!(index.native.tree.is_some());
            for x in [0., 1., 1.000001, 5., 50.] {
                let ray = Ray {
                    origin: V::new(x, 0., 0.),
                    dir: V::z(),
                    min: 1e-10,
                };
                assert_eq!(index.nearest(&ray, &objects), scan(&ray, &objects));
            }
            objects.swap(0, 1);
        }
    }
}
