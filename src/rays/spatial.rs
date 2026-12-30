//! Temperature-independent transport. Source 0 is the environment, and
//! source i + 1 is object i. Keep split starts and reflected deposits of
//! a primary history in one batch for uncertainty estimates.
use super::{
    bvh, geometry::Site, transport::Recorder, ApertureSampling, Finish, Geometry, Sampling, World,
};
use crate::{fraction, positive};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use std::{
    path::Path,
    sync::atomic::{AtomicUsize, Ordering},
};

pub(crate) enum Kind {
    /// Outward hemisphere of the boundary of a solid.
    Mesh,
    /// Prescribed black background or mask, sampled by reciprocity.
    Boundary,
    /// A finite, isothermal emitter with two identical coatings.
    Body,
}

pub(crate) struct Object {
    pub geometry: Geometry,
    pub emissivity: f64,
    pub specular: f64,
    pub kind: Kind,
}

pub(crate) struct Scene {
    world: World,
    mesh_count: usize,
    // Emissivity times launch area per side, zero for a non-launching boundary.
    pub scales: Vec<f64>,
    sides: Vec<(usize, bool)>,
}

#[derive(Clone, Copy, Default, Debug)]
pub(crate) struct Point {
    pub face: u32,
    pub uv: [f64; 2],
}
impl Site for Point {
    #[inline(always)]
    fn on_face(face: usize, u: f64, v: f64) -> Self {
        Self {
            face: face as u32,
            uv: [u, v],
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Deposit {
    pub origin: [f64; 2],
    pub hit: [f64; 2],
    pub weight: f64,
    pub a: u32,
    pub b: u32,
    pub target: u32,
    pub history: u32,
}

#[derive(Default, Clone)]
pub(crate) struct Block {
    pub source: usize,
    pub batch: usize,
    pub histories: usize,
    pub remaining: f64,
    pub hits: u64,
    pub stratified: bool,
    pub guided: u64,
    pub origins: u64,
    pub samples: Vec<Deposit>,
    pub merged: usize,
}

#[derive(Clone, Copy, Default)]
struct Return {
    history: usize,
    origin: Point,
    tail: Option<usize>,
}

struct Save<'a> {
    returns: Vec<Return>,
    selection: fastrand::Rng,
    block: Block,
    mesh_count: usize,
    back: Option<usize>,
    used: &'a AtomicUsize,
    limit: usize,
    overflow: bool,
}

impl Recorder for Save<'_> {
    type Point = Point;
    const LOCAL: bool = true;
    #[inline(always)]
    fn record(
        &mut self,
        history: usize,
        origin: Point,
        target: usize,
        back: bool,
        hit: Point,
        weight: f64,
    ) {
        if back && target > 0 && target <= self.mesh_count {
            self.back = Some(target);
        }
        if weight <= 0. || self.overflow {
            return;
        }
        // Keep the first deposit at each target intact. For repeated
        // absorptions at that target from the same launch, draw one
        // endpoint proportional to its weight and carry their total.
        // This preserves each primary's per-surface budget exactly and
        // the spatial integral in expectation, without changing the path.
        if let Some(slot) = self.returns.get_mut(target) {
            if slot.history != history
                || slot.origin.face != origin.face
                || slot.origin.uv != origin.uv
            {
                *slot = Return {
                    history,
                    origin,
                    tail: None,
                };
            } else if let Some(k) = slot.tail {
                let sample = &mut self.block.samples[k];
                sample.weight += weight;
                if self.selection.f64() * sample.weight < weight {
                    sample.b = hit.face;
                    sample.hit = hit.uv;
                }
                self.block.merged += 1;
                return;
            } else {
                slot.tail = Some(self.block.samples.len());
            }
        }
        // Charge full chunks during tracing, the final partial one at the
        // end of a block. No per-deposit atomic contention.
        let records = &mut self.block.samples;
        if records.len() % 128 == 127
            && self.used.fetch_add(128, Ordering::Relaxed) + 128 > self.limit
        {
            self.overflow = true;
            return;
        }
        records.push(Deposit {
            origin: origin.uv,
            hit: hit.uv,
            weight,
            a: origin.face,
            b: hit.face,
            target: target as u32,
            history: history as u32,
        });
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Request {
    pub histories: usize, // per batch per side
    pub batches: usize,
    pub seed: u64,
    pub max_bounces: usize,
    pub min_weight: f64,
    pub max_deposits: usize,
    pub compact_reflections: bool,
}

impl Scene {
    pub fn build(
        objects: Vec<Object>,
        guidance: &ApertureSampling,
        epsilon: f64,
        base: &Path,
    ) -> Result<Self> {
        positive("ray epsilon", epsilon)?;
        ensure!(
            objects.len() < u32::MAX as usize,
            "too many optical objects"
        );
        let mut mesh_count = 0;
        let mut scales = vec![0.];
        let mut sides = Vec::new();
        let mut elements = Vec::with_capacity(objects.len());
        for (i, o) in objects.into_iter().enumerate() {
            fraction("emissivity", o.emissivity)?;
            fraction("specular fraction", o.specular)?;
            let shape = o
                .geometry
                .build(base)
                .with_context(|| format!("optical object {}", i + 1))?;
            let finish = Finish {
                source: i + 1,
                epsilon: o.emissivity,
                specular: o.specular,
            };
            if matches!(o.kind, Kind::Mesh) {
                ensure!(
                    mesh_count == i,
                    "mesh boundaries must precede isothermal objects"
                );
                mesh_count += 1;
            }
            let mut scale = 0.;
            if !matches!(o.kind, Kind::Boundary) && o.emissivity > 0. {
                let (area, _) = shape.sampling_data()?;
                scale = area * o.emissivity;
                sides.push((i, false));
                if matches!(o.kind, Kind::Body) {
                    sides.push((i, true));
                }
            }
            scales.push(scale);
            elements.push((shape, [finish; 2]));
        }
        let world = World {
            epsilon,
            guides: guidance.build(&elements, epsilon)?,
            guided_legs: guidance.max_guided_legs,
            index: bvh::Index::build(&elements)?,
            names: vec![],
            temperatures: vec![],
            objects: elements,
        };
        Ok(Self {
            world,
            mesh_count,
            scales,
            sides,
        })
    }

    /// Visibility test for a projected strip through one black aperture.
    /// Plane::detect has excluded other obstructions and self-view.
    pub fn open(&self, origin: super::V, delta: super::V) -> bool {
        let ray = super::Ray {
            origin,
            dir: delta.normalize(),
            min: self.world.epsilon,
        };
        self.world.objects[1]
            .0
            .hit::<()>(&ray, f64::INFINITY)
            .is_none()
    }

    pub fn launches(&self) -> usize {
        self.sides.len()
    }

    pub fn trace(&self, req: &Request) -> Result<Option<Vec<Block>>> {
        let sampling = Sampling {
            rays: req.histories,
            seed: req.seed,
            max_bounces: req.max_bounces,
            min_weight: req.min_weight,
            epsilon_m: self.world.epsilon,
        };
        sampling.validate()?;
        let used = AtomicUsize::new(0);
        let mut result = Vec::new();
        // Blocks have fixed stream IDs independent of the thread count.
        const SIZE: usize = 2048;
        let n = req.histories.div_ceil(SIZE);
        for (side, &(i, reverse)) in self.sides.iter().enumerate() {
            let launch = self.world.launch(i)?;
            let trace_block = |k: usize| -> Result<Option<Block>> {
                if used.load(Ordering::Relaxed) > req.max_deposits {
                    return Ok(None);
                }
                let count = (req.histories - (k % n) * SIZE).min(SIZE);
                let batch = k / n;
                let stream = (side as u64).wrapping_mul(0xd2b74407b1ce6e93)
                    ^ (batch as u64).wrapping_mul(0xca5a826395121157)
                    ^ (k % n) as u64;
                let seed = req
                    .seed
                    .wrapping_add(stream.wrapping_mul(0x9e3779b97f4a7c15));
                let mut save = Save {
                    returns: if req.compact_reflections {
                        vec![Return::default(); self.scales.len()]
                    } else {
                        vec![]
                    },
                    selection: fastrand::Rng::with_seed(seed ^ 0xa83d6fb159070d4c),
                    block: Block {
                        source: i + 1,
                        batch,
                        histories: count,
                        samples: Vec::with_capacity(count),
                        ..Block::default()
                    },
                    mesh_count: self.mesh_count,
                    back: None,
                    used: &used,
                    limit: req.max_deposits,
                    overflow: false,
                };
                let tally = if self.world.index.enabled() {
                    sampling.recorded::<false, true, _>(&launch, reverse, count, seed, &mut save)
                } else {
                    sampling.recorded::<false, false, _>(&launch, reverse, count, seed, &mut save)
                };
                if let Some(id) = save.back {
                    anyhow::bail!(
                        "ray hit the back of mesh surface {id} from optical object {}. \
                         Check missing boundaries, intersections and outward normals",
                        i + 1
                    );
                }
                let mut block = save.block;
                used.fetch_add(block.samples.len() % 128, Ordering::Relaxed);
                if save.overflow || used.load(Ordering::Relaxed) > req.max_deposits {
                    return Ok(None);
                }
                block.remaining = tally.remaining;
                block.hits = tally.hits;
                block.guided = tally.guided;
                block.origins = tally.origins;
                Ok(Some(block))
            };
            let blocks = (0..n * req.batches)
                .into_par_iter()
                .map(trace_block)
                .collect::<Result<Vec<_>>>()?;
            if used.load(Ordering::Relaxed) > req.max_deposits {
                return Ok(None);
            }
            result.extend(blocks.into_iter().flatten());
        }
        Ok(Some(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plate(z: f64, up: bool) -> Vec<[[f64; 3]; 3]> {
        let mut triangles = vec![];
        for i in 0..4 {
            for j in 0..4 {
                let point = |x: u32, y: u32| [(i + x) as f64 / 4., (j + y) as f64 / 4., z];
                let (a, b, c, d) = (point(0, 0), point(1, 0), point(1, 1), point(0, 1));
                for mut tri in [[a, b, c], [a, c, d]] {
                    if !up {
                        tri.swap(1, 2);
                    }
                    triangles.push(tri);
                }
            }
        }
        triangles
    }

    #[test]
    fn spatial_deposition_matches_the_original_tracer_for_the_same_histories() {
        use crate::rays::{Hole, Shape};
        // A split launch and an absorbing specular reflector exercise both
        // guided starts, returns to the original patch and escaping paths.
        let objects = vec![
            Object {
                geometry: Geometry::Triangles {
                    vertices_m: plate(0., true),
                },
                emissivity: 0.3,
                specular: 0.4,
                kind: Kind::Mesh,
            },
            Object {
                geometry: Geometry::Panel {
                    center_m: [0.5, 0.5, 0.05],
                    normal: [0., 0., -1.],
                    x_axis: None,
                    boundary: Some(Shape::Rectangle {
                        width_m: 1.2,
                        height_m: 1.2,
                    }),
                    holes: vec![Hole {
                        offset_m: [0., 0.],
                        shape: Shape::Disk { radius_m: 0.005 },
                    }],
                },
                emissivity: 0.2,
                specular: 0.8,
                kind: Kind::Body,
            },
        ];
        let mut scene =
            Scene::build(objects, &ApertureSampling::default(), 1e-10, Path::new(".")).unwrap();
        let req = Request {
            histories: 2048,
            batches: 1,
            seed: 213,
            max_bounces: 80,
            min_weight: 1e-8,
            max_deposits: 500000,
            compact_reflections: true,
        };
        let blocks = scene.trace(&req).unwrap().unwrap();
        assert_eq!(blocks.len(), 3);
        let b = &blocks[0];
        assert!(b.merged > 0 && b.guided > 0);
        // Supply the temperatures for the old node-level tally only
        // after the independent spatial histories have been collected.
        scene.world.names = vec!["room".into(), "mesh".into(), "mirror".into()];
        scene.world.temperatures = vec![300., 4., 45.];
        let launch = scene.world.launch(0).unwrap();
        let sampling = Sampling {
            rays: req.histories,
            seed: req.seed,
            max_bounces: req.max_bounces,
            min_weight: req.min_weight,
            epsilon_m: 1e-10,
        };
        let original =
            sampling.recorded::<false, false, _>(&launch, false, req.histories, req.seed, &mut ());
        assert_eq!(b.guided, original.guided);
        assert_eq!(b.origins, original.origins);
        assert_eq!(b.hits, original.hits);
        assert_eq!(b.remaining, original.remaining);
        for (j, w) in original.weights.iter().enumerate() {
            let mean = b
                .samples
                .iter()
                .filter(|p| p.target as usize == j)
                .map(|p| p.weight)
                .sum::<f64>()
                / req.histories as f64;
            assert!((mean - w.mean(req.histories as f64)).abs() < 2e-13);
        }
    }

    // Opposing 100–300 K gradients. The analytical exchange is zero in
    // total, +51.60717784 W on the left half of the first square, and a
    // first moment of −32.56013463 W m over the square. The mesh BVH
    // reorders the faces. Enable the scene BVH in the two-object case.
    #[test]
    fn opposed_gradients_keep_both_points_and_the_self_return_factor() {
        use crate::mesh::contact::coupled::reciprocal;
        for separate in [true, false] {
            let faces = if separate {
                vec![plate(0., true), plate(0.25, false)]
            } else {
                vec![[plate(0., true), plate(0.25, false)].concat()]
            };
            let mut objects: Vec<_> = faces
                .iter()
                .map(|v| Object {
                    geometry: Geometry::Triangles {
                        vertices_m: v.clone(),
                    },
                    emissivity: 1.,
                    specular: 0.,
                    kind: Kind::Mesh,
                })
                .collect();
            if separate {
                for i in 0..9 {
                    objects.push(Object {
                        geometry: Geometry::Sphere {
                            center_m: [10. + i as f64, 0., 0.],
                            radius_m: 0.1,
                        },
                        emissivity: 1.,
                        specular: 0.,
                        kind: Kind::Boundary,
                    });
                }
            }
            let scene =
                Scene::build(objects, &ApertureSampling::default(), 1e-10, Path::new(".")).unwrap();
            assert_eq!(scene.world.index.has_native_tree(), separate);
            let req = Request {
                histories: 32768,
                batches: 16,
                seed: 617,
                max_bounces: 16,
                min_weight: 1e-8,
                max_deposits: 1500000,
                compact_reflections: true,
            };
            let blocks = scene.trace(&req).unwrap().unwrap();
            let at = |i: usize, f: u32, [u, v]: [f64; 2]| {
                let [a, b, c] = faces[i - 1][f as usize];
                let x = a[0] + u * (b[0] - a[0]) + v * (c[0] - a[0]);
                (x, a[2])
            };
            let mut balance = 0.;
            let mut left = 0.;
            let mut moment = 0.;
            let mut nodal = [0.; 25];
            let mut area = 0.;
            for b in &blocks {
                let i = b.source;
                for p in &b.samples {
                    let j = p.target as usize;
                    if j == 0 || j > faces.len() {
                        continue;
                    }
                    let (x, z) = at(i, p.a, p.origin);
                    let (y, w) = at(j, p.b, p.hit);
                    assert_ne!(z, w);
                    let (a, c) = if z == 0. { (x, y) } else { (y, x) };
                    let da =
                        scene.scales[i] * reciprocal(scene.scales[i], scene.scales[j]) * p.weight
                            / (req.histories * req.batches) as f64;
                    let q =
                        crate::SIGMA * da * ((300. - 200. * c).powi(4) - (100. + 200. * a).powi(4));
                    balance += q;
                    area += da;
                    moment += a * q;
                    let (tri, [u, v]) = if z == 0. {
                        (faces[i - 1][p.a as usize], p.origin)
                    } else {
                        (faces[j - 1][p.b as usize], p.hit)
                    };
                    for (pt, weight) in tri.into_iter().zip([1. - u - v, u, v]) {
                        let node = (pt[0] * 4.) as usize + 5 * (pt[1] * 4.) as usize;
                        nodal[node] += weight * q;
                    }
                    if a < 0.5 {
                        left += q;
                    }
                }
            }
            println!(
                "separate {separate} area {area} balance {balance} left {left} moment {moment}"
            );
            assert!((area - 0.63203643001386).abs() < 0.003, "{area}");
            assert!(balance.abs() < 1.1, "{balance}");
            assert!((left - 51.60717784).abs() < 0.7, "{left}");
            let nodal_moment = nodal
                .iter()
                .enumerate()
                .map(|(k, p)| (k % 5) as f64 * 0.25 * p)
                .sum::<f64>();
            assert!((nodal_moment - moment).abs() < 1e-10);
            assert!((nodal.iter().sum::<f64>() - balance).abs() < 1e-10);
            assert!((nodal_moment + 32.56013463).abs() < 0.6, "{nodal_moment}");
        }
    }
}
