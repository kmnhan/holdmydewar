//! Angular integration for an unobstructed black hemisphere or a
//! single parallel rectangular opening. The remaining integral over the
//! receiver uses positive triangle quadrature, independent of the tracer.
use super::{
    optics::{Catalog, Data},
    Radiation,
};
use crate::{
    mesh::{contact::interface::NONLINEAR, Mesh},
    rays::{
        spatial::{Block, Deposit},
        Frame, Geometry, Shape,
    },
};
use anyhow::{ensure, Result};
use nalgebra::Vector3 as Vec3;
use std::f64::consts::TAU;

mod rectangle;

type V = Vec3<f64>;

#[derive(Clone)]
pub(super) struct Plane {
    window: Option<Window>,
    mask: bool,
    limit: usize,
}
#[derive(Clone)]
struct Window {
    center: V,
    x: V,
    y: V,
    w: f64,
    h: f64,
    gap: f64,
}

impl Window {
    fn subdivide(&self, points: [V; 3]) -> bool {
        // Resolve the footprint even if all initial quadrature points
        // miss it. The angular kernel varies over the gap length nearby.
        let mut diameter2 = 0.0_f64;
        for i in 0..3 {
            diameter2 = diameter2.max((points[i] - points[(i + 1) % 3]).norm_squared());
        }
        let gap = |axis: V, half: f64| {
            let x = points.map(|p| (p - self.center).dot(&axis));
            let lo = x.into_iter().fold(f64::INFINITY, f64::min);
            let hi = x.into_iter().fold(f64::NEG_INFINITY, f64::max);
            (lo - half).max(-hi - half).max(0.)
        };
        diameter2
            > 0.25 * (self.gap.powi(2) + gap(self.x, self.w).powi(2) + gap(self.y, self.h).powi(2))
    }
}

impl Plane {
    pub fn detect(rad: &Radiation, cat: &Catalog, meshes: &[Mesh]) -> Result<Option<Self>> {
        if cat.skins.len() != 1 || !rad.bodies.is_empty() || rad.reservoirs.len() > 1 {
            return Ok(None);
        }
        let s = &cat.skins[0];
        let mesh = &meshes[s.mesh];
        let triangles = s.triangles(meshes);
        let points = |t: [usize; 3]| t.map(|i| V::from(mesh.vertices_m[i]));
        let [a, b, c] = points(triangles[0]);
        let n = (b - a).cross(&(c - a)).normalize();
        let eps = rad.sampling.epsilon_m;
        for &f in triangles {
            let [p, q, r] = points(f);
            if (q - p).cross(&(r - p)).normalize().dot(&n) < 1. - 1e-12
                || [p, q, r]
                    .iter()
                    .any(|v| (v - a).dot(&n).abs() > eps.min(1e-12))
            {
                return Ok(None);
            }
        }
        let mut plane = Self {
            window: None,
            mask: false,
            limit: rad.sampling.max_deposits,
        };
        if let Some(mask) = rad.reservoirs.first() {
            let Geometry::Panel {
                center_m,
                normal,
                x_axis,
                boundary: None,
                holes,
            } = &mask.geometry
            else {
                return Ok(None);
            };
            let f = Frame::new(*center_m, *normal, *x_axis)?;
            let gap = (f.center - a).dot(&n);
            if f.normal.cross(&n).norm() > 1e-12 || gap <= eps {
                return Ok(None);
            }
            plane.mask = true;
            if !holes.is_empty() {
                let hole = &holes[0];
                let Shape::Rectangle { width_m, height_m } = hole.shape else {
                    return Ok(None);
                };
                if holes.len() != 1 {
                    return Ok(None);
                }
                plane.window = Some(Window {
                    center: f.center + hole.offset_m[0] * f.x + hole.offset_m[1] * f.y,
                    x: f.x,
                    y: f.y,
                    w: width_m * 0.5,
                    h: height_m * 0.5,
                    gap,
                });
            }
        }
        ensure!(
            rad.environment.is_some() || (plane.mask && plane.window.is_none()),
            "open hemisphere requires radiation.environment"
        );
        Ok(Some(plane))
    }

    pub fn integrate(&self, cat: Catalog, meshes: &[Mesh]) -> Result<Option<Data>> {
        let s = &cat.skins[0];
        let vertices = &meshes[s.mesh].vertices_m;
        let mut block = Block {
            source: 1,
            ..Block::default()
        };
        for (face, t) in s.triangles(meshes).iter().enumerate() {
            let [a, b, c] = t.map(|j| V::from(vertices[j]));
            let area = 0.5 * (b - a).cross(&(c - a)).norm() * s.emissivity;
            let world = |v: V| a + v[1] * (b - a) + v[2] * (c - a);
            let mut stack = vec![([V::x(), V::y(), V::z()], area, 0)];
            while let Some((tri, w, depth)) = stack.pop() {
                if self
                    .window
                    .as_ref()
                    .is_some_and(|r| r.subdivide(tri.map(world)))
                {
                    ensure!(
                        depth < 24,
                        "extreme aspect ratio in planar quadrature. Use guided rays"
                    );
                    let [l, m, n] = tri;
                    let (lm, mn, nl) = ((l + m) / 2., (m + n) / 2., (n + l) / 2.);
                    for sub in [[l, lm, nl], [m, mn, lm], [n, nl, mn], [lm, mn, nl]] {
                        stack.push((sub, 0.25 * w, depth + 1));
                    }
                    continue;
                }
                for ([x, y, z], q) in NONLINEAR {
                    let u = x * tri[0] + y * tri[1] + z * tri[2];
                    let [open, blocked] = match &self.window {
                        Some(r) => r.fractions(world(u)),
                        None if self.mask => [0., 1.],
                        None => [1., 0.],
                    };
                    ensure!(
                        (0.0..=1.).contains(&open) && (0.0..=1.).contains(&blocked),
                        "invalid view factor for a parallel opening. Check the gap and dimensions"
                    );
                    for (target, weight) in [(0, open), (2, blocked)] {
                        if weight > 0. {
                            if block.samples.len() == self.limit {
                                return Ok(None);
                            }
                            block.samples.push(Deposit {
                                origin: [u[1], u[2]],
                                hit: [0.; 2],
                                weight: q * w * weight,
                                a: face as u32,
                                b: 0,
                                target,
                                history: 0,
                            });
                        }
                    }
                }
            }
        }
        let mut d = Data::new(cat, vec![block], 1, 0)?;
        d.plane = Some(self.clone());
        Ok(Some(d))
    }
}

// A randomized low-discrepancy sequence in each triangle. Independent
// shifts across batches let the thermal jackknife include area sampling.
fn radical<const BASE: usize>(mut k: usize) -> f64 {
    let mut x = 0.;
    let mut w = 1.;
    while k != 0 {
        w /= BASE as f64;
        x += (k % BASE) as f64 * w;
        k /= BASE;
    }
    x
}

impl Window {
    // Change angular variables to s = x/sqrt(H²+x²) and
    // φ = atan(y/sqrt(H²+x²)). Cosine-weighted solid angle becomes
    // ds cos²(φ) dφ / π. Sample s over the opening and marginalize φ.
    // All points in this vertical slice see the same black environment.
    fn guided(&self, p: V, xi: f64, scene: &crate::rays::spatial::Scene) -> Option<f64> {
        let d = self.center - p;
        let (x, y) = (self.x.dot(&d), self.y.dot(&d));
        let project = |u: f64| u / (u * u + self.gap * self.gap).sqrt();
        let (lo, hi) = (project(x - self.w), project(x + self.w));
        if (hi - lo) < 1e-10 {
            return None;
        }
        let s = lo + xi * (hi - lo);
        let width = self.gap / ((1. - s) * (1. + s)).sqrt();
        let integral = |v: f64| (v / width).atan() + v * width / (v * v + width * width);
        let dy = integral(y + self.h) - integral(y - self.h);
        let w = (hi - lo) * dy / TAU;
        // The cross section is homogeneous. Test a representative ray
        // against the same scene geometry used by general transport.
        let delta = d + self.x * (s * width - x);
        // A saturated projection can round away the entire complement.
        // Fall back to ordinary transport and its missing-pair diagnostic.
        if dy < 1e-10 || !(0.0 < w && w < 1.) || !scene.open(p, delta) {
            None
        } else {
            Some(w)
        }
    }
}

impl Plane {
    pub fn has_window(&self) -> bool {
        self.window.is_some()
    }

    /// The general tracer remains the fallback for insufficient strata,
    /// ill-conditioned projections, complex obstructions and reflections.
    pub fn sample(
        &self,
        cat: &Catalog,
        meshes: &[Mesh],
        scene: &crate::rays::spatial::Scene,
        req: &crate::rays::spatial::Request,
    ) -> Result<Option<Vec<Block>>> {
        use rayon::prelude::*;
        let s = &cat.skins[0];
        let faces = s.triangles(meshes);
        let n = req.histories;
        let Some(window) = &self.window else {
            return scene.trace(req);
        };
        if n < faces.len() {
            return scene.trace(req);
        }
        if 2 * n * req.batches > req.max_deposits {
            return Ok(None);
        }
        let mut cumulative = 0.;
        let mut start = 0;
        let strata = faces
            .iter()
            .enumerate()
            .map(|(i, tri)| {
                let [a, b, c] = tri.map(|v| V::from(meshes[s.mesh].vertices_m[v]));
                let fraction = (b - a).cross(&(c - a)).norm() / (2. * s.area);
                cumulative += fraction;
                let stop = if i + 1 == faces.len() {
                    n
                } else {
                    i + 1 + ((n - faces.len()) as f64 * cumulative.min(1.)).round() as usize
                };
                let count = stop - start;
                start = stop;
                (a, b - a, c - a, count, n as f64 * fraction / count as f64)
            })
            .collect::<Vec<_>>();
        let batches = (0..req.batches)
            .into_par_iter()
            .map(|batch| -> Option<Block> {
                let mut rng = fastrand::Rng::with_seed(
                    req.seed
                        .wrapping_add((batch as u64).wrapping_mul(0x9e3779b97f4a7c15)),
                );
                let mut block = Block {
                    source: 1,
                    batch,
                    histories: n,
                    guided: n as u64,
                    origins: n as u64,
                    stratified: true,
                    samples: Vec::with_capacity(2 * n),
                    ..Block::default()
                };
                let mut history = 0;
                for (face, &(a, u, v, count, ratio)) in strata.iter().enumerate() {
                    let shift = [rng.f64(), rng.f64(), rng.f64()];
                    for k in 0..count {
                        let x = (shift[0] + radical::<2>(k)).fract().sqrt();
                        let y = (shift[1] + radical::<3>(k)).fract();
                        let z = (shift[2] + radical::<5>(k)).fract();
                        let origin = [x * (1. - y), x * y];
                        let p = a + origin[0] * u + origin[1] * v;
                        let fraction = window.guided(p, z, scene)?;
                        // Every complementary direction terminates on the mask.
                        // The two contributions have exactly the original weight.
                        history += 1;
                        for (target, w) in [(0, fraction), (2, 1. - fraction)] {
                            block.samples.push(Deposit {
                                origin,
                                hit: [0.; 2],
                                a: face as u32,
                                b: 0,
                                history,
                                target,
                                weight: w * ratio,
                            });
                        }
                    }
                }
                Some(block)
            })
            .collect::<Option<Vec<_>>>();
        if batches.is_some() {
            Ok(batches)
        } else {
            scene.trace(req)
        }
    }
}
