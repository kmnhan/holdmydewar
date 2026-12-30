//! Assemble a Robin surface integral on one body or a pair of bodies.
//! With constant h this is the exact P1 triangle mass matrix. Both sides
//! share a single quadrature, so the joint cannot create or destroy heat.
use super::{Contact, ContactResult, Mesh, Surface, Target};
use crate::law::Kernel;
use crate::mesh::{Edge, Patch};
use crate::{positive, Law};
use anyhow::{ensure, Context, Result};
use nalgebra::Vector3;
use std::collections::{BTreeMap, HashMap};

mod flux;
mod overlay;

pub(super) type Exterior = HashMap<[usize; 3], usize>;
pub(super) struct Layout<'a> {
    pub meshes: &'a [&'a Mesh],
    pub cells: &'a [Exterior],
    pub dof: &'a [Vec<usize>],
    pub ports: &'a BTreeMap<String, usize>,
}

struct Face {
    xyz: [[f64; 3]; 3],
    dof: [usize; 3],
    side: bool,
    area: f64,
}

impl Layout<'_> {
    fn faces(&self, surface: &Surface) -> Result<Vec<Face>> {
        let i = self
            .meshes
            .iter()
            .position(|m| m.name == surface.mesh)
            .with_context(|| format!("unknown contact mesh '{}'", surface.mesh))?;
        let m = &self.meshes[i];
        let patch = m
            .patches
            .iter()
            .find(|p| p.node() == surface.patch)
            .with_context(|| format!("missing contact patch '{}' on {}", surface.patch, m.name))?;
        let Patch::Surface { triangles, .. } = patch else {
            anyhow::bail!("contact '{}' requires a surface patch", surface.patch)
        };
        let mut result = Vec::with_capacity(triangles.len());
        for &tri in triangles {
            let mut key = tri;
            key.sort_unstable();
            let tet = m.tetrahedra[self.cells[i][&key]];
            let other = tet
                .into_iter()
                .find(|v| !tri.contains(v))
                .expect("valid tet");
            key.sort_unstable_by(|&a, &b| m.vertices_m[a].partial_cmp(&m.vertices_m[b]).unwrap());
            let xyz = key.map(|j| m.vertices_m[j]);
            let [a, b, c] = xyz.map(Vector3::from);
            let n = (b - a).cross(&(c - a));
            result.push(Face {
                xyz,
                dof: key.map(|j| self.dof[i][j]),
                side: n.dot(&(Vector3::from(m.vertices_m[other]) - a)) > 0.,
                area: 0.5 * n.norm(),
            });
        }
        result.sort_unstable_by(|a, b| a.xyz.partial_cmp(&b.xyz).unwrap());
        ensure!(
            result.windows(2).all(|w| w[0].xyz != w[1].xyz),
            "duplicate geometric contact facet"
        );
        Ok(result)
    }
}

struct Facet {
    a: [usize; 3],
    b: [usize; 3],
    area: f64,
    // Only nonmatching meshes need distinct interpolation weights.
    corners: Option<Box<Corners>>,
}

type Corners = [[[f64; 3]; 2]; 3];

// Symmetric triangle formulas with positive weights normalized to unit area.
// For a differential conductance proportional to T, the heat is quadratic
// and the weak-form nodal forces are cubic. Use degree five for power laws.
type Point = ([f64; 3], f64);
const LINEAR: [Point; 3] = [
    ([2. / 3., 1. / 6., 1. / 6.], 1. / 3.),
    ([1. / 6., 2. / 3., 1. / 6.], 1. / 3.),
    ([1. / 6., 1. / 6., 2. / 3.], 1. / 3.),
];
pub(super) const NONLINEAR: [Point; 7] = {
    const ROOT: f64 = 3.872_983_346_207_417; // sqrt(15)
    const A: f64 = (6. + ROOT) / 21.;
    const B: f64 = (6. - ROOT) / 21.;
    const U: f64 = (155. + ROOT) / 1200.;
    const V: f64 = (155. - ROOT) / 1200.;
    [
        ([1. / 3.; 3], 9. / 40.),
        ([1. - 2. * A, A, A], U),
        ([A, 1. - 2. * A, A], U),
        ([A, A, 1. - 2. * A], U),
        ([1. - 2. * B, B, B], V),
        ([B, 1. - 2. * B, B], V),
        ([B, B, 1. - 2. * B], V),
    ]
};

impl Facet {
    fn corners(&self) -> &Corners {
        const MATCHED: Corners = [[[1., 0., 0.]; 2], [[0., 1., 0.]; 2], [[0., 0., 1.]; 2]];
        self.corners.as_deref().unwrap_or(&MATCHED)
    }

    fn points(&self, nonlinear: bool) -> impl Iterator<Item = ([[f64; 3]; 2], f64)> + '_ {
        let rule: &[Point] = if nonlinear { &NONLINEAR } else { &LINEAR };
        rule.iter().map(|&(q, w)| {
            let sides = match &self.corners {
                None => [q; 2],
                Some(corners) => std::array::from_fn(|s| {
                    std::array::from_fn(|i| (0..3).map(|j| q[j] * corners[j][s][i]).sum())
                }),
            };
            (sides, w * self.area)
        })
    }
}

pub(super) fn trace(t: &[f64], ix: [usize; 3], w: [f64; 3]) -> f64 {
    let base = t[ix[0]];
    base + w[1] * (t[ix[1]] - base) + w[2] * (t[ix[2]] - base)
}

// Off-diagonal edge weights of g w wᵀ. The signed shape functions
// sum to zero, so the diagonal follows from the row sums.
#[inline]
pub(super) fn scatter(mass: &mut [[f64; 6]; 6], w: [f64; 6], g: f64) {
    for (i, row) in mass.iter_mut().enumerate() {
        for j in i + 1..6 {
            row[j] -= g * w[i] * w[j];
        }
    }
}

// Means of the positive and negative parts of an affine function on a
// triangle. Split at the zero line, so a small region carrying reversed
// heat does not disappear between quadrature points. The one-sign corner
// makes a triangle, the opposite side a quadrilateral split in two.
fn signed_means(mut q: [f64; 3]) -> (f64, f64) {
    q.sort_unstable_by(f64::total_cmp);
    let [a, b, c] = q;
    if a >= 0. {
        return ((a + b + c) / 3., 0.);
    }
    if c <= 0. {
        return (0., -(a + b + c) / 3.);
    }
    let one_negative = |x: f64, y: f64, z: f64| {
        let left = -x / (y - x);
        let negative = (-x / 3.) * left * (-x / (z - x));
        let positive = ((y + z) * (y / (y - x)) + z * left * (z / (z - x))) / 3.;
        (positive, negative)
    };
    if b >= 0. {
        one_negative(a, b, c)
    } else {
        let (neg, pos) = one_negative(-c, -b, -a);
        (pos, neg)
    }
}

pub(super) struct Interface {
    pub name: String,
    facets: Vec<Facet>,
    law: Kernel,
    pub nonlinear: bool,
}
impl Interface {
    pub fn build(c: &Contact, layout: &Layout) -> Result<Self> {
        positive("contact h_w_m2k", c.h_w_m2k)?;
        let law = match c.temperature {
            None => Law::Conductance { w_per_k: c.h_w_m2k },
            Some(temperature) => Law::PowerContact {
                g_ref_w_per_k: c.h_w_m2k,
                temperature,
                force_ratio: 1.,
            },
        }
        .compile()?;
        let source = layout.faces(&c.from)?;
        let mut facets = Vec::with_capacity(source.len());
        match &c.to {
            Target::Node { node } => {
                let j = layout.ports[node];
                for a in source {
                    facets.push(Facet {
                        a: a.dof,
                        b: [j; 3],
                        area: a.area,
                        corners: None,
                    });
                }
            }
            Target::Surface(s) => {
                ensure!(
                    s.mesh != c.from.mesh,
                    "a paired contact needs two separate parts"
                );
                let other = layout.faces(s)?;
                if source.len() == other.len()
                    && source.iter().zip(&other).all(|(a, b)| a.xyz == b.xyz)
                {
                    for (a, b) in source.into_iter().zip(other) {
                        ensure!(
                            a.side != b.side,
                            "contact faces point the same way. Check overlapping parts"
                        );
                        facets.push(Facet {
                            a: a.dof,
                            b: b.dof,
                            area: a.area,
                            corners: None,
                        });
                    }
                } else {
                    facets = overlay::intersect(&source, &other)?;
                }
            }
        }
        ensure!(!facets.is_empty(), "empty contact surface");
        Ok(Self {
            name: c.name.clone(),
            facets,
            law,
            nonlinear: c.temperature.is_some(),
        })
    }

    pub fn restrict(&self, limits: &mut [(f64, f64)]) {
        let (lo, hi) = self.law.limits();
        for f in &self.facets {
            for i in f.a.into_iter().chain(f.b) {
                limits[i] = (lo.max(limits[i].0), hi.min(limits[i].1));
            }
        }
    }

    pub fn check(&self, t: &[f64]) -> Result<()> {
        let (lo, hi) = self.law.limits();
        for facet in &self.facets {
            for i in facet.a.into_iter().chain(facet.b) {
                let temp = t[i];
                ensure!(
                    temp.is_finite() && temp >= lo && temp <= hi,
                    "contact {}: {temp} K outside [{lo}, {hi}] K",
                    self.name
                );
            }
        }
        Ok(())
    }

    pub fn add_edges(&self, t: &[f64], edges: &mut Vec<Edge>) {
        for f in &self.facets {
            // The signed shape functions interpolate Ta-Tb. Add the
            // off-diagonal entries of the joint matrix as pairwise differences.
            let ids = [f.a[0], f.a[1], f.a[2], f.b[0], f.b[1], f.b[2]];
            let mut mass = [[0.; 6]; 6];
            f.integrate(t, self.nonlinear, |[u, v], area| {
                let (a, b) = (trace(t, f.a, u), trace(t, f.b, v));
                let (q, da, _) = self.law.evaluate(a, b);
                let h = match &self.law {
                    // Keep a zero-temperature joint connected during the
                    // linear solve. The local jump and exact flux are zero.
                    Kernel::Joint(g, _) if a == 0. && b == 0. => *g,
                    _ if a == b => da,
                    _ => q / (a - b),
                };
                let w = [u[0], u[1], u[2], -v[0], -v[1], -v[2]];
                scatter(&mut mass, w, area * h);
            });
            for (i, row) in mass.iter().enumerate() {
                for (j, &g) in row.iter().enumerate().skip(i + 1) {
                    if ids[i] != ids[j] && g != 0. {
                        edges.push(Edge {
                            a: ids[i],
                            b: ids[j],
                            g,
                        });
                    }
                }
            }
        }
    }

    // Compare both flux fields at the same physical locations, including
    // cases where positive and negative changes cancel in the total watts.
    pub fn redistribution(&self, old: &[f64], new: &[f64]) -> (f64, f64) {
        let (mut change, mut prior, mut current) = (0., 0.0_f64, 0.);
        for f in &self.facets {
            if !self.nonlinear {
                let flux = |t: &[f64]| {
                    f.corners()
                        .map(|[u, v]| self.law.evaluate(trace(t, f.a, u), trace(t, f.b, v)).0)
                };
                let magnitude = |q| {
                    let (pos, neg) = signed_means(q);
                    f.area * (pos + neg)
                };
                let (a, b) = (flux(old), flux(new));
                prior += magnitude(a);
                current += magnitude(b);
                change += magnitude(std::array::from_fn(|i| b[i] - a[i]));
                continue;
            }
            f.integrate(new, true, |[u, v], area| {
                let power =
                    |t: &[f64]| area * self.law.evaluate(trace(t, f.a, u), trace(t, f.b, v)).0;
                let (a, b) = (power(old), power(new));
                change += (a - b).abs();
                prior += a.abs();
                current += b.abs();
            });
        }
        (change, prior.max(current))
    }

    /// Portions of the signed from-to flux landing directly on a clamp.
    /// Use the assembly rule for the product of shape weights and flux.
    pub fn clamped(&self, t: &[f64], held: &[f64]) -> (f64, f64) {
        let (mut a, mut b) = (0., 0.);
        for f in &self.facets {
            f.integrate(t, self.nonlinear, |[u, v], area| {
                let q = area * self.law.evaluate(trace(t, f.a, u), trace(t, f.b, v)).0;
                a += q * trace(held, f.a, u);
                b += q * trace(held, f.b, v);
            });
        }
        (a, b)
    }

    pub fn report(&self, t: &[f64]) -> Result<ContactResult> {
        self.check(t)?;
        let mut result = ContactResult {
            area_m2: 0.,
            triangles: self.facets.len(),
            heat_w: 0.,
            forward_w: 0.,
            reverse_w: 0.,
            from_mean_k: 0.,
            to_mean_k: 0.,
            minimum_flux_w_m2: f64::INFINITY,
            maximum_flux_w_m2: f64::NEG_INFINITY,
        };
        for f in &self.facets {
            result.area_m2 += f.area;
            let mut sample = |[u, v]: [[f64; 3]; 2], area: f64| {
                let (a, b) = (trace(t, f.a, u), trace(t, f.b, v));
                let flux = self.law.evaluate(a, b).0;
                result.heat_w += area * flux;
                result.from_mean_k += area * a;
                result.to_mean_k += area * b;
                flux
            };
            let (low, high) = if self.nonlinear {
                f.integrate(t, true, |uv, area| {
                    let flux = sample(uv, area);
                    result.forward_w += area * flux.max(0.);
                    result.reverse_w += area * (-flux).max(0.);
                });
                f.flux_limits(&self.law, t)
            } else {
                let q = f.corners().map(|uv| sample(uv, f.area / 3.));
                let (pos, neg) = signed_means(q);
                result.forward_w += f.area * pos;
                result.reverse_w += f.area * neg;
                (
                    q.into_iter().fold(f64::INFINITY, f64::min),
                    q.into_iter().fold(f64::NEG_INFINITY, f64::max),
                )
            };
            result.minimum_flux_w_m2 = result.minimum_flux_w_m2.min(low);
            result.maximum_flux_w_m2 = result.maximum_flux_w_m2.max(high);
        }
        positive("contact area", result.area_m2)?;
        result.from_mean_k /= result.area_m2;
        result.to_mean_k /= result.area_m2;
        ensure!(
            result.heat_w.is_finite()
                && result.minimum_flux_w_m2.is_finite()
                && result.maximum_flux_w_m2.is_finite()
                && result.forward_w.is_finite()
                && result.reverse_w.is_finite()
                && result.from_mean_k.is_finite()
                && result.to_mean_k.is_finite(),
            "nonfinite integrated contact heat or temperature"
        );
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integrating_both_directions_resolves_a_small_reversed_corner() {
        // Zero line cuts both edges 1/10 of the way from the -1 corner.
        // Negative triangle has 1/100 of the area and mean magnitude 1/3.
        for q in [[-1., 9., 9.], [9., -1., 9.], [9., 9., -1.]] {
            let (p, n) = signed_means(q);
            assert!((n - 1. / 300.).abs() < 1e-14);
            assert!((p - n - 17. / 3.).abs() < 1e-14);
            assert_eq!(signed_means(q.map(|x| -x)), (n, p));
        }
        for q in [[-5., -2., 7.], [-0.5, 2., 3.], [0., 0., 0.], [-3., 0., 1.]] {
            let (p, n) = signed_means(q);
            assert!((p - n - q.iter().sum::<f64>() / 3.).abs() < 1e-14);
            assert!(p >= 0. && n >= 0.);
        }
    }

    #[test]
    fn triangle_moments_through_the_claimed_degree() {
        let factorial = |n: i32| (1..=n).product::<i32>() as f64;
        for (rule, degree) in [(&LINEAR[..], 2), (&NONLINEAR[..], 5)] {
            for i in 0..=degree {
                for j in 0..=degree - i {
                    for k in 0..=degree - i - j {
                        let exact = 2. * factorial(i) * factorial(j) * factorial(k)
                            / factorial(i + j + k + 2);
                        let value = rule
                            .iter()
                            .map(|([x, y, z], w)| w * x.powi(i) * y.powi(j) * z.powi(k))
                            .sum::<f64>();
                        assert!((value - exact).abs() < 1e-14);
                    }
                }
            }
        }
    }
}
