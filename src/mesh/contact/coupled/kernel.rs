//! Linear temperature traces on both ends of an optical path. Freezing the
//! secant of T^4 preserves the symmetric positive semidefinite weak form.
//! One short edge stencil per occupied face pair, independent of ray count.
use super::super::interface::{scatter, trace};
use crate::{mesh::Edge, SIGMA};
use std::collections::HashMap;

#[inline]
pub(super) fn slope(a: f64, b: f64) -> f64 {
    // At zero on both ends any finite secant gives exactly zero power.
    // Use the 0–1 K reference secant solely to keep a frozen solve anchored.
    if a == 0. && b == 0. {
        SIGMA
    } else {
        SIGMA * (a + b) * (a * a + b * b)
    }
}

#[inline]
pub(super) fn bary([u, v]: [f64; 2]) -> [f64; 3] {
    [1. - u - v, u, v]
}

// A face coupled to an isothermal endpoint needs only 21 weighted moments.
// All entries are degree <= 5 in (x,y,z). Homogenize with x+y+z=1 and
// index x^i y^j z^(n-i-j) in a packed triangle.
#[derive(Clone, Default)]
pub(super) struct Moments([f64; 21]);

const fn index(n: usize, i: usize, j: usize) -> usize {
    (2 * n + 3 - i) * i / 2 + j
}

impl Moments {
    pub(super) fn merge(&mut self, other: &Self, f: f64) {
        for (x, y) in self.0.iter_mut().zip(other.0) {
            *x += f * y;
        }
    }
    #[inline]
    pub(super) fn add(&mut self, uv: [f64; 2], area: f64) {
        let [x, y, z] = bary(uv);
        let mut pz = [1.; 6];
        for k in 1..=5 {
            pz[k] = pz[k - 1] * z;
        }
        let mut ax = area;
        for i in 0..=5 {
            let mut axy = ax;
            for j in 0..=5 - i {
                self.0[index(5, i, j)] += axy * pz[5 - i - j];
                axy *= y;
            }
            ax *= x;
        }
    }

    /// Signed watts leaving the free face. Use the same compressed
    /// weights for the uncertainty replicates as for the field solve.
    pub(super) fn outgoing(&self, t: [f64; 3], b: f64) -> f64 {
        let m = self.matrix(t, b);
        (0..3).map(|j| m[j][3] * (t[j] - b)).sum()
    }

    fn matrix(&self, t: [f64; 3], b: f64) -> [[f64; 6]; 6] {
        // Expand (a+b)(a²+b²) in the ten cubic monomials with
        // a=Σ λ_i t_i and constant b=Σ λ_i b.
        let b = if b == 0. && t == [0.; 3] { 1. } else { b };
        let mut coef = [0.; 10];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let count = |m| usize::from(i == m) + usize::from(j == m) + usize::from(k == m);
                    coef[index(3, count(0), count(1))] += (t[i] + b) * (t[j] * t[k] + b * b);
                }
            }
        }
        let mut m = [[0.; 6]; 6];
        for i in 0..3 {
            for j in i..3 {
                let dx = usize::from(i == 0) + usize::from(j == 0);
                let dy = usize::from(i == 1) + usize::from(j == 1);
                let mut v = 0.;
                for x in 0..=3 {
                    for y in 0..=3 - x {
                        v += coef[index(3, x, y)] * self.0[index(5, x + dx, y + dy)];
                    }
                }
                v *= SIGMA;
                // The row sum of the face mass matrix couples to the bath.
                m[i][3] += v;
                if i != j {
                    m[i][j] -= v;
                    m[j][3] += v;
                }
            }
        }
        m
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Sample {
    pub a: [f64; 2],
    pub b: [f64; 2],
    pub area: f64,
}

impl Sample {
    #[inline]
    fn scatter(self, t: &[f64], ids: [usize; 6], m: &mut [[f64; 6]; 6]) {
        let (u, v) = (bary(self.a), bary(self.b));
        let [i, j, k, l, p, q] = ids;
        let (a, b) = (trace(t, [i, j, k], u), trace(t, [l, p, q], v));
        let g = self.area * slope(a, b);
        scatter(m, [u[0], u[1], u[2], -v[0], -v[1], -v[2]], g);
    }
}

struct Stencil<T> {
    ids: [usize; 6],
    slots: [u32; 15],
    data: T,
}

#[derive(Default)]
pub(in super::super) struct Kernel {
    edges: Vec<Edge>,
    baths: Vec<Stencil<Moments>>,
    pairs: Vec<Stencil<std::ops::Range<usize>>>,
    samples: Vec<Sample>,
}

#[derive(Default)]
pub(super) struct Builder {
    kernel: Kernel,
    slots: HashMap<(usize, usize), u32>,
    samples: Vec<(usize, Sample)>,
    baths: HashMap<[usize; 4], usize>,
    pairs: HashMap<[usize; 6], usize>,
}

impl Builder {
    fn stencil<T: Default>(&mut self, ids: [usize; 6], n: usize) -> Stencil<T> {
        let mut slots = [u32::MAX; 15];
        let mut k = 0;
        for i in 0..n {
            for j in i + 1..n {
                let (a, b) = (ids[i].min(ids[j]), ids[i].max(ids[j]));
                if a != b {
                    slots[k] = *self.slots.entry((a, b)).or_insert_with(|| {
                        self.kernel.edges.push(Edge { a, b, g: 0. });
                        // Data::new checks the worst-case 15 edges per deposit.
                        (self.kernel.edges.len() - 1) as u32
                    });
                }
                k += 1;
            }
        }
        Stencil {
            ids,
            slots,
            data: T::default(),
        }
    }

    pub(super) fn bath(&mut self, face: [usize; 3], node: usize) -> &mut Moments {
        let [i, j, k] = face;
        let key = [i, j, k, node];
        let index = if let Some(&q) = self.baths.get(&key) {
            q
        } else {
            let q = self.kernel.baths.len();
            self.baths.insert(key, q);
            let s = self.stencil([i, j, k, node, node, node], 4);
            self.kernel.baths.push(s);
            q
        };
        &mut self.kernel.baths[index].data
    }

    pub(super) fn pair(&mut self, a: [usize; 3], b: [usize; 3], p: Sample) {
        // Combine opposite launch directions when they share a stencil.
        let (a, b, p) = if a <= b {
            (a, b, p)
        } else {
            (
                b,
                a,
                Sample {
                    a: p.b,
                    b: p.a,
                    area: p.area,
                },
            )
        };
        let key = [a[0], a[1], a[2], b[0], b[1], b[2]];
        let index = if let Some(&q) = self.pairs.get(&key) {
            q
        } else {
            let q = self.kernel.pairs.len();
            self.pairs.insert(key, q);
            let s = self.stencil(key, 6);
            self.kernel.pairs.push(s);
            q
        };
        self.kernel.pairs[index].data.end += 1;
        self.samples.push((index, p));
    }

    pub(super) fn finish(self) -> Kernel {
        // Most face pairs on a fine mesh have very few hits. Counting
        // sort into a single contiguous buffer, preserving order within
        // each pair and avoiding a heap allocation per visible pair.
        let Self {
            mut kernel,
            samples,
            ..
        } = self;
        let mut start = 0;
        for pair in &mut kernel.pairs {
            let n = pair.data.end;
            pair.data = start..start;
            start += n;
        }
        kernel.samples.resize(start, Sample::default());
        for (index, p) in samples {
            let end = &mut kernel.pairs[index].data.end;
            kernel.samples[*end] = p;
            *end += 1;
        }
        kernel
    }
}

impl<T> Stencil<T> {
    fn accumulate<const N: usize>(&self, m: [[f64; 6]; 6], edges: &mut [Edge]) {
        let mut k = 0;
        for (i, row) in m.iter().take(N).enumerate() {
            for &g in &row[i + 1..N] {
                let slot = self.slots[k];
                if slot != u32::MAX {
                    edges[slot as usize].g += g;
                }
                k += 1;
            }
        }
    }
}

impl Kernel {
    pub(in super::super) fn edge_count(&self) -> usize {
        self.edges.len()
    }

    pub(in super::super) fn active(&self) -> bool {
        !self.edges.is_empty()
    }

    pub(in super::super) fn freeze(&self, t: &[f64], edges: &mut Vec<Edge>) {
        let start = edges.len();
        edges.extend_from_slice(&self.edges);
        let out = &mut edges[start..];
        for s in &self.baths {
            let [i, j, k, l, _, _] = s.ids;
            s.accumulate::<4>(s.data.matrix([t[i], t[j], t[k]], t[l]), out);
        }
        for s in &self.pairs {
            let mut m = [[0.; 6]; 6];
            for p in &self.samples[s.data.clone()] {
                p.scatter(t, s.ids, &mut m);
            }
            s.accumulate::<6>(m, out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::contact::interface::NONLINEAR;

    fn apply(k: &Kernel, t: &[f64]) -> Vec<f64> {
        let mut r = vec![0.; t.len()];
        let mut e = vec![];
        k.freeze(t, &mut e);
        for Edge { a, b, g } in e {
            let q = g * (t[a] - t[b]);
            r[a] += q;
            r[b] -= q;
        }
        r
    }

    #[test]
    fn black_triangle_exact_fourth_power_and_nodal_loads() {
        let mut k = Builder::default();
        for ([_, u, v], w) in NONLINEAR {
            k.bath([0, 1, 2], 3).add([u, v], w);
        }
        let k = k.finish();
        let r = apply(&k, &[100., 200., 300., 0.]);
        for (q, exact) in r.iter().zip([
            22.843508373685715,
            34.83230000242857,
            56.109704965152375,
            -113.78551334126668,
        ]) {
            assert!((q - exact).abs() < 1e-12, "{r:?}");
        }
        for t in [0., 4., 300.] {
            assert_eq!(apply(&k, &[t; 4]), vec![0.; 4]);
        }
    }

    #[test]
    fn spatial_secant_equals_direct_residual_with_shared_degrees_of_freedom() {
        let mut rng = fastrand::Rng::with_seed(725);
        let t = [4., 27., 300., 159., 100., 60.];
        for b in [[3, 4, 5], [2, 3, 4], [0, 1, 2], [3; 3], [0; 3]] {
            let mut k = Builder::default();
            let mut exact = [0.; 6];
            for _ in 0..1024 {
                let mut draw = || {
                    let u = rng.f64();
                    [u, (1. - u) * rng.f64()]
                };
                let p = Sample {
                    a: draw(),
                    b: draw(),
                    area: rng.f64() / 1024.,
                };
                let (u, v) = (bary(p.a), bary(p.b));
                let q =
                    SIGMA * p.area * (trace(&t, [0, 1, 2], u).powi(4) - trace(&t, b, v).powi(4));
                for i in 0..3 {
                    exact[i] += q * u[i];
                    exact[b[i]] -= q * v[i];
                }
                if b[0] == b[1] {
                    k.bath([0, 1, 2], b[0]).add(p.a, p.area);
                } else {
                    k.pair([0, 1, 2], b, p);
                }
            }
            let k = k.finish();
            let r = apply(&k, &t);
            assert!(r.iter().sum::<f64>().abs() < 1e-12);
            assert!(r.iter().zip(t).map(|(q, t)| q * t).sum::<f64>() >= 0.);
            for (a, e) in r.iter().zip(exact) {
                assert!((a - e).abs() < 1e-11, "{a} {e}");
            }
        }
    }
}
