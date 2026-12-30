//! A power-law contact can carry heat in both directions on the same face.
use super::{trace, Corners, Facet, Kernel, NONLINEAR};

type Weights = [[f64; 3]; 2];

impl Facet {
    fn temperatures(&self, t: &[f64]) -> [[f64; 2]; 3] {
        self.corners()
            .map(|[u, v]| [trace(t, self.a, u), trace(t, self.b, v)])
    }

    /// Use the same points for assembly, reactions and directional heat.
    /// T_a - T_b is affine, so its zero line separates the two directions
    /// exactly, even for a nonlinear conductance or nonmatching meshes.
    pub(super) fn integrate(
        &self,
        t: &[f64],
        nonlinear: bool,
        mut visit: impl FnMut(Weights, f64),
    ) {
        if nonlinear {
            let delta = self.temperatures(t).map(|[a, b]| a - b);
            if delta.iter().any(|&d| d < 0.) && delta.iter().any(|&d| d > 0.) {
                self.split(delta, visit);
                return;
            }
        }
        for (uv, area) in self.points(nonlinear) {
            visit(uv, area);
        }
    }

    fn split(&self, delta: [f64; 3], mut visit: impl FnMut(Weights, f64)) {
        let mut order = [0, 1, 2];
        order.sort_unstable_by(|&i, &j| delta[i].total_cmp(&delta[j]));
        if delta[order[1]] < 0. {
            order.reverse();
        }
        let [i, j, k] = order;
        let [a, b, c] = order.map(|i| self.corners()[i]);
        // The triangle at a has one sign. The remaining quadrilateral
        // has the opposite sign. All area fractions are nonnegative.
        let cut = |end: Weights, index: usize| {
            let f = delta[i] / (delta[i] - delta[index]);
            let mid = std::array::from_fn(|s| {
                std::array::from_fn(|q| (1. - f) * a[s][q] + f * end[s][q])
            });
            (mid, f)
        };
        let (ab, u) = cut(b, j);
        let (ac, v) = cut(c, k);
        let triangles: [(Corners, f64); 3] = [
            ([a, ab, ac], u * v),
            ([ab, b, c], 1. - u),
            ([ab, c, ac], u * (1. - v)),
        ];
        for (corners, fraction) in triangles {
            if fraction > 0. {
                for (q, w) in NONLINEAR {
                    let uv = std::array::from_fn(|s| {
                        std::array::from_fn(|i| (0..3).map(|j| q[j] * corners[j][s][i]).sum())
                    });
                    visit(uv, self.area * fraction * w);
                }
            }
        }
    }

    pub(super) fn flux_limits(&self, law: &Kernel, t: &[f64]) -> (f64, f64) {
        limits(law, self.temperatures(t))
    }
}

// The image of the triangle in (T_a,T_b) is a triangle or a segment.
// Flux increases with T_a and decreases with T_b, so its extrema lie on
// the boundary. On an edge, a stationary point satisfies
// dT_a * T_a^p = dT_b * T_b^p. Scale by the larger change to avoid overflow.
fn limits(law: &Kernel, corners: [[f64; 2]; 3]) -> (f64, f64) {
    let flux = corners.map(|[a, b]| law.evaluate(a, b).0);
    let mut low = flux.into_iter().fold(f64::INFINITY, f64::min);
    let mut high = flux.into_iter().fold(f64::NEG_INFINITY, f64::max);
    let Kernel::Joint(_, spec) = law else {
        return (low, high);
    };
    if spec.exponent > 0. {
        for i in 0..3 {
            let [a, b] = corners[i];
            let [c, d] = corners[(i + 1) % 3];
            let (da, db) = (c - a, d - b);
            if da == 0. || db == 0. || da.is_sign_positive() != db.is_sign_positive() {
                continue;
            }
            let (x, y) = if da.abs() >= db.abs() {
                (1., (db / da).powf(spec.exponent.recip()))
            } else {
                ((da / db).powf(spec.exponent.recip()), 1.)
            };
            let left = x * a - y * b;
            let right = x * c - y * d;
            if left.is_sign_positive() != right.is_sign_positive() && left != right {
                let u = left / (left - right);
                let q = law.evaluate(a + u * da, b + u * db).0;
                low = low.min(q);
                high = high.max(q);
            }
        }
    }
    (low, high)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ContactTemperature;

    #[test]
    fn edge_extremum_can_exceed_all_three_corner_values() {
        let law = Kernel::Joint(
            1.,
            ContactTemperature {
                t_ref_k: 1.,
                exponent: 1.,
                min_k: 0.,
                max_k: 10.,
            },
        );
        // q(s) = ((4+2s)^2 - (1+4s)^2)/2 peaks at s=1/3.
        let pairs = [[4., 1.], [6., 5.], [4., 1.]];
        let (low, high) = limits(&law, pairs);
        assert!((low - 5.5).abs() < 1e-12);
        assert!((high - 49. / 6.).abs() < 1e-12);
        let reverse = limits(&law, pairs.map(|[a, b]| [b, a]));
        assert!((reverse.0 + high).abs() < 1e-12);
        assert!((reverse.1 + low).abs() < 1e-12);
    }
}
