//! Newton corrections for thermal networks.
use super::Solver;
use crate::sum::two_sum;
use nalgebra::{DMatrix, DVector};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Method {
    /// Keep the slope to fixed nodes, refrigeration and storage separate
    /// from the (possibly much larger) slopes between free nodes.
    Pairwise,
    /// A coupled map or a condensed solid can have either sign off diagonal.
    General,
}

impl Method {
    pub fn for_model(model: &Solver) -> Self {
        if model.blocks.is_empty() && model.cooler_maps.is_empty() && model.load_maps.is_empty() {
            Self::Pairwise
        } else {
            Self::General
        }
    }

    pub fn solve(
        self,
        a: &mut DMatrix<f64>,
        r: &DVector<f64>,
        delta: &mut DVector<f64>,
        low: &mut [f64],
    ) -> bool {
        if r.len() == 1 {
            let slope = a[(0, 0)];
            if slope == 0. {
                return false;
            }
            delta[0] = r[0] / slope;
            return true;
        }
        delta.copy_from(r);
        match self {
            Self::Pairwise => eliminate_links(a, delta.as_mut_slice(), low),
            Self::General => a.clone().lu().solve_mut(delta),
        }
    }
}

/// In column k, a[k,k] holds only the external slope s_k. The other
/// entries are -g_ki, the negative derivatives of heat flow from k to i.
/// The full pivot is s_k + Σ g_ki. Eliminating k routes each incoming
/// slope to the remaining nodes and the sink in these same proportions.
/// All contributions to a sink are positive. Forming a conventional
/// diagonal first could erase a weak sink in (s_k + g_ki) - g_ki.
fn eliminate_links(a: &mut DMatrix<f64>, rhs: &mut [f64], low: &mut [f64]) -> bool {
    let n = rhs.len();
    for k in 0..n {
        let mut pivot = a[(k, k)];
        low[k] = 0.;
        for i in k + 1..n {
            let (sum, remainder) = two_sum(pivot, -a[(i, k)]);
            pivot = sum;
            low[k] += remainder;
        }
        if pivot <= 0. || !pivot.is_finite() {
            return false;
        }
        let sink = a[(k, k)] / pivot;
        a[(k, k)] = pivot;
        for i in k + 1..n {
            let fraction = -a[(i, k)] / pivot;
            a[(i, k)] = fraction;
            rhs[i] += fraction * rhs[k];
        }
        for j in k + 1..n {
            let incoming = -a[(k, j)];
            if incoming == 0. {
                continue;
            }
            a[(j, j)] += incoming * sink;
            for i in k + 1..n {
                if i != j {
                    a[(i, j)] -= incoming * a[(i, k)];
                }
            }
        }
    }
    // The common change in a pair of temperatures can dwarf the drop
    // across their joint. Retain the product, sum and division remainders
    // in back substitution. Each pivot remainder is consumed before the
    // same slot receives the temperature correction remainder.
    for k in (0..n).rev() {
        let (mut sum, mut error) = (rhs[k], 0.);
        for j in k + 1..n {
            let g = -a[(k, j)];
            let product = g * rhs[j];
            let (next, remainder) = two_sum(sum, product);
            error += remainder + g.mul_add(rhs[j], -product) + g * low[j];
            sum = next;
        }
        let pivot = a[(k, k)];
        let q = sum / pivot;
        let remainder = ((-q).mul_add(pivot, sum) + (error - q * low[k])) / pivot;
        (rhs[k], low[k]) = two_sum(q, remainder);
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn elimination_matches_dense_lu_for_asymmetric_connected_networks() {
        // The slope at one end of a nonlinear link can differ from that
        // at the other end. Cover sparse chains and dense enclosures.
        let mut rng = fastrand::Rng::with_seed(318);
        for n in [2, 3, 6, 17, 48] {
            for density in [0., 0.25, 1.] {
                for anchor in [0, n / 2, n - 1] {
                    let mut links = DMatrix::zeros(n, n);
                    links[(anchor, anchor)] = 1.;
                    for j in 0..n {
                        for i in 0..j {
                            if i + 1 == j || rng.f64() < density {
                                links[(i, j)] = -0.5 - rng.f64();
                                links[(j, i)] = -0.5 - rng.f64();
                            }
                        }
                    }
                    let mut dense = links.clone();
                    for j in 0..n {
                        for i in 0..n {
                            if i != j {
                                dense[(j, j)] -= links[(i, j)];
                            }
                        }
                    }
                    let target = DVector::from_fn(n, |_, _| rng.f64() - 0.5);
                    let rhs = &dense * &target;
                    let reference = dense.lu().solve(&rhs).unwrap();
                    let mut result = rhs;
                    assert!(eliminate_links(
                        &mut links,
                        result.as_mut_slice(),
                        &mut vec![0.; n]
                    ));
                    assert!((&result - &target).amax() < 1e-11);
                    assert!((&result - reference).amax() < 1e-11);
                }
            }
        }
    }
}
