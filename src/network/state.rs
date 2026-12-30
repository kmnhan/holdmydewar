//! Newton unknowns and bounded trial steps. A temperature drop or time
//! increment can be smaller than the spacing of absolute temperatures.
use super::Solver;
use crate::sum::two_sum;

#[derive(Clone, PartialEq)]
pub(super) struct State {
    pub t: Vec<f64>,
    pub powers: Vec<[f64; 2]>,
    // A prescribed temperature always has zero remainder.
    pub low_k: Vec<f64>,
    pub low_w: Vec<[f64; 2]>,
}

impl State {
    pub fn reset(&mut self, initial: &Self) {
        self.t.copy_from_slice(&initial.t);
        self.low_k.copy_from_slice(&initial.low_k);
        self.powers.copy_from_slice(&initial.powers);
        self.low_w.copy_from_slice(&initial.low_w);
    }

    fn set_temperatures(&mut self, model: &Solver, m: usize) {
        let (pair, map) = &model.load_maps[m];
        let temps = map.temperatures_with_remainder(self.powers[m], self.low_w[m]);
        for (&i, value) in pair.iter().zip(temps) {
            (self.t[i], self.low_k[i]) = value;
        }
    }

    /// Maximum change in K and W. For a stage specified by load, the
    /// Newton correction is in W. Convert it to K with both map slopes.
    pub fn correction_norms(&self, model: &Solver, delta: &[f64]) -> (f64, f64) {
        // A pW can support a large drop across a weak path. Use the full
        // correction so a stiff link inside a floating group cannot mask it.
        let mut change = (0..model.unknowns)
            .filter(|&i| !model.load_stage[i])
            .map(|i| delta[i].abs())
            .fold(0., f64::max);
        let mut power_change = 0.0_f64;
        for (m, ([a, b], map)) in model.load_maps.iter().enumerate() {
            let (x, y) = (delta[*a], delta[*b]);
            power_change = power_change.max(x.abs()).max(y.abs());
            for [u, v] in map.slopes(self.powers[m], self.low_w[m]) {
                change = change.max((u * x + v * y).abs());
            }
        }
        (change, power_change)
    }

    pub fn trial(
        &self,
        model: &Solver,
        bounds: &[(f64, f64)],
        delta: &[f64],
        delta_low: &[f64],
        scale: f64,
        next: &mut Self,
    ) -> bool {
        for (i, &d) in delta.iter().enumerate() {
            if model.load_stage[i] {
                continue;
            }
            let (lo, hi) = bounds[i];
            let low = self.low_k[i] - scale * delta_low[i];
            (next.t[i], next.low_k[i]) = bounded_update(self.t[i], low, -scale * d, lo, hi);
        }

        // Clip in load space. A mapped temperature cannot be clamped
        // independently of the other stage or its refrigeration power.
        for (m, (pair, map)) in model.load_maps.iter().enumerate() {
            for (k, axis) in map.axes().into_iter().enumerate() {
                let (lo, hi) = (axis[0], axis[axis.len() - 1]);
                let change = -scale * delta[pair[k]];
                let q = self.powers[m][k];
                (next.powers[m][k], next.low_w[m][k]) =
                    bounded_update(q, self.low_w[m][k], change, lo, hi);
            }
            next.set_temperatures(model, m);
            if pair
                .iter()
                .any(|&i| !(bounds[i].0..=bounds[i].1).contains(&next.t[i]))
            {
                return false;
            }
        }
        next.t[..model.unknowns].iter().all(|t| t.is_finite()) && self != next
    }
}

fn bounded_update(value: f64, low: f64, change: f64, lo: f64, hi: f64) -> (f64, f64) {
    let (sum, error) = two_sum(value, change);
    let (x, tail) = two_sum(sum, error + low);
    if x < lo || (x == lo && tail < 0.) {
        (lo, 0.)
    } else if x > hi || (x == hi && tail > 0.) {
        (hi, 0.)
    } else {
        (x, tail)
    }
}
