//! Two-stage refrigerator performance on temperature or applied-load grids.
use crate::sum::two_sum;
use crate::{nonnegative, positive};
use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};

/// Available cooling power in W at each pair of stage temperatures.
/// `capacity_w[i][j]` corresponds to `(first_k[i], second_k[j])` and contains
/// the two capacities in the same order as `nodes`.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoolerMap {
    pub nodes: [String; 2],
    pub first_k: Vec<f64>,
    pub second_k: Vec<f64>,
    pub capacity_w: Vec<Vec<[f64; 2]>>,
}

/// Temperatures on a rectangular grid of applied stage powers in watts.
/// `temperature_k[i][j]` is the pair of stage temperatures for
/// `(first_w[i], second_w[j])`. Do not set `fixed_k` or `initial_k` for these nodes.
/// The optional initial loads set the initial temperatures.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LoadMap {
    pub nodes: [String; 2],
    pub first_w: Vec<f64>,
    pub second_w: Vec<f64>,
    pub temperature_k: Vec<Vec<[f64; 2]>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_w: Option<[f64; 2]>,
}

impl CoolerMap {
    fn grid(&self) -> Grid<'_> {
        Grid {
            x: &self.first_k,
            y: &self.second_k,
            data: &self.capacity_w,
        }
    }

    /// Validate the temperature axes and the capacity data in each cell.
    pub fn validate(&self) -> Result<()> {
        self.grid().validate(&self.nodes, "temperature", "capacity")
    }

    /// Return the two available powers without extrapolation.
    pub fn capacity(&self, first_k: f64, second_k: f64) -> Result<[f64; 2]> {
        self.validate()?;
        self.grid().check([first_k, second_k], "K")?;
        Ok(self
            .grid()
            .values([first_k, second_k], [0.; 2])
            .map(|q| q.0))
    }

    pub(crate) fn evaluate(&self, t: [f64; 2], low: [f64; 2]) -> ([(f64, f64); 2], [[f64; 2]; 2]) {
        let grid = self.grid();
        (grid.values(t, low), grid.slopes(t, low))
    }
}

impl LoadMap {
    fn grid(&self) -> Grid<'_> {
        Grid {
            x: &self.first_w,
            y: &self.second_w,
            data: &self.temperature_k,
        }
    }

    /// Reject repeated stages, folded cells and out-of-bounds starting powers.
    pub fn validate(&self) -> Result<()> {
        self.grid().validate(&self.nodes, "load", "temperature")?;
        if let Some(w) = self.initial_w {
            self.grid().check(w, "W")?;
        }
        Ok(())
    }

    /// Calculate the two stage temperatures in K from the net heat loads in W.
    pub fn temperatures(&self, first_w: f64, second_w: f64) -> Result<[f64; 2]> {
        self.validate()?;
        self.grid().check([first_w, second_w], "W")?;
        Ok(self
            .temperatures_with_remainder([first_w, second_w], [0.; 2])
            .map(|t| t.0))
    }

    pub(crate) fn initial(&self) -> [f64; 2] {
        self.initial_w
            .unwrap_or([self.first_w[0], self.second_w[0]])
    }

    pub(crate) fn axes(&self) -> [&[f64]; 2] {
        [&self.first_w, &self.second_w]
    }

    pub(crate) fn slopes(&self, w: [f64; 2], low: [f64; 2]) -> [[f64; 2]; 2] {
        self.grid().slopes(w, low)
    }

    /// Keep the low part of each stage temperature for the next energy
    /// difference. Rounding to a single temperature here can swamp C ΔT / dt.
    pub(crate) fn temperatures_with_remainder(
        &self,
        w: [f64; 2],
        low: [f64; 2],
    ) -> [(f64, f64); 2] {
        self.grid().values(w, low)
    }
}

// A negative remainder at a knot places the point in the preceding cell.
fn before(v: f64, t: f64, low: f64) -> bool {
    v < t || (v == t && low >= 0.)
}

fn interval(axis: &[f64], t: f64, low: f64) -> usize {
    axis.partition_point(|&v| before(v, t, low))
        .clamp(1, axis.len() - 1)
        - 1
}

pub(crate) fn cooling_curve(curve: &[[f64; 2]], t: f64, low: f64) -> ((f64, f64), f64) {
    let i = curve
        .partition_point(|p| before(p[0], t, low))
        .clamp(1, curve.len() - 1);
    let [x0, a] = curve[i - 1];
    let [x1, b] = curve[i];
    (lerp(x0, x1, t, low, (a, 0.), (b, 0.)), (b - a) / (x1 - x0))
}

// Linear interpolation with the rounding remainders of the normalized
// coordinate, slope numerator, product and sum retained to first order.
fn lerp(x0: f64, x1: f64, x: f64, low: f64, a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    // Anchor at the closer endpoint. An argument at a knot can differ
    // from the tabulated coordinate only in its low part.
    let (x0, x1, a, b) = if x - x0 > x1 - x {
        (x1, x0, b, a)
    } else {
        (x0, x1, a, b)
    };
    if x == x0 && low == 0. {
        return a;
    }
    let (dx, dx_low) = two_sum(x1, -x0);
    let (s, s_low) = two_sum(x, -x0);
    let u = s / dx;
    let u_low = ((-u).mul_add(dx, s) + (s_low - u * dx_low) + low) / dx;
    let (d, d_low) = two_sum(b.0, -a.0);
    let p = u * d;
    let p_low = u.mul_add(d, -p) + u_low * d + u * (d_low + b.1 - a.1);
    let (v, v_low) = two_sum(a.0, p);
    two_sum(v, v_low + a.1 + p_low)
}

// Both table orientations share the same bilinear interpolation and slopes.
// The actual independent variables are kept in their published coordinates.
struct Grid<'a> {
    x: &'a [f64],
    y: &'a [f64],
    data: &'a [Vec<[f64; 2]>],
}

impl Grid<'_> {
    fn validate(&self, nodes: &[String; 2], input: &str, output: &str) -> Result<()> {
        ensure!(
            nodes[0] != nodes[1] && nodes.iter().all(|s| !s.trim().is_empty()),
            "cooler map needs two distinct nodes"
        );
        for axis in [self.x, self.y] {
            ensure!(
                axis.len() >= 2,
                "each cooler {input} axis needs at least two points"
            );
            for &v in axis {
                nonnegative(input, v)?;
            }
            for pair in axis.windows(2) {
                positive("cooler axis increment", pair[1] - pair[0])?;
            }
        }
        ensure!(
            self.data.len() == self.x.len()
                && self.data.iter().all(|row| row.len() == self.y.len()),
            "expected {} by {} pairs of {output} values",
            self.x.len(),
            self.y.len()
        );
        for &v in self.data.iter().flatten().flatten() {
            nonnegative(output, v)?;
        }
        // A bilinear cell has an affine Jacobian determinant in (u,v).
        // Its four corners therefore bound the determinant over the cell.
        for i in 0..self.x.len() - 1 {
            for j in 0..self.y.len() - 1 {
                for (u, v) in [(0., 0.), (1., 0.), (0., 1.), (1., 1.)] {
                    let [[a, b], [c, d]] = self.cell_slopes(i, j, u, v);
                    let det = a * d - b * c;
                    let finite = [a, b, c, d, det].iter().all(|x| x.is_finite());
                    ensure!(
                        finite && a > 0. && d > 0. && det > 0.,
                        "cooler cell [{i},{j}] needs positive own-stage slopes and a positive Jacobian determinant"
                    );
                }
            }
        }
        Ok(())
    }

    fn check(&self, values: [f64; 2], unit: &str) -> Result<()> {
        for (v, axis) in values.into_iter().zip([self.x, self.y]) {
            let (lo, hi) = (axis[0], axis[axis.len() - 1]);
            ensure!(
                (lo..=hi).contains(&v),
                "{v} {unit} is outside cooler grid [{lo}, {hi}] {unit}"
            );
        }
        Ok(())
    }

    fn values(&self, [x, y]: [f64; 2], low: [f64; 2]) -> [(f64, f64); 2] {
        let i = interval(self.x, x, low[0]);
        let j = interval(self.y, y, low[1]);
        let row = |k: usize, col: usize| {
            let a = self.data[i][col][k];
            let b = self.data[i + 1][col][k];
            lerp(self.x[i], self.x[i + 1], x, low[0], (a, 0.), (b, 0.))
        };
        [0, 1].map(|k| {
            lerp(
                self.y[j],
                self.y[j + 1],
                y,
                low[1],
                row(k, j),
                row(k, j + 1),
            )
        })
    }

    fn slopes(&self, [x, y]: [f64; 2], low: [f64; 2]) -> [[f64; 2]; 2] {
        let locate = |axis: &[f64], t: f64, low: f64| {
            let i = interval(axis, t, low);
            (i, ((t - axis[i]) + low) / (axis[i + 1] - axis[i]))
        };
        let (i, u) = locate(self.x, x, low[0]);
        let (j, v) = locate(self.y, y, low[1]);
        self.cell_slopes(i, j, u, v)
    }

    fn cell_slopes(&self, i: usize, j: usize, u: f64, v: f64) -> [[f64; 2]; 2] {
        let dx = self.x[i + 1] - self.x[i];
        let dy = self.y[j + 1] - self.y[j];
        let [a, b, c, d] =
            [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)].map(|(x, y)| self.data[x][y]);
        let mix = |a: f64, b: f64, t: f64| (1. - t) * a + t * b;
        [0, 1].map(|k| {
            [
                mix(b[k] - a[k], d[k] - c[k], v) / dx,
                mix(c[k] - a[k], d[k] - b[k], u) / dy,
            ]
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_and_slopes_use_the_same_side_of_a_knot() {
        let curve = [[40., 0.], [41., 1.], [43., 7.]];
        let grid = Grid {
            x: &[40., 41., 43.],
            y: &[4., 5.],
            data: &[
                vec![[0., 0.], [0., 1.]],
                vec![[1., 0.], [1., 1.]],
                vec![[7., 0.], [7., 1.]],
            ],
        };
        let eps = 2_f64.powi(-56);
        for (low, slope) in [(-eps, 1.), (0., 3.), (eps, 3.)] {
            let power = (1., low * slope);
            assert_eq!(cooling_curve(&curve, 41., low), (power, slope));
            let t = [41., 4.5];
            assert_eq!(grid.values(t, [low, 0.]), [power, (0.5, 0.)]);
            assert_eq!(grid.slopes(t, [low, 0.]), [[slope, 0.], [0., 1.]]);
        }
    }
}
