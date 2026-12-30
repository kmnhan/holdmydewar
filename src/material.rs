//! Thermal conductivity in W/(m K) and conductivity integrals in W/m.
use crate::{nonnegative, positive};
use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

/// A thermal conductivity model for a solid. Temperatures are in K.
/// See `docs/physics.md` for the sources and temperature ranges.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Material {
    Constant {
        k_w_mk: f64,
    },
    /// k(T) = k_ref (T/T_ref)^exponent.
    Power {
        k_ref_w_mk: f64,
        t_ref_k: f64,
        exponent: f64,
    },
    /// Pairs of temperature in K and conductivity in W/(m K). Temperatures must increase strictly.
    Table {
        points: Vec<[f64; 2]>,
    },
    /// Pairs of temperature in K and cumulative conductivity integral in W/m.
    /// The heat flow depends on differences between integral values.
    IntegralTable {
        points: Vec<[f64; 2]>,
    },
    /// Use constant conductivity above the upper temperature limit of `base`, up to `max_k`.
    HoldAbove {
        base: Box<Material>,
        max_k: f64,
    },
    /// NIST copper data for a residual resistivity ratio of 50, 100, 150, 300 or 500.
    Ofhc {
        rrr: u16,
    },
    /// Hust–Lankford bulk copper correlation. Uses the resistivity ratio
    /// at 273 K to the residual value. See docs/physics.md for conventions.
    HustCopper {
        rrr_273: f64,
    },
    /// RRR below 50 uses a residual correction. Above 50, interpolate between
    /// the tabulated curves in thermal resistivity versus inverse RRR.
    /// An effective RRR can represent measured losses in a composite conductor.
    EffectiveCopper {
        rrr: f64,
    },
    Aluminum6061 {},
    Stainless304 {},
    BerylliumCopper {},
    G10Normal {},
    G10Warp {},
}

impl Material {
    pub fn constant(k_w_mk: f64) -> Self {
        Self::Constant { k_w_mk }
    }

    /// Validate the coefficients, the table sequence and the material parameters.
    pub fn validate(&self) -> Result<()> {
        match self {
            Self::Constant { k_w_mk } => positive("conductivity", *k_w_mk)?,
            Self::Power {
                k_ref_w_mk,
                t_ref_k,
                exponent,
            } => {
                positive("reference conductivity", *k_ref_w_mk)?;
                positive("reference temperature", *t_ref_k)?;
                nonnegative("exponent", *exponent)?;
            }
            Self::Table { points } => check_table(points, true)?,
            Self::IntegralTable { points } => {
                ensure!(points.len() >= 2, "need at least two [K,W/m] pairs");
                for &[t, f] in points {
                    nonnegative("integral table temperature", t)?;
                    ensure!(f.is_finite(), "nonfinite conductivity integral");
                }
                for pair in points.windows(2) {
                    let dt = pair[1][0] - pair[0][0];
                    positive("integral table temperature increment", dt)?;
                    positive(
                        "mean conductivity between knots",
                        (pair[1][1] - pair[0][1]) / dt,
                    )?;
                }
            }
            Self::HoldAbove { base, max_k } => {
                base.validate()?;
                ensure!(
                    max_k.is_finite() && *max_k > base.limits().1,
                    "hold_above requires max_k beyond a finite fit range"
                );
            }
            Self::Ofhc { rrr } => ensure!(
                matches!(rrr, 50 | 100 | 150 | 300 | 500),
                "OFHC requires a tabulated RRR of 50, 100, 150, 300 or 500"
            ),
            Self::HustCopper { rrr_273 } => ensure!(
                (20.0..=3000.0).contains(rrr_273),
                "hust_copper requires rrr_273 between 20 and 3000"
            ),
            Self::EffectiveCopper { rrr } => {
                positive("effective RRR", *rrr)?;
                ensure!(
                    *rrr <= 500. && rrr.recip().is_finite(),
                    "effective RRR must be <= 500 and have a finite reciprocal"
                );
            }
            _ => (),
        }
        Ok(())
    }

    pub(crate) fn limits(&self) -> (f64, f64) {
        match self {
            Self::Constant { .. } | Self::Power { .. } => (0., f64::INFINITY),
            Self::Table { points } | Self::IntegralTable { points } => {
                (points[0][0], points[points.len() - 1][0])
            }
            Self::HoldAbove { base, max_k } => (base.limits().0, *max_k),
            Self::Ofhc { .. } | Self::EffectiveCopper { .. } => (4., 300.),
            Self::Aluminum6061 {} | Self::Stainless304 {} | Self::HustCopper { .. } => (1., 300.),
            Self::BerylliumCopper {} => (1., 120.),
            Self::G10Normal {} => (10., 300.),
            Self::G10Warp {} => (12., 300.),
        }
    }

    /// Evaluate k(T) in W/(m K).
    pub fn conductivity(&self, t: f64) -> Result<f64> {
        self.validate()?;
        self.check_temperature(t)?;
        let v = self.k(t);
        nonnegative("conductivity", v)?;
        Ok(v)
    }

    /// Signed integral from `lo` to `hi`, in W/m. Multiplication by A/L gives W.
    pub fn integral(&self, lo: f64, hi: f64) -> Result<f64> {
        self.validate()?;
        self.check_temperature(lo)?;
        self.check_temperature(hi)?;
        let q = self.integrate(lo, hi);
        ensure!(q.is_finite(), "nonfinite conductivity integral");
        Ok(q)
    }

    pub(crate) fn check_temperature(&self, t: f64) -> Result<()> {
        let (a, b) = self.limits();
        ensure!(
            t.is_finite() && (a..=b).contains(&t),
            "{t} K is outside conductivity range [{a}, {b}] K"
        );
        Ok(())
    }

    // Internal kernels are called only after the model and endpoint ranges are checked.
    pub(crate) fn k(&self, t: f64) -> f64 {
        match self {
            Self::Constant { k_w_mk } => *k_w_mk,
            Self::Power {
                k_ref_w_mk,
                t_ref_k,
                exponent,
            } => k_ref_w_mk * (t / t_ref_k).powf(*exponent),
            Self::Table { points } => interpolate(points, t).0,
            Self::IntegralTable { points } => Potential::at(points, t).conductivity(t),
            Self::HoldAbove { base, .. } => base.k(t.min(base.limits().1)),
            Self::Ofhc { rrr } => copper(t, *rrr),
            Self::HustCopper { rrr_273 } => hust_copper(t, *rrr_273),
            Self::EffectiveCopper { rrr } => effective_copper(t, *rrr),
            Self::Aluminum6061 {} => log_fit(
                t,
                &[
                    0.07918, 1.0957, -0.07277, 0.08084, 0.02803, -0.09464, 0.04179, -0.00571,
                ],
            ),
            Self::Stainless304 {} => log_fit(
                t,
                &[
                    -1.4087, 1.3982, 0.2543, -0.6260, 0.2334, 0.4256, -0.4658, 0.1650, -0.0199,
                ],
            ),
            Self::BerylliumCopper {} => log_fit(
                t,
                &[
                    -0.50015, 1.9319, -1.6954, 0.71218, 1.2788, -1.6145, 0.68722, -0.10501,
                ],
            ),
            Self::G10Normal {} => log_fit(
                t,
                &[
                    -4.1236, 13.788, -26.068, 26.272, -14.663, 4.4954, -0.6905, 0.0397,
                ],
            ),
            Self::G10Warp {} => log_fit(
                t,
                &[
                    -2.64827, 8.80228, -24.8998, 41.1625, -39.8754, 23.1778, -7.95635, 1.48806,
                    -0.11701,
                ],
            ),
        }
    }

    pub(crate) fn integrate(&self, lo: f64, hi: f64) -> f64 {
        if lo == hi {
            return 0.;
        }
        if lo > hi {
            return -self.integrate(hi, lo);
        }
        match self {
            Self::Constant { k_w_mk } => k_w_mk * (hi - lo),
            Self::Power { exponent, .. } => power_integral(lo, hi, self.k(hi), *exponent),
            Self::Table { points } => table_integral(points, lo, hi),
            Self::IntegralTable { points } => {
                let left = Potential::at(points, lo);
                if hi <= left.end {
                    return left.difference(lo, hi);
                }
                let right = Potential::at(points, hi);
                left.difference(lo, left.end)
                    + (points[right.index][1] - points[left.index + 1][1])
                    + right.difference(right.start, hi)
            }
            Self::HoldAbove { base, .. } => {
                let end = base.limits().1;
                base.integrate(lo.min(end), hi.min(end)) + base.k(end) * (hi - lo.max(end)).max(0.)
            }
            _ => {
                // Each interval spans at most a factor of two in T, resolving the
                // low-temperature peaks even for a single 4 to 300 K link.
                let mut a = lo;
                let mut sum = 0.;
                while a < hi {
                    let b = hi.min(2. * a);
                    let c = (a + b) * 0.5;
                    let h = (b - a) * 0.5;
                    let mut s = 0.;
                    for (x, w) in GL12 {
                        s += w * (self.k(c - h * x) + self.k(c + h * x));
                    }
                    sum += h * s;
                    a = b;
                }
                sum
            }
        }
    }
}

/// A validated material used repeatedly in a compiled network. Only
/// complete, fixed integration intervals can be reused by other solves.
#[derive(Clone, Debug)]
pub(crate) struct CompiledMaterial {
    material: Material,
    intervals: Box<[Interval]>,
}

#[derive(Clone, Debug)]
struct Interval {
    lo: f64,
    hi: f64,
    integral: OnceLock<f64>,
}

impl CompiledMaterial {
    pub(crate) fn new(material: Material) -> Self {
        use Material::*;
        let mut intervals = Vec::new();
        if matches!(
            material,
            Ofhc { .. }
                | HustCopper { .. }
                | EffectiveCopper { .. }
                | Aluminum6061 {}
                | Stainless304 {}
                | BerylliumCopper {}
                | G10Normal {}
                | G10Warp {}
        ) {
            let (mut lo, max) = material.limits();
            while lo < max {
                let hi = (lo * 2.).min(max);
                intervals.push(Interval {
                    lo,
                    hi,
                    integral: OnceLock::new(),
                });
                lo = hi;
            }
        }
        Self {
            material,
            intervals: intervals.into_boxed_slice(),
        }
    }

    pub(crate) fn limits(&self) -> (f64, f64) {
        self.material.limits()
    }

    pub(crate) fn k(&self, t: f64) -> f64 {
        self.material.k(t)
    }

    pub(crate) fn integrate(&self, lo: f64, hi: f64) -> f64 {
        if self.intervals.is_empty() {
            return self.material.integrate(lo, hi);
        }
        if hi < lo {
            return -self.integrate(hi, lo);
        }
        // Integrate short differences directly. Subtracting two cumulative
        // integrals would lose accuracy for a small temperature drop.
        if hi <= 2. * lo {
            return self.material.integrate(lo, hi);
        }
        let mut total = crate::sum::CompensatedSum::default();
        for interval in &self.intervals {
            if interval.lo >= hi {
                break;
            }
            if interval.hi <= lo {
                continue;
            }
            let a = lo.max(interval.lo);
            let b = hi.min(interval.hi);
            let integrate = || self.material.integrate(a, b);
            total.add(if a == interval.lo && b == interval.hi {
                *interval.integral.get_or_init(integrate)
            } else {
                integrate()
            });
        }
        total.total()
    }
}

// Integral of C*T^exponent on lo <= hi. Use expm1 for small differences.
pub(crate) fn power_integral(lo: f64, hi: f64, at_hi: f64, exponent: f64) -> f64 {
    let p = exponent + 1.;
    if lo == 0. {
        at_hi * hi / p
    } else {
        -at_hi * hi * (p * ((lo - hi) / hi).ln_1p()).exp_m1() / p
    }
}

// Monotone piecewise cubic interpolation of an integrated property. Bound
// both endpoint slopes by twice each adjacent secant so k stays positive,
// even with unevenly spaced knots or a sharp change in slope.
struct Potential {
    index: usize,
    start: f64,
    end: f64,
    left: f64,
    right: f64,
    mean: f64,
}

impl Potential {
    fn at(p: &[[f64; 2]], t: f64) -> Self {
        let i = p
            .partition_point(|point| point[0] <= t)
            .clamp(1, p.len() - 1)
            - 1;
        let secant = |i: usize| {
            let h = p[i + 1][0] - p[i][0];
            (h, (p[i + 1][1] - p[i][1]) / h)
        };
        let (h, s) = secant(i);
        let slope = |j: usize| {
            let (adjacent, r) = secant(j);
            let width = h + adjacent;
            ((h / width) * r + (adjacent / width) * s).min(2. * s.min(r))
        };
        Self {
            index: i,
            start: p[i][0],
            end: p[i + 1][0],
            left: if i == 0 { s } else { slope(i - 1) },
            right: if i + 2 == p.len() { s } else { slope(i + 1) },
            mean: s,
        }
    }

    // Evaluate the quadratic derivative in the Bernstein basis. Direct
    // distances to both knots retain a small slope at either endpoint.
    fn derivative(&self, from_left: f64, from_right: f64) -> f64 {
        let width = self.end - self.start;
        let (x, y) = (from_left / width, from_right / width);
        let middle = 3. * self.mean - self.left - self.right;
        self.left * y * y + 2. * x * y * middle + self.right * x * x
    }
    fn conductivity(&self, t: f64) -> f64 {
        self.derivative(t - self.start, self.end - t)
    }
    fn difference(&self, lo: f64, hi: f64) -> f64 {
        // The mean of a quadratic over a symmetric interval equals its
        // midpoint value plus the exact curvature correction. The midpoint
        // itself may lie between adjacent floating-point temperatures.
        let dt = hi - lo;
        let mid = self.derivative((lo - self.start) + 0.5 * dt, (self.end - hi) + 0.5 * dt);
        let half = 0.5 * dt / (self.end - self.start);
        let curvature = (self.left - self.mean) + (self.right - self.mean);
        dt * (mid + curvature * half * half)
    }
}

// Positive abscissae and weights of the 12-point Gauss-Legendre rule on [-1,1].
const GL12: [(f64, f64); 6] = [
    (0.1252334085114689, 0.2491470458134028),
    (0.3678314989981802, 0.2334925365383548),
    (0.5873179542866175, 0.2031674267230659),
    (0.7699026741943047, 0.1600783285433462),
    (0.9041172563704749, 0.1069393259953184),
    (0.9815606342467192, 0.04717533638651183),
];

// NBSIR 84-3007 Eqs. 1.1.3–1.1.6 and 1.2.2, pp. 6–7, 16.
// The 15.5 nΩ m scale is inferred from Table 2.4.1 and supported
// by NIST Monograph 177, p. 7-16. See validation notes for variants.
fn hust_copper(t: f64, rrr_273: f64) -> f64 {
    let beta = (15.5e-9 / 2.443e-8) / (rrr_273 - 1.);
    let w0 = beta / t;
    let p7 = 0.838 / (beta / 0.0003).powf(0.1661);
    let correction = |zero: f64, center: f64, width: f64| {
        let x = (t / center).ln() / width;
        (t / zero).ln() * (-x * x).exp()
    };
    let wc = -0.00012 * correction(420., 470., 0.7)
        - 0.00016 * correction(73., 87., 0.45)
        - 0.00002 * correction(18., 21., 0.5);
    let wi = 1.754e-8 * t.powf(2.763)
        / (1. + 1.754e-8 * 1102. * t.powf(2.763 - 0.165) * (-(70. / t).powf(1.765)).exp())
        + wc;
    let mixed = p7 * wi * w0 / (wi + w0);
    (w0 + wi + mixed).recip()
}

fn log_fit(t: f64, coefs: &[f64]) -> f64 {
    let x = t.log10();
    10f64.powf(coefs.iter().rev().fold(0., |s, c| s.mul_add(x, *c)))
}

fn effective_copper(t: f64, rrr: f64) -> f64 {
    if rrr < 50. {
        let extra = 1.70e-8 * (1. / rrr - 1. / 50.) / (2.44e-8 * t);
        return 1. / (1. / copper(t, 50) + extra);
    }
    // Extrapolating the residual correction towards high purity produces
    // a pole near 4 K. Positive interpolation also reproduces each NIST fit.
    let mut low = 50;
    for high in [100, 150, 300, 500] {
        let (a, b) = (f64::from(low), f64::from(high));
        if rrr == a {
            return copper(t, low);
        }
        if rrr < b {
            let w = (1. / a - 1. / rrr) / (1. / a - 1. / b);
            return 1. / ((1. - w) / copper(t, low) + w / copper(t, high));
        }
        low = high;
    }
    copper(t, 500)
}

fn copper(t: f64, rrr: u16) -> f64 {
    let [a, b, c, d, e, f, g, h, i] = match rrr {
        50 => [
            1.8743, -0.41538, -0.6018, 0.13294, 0.26426, -0.0219, -0.051276, 0.0014871, 0.003723,
        ],
        100 => [
            2.2154, -0.47461, -0.88068, 0.13871, 0.29505, -0.02043, -0.04831, 0.001281, 0.003207,
        ],
        150 => [
            2.3797, -0.4918, -0.98615, 0.13942, 0.30475, -0.019713, -0.046897, 0.0011969, 0.0029988,
        ],
        300 => [
            1.357, 0.3981, 2.669, -0.1346, -0.6683, 0.01342, 0.05773, 0.0002147, 0.,
        ],
        500 => [
            2.8075, -0.54074, -1.2777, 0.15362, 0.36444, -0.02105, -0.051727, 0.0012226, 0.0030964,
        ],
        _ => unreachable!("validated RRR"),
    };
    let x = t.sqrt();
    let num = a + x * (c + x * (e + x * (g + x * i)));
    let den = 1. + x * (b + x * (d + x * (f + x * h)));
    10f64.powf(num / den)
}

pub(crate) fn check_table(points: &[[f64; 2]], require_positive: bool) -> Result<()> {
    ensure!(
        points.len() >= 2,
        "table requires at least two [K,value] points"
    );
    for &[t, y] in points {
        nonnegative("table temperature", t)?;
        if require_positive {
            positive("table value", y)?;
        } else {
            nonnegative("table value", y)?;
        }
    }
    ensure!(
        points.windows(2).all(|p| p[1][0] > p[0][0]),
        "table temperatures must strictly increase"
    );
    ensure!(
        points
            .windows(2)
            .all(|p| ((p[1][1] - p[0][1]) / (p[1][0] - p[0][0])).is_finite()),
        "nonfinite table slope"
    );
    Ok(())
}

pub(crate) fn interpolate(points: &[[f64; 2]], t: f64) -> (f64, f64) {
    let idx = points
        .partition_point(|p| p[0] <= t)
        .min(points.len() - 1)
        .max(1);
    let [x0, y0] = points[idx - 1];
    let [x1, y1] = points[idx];
    let slope = (y1 - y0) / (x1 - x0);
    // Use the closer knot to avoid subtracting nearly equal values
    // near the low end of a steeply decreasing property.
    let value = if t - x0 <= x1 - t {
        slope.mul_add(t - x0, y0)
    } else {
        slope.mul_add(t - x1, y1)
    };
    (value, slope)
}

pub(crate) fn table_integral(points: &[[f64; 2]], lo: f64, hi: f64) -> f64 {
    if lo > hi {
        return -table_integral(points, hi, lo);
    }
    let start = points.partition_point(|p| p[0] <= lo);
    let (mut x, mut y) = (lo, interpolate(points, lo).0);
    let mut total = crate::sum::CompensatedSum::default();
    for &[t, k] in &points[start..] {
        if t >= hi {
            break;
        }
        total.add((0.5 * k + 0.5 * y) * (t - x));
        (x, y) = (t, k);
    }
    total.add((0.5 * y + 0.5 * interpolate(points, hi).0) * (hi - x));
    total.total()
}
