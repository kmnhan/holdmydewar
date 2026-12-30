//! Heat transfer between two terminals. All dimensions are in meters.
use crate::material::{power_integral, CompiledMaterial};
use crate::{fraction, nonnegative, positive, Material};
use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Stefan-Boltzmann constant, W/(m² K⁴).
pub const SIGMA: f64 = 5.670374419e-8;

/// A measured or assumed temperature scaling for differential contact
/// conductance, G(T) = G_ref * (T/t_ref_k)^exponent, within an explicit range.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContactTemperature {
    pub t_ref_k: f64,
    pub exponent: f64,
    pub min_k: f64,
    pub max_k: f64,
}

fn unity() -> f64 {
    1.
}

/// Shape of a conduction path. The shape factor has units of meters.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Geometry {
    Rod {
        area_m2: f64,
        length_m: f64,
    },
    AxialTube {
        inner_radius_m: f64,
        outer_radius_m: f64,
        length_m: f64,
    },
    RadialCylinder {
        inner_radius_m: f64,
        outer_radius_m: f64,
        length_m: f64,
    },
    RadialSphere {
        inner_radius_m: f64,
        outer_radius_m: f64,
    },
    /// For a variable cross section, the shape factor is `1 / ∫ dx/A(x)`.
    ShapeFactor {
        factor_m: f64,
    },
}

impl Geometry {
    pub fn shape_factor_m(&self) -> Result<f64> {
        let radii = |a: f64, b: f64| -> Result<()> {
            nonnegative("inner radius", a)?;
            ensure!(
                b.is_finite() && b > a,
                "outer radius must exceed inner radius"
            );
            Ok(())
        };
        let s = match *self {
            Self::Rod {
                area_m2: a,
                length_m: l,
            } => {
                positive("length", l)?;
                positive("area", a)?;
                a / l
            }
            Self::AxialTube {
                inner_radius_m: a,
                outer_radius_m: b,
                length_m: l,
            } => {
                radii(a, b)?;
                positive("length", l)?;
                PI * (b - a) * (b + a) / l
            }
            Self::RadialCylinder {
                inner_radius_m: a,
                outer_radius_m: b,
                length_m: l,
            } => {
                radii(a, b)?;
                positive("inner radius", a)?;
                positive("length", l)?;
                2. * PI * l / ((b - a) / a).ln_1p()
            }
            Self::RadialSphere {
                inner_radius_m: a,
                outer_radius_m: b,
            } => {
                radii(a, b)?;
                positive("inner radius", a)?;
                4. * PI * a * b / (b - a)
            }
            Self::ShapeFactor { factor_m } => factor_m,
        };
        positive("shape factor", s)?;
        Ok(s)
    }
}

/// Heat transfer law for a network link. Positive heat flows from the first terminal to the second.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Law {
    Solid {
        material: Material,
        geometry: Geometry,
    },
    Conductance {
        w_per_k: f64,
    },
    Resistance {
        k_per_w: f64,
    },
    Contact {
        area_m2: f64,
        h_w_m2k: f64,
    },
    /// Whole pressed contact, with optional linear scaling by force ratio.
    PowerContact {
        g_ref_w_per_k: f64,
        temperature: ContactTemperature,
        #[serde(default = "unity")]
        force_ratio: f64,
    },
    /// Wiedemann-Franz, with a constant electrical resistance between the terminals.
    WiedemannFranz {
        resistance_ohm: f64,
        lorenz_w_ohm_k2: f64,
    },
    /// Opaque gray surfaces, F12=1, from the smaller surface to its enclosure.
    Radiation {
        area_m2: f64,
        emissivity: f64,
        other_area_m2: f64,
        other_emissivity: f64,
    },
    /// An exchange area already incorporating geometry, finishes and reflections.
    EffectiveRadiation {
        exchange_area_m2: f64,
    },
    /// Free-molecular residual gas. Pressure in Pa. "from" is the smaller surface.
    Gas {
        area_m2: f64,
        other_area_m2: f64,
        accommodation: f64,
        other_accommodation: f64,
        pressure_pa: f64,
        omega_w_m2_pa_k: f64,
    },
    /// Empirical blanket model, Parma Eq. 30. Coefficients must match the blanket.
    Mli {
        area_m2: f64,
        layers: u32,
        alpha_w_m2_k2: f64,
        beta_w_m2_k4: f64,
    },
}

// Gather coefficients once so the inner iteration is a short loop.
#[derive(Clone, Debug)]
pub(crate) enum Kernel {
    Solid(CompiledMaterial, f64),
    Joint(f64, ContactTemperature),
    Polynomial {
        linear: f64,
        quadratic: f64,
        quartic: f64,
    },
}

fn pair_area(a: f64, b: f64, x: f64, y: f64) -> Result<f64> {
    positive("area", a)?;
    positive("other area", b)?;
    ensure!(
        a <= b,
        "from area must be the smaller area for a full-view pair"
    );
    fraction("surface coefficient", x)?;
    fraction("other surface coefficient", y)?;
    if x == 0. || y == 0. {
        return Ok(0.);
    }
    Ok(a / (1. / x + (a / b) * (1. / y - 1.)))
}

impl Law {
    /// Validate the heat path parameters without terminal temperatures.
    pub fn validate(&self) -> Result<()> {
        self.compile().map(|_| ())
    }

    /// Calculate net heat flow in W from the first terminal to the second.
    pub fn heat_flow_w(&self, from_k: f64, to_k: f64) -> Result<f64> {
        let k = self.compile()?;
        let (lo, hi) = k.limits();
        for t in [from_k, to_k] {
            ensure!(
                t.is_finite() && (lo..=hi).contains(&t),
                "{t} K outside allowed [{lo}, {hi}] K"
            );
        }
        let q = k.evaluate(from_k, to_k).0;
        ensure!(q.is_finite(), "nonfinite heat flow");
        Ok(q)
    }

    pub(crate) fn compile(&self) -> Result<Kernel> {
        let (linear, quadratic, quartic) = match *self {
            Self::Solid {
                ref material,
                ref geometry,
            } => {
                material.validate()?;
                return Ok(Kernel::Solid(
                    CompiledMaterial::new(material.clone()),
                    geometry.shape_factor_m()?,
                ));
            }
            Self::Conductance { w_per_k: g } => {
                nonnegative("conductance", g)?;
                (g, 0., 0.)
            }
            Self::Resistance { k_per_w: r } => {
                positive("thermal resistance", r)?;
                (1. / r, 0., 0.)
            }
            Self::Contact {
                area_m2: a,
                h_w_m2k: h,
            } => {
                positive("area", a)?;
                nonnegative("contact coefficient", h)?;
                (a * h, 0., 0.)
            }
            Self::PowerContact {
                g_ref_w_per_k,
                temperature: t,
                force_ratio,
            } => {
                positive("reference conductance", g_ref_w_per_k)?;
                positive("force ratio", force_ratio)?;
                positive("reference temperature", t.t_ref_k)?;
                nonnegative("contact exponent", t.exponent)?;
                nonnegative("minimum temperature", t.min_k)?;
                ensure!(
                    t.max_k.is_finite()
                        && t.min_k < t.max_k
                        && (t.min_k..=t.max_k).contains(&t.t_ref_k),
                    "contact temperature range must include the reference temperature"
                );
                let g = g_ref_w_per_k * force_ratio;
                positive(
                    "maximum contact conductance",
                    g * (t.max_k / t.t_ref_k).powf(t.exponent),
                )?;
                return Ok(Kernel::Joint(g, t));
            }
            Self::WiedemannFranz {
                resistance_ohm: r,
                lorenz_w_ohm_k2: l,
            } => {
                positive("electrical resistance", r)?;
                positive("Lorenz number", l)?;
                (0., 0.5 * l / r, 0.)
            }
            Self::Radiation {
                area_m2: a,
                other_area_m2: b,
                emissivity: x,
                other_emissivity: y,
            } => (0., 0., SIGMA * pair_area(a, b, x, y)?),
            Self::EffectiveRadiation {
                exchange_area_m2: s,
            } => {
                nonnegative("exchange area", s)?;
                (0., 0., SIGMA * s)
            }
            Self::Gas {
                area_m2: a,
                other_area_m2: b,
                accommodation: x,
                other_accommodation: y,
                pressure_pa: p,
                omega_w_m2_pa_k: w,
            } => {
                nonnegative("pressure", p)?;
                positive("gas coefficient", w)?;
                (w * p * pair_area(a, b, x, y)?, 0., 0.)
            }
            Self::Mli {
                area_m2: a,
                layers,
                alpha_w_m2_k2: x,
                beta_w_m2_k4: y,
            } => {
                positive("area", a)?;
                nonnegative("MLI alpha", x)?;
                nonnegative("MLI beta", y)?;
                let factor = a / (f64::from(layers) + 1.);
                (0., 0.5 * factor * x, factor * y)
            }
        };
        ensure!(
            [linear, quadratic, quartic].iter().all(|v| v.is_finite()),
            "nonfinite link coefficient"
        );
        Ok(Kernel::Polynomial {
            linear,
            quadratic,
            quartic,
        })
    }
}

impl Kernel {
    pub(crate) fn limits(&self) -> (f64, f64) {
        match self {
            Self::Solid(m, _) => m.limits(),
            Self::Joint(_, t) => (t.min_k, t.max_k),
            _ => (0., f64::INFINITY),
        }
    }

    pub(crate) fn active(&self) -> bool {
        !matches!(
            self,
            Self::Polynomial {
                linear: 0.,
                quadratic: 0.,
                quartic: 0.
            }
        )
    }

    /// Heat flow and positive magnitudes of the endpoint derivatives.
    #[inline]
    pub(crate) fn evaluate(&self, a: f64, b: f64) -> (f64, f64, f64) {
        match self {
            Self::Solid(m, s) => (s * m.integrate(b, a), s * m.k(a), s * m.k(b)),
            Self::Joint(g, t) => {
                let slope = |x: f64| g * (x / t.t_ref_k).powf(t.exponent);
                let (ga, gb) = (slope(a), slope(b));
                let q = if a > b {
                    power_integral(b, a, ga, t.exponent)
                } else {
                    -power_integral(a, b, gb, t.exponent)
                };
                (q, ga, gb)
            }
            Self::Polynomial {
                linear: g,
                quadratic: c,
                quartic: r,
            } => {
                // Factor differences to retain small temperature drops.
                let q = (a - b) * (g + (a + b) * (c + r * (a * a + b * b)));
                let slope = |t: f64| g + t * (2. * c + 4. * r * t * t);
                (q, slope(a), slope(b))
            }
        }
    }
}
