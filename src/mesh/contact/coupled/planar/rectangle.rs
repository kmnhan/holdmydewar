//! View factors from a differential area to an opening and its black screen.
use super::{Window, V};
use std::f64::consts::{PI, TAU};

impl Window {
    pub(super) fn fractions(&self, p: V) -> [f64; 2] {
        let d = self.center - p;
        let (x, y) = (self.x.dot(&d), self.y.dot(&d));
        let (w, h, g) = (self.w, self.h, self.gap);
        let (l, r) = (x - w, x + w);
        let (b, t) = (y - h, y + h);
        // Mixed primitive of g² / (π (g²+x²+y²)²).
        let corner = |a: f64, b: f64| {
            let u = (g * g + a * a).sqrt();
            let v = (g * g + b * b).sqrt();
            (a / u * (b / u).atan() + b / v * (a / v).atan()) / TAU
        };
        let open = (corner(r, t) - corner(l, t)) - (corner(r, b) - corner(l, b));

        // Near either endpoint, subtracting O(1) terms can erase a path.
        // Evaluate the smaller view factor directly in that case.
        if open < 1e-6 {
            let f = positive_integral(x, y, w, h, g * g);
            [f, 1. - f]
        } else if open > 1. - 1e-6 {
            // The projection lies inside the opening. Each quadrant leaves
            // 1/4 - corner(a,b) on the screen. Rationalize u-a and v-b.
            let outside = |a: f64, b: f64| {
                let u = (g * g + a * a).sqrt();
                let v = (g * g + b * b).sqrt();
                let du = g * g / (u + a);
                let dv = g * g / (v + b);
                // π/2 - atan(b/u) - atan(a/v) = atan((uv-ab)/(au+bv)).
                let angle = (du * v + a * dv).atan2(a * u + b * v);
                (angle + du / u * (b / u).atan() + dv / v * (a / v).atan()) / TAU
            };
            let f = outside(r, t) + outside(-l, t) + outside(r, -b) + outside(-l, -b);
            [1. - f, f]
        } else {
            [open, 1. - open]
        }
    }
}

// Bisect only the long axis until the kernel varies smoothly on the
// rectangle. A positive Gauss rule then keeps even a grazing slit visible.
fn positive_integral(x: f64, y: f64, w: f64, h: f64, g2: f64) -> f64 {
    let distance2 = g2 + x * x + y * y;
    if w.max(h).powi(2) > distance2 / 64. {
        if w >= h {
            let a = w * 0.5;
            return positive_integral(x - a, y, a, h, g2) + positive_integral(x + a, y, a, h, g2);
        }
        let a = h * 0.5;
        return positive_integral(x, y - a, w, a, g2) + positive_integral(x, y + a, w, a, g2);
    }
    const RULE: [(f64, f64); 6] = [
        (-0.932469514203152, 0.1713244923791704),
        (-0.6612093864662645, 0.3607615730481386),
        (-0.2386191860831969, 0.467913934572691),
        (0.2386191860831969, 0.467913934572691),
        (0.6612093864662645, 0.3607615730481386),
        (0.932469514203152, 0.1713244923791704),
    ];
    let mut sum = 0.;
    for (s, u) in RULE {
        let dx2 = g2 + (x + s * w).powi(2);
        for (q, v) in RULE {
            sum += u * v / (dx2 + (y + q * h).powi(2)).powi(2);
        }
    }
    sum * w * h * g2 / PI
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grazing_slit_retains_its_projected_solid_angle() {
        let mut slit = Window {
            center: V::new(0.1, 0., 1e-7),
            x: V::x(),
            y: V::y(),
            w: 0.05,
            h: 1e-6,
            gap: 1e-7,
        };
        // Bound g²/(π (x²+y²+g²)²) by replacing y²+g² with zero
        // above, and using its largest ratio to x² below.
        let (l, r) = (slit.center.x - slit.w, slit.center.x + slit.w);
        let upper = 2. * slit.h * slit.gap.powi(2) * (l.powi(-3) - r.powi(-3))
            / (3. * std::f64::consts::PI);
        let lower = upper / (1. + (slit.h.powi(2) + slit.gap.powi(2)) / l.powi(2)).powi(2);
        for x in [0.1, -0.1] {
            slit.center.x = x;
            let [f, screen] = slit.fractions(V::zeros());
            assert_eq!(f + screen, 1.);
            assert!(
                (lower..=upper).contains(&f),
                "{lower:e} <= {f:e} <= {upper:e}"
            );
            std::mem::swap(&mut slit.x, &mut slit.y);
            std::mem::swap(&mut slit.w, &mut slit.h);
        }
    }

    #[test]
    fn offset_rectangles_agree_with_integrated_strips() {
        // Reference values use 85-digit quadrature over x after integrating
        // in y. With u² = g²+x² the y primitive is
        // g² [atan(y/u) + yu/(y²+u²)] / (2πu³).
        for (x, y, w, h, gap, expected) in [
            (0.1, 0.1, 0.04, 1e-5, 1e-6, 1.4066872945943006e-15),
            (0.05007, 0., 0.05, 1e-6, 1e-7, 6.186260944290846e-9),
            (0., 0., 0.05, 0.001, 0.005, 0.1960322735833302),
            (1e-4, 2e-4, 5e-5, 1e-5, 0.01, 6.359726191536191e-6),
        ] {
            let window = Window {
                center: V::new(x, y, gap),
                x: V::x(),
                y: V::y(),
                w,
                h,
                gap,
            };
            let [open, screen] = window.fractions(V::zeros());
            assert_eq!(open + screen, 1.);
            assert!(
                (open / expected - 1.).abs() < 1e-10,
                "{open:e} vs {expected:e}"
            );
        }
    }
}
