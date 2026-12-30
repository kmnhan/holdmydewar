//! Find overlapping views without randomly discarding optical paths.
//! A sweep on the unit sphere culls disjoint directions in larger arrays.
use super::{overlap, Frame, Guide, V};

pub(super) fn coplanar(a: &Frame, b: &Frame, epsilon: f64) -> bool {
    a.normal.cross(&b.normal).norm_squared() < 1e-24
        && (a.center - b.center).dot(&a.normal).abs() <= epsilon
}

struct Cone {
    index: usize,
    dir: V,
    radius: f64,
    lo: f64,
    hi: f64,
    prefix_hi: f64,
}

#[derive(Default)]
pub(super) struct Groups {
    cones: Vec<Cone>,
    neighbors: Vec<usize>,
}

impl Groups {
    pub fn propose(
        &mut self,
        windows: &[Guide],
        stacks: bool,
        at: &Frame,
        epsilon: f64,
        add: &mut impl FnMut(&Guide),
    ) {
        let origin = at.center;
        // Direct enumeration is cheaper for a few openings.
        if windows.len() <= 8 {
            for (i, a) in windows.iter().enumerate() {
                for b in &windows[i + 1..] {
                    if let Some(g) = overlap::overlap(a, b, origin, epsilon) {
                        add(&g);
                    }
                }
                if stacks && (i == 0 || windows.len() > 3) {
                    self.neighbors.clear();
                    self.neighbors
                        .extend((0..windows.len()).filter(|&j| j != i));
                    if let Some(g) = overlap::stack(windows, i, &self.neighbors, origin, epsilon) {
                        add(&g);
                    }
                }
            }
            return;
        }
        self.index(windows, at, epsilon);
        for a in &self.cones {
            // prefix_hi is monotone, so this slice contains every
            // interval intersecting [a.lo,a.hi], including wider ones.
            let i = self.cones.partition_point(|c| c.prefix_hi < a.lo);
            let j = self.cones.partition_point(|c| c.lo <= a.hi);
            self.neighbors.clear();
            for b in &self.cones[i..j] {
                if a.index == b.index
                    || a.lo > b.hi
                    || (a.dir - b.dir).norm_squared() > (a.radius + b.radius).powi(2)
                {
                    continue;
                }
                let (first, second) = (&windows[a.index], &windows[b.index]);
                if coplanar(&first.f, &second.f, epsilon) {
                    continue;
                }
                if a.index < b.index {
                    if let Some(g) = overlap::overlap(first, second, origin, epsilon) {
                        add(&g);
                    }
                }
                if stacks {
                    self.neighbors.push(b.index);
                }
            }
            if self.neighbors.len() >= 2 {
                if let Some(g) = overlap::stack(windows, a.index, &self.neighbors, origin, epsilon)
                {
                    add(&g);
                }
            }
        }
    }

    fn index(&mut self, windows: &[Guide], at: &Frame, epsilon: f64) {
        self.cones.clear();
        let (mut lo, mut hi) = (V::repeat(1.), V::repeat(-1.));
        for (index, g) in windows.iter().enumerate() {
            let d = g.f.center - at.center;
            let r = libm::hypot(g.half.0, g.half.1);
            if d.dot(&g.f.normal).abs() <= epsilon || d.dot(&at.normal) + r <= 0. {
                continue;
            }
            let length = d.norm();
            if !length.is_finite() || length <= 0. {
                continue;
            }
            let dir = d / length;
            // Normalizing two vectors changes their distance by at most
            // 2 ||delta|| / ||d||. The box diagonal bounds ||delta||.
            let radius = (2. * r / length).min(2.) + 32. * f64::EPSILON;
            lo = lo.inf(&dir);
            hi = hi.sup(&dir);
            self.cones.push(Cone {
                index,
                dir,
                radius,
                lo: 0.,
                hi: 0.,
                prefix_hi: 0.,
            });
        }
        let axis = (hi - lo).iamax();
        for c in &mut self.cones {
            c.lo = c.dir[axis] - c.radius;
            c.hi = c.dir[axis] + c.radius;
        }
        self.cones
            .sort_unstable_by(|a, b| a.lo.total_cmp(&b.lo).then(a.index.cmp(&b.index)));
        let mut right = f64::NEG_INFINITY;
        for c in &mut self.cones {
            right = right.max(c.hi);
            c.prefix_hi = right;
        }
    }
}
