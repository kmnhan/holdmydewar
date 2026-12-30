//! Importance sampling of launch position on finite panels and triangle meshes.
//! Directions alone cannot resolve two tiny stops whose shared field of
//! view covers only a small fraction of the emitting surface.
use super::{Frame, Guides, Primitive, Rng, Shape, V};
use crate::rays::{geometry::Site, Hole};

type Origin<P> = (Frame, P);
use nalgebra::Vector2;

type Point = Vector2<f64>;

// Positive outside and negative inside. For rectangles the infinity-norm
// distance suffices because the sampling regions are themselves boxes.
fn margin(shape: &Shape, p: Point) -> f64 {
    match *shape {
        Shape::Disk { radius_m } => p.norm() - radius_m,
        Shape::Annulus {
            inner_radius_m: a,
            outer_radius_m: b,
        } => {
            let r = p.norm();
            (r - b).max(a - r)
        }
        Shape::Rectangle { width_m, height_m } => {
            (p.x.abs() - 0.5 * width_m).max(p.y.abs() - 0.5 * height_m)
        }
    }
}

#[derive(Clone, Copy)]
struct Box2 {
    lo: Point,
    hi: Point,
}

impl Box2 {
    fn around(center: Point, half: Point) -> Self {
        Self {
            lo: center - half,
            hi: center + half,
        }
    }
    fn contains(&self, p: Point) -> bool {
        p.x >= self.lo.x && p.x <= self.hi.x && p.y >= self.lo.y && p.y <= self.hi.y
    }
}

struct Projection {
    center: Point,
    half: Point,
    near: f64,
    far: f64,
}

impl Projection {
    // Bound the intersection of the launch plane with all rays through
    // both apertures. For depths z1<z2 the extrapolated point is
    // p1 + c (p1-p2), c = z1/(z2-z1). Extremes occur at the endpoints.
    fn pair(&self, b: &Projection) -> Option<Box2> {
        let (a, b) = if self.far < b.near {
            (self, b)
        } else if b.far < self.near {
            (b, self)
        } else {
            return None;
        };
        let at = |c: f64| {
            Box2::around(
                a.center + c * (a.center - b.center),
                a.half + c * (a.half + b.half),
            )
        };
        let lo = at(a.near / (b.far - a.near));
        let hi = at(a.far / (b.near - a.far));
        Some(Box2 {
            lo: lo.lo.inf(&hi.lo),
            hi: lo.hi.sup(&hi.hi),
        })
    }
}

// Use physical panel coordinates, or centered barycentric coordinates on
// one triangle. The two row vectors map a displacement into that chart.
struct Patch<'a> {
    index: usize,
    center: V,
    normal: V,
    u: V,
    v: V,
    limit: Point,
    jacobian: f64,
    panel: Option<(&'a Shape, &'a [Hole])>,
}

struct Region {
    patch: usize,
    bounds: Box2,
    fraction: f64,
    importance: f64,
    cumulative: f64,
}

impl Region {
    // Rank by proposal area per unit of requested sampling probability.
    // Splitting one facet into many small ones should not raise its priority.
    fn priority(&self, other: &Self) -> std::cmp::Ordering {
        (self.fraction / self.importance).total_cmp(&(other.fraction / other.importance))
    }
}

#[derive(Default)]
pub(in crate::rays) struct Positions {
    regions: Vec<Region>,
    extra: f64,
}

impl Positions {
    pub fn build(
        guides: &Guides,
        shape: &Primitive,
        area: f64,
        reverse: bool,
        epsilon: f64,
    ) -> Self {
        let mut sampler = Self::default();
        if guides.windows.is_empty() {
            return sampler;
        }
        let mut projected = Vec::with_capacity(guides.windows.len());
        let mut add = |mut patch: Patch| {
            if reverse {
                patch.normal = -patch.normal;
            }
            sampler.project(guides, area, epsilon, &patch, &mut projected);
        };
        match shape {
            Primitive::Plane(f, Some(boundary), holes) => {
                let (a, b) = boundary.half_size();
                add(Patch {
                    index: 0,
                    center: f.center,
                    normal: f.normal,
                    u: f.x,
                    v: f.y,
                    limit: Point::new(a, b),
                    jacobian: 1.,
                    panel: Some((boundary, holes)),
                });
            }
            Primitive::Mesh(mesh) => {
                for (index, (center, normal, u, v, jacobian)) in mesh.charts().enumerate() {
                    add(Patch {
                        index,
                        center,
                        normal,
                        u,
                        v,
                        limit: Point::repeat(0.5),
                        jacobian,
                        panel: None,
                    });
                }
            }
            _ => return sampler,
        }
        sampler.finish();
        sampler
    }

    fn project(
        &mut self,
        guides: &Guides,
        area: f64,
        epsilon: f64,
        patch: &Patch,
        projected: &mut Vec<Projection>,
    ) {
        let limit = patch.limit;
        let normal = patch.normal;
        let scale = Point::new(patch.u.norm(), patch.v.norm());
        projected.clear();
        let mut add = |p: Box2, mut importance: f64| {
            let lo = p.lo.sup(&-limit);
            let hi = p.hi.inf(&limit);
            let span = hi - lo;
            let fraction = span.x * span.y * patch.jacobian / area;
            if span.x <= 0. || span.y <= 0. || !(fraction > 0. && fraction <= 0.25) {
                return false;
            }
            if patch.panel.is_none() {
                // Avoid oversampling highly tessellated areas. Apportion
                // this box across triangles by the area falling on each.
                let raw = p.hi - p.lo;
                let full = raw.x * raw.y * patch.jacobian / area;
                if lo.x + lo.y >= 0. || !(full > 0. && full <= 0.25) {
                    return false;
                }
                importance *= fraction / full;
                // A mesh with many windows can otherwise accumulate one
                // list per triangle. Bound storage for these optional hints.
                const KEEP: usize = 65536;
                if self.regions.len() >= 2 * KEEP {
                    self.regions.select_nth_unstable_by(KEEP, Region::priority);
                    self.regions.truncate(KEEP);
                }
            }
            self.regions.push(Region {
                patch: patch.index,
                bounds: Box2 { lo, hi },
                fraction,
                importance,
                cumulative: 0.,
            });
            fraction < importance && !(lo == -limit && hi == limit)
        };
        for g in &guides.windows {
            let d = g.f.center - patch.center;
            let extent = |n: &V| g.half.0 * g.f.x.dot(n).abs() + g.half.1 * g.f.y.dot(n).abs();
            let h = d.dot(&normal);
            let near = h - extent(&normal);
            if near <= epsilon {
                continue;
            }
            let far = h + extent(&normal);
            let center = Point::new(d.dot(&patch.u), d.dot(&patch.v));
            let half = Point::new(extent(&patch.u), extent(&patch.v));
            // Cover the steep near field and its tails. For a small
            // parallel opening the kernel scales as distance^-4. Doubling
            // lateral range gives ~1/4 the integrated weight per annulus.
            // Stop when ordinary area sampling covers the next scale.
            // When the projection falls just outside the emitting area,
            // concentrate on the nearest real edge, including hole rims.
            let mut distance = far;
            if let Some((boundary, holes)) = patch.panel {
                let mut gap = margin(boundary, center);
                for hole in holes {
                    gap = gap.max(-margin(&hole.shape, center - Point::from(hole.offset_m)));
                }
                distance = distance.max(2. * gap);
            }
            let mut span = half + distance * scale;
            let mut importance = 1.;
            // A neighboring triangle might first overlap a larger box.
            if patch.panel.is_none() {
                let gap = (center.abs() - limit)
                    .component_div(&span)
                    .max()
                    .max((center.x + center.y) / (span.x + span.y));
                if gap > 0.5 {
                    let factor = 2. * gap;
                    span *= factor;
                    importance /= factor * factor;
                }
            }
            while add(Box2::around(center, span), importance) {
                span *= 2.;
                importance *= 0.25;
            }
            projected.push(Projection {
                center,
                half,
                near,
                far,
            });
        }
        // Keep the proposal list linear in the size of perforated arrays.
        // For many apertures, prioritize neighbors in projected angle.
        // Other paths still have full support under the ordinary sample.
        const NEIGHBORS: usize = 16;
        if projected.len() > NEIGHBORS + 1 {
            projected.sort_unstable_by(|a, b| {
                let x = a.center / (a.near + a.far);
                let y = b.center / (b.near + b.far);
                x.x.total_cmp(&y.x).then_with(|| x.y.total_cmp(&y.y))
            });
        }
        for (i, current) in projected.iter().enumerate() {
            for other in &projected[i.saturating_sub(NEIGHBORS)..i] {
                if let Some(bounds) = current.pair(other) {
                    add(bounds, 1.);
                }
            }
        }
    }

    fn finish(&mut self) {
        self.regions.sort_unstable_by(Region::priority);
        let mut sum = 0.;
        self.regions.retain(|p| {
            if sum + p.fraction > 0.25 {
                return false;
            }
            sum += p.fraction;
            true
        });
        // Keep neighboring regions of a facet contiguous. Both sampling
        // and membership lookup remain logarithmic in the number of faces.
        self.regions.sort_by_key(|r| r.patch);
        let normalization = self.regions.iter().map(|r| r.importance).sum::<f64>();
        if normalization > 0. {
            self.extra = (1. - sum) / normalization;
            let mut cumulative = 0.;
            for r in &mut self.regions {
                cumulative += r.fraction + self.extra * r.importance;
                r.cumulative = cumulative;
            }
        } else {
            self.regions.clear();
        }
    }

    fn on_patch(&self, index: usize) -> &[Region] {
        let v = &self.regions;
        let start = v.partition_point(|r| r.patch < index);
        let end = v.partition_point(|r| r.patch <= index);
        &v[start..end]
    }

    /// One point sampled from a mixture of small rectangles and one from
    /// the rest of the emitting area. Rectangles can overlap and can
    /// protrude outside the emitter. Such samples receive the correct
    /// mixture density or zero weight, respectively.
    pub fn draw<P: Site>(
        &self,
        shape: &Primitive,
        cdf: &[f64],
        rng: &mut Rng,
    ) -> (Origin<P>, Option<(Origin<P>, f64)>) {
        if self.regions.is_empty() {
            if let Primitive::Mesh(mesh) = shape {
                let (i, u, v) = mesh.coordinates(cdf, rng);
                let (center, normal) = mesh.point(i, u, v);
                return ((Frame::at(center, normal), P::on_face(i, u, v)), None);
            }
            return ((shape.sample(cdf, rng), P::default()), None);
        }
        let u = rng.f64();
        let i = self.regions.partition_point(|r| r.cumulative < u);
        let r = &self.regions[i.min(self.regions.len() - 1)];
        let p = r.bounds.lo
            + (r.bounds.hi - r.bounds.lo).component_mul(&Point::new(rng.f64(), rng.f64()));
        let (ordinary, aimed, regions) = match shape {
            Primitive::Plane(f, Some(boundary), holes) => {
                let point = |p: Point| {
                    (
                        Frame {
                            center: f.center + p.x * f.x + p.y * f.y,
                            ..*f
                        },
                        P::default(),
                    )
                };
                let solid = |p: Point| !holes.iter().any(|h| h.contains(p.x, p.y));
                let ordinary = loop {
                    let (x, y) = boundary.sample(rng);
                    let a = Point::new(x, y);
                    if solid(a) && !self.regions.iter().any(|r| r.bounds.contains(a)) {
                        break point(a);
                    }
                };
                let aimed = (boundary.contains(p.x, p.y) && solid(p)).then(|| point(p));
                (ordinary, aimed, &self.regions[..])
            }
            Primitive::Mesh(mesh) => {
                let frame = |i, x, y| {
                    let (center, normal) = mesh.point(i, x, y);
                    (Frame::at(center, normal), P::on_face(i, x, y))
                };
                let ordinary = loop {
                    let (i, x, y) = mesh.coordinates(cdf, rng);
                    let a = Point::new(x - 0.5, y - 0.5);
                    if !self.on_patch(i).iter().any(|r| r.bounds.contains(a)) {
                        break frame(i, x, y);
                    }
                };
                // The unit square is clipped to u + v <= 1. The entire
                // rectangular proposal still enters the mixture density.
                let aimed = (p.x + p.y <= 0.).then(|| frame(r.patch, p.x + 0.5, p.y + 0.5));
                (ordinary, aimed, self.on_patch(r.patch))
            }
            _ => unreachable!(),
        };
        let targeted = aimed.map(|frame| {
            let density: f64 = regions
                .iter()
                .filter(|r| r.bounds.contains(p))
                .map(|r| 1. + self.extra * r.importance / r.fraction)
                .sum();
            (frame, density.recip())
        });
        (ordinary, targeted)
    }
}
