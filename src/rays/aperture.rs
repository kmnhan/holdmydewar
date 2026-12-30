//! Split a Lambertian distribution over the union of small projected windows
//! and its complement. Windows change sampling only, never ray intersections.
mod groups;
mod overlap;
mod position;
use super::{tangent, Finish, Frame, Primitive, Shape, V};
use anyhow::{ensure, Context, Result};
use fastrand::Rng;
pub(super) use position::Positions;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ApertureSampling {
    /// Derive windows from panel holes, annuli, planar mesh rims and open tubes.
    pub automatic: bool,
    /// Additional virtual windows, for instance at openings in an STL.
    pub windows: Vec<SamplingWindow>,
    /// Limit successive guided branches. A zero limit uses ordinary cosine rays.
    pub max_guided_legs: usize,
}

impl Default for ApertureSampling {
    fn default() -> Self {
        Self {
            automatic: true,
            windows: vec![],
            max_guided_legs: 2,
        }
    }
}

/// A two-sided sampling region. It has no material or boundary condition.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SamplingWindow {
    pub center_m: [f64; 3],
    pub normal: [f64; 3],
    pub x_axis: Option<[f64; 3]>,
    pub shape: Shape,
}

/// Source of a fixed sampling window in the scene.
#[derive(Clone, Copy, Debug, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WindowKind {
    Manual,
    PanelHole,
    MeshRim,
    AnnulusCenter,
    TubeEnd,
}

/// A region for guided rays. The region can include obstructions.
#[derive(Clone, Debug, Serialize)]
pub struct WindowInfo {
    pub kind: WindowKind,
    /// Absent for an explicit sampling window.
    pub node: Option<String>,
    /// Zero-based index in surfaces. Absent for the probe and manual windows.
    pub surface_index: Option<usize>,
    pub area_m2: f64,
    /// This value can also be supplied as a manual sampling window.
    pub window: SamplingWindow,
}

#[derive(Clone)]
struct Guide {
    f: Frame,
    shape: Shape,
    area: f64,
    half: (f64, f64),
}

impl Guide {
    fn new(f: Frame, shape: Shape) -> Result<Self> {
        ensure!(
            f.center.iter().all(|c| c.is_finite()),
            "nonfinite sampling window center"
        );
        Ok(Self {
            f,
            area: shape.area_m2()?,
            half: shape.half_size(),
            shape,
        })
    }
}

#[derive(Default)]
pub(super) struct Guides {
    // Explicit windows, panel holes and mesh rims precede open tube ends.
    windows: Vec<Guide>,
    origins: Vec<(WindowKind, Option<usize>)>,
    panels: usize,
    levels: usize,
    mirrors: Vec<Frame>,
    blockers: Vec<Guide>,
}

impl Guides {
    fn insert(&mut self, window: Guide, kind: WindowKind, index: Option<usize>) {
        self.windows.push(window);
        self.origins.push((kind, index));
    }

    pub fn report(&self, world: &super::World, has_probe: bool) -> Vec<WindowInfo> {
        self.windows
            .iter()
            .zip(&self.origins)
            .map(|(g, &(kind, index))| WindowInfo {
                kind,
                node: index.map(|i| world.names[world.objects[i].1[0].source].clone()),
                surface_index: index.and_then(|i| i.checked_sub(usize::from(has_probe))),
                area_m2: g.area,
                window: SamplingWindow {
                    center_m: g.f.center.into(),
                    normal: g.f.normal.into(),
                    x_axis: Some(g.f.x.into()),
                    shape: g.shape.clone(),
                },
            })
            .collect()
    }

    fn finish_panels(&mut self, epsilon: f64) {
        self.panels = self.windows.len();
        // One plane of perforations never needs projected overlaps.
        // Three distinct planes enable the more expensive joint clipping.
        let mut planes = Vec::<&Frame>::with_capacity(3);
        for g in &self.windows {
            if !planes.iter().any(|p| groups::coplanar(p, &g.f, epsilon)) {
                planes.push(&g.f);
                if planes.len() == 3 {
                    break;
                }
            }
        }
        self.levels = planes.len();
    }

    pub fn len(&self) -> usize {
        self.windows.len()
    }
}

impl ApertureSampling {
    pub(super) fn build(
        &self,
        objects: &[(Primitive, [Finish; 2])],
        epsilon: f64,
    ) -> Result<Guides> {
        let mut set = Guides::default();
        for (i, window) in self.windows.iter().enumerate() {
            let frame = Frame::new(window.center_m, window.normal, window.x_axis)
                .with_context(|| format!("sampling window {i}"))?;
            set.insert(
                Guide::new(frame, window.shape.clone())
                    .with_context(|| format!("sampling window {i}"))?,
                WindowKind::Manual,
                None,
            );
        }
        if self.max_guided_legs == 0 {
            return Ok(Guides::default());
        }
        if !self.automatic {
            set.finish_panels(epsilon);
            return Ok(set);
        }
        let mut planes = Vec::new();
        for (index, (shape, finish)) in objects.iter().enumerate() {
            if let Primitive::Mesh(mesh) = shape {
                for (frame, shape) in mesh.windows() {
                    // Inferred bounds are optional. A degenerate estimate
                    // must not invalidate an otherwise usable mesh.
                    if let Ok(window) = Guide::new(frame, shape) {
                        set.insert(window, WindowKind::MeshRim, Some(index));
                    }
                }
            }
            if let Primitive::Plane(f, boundary, holes) = shape {
                match boundary {
                    None => planes.push(f),
                    Some(boundary @ (Shape::Disk { .. } | Shape::Rectangle { .. })) => {
                        set.blockers.push(Guide::new(*f, boundary.clone())?)
                    }
                    Some(Shape::Annulus { inner_radius_m, .. }) => {
                        // The unoccupied center of an annular plate is a
                        // physical opening, even without an entry in holes.
                        set.insert(
                            Guide::new(
                                *f,
                                Shape::Disk {
                                    radius_m: *inner_radius_m,
                                },
                            )?,
                            WindowKind::AnnulusCenter,
                            Some(index),
                        );
                    }
                }
                if finish.iter().any(|s| s.epsilon < 1. && s.specular > 0.)
                    && !set
                        .mirrors
                        .iter()
                        .any(|other| groups::coplanar(other, f, epsilon))
                {
                    set.mirrors.push(*f);
                }
                for h in holes {
                    let center = f.center + h.offset_m[0] * f.x + h.offset_m[1] * f.y;
                    set.insert(
                        Guide::new(Frame { center, ..*f }, h.shape.clone())?,
                        WindowKind::PanelHole,
                        Some(index),
                    );
                }
            }
        }
        set.finish_panels(epsilon);
        for (index, (shape, _)) in objects.iter().enumerate() {
            if let Primitive::Cylinder(c, axis, r, half) = shape {
                let x = tangent(*axis);
                for sign in [-1., 1.] {
                    let center = c + (sign * half) * axis;
                    // An infinite coplanar stop already contributes all its
                    // holes. Guiding to the entire cap just increases noise.
                    if planes.iter().any(|p| {
                        p.normal.cross(axis).norm_squared() < 1e-24
                            && (p.center - center).dot(axis).abs() <= epsilon
                    }) {
                        continue;
                    }
                    set.insert(
                        Guide::new(
                            Frame {
                                center,
                                normal: *axis,
                                x,
                                y: axis.cross(&x),
                            },
                            Shape::Disk { radius_m: *r },
                        )?,
                        WindowKind::TubeEnd,
                        Some(index),
                    );
                }
            }
        }
        let circles = set
            .windows
            .iter()
            .any(|w| matches!(w.shape, Shape::Disk { .. }));
        let slots = set
            .windows
            .iter()
            .any(|w| matches!(w.shape, Shape::Rectangle { .. }));
        set.blockers.retain(|b| match b.shape {
            Shape::Disk { .. } => circles,
            Shape::Rectangle { .. } => slots,
            Shape::Annulus { .. } => false,
        });
        Ok(set)
    }
}

impl Guide {
    fn image(&self, mirror: &Frame) -> Self {
        let reflect = |v: V| v - 2. * v.dot(&mirror.normal) * mirror.normal;
        Self {
            f: Frame {
                center: mirror.center + reflect(self.f.center - mirror.center),
                normal: reflect(self.f.normal),
                x: reflect(self.f.x),
                y: reflect(self.f.y),
            },
            ..self.clone()
        }
    }
}

struct Target {
    guide: Guide,
    offset: V,
    height: f64,
    // Upper bound on the projected Lambertian integral and on its
    // single uniform-area importance weight at this origin.
    bound: f64,
}

impl Target {
    /// Distance to the virtual window along direction d. No occlusion test
    /// here: even a blocked direction belongs to the sampling distribution.
    #[inline]
    fn distance(&self, d: V) -> Option<f64> {
        let f = &self.guide.f;
        let dot = d.dot(&f.normal);
        if dot * self.height <= 0. {
            return None;
        }
        let t = self.height / dot;
        let v = t * d - self.offset;
        self.guide
            .shape
            .contains(v.dot(&f.x), v.dot(&f.y))
            .then_some(t)
    }
    /// Uniform area density transformed to solid angle.
    #[inline]
    fn pdf(&self, t: f64) -> f64 {
        t * t * (t / self.height.abs()) / self.guide.area
    }
}

/// Scratch space reused at successive diffuse vertices in one worker.
#[derive(Default)]
pub(super) struct Targets {
    candidates: Vec<Target>,
    groups: groups::Groups,
    extra: f64,
}

impl Targets {
    // Bound the rejection cost of the ordinary ray and leave most of the
    // power on that branch. A large window still gets ordinary cosine rays.
    const MAX_UNION: f64 = 0.25;

    pub fn prepare(&mut self, guides: &Guides, at: &Frame, epsilon: f64) {
        self.candidates.clear();
        let mut total = 0.;
        let mut add = |g: &Guide| {
            let offset = g.f.center - at.center;
            let height = offset.dot(&g.f.normal);
            if height.abs() <= epsilon {
                return;
            }
            let (a, b) = g.half;
            let front = offset.dot(&at.normal);
            let span = a * at.normal.dot(&g.f.x).abs() + b * at.normal.dot(&g.f.y).abs();
            if front + span <= 0. {
                return;
            }
            // A rectangular bounding box also encloses a disk. Using its
            // nearest point gives a lower bound on distance, even off axis.
            let x = (offset.dot(&g.f.x).abs() - a).max(0.);
            let y = (offset.dot(&g.f.y).abs() - b).max(0.);
            let r2 = height * height + x * x + y * y;
            let bound = (g.area / (PI * r2)) * (height.abs() / r2.sqrt());
            if bound > 0. && bound <= Self::MAX_UNION {
                total += bound;
                self.candidates.push(Target {
                    guide: g.clone(),
                    offset,
                    height,
                    bound,
                });
            }
        };
        for guide in &guides.windows {
            add(guide);
        }
        // A plug can leave a thin ring or a very narrow strip. Keep
        // the full opening too. The plug itself can be hot or perforated.
        for b in &guides.blockers {
            let h = (b.f.center - at.center).dot(&b.f.normal);
            if h.abs() <= epsilon {
                continue;
            }
            for g in &guides.windows {
                overlap::clearances(g, b, at.center, h, &mut add);
            }
        }
        let openings = &guides.windows[..guides.panels];
        // Build the mixture before sampling. Randomly excluding a rare
        // route on some histories leaves those histories dependent on
        // extremely unlikely hits under the complementary cosine law.
        if guides.levels >= 2 {
            self.groups
                .propose(openings, guides.levels >= 3, at, epsilon, &mut add);
        }
        for m in &guides.mirrors {
            let side = (at.center - m.center).dot(&m.normal);
            // A hit or a hole on the mirror can round to either side.
            // Both ends of a reflected path must clear the mirror plane.
            if side.abs() <= epsilon {
                continue;
            }
            let facing = side.signum() * m.normal;
            for g in openings {
                if (g.f.center - m.center).dot(&facing) > epsilon {
                    add(&g.image(m));
                }
            }
        }
        if total > Self::MAX_UNION {
            // Prefer the small openings. Excluded windows remain in the
            // physical scene and are covered by the complementary sample.
            self.candidates
                .sort_unstable_by(|a, b| a.bound.total_cmp(&b.bound));
            total = 0.;
            self.candidates.retain(|g| {
                if total + g.bound > Self::MAX_UNION {
                    return false;
                }
                total += g.bound;
                true
            });
        }
        // Selection probabilities sum to one and dominate each window's
        // bound. Give even the smallest window a useful chance of selection.
        self.extra = (1. - total) / self.candidates.len().max(1) as f64;
    }

    /// Sample one member of the union with the full mixture density. A ray
    /// through several aligned stops must be counted only once. The returned
    /// weight is the cosine density divided by that mixture density.
    #[inline]
    pub fn sample(&self, normal: V, rng: &mut Rng) -> Option<(V, f64)> {
        let v = &self.candidates;
        if v.is_empty() {
            return None;
        }
        let i = if v.len() == 1 {
            0
        } else {
            let mut u = rng.f64();
            v.iter()
                .position(|t| {
                    u -= t.bound + self.extra;
                    u <= 0.
                })
                .unwrap_or(v.len() - 1)
        };
        let t = &v[i];
        let (x, y) = t.guide.shape.sample(rng);
        let delta = t.offset + x * t.guide.f.x + y * t.guide.f.y;
        let distance = delta.norm();
        let d = delta / distance;
        let cosine = d.dot(&normal);
        if cosine <= 0. {
            return None;
        }
        let mut density = t.pdf(distance) * (t.bound + self.extra);
        for (j, g) in v.iter().enumerate() {
            if j == i {
                continue;
            }
            if let Some(r) = g.distance(d) {
                density += g.pdf(r) * (g.bound + self.extra);
            }
        }
        let w = cosine / (PI * density);
        debug_assert!((0.0..=1.0 + 1e-12).contains(&w));
        (w > 0.).then_some((d, w.min(1.)))
    }

    #[inline]
    pub fn contains(&self, dir: V) -> bool {
        self.candidates.iter().any(|t| t.distance(dir).is_some())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundoff_at_a_mirror_does_not_create_a_reflected_window() {
        let epsilon = 1e-10;
        let count = |launch_z: f64, opening_z: f64| {
            let mut guides = Guides::default();
            guides.mirrors.push(Frame::at(V::z(), V::z()));
            let opening = Frame::at(opening_z * V::z(), V::z());
            guides.insert(
                Guide::new(opening, Shape::Disk { radius_m: 0.01 }).unwrap(),
                WindowKind::PanelHole,
                None,
            );
            guides.finish_panels(epsilon);
            let at = Frame::at(launch_z * V::z(), -V::z());
            let mut targets = Targets::default();
            targets.prepare(&guides, &at, epsilon);
            targets.candidates.len()
        };
        // The mirror is at z = 1 m. Neither a launch on the mirror nor
        // a hole in it adds an image. The hole still has a direct view.
        for z in [1.0_f64.next_down(), 1., 1.0_f64.next_up()] {
            assert_eq!(count(z, 1.5), 0, "launch position z = {z}");
            assert_eq!(count(1.5, z), 1, "opening position z = {z}");
        }
        assert_eq!(count(1. + 2. * epsilon, 1.5), 1);
        assert_eq!(count(1.5, 1. + 2. * epsilon), 2);
    }
}
