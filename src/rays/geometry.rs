use super::{azimuth, bvh::Bounds, mesh::Mesh};
use crate::positive;
use anyhow::{ensure, Result};
use fastrand::Rng;
use nalgebra::Vector3;
use serde::{Deserialize, Serialize};
use std::f64::consts::{PI, TAU};
use std::path::{Path, PathBuf};

pub(super) type V = Vector3<f64>;
pub(super) type Hit<P> = (f64, V, P);

/// Compile away all per-point bookkeeping for isothermal ray studies.
pub(super) trait Site: Copy + Default {
    fn on_face(face: usize, u: f64, v: f64) -> Self;
}

impl Site for () {
    #[inline(always)]
    fn on_face(_: usize, _: f64, _: f64) {}
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Shape {
    Disk {
        radius_m: f64,
    },
    Annulus {
        inner_radius_m: f64,
        outer_radius_m: f64,
    },
    Rectangle {
        width_m: f64,
        height_m: f64,
    },
}

impl Shape {
    pub fn area_m2(&self) -> Result<f64> {
        let a = match *self {
            Self::Disk { radius_m: r } => {
                positive("radius", r)?;
                PI * r * r
            }
            Self::Annulus {
                inner_radius_m: a,
                outer_radius_m: b,
            } => {
                positive("inner radius", a)?;
                ensure!(b > a, "outer radius must exceed inner radius");
                PI * (b - a) * (b + a)
            }
            Self::Rectangle {
                width_m: w,
                height_m: h,
            } => {
                positive("width", w)?;
                positive("height", h)?;
                w * h
            }
        };
        positive("shape area", a)?;
        Ok(a)
    }

    pub(super) fn contains(&self, x: f64, y: f64) -> bool {
        match *self {
            Self::Disk { radius_m: r } => x * x + y * y <= r * r,
            Self::Annulus {
                inner_radius_m: a,
                outer_radius_m: b,
            } => {
                let r2 = x * x + y * y;
                r2 >= a * a && r2 <= b * b
            }
            Self::Rectangle {
                width_m: w,
                height_m: h,
            } => 2. * x.abs() <= w && 2. * y.abs() <= h,
        }
    }

    pub(super) fn half_size(&self) -> (f64, f64) {
        match *self {
            Self::Disk { radius_m: r }
            | Self::Annulus {
                outer_radius_m: r, ..
            } => (r, r),
            Self::Rectangle {
                width_m: w,
                height_m: h,
            } => (w * 0.5, h * 0.5),
        }
    }

    // Minimum and maximum distance from (x,y) to any point of this
    // connected shape. Used for exact containment and overlap with rings.
    fn radial_span(&self, x: f64, y: f64) -> (f64, f64) {
        match *self {
            Self::Disk { radius_m: r } => {
                let d = libm::hypot(x, y);
                ((d - r).max(0.), d + r)
            }
            Self::Annulus {
                inner_radius_m: a,
                outer_radius_m: b,
            } => {
                let d = libm::hypot(x, y);
                ((d - b).max(a - d).max(0.), d + b)
            }
            Self::Rectangle { .. } => {
                let (u, v) = self.half_size();
                (
                    libm::hypot((x.abs() - u).max(0.), (y.abs() - v).max(0.)),
                    libm::hypot(x.abs() + u, y.abs() + v),
                )
            }
        }
    }

    fn contains_hole(&self, hole: &Hole) -> bool {
        let [x, y] = hole.offset_m.map(f64::abs);
        match *self {
            Self::Disk { radius_m: r } => hole.shape.radial_span(x, y).1 <= r,
            Self::Annulus {
                inner_radius_m: a,
                outer_radius_m: b,
            } => {
                let (near, far) = hole.shape.radial_span(x, y);
                near >= a && far <= b
            }
            Self::Rectangle { .. } => {
                let (u, v) = hole.shape.half_size();
                self.contains(x + u, y + v)
            }
        }
    }

    // Exact for axis-aligned rectangles and circles in the same local frame.
    fn area_without(&self, holes: &[Hole]) -> Result<f64> {
        let full = self.area_m2()?;
        let mut area = full;
        for (index, h) in holes.iter().enumerate() {
            ensure!(
                self.contains_hole(h),
                "hole {index} extends outside the emitting panel"
            );
            ensure!(
                !holes[..index].iter().any(|prev| prev.overlaps(h)),
                "overlapping holes on emitting panel at hole {index}"
            );
            area -= h.shape.area_m2()?;
        }
        // Sampling is by rejection. Bound the expected work for thin remnants.
        ensure!(
            area >= full * 0.01,
            "less than 1% emitting area remains, use a mesh"
        );
        Ok(area)
    }

    pub(super) fn sample(&self, rng: &mut Rng) -> (f64, f64) {
        match *self {
            Self::Disk { radius_m: r } => {
                let rho = r * rng.f64().sqrt();
                let (s, c) = azimuth(rng);
                (rho * c, rho * s)
            }
            Self::Annulus {
                inner_radius_m: a,
                outer_radius_m: b,
            } => {
                let rho = (a * a + rng.f64() * ((b - a) * (b + a))).sqrt();
                let (s, c) = azimuth(rng);
                (rho * c, rho * s)
            }
            Self::Rectangle {
                width_m: w,
                height_m: h,
            } => ((rng.f64() - 0.5) * w, (rng.f64() - 0.5) * h),
        }
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Hole {
    #[serde(default)]
    pub offset_m: [f64; 2],
    pub shape: Shape,
}

impl Hole {
    fn overlaps(&self, other: &Self) -> bool {
        let x = (self.offset_m[0] - other.offset_m[0]).abs();
        let y = (self.offset_m[1] - other.offset_m[1]).abs();
        match (&self.shape, &other.shape) {
            (
                Shape::Annulus {
                    inner_radius_m: a,
                    outer_radius_m: b,
                },
                shape,
            )
            | (
                shape,
                Shape::Annulus {
                    inner_radius_m: a,
                    outer_radius_m: b,
                },
            ) => {
                let (near, far) = shape.radial_span(x, y);
                near < *b && far > *a
            }
            (Shape::Disk { radius_m: r }, Shape::Disk { radius_m: s }) => libm::hypot(x, y) < r + s,
            (Shape::Rectangle { .. }, Shape::Rectangle { .. }) => {
                let (a, b) = self.shape.half_size();
                let (c, d) = other.shape.half_size();
                x < a + c && y < b + d
            }
            (Shape::Disk { radius_m: r }, rect) | (rect, Shape::Disk { radius_m: r }) => {
                let (a, b) = rect.half_size();
                libm::hypot((x - a).max(0.), (y - b).max(0.)) < *r
            }
        }
    }
    pub(super) fn contains(&self, x: f64, y: f64) -> bool {
        self.shape
            .contains(x - self.offset_m[0], y - self.offset_m[1])
    }
}

/// All primitives are opaque, infinitely thin, two-sided surfaces. A cylinder
/// is lateral only. Add explicit end panels for a closed tube.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Geometry {
    Panel {
        center_m: [f64; 3],
        normal: [f64; 3],
        x_axis: Option<[f64; 3]>,
        boundary: Option<Shape>,
        #[serde(default)]
        holes: Vec<Hole>,
    },
    Cylinder {
        center_m: [f64; 3],
        axis: [f64; 3],
        radius_m: f64,
        length_m: f64,
    },
    Sphere {
        center_m: [f64; 3],
        radius_m: f64,
    },
    /// List of triangles in the coordinate system of the scene.
    Triangles {
        vertices_m: Vec<[[f64; 3]; 3]>,
    },
    /// holdmydewar multiplies STL coordinates by `scale_m` before it adds `translation_m`.
    Stl {
        path: PathBuf,
        scale_m: f64,
        #[serde(default)]
        translation_m: [f64; 3],
    },
}

#[derive(Clone, Copy)]
pub(crate) struct Frame {
    pub center: V,
    pub normal: V,
    pub x: V,
    pub y: V,
}

pub(super) fn vector(a: [f64; 3]) -> Result<V> {
    ensure!(a.into_iter().all(f64::is_finite), "nonfinite vector");
    Ok(a.into())
}

fn unit(a: V) -> Result<V> {
    let n = a.norm();
    positive("direction norm", n)?;
    Ok(a / n)
}

// Choose a tangent away from the nearest pole. Works for either sign of n.
pub(super) fn tangent(n: V) -> V {
    if n.z.abs() < 0.9 {
        V::new(-n.y, n.x, 0.).normalize()
    } else {
        V::new(n.z, 0., -n.x).normalize()
    }
}

impl Frame {
    pub(super) fn at(center: V, normal: V) -> Self {
        let x = tangent(normal);
        Self {
            center,
            normal,
            x,
            y: normal.cross(&x),
        }
    }

    pub fn new(center: [f64; 3], normal: [f64; 3], x_axis: Option<[f64; 3]>) -> Result<Self> {
        let center = vector(center)?;
        let normal = unit(vector(normal)?)?;
        let x = if let Some(x) = x_axis {
            let a = unit(vector(x)?)?;
            // A direct subtraction loses orthogonality when the supplied
            // direction is almost parallel to the normal.
            let y = normal.cross(&a);
            ensure!(y.norm() > 1e-10, "x_axis is parallel to the normal");
            unit(y.cross(&normal))?
        } else {
            tangent(normal)
        };
        Ok(Self {
            center,
            normal,
            x,
            y: normal.cross(&x),
        })
    }
}

pub(super) struct Ray {
    pub origin: V,
    pub dir: V,
    pub min: f64,
}

pub(super) enum Primitive {
    Plane(Frame, Option<Shape>, Vec<Hole>),
    Cylinder(V, V, f64, f64),
    Sphere(V, f64),
    Mesh(Mesh),
}

impl Geometry {
    pub(super) fn build(&self, base: &Path) -> Result<Primitive> {
        Ok(match self {
            Self::Panel {
                center_m,
                normal,
                x_axis,
                boundary,
                holes,
            } => {
                let f = Frame::new(*center_m, *normal, *x_axis)?;
                if let Some(b) = boundary {
                    b.area_m2()?;
                }
                for h in holes {
                    h.shape.area_m2()?;
                    ensure!(
                        h.offset_m.iter().all(|x| x.is_finite()),
                        "nonfinite hole offset"
                    );
                }
                Primitive::Plane(f, boundary.clone(), holes.clone())
            }
            Self::Cylinder {
                center_m,
                axis,
                radius_m,
                length_m,
            } => {
                positive("radius", *radius_m)?;
                positive("length", *length_m)?;
                Primitive::Cylinder(
                    vector(*center_m)?,
                    unit(vector(*axis)?)?,
                    *radius_m,
                    *length_m * 0.5,
                )
            }
            Self::Sphere { center_m, radius_m } => {
                positive("radius", *radius_m)?;
                Primitive::Sphere(vector(*center_m)?, *radius_m)
            }
            Self::Triangles { vertices_m } => Primitive::Mesh(Mesh::triangles(vertices_m)?),
            Self::Stl {
                path,
                scale_m,
                translation_m,
            } => {
                positive("STL coordinate scale", *scale_m)?;
                Primitive::Mesh(Mesh::stl(
                    &base.join(path),
                    *scale_m,
                    vector(*translation_m)?,
                )?)
            }
        })
    }
}

impl Primitive {
    pub fn bounds(&self) -> Option<Bounds> {
        Some(match self {
            Self::Plane(_, None, _) => return None,
            Self::Plane(f, Some(shape), _) => {
                let (a, b) = shape.half_size();
                Bounds::around(f.center, f.x.abs() * a + f.y.abs() * b)
            }
            Self::Cylinder(c, axis, r, h) => Bounds::around(*c, axis.abs() * *h + V::repeat(*r)),
            Self::Sphere(c, r) => Bounds::around(*c, V::repeat(*r)),
            Self::Mesh(mesh) => mesh.bounds(),
        })
    }

    pub fn sampling_data(&self) -> Result<(f64, Vec<f64>)> {
        let mut cdf = vec![];
        let area = match self {
            Self::Plane(_, boundary, holes) => boundary
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("probe panel needs a finite boundary"))?
                .area_without(holes)?,
            Self::Cylinder(_, _, r, half) => TAU * r * 2. * half,
            Self::Sphere(_, r) => 4. * PI * r * r,
            Self::Mesh(mesh) => {
                cdf = mesh.cumulative_area();
                cdf[cdf.len() - 1]
            }
        };
        positive("probe area", area)?;
        Ok((area, cdf))
    }

    /// Sample uniformly in physical area with a right-handed tangent frame.
    pub fn sample(&self, cdf: &[f64], rng: &mut Rng) -> Frame {
        let (center, normal) = match self {
            Self::Plane(f, boundary, holes) => {
                let shape = boundary.as_ref().expect("finite probe");
                let (u, v) = loop {
                    let (u, v) = shape.sample(rng);
                    if !holes.iter().any(|h| h.contains(u, v)) {
                        break (u, v);
                    }
                };
                return Frame {
                    center: f.center + u * f.x + v * f.y,
                    normal: f.normal,
                    x: f.x,
                    y: f.y,
                };
            }
            Self::Cylinder(c, axis, r, half) => {
                let (s, co) = azimuth(rng);
                let u = tangent(*axis);
                let n = co * u + s * axis.cross(&u);
                (c + *r * n + (2. * rng.f64() - 1.) * half * axis, n)
            }
            Self::Sphere(c, r) => {
                let z = 2. * rng.f64() - 1.;
                let (s, co) = azimuth(rng);
                let rho = (1. - z * z).sqrt();
                let n = V::new(rho * co, rho * s, z);
                (c + *r * n, n)
            }
            Self::Mesh(mesh) => mesh.sample(cdf, rng),
        };
        Frame::at(center, normal)
    }

    #[inline(always)]
    pub fn hit<P: Site>(&self, ray: &Ray, max: f64) -> Option<Hit<P>> {
        match self {
            Self::Plane(frame, boundary, holes) => {
                let d = ray.dir.dot(&frame.normal);
                if d == 0. {
                    return None;
                }
                let offset = frame.center - ray.origin;
                let t = offset.dot(&frame.normal) / d;
                if !(t > ray.min && t < max) {
                    return None;
                }
                let p = ray.dir * t - offset;
                let (x, y) = (p.dot(&frame.x), p.dot(&frame.y));
                if boundary.as_ref().is_some_and(|shape| !shape.contains(x, y))
                    || holes.iter().any(|h| h.contains(x, y))
                {
                    return None;
                }
                Some((t, frame.normal, P::default()))
            }
            Self::Cylinder(center, axis, r, h) => {
                let oc = ray.origin - center;
                let (z, d) = (oc.dot(axis), ray.dir.dot(axis));
                let a = oc - z * axis;
                let u = ray.dir - d * axis;
                let roots = roots(a, u, *r)?;
                // An oblique ray can enter above the end and hit the far wall.
                for t in roots {
                    if t > ray.min && t < max && (z + t * d).abs() <= *h {
                        return Some((t, (a + u * t).normalize(), P::default()));
                    }
                }
                None
            }
            Self::Sphere(center, r) => {
                let a = ray.origin - center;
                for t in roots(a, ray.dir, *r)? {
                    if t > ray.min && t < max {
                        return Some((t, (a + ray.dir * t).normalize(), P::default()));
                    }
                }
                None
            }
            Self::Mesh(mesh) => mesh.hit(ray, max),
        }
    }
}

// Stable quadratic solution, also used for an axial projection onto a circle.
fn roots(p: V, v: V, r: f64) -> Option<[f64; 2]> {
    let a = v.norm_squared();
    if a < 1e-30 {
        return None;
    }
    let b = p.dot(&v);
    let c = p.norm_squared() - r * r;
    let mut disc = b.mul_add(b, -a * c);
    if disc.abs() < 1e-6 * b * b {
        // The two terms can cancel for a small distant target. Use the
        // transverse distance to the ray instead of subtracting ranges.
        disc = a.mul_add(r * r, -p.cross(&v).norm_squared());
    }
    if disc <= 0. {
        return None;
    }
    let q = -b - disc.sqrt().copysign(b);
    let (t1, t2) = (q / a, c / q);
    Some([t1.min(t2), t1.max(t2)])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn near_parallel_axis_still_defines_an_orthonormal_panel() {
        let frame = Frame::new([0.; 3], [1., 2., 3.], Some([1. + 1e-8, 2., 3.])).unwrap();
        assert!(frame.x.dot(&frame.normal).abs() < 1e-14);
        assert!(frame.y.dot(&frame.normal).abs() < 1e-14);
        assert!((frame.x.cross(&frame.y) - frame.normal).norm() < 1e-14);
    }

    #[test]
    fn a_distant_small_cylinder_still_intercepts_transverse_rays() {
        let cylinder = Primitive::Cylinder(V::new(10., 0., 0.), V::z(), 1e-6, 0.5);
        let ray = Ray {
            origin: V::new(0., 0.5e-6, 0.),
            dir: V::x(),
            min: 1e-10,
        };
        let (t, n, ()) = cylinder.hit(&ray, f64::INFINITY).unwrap();
        assert!((t - (10. - 0.75_f64.sqrt() * 1e-6)).abs() < 1e-13, "{t}");
        assert!((n.y - 0.5).abs() < 1e-8);
    }
}
