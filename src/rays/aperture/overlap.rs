//! Additional proposals for the small common projection of two openings.
//! These boxes only guide rays. An imperfect box changes variance, not the
//! domain of integration. Every physical surface is still intersected.
use super::{Frame, Guide, Shape, V};
use nalgebra::Vector2;

type Point = Vector2<f64>;

pub(super) fn clearances(a: &Guide, b: &Guide, origin: V, h: f64, add: &mut impl FnMut(&Guide)) {
    match (&a.shape, &b.shape) {
        (Shape::Disk { radius_m: outer }, Shape::Disk { radius_m: radius }) => {
            if let Some(ring) = clearance(a, *outer, origin, &b.f, h, *radius) {
                add(&ring);
            }
        }
        (Shape::Rectangle { .. }, Shape::Rectangle { .. }) => {
            // Each part of the aperture outside the projected obstruction
            // is beyond at least one of its four edges. The proposals can
            // overlap. The full mixture PDF accounts for that overlap.
            for (n, d) in projected_edges(a, b, origin, h) {
                let span = a.half.0 * n.x.abs() + a.half.1 * n.y.abs();
                // Skip roundoff at exactly coincident edges and broad
                // clearances already well sampled through the opening.
                if span + d <= 32. * f64::EPSILON * span || d > -0.6 * span {
                    continue;
                }
                let mut polygon = corners::<8>(a);
                let size = clip(&mut polygon, 4, -n, -d);
                if size >= 3 {
                    if let Some(g) = enclosing_box(a, &polygon[..size]) {
                        add(&g);
                    }
                }
            }
        }
        _ => {}
    }
}

// Project a parallel circular obstacle onto the opening. The interior of
// radius r_projected - offset is entirely covered by its silhouette. Sample
// the thin remainder with a concentric ring, even for an eccentric plug.
fn clearance(g: &Guide, outer: f64, origin: V, disk: &Frame, h: f64, radius: f64) -> Option<Guide> {
    if disk.normal.cross(&g.f.normal).norm_squared() > 1e-24 {
        return None;
    }
    let depth = (g.f.center - origin).dot(&disk.normal);
    let scale = depth / h;
    if scale * radius <= 0.8 * outer {
        return None;
    }
    let offset = ((disk.center - origin) * scale - (g.f.center - origin)).norm();
    let inner = scale * radius - offset;
    if !(inner > 0.8 * outer && outer - inner > 32. * f64::EPSILON * outer) {
        return None;
    }
    Guide::new(
        g.f,
        Shape::Annulus {
            inner_radius_m: inner,
            outer_radius_m: outer,
        },
    )
    .ok()
}

/// A proposal on the first plane expressed relative to the current vertex.
/// Keep it only when a much smaller box can be sampled than either parent.
pub(super) fn overlap(a: &Guide, b: &Guide, origin: V, epsilon: f64) -> Option<Guide> {
    let p = a.f.center - origin;
    let q = b.f.center - origin;
    let ha = p.dot(&a.f.normal);
    let hb = q.dot(&b.f.normal);
    if ha.abs() <= epsilon || hb.abs() <= epsilon {
        return None;
    }
    let parallel = a.f.normal.cross(&b.f.normal).norm_squared() < 1e-24;
    if parallel {
        let projected = q.dot(&a.f.normal);
        if ha * projected <= 0. || (ha - projected).abs() <= epsilon {
            return None;
        }
        if let (Shape::Disk { radius_m: r }, Shape::Disk { radius_m: s }) = (&a.shape, &b.shape) {
            // The projected disks intersect in a lens. Align the first
            // coordinate with their centers. This also resolves a lens at
            // arbitrary rotation with a very short common chord.
            let scale = ha / projected;
            let v = scale * q - p;
            let v = v - a.f.normal * v.dot(&a.f.normal);
            let d = v.norm();
            let s = s * scale;
            let r = *r;
            let width = r + s - d;
            if width <= 0. || d <= (r - s).abs() || width >= r.min(s) {
                return None;
            }
            let x = v / d;
            let y = a.f.normal.cross(&x);
            let half = (width * (2. * r.min(s) - width)).sqrt();
            let frame = Frame {
                center: a.f.center + x * (r - 0.5 * width),
                x,
                y,
                ..a.f
            };
            return window(frame, width, 2. * half);
        }
    }
    // Clip the first box against the four planes through the origin
    // bounding the angular projection of the second. This works also for
    // nonparallel, rotated slits. A disk's containing box is conservative.
    let mut polygon = corners::<8>(a);
    let mut size = 4;
    for (n, d) in projected_edges(a, b, origin, hb) {
        size = clip(&mut polygon, size, n, d);
        if size < 3 {
            return None;
        }
    }
    let g = enclosing_box(a, &polygon[..size])?;
    if parallel && g.area >= 0.5 * b.area * (ha / hb).powi(2) {
        return None;
    }
    Some(g)
}

// A third edge can restrict two broad overlapping views to a tiny
// triangle. Clip up to eight windows together, then refine circular
// boundaries with supporting lines. The resulting box is only a hint.
pub(super) fn stack(
    guides: &[Guide],
    start: usize,
    others: &[usize],
    origin: V,
    epsilon: f64,
) -> Option<Guide> {
    const LIMIT: usize = 8;
    let a = &guides[start];
    let p = a.f.center - origin;
    let h = p.dot(&a.f.normal);
    if h.abs() <= epsilon {
        return None;
    }
    // At most four box edges and four tangent cuts per opening.
    let mut poly = corners::<64>(a);
    let mut size = 4;
    let mut circles = [(Point::zeros(), 0.); LIMIT];
    let mut count = 0;
    let mut used = 0;
    let mut smallest = a.area;
    // A plate may have several disjoint openings and an emitter may
    // have holes in its own plane. Ignore incompatible proposals when
    // building this group. Occlusions are still checked by the walker.
    'candidate: for (i, index) in std::iter::once(start)
        .chain(others.iter().copied())
        .enumerate()
    {
        let b = &guides[index];
        let q = b.f.center - origin;
        let depth = q.dot(&b.f.normal);
        if depth.abs() <= epsilon {
            continue;
        }
        let parallel = a.f.normal.cross(&b.f.normal).norm_squared() < 1e-24;
        let z = q.dot(&a.f.normal);
        if parallel && (z * h <= 0. || (i > 0 && (z - h).abs() <= epsilon)) {
            continue;
        }
        if i != 0 {
            let mut candidate = poly;
            let mut n_vertices = size;
            for (n, d) in projected_edges(a, b, origin, depth) {
                n_vertices = clip(&mut candidate, n_vertices, n, d);
                if n_vertices < 3 {
                    continue 'candidate;
                }
            }
            poly = candidate;
            size = n_vertices;
        }
        if parallel {
            let scale = h / z;
            smallest = smallest.min(b.area * scale * scale);
            if let Shape::Disk { radius_m } = b.shape {
                let d = scale * q - p;
                circles[count] = (Point::new(d.dot(&a.f.x), d.dot(&a.f.y)), radius_m * scale);
                count += 1;
            }
        }
        used += 1;
        if used == LIMIT {
            break;
        }
    }
    if used < 3 {
        return None;
    }
    // Remove the farthest vertex outside each circle without ever
    // clipping through the circle itself. A loose bound is sufficient.
    for _ in 0..4 {
        let mut changed = false;
        for &(center, r) in &circles[..count] {
            let mut far = r * r;
            let mut n = Point::zeros();
            for x in &poly[..size] {
                let v = x - center;
                let d2 = v.norm_squared();
                if d2 > far {
                    n = v;
                    far = d2;
                }
            }
            if far > r * r {
                size = clip(&mut poly, size, n, -n.dot(&center) - r * far.sqrt());
                if size < 3 {
                    return None;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let g = enclosing_box(a, &poly[..size])?;
    (g.area < 0.1 * smallest).then_some(g)
}

fn corners<const N: usize>(a: &Guide) -> [Point; N] {
    let (u, v) = a.half;
    let mut polygon = [Point::zeros(); N];
    polygon[..4].copy_from_slice(&[
        Point::new(-u, -v),
        Point::new(u, -v),
        Point::new(u, v),
        Point::new(-u, v),
    ]);
    polygon
}

// Four half planes n dot p + d <= 0 enclose b as seen from origin,
// expressed in a's local coordinates. h is the signed depth of b.
fn projected_edges(a: &Guide, b: &Guide, origin: V, h: f64) -> [(Point, f64); 4] {
    let p = a.f.center - origin;
    let q = b.f.center - origin;
    [
        (b.f.x, b.half.0),
        (-b.f.x, b.half.0),
        (b.f.y, b.half.1),
        (-b.f.y, b.half.1),
    ]
    .map(|(axis, half)| {
        let normal = axis - (axis.dot(&q) + half) / h * b.f.normal;
        (
            Point::new(normal.dot(&a.f.x), normal.dot(&a.f.y)),
            normal.dot(&p),
        )
    })
}

fn enclosing_box(a: &Guide, polygon: &[Point]) -> Option<Guide> {
    let mut lo = polygon[0];
    let mut hi = lo;
    for x in &polygon[1..] {
        lo = lo.inf(x);
        hi = hi.sup(x);
    }
    let span = hi - lo;
    let middle = 0.5 * (lo + hi);
    let center = a.f.center + middle.x * a.f.x + middle.y * a.f.y;
    let area = span.x * span.y;
    if area >= 0.5 * a.area {
        return None;
    }
    window(Frame { center, ..a.f }, span.x, span.y)
}

fn window(f: Frame, width_m: f64, height_m: f64) -> Option<Guide> {
    if width_m <= 0. || height_m <= 0. {
        return None;
    }
    Guide::new(f, Shape::Rectangle { width_m, height_m }).ok()
}

// Sutherland-Hodgman clipping of a convex polygon adds at most one
// vertex per plane. Discard a candidate on numerical overflow.
fn clip<const N: usize>(points: &mut [Point; N], size: usize, n: Point, d: f64) -> usize {
    let mut out = [Point::zeros(); N];
    let mut count = 0;
    let mut a = points[size - 1];
    let mut fa = a.dot(&n) + d;
    for &b in &points[..size] {
        let fb = b.dot(&n) + d;
        if (fa > 0. && fb < 0.) || (fa < 0. && fb > 0.) {
            if count == N {
                return 0;
            }
            out[count] = a + (fa / (fa - fb)) * (b - a);
            count += 1;
        }
        if fb <= 0. {
            if count == N {
                return 0;
            }
            out[count] = b;
            count += 1;
        }
        a = b;
        fa = fb;
    }
    *points = out;
    count
}
