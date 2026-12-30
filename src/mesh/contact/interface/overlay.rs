//! Common integration triangles for two coincident planar patches. Clip in
//! barycentric coordinates, carrying the linear shape functions from both
//! original triangles. No projection across a physical gap is permitted.
use super::{Face, Facet};
use anyhow::{ensure, Result};
use nalgebra::{Vector2, Vector3};

type V = Vector2<f64>;

struct Triangle {
    xy: [V; 3],
    lo: V,
    hi: V,
}

fn outward(face: &Face) -> Vector3<f64> {
    let [a, b, c] = face.xyz.map(Vector3::from);
    let n = (b - a).cross(&(c - a)).normalize();
    if face.side {
        -n
    } else {
        n
    }
}

fn project(left: &[Face], right: &[Face]) -> Result<[Vec<Triangle>; 2]> {
    ensure!(
        !left.is_empty() && !right.is_empty(),
        "empty contact surface"
    );
    let reference = left
        .iter()
        .max_by(|a, b| a.area.total_cmp(&b.area))
        .unwrap();
    let normal = outward(reference);
    let origin = Vector3::from(reference.xyz[0]);
    // Drop the coordinate with largest normal component. This avoids
    // stretching nearly axis-aligned surfaces into near-degenerate triangles.
    let k = normal.iamax();
    let mut sides = [Vec::new(), Vec::new()];
    for (side, faces) in [left, right].into_iter().enumerate() {
        for f in faces {
            let n = outward(f);
            let expected = if side == 0 { 1. } else { -1. };
            ensure!(
                expected * n.dot(&normal) > 1. - 1e-10,
                "nonmatching contact triangles need coplanar faces with opposite outward normals"
            );
            let mut xy = [V::zeros(); 3];
            for (uv, &p) in xy.iter_mut().zip(&f.xyz) {
                let x = Vector3::from(p);
                let d = x - origin;
                let scale = x.amax().max(origin.amax()).max(f.area.sqrt());
                ensure!(
                    d.dot(&normal).abs() <= 256. * f64::EPSILON * scale,
                    "nonmatching contact faces must coincide in one plane. Check gap and units"
                );
                *uv = V::new(d[(k + 1) % 3], d[(k + 2) % 3]);
            }
            let [a, b, c] = xy;
            sides[side].push(Triangle {
                xy,
                lo: a.inf(&b).inf(&c),
                hi: a.sup(&b).sup(&c),
            });
        }
    }
    Ok(sides)
}

type Weights = [[f64; 3]; 2];

fn intersect_edges(a: Weights, b: Weights, i: usize) -> Weights {
    let t = a[1][i] / (a[1][i] - b[1][i]);
    let mut x: Weights =
        std::array::from_fn(|s| std::array::from_fn(|j| a[s][j] * (1. - t) + b[s][j] * t));
    x[1][i] = 0.;
    x
}

fn barycentric([a, b, c]: [V; 3], p: V) -> [f64; 3] {
    let denom = (b - a).perp(&(c - a));
    let x = (p - a).perp(&(c - a)) / denom;
    let y = (b - a).perp(&(p - a)) / denom;
    [1. - x - y, x, y].map(|w| if w.abs() < 64. * f64::EPSILON { 0. } else { w })
}

fn clip(a: &Triangle, b: &Triangle) -> Vec<Weights> {
    let mut polygon = Vec::with_capacity(6);
    for (i, &p) in a.xy.iter().enumerate() {
        let mut left = [0.; 3];
        left[i] = 1.;
        polygon.push([left, barycentric(b.xy, p)]);
    }
    let mut scratch = Vec::with_capacity(6);
    for i in 0..3 {
        if polygon.len() < 3 {
            break;
        }
        scratch.clear();
        let mut prev = *polygon.last().unwrap();
        for &next in &polygon {
            let (u, v) = (prev[1][i], next[1][i]);
            if (u > 0. && v < 0.) || (u < 0. && v > 0.) {
                scratch.push(intersect_edges(prev, next, i));
            }
            if v >= 0. {
                scratch.push(next);
            }
            prev = next;
        }
        std::mem::swap(&mut polygon, &mut scratch);
    }
    polygon
}

fn integrate(a: &Face, b: &Face, polygon: &[Weights], out: &mut Vec<Facet>) -> f64 {
    if polygon.len() < 3 {
        return 0.;
    }
    let mut total = 0.;
    let xy = |p: Weights| V::new(p[0][1], p[0][2]);
    let root = xy(polygon[0]);
    for edge in polygon[1..].windows(2) {
        let area = a.area * (xy(edge[0]) - root).perp(&(xy(edge[1]) - root)).abs();
        if area <= 64. * f64::EPSILON * a.area.min(b.area) {
            continue;
        }
        let mut corners = [polygon[0], edge[0], edge[1]];
        for weights in corners.iter_mut().flatten() {
            let sum = weights.iter().sum::<f64>();
            for w in weights {
                *w /= sum;
            }
        }
        out.push(Facet {
            a: a.dof,
            b: b.dof,
            area,
            corners: Some(Box::new(corners)),
        });
        total += area;
    }
    total
}

pub(super) fn intersect(left: &[Face], right: &[Face]) -> Result<Vec<Facet>> {
    let sides = project(left, right)?;
    let mut out = vec![];
    let mut covered = [vec![0.; left.len()], vec![0.; right.len()]];
    // Sweep along the dimension with the larger number of typical faces.
    let mut span = V::zeros();
    let mut lo = V::repeat(f64::INFINITY);
    let mut hi = V::repeat(f64::NEG_INFINITY);
    let mut events = vec![];
    for (s, triangles) in sides.iter().enumerate() {
        for (i, tri) in triangles.iter().enumerate() {
            span += tri.hi - tri.lo;
            lo = lo.inf(&tri.lo);
            hi = hi.sup(&tri.hi);
            events.push((s, i));
        }
    }
    let axis = (hi - lo).component_div(&span).iamax();
    let cross = 1 - axis;
    events.sort_unstable_by(|&(s, i), &(t, j)| {
        sides[s][i].lo[axis]
            .total_cmp(&sides[t][j].lo[axis])
            .then((s, i).cmp(&(t, j)))
    });
    let mut active: [Vec<usize>; 2] = [vec![], vec![]];
    for (s, i) in events {
        let a = &sides[s][i];
        let other = 1 - s;
        active[other].retain(|&j| sides[other][j].hi[axis] > a.lo[axis]);
        for &j in &active[other] {
            let b = &sides[other][j];
            if b.hi[cross] <= a.lo[cross] || b.lo[cross] >= a.hi[cross] {
                continue;
            }
            let (u, v) = if s == 0 { (i, j) } else { (j, i) };
            let polygon = clip(&sides[0][u], &sides[1][v]);
            let area = integrate(&left[u], &right[v], &polygon, &mut out);
            covered[0][u] += area;
            covered[1][v] += area;
        }
        active[s].push(i);
    }
    // Check every original face on both sides. Checking only the total could
    // accept a missing region compensated by a doubly covered region.
    for (s, faces) in [left, right].into_iter().enumerate() {
        for (i, f) in faces.iter().enumerate() {
            let coverage = covered[s][i] / f.area;
            ensure!((coverage-1.).abs()<=1e-8,
                "contact coverage {coverage:.10} on side {s}, facet {i}. Select coincident footprints without gaps or overlaps");
        }
    }
    Ok(out)
}
