//! Recognize interior rims on planar mesh patches. This only proposes
//! sampling rectangles. The original BVH and triangle data are untouched.
use super::{Mesh, V};
use crate::rays::{Frame, Shape};
use std::collections::HashMap;

#[derive(Clone, Copy)]
struct Edge {
    a: usize,
    b: usize,
    face: usize,
}

impl Edge {
    fn key(self) -> (usize, usize) {
        (self.a.min(self.b), self.a.max(self.b))
    }
}

impl Mesh {
    pub(in crate::rays) fn windows(&self) -> Vec<(Frame, Shape)> {
        let faces = &self.tree.items;
        if faces.len() < 6 {
            return vec![];
        }
        // Weld numerical noise from reconstructing endpoints a+e. The
        // quantized coordinates are used ONLY for adjacency lookup.
        let origin = faces[self.by_face[0]].a;
        let extent = faces
            .iter()
            .map(|t| (t.a - origin).amax().max(t.e1.amax()).max(t.e2.amax()))
            .fold(0., f64::max);
        let mut ids = HashMap::new();
        let mut vertices = Vec::new();
        let mut edges = Vec::with_capacity(3 * faces.len());
        for &face in &self.by_face {
            let t = &faces[face];
            let ids = [t.a, t.a + t.e1, t.a + t.e2].map(|p| {
                let key = (p - origin).map(|x| (x / extent * 1e11).round() as i64);
                *ids.entry(key).or_insert_with(|| {
                    vertices.push(p);
                    vertices.len() - 1
                })
            });
            for i in 0..3 {
                let (a, b) = (ids[i], ids[(i + 1) % 3]);
                if a != b {
                    edges.push(Edge { a, b, face });
                }
            }
        }
        drop(ids);
        // Interior triangulation edges vanish. Keep both uses of a crease
        // to recognize the two mouths of a through-hole in a solid.
        edges.sort_unstable_by_key(|edge| edge.key());
        let coplanar =
            |a: Edge, b: Edge| faces[a.face].n.cross(&faces[b.face].n).norm_squared() <= 1e-10;
        let mut border = Vec::new();
        for same in edges.chunk_by(|a, b| a.key() == b.key()) {
            match same {
                [e] => border.push(*e),
                [a, b] if !coplanar(*a, *b) => border.extend_from_slice(same),
                _ => {}
            }
        }
        drop(edges);
        let mut adjacent = vec![Vec::new(); vertices.len()];
        for (i, e) in border.iter().enumerate() {
            adjacent[e.a].push(i);
            adjacent[e.b].push(i);
        }
        let mut visited = vec![false; border.len()];
        let mut result = Vec::new();
        let mut points = Vec::new();
        'rim: for (start, &first) in border.iter().enumerate() {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            points.clear();
            points.push(vertices[first.a]);
            let mut at = first.b;
            let mut prev = start;
            while at != first.a {
                points.push(vertices[at]);
                let mut choices = adjacent[at]
                    .iter()
                    .copied()
                    .filter(|&k| k != prev && coplanar(first, border[k]));
                let Some(next) = choices.next() else {
                    continue 'rim;
                };
                if visited[next] || choices.next().is_some() {
                    continue 'rim;
                }
                visited[next] = true;
                prev = next;
                let e = border[next];
                at = if e.a == at { e.b } else { e.a };
            }
            if let Some(window) = rim_box(&points, faces[first.face].n) {
                result.push(window);
            }
        }
        result
    }
}

// Following the first directed edge leaves material on the left relative
// to its triangle normal. An interior contour therefore has negative area.
// Subsequent triangle windings and normals stored by the STL are immaterial.
fn rim_box(points: &[V], normal: V) -> Option<(Frame, Shape)> {
    if points.len() < 3 {
        return None;
    }
    let p = points[0];
    let mut area = 0.;
    let mut longest = V::zeros();
    let mut prev = points[points.len() - 1];
    for &q in points {
        area += (prev - p).cross(&(q - p)).dot(&normal);
        if (q - prev).norm_squared() > longest.norm_squared() {
            longest = q - prev;
        }
        prev = q;
    }
    if area >= 0. {
        return None;
    }
    let x = (longest - normal * longest.dot(&normal)).try_normalize(0.)?;
    let y = normal.cross(&x);
    let (mut lo, mut hi) = (V::zeros(), V::zeros());
    for &q in points {
        let d = q - p;
        let local = V::new(d.dot(&x), d.dot(&y), d.dot(&normal));
        lo = lo.inf(&local);
        hi = hi.sup(&local);
    }
    let span = hi - lo;
    if span.z > 1e-5 * span.x.max(span.y) || span.x <= 0. || span.y <= 0. {
        return None;
    }
    let mid = 0.5 * (hi + lo);
    let center = p + x * mid.x + y * mid.y;
    Some((
        Frame {
            center,
            normal,
            x,
            y,
        },
        Shape::Rectangle {
            width_m: span.x,
            height_m: span.y,
        },
    ))
}
