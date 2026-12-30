//! Conforming edge bisection. An edge is split in every cell and boundary
//! triangle containing it. Ordering by physical length and endpoint coordinates
//! makes both sides of a joint independent of local numbering and winding.
use super::{Mesh, Refinement, Study, Surface, Target};
use crate::mesh::{field, Patch, PAIRS};
use anyhow::{ensure, Result};
use std::cmp::Ordering;
use std::collections::HashMap;

type Edge = [usize; 2];

fn edge(a: usize, b: usize) -> Edge {
    [a.min(b), a.max(b)]
}

fn compare(a: [f64; 3], b: [f64; 3]) -> Ordering {
    a.partial_cmp(&b)
        .expect("finite vertices checked at assembly")
}

struct Split<'a> {
    v: &'a [[f64; 3]],
    mids: HashMap<Edge, usize>,
    parents: Vec<Edge>,
}
impl Split<'_> {
    fn mark(&mut self, e: Edge) {
        self.mids.entry(e).or_insert_with(|| {
            self.parents.push(e);
            self.v.len() + self.parents.len() - 1
        });
    }
    fn priority(&self, [i, j]: Edge) -> (f64, [f64; 3], [f64; 3]) {
        let (a, b) = (self.v[i], self.v[j]);
        let length2 = (0..3).map(|k| (a[k] - b[k]).powi(2)).sum();
        if compare(a, b).is_lt() {
            (length2, a, b)
        } else {
            (length2, b, a)
        }
    }

    // Splits on vertices of the original simplex only. A face inherits the
    // same sequence as in its neighbor, even across a refinement transition.
    fn children<const N: usize>(&self, cell: [usize; N], out: &mut Vec<[usize; N]>) {
        let mut selected = [([0, 0], 0); 6];
        let mut count = 0;
        for i in 0..N {
            for j in i + 1..N {
                let key = edge(cell[i], cell[j]);
                if let Some(&mid) = self.mids.get(&key) {
                    selected[count] = (key, mid);
                    count += 1;
                }
            }
        }
        selected[..count].sort_unstable_by(|&(a, _), &(b, _)| {
            let (la, a1, a2) = self.priority(a);
            let (lb, b1, b2) = self.priority(b);
            lb.total_cmp(&la)
                .then_with(|| compare(a1, b1))
                .then_with(|| compare(a2, b2))
        });
        let start = out.len();
        out.push(cell);
        for &([a, b], mid) in &selected[..count] {
            for index in start..out.len() {
                let mut copy = out[index];
                if let (Some(i), Some(j)) = (
                    copy.iter().position(|v| *v == a),
                    copy.iter().position(|v| *v == b),
                ) {
                    out[index][i] = mid;
                    copy[j] = mid;
                    out.push(copy);
                }
            }
        }
    }
}

pub(super) fn is_contact(study: &Study, mesh: &Mesh, name: &str) -> bool {
    let matches = |s: &Surface| s.mesh == mesh.name && s.patch == name;
    study
        .contacts
        .iter()
        .any(|c| matches(&c.from) || matches!(&c.to,Target::Surface(s) if matches(s)))
}

fn refine(
    mesh: &Mesh,
    study: &Study,
    mode: Refinement,
    limit: usize,
    radiation: Option<&[bool]>,
) -> Result<Option<(Mesh, Vec<Edge>)>> {
    let mut active = vec![mode == Refinement::Uniform; mesh.vertices_m.len()];
    if mode != Refinement::Uniform {
        if let Some(marked) = radiation {
            active.copy_from_slice(marked);
        }
    }
    for p in &mesh.patches {
        if let Patch::Surface { node, triangles } = p {
            if is_contact(study, mesh, node) {
                for &v in triangles.iter().flatten() {
                    active[v] = true;
                }
            }
        }
    }
    let mut split = Split {
        v: &mesh.vertices_m,
        mids: HashMap::new(),
        parents: Vec::new(),
    };
    for tet in &mesh.tetrahedra {
        if tet.iter().any(|&i| active[i]) {
            for (i, j) in PAIRS {
                split.mark(edge(tet[i], tet[j]));
            }
        }
    }
    let mut cells = Vec::with_capacity((mesh.tetrahedra.len() * 8).min(limit));
    let mut offsets = Vec::with_capacity(mesh.tetrahedra.len() + 1);
    for &tet in &mesh.tetrahedra {
        offsets.push(cells.len());
        split.children(tet, &mut cells);
        if cells.len() > limit {
            return Ok(None);
        }
    }
    offsets.push(cells.len());
    let mut vertices = mesh.vertices_m.clone();
    vertices.extend(
        split
            .parents
            .iter()
            .map(|&[a, b]| std::array::from_fn(|j| 0.5 * split.v[a][j] + 0.5 * split.v[b][j])),
    );
    // Only inherit a clamp over an exterior facet covered by that clamp.
    // A chord across the interior between clamped vertices remains free.
    let mut ports = mesh.ports.clone();
    if !ports.is_empty() {
        let mut port = vec![usize::MAX; vertices.len()];
        for (i, p) in ports.iter().enumerate() {
            for &v in &p.vertices {
                port[v] = i;
            }
        }
        mesh.topology(|[a, b, c], _| {
            let p = port[a];
            if p != usize::MAX && port[b] == p && port[c] == p {
                for e in [edge(a, b), edge(a, c), edge(b, c)] {
                    if let Some(&i) = split.mids.get(&e) {
                        if port[i] == usize::MAX {
                            port[i] = p;
                            ports[p].vertices.push(i);
                        }
                    }
                }
            }
        })?;
    }
    let patches = mesh
        .patches
        .iter()
        .map(|patch| match patch {
            Patch::Surface { node, triangles } => {
                let mut faces = Vec::with_capacity(4 * triangles.len());
                for &face in triangles {
                    split.children(face, &mut faces);
                }
                Patch::Surface {
                    node: node.clone(),
                    triangles: faces,
                }
            }
            Patch::Volume { node, elements } => Patch::Volume {
                node: node.clone(),
                elements: elements.as_ref().map(|ids| {
                    ids.iter()
                        .flat_map(|&i| offsets[i]..offsets[i + 1])
                        .collect()
                }),
            },
        })
        .collect();
    Ok(Some((
        Mesh {
            name: mesh.name.clone(),
            material: mesh.material.clone(),
            tolerance: mesh.tolerance,
            max_iterations: mesh.max_iterations,
            vertices_m: vertices,
            tetrahedra: cells,
            ports,
            patches,
        },
        split.parents,
    )))
}

pub(super) enum Step {
    Ready(Vec<Mesh>),
    Limit(super::StopReason),
}

pub(super) fn next(
    meshes: &[Mesh],
    study: &Study,
    mode: Refinement,
    temperatures: &mut [Vec<f64>],
    mut optics: Option<&mut super::coupled::Data>,
) -> Result<Step> {
    let mut remaining = study.options.max_tetrahedra;
    let mut next = Vec::new();
    let mut maps = Vec::new();
    for (i, m) in meshes.iter().enumerate() {
        let marked = optics.as_ref().map(|o| o.marked[i].as_slice());
        let Some((mesh, map)) = refine(m, study, mode, remaining, marked)? else {
            return Ok(Step::Limit(super::StopReason::MaxTetrahedra));
        };
        remaining -= mesh.tetrahedra.len();
        maps.push(map);
        next.push(mesh);
    }
    // Do not alter the last solution if there is too little room for a level.
    ensure!(
        maps.iter().any(|m| !m.is_empty()),
        "no contact edges available for refinement"
    );
    if let Some(data) = optics.as_deref_mut() {
        if !data.advance(meshes, &next, &maps)? {
            return Ok(Step::Limit(super::StopReason::MaxDeposits));
        }
    }
    for (index, ((t, map), mesh)) in temperatures.iter_mut().zip(maps).zip(&next).enumerate() {
        // Contact quadrature interpolates temperature, the interior interpolates
        // the conductivity integral. Preserve both traces on the new mesh.
        let mut contact = vec![false; mesh.vertices_m.len()];
        for patch in &mesh.patches {
            if let Patch::Surface { node, triangles } = patch {
                if is_contact(study, mesh, node)
                    || optics
                        .as_ref()
                        .is_some_and(|o| o.is_radiating(index, mesh, node))
                {
                    for &i in triangles.iter().flatten() {
                        contact[i] = true;
                    }
                }
            }
        }
        t.reserve(map.len());
        for [a, b] in map {
            t.push(if contact[t.len()] {
                0.5 * t[a] + 0.5 * t[b]
            } else {
                field::midpoint(&mesh.material, t[a], t[b])?
            });
        }
    }
    Ok(Step::Ready(next))
}
