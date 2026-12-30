//! Bind stable optical endpoints to thermal faces. Every deposit has a
//! nonnegative exchange area and contributes in both thermal directions.
use super::{
    kernel::{Builder, Moments, Sample},
    Kernel, Radiation, Thermal,
};
use crate::{
    mesh::{Mesh, Patch},
    rays::{
        spatial::{Block, Kind, Object, Scene},
        Geometry,
    },
    Law, Link,
};
use anyhow::{ensure, Context, Result};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    path::Path,
};

#[derive(Clone)]
pub(super) struct Skin {
    pub mesh: usize,
    pub patch: usize,
    pub emissivity: f64,
    pub area: f64,
}

impl Skin {
    pub fn triangles<'a>(&self, meshes: &'a [Mesh]) -> &'a [[usize; 3]] {
        match &meshes[self.mesh].patches[self.patch] {
            Patch::Surface { triangles, .. } => triangles,
            _ => unreachable!("validated surface"),
        }
    }
}

#[derive(Clone)]
pub(super) struct Catalog {
    pub skins: Vec<Skin>,
    pub names: Vec<String>,
    pub nodes: Vec<Option<String>>,
    pub boundaries: usize,
    pub scales: Vec<f64>,
    pub omitted: BTreeMap<String, usize>,
}

impl Catalog {
    pub fn skin(&self, source: usize) -> Option<&Skin> {
        self.skins.get(source.wrapping_sub(1))
    }
    pub fn build(model: &mut Thermal, rad: &Radiation, base: &Path) -> Result<(Self, Scene)> {
        let mut objects = Vec::new();
        let mut skins = Vec::new();
        let mut nodes = vec![rad.environment.as_ref().map(|e| e.node.clone())];
        let mut names = vec!["environment".to_string()];
        let mut selected = HashSet::new();
        let mut oriented = HashMap::new();
        let mut occupied = HashSet::new();
        let mut omitted = BTreeMap::new();
        for s in &rad.surfaces {
            let key = format!("{}.{}", s.mesh, s.patch);
            ensure!(
                selected.insert(key.clone()),
                "repeated radiating patch {key}"
            );
            let m = model
                .meshes
                .iter()
                .position(|m| m.name == s.mesh)
                .with_context(|| format!("unknown radiating mesh {}", s.mesh))?;
            let mesh = &mut model.meshes[m];
            if let std::collections::hash_map::Entry::Vacant(entry) = oriented.entry(m) {
                entry.insert(mesh.oriented_surfaces()?);
            }
            let patch = mesh
                .patches
                .iter()
                .position(|p| p.node() == s.patch)
                .with_context(|| format!("unknown radiating patch {key}"))?;
            let faces = oriented
                .get_mut(&m)
                .unwrap()
                .remove(&s.patch)
                .with_context(|| format!("radiation requires an exterior surface patch {key}"))?;
            ensure!(faces.len() < u32::MAX as usize, "too many faces on {key}");
            let mut area = 0.;
            let mut vertices_m = Vec::with_capacity(faces.len());
            for &f in &faces {
                let mut sorted = f;
                sorted.sort_unstable();
                ensure!(
                    occupied.insert((m, sorted)),
                    "overlapping radiation facet on {key}"
                );
                let v = f.map(|j| mesh.vertices_m[j]);
                let [a, b, c] = v.map(nalgebra::Vector3::from);
                area += 0.5 * (b - a).cross(&(c - a)).norm();
                vertices_m.push(v);
            }
            // An entire face set held at one network temperature needs no
            // field unknowns. Preserve its spatial tally for diagnostics.
            let clamp = mesh
                .ports
                .iter()
                .find(|p| p.vertices.contains(&faces[0][0]))
                .and_then(|p| {
                    let vertices: HashSet<_> = p.vertices.iter().copied().collect();
                    faces
                        .iter()
                        .flatten()
                        .all(|v| vertices.contains(v))
                        .then(|| p.node.clone())
                });
            // Both bisection and the ray mesh start in this exact order.
            mesh.patches[patch] = Patch::Surface {
                node: s.patch.clone(),
                triangles: faces,
            };
            objects.push(Object {
                geometry: Geometry::Triangles { vertices_m },
                emissivity: s.emissivity,
                specular: s.specular,
                kind: Kind::Mesh,
            });
            nodes.push(clamp);
            names.push(key);
            skins.push(Skin {
                mesh: m,
                patch,
                emissivity: s.emissivity,
                area,
            });
        }
        for (i, m) in model.meshes.iter().enumerate() {
            let mut count = 0;
            m.topology(|face, _| {
                if !occupied.contains(&(i, face)) {
                    count += 1;
                }
            })?;
            omitted.insert(m.name.clone(), count);
            for p in &m.patches {
                if super::super::refine::is_contact(model, m, p.node()) {
                    if let Patch::Surface { triangles, .. } = p {
                        for &f in triangles {
                            let mut sorted = f;
                            sorted.sort_unstable();
                            ensure!(
                                !occupied.contains(&(i, sorted)),
                                "radiation overlaps contact on {}.{}",
                                m.name,
                                p.node()
                            );
                        }
                    }
                }
            }
        }
        let check = |name: &str, fixed: bool| -> Result<()> {
            let n = model
                .network
                .nodes
                .iter()
                .find(|v| v.name == name)
                .with_context(|| format!("unknown radiation terminal '{name}'"))?;
            ensure!(
                !fixed || n.fixed_k.is_some(),
                "black reservoir '{name}' needs fixed_k"
            );
            Ok(())
        };
        if let Some(e) = &rad.environment {
            check(&e.node, true)?;
        }
        for (i, r) in rad.reservoirs.iter().enumerate() {
            check(&r.node, true)?;
            objects.push(Object {
                geometry: r.geometry.clone(),
                emissivity: 1.,
                specular: 0.,
                kind: Kind::Boundary,
            });
            nodes.push(Some(r.node.clone()));
            names.push(format!("reservoir[{i}] {}", r.node));
        }
        for (i, r) in rad.bodies.iter().enumerate() {
            check(&r.node, false)?;
            objects.push(Object {
                geometry: r.geometry.clone(),
                emissivity: r.emissivity,
                specular: r.specular,
                kind: Kind::Body,
            });
            nodes.push(Some(r.node.clone()));
            names.push(format!("body[{i}] {}", r.node));
        }
        let options = &rad.sampling;
        let scene = Scene::build(objects, &options.aperture_sampling, options.epsilon_m, base)?;
        ensure!(
            scene.launches() > 0,
            "no emitting surfaces in radiation scene"
        );
        let scales = scene.scales.clone();
        Ok((
            Self {
                skins,
                names,
                nodes,
                scales,
                omitted,
                boundaries: rad.reservoirs.len(),
            },
            scene,
        ))
    }
}

// The tracer enumerates ordered paths. For one-sided boundaries there
// is only one estimate. An i -> i path appears in both orientations.
pub(crate) fn reciprocal(a: f64, b: f64) -> f64 {
    if b == 0. {
        1.
    } else {
        b / (a + b)
    }
}

pub(in super::super) struct Data {
    pub marked: Vec<Vec<bool>>,
    pub(super) timers: Option<super::Timers>,
    pub(super) coverage: super::uncertainty::Coverage,
    pub(super) pilot: Option<super::results::Pilot>,
    pub(super) plane: Option<super::planar::Plane>,
    pub(super) cat: Catalog,
    pub blocks: Vec<Block>,
    pub batches: usize,
    pub area: BTreeMap<(usize, usize), Vec<f64>>,
    baths: Vec<(usize, usize, usize, usize, Moments)>,
    pairs: Vec<usize>,
}

#[derive(Clone, Copy)]
pub(in super::super) struct View<'a> {
    pub(super) data: &'a Data,
    pub(super) omit: Option<usize>,
}

impl Data {
    // For rays, weight is a dimensionless deposited fraction on input.
    // For deterministic quadrature it is already the effective area in m².
    pub(super) fn new(
        cat: Catalog,
        mut blocks: Vec<Block>,
        batches: usize,
        rays: usize,
    ) -> Result<Self> {
        ensure!(
            blocks.iter().map(|b| b.samples.len()).sum::<usize>() <= u32::MAX as usize / 15,
            "too many deposits for 32-bit sparse edge indices"
        );
        let mut area = BTreeMap::<_, Vec<f64>>::new();
        for block in &mut blocks {
            let a = block.source;
            let ca = cat.scales[a];
            let mut closure = block.remaining;
            for p in &mut block.samples {
                let b = p.target as usize;
                ensure!(
                    b != 0 || cat.nodes[0].is_some(),
                    "a ray escaped from {}. Close the enclosure or specify radiation.environment",
                    cat.names[a]
                );
                closure += p.weight;
                if rays > 0 {
                    p.weight *= ca * reciprocal(ca, cat.scales[b]) / rays as f64;
                }
                ensure!(
                    p.weight.is_finite() && p.weight >= 0.,
                    "invalid exchange area"
                );
                area.entry((a, b)).or_insert_with(|| vec![0.; batches])[block.batch] += p.weight;
            }
            if rays > 0 {
                ensure!(
                    (closure - block.histories as f64).abs() <= 1e-9 * block.histories as f64,
                    "incomplete launch weight for {}",
                    cat.names[a]
                );
            }
        }
        Ok(Self {
            cat,
            blocks,
            batches,
            area,
            baths: vec![],
            pairs: vec![],
            marked: vec![],
            timers: None,
            coverage: Default::default(),
            plane: None,
            pilot: None,
        })
    }

    pub fn view(&self) -> View<'_> {
        View {
            data: self,
            omit: None,
        }
    }

    // Reuse face-to-bath fifth moments across every nonlinear solve and
    // leave-one-batch-out replicate on the current mesh.
    pub fn prepare(&mut self) {
        let _time = self.timers.as_ref().map(|p| p.assembly.start());
        self.baths.clear();
        self.pairs.clear();
        let mut indices = HashMap::new();
        for (index, block) in self.blocks.iter().enumerate() {
            let a = block.source;
            let mut pair = false;
            for p in &block.samples {
                // A vanishing complementary fraction has no thermal port.
                // Never bind a zero-weight stencil to a missing terminal.
                if p.weight == 0. {
                    continue;
                }
                let b = p.target as usize;
                let (skin, face, uv, node) =
                    match (self.cat.nodes[a].is_none(), self.cat.nodes[b].is_none()) {
                        (true, true) => {
                            pair = true;
                            continue;
                        }
                        (false, false) => continue,
                        (true, false) => (a, p.a, p.origin, b),
                        (false, true) => (b, p.b, p.hit, a),
                    };
                let slot = *indices
                    .entry((skin, face, node, block.batch))
                    .or_insert_with(|| {
                        self.baths.push((
                            skin,
                            face as usize,
                            node,
                            block.batch,
                            Moments::default(),
                        ));
                        self.baths.len() - 1
                    });
                self.baths[slot].4.add(uv, p.weight);
            }
            if pair {
                self.pairs.push(index);
            }
        }
    }
}

impl View<'_> {
    pub(in super::super) fn pooled(self) -> bool {
        self.omit.is_none()
    }
    pub(super) fn factor(&self) -> f64 {
        if self.omit.is_some() {
            self.data.batches as f64 / (self.data.batches - 1) as f64
        } else {
            1.
        }
    }
    fn pairs(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        self.data.area.iter().filter_map(|(&(i, j), v)| {
            let area = self.factor()
                * v.iter()
                    .enumerate()
                    .filter(|(k, _)| self.omit != Some(*k))
                    .map(|(_, x)| x)
                    .sum::<f64>();
            (area > 0.).then_some((i, j, area))
        })
    }
    /// Independent surface totals for a leave-one-out replicate. Recover
    /// face-to-terminal powers from moments and only traverse raw samples
    /// for exchanges between different free surfaces.
    pub(super) fn surface_watts(&self, meshes: &[Mesh], state: &super::super::State) -> Vec<f64> {
        use super::kernel::slope;
        let d = self.data;
        let cat = &d.cat;
        let temp = |i: usize| state.solution.nodes[cat.nodes[i].as_ref().unwrap()].temperature_k;
        let mut powers = vec![0.; cat.names.len()];
        let mut add = |i: usize, j: usize, q: f64| {
            powers[i] -= q;
            powers[j] += q;
        };
        let factor = self.factor();
        for (i, j, area) in self.pairs() {
            if i != j && cat.nodes[i].is_some() && cat.nodes[j].is_some() {
                let (a, b) = (temp(i), temp(j));
                add(i, j, area * slope(a, b) * (a - b));
            }
        }
        for &(i, f, j, batch, ref moments) in &d.baths {
            if Some(batch) != self.omit {
                let s = &cat.skins[i - 1];
                let t = s.triangles(meshes)[f].map(|k| state.temperature[s.mesh][k]);
                add(i, j, factor * moments.outgoing(t, temp(j)));
            }
        }
        for &index in &d.pairs {
            let block = &d.blocks[index];
            if self.omit == Some(block.batch) {
                continue;
            }
            let i = block.source;
            for p in &block.samples {
                let j = p.target as usize;
                if i == j || cat.nodes[j].is_some() {
                    continue;
                }
                let a = d.temperature(meshes, state, i, p.a, p.origin);
                let b = d.temperature(meshes, state, j, p.b, p.hit);
                add(i, j, factor * p.weight * slope(a, b) * (a - b));
            }
        }
        powers
    }

    pub(in super::super) fn connect(&self, neighbors: &mut [Vec<usize>]) {
        let cat = &self.data.cat;
        for (i, j, _) in self.pairs() {
            if let (Some(a), Some(b)) = (cat.skin(i), cat.skin(j)) {
                if a.mesh != b.mesh && cat.nodes[i].is_none() && cat.nodes[j].is_none() {
                    neighbors[a.mesh].push(b.mesh);
                    neighbors[b.mesh].push(a.mesh);
                }
            }
        }
    }
    pub(in super::super) fn boundaries(
        &self,
        group: &[usize],
        surfaces: &mut HashSet<(String, String)>,
        ports: &mut std::collections::BTreeSet<String>,
        meshes: &[Mesh],
    ) {
        let cat = &self.data.cat;
        for s in &cat.skins {
            if group.contains(&s.mesh) {
                let mesh = &meshes[s.mesh];
                surfaces.insert((mesh.name.clone(), mesh.patches[s.patch].node().to_string()));
            }
        }
        for (i, j, _) in self.pairs() {
            for (a, b) in [(i, j), (j, i)] {
                if cat.nodes[a].is_none() && cat.skin(a).is_some_and(|s| group.contains(&s.mesh)) {
                    if let Some(node) = &cat.nodes[b] {
                        ports.insert(node.clone());
                    }
                }
            }
        }
    }
    pub(in super::super) fn links(&self) -> Vec<Link> {
        let mut map = BTreeMap::new();
        for (i, j, b) in self.pairs() {
            if let (Some(a), Some(c)) = (&self.data.cat.nodes[i], &self.data.cat.nodes[j]) {
                if a != c {
                    *map.entry((a.min(c), a.max(c))).or_insert(0.) += b;
                }
            }
        }
        map.into_iter()
            .enumerate()
            .map(|(i, ((a, b), area))| Link {
                name: format!("optical exchange [{i}]"),
                from: a.clone(),
                to: b.clone(),
                law: Law::EffectiveRadiation {
                    exchange_area_m2: area,
                },
            })
            .collect()
    }

    pub(in super::super) fn bind(
        &self,
        group: &[usize],
        meshes: &[Mesh],
        dof: &[Vec<usize>],
        ports: &BTreeMap<String, usize>,
    ) -> Kernel {
        let cat = &self.data.cat;
        let faces = cat
            .skins
            .iter()
            .map(|s| {
                group.iter().position(|&i| i == s.mesh).map(|k| {
                    s.triangles(meshes)
                        .iter()
                        .map(|tri| tri.map(|v| dof[k][v]))
                        .collect::<Vec<_>>()
                })
            })
            .collect::<Vec<_>>();
        let factor = self.factor();
        let mut builder = Builder::default();
        for (s, f, node, batch, moments) in &self.data.baths {
            if Some(*batch) == self.omit {
                continue;
            }
            if let Some(tri) = &faces[s - 1] {
                let node = ports[cat.nodes[*node].as_ref().unwrap()];
                builder.bath(tri[*f], node).merge(moments, factor);
            }
        }
        for &index in &self.data.pairs {
            let block = &self.data.blocks[index];
            if self.omit == Some(block.batch) {
                continue;
            }
            let Some(src) = &faces[block.source - 1] else {
                continue;
            };
            for p in &block.samples {
                let j = p.target as usize;
                if cat.nodes[j].is_some() || p.weight == 0. {
                    continue;
                }
                let a = src[p.a as usize];
                let b = faces[j - 1].as_ref().unwrap()[p.b as usize];
                builder.pair(
                    a,
                    b,
                    Sample {
                        a: p.origin,
                        b: p.hit,
                        area: p.weight * factor,
                    },
                );
            }
        }
        builder.finish()
    }
}
