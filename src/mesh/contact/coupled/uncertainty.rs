//! Check sampled paths independently of thermal mesh convergence.
//! All deposits from a primary history (including splits) stay together.
use super::super::{assembly, Options, Outcome, StopReason};
use super::{
    optics::{reciprocal, Catalog},
    Data, PairResult, RadiationReport, Sampling, Thermal, View,
};
use crate::{mesh::Mesh, SIGMA};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use std::collections::BTreeMap;

fn moments(it: impl Iterator<Item = f64>) -> (f64, f64, f64) {
    let (mut mean, mut m2, mut n) = (0., 0., 0.);
    for x in it {
        n += 1.;
        let d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
    }
    (n, mean, m2)
}

fn standard_error(it: impl Iterator<Item = f64>) -> f64 {
    let (n, _, m2) = moments(it);
    debug_assert!(n >= 2.);
    (m2 / (n * (n - 1.))).sqrt()
}

#[derive(Default, Clone, Copy)]
struct Jackknife {
    se: f64,
    bias: f64,
}
impl Jackknife {
    fn estimate(full: f64, replicas: impl Iterator<Item = f64>) -> Self {
        // Center first to retain small shifts on large absolute temperatures.
        // The signed leading bias is a diagnostic. Subtracting it independently
        // from each output would break the coupled thermal balance.
        let (n, mean, m2) = moments(replicas.map(|v| v - full));
        debug_assert!(n >= 2.);
        Self {
            se: (m2 * ((n - 1.) / n)).sqrt(),
            bias: mean * (n - 1.),
        }
    }

    fn worst(self) -> f64 {
        self.se.max(self.bias.abs())
    }

    fn include(&mut self, sample: Self) {
        self.se = self.se.max(sample.se);
        self.bias = self.bias.max(sample.bias.abs());
    }
}

#[derive(Default)]
pub(super) struct Support {
    count: usize,
    sum: f64,
    squares: f64,
    last: Option<(usize, u32)>,
    weight: f64,
}
impl Support {
    pub(super) fn observe(&mut self, block: usize, history: u32, x: f64) {
        if self.last != Some((block, history)) {
            self.last = Some((block, history));
            self.weight = 0.;
            self.count += 1;
        }
        self.sum += x;
        self.squares += x * (2. * self.weight + x);
        self.weight += x;
    }
    fn effective(&self) -> f64 {
        if self.squares == 0. {
            0.
        } else {
            self.sum * self.sum / self.squares
        }
    }
}

// The named surface is the resolution of a pair diagnostic. Also check
// eight fixed spatial bands per free skin for sources that were seen in
// only part of the skin. Define them on the input geometry, before any
// sample-dependent refinement changes the thermal triangles.
#[derive(Default)]
pub(super) struct Coverage {
    min: usize,
    bands: Vec<u8>,
    hits: std::collections::HashMap<(usize, usize), u8>,
    pub(super) retry: bool,
    single_plane: bool,
    sparse_w: BTreeMap<String, f64>,
}

impl Coverage {
    pub(super) fn local(&self, cat: &Catalog, meshes: &[Mesh]) -> Vec<Vec<Support>> {
        if self.min == 0 {
            return vec![];
        }
        cat.skins
            .iter()
            .enumerate()
            .map(|(k, s)| {
                let mut cells = vec![];
                if cat.nodes[k + 1].is_none() {
                    cells.resize_with(s.triangles(meshes).len(), Support::default);
                }
                cells
            })
            .collect()
    }

    // Check where the watts land. Count multiple returns of one primary
    // on the same face together, even when both endpoints are there.
    pub(super) fn assess(&mut self, cat: &Catalog, cells: Vec<Vec<Support>>, opt: &Options) {
        self.sparse_w.clear();
        self.retry = false;
        for (k, row) in cells.iter().enumerate() {
            if row.is_empty() {
                continue;
            }
            let total = row.iter().map(|s| s.sum).sum::<f64>();
            let weak = row
                .iter()
                .filter(|s| s.effective() + 1e-8 < self.min as f64)
                .map(|s| s.sum)
                .sum::<f64>();
            if weak > opt.heat_tolerance_w + opt.relative_heat_tolerance * total {
                self.retry = true;
            }
            self.sparse_w.insert(cat.names[k + 1].clone(), weak);
        }
    }

    fn missing(&self, i: usize, j: usize) -> usize {
        let seen = self.hits.get(&(i, j)).copied().unwrap_or_default();
        (self
            .bands
            .get(i.wrapping_sub(1))
            .copied()
            .unwrap_or_default()
            & !seen)
            .count_ones() as usize
    }
}

impl Data {
    pub(super) fn regions(&mut self, meshes: &[Mesh], min: usize, single_plane: bool) {
        let c = &mut self.coverage;
        c.min = min;
        c.single_plane = single_plane;
        // Either all paths see the same hemisphere, or every stratified
        // window sample explicitly includes the opening and complement.
        if single_plane && (self.cat.boundaries == 0 || self.blocks.iter().all(|b| b.stratified)) {
            return;
        }
        let mut coords = Vec::new();
        for (k, s) in self.cat.skins.iter().enumerate() {
            if self.cat.nodes[k + 1].is_some() {
                coords.push(vec![]);
                c.bands.push(0);
                continue;
            }
            let faces = s.triangles(meshes);
            let v = &meshes[s.mesh].vertices_m;
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &i in faces.iter().flatten() {
                for j in 0..3 {
                    lo[j] = lo[j].min(v[i][j]);
                    hi[j] = hi[j].max(v[i][j]);
                }
            }
            let length = |j: usize| hi[j] - lo[j];
            let axis = (0..3)
                .max_by(|&i, &j| length(i).total_cmp(&length(j)))
                .unwrap();
            let mut mask = 0;
            let local = faces
                .iter()
                .map(|tri| {
                    let x = tri.map(|p| 8. * (v[p][axis] - lo[axis]) / length(axis));
                    let a = x.into_iter().fold(f64::INFINITY, f64::min);
                    let b = x.into_iter().fold(f64::NEG_INFINITY, f64::max);
                    for band in 0..8 {
                        if a < (band + 1) as f64 && b > band as f64
                            || a == b && (a as usize).min(7) == band
                        {
                            mask |= 1 << band;
                        }
                    }
                    [x[0], x[1] - x[0], x[2] - x[0]]
                })
                .collect::<Vec<_>>();
            c.bands.push(mask);
            coords.push(local);
        }
        if c.bands.iter().all(|&bits| bits == 0) {
            return;
        }
        let mut hit = |i: usize, j: usize, face: u32, uv: [f64; 2]| {
            if let Some(row) = coords.get(i.wrapping_sub(1)) {
                if !row.is_empty() {
                    let [a, u, v] = row[face as usize];
                    let bin = ((a + u * uv[0] + v * uv[1]) as usize).min(7);
                    *c.hits.entry((i, j)).or_default() |= 1 << bin;
                }
            }
        };
        for b in &self.blocks {
            for p in &b.samples {
                if p.weight > 0. {
                    hit(b.source, p.target as usize, p.a, p.origin);
                    hit(p.target as usize, b.source, p.b, p.hit);
                }
            }
        }
    }
}

impl Data {
    pub(super) fn audit(
        &self,
        out: &Outcome,
        r: &mut RadiationReport,
        options: &Options,
        config: &Sampling,
    ) -> Result<Option<StopReason>> {
        r.check_balances(&out.state, options)?;
        let d = &mut r.sampling;
        let n = d.rays_per_side;
        d.stratified_window = n > 0 && self.blocks.iter().all(|b| b.stratified);
        let mut support = BTreeMap::<_, Support>::new();
        let mut remaining = 0.;
        let cat = &self.cat;
        let mut ranges = Vec::new();
        for i in 0..cat.names.len() {
            let range = if let Some(s) = cat.skin(i) {
                let t = &out.state.temperature[s.mesh];
                s.triangles(&out.meshes)
                    .iter()
                    .flatten()
                    .fold((f64::INFINITY, 0.0_f64), |(lo, hi), &j| {
                        (lo.min(t[j]), hi.max(t[j]))
                    })
            } else if let Some(node) = &cat.nodes[i] {
                let t = out.state.solution.nodes[node].temperature_k;
                (t, t)
            } else {
                (0., 0.)
            };
            ranges.push(range);
        }
        let observed = ranges.iter().map(|t| t.1).fold(0., f64::max);
        let max = config.temperature_ceiling_k.unwrap_or(observed);
        ensure!(
            observed <= max,
            "an optical endpoint ({observed} K) exceeds temperature_ceiling_k ({max} K)"
        );
        d.temperature_ceiling_k = max;
        d.undersampled_heat_w = self.coverage.sparse_w.clone();
        for (index, b) in self.blocks.iter().enumerate() {
            d.histories += b.histories;
            d.guided += b.guided;
            d.guided_origins += b.origins;
            d.hits += b.hits;
            d.deposits += b.samples.len();
            d.merged_returns += b.merged;
            if n > 0 {
                remaining += cat.scales[b.source] * b.remaining / n as f64;
            }
            for p in &b.samples {
                let (i, j) = (b.source, p.target as usize);
                if p.weight > 0. {
                    support
                        .entry((i.max(j), i.min(j)))
                        .or_default()
                        .observe(index, p.history, p.weight);
                }
            }
        }
        d.unresolved_bound_w = remaining * SIGMA * max.powi(4);
        let mut sparse = self.coverage.retry;
        let mut missing = false;
        let mut scale = 0.0_f64;
        // Use a union bound across the predeclared surface/terminal pairs,
        // including those with no samples. There is no dense face matrix.
        let count = cat.names.len() as f64;
        let regions = self
            .coverage
            .bands
            .iter()
            .map(|b| b.count_ones() as f64)
            .sum::<f64>();
        let log = (20. * (count * (count + 1.) * 0.5 + count * regions)).ln();
        for i in 1..cat.names.len() {
            let ca = cat.scales[i];
            if ca == 0. {
                continue;
            }
            for j in 0..cat.names.len() {
                let cb = cat.scales[j];
                if (cb != 0. && j > i) || (j == 0 && cat.nodes[0].is_none()) {
                    continue;
                }
                if cat.nodes[i].is_some() && cat.nodes[i] == cat.nodes[j] {
                    continue;
                }
                // A zero-emissivity finite body is a reflector, not an
                // absorbing reservoir. Mesh source IDs precede reservoirs.
                if j > 0
                    && cb == 0.
                    && !(cat.skins.len() + 1..=cat.skins.len() + cat.boundaries).contains(&j)
                {
                    continue;
                }
                // A single outward plane facing a black mask cannot
                // exchange with itself. The two boundary fractions in
                // every stratified history are both strictly positive.
                if self.coverage.single_plane && i == j {
                    continue;
                }
                let key = (i.max(j), i.min(j));
                let p = support.get(&key);
                if n == 0 && p.is_none() {
                    continue;
                }
                let direct = self.area.get(&(i, j));
                let reverse = (i != j && cb > 0.)
                    .then(|| self.area.get(&(j, i)))
                    .flatten();
                let sum = |v: Option<&Vec<f64>>| v.map_or(0., |v| v.iter().sum::<f64>());
                let a = sum(direct);
                let b = sum(reverse);
                let upper = SIGMA
                    * (ranges[i].1.powi(4) - ranges[j].0.powi(4))
                        .abs()
                        .max((ranges[j].1.powi(4) - ranges[i].0.powi(4)).abs());
                let w = reciprocal(ca, cb);
                // A specified ceiling gives a pre-solve power envelope. With no
                // ceiling, the bounds are conditional on the observed temperatures.
                let bound = config
                    .temperature_ceiling_k
                    .map_or(upper, |t| SIGMA * t.powi(4));
                let limit = bound * w * ca * log / n.max(1) as f64;
                let unseen = (n > 0 && p.is_none()).then_some(limit);
                let missed = if p.is_none() {
                    0
                } else {
                    self.coverage.missing(i, j)
                        + if i != j {
                            self.coverage.missing(j, i)
                        } else {
                            0
                        }
                };
                let regional = missed as f64 * limit;
                d.unseen_region_upper_95_w += regional;
                let directional_se = |v: Option<&Vec<f64>>, factor: f64| {
                    (n > 0).then(|| {
                        standard_error(
                            (0..self.batches)
                                .map(|k| self.batches as f64 * v.map_or(0., |v| v[k]) / factor),
                        )
                    })
                };
                let se = (n > 0).then(|| {
                    standard_error((0..self.batches).map(|k| {
                        self.batches as f64
                            * (direct.map_or(0., |v| v[k]) + reverse.map_or(0., |v| v[k]))
                    }))
                });
                let sampled = p.filter(|_| n > 0);
                let effective = sampled.map_or(0., Support::effective);
                if let Some(u) = unseen {
                    d.unseen_upper_95_w += u;
                }
                // A large exchange elsewhere cannot set the tolerance
                // for a missing, thermally sensitive low-power path.
                let pair_scale = upper * (a + b);
                let pair_limit =
                    options.heat_tolerance_w + options.relative_heat_tolerance * pair_scale;
                missing |= unseen.unwrap_or(0.) + regional > pair_limit;
                scale = scale.max(pair_scale);
                let meaningful = upper * (a + b) > options.heat_tolerance_w;
                if n > 0
                    && p.is_some()
                    && effective + 1e-8 < config.min_positive_histories as f64
                    && meaningful
                {
                    sparse = true;
                }
                r.pairs.push(PairResult {
                    from: cat.names[i].clone(),
                    to: cat.names[j].clone(),
                    forward_m2: a / w,
                    reverse_m2: (cb > 0. && i != j).then(|| b / reciprocal(cb, ca)),
                    forward_se_m2: directional_se(direct, w),
                    reverse_se_m2: if cb > 0. && i != j {
                        directional_se(reverse, reciprocal(cb, ca))
                    } else {
                        None
                    },
                    unseen_regions: missed,
                    unseen_region_upper_95_w: regional,
                    exchange_m2: a + b,
                    positive_histories: sampled.map_or(0, |x| x.count),
                    effective_histories: effective,
                    exchange_se_m2: se,
                    unseen_upper_95_w: unseen,
                });
            }
        }
        let tolerance = options.heat_tolerance_w + options.relative_heat_tolerance * scale;
        Ok(if d.unresolved_bound_w > tolerance {
            Some(StopReason::Truncation)
        } else if missing || d.unseen_upper_95_w + d.unseen_region_upper_95_w > tolerance {
            Some(StopReason::UnresolvedRadiation)
        } else if sparse {
            Some(StopReason::InsufficientCoverage)
        } else {
            None
        })
    }

    /// Delete a whole independent batch, re-normalize all weights and solve
    /// the same final mesh again. Thermal response and ray weights can be
    /// strongly correlated, so propagate uncertainty through the full solve.
    pub(super) fn validate_noise(
        &self,
        model: &Thermal,
        out: &Outcome,
        rad: &mut RadiationReport,
        sampling: &Sampling,
    ) -> Result<bool> {
        let _time = self.timers.as_ref().map(|p| p.validation.start());
        let opt = &model.options;
        let d = &mut rad.sampling;
        let t_limit = sampling
            .temperature_se_k
            .unwrap_or(opt.temperature_tolerance_k * 0.5);
        let mut max_k = Jackknife::default();
        let mut max_w = Jackknife::default();
        let mut surface_watts = Vec::with_capacity(self.batches);
        let cells = out.meshes.iter().map(|m| m.tetrahedra.len()).sum::<usize>();
        let chunk = (180000 / cells.max(1))
            .clamp(1, rayon::current_num_threads())
            .min((2_000_000 / d.deposits.max(1)).max(1));
        let mut replicas = Vec::with_capacity(self.batches);
        for start in (0..self.batches).step_by(chunk) {
            let stop = self.batches.min(start + chunk);
            let partial = (start..stop)
                .into_par_iter()
                .map(|batch| {
                    let view = View {
                        data: self,
                        omit: Some(batch),
                    };
                    let state =
                        assembly::solve(model, &out.meshes, Some(&out.state), Some(view))
                            .with_context(|| format!("validation without batch {}", batch + 1))?;
                    let powers = view.surface_watts(&out.meshes, &state);
                    Ok((state, powers))
                })
                .collect::<Result<Vec<_>>>();
            let partial = match partial {
                Ok(items) => items,
                Err(e) => {
                    d.validation_failure = Some(format!("{e:#}"));
                    return Ok(false);
                }
            };
            for (state, powers) in partial {
                replicas.push(state);
                surface_watts.push(powers);
            }
        }
        d.validation_solves = replicas.len();
        let mut worst_ratio = 0.;
        let mut heat = |name: String, q: Jackknife, scale: f64| {
            let tol = sampling.heat_se_w.unwrap_or(
                0.5 * (opt.heat_tolerance_w + opt.relative_heat_tolerance * scale.abs()),
            );
            if q.worst() / tol > worst_ratio {
                worst_ratio = q.worst() / tol;
                d.limiting_heat = Some(name);
            }
            max_w.include(q);
        };
        for (name, node) in &out.state.solution.nodes {
            let t = Jackknife::estimate(
                node.temperature_k,
                replicas
                    .iter()
                    .map(|x| x.solution.nodes[name].temperature_k),
            );
            let q = Jackknife::estimate(
                node.load_w,
                replicas.iter().map(|x| x.solution.nodes[name].load_w),
            );
            d.node_temperature_se_k.insert(name.clone(), t.se);
            d.node_temperature_bias_k.insert(name.clone(), t.bias);
            d.node_load_se_w.insert(name.clone(), q.se);
            d.node_load_bias_w.insert(name.clone(), q.bias);
            if t.worst() > max_k.worst() {
                d.limiting_temperature = Some(name.clone());
            }
            max_k.include(t);
            heat(format!("load {name}"), q, node.load_w);
            let removed = Jackknife::estimate(
                node.removed_w,
                replicas.iter().map(|x| x.solution.nodes[name].removed_w),
            );
            d.node_removed_se_w.insert(name.clone(), removed.se);
            d.node_removed_bias_w.insert(name.clone(), removed.bias);
            heat(format!("removed {name}"), removed, node.removed_w);
        }
        for i in 1..=self.cat.skins.len() {
            let name = &self.cat.names[i];
            let s = &rad.surfaces[name];
            let q = Jackknife::estimate(s.net_w, surface_watts.iter().map(|x| x[i]));
            d.surface_heat_se_w.insert(name.clone(), q.se);
            d.surface_heat_bias_w.insert(name.clone(), q.bias);
            // A surface exchanging heat in both directions may have
            // a nearly zero total. Use the absolute heat as its scale.
            heat(format!("surface {name}"), q, s.heating_w + s.cooling_w);
        }
        for (name, c) in &out.state.contacts {
            let q = Jackknife::estimate(c.heat_w, replicas.iter().map(|x| x.contacts[name].heat_w));
            d.contact_heat_se_w.insert(name.clone(), q.se);
            d.contact_heat_bias_w.insert(name.clone(), q.bias);
            heat(format!("contact {name}"), q, c.heat_w);
        }
        for (m, mesh) in out.meshes.iter().enumerate() {
            let Mesh {
                name, vertices_m, ..
            } = mesh;
            let mut field = Vec::new();
            let mut bias = Vec::new();
            for j in 0..vertices_m.len() {
                let t = Jackknife::estimate(
                    out.state.temperature[m][j],
                    replicas.iter().map(|x| x.temperature[m][j]),
                );
                if t.worst() > max_k.worst() {
                    d.limiting_temperature = Some(format!("{name}[{j}]"));
                }
                max_k.include(t);
                if opt.include_fields {
                    field.push(t.se);
                    bias.push(t.bias);
                }
            }
            if opt.include_fields {
                d.field_se_k.insert(name.clone(), field);
                d.field_bias_k.insert(name.clone(), bias);
            }
        }
        ensure!(
            max_k.worst().is_finite() && max_w.worst().is_finite(),
            "invalid uncertainty"
        );
        d.max_temperature_se_k = Some(max_k.se);
        d.max_heat_se_w = Some(max_w.se);
        d.max_temperature_bias_k = Some(max_k.bias);
        d.max_heat_bias_w = Some(max_w.bias);
        Ok(max_k.worst() <= t_limit && worst_ratio <= 1.)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jackknife_recovers_linear_se_and_quadratic_bias() {
        // Three independent batches with means 1, 3 and 5. The variance
        // of their mean is 4/3. Its square has this same plug-in bias.
        let loo = [4., 3., 2.];
        let linear = Jackknife::estimate(3., loo.into_iter());
        assert_eq!(linear.bias, 0.);
        assert!((linear.se - standard_error([1., 3., 5.].into_iter())).abs() < 1e-14);
        let quadratic = Jackknife::estimate(9., loo.into_iter().map(|x| x * x));
        assert!((quadratic.bias - 4. / 3.).abs() < 1e-14);
        let dominant = Jackknife::estimate(1., [0., 0., 0.].into_iter());
        assert_eq!(dominant.se, 0.);
        assert_eq!(dominant.bias, -2.);
        assert_eq!(dominant.worst(), 2.);
    }
}
