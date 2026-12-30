//! Calculate radiation through apertures and between isothermal surfaces.
//!
//! Use [`Trace`] for the heat load on one receiver. Use [`Exchange`] for
//! heat flow between all nodes. Use [`Trace::windows`] or [`Exchange::windows`]
//! to examine the sampling windows before the calculation.
mod aperture;
mod bvh;
mod exchange;
mod geometry;
mod mesh;
pub(crate) mod spatial;
mod transport;
use crate::{fraction, nonnegative, positive, Law, Link, SIGMA};
use anyhow::{ensure, Context, Result};
pub use aperture::{ApertureSampling, SamplingWindow, WindowInfo, WindowKind};
use aperture::{Guides, Positions, Targets};
pub use exchange::{Exchange, ExchangeResult, Pair};
use fastrand::Rng;
pub(crate) use geometry::Frame;
use geometry::{tangent, Primitive, Ray, V};
pub use geometry::{Geometry, Hole, Shape};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::path::Path;

/// Optional coating for the far side of a surface.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Coating {
    pub emissivity: f64,
    #[serde(default)]
    pub specular: f64,
}

/// The observed face of a receiver. The normal points toward the observed hemisphere.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Probe {
    pub node: String,
    pub temperature_k: f64,
    pub absorptance: f64,
    pub center_m: Option<[f64; 3]>,
    pub normal: Option<[f64; 3]>,
    pub x_axis: Option<[f64; 3]>,
    pub shape: Option<Shape>,
    /// Alternative to the flat shape, center and normal.
    pub geometry: Option<Geometry>,
    /// Reverse launch normals. Analytic solids point outward by default.
    #[serde(default)]
    pub reverse: bool,
    /// Specular fraction of reflected power when a ray returns to the probe.
    #[serde(default)]
    pub specular: f64,
    /// Face opposite the selected launch direction.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub back: Option<Coating>,
}

impl Probe {
    fn build(&self, base: &Path) -> Result<Primitive> {
        if let Some(shape) = &self.geometry {
            ensure!(
                self.shape.is_none()
                    && self.center_m.is_none()
                    && self.normal.is_none()
                    && self.x_axis.is_none(),
                "specify either probe.geometry or a flat probe with shape, center_m and normal"
            );
            return shape.build(base);
        }
        let frame = Frame::new(
            self.center_m.context("flat probe needs center_m")?,
            self.normal.context("flat probe needs normal")?,
            self.x_axis,
        )?;
        let shape = self.shape.clone().context("flat probe needs shape")?;
        Ok(Primitive::Plane(frame, Some(shape), vec![]))
    }
}

/// Black surroundings for rays that leave the scene.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Environment {
    pub node: String,
    pub temperature_k: f64,
}

/// An isothermal surface with a coating on each side.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub node: String,
    pub temperature_k: f64,
    pub emissivity: f64,
    /// Fraction of reflected power that obeys the mirror law. The rest is diffuse.
    #[serde(default)]
    pub specular: f64,
    /// Face opposite the outward or supplied normal. Defaults to the front finish.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub back: Option<Coating>,
    pub geometry: Geometry,
}

fn default_rays() -> usize {
    100_000
}
fn default_limit() -> usize {
    256
}
fn default_cutoff() -> f64 {
    1e-8
}
fn default_epsilon() -> f64 {
    1e-10
}

/// A radiation scene with one receiver and a set of surrounding surfaces.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Trace {
    #[serde(default = "default_rays")]
    pub rays: usize,
    #[serde(default)]
    pub seed: u64,
    #[serde(default = "default_limit")]
    pub max_bounces: usize,
    #[serde(default = "default_cutoff")]
    pub min_weight: f64,
    #[serde(default = "default_epsilon")]
    pub epsilon_m: f64,
    #[serde(default)]
    pub aperture_sampling: ApertureSampling,
    pub probe: Probe,
    pub environment: Environment,
    pub surfaces: Vec<Surface>,
}

/// Direct and reflected radiation from one source to the probe.
#[derive(Clone, Debug, Serialize)]
pub struct Contribution {
    /// Geometric first hit probability, independent of emissivity.
    pub view_factor: f64,
    pub view_factor_se: f64,
    /// Histories in which at least one ray reaches the source directly.
    pub first_hit_histories: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unseen_view_factor_upper_95: Option<f64>,
    pub direct_weight: f64,
    /// Absorbed fraction over all hits at this node.
    pub weight: f64,
    pub weight_se: f64,
    /// Histories with a positive absorbed weight at this source, including reflections.
    pub positive_histories: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unseen_weight_upper_95: Option<f64>,
    /// Per-source one-sided limit on absolute resolved net heat for an
    /// unobserved path. Truncation and geometry errors are separate.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unseen_net_upper_95_w: Option<f64>,
    pub exchange_area_m2: f64,
    pub incident_w: f64,
    /// Signed net exchange. Negative means this source receives heat from the probe.
    pub net_to_probe_w: f64,
    pub net_to_probe_se_w: f64,
}

/// Power on the receiver, uncertainty estimates and links for a thermal network.
#[derive(Clone, Debug, Serialize)]
pub struct TraceResult {
    pub rays: usize,
    pub seed: u64,
    pub sampling_windows: usize,
    /// Actual extra position samples on panels and meshes.
    pub guided_origins: u64,
    /// Actual extra directions over all bounces, excluding ordinary rays.
    pub guided_rays: u64,
    pub area_m2: f64,
    /// Physical surface intersections per history, including split paths.
    pub mean_hits: f64,
    pub direct_w: f64,
    pub reflected_w: f64,
    pub incident_w: f64,
    /// Monte Carlo standard error, excluding model and bounce-limit errors.
    pub incident_se_w: f64,
    pub net_absorbed_w: f64,
    pub net_absorbed_se_w: f64,
    /// Simultaneous one-sided limit on the absolute resolved power of
    /// sources with zero observed contributions at these temperatures.
    pub unseen_net_upper_95_w: f64,
    pub unresolved_weight: f64,
    pub unresolved_incident_bound_w: f64,
    pub unresolved_net_bound_w: f64,
    pub sources: BTreeMap<String, Contribution>,
    /// Effective radiation links from each source to the sensor, excluding
    /// self-exchange. Each pair should be included only once in a network.
    pub links: Vec<Link>,
}

#[derive(Clone, Copy)]
struct Finish {
    source: usize,
    epsilon: f64,
    specular: f64,
}
impl Finish {
    fn sides(self, back: Option<Coating>) -> Result<[Self; 2]> {
        let mut finishes = [self; 2];
        if let Some(b) = back {
            fraction("back emissivity", b.emissivity)?;
            fraction("back specular fraction", b.specular)?;
            finishes[1].epsilon = b.emissivity;
            finishes[1].specular = b.specular;
        }
        Ok(finishes)
    }
}
struct World {
    objects: Vec<(Primitive, [Finish; 2])>,
    epsilon: f64,
    guides: Guides,
    guided_legs: usize,
    index: bvh::Index,
    names: Vec<String>,
    temperatures: Vec<f64>,
}

struct Launch<'a> {
    world: &'a World,
    positions: [Positions; 2],
    index: usize,
    power: Vec<f64>,
    net_per_weight: [Vec<f64>; 2],
    probe_cdf: Vec<f64>,
    area: f64,
}

struct Sampling {
    rays: usize,
    seed: u64,
    max_bounces: usize,
    min_weight: f64,
    epsilon_m: f64,
}

// Parallel blocks have fixed seeds and are merged in index order. Welford
// moments use the total contribution per history, not individual bounces.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
struct Moments {
    mean: f64,
    m2: f64,
}
impl Moments {
    fn observe(&mut self, x: f64, n: f64) {
        let d = x - self.mean;
        self.mean += d / n;
        self.m2 += d * (x - self.mean);
    }
    fn merge(&mut self, other: Self, a: f64, b: f64) {
        let d = other.mean - self.mean;
        self.mean += d * b / (a + b);
        self.m2 += other.m2 + d * d * a * b / (a + b);
    }
    fn se(&self, n: f64) -> f64 {
        (self.m2.max(0.) / (n * (n - 1.))).sqrt()
    }
}

// Keep conditional moments just for positive observations. Zero histories
// are included analytically, also for rarely reached nodes in large scenes.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
struct Positive {
    count: usize,
    stats: Moments,
}
impl Positive {
    #[inline]
    fn add(&mut self, x: f64) {
        if x > 0. {
            self.count += 1;
            self.stats.observe(x, self.count as f64);
        }
    }
    fn merge(&mut self, other: Self) {
        if other.count > 0 {
            self.stats
                .merge(other.stats, self.count as f64, other.count as f64);
            self.count += other.count;
        }
    }
    fn mean(&self, n: f64) -> f64 {
        self.stats.mean * (self.count as f64 / n)
    }
    fn se(&self, n: f64) -> f64 {
        let m = self.count as f64;
        let m2 = self.stats.m2.max(0.) + self.stats.mean.powi(2) * (m / n) * (n - m);
        (m2 / (n * (n - 1.))).sqrt()
    }
    fn unseen_upper(&self, n: f64) -> Option<f64> {
        // For independent histories X in [0,1], E[X] <= P(X > 0).
        (self.count == 0).then(|| -libm::expm1(libm::log(0.05) / n))
    }
}

struct Tally {
    n: usize,
    hits: u64,
    guided: u64,
    origins: u64,
    remaining: f64,
    first: Vec<Positive>,
    direct: Vec<f64>,
    weights: Vec<Positive>,
    reflected: Moments,
    incident: Moments,
    net: Moments,
}
impl Tally {
    fn new(m: usize) -> Self {
        Self {
            n: 0,
            hits: 0,
            guided: 0,
            origins: 0,
            remaining: 0.,
            first: vec![Positive::default(); m],
            direct: vec![0.; m],
            weights: vec![Positive::default(); m],
            reflected: Moments::default(),
            incident: Moments::default(),
            net: Moments::default(),
        }
    }
    fn merge(&mut self, other: Self) {
        let (a, b) = (self.n as f64, other.n as f64);
        self.n += other.n;
        self.hits += other.hits;
        self.guided += other.guided;
        self.origins += other.origins;
        self.remaining += other.remaining;
        self.reflected.merge(other.reflected, a, b);
        self.incident.merge(other.incident, a, b);
        self.net.merge(other.net, a, b);
        for i in 0..self.weights.len() {
            self.first[i].merge(other.first[i]);
            self.direct[i] += other.direct[i];
            self.weights[i].merge(other.weights[i]);
        }
    }
}

// A last-bit difference in a direction can change a later intersection
// and the random draws for every remaining history in a block. Use the
// same trigonometric implementation for all source and reflection angles.
#[inline]
fn azimuth(rng: &mut Rng) -> (f64, f64) {
    libm::sincos(TAU * rng.f64())
}

fn cosine(n: V, x: V, y: V, rng: &mut Rng) -> V {
    let u = rng.f64();
    let r = u.sqrt();
    let (s, c) = azimuth(rng);
    x * (r * c) + y * (r * s) + n * (1. - u).sqrt()
}

impl Trace {
    fn world(&self, base: &Path) -> Result<World> {
        World::build(
            base,
            &self.environment,
            Some(&self.probe),
            &self.surfaces,
            &self.aperture_sampling,
            self.epsilon_m,
        )
    }

    /// Inspect static sampling windows in world coordinates without tracing rays.
    pub fn windows(&self) -> Result<Vec<WindowInfo>> {
        self.windows_in(Path::new("."))
    }

    /// Resolve relative STL paths against the supplied scene directory.
    pub fn windows_in(&self, base: &Path) -> Result<Vec<WindowInfo>> {
        let world = self.world(base)?;
        Ok(world.guides.report(&world, true))
    }

    /// Calculate the incident and net absorbed powers in W.
    pub fn run(&self) -> Result<TraceResult> {
        self.run_in(Path::new("."))
    }

    /// Calculate the receiver load with STL paths relative to `base`.
    pub fn run_in(&self, base: &Path) -> Result<TraceResult> {
        let sampler = Sampling {
            rays: self.rays,
            seed: self.seed,
            max_bounces: self.max_bounces,
            min_weight: self.min_weight,
            epsilon_m: self.epsilon_m,
        };
        sampler.validate()?;
        let world = self.world(base)?;
        let launch = world.launch(0)?;
        let sum = sampler.estimate(&launch, self.probe.reverse, 0);
        Ok(self.result(&launch, sum))
    }

    fn result(&self, w: &Launch<'_>, t: Tally) -> TraceResult {
        let n = t.n as f64;
        let p = &self.probe;
        let net_per_weight = &w.net_per_weight[usize::from(p.reverse)];
        let mut sources = BTreeMap::new();
        let mut links = Vec::new();
        let mut direct_w = 0.;
        let mut net = 0.;
        // Bonferroni over all possible nonzero temperature differences,
        // including observed ones. The unseen set is chosen after sampling.
        let potential = net_per_weight.iter().filter(|&&p| p != 0.).count().max(1);
        let upper = -libm::expm1(libm::log(0.05 / potential as f64) / n);
        let mut unseen_net_upper_95_w = 0.;
        let mut peak = 0.0_f64;
        for (i, name) in w.world.names.iter().enumerate() {
            let direct_weight = t.direct[i] / n;
            let weight = t.weights[i].mean(n);
            let area = w.area * p.absorptance * weight;
            direct_w += direct_weight * w.power[i];
            let net_to_probe_w = weight * net_per_weight[i];
            net += net_to_probe_w;
            if t.weights[i].count == 0 {
                let scale = net_per_weight[i].abs();
                unseen_net_upper_95_w += upper * scale;
                peak = peak.max(scale);
            }
            sources.insert(
                name.clone(),
                Contribution {
                    view_factor: t.first[i].mean(n),
                    view_factor_se: t.first[i].se(n),
                    first_hit_histories: t.first[i].count,
                    unseen_view_factor_upper_95: t.first[i].unseen_upper(n),
                    direct_weight,
                    weight,
                    weight_se: t.weights[i].se(n),
                    positive_histories: t.weights[i].count,
                    unseen_weight_upper_95: t.weights[i].unseen_upper(n),
                    unseen_net_upper_95_w: t.weights[i]
                        .unseen_upper(n)
                        .map(|bound| bound * net_per_weight[i].abs()),
                    exchange_area_m2: area,
                    incident_w: weight * w.power[i],
                    net_to_probe_w,
                    net_to_probe_se_w: t.weights[i].se(n) * net_per_weight[i].abs(),
                },
            );
            if name != &p.node && area > 0. {
                links.push(Link::new(
                    &format!("IR {name} to {}", p.node),
                    name,
                    &p.node,
                    Law::EffectiveRadiation {
                        exchange_area_m2: area,
                    },
                ));
            }
        }
        let unresolved_weight = t.remaining / n;
        TraceResult {
            rays: t.n,
            seed: self.seed,
            sampling_windows: w.world.guides.len(),
            guided_rays: t.guided,
            guided_origins: t.origins,
            area_m2: w.area,
            mean_hits: t.hits as f64 / n,
            direct_w,
            reflected_w: t.reflected.mean,
            incident_w: t.incident.mean,
            incident_se_w: t.incident.se(n),
            net_absorbed_w: net,
            net_absorbed_se_w: t.net.se(n),
            unseen_net_upper_95_w: unseen_net_upper_95_w.min(peak),
            unresolved_weight,
            unresolved_incident_bound_w: unresolved_weight
                * w.power.iter().copied().fold(0., f64::max),
            unresolved_net_bound_w: unresolved_weight
                * net_per_weight.iter().map(|x| x.abs()).fold(0., f64::max),
            sources,
            links,
        }
    }
}

impl World {
    // A mesh and its acceleration structure are built once and shared by
    // every launch, including both sides of a thin screen.
    fn build(
        base: &Path,
        env: &Environment,
        probe: Option<&Probe>,
        surfaces: &[Surface],
        sampling: &ApertureSampling,
        epsilon: f64,
    ) -> Result<Self> {
        positive("ray epsilon", epsilon)?;
        let mut world = Self {
            objects: Vec::with_capacity(surfaces.len() + 1),
            epsilon,
            guides: Guides::default(),
            guided_legs: sampling.max_guided_legs,
            index: bvh::Index::default(),
            names: vec![],
            temperatures: vec![],
        };
        world.register(&env.node, env.temperature_k)?;
        if let Some(p) = probe {
            ensure!(
                p.node != env.node,
                "probe and environment must have distinct names"
            );
            fraction("probe absorptance", p.absorptance)?;
            fraction("probe specular fraction", p.specular)?;
            let source = world.register(&p.node, p.temperature_k)?;
            let mut finishes = Finish {
                source,
                epsilon: p.absorptance,
                specular: p.specular,
            }
            .sides(p.back)?;
            if p.reverse {
                finishes.swap(0, 1);
            }
            world
                .objects
                .push((p.build(base).context("probe geometry")?, finishes));
        }
        for s in surfaces {
            fraction("emissivity", s.emissivity)?;
            fraction("specular fraction", s.specular)?;
            let source = world.register(&s.node, s.temperature_k)?;
            let shape = s
                .geometry
                .build(base)
                .with_context(|| format!("geometry for {}", s.node))?;
            world.objects.push((
                shape,
                Finish {
                    source,
                    epsilon: s.emissivity,
                    specular: s.specular,
                }
                .sides(s.back)?,
            ));
        }
        world.index = bvh::Index::build(&world.objects)?;
        world.guides = sampling.build(&world.objects, epsilon)?;
        Ok(world)
    }

    fn register(&mut self, name: &str, t: f64) -> Result<usize> {
        ensure!(!name.trim().is_empty(), "empty node name");
        nonnegative("surface temperature", t)?;
        ensure!(t.powi(4).is_finite(), "nonfinite blackbody power");
        if let Some(i) = self.names.iter().position(|s| s == name) {
            ensure!(
                self.temperatures[i] == t,
                "conflicting temperatures for {name}"
            );
            return Ok(i);
        }
        self.names.push(name.into());
        self.temperatures.push(t);
        Ok(self.names.len() - 1)
    }

    fn launch(&self, index: usize) -> Result<Launch<'_>> {
        let (obj, finish) = &self.objects[index];
        let (area, probe_cdf) = obj.sampling_data()?;
        // The spatial tally uses geometry and finishes only. It carries
        // no temperature guesses and needs no power arrays.
        let tp = self
            .temperatures
            .get(finish[0].source)
            .copied()
            .unwrap_or_default();
        let power: Vec<_> = self
            .temperatures
            .iter()
            .map(|t| area * SIGMA * t.powi(4))
            .collect();
        let net_per_weight: [Vec<_>; 2] = finish.map(|side| {
            self.temperatures
                .iter()
                .map(|&t| area * SIGMA * side.epsilon * (t - tp) * (t + tp) * (t * t + tp * tp))
                .collect()
        });
        ensure!(
            power
                .iter()
                .chain(net_per_weight.iter().flatten())
                .all(|q| q.is_finite()),
            "nonfinite blackbody power"
        );
        Ok(Launch {
            world: self,
            positions: [false, true]
                .map(|reverse| Positions::build(&self.guides, obj, area, reverse, self.epsilon)),
            index,
            power,
            net_per_weight,
            probe_cdf,
            area,
        })
    }
}

impl Sampling {
    fn validate(&self) -> Result<()> {
        ensure!(self.rays >= 2, "at least 2 rays required");
        ensure!(self.max_bounces > 0, "max_bounces must be positive");
        ensure!(
            (0.0..1.).contains(&self.min_weight),
            "min_weight must be in [0,1)"
        );
        Ok(())
    }

    fn estimate(&self, launch: &Launch<'_>, reverse: bool, stream: u64) -> Tally {
        // Bounded number of independent partial tallies even on a long run.
        let nblocks = self.rays.div_ceil(2048).min(512);
        let results = (0..nblocks)
            .into_par_iter()
            .map(|i| {
                let seed = self
                    .seed
                    .wrapping_add((512 * stream + i as u64).wrapping_mul(0x9e3779b97f4a7c15));
                let count = self.rays / nblocks + usize::from(i < self.rays % nblocks);
                if launch.world.names.len() < 16 {
                    self.block::<false>(launch, reverse, count, seed)
                } else {
                    self.block::<true>(launch, reverse, count, seed)
                }
            })
            .collect::<Vec<_>>();
        let mut sum = Tally::new(launch.world.names.len());
        for block in results {
            sum.merge(block);
        }
        sum
    }

    fn block<const SPARSE: bool>(
        &self,
        w: &Launch<'_>,
        reverse: bool,
        count: usize,
        seed: u64,
    ) -> Tally {
        // Choose traversal once per block and specialize the bounce loop.
        if w.world.index.enabled() {
            self.histories::<SPARSE, true>(w, reverse, count, seed)
        } else {
            self.histories::<SPARSE, false>(w, reverse, count, seed)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_history_moments_include_zeros_and_repeated_visits() {
        let trace: Trace =
            serde_json::from_str(include_str!("../../examples/aperture.json")).unwrap();
        let world = World::build(
            Path::new("."),
            &trace.environment,
            Some(&trace.probe),
            &trace.surfaces,
            &trace.aperture_sampling,
            trace.epsilon_m,
        )
        .unwrap();
        let launch = world.launch(0).unwrap();
        let sampling = Sampling {
            rays: 4096,
            seed: 147,
            max_bounces: trace.max_bounces,
            min_weight: trace.min_weight,
            epsilon_m: trace.epsilon_m,
        };
        let dense = sampling.block::<false>(&launch, false, sampling.rays, sampling.seed);
        let sparse = sampling.block::<true>(&launch, false, sampling.rays, sampling.seed);
        assert_eq!(dense.hits, sparse.hits);
        assert!(dense.hits > sampling.rays as u64 * 10);
        assert_eq!(dense.first, sparse.first);
        assert_eq!(dense.direct, sparse.direct);
        assert_eq!(dense.net.mean, sparse.net.mean);
        assert_eq!(dense.net.m2, sparse.net.m2);
        assert_eq!(dense.incident.mean, sparse.incident.mean);
        assert_eq!(dense.incident.m2, sparse.incident.m2);
        let n = sampling.rays as f64;
        for (a, b) in dense.weights.iter().zip(sparse.weights) {
            assert!((a.mean(n) - b.mean(n)).abs() < 2e-14);
            assert!((a.se(n) - b.se(n)).abs() < 1e-15);
        }
    }
}
