//! Exchange among finite two-sided opaque surfaces and a black background.
//! The two directions of a pair are independent estimates of one exchange area.
use super::{
    default_cutoff, default_epsilon, default_limit, default_rays, ApertureSampling, Environment,
    Sampling, Surface, WindowInfo, World,
};
use crate::{Law, Link};
use anyhow::{ensure, Context, Result};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::Path;

/// A scene for the radiation exchange between all pairs of isothermal nodes.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Exchange {
    /// Histories per emitting side of each input surface.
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
    pub environment: Environment,
    pub surfaces: Vec<Surface>,
}

/// Positive heat flows from `from` to `to`. Reverse estimates are absent for
/// the unbounded environment, where only the finite side can be sampled.
#[derive(Clone, Debug, Serialize)]
pub struct Pair {
    pub from: String,
    pub to: String,
    pub forward_m2: f64,
    pub forward_se_m2: f64,
    pub forward_positive_histories: usize,
    pub reverse_m2: Option<f64>,
    pub reverse_se_m2: Option<f64>,
    pub reverse_positive_histories: Option<usize>,
    pub exchange_area_m2: f64,
    pub se_m2: f64,
    pub heat_w: f64,
    /// Present only when neither direction observed a contribution.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unseen_area_upper_95_m2: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unseen_heat_upper_95_w: Option<f64>,
}

/// Signed power at each node and the radiation links for a thermal network.
#[derive(Clone, Debug, Serialize)]
pub struct ExchangeResult {
    pub histories: usize,
    pub seed: u64,
    pub sampling_windows: usize,
    pub guided_rays: u64,
    pub guided_origins: u64,
    pub mean_hits: f64,
    pub pairs: Vec<Pair>,
    pub net_absorbed_w: BTreeMap<String, f64>,
    /// Sum of the upper bounds on residual energy across all launches.
    pub unresolved_bound_w: f64,
    /// Simultaneous upper limit on total absolute resolved heat of pairs
    /// with no observations in either direction.
    pub unseen_heat_upper_95_w: f64,
    /// Exactly one signed, reusable link per nonzero exchange area.
    pub links: Vec<Link>,
}

#[derive(Default, Clone, Copy)]
struct Estimate {
    area: f64,
    se: f64,
    positive: usize,
}

impl Exchange {
    fn world(&self, base: &Path) -> Result<World> {
        World::build(
            base,
            &self.environment,
            None,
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
        Ok(world.guides.report(&world, false))
    }

    /// Calculate the exchange areas and heat flow between each pair of nodes.
    pub fn run(&self) -> Result<ExchangeResult> {
        self.run_in(Path::new("."))
    }

    /// Resolve STL paths relative to `base`. Every face participates in both
    /// emission and interception. All faces with the same node are isothermal.
    pub fn run_in(&self, base: &Path) -> Result<ExchangeResult> {
        let sampling = Sampling {
            rays: self.rays,
            seed: self.seed,
            max_bounces: self.max_bounces,
            min_weight: self.min_weight,
            epsilon_m: self.epsilon_m,
        };
        sampling.validate()?;
        ensure!(
            !self.surfaces.is_empty(),
            "at least one finite surface is required"
        );
        ensure!(
            self.surfaces
                .iter()
                .all(|s| s.node != self.environment.node),
            "environment must be a separate thermal node"
        );
        let world = self.world(base)?;
        let histories = world
            .objects
            .iter()
            .flat_map(|(_, sides)| sides.iter())
            .filter(|side| side.epsilon > 0.)
            .count()
            .checked_mul(self.rays)
            .context("history count overflow")?;
        let n = world.names.len();
        let mut estimate = vec![vec![Estimate::default(); n]; n];
        let mut scale = vec![0.0_f64; n];
        let mut unresolved_bound_w = 0.;
        let mut hits = 0.;
        let mut guided_rays = 0;
        let mut guided_origins = 0;
        for (index, (_, finishes)) in world.objects.iter().enumerate() {
            let i = finishes[0].source;
            let launch = world
                .launch(index)
                .with_context(|| format!("surface {index} ({})", world.names[i]))?;
            for (side, finish) in finishes.iter().enumerate() {
                if finish.epsilon == 0. {
                    continue;
                }
                let emitted = launch.area * finish.epsilon;
                scale[i] = scale[i].max(emitted);
                let bound = launch.net_per_weight[side]
                    .iter()
                    .map(|x| x.abs())
                    .fold(0., f64::max);
                let tally = sampling.estimate(&launch, side == 1, (2 * index + side) as u64);
                hits += tally.hits as f64;
                guided_rays += tally.guided;
                guided_origins += tally.origins;
                let samples = tally.n as f64;
                unresolved_bound_w += bound * (tally.remaining / samples);
                for (e, w) in estimate[i].iter_mut().zip(tally.weights) {
                    e.area += emitted * w.mean(samples);
                    e.se = libm::hypot(e.se, emitted * w.se(samples));
                    e.positive += w.count;
                }
            }
        }

        let mut links = Vec::new();
        let mut pairs = Vec::new();
        let mut net = vec![0.; n];
        for i in 1..n {
            for j in 0..i {
                let (a, b) = (estimate[i][j], estimate[j][i]);
                // For N histories per side and exchange area B, Var(B_i)
                // <= B * max_face(A_face * epsilon) / N. Weight using these
                // known scales, never the observed noise or number of hits.
                let (wi, wj) = if j == 0 || scale[i] + scale[j] == 0. {
                    (1., 0.)
                } else {
                    let s = scale[i] + scale[j];
                    (scale[j] / s, scale[i] / s)
                };
                let area = wi * a.area + wj * b.area;
                let se_m2 = libm::hypot(wi * a.se, wj * b.se);
                let (from, to) = (&world.names[i], &world.names[j]);
                let law = Law::EffectiveRadiation {
                    exchange_area_m2: area,
                };
                let heat_w = law.heat_flow_w(world.temperatures[i], world.temperatures[j])?;
                // Each weighted face has coefficient c <= c_max and a
                // history in [0,1]. P(all zero) <= exp(-N*B/c_max)
                // for the mean combined resolved area B.
                let unseen_area_upper_95_m2 = (a.positive == 0 && b.positive == 0).then(|| {
                    (wi * scale[i]).max(wj * scale[j]) * (-libm::log(0.05) / self.rays as f64)
                });
                let unseen_heat_upper_95_w = unseen_area_upper_95_m2
                    .map(|exchange_area_m2| {
                        Law::EffectiveRadiation { exchange_area_m2 }
                            .heat_flow_w(world.temperatures[i], world.temperatures[j])
                            .map(f64::abs)
                    })
                    .transpose()?;
                net[i] -= heat_w;
                net[j] += heat_w;
                pairs.push(Pair {
                    from: from.clone(),
                    to: to.clone(),
                    forward_m2: a.area,
                    forward_se_m2: a.se,
                    forward_positive_histories: a.positive,
                    reverse_m2: (j != 0).then_some(b.area),
                    reverse_se_m2: (j != 0).then_some(b.se),
                    reverse_positive_histories: (j != 0).then_some(b.positive),
                    exchange_area_m2: area,
                    se_m2,
                    heat_w,
                    unseen_area_upper_95_m2,
                    unseen_heat_upper_95_w,
                });
                if area > 0. {
                    links.push(Link::new(&format!("IR[{i},{j}]"), from, to, law));
                }
            }
        }
        // Simultaneous coverage by allocating 5% across *all* pairs
        // before looking at which of them were missed.
        let multiplier = libm::log(0.05 / pairs.len().max(1) as f64) / libm::log(0.05);
        let unseen_heat_upper_95_w = multiplier
            * pairs
                .iter()
                .filter_map(|p| p.unseen_heat_upper_95_w)
                .sum::<f64>();
        ensure!(
            unresolved_bound_w.is_finite()
                && unseen_heat_upper_95_w.is_finite()
                && net.iter().all(|q| q.is_finite()),
            "nonfinite exchange power"
        );
        Ok(ExchangeResult {
            histories,
            seed: self.seed,
            sampling_windows: world.guides.len(),
            guided_rays,
            guided_origins,
            mean_hits: hits / histories.max(1) as f64,
            pairs,
            net_absorbed_w: world.names.into_iter().zip(net).collect(),
            unresolved_bound_w,
            unseen_heat_upper_95_w,
            links,
        })
    }
}
