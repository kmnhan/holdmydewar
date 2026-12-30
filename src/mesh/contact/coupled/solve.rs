use super::super::{assembly, Refinement, StopReason};
use super::{
    optics::{Catalog, Data},
    planar::Plane,
    results::reason_text,
    Method, Radiation, Report, Thermal,
};
use crate::rays::spatial::{Block, Scene};
use crate::{positive, rays::spatial::Request};
use anyhow::{ensure, Context, Result};

#[derive(Default)]
pub(super) struct Cache {
    pilot: Option<(Request, Vec<Block>)>,
    primary: Option<(Request, Vec<Block>)>,
    /// A sampled design must start every case from the original request.
    pub(super) restart_each_case: bool,
}

pub(super) fn run(
    model: &Thermal,
    rad: &Radiation,
    cat: &Catalog,
    scene: &Scene,
    mut cache: Option<&mut Cache>,
) -> Result<Report> {
    let start = std::time::Instant::now();
    let transport = super::profile::Clock::default();
    let s = &rad.sampling;
    let opt = &model.options;
    ensure!(s.max_deposits > 0, "max_deposits must be positive");
    if let Some(t) = s.temperature_se_k {
        positive("temperature_se_k", t)?;
    }
    if let Some(q) = s.heat_se_w {
        positive("heat_se_w", q)?;
    }
    if let Some(t) = s.temperature_ceiling_k {
        positive("temperature_ceiling_k", t)?;
    }
    let plane = Plane::detect(rad, cat, &model.meshes)?;
    let single_plane = plane.is_some();
    if s.method != Method::Rays {
        if let Some(plane) = plane.clone() {
            let phase = transport.start();
            let mut data = plane.integrate(cat.clone(), &model.meshes)?.context(
                "max_deposits cannot hold the initial planar quadrature. Increase it or choose method rays"
            )?;
            drop(phase);
            data.timers = s.profile.then(super::Timers::default);
            let out = model.levels(Some(&mut data))?;
            let mut radiation = data.report(&out.meshes, &out.state, opt.include_fields)?;
            radiation.diagnostic = reason_text(out.reason).into();
            data.audit(&out, &mut radiation, opt, s)?;
            radiation.profile = data.timers.as_ref().map(|p| p.report(start, &transport));
            return Ok(Report {
                thermal: out.report(opt.include_fields)?,
                radiation,
            });
        }
        ensure!(
            s.method != Method::Quadrature,
            "quadrature needs one outward planar surface with a black environment \
             or parallel black screen and at most one rectangular opening"
        );
    }
    ensure!(
        s.batches >= 2 && s.batches <= 64 && s.rays >= 2 * s.batches,
        "supply 2–64 batches and at least two rays per batch"
    );
    let max = s.max_rays.unwrap_or_else(|| s.rays.saturating_mul(4));
    ensure!(
        max >= s.rays && max <= u32::MAX as usize,
        "max_rays must cover rays and fit a 32-bit count"
    );
    ensure!(
        s.min_positive_histories >= 2,
        "at least two positive histories are required"
    );
    let max_count = max / s.batches;
    let mut count = s.rays.div_ceil(s.batches).min(max_count);
    let request = |histories, batches, seed| Request {
        histories,
        batches,
        seed,
        max_bounces: s.max_bounces,
        min_weight: s.min_weight,
        max_deposits: s.max_deposits,
        compact_reflections: s.compact_reflections,
    };
    ensure!(
        s.max_bounces > 0 && (0.0..1.).contains(&s.min_weight),
        "invalid bounce limit or min_weight"
    );
    let guide = plane.filter(|p| {
        p.has_window()
            && s.aperture_sampling.automatic
            && s.aperture_sampling.max_guided_legs > 0
            && s.aperture_sampling.windows.is_empty()
    });
    let reused = std::cell::Cell::new(0);
    // Reuse immutable root points. Every thermal case receives its own
    // working copy for bisection. Keep only the pilot and latest sample.
    let mut initial_seed = s.seed;
    if let Some((req, _)) = cache
        .as_ref()
        .filter(|c| !c.restart_each_case)
        .and_then(|c| c.primary.as_ref())
    {
        count = req.histories;
        // The latest cached estimate might itself be a retry. Continue
        // from its stream so a harder case cannot repeat an earlier seed.
        initial_seed = req.seed;
    }
    let mut trace = |req: &Request| -> Result<Option<Vec<Block>>> {
        let slot = cache.as_deref_mut().map(|c| {
            if req.batches == 1 {
                &mut c.pilot
            } else {
                &mut c.primary
            }
        });
        if let Some((old, blocks)) = slot.as_deref().and_then(|v| v.as_ref()) {
            if old.histories == req.histories && old.seed == req.seed && old.batches == req.batches
            {
                reused.set(reused.get() + req.histories * req.batches * scene.launches());
                return Ok(Some(blocks.clone()));
            }
        }
        let _time = transport.start();
        let traced = match &guide {
            Some(p) => p.sample(cat, &model.meshes, scene, req)?,
            None => scene.trace(req)?,
        };
        if let (Some(slot), Some(blocks)) = (slot, &traced) {
            *slot = Some((*req, blocks.clone()));
        }
        Ok(traced)
    };
    let mut total = 0;
    let mut pilot = None;
    // Reserve a small independent pilot for choosing where to refine the
    // input surface. The thermal validation never reuses those histories.
    if opt.max_levels > 1 && opt.refinement == Refinement::Contact && opt.required_passes > 1 {
        let n = s.rays.div_ceil(8).clamp(2, 8192);
        if let Some(blocks) = trace(&request(n, 1, s.seed ^ 0x8d58ac26afe12e47))? {
            let mut data = Data::new(cat.clone(), blocks, 1, n)?;
            total = n * scene.launches();
            data.prepare();
            // A rare connection can be missing from the pilot. Only the
            // production solve is authoritative about the graph.
            if let Ok(state) = assembly::solve(model, &model.meshes, None, Some(data.view())) {
                pilot = Some(data.pilot_points(&model.meshes, &state));
            }
        }
    }
    let pilot_histories = total;
    let mut last: Option<Report> = None;
    let mut attempts = 0;
    let mut limited = count < s.rays.min(max_count * s.batches).div_ceil(s.batches);
    loop {
        attempts += 1;
        let seed =
            initial_seed.wrapping_add((attempts as u64 - 1).wrapping_mul(0xbf58476d1ce4e5b9));
        let Some(blocks) = trace(&request(count, s.batches, seed))? else {
            if let Some(mut report) = last {
                report.thermal.stop_reason = StopReason::MaxDeposits;
                report.radiation.diagnostic = reason_text(StopReason::MaxDeposits).into();
                return Ok(report);
            }
            ensure!(
                count > 2,
                "max_deposits cannot hold two primary histories per batch. Increase it for this scene"
            );
            count = (count / 2).max(2);
            limited = true;
            continue;
        };
        let n = count * s.batches;
        total += n * scene.launches();
        let mut data = Data::new(cat.clone(), blocks, s.batches, n)?;
        data.timers = s.profile.then(super::Timers::default);
        data.pilot = pilot.clone();
        data.regions(&model.meshes, s.min_positive_histories, single_plane);
        let mut out = model
            .levels(Some(&mut data))
            .with_context(|| format!("coupled solve with {n} histories per side"))?;
        let mut radiation = data.report(&out.meshes, &out.state, opt.include_fields)?;
        radiation.sampling.rays_per_side = n;
        radiation.sampling.production_seed = Some(seed);
        radiation.sampling.batches = s.batches;
        radiation.sampling.attempts = attempts;
        radiation.sampling.pilot_histories = pilot_histories;
        radiation.sampling.total_histories = total;
        radiation.sampling.reused_histories = reused.get();
        let support = data.audit(&out, &mut radiation, opt, s)?;
        let mut reason = out.reason;
        if let Some(stop) = support {
            reason = stop;
        } else if !data.validate_noise(model, &out, &mut radiation, s)? {
            reason = if radiation.sampling.validation_failure.is_some() {
                StopReason::InsufficientCoverage
            } else {
                StopReason::MaxRays
            };
        }
        radiation.profile = data.timers.as_ref().map(|p| p.report(start, &transport));
        let more = matches!(
            reason,
            StopReason::MaxRays
                | StopReason::InsufficientCoverage
                | StopReason::UnresolvedRadiation
        );
        if limited {
            reason = StopReason::MaxDeposits;
        }
        out.reason = reason;
        radiation.diagnostic = reason_text(reason).into();
        let report = Report {
            thermal: out.report(opt.include_fields)?,
            radiation,
        };
        if !more || limited || count >= max_count {
            return Ok(report);
        }
        // Restart the entire nested comparison with a new independent batch
        // set. Never compare meshes assembled from different ray estimates.
        last = Some(report);
        count = (count * 2).min(max_count);
    }
}
