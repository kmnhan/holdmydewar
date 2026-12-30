//! Measure the rate of network solutions, parameter studies and ray histories.
//! Use a release build. Set RAYON_NUM_THREADS to compare thread counts.
use anyhow::{ensure, Context, Result};
use holdmydewar::{
    query::Transient,
    rays::{Geometry, Shape, Surface, Trace},
    sweep::Sweep,
    uncertainty::{Model, Selector, Study},
    Capacity, Network, SolverOptions,
};
use rayon::prelude::*;
use std::{hint::black_box, time::Instant};

fn timing(label: &str, count: usize, mut run: impl FnMut() -> Result<f64>) -> Result<()> {
    black_box(run()?);
    let mut durations = Vec::new();
    for _ in 0..5 {
        let start = Instant::now();
        black_box(run()?);
        durations.push(start.elapsed().as_secs_f64());
    }
    durations.sort_by(f64::total_cmp);
    println!(
        "{label:31} {count:>8} {:>12.3} {:>14.0}",
        durations[2] * 1000.,
        count as f64 / durations[2]
    );
    Ok(())
}

fn main() -> Result<()> {
    println!("Worker threads = {}", rayon::current_num_threads());
    println!("Each rate uses the median time of five runs after one warm-up run.");
    println!("Each count gives the number of solutions, study cases or ray histories.");
    println!(
        "{:31} {:>8} {:>12} {:>14}",
        "Calculation", "Count", "Time (ms)", "Rate (1/s)"
    );
    let net: Network = serde_json::from_str(include_str!("cryostat.json"))?;
    let solver = net.compile()?;
    let solve = || -> Result<f64> {
        Ok(solver.solve(SolverOptions::default())?.nodes["stage"].temperature_k)
    };
    timing("Five-node network, serial", 5000, || {
        (0..5000).map(|_| solve()).sum()
    })?;
    timing("Five-node network, parallel", 5000, || {
        (0..5000).into_par_iter().map(|_| solve()).sum()
    })?;
    studies()?;
    for (name, input) in [
        ("Pinhole", include_str!("pinhole.json")),
        ("Reflective bench", include_str!("aperture.json")),
    ] {
        for guided in [false, true] {
            let mut trace: Trace = serde_json::from_str(input)?;
            if !guided {
                trace.aperture_sampling.max_guided_legs = 0;
            }
            let mode = if guided { "guided" } else { "cosine" };
            timing(&format!("{name}, {mode}"), trace.rays, || {
                Ok(trace.run()?.incident_w)
            })?;
        }
    }
    for separate in [false, true] {
        let tiles = tiled_screen(separate)?;
        let label = if separate {
            "256 tiles, 256 nodes"
        } else {
            "256 tiles, shared node"
        };
        timing(label, tiles.rays, || Ok(tiles.run()?.incident_w))?;
    }
    Ok(())
}

fn studies() -> Result<()> {
    // Use eight evenly spaced values over the range of each example axis.
    let mut sweep = Sweep {
        network: serde_json::from_str(include_str!("base_temperatures.json"))?,
        axes: serde_json::from_str(include_str!("operating_range.json"))?,
    };
    for axis in &mut sweep.axes {
        let lo = axis
            .values
            .first()
            .and_then(|v| v.as_f64())
            .context("missing lower limit")?;
        let hi = axis
            .values
            .last()
            .and_then(|v| v.as_f64())
            .context("missing upper limit")?;
        axis.values = (0..8)
            .map(|i| serde_json::Number::from_f64(lo + (hi - lo) * f64::from(i) / 7.))
            .collect::<Option<_>>()
            .context("nonfinite axis value")?;
    }
    let count = sweep.axes.iter().map(|axis| axis.values.len()).product();
    timing("Two-stage parameter sweep", count, || {
        let report = sweep.run()?;
        ensure!(report.solved == count, "incomplete parameter sweep");
        Ok(black_box(report).solved as f64)
    })?;

    // Record only the final heater temperature after 16 s.
    let mut study: Study = serde_json::from_str(include_str!("uncertainty.json"))?;
    let Model::Solve(mut network) = study.model else {
        anyhow::bail!("expected a steady heater example");
    };
    let heater = network
        .nodes
        .iter_mut()
        .find(|n| n.name == "heater")
        .context("missing heater")?;
    heater.capacity_j_per_k = Some(Capacity::Constant(1.));
    let steps = 16384;
    study.model = Model::Transient(Transient {
        network,
        dt_s: 1. / 1024.,
        steps,
        options: None,
    });
    study.samples = 32;
    study.replicates = 1;
    study.parameters[0]
        .path
        .insert(0, Selector::Key("network".into()));
    study.outputs.truncate(1);
    study.outputs[0].path.insert(0, Selector::Index(steps - 1));
    timing("Transient uncertainty", study.samples, || {
        let report = study.run()?;
        ensure!(report.failed == 0, "incomplete transient study");
        Ok(report.outputs["heater_k"].mean)
    })
}

fn tiled_screen(separate: bool) -> Result<Trace> {
    let mut scene: Trace = serde_json::from_value(serde_json::json!({
        "rays":250000, "seed":55,
        "probe":{"node":"sample","temperature_k":5,"absorptance":0.55,
            "center_m":[0,0,0],"normal":[0,0,1],"shape":{"kind":"disk","radius_m":0.01}},
        "environment":{"node":"room","temperature_k":295},"surfaces":[]
    }))?;
    let position = |i: usize| 0.025 * (i as f64 - 7.5);
    for i in 0..16 {
        for j in 0..16 {
            scene.surfaces.push(Surface {
                node: if separate {
                    format!("wall{}", 16 * i + j)
                } else {
                    "wall".into()
                },
                temperature_k: if separate { 40. + i as f64 } else { 40. },
                emissivity: 0.9,
                specular: 0.2,
                back: None,
                geometry: Geometry::Panel {
                    center_m: [position(i), position(j), 0.1],
                    normal: [0., 0., -1.],
                    x_axis: Some([1., 0., 0.]),
                    boundary: Some(Shape::Rectangle {
                        width_m: 0.025,
                        height_m: 0.025,
                    }),
                    holes: vec![],
                },
            });
        }
    }
    Ok(scene)
}
