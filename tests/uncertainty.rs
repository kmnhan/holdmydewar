//! Verify the distribution of T = T_bath + Q/G before using more complex models.
use holdmydewar::uncertainty::{Report, Study};
use serde_json::{json, Value};

fn heater() -> Value {
    serde_json::from_str(include_str!("../examples/uncertainty.json")).unwrap()
}

fn run(v: Value) -> Report {
    serde_json::from_value::<Study>(v).unwrap().run().unwrap()
}

#[test]
fn selected_transient_steps_match_the_discrete_heat_balance() {
    use holdmydewar::uncertainty::Outcome;
    // At dt = 0.25 s, C = 2 J/K and G = 0.25 W/K the fraction of
    // power stored after step n is (C / (C + G dt))^n.
    let study = json!({
        "model":{"transient":{"network":{
            "nodes":[{"name":"bath","fixed_k":4.},
                     {"name":"body","initial_k":4.,"capacity_j_per_k":2.,"power_w":0.2}],
            "links":[{"name":"bar","from":"body","to":"bath",
                      "law":{"kind":"conductance","w_per_k":0.25}}]},
            "dt_s":0.25,"steps":64}},
        "parameters":[{"name":"power","path":["network","nodes","body","power_w"],
            "distribution":{"kind":"uniform","min":0.1,"max":0.3}}],
        "outputs":[
            {"name":"last","path":[63,"nodes","body","temperature_k"]},
            {"name":"first","path":[0,"nodes","body","stored_w"]},
            {"name":"flow","path":[15,"links","bar","heat_w"]},
            {"name":"time","path":[15,"time_s"]}
        ],
        "samples":32,"include_samples":true
    });
    let report = run(study);
    assert_eq!((report.solved, report.failed), (32, 0));
    for row in report.cases.unwrap() {
        let Outcome::Solved { outputs } = row.outcome else {
            panic!("expected a solution")
        };
        let p = row.inputs["power"];
        let r: f64 = 2. / (2. + 0.25 * 0.25);
        close(outputs["last"], 4. + 4. * p * (1. - r.powi(64)), 1e-13);
        close(outputs["first"], p * r, 1e-14);
        close(outputs["flow"], p * (1. - r.powi(16)), 1e-14);
        assert_eq!(outputs["time"], 4.);
    }
}

#[test]
fn a_transient_must_finish_even_when_only_the_first_step_is_requested() {
    use holdmydewar::uncertainty::Outcome;
    let mut study = json!({
        "model":{"transient":{"network":{"nodes":[{"name":"body","initial_k":4.,
            "capacity_j_per_k":[[3.,1.],[5.,1.]],"power_w":0.2}]},"dt_s":1.,"steps":4}},
        "parameters":[{"name":"power","path":["network","nodes","body","power_w"],
            "distribution":{"kind":"discrete","values":[0.2,0.75]}}],
        "outputs":[{"name":"temperature","path":[0,"nodes","body","temperature_k"]}],
        "samples":16
    });
    let report = run(study.clone());
    assert_eq!((report.solved, report.failed), (8, 8));
    assert!(
        matches!(&report.failures[0].outcome, Outcome::Failed { error } if error.contains("step 2"))
    );

    study["parameters"][0] = json!({"name":"duration","path":["steps"],
        "distribution":{"kind":"discrete","values":[2,4]}});
    study["outputs"][0]["path"][0] = json!(3);
    let report = run(study);
    assert_eq!((report.solved, report.failed), (8, 8));
    assert!(
        matches!(&report.failures[0].outcome, Outcome::Failed { error } if error.contains("time step outside history"))
    );
}

fn close(value: f64, expected: f64, tolerance: f64) {
    assert!(
        (value - expected).abs() <= tolerance,
        "{value:.14e} != {expected:.14e} within {tolerance:.3e}"
    );
}

#[test]
fn uniform_heater_has_known_moments_percentiles_and_limit_probability() {
    let r = run(heater());
    assert_eq!((r.solved, r.failed), (8192, 0));
    let t = &r.outputs["heater_k"];
    // T is uniform over [5, 7] K. Each of the eight replicates has 1024 strata.
    close(t.mean, 6., 1e-4);
    close(t.std_dev.unwrap(), 1. / 3.0_f64.sqrt(), 1e-4);
    for (q, expected) in t.quantiles.iter().zip([5.1, 6., 6.9]) {
        close(q.value, expected, 0.002);
    }
    assert_eq!(t.quantiles.len(), 3);
    assert_eq!(t.limits.as_ref().unwrap().within, 6144);
    assert_eq!(r.joint_limits.unwrap().fraction_within, Some(0.75));
    close(t.correlations["power_w"].pearson.unwrap(), 1., 1e-12);
    close(t.correlations["power_w"].spearman.unwrap(), 1., 1e-12);
    assert!(t.mean_se.unwrap() < 0.0001);
    assert!(r.cases.is_none());
    close(r.outputs["bath_w"].mean, 0.2, 1e-5);
    close(t.max.value, 4. + t.max.inputs["power_w"] / 0.1, 2e-13);
}

#[test]
fn uncertain_contact_has_a_reciprocal_temperature_rise() {
    let mut s = heater();
    s["model"]["solve"]["links"][0]["law"] =
        json!({"kind":"contact","area_m2":0.001,"h_w_m2k":100.});
    s["parameters"] = json!([{
        "name":"h","path":["links","mount","law","h_w_m2k"],
        "distribution":{"kind":"log_uniform","min":50.,"max":200.}
    }]);
    s["include_samples"] = json!(true);
    s["replicates"] = json!(1);
    let r = run(s);
    let t = &r.outputs["heater_k"];
    // The temperature rise 200/h is log-uniform from 1 K to 4 K.
    let mu = 3. / 4_f64.ln();
    let variance = 15. / (2. * 4_f64.ln()) - mu * mu;
    close(t.mean, 4. + mu, 1e-5);
    close(t.std_dev.unwrap(), variance.sqrt(), 1e-4);
    close(t.quantiles[1].value, 6., 0.0004);
    close(t.correlations["h"].spearman.unwrap(), -1., 1e-12);
    close(
        t.limits.as_ref().unwrap().fraction_within.unwrap(),
        2.5_f64.ln() / 4_f64.ln(),
        1. / 8192.,
    );
    assert!(t.mean_se.is_none());
    let rows = serde_json::to_value(r.cases.unwrap()).unwrap();
    for (i, row) in rows.as_array().unwrap().iter().enumerate() {
        assert_eq!(row["index"], i);
        let h = row["inputs"]["h"].as_f64().unwrap();
        close(
            row["outputs"]["heater_k"].as_f64().unwrap(),
            4. + 200. / h,
            3e-12,
        );
        close(row["outputs"]["bath_w"].as_f64().unwrap(), 0.2, 1e-13);
    }
}

#[test]
fn two_independent_inputs_give_triangular_temperature_and_joint_limits() {
    let mut s = heater();
    s["parameters"].as_array_mut().unwrap().push(json!({
        "name":"bath_k","path":["nodes",0,"fixed_k"],
        "distribution":{"kind":"uniform","min":3.,"max":5.}
    }));
    s["outputs"][0]["upper"] = json!(6.);
    s["outputs"][1]["lower"] = json!(0.2);
    s["samples"] = json!(32768);
    let r = run(s);
    let t = &r.outputs["heater_k"];
    close(t.mean, 6., 1e-5);
    close(t.std_dev.unwrap(), (2_f64 / 3.).sqrt(), 0.008);
    for key in ["power_w", "bath_k"] {
        close(
            t.correlations[key].pearson.unwrap(),
            1. / 2_f64.sqrt(),
            0.01,
        );
    }
    // T <= 6 K and Q >= 0.2 W select a right triangle of area 1/8 of the square.
    close(
        t.limits.as_ref().unwrap().fraction_within.unwrap(),
        0.5,
        0.006,
    );
    close(
        r.joint_limits.unwrap().fraction_within.unwrap(),
        0.125,
        0.005,
    );
}

#[test]
fn common_calibration_factor_scales_two_conduction_paths_once() {
    let mut s = heater();
    let n = &mut s["model"]["solve"];
    n["links"].as_array_mut().unwrap().push(json!({
        "name":"strap","from":"heater","to":"bath","law":{"kind":"conductance","w_per_k":0.3}
    }));
    s["parameters"][0] = json!({
        "name":"factor", "mode":"scale", "path":["links","mount","law","w_per_k"],
        "also":[["links",1,"law","w_per_k"]],
        "distribution":{"kind":"discrete","values":[0.5,1.0,2.0],"weights":[1,2,1]}
    });
    s["outputs"][0]["upper"] = json!(4.5);
    s["samples"] = json!(32);
    let r = run(s);
    let t = &r.outputs["heater_k"];
    close(t.mean, 4. + (1. + 2. * 0.5 + 0.25) / 4., 1e-12);
    assert_eq!(t.limits.as_ref().unwrap().within, 24);
    close(t.correlations["factor"].spearman.unwrap(), -1., 1e-12);
}

#[test]
fn incomplete_solutions_have_visible_diagnostics_and_probability_bounds() {
    let mut s = heater();
    s["parameters"][0] = json!({
        "name":"G","path":["links",0,"law","w_per_k"],
        "distribution":{"kind":"discrete","values":[-1.,0.05,0.1,0.2]}
    });
    s["samples"] = json!(64);
    s["include_samples"] = json!(true);
    let r = run(s.clone());
    assert_eq!((r.solved, r.failed), (48, 16));
    assert_eq!(r.failures.len(), 8);
    let mut compact = s.clone();
    compact["samples"] = json!(8192);
    compact["include_samples"] = json!(false);
    let summary = run(compact.clone());
    assert_eq!((summary.solved, summary.failed), (6144, 2048));
    compact["include_samples"] = json!(true);
    let mut complete = run(compact);
    complete.cases = None;
    assert_eq!(
        serde_json::to_vec(&summary).unwrap(),
        serde_json::to_vec(&complete).unwrap()
    );
    let t = &r.outputs["heater_k"];
    close(t.mean, (8. + 6. + 5.) / 3., 1e-13);
    assert!(t.mean_se.is_none());
    let limits = t.limits.as_ref().unwrap();
    assert_eq!(limits.within, 32);
    assert_eq!(limits.fraction_within, Some(2. / 3.));
    assert_eq!(limits.fraction_range, [0.5, 0.75]);
    assert_eq!(limits.fraction_se, None);
    let cases = r.cases.unwrap();
    let mut failed = Vec::new();
    for (index, case) in cases.iter().enumerate() {
        assert_eq!(case.index, index);
        let g = case.inputs["G"];
        match &case.outcome {
            holdmydewar::uncertainty::Outcome::Solved { outputs } => {
                close(outputs["heater_k"], 4. + 0.2 / g, 1e-12);
            }
            holdmydewar::uncertainty::Outcome::Failed { error } => {
                assert_eq!(g, -1.);
                assert!(error.contains("conductance"));
                failed.push(index);
            }
        }
    }
    assert_eq!(
        &failed[..8],
        &r.failures.iter().map(|c| c.index).collect::<Vec<_>>()
    );
    s["parameters"][0]["distribution"]["values"] = json!([-1.]);
    let r = run(s.clone());
    assert_eq!((r.solved, r.failed), (0, 64));
    assert!(r.outputs.is_empty());
    assert_eq!(r.joint_limits.as_ref().unwrap().fraction_within, None);
    assert_eq!(r.joint_limits.unwrap().fraction_range, [0., 1.]);

    // A nominal failure does not count against an independent sample.
    s["model"]["solve"]["links"][0]["law"]["w_per_k"] = json!(-1.);
    s["parameters"][0]["distribution"]["values"] = json!([0.1]);
    let r = run(s);
    assert_eq!((r.solved, r.failed), (64, 0));
    assert!(matches!(
        r.nominal,
        holdmydewar::uncertainty::Outcome::Failed { .. }
    ));
    let t = &r.outputs["heater_k"];
    assert_eq!(t.std_dev, Some(0.));
    assert_eq!(t.correlations["G"].pearson, None);
    assert_eq!(t.correlations["G"].spearman, None);
}

#[test]
fn malformed_studies_are_rejected_before_sampling() {
    fn rejects(s: Value) {
        if let Ok(study) = serde_json::from_value::<Study>(s.clone()) {
            assert!(study.run().is_err(), "accepted {s}");
        }
    }
    for (key, bad) in [
        ("samples", json!(0)),
        ("samples", json!(usize::MAX)),
        ("samples", json!(1.2)),
        ("replicates", json!(3)),
        ("replicates", json!(0)),
        ("parameters", json!([])),
        ("outputs", json!([])),
        ("method", json!("random")),
        ("quantiles", json!([1.01])),
        ("unknown", json!(1)),
    ] {
        let mut s = heater();
        s[key] = bad;
        rejects(s);
    }
    let mut s = heater();
    s["outputs"][0]["lower"] = json!(6.6);
    rejects(s);
    let mut s = heater();
    s["outputs"][1]["name"] = json!("heater_k");
    rejects(s);
    let mut s = heater();
    s["parameters"][0]["also"] = json!([["nodes", 1, "power_w"]]);
    rejects(s);
    let mut s = heater();
    s["parameters"][0]["path"] = json!(["nodes", 0, "name"]);
    rejects(s);
    let mut s = heater();
    s["outputs"][1]["path"] = json!(["nodes", "ghost", "temperature_k"]);
    rejects(s);
    for bad in [
        json!({"kind":"uniform","min":1,"max":1}),
        json!({"kind":"uniform","min":0,"max":1,"misprint":4}),
        json!({"kind":"log_uniform","min":0,"max":1}),
        json!({"kind":"triangular","min":1,"max":2,"mode":3}),
        json!({"kind":"normal","mean":1,"std_dev":-1}),
        json!({"kind":"lognormal","median":0,"log_std_dev":1}),
        json!({"kind":"discrete","values":[]}),
        json!({"kind":"discrete","values":[1],"weights":[1,2]}),
        json!({"kind":"discrete","values":[1,2],"weights":[0,0]}),
        json!({"kind":"discrete","values":[1,2],"weights":[1,-1]}),
    ] {
        let mut s = heater();
        s["parameters"][0]["distribution"] = bad;
        rejects(s);
    }
}

#[test]
fn same_seed_gives_identical_strata_and_reports_on_one_and_four_workers() {
    let mut s = heater();
    s["samples"] = json!(512);
    s["include_samples"] = json!(true);
    let run_on = |n, s: &Value| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| run(s.clone()))
    };
    for method in ["latin_hypercube", "monte_carlo"] {
        s["method"] = json!(method);
        let r = run_on(1, &s);
        let bytes = serde_json::to_vec(&r).unwrap();
        assert_eq!(bytes, serde_json::to_vec(&run_on(4, &s)).unwrap());
        let mut different = s.clone();
        different["seed"] = json!(43);
        assert_ne!(bytes, serde_json::to_vec(&run_on(1, &different)).unwrap());
        let cases = r.cases.unwrap();
        let xs = |c: &holdmydewar::uncertainty::Case| (c.inputs["power_w"] - 0.1) / 0.2;
        if method == "latin_hypercube" {
            let (blocks, remainder) = cases.as_chunks::<64>();
            assert_eq!(blocks.len(), 8);
            assert!(remainder.is_empty());
            for block in blocks {
                let mut bins: Vec<_> = block.iter().map(|c| (xs(c) * 64.) as usize).collect();
                bins.sort_unstable();
                assert!(bins.into_iter().eq(0..64));
            }
        } else {
            assert!(cases.iter().map(xs).any(|u| u < 0.01));
            assert!(cases.iter().map(xs).any(|u| u > 0.99));
            let t = &r.outputs["heater_k"];
            close(
                t.mean_se.unwrap(),
                t.std_dev.unwrap() / 512_f64.sqrt(),
                1e-15,
            );
        }
    }
}

#[test]
fn reuse_matches_fresh_solves_for_changes_in_domain_validity_and_connectivity() {
    use holdmydewar::uncertainty::Outcome;
    let mut s = heater();
    s["model"]["solve"]["links"][0]["law"] = json!({
        "kind":"power_contact","g_ref_w_per_k":0.1,
        "temperature":{"min_k":1.,"max_k":10.,"t_ref_k":4.,"exponent":0.}
    });
    s["parameters"] = json!([
        {"name":"ceiling","path":["links","mount","law","temperature","max_k"],
         "distribution":{"kind":"discrete","values":[5.,8.,10.,15.]}},
        {"name":"heat","path":["nodes",1,"power_w"],"mode":"offset",
         "distribution":{"kind":"uniform","min":-0.02,"max":0.02}}
    ]);
    s["samples"] = json!(256);
    s["include_samples"] = json!(true);
    let r = run(s.clone());
    assert_eq!(r.failed, 64);
    for row in r.cases.unwrap() {
        let mut input = s["model"]["solve"].clone();
        input["links"][0]["law"]["temperature"]["max_k"] = row.inputs["ceiling"].into();
        input["nodes"][1]["power_w"] = (0.2 + row.inputs["heat"]).into();
        let solution = serde_json::from_value::<holdmydewar::Network>(input)
            .unwrap()
            .solve();
        match (row.outcome, solution) {
            (Outcome::Solved { outputs }, Ok(fresh)) => {
                assert_eq!(outputs["heater_k"], fresh.nodes["heater"].temperature_k);
                assert_eq!(outputs["bath_w"], fresh.nodes["bath"].removed_w);
            }
            (Outcome::Failed { error }, Err(e)) => assert_eq!(error, format!("{e:#}")),
            _ => panic!("sample outcome differs from a fresh solution"),
        }
    }
    let mut s = heater();
    s["parameters"][0] = json!({"name":"conductance","path":["links",0,"law","w_per_k"],
        "distribution":{"kind":"discrete","values":[0,0.1]}});
    s["samples"] = json!(64);
    let r = run(s);
    assert_eq!((r.failed, r.solved), (32, 32));
    assert!(
        matches!(&r.failures[0].outcome, Outcome::Failed{error} if error.contains("no thermal path"))
    );
}

#[test]
fn discrete_integer_fields_and_implicit_defaults_are_sampled_in_their_native_type() {
    let mut s = heater();
    s["model"]["solve"]["nodes"][1]
        .as_object_mut()
        .unwrap()
        .remove("power_w");
    let r = run(s.clone());
    close(r.outputs["heater_k"].mean, 6., 1e-4);
    s["model"]["solve"]["nodes"][1] = json!({"name":"heater","fixed_k":40.});
    s["model"]["solve"]["links"][0]["law"] = json!({
        "kind":"mli","area_m2":0.001,"layers":1,"alpha_w_m2_k2":0.12,"beta_w_m2_k4":1e-9
    });
    s["parameters"][0] = json!({"name":"layers","path":["links",0,"law","layers"],
        "distribution":{"kind":"discrete","values":[0,1,2,3]}});
    s["samples"] = json!(32);
    let r = run(s.clone());
    assert_eq!(r.failed, 0);
    let bare =
        0.001 * (0.06 * (40_f64.powi(2) - 4_f64.powi(2)) + 1e-9 * (40_f64.powi(4) - 4_f64.powi(4)));
    close(
        r.outputs["bath_w"].mean,
        bare * (1. + 0.5 + 1. / 3. + 0.25) / 4.,
        1e-15,
    );
    assert!(r.outputs["heater_k"].correlations["layers"]
        .spearman
        .is_none());
    s["parameters"][0]["distribution"] = json!({"kind":"uniform","min":0,"max":2});
    assert!(serde_json::from_value::<Study>(s).unwrap().run().is_err());
}

#[test]
fn a_single_success_reports_no_standard_deviation_or_correlation() {
    let mut s = heater();
    s["samples"] = json!(1);
    s["replicates"] = json!(1);
    let r = run(s);
    let t = &r.outputs["heater_k"];
    assert_eq!(t.std_dev, None);
    assert_eq!(t.mean_se, None);
    assert_eq!(t.correlations["power_w"].pearson, None);
    assert_eq!(t.correlations["power_w"].spearman, None);
    for q in &t.quantiles {
        assert_eq!(q.value, t.mean);
    }
}

#[test]
fn correlated_heat_and_bath_have_known_temperature_variance() {
    let mut s = heater();
    s["samples"] = json!(32768);
    s["parameters"] = json!([
        {"name":"Q","path":["nodes","heater","power_w"],
            "distribution":{"kind":"normal","mean":0.2,"std_dev":0.02}},
        {"name":"T","path":["nodes","bath","fixed_k"],
            "distribution":{"kind":"normal","mean":4.,"std_dev":0.2}}
    ]);
    for (rho, method) in [(-0.5, "latin_hypercube"), (0.75, "monte_carlo")] {
        s["method"] = json!(method);
        s["gaussian_copula"] = json!({"parameters":["T","Q"], "correlation":[[1,rho],[rho,1]]});
        let r = run(s.clone());
        assert_eq!(r.failed, 0);
        let out = &r.outputs["heater_k"];
        // Both contributions have a standard deviation of 0.2 K.
        close(out.mean, 6., 0.006);
        close(out.std_dev.unwrap(), (0.08_f64 * (1. + rho)).sqrt(), 0.005);
        close(
            out.correlations["Q"].pearson.unwrap(),
            ((1. + rho) / 2.).sqrt(),
            0.01,
        );
    }
    // Uniform physical marginals have a different linear correlation than
    // the underlying pair of Gaussian scores.
    s["parameters"][0]["distribution"] = json!({"kind":"uniform","min":0.1,"max":0.3});
    s["parameters"][1]["distribution"] = json!({"kind":"uniform","min":3.,"max":5.});
    let r = run(s.clone());
    let rho = 6. / std::f64::consts::PI * (0.75_f64 / 2.).asin();
    close(
        r.outputs["bath_w"].correlations["T"].pearson.unwrap(),
        rho,
        0.013,
    );
    for bad in [
        json!({"parameters":["T","Q"],"correlation":[[1,1],[1,1]]}),
        json!({"parameters":["T","Q"],"correlation":[[1,0.1],[0.2,1]]}),
        json!({"parameters":["T","Q"],"correlation":[[1,1.1],[1.1,1]]}),
        json!({"parameters":["T","Q"],"correlation":[[1,0.1],[0.1,2]]}),
        json!({"parameters":["T","Q"],"correlation":[[1],[0.5,1]]}),
        json!({"parameters":["T","T"],"correlation":[[1,0],[0,1]]}),
        json!({"parameters":["T","unknown"],"correlation":[[1,0],[0,1]]}),
    ] {
        s["gaussian_copula"] = bad;
        assert!(serde_json::from_value::<Study>(s.clone())
            .unwrap()
            .run()
            .is_err());
    }
}
