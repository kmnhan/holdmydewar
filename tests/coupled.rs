//! Verify scalar and distributed solutions before checking stochastic paths.
use holdmydewar::{
    contact::{Refinement, StopReason},
    coupled::{Method, Study},
    SIGMA,
};
use serde_json::{json, Value};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol, "{a} vs {b} within {tol}");
}

fn slab(cold: f64, warm: f64) -> Value {
    let mut m: Value = serde_json::from_str(include_str!("../examples/contacts.json")).unwrap();
    m.as_object_mut().unwrap().remove("contacts");
    m["meshes"][0]["ports"][0]["node"] = json!("bath");
    m["network"] = json!({"nodes":[{"name":"bath","fixed_k":cold},{"name":"room","fixed_k":warm}]});
    m["radiation"] = json!({"environment":{"node":"room"},
        "surfaces":[{"mesh":"bar","patch":"base","emissivity":0.1}]});
    m["options"]["include_fields"] = json!(true);
    m
}
fn model(v: Value) -> Study {
    serde_json::from_value(v).unwrap()
}

#[test]
fn radiating_slab_fourier_balance_affine_field_and_signs() {
    for (bath, room) in [(4., 300.), (300., 4.), (0., 0.), (4., 4.)] {
        // The bar is 10 K/W. A = 0.001 m². Solve the scalar balance by
        // bisection, independent of the thermal network and the FEM.
        let mut a: f64 = 0.;
        let mut b: f64 = 301.;
        for _ in 0..80 {
            let t = 0.5 * (a + b);
            if (t - bath) / 10. < SIGMA * 1e-4 * (f64::powi(room, 4) - t.powi(4)) {
                a = t;
            } else {
                b = t;
            }
        }
        let expected = (a - bath) / 10.;
        let r = model(slab(bath, room)).run().unwrap();
        r.require_converged().unwrap();
        assert_eq!(r.radiation.method, Method::Quadrature);
        assert_eq!(r.radiation.sampling.max_temperature_bias_k, None);
        assert!(r.radiation.pairs.iter().all(|p| p.positive_histories == 0
            && p.effective_histories == 0.
            && p.exchange_se_m2.is_none()));
        assert_eq!(
            r.levels.last().unwrap().refinement,
            Some(Refinement::Uniform)
        );
        let s = &r.radiation.surfaces["bar.base"];
        close(s.net_w, expected, 1e-10);
        let budget = &r.radiation.part_balances["bar"];
        close(budget.imbalance_w, 0., 1e-10);
        close(budget.clamp_w, -expected, 1e-10);
        close(budget.radiation_w, expected, 1e-10);
        close(s.emitted_w, s.integrated_emission_w, 1e-12);
        close(s.absorbed_w - s.emitted_w, expected, 1e-10);
        close(r.radiation.terminal_heat_w["room"], -expected, 1e-10);
        close(r.solution.nodes["bath"].load_w, expected, 1e-10);
        close(r.radiation.imbalance_w, 0., 1e-12);
        assert_eq!(s.flux_w_m2.len(), s.triangles);
        for &v in &s.flux_w_m2 {
            close(v, expected * 1000., 1e-7);
        }
        let field = &r.fields["bar"];
        for (v, &t) in field.mesh.vertices_m.iter().zip(&field.temperature_k) {
            close(t, bath + (a - bath) * (1. - v[0] / 0.1), 1e-7);
        }
    }
}

#[test]
fn variable_conductivity_uses_local_temperature_in_the_surface_law() {
    let mut m = slab(4., 300.);
    m["meshes"][0]["material"] =
        json!({"kind":"power","k_ref_w_mk":20.,"t_ref_k":10.,"exponent":1.});
    let r = model(m).run().unwrap();
    r.require_converged().unwrap();
    let q = r.radiation.surfaces["bar.base"].net_w;
    close(r.radiation.part_balances["bar"].imbalance_w, 0., 1e-10);
    let face = (16. + q * 100.).sqrt();
    close(q, SIGMA * 1e-4 * (300_f64.powi(4) - face.powi(4)), 1e-11);
    let field = &r.fields["bar"];
    for (v, t) in field.mesh.vertices_m.iter().zip(&field.temperature_k) {
        close(*t, (16. + 1000. * q * (0.1 - v[0])).sqrt(), 1e-7);
    }
}

#[test]
fn radiation_only_free_body_reaches_one_bath() {
    let mut m = slab(4., 85.);
    m["network"]["nodes"] = json!([{"name":"room","fixed_k":85}]);
    m["meshes"][0]["ports"] = json!([]);
    let r = model(m).run().unwrap();
    r.require_converged().unwrap();
    close(r.parts["bar"].minimum_k, 85., 1e-10);
    close(r.parts["bar"].maximum_k, 85., 1e-10);
    close(r.radiation.surfaces["bar.base"].net_w, 0., 1e-14);
}

#[test]
fn floating_isothermal_surface_uses_fourth_powers_and_no_duplicate_paths() {
    for guess in [5., 295.] {
        let mut m = slab(4., 300.);
        m["network"]["nodes"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name":"plate","initial_k":guess}));
        m["meshes"][0]["ports"] = json!([{"node":"plate","vertices":[0,2,4,6]}]);
        // The projected solid angle of a square window is integrated by
        // the solver. Use the reported areas to check the network equation.
        m["radiation"]["reservoirs"] = json!([{"node":"bath","geometry":{
            "kind":"panel","center_m":[-0.05,0.01,0.025],"normal":[1,0,0],
            "holes":[{"shape":{"kind":"rectangle","width_m":0.05,"height_m":0.05}}]}}]);
        let r = model(m).run().unwrap();
        r.require_converged().unwrap();
        let area = |target: &str| {
            r.radiation
                .pairs
                .iter()
                .find(|p| p.to == target)
                .unwrap()
                .exchange_m2
        };
        let (a, b) = (area("environment"), area("reservoir[0] bath"));
        close(a + b, 0.0001, 1e-15);
        let t = ((a * 300_f64.powi(4) + b * 4_f64.powi(4)) / (a + b))
            .sqrt()
            .sqrt();
        close(r.solution.nodes["plate"].temperature_k, t, 1e-6);
        close(r.radiation.part_balances["bar"].imbalance_w, 0., 1e-12);
        close(r.radiation.surfaces["bar.base"].net_w, 0., 1e-10);
        assert_eq!(r.solution.links.len(), 2);
    }
}

#[test]
fn free_network_body_emits_from_both_sides_and_keeps_its_reaction() {
    // The additional finite plate is coplanar with the exposed end of
    // the bar. Each side sees the entire black hemisphere.
    let mut m = slab(4., 300.);
    let q = 2. * 0.01 * 0.02 * 0.7 * SIGMA * (300_f64.powi(4) - 100_f64.powi(4));
    m["network"]["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name":"plate","initial_k":150.}));
    m["network"]["links"] = json!([{"name":"mount","from":"plate","to":"bath",
        "law":{"kind":"conductance","w_per_k":q / 96.}}]);
    m["radiation"]["bodies"] = json!([{"node":"plate","emissivity":0.7,
        "geometry":{"kind":"panel","center_m":[0.,0.1,0.025],"normal":[1,0,0],
        "boundary":{"kind":"rectangle","width_m":0.01,"height_m":0.02}}}]);
    m["radiation"]["sampling"] = json!({"rays":8192, "max_rays":8192, "batches":4});
    m["options"] = json!({"temperature_tolerance_k":0.5,"heat_tolerance_w":0.002,
        "required_passes":1,"max_levels":2});
    let r = model(m).run().unwrap();
    r.require_converged().unwrap();
    assert_eq!(r.radiation.sampling.histories, 3 * 8192);
    close(r.solution.nodes["plate"].temperature_k, 100., 1e-6);
    close(r.solution.links["mount"].heat_w, q, 1e-9);
    close(r.radiation.terminal_heat_w["plate"], q, 1e-9);
    let bar = r.radiation.surfaces["bar.base"].net_w;
    close(r.solution.nodes["bath"].load_w, q + bar, 1e-9);
    close(r.radiation.terminal_heat_w["room"], -q - bar, 1e-9);
}

#[test]
fn invalid_or_overlapping_radiating_facets_fail_before_transport() {
    for kind in [
        "contact",
        "duplicate",
        "volume",
        "interior",
        "temperature",
        "unbounded",
    ] {
        let mut m = slab(4., 300.);
        match kind {
            "contact" => {
                m["contacts"] = json!([{"name":"overlap","from":{"mesh":"bar","patch":"base"},"to":{"node":"bath"},"h_w_m2k":1.}])
            }
            "duplicate" => {
                let s = m["radiation"]["surfaces"][0].clone();
                m["radiation"]["surfaces"].as_array_mut().unwrap().push(s);
            }
            "volume" => m["meshes"][0]["patches"][0] = json!({"node":"base","kind":"volume"}),
            "interior" => m["meshes"][0]["patches"][0]["triangles"] = json!([[0, 3, 7]]),
            "temperature" => m["network"]["nodes"][1] = json!({"name":"room","initial_k":300}),
            _ => m["radiation"]["environment"] = Value::Null,
        }
        assert!(model(m).run().is_err(), "{kind}");
    }
}

#[test]
fn optical_and_mesh_budget_stops_are_distinct() {
    let mut m = slab(4., 300.);
    m["options"]["max_levels"] = 1.into();
    let r = model(m.clone()).run().unwrap();
    assert_eq!(r.stop_reason, StopReason::MaxLevels);
    assert!(r.require_converged().is_err());
    m["radiation"]["sampling"] =
        json!({"method":"rays","rays":1024,"max_rays":2048,"temperature_se_k":1e-12});
    let r = model(m).run().unwrap();
    assert!(!r.converged);
    assert_eq!(r.stop_reason, StopReason::MaxRays);
    assert_eq!(r.radiation.sampling.attempts, 2);
    assert_eq!(r.radiation.sampling.validation_solves, 8);
    assert!(r.radiation.sampling.max_temperature_se_k.unwrap() > 1e-6);
    let s = &r.radiation.sampling;
    let field = &s.field_bias_k["bar"];
    assert_eq!(field.len(), r.fields["bar"].temperature_k.len());
    let peak = field.iter().map(|x| x.abs()).fold(0., f64::max);
    assert!(peak > 0.);
    close(peak, s.max_temperature_bias_k.unwrap(), 1e-12);
    close(
        s.surface_heat_bias_w["bar.base"],
        s.node_load_bias_w["bath"],
        1e-9,
    );
    assert!(s.max_heat_bias_w.unwrap() >= s.surface_heat_bias_w["bar.base"].abs());
}

#[test]
fn too_few_deposits_returns_the_last_solved_level_and_honors_ray_ceiling() {
    let mut v = slab(4., 300.);
    v["radiation"]["sampling"] = json!({"max_deposits":14});
    let r = model(v.clone()).run().unwrap();
    assert_eq!(r.stop_reason, StopReason::MaxDeposits);
    assert_eq!(r.levels.len(), 1);
    assert_eq!(r.radiation.method, Method::Quadrature);
    assert_eq!(r.fields["bar"].temperature_k.len(), 8);
    assert_eq!(r.radiation.sampling.deposits, 14);

    v["radiation"]["sampling"] = json!({"method":"rays","rays":1025,"max_rays":1027,
        "max_deposits":700,"temperature_se_k":100.,"heat_se_w":1.});
    let r = model(v.clone()).run().unwrap();
    assert_eq!(r.stop_reason, StopReason::MaxDeposits);
    assert!(r.radiation.sampling.deposits <= 700);
    v["radiation"]["sampling"]["max_deposits"] = 1500.into();
    let r = model(v).run().unwrap();
    assert_eq!(r.radiation.sampling.rays_per_side, 1024);
}

#[test]
fn a_missed_opening_has_zero_sample_variance_but_cannot_pass() {
    let mut m = slab(4., 300.);
    m["radiation"]["reservoirs"] = json!([{"node":"bath","geometry":{
        "kind":"panel","center_m":[-0.01,0.01,0.025],"normal":[1,0,0],
        "holes":[{"shape":{"kind":"rectangle","width_m":1e-9,"height_m":1e-9}}]}}]);
    m["radiation"]["sampling"] = json!({"method":"rays","rays":256,"max_rays":512,
        "temperature_ceiling_k":310.,"aperture_sampling":{"automatic":false}});
    let r = model(m.clone()).run().unwrap();
    assert_eq!(r.stop_reason, StopReason::UnresolvedRadiation);
    let d = &r.radiation.sampling;
    assert_eq!(d.attempts, 2);
    assert!(d.unseen_upper_95_w > 1e-6);
    assert!(d.unresolved_bound_w == 0.);
    close(r.radiation.surfaces["bar.base"].net_w, 0., 1e-12);
    let missed = r
        .radiation
        .pairs
        .iter()
        .find(|p| p.to == "environment")
        .unwrap();
    assert_eq!(missed.positive_histories, 0);
    assert_eq!(missed.exchange_se_m2, Some(0.));
    let mut loaded = m.clone();
    loaded["network"]["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name":"mask","fixed_k":250.}));
    loaded["radiation"]["reservoirs"][0]["node"] = json!("mask");
    loaded["options"]["relative_heat_tolerance"] = json!(0.25);
    let with_mask = model(loaded).run().unwrap();
    // A large resolved exchange must not lend its relative tolerance
    // to an entirely unobserved source, even on the very same patch.
    assert!(with_mask.radiation.surfaces["bar.base"].net_w > 0.01);
    assert_eq!(with_mask.stop_reason, StopReason::UnresolvedRadiation);
    m["radiation"]["sampling"]["temperature_ceiling_k"] = 299.into();
    assert!(model(m).run().is_err());
}

#[test]
fn saturated_window_projection_cannot_create_a_zero_weight_thermal_port() {
    let mut m = slab(4., 300.);
    m["network"]["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name":"mask","fixed_k":40.}));
    // At this aspect ratio a projected fraction can round to exactly 1.
    m["radiation"]["reservoirs"] = json!([{"node":"mask","geometry":{
        "kind":"panel","center_m":[-0.01,0.01,0.025],"normal":[1,0,0],
        "holes":[{"shape":{"kind":"rectangle","width_m":1e7,"height_m":1e7}}]}}]);

    // For a centered square of half-width a and gap g, the fraction
    // outside it is (1/2 + 1/π)(g/a)² to leading order. The bar is
    // smaller than 10⁻⁸ a, so the position correction is negligible.
    let fixed = model(m.clone()).run().unwrap();
    fixed.require_converged().unwrap();
    let screen = fixed
        .radiation
        .pairs
        .iter()
        .find(|p| p.to == "reservoir[0] mask")
        .unwrap();
    let expected = 1e-4 * (0.5 + std::f64::consts::FRAC_1_PI) * (0.01_f64 / 5e6).powi(2);
    assert!((screen.exchange_m2 / expected - 1.).abs() < 1e-12);

    m["radiation"]["sampling"] = json!({"method":"rays","rays":4,"max_rays":4,"batches":2});
    m["options"]["max_levels"] = 1.into();
    let r = model(m).run().unwrap();
    assert!(!r.converged);
    assert!(matches!(
        r.stop_reason,
        StopReason::UnresolvedRadiation | StopReason::InsufficientCoverage
    ));
    assert!(r.radiation.surfaces["bar.base"].net_w > 0.04);
}

#[test]
fn truncated_specular_returns_cannot_pass_on_zero_power() {
    let mut m = slab(4., 300.);
    m["radiation"]["bodies"] = json!([{"node":"bath","emissivity":0.,"specular":1.,
        "geometry":{"kind":"panel","center_m":[-0.001,0.01,0.025],"normal":[1,0,0]}}]);
    m["radiation"]["sampling"] = json!({"method":"rays","rays":256,"max_bounces":1});
    let r = model(m).run().unwrap();
    assert_eq!(r.stop_reason, StopReason::Truncation);
    assert_eq!(r.radiation.sampling.attempts, 1);
    assert!(r.radiation.sampling.unresolved_bound_w > 0.04);
}

#[test]
fn poorly_sampled_regions_request_more_histories_before_bisection() {
    let mut m = slab(4., 300.);
    m["radiation"]["sampling"] = json!({"method":"rays","rays":32,"max_rays":128,
        "min_positive_histories":100,"temperature_se_k":100.,"heat_se_w":1.});
    let r = model(m).run().unwrap();
    assert_eq!(r.stop_reason, StopReason::InsufficientCoverage);
    assert_eq!(r.levels.len(), 1);
    assert_eq!(r.radiation.sampling.attempts, 3);
    assert!(r.radiation.sampling.undersampled_heat_w["bar.base"] > 0.04);
}

#[test]
fn unconnected_free_solids_exchange_over_the_gap_and_balance_their_baths() {
    // The second solid faces +x, with its mount at x = -0.102 m.
    let mut m = slab(4., 300.);
    let mut other = m["meshes"][0].clone();
    other["name"] = "other".into();
    for v in other["vertices_m"].as_array_mut().unwrap() {
        v[0] = json!(-0.002 - v[0].as_f64().unwrap());
    }
    other["ports"][0]["node"] = "room".into();
    m["meshes"].as_array_mut().unwrap().push(other);
    m["radiation"]["surfaces"]
        .as_array_mut()
        .unwrap()
        .push(json!({"mesh":"other","patch":"base","emissivity":0.15,"specular":0.5}));
    m["radiation"]["sampling"] = json!({"method":"rays","rays":8192,"max_rays":8192,
        "batches":4,"temperature_se_k":2.,"heat_se_w":0.01});
    m["options"] = json!({"temperature_tolerance_k":1.,"required_passes":1,
        "heat_tolerance_w":0.002,"max_levels":2});
    let r = model(m).run().unwrap();
    r.require_converged().unwrap();
    let rad = &r.radiation;
    let a = &rad.surfaces["bar.base"];
    let b = &rad.surfaces["other.base"];
    assert!(a.net_w > 0.01 && b.net_w < -0.001);
    assert!(a.mean_k > 4. && b.mean_k < 300.);
    assert!(rad.sampling.merged_returns > 0);
    assert!(rad.sampling.surface_heat_se_w["bar.base"] > 0.);
    let mutual = rad
        .pairs
        .iter()
        .find(|p| p.from == "other.base" && p.to == "bar.base")
        .unwrap();
    let uncertainty = mutual
        .forward_se_m2
        .unwrap()
        .hypot(mutual.reverse_se_m2.unwrap());
    close(
        mutual.forward_m2,
        mutual.reverse_m2.unwrap(),
        6. * uncertainty,
    );
    close(a.net_w, r.solution.nodes["bath"].load_w, 1e-9);
    close(
        b.net_w + rad.terminal_heat_w["room"],
        r.solution.nodes["room"].load_w,
        1e-9,
    );
    close(rad.imbalance_w, 0., 1e-12);
    for part in rad.part_balances.values() {
        close(part.imbalance_w, 0., 1e-9);
        close(part.radiation_w, -part.clamp_w, 1e-9);
    }
}

#[test]
fn optical_points_survive_reindexing_rigid_motion_and_general_aperture_guidance() {
    let mut m = slab(4., 300.);
    m["radiation"]["reservoirs"] = json!([{"node":"bath","geometry":{
        "kind":"panel","center_m":[-0.05,0.015,0.035],"normal":[1,0,0],"x_axis":[0,1,0],
        "holes":[{"shape":{"kind":"rectangle","width_m":0.003,"height_m":0.002}}]}}]);
    m["options"] = json!({"required_passes":1,"max_levels":2,"temperature_tolerance_k":0.1,
                      "heat_tolerance_w":1e-6,"include_fields":true});
    let r = model(m.clone()).run().unwrap();
    r.require_converged().unwrap();
    let a = &r.radiation.surfaces["bar.base"];
    let expected = a.heating_centroid_m.unwrap();

    // Permute vertex IDs and triangle order. Rotate (x,y,z) -> (z,x,y)
    // and translate by (1,2,3), keeping the world-space aperture aligned.
    let mut rotated = m.clone();
    let solid = &mut rotated["meshes"][0];
    let points = solid["vertices_m"].as_array_mut().unwrap();
    points.reverse();
    for p in points {
        *p = json!([
            1. + p[2].as_f64().unwrap(),
            2. + p[0].as_f64().unwrap(),
            3. + p[1].as_f64().unwrap()
        ]);
    }
    let flip = |v: &mut Value| *v = json!(7 - v.as_u64().unwrap());
    for tet in solid["tetrahedra"].as_array_mut().unwrap() {
        for v in tet.as_array_mut().unwrap() {
            flip(v);
        }
    }
    for v in solid["ports"][0]["vertices"].as_array_mut().unwrap() {
        flip(v);
    }
    let tris = solid["patches"][0]["triangles"].as_array_mut().unwrap();
    tris.reverse();
    for tri in tris {
        tri.as_array_mut().unwrap().reverse();
        for v in tri.as_array_mut().unwrap() {
            flip(v);
        }
    }
    let g = &mut rotated["radiation"]["reservoirs"][0]["geometry"];
    g["center_m"] = json!([1.035, 1.95, 3.015]);
    g["normal"] = json!([0, 1, 0]);
    g["x_axis"] = json!([0, 0, 1]);
    let rotated = model(rotated).run().unwrap();
    rotated.require_converged().unwrap();
    let b = &rotated.radiation.surfaces["bar.base"];
    close(b.net_w, a.net_w, 1e-12);
    for (u, v) in b.heating_centroid_m.unwrap().into_iter().zip([
        expected[2] + 1.,
        expected[0] + 2.,
        expected[1] + 3.,
    ]) {
        close(u, v, 1e-10);
    }

    // The second stop clears every path through the first. It forces
    // general multi-window transport, independent of the planar formula.
    m["radiation"]["reservoirs"]
        .as_array_mut()
        .unwrap()
        .push(json!({"node":"bath","geometry":{
        "kind":"panel","center_m":[-0.10,0.015,0.035],"normal":[1,0,0],"x_axis":[0,1,0],
        "holes":[{"shape":{"kind":"rectangle","width_m":0.08,"height_m":0.10}}]}}));
    m["radiation"]["sampling"] = json!({"method":"rays","rays":16384,"max_rays":16384,
        "temperature_se_k":0.1,"heat_se_w":1e-6,"seed":51});
    let study = model(m);
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| study.run().unwrap())
    };
    let rays = run(4);
    rays.require_converged().unwrap();
    assert_eq!(
        serde_json::to_value(&rays).unwrap(),
        serde_json::to_value(run(1)).unwrap()
    );
    assert!(!rays.radiation.sampling.stratified_window);
    assert!(rays.radiation.sampling.guided > 0);
    let b = &rays.radiation.surfaces["bar.base"];
    close(
        b.net_w,
        a.net_w,
        5. * rays.radiation.sampling.surface_heat_se_w["bar.base"],
    );
    for (u, v) in b.heating_centroid_m.unwrap().into_iter().zip(expected) {
        close(u, v, 0.0005);
    }
}

#[test]
fn cache_keeps_pilot_and_primary_history_counts_out_of_nonlinear_work() {
    let mut s = model(slab(4., 300.));
    s.radiation.sampling.method = Method::Rays;
    s.radiation.sampling.profile = true;
    s.radiation.sampling.rays = 16384;
    s.radiation.sampling.max_rays = Some(16384);
    s.options.temperature_tolerance_k = 1.;
    s.options.heat_tolerance_w = 0.01;
    let mut p = s.prepare().unwrap();
    let first = p.run(&Default::default()).unwrap();
    let second = p.run(&Default::default()).unwrap();
    first.require_converged().unwrap();
    second.require_converged().unwrap();
    assert_eq!(first.radiation.sampling.reused_histories, 0);
    let d = &second.radiation.sampling;
    assert_eq!(d.reused_histories, d.total_histories);
    assert_eq!(d.histories + d.pilot_histories, d.total_histories);
    assert_eq!(d.validation_solves, 8);
    let profile = second.radiation.profile.unwrap();
    assert_eq!(profile.transport_s, 0.);
    assert_eq!(profile.max_terminals, 2);
    assert!(profile.max_radiation_edges > 0);
    assert_eq!(profile.reductions, 0);
    assert!(profile.direct_solves > first.levels.len());
}

#[test]
fn increasing_sample_counts_in_a_sweep_continue_the_independent_streams() {
    let mut m = slab(4., 300.);
    m["options"] = json!({"max_levels":2,"required_passes":1,"temperature_tolerance_k":1.,"heat_tolerance_w":0.01});
    m["radiation"]["sampling"] = json!({"method":"rays","rays":1024,"max_rays":4096,
        "temperature_se_k":0.00143,"seed":17});
    let mut cache = model(m.clone()).prepare().unwrap();
    let first = cache.run(&Default::default()).unwrap();
    first.require_converged().unwrap();
    let d = &first.radiation.sampling;
    assert_eq!((d.attempts, d.rays_per_side), (2, 2048));
    m["network"]["nodes"][1]["fixed_k"] = json!(319.);
    let hot = model(m);
    let alone = hot.run().unwrap();
    alone.require_converged().unwrap();
    let second = cache
        .run(&holdmydewar::coupled::Case {
            network: Some(hot.network),
            ..Default::default()
        })
        .unwrap();
    second.require_converged().unwrap();
    let s = &second.radiation.sampling;
    assert_eq!(
        (s.attempts, s.reused_histories, s.rays_per_side),
        (2, 2048, 4096)
    );
    assert_ne!(s.production_seed, d.production_seed);
    assert_eq!(s.production_seed, alone.radiation.sampling.production_seed);
    assert_eq!(second.parts["bar"].maximum_k, alone.parts["bar"].maximum_k);
}

#[test]
fn contact_and_distributed_loads_are_separate_from_clamp_reactions() {
    let mut m: Value = serde_json::from_str(include_str!("../examples/contacts.json")).unwrap();
    m["network"]["nodes"][1] = json!({"name":"heater","initial_k":8,"power_w":0.02});
    m["network"]["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name":"room","fixed_k":300}));
    m["meshes"][0]["ports"] = json!([]);
    m["meshes"][0]["patches"].as_array_mut().unwrap().extend([
        json!({"kind":"surface","node":"warm","triangles":[[1,3,7],[5,7,1]]}),
        json!({"kind":"volume","node":"heater"}),
    ]);
    m["radiation"] = json!({"environment":{"node":"room"},"surfaces":[{"mesh":"bar","patch":"warm","emissivity":0.1}]});
    m["options"]["max_levels"] = json!(1);
    let r = model(m).run().unwrap();
    let b = &r.radiation.part_balances["bar"];
    close(b.contact_w, -r.contacts["joint"].heat_w, 1e-10);
    close(b.distributed_w, 0.02, 1e-10);
    close(b.radiation_w, r.radiation.surfaces["bar.warm"].net_w, 1e-10);
    close(b.clamp_w, 0., 1e-10);
    close(b.imbalance_w, 0., 1e-10);

    // A clamp can touch only a subset of a loaded face. Its reaction
    // includes that fraction of the incoming watts, once.
    let mut m = slab(4., 300.);
    m["meshes"][0]["ports"][0]["vertices"] = json!([0, 2, 1, 3]);
    m["options"]["max_levels"] = 1.into();
    let r = model(m).run().unwrap();
    let b = &r.radiation.part_balances["bar"];
    close(b.imbalance_w, 0., 1e-10);
    close(b.clamp_w, -r.solution.nodes["bath"].load_w, 1e-10);
}

#[test]
fn parameter_samples_reuse_rays_without_carrying_over_the_previous_retry() {
    use holdmydewar::uncertainty::{Outcome, Study as Ensemble};
    let mut scene = slab(4., 300.);
    scene["options"] = json!({"max_levels":2, "required_passes":1,"temperature_tolerance_k":1.,"heat_tolerance_w":0.01});
    scene["radiation"]["sampling"] = json!({"method":"rays","rays":1024,"max_rays":4096,
        "temperature_se_k":0.00143,"seed":17});
    let mut input = json!({
        "model":{"coupled":scene},
        "parameters":[{"name":"room","path":["network","nodes","room","fixed_k"],
           "distribution":{"kind":"discrete","values":[100.,300.,319.]}}],
        "outputs":[
            {"name":"hot","path":["parts","bar","maximum_k"]},
            {"name":"count","path":["radiation","sampling","rays_per_side"]},
            {"name":"attempts","path":["radiation","sampling","attempts"]}
        ],
        "samples":6, "include_samples":true
    });
    let study = |v: &Value| {
        serde_json::from_value::<Ensemble>(v.clone())
            .unwrap()
            .run()
            .unwrap()
    };
    let r = study(&input);
    assert_eq!(r.failed, 0, "{:?}", r.failures);
    for case in r.cases.unwrap() {
        let Outcome::Solved { outputs } = case.outcome else {
            unreachable!()
        };
        scene["network"]["nodes"][1]["fixed_k"] = case.inputs["room"].into();
        let fresh = model(scene.clone()).run().unwrap();
        fresh.require_converged().unwrap();
        assert_eq!(outputs["hot"], fresh.parts["bar"].maximum_k);
        assert_eq!(
            outputs["count"],
            fresh.radiation.sampling.rays_per_side as f64
        );
        assert_eq!(
            outputs["attempts"],
            fresh.radiation.sampling.attempts as f64
        );
    }
    // With a fixed budget every sample can use the nominal optical histories.
    input["model"]["coupled"]["radiation"]["sampling"] =
        json!({"method":"rays","rays":4096,"max_rays":4096,"seed":17});
    input["outputs"][1] =
        json!({"name":"reused","path":["radiation","sampling","reused_histories"]});
    assert!(study(&input).outputs["reused"].min.value > 0.);
    // A change to an optical property must invalidate that reuse.
    input["parameters"][0] = json!({"name":"finish","path":["radiation","surfaces",0,"emissivity"],
        "distribution":{"kind":"discrete","values":[0.05,0.1]}});
    assert_eq!(study(&input).outputs["reused"].max.value, 0.);
}
