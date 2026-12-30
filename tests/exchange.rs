//! Analytical tests for two-sided, multi-surface exchange.
use holdmydewar::{rays::Exchange, Network, Node, SIGMA};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn example() -> Exchange {
    serde_json::from_str(include_str!("../examples/shells.json")).unwrap()
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} versus {expected} ± {tolerance}"
    );
}

#[test]
fn concentric_shells_recover_local_power_and_balance_all_nodes() {
    let scene = example();
    let r = scene.run().unwrap();
    assert_eq!(r.histories, 4 * scene.rays);
    let a = 4. * PI * 0.1_f64.powi(2);
    let gap = a / (1. / 0.4 + 0.25 * (1. / 0.5 - 1.));
    let room = 4. * a * 0.5;
    let q_in = SIGMA * (295_f64.powi(4) - 80_f64.powi(4)) * room;
    let q_mass = SIGMA * (80_f64.powi(4) - 4_f64.powi(4)) * gap;
    assert_eq!(r.links.len(), 2); // no direct ambient-to-mass path
    let p = r
        .pairs
        .iter()
        .find(|p| p.from == "screen" && p.to == "mass")
        .unwrap();
    close(p.exchange_area_m2, gap, 5. * p.se_m2 + 1e-8);
    close(p.forward_m2, gap, 5. * p.forward_se_m2 + 1e-8);
    close(
        p.reverse_m2.unwrap(),
        gap,
        5. * p.reverse_se_m2.unwrap() + 1e-8,
    );
    close(r.net_absorbed_w["ambient"], -q_in, 1e-10);
    close(
        r.net_absorbed_w["mass"],
        q_mass,
        5. * p.se_m2 * q_mass / gap + 1e-7,
    );
    close(r.net_absorbed_w.values().sum(), 0., 1e-12);
    assert!(r.unresolved_bound_w < 1e-5);
    let n = Network {
        nodes: vec![
            Node::fixed("ambient", 295.),
            Node::fixed("mass", 4.),
            Node::fixed("screen", 80.),
        ],
        links: r.links,
        ..Default::default()
    };
    let s = n.solve().unwrap();
    for (name, q) in r.net_absorbed_w {
        close(q, s.nodes[&name].load_w, 1e-10);
    }
}

fn bench(surfaces: Value) -> Exchange {
    serde_json::from_value(json!({"rays":32768, "seed":31,
        "environment":{"node":"room","temperature_k":300.}, "surfaces":surfaces
    }))
    .unwrap()
}
fn disk(name: &str, z: f64) -> Value {
    json!({"node":name, "temperature_k":10., "emissivity":1.,
        "geometry":{"kind":"panel","normal":[0,0,1],"center_m":[0,0,z],
                    "boundary":{"kind":"disk","radius_m":0.1}}})
}

#[test]
fn parallel_black_disks_and_independent_ray_streams() {
    let scene = bench(json!([disk("left", 0.), disk("right", 0.1)]));
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| scene.run().unwrap())
    };
    let r = run(1);
    assert_eq!(
        serde_json::to_vec(&r).unwrap(),
        serde_json::to_vec(&run(3)).unwrap()
    );
    let p = r
        .pairs
        .iter()
        .find(|p| p.to == "left" && p.from == "right")
        .unwrap();
    let f = (3. - 5_f64.sqrt()) / 2.;
    let a = PI * 0.1_f64.powi(2);
    close(p.exchange_area_m2, a * f, 5. * p.se_m2);
    close(
        p.se_m2,
        a * (f * (1. - f) / (2. * scene.rays as f64)).sqrt(),
        1e-6,
    );
    assert_ne!(p.forward_m2, p.reverse_m2.unwrap());
    close(
        r.net_absorbed_w["left"],
        a * (2. - f) * SIGMA * (300_f64.powi(4) - 10_f64.powi(4)),
        0.15,
    );
    close(p.heat_w, 0., 0.);
    assert_eq!(r.links.len(), 3); // includes equal-temperature exchange for reuse
    close(r.unresolved_bound_w, 0., 0.);
}

#[test]
fn perforated_plate_uses_remaining_area_and_both_faces() {
    let mut panel = disk("plate", 0.);
    let holes = json!([
      {"shape":{"kind":"disk","radius_m":0.025},"offset_m":[0.04,0]},
      {"shape":{"kind":"rectangle","width_m":0.04,"height_m":0.07},"offset_m":[-0.04,0]}
    ]);
    panel["geometry"]["holes"] = holes;
    let r = bench(json!([panel])).run().unwrap();
    let a = PI * (0.1 * 0.1 - 0.025 * 0.025) - 0.04 * 0.07;
    close(r.pairs[0].exchange_area_m2, 2. * a, 1e-15);
    close(
        r.net_absorbed_w["plate"],
        2. * a * SIGMA * (300_f64.powi(4) - 10_f64.powi(4)),
        1e-12,
    );
    for center in [0.03, -0.09] {
        panel["geometry"]["holes"][1]["offset_m"][0] = json!(center);
        assert!(bench(json!([panel])).run().is_err());
    }
}

#[test]
fn grouping_faces_and_truncation_are_explicit() {
    let mut x = example();
    x.max_bounces = 1;
    assert!(x.run().unwrap().unresolved_bound_w > 0.1);
    let mut parts = vec![disk("panel", 0.), disk("panel", 0.1)];
    let r = bench(json!(parts)).run().unwrap();
    assert_eq!(r.pairs.len(), 1);
    assert_eq!(r.links.len(), 1);
    assert!(r.pairs[0].reverse_m2.is_none());
    let f = (3. - 5_f64.sqrt()) * 0.5;
    close(
        r.pairs[0].exchange_area_m2,
        2. * PI * 0.01 * (2. - f),
        5. * r.pairs[0].se_m2,
    );
    parts[1]["temperature_k"] = json!(11.);
    assert!(bench(json!(parts)).run().is_err());
    assert!(bench(json!([])).run().is_err());
    assert!(bench(json!([disk("room", 0.)])).run().is_err());
}

#[test]
fn opposite_finishes_control_the_correct_hemisphere() {
    // Black coating in the gap, partly reflecting on the outside.
    // The two isolated areas of the outer shell see different baths.
    let mut data: Value = serde_json::from_str(include_str!("../examples/shells.json")).unwrap();
    data["surfaces"][1]["back"] = json!({"emissivity":1.});
    data["surfaces"][0]["back"] = json!({"emissivity":0.,"specular":1.});
    let r = serde_json::from_value::<Exchange>(data.clone())
        .unwrap()
        .run()
        .unwrap();
    assert_eq!(r.histories, 3 * 65536); // the ideal mirror has no emission
    let a = 4. * PI * 0.1_f64.powi(2);
    let p = r.pairs.iter().find(|e| e.to == "mass").unwrap();
    close(p.exchange_area_m2, 0.4 * a, 5. * p.se_m2);
    close(p.reverse_m2.unwrap(), 0.4 * a, 1e-14);
    close(
        r.net_absorbed_w["ambient"],
        -0.5 * 4. * a * SIGMA * (295_f64.powi(4) - 80_f64.powi(4)),
        1e-11,
    );
    data["surfaces"][1]["back"]["emissivity"] = json!(2.);
    assert!(serde_json::from_value::<Exchange>(data)
        .unwrap()
        .run()
        .is_err());
}

#[test]
fn ideal_mirrors_only_produce_no_links_or_undefined_means() {
    let mut x = example();
    for s in &mut x.surfaces {
        s.emissivity = 0.;
    }
    let r = x.run().unwrap();
    assert_eq!(r.mean_hits, 0.);
    assert_eq!(r.histories, 0);
    assert!(r.links.is_empty());
    assert!(r.net_absorbed_w.values().all(|q| *q == 0.));
}
