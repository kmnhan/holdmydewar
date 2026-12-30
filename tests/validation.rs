use holdmydewar::{Material, Network, SolverOptions};
use serde_json::{json, Value};

fn parse(v: Value) -> Network {
    serde_json::from_value(v).unwrap()
}

#[test]
fn users_get_errors_for_inconsistent_properties_and_misspellings() {
    for m in [
        Material::constant(-1.),
        Material::Ofhc { rrr: 45 },
        Material::EffectiveCopper { rrr: f64::NAN },
        Material::Table {
            points: vec![[1., 1.], [1., 3.]],
        },
        Material::Table { points: vec![] },
    ] {
        assert!(m.conductivity(50.).is_err());
        assert!(m.integral(5., 10.).is_err());
    }
    for (m, low, high) in [
        (Material::G10Normal {}, 10., 300.),
        (Material::G10Warp {}, 12., 300.),
        (Material::BerylliumCopper {}, 1., 120.),
        (Material::Ofhc { rrr: 100 }, 4., 300.),
    ] {
        assert!(m.integral(low - 0.5, high).is_err());
        assert!(m.integral(low, high + 0.5).is_err());
        assert!(m.integral(low, high).unwrap() > 0.);
    }
    let b = Material::BerylliumCopper {};
    let extended = Material::HoldAbove {
        base: Box::new(b.clone()),
        max_k: 300.,
    };
    let exact = b.integral(80., 120.).unwrap() + b.conductivity(120.).unwrap() * 50.;
    assert!((extended.integral(80., 170.).unwrap() - exact).abs() < 1e-10);
    assert!(extended.integral(120., 301.).is_err());
    assert!(serde_json::from_value::<Network>(
        json!({"nodes":[{"name":"a","fixed_k":4.,"power_mw":1.}]})
    )
    .is_err());
}

#[test]
fn missing_nodes_zero_paths_and_poorly_conditioned_parts_are_rejected() {
    let mut n = json!({"nodes":[{"name":"a","fixed_k":4.},{"name":"b","initial_k":40.}],
        "links":[{"name":"link","from":"a","to":"b","law":{"kind":"conductance","w_per_k":0.}}]});
    assert!(parse(n.clone())
        .solve()
        .unwrap_err()
        .to_string()
        .contains("no thermal path"));
    n["links"][0]["to"] = json!("x");
    assert!(parse(n.clone())
        .solve()
        .unwrap_err()
        .to_string()
        .contains("unknown node"));
    n["nodes"][1]["name"] = json!("a");
    assert!(parse(n)
        .solve()
        .unwrap_err()
        .to_string()
        .contains("duplicate"));
    for matrix in [
        json!([[1., 2.], [1., 1.]]),
        json!([[1., 1.], [1., 1.]]),
        json!([[1., 2.], [2., 1.]]),
    ] {
        let bad = parse(
            json!({"nodes":[{"name":"ref","fixed_k":10.},{"name":"a","initial_k":20.},{"name":"b","initial_k":20.}],
            "responses":[{"name":"part","reference":"ref","ports":["a","b"],"k_per_w":matrix}]}),
        );
        assert!(bad.solve().is_err());
    }
}

#[test]
fn enclosure_closure_reciprocity_and_singular_reflectors() {
    let mut n = json!({"nodes":[{"name":"a","fixed_k":4.},{"name":"b","fixed_k":100.}],
        "enclosures":[{"name":"cavity","surfaces":[{"node":"a","area_m2":1.0,"emissivity":0.0},
            {"node":"b","area_m2":1.0,"emissivity":0.0}],"view_factors":[[0.,1.],[1.,0.]]}]});
    assert!(parse(n.clone()).solve().is_err());
    // A rounding gap inside the row tolerance cannot turn a closed pair
    // of mirrors into a thermal boundary.
    let mut mirrors = n.clone();
    mirrors["enclosures"][0]["view_factors"] = json!([[0., 0.9999999998], [0.9999999998, 0.]]);
    assert!(parse(mirrors).solve().is_err());
    n["enclosures"][0]["surfaces"][1]["emissivity"] = json!(1.);
    assert_eq!(parse(n.clone()).solve().unwrap().nodes["a"].load_w, 0.);
    for m in [
        json!([[0., 0.8], [0.8, 0.]]),
        json!([[0., 1.], [0.9, 0.1]]),
        json!([[0., 1.], [0.]]),
    ] {
        n["enclosures"][0]["view_factors"] = m;
        assert!(parse(n.clone()).solve().is_err());
    }
}

#[test]
fn incomplete_transient_and_failed_convergence_never_return_a_guess() {
    let n = parse(
        json!({"nodes":[{"name":"a","fixed_k":4.},{"name":"b","initial_k":20.}],
        "links":[{"name":"g","from":"a","to":"b","law":{"kind":"conductance","w_per_k":2.}}]}),
    );
    let s = n.compile().unwrap();
    assert!(s
        .solve(SolverOptions {
            max_iterations: 0,
            ..Default::default()
        })
        .is_err());
    assert!(s.transient(1., 5, SolverOptions::default()).is_err());
    assert!(s.transient(0., 5, SolverOptions::default()).is_err());
}

#[test]
fn property_models_reject_unused_parameters() {
    for kind in [
        "stainless304",
        "aluminum6061",
        "g10_normal",
        "g10_warp",
        "beryllium_copper",
    ] {
        assert!(
            serde_json::from_value::<Material>(json!({"kind":kind,"rrr":50})).is_err(),
            "{kind} silently ignored an unsupported input"
        );
        let m: Material = serde_json::from_value(json!({"kind":kind})).unwrap();
        assert!(m.conductivity(40.).unwrap() > 0.);
    }
}
