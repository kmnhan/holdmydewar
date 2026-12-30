//! Synthetic capacity maps. All expected loads are evaluated from analytic functions.
use holdmydewar::{Capacity, Network};
use serde_json::{json, Value};

fn capacity(t1: f64, t2: f64) -> [f64; 2] {
    let x = (t1 - 20.) / 10.;
    let y = t2 - 4.;
    [
        1. + 4. * x - 0.3 * y - 0.2 * x * y,
        0.2 + 0.5 * y - 0.04 * x + 0.01 * x * y,
    ]
}
fn spec(t1: f64, t2: f64) -> Value {
    let a = [20., 30., 45.];
    let b = [4., 5., 7.];
    let p = capacity(t1, t2);
    json!({
        "nodes":[{"name":"cold","initial_k":4.1,"power_w":p[1]},
                 {"name":"warm","initial_k":41.,"power_w":p[0]}],
        "cooler_maps":[{"nodes":["warm","cold"],"first_k":a,"second_k":b,
        "capacity_w":a.map(|x|b.map(|y|capacity(x,y)))}]
    })
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "{a} != {b}");
}
#[test]
fn bilinear_maps_recover_analytic_roots_inside_across_and_at_edges() {
    for x in [20., 24.5, 30., 37., 45.] {
        for y in [4., 4.7, 5., 5.3, 7.] {
            let network: Network = serde_json::from_value(spec(x, y)).unwrap();
            let r = network.solve().unwrap();
            close(r.nodes["cold"].temperature_k, y);
            close(r.nodes["warm"].temperature_k, x);
            for (node, w) in ["warm", "cold"].into_iter().zip(capacity(x, y)) {
                close(r.nodes[node].removed_w, w);
                close(r.nodes[node].load_w, w);
            }
            close(r.imbalance_w, 0.);
        }
    }
}

#[test]
fn a_small_heat_leak_decays_on_top_of_a_steady_refrigeration_load() {
    // A starts in equilibrium with 1 W at 41 K. Add a link G to 42 K.
    // For C = 1 J/K, dQ/dT = 1 W/K and dt = 1 s, backward Euler gives
    // stored power G / (2 + G)^k. It is smaller than one ulp at 1 W.
    let g = 2_f64.powi(-54);
    let mut curves = json!({
        "nodes":[{"name":"A","power_w":1,"initial_k":41,"capacity_j_per_k":1},
                 {"name":"B","initial_k":4,"capacity_j_per_k":1},
                 {"name":"wall","fixed_k":42}],
        "links":[{"name":"leak","from":"wall","to":"A",
                  "law":{"kind":"conductance","w_per_k":g}}]
    });
    let mut capacity = curves.clone();
    capacity["cooler_maps"] = json!([{
        "nodes":["A","B"],"first_k":[40,47],"second_k":[4,5],
        "capacity_w":[[[0,0],[0,1]],[[7,0],[7,1]]]
    }]);
    let mut loads = curves.clone();
    for node in &mut loads["nodes"].as_array_mut().unwrap()[..2] {
        node.as_object_mut().unwrap().remove("initial_k");
    }
    loads["load_maps"] = json!([{
        "nodes":["A","B"],"first_w":[0,7],"second_w":[0,1],
        "temperature_k":[[[40,4],[40,5]],[[47,4],[47,5]]],"initial_w":[1,0]
    }]);
    curves["nodes"][0]["cooler"] = json!([[40, 0], [47, 7]]);
    curves["nodes"][1]["cooler"] = json!([[4, 0], [5, 1]]);
    for input in [curves, capacity, loads] {
        let model: Network = serde_json::from_value(input).unwrap();
        let history = model
            .compile()
            .unwrap()
            .transient(1., 4, Default::default())
            .unwrap();
        for (k, state) in history.iter().enumerate() {
            let expected = g / (2. + g).powi(k as i32 + 1);
            let actual = state.nodes["A"].stored_w;
            assert!(
                (actual - expected).abs() <= expected * 1e-12,
                "{actual} != {expected}"
            );
            assert!(state.max_residual_w <= expected * 1e-12);
            assert!(state.imbalance_w.abs() <= expected * 1e-12);
        }
    }
}

#[test]
fn coupled_map_and_energy_storage_match_one_implicit_step() {
    let mut n: Network = serde_json::from_value(spec(33., 5.5)).unwrap();
    let dt = 5.;
    for (node, goal) in n.nodes.iter_mut().zip([5.5, 33.]) {
        let capacity = 2.;
        node.capacity_j_per_k = Some(Capacity::Constant(capacity));
        node.power_w += (goal - node.initial_k.unwrap()) * capacity / dt;
    }
    let results = n
        .compile()
        .unwrap()
        .transient(dt, 1, Default::default())
        .unwrap();
    close(results[0].nodes["warm"].temperature_k, 33.);
    close(results[0].nodes["cold"].temperature_k, 5.5);
    close(results[0].nodes["warm"].stored_w, -3.2);
    close(results[0].imbalance_w, 0.);
}

#[test]
fn coupled_stages_reject_extrapolation_and_malformed_or_duplicate_maps() {
    let original = spec(33., 5.5);
    let invalid = |v: Value| {
        assert!(serde_json::from_value::<Network>(v)
            .unwrap()
            .solve()
            .is_err())
    };
    for (field, value) in [
        ("nodes", json!(["warm", "warm"])),
        ("nodes", json!(["warm", "unknown"])),
        ("first_k", json!([20, 30, 30])),
        ("second_k", json!([4, 6])),
        ("capacity_w", json!([[[0, 0], [1, 1]]])),
        (
            "capacity_w",
            json!([
                [[0, 0], [1, 1], [2, 2]],
                [[1, 1], [2, 2], [3, 3]],
                [[2, 2], [3, 3], [4, 4]]
            ]),
        ),
    ] {
        let mut v = original.clone();
        v["cooler_maps"][0][field] = value;
        invalid(v);
    }
    let mut v = original.clone();
    v["nodes"][0]["cooler"] = json!([[4, 0], [9, 1]]);
    invalid(v);
    let mut v = original.clone();
    v["nodes"][0] = json!({"name":"cold","fixed_k":4.1});
    invalid(v);
    let mut v = original.clone();
    v["cooler_maps"] = json!([original["cooler_maps"][0], original["cooler_maps"][0]]);
    invalid(v);
    let mut v = original.clone();
    v["cooler_maps"][0]["capacity_w"][0][0] = json!([-1., 0.]);
    invalid(v);
    let mut v = original.clone();
    v["nodes"][0]["initial_k"] = json!(3.9);
    invalid(v);
    let mut v = original;
    v["nodes"][0]["power_w"] = json!(20.);
    let err = serde_json::from_value::<Network>(v)
        .unwrap()
        .solve()
        .unwrap_err();
    assert!(err.to_string().contains("capacity"));
}

#[test]
fn synthetic_refrigerator_table_has_a_known_central_operating_point() {
    let n: Network = serde_json::from_str(include_str!("../examples/refrigerator.json")).unwrap();
    let cap = &n.cooler_maps[0];
    assert_eq!(cap.capacity(50., 5.).unwrap(), [10.4, 0.5]);
    let [a, b] = cap.capacity(37.5, 6.).unwrap();
    close(a, (0.6 + 0. + 10.4 + 9.6) / 4.);
    close(b, (0.525 + 1.025 + 0.5 + 0.99) / 4.);
    assert!(cap.capacity(15., 5.).is_err());
    let r = n.solve().unwrap();
    close(r.nodes["first"].temperature_k, 50.);
    close(r.nodes["second"].temperature_k, 5.);
}
