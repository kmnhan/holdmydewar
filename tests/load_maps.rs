//! Tests with a known T(Q) law and no pre-solved stage temperatures.
use holdmydewar::{Capacity, Network};
use serde_json::{json, Value};

fn temperatures(a: f64, b: f64) -> [f64; 2] {
    // Nonzero cross slopes of both signs, including a sign change.
    [
        21. + 0.5 * a + 2. * b - 0.05 * a * b,
        2.5 + 3. * b - 0.01 * a + 0.02 * a * b,
    ]
}
fn model(a: f64, b: f64) -> Value {
    let first = [0., 8., 20., 50.];
    let second = [0., 0.2, 0.7, 2.];
    json!({
        "nodes":[{"name":"B","power_w":b}, {"name":"A","power_w":a}],
        "load_maps":[{"nodes":["A","B"],"first_w":first, "second_w":second,
        "temperature_k":first.map(|x|second.map(|y|temperatures(x,y)))}]
    })
}
fn parse(v: Value) -> Network {
    serde_json::from_value(v).unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1.0e-9, "{a} != {b}");
}

#[test]
fn two_heaters_recover_the_map_on_edges_knots_and_interiors() {
    for a in [0., 2.5, 8., 13.3, 20., 32., 50.] {
        for b in [0., 0.11, 0.2, 0.25, 0.7, 1.9, 2.] {
            let r = parse(model(a, b)).solve().unwrap();
            for ((name, power), t) in [("A", a), ("B", b)].into_iter().zip(temperatures(a, b)) {
                close(r.nodes[name].removed_w, power);
                close(r.nodes[name].temperature_k, t);
                close(r.nodes[name].load_w, power);
            }
            close(r.imbalance_w, 0.);
        }
    }
}

#[test]
fn finite_contacts_radiation_and_a_thermal_intercept_solve_together() {
    // Work backwards from the desired loads. The shield intercepts heat
    // from the room and loses some through a thin link to the cold payload.
    let (a, b) = (13., 0.48);
    let [ta, tb] = temperatures(a, b);
    let shield = ta + a / 4.;
    let payload = tb + b / 0.2;
    let bridge = 0.01 * (shield - payload);
    let area = (a + bridge) / (5.670374419e-8 * (300_f64.powi(4) - shield.powi(4)));
    let mut v = model(0., 0.);
    v["nodes"].as_array_mut().unwrap().extend([
        json!({"name":"wall","fixed_k":300}),
        json!({"name":"shield","initial_k":65}),
        json!({"name":"payload","initial_k":15,"power_w":b-bridge}),
    ]);
    v["links"] = json!([
        {"name":"warm strap","from":"shield","to":"A","law":{"kind":"conductance","w_per_k":4}},
        {"name":"cold strap","from":"payload","to":"B","law":{"kind":"conductance","w_per_k":0.2}},
        {"name":"support","from":"shield","to":"payload","law":{"kind":"conductance","w_per_k":0.01}},
        {"name":"radiation","from":"wall","to":"shield","law":{"kind":"effective_radiation","exchange_area_m2":area}}
    ]);
    for start in [[0., 0.], [10., 0.4], [50., 2.]] {
        v["load_maps"][0]["initial_w"] = json!(start);
        let r = parse(v.clone()).solve().unwrap();
        for (name, value) in [
            ("A", ta),
            ("B", tb),
            ("payload", payload),
            ("shield", shield),
        ] {
            close(r.nodes[name].temperature_k, value);
        }
        close(r.nodes["A"].removed_w, a);
        close(r.nodes["B"].removed_w, b);
        close(r.links["support"].heat_w, bridge);
        close(r.imbalance_w, 0.);
    }
}

#[test]
fn short_time_steps_preserve_energy_on_a_load_map() {
    // T_A = 40 + Q_A, T_B = 4 + Q_B. For a 1 W increase in applied
    // power the first backward Euler increment is dt / (C + dt) K.
    let n = parse(json!({
        "nodes":[{"name":"A","power_w":2,"capacity_j_per_k":100},
                 {"name":"B","power_w":0.5,"capacity_j_per_k":10}],
        "load_maps":[{"nodes":["A","B"],"first_w":[0,10],"second_w":[0,1],
            "temperature_k":[[[40,4],[40,5]],[[50,4],[50,5]]],"initial_w":[1,0.5]}]
    }));
    let dt = 0.001;
    let r = n
        .compile()
        .unwrap()
        .transient(dt, 10, Default::default())
        .unwrap();
    let factor = 100. / (100. + dt);
    for (i, state) in r.iter().enumerate() {
        let stored = factor.powi((i + 1) as i32);
        assert!((state.nodes["A"].stored_w - stored).abs() < 1e-11);
        assert!((state.nodes["A"].temperature_k - (42. - stored)).abs() < 1e-13);
        assert_eq!(state.nodes["B"].temperature_k, 4.5);
        assert!(state.imbalance_w.abs() < 1e-11);
    }
}

#[test]
fn initial_loads_define_physical_temperatures_for_energy_storage() {
    let start = [8., 0.2];
    let [s1, s2] = temperatures(start[0], start[1]);
    let [t1, t2] = temperatures(16., 0.4);
    let mut v = model(16. + (t1 - s1) / 5., 0.4 + (t2 - s2) / 5.);
    v["load_maps"][0]["initial_w"] = json!(start);
    let mut n = parse(v);
    for node in &mut n.nodes {
        node.capacity_j_per_k = Some(Capacity::Constant(2.));
    }
    let r = n
        .compile()
        .unwrap()
        .transient(10., 2, Default::default())
        .unwrap();
    close(r[0].nodes["A"].temperature_k, t1);
    close(r[0].nodes["B"].temperature_k, t2);
    close(r[0].nodes["B"].removed_w, 0.4);
    for state in &r {
        close(state.imbalance_w, 0.);
    }
    close(
        r[1].nodes["A"].stored_w,
        (r[1].nodes["A"].temperature_k - t1) / 5.,
    );
}

#[test]
fn reject_overload_mixed_constraints_and_invalid_grids() {
    for (a, b) in [(51., 1.), (6., 2.01), (-0.001, 1.), (7., -0.01)] {
        let e = parse(model(a, b)).solve().unwrap_err().to_string();
        assert!(e.contains("load") && e.contains("W"), "{e}");
    }
    for (key, val) in [
        ("initial_w", json!([50.1, 1.])),
        ("initial_w", json!([0., -0.5])),
        ("first_w", json!([0., 0., 10., 30.])),
        ("second_w", json!([0., 1.])),
        ("temperature_k", json!([])),
        ("nodes", json!(["A", "A"])),
        ("nodes", json!(["A", "Z"])),
    ] {
        let mut v = model(6., 0.1);
        v["load_maps"][0][key] = val;
        assert!(parse(v).solve().is_err());
    }
    for (key, val) in [
        ("initial_k", json!(30.)),
        ("fixed_k", json!(25.)),
        ("cooler", json!([[0, 0], [30, 1]])),
    ] {
        let mut v = model(4., 0.);
        v["nodes"][0][key] = val;
        assert!(parse(v).solve().is_err());
    }
    let mut v = model(1., 0.5);
    v["load_maps"][0]["temperature_k"][0][0] = json!([50., 4.]);
    assert!(parse(v).solve().is_err());
    let mut v = model(3., 0.2);
    v["load_maps"] = json!([v["load_maps"][0], v["load_maps"][0]]);
    assert!(parse(v).solve().is_err());
}

#[test]
fn load_map_respects_material_ranges_at_start_and_during_iteration() {
    let mut v = model(10., 0.1);
    v["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name":"strap end","fixed_k":4}));
    v["links"] = json!([{"name":"copper","from":"strap end","to":"B","law":{
        "kind":"solid","material":{"kind":"ofhc","rrr":100},
        "geometry":{"kind":"shape_factor","factor_m":1e-6}
    }}]);
    let e = parse(v.clone()).solve().unwrap_err().to_string();
    assert!(e.contains("B") && e.contains("range"), "{e}");
    v["load_maps"][0]["initial_w"] = json!([10., 1.]);
    let e = parse(v.clone()).solve().unwrap_err().to_string();
    assert!(e.contains("range"), "{e}");
    v["nodes"][0]["power_w"] = json!(1.);
    let s = parse(v).solve().unwrap();
    assert!(s.nodes["B"].temperature_k > 4.);
}
