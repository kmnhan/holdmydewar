//! Start with one heated part attached to an isothermal bath.
use holdmydewar::sweep::{Outcome, Sweep};
use serde_json::{json, Value};

fn model() -> Value {
    json!({
        "network":{
            "nodes":[{"name":"sink","fixed_k":4},{"name":"load","initial_k":8}],
            "links":[{"name":"joint","from":"load","to":"sink","law":{"kind":"conductance","w_per_k":0.01}}]
        },
        "axes":[
            {"name":"Q","path":["nodes","load","power_w"],"values":[0.0,0.005,0.1]},
            {"name":"G","path":["links","joint","law","w_per_k"],"values":[0.05,0.01,0.002]}
        ]
    })
}

fn scan(v: Value) -> Sweep {
    serde_json::from_value(v).unwrap()
}

#[test]
fn every_temperature_and_power_matches_the_closed_form() {
    let report = scan(model()).run().unwrap();
    assert_eq!((report.solved, report.failed), (9, 0));
    let baseline = report.nominal.solution().unwrap();
    assert_eq!(baseline.nodes["load"].temperature_k, 4.);
    for (i, case) in report.cases.iter().enumerate() {
        let q = [0., 0.005, 0.1][i / 3];
        let g = [0.05, 0.01, 0.002][i % 3];
        assert_eq!(case.index, i);
        assert_eq!(case.inputs["Q"].as_f64(), Some(q));
        assert_eq!(case.inputs["G"].as_f64(), Some(g));
        let s = case.outcome.solution().unwrap();
        assert!((s.nodes["load"].temperature_k - 4. - q / g).abs() < 1e-11);
        assert!((s.nodes["sink"].removed_w - q).abs() < 1e-13);
    }
}

#[test]
fn invalid_links_and_overloads_do_not_hide_other_rows() {
    let mut grid = model();
    grid["axes"][1]["values"] = json!([0.02, -1., 0.01]);
    let r = scan(grid).run().unwrap();
    assert_eq!((r.solved, r.failed), (6, 3));
    for row in r.cases {
        assert_eq!(row.outcome.solution().is_none(), row.index % 3 == 1);
    }
    let net = json!({
        "network":{
           "nodes":[{"name":"a","power_w":2.0},{"name":"b","power_w":4.0}],
           "load_maps":[{"nodes":["a","b"],"first_w":[0.,10.],"second_w":[0.,1.],
              "temperature_k":[[[25.,2.],[26.,4.]],[[30.,2.1],[31.,4.1]]]}]
        },
        "axes":[{"name":"heater","path":["nodes",1,"power_w"],"values":[0.,1.2,0.5,1.]}]
    });
    let report = scan(net).run().unwrap();
    assert!(report.nominal.solution().is_none());
    assert_eq!((report.solved, report.failed), (3, 1));
    for (i, row) in report.cases.iter().enumerate() {
        match &row.outcome {
            Outcome::Failed { error } => {
                assert_eq!(i, 1);
                assert!(error.contains("load"));
            }
            Outcome::Solved { solution: s } => {
                let q = row.inputs["heater"].as_f64().unwrap();
                assert!((s.nodes["a"].temperature_k - (26. + q)).abs() < 1e-12);
                assert!((s.nodes["b"].temperature_k - (2.02 + 2. * q)).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn reject_missing_ambiguous_and_aliased_targets() {
    for bad in [
        json!([]),
        json!(["nodes", "ghost", "power_w"]),
        json!(["nodes", "load", "name"]),
        json!(["nodes", 1000, "power_w"]),
        json!(["links", "joint", "law", "w_per_k"]),
        json!(["links", 0, "law", "w_per_k"]),
    ] {
        let mut v = model();
        v["axes"][0]["path"] = bad;
        assert!(scan(v).run().is_err());
    }
    let mut ambiguous = model();
    ambiguous["network"]["nodes"][0]["name"] = json!("load");
    assert!(scan(ambiguous).run().is_err());
    for bad in [
        json!([]),
        json!([{"name":"","path":["nodes",1,"power_w"],"values":[0.]}]),
        json!([{"name":"heater","path":["nodes",1,"power_w"],"values":[]}]),
    ] {
        let mut v = model();
        v["axes"] = bad;
        assert!(scan(v).run().is_err());
    }
}

#[test]
fn repeated_rows_match_fresh_solves_across_failures_and_domain_changes() {
    let mut input = model();
    input["network"]["links"][0]["law"] = json!({
        "kind":"power_contact","g_ref_w_per_k":0.1,"force_ratio":1.,
        "temperature":{"min_k":1.,"max_k":10.,"t_ref_k":4.,"exponent":0.}
    });
    input["axes"] = json!([
        {"name":"heat","path":["nodes","load","power_w"],"values":[0.,0.3,0.8]},
        {"name":"ratio","path":["links","joint","law","force_ratio"],"values":[1.,-1.,2.]},
        {"name":"ceiling","path":["links",0,"law","temperature","max_k"],
         "values":[10.,5.,15.,10.,8.,10.]}
    ]);
    for workers in [1, 4] {
        let r = rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| scan(input.clone()).run().unwrap());
        assert!(r.solved > 0 && r.failed > 0);
        for row in r.cases {
            let mut n = input["network"].clone();
            n["nodes"][1]["power_w"] = row.inputs["heat"].clone().into();
            n["links"][0]["law"]["force_ratio"] = row.inputs["ratio"].clone().into();
            n["links"][0]["law"]["temperature"]["max_k"] = row.inputs["ceiling"].clone().into();
            let fresh = serde_json::from_value::<holdmydewar::Network>(n)
                .unwrap()
                .solve();
            match (row.outcome, fresh) {
                (Outcome::Solved { solution }, Ok(reference)) => {
                    assert_eq!(
                        serde_json::to_value(solution).unwrap(),
                        serde_json::to_value(reference).unwrap()
                    );
                }
                (Outcome::Failed { error }, Err(e)) => assert_eq!(error, format!("{e:#}")),
                _ => panic!("row {} differs from a fresh solve", row.index),
            }
        }
    }
}

#[test]
fn a_changed_heat_path_and_invalid_nominal_input_do_not_poison_other_cases() {
    for initial in [-1., 0., 0.1] {
        let mut v = model();
        v["network"]["links"][0]["law"]["w_per_k"] = json!(initial);
        v["axes"][1]["values"] = json!([0., 0.1, 0., 0.2, -1., 0.1, 0., 0.2]);
        let r = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(|| scan(v).run().unwrap());
        assert_eq!(r.nominal.solution().is_some(), initial > 0.);
        assert_eq!((r.solved, r.failed), (12, 12));
        for row in r.cases {
            let g = row.inputs["G"].as_f64().unwrap();
            let q = row.inputs["Q"].as_f64().unwrap();
            match row.outcome {
                Outcome::Failed { error } if g == 0. => assert!(error.contains("no thermal path")),
                Outcome::Failed { error } => assert!(g < 0. && error.contains("conductance")),
                Outcome::Solved { solution } => {
                    assert!(g > 0.);
                    assert!((solution.nodes["load"].temperature_k - (4. + q / g)).abs() < 1e-12);
                }
            }
        }
    }
}

#[test]
fn all_example_combinations_are_reproducible_across_threads() {
    let s = Sweep {
        network: serde_json::from_str(include_str!("../examples/base_temperatures.json")).unwrap(),
        axes: serde_json::from_str(include_str!("../examples/operating_range.json")).unwrap(),
    };
    let run = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| s.run().unwrap())
    };
    let r = run(1);
    assert_eq!((r.solved, r.failed), (81, 0));
    assert_eq!(
        serde_json::to_value(&r.nominal).unwrap(),
        serde_json::to_value(&r.cases[40].outcome).unwrap()
    );
    assert_eq!(
        serde_json::to_vec(&r).unwrap(),
        serde_json::to_vec(&run(4)).unwrap()
    );
}
