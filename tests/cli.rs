//! End-to-end checks against the same files that ship as examples.
use serde_json::{json, Value};
use std::{
    io::Write,
    process::{Command, Output, Stdio},
};
fn run(args: &[&str], stdin: &[u8]) -> Output {
    let mut p = Command::new(env!("CARGO_BIN_EXE_holdmydewar"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(args)
        .env("RAYON_NUM_THREADS", "2")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    if !stdin.is_empty() {
        p.stdin.take().unwrap().write_all(stdin).unwrap();
    }
    p.wait_with_output().unwrap()
}
fn good(args: &[&str], v: Option<Value>) -> Value {
    let r = run(
        args,
        &v.map(|x| serde_json::to_vec(&x).unwrap())
            .unwrap_or_default(),
    );
    assert!(
        r.status.success(),
        "{:?}: {}",
        args,
        String::from_utf8_lossy(&r.stderr)
    );
    assert!(r.stderr.is_empty());
    serde_json::from_slice(&r.stdout).unwrap()
}

#[test]
fn empty_load_axes_return_an_input_error() {
    let mut model: Value =
        serde_json::from_str(include_str!("../examples/base_temperatures.json")).unwrap();
    for field in ["first_w", "second_w"] {
        let original = model["load_maps"][0][field].take();
        model["load_maps"][0][field] = json!([]);
        let output = run(&["solve"], &serde_json::to_vec(&model).unwrap());
        let error = String::from_utf8(output.stderr).unwrap();
        assert_eq!(output.status.code(), Some(1), "{error}");
        assert!(output.stdout.is_empty());
        assert!(
            error.contains("load map") && error.contains("axis"),
            "{error}"
        );
        model["load_maps"][0][field] = original;
    }
}

#[test]
fn version_matches_the_release() {
    for flag in ["--version", "-V"] {
        let output = run(&[flag], &[]);
        assert!(output.status.success());
        assert!(output.stderr.is_empty());
        assert_eq!(
            String::from_utf8(output.stdout).unwrap().trim(),
            concat!("holdmydewar ", env!("CARGO_PKG_VERSION"))
        );
    }
    assert!(!run(&["--version", "extra"], &[]).status.success());
}

#[test]
fn help_identifies_the_installed_command() {
    let help = run(&["--help"], &[]);
    assert!(help.status.success());
    assert!(help.stderr.is_empty());
    let text = String::from_utf8(help.stdout).unwrap();
    assert!(text.contains("I can get another kelvin out of this."));
    assert!(text.contains("Usage: holdmydewar COMMAND [FILE|-]"));
    assert!(text.contains("holdmydewar solve examples/conduction.json"));
}

#[test]
fn conductivity_and_integrated_curves_use_the_requested_reference() {
    // k(T) = 2T. Query in display order, including the low side of the anchor.
    let mut query = json!({
        "material":{"kind":"power","k_ref_w_mk":2,"t_ref_k":1,"exponent":1},
        "temperatures_k":[12,5,8,12],"reference_k":8
    });
    let values = good(&["material"], Some(query.clone()));
    for (i, t) in [12., 5., 8., 12.].into_iter().enumerate() {
        assert_eq!(values[i]["temperature_k"], t);
        assert_eq!(values[i]["k_w_mk"], 2. * t);
        assert!((values[i]["integral_w_m"].as_f64().unwrap() - (t * t - 64.)).abs() < 1e-12);
    }
    query.as_object_mut().unwrap().remove("reference_k");
    let values = good(&["material"], Some(query));
    assert_eq!(values[0]["integral_w_m"], 0.);
    assert!((values[1]["integral_w_m"].as_f64().unwrap() + 119.).abs() < 1e-12);
}
#[test]
fn solve_batch_and_cooldown() {
    let single = good(&["solve", "examples/cryostat.json"], None);
    let nets: Vec<Value> = ["cryostat", "enclosure"]
        .map(|s| {
            serde_json::from_slice(&std::fs::read(format!("examples/{s}.json")).unwrap()).unwrap()
        })
        .to_vec();
    let many = good(&["batch", "-"], Some(json!(nets)));
    assert_eq!(single, many[0]);
    assert!(single["nodes"]["stage"]["temperature_k"].as_f64().unwrap() < 5.);
    assert!(many[1]["nodes"]["mass"]["load_w"].as_f64().unwrap() > 0.);
    let cooldown = good(&["transient", "examples/cooldown.json"], None);
    let last = &cooldown[29];
    assert_eq!(last["time_s"], 60.);
    assert!(last["nodes"]["block"]["temperature_k"].as_f64().unwrap() < 5.);
}
#[test]
fn inspect_sampling_windows_and_reuse_world_coordinates() {
    let found = good(&["windows", "examples/aperture.json"], None);
    assert_eq!(found.as_array().unwrap().len(), 2);
    assert_eq!(found[0]["kind"], "panel_hole");
    assert_eq!(found[0]["node"], "screen");
    assert_eq!(found[1]["surface_index"], 3);
    assert_eq!(found[1]["window"]["center_m"], json!([0.006, 0., 0.15]));
    let mut trace: Value = serde_json::from_str(include_str!("../examples/pinhole.json")).unwrap();
    let mut exchange = trace.clone();
    exchange.as_object_mut().unwrap().remove("probe");
    exchange["surfaces"][0]["geometry"]["boundary"] = json!({"kind":"disk","radius_m":0.03});
    let windows = good(&["windows", "-"], Some(exchange));
    assert_eq!(windows[0]["surface_index"], 0);
    assert_eq!(windows[0]["window"]["shape"]["radius_m"], 0.001);
    trace["aperture_sampling"] = json!({"automatic":false,"windows":[windows[0]["window"]]});
    let manual = good(&["windows"], Some(trace.clone()));
    assert_eq!(manual[0]["kind"], "manual");
    assert!(manual[0]["node"].is_null() && manual[0]["surface_index"].is_null());
    let t = good(&["trace"], Some(trace.clone()));
    assert!((t["net_absorbed_w"].as_f64().unwrap() - 5.396425372e-9).abs() < 1e-15);
    trace["aperture_sampling"]["max_guided_legs"] = json!(0);
    assert_eq!(good(&["windows"], Some(trace)), json!([]));
}

#[test]
fn mesh_and_ray_outputs_plug_into_networks() {
    let part = good(&["reduce", "examples/bar.json"], None);
    let net = json!({"nodes":[{"name":"cold","fixed_k":4},{"name":"warm","fixed_k":44}],"solids":[part["solid"]]});
    let s = good(&["solve"], Some(net));
    assert!((s["nodes"]["cold"]["load_w"].as_f64().unwrap() - 4.).abs() < 1e-10);
    let mut scene: Value = serde_json::from_str(include_str!("../examples/aperture.json")).unwrap();
    scene["rays"] = json!(8192);
    let trace = good(&["trace"], Some(scene));
    let net = json!({"nodes":[{"name":"sensor","fixed_k":12},{"name":"screen","fixed_k":50},{"name":"stop","fixed_k":77},{"name":"room","fixed_k":295}],"links":trace["links"]});
    let s = good(&["solve"], Some(net));
    assert!(
        (s["nodes"]["sensor"]["load_w"].as_f64().unwrap()
            - trace["net_absorbed_w"].as_f64().unwrap())
        .abs()
            < 1e-14
    );
}
#[test]
fn invalid_input_has_no_stdout_and_gives_context() {
    for (args, stdin, key) in [
        (vec!["bogus"], "", "unknown command"),
        (vec!["solve"], "not JSON", "invalid input"),
        (
            vec!["material"],
            r#"{"material":{"kind":"ofhc","rrr":50},"temperatures_k":[]}"#,
            "temperatures_k",
        ),
        (
            vec!["material"],
            r#"{"material":{"kind":"ofhc","rrr":50},"temperatures_k":[4,3]}"#,
            "outside conductivity range",
        ),
        (
            vec!["batch"],
            r#"[{"nodes":[{"name":"ok","fixed_k":4}]},{"nodes":[]}]"#,
            "case 1",
        ),
        (vec!["solve", "examples/missing.json"], "", "missing.json"),
    ] {
        let out = run(&args, stdin.as_bytes());
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains(key));
    }
}

#[test]
fn contacts_report_spatial_limits_even_after_a_balanced_network_solve() {
    let r = good(&["contacts", "examples/contacts.json"], None);
    assert_eq!(r["converged"], true);
    assert!(r.get("fields").is_none());
    assert_eq!(r["levels"][2]["refinement"], "uniform");
    let mut study: Value = serde_json::from_str(include_str!("../examples/contacts.json")).unwrap();
    study["options"]["max_levels"] = 2.into();
    let result = run(&["contacts"], &serde_json::to_vec(&study).unwrap());
    assert_eq!(result.status.code(), Some(2));
    let r: Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(r["converged"], false);
    assert_eq!(r["stop_reason"], "max_levels");
    assert!(r["solution"]["max_residual_w"].as_f64().unwrap() < 1e-11);
    assert!(String::from_utf8_lossy(&result.stderr).contains("budget"));
    study["options"]["bogus"] = 0.into();
    let result = run(&["contacts"], &serde_json::to_vec(&study).unwrap());
    assert_eq!(result.status.code(), Some(1));
    assert!(result.stdout.is_empty());
}
