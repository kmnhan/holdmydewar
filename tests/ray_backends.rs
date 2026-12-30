//! Compare complete seeded reports through the CLI so the backend selection and
//! Rayon pool are isolated per invocation.
use serde_json::{json, Value};
use std::io::Write;
use std::process::{Command, Output, Stdio};

const PLATES: &[u8] = include_bytes!("../examples/square_plates.json");

fn run(command: &str, input: &[u8], backend: Option<&str>, threads: usize) -> Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_holdmydewar"));
    cmd.env_remove("HOLDMYDEWAR_RAY_BACKEND");
    if let Some(choice) = backend {
        cmd.env("HOLDMYDEWAR_RAY_BACKEND", choice);
    }
    let mut child = cmd
        .args([command, "-"])
        .env("RAYON_NUM_THREADS", threads.to_string())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(input).unwrap();
    child.wait_with_output().unwrap()
}

fn report(command: &str, input: &[u8], backend: Option<&str>, threads: usize) -> Vec<u8> {
    let out = run(command, input, backend, threads);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        out.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

fn compare(command: &str, input: &[u8]) -> Value {
    let expected = report(command, input, Some("rust"), 1);
    assert!(
        report(command, input, None, 4) == expected,
        "default {command} report differs from Rust"
    );
    #[cfg(feature = "embree")]
    for workers in [1, 4] {
        assert!(
            report(command, input, Some("embree"), workers) == expected,
            "Embree {command} report with {workers} workers differs from Rust"
        );
    }
    serde_json::from_slice(&expected).unwrap()
}

#[test]
fn triangle_reports_are_identical_for_each_backend_and_worker_count() {
    compare("trace", PLATES);
    // A cold triangle and the two sides of a reflective square. Include
    // indirect paths and the reverse launches in the exchange calculation.
    let mut model: Value = serde_json::from_slice(PLATES).unwrap();
    model["rays"] = json!(8192);
    model["surfaces"][0]["emissivity"] = json!(0.4);
    model["surfaces"][0]["specular"] = json!(0.3);
    model["surfaces"].as_array_mut().unwrap().push(json!({
        "node":"reflector", "temperature_k":70., "emissivity":0.2, "specular":0.5,
        "geometry":{"kind":"triangles","vertices_m":[
            [[-0.05,-0.05,0.04],[0.05,-0.05,0.04],[0.,0.05,0.04]]
        ]}
    }));
    compare("trace", &serde_json::to_vec(&model).unwrap());
    model.as_object_mut().unwrap().remove("probe");
    compare("exchange", &serde_json::to_vec(&model).unwrap());
}

#[test]
fn local_temperatures_and_reused_radiation_match() {
    // An isolated flat patch uses quadrature. Add an offset screen that
    // reflects rays onto the mesh and produces a nonuniform temperature field.
    let mut batch: Value =
        serde_json::from_str(include_str!("../examples/coupled_batch.json")).unwrap();
    let study = &mut batch["study"];
    study["network"]["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name": "screen", "fixed_k": 65.0}));
    study["radiation"]["bodies"] = json!([{
        "node": "screen", "emissivity": 0.7, "specular": 0.3,
        "geometry": {"kind": "panel", "center_m": [0.104, 0.007, 0.014], "normal": [-1, 0, 0],
            "boundary": {"kind": "rectangle", "width_m": 0.012, "height_m": 0.012}}
    }]);
    study["radiation"]["sampling"] = json!({"rays": 4096, "max_rays": 4096, "batches": 4});
    study["options"] = json!({
        "temperature_tolerance_k": 0.5, "heat_tolerance_w": 0.01,
        "required_passes": 1, "max_levels": 2, "include_fields": true
    });
    let result = compare("coupled", &serde_json::to_vec(study).unwrap());
    assert_eq!(result["radiation"]["method"], "rays");
    assert!(result["radiation"]["pairs"]
        .as_array()
        .unwrap()
        .iter()
        .any(
            |pair| pair["to"] == "bar.exposed" && pair["positive_histories"].as_u64().unwrap() > 0
        ));
    compare("coupled-batch", &serde_json::to_vec(&batch).unwrap());
}

#[test]
fn invalid_backend_does_not_silently_select_a_different_one() {
    let out = run("trace", PLATES, Some("unavailable"), 1);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("HOLDMYDEWAR_RAY_BACKEND"));
}

#[cfg(not(feature = "embree"))]
#[test]
fn explicit_embree_requires_a_build_with_the_feature() {
    let out = run("trace", PLATES, Some("embree"), 1);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("Embree"));
}
