//! Start with a uniform flux and two exact temperature drops. Later tests
//! require the local Robin law even if a lumped model balances all watts.
use holdmydewar::contact::Study;
use serde_json::{json, Value};

fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() < tol,
        "{actual} vs {expected} within {tol}"
    );
}

fn bar() -> Value {
    let mut spec: Value = serde_json::from_str(include_str!("../examples/contacts.json")).unwrap();
    spec["options"]["include_fields"] = true.into();
    spec
}

fn study(model: Value) -> Study {
    serde_json::from_value(model).unwrap()
}

#[test]
fn a_nonlinear_joint_resolves_reverse_flow_near_a_cold_corner() {
    // On x+y <= 1, let s=x+y. The area element after integration along
    // a line of constant s is s ds. The face is at 4+10s K, the bath at
    // 5 K, and h(T)=T. The flux changes sign at s=0.1, outside the
    // interior quadrature points of the unsplit triangle.
    let model = json!({
        "network":{"nodes":[{"name":"cold","fixed_k":4},{"name":"warm","fixed_k":14},
                             {"name":"bath","fixed_k":5}]},
        "meshes":[{"name":"block","vertices_m":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
            "tetrahedra":[[0,1,2,3]],"material":{"kind":"constant","k_w_mk":1},
            "ports":[{"node":"cold","vertices":[0,3]},{"node":"warm","vertices":[1,2]}],
            "patches":[{"kind":"surface","node":"base","triangles":[[0,1,2]]}]}],
        "contacts":[{"name":"joint","from":{"mesh":"block","patch":"base"},
            "to":{"node":"bath"},"h_w_m2k":1,
            "temperature":{"t_ref_k":1,"exponent":1,"min_k":0,"max_k":20}}],
        "options":{"max_levels":1}
    });
    let result = study(model).run().unwrap();
    let c = &result.contacts["joint"];
    // Integral from 0 to s of ((4+10s)^2-25)/2 times s ds, in W.
    let heat = |s: f64| -2.25 * s.powi(2) + (40. / 3.) * s.powi(3) + 12.5 * s.powi(4);
    close(c.heat_w, heat(1.), 1e-12);
    close(c.reverse_w, -heat(0.1), 1e-12);
    close(c.forward_w, heat(1.) - heat(0.1), 1e-12);
    close(c.minimum_flux_w_m2, -4.5, 1e-12);
    close(c.maximum_flux_w_m2, 85.5, 1e-12);
    close(result.solution.nodes["bath"].load_w, heat(1.), 1e-12);
}

#[test]
fn slab_in_series_with_a_contact_at_every_vertex() {
    // R_c=1/(h A)=5 K/W. L/(k A)=10 K/W. P=0.4 W.
    let report = study(bar()).run().unwrap();
    assert!(report.converged);
    assert_eq!(report.levels.len(), 3);
    close(report.solution.nodes["heater"].temperature_k, 10., 1e-8);
    close(report.solution.nodes["bath"].load_w, 0.4, 1e-9);
    let c = &report.contacts["joint"];
    close(c.area_m2, 0.001, 1e-15);
    close(c.heat_w, 0.4, 1e-9);
    close(c.from_mean_k, 6., 1e-8);
    close(c.to_mean_k, 4., 1e-8);
    let field = &report.fields["bar"];
    for (xyz, t) in field.mesh.vertices_m.iter().zip(&field.temperature_k) {
        close(*t, 6. + 40. * xyz[0], 1e-8);
    }
    for flux in &field.heat_flux_w_m2 {
        close(flux[0], -400., 1e-5);
        close(flux[1], 0., 1e-5);
        close(flux[2], 0., 1e-5);
    }
}

#[test]
fn two_bodies_have_separate_interface_temperatures_and_equal_opposite_heat() {
    let mut m = bar();
    let mut left = m["meshes"][0].clone();
    left["name"] = "left".into();
    left["material"]["k_w_mk"] = 20.into();
    for v in left["vertices_m"].as_array_mut().unwrap() {
        v[0] = (-v[0].as_f64().unwrap()).into();
    }
    left["ports"][0]["node"] = "bath".into();
    left["patches"][0]["triangles"] = json!([[0, 4, 6], [0, 6, 2]]);
    m["meshes"].as_array_mut().unwrap().push(left);
    m["contacts"][0]["to"] = json!({"mesh":"left","patch":"base"});
    let s = study(m).run().unwrap();
    assert!(s.converged);
    let c = &s.contacts["joint"];
    close(c.from_mean_k, 8., 2e-8);
    close(c.to_mean_k, 6., 2e-8);
    close(c.heat_w, 0.4, 1e-9);
    close(s.solution.nodes["heater"].temperature_k, 12., 2e-8);
    close(s.solution.nodes["bath"].load_w, 0.4, 1e-9);
    close(s.solution.imbalance_w, 0., 1e-10);
}

#[test]
fn a_single_solve_or_an_exhausted_budget_cannot_certify_convergence() {
    for (key, n) in [("max_levels", 1), ("max_tetrahedra", 6)] {
        let mut m = bar();
        m["options"][key] = n.into();
        let s = study(m).run().unwrap();
        assert!(!s.converged);
        assert_eq!(s.levels.len(), 1);
        assert!(s.levels[0].change.is_none());
        assert!(s.require_converged().is_err());
    }
}

#[test]
fn nonlinear_material_and_joint_have_independent_integrals() {
    let mut m = bar();
    // Integral of 2T is T². h = 40T gives P = 0.02(6²-4²) W.
    // The solid must have T(x)² = 36+400x, including new vertices.
    m["meshes"][0]["material"] =
        json!({"kind":"power","k_ref_w_mk":20.,"t_ref_k":10.,"exponent":1.});
    m["contacts"][0]["temperature"] = json!({"t_ref_k":5.,"exponent":1.,"min_k":1.,"max_k":30.});
    let r = study(m.clone()).run().unwrap();
    r.require_converged().unwrap();
    let f = &r.fields["bar"];
    for (x, &t) in f.mesh.vertices_m.iter().zip(&f.temperature_k) {
        close(t, (36. + 400. * x[0]).sqrt(), 1e-7);
    }
    close(r.contacts["joint"].heat_w, 0.4, 1e-8);
    assert!(r.levels[0].material_iterations > 1);
    m["options"]["max_material_iterations"] = 1.into();
    let e = study(m).run().unwrap_err();
    assert!(format!("{e:#}").contains("material iteration limit"));
}

#[test]
fn zero_kelvin_power_laws_preserve_equilibrium_and_signed_heat() {
    let mut m = bar();
    // U=T², so the bulk and interface resistances in U are 100 and
    // 50 K²/W. Their differential slopes both vanish at absolute zero.
    m["meshes"][0]["material"] =
        json!({"kind":"power","k_ref_w_mk":10.,"t_ref_k":5.,"exponent":1.});
    m["contacts"][0]["temperature"] = json!({"t_ref_k":5.,"exponent":1.,"min_k":0.,"max_k":30.});
    for (hot, cold) in [(0., 0.), (4., 0.), (0., 4.)] {
        m["network"]["nodes"] = json!([
            {"name":"bath","fixed_k":cold},{"name":"heater","fixed_k":hot}
        ]);
        let r = study(m.clone()).run().unwrap();
        r.require_converged().unwrap();
        let q = (hot * hot - cold * cold) / 150.;
        close(r.contacts["joint"].heat_w, q, 1e-9);
        close(r.solution.nodes["bath"].load_w, q, 1e-9);
        let f = &r.fields["bar"];
        for (x, &t) in f.mesh.vertices_m.iter().zip(&f.temperature_k) {
            close(t * t, cold * cold + q * (50. + 1000. * x[0]), 1e-7);
        }
    }
}

#[test]
fn opposing_diagonals_preserve_contact_area_and_resistance() {
    let mut m = bar();
    let mut left = m["meshes"][0].clone();
    left["name"] = "other".into();
    left["ports"][0]["node"] = "bath".into();
    for p in left["vertices_m"].as_array_mut().unwrap() {
        p[0] = (-p[0].as_f64().unwrap()).into();
        p[1] = (0.02 - p[1].as_f64().unwrap()).into();
    }
    m["meshes"].as_array_mut().unwrap().push(left);
    m["contacts"][0]["to"] = json!({"mesh":"other","patch":"base"});
    let r = study(m.clone()).run().unwrap();
    r.require_converged().unwrap();
    close(r.solution.nodes["heater"].temperature_k, 14., 1e-7);
    close(r.contacts["joint"].heat_w, 0.4, 1e-9);
    close(r.contacts["joint"].area_m2, 0.001, 1e-14);
    close(r.contacts["joint"].to_mean_k, 8., 1e-8);
    close(r.contacts["joint"].from_mean_k, 10., 1e-8);
    assert_eq!(r.levels[0].contact_triangles, 4);
    // A missing half must never be silently dropped or renormalized.
    m["meshes"][1]["patches"][0]["triangles"]
        .as_array_mut()
        .unwrap()
        .pop();
    let err = study(m).run().unwrap_err();
    assert!(format!("{err:#}").contains("coverage"));
}

#[test]
fn two_separate_heat_paths_couple_through_a_finite_cooler() {
    let mut m = bar();
    let mut part = m["meshes"][0].clone();
    part["name"] = "leg".into();
    part["ports"][0]["node"] = "payload".into();
    let mut contact = m["contacts"][0].clone();
    contact["name"] = "foot".into();
    contact["from"]["mesh"] = "leg".into();
    contact["to"]["node"] = "plate".into();
    m["meshes"].as_array_mut().unwrap().push(part);
    m["contacts"].as_array_mut().unwrap().push(contact);
    m["network"] = json!({
        "nodes":[{"name":"heater","power_w":0.4,"initial_k":12.},
            {"name":"payload","power_w":0.2,"initial_k":9.},
            {"name":"plate","initial_k":6.},
            {"name":"bath","initial_k":5.,"cooler":[[4.,0.],[6.,2.]]}],
        "links":[{"name":"strap","from":"plate","to":"bath","law":{"kind":"conductance","w_per_k":0.2}}]
    });
    let r = study(m).run().unwrap();
    r.require_converged().unwrap();
    for (name, t) in [
        ("bath", 4.6),
        ("plate", 5.6),
        ("heater", 10.6),
        ("payload", 8.6),
    ] {
        close(r.solution.nodes[name].temperature_k, t, 1e-7);
    }
    close(r.contacts["joint"].heat_w, 0.4, 1e-9);
    close(r.contacts["foot"].heat_w, 0.2, 1e-9);
    close(r.solution.nodes["bath"].removed_w, 0.6, 1e-9);
}

#[test]
fn two_floating_solids_with_distributed_fluxes_can_reverse_their_heat_flow() {
    let mut m = bar();
    let top = &mut m["meshes"][0];
    top["ports"] = json!([]);
    top["patches"].as_array_mut().unwrap().push(json!({
        "node":"heater","kind":"surface","triangles":[[1,3,7],[1,5,7]]
    }));
    let mut left = top.clone();
    left["name"] = "left".into();
    left["patches"][1]["node"] = "bath".into();
    for p in left["vertices_m"].as_array_mut().unwrap() {
        p[0] = (-p[0].as_f64().unwrap()).into();
    }
    m["meshes"].as_array_mut().unwrap().push(left);
    m["contacts"][0]["to"] = json!({"mesh":"left","patch":"base"});
    for power in [-0.1, 0.0, 0.1] {
        m["network"]["nodes"][1]["power_w"] = power.into();
        let r = study(m.clone()).run().unwrap();
        r.require_converged().unwrap();
        close(
            r.solution.nodes["heater"].temperature_k,
            4. + power * 25.,
            1e-7,
        );
        let joint = &r.contacts["joint"];
        close(joint.heat_w, power, 1e-9);
        close(joint.forward_w, power.max(0.), 1e-9);
        close(joint.reverse_w, (-power).max(0.), 1e-9);
        close(joint.from_mean_k - joint.to_mean_k, power * 5., 1e-7);
    }
}

#[test]
fn partial_volume_heat_keeps_its_power_and_centroid() {
    let mut m = bar();
    let mesh = &mut m["meshes"][0];
    // These two elements have centroid x=0.075 m. The reaction at the
    // far end follows by testing the weak equation with x and with 1.
    mesh["patches"].as_array_mut().unwrap().push(json!({
        "node":"volume","kind":"volume","elements":[0,1]
    }));
    m["network"]["nodes"] = json!([
        {"name":"bath","fixed_k":4.},{"name":"heater","fixed_k":4.},
        {"name":"volume","initial_k":4.1,"power_w":0.003}
    ]);
    m["options"]["temperature_tolerance_k"] = 0.1.into();
    m["options"]["heat_tolerance_w"] = 0.001.into();
    let r = study(m).run().unwrap();
    r.require_converged().unwrap();
    // From the source to the right end is 2.5 K/W. Total end-end R=15 K/W.
    close(r.contacts["joint"].heat_w, 0.003 * 2.5 / 15., 1e-9);
    close(r.solution.nodes["heater"].load_w, 0.0025, 1e-9);
    assert!(r.parts["bar"].maximum_k > 4.);
}

#[test]
fn inputs_fail_before_reporting_a_plausible_but_unphysical_result() {
    for (key, value) in [
        ("temperature_tolerance_k", json!(0.)),
        ("heat_tolerance_w", json!(-1.)),
        ("relative_heat_tolerance", json!(-0.1)),
        ("required_passes", json!(0)),
        ("max_levels", json!(0)),
        ("max_tetrahedra", json!(1)),
        ("max_material_iterations", json!(0)),
    ] {
        let mut spec = bar();
        spec["options"][key] = value;
        assert!(study(spec).run().is_err(), "{key}");
    }
    let assert_invalid = |model: Value, text: &str| {
        let e = study(model).run().unwrap_err();
        assert!(format!("{e:#}").contains(text), "{e:#}");
    };
    let mut spec = bar();
    spec["contacts"][0]["h_w_m2k"] = 0.into();
    assert_invalid(spec, "h_w_m2k");
    let mut spec = bar();
    spec["contacts"][0]["from"]["mesh"] = "absent".into();
    assert_invalid(spec, "unknown contact mesh");
    let mut spec = bar();
    spec["contacts"][0]["to"] = json!({"node":"absent"});
    assert_invalid(spec, "unknown network terminal");
    let mut spec = bar();
    spec["meshes"][0]["patches"][0] = json!({"node":"base","kind":"volume"});
    assert_invalid(spec, "surface patch");
    let mut spec = bar();
    let mut second = spec["contacts"][0].clone();
    second["name"] = "twice".into();
    spec["contacts"].as_array_mut().unwrap().push(second);
    assert_invalid(spec, "repeated contact surface");
    let mut spec = bar();
    spec["meshes"][0]["patches"][0]["triangles"][0] = json!([0, 1, 7]);
    assert_invalid(spec, "exterior");
    let mut spec = bar();
    spec["meshes"][0]["max_iterations"] = 1.into();
    assert_invalid(spec, "converge");
}

#[test]
fn steep_differential_laws_converge_without_extrapolating_a_frozen_trial() {
    for exponent in 1..=4 {
        for h in [0.1, 10., 100., 1e3] {
            let mut m = bar();
            m["contacts"][0]["h_w_m2k"] = h.into();
            m["contacts"][0]["temperature"] = json!({
                "exponent":exponent,"t_ref_k":4.,"min_k":1.,"max_k":300.
            });
            let r = study(m).run().unwrap();
            r.require_converged().unwrap();
            let p = (exponent + 1) as f64;
            let exact = 4. * (1. + 0.4 * p / (0.001 * h * 4.)).powf(1. / p);
            close(r.contacts["joint"].from_mean_k, exact, 1e-7);
            close(r.solution.nodes["heater"].temperature_k, exact + 4., 1e-7);
            close(r.contacts["joint"].heat_w, 0.4, 5e-9);
        }
    }
    let mut m = bar();
    m["contacts"][0]["temperature"] = json!({
        "exponent":3.,"t_ref_k":4.,"min_k":1.,"max_k":4.1
    });
    let e = study(m).run().unwrap_err();
    assert!(format!("{e:#}").contains("range"));
}

#[test]
fn a_weak_joint_does_not_disappear_beside_a_stiff_solid() {
    let mut m = bar();
    m["meshes"][0]["material"]["k_w_mk"] = 1e6.into();
    m["contacts"][0]["h_w_m2k"] = 100.into();
    let r = study(m).run().unwrap();
    r.require_converged().unwrap();
    close(r.solution.nodes["heater"].temperature_k, 8.00004, 1e-8);
    close(r.contacts["joint"].heat_w, 0.4, 1e-9);
}
