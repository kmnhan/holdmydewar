use holdmydewar::rays::{Trace, TraceResult};
use holdmydewar::{Network, Node, SIGMA};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn experiment(surfaces: Value) -> Value {
    json!({
        "rays":65536,"seed":9001,
        "probe":{"node":"sample","center_m":[0,0,0],"normal":[0,0,1],
            "shape":{"kind":"disk","radius_m":0.01},"temperature_k":4.0,"absorptance":0.2},
        "environment":{"node":"room","temperature_k":300.0},
        "surfaces":surfaces
    })
}

fn run(v: Value) -> TraceResult {
    serde_json::from_value::<Trace>(v).unwrap().run().unwrap()
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b}, tolerance {tol}");
}

#[test]
fn unobstructed_black_hemisphere_recovers_stefan_boltzmann() {
    let r = run(experiment(json!([])));
    close(
        r.incident_w,
        PI * 0.01_f64.powi(2) * SIGMA * 300f64.powi(4),
        1e-14,
    );
    close(r.sources["room"].view_factor, 1., 1e-14);
    close(r.mean_hits, 0., 0.);
    close(r.incident_se_w, 0., 1e-14);
    let net = Network {
        nodes: vec![Node::fixed("sample", 4.), Node::fixed("room", 300.)],
        links: r.links,
        ..Default::default()
    };
    close(
        net.solve().unwrap().nodes["sample"].load_w,
        r.net_absorbed_w,
        1e-14,
    );
}

#[test]
fn finite_parallel_disks_and_complementary_aperture() {
    // Equal radii, separation one radius. F = (3 - sqrt(5))/2.
    let shape = json!({"kind":"disk","radius_m":0.01});
    let mut plate = json!({"node":"shield","temperature_k":0.,"emissivity":1.,
        "geometry":{"kind":"panel","center_m":[0,0,0.01],"normal":[0,0,-1],"boundary":shape}});
    let disk = run(experiment(json!([plate])));
    let f = 0.5 * (3. - 5f64.sqrt());
    let observed = &disk.sources["shield"];
    close(observed.view_factor, f, 5. * (f * (1. - f) / 65536.).sqrt());
    close(observed.weight, observed.view_factor, 1e-14);
    plate["geometry"]["boundary"] = Value::Null;
    plate["geometry"]["holes"] = json!([{"offset_m":[0.,0.],"shape":shape}]);
    let hole = run(experiment(json!([plate])));
    close(
        hole.sources["room"].view_factor,
        observed.view_factor,
        1e-14,
    );
    close(
        hole.sources["room"].weight_se,
        (f * (1. - f) / 65536.).sqrt(),
        2e-5,
    );
    close(
        hole.incident_w,
        PI * 1e-4 * SIGMA * 300f64.powi(4) * f,
        5. * hole.incident_se_w,
    );
}

#[test]
fn square_probe_and_offset_stops_match_independent_area_integrals() {
    // With source (x,y) in [-4,4]² mm the first 12 mm square stop projects
    // to [-12-x,12-x] × [-12-y,12-y] at z=40. Its intersection with the
    // offset second stop is [0,12-x] × [-5,12-y]. Average the parallel-plane
    // kernel h² / (π (h² + (u-x)² + (v-y)²)²) over the probe and integrate
    // over that intersection. Independent Gauss-Legendre orders 12 and 22
    // agree to 14 digits. No ray intersections enter the reference value.
    let panel = |h: f64, side: f64, offset: [f64; 2]| {
        json!({"node":"shield","temperature_k":0.,"emissivity":1.,
            "geometry":{"kind":"panel","center_m":[0,0,h],"normal":[0,0,1],
                "x_axis":[1,0,0],"holes":[{"offset_m":offset,
                    "shape":{"kind":"rectangle","width_m":side,"height_m":side}}]}})
    };
    let mut bench = experiment(json!([
        panel(0.020, 0.012, [0., 0.]),
        panel(0.040, 0.024, [0.012, 0.007])
    ]));
    bench["probe"]["shape"] = json!({"kind":"rectangle","width_m":0.008,"height_m":0.008});
    let result = run(bench);
    let f: f64 = 0.0354012577588533;
    let room = &result.sources["room"];
    assert!(room.view_factor_se < (f * (1. - f) / result.rays as f64).sqrt());
    close(room.view_factor, f, 5. * room.view_factor_se);
    close(result.reflected_w, 0., 0.);

    // In the example the upstream round opening passes every direct ray
    // to the offset disk. Use the same kernel with polar disk coordinates.
    let result = run(serde_json::from_str(include_str!("../examples/aperture.json")).unwrap());
    let f: f64 = 0.0098608948400924;
    let room = &result.sources["room"];
    assert!(room.view_factor_se < (f * (1. - f) / result.rays as f64).sqrt());
    close(room.view_factor, f, 5. * room.view_factor_se);
}

#[test]
fn finite_cylinder_matches_missing_end_disks() {
    let tube = json!({"node":"tube","temperature_k":5.,"emissivity":1.,
        "geometry":{"kind":"cylinder","center_m":[0,0,0.005],"axis":[0,0,1],"radius_m":0.01,"length_m":0.01}});
    let r = run(experiment(json!([tube])));
    close(r.sources["room"].view_factor, (3. - 5f64.sqrt()) / 2., 0.01);
    close(
        r.sources["tube"].weight + r.sources["room"].weight,
        1.,
        1e-14,
    );
}

#[test]
fn multibounce_equilibrium_and_truncation_are_explicit() {
    let surface = json!({"node":"sphere","temperature_k":4.,"emissivity":0.4,"specular":0.6,
        "geometry":{"kind":"sphere","center_m":[0,0,0],"radius_m":0.1}});
    let mut scene = experiment(json!([surface]));
    scene["rays"] = json!(4096);
    scene["max_bounces"] = json!(1);
    let r = run(scene.clone());
    close(r.unresolved_weight, 0.6, 1e-12);
    close(r.sources["sphere"].weight, 0.4, 1e-12);
    scene["max_bounces"] = json!(128);
    let r = run(scene);
    close(r.net_absorbed_w, 0., 1e-18);
    close(r.net_absorbed_se_w, 0., 0.);
    close(
        r.sources.values().map(|v| v.weight).sum::<f64>() + r.unresolved_weight,
        1.,
        1e-12,
    );
    assert!(r.unresolved_weight < 1e-7 && r.mean_hits > 1. && r.reflected_w > 0.);
}

#[test]
fn mirror_and_diffuse_paths_have_the_right_one_bounce_weight() {
    for specular in [1., 0., 0.3] {
        let plate = json!({"node":"mirror","temperature_k":0.,"emissivity":0.25,"specular":specular,
            "geometry":{"kind":"panel","center_m":[0,0,1],"normal":[0,0,1]}});
        let mut scene = experiment(json!([plate]));
        scene["probe"]["shape"]["radius_m"] = json!(1e-6);
        let r = run(scene);
        close(r.sources["mirror"].weight, 0.25, 1e-14);
        close(r.sources["room"].weight, 0.75, 1e-14);
        close(r.direct_w, 0., 1e-20);
        close(r.incident_w, r.reflected_w, 1e-20);
    }
}

#[test]
fn translated_stl_and_bvh_match_a_finite_rectangle() {
    let mut plate = json!({"node":"shield","temperature_k":40.,"emissivity":1.,
        "geometry":{"kind":"panel","center_m":[0,0,0.02],"normal":[0,0,-1],
            "boundary":{"kind":"rectangle","width_m":0.04,"height_m":0.04}}});
    let panel = run(experiment(json!([plate])));
    // 8 triangles require the BVH to split. Check both ASCII STL (mm)
    // and unindexed triangles (m), with identical random rays.
    let mut triangles = vec![];
    let mut stl = String::from("solid test\n");
    for i in [-20, 0] {
        for j in [-20, 0] {
            for tri in [
                [[i, j], [i + 20, j], [i + 20, j + 20]],
                [[i, j], [i + 20, j + 20], [i, j + 20]],
            ] {
                stl.push_str("facet normal 0 0 1\nouter loop\n");
                for [x, y] in tri {
                    stl.push_str(&format!("vertex {x} {y} 0\n"));
                }
                stl.push_str("endloop\nendfacet\n");
                triangles.push(tri.map(|[x, y]| [x as f64 / 1000., y as f64 / 1000., 0.02]));
            }
        }
    }
    stl.push_str("endsolid test\n");
    plate["geometry"] = json!({"kind":"triangles","vertices_m":triangles});
    let mesh = run(experiment(json!([plate])));
    close(panel.incident_w, mesh.incident_w, 0.);
    let dir = std::env::temp_dir().join(format!("holdmydewar-stl-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("plate.stl"), stl).unwrap();
    plate["geometry"] =
        json!({"kind":"stl","path":"plate.stl","scale_m":0.001,"translation_m":[0,0,0.02]});
    let input: Trace = serde_json::from_value(experiment(json!([plate]))).unwrap();
    let result = input.run_in(&dir);
    std::fs::remove_file(dir.join("plate.stl")).unwrap();
    std::fs::remove_dir(dir).unwrap();
    close(panel.incident_w, result.unwrap().incident_w, 0.);
}

#[test]
fn slit_baffle_blocks_room_and_preserves_energy_with_mixed_reflections() {
    let surface = json!({"node":"shield","temperature_k":70.,"emissivity":0.3,"specular":0.4,
        "geometry":{"kind":"panel","center_m":[0,0,0.03],"normal":[0,0,-1],"x_axis":[1,0,0],
            "holes":[{"offset_m":[0.001,0.],"shape":{"kind":"rectangle","width_m":0.02,"height_m":0.005}}]}});
    let mut baffle = surface.clone();
    baffle["node"] = json!("cold");
    baffle["temperature_k"] = json!(8.);
    baffle["geometry"]["center_m"] = json!([0, 0, 0.015]);
    baffle["geometry"]["holes"] = json!([]);
    let mut v = experiment(json!([surface, baffle]));
    v["probe"]["shape"] = json!({"kind":"rectangle","width_m":0.005,"height_m":0.006});
    let tr: Trace = serde_json::from_value(v).unwrap();
    let evaluate = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| tr.run().unwrap())
    };
    let a = evaluate(1);
    let b = evaluate(3);
    assert_eq!(
        serde_json::to_value(&a).unwrap(),
        serde_json::to_value(&b).unwrap()
    );
    close(a.sources["room"].view_factor, 0., 0.);
    close(a.sources["cold"].view_factor, 1., 0.);
    close(
        a.sources.values().map(|v| v.weight).sum::<f64>() + a.unresolved_weight,
        1.,
        1e-12,
    );
    close(
        a.sources.values().map(|v| v.incident_w).sum::<f64>(),
        a.incident_w,
        1e-15,
    );
}

#[test]
fn invalid_optics_and_missing_mesh_are_errors() {
    let mut plane = json!({"node":"cold","temperature_k":8.,"emissivity":1.1,
        "geometry":{"kind":"panel","center_m":[0,0,1],"normal":[0,0,1]}});
    let bad = |p: Value| {
        serde_json::from_value::<Trace>(experiment(json!([p])))
            .unwrap()
            .run()
            .is_err()
    };
    assert!(bad(plane.clone()));
    plane["emissivity"] = json!(0.1);
    plane["geometry"]["normal"] = json!([0, 0, 0]);
    assert!(bad(plane.clone()));
    plane["geometry"] = json!({"kind":"stl","path":"this-mesh-does-not-exist.stl","scale_m":1.});
    assert!(bad(plane));
}

#[test]
fn diffuse_concentric_spheres_match_gray_exchange_in_both_directions() {
    // Outer area is four times inner. The environmental background is occluded.
    let pair: [(&str, f64, f64, f64); 2] = [("inner", 0.1, 4., 0.4), ("outer", 0.2, 80., 0.5)];
    let area = 4. * PI * 0.1f64.powi(2);
    let factor = area / (1. / 0.4 + 0.25 * (1. / 0.5 - 1.));
    for (i, j) in [(0, 1), (1, 0)] {
        let sphere = |r: f64| json!({"kind":"sphere","center_m":[0,0,0],"radius_m":r});
        let (probe, r, t, a) = pair[i];
        let (source, r2, t2, e) = pair[j];
        let mut scene = experiment(json!([{"node":source,"temperature_k":t2,"emissivity":e,
            "geometry":sphere(r2)}]));
        scene["probe"] = json!({"node":probe,"temperature_k":t,"absorptance":a,
            "geometry":sphere(r),"reverse":i==1});
        scene["rays"] = json!(131072);
        let tr = run(scene);
        close(tr.area_m2, 4. * PI * r * r, 1e-14);
        close(tr.sources["room"].weight, 0., 0.);
        close(
            tr.sources[source].view_factor,
            if i == 0 { 1. } else { 0.25 },
            0.008,
        );
        close(
            tr.sources[source].exchange_area_m2,
            factor,
            5. * tr.sources[source].weight_se * tr.area_m2 * a + 1e-9,
        );
        close(
            tr.net_absorbed_w,
            factor * SIGMA * (t2.powi(4) - t.powi(4)),
            5. * tr.net_absorbed_se_w + tr.unresolved_net_bound_w,
        );
        close(tr.net_absorbed_w, tr.sources[source].net_to_probe_w, 1e-14);
        close(
            tr.net_absorbed_se_w,
            tr.sources[source].net_to_probe_se_w,
            1e-13,
        );
    }
}

#[test]
fn inward_cylinder_sees_its_wall_and_two_open_ends() {
    let mut scene = experiment(json!([]));
    scene["probe"] = json!({"node":"tube","temperature_k":4.,"absorptance":1.,
        "geometry":{"kind":"cylinder","radius_m":0.1,"length_m":0.1,
            "center_m":[1.,0.,0.],"axis":[1.,1.,1.]},"reverse":true});
    let r = run(scene.clone());
    close(r.area_m2, 2. * PI * 0.1 * 0.1, 1e-14);
    // Reciprocity from both end disks with L/R = 1.
    close(
        r.sources["tube"].view_factor,
        0.5 * (3. - 5f64.sqrt()),
        0.01,
    );
    scene["probe"]["reverse"] = json!(false);
    close(run(scene).sources["room"].view_factor, 1., 0.);
}

#[test]
fn triangle_probe_weights_by_area_and_uses_winding_for_launch() {
    let plane = |name: &str, z: f64| {
        json!({"node":name,"temperature_k":50.,"emissivity":1.,
        "geometry":{"kind":"panel","center_m":[0,0,z],"normal":[0,0,1]}})
    };
    let mut scene = experiment(json!([plane("upper", 1.), plane("lower", -1.)]));
    scene["probe"] = json!({"node":"plate","temperature_k":4.,"absorptance":1.,
        "geometry":{"kind":"triangles","vertices_m":[
            [[0.,0.,0.],[3.,0.,0.],[0.,1.,0.]],
            [[0.,0.,0.],[0.,-1.,0.],[-1.,0.,0.]]]}});
    let r = run(scene.clone());
    close(r.area_m2, 2., 0.);
    close(r.sources["upper"].view_factor, 0.75, 0.01);
    close(r.sources["lower"].view_factor, 0.25, 0.01);
    scene["probe"]["reverse"] = json!(true);
    close(
        run(scene).sources["lower"].view_factor,
        r.sources["upper"].view_factor,
        0.,
    );
}

#[test]
fn binary_stl_probe_and_wrong_probe_geometry() {
    let dir = std::env::temp_dir().join(format!("holdmydewar-probe-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("patch.stl");
    let triangle = stl_io::Triangle {
        normal: stl_io::Normal::new([0., 0., 1.]),
        vertices: [[0., 0., 0.], [40., 0., 0.], [0., 50., 0.]].map(stl_io::Vertex::new),
    };
    stl_io::write_stl(
        &mut std::fs::File::create(&path).unwrap(),
        std::iter::once(&triangle),
    )
    .unwrap();
    let mut scene = experiment(json!([]));
    scene["probe"] = json!({"node":"patch","temperature_k":4.,"absorptance":0.5,
        "geometry":{"kind":"stl","path":"patch.stl","scale_m":0.001}});
    let tr: Trace = serde_json::from_value(scene.clone()).unwrap();
    let result = tr.run_in(&dir);
    std::fs::remove_file(path).unwrap();
    std::fs::remove_dir(dir).unwrap();
    let r = result.unwrap();
    close(r.area_m2, 0.001, 1e-15);
    close(
        r.net_absorbed_w,
        0.0005 * SIGMA * (300f64.powi(4) - 4f64.powi(4)),
        1e-14,
    );
    close(r.unresolved_net_bound_w, 0., 0.);
    let bad = |s: Value| serde_json::from_value::<Trace>(s).unwrap().run().is_err();
    scene["probe"]["geometry"] = json!({"kind":"panel","center_m":[0,0,0],"normal":[0,0,1]});
    assert!(bad(scene.clone()));
    scene["probe"]["geometry"]["boundary"] = json!({"kind":"disk","radius_m":0.1});
    scene["probe"]["geometry"]["holes"] = json!([{"shape":{"kind":"disk","radius_m":0.01}}]);
    let r = run(scene.clone());
    close(r.area_m2, PI * (0.1 * 0.1 - 0.01 * 0.01), 1e-15);
    scene["probe"]["geometry"]["holes"][0]["shape"]["radius_m"] = json!(0.11);
    assert!(bad(scene.clone()));
    scene["probe"]["geometry"]["holes"] = json!([]);
    assert!(!bad(scene.clone()));
    scene["probe"]["normal"] = json!([0, 1, 0]);
    assert!(bad(scene));
}

#[test]
fn front_and_back_coatings_follow_the_surface_normal() {
    let mut s = experiment(json!([{
        "node":"stop", "temperature_k":1., "emissivity":0.85,
        "back":{"emissivity":0.15,"specular":1.},
        "geometry":{"kind":"panel","center_m":[0,0,1],"normal":[0,0,1]}
    }]));
    s["rays"] = json!(1024);
    let before = run(s.clone());
    close(before.sources["stop"].direct_weight, 0.15, 1e-12);
    s["surfaces"][0]["geometry"]["normal"] = json!([0, 0, -1]);
    close(run(s).sources["stop"].direct_weight, 0.85, 1e-12);
}

#[test]
fn tiled_black_screen_has_binomial_errors_for_each_independent_source() {
    // The union of the tiles is a 20 cm square at 10 cm from the probe.
    // With black surfaces every history contributes to exactly one source.
    let mut surfaces = Vec::new();
    for i in 0..8 {
        for j in 0..8 {
            surfaces.push(json!({
                "node":format!("tile {i} {j}"),"temperature_k":50,"emissivity":1,
                "geometry":{
                    "kind":"panel","center_m":[0.025*(i as f64-3.5),0.025*(j as f64-3.5),0.1],
                    "normal":[0,0,-1],"x_axis":[1,0,0],
                    "boundary":{"kind":"rectangle","width_m":0.025,"height_m":0.025}
                }
            }));
        }
    }
    let tiled = run(experiment(json!(surfaces)));
    let single = run(experiment(json!([{
        "node":"wall","temperature_k":50,"emissivity":1,
        "geometry":{"kind":"panel","center_m":[0,0,0.1],"normal":[0,0,-1],"x_axis":[1,0,0],
            "boundary":{"kind":"rectangle","width_m":0.2,"height_m":0.2}}
    }])));
    let n = tiled.rays as f64;
    let mut sum = 0.;
    for source in tiled.sources.values() {
        let p = source.view_factor;
        close(source.weight, p, 2e-14);
        close(source.weight_se, (p * (1. - p) / (n - 1.)).sqrt(), 1e-15);
        sum += source.weight;
    }
    close(sum, 1., 2e-14);
    close(
        tiled.sources["room"].view_factor,
        single.sources["room"].view_factor,
        0.,
    );
    close(tiled.net_absorbed_w, single.net_absorbed_w, 2e-14);
    close(tiled.net_absorbed_se_w, single.net_absorbed_se_w, 1e-16);
}

#[test]
fn two_black_squares_match_the_analytical_view_factor_and_heat_load() {
    // Equal sides and separation. EES F3D_1(1, 1, 1), evaluated in closed form.
    let root_two = 2.0_f64.sqrt();
    let factor = ((4.0_f64 / 3.).ln() + 4. * root_two * root_two.recip().atan() - PI) / PI;
    let scene: Trace =
        serde_json::from_str(include_str!("../examples/square_plates.json")).unwrap();
    let r = scene.run().unwrap();
    let power = SIGMA * 0.01 * (300.0_f64.powi(4) - 4.0_f64.powi(4));
    let se = (factor * (1. - factor) / r.rays as f64).sqrt();
    close(r.sources["warm"].view_factor, factor, 5. * se);
    close(r.net_absorbed_w, power * factor, 5. * se * power);
    close(r.reflected_w, 0., 0.);
    close(
        r.net_absorbed_se_w,
        power * r.sources["warm"].view_factor_se,
        1e-14,
    );
}
