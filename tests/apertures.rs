//! Small solid angles, multiple stops, reflection and uncertainty.
//! References below integrate the projected area independently of the tracer.
use holdmydewar::{
    rays::{Exchange, Trace, TraceResult},
    Network, Node, SIGMA,
};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn disk(r: f64) -> Value {
    json!({"kind":"disk","radius_m":r})
}
fn rectangle(a: f64, b: f64) -> Value {
    json!({"kind":"rectangle","width_m":a,"height_m":b})
}
fn ring(inner: f64, outer: f64) -> Value {
    json!({"kind":"annulus","inner_radius_m":inner,"outer_radius_m":outer})
}
fn stop(z: f64, shape: Value) -> Value {
    json!({"node":"screen","temperature_k":4,"emissivity":1,
        "geometry":{"kind":"panel","center_m":[0,0,z],"normal":[0,0,-1],"x_axis":[1,0,0],
            "holes":[{"shape":shape}]}})
}
fn scene(r: f64, plates: Value) -> Value {
    json!({"rays":4096,"seed":23,"probe":{"node":"sensor","temperature_k":4,
            "absorptance":1,"center_m":[0,0,0],"normal":[0,0,1],"shape":disk(r)},
        "surfaces":plates,"environment":{"node":"room","temperature_k":295}})
}

fn trace(s: &Value) -> TraceResult {
    serde_json::from_value::<Trace>(s.clone())
        .unwrap()
        .run()
        .unwrap()
}

// Coaxial disk view factor in a form stable also for p << 1.
fn exact(r: f64, a: f64, h: f64) -> f64 {
    let sum = r * r + a * a + h * h;
    2. * a * a / (sum + (sum * sum - 4. * r * r * a * a).sqrt())
}
fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual} vs {expected}, tolerance {tol}"
    );
}
fn conservation(t: &TraceResult) {
    close(t.sources.values().map(|s| s.view_factor).sum(), 1., 2e-13);
    close(
        t.sources.values().map(|s| s.weight).sum::<f64>() + t.unresolved_weight,
        1.,
        2e-12,
    );
    close(
        t.direct_w + t.reflected_w,
        t.incident_w,
        t.incident_w.abs() * 1e-12 + 1e-26,
    );
    close(
        t.sources.values().map(|s| s.incident_w).sum(),
        t.incident_w,
        t.incident_w.abs() * 1e-12 + 1e-26,
    );
}

#[test]
fn one_millimeter_opening_is_resolved_without_tuning_a_seed() {
    let r = 0.001;
    let p = exact(r, r, 0.5);
    let heat = SIGMA * PI * r * r * (295_f64.powi(4) - 4_f64.powi(4)) * p;
    close(heat, 5.396425372384992e-9, 2e-22);
    let mut s = scene(r, json!([stop(0.5, disk(r))]));
    for seed in 0..16 {
        s["seed"] = json!(seed);
        let t = trace(&s);
        let warm = &t.sources["room"];
        close(warm.view_factor, p, p * 1e-6);
        close(t.net_absorbed_w, heat, heat * 1e-6);
        assert!(t.net_absorbed_se_w > 0. && t.net_absorbed_se_w < heat * 2e-7);
        close(t.net_absorbed_w, heat, 6. * t.net_absorbed_se_w);
        close(t.reflected_w, 0., 1e-20);
        conservation(&t);
        let net = Network {
            nodes: vec![
                Node::fixed("room", 295.),
                Node::fixed("screen", 4.),
                Node::fixed("sensor", 4.),
            ],
            links: t.links,
            ..Default::default()
        };
        close(
            net.solve().unwrap().nodes["sensor"].load_w,
            heat,
            heat * 1e-6,
        );
    }
}

#[test]
fn distant_opening_after_a_wide_stop_and_a_very_long_tube() {
    // Both intermediate stops contain the convex hull of probe and last hole.
    let r = 0.002;
    let p = exact(r, 0.00001, 2.);
    let s = scene(r, json!([stop(1., disk(0.003)), stop(2., disk(0.00001))]));
    let t = trace(&s);
    close(t.sources["room"].weight, p, 0.08 * p);
    conservation(&t);
    // The end of a long open cylinder is also a circular aperture.
    let s = scene(
        r,
        json!([{"node":"screen","temperature_k":4,"emissivity":1,
        "geometry":{"kind":"cylinder","axis":[0,0,1],"center_m":[0,0,1],"radius_m":r,"length_m":2.}}]),
    );
    let t = trace(&s);
    let p = exact(r, r, 2.);
    close(t.sources["room"].weight, p, p * 1e-6);
    conservation(&t);
}

#[test]
fn off_axis_narrow_slits_match_projected_area() {
    let mut panel = stop(0.5, rectangle(0.00001, 0.001));
    panel["geometry"]["holes"][0]["offset_m"] = json!([0.4, 0.1]);
    let s = scene(1e-6, json!([panel]));
    let t = trace(&s);
    // Midpoint limit of the two-area kernel, with O((width/distance)^2)
    // truncation for these symmetric source and destination rectangles/disks.
    let expected = 1e-8 * 0.25 / (PI * (0.25_f64 + 0.16 + 0.01).powi(2));
    close(t.sources["room"].weight, expected, expected * 0.00005);
    conservation(&t);
}

#[test]
fn a_plug_leaving_a_thin_ring_matches_the_difference_of_disk_factors() {
    // A physical disk fills almost all the opening. Uniform sampling
    // within the hole still misses the remaining annulus on most runs.
    let (r, h, b, a) = (0.001, 0.5, 0.01, 0.01 - 1e-8);
    let mut s = scene(
        r,
        json!([stop(h,disk(b)),{
            "node":"plug","temperature_k":4,"emissivity":1,
            "geometry":{"kind":"panel","center_m":[0,0,h],"normal":[0,0,1],"boundary":disk(a)}
        }]),
    );
    s["rays"] = json!(32768);
    let expected = exact(r, b, h) - exact(r, a, h);
    let t = trace(&s);
    let room = &t.sources["room"];
    close(room.weight, expected, 0.03 * expected);
    close(room.weight, expected, 6. * room.weight_se);
    close(
        t.sources["plug"].weight,
        exact(r, a, h),
        0.03 * exact(r, a, h),
    );
    conservation(&t);

    s["surfaces"] = json!([stop(h, ring(a, b))]);
    let t = trace(&s);
    close(t.sources["room"].weight, expected, 0.0001 * expected);
    assert_eq!(t.sources["room"].positive_histories, t.rays);
    conservation(&t);
}

#[test]
fn a_rectangular_plug_leaves_only_a_single_off_axis_strip() {
    // The remaining strip is at x=0.01 m, y in [-0.01,0.01].
    // Integrate the differential-area kernel in y analytically.
    let (h, b, w) = (0.5, 0.01, 1e-8);
    let mut s = scene(
        1e-6,
        json!([stop(h,rectangle(2.*b,2.*b)),{
            "node":"plug","temperature_k":4,"emissivity":1,
            "geometry":{"kind":"panel","center_m":[-0.5*w,0,h],"normal":[0,0,1],
                        "boundary":rectangle(2.*b-w,2.*b)}
        }]),
    );
    s["rays"] = json!(32768);
    let d2 = h * h + (b - 0.5 * w).powi(2);
    let d = d2.sqrt();
    let p = w * h * h / (PI * d2) * (b / (d2 + b * b) + (b / d).atan() / d);
    let t = trace(&s);
    close(t.sources["room"].weight, p, 0.04 * p);
    close(
        t.sources["room"].weight,
        p,
        6. * t.sources["room"].weight_se,
    );
    conservation(&t);
}

#[test]
fn annular_probe_and_implicit_center_of_annular_screen_obey_reciprocity() {
    let (a, b, h, c) = (0.015, 0.02, 0.5, 1e-5);
    let mut s = scene(
        b,
        json!([
            {"node":"screen","emissivity":1,"temperature_k":4,
                "geometry":{"kind":"panel","center_m":[0,0,h],"normal":[0,0,-1],
                    "boundary":ring(c,0.2)}},
            {"node":"hot","temperature_k":295,"emissivity":1,
                "geometry":{"kind":"panel","center_m":[0,0,0.75],"normal":[0,0,-1],
                    "boundary":disk(0.015)}}
        ]),
    );
    s["probe"]["shape"] = ring(a, b);
    let t = trace(&s);
    // Reciprocity, treating the annular receiver as two disks of
    // opposite sign, illuminated by the hole of radius c.
    let p = c * c * (exact(c, b, h) - exact(c, a, h)) / ((b - a) * (b + a));
    let hot = &t.sources["hot"];
    close(t.area_m2, PI * (b - a) * (b + a), 1e-17);
    close(hot.weight, p, 0.0001 * p);
    close(hot.weight, p, 6. * hot.weight_se);
    assert_eq!(hot.positive_histories, t.rays);
    conservation(&t);
}

#[test]
fn annular_holes_validate_boundaries_and_nested_cutouts() {
    let mut s = scene(1., json!([]));
    s["probe"] = json!({"node":"sensor","absorptance":1,"temperature_k":4,
    "geometry":{"kind":"panel","center_m":[0,0,0],"normal":[0,0,1],
        "boundary":ring(0.05,1.),"holes":[
            {"shape":ring(0.5,0.7)},{"shape":ring(0.1,0.2)},
            {"offset_m":[0.3,0.],"shape":rectangle(0.1,0.05)},
            {"offset_m":[0.8,0.],"shape":disk(0.05)}
        ]}});
    let t = trace(&s);
    close(
        t.area_m2,
        PI * (1. - 0.05 * 0.05 - (0.49 - 0.25) - (0.04 - 0.01) - 0.05 * 0.05) - 0.005,
        1e-14,
    );
    for bad in [
        ring(0.02, 0.2),
        ring(0.3, 0.4),
        ring(0.4, 0.55),
        ring(0.7, 1.1),
        ring(0.2, 0.2),
        ring(0., 0.2),
        ring(0.2, 0.1),
    ] {
        s["probe"]["geometry"]["holes"][1]["shape"] = bad;
        assert!(serde_json::from_value::<Trace>(s.clone())
            .unwrap()
            .run()
            .is_err());
    }
}

#[test]
fn finite_obstruction_prevents_a_targeted_shortcut() {
    let mut block = stop(0.25, disk(0.001));
    block["geometry"]["holes"] = json!([]);
    block["geometry"]["boundary"] = disk(0.0015);
    let s = scene(0.001, json!([block, stop(0.5, disk(0.001))]));
    let t = trace(&s);
    close(t.sources["room"].view_factor, 0., 0.);
    close(t.net_absorbed_w, 0., 0.);
    assert!(t.links.iter().all(|link| link.from != "room"));
    conservation(&t);
}

#[test]
fn reciprocal_exchange_sees_a_tiny_opening_and_plugs_into_a_network() {
    // Three black parts. A central stop midway between two identical
    // parallel disks passes all paths between those disks.
    let (r, h) = (0.001, 1.);
    let plate = |name: &str, z: f64, k: f64| {
        json!({"node":name,"temperature_k":k,
        "emissivity":1,"geometry":{"kind":"panel","center_m":[0,0,z],
            "normal":[0,0,1],"boundary":disk(r)}})
    };
    let mut b = stop(h / 2., disk(r));
    b["geometry"]["boundary"] = disk(0.1);
    let v = json!({"rays":8192,"environment":{"node":"outside","temperature_k":4},
        "surfaces":[plate("receiver",0.,4.), b,plate("emitter",h,295.)]});
    let t = serde_json::from_value::<Exchange>(v)
        .unwrap()
        .run()
        .unwrap();
    let p = t
        .pairs
        .iter()
        .find(|p| p.from == "emitter" && p.to == "receiver")
        .unwrap();
    let area = PI * r * r * exact(r, r, h);
    close(p.forward_m2, area, 6. * p.forward_se_m2);
    close(p.reverse_m2.unwrap(), area, 6. * p.reverse_se_m2.unwrap());
    close(p.exchange_area_m2, area, area * 0.06);
    close(p.exchange_area_m2, area, 6. * p.se_m2);
    close(t.net_absorbed_w.values().sum(), 0., 1e-15);
    let network = Network {
        nodes: vec![
            Node::fixed("outside", 4.),
            Node::fixed("screen", 4.),
            Node::fixed("receiver", 4.),
            Node::fixed("emitter", 295.),
        ],
        links: t.links,
        ..Default::default()
    };
    close(
        network.solve().unwrap().nodes["receiver"].load_w,
        SIGMA * area * (295_f64.powi(4) - 4_f64.powi(4)),
        p.heat_w * 0.06,
    );
}

// A plane mirror sends a ray to an aperture BEHIND the receiver. The mirror
// image of that opening is 0.5 m ahead. The offset avoids the sensor on
// the return trip. Only 75% of incident light is reflected.
#[test]
fn tiny_mirror_image_is_visible_only_after_reflection() {
    let mut aperture = stop(-0.2, disk(0.0001));
    aperture["geometry"]["holes"][0]["offset_m"] = json!([0.01, 0.]);
    let mirror = json!({"node":"mirror","temperature_k":4,"emissivity":0.25,"specular":1.,
        "geometry":{"kind":"panel","center_m":[0,0,0.15],"normal":[0,0,-1]}});
    let mut s = scene(1e-6, json!([aperture, mirror]));
    s["min_weight"] = json!(0.01);
    let t = trace(&s);
    let p = 0.75 * 1e-8 * 0.25 / (0.25_f64 + 0.01 * 0.01).powi(2);
    close(t.sources["room"].weight, p, p * 0.0001);
    close(t.sources["room"].view_factor, 0., 0.);
    close(t.sources["mirror"].weight, 0.25, 1e-14);
    conservation(&t);
    // A second mirror outside the optical path must not suppress the
    // proposal for the one that delivers the aperture radiation.
    s["surfaces"].as_array_mut().unwrap().push(json!({
        "node":"mirror","temperature_k":4,"emissivity":0.25,"specular":1.,
        "geometry":{"kind":"panel","center_m":[0,0,3.],"normal":[0,0,1],"boundary":rectangle(1.,1.)}
    }));
    s["rays"] = json!(32768);
    let t = trace(&s);
    close(t.sources["room"].weight, p, 0.04 * p);
    close(
        t.sources["room"].weight,
        p,
        6. * t.sources["room"].weight_se,
    );
    conservation(&t);
    s["max_bounces"] = json!(1);
    let r = trace(&s);
    close(r.unresolved_weight, 0.75, 1e-12);
    close(r.sources["room"].weight, 0., 0.);
    conservation(&r);
}

#[test]
fn diffuse_reflector_can_find_a_small_hole_behind_the_probe() {
    let mut aperture = stop(-1e-8, disk(0.0001));
    aperture["geometry"]["holes"][0]["offset_m"] = json!([0.001, 0.]);
    let wall = json!({"node":"wall","temperature_k":4,"emissivity":0.25,
        "geometry":{"kind":"panel","center_m":[0,0,0.5],"normal":[0,0,-1]}});
    let mut s = scene(1e-6, json!([aperture, wall]));
    s["rays"] = json!(32768);
    let t = trace(&s);
    // In the small-hole, nearly coaxial limit the plane integral of
    // [h² / (pi (h² + rho²)²)]² is 1/(3 pi h²).
    let p = 0.75 * 1e-8 / (3. * 0.25);
    close(
        t.sources["room"].weight,
        p,
        5. * t.sources["room"].weight_se + 1e-4 * p,
    );
    assert!(t.sources["room"].weight_se < p * 0.01);
    close(t.sources["room"].view_factor, 0., 0.);
    conservation(&t);
}

#[test]
fn crossed_narrow_slits_are_sampled_at_their_projected_overlap() {
    // Projected at z=1, the crossing is a 1 x 2 micrometre rectangle.
    // Even sampling one slit directly would need ~100,000 attempts per hit.
    let a = stop(0.5, rectangle(5e-7, 0.1));
    let b = stop(1., rectangle(0.2, 2e-6));
    let mut s = scene(1e-5, json!([a, b]));
    s["rays"] = json!(32768);
    let t = trace(&s);
    let p = 2e-12 / PI;
    close(t.sources["room"].weight, p, p * 0.05);
    close(
        t.sources["room"].weight,
        p,
        6. * t.sources["room"].weight_se + 1e-8 * p,
    );
    assert!(t.sources["room"].weight_se < p * 0.012);
    conservation(&t);
    // These unrelated holes are all outside the second slit. Their
    // number forces the angular search used on larger arrays.
    for j in 0..12 {
        s["surfaces"][0]["geometry"]["holes"]
            .as_array_mut()
            .unwrap()
            .push(json!({"shape":disk(0.0001),"offset_m":[0.003 * j as f64,0.065]}));
    }
    s["rays"] = json!(131072);
    let t = trace(&s);
    close(t.sources["room"].weight, p, 0.08 * p);
    close(
        t.sources["room"].weight,
        p,
        6. * t.sources["room"].weight_se,
    );
    conservation(&t);
}

#[test]
fn three_stops_can_share_a_tiny_triangle_despite_broad_pairwise_views() {
    let delta = 1e-6;
    let mut a = stop(0.3, rectangle(0.006, 0.012));
    let mut b = stop(0.6, rectangle(0.024, 0.012));
    let mut c = stop(1., rectangle(0.02, 0.04));
    a["geometry"]["center_m"] = json!([0.003, 0., 0.3]);
    b["geometry"]["center_m"] = json!([0., 0.006, 0.6]);
    let s = delta * 0.5 - 0.01 / 2_f64.sqrt();
    c["geometry"]["center_m"] = json!([s, s, 1.]);
    c["geometry"]["x_axis"] = json!([1, 1, 0]);
    // At z=1 the remaining half planes are x >= 0, y >= 0, x+y <= delta.
    let p = delta * delta / (2. * PI);
    // A second hole on the first plate is far outside the other stops.
    // It should not prevent targeting the common view of the first three.
    let mut extra = a.clone();
    extra["geometry"]["holes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"offset_m":[-0.04,0.],"shape":disk(0.0003)}));
    for plates in [json!([a, b, c]), json!([c, b, a]), json!([extra, b, c])] {
        let mut s = scene(1e-10, plates);
        s["rays"] = json!(65536);
        let t = trace(&s);
        let room = &t.sources["room"];
        close(room.weight, p, p * 0.065);
        close(room.weight, p, 6. * room.weight_se + 1e-6 * p);
        assert!(room.weight_se < 0.02 * p);
        conservation(&t);
    }
}

#[test]
fn three_projected_circles_leave_a_small_curved_triangle() {
    // Equilateral configuration. The intersection is a triangle of
    // circumradius v plus three circular segments of central angle theta.
    let (r, d) = (0.01_f64, 0.01_f64 - 1e-6);
    let v = ((4. * r * r - 3. * d * d).sqrt() - d) * 0.5;
    let theta = 2. * (3_f64.sqrt() * v / (2. * r)).asin();
    let area = 0.75 * 3_f64.sqrt() * v * v + 1.5 * r * r * (theta - theta.sin());
    let mut plates = vec![];
    for i in 0..3 {
        let angle = 2. * PI * i as f64 / 3.;
        let h = (i + 1) as f64 / 3.;
        let mut a = stop(h, disk(h * r));
        a["geometry"]["center_m"] = json!([d * angle.cos() * h, d * angle.sin() * h, h]);
        plates.push(a);
    }
    let mut s = scene(1e-10, json!(plates));
    s["rays"] = json!(65536);
    let t = trace(&s);
    let p = area / PI;
    let room = &t.sources["room"];
    close(room.weight, p, 0.07 * p);
    close(room.weight, p, 6. * room.weight_se + 1e-6 * p);
    assert!(room.weight_se < 0.025 * p);
    conservation(&t);
}

#[test]
fn two_almost_tangent_circular_stops() {
    // Common projection at 1 m. Equal circles with radius a and tiny
    // overlap delta. Leading lens area = (4/3) sqrt(a) delta^(3/2).
    let r = 0.01;
    let delta = 1e-6;
    let mut a = stop(0.5, disk(r * 0.5));
    let mut b = stop(1., disk(r));
    a["geometry"]["holes"][0]["offset_m"] = json!([0.5 * (r - 0.5 * delta), 0.]);
    b["geometry"]["holes"][0]["offset_m"] = json!([-(r - 0.5 * delta), 0.]);
    let mut s = scene(1e-9, json!([a, b]));
    s["rays"] = json!(32768);
    let t = trace(&s);
    let p = (4. / 3.) * (r * delta).sqrt() * delta / PI;
    close(t.sources["room"].weight, p, p * 0.06);
    assert!(t.sources["room"].weight_se < p * 0.015);
    conservation(&t);
}

// Two small stops can hide a path from all but a tiny part of a large
// receiver. If every ray traversing both stops lands on the receiver,
// reciprocity gives A_receiver * F = A_stop * F_between_stops.
#[test]
fn two_pinholes_with_a_large_receiver_need_spatial_sampling() {
    let (r, a) = (0.1, 1e-5);
    let mut s = scene(r, json!([stop(0.1, disk(a)), stop(0.2, disk(a))]));
    s["rays"] = json!(32768);
    let p = (a / r).powi(2) * exact(a, a, 0.1);
    let t = trace(&s);
    close(t.sources["room"].view_factor, p, 0.12 * p);
    assert!(t.sources["room"].view_factor_se < p * 0.025);
    close(
        t.sources["room"].view_factor,
        p,
        6. * t.sources["room"].view_factor_se,
    );
    conservation(&t);
}

#[test]
fn two_pinholes_only_illuminate_a_tiny_part_of_a_triangulated_probe() {
    let (r, a) = (0.1, 1e-5);
    let mut s = scene(r, json!([stop(0.1, disk(a)), stop(0.2, disk(a))]));
    s["rays"] = json!(65536);
    let square = [[-r, -r, 0.], [r, -r, 0.], [r, r, 0.], [-r, r, 0.]];
    let triangles = [
        [square[0], square[1], square[2]],
        [square[2], square[3], square[0]],
    ];
    s["probe"] = json!({"node":"sensor","temperature_k":4,"absorptance":1,
        "geometry":{"kind":"triangles","vertices_m":triangles}});
    // The two stops select an area straddling the shared diagonal.
    let p = PI * a * a * exact(a, a, 0.1) / (4. * r * r);
    let t = trace(&s);
    close(t.sources["room"].weight, p, p * 0.085);
    close(
        t.sources["room"].weight,
        p,
        6. * t.sources["room"].weight_se,
    );
    assert!(t.guided_origins > 0);
    conservation(&t);

    // Only the upward facing half of the probe can see the aperture.
    // Reversing both faces exchanges which triangle is illuminated.
    let mut mixed = triangles;
    mixed[0].swap(1, 2);
    s["probe"]["geometry"]["vertices_m"] = json!(mixed);
    s["surfaces"].as_array_mut().unwrap().push(json!({
        "node":"back","emissivity":1,"temperature_k":4,
        "geometry":{"kind":"panel","center_m":[0,0,-0.1],"normal":[0,0,1]}
    }));
    for reverse in [true, false] {
        s["probe"]["reverse"] = json!(reverse);
        let t = trace(&s);
        close(t.sources["screen"].view_factor, 0.5, 0.01);
        close(t.sources["room"].weight, 0.5 * p, 0.045 * p);
        close(
            t.sources["room"].weight,
            0.5 * p,
            6. * t.sources["room"].weight_se,
        );
        assert!(t.guided_origins > 0);
        conservation(&t);
    }
}

#[test]
fn changing_receiver_tessellation_preserves_near_field_heat() {
    let (r, a, h) = (0.1, 1e-5, 2e-5);
    let mut s = scene(r, json!([stop(h, disk(a))]));
    s["surfaces"][0]["geometry"]["holes"][0]["offset_m"] = json!([0.013, -0.012]);
    s["rays"] = json!(65536);
    // Looking back from any point in the opening, an inscribed disk of
    // radius 0.08 m on the square subtends > 1 - 7e-8 of a hemisphere.
    let p = PI * a * a / (4. * r * r);
    for n in [1, 5, 32] {
        let mut triangles = vec![];
        let vertex = |i, j| {
            let x = i as f64 / n as f64;
            [
                r * (2. * x * x - 1.),
                r * (2. * j as f64 / n as f64 - 1.),
                0.,
            ]
        };
        for i in 0..n {
            for j in 0..n {
                let v = [
                    vertex(i, j),
                    vertex(i + 1, j),
                    vertex(i + 1, j + 1),
                    vertex(i, j + 1),
                ];
                triangles.extend([[v[0], v[1], v[2]], [v[0], v[2], v[3]]]);
            }
        }
        s["probe"] = json!({"node":"sensor","temperature_k":4,"absorptance":1,
            "geometry":{"kind":"triangles","vertices_m":triangles}});
        let t = trace(&s);
        close(t.area_m2, 4. * r * r, 1e-13);
        let room = &t.sources["room"];
        close(room.weight, p, 0.08 * p);
        close(room.weight, p, 6. * room.weight_se + 7e-8 * p);
        assert!(room.weight_se < 0.025 * p);
        conservation(&t);
    }
}

#[test]
fn very_close_hole_on_a_wide_plate() {
    let (r, a, h) = (0.1, 1e-5, 1e-6);
    let mut s = scene(r, json!([stop(h, disk(a))]));
    s["rays"] = json!(32768);
    let t = trace(&s);
    let p = exact(r, a, h);
    close(t.sources["room"].view_factor, p, 0.06 * p);
    close(
        t.sources["room"].view_factor,
        p,
        6. * t.sources["room"].view_factor_se,
    );
    conservation(&t);
}

#[test]
fn zero_observations_bound_resolved_heat_separately_from_truncation() {
    let mut s = scene(0.001, json!([stop(0.5, disk(0.001))]));
    s["rays"] = json!(100_000);
    s["seed"] = json!(0);
    s["aperture_sampling"] = json!({"max_guided_legs":0});
    let t = trace(&s);
    let room = &t.sources["room"];
    assert_eq!(
        (
            t.guided_rays,
            room.first_hit_histories,
            room.positive_histories
        ),
        (0, 0, 0)
    );
    assert_eq!(room.weight, 0.);
    let upper = room.unseen_weight_upper_95.unwrap();
    close((1. - upper).powi(100_000), 0.05, 1e-12);
    close(room.unseen_view_factor_upper_95.unwrap(), upper, 0.);
    close(t.unseen_net_upper_95_w, 4.041533207836889e-8, 1e-21);
    close(
        room.unseen_net_upper_95_w.unwrap(),
        t.unseen_net_upper_95_w,
        1e-22,
    );
    assert_eq!(t.unresolved_net_bound_w, 0.);
    s["aperture_sampling"] = json!({});
    let guided = trace(&s);
    let warm = &guided.sources["room"];
    assert!(warm.unseen_weight_upper_95.is_none());
    assert_eq!(warm.positive_histories, guided.rays);
    assert_eq!(warm.first_hit_histories, guided.rays);
    assert_eq!(guided.guided_rays, guided.rays as u64);
    close(warm.view_factor_se, warm.weight_se, 1e-25);
    assert!(warm.weight_se > 0.);
    assert_eq!(guided.unseen_net_upper_95_w, 0.);
}

#[test]
fn mesh_window_guides_an_existing_opening_but_cannot_create_one() {
    // A square opening in an eight-triangle panel. A surrounding black
    // aperture stop prevents rays escaping around the finite mesh edges.
    let h = 0.5;
    let b = 0.05;
    let a = 0.00001;
    let mut triangles = vec![];
    for (x0, x1, y0, y1) in [
        (-b, -a, -b, b),
        (a, b, -b, b),
        (-a, a, -b, -a),
        (-a, a, a, b),
    ] {
        triangles.push([[x0, y0, h], [x1, y0, h], [x1, y1, h]]);
        triangles.push([[x0, y0, h], [x1, y1, h], [x0, y1, h]]);
    }
    let mesh = json!({"node":"screen","emissivity":1,"temperature_k":4,
        "geometry":{"kind":"triangles","vertices_m":triangles}});
    let mut s = scene(1e-6, json!([mesh, stop(h, rectangle(b, b))]));
    let window = json!({"center_m":[0,0,h],"normal":[0,0,1],"shape":rectangle(2.*a,2.*a)});
    s["aperture_sampling"] = json!({"automatic":false,"windows":[window,window]});
    let t = trace(&s);
    let f = 4. * a * a / (PI * h * h);
    close(t.sources["room"].weight, f, f * 1e-8);
    conservation(&t);
    // Fill the mesh opening. Even duplicate virtual windows cannot open it.
    s["surfaces"][1]["geometry"]["holes"] = json!([]);
    let t = trace(&s);
    assert_eq!(t.guided_rays, t.rays as u64);
    assert_eq!(t.sources["room"].weight, 0.);
    assert!(t.unseen_net_upper_95_w > 0.);
    assert_eq!(t.sources["screen"].view_factor, 1.);
    assert_eq!(t.sources["screen"].first_hit_histories, t.rays);
    assert_eq!(t.sources["screen"].view_factor_se, 0.);
    conservation(&t);
}

#[test]
fn tilted_crossed_slots_have_the_expected_projected_width() {
    let mut a = stop(0.5, rectangle(1e-6, 0.1));
    a["geometry"]["normal"] = json!([0.6, 0., -0.8]);
    a["geometry"]["x_axis"] = json!([0.8, 0., 0.6]);
    let mut s = scene(1e-7, json!([a, stop(1., rectangle(0.2, 2e-6))]));
    s["rays"] = json!(32768);
    let t = trace(&s);
    let f = 0.8 * 4e-12 / PI;
    close(t.sources["room"].weight, f, 0.05 * f);
    assert!(t.sources["room"].weight_se < f * 0.015);
    conservation(&t);
}

#[test]
fn reverse_side_and_split_first_hits_cover_each_history_once() {
    let mut s = scene(0.1, json!([stop(-1e-5, disk(1e-5))]));
    s["probe"]["reverse"] = json!(true);
    s["rays"] = json!(32768);
    let t = trace(&s);
    assert!(t.guided_origins > 0);
    let p = exact(0.1, 1e-5, 1e-5);
    close(t.sources["room"].view_factor, p, p * 0.09);
    close(
        t.sources["room"].view_factor,
        p,
        6. * t.sources["room"].view_factor_se,
    );
    for source in t.sources.values() {
        assert!(source.first_hit_histories <= t.rays && source.positive_histories <= t.rays);
    }
    conservation(&t);
}

#[test]
fn invalid_manual_windows_are_rejected_even_if_disabled() {
    let mut s = scene(0.01, json!([]));
    for (n, r) in [([0, 0, 0], 1.), ([0, 0, 1], -1.)] {
        s["aperture_sampling"] = json!({"max_guided_legs":0,
            "windows":[{"center_m":[0,0,1],"normal":n,"shape":disk(r)}]});
        let result = serde_json::from_value::<Trace>(s.clone()).unwrap().run();
        assert!(result
            .unwrap_err()
            .to_string()
            .contains("sampling window 0"));
    }
    s["aperture_sampling"] = json!({"automaticc":false});
    assert!(serde_json::from_value::<Trace>(s).is_err());
}

#[test]
fn grazing_receiver_edge_matches_off_axis_differential_element() {
    // Reciprocity with the analytical off-axis differential area to disk
    // factor. The aperture radius is 1/500 of the normal separation.
    let (r, a, h, x) = (0.1, 1e-7, 5e-5, 0.1001);
    let mut panel = stop(h, disk(a));
    panel["geometry"]["holes"][0]["offset_m"] = json!([x, 0.]);
    let mut s = scene(r, json!([panel]));
    s["rays"] = json!(32768);
    let t = trace(&s);
    let z = r * r - h * h - x * x;
    let p = 0.5 * (a / r).powi(2) * (1. + z / z.hypot(2. * r * h));
    close(t.sources["room"].view_factor, p, p * 0.06);
    assert!(t.sources["room"].view_factor_se < p * 0.015);
    conservation(&t);
}

#[test]
fn unseen_pair_bound_is_finite_and_does_not_invent_a_link() {
    let plate = |name: &str, z: f64, k: f64| {
        json!({"node":name,"temperature_k":k,
        "emissivity":1,"geometry":{"kind":"panel","center_m":[0,0,z],
            "normal":[0,0,1],"boundary":disk(1e-6)}})
    };
    let v = json!({"rays":10000,"environment":{"node":"sky","temperature_k":4},
        "surfaces":[plate("receiver",0.,4.),plate("emitter",1.,295.)]});
    let t = serde_json::from_value::<Exchange>(v)
        .unwrap()
        .run()
        .unwrap();
    let p = t
        .pairs
        .iter()
        .find(|p| p.from == "emitter" && p.to == "receiver")
        .unwrap();
    assert_eq!(
        (p.forward_positive_histories, p.reverse_positive_histories),
        (0, Some(0))
    );
    assert_eq!(p.exchange_area_m2, 0.);
    let area = 0.5 * PI * 1e-12 * (-0.05_f64.ln() / 10000.);
    close(p.unseen_area_upper_95_m2.unwrap(), area, 1e-28);
    let heat = area * SIGMA * (295_f64.powi(4) - 4_f64.powi(4));
    close(p.unseen_heat_upper_95_w.unwrap(), heat, heat * 1e-12);
    assert!(t.unseen_heat_upper_95_w > heat);
    assert_eq!(t.unresolved_bound_w, 0.);
    assert_eq!(t.links.len(), 2);
}

#[test]
fn round_trip_through_the_same_pinhole_survives_a_diffuse_reflection() {
    // The first leg reaches an infinite plane through the only stop. The
    // diffuse return hits that stop again. Both angular factors are ~4e-8,
    // and the physical 0.8 reflectance (not their product) sets the cutoff.
    let a = 0.0001;
    let wall = json!({"node":"wall","temperature_k":4,"emissivity":0.2,
        "geometry":{"kind":"panel","center_m":[0,0,1],"normal":[0,0,-1]}});
    let mut s = scene(1e-8, json!([stop(0.5, disk(a)), wall]));
    s["min_weight"] = json!(1e-4);
    let t = trace(&s);
    let expected = 0.8 * (a / 0.5_f64).powi(4);
    close(t.sources["room"].weight, expected, expected * 2e-6);
    assert_eq!(t.sources["room"].first_hit_histories, 0);
    assert_eq!(t.sources["room"].positive_histories, t.rays);
    assert_eq!(t.unresolved_weight, 0.);
    assert!(t.guided_rays >= 2 * t.rays as u64);
    conservation(&t);
}

#[test]
fn extra_windows_inside_a_gray_enclosure_preserve_the_analytical_exchange() {
    // No physical openings. Artificial windows partly straddle local
    // horizons, overlap, and intercept rays before and after reflection.
    let mut s: Value = serde_json::from_str(include_str!("../examples/spheres.json")).unwrap();
    let alpha = 0.4;
    let expected = 1. / (alpha * (1. / alpha + 0.25));
    s["aperture_sampling"] = json!({"automatic":false, "windows":[
        {"center_m":[0.02,0.03,0.11],"normal":[0,0,1],"shape":disk(0.03)},
        {"center_m":[0,0,0.15],"normal":[0.1,0.2,0.3],"shape":rectangle(0.04,0.025)},
        {"center_m":[0,0,-0.15],"normal":[0,0,-1],"shape":disk(0.04)}
    ]});
    s["rays"] = json!(16384);
    for legs in [1, 2, 3] {
        s["aperture_sampling"]["max_guided_legs"] = json!(legs);
        let t = trace(&s);
        let shield = &t.sources["shield"];
        assert!(t.guided_rays > 0);
        close(
            shield.weight,
            expected,
            6. * shield.weight_se + t.unresolved_weight,
        );
        close(shield.net_to_probe_w, t.net_absorbed_w, 1e-13);
        close(shield.net_to_probe_se_w, t.net_absorbed_se_w, 1e-13);
        close(shield.view_factor, 1., 1e-14);
        assert_eq!(shield.first_hit_histories, t.rays);
        conservation(&t);
    }
}

#[test]
fn projected_windows_work_with_indexed_geometry_and_sparse_tallies() {
    let mut plates = vec![stop(0.5, disk(0.001))];
    for i in 0..16 {
        plates.push(
            json!({"node":format!("other{i}"),"temperature_k":4,"emissivity":1,
             "geometry":{"kind":"sphere","radius_m":0.01,"center_m":[2.+i as f64,0,0.8]}}),
        );
    }
    let input: Trace = serde_json::from_value(scene(0.001, json!(plates))).unwrap();
    let run = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| input.run().unwrap())
    };
    let t = run(1);
    assert_eq!(
        serde_json::to_vec(&t).unwrap(),
        serde_json::to_vec(&run(4)).unwrap()
    );
    let p = exact(0.001, 0.001, 0.5);
    close(t.sources["room"].weight, p, p * 1e-6);
    assert!(t.guided_rays > 0);
    conservation(&t);
}

// A large array exercises the scalable proposal path. Distinct small
// disks on one plane contribute the sum of their projected solid angles.
#[test]
fn many_off_axis_holes_share_the_same_source_without_double_counting() {
    let (h, a) = (0.5_f64, 1e-5);
    let mut plate = stop(h, disk(a));
    let mut expected = 0.;
    let holes: Vec<_> = (-12..=12)
        .map(|i| {
            let x = 0.01 * i as f64;
            expected += a * a * h * h / (h * h + x * x).powi(2);
            json!({"offset_m":[x,0],"shape":disk(a)})
        })
        .collect();
    plate["geometry"]["holes"] = json!(holes);
    let t = trace(&scene(1e-6, json!([plate])));
    let room = &t.sources["room"];
    close(
        room.view_factor,
        expected,
        6. * room.view_factor_se + 1e-8 * expected,
    );
    assert_eq!(room.positive_histories, t.rays);
    assert_eq!(t.sampling_windows, 25);
    conservation(&t);
}

// A conforming, tessellated plate with a square bore. Its outer contour
// is not a window. The warm target behind it is well inside that contour.
fn rim(z: f64, a: f64, outer: f64) -> Vec<[[f64; 3]; 3]> {
    let square = |r: f64| [[-r, -r, z], [r, -r, z], [r, r, z], [-r, r, z]];
    let (p, q) = (square(a), square(outer));
    let mut ring = vec![];
    for i in 0..4 {
        let j = (i + 1) % 4;
        ring.push([q[i], q[j], p[j]]);
        ring.push([q[i], p[j], p[i]]);
    }
    ring
}

fn mesh_scene(geometry: Value) -> Value {
    scene(
        1e-7,
        json!([
            {"node":"screen","temperature_k":4,"emissivity":1,"geometry":geometry},
            {"node":"hot","temperature_k":295,"emissivity":1,
            "geometry":{"kind":"panel","center_m":[0,0,0.75],"normal":[0,0,-1],"boundary":disk(0.01)}}
        ]),
    )
}

#[test]
fn automatic_mesh_rim_guides_an_open_plate_and_checks_the_back_of_a_bore() {
    let a = 1e-5;
    let h = 0.5;
    let front = rim(h, a, 0.1);
    let mut mixed = front.clone();
    mixed[1].swap(1, 2);
    mixed[4].swap(1, 2);
    let s = mesh_scene(json!({"kind":"triangles","vertices_m":mixed}));
    let t = trace(&s);
    assert_eq!(t.sampling_windows, 1);
    let p = 4. * a * a / (PI * h * h);
    close(t.sources["hot"].weight, p, p * 1e-8);
    conservation(&t);

    // Add a second lip and connect the two with non-coplanar side walls.
    let depth = 0.05;
    let back = rim(h + depth, a, 0.1);
    let mut solid = front.clone();
    for i in 0..4 {
        let j = (i + 1) % 4;
        for (k, l) in [(2 * i + 1, 2), (2 * i, 0)] {
            let offset = k - 2 * i;
            let end = 2 * j + offset;
            let (p, q, r, s) = (front[k][l], front[end][l], back[k][l], back[end][l]);
            solid.extend([[p, q, r], [q, s, r]]);
        }
    }
    solid.extend(back);
    let mut s = mesh_scene(json!({"kind":"triangles","vertices_m":solid}));
    s["rays"] = json!(32768);
    let t = trace(&s);
    assert_eq!(t.sampling_windows, 2);
    let expected = 4. * a * a / (PI * (h + depth).powi(2));
    close(t.sources["hot"].weight, expected, expected * 0.025);
    conservation(&t);
    s["surfaces"].as_array_mut().unwrap().push(json!({"node":"plug","temperature_k":4,
        "emissivity":1,"geometry":{"kind":"panel","normal":[0,0,1],"center_m":[0,0,0.6],"boundary":disk(0.002)}}));
    let blocked = trace(&s);
    assert_eq!(blocked.sources["hot"].weight, 0.);
    assert!(blocked.sources["hot"].unseen_net_upper_95_w.unwrap() > 0.);
}

#[test]
fn tilted_mesh_rim_uses_an_oriented_box_for_a_narrow_slot() {
    // Tilt the screen about y, rotate its slot in the plane and
    // compare with the far-field projected solid angle.
    let (a, b, h) = (1e-6, 1e-4, 0.5);
    let mut triangles = rim(0., a, 0.1);
    for p in triangles.iter_mut().flatten() {
        let [x, mut y, _] = *p;
        if y.abs() == a {
            y = y.signum() * b;
        }
        let u = 0.8 * x - 0.6 * y;
        *p = [0.8 * u, 0.6 * x + 0.8 * y, h - 0.6 * u];
    }
    let t = trace(&mesh_scene(
        json!({"kind":"triangles","vertices_m":triangles}),
    ));
    assert_eq!(t.sampling_windows, 1);
    let p = 4. * a * b * 0.8 / (PI * h * h);
    close(t.sources["hot"].weight, p, p * 2e-5);
    conservation(&t);
}

#[test]
fn automatic_stl_hole_respects_scaling_and_translation() {
    let dir = std::env::temp_dir().join(format!("holdmydewar-rim-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("test.stl");
    let mut data = String::from("solid ring\n");
    for triangle in rim(0., 0.01, 100.) {
        data.push_str("facet normal 0 0 1\nouter loop\n");
        for [x, y, z] in triangle {
            data.push_str(&format!("vertex {x} {y} {z}\n"));
        }
        data.push_str("endloop\nendfacet\n");
    }
    data.push_str("endsolid ring\n");
    std::fs::write(&path, data).unwrap();
    let s = mesh_scene(
        json!({"kind":"stl","path":"test.stl","scale_m":0.001,"translation_m":[0,0,0.5]}),
    );
    let input = serde_json::from_value::<Trace>(s).unwrap();
    let windows = input.windows_in(&dir);
    let r = input.run_in(&dir);
    std::fs::remove_file(path).unwrap();
    std::fs::remove_dir(&dir).unwrap();
    let t = r.unwrap();
    assert_eq!(t.sampling_windows, 1);
    let windows = windows.unwrap();
    assert_eq!(windows.len(), t.sampling_windows);
    let w = &windows[0];
    assert!(matches!(w.kind, holdmydewar::rays::WindowKind::MeshRim));
    assert_eq!(w.node.as_deref(), Some("screen"));
    assert_eq!(w.surface_index, Some(0));
    close(w.window.center_m[2], 0.5, 1e-13);
    close(w.area_m2, 4e-10, 4e-16);
    let p = 4e-10 / (PI * 0.25);
    close(t.sources["hot"].weight, p, p * 1e-6);
}
