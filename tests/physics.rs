use holdmydewar::{
    Capacity, Geometry, Law, Link, Material, Network, Node, Response, SolverOptions,
};
use std::f64::consts::PI;

fn near(a: f64, b: f64, tol: f64) {
    assert!(
        (a - b).abs() <= tol,
        "{a} differs from {b} by more than {tol}"
    );
}

#[test]
fn abutting_rods_with_contact_and_parallel_bypass() {
    let mut n = Network {
        nodes: vec![
            Node::fixed("sink", 4.),
            Node::free("a", 9.),
            Node::free("b", 15.),
            Node::fixed("source", 24.),
        ],
        ..Default::default()
    };
    let tube = Law::Solid {
        material: Material::constant(20.),
        geometry: Geometry::AxialTube {
            inner_radius_m: 0.,
            outer_radius_m: 0.01,
            length_m: 0.1,
        },
    };
    let r = 1. / (20. * PI * 0.01_f64.powi(2) / 0.1);
    n.links = vec![
        Link::new("tube", "source", "a", tube),
        Link::new(
            "joint",
            "a",
            "b",
            Law::Contact {
                area_m2: 0.001,
                h_w_m2k: 200.,
            },
        ),
        Link::new("tail", "b", "sink", Law::Resistance { k_per_w: 10. }),
        Link::new(
            "bypass",
            "source",
            "sink",
            Law::Conductance { w_per_k: 0.01 },
        ),
    ];
    let s = n.solve().unwrap();
    let q = 20. / (r + 5. + 10.);
    near(s.nodes["sink"].load_w, q + 0.2, 1e-12);
    near(s.nodes["a"].temperature_k, 24. - q * r, 1e-12);
    near(s.links["joint"].heat_w, q, 1e-12);
    near(s.imbalance_w, 0., 1e-12);
}

#[test]
fn condensed_t_network_recovers_loaded_port_temperatures() {
    // R1=2 and R2=3 K/W share a third resistor of 4 K/W to the bath.
    let mut a = Node::free("one", 10.);
    a.power_w = 1.;
    let mut b = Node::free("two", 10.);
    b.power_w = 2.;
    let net = Network {
        nodes: vec![a, b, Node::fixed("bath", 4.)],
        responses: vec![Response {
            name: "T".into(),
            reference: "bath".into(),
            ports: vec!["one".into(), "two".into()],
            k_per_w: vec![vec![6., 4.], vec![4., 7.]],
        }],
        ..Default::default()
    };
    let s = net.solve().unwrap();
    near(s.nodes["one"].temperature_k, 18., 1e-12);
    near(s.nodes["two"].temperature_k, 22., 1e-12);
    near(s.nodes["bath"].load_w, 3., 1e-12);
    near(s.links["T[1]"].heat_w, 2., 1e-12);
}

#[test]
fn residual_gas_kennard_and_blanket_scaling() {
    let gas = |pressure_pa| Law::Gas {
        area_m2: 0.6 * PI,
        other_area_m2: 0.8 * PI,
        accommodation: 1.,
        other_accommodation: 0.4,
        pressure_pa,
        omega_w_m2_pa_k: 2.13,
    };
    let reference = 0.1473724809790329; // 2 to 80 K, 1 m of concentric tubing.
    for p in [0., 1e-6, 1e-3, 1e-1] {
        near(
            gas(p).heat_flow_w(2., 80.).unwrap(),
            -p * 1000. * reference,
            1e-13,
        );
    }
    let blanket = |layers| Law::Mli {
        area_m2: 0.8 * PI,
        layers,
        alpha_w_m2_k2: 1.401e-4,
        beta_w_m2_k4: 3.741e-9,
    };
    near(
        blanket(30).heat_flow_w(293., 80.).unwrap(),
        2.674085654400191,
        1e-13,
    );
    near(
        blanket(0).heat_flow_w(293., 80.).unwrap(),
        31. * 2.674085654400191,
        1e-12,
    );
}

#[test]
fn power_law_and_wiedemann_franz() {
    let k = Material::Power {
        k_ref_w_mk: 2.,
        t_ref_k: 5.,
        exponent: 3.,
    };
    near(k.integral(0., 10.).unwrap(), 40., 1e-12);
    near(k.integral(10., 5.).unwrap(), -37.5, 1e-12);
    let l = Law::WiedemannFranz {
        resistance_ohm: 1e-4,
        lorenz_w_ohm_k2: 2.44e-8,
    };
    near(l.heat_flow_w(20., 4.).unwrap(), 2.44e-4 * 192., 1e-15);
}

#[test]
fn nist_quadrature_matches_independent_adaptive_integration() {
    // SciPy quad with the published fits evaluated using explicit powers.
    for (rrr, reference) in [
        (50, 161223.8132274664),
        (100, 194330.63341445723),
        (150, 216903.46038336927),
        (300, 266946.9972953877),
        (500, 314961.49726844265),
    ] {
        let k = Material::Ofhc { rrr };
        near(k.integral(4., 300.).unwrap(), reference, reference * 2e-10);
        near(k.integral(300., 4.).unwrap(), -reference, reference * 2e-10);
    }
    for (k, reference) in [
        (Material::Stainless304 {}, 717.5940482071169),
        (Material::Aluminum6061 {}, 7790.266887889659),
        (Material::BerylliumCopper {}, 3263.3689823341383),
    ] {
        near(k.integral(4., 120.).unwrap(), reference, reference * 1e-10);
    }
    for t in [4., 20., 80., 300.] {
        near(
            Material::Ofhc { rrr: 50 }.conductivity(t).unwrap(),
            Material::EffectiveCopper { rrr: 50. }
                .conductivity(t)
                .unwrap(),
            1e-12,
        );
    }
}

#[test]
fn cooler_interpolates_and_fails_when_overloaded() {
    let mut stage = Node::free("finger", 35.);
    stage.cooler = Some(vec![[30., 0.], [40., 5.], [45., 8.]]);
    stage.power_w = 6.5;
    let mut net = Network {
        nodes: vec![stage],
        ..Default::default()
    };
    let r = net.solve().unwrap();
    near(r.nodes["finger"].temperature_k, 42.5, 1e-12);
    near(r.nodes["finger"].removed_w, 6.5, 1e-12);
    net.nodes[0].power_w = 9.;
    assert!(net.solve().unwrap_err().to_string().contains("capacity"));
}

#[test]
fn cooling_exponential_and_step_refinement() {
    let mut mass = Node::free("mass", 100.);
    mass.capacity_j_per_k = Some(Capacity::Constant(4.));
    let net = Network {
        nodes: vec![Node::fixed("bath", 20.), mass],
        links: vec![Link::new(
            "g",
            "mass",
            "bath",
            Law::Conductance { w_per_k: 2. },
        )],
        ..Default::default()
    };
    let s = net.compile().unwrap();
    let error = |n| {
        let r = s
            .transient(2. / n as f64, n, SolverOptions::default())
            .unwrap();
        let end = r.last().unwrap();
        near(end.time_s.unwrap(), 2., 1e-14);
        let t = end.nodes["mass"].temperature_k;
        near(t, 20. + 80. * (1. + 1. / n as f64).powi(-(n as i32)), 1e-10);
        assert!(r.iter().all(|s| s.imbalance_w.abs() < 2e-11));
        (t - 20. - 80. / std::f64::consts::E).abs()
    };
    assert!(error(200) < 0.51 * error(100));
}

#[test]
fn isolated_transient_integrates_heat_capacity_across_knots() {
    let mut mass = Node::free("mass", 2.);
    mass.power_w = 12.;
    mass.capacity_j_per_k = Some(Capacity::Table(vec![[1., 2.], [3., 6.], [8., 16.]]));
    let net = Network {
        nodes: vec![mass],
        ..Default::default()
    };
    assert!(net.solve().is_err());
    let r = net
        .compile()
        .unwrap()
        .transient(1., 1, SolverOptions::default())
        .unwrap();
    // C=2T, 12 J raises T from 2 to 4.
    near(r[0].nodes["mass"].temperature_k, 4., 1e-11);
    near(r[0].nodes["mass"].stored_w, 12., 1e-11);
}

#[test]
fn effective_copper_stays_positive_and_matches_tabulated_purities() {
    // The 50-curve residual correction alone gives a negative k at RRR 500, 4 K.
    let ratios = [50, 100, 150, 300, 500];
    for r in ratios {
        let estimated = Material::EffectiveCopper { rrr: r as f64 };
        let known = Material::Ofhc { rrr: r };
        for t in [4., 8., 60., 175., 300.] {
            near(
                estimated.conductivity(t).unwrap(),
                known.conductivity(t).unwrap(),
                1e-10,
            );
        }
        near(
            estimated.integral(4., 300.).unwrap(),
            known.integral(4., 300.).unwrap(),
            1e-8,
        );
    }
    for step in 0..=296 {
        let t = 4. + step as f64;
        for ab in ratios.windows(2) {
            let [a, b] = [ab[0], ab[1]];
            let mid = 2. / (1. / (a as f64) + 1. / (b as f64));
            let ka = Material::Ofhc { rrr: a }.conductivity(t).unwrap();
            let kb = Material::Ofhc { rrr: b }.conductivity(t).unwrap();
            let km = Material::EffectiveCopper { rrr: mid }
                .conductivity(t)
                .unwrap();
            assert!(km > 0.);
            near(1. / km, 0.5 * (1. / ka + 1. / kb), 1e-14);
        }
        for r in [1.0, 30., 37., 49.99, 50.01, 300.1, 490., 499.9] {
            assert!(
                Material::EffectiveCopper { rrr: r }
                    .conductivity(t)
                    .unwrap()
                    > 0.
            );
        }
    }
}
