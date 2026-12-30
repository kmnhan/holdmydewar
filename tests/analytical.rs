//! Closed forms first. Each reference result can be obtained analytically.
use holdmydewar::{Enclosure, Geometry, Law, Link, Material, Network, Node, Surface};
use std::f64::consts::PI;
const SB: f64 = 5.670374419e-8;

fn close(got: f64, expected: f64, tol: f64) {
    assert!(
        (got - expected).abs() <= tol,
        "{got:.14e} != {expected:.14e} (abs tol {tol})"
    );
}

fn rod(k: Material, a: f64, l: f64) -> Law {
    Law::Solid {
        material: k,
        geometry: Geometry::Rod {
            area_m2: a,
            length_m: l,
        },
    }
}

#[test]
fn constant_k_bar_and_reverse_direction() {
    let bar = rod(Material::constant(10.), 0.001, 0.2);
    close(bar.heat_flow_w(100., 20.).unwrap(), 4., 1e-14);
    close(bar.heat_flow_w(20., 100.).unwrap(), -4., 1e-14);
    close(bar.heat_flow_w(10., 10.).unwrap(), 0., 0.);
}

#[test]
fn steep_property_tables_preserve_the_last_value_and_small_intervals() {
    let model = Material::Table {
        points: vec![[1., 1e8], [4., 1e-10]],
    };
    assert_eq!(model.conductivity(4.).unwrap(), 1e-10);
    let a = 4. - 1e-12;
    let dt = 4. - a;
    let slope = (1e8 - 1e-10) / 3.;
    let expected = (1e-10 + 0.5 * slope * dt) * dt;
    close(model.integral(a, 4.).unwrap(), expected, expected * 1e-14);
    close(model.integral(4., a).unwrap(), -expected, expected * 1e-14);
}

#[test]
fn integrated_property_preserves_a_small_slope_near_a_knot() {
    // The first interval has mean conductivity s. Its endpoint slopes
    // are s and z. At distance d below 2 K the Hermite derivative is
    // z + (s-z) d (4-3d), with mean z + (s-z) d (2-d) up to the knot.
    let (s, z) = (1000., 2e-5);
    let model = Material::IntegralTable {
        points: vec![[1., -s], [2., 0.], [3., z / 2.]],
    };
    for t in [2. - f64::EPSILON, 2. - 1e-10, 1.7, 1.] {
        let d = 2. - t;
        let k = z + (s - z) * d * (4. - 3. * d);
        let integral = d * (z + (s - z) * d * (2. - d));
        close(model.conductivity(t).unwrap(), k, k * 1e-14);
        close(model.integral(t, 2.).unwrap(), integral, integral * 1e-14);
        close(model.integral(2., t).unwrap(), -integral, integral * 1e-14);
    }
}

#[test]
fn many_tabulated_material_queries_preserve_the_reference_and_input_order() {
    // k(T) = 2T, so the exact integral from a to T is (T-a)(T+a).
    let anchor = 512.125;
    let mut input = holdmydewar::query::MaterialQuery {
        material: Material::Table {
            points: (1..=1024)
                .map(|i| [f64::from(i), 2. * f64::from(i)])
                .collect(),
        },
        temperatures_k: vec![
            1.,
            1024.,
            2.,
            anchor,
            811.5,
            2.,
            anchor + 1e-10,
            anchor - 1e-10,
        ],
        reference_k: Some(anchor),
    };
    for (sample, &t) in input.sample().unwrap().iter().zip(&input.temperatures_k) {
        assert_eq!(sample.temperature_k, t);
        assert_eq!(sample.k_w_mk, 2. * t);
        let expected = (t - anchor) * (t + anchor);
        close(sample.integral_w_m, expected, 1e-13 * expected.abs());
    }
    input.temperatures_k.push(1025.);
    assert!(input.sample().is_err());
}

#[test]
fn isolated_heat_input_accumulates_even_below_the_step_tolerances() {
    use holdmydewar::Capacity;

    // An isolated part gains P dt / C kelvins per step. The last case
    // adds less than one representable temperature interval per step.
    for (start, power, capacity, dt, steps) in [
        (4., 2_f64.powi(-38), 2_f64.powi(-10), 1., 1024),
        (300., 0.1, 100., 0.001, 1000),
        (300., -1e-12, 100., 1., 1024),
    ] {
        for cap in [
            Capacity::Constant(capacity),
            Capacity::Table(vec![[1., capacity], [start, capacity], [400., capacity]]),
        ] {
            let mut body = Node::free("body", start);
            body.power_w = power;
            body.capacity_j_per_k = Some(cap);
            let states = Network {
                nodes: vec![body],
                ..Default::default()
            }
            .compile()
            .unwrap()
            .transient(dt, steps, Default::default())
            .unwrap();
            for (index, state) in states.iter().enumerate() {
                let expected = start + (index + 1) as f64 * dt * power / capacity;
                let part = &state.nodes["body"];
                close(part.temperature_k, expected, start * f64::EPSILON);
                close(part.stored_w, power, power.abs() * 1e-12);
                close(state.imbalance_w, 0., power.abs() * 1e-12);
            }
        }
    }
}

#[test]
fn small_steps_with_linear_heat_capacity_match_the_enthalpy_change() {
    use holdmydewar::Capacity;

    // C(T) = T J/K. The energy change in joules is (T² - T0²) / 2.
    let mut body = Node::free("body", 300.);
    body.power_w = -0.3;
    body.capacity_j_per_k = Some(Capacity::Table(vec![
        [200., 200.],
        [299.999995, 299.999995],
        [310., 310.],
    ]));
    let states = Network {
        nodes: vec![body],
        ..Default::default()
    }
    .compile()
    .unwrap()
    .transient(0.001, 500, Default::default())
    .unwrap();
    for state in states {
        let t = (90000. - 0.6 * state.time_s.unwrap()).sqrt();
        close(state.nodes["body"].temperature_k, t, 1e-13);
        close(state.nodes["body"].stored_w, -0.3, 1e-11);
    }
}

#[test]
fn radiative_cooldown_with_linear_heat_capacity_conserves_enthalpy() {
    use holdmydewar::{Capacity, SolverOptions};
    // c T dT/dt = -sigma A T^4. At time 3c/(2 sigma A T0²)
    // the exact temperature has halved. Cross a tabulated capacity knot.
    let (initial, c, area) = (100., 0.004, 0.01);
    let mut body = Node::free("body", initial);
    body.capacity_j_per_k = Some(Capacity::Table(vec![
        [20., 20. * c],
        [77., 77. * c],
        [120., 120. * c],
    ]));
    let net = Network {
        nodes: vec![body, Node::fixed("sky", 0.)],
        links: vec![Link::new(
            "radiation",
            "body",
            "sky",
            Law::EffectiveRadiation {
                exchange_area_m2: area,
            },
        )],
        ..Default::default()
    };
    let solver = net.compile().unwrap();
    let duration = 1.5 * c / (SB * area * initial.powi(2));
    let error = |steps| {
        let dt = duration / steps as f64;
        let states = solver
            .transient(dt, steps, SolverOptions::default())
            .unwrap();
        let mut energy = 0.;
        for state in &states {
            let t = state.nodes["body"].temperature_k;
            energy += state.nodes["sky"].load_w * dt;
            close(energy, 0.5 * c * (initial * initial - t * t), 1e-8);
        }
        (states.last().unwrap().nodes["body"].temperature_k - initial / 2.).abs()
    };
    let coarse = error(512);
    let fine = error(1024);
    assert!(fine < 0.03 && fine < 0.51 * coarse, "{coarse}, {fine}");
}

#[test]
fn radial_shells_match_integrated_fourier_law() {
    let shell = |geometry| Law::Solid {
        material: Material::constant(2.),
        geometry,
    };
    let tube = shell(Geometry::RadialCylinder {
        inner_radius_m: 0.01,
        outer_radius_m: 0.02,
        length_m: 0.5,
    });
    close(
        tube.heat_flow_w(40., 10.).unwrap(),
        60. * PI / 2f64.ln(),
        1e-12,
    );
    let sphere = shell(Geometry::RadialSphere {
        inner_radius_m: 0.01,
        outer_radius_m: 0.02,
    });
    close(
        sphere.heat_flow_w(40., 10.).unwrap(),
        4. * PI * 60. / 50.,
        1e-13,
    );
}

#[test]
fn temperature_dependent_bar_has_quadratic_temperature_potential() {
    // k(T)=2T. The midpoint satisfies T_mid^2=(T1^2+T2^2)/2.
    let mut net = Network {
        nodes: vec![
            Node::fixed("a", 4.),
            Node::free("m", 10.),
            Node::fixed("b", 20.),
        ],
        ..Default::default()
    };
    let half = rod(
        Material::Table {
            points: vec![[1., 2.], [8., 16.], [20., 40.]],
        },
        0.01,
        0.5,
    );
    net.links = vec![
        Link::new("left", "a", "m", half.clone()),
        Link::new("right", "m", "b", half),
    ];
    let r = net.solve().unwrap();
    close(r.nodes["m"].temperature_k, 208f64.sqrt(), 1e-9);
    close(r.nodes["a"].load_w, 3.84, 1e-10);
    close(r.nodes["b"].load_w, -3.84, 1e-10);
}

#[test]
fn one_end_cooled_strip_with_uniform_heat_matches_parabola() {
    // Unit length, 0.1 m wide and 1 mm thick, k=100, flux=2 W/m².
    let n = 20;
    let mut net = Network::default();
    for i in 0..=n {
        let name = i.to_string();
        let mut node = if i == 0 {
            Node::fixed(&name, 40.)
        } else {
            Node::free(&name, 43.)
        };
        node.power_w = 0.2 / n as f64 * if i == 0 || i == n { 0.5 } else { 1. };
        net.nodes.push(node);
        if i > 0 {
            net.links.push(Link::new(
                &name,
                &(i - 1).to_string(),
                &name,
                rod(Material::constant(100.), 1e-4, 1. / n as f64),
            ));
        }
    }
    let r = net.solve().unwrap();
    for i in 0..=n {
        let x = i as f64 / n as f64;
        close(
            r.nodes[&i.to_string()].temperature_k,
            40. + 20. * (x - x * x / 2.),
            1e-10,
        );
    }
    close(r.nodes["0"].load_w, 0.2, 1e-12);
}

#[test]
fn grey_plates_and_black_orifice() {
    let law = Law::Radiation {
        area_m2: 2.,
        emissivity: 0.25,
        other_area_m2: 2.,
        other_emissivity: 0.5,
    };
    let q = 2. * SB * (300f64.powi(4) - 80f64.powi(4)) / 5.;
    close(law.heat_flow_w(300., 80.).unwrap(), q, 1e-12);
    let hole = Law::EffectiveRadiation {
        exchange_area_m2: 1e-4,
    };
    close(
        hole.heat_flow_w(293., 0.).unwrap(),
        1e-4 * SB * 293f64.powi(4),
        1e-14,
    );
}

#[test]
fn diffuse_enclosure_matches_concentric_cylinders_including_outer_self_view() {
    let mut net = Network {
        nodes: vec![Node::fixed("shell", 293.), Node::fixed("core", 2.)],
        ..Default::default()
    };
    net.enclosures.push(Enclosure {
        name: "annulus".into(),
        surfaces: vec![
            Surface::new("core", 0.6 * PI, 0.12),
            Surface::new("shell", PI, 0.2),
        ],
        view_factors: vec![vec![0., 1.], vec![0.6, 0.4]],
    });
    let expected = SB * 0.6 * PI * (293f64.powi(4) - 16.) / (1. / 0.12 + 0.6 * (1. / 0.2 - 1.));
    let r = net.solve().unwrap();
    close(r.nodes["core"].load_w, expected, 1e-11);
    close(r.nodes["shell"].load_w, -expected, 1e-11);
}

#[test]
fn nearly_reflecting_plates_retain_their_exchange_area() {
    // Express the three resistances in series without subtracting any
    // nearly equal radiosities. Slightly rounded rows can represent self-view.
    for eps in [1., 0.04, 1e-8, 1e-12, 1e-16, 1e-40] {
        for f in [1., 1. - 2.0e-10, 0.25] {
            let mut enclosure = Enclosure {
                name: "plates".into(),
                surfaces: vec![Surface::new("a", 1., eps), Surface::new("b", 1., eps)],
                view_factors: vec![vec![0., f], vec![f, 0.]],
            };
            if f < 0.5 {
                enclosure.view_factors[0][0] = 1. - f;
                enclosure.view_factors[1][1] = 1. - f;
            }
            let expected = 1. / (2. * ((1. - eps) / eps) + 1. / f);
            let areas = enclosure.exchange_areas().unwrap();
            close(areas[0][1], expected, expected * 3e-15);
            assert_eq!(areas[0][1], areas[1][0]);
        }
    }
}

#[test]
fn small_black_opening_sets_the_load_in_a_reflective_cavity() {
    // A tiny black opening sees the whole diffuse wall, which sees
    // itself except for the fraction occupied by the opening.
    let opening = 1e-12;
    let e = 2e-12;
    let enclosure = Enclosure {
        name: "orifice".into(),
        surfaces: vec![
            Surface::new("black", opening, 1.),
            Surface::new("wall", 1., e),
        ],
        view_factors: vec![vec![0., 1.], vec![opening, 1. - opening]],
    };
    let expected = opening / (1. + opening * (1. - e) / e);
    let g = enclosure.exchange_areas().unwrap();
    close(g[0][1], expected, 3e-15 * expected);
}

#[test]
fn floating_screen_halves_radiation() {
    let mut net = Network {
        nodes: vec![
            Node::fixed("room", 300.),
            Node::free("screen", 50.),
            Node::fixed("lid", 4.),
        ],
        ..Default::default()
    };
    let plates = Law::Radiation {
        area_m2: 1.,
        emissivity: 0.1,
        other_area_m2: 1.,
        other_emissivity: 0.1,
    };
    net.links = vec![
        Link::new("front", "room", "screen", plates.clone()),
        Link::new("back", "screen", "lid", plates),
    ];
    let r = net.solve().unwrap();
    close(
        r.nodes["screen"].temperature_k,
        ((300f64.powi(4) + 4f64.powi(4)) / 2.).sqrt().sqrt(),
        1e-9,
    );
    close(
        r.nodes["lid"].load_w,
        SB * (300f64.powi(4) - 4f64.powi(4)) / 38.,
        1e-10,
    );
    assert!(r.max_residual_w < 1e-10);
}

#[test]
fn mixed_conduction_and_radiation_recover_prescribed_equilibrium() {
    // Choose a heater so the thermal balance vanishes at exactly 10 K.
    let mut stage = Node::free("stage", 60.);
    let incoming = 0.002 * SB * (80f64.powi(4) - 10f64.powi(4));
    stage.power_w = 0.01 * (10. - 4.) - incoming;
    let net = Network {
        nodes: vec![Node::fixed("shield", 80.), stage, Node::fixed("bath", 4.)],
        links: vec![
            Link::new(
                "IR",
                "shield",
                "stage",
                Law::EffectiveRadiation {
                    exchange_area_m2: 0.002,
                },
            ),
            Link::new(
                "rod",
                "stage",
                "bath",
                rod(Material::constant(10.), 0.0001, 0.1),
            ),
        ],
        ..Default::default()
    };
    let s = net.solve().unwrap();
    close(s.nodes["stage"].temperature_k, 10., 1e-9);
    close(s.links["IR"].heat_w, incoming, 1e-12);
    close(s.nodes["bath"].removed_w, 0.06, 1e-11);
    close(s.imbalance_w, 0., 1e-11);
}

#[test]
fn three_surface_cavity_with_one_ideal_diffuse_reflector() {
    // Each equal-area face in an infinitely long triangular prism sees
    // half of each of the other two faces. Half of the reflected half
    // returns to its sender. The black-to-black exchange factor is 3/4.
    let cavity = Enclosure {
        name: "triangle".into(),
        surfaces: vec![
            Surface::new("a", 1., 1.),
            Surface::new("b", 1., 1.),
            Surface::new("c", 1., 0.),
        ],
        view_factors: vec![vec![0., 0.5, 0.5], vec![0.5, 0., 0.5], vec![0.5, 0.5, 0.]],
    };
    let g = cavity.exchange_areas().unwrap();
    close(g[0][1], 0.75, 1e-14);
    close(g[1][0], 0.75, 1e-14);
    close(g[2][0] + g[2][1], 0., 0.);
}

#[test]
fn stiff_joint_transfers_the_applied_heat_at_small_temperature_drops() {
    use holdmydewar::Capacity;

    for (power, g) in [(0.01, 1e4), (1e-8, 1e6), (1e-12, 1e-3)] {
        let capacity = 0.01;
        let mut tip = Node::free("tip", 300.);
        tip.power_w = power;
        tip.capacity_j_per_k = Some(Capacity::Constant(capacity));
        let model = Network {
            nodes: vec![Node::fixed("bath", 300.), tip],
            links: vec![Link::new(
                "joint",
                "tip",
                "bath",
                Law::Conductance { w_per_k: g },
            )],
            ..Default::default()
        };
        let solver = model.compile().unwrap();
        let steady = solver.solve(Default::default()).unwrap();
        close(steady.nodes["tip"].temperature_k, 300. + power / g, 6e-14);
        close(steady.links["joint"].heat_w, power, power * 1e-12);
        // Backward Euler at dt = 1 s gives ΔT = P / (G + C / dt).
        let step = solver
            .transient(1., 1, Default::default())
            .unwrap()
            .remove(0);
        close(
            step.links["joint"].heat_w,
            power * g / (g + capacity),
            power * 1e-12,
        );
        close(
            step.nodes["tip"].stored_w,
            power * capacity / (g + capacity),
            power * 1e-12,
        );
    }
}

#[test]
fn a_condensed_solid_preserves_small_terms_in_its_port_balance() {
    // Q_A = 2 (5 - 4) - 10^-17 (7 - 4) - (6 - 4) W.
    let n = Network {
        nodes: vec![
            Node::fixed("ref", 4.),
            Node::fixed("a", 5.),
            Node::fixed("b", 7.),
            Node::fixed("c", 6.),
        ],
        solids: vec![holdmydewar::mesh::Solid {
            name: "part".into(),
            reference: "ref".into(),
            ports: vec!["a".into(), "b".into(), "c".into()],
            shape_m: vec![
                vec![2., -1e-17, -1.],
                vec![-1e-17, 1., 0.],
                vec![-1., 0., 2.],
            ],
            material: Material::constant(1.),
        }],
        ..Default::default()
    };
    let result = n.solve().unwrap();
    close(result.links["part[0]"].heat_w, -3e-17, 1e-30);
    close(result.nodes["a"].removed_w, 3e-17, 1e-30);
}

#[test]
fn picowatt_equilibrium_is_not_confused_with_a_small_residual() {
    // A one-picowatt heater raises a weakly anchored sample by a full K.
    // The heat imbalance is already below the default absolute tolerance.
    let mut sample = Node::free("sample", 1.);
    sample.power_w = 1e-12;
    let mut n = Network {
        nodes: vec![Node::fixed("sink", 1.), sample],
        links: vec![Link::new(
            "support",
            "sample",
            "sink",
            Law::Conductance { w_per_k: 1e-12 },
        )],
        ..Network::default()
    };
    let s = n.solve().unwrap();
    close(s.nodes["sample"].temperature_k, 2., 1e-9);
    close(s.nodes["sink"].load_w, 1e-12, 1e-21);
    // More difficult case with a much stronger joint in a floating pair.
    // Scaling by each node's diagonal alone misses the common temperature shift.
    n.nodes.push(Node::free("platform", 1.));
    n.links[0].from = "platform".into();
    n.links.push(Link::new(
        "mount",
        "sample",
        "platform",
        Law::Conductance { w_per_k: 1e-5 },
    ));
    let s = n.solve().unwrap();
    close(s.nodes["sample"].temperature_k, 2.0000001, 1e-8);
    close(s.nodes["sink"].load_w, 1e-12, 1e-20);
}

#[test]
fn weak_bath_path_survives_elimination_of_much_stronger_joints() {
    // In a series chain every link carries the heater power. The drop
    // across the support is 1 K. Across a joint it is at most 10^-15 K.
    for power in [1e-12, 1e-14, 1e-16, 1e-18] {
        for length in [2, 3, 6] {
            let mut model = Network::default();
            model.nodes.push(Node::fixed("bath", 4.));
            let mut previous = "bath".to_owned();
            for i in 0..length {
                let name = format!("part {i}");
                let mut part = Node::free(&name, 4.);
                if i + 1 == length {
                    part.power_w = power;
                }
                let g = if i == 0 { power } else { 1000. };
                model.nodes.push(part);
                model.links.push(Link::new(
                    &name,
                    &name,
                    &previous,
                    Law::Conductance { w_per_k: g },
                ));
                previous = name;
            }
            for _ in 0..2 {
                let result = model.solve().unwrap();
                close(result.nodes["part 0"].temperature_k, 5., 1e-12);
                for link in result.links.values() {
                    close(link.heat_w, power, power * 1e-9);
                }
                model.nodes.reverse();
                model.links.reverse();
            }
        }
    }
}

#[test]
fn balanced_loads_do_not_hide_a_weak_support_in_either_link_order() {
    // The heater and cooler balance each other. The support must carry
    // zero heat. A 40 µK error gives 4e-17 W, below half an ulp at 1 W.
    let mut warm = Node::free("warm", 4.00004);
    warm.power_w = 1.;
    let mut cold = Node::free("cold", 3.00004);
    cold.power_w = -1.;
    let mut n = Network {
        nodes: vec![warm, cold, Node::fixed("bath", 4.)],
        links: vec![
            Link::new(
                "support",
                "warm",
                "bath",
                Law::Conductance { w_per_k: 1e-12 },
            ),
            Link::new("strap", "warm", "cold", Law::Conductance { w_per_k: 1. }),
        ],
        ..Default::default()
    };
    for _ in 0..2 {
        let result = n.solve().unwrap();
        close(result.nodes["warm"].temperature_k, 4., 1e-8);
        close(result.nodes["cold"].temperature_k, 3., 1e-8);
        close(result.links["support"].heat_w, 0., 1e-20);
        n.links.reverse();
    }
}

#[test]
fn a_small_bath_load_survives_cancellation_of_larger_flows() {
    let n = Network {
        nodes: vec![
            Node::fixed("warm", 5.),
            Node::fixed("bath", 4.),
            Node::fixed("cold", 3.),
        ],
        links: vec![
            Link::new("in", "warm", "bath", Law::Conductance { w_per_k: 1. }),
            Link::new("weak", "warm", "bath", Law::Conductance { w_per_k: 1e-17 }),
            Link::new("out", "bath", "cold", Law::Conductance { w_per_k: 1. }),
        ],
        ..Default::default()
    };
    let result = n.solve().unwrap();
    close(result.nodes["bath"].load_w, 1e-17, 1e-30);
    close(result.nodes["bath"].removed_w, 1e-17, 1e-30);
}

#[test]
fn radiation_cools_a_conductively_linked_pair_from_zero_initial_guesses() {
    // An initially cold pair has nonzero joint conductance but no common-mode
    // derivative to the sky. The equilibrium still has a unique closed form.
    for power in [0.01, 1e-12, 1e-27] {
        let mut device = Node::free("device", 0.);
        device.power_w = power;
        let mut n = Network {
            nodes: vec![device, Node::free("emitter", 0.), Node::fixed("sky", 0.)],
            links: vec![
                Link::new(
                    "joint",
                    "device",
                    "emitter",
                    Law::Conductance { w_per_k: 0.005 },
                ),
                Link::new(
                    "IR",
                    "emitter",
                    "sky",
                    Law::EffectiveRadiation {
                        exchange_area_m2: 0.5,
                    },
                ),
            ],
            ..Default::default()
        };
        let t = (power / (0.5 * SB)).powf(0.25);
        for _ in 0..2 {
            let s = n.solve().unwrap();
            close(s.nodes["emitter"].temperature_k, t, 2e-8);
            close(s.nodes["device"].temperature_k, t + power / 0.005, 2e-8);
            close(s.links["joint"].heat_w, power, power * 1e-6);
            close(s.nodes["sky"].load_w, power, power * 1e-6);
            n.nodes.reverse();
        }
    }
}

#[test]
fn radiatively_cooled_body_approaches_a_zero_kelvin_sink() {
    let n = Network {
        nodes: vec![Node::fixed("sky", 0.), Node::free("object", 300.)],
        links: vec![Link::new(
            "IR",
            "object",
            "sky",
            Law::EffectiveRadiation {
                exchange_area_m2: 1e-5,
            },
        )],
        ..Default::default()
    };
    let s = n.solve().unwrap();
    close(s.nodes["object"].temperature_k, 0., 1e-7);
}
