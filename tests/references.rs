//! Cross-check handbook data against independent calculations.
use holdmydewar::{Law, Material, Network};
use serde_json::json;
fn close(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} vs {y}, tolerance {tol}");
}

#[test]
fn nist_conductivities_and_full_range_integrals() {
    // Independently evaluated from the NIST coefficient tables with explicit
    // powers and adaptive Gauss-Kronrod quadrature. Check both the local
    // value at 20 K and the integral over the published equation range.
    use Material::*;
    for (material, low, high, k20, integral) in [
        (Ofhc { rrr: 50 }, 4., 300., 1367.8548114538, 161223.81322747),
        (
            Ofhc { rrr: 100 },
            4.,
            300.,
            2422.5102645365,
            194330.63341446,
        ),
        (
            Ofhc { rrr: 150 },
            4.,
            300.,
            3244.6298472375,
            216903.46038337,
        ),
        (
            Ofhc { rrr: 300 },
            4.,
            300.,
            5052.2674265958,
            266946.99729539,
        ),
        (
            Ofhc { rrr: 500 },
            4.,
            300.,
            6574.8772407168,
            314961.49726844,
        ),
        (Aluminum6061 {}, 1., 300., 28.427547626449, 32334.912817154),
        (Stainless304 {}, 1., 300., 2.1686224062946, 3031.28583842),
        (
            BerylliumCopper {},
            1.,
            120.,
            10.662934066982,
            3266.7812007708,
        ),
        (G10Normal {}, 10., 300., 0.15642186966597, 111.16098640934),
        (G10Warp {}, 12., 300., 0.19817257390259, 161.68761894319),
    ] {
        close(material.conductivity(20.).unwrap(), k20, k20 * 1e-11);
        close(
            material.integral(low, high).unwrap(),
            integral,
            integral * 1e-11,
        );
        close(
            material.integral(high, low).unwrap(),
            -integral,
            integral * 1e-11,
        );
    }
}

#[test]
fn solid_heat_flows_match_independent_quadrature_across_temperature_ranges() {
    // Composite Simpson integration in log T. The solver uses Gauss
    // integration in T. A shape factor of 1 m gives the heat flow in W.
    fn reference(m: &Material, lo: f64, hi: f64) -> f64 {
        let n = 8192;
        let step = ((hi - lo) / lo).ln_1p() / f64::from(n);
        let f = |t| t * m.conductivity(t).unwrap();
        let mut total = f(lo) + f(hi);
        for i in 1..n {
            let t = (lo * (step * f64::from(i)).exp()).clamp(lo, hi);
            total += if i % 2 == 0 { 2. } else { 4. } * f(t);
        }
        total * step / 3.
    }
    use Material::*;
    for (material, start, end) in [
        (Ofhc { rrr: 500 }, 4., 300.),
        (EffectiveCopper { rrr: 73. }, 4., 300.),
        (HustCopper { rrr_273: 120. }, 1., 300.),
        (Aluminum6061 {}, 1., 300.),
        (Stainless304 {}, 1., 300.),
        (BerylliumCopper {}, 1., 120.),
        (G10Normal {}, 10., 300.),
        (G10Warp {}, 12., 300.),
    ] {
        let law = Law::Solid {
            material: material.clone(),
            geometry: holdmydewar::Geometry::ShapeFactor { factor_m: 1. },
        };
        for (lo, hi) in [
            (start, end),
            (1.3 * start, end - 3.5),
            (2. * start, 8. * start),
            (2. * start - 1e-10, 2. * start + 1e-10),
        ] {
            let q = reference(&material, lo, hi);
            close(law.heat_flow_w(hi, lo).unwrap(), q, 1e-11 * q);
            close(law.heat_flow_w(lo, hi).unwrap(), -q, 1e-11 * q);
            close(law.heat_flow_w(hi, hi).unwrap(), 0., 0.);
        }
    }
}

#[test]
fn integral_table_is_exact_at_knots_and_invariant_to_reference_offset() {
    // At an interior point the derivative is the conductivity, not the
    // integral value. A material with constant k is exact on any subdivision.
    let model = |offset| {
        serde_json::from_value::<Material>(json!({"kind":"integral_table",
        "points":[[2.,offset],[3.,offset+7.],[6.,offset+28.],[20.,offset+126.]]}))
        .unwrap()
    };
    for input in [model(0.), model(1e8)] {
        close(input.conductivity(2.7).unwrap(), 7., 1e-14);
        close(input.integral(2.3, 15.7).unwrap(), 7. * 13.4, 1e-12);
        close(input.integral(20., 3.).unwrap(), -119., 1e-13);
        let x = 3.4;
        let y = x + 1e-10;
        close(input.integral(x, y).unwrap(), 7. * (y - x), 1e-20);
        assert!(input.integral(0., 2.).is_err());
        assert!(input.conductivity(21.).is_err());
    }
}

#[test]
fn steep_potential_data_stay_monotone_without_overshoot() {
    let p = [
        [1., 0.],
        [2., 0.1],
        [5., 400.],
        [10., 400.01],
        [28., 401.],
        [30., 900.],
    ];
    let m: Material = serde_json::from_value(json!({"kind":"integral_table","points":p})).unwrap();
    for win in p.windows(2) {
        let ([x0, y0], [x1, y1]) = (win[0], win[1]);
        close(m.integral(x0, x1).unwrap(), y1 - y0, 1e-12);
        for j in 1..100 {
            let x = x0 + (x1 - x0) * j as f64 / 100.;
            let k = m.conductivity(x).unwrap();
            let f = m.integral(1., x).unwrap();
            assert!(k > 0. && f > y0 && f < y1);
            close(k, m.integral(x - 1e-6, x + 1e-6).unwrap() / 2e-6, 1e-6);
            close(f + m.integral(x, 30.).unwrap(), 900., 1e-10);
        }
    }
    for rows in [
        json!([[1, 0], [1, 1]]),
        json!([[1, 1], [2, 1]]),
        json!([[1, 3], [2, 1]]),
    ] {
        let m: Material =
            serde_json::from_value(json!({"kind":"integral_table","points":rows})).unwrap();
        assert!(m.integral(1., 2.).is_err());
    }
}

#[test]
fn ekin_dipper_matches_rounded_heat_budget() {
    // Ekin §2.9.1, pp. 73–75. Values in W. The current-lead pair is
    // a separate 0.5 A × 84 mW/A input at the bath.
    let n: Network = serde_json::from_str(include_str!("../examples/ekin.json")).unwrap();
    let s = n.solve().unwrap();
    close(s.links["tube"].heat_w, 0.051, 0.0005);
    close(s.links["copper instrumentation"].heat_w, 0.0274, 0.00005);
    close(s.links["thermometer proxy"].heat_w, 0.00035, 0.000005);
    close(s.nodes["bath"].applied_w, 0.042, 1e-15);
    close(s.nodes["bath"].load_w, 0.12, 0.002);
    close(1.4 * s.nodes["bath"].load_w, 0.17, 0.001);
    close(s.imbalance_w, 0., 1e-15);
}

#[test]
fn force_and_differential_contact_conductance_integrate_across_the_joint() {
    let contact = |g: f64, t: f64, p: f64, ratio: f64, max: f64| {
        serde_json::from_value::<Law>(json!({
            "kind":"power_contact","g_ref_w_per_k":g,"force_ratio":ratio,
            "temperature":{"t_ref_k":t,"exponent":p,"min_k":1.,"max_k":max}
        }))
        .unwrap()
    };
    let law = contact(2., 2., 1., 0.5, 10.);
    close(law.heat_flow_w(9., 1.).unwrap(), 20., 1e-12);
    close(law.heat_flow_w(1., 9.).unwrap(), -20., 1e-12);
    assert!(law.heat_flow_w(0.99, 4.).is_err());
    assert!(law.heat_flow_w(1., 10.01).is_err());
    let ekin = contact(0.01, 4.2, 1.3, 222. / 445., 4.2);
    close(
        ekin.heat_flow_w(4.2, 4.2 - 1e-6).unwrap() / 1e-6,
        0.005,
        1.2e-5,
    );
    let n:Network=serde_json::from_value(json!({
        "nodes":[{"name":"one","fixed_k":1},{"name":"junction","initial_k":2},{"name":"two","fixed_k":9}],
        "links":[{"name":"a","from":"one","to":"junction","law":law},
            {"name":"b","from":"junction","to":"two","law":law}]
    })).unwrap();
    let s = n.solve().unwrap();
    close(s.nodes["junction"].temperature_k, 41f64.sqrt(), 1e-9);
    close(s.nodes["one"].load_w, 10., 1e-10);
}

#[test]
fn kurpiers_copper_conduction_and_oxidized_shield_scales() {
    // Kurpiers §3.1.6, p. 74 and §3.1.7, pp. 76–77.
    let g = Material::Ofhc { rrr: 100 }.conductivity(5.).unwrap() * 330e-6 / 0.5;
    close(g, 0.5, 0.05);
    let law = Law::Radiation {
        area_m2: 1.,
        other_area_m2: 4. / 3.,
        emissivity: 0.2,
        other_emissivity: 0.2,
    };
    close(law.heat_flow_w(80., 4.).unwrap(), 0.3, 0.015);
}

#[test]
fn bulk_copper_below_four_kelvin_and_through_the_conductivity_peak() {
    // Check selected rows of Hust & Lankford, NBSIR 84-3007, Table 2.4.1.
    // Residuals to the integer table include its rounding and the choice
    // of resistivity conversion documented in docs/validation.md.
    for (t, values) in [
        (1., [46, 156, 471, 1574, 4726]),
        (2., [91, 312, 942, 3147, 9434]),
        (3., [137, 468, 1413, 4710, 14044]),
        (4., [183, 624, 1880, 6243, 18380]),
        (10., [454, 1520, 4343, 12172, 25496]),
        (20., [843, 2408, 5054, 8727, 11683]),
        (80., [465, 526, 549, 557, 560]),
        (90., [437, 485, 502, 508, 510]),
        (200., [391, 407, 413, 414, 415]),
        (300., [386, 397, 400, 401, 402]),
    ] {
        for (r, expected) in [30., 100., 300., 1000., 3000.].into_iter().zip(values) {
            let m = Material::HustCopper { rrr_273: r };
            close(m.conductivity(t).unwrap(), f64::from(expected), 0.53);
        }
    }
    // Independent adaptive Gauss-Kronrod integration over a cold segment
    // and the full range, including both limits of the accepted RRR range.
    for (r, cold, full) in [
        (20., 224.58725684643, 125931.67483086),
        (100., 1169.94737396019, 194682.04428075),
        (300., 3531.27525468003, 270518.28286316),
        (1000., 11770.6925303078, 405516.11031562),
        (3000., 35080.5493755391, 606997.24981625),
    ] {
        let m = Material::HustCopper { rrr_273: r };
        close(m.integral(1., 4.).unwrap(), cold, 1e-11 * cold);
        close(m.integral(300., 1.).unwrap(), -full, 1e-11 * full);
        assert!(m.conductivity(0.999).is_err());
        assert!(m.integral(1., 301.).is_err());
    }
    for r in [19., 3001., f64::NAN] {
        assert!(Material::HustCopper { rrr_273: r }.validate().is_err());
    }
    assert!(Material::Ofhc { rrr: 100 }.conductivity(3.).is_err());
}

#[test]
fn low_temperature_strap_and_contact_are_in_series_with_a_coupled_head() {
    let net: Network = serde_json::from_str(include_str!("../examples/copper_strap.json")).unwrap();
    let solution = net.solve().unwrap();
    let t = |n: &str| solution.nodes[n].temperature_k;
    close(solution.nodes["first"].removed_w, 10., 1e-10);
    close(solution.nodes["second"].removed_w, 0.125, 1e-10);
    close(t("first"), 27.05, 1e-10);
    close(t("second"), 2.475, 1e-10);
    // G = 0.05 T. At Q = 0.025 W, T_shoe² - T_second² = 1.
    close(t("shoe"), (2.475_f64.powi(2) + 1.).sqrt(), 1e-10);
    // Separate scalar solve by Brent's method with adaptive quadrature.
    close(t("payload"), 2.899590351448467, 1e-10);
    for link in ["cold joint", "strap"] {
        close(solution.links[link].heat_w, 0.025, 1e-11);
    }
}
