//! Linear tetrahedra must reproduce an affine temperature potential on any
//! conforming subdivision of a rectangular bar, including rotated copies.
use holdmydewar::mesh::{Mesh, Port};
use holdmydewar::{Material, Network, Node};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol, "{a} vs {b} abs tolerance {tol}");
}

fn bar(nx: usize, ny: usize, nz: usize, intercept: bool) -> Mesh {
    let mut vertices_m = vec![];
    let mut tetrahedra = vec![];
    let mut ends: Vec<Port> = ["cold", "warm", "tap"]
        .into_iter()
        .take(if intercept { 3 } else { 2 })
        .map(|s| Port {
            node: s.into(),
            vertices: vec![],
        })
        .collect();
    let strides = [1, nx + 1, (nx + 1) * (ny + 1)];
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                let a = vertices_m.len();
                if i == 0 {
                    ends[0].vertices.push(a);
                }
                if i == nx {
                    ends[1].vertices.push(a);
                }
                if intercept && 2 * i == nx {
                    ends[2].vertices.push(a);
                }
                vertices_m.push([
                    0.1 * i as f64 / nx as f64,
                    0.02 * j as f64 / ny as f64,
                    0.05 * k as f64 / nz as f64,
                ]);
                if i == nx || j == ny || k == nz {
                    continue;
                }
                for [u, v, w] in [
                    [0, 1, 2],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 1, 0],
                    [0, 2, 1],
                    [2, 0, 1],
                ] {
                    let b = a + strides[u];
                    let c = b + strides[v];
                    tetrahedra.push([a, b, c, c + strides[w]]);
                }
            }
        }
    }
    Mesh {
        name: "bar".into(),
        vertices_m,
        tetrahedra,
        ports: ends,
        material: Material::constant(10.),
        ..Default::default()
    }
}

#[test]
fn tetrahedral_bar_matches_fourier_on_coarse_fine_and_rotated_meshes() {
    // A/L=0.02*0.05/0.10=0.01 m. The 1x1x1 case has no interior DOFs.
    for n in [1, 2, 8, 16] {
        let mut m = bar(n, 3, 4, false);
        for p in &mut m.vertices_m {
            let [x, y, z] = *p;
            *p = [0.8 * x + 0.6 * y + 0.1, 0.8 * y - 0.6 * x - 0.3, z];
        }
        let r = m.reduce().unwrap();
        close(r.solid.shape_m[0][0], 0.01, 2e-10);
        let net = Network {
            nodes: vec![Node::fixed("cold", 4.), Node::fixed("warm", 44.)],
            solids: vec![r.solid],
            ..Default::default()
        };
        let s = net.solve().unwrap();
        close(s.nodes["cold"].load_w, 4., 1e-7);
        close(s.imbalance_w, 0., 1e-10);
    }
}

#[test]
fn three_port_solid_recovers_two_series_rods_with_nonlinear_k() {
    let mut m = bar(10, 3, 2, true);
    m.material = Material::Table {
        points: vec![[1., 2.], [100., 200.]],
    };
    let r = m.reduce().unwrap();
    for (row, want) in r.solid.shape_m.iter().zip([[0.02, -0.02], [-0.02, 0.04]]) {
        for (&a, b) in row.iter().zip(want) {
            close(a, b, 1e-10);
        }
    }
    let net = Network {
        nodes: vec![
            Node::fixed("cold", 4.),
            Node::fixed("warm", 20.),
            Node::free("tap", 8.),
        ],
        solids: vec![r.solid],
        ..Default::default()
    };
    let s = net.solve().unwrap();
    close(s.nodes["tap"].temperature_k, 208f64.sqrt(), 1e-7);
    close(s.nodes["cold"].load_w, 3.84, 1e-7);
}

#[test]
fn fail_on_bad_tetrahedra_overlap_floating_islands_and_no_convergence() {
    let mut m = bar(2, 1, 1, false);
    m.tetrahedra[0][0] = 1000;
    assert!(m.reduce().is_err());
    let mut m = bar(2, 1, 1, false);
    m.tetrahedra[0][0] = m.tetrahedra[0][1];
    assert!(m.reduce().is_err());
    let mut m = bar(2, 1, 1, false);
    m.ports[1].vertices.push(0);
    assert!(m.reduce().is_err());
    let mut m = bar(2, 1, 1, false);
    let n = m.vertices_m.len();
    m.vertices_m
        .extend([[2., 0., 0.], [2., 1., 0.], [2., 0., 1.], [3., 0., 0.]]);
    m.tetrahedra.push([n, n + 1, n + 2, n + 3]);
    assert!(m.reduce().is_err());
    let mut m = bar(6, 3, 4, false);
    m.max_iterations = 1;
    assert!(m.reduce().is_err());
}

#[test]
fn edge_and_point_touching_tetrahedra_do_not_make_a_thermal_joint() {
    // Only a shared face has nonzero contact area in this volume model.
    for shared in [1, 2] {
        let mut mesh = Mesh {
            vertices_m: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            tetrahedra: vec![[0, 1, 2, 3]],
            ..Default::default()
        };
        let mut other = [0, 1, 2, 3];
        for (i, point) in [[-1., 0., 0.], [0., -1., 0.], [0., 0., -1.]]
            .into_iter()
            .enumerate()
            .skip(shared - 1)
        {
            other[i + 1] = mesh.vertices_m.len();
            mesh.vertices_m.push(point);
        }
        mesh.tetrahedra.push(other);
        mesh.ports = vec![
            Port {
                node: "hot".into(),
                vertices: vec![2, 3],
            },
            Port {
                node: "cold".into(),
                vertices: other[2..].to_vec(),
            },
        ];
        let err = mesh.reduce().unwrap_err().to_string();
        assert!(err.contains("face"), "{err}");
    }
}

#[test]
fn adjacent_cells_must_occupy_opposite_sides_of_a_face() {
    let mut mesh = bar(1, 1, 1, false);
    // Boundary triangle on x=0. An added apex on the positive side
    // overlaps an existing tetrahedron even when its ordering is reversed.
    mesh.vertices_m.push([0.04, 0.01, 0.04]);
    mesh.tetrahedra.push([0, 6, 2, 8]);
    let err = mesh.reduce().unwrap_err().to_string();
    assert!(err.contains("overlap"), "{err}");
    mesh.vertices_m[8][0] = -0.04;
    mesh.reduce().unwrap();
    mesh.vertices_m.push([-0.07, 0.01, 0.03]);
    mesh.tetrahedra.push([0, 2, 6, 9]);
    assert!(mesh
        .reduce()
        .unwrap_err()
        .to_string()
        .contains("non-manifold"));
}

#[test]
fn free_reference_has_correct_nonlinear_jacobian_and_domain() {
    let mut m = bar(8, 2, 2, true);
    m.ports.swap(0, 2);
    m.material = Material::Table {
        points: vec![[1., 2.], [100., 200.]],
    };
    let mut net = Network {
        nodes: vec![
            Node::fixed("cold", 4.),
            Node::fixed("warm", 20.),
            Node::free("tap", 6.),
        ],
        solids: vec![m.reduce().unwrap().solid],
        ..Default::default()
    };
    net.nodes[2].power_w = 0.68;
    let s = net.solve().unwrap();
    close(s.nodes["tap"].temperature_k, 15., 1e-7);
    close(s.nodes["cold"].load_w, 4.18, 1e-7);
    close(s.imbalance_w, 0., 1e-10);
    net.nodes[2].initial_k = Some(0.);
    assert!(net.compile().is_err());
    net.nodes[2].initial_k = Some(1.);
    net.nodes[0].fixed_k = Some(0.);
    assert!(net.compile().is_err());
}

#[test]
fn radial_quarter_shell_converges_to_logarithmic_solution() {
    use std::f64::consts::FRAC_PI_2;
    let exact = FRAC_PI_2 * 0.05 / 2f64.ln();
    let mut last = 1.;
    for n in [2, 4, 8, 16] {
        let mut mesh = bar(n, 2 * n, 1, false);
        for [x, y, _] in &mut mesh.vertices_m {
            let r = 0.10 + *x;
            let theta = FRAC_PI_2 * (*y / 0.02);
            (*x, *y) = (r * theta.cos(), r * theta.sin());
        }
        let s = mesh.reduce().unwrap();
        let error = (s.solid.shape_m[0][0] / exact - 1.).abs();
        assert!(
            error < 0.35 * last,
            "relative error {error} at n={n} after {last}"
        );
        last = error;
    }
    assert!(last < 0.001);
}

#[test]
fn temperature_and_flux_profiles_follow_the_analytic_rod() {
    // Area 0.001 m², length 0.1 m, k(T)=2T. T² is affine, q is constant.
    let mut m = bar(12, 2, 3, false);
    m.material = Material::Power {
        k_ref_w_mk: 2.,
        t_ref_k: 1.,
        exponent: 1.,
    };
    let ends = std::collections::BTreeMap::from([("cold".into(), 4.), ("warm".into(), 20.)]);
    let r = m.field(&ends).unwrap();
    assert_eq!(r.temperature_k.len(), m.vertices_m.len());
    assert_eq!(r.heat_flux_w_m2.len(), m.tetrahedra.len());
    for (point, t) in m.vertices_m.iter().zip(&r.temperature_k) {
        close(*t, (16. + 384. * point[0] / 0.1).sqrt(), 1.0e-7);
    }
    for &[x, y, z] in &r.heat_flux_w_m2 {
        close(x, -3840., 1.0e-4);
        close(y, 0., 1.0e-4);
        close(z, 0., 1.0e-4);
    }
    close(r.port_heat_w["warm"], 3.84, 1.0e-7);
    close(r.port_heat_w["cold"], -3.84, 1.0e-7);
    close(r.imbalance_w, 0., 1.0e-7);
    // Rotate a constant-k copy. The heat-flux vector rotates with the solid.
    m.material = Material::constant(10.);
    for [x, y, _] in &mut m.vertices_m {
        (*x, *y) = (0.8 * *x + 0.6 * *y, -0.6 * *x + 0.8 * *y);
    }
    let r = m.field(&ends).unwrap();
    close(r.volume_mean_k, 12., 1.0e-7);
    for &[x, y, z] in &r.heat_flux_w_m2 {
        close(x, -1280., 1.0e-4);
        close(y, 960., 1.0e-4);
        close(z, 0., 1.0e-4);
    }
}

#[test]
fn field_and_reduced_power_agree_at_every_port_for_variable_copper() {
    let mut m = bar(10, 2, 3, true);
    m.material = Material::Ofhc { rrr: 100 };
    let ends = std::collections::BTreeMap::from([
        ("warm".into(), 280.),
        ("tap".into(), 60.),
        ("cold".into(), 4.),
    ]);
    let r = m.field(&ends).unwrap();
    let n = Network {
        nodes: ends.iter().map(|(k, &v)| Node::fixed(k, v)).collect(),
        solids: vec![m.reduce().unwrap().solid],
        ..Default::default()
    }
    .solve()
    .unwrap();
    for (k, q) in r.port_heat_w {
        close(q, -n.nodes[&k].load_w, 1.0e-5);
    }
    let u_tap = m.material.integral(4., 60.).unwrap();
    let u_hot = m.material.integral(4., 280.).unwrap();
    for ([x, _, _], t) in m.vertices_m.iter().zip(r.temperature_k) {
        let expected = if *x < 0.05 {
            x * u_tap / 0.05
        } else {
            u_tap + (x - 0.05) * (u_hot - u_tap) / 0.05
        };
        close(m.material.integral(4., t).unwrap(), expected, 1.0e-4);
    }
}

#[test]
fn isothermal_field_has_no_flux_and_requires_the_right_port_names() {
    let m = bar(6, 1, 1, false);
    let mut ends = std::collections::BTreeMap::from([("cold".into(), 4.), ("warm".into(), 4.)]);
    let r = m.field(&ends).unwrap();
    assert!(r.temperature_k.iter().all(|&t| t == 4.));
    assert!(r.heat_flux_w_m2.iter().all(|&q| q == [0.; 3]));
    assert_eq!(r.iterations, 0);
    ends.insert("unknown".into(), 5.);
    assert!(m.field(&ends).is_err());
    ends.remove("warm");
    assert!(m.field(&ends).is_err());
    ends.remove("unknown");
    assert!(m.field(&ends).is_err());
}

// Uniform heat intensity on an entire end, with two triangles per rectangle.
fn end_face(m: &Mesh, x: f64) -> Vec<[usize; 3]> {
    m.tetrahedra
        .iter()
        .filter_map(|tet| {
            let ids = tet
                .iter()
                .copied()
                .filter(|&v| (m.vertices_m[v][0] - x).abs() < 1e-12)
                .collect::<Vec<_>>();
            ids.try_into().ok()
        })
        .collect()
}

#[test]
fn whole_face_flux_preserves_a_linear_potential_with_or_without_a_clamp() {
    use holdmydewar::mesh::Patch;
    for clamped in [true, false] {
        let mut m = bar(6, 2, 3, false);
        m.material = Material::Power {
            k_ref_w_mk: 2.,
            t_ref_k: 1.,
            exponent: 1.,
        };
        m.ports.pop();
        if !clamped {
            m.ports.clear();
            m.patches.push(Patch::Surface {
                node: "cold".into(),
                triangles: end_face(&m, 0.),
            });
        }
        m.patches.push(Patch::Surface {
            node: "warm".into(),
            triangles: end_face(&m, 0.1),
        });
        let reduced = m.reduce().unwrap();
        close(reduced.surface_area_m2["warm"], 0.001, 1e-15);
        close(reduced.solid.shape_m[0][0], 0.01, 1e-10);
        let mut warm = Node::free("warm", 10.);
        warm.power_w = 3.84;
        let model = Network {
            nodes: vec![Node::fixed("cold", 4.), warm],
            solids: vec![reduced.solid],
            ..Default::default()
        };
        let r = model.solve().unwrap();
        close(r.nodes["warm"].temperature_k, 20., 2e-7);
        close(r.nodes["cold"].load_w, 3.84, 2e-8);
        let field = m
            .field(&[("cold".into(), 4.), ("warm".into(), 20.)].into())
            .unwrap();
        for (xyz, t) in m.vertices_m.iter().zip(field.temperature_k) {
            close(t, (16. + 384. * xyz[0] / 0.1).sqrt(), 1e-6);
        }
        close(field.port_heat_w["warm"], 3.84, 1e-7);
        close(field.port_heat_w["cold"], -3.84, 1e-7);
        close(field.imbalance_w, 0., 1e-7);
    }
}

#[test]
fn volume_heat_converges_to_parabolic_solution_and_recovers_a_hotspot() {
    // U=T², T(0)=T(L)=4 K. At total power 2.4 W, max U=46,
    // mean U=36. The interior exceeds *all* effective port temperatures.
    use holdmydewar::mesh::Patch;
    let mut prev = f64::INFINITY;
    for nx in [4, 8, 16, 32] {
        let mut m = bar(nx, 2, 2, false);
        m.material = Material::Power {
            k_ref_w_mk: 2.,
            t_ref_k: 1.,
            exponent: 1.,
        };
        m.patches.push(Patch::Volume {
            node: "heater".into(),
            elements: None,
        });
        let reduction = m.reduce().unwrap();
        close(reduction.heated_volume_m3["heater"], 1e-4, 1e-15);
        let mut heater = Node::free("heater", 5.);
        heater.power_w = 2.4;
        let n = Network {
            nodes: vec![Node::fixed("cold", 4.), Node::fixed("warm", 4.), heater],
            solids: vec![reduction.solid],
            ..Default::default()
        };
        let r = n.solve().unwrap();
        close(r.nodes["cold"].load_w, 1.2, 2e-7);
        close(r.nodes["warm"].load_w, 1.2, 2e-7);
        let mean = r.nodes["heater"].temperature_k;
        let full = m
            .field(
                &r.nodes
                    .iter()
                    .map(|(k, v)| (k.clone(), v.temperature_k))
                    .collect(),
            )
            .unwrap();
        close(full.port_heat_w["heater"], 2.4, 2e-7);
        close(full.imbalance_w, 0., 1e-7);
        let peak = full.temperature_k.iter().copied().fold(0., f64::max);
        assert!(peak > mean);
        let error = (mean - 6.).abs();
        assert!(
            error < prev * 0.45,
            "mean {mean} at {nx}, previous error {prev}"
        );
        prev = error;
        if nx == 32 {
            close(mean, 6., 0.003);
            close(peak, 46_f64.sqrt(), 0.01);
        }
    }
}

#[test]
fn heat_patch_geometry_rejects_internal_duplicate_or_dependent_loads() {
    use holdmydewar::mesh::Patch;
    let mut m = bar(1, 1, 1, false);
    m.ports.pop();
    for bad in [
        vec![],
        vec![[0, 1, 7]],
        vec![[0, 1, 99]],
        vec![[1, 3, 7], [7, 1, 3]],
        vec![[0, 2, 6]],
    ] {
        m.patches = vec![Patch::Surface {
            node: "heat".into(),
            triangles: bad,
        }];
        assert!(m.reduce().is_err(), "{:?}", m.patches);
    }
    for bad in [vec![], vec![7], vec![1, 1]] {
        m.patches = vec![Patch::Volume {
            node: "heat".into(),
            elements: Some(bad),
        }];
        assert!(m.reduce().is_err());
    }
    m.patches = ["heater", "copy"]
        .into_iter()
        .map(|s| Patch::Volume {
            node: s.to_string(),
            elements: None,
        })
        .collect();
    assert!(m.reduce().is_err());
    m.patches = vec![Patch::Volume {
        node: "cold".into(),
        elements: None,
    }];
    assert!(m.reduce().is_err());
}

#[test]
fn nonuniform_heating_splits_by_the_centroid_of_each_load() {
    // The unit adjoint for the warm port is x/L even in full 3D. Thus
    // the warm port takes x_centroid/L of each watt generated in the bar.
    use holdmydewar::mesh::Patch;
    let mut m = bar(10, 1, 1, false);
    let top = 22;
    let triangles = (0..2)
        .flat_map(|j| {
            let a = top + j;
            [[a, a + 1, a + 12], [a, a + 12, a + 11]]
        })
        .collect();
    m.patches = vec![
        Patch::Surface {
            node: "window".into(),
            triangles,
        },
        Patch::Volume {
            node: "coil".into(),
            elements: Some((36..60).collect()),
        },
    ];
    m.material = Material::Power {
        k_ref_w_mk: 2.,
        t_ref_k: 1.,
        exponent: 1.,
    };
    let ends = std::collections::BTreeMap::from([("cold".into(), 10.), ("warm".into(), 10.)]);
    let loads = std::collections::BTreeMap::from([("window".into(), 2.), ("coil".into(), 0.5)]);
    let f = m.field_with_loads(&ends, &loads).unwrap();
    close(f.port_heat_w["cold"], -1.9, 1e-8);
    close(f.port_heat_w["warm"], -0.6, 1e-8);
    close(f.imbalance_w, 0., 1e-8);
    // T_eff=sqrt(mean(T²)) exceeds mean(T) on a nonisothermal region.
    assert!(f.patch_k["window"] > f.patch_mean_k["window"] + 1e-4);
    let reduced = m.reduce().unwrap();
    close(reduced.surface_area_m2["window"], 4e-4, 1e-15);
    close(reduced.heated_volume_m3["coil"], 4e-5, 1e-15);
    let mut nodes = ends
        .iter()
        .map(|(name, &t)| Node::fixed(name, t))
        .collect::<Vec<_>>();
    for (k, &w) in &loads {
        let mut node = Node::free(k, 12.);
        node.power_w = w;
        nodes.push(node);
    }
    let r = Network {
        nodes,
        solids: vec![reduced.solid],
        ..Default::default()
    }
    .solve()
    .unwrap();
    close(r.nodes["warm"].load_w, 0.6, 1e-7);
    close(r.nodes["cold"].load_w, 1.9, 1e-7);
    for (key, &temp) in &f.patch_k {
        close(r.nodes[key].temperature_k, temp, 1e-7);
    }
    let inverted = m
        .field(
            &r.nodes
                .into_iter()
                .map(|(name, n)| (name, n.temperature_k))
                .collect(),
        )
        .unwrap();
    for (&t, &s) in f.temperature_k.iter().zip(&inverted.temperature_k) {
        close(t, s, 1e-7);
    }
}

#[test]
fn prescribed_loads_check_cooling_material_limits_and_patch_names() {
    use holdmydewar::mesh::Patch;
    let mut m = bar(8, 1, 1, false);
    m.ports.pop();
    m.patches.push(Patch::Surface {
        node: "flux".into(),
        triangles: end_face(&m, 0.1),
    });
    m.material = Material::Table {
        points: vec![[4., 10.], [40., 10.]],
    };
    let t = std::collections::BTreeMap::from([("cold".into(), 20.)]);
    let load = |v| std::collections::BTreeMap::from([("flux".into(), v)]);
    for q in [-1.6, -1., 0., 1., 2.] {
        let f = m.field_with_loads(&t, &load(q)).unwrap();
        close(f.patch_k["flux"], 20. + q * 10., 1e-6);
        close(f.port_heat_w["cold"], -q, 1e-8);
    }
    for q in [-1.61, 2.01, f64::NAN] {
        assert!(m.field_with_loads(&t, &load(q)).is_err());
    }
    assert!(m
        .field_with_loads(&t, &[("wrong".into(), 1.)].into())
        .is_err());
    assert!(m.field_with_loads(&t, &Default::default()).is_err());
}
