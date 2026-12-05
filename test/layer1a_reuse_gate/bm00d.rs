//! BM-00d: 3D Thermoelasticity, Linear Initial Stress & Timoshenko Hollow Cylinder `p_obs`
//! Targets: `fem::element::{ThermalStrain, Solid::thermal_load, Solid::initial_stress_load}`

use crate::common::*;

#[test]
fn bm00d_free_and_constrained_thermal_expansion() {
    let (e_mod, nu, alpha, delta_t) = (200_000.0_f64, 0.3_f64, 1.2e-5_f64, 100.0_f64);
    let expected_sigma_xx = analytical_constrained_thermal_stress(e_mod, alpha, delta_t);
    assert!((expected_sigma_xx + 240.0).abs() < 1e-12);

    let mut m = build_hex20_block(1, 1, 1, 10.0, 10.0, 10.0);
    m.add_material(
        "therm",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: e_mod, poisson: nu }),
            thermal: Some(model::Thermal {
                expansion: Some(model::Directional::Isotropic(alpha)),
                reference_temperature: 0.0,
                ..model::Thermal::default()
            }),
            ..model::Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        model::Section {
            set: "all".into(),
            material: "therm".into(),
            kind: model::SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(model::Step::new("Step", model::Procedure::Static {}), None).unwrap();

    let mut x0 = Vec::new();
    let mut x1 = Vec::new();
    let mut y0 = Vec::new();
    let mut z0 = Vec::new();
    let mut all_n = Vec::new();
    for (&lbl, node) in m.nodes() {
        all_n.push(lbl);
        if node.xyz[0].abs() < 1e-12 { x0.push(lbl); }
        if (node.xyz[0] - 10.0).abs() < 1e-12 { x1.push(lbl); }
        if node.xyz[1].abs() < 1e-12 { y0.push(lbl); }
        if node.xyz[2].abs() < 1e-12 { z0.push(lbl); }
    }
    m.add_set("all_n", model::Set { nodes: all_n, ..model::Set::default() }).unwrap();
    m.add_load("heat", model::Load::Temperature { target: model::Target::Set("all_n".into()), value: delta_t }).unwrap();
    m.set_load_active("Step", "heat", true).unwrap();

    // Case 1: Free expansion
    for (name, nodes, vals) in [
        ("x0", x0.clone(), [Some(0.0), None, None, None, None, None]),
        ("y0", y0.clone(), [None, Some(0.0), None, None, None, None]),
        ("z0", z0.clone(), [None, None, Some(0.0), None, None, None]),
    ] {
        m.add_set(name, model::Set { nodes, ..model::Set::default() }).unwrap();
        m.add_boundary_condition(
            name,
            model::BoundaryCondition::Displacement { target: model::Target::Set(name.into()), values: vals },
        )
        .unwrap();
        m.set_boundary_condition_active("Step", name, true).unwrap();
    }
    let res_free = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();
    for s in &res_free.stress {
        for &c in s {
            assert!(
                c.abs() / expected_sigma_xx.abs() < TOL_FREE_THERMAL_STRESS,
                "free thermal stress={c}"
            );
        }
    }

    // Case 2: Axially constrained bar (fix x=0 and x=10 in x)
    m.add_set("x1", model::Set { nodes: x1, ..model::Set::default() }).unwrap();
    m.add_boundary_condition(
        "x1",
        model::BoundaryCondition::Displacement {
            target: model::Target::Set("x1".into()),
            values: [Some(0.0), None, None, None, None, None],
        },
    )
    .unwrap();
    m.set_boundary_condition_active("Step", "x1", true).unwrap();
    let res_bar = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();
    for s in &res_bar.stress {
        let err = relative_error(s[0], expected_sigma_xx);
        assert!(err < TOL_CONSTRAINED_THERMAL, "bar sigma_xx={}, err={err}", s[0]);
    }
}

#[test]
fn bm00d_linear_initial_stress_static_equilibrium() {
    // Uniform initial stress sigma_yy = 200.0 MPa with y=0 and y=H clamped in y:
    // exact static equilibrium with zero displacement.
    let w = 100.0_f64;
    let h = 200.0_f64;
    let sigma_0 = 200.0_f64;
    let mut m = build_hex20_block(4, 2, 1, w, h, 20.0);
    m.add_material(
        "steel",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: 206_000.0, poisson: 0.3 }),
            ..model::Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        model::Section {
            set: "all".into(),
            material: "steel".into(),
            kind: model::SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(model::Step::new("Step", model::Procedure::Static {}), None).unwrap();

    let mut stress_map = std::collections::BTreeMap::new();
    let mut min_node = 1_u32;
    let mut y0_nodes = Vec::new();
    let mut yh_nodes = Vec::new();
    let mut z0_nodes = Vec::new();
    for (&lbl, node) in m.nodes() {
        stress_map.insert(lbl, [0.0, sigma_0, 0.0, 0.0, 0.0, 0.0]);
        if lbl == 1 { min_node = lbl; }
        if node.xyz[1].abs() < 1e-12 { y0_nodes.push(lbl); }
        if (node.xyz[1] - h).abs() < 1e-12 { yh_nodes.push(lbl); }
        if node.xyz[2].abs() < 1e-12 { z0_nodes.push(lbl); }
    }
    m.set_initial_field(
        "res_stress",
        model::InitialField::Stress { values: stress_map, source: "uniform".into() },
    )
    .unwrap();
    m.add_set("y0", model::Set { nodes: y0_nodes, ..model::Set::default() }).unwrap();
    m.add_set("yh", model::Set { nodes: yh_nodes, ..model::Set::default() }).unwrap();
    m.add_set("z0", model::Set { nodes: z0_nodes, ..model::Set::default() }).unwrap();
    m.add_set("pin_x", model::Set { nodes: vec![min_node], ..model::Set::default() }).unwrap();
    for (name, vals) in [
        ("y0", [None, Some(0.0), None, None, None, None]),
        ("yh", [None, Some(0.0), None, None, None, None]),
        ("z0", [None, None, Some(0.0), None, None, None]),
        ("pin_x", [Some(0.0), None, None, None, None, None]),
    ] {
        m.add_boundary_condition(
            name,
            model::BoundaryCondition::Displacement { target: model::Target::Set(name.into()), values: vals },
        )
        .unwrap();
        m.set_boundary_condition_active("Step", name, true).unwrap();
    }

    let res = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();
    let max_u = res.displacement.iter().flat_map(|u| u.iter()).map(|v| v.abs()).fold(0.0_f64, f64::max);
    assert!(max_u < TOL_FORCE_BALANCE, "max_u={max_u}");
}

#[test]
fn bm00d_timoshenko_hollow_cylinder_and_p_obs() {
    let (r_i, r_o, e_mod, nu, alpha, delta_t) = (100.0, 200.0, 200_000.0, 0.3, 1.2e-5, -200.0);

    let solve_cylinder = |nr: usize, nt: usize| -> (f64, f64, f64) {
        let mut m = model::Model::default();
        let dtheta = std::f64::consts::FRAC_PI_2 / (nt as f64);
        let dr = (r_o - r_i) / (nr as f64);
        let dz = (r_o - r_i) / (nr as f64);
        let node_id = |ir: usize, it: usize, iz: usize| -> u32 {
            (iz * (nt + 1) * (nr + 1) + it * (nr + 1) + ir + 1) as u32
        };
        let (mut x0, mut y0, mut z_all) = (Vec::new(), Vec::new(), Vec::new());
        let mut temp_map = std::collections::BTreeMap::new();
        for iz in 0..=1 {
            let z = (iz as f64) * dz;
            for it in 0..=nt {
                let th = (it as f64) * dtheta;
                for ir in 0..=nr {
                    let r = r_i + (ir as f64) * dr;
                    let lbl = node_id(ir, it, iz);
                    m.set_node(lbl, [r * th.cos(), r * th.sin(), z]).unwrap();
                    let t_val = delta_t * (r_o / r).ln() / (r_o / r_i).ln();
                    temp_map.insert(lbl, t_val);
                    if it == nt { x0.push(lbl); }
                    if it == 0 { y0.push(lbl); }
                    z_all.push(lbl);
                }
            }
        }
        let mut elems = Vec::with_capacity(nr * nt);
        let mut elbl = 1_u32;
        for it in 0..nt {
            for ir in 0..nr {
                let conn = vec![
                    node_id(ir, it, 0),
                    node_id(ir + 1, it, 0),
                    node_id(ir + 1, it + 1, 0),
                    node_id(ir, it + 1, 0),
                    node_id(ir, it, 1),
                    node_id(ir + 1, it, 1),
                    node_id(ir + 1, it + 1, 1),
                    node_id(ir, it + 1, 1),
                ];
                m.set_element(elbl, model::ElementKind::Hex8, conn).unwrap();
                elems.push(elbl);
                elbl += 1;
            }
        }
        m.add_set("all", model::Set { elements: elems, ..model::Set::default() }).unwrap();
        m.add_set("x0", model::Set { nodes: x0, ..model::Set::default() }).unwrap();
        m.add_set("y0", model::Set { nodes: y0, ..model::Set::default() }).unwrap();
        m.add_set("z_all", model::Set { nodes: z_all, ..model::Set::default() }).unwrap();
        m.add_material(
            "therm",
            model::Material {
                elastic: Some(model::Elastic::Isotropic { young: e_mod, poisson: nu }),
                thermal: Some(model::Thermal {
                    expansion: Some(model::Directional::Isotropic(alpha)),
                    reference_temperature: 0.0,
                    ..model::Thermal::default()
                }),
                ..model::Material::default()
            },
        )
        .unwrap();
        m.add_section(
            "solid",
            model::Section {
                set: "all".into(),
                material: "therm".into(),
                kind: model::SectionKind::Solid {},
                formulation: model::Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_step(model::Step::new("Step", model::Procedure::Static {}), None).unwrap();
        for (name, vals) in [
            ("x0", [Some(0.0), None, None, None, None, None]),
            ("y0", [None, Some(0.0), None, None, None, None]),
            ("z_all", [None, None, Some(0.0), None, None, None]),
        ] {
            m.add_boundary_condition(
                name,
                model::BoundaryCondition::Displacement { target: model::Target::Set(name.into()), values: vals },
            )
            .unwrap();
            m.set_boundary_condition_active("Step", name, true).unwrap();
        }
        // Apply nodal temperatures via per-node Load::Temperature
        for (lbl, t_val) in temp_map {
            let sname = format!("t_{lbl}");
            m.add_set(&sname, model::Set { nodes: vec![lbl], ..model::Set::default() }).unwrap();
            m.add_load(&sname, model::Load::Temperature { target: model::Target::Set(sname.clone()), value: t_val }).unwrap();
            m.set_load_active("Step", &sname, true).unwrap();
        }
        let res = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();
        let mid_node = (nr / 2 + 1) as u32; // r = 150 mm, theta = 0
        let idx = res.nodes.iter().position(|&n| n == mid_node).unwrap();
        let s = res.stress[idx];
        (s[0], s[1], s[2])
    };

    let (sr_ex, st_ex, sz_ex) = timoshenko_hollow_cylinder_thermal(150.0, r_i, r_o, e_mod, nu, alpha, delta_t);
    let mut errs = Vec::new();
    for &n in &[16_usize, 32, 64] {
        let (sr, st, sz) = solve_cylinder(n, n);
        if n == 64 {
            assert!(relative_error(sr, sr_ex) < TOL_THERMAL_CYLINDER, "sr={sr}, exact={sr_ex}");
            assert!(relative_error(st, st_ex) < TOL_THERMAL_CYLINDER, "st={st}, exact={st_ex}");
            assert!(relative_error(sz, sz_ex) < TOL_THERMAL_CYLINDER, "sz={sz}, exact={sz_ex}");
        }
        errs.push((st - st_ex).abs());
    }
    let p_obs = observed_order_of_accuracy(errs[1], errs[2], 2.0);
    let p_th = 2.0_f64;
    assert!(
        (p_obs - p_th).abs() / p_th <= TOL_POBS_REL,
        "Timoshenko p_obs={p_obs:.3} outside ±10% of p_th={p_th} (errs={errs:?})"
    );
}
