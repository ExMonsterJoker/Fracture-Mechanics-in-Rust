//! BM-00b: Volumetric Locking Mitigation (`Formulation::Hybrid`) & 3-Mesh `p_obs`
//! Targets: `fem::element::{Solid, Formulation}`, `solver::{solve_static, solve_nonlinear}`

use crate::common::*;

fn build_lame_sector_hex8(
    nr: usize,
    ntheta: usize,
    r_i: f64,
    r_o: f64,
    p_i: f64,
    e: f64,
    nu: f64,
) -> (model::Model, Vec<u32>) {
    let mut m = model::Model::default();
    let dtheta = std::f64::consts::FRAC_PI_2 / (ntheta as f64);
    let dr = (r_o - r_i) / (nr as f64);
    let dz = (r_o - r_i) / (nr as f64);

    let node_id = |ir: usize, it: usize, iz: usize| -> u32 {
        (iz * (ntheta + 1) * (nr + 1) + it * (nr + 1) + ir + 1) as u32
    };

    let mut inner_nodes = Vec::new();
    let mut x0_nodes = Vec::new();
    let mut y0_nodes = Vec::new();
    let mut z_nodes = Vec::new();

    for iz in 0..=1 {
        let z = (iz as f64) * dz;
        for it in 0..=ntheta {
            let th = (it as f64) * dtheta;
            for ir in 0..=nr {
                let r = r_i + (ir as f64) * dr;
                let lbl = node_id(ir, it, iz);
                m.set_node(lbl, [r * th.cos(), r * th.sin(), z]).unwrap();
                if ir == 0 { inner_nodes.push(lbl); }
                if it == ntheta { x0_nodes.push(lbl); }
                if it == 0 { y0_nodes.push(lbl); }
                z_nodes.push(lbl);
            }
        }
    }

    let mut elems = Vec::with_capacity(nr * ntheta);
    let mut elbl = 1_u32;
    for it in 0..ntheta {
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
    m.add_set("x0", model::Set { nodes: x0_nodes, ..model::Set::default() }).unwrap();
    m.add_set("y0", model::Set { nodes: y0_nodes, ..model::Set::default() }).unwrap();
    m.add_set("z_all", model::Set { nodes: z_nodes, ..model::Set::default() }).unwrap();

    // Inner bore faces: 1-based face 6 of Hex8 (`x0`, nodes 3, 0, 4, 7 -> local ir=0)
    let inner_faces: Vec<model::ElementFace> = (0..ntheta)
        .map(|it| model::ElementFace { element: (it * nr + 1) as u32, face: 6_u8 })
        .collect();
    m.add_set("bore", model::Set { faces: inner_faces, ..model::Set::default() }).unwrap();

    m.add_material(
        "mat",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: e, poisson: nu }),
            ..model::Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        model::Section {
            set: "all".into(),
            material: "mat".into(),
            kind: model::SectionKind::Solid {},
            formulation: model::Formulation { hybrid: true, ..model::Formulation::default() },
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
    m.add_load("press", model::Load::Pressure { set: "bore".into(), magnitude: p_i }).unwrap();
    m.set_load_active("Step", "press", true).unwrap();

    (m, inner_nodes)
}

fn build_lame_sector_hex20(
    nr: usize,
    ntheta: usize,
    r_i: f64,
    r_o: f64,
    p_i: f64,
    e: f64,
    nu: f64,
) -> (model::Model, u32, u32) {
    let mut m = model::Model::default();
    let dtheta = std::f64::consts::FRAC_PI_2 / ((2 * ntheta) as f64);
    let dr = (r_o - r_i) / ((2 * nr) as f64);
    let dz = (r_o - r_i) / ((2 * nr) as f64);

    let mut node_map = std::collections::BTreeMap::<(usize, usize, usize), u32>::new();
    let mut next_node = 1_u32;
    let mut x0_nodes = Vec::new();
    let mut y0_nodes = Vec::new();
    let mut z_nodes = Vec::new();
    let mut bore_y0_node = 1_u32;
    let mut mid_y0_node = 1_u32;

    let mut get_node = |m: &mut model::Model, ir: usize, it: usize, iz: usize| -> u32 {
        if let Some(&lbl) = node_map.get(&(ir, it, iz)) {
            return lbl;
        }
        let r = r_i + (ir as f64) * dr;
        let th = (it as f64) * dtheta;
        let z = (iz as f64) * dz;
        let lbl = next_node;
        next_node += 1;
        m.set_node(lbl, [r * th.cos(), r * th.sin(), z]).unwrap();
        node_map.insert((ir, it, iz), lbl);
        if it == 2 * ntheta { x0_nodes.push(lbl); }
        if it == 0 { y0_nodes.push(lbl); }
        z_nodes.push(lbl);
        if ir == 0 && it == 0 && iz == 0 { bore_y0_node = lbl; }
        if ir == nr && it == 0 && iz == 0 { mid_y0_node = lbl; }
        lbl
    };

    let mut elems = Vec::with_capacity(nr * ntheta);
    let mut elbl = 1_u32;
    for it in 0..ntheta {
        for ir in 0..nr {
            let (r0, r1, r2) = (2 * ir, 2 * ir + 1, 2 * ir + 2);
            let (t0, t1, t2) = (2 * it, 2 * it + 1, 2 * it + 2);
            let (z0, z1, z2) = (0, 1, 2);
            let conn = vec![
                get_node(&mut m, r0, t0, z0),
                get_node(&mut m, r2, t0, z0),
                get_node(&mut m, r2, t2, z0),
                get_node(&mut m, r0, t2, z0),
                get_node(&mut m, r0, t0, z2),
                get_node(&mut m, r2, t0, z2),
                get_node(&mut m, r2, t2, z2),
                get_node(&mut m, r0, t2, z2),
                get_node(&mut m, r1, t0, z0),
                get_node(&mut m, r2, t1, z0),
                get_node(&mut m, r1, t2, z0),
                get_node(&mut m, r0, t1, z0),
                get_node(&mut m, r1, t0, z2),
                get_node(&mut m, r2, t1, z2),
                get_node(&mut m, r1, t2, z2),
                get_node(&mut m, r0, t1, z2),
                get_node(&mut m, r0, t0, z1),
                get_node(&mut m, r2, t0, z1),
                get_node(&mut m, r2, t2, z1),
                get_node(&mut m, r0, t2, z1),
            ];
            m.set_element(elbl, model::ElementKind::Hex20, conn).unwrap();
            elems.push(elbl);
            elbl += 1;
        }
    }

    m.add_set("all", model::Set { elements: elems, ..model::Set::default() }).unwrap();
    m.add_set("x0", model::Set { nodes: x0_nodes, ..model::Set::default() }).unwrap();
    m.add_set("y0", model::Set { nodes: y0_nodes, ..model::Set::default() }).unwrap();
    m.add_set("z_all", model::Set { nodes: z_nodes, ..model::Set::default() }).unwrap();
    let inner_faces: Vec<model::ElementFace> = (0..ntheta)
        .map(|it| model::ElementFace { element: (it * nr + 1) as u32, face: 6_u8 })
        .collect();
    m.add_set("bore", model::Set { faces: inner_faces, ..model::Set::default() }).unwrap();

    m.add_material(
        "mat",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: e, poisson: nu }),
            ..model::Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        model::Section {
            set: "all".into(),
            material: "mat".into(),
            kind: model::SectionKind::Solid {},
            formulation: model::Formulation { hybrid: true, ..model::Formulation::default() },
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
    m.add_load("press", model::Load::Pressure { set: "bore".into(), magnitude: p_i }).unwrap();
    m.set_load_active("Step", "press", true).unwrap();

    (m, bore_y0_node, mid_y0_node)
}

#[test]
fn bm00b_lame_thick_cylinder_hybrid_and_p_obs() {
    let (r_i, r_o, p_i, e) = (3.0, 9.0, 1.0, 1000.0);

    for &nu in &[0.49, 0.499, 0.4999] {
        let (u_exact, _s_rr, s_tt_exact) =
            lame_thick_cylinder_plane_strain(r_i, r_i, r_o, p_i, e, nu);
        let (m, bore_node, _) = build_lame_sector_hex20(12, 12, r_i, r_o, p_i, e, nu);
        let res = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();

        let idx0 = res.nodes.iter().position(|&n| n == bore_node).unwrap();
        let u_r = res.displacement[idx0][0].hypot(res.displacement[idx0][1]);
        let u_err = relative_error(u_r, u_exact);
        assert!(u_err < TOL_LAME_PARITY, "nu={nu}: u_r={u_r}, exact={u_exact}, err={u_err}");

        let s_tt = res.stress[idx0][1];
        let s_err = relative_error(s_tt, s_tt_exact);
        assert!(s_err < TOL_LAME_PARITY, "nu={nu}: s_tt={s_tt}, exact={s_tt_exact}, err={s_err}");
    }

    // 3-mesh h-refinement observed order-of-accuracy (p_obs) on Hex8 hybrid at nu = 0.499
    let (u_exact, _, _) = lame_thick_cylinder_plane_strain(r_i, r_i, r_o, p_i, e, 0.499);
    let mut errs = Vec::new();
    for &n in &[4_usize, 8, 16] {
        let (m, inner_nodes) = build_lame_sector_hex8(n, n, r_i, r_o, p_i, e, 0.499);
        let res = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();
        let idx0 = res.nodes.iter().position(|&id| id == inner_nodes[0]).unwrap();
        let u_r = res.displacement[idx0][0].hypot(res.displacement[idx0][1]);
        errs.push((u_r - u_exact).abs());
    }
    let p_obs = observed_order_of_accuracy(errs[1], errs[2], 2.0);
    let p_th = 2.0_f64;
    assert!(
        (p_obs - p_th).abs() / p_th <= TOL_POBS_REL,
        "Lamé p_obs={p_obs:.3} outside ±10% of p_th={p_th} (errs={errs:?})"
    );
}

#[test]
fn bm00b_cooks_membrane_near_incompressible() {
    let e_mpa = 240.565_f64;
    let q = 6.25_f64;
    let ref_uy = 6.891_f64;
    let (nx, ny) = (10_usize, 10_usize);

    for &nu in &[0.499_f64, 0.4999_f64] {
        let mut m = model::Model::default();
        let mut node_map = std::collections::BTreeMap::<(usize, usize, usize), u32>::new();
        let mut next_node = 1_u32;
        let mut x0_nodes = Vec::new();
        let mut z_nodes = Vec::new();
        let mut tip_node = 1_u32;

        let mut get_node = |m: &mut model::Model, ix: usize, iy: usize, iz: usize| -> u32 {
            if let Some(&lbl) = node_map.get(&(ix, iy, iz)) {
                return lbl;
            }
            let xi = (ix as f64) / ((2 * nx) as f64);
            let eta = (iy as f64) / ((2 * ny) as f64);
            let z = (iz as f64) * 0.5;
            let x = 48.0 * xi;
            let y_bot = 44.0 * xi;
            let y_top = 44.0 + 16.0 * xi;
            let y = y_bot + eta * (y_top - y_bot);
            let lbl = next_node;
            next_node += 1;
            m.set_node(lbl, [x, y, z]).unwrap();
            node_map.insert((ix, iy, iz), lbl);
            if ix == 0 { x0_nodes.push(lbl); }
            z_nodes.push(lbl);
            if ix == 2 * nx && iy == 2 * ny && iz == 0 { tip_node = lbl; }
            lbl
        };

        let mut all_elems = Vec::with_capacity(nx * ny);
        let mut right_faces = Vec::new();
        let mut elbl = 1_u32;
        for j in 0..ny {
            for i in 0..nx {
                let (x0, x1, x2) = (2 * i, 2 * i + 1, 2 * i + 2);
                let (y0, y1, y2) = (2 * j, 2 * j + 1, 2 * j + 2);
                let conn = vec![
                    get_node(&mut m, x0, y0, 0),
                    get_node(&mut m, x2, y0, 0),
                    get_node(&mut m, x2, y2, 0),
                    get_node(&mut m, x0, y2, 0),
                    get_node(&mut m, x0, y0, 2),
                    get_node(&mut m, x2, y0, 2),
                    get_node(&mut m, x2, y2, 2),
                    get_node(&mut m, x0, y2, 2),
                    get_node(&mut m, x1, y0, 0),
                    get_node(&mut m, x2, y1, 0),
                    get_node(&mut m, x1, y2, 0),
                    get_node(&mut m, x0, y1, 0),
                    get_node(&mut m, x1, y0, 2),
                    get_node(&mut m, x2, y1, 2),
                    get_node(&mut m, x1, y2, 2),
                    get_node(&mut m, x0, y1, 2),
                    get_node(&mut m, x0, y0, 1),
                    get_node(&mut m, x2, y0, 1),
                    get_node(&mut m, x2, y2, 1),
                    get_node(&mut m, x0, y2, 1),
                ];
                m.set_element(elbl, model::ElementKind::Hex20, conn).unwrap();
                all_elems.push(elbl);
                if i == nx - 1 {
                    right_faces.push(model::ElementFace { element: elbl, face: 4_u8 });
                }
                elbl += 1;
            }
        }

        m.add_set("all", model::Set { elements: all_elems, ..model::Set::default() }).unwrap();
        m.add_set("x0", model::Set { nodes: x0_nodes, ..model::Set::default() }).unwrap();
        m.add_set("z_all", model::Set { nodes: z_nodes, ..model::Set::default() }).unwrap();
        m.add_set("right", model::Set { faces: right_faces, ..model::Set::default() }).unwrap();
        m.add_material(
            "nh",
            model::Material {
                elastic: Some(model::Elastic::Isotropic { young: e_mpa, poisson: nu }),
                hyperelastic: Some(model::Hyperelastic::NeoHookean {}),
                ..model::Material::default()
            },
        )
        .unwrap();
        m.add_section(
            "solid",
            model::Section {
                set: "all".into(),
                material: "nh".into(),
                kind: model::SectionKind::Solid {},
                formulation: model::Formulation { hybrid: true, ..model::Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        let step = model::NonlinearStatic {
            nonlinear_geometry: true,
            initial_increment: 0.25,
            min_increment: 0.01,
            max_increment: 0.25,
            max_increments: 20,
            max_iterations: 20,
            ..model::NonlinearStatic::default()
        };
        m.add_step(model::Step::new("Step", model::Procedure::NonlinearStatic(step)), None).unwrap();
        m.add_boundary_condition(
            "clamp",
            model::BoundaryCondition::Displacement {
                target: model::Target::Set("x0".into()),
                values: [Some(0.0), Some(0.0), Some(0.0), None, None, None],
            },
        )
        .unwrap();
        m.add_boundary_condition(
            "plane_strain",
            model::BoundaryCondition::Displacement {
                target: model::Target::Set("z_all".into()),
                values: [None, None, Some(0.0), None, None, None],
            },
        )
        .unwrap();
        m.set_boundary_condition_active("Step", "clamp", true).unwrap();
        m.set_boundary_condition_active("Step", "plane_strain", true).unwrap();
        m.add_load("shear", model::Load::Traction { set: "right".into(), vector: [0.0, q, 0.0] }).unwrap();
        m.set_load_active("Step", "shear", true).unwrap();

        let res = solver::solve_nonlinear(&m, Some("Step"), &solver::Limits::default()).unwrap();
        let idx = res.nodes.iter().position(|&n| n == tip_node).unwrap();
        let uy = res.displacement[idx][1];
        let err = relative_error(uy, ref_uy);
        assert!(err < TOL_LOCKING_PARITY, "nu={nu}: uy={uy}, ref={ref_uy}, err={err}");
    }
}

#[test]
fn bm00b_elastic_plastic_pressurized_cylinder() {
    let (r_i, r_o, e, nu, sy) = (100.0, 200.0, 207_000.0, 0.3, 355.0);
    let p_target = 255.88_f64;
    let (mut m, _bore_node, mid_node) = build_lame_sector_hex20(8, 8, r_i, r_o, p_target, e, nu);
    m.replace_material(
        "mat",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: e, poisson: nu }),
            plastic: Some(model::Plastic::Bilinear {
                yield_stress: sy,
                hardening_modulus: 0.0,
                hardening: model::Hardening::Isotropic,
            }),
            ..model::Material::default()
        },
    )
    .unwrap();
    let step = model::NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: 0.25,
        min_increment: 0.01,
        max_increment: 0.25,
        max_increments: 20,
        max_iterations: 20,
        ..model::NonlinearStatic::default()
    };
    m.replace_step(model::Step::new("Step", model::Procedure::NonlinearStatic(step))).unwrap();
    for name in ["x0", "y0", "z_all"] {
        m.set_boundary_condition_active("Step", name, true).unwrap();
    }
    m.set_load_active("Step", "press", true).unwrap();
    let res = solver::solve_nonlinear(&m, Some("Step"), &solver::Limits::default()).unwrap();
    let expected_s_tt_150 = (sy / 3.0_f64.sqrt()) * (1.0 + (150.0_f64 / r_o).powi(2));
    let idx = res.nodes.iter().position(|&n| n == mid_node).unwrap();
    let s_tt = res.stress[idx][1];
    let err = relative_error(s_tt, expected_s_tt_150);
    assert!(err < TOL_LAME_PARITY, "s_tt(150)={s_tt}, expected={expected_s_tt_150}, err={err}");
}
