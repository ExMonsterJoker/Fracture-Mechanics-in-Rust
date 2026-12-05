//! BM-00e: Follower Crack-Face Pressure Contract & Elastica Cantilever
//! Targets: `fem::face::{pressure, follower_pressure}`, `solver::solve_nonlinear`

use crate::common::*;

#[test]
fn bm00e_follower_pressure_and_consistent_tangent_fd() {
    let xyz = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.5, 0.2],
        [0.0, 1.5, 0.0],
    ];
    let u = [
        [0.0, 0.0, 0.0],
        [0.1, 0.05, 0.3],
        [0.15, -0.04, 0.4],
        [0.0, 0.02, 0.1],
    ];
    let p = 12.5_f64;

    let f_dead = fem::face::pressure(&xyz, p).unwrap();
    let (f_fol, k_fol) = fem::face::follower_pressure(&xyz, &u, p).unwrap();
    let x_def: Vec<[f64; 3]> = xyz
        .iter()
        .zip(u.iter())
        .map(|(x, d)| [x[0] + d[0], x[1] + d[1], x[2] + d[2]])
        .collect();
    let f_def = fem::face::pressure(&x_def, p).unwrap();

    // Follower force must match dead pressure evaluated on deformed coords, and differ from reference dead load
    let mut diff_dead = 0.0_f64;
    for i in 0..4 {
        for c in 0..3 {
            assert!((f_fol[i][c] - f_def[i][c]).abs() < 1e-12);
            diff_dead += (f_fol[i][c] - f_dead[i][c]).powi(2);
        }
    }
    assert!(diff_dead.sqrt() > 1e-2);

    // Consistent load stiffness K = -df/du vs central finite differences
    let eps = 1e-7_f64;
    let n_dof = 12;
    let mut max_err = 0.0_f64;
    let mut ref_norm = 0.0_f64;
    for j in 0..n_dof {
        let mut u_p = u;
        let mut u_m = u;
        u_p[j / 3][j % 3] += eps;
        u_m[j / 3][j % 3] -= eps;
        let (fp, _) = fem::face::follower_pressure(&xyz, &u_p, p).unwrap();
        let (fm, _) = fem::face::follower_pressure(&xyz, &u_m, p).unwrap();
        for i in 0..n_dof {
            let k_fd = -(fp[i / 3][i % 3] - fm[i / 3][i % 3]) / (2.0 * eps);
            let k_an = k_fol[i * n_dof + j];
            max_err += (k_an - k_fd).powi(2);
            ref_norm += k_fd.powi(2);
        }
    }
    let rel_err = max_err.sqrt() / ref_norm.sqrt().max(1e-30);
    assert!(rel_err < TOL_FOLLOWER_TANGENT_FD, "follower tangent rel_err={rel_err}");
}

#[test]
fn bm00e_elastica_cantilever_follower_vs_dead() {
    let (l, b, h, e_mod, nu) = (1000.0_f64, 10.0_f64, 10.0_f64, 200_000.0_f64, 0.0_f64);
    let i_z = b * h.powi(3) / 12.0;
    let q_dimless = 10.0_f64;
    let p_mag = q_dimless * e_mod * i_z / (b * l.powi(3));

    let run_cantilever = |follower: bool| -> (f64, f64, f64) {
        let nx = 36_usize;
        let mut m = build_hex20_block(nx, 1, 1, l, h, b);
        m.add_material(
            "steel",
            model::Material {
                elastic: Some(model::Elastic::Isotropic { young: e_mod, poisson: nu }),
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

        let mut x0 = Vec::new();
        let mut tip_bot = 1_u32;
        let mut tip_top = 1_u32;
        for (&lbl, node) in m.nodes() {
            if node.xyz[0].abs() < 1e-12 {
                x0.push(lbl);
            }
            if (node.xyz[0] - l).abs() < 1e-12 && node.xyz[2].abs() < 1e-12 {
                if node.xyz[1].abs() < 1e-12 {
                    tip_bot = lbl;
                } else if (node.xyz[1] - h).abs() < 1e-12 {
                    tip_top = lbl;
                }
            }
        }
        m.add_set("x0", model::Set { nodes: x0, ..model::Set::default() }).unwrap();
        // Bottom face (y=0) is 1-based face 3 of Hex20; positive pressure pushes in +y
        let bot_faces: Vec<model::ElementFace> =
            (1..=nx as u32).map(|e| model::ElementFace { element: e, face: 3_u8 }).collect();
        m.add_set("bot", model::Set { faces: bot_faces, ..model::Set::default() }).unwrap();

        let step = model::NonlinearStatic {
            nonlinear_geometry: true,
            initial_increment: 0.1,
            min_increment: 0.005,
            max_increment: 0.1,
            max_increments: 40,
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
        m.set_boundary_condition_active("Step", "clamp", true).unwrap();

        if follower {
            m.add_load("p", model::Load::Pressure { set: "bot".into(), magnitude: p_mag }).unwrap();
            m.set_load_active("Step", "p", true).unwrap();
        } else {
            let top_faces: Vec<model::ElementFace> =
                (1..=nx as u32).map(|e| model::ElementFace { element: e, face: 5_u8 }).collect();
            m.add_set("top", model::Set { faces: top_faces, ..model::Set::default() }).unwrap();
            m.add_load("p_bot", model::Load::Traction { set: "bot".into(), vector: [0.0, 0.5 * p_mag, 0.0] }).unwrap();
            m.add_load("p_top", model::Load::Traction { set: "top".into(), vector: [0.0, 0.5 * p_mag, 0.0] }).unwrap();
            m.set_load_active("Step", "p_bot", true).unwrap();
            m.set_load_active("Step", "p_top", true).unwrap();
        }

        let res = solver::solve_nonlinear(&m, Some("Step"), &solver::Limits::default()).unwrap();
        let i_bot = res.nodes.iter().position(|&n| n == tip_bot).unwrap();
        let i_top = res.nodes.iter().position(|&n| n == tip_top).unwrap();
        let ux = 0.5 * (res.displacement[i_bot][0] + res.displacement[i_top][0]);
        let uy = 0.5 * (res.displacement[i_bot][1] + res.displacement[i_top][1]);
        let dx = res.displacement[i_top][0] - res.displacement[i_bot][0];
        let dy = h + res.displacement[i_top][1] - res.displacement[i_bot][1];
        let theta_deg = (-dx).atan2(dy).to_degrees();
        (ux / l, uy / l, theta_deg)
    };

    let (ux_f, uy_f, th_f) = run_cantilever(true);
    assert!(relative_error(ux_f, -0.64533) < TOL_FOLLOWER_DEFLECTION, "follower ux/L={ux_f}");
    assert!(relative_error(uy_f, 0.83015) < TOL_FOLLOWER_DEFLECTION, "follower uy/L={uy_f}");
    assert!(relative_error(th_f, 89.15) < TOL_FOLLOWER_DEFLECTION, "follower theta={th_f}");

    let (ux_d, uy_d, th_d) = run_cantilever(false);
    assert!(relative_error(ux_d, -0.34365) < TOL_FOLLOWER_DEFLECTION, "dead ux/L={ux_d}");
    assert!(relative_error(uy_d, 0.70020) < TOL_FOLLOWER_DEFLECTION, "dead uy/L={uy_d}");
    assert!(relative_error(th_d, 60.31) < TOL_FOLLOWER_DEFLECTION, "dead theta={th_d}");
}
