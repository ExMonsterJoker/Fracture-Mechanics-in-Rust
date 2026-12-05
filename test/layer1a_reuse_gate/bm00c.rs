//! BM-00c: Small- & Finite-Strain Kinematics + J2 Plasticity
//! Targets: `fem::plasticity::{J2, Flow, PointState}`, `fem::elastoplastic`, `fem::finite::Solid`

use crate::common::*;

#[test]
fn bm00c_j2_radial_return_and_consistent_tangent() {
    let (e_mod, nu) = (200_000.0_f64, 0.3_f64);
    let g = e_mod / (2.0 * (1.0 + nu));
    let k = e_mod / (3.0 * (1.0 - 2.0 * nu));
    let table = vec![(0.00, 355.0), (0.02, 420.0), (0.10, 510.0), (0.25, 560.0)];
    let j2 = fem::plasticity::J2 {
        shear: g,
        bulk: k,
        flow: Some(fem::plasticity::Flow::Table(table.clone())),
        damage: None,
        heating: 0.0,
    };

    // Multiaxial engineering strain increment
    let strain: Voigt6 = [0.004, -0.001, -0.001, 0.003, 0.002, 0.001];

    let eval_stress = |eps: &Voigt6| -> (Voigt6, fem::plasticity::PointState, Option<fem::plasticity::Return>) {
        let mut state = fem::plasticity::PointState::new(20.0);
        let tr = eps[0] + eps[1] + eps[2];
        let mut dev = [
            2.0 * g * (eps[0] - tr / 3.0),
            2.0 * g * (eps[1] - tr / 3.0),
            2.0 * g * (eps[2] - tr / 3.0),
            g * eps[3],
            g * eps[4],
            g * eps[5],
        ];
        let ret = j2.radial_return(&mut state, &mut dev, 0.0);
        let p = k * tr;
        let sigma = [dev[0] + p, dev[1] + p, dev[2] + p, dev[3], dev[4], dev[5]];
        (sigma, state, ret)
    };

    let (sigma, state, ret) = eval_stress(&strain);
    assert!(ret.is_some(), "expected plastic yielding");
    let q = fem::material::von_mises(&sigma);
    let sy_expected = 355.0 + (420.0 - 355.0) * (state.plastic_strain / 0.02);
    let yield_res = (q - sy_expected).abs() / sy_expected;
    assert!(yield_res < TOL_YIELD_RESIDUAL, "yield_res={yield_res}");

    let c_alg = j2.tangent(ret.as_ref(), true).unwrap();
    let c_fd = central_diff_tangent(&strain, 1e-7, |eps| eval_stress(eps).0);
    let tan_err = max_matrix6_rel_error(&c_alg, &c_fd);
    assert!(tan_err < TOL_TANGENT_FD, "tan_err={tan_err} >= {TOL_TANGENT_FD}");
}

#[test]
fn bm00c_small_and_finite_strain_uniaxial_and_simple_shear() {
    let (e_mod, nu, y0, h) = (200_000.0_f64, 0.3_f64, 250.0_f64, 2000.0_f64);
    let et = e_mod * h / (e_mod + h);

    // 1. Small-strain uniaxial tension on 1x1x1 Hex20
    let mut m = build_hex20_block(1, 1, 1, 1.0, 1.0, 1.0);
    m.add_material(
        "j2",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: e_mod, poisson: nu }),
            plastic: Some(model::Plastic::Bilinear {
                yield_stress: y0,
                hardening_modulus: h,
                hardening: model::Hardening::Isotropic,
            }),
            ..model::Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        model::Section {
            set: "all".into(),
            material: "j2".into(),
            kind: model::SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();

    let mut x0 = Vec::new();
    let mut x1 = Vec::new();
    let mut y0_n = Vec::new();
    let mut z0_n = Vec::new();
    for (&lbl, node) in m.nodes() {
        if node.xyz[0].abs() < 1e-12 { x0.push(lbl); }
        if (node.xyz[0] - 1.0).abs() < 1e-12 { x1.push(lbl); }
        if node.xyz[1].abs() < 1e-12 { y0_n.push(lbl); }
        if node.xyz[2].abs() < 1e-12 { z0_n.push(lbl); }
    }
    for (name, nodes, vals) in [
        ("x0", x0, [Some(0.0), None, None, None, None, None]),
        ("y0", y0_n, [None, Some(0.0), None, None, None, None]),
        ("z0", z0_n, [None, None, Some(0.0), None, None, None]),
        ("x1", x1, [Some(0.02), None, None, None, None, None]),
    ] {
        m.add_set(name, model::Set { nodes, ..model::Set::default() }).unwrap();
        m.add_boundary_condition(
            name,
            model::BoundaryCondition::Displacement { target: model::Target::Set(name.into()), values: vals },
        )
        .unwrap();
    }
    let step_small = model::NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: 0.25,
        min_increment: 0.01,
        max_increment: 0.25,
        max_increments: 20,
        max_iterations: 20,
        ..model::NonlinearStatic::default()
    };
    m.add_step(model::Step::new("Step", model::Procedure::NonlinearStatic(step_small)), None).unwrap();
    for name in ["x0", "y0", "z0", "x1"] {
        m.set_boundary_condition_active("Step", name, true).unwrap();
    }
    let res_small = solver::solve_nonlinear(&m, Some("Step"), &solver::Limits::default()).unwrap();
    let expected_small = y0 + et * (0.02 - y0 / e_mod);
    let err_small = relative_error(res_small.stress[0][0], expected_small);
    assert!(err_small < TOL_SMALL_STRAIN_PARITY, "err_small={err_small}");

    // 1b. Finite-strain coaxial uniaxial tension via elastoplastic::finite_isochoric
    let g = e_mod / (2.0 * (1.0 + nu));
    let k = e_mod / (3.0 * (1.0 - 2.0 * nu));
    let j2 = fem::plasticity::J2 {
        shear: g,
        bulk: k,
        flow: Some(fem::plasticity::Flow::Linear { y0, h, kinematic: false }),
        damage: None,
        heating: 0.0,
    };
    for &(eps_log, exp_tau, exp_sig, exp_p11) in &[
        (0.050_f64, 346.535_f64, 346.295_f64, 329.634_f64),
        (0.200_f64, 643.564_f64, 642.737_f64, 526.906_f64),
    ] {
        let lam = eps_log.exp();
        let lam_t = (-(nu * (eps_log - (exp_tau - y0) / (3.0 * g)) / 1.0)
            - 0.0) // placeholder replaced by exact lateral stretch from incompressibility + elastic Poisson
            .exp();
        let _ = lam_t;
        // Exact lateral stretch: J_e = (tau_11 / (3*K)).exp(), lam_t = sqrt(J_e / lam)
        let j_e = (exp_tau / (3.0 * k)).exp();
        let lat = (j_e / lam).sqrt();
        let f_uni = [[lam, 0.0, 0.0], [0.0, lat, 0.0], [0.0, 0.0, lat]];
        let comm = vec![0.0_f64; fem::elastoplastic::HISTORY];
        let mut upd = vec![0.0_f64; fem::elastoplastic::HISTORY];
        let resp = fem::elastoplastic::finite_isochoric(&j2, &f_uni, None, &comm, &mut upd).unwrap();
        let p_hyd = k * j_e.ln();
        let tau_11 = resp.stress[0] + p_hyd;
        let sig_11 = tau_11 / j_e;
        let p_11 = tau_11 / lam;
        assert!(relative_error(tau_11, exp_tau) < TOL_FINITE_STRAIN_PARITY, "tau_11={tau_11}");
        assert!(relative_error(sig_11, exp_sig) < TOL_FINITE_STRAIN_PARITY, "sig_11={sig_11}");
        assert!(relative_error(p_11, exp_p11) < TOL_FINITE_STRAIN_PARITY, "p_11={p_11}");
    }

    // 2. Finite-strain simple shear monotonicity up to gamma = 0.50 via elastoplastic::finite_isochoric
    let mut committed = vec![0.0_f64; fem::elastoplastic::HISTORY];
    let mut updated = vec![0.0_f64; fem::elastoplastic::HISTORY];
    let mut prev_tau_xy = 0.0_f64;
    for step in 1..=25 {
        let gamma = 0.50 * (step as f64) / 25.0;
        let f = [[1.0, gamma, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let resp = fem::elastoplastic::finite_isochoric(&j2, &f, None, &committed, &mut updated).unwrap();
        committed.copy_from_slice(&updated);
        assert!(resp.stress[3] > prev_tau_xy, "non-monotonic simple shear at gamma={gamma}");
        prev_tau_xy = resp.stress[3];
    }
}
