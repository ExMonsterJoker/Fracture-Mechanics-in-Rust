//! BM-00g: Patch 1 — Reference-volume mechanical stress-work density `W_mech,0 = W_e,0 + W_p,0`,
//! cyclic elastic recovery, Bauschinger kinematic hardening, thermal `J_theta` scaling,
//! and Ramberg–Osgood `Flow::Table` discretization parity.

use fem::constitutive::MaterialModel;
use fem::elastoplastic;
use fem::element::{Formulation, Solid};
use fem::finite::{Kinematics, Temperature};
use fem::material::isotropic;
use fem::plasticity::J2;
use model::{ElementKind, Hardening, HardeningPoint, Plastic};

use crate::common::relative_error;

const TOL_WORK_EXACT: f64 = 1e-9;
const TOL_RO_TABLE: f64 = 5e-4; // 0.05%

fn unit_hex8_xyz() -> [[f64; 3]; 8] {
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

#[test]
fn bm00g_coaxial_finite_strain_tension_and_single_step_kink() {
    let e = 200_000.0;
    let nu = 0.3;
    let y0 = 250.0;
    let h = 2_000.0;

    let elastic = model::Elastic::Isotropic { young: e, poisson: nu };
    let plastic = Plastic::Bilinear {
        yield_stress: y0,
        hardening_modulus: h,
        hardening: Hardening::Isotropic,
    };
    let j2 = J2::from_model(&elastic, Some(&plastic), None).unwrap();
    let mat = MaterialModel::Plastic(std::sync::Arc::new(j2));

    let xyz = unit_hex8_xyz();
    let solid = Solid::new(ElementKind::Hex8, &xyz, Formulation::Full).unwrap();
    let n_gp = solid.rule().points().len();
    let hlen = mat.history_len();

    let mut committed = vec![0.0; solid.nonlinear_history_len(&mat)];
    let mut updated = vec![0.0; committed.len()];

    for eps_log in [0.005, 0.100, 0.200] {
        let eps_p_exact = (eps_log - y0 / e) / (1.0 + h / e);
        let tau_exact = y0 + h * eps_p_exact;
        let we_exact = 0.5 * tau_exact * tau_exact / e;
        let wp_exact = y0 * eps_p_exact + 0.5 * h * eps_p_exact * eps_p_exact;
        let wtot_exact = we_exact + wp_exact;

        let lam1 = eps_log.exp();
        let lam2 = (-nu * tau_exact / e - 0.5 * eps_p_exact).exp();
        let u: Vec<[f64; 3]> = xyz
            .iter()
            .map(|p| [(lam1 - 1.0) * p[0], (lam2 - 1.0) * p[1], (lam2 - 1.0) * p[2]])
            .collect();

        solid
            .nonlinear(&mat, &u, Kinematics::Finite, None, &committed, &mut updated, false)
            .unwrap();
        committed.copy_from_slice(&updated);

        let f_mat = [[lam1, 0.0, 0.0], [0.0, lam2, 0.0], [0.0, 0.0, lam2]];
        for gp in 0..n_gp {
            let h_gp = &committed[gp * hlen..(gp + 1) * hlen];
            let wp = mat.plastic_work(h_gp).unwrap();
            let we = mat.elastic_energy_finite(&f_mat, h_gp, None, None, 1.0).unwrap();
            let wtot = we + wp;
            assert!(relative_error(we, we_exact) < TOL_WORK_EXACT, "eps={eps_log} we={we} exact={we_exact}");
            assert!(relative_error(wp, wp_exact) < TOL_WORK_EXACT, "eps={eps_log} wp={wp} exact={wp_exact}");
            assert!(relative_error(wtot, wtot_exact) < TOL_WORK_EXACT, "eps={eps_log} wtot={wtot} exact={wtot_exact}");
        }
    }

    // Single-step jump from virgin state across the yield kink to eps_log = 0.100 must be exact.
    let eps_log = 0.100;
    let eps_p_exact = (eps_log - y0 / e) / (1.0 + h / e);
    let tau_exact = y0 + h * eps_p_exact;
    let wp_exact = y0 * eps_p_exact + 0.5 * h * eps_p_exact * eps_p_exact;
    let lam1 = eps_log.exp();
    let lam2 = (-nu * tau_exact / e - 0.5 * eps_p_exact).exp();
    let u: Vec<[f64; 3]> = xyz
        .iter()
        .map(|p| [(lam1 - 1.0) * p[0], (lam2 - 1.0) * p[1], (lam2 - 1.0) * p[2]])
        .collect();
    let committed_zero = vec![0.0; solid.nonlinear_history_len(&mat)];
    let mut updated_jump = vec![0.0; committed_zero.len()];
    solid
        .nonlinear(&mat, &u, Kinematics::Finite, None, &committed_zero, &mut updated_jump, false)
        .unwrap();
    let wp_jump = mat.plastic_work(&updated_jump[..hlen]).unwrap();
    assert!(relative_error(wp_jump, wp_exact) < TOL_WORK_EXACT, "single-step jump wp={wp_jump} exact={wp_exact}");
}

#[test]
fn bm00g_small_strain_cyclic_unload_and_bauschinger_reversal() {
    let e = 200_000.0;
    let nu = 0.3;
    let y0 = 250.0;
    let h = 2_000.0;
    let elastic = model::Elastic::Isotropic { young: e, poisson: nu };

    for kinematic in [false, true] {
        let hardening = if kinematic { Hardening::Kinematic } else { Hardening::Isotropic };
        let j2 = J2::from_model(
            &elastic,
            Some(&Plastic::Bilinear { yield_stress: y0, hardening_modulus: h, hardening }),
            None,
        )
        .unwrap();
        let mat = MaterialModel::Plastic(std::sync::Arc::new(j2));
        let mut h_comm = vec![0.0; mat.history_len()];
        let mut h_upd = vec![0.0; mat.history_len()];

        // 1. Load to uniaxial strain 0.02 (with lateral Poisson/plastic contraction for uniaxial stress)
        let eps_peak = 0.02;
        let eps_p_peak = (eps_peak - y0 / e) / (1.0 + h / e);
        let sig_peak = y0 + h * eps_p_peak; // 287.1287128712871 MPa
        let eps_lat = -nu * sig_peak / e - 0.5 * eps_p_peak;
        let strain_peak = [eps_peak, eps_lat, eps_lat, 0.0, 0.0, 0.0];

        let r_peak = mat.small_strain(&strain_peak, None, &h_comm, &mut h_upd, true).unwrap();
        h_comm.copy_from_slice(&h_upd);

        let we_peak_exact = 0.5 * sig_peak * sig_peak / e;
        let wp_peak_exact = y0 * eps_p_peak + 0.5 * h * eps_p_peak * eps_p_peak;
        let we_peak = mat.elastic_energy_small(&strain_peak, &h_comm, None, None).unwrap();
        let wp_peak = mat.plastic_work(&h_comm).unwrap();
        assert!(relative_error(r_peak.stress[0], sig_peak) < TOL_WORK_EXACT);
        assert!(relative_error(we_peak, we_peak_exact) < TOL_WORK_EXACT);
        assert!(relative_error(wp_peak, wp_peak_exact) < TOL_WORK_EXACT);

        // 2. Unload elastically to sigma = 0 (eps_1 = eps_p_peak, eps_2 = eps_3 = -0.5 * eps_p_peak)
        let strain_unload = [eps_p_peak, -0.5 * eps_p_peak, -0.5 * eps_p_peak, 0.0, 0.0, 0.0];
        let r_unload = mat.small_strain(&strain_unload, None, &h_comm, &mut h_upd, true).unwrap();
        h_comm.copy_from_slice(&h_upd);
        assert!(r_unload.stress[0].abs() < 1e-9);
        let we_unload = mat.elastic_energy_small(&strain_unload, &h_comm, None, None).unwrap();
        let wp_unload = mat.plastic_work(&h_comm).unwrap();
        assert!(we_unload.abs() < 1e-12, "unloaded W_e should be 0, got {we_unload}");
        assert!(relative_error(wp_unload, wp_peak_exact) < TOL_WORK_EXACT, "W_p must be preserved on unload");
        let dw_mech = (we_unload + wp_unload) - (we_peak + wp_peak);
        assert!((dw_mech - (-we_peak)).abs() < 1e-9, "delta W_mech = {dw_mech}, -W_e = {}", -we_peak);

        // 3. Reverse load past reverse yield to eps_1 = -0.02
        let expected_rev_yield = if kinematic {
            sig_peak - 2.0 * y0 // -212.871287... MPa (Bauschinger effect)
        } else {
            -sig_peak // -287.128712... MPa
        };
        let eps_just_past_yield = eps_p_peak + (expected_rev_yield / e) * 1.001;
        let lat_rev = -0.5 * eps_p_peak - nu * (expected_rev_yield / e) * 1.001;
        let strain_rev = [eps_just_past_yield, lat_rev, lat_rev, 0.0, 0.0, 0.0];
        let mut h_rev = vec![0.0; mat.history_len()];
        let r_rev = mat.small_strain(&strain_rev, None, &h_comm, &mut h_rev, true).unwrap();
        assert!(r_rev.stress[0] <= expected_rev_yield + 1.0, "reverse yield at {}", r_rev.stress[0]);
        assert!(mat.plastic_strain(&h_rev).unwrap() > eps_p_peak, "must yield in reverse");
    }
}

#[test]
fn bm00g_finite_strain_thermal_j_theta_scaling() {
    let e = 200_000.0;
    let nu = 0.3;
    let y0 = 250.0;
    let h = 2_000.0;
    let elastic = model::Elastic::Isotropic { young: e, poisson: nu };
    let plastic = Plastic::Bilinear {
        yield_stress: y0,
        hardening_modulus: h,
        hardening: Hardening::Isotropic,
    };
    let j2 = J2::from_model(&elastic, Some(&plastic), None).unwrap();
    let mat = MaterialModel::Plastic(std::sync::Arc::new(j2));

    let xyz = unit_hex8_xyz();
    let solid = Solid::new(ElementKind::Hex8, &xyz, Formulation::Full).unwrap();
    let hlen = mat.history_len();

    let alpha = 1.2e-5;
    let dt = 200.0;
    let stretch_th = 1.0_f64 + alpha * dt;
    let j_theta = stretch_th.powi(3);
    let thermal = Temperature {
        alpha: [alpha; 3],
        reference: 0.0,
        nodal: vec![dt; 8],
    };

    // Apply total F = F_m * F_theta so mechanical F_m is identical to eps_log = 0.100 tension.
    let eps_log = 0.100;
    let eps_p_exact = (eps_log - y0 / e) / (1.0 + h / e);
    let tau_exact = y0 + h * eps_p_exact;
    let we_exact = j_theta * (0.5 * tau_exact * tau_exact / e);
    let wp_exact = j_theta * (y0 * eps_p_exact + 0.5 * h * eps_p_exact * eps_p_exact);

    let lam1 = eps_log.exp() * stretch_th;
    let lam2 = (-nu * tau_exact / e - 0.5 * eps_p_exact).exp() * stretch_th;
    let u: Vec<[f64; 3]> = xyz
        .iter()
        .map(|p| [(lam1 - 1.0) * p[0], (lam2 - 1.0) * p[1], (lam2 - 1.0) * p[2]])
        .collect();

    let committed = vec![0.0; solid.nonlinear_history_len(&mat)];
    let mut updated = vec![0.0; committed.len()];
    solid
        .nonlinear(&mat, &u, Kinematics::Finite, Some(&thermal), &committed, &mut updated, false)
        .unwrap();

    let fm = [[eps_log.exp(), 0.0, 0.0], [0.0, (-nu * tau_exact / e - 0.5 * eps_p_exact).exp(), 0.0], [0.0, 0.0, (-nu * tau_exact / e - 0.5 * eps_p_exact).exp()]];
    let wp = mat.plastic_work(&updated[..hlen]).unwrap();
    let we = mat.elastic_energy_finite(&fm, &updated[..hlen], None, None, j_theta).unwrap();
    assert!(relative_error(wp, wp_exact) < TOL_WORK_EXACT, "wp={wp} exact={wp_exact}");
    assert!(relative_error(we, we_exact) < TOL_WORK_EXACT, "we={we} exact={we_exact}");
}

#[test]
fn bm00g_ramberg_osgood_flow_table_parity() {
    let sig0 = 400.0;
    let e = 500.0 * sig0;
    let nu = 0.3;
    let alpha = 1.0;
    let eps_0 = sig0 / e;
    let eps_p_target: f64 = 0.20;

    for n in [5.0_f64, 10.0_f64] {
        // N = 60 (>= 50) log-spaced points from 0.50*sig0 to sig(eps_p=0.20)
        let sig_max = sig0 * (eps_p_target / (alpha * eps_0)).powf(1.0_f64 / n);
        let n_pts = 60;
        let mut points = Vec::with_capacity(n_pts + 1);
        points.push(HardeningPoint { strain: 0.0, stress: 0.50 * sig0 });
        let s_start = 0.50 * sig0;
        for i in 1..=n_pts {
            let frac = (i as f64) / (n_pts as f64);
            let sig = s_start * (sig_max / s_start).powf(frac);
            let ep = alpha * eps_0 * (sig / sig0).powf(n);
            points.push(HardeningPoint { strain: ep, stress: sig });
        }

        let elastic = model::Elastic::Isotropic { young: e, poisson: nu };
        let j2 = J2::from_model(&elastic, Some(&Plastic::Table { points }), None).unwrap();
        let mat = MaterialModel::Plastic(std::sync::Arc::new(j2));
        let mut committed = vec![0.0; mat.history_len()];
        let mut updated = vec![0.0; mat.history_len()];

        let eps_el = sig_max / e;
        let strain = [
            eps_el + eps_p_target,
            -nu * eps_el - 0.5 * eps_p_target,
            -nu * eps_el - 0.5 * eps_p_target,
            0.0,
            0.0,
            0.0,
        ];
        mat.small_strain(&strain, None, &committed, &mut updated, true).unwrap();
        committed.copy_from_slice(&updated);

        let wp_num = mat.plastic_work(&committed).unwrap();
        let wp_exact = (n / (n + 1.0)) * sig_max * eps_p_target;
        let err = relative_error(wp_num, wp_exact);
        assert!(err < TOL_RO_TABLE, "n={n}: wp_num={wp_num}, wp_exact={wp_exact}, err={err}");
    }

    // Out-of-scope materials return None
    let d = isotropic(200_000.0, 0.3).unwrap();
    let stv = MaterialModel::StVenantKirchhoff(Box::new(d));
    assert_eq!(stv.plastic_work(&[]), None);
    let neo = MaterialModel::NeoHookean { shear: 80_000.0, bulk: 160_000.0 };
    assert_eq!(neo.plastic_work(&[]), None);
    assert_eq!(neo.elastic_energy_finite(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], &[], None, None, 1.0), None);
    let _ = elastoplastic::HISTORY;
}
