//! BM-00a: 3D Solid Elements (Hex8, Hex20) & Collapsed Crack-Tip Quadrature
//! Targets: `fem::shape::{hex8, hex20}`, `fem::quadrature::Rule`

use crate::common::*;

#[test]
fn bm00a_macneal_harder_hex8_distinct_shear_patch_test() {
    let nodes = macneal_harder_patch_nodes();
    let elems = macneal_harder_patch_hex8_elements();
    assert_eq!(nodes.len(), 16);
    assert_eq!(elems.len(), 7);

    // Distinct shear components in canonical (xx, yy, zz, xy, xz, yz) order:
    // u = 1e-3 * (x + 0.2*y + 0.5*z)
    // v = 1e-3 * (0.2*x + y + 0.8*z)
    // w = 1e-3 * (0.5*x + 0.8*y + z)
    // E = 1e6, nu = 0.25 -> G = 400_000, lam = 400_000
    // eps_xx = eps_yy = eps_zz = 1e-3 -> sigma_ii = 2000.0
    // gamma_xy = 0.4e-3 -> tau_xy = 160.0
    // gamma_xz = 1.0e-3 -> tau_xz = 400.0
    // gamma_yz = 1.6e-3 -> tau_yz = 640.0
    let expected_stress: Voigt6 = [2000.0, 2000.0, 2000.0, 160.0, 400.0, 640.0];

    let mut m = model::Model::default();
    for (i, &p) in nodes.iter().enumerate() {
        m.set_node((i + 1) as u32, p).unwrap();
    }
    let mut all_elems = Vec::with_capacity(elems.len());
    for (e, conn) in elems.iter().enumerate() {
        let lbl = (e + 1) as u32;
        let nlbls: Vec<u32> = conn.iter().map(|&idx| (idx + 1) as u32).collect();
        m.set_element(lbl, model::ElementKind::Hex8, nlbls).unwrap();
        all_elems.push(lbl);
    }
    m.add_set("all", model::Set { elements: all_elems, ..model::Set::default() }).unwrap();
    m.add_material(
        "elastic",
        model::Material {
            elastic: Some(model::Elastic::Isotropic { young: 1.0e6, poisson: 0.25 }),
            ..model::Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        model::Section {
            set: "all".into(),
            material: "elastic".into(),
            kind: model::SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(model::Step::new("Step", model::Procedure::Static {}), None).unwrap();

    for (i, &[x, y, z]) in nodes[..8].iter().enumerate() {
        let u = 1e-3 * (x + 0.2 * y + 0.5 * z);
        let v = 1e-3 * (0.2 * x + y + 0.8 * z);
        let w = 1e-3 * (0.5 * x + 0.8 * y + z);
        let set_name = format!("bc_{i}");
        m.add_set(&set_name, model::Set { nodes: vec![(i + 1) as u32], ..model::Set::default() })
            .unwrap();
        m.add_boundary_condition(
            &set_name,
            model::BoundaryCondition::Displacement {
                target: model::Target::Set(set_name.clone()),
                values: [Some(u), Some(v), Some(w), None, None, None],
            },
        )
        .unwrap();
        m.set_boundary_condition_active("Step", &set_name, true).unwrap();
    }

    let res = solver::solve_static(&m, Some("Step"), &solver::Limits::default()).unwrap();
    assert_eq!(res.stress.len(), 16);
    for (node_idx, s) in res.stress.iter().enumerate() {
        for c in 0..6 {
            let err = relative_error(s[c], expected_stress[c]);
            assert!(
                err < TOL_PATCH_STRESS,
                "node {node_idx} component {c}: got {}, expected {}, rel_err {err}",
                s[c],
                expected_stress[c]
            );
        }
    }
}

#[test]
fn bm00a_collapsed_quarter_point_hex20_wedge_sweeps_and_quadrature() {
    let angles_deg = [22.5_f64, 30.0, 45.0, 60.0];
    let radius = 1.0_f64;
    let dz = 1.0_f64;

    for &deg in &angles_deg {
        let theta = deg.to_radians();
        let qp_nodes = collapsed_quarter_point_hex20_nodes(radius, theta, dz);
        let exact_area = 0.5 * radius * radius * theta.sin();

        for rule in [fem::quadrature::Rule::Hex(2), fem::quadrature::Rule::Hex(3)] {
            let pts = rule.points();
            let mut vol = 0.0_f64;
            for pt in &pts {
                let sh = fem::shape::hex20(pt.xi);
                let d_xi = sh.derivatives();
                let mut jac = [[0.0_f64; 3]; 3];
                for a in 0..20 {
                    for i in 0..3 {
                        for j in 0..3 {
                            jac[i][j] += qp_nodes[a][i] * d_xi[a][j];
                        }
                    }
                }
                let det_j = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1])
                    - jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0])
                    + jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
                assert!(det_j > 0.0, "deg={deg}, rule={rule:?}: det(J)={det_j} <= 0");
                vol += pt.weight * det_j;
            }
            let area_err = relative_error(vol / dz, exact_area);
            assert!(
                area_err < TOL_PATCH_STRESS,
                "deg={deg}, rule={rule:?}: area={}, exact={exact_area}, err={area_err}",
                vol / dz
            );
        }
    }

    // Rule::Hex(3) (27-pt) vs Rule::Hex(4) (64-pt) stiffness/energy parity on 45 deg wedge
    let qp_nodes = collapsed_quarter_point_hex20_nodes(1.0, std::f64::consts::FRAC_PI_4, 1.0);
    let e_mod = 200_000.0_f64;
    let nu = 0.3_f64;
    let lam = e_mod * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = e_mod / (2.0 * (1.0 + nu));
    let mut c_mat = [[0.0_f64; 6]; 6];
    for i in 0..3 {
        c_mat[i][..3].fill(lam);
        c_mat[i][i] += 2.0 * mu;
        c_mat[i + 3][i + 3] = mu;
    }

    let assemble_k = |pts: &[fem::quadrature::Point]| -> Vec<f64> {
        let mut k = vec![0.0_f64; 60 * 60];
        for pt in pts {
            let sh = fem::shape::hex20(pt.xi);
            let d_xi = sh.derivatives();
            let mut jac = [[0.0_f64; 3]; 3];
            for a in 0..20 {
                for i in 0..3 {
                    for j in 0..3 {
                        jac[i][j] += qp_nodes[a][i] * d_xi[a][j];
                    }
                }
            }
            let det_j = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1])
                - jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0])
                + jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
            let inv_det = 1.0 / det_j;
            let inv_j = [
                [
                    (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) * inv_det,
                    (jac[0][2] * jac[2][1] - jac[0][1] * jac[2][2]) * inv_det,
                    (jac[0][1] * jac[1][2] - jac[0][2] * jac[1][1]) * inv_det,
                ],
                [
                    (jac[1][2] * jac[2][0] - jac[1][0] * jac[2][2]) * inv_det,
                    (jac[0][0] * jac[2][2] - jac[0][2] * jac[2][0]) * inv_det,
                    (jac[0][2] * jac[1][0] - jac[0][0] * jac[1][2]) * inv_det,
                ],
                [
                    (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]) * inv_det,
                    (jac[0][1] * jac[2][0] - jac[0][0] * jac[2][1]) * inv_det,
                    (jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0]) * inv_det,
                ],
            ];
            // Canonical Voigt order: (xx, yy, zz, xy, xz, yz)
            let mut b = [[0.0_f64; 60]; 6];
            for (a, d_xi_a) in d_xi.iter().enumerate() {
                let mut dn = [0.0_f64; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        dn[i] += d_xi_a[j] * inv_j[j][i];
                    }
                }
                let col = 3 * a;
                b[0][col] = dn[0];
                b[1][col + 1] = dn[1];
                b[2][col + 2] = dn[2];
                b[3][col] = dn[1];
                b[3][col + 1] = dn[0];
                b[4][col] = dn[2];
                b[4][col + 2] = dn[0];
                b[5][col + 1] = dn[2];
                b[5][col + 2] = dn[1];
            }
            let w_dv = pt.weight * det_j;
            for i in 0..60 {
                let mut cb = [0.0_f64; 6];
                for r in 0..6 {
                    for c in 0..6 {
                        cb[r] += c_mat[r][c] * b[c][i];
                    }
                }
                for j in 0..60 {
                    let mut val = 0.0;
                    for r in 0..6 {
                        val += b[r][j] * cb[r];
                    }
                    k[i * 60 + j] += val * w_dv;
                }
            }
        }
        k
    };

    let quad_form = |k: &[f64], u: &[f64; 60]| -> f64 {
        let mut sum = 0.0_f64;
        for i in 0..60 {
            let mut row = 0.0_f64;
            for j in 0..60 {
                row += k[i * 60 + j] * u[j];
            }
            sum += u[i] * row;
        }
        sum
    };

    let k_27 = assemble_k(&fem::quadrature::Rule::Hex(3).points());
    let k_64 = assemble_k(&fem::quadrature::Rule::Hex(4).points());

    let mut u_const = [0.0_f64; 60];
    for (a, &[x, y, z]) in qp_nodes.iter().enumerate() {
        u_const[3 * a] = 1e-3 * (x + 0.2 * y + 0.5 * z);
        u_const[3 * a + 1] = 1e-3 * (0.2 * x + y + 0.8 * z);
        u_const[3 * a + 2] = 1e-3 * (0.5 * x + 0.8 * y + z);
    }
    let const_err = relative_error(quad_form(&k_27, &u_const), quad_form(&k_64, &u_const));
    assert!(const_err < TOL_PATCH_STRESS, "const_err={const_err}");

    let kappa = 3.0 - 4.0 * nu;
    let mut u_mode1 = [0.0_f64; 60];
    for (a, &[x, y, _z]) in qp_nodes.iter().enumerate() {
        let r = x.hypot(y);
        let th = if r > 0.0 { y.atan2(x) } else { 0.0 };
        let sr = r.sqrt();
        let half = 0.5 * th;
        u_mode1[3 * a] = 1e-3 * sr * half.cos() * (kappa - 1.0 + 2.0 * half.sin().powi(2));
        u_mode1[3 * a + 1] = 1e-3 * sr * half.sin() * (kappa + 1.0 - 2.0 * half.cos().powi(2));
    }
    let mode1_err = relative_error(quad_form(&k_27, &u_mode1), quad_form(&k_64, &u_mode1));
    assert!(mode1_err < TOL_QUAD_PARITY, "mode1_err={mode1_err} >= {TOL_QUAD_PARITY}");
}
