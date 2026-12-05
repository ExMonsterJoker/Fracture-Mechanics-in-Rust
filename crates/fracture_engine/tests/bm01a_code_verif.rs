//! BM-01a (Tier 1): Analytical Williams & polynomial extrapolation code verification.

mod common;

use std::collections::BTreeMap;

use fem::quadrature::Rule;
use fem::shape::{hex8, hex20};
use fem::snapshot::GaussPointData;
use fracture_engine::domain::{
    eval_element_scalar_dx1, eval_element_voigt6_dx1, extrapolate_scalar_halo,
    extrapolate_voigt6_halo,
};
use fracture_engine::{
    AdvanceHint, AnalyticalSnapshot, CurvatureMode, DEFAULT_BOX_TOL_RELAT, DomainConfig,
    ElementEntry, FractureContext, FrontOrder, KinematicsMode, LocalTriad, PlaneConstraint,
    PreparedDomain, QProfile, ResidualFormulation, StepMetadata, SymmetryPlane,
};
use model::ElementKind;

const E: f64 = 200_000.0;
const NU: f64 = 0.3;

fn rotation_matrix_euler(rx_deg: f64, ry_deg: f64, rz_deg: f64) -> [[f64; 3]; 3] {
    let (ax, ay, az) = (
        rx_deg.to_radians(),
        ry_deg.to_radians(),
        rz_deg.to_radians(),
    );
    let (sx, cx) = ax.sin_cos();
    let (sy, cy) = ay.sin_cos();
    let (sz, cz) = az.sin_cos();
    let rx = [[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]];
    let ry = [[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]];
    let rz = [[cz, -sz, 0.0], [sz, cz, 0.0], [0.0, 0.0, 1.0]];
    fem::rotation::mul(&rz, &fem::rotation::mul(&ry, &rx))
}

fn rotate_vec(r: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    fem::rotation::apply(r, &v)
}

fn rotate_voigt_stress(r: &[[f64; 3]; 3], s: &[f64; 6]) -> [f64; 6] {
    fem::rotation::rotate(r, s)
}

/// Evaluate exact 3D plane-strain Williams Mode I + II + III displacement and stress
/// in local crack-front coordinates `(r, theta)` for `(K_I, K_II, K_III)`.
///
/// Units: `K` in `MPa*sqrt(mm)` (so `J` is in `MPa*mm = N/mm`), `E` in `MPa`.
fn williams_local(
    r: f64,
    theta: f64,
    k_i: f64,
    k_ii: f64,
    k_iii: f64,
) -> ([f64; 3], [f64; 6], f64) {
    let mu = E / (2.0 * (1.0 + NU));
    let kappa = 3.0 - 4.0 * NU; // plane strain
    let sqrt_2pi_r = (2.0 * std::f64::consts::PI * r).sqrt();
    let sqrt_r_2pi = (r / (2.0 * std::f64::consts::PI)).sqrt();

    let (_st, _ct) = theta.sin_cos();
    let (st2, ct2) = (0.5 * theta).sin_cos();
    let (s32, c32) = (1.5 * theta).sin_cos();

    // Displacements
    let u1 = (sqrt_r_2pi / (2.0 * mu))
        * (k_i * ct2 * (kappa - 1.0 + 2.0 * st2 * st2)
            + k_ii * st2 * (kappa + 1.0 + 2.0 * ct2 * ct2));
    let u2 = (sqrt_r_2pi / (2.0 * mu))
        * (k_i * st2 * (kappa + 1.0 - 2.0 * ct2 * ct2)
            - k_ii * ct2 * (kappa - 1.0 - 2.0 * st2 * st2));
    let u3 = (2.0 * k_iii / mu) * sqrt_r_2pi * st2;

    // Stresses
    let s11 = (k_i / sqrt_2pi_r) * ct2 * (1.0 - st2 * s32)
        - (k_ii / sqrt_2pi_r) * st2 * (2.0 + ct2 * c32);
    let s22 = (k_i / sqrt_2pi_r) * ct2 * (1.0 + st2 * s32)
        + (k_ii / sqrt_2pi_r) * st2 * ct2 * c32;
    let s12 = (k_i / sqrt_2pi_r) * ct2 * st2 * c32
        + (k_ii / sqrt_2pi_r) * ct2 * (1.0 - st2 * s32);
    let s13 = -(k_iii / sqrt_2pi_r) * st2;
    let s23 = (k_iii / sqrt_2pi_r) * ct2;
    let s33 = NU * (s11 + s22);

    // Plane-strain elastic strain energy density W_e,0 = 1/2 * sigma : eps
    let eps11 = (1.0 / E) * (s11 - NU * (s22 + s33));
    let eps22 = (1.0 / E) * (s22 - NU * (s11 + s33));
    let eps33 = 0.0;
    let gam12 = s12 / mu;
    let gam13 = s13 / mu;
    let gam23 = s23 / mu;
    let w_e0 = 0.5
        * (s11 * eps11
            + s22 * eps22
            + s33 * eps33
            + s12 * gam12
            + s13 * gam13
            + s23 * gam23);

    // Canonical Voigt: (xx, yy, zz, xy, xz, yz)
    ([u1, u2, u3], [s11, s22, s33, s12, s13, s23], w_e0)
}

fn exact_j_from_k(k_i: f64, k_ii: f64, k_iii: f64) -> f64 {
    let e_prime = E / (1.0 - NU * NU);
    let mu = E / (2.0 * (1.0 + NU));
    (k_i * k_i + k_ii * k_ii) / e_prime + (k_iii * k_iii) / (2.0 * mu)
}

struct TubeFixture {
    ctx: FractureContext,
    front_nodes: Vec<u32>,
    node_r_theta: BTreeMap<u32, (f64, f64)>,
}

/// Build a 6-ring (5 evaluation + 1 halo) Hex20 crack tube, either straight or toroidal
/// (`radius_curv = Some(R)`). Distinct top/bottom crack-face nodes at `theta = +pi` / `-pi`.
fn build_hex20_tube(
    n_rings: usize,
    n_theta: usize,
    n_z_segs: usize,
    r_outer: f64,
    z_len: f64,
    radius_curv: Option<f64>,
    rot: &[[f64; 3]; 3],
) -> TubeFixture {
    let mut ctx = FractureContext::default();
    let mut node_r_theta = BTreeMap::new();
    let mut next_node = 1_u32;

    // Helper to map (r, theta, s_z) -> global [x, y, z]
    let map_pt = |r: f64, theta: f64, s_z: f64| -> [f64; 3] {
        let local = if let Some(cap_r) = radius_curv {
            let phi = s_z / cap_r;
            let rad = cap_r + r * theta.cos();
            [rad * phi.cos() - cap_r, r * theta.sin(), rad * phi.sin()]
        } else {
            [r * theta.cos(), r * theta.sin(), s_z]
        };
        rotate_vec(rot, local)
    };

    // Grid of nodes: iz in 0..=2*n_z_segs, ir in 0..=2*n_rings, it in 0..=2*n_theta
    let mut grid: BTreeMap<(usize, usize, usize), u32> = BTreeMap::new();
    let mut get_or_insert = |ir: usize, it: usize, iz: usize| -> u32 {
        if let Some(&id) = grid.get(&(ir, it, iz)) {
            return id;
        }
        let r = r_outer * (ir as f64) / ((2 * n_rings) as f64);
        let theta = -std::f64::consts::PI
            + 2.0 * std::f64::consts::PI * (it as f64) / ((2 * n_theta) as f64);
        let s_z = z_len * (iz as f64) / ((2 * n_z_segs) as f64);
        let id = next_node;
        next_node += 1;
        ctx.nodes.insert(id, map_pt(r, theta, s_z));
        node_r_theta.insert(id, (r, theta));
        grid.insert((ir, it, iz), id);
        id
    };

    let mut front_nodes = Vec::new();
    for iz in 0..=2 * n_z_segs {
        // Primary front node at ir=0, it=0
        let fnode = get_or_insert(0, 0, iz);
        front_nodes.push(fnode);
        for it in 1..=2 * n_theta {
            let _ = get_or_insert(0, it, iz);
        }
    }

    let mut next_el = 1_u32;
    for iz_seg in 0..n_z_segs {
        let iz0 = 2 * iz_seg;
        for ir_seg in 0..n_rings {
            let ir0 = 2 * ir_seg;
            for it_seg in 0..n_theta {
                let it0 = 2 * it_seg;
                let conn = vec![
                    get_or_insert(ir0, it0, iz0),
                    get_or_insert(ir0 + 2, it0, iz0),
                    get_or_insert(ir0 + 2, it0 + 2, iz0),
                    get_or_insert(ir0, it0 + 2, iz0),
                    get_or_insert(ir0, it0, iz0 + 2),
                    get_or_insert(ir0 + 2, it0, iz0 + 2),
                    get_or_insert(ir0 + 2, it0 + 2, iz0 + 2),
                    get_or_insert(ir0, it0 + 2, iz0 + 2),
                    get_or_insert(ir0 + 1, it0, iz0),
                    get_or_insert(ir0 + 2, it0 + 1, iz0),
                    get_or_insert(ir0 + 1, it0 + 2, iz0),
                    get_or_insert(ir0, it0 + 1, iz0),
                    get_or_insert(ir0 + 1, it0, iz0 + 2),
                    get_or_insert(ir0 + 2, it0 + 1, iz0 + 2),
                    get_or_insert(ir0 + 1, it0 + 2, iz0 + 2),
                    get_or_insert(ir0, it0 + 1, iz0 + 2),
                    get_or_insert(ir0, it0, iz0 + 1),
                    get_or_insert(ir0 + 2, it0, iz0 + 1),
                    get_or_insert(ir0 + 2, it0 + 2, iz0 + 1),
                    get_or_insert(ir0, it0 + 2, iz0 + 1),
                ];
                ctx.elements.insert(
                    next_el,
                    ElementEntry {
                        kind: ElementKind::Hex20,
                        nodes: conn,
                        rule: Rule::Hex(3),
                        young: E,
                        poisson: NU,
                    },
                );
                next_el += 1;
            }
        }
    }

    TubeFixture {
        ctx,
        front_nodes,
        node_r_theta,
    }
}

fn populate_williams_snapshot(
    fixture: &TubeFixture,
    rot: &[[f64; 3]; 3],
    radius_curv: Option<f64>,
    k_i: f64,
    k_ii: f64,
    k_iii: f64,
) -> AnalyticalSnapshot {
    let mut snap = AnalyticalSnapshot::new(1.0, 1);

    for (&node_id, &(r, theta)) in &fixture.node_r_theta {
        let (u_loc, _, _) = williams_local(r, theta, k_i, k_ii, k_iii);
        let u_glob = if let Some(cap_r) = radius_curv {
            // Rotate local (r, theta) frame by phi around Y
            let xyz_glob = fixture.ctx.nodes[&node_id];
            let xyz_unrot = fem::rotation::apply(&fem::rotation::transpose(rot), &xyz_glob);
            let phi = xyz_unrot[2].atan2(xyz_unrot[0] + cap_r);
            let (sp, cp) = phi.sin_cos();
            let u_unrot = [
                u_loc[0] * cp - u_loc[2] * sp,
                u_loc[1],
                u_loc[0] * sp + u_loc[2] * cp,
            ];
            rotate_vec(rot, u_unrot)
        } else {
            rotate_vec(rot, u_loc)
        };
        snap.insert_node_displacement(node_id, u_glob);
    }

    let r_inv = fem::rotation::transpose(rot);
    for (&elem_label, entry) in &fixture.ctx.elements {
        let elem_xyz: Vec<[f64; 3]> = entry
            .nodes
            .iter()
            .map(|n| fixture.ctx.nodes[n])
            .collect();
        let pts = entry.rule.points();
        let mut gp_vec = Vec::with_capacity(pts.len());
        for pt in pts {
            let s = hex20(pt.xi);
            let mut xyz_glob = [0.0_f64; 3];
            for (p, &ni) in elem_xyz.iter().zip(s.values()) {
                xyz_glob[0] += ni * p[0];
                xyz_glob[1] += ni * p[1];
                xyz_glob[2] += ni * p[2];
            }
            let xyz_unrot = fem::rotation::apply(&r_inv, &xyz_glob);
            let (r, theta, r_gp_rot) = if let Some(cap_r) = radius_curv {
                let phi = xyz_unrot[2].atan2(xyz_unrot[0] + cap_r);
                let x_loc = (xyz_unrot[0] + cap_r) * phi.cos() + xyz_unrot[2] * phi.sin() - cap_r;
                let y_loc = xyz_unrot[1];
                let r = (x_loc * x_loc + y_loc * y_loc).sqrt();
                let theta = y_loc.atan2(x_loc);
                let (sp, cp) = phi.sin_cos();
                let r_phi = [[cp, 0.0, -sp], [0.0, 1.0, 0.0], [sp, 0.0, cp]];
                (r, theta, fem::rotation::mul(rot, &r_phi))
            } else {
                let r = (xyz_unrot[0] * xyz_unrot[0] + xyz_unrot[1] * xyz_unrot[1]).sqrt();
                let theta = xyz_unrot[1].atan2(xyz_unrot[0]);
                (r, theta, *rot)
            };

            let (_, sig_loc, w_e0) = williams_local(r, theta, k_i, k_ii, k_iii);
            let sig_glob = rotate_voigt_stress(&r_gp_rot, &sig_loc);
            gp_vec.push(GaussPointData {
                xyz_ref: xyz_glob,
                f: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                sigma: sig_glob,
                w_elastic_0: w_e0,
                w_plastic_0: 0.0,
                plastic_strain: 0.0,
                eps_thermal: [0.0; 6],
                eps_initial: [0.0; 6],
            });
        }
        snap.insert_element(elem_label, gp_vec);
    }

    snap
}

#[test]
fn bm01a_straight_rotated_williams_and_determinism() {
    let k_i = 40.0 * 1000.0_f64.sqrt(); // 40 MPa*sqrt(m) -> MPa*sqrt(mm)
    let k_ii = 25.0 * 1000.0_f64.sqrt();
    let k_iii = 15.0 * 1000.0_f64.sqrt();

    let rot_0 = rotation_matrix_euler(0.0, 0.0, 0.0);
    let rot_3d = rotation_matrix_euler(37.0, -22.0, 61.0);

    for (mode_name, ki, kii, kiii) in [
        ("Mode I", k_i, 0.0, 0.0),
        ("Mode II", 0.0, k_ii, 0.0),
        ("Mode III", 0.0, 0.0, k_iii),
        ("Combined I+II+III", k_i, k_ii, k_iii),
    ] {
        let j_exact = exact_j_from_k(ki, kii, kiii);

        let fix_0 = build_hex20_tube(6, 12, 2, 1.0, 2.0, None, &rot_0);
        let snap_0 = populate_williams_snapshot(&fix_0, &rot_0, None, ki, kii, kiii);
        let cfg_0 = DomainConfig {
            front_nodes: fix_0.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: rotate_vec(&rot_0, [0.0, 1.0, 0.0]),
            advance_hint: AdvanceHint::Direction(rotate_vec(&rot_0, [1.0, 0.0, 0.0])),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: 5,
            summary_ring_range: (2, 5),
            symmetry: SymmetryPlane::None,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            residual: ResidualFormulation::None,
            include_j_therm: false,
            box_tol_relat: DEFAULT_BOX_TOL_RELAT,
            ..DomainConfig::default()
        };
        let dom_0 = PreparedDomain::new(&fix_0.ctx, cfg_0).unwrap();
        let res_0 = dom_0.evaluate_j(&snap_0, StepMetadata { step_index: 0 }).unwrap();

        let fix_r = build_hex20_tube(6, 12, 2, 1.0, 2.0, None, &rot_3d);
        let snap_r = populate_williams_snapshot(&fix_r, &rot_3d, None, ki, kii, kiii);
        let cfg_r = DomainConfig {
            front_nodes: fix_r.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: rotate_vec(&rot_3d, [0.0, 1.0, 0.0]),
            advance_hint: AdvanceHint::Direction(rotate_vec(&rot_3d, [1.0, 0.0, 0.0])),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: 5,
            summary_ring_range: (2, 5),
            symmetry: SymmetryPlane::None,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            residual: ResidualFormulation::None,
            include_j_therm: false,
            box_tol_relat: DEFAULT_BOX_TOL_RELAT,
            ..DomainConfig::default()
        };
        let dom_r = PreparedDomain::new(&fix_r.ctx, cfg_r).unwrap();
        let res_r1 = dom_r.evaluate_j(&snap_r, StepMetadata { step_index: 0 }).unwrap();
        let res_r2 = dom_r.evaluate_j(&snap_r, StepMetadata { step_index: 0 }).unwrap();

        // 0-ULP determinism
        assert_eq!(res_r1, res_r2, "{mode_name} must be 0-ULP deterministic");

        for ring in &res_r1.stations[0].rings {
            if ring.ring >= 2 && ring.ring <= 5 {
                let rel_err = (ring.j_total - j_exact).abs() / j_exact;
                assert!(
                    rel_err < 5.0e-4,
                    "{mode_name} Ring {} rel_err = {:.4e} >= 0.05%",
                    ring.ring,
                    rel_err
                );
            }
        }
        let rot_sens =
            (res_r1.stations[0].j_mean - res_0.stations[0].j_mean).abs() / res_0.stations[0].j_mean;
        assert!(
            rot_sens < 1.0e-4,
            "{mode_name} rotation sensitivity {rot_sens:.4e} >= 0.01%"
        );
    }
}

#[test]
fn bm01a_curved_tube_h_refinement_and_curvature() {
    let k_i = 40.0 * 1000.0_f64.sqrt();
    let j_exact = exact_j_from_k(k_i, 0.0, 0.0);
    let rot_3d = rotation_matrix_euler(37.0, -22.0, 61.0);
    let r_curv = 100.0_f64;

    let mut errs = Vec::new();
    for (n_theta, n_z) in [(10, 2), (14, 4), (20, 6)] {
        let fix = build_hex20_tube(6, n_theta, n_z, 0.02, 4.0, Some(r_curv), &rot_3d);
        let snap = populate_williams_snapshot(&fix, &rot_3d, Some(r_curv), k_i, 0.0, 0.0);
        let cfg = DomainConfig {
            front_nodes: fix.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: rotate_vec(&rot_3d, [0.0, 1.0, 0.0]),
            advance_hint: AdvanceHint::AwayFromPoint(rotate_vec(&rot_3d, [-r_curv, 0.0, 0.0])),
            curvature_mode: CurvatureMode::Circular,
            q_profile: QProfile::PointwiseStation {
                style: fracture_engine::PointwiseStyle::SingleStation(n_z / 2),
                order: fracture_engine::FrontQOrder::Quadratic,
                include_midside_stations: false,
            },
            min_ring: 1,
            max_ring: 5,
            summary_ring_range: (2, 5),
            symmetry: SymmetryPlane::None,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            residual: ResidualFormulation::None,
            include_j_therm: false,
            box_tol_relat: DEFAULT_BOX_TOL_RELAT,
            ..DomainConfig::default()
        };
        let dom = PreparedDomain::new(&fix.ctx, cfg).unwrap();
        let res = dom.evaluate_j(&snap, StepMetadata { step_index: 0 }).unwrap();
        let st = &res.stations[0];
        assert!(
            (st.kappa - 1.0 / r_curv).abs() < 1.0e-10,
            "curved tube kappa={}, expected {}",
            st.kappa,
            1.0 / r_curv
        );
        let rel_err = (st.j_mean - j_exact).abs() / j_exact;
        assert!(rel_err < 5.0e-4, "curved tube rel_err={rel_err:.4e} >= 0.05%");
        errs.push(rel_err);
    }
    assert!(
        errs[0] > errs[1] && errs[1] > errs[2],
        "curved tube errors should decrease monotonically: {errs:?}"
    );
}

#[test]
fn bm01a_polynomial_extrapolation_hex8_and_hex20() {
    let rot = rotation_matrix_euler(37.0, -22.0, 61.0);
    let triad = LocalTriad::from_normal_and_tangent(
        [0.0, 0.0, 0.0],
        rotate_vec(&rot, [0.0, 1.0, 0.0]),
        rotate_vec(&rot, [0.0, 0.0, 1.0]),
        rotate_vec(&rot, [1.0, 0.0, 0.0]),
    )
    .unwrap();

    // Hex8 linear field: W(X) = 3.5 + 2.1*X1 - 0.7*X2 + 1.3*X3 -> dW/dX1 = 2.1
    let mut ctx8 = FractureContext::default();
    let mut nid = 1_u32;
    let mut grid8 = BTreeMap::new();
    for ix in 0..=2 {
        for iy in 0..=1 {
            for iz in 0..=1 {
                let p = rotate_vec(&rot, [ix as f64, iy as f64, iz as f64]);
                ctx8.nodes.insert(nid, p);
                grid8.insert((ix, iy, iz), nid);
                nid += 1;
            }
        }
    }
    for ix in 0..2 {
        ctx8.elements.insert(
            (ix + 1) as u32,
            ElementEntry {
                kind: ElementKind::Hex8,
                nodes: vec![
                    grid8[&(ix, 0, 0)],
                    grid8[&(ix + 1, 0, 0)],
                    grid8[&(ix + 1, 1, 0)],
                    grid8[&(ix, 1, 0)],
                    grid8[&(ix, 0, 1)],
                    grid8[&(ix + 1, 0, 1)],
                    grid8[&(ix + 1, 1, 1)],
                    grid8[&(ix, 1, 1)],
                ],
                rule: Rule::Hex(2),
                young: E,
                poisson: NU,
            },
        );
    }
    let halo8 = vec![1, 2];
    let nodal_w8 = extrapolate_scalar_halo(&ctx8, &halo8, |el, g| {
        let entry = &ctx8.elements[&el];
        let pt = entry.rule.points()[g];
        let s = hex8(pt.xi);
        let mut xyz = [0.0; 3];
        for (n, &ni) in entry.nodes.iter().zip(s.values()) {
            let p = ctx8.nodes[n];
            xyz[0] += ni * p[0];
            xyz[1] += ni * p[1];
            xyz[2] += ni * p[2];
        }
        let loc = triad.point_to_local(xyz);
        Ok(3.5 + 2.1 * loc[0] - 0.7 * loc[1] + 1.3 * loc[2])
    })
    .unwrap();
    let dw8 = eval_element_scalar_dx1(&ctx8, 1, &triad, &nodal_w8).unwrap();
    for v in dw8 {
        assert!((v - 2.1).abs() < 1.0e-11, "Hex8 dW/dX1={v}");
    }

    // Hex20 quadratic field: eps_th(X) = [1 + 2*X1 + 0.5*X1^2 - 0.3*X1*X2, ...]
    let mut ctx20 = FractureContext::default();
    let coords20 = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 2.0, 0.0],
        [0.0, 2.0, 0.0],
        [0.0, 0.0, 2.0],
        [2.0, 0.0, 2.0],
        [2.0, 2.0, 2.0],
        [0.0, 2.0, 2.0],
        [1.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 2.0],
        [2.0, 1.0, 2.0],
        [1.0, 2.0, 2.0],
        [0.0, 1.0, 2.0],
        [0.0, 0.0, 1.0],
        [2.0, 0.0, 1.0],
        [2.0, 2.0, 1.0],
        [0.0, 2.0, 1.0],
    ];
    for (i, &c) in coords20.iter().enumerate() {
        ctx20.nodes.insert((i + 1) as u32, rotate_vec(&rot, c));
    }
    ctx20.elements.insert(
        1,
        ElementEntry {
            kind: ElementKind::Hex20,
            nodes: (1..=20).collect(),
            rule: Rule::Hex(3),
            young: E,
            poisson: NU,
        },
    );
    let nodal_eps20 = extrapolate_voigt6_halo(&ctx20, &[1], |_, g| {
        let pt = Rule::Hex(3).points()[g];
        let s = hex20(pt.xi);
        let mut xyz = [0.0; 3];
        for (n, &ni) in ctx20.elements[&1].nodes.iter().zip(s.values()) {
            let p = ctx20.nodes[n];
            xyz[0] += ni * p[0];
            xyz[1] += ni * p[1];
            xyz[2] += ni * p[2];
        }
        let loc = triad.point_to_local(xyz);
        let v = 1.0 + 2.0 * loc[0] + 0.5 * loc[0] * loc[0] - 0.3 * loc[0] * loc[1];
        Ok([v, 0.0, 0.0, 0.0, 0.0, 0.0])
    })
    .unwrap();
    let deps20 = eval_element_voigt6_dx1(&ctx20, 1, &triad, &nodal_eps20).unwrap();
    for (g, pt) in Rule::Hex(3).points().iter().enumerate() {
        let s = hex20(pt.xi);
        let mut xyz = [0.0; 3];
        for (n, &ni) in ctx20.elements[&1].nodes.iter().zip(s.values()) {
            let p = ctx20.nodes[n];
            xyz[0] += ni * p[0];
            xyz[1] += ni * p[1];
            xyz[2] += ni * p[2];
        }
        let loc = triad.point_to_local(xyz);
        let expected = 2.0 + loc[0] - 0.3 * loc[1];
        assert!(
            (deps20[g][0] - expected).abs() < 1.0e-11,
            "Hex20 deps/dX1={} vs {}",
            deps20[g][0],
            expected
        );
    }
}
