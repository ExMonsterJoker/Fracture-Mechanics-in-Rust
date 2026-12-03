//! Headless Layer 1A Reuse Gate — Pre-Port Benchmark Integration Tests (BM-00a .. BM-00f)
//!
//! Validates all reused native Rust FEA modules from `ExMonsterJoker/fieldcraft-WARP3D`
//! (`crates/fem`, `crates/solver`, `crates/model`) BEFORE porting `fracture_engine`
//! (`didriv.f` .. `dicmj.f`) into `ExMonsterJoker/Fracture-Mechanics-in-Rust`.
//!
//! Reference documents:
//! - DOC-02: Gap Analysis (fieldcraft-WARP3D vs. WARP3D Port Requirements)
//! - DOC-06: Journal & Standard Benchmark Verification Plan (Section 1A & Section 3.0)
//!
//! Published benchmark references:
//! - BM-00a: MacNeal & Harder (1985), "A proposed standard set of problems to test finite
//!   element accuracy", https://www.semanticscholar.org/paper/A-proposed-standard-set-of-problems-to-test-finite-Macneal-Harder/cab6c636165997a2d3863ba7845b7ec6653a1ba2
//! - BM-00b: Cook's Membrane (Schroder et al., 2020), https://publications.cms.bgu.tum.de/2020_schroeder_benchmarks.pdf
//!   & OpenGeoSys Large-Deformation Cook's Membrane, https://www.opengeosys.org/6.5.8/docs/benchmarks/large-deformations/cooksmembranefbar/
//! - BM-00c: Simo & Hughes Radial Return Stress Update, https://mooseframework.inl.gov/source/materials/RadialReturnStressUpdate.html
//!
//! # Headless Cargo Execution (no FieldCraft GUI / renderer / WASM compile required)
//!
//! Add path dependencies in your benchmark crate's `Cargo.toml`:
//! ```toml
//! [dev-dependencies]
//! fem    = { path = "../fieldcraft-WARP3D/crates/fem" }
//! solver = { path = "../fieldcraft-WARP3D/crates/solver" }
//! model  = { path = "../fieldcraft-WARP3D/crates/model" }
//! ```
//!
//! Run Tier 1 fast checks (< 30s):
//! ```bash
//! cargo test --test layer1a_reuse_gate --message-format=short -- --nocapture
//! ```
//!
//! Run BM-00f release-mode 10k-100k DOF timing & WSL 2 memory profiling:
//! ```bash
//! cargo test --test layer1a_reuse_gate bm00f --release -- --ignored --nocapture
//! ```

#![allow(dead_code)]

use std::time::Instant;

// ============================================================================
// DOC-06 Section 1A Quantitative Pass Tolerances
// ============================================================================

/// BM-00a: Constant stress/strain patch test exactness.
pub const TOL_PATCH_STRESS: f64 = 1e-12;
/// BM-00a: Collapsed quarter-point Hex20 14-pt vs. 27-pt stiffness parity (0.1%).
pub const TOL_QUAD_PARITY: f64 = 1e-3;

/// BM-00b: Near-incompressible Cook's membrane / Lamé parity vs. WARP3D B-bar (1.0%).
pub const TOL_LOCKING_PARITY: f64 = 1e-2;

/// BM-00c: J2 radial return yield surface residual.
pub const TOL_YIELD_RESIDUAL: f64 = 1e-10;
/// BM-00c: Consistent algorithmic tangent vs. central finite-difference Jacobian.
pub const TOL_TANGENT_FD: f64 = 1e-6;
/// BM-00c: Small-strain stress parity vs. WARP3D (0.5%).
pub const TOL_SMALL_STRAIN_PARITY: f64 = 5e-3;
/// BM-00c: Finite-strain stress parity up to 20% strain vs. WARP3D unrotated Cauchy (1.0%).
pub const TOL_FINITE_STRAIN_PARITY: f64 = 1e-2;

/// BM-00d: Unconstrained free thermal expansion stress tolerance.
pub const TOL_FREE_THERMAL_STRESS: f64 = 1e-12;
/// BM-00d: Fully constrained thermal bar stress error tolerance.
pub const TOL_CONSTRAINED_THERMAL: f64 = 1e-10;
/// BM-00d: Linear initial-stress static force balance residual.
pub const TOL_FORCE_BALANCE: f64 = 1e-10;

/// BM-00e: Large-deflection follower pressure tip deflection parity vs. WARP3D (0.5%).
pub const TOL_FOLLOWER_DEFLECTION: f64 = 5e-3;

/// BM-00f: Sparse direct linear solve relative residual ||Kx - f|| / ||f||.
pub const TOL_LINEAR_SOLVE_RES: f64 = 1e-12;
/// BM-00f: Maximum Newton-Raphson iterations per elastic-plastic load step.
pub const MAX_NR_ITERS_PER_STEP: usize = 6;
/// BM-00f: Workstation WSL 2 peak RSS memory budget (7.0 GiB safe ceiling inside 7.8 GiB limit).
pub const MAX_WSL_RSS_BYTES: u64 = 7 * 1024 * 1024 * 1024;

// ============================================================================
// Common Math, Analytical Solutions & Procedural Benchmark Geometries
// ============================================================================

pub type Vec3 = [f64; 3];
/// Symmetric 3D Voigt tensor order: [xx, yy, zz, xy, yz, zx].
pub type Voigt6 = [f64; 6];

pub fn relative_error(actual: f64, reference: f64) -> f64 {
    let denom = reference.abs().max(1e-30);
    (actual - reference).abs() / denom
}

pub fn l2_norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

pub fn relative_residual(ax: &[f64], b: &[f64]) -> f64 {
    assert_eq!(ax.len(), b.len());
    let num = ax
        .iter()
        .zip(b.iter())
        .map(|(a, rhs)| (a - rhs).powi(2))
        .sum::<f64>()
        .sqrt();
    let den = l2_norm(b).max(1e-30);
    num / den
}

/// Central finite-difference verification of a 6x6 consistent algorithmic tangent `C_alg`.
///
/// Pass a closure `stress_fn(&strain_voigt) -> stress_voigt` wrapping `fem::plasticity::radial_return`.
pub fn central_diff_tangent<F>(strain: &Voigt6, eps: f64, mut stress_fn: F) -> [[f64; 6]; 6]
where
    F: FnMut(&Voigt6) -> Voigt6,
{
    let mut c_fd = [[0.0_f64; 6]; 6];
    for j in 0..6 {
        let mut e_plus = *strain;
        let mut e_minus = *strain;
        e_plus[j] += eps;
        e_minus[j] -= eps;
        let s_plus = stress_fn(&e_plus);
        let s_minus = stress_fn(&e_minus);
        for i in 0..6 {
            c_fd[i][j] = (s_plus[i] - s_minus[i]) / (2.0 * eps);
        }
    }
    c_fd
}

pub fn max_matrix6_rel_error(actual: &[[f64; 6]; 6], reference: &[[f64; 6]; 6]) -> f64 {
    let mut ref_norm = 0.0_f64;
    let mut diff_norm = 0.0_f64;
    for i in 0..6 {
        for j in 0..6 {
            ref_norm += reference[i][j].powi(2);
            diff_norm += (actual[i][j] - reference[i][j]).powi(2);
        }
    }
    diff_norm.sqrt() / ref_norm.sqrt().max(1e-30)
}

/// Analytical Lamé solution for a pressurized thick-walled cylinder (plane strain).
/// Returns `(u_r(r), sigma_rr(r), sigma_theta(r))`.
pub fn lame_thick_cylinder_plane_strain(
    r: f64,
    r_inner: f64,
    r_outer: f64,
    p_inner: f64,
    e: f64,
    nu: f64,
) -> (f64, f64, f64) {
    let a2 = r_inner * r_inner;
    let b2 = r_outer * r_outer;
    let r2 = r * r;
    let factor = (p_inner * a2) / (b2 - a2);

    let sigma_rr = factor * (1.0 - b2 / r2);
    let sigma_tt = factor * (1.0 + b2 / r2);
    let u_r = ((1.0 + nu) / e) * factor * ((1.0 - 2.0 * nu) * r + b2 / r);
    (u_r, sigma_rr, sigma_tt)
}

/// Exact uniaxial thermal stress for a fully constrained bar: `sigma = -E * alpha * delta_t`.
pub fn analytical_constrained_thermal_stress(e: f64, alpha: f64, delta_t: f64) -> f64 {
    -e * alpha * delta_t
}

/// MacNeal & Harder (1985) 3D unit-cube patch test coordinates:
/// 8 outer unit-cube corners + 8 distorted interior nodes forming 7 irregular Hex8 bricks.
pub fn macneal_harder_patch_nodes() -> [Vec3; 16] {
    [
        // Outer unit cube [0,1]^3 (nodes 0..8)
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        // Distorted interior cube (nodes 8..16)
        [0.249, 0.342, 0.192],
        [0.826, 0.288, 0.288],
        [0.850, 0.649, 0.263],
        [0.273, 0.750, 0.230],
        [0.320, 0.186, 0.643],
        [0.677, 0.305, 0.683],
        [0.788, 0.693, 0.644],
        [0.165, 0.745, 0.702],
    ]
}

/// Standard 7-element Hex8 connectivity for the MacNeal & Harder 3D solid patch test.
/// All 7 elements follow right-handed Abaqus/VTK Hex8 ordering (CCW bottom face viewed from +z,
/// top face offset in +z) so every element has strictly positive Jacobian determinant.
pub fn macneal_harder_patch_hex8_elements() -> [[usize; 8]; 7] {
    [
        [8, 9, 10, 11, 12, 13, 14, 15], // Center distorted brick
        [0, 1, 2, 3, 8, 9, 10, 11],     // Bottom
        [12, 13, 14, 15, 4, 5, 6, 7],   // Top
        [0, 1, 9, 8, 4, 5, 13, 12],     // Front
        [11, 10, 2, 3, 15, 14, 6, 7],   // Back
        [0, 8, 11, 3, 4, 12, 15, 7],    // Left
        [1, 2, 10, 9, 5, 6, 14, 13],    // Right
    ]
}

/// Builds one collapsed quarter-point 20-node wedge-like Hex20 crack-tip element
/// (edge 0-3-4-7 collapsed to crack front at x=0, y=0; radial midside nodes shifted to r/4).
pub fn collapsed_quarter_point_hex20_nodes(radius: f64, theta_rad: f64, dz: f64) -> [Vec3; 20] {
    let ct = theta_rad.cos();
    let st = theta_rad.sin();
    let c_half = (0.5 * theta_rad).cos();
    let s_half = (0.5 * theta_rad).sin();

    let r_qp = 0.25 * radius;
    [
        // 8 corner nodes (nodes 0,3 and 4,7 collapsed onto the crack front)
        [0.0, 0.0, 0.0],
        [radius, 0.0, 0.0],
        [radius * ct, radius * st, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, dz],
        [radius, 0.0, dz],
        [radius * ct, radius * st, dz],
        [0.0, 0.0, dz],
        // 12 midside nodes (quarter-point shifted along radial edges 0-1, 3-2, 4-5, 7-6)
        [r_qp, 0.0, 0.0],
        [radius * c_half, radius * s_half, 0.0],
        [r_qp * ct, r_qp * st, 0.0],
        [0.0, 0.0, 0.0],
        [r_qp, 0.0, dz],
        [radius * c_half, radius * s_half, dz],
        [r_qp * ct, r_qp * st, dz],
        [0.0, 0.0, dz],
        [0.0, 0.0, 0.5 * dz],
        [radius, 0.0, 0.5 * dz],
        [radius * ct, radius * st, 0.5 * dz],
        [0.0, 0.0, 0.5 * dz],
    ]
}

/// Generates a 1-element-thick 3D Cook's membrane mesh (x in [0, 48], y_bot: 0->44, y_top: 44->60).
pub fn cooks_membrane_grid(nx: usize, ny: usize, thickness: f64) -> (Vec<Vec3>, Vec<[usize; 8]>) {
    let mut nodes = Vec::with_capacity((nx + 1) * (ny + 1) * 2);
    for k in 0..=1 {
        let z = (k as f64) * thickness;
        for j in 0..=ny {
            let eta = (j as f64) / (ny as f64);
            for i in 0..=nx {
                let xi = (i as f64) / (nx as f64);
                let x = 48.0 * xi;
                let y_bot = 44.0 * xi;
                let y_top = 44.0 + 16.0 * xi;
                let y = y_bot + eta * (y_top - y_bot);
                nodes.push([x, y, z]);
            }
        }
    }

    let stride_y = nx + 1;
    let stride_z = (nx + 1) * (ny + 1);
    let idx = |i: usize, j: usize, k: usize| k * stride_z + j * stride_y + i;

    let mut elems = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        for i in 0..nx {
            elems.push([
                idx(i, j, 0),
                idx(i + 1, j, 0),
                idx(i + 1, j + 1, 0),
                idx(i, j + 1, 0),
                idx(i, j, 1),
                idx(i + 1, j, 1),
                idx(i + 1, j + 1, 1),
                idx(i, j + 1, 1),
            ]);
        }
    }
    (nodes, elems)
}

/// Reads current process RSS in bytes on Linux/WSL 2 from `/proc/self/status`.
pub fn current_rss_bytes() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: u64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb * 1024);
        }
    }
    None
}

// ============================================================================
// BM-00a: 3D Solid Elements (Hex8, Hex20) & Collapsed Crack-Tip Quadrature
// Targets: crates/fem/src/shape.rs (hex8, hex20)
//          crates/fem/src/quadrature.rs (hexahedron_and_face_rules)
// ============================================================================

#[cfg(test)]
mod bm00a_elements_and_quadrature {
    use super::*;

    /// Irons (1971) / Hammer-Stroud 14-point degree-5 symmetric quadrature rule on [-1, 1]^3.
    /// Exact for all polynomials up to total degree 5 (6 axial points + 8 cube-diagonal points).
    /// Provided locally until a native `Rule::Hex14` variant is added to `crates/fem/src/quadrature.rs`.
    fn irons_14_hex_points() -> Vec<fem::quadrature::Point> {
        let b = 0.795_822_425_754_221_5_f64;
        let c = 0.758_786_910_639_328_1_f64;
        let wb = 0.886_426_592_797_783_9_f64;
        let wc = 0.335_180_055_401_662_1_f64;

        let mut pts = Vec::with_capacity(14);
        for s in [-1.0_f64, 1.0_f64] {
            pts.push(fem::quadrature::Point { xi: [s * b, 0.0, 0.0], weight: wb });
            pts.push(fem::quadrature::Point { xi: [0.0, s * b, 0.0], weight: wb });
            pts.push(fem::quadrature::Point { xi: [0.0, 0.0, s * b], weight: wb });
        }
        for sx in [-1.0_f64, 1.0_f64] {
            for sy in [-1.0_f64, 1.0_f64] {
                for sz in [-1.0_f64, 1.0_f64] {
                    pts.push(fem::quadrature::Point {
                        xi: [sx * c, sy * c, sz * c],
                        weight: wc,
                    });
                }
            }
        }
        pts
    }

    #[test]
    fn bm00a_macneal_harder_hex8_patch_test() {
        let nodes = macneal_harder_patch_nodes();
        let elems = macneal_harder_patch_hex8_elements();
        assert_eq!(nodes.len(), 16);
        assert_eq!(elems.len(), 7);

        // Prescribed linear displacement field producing constant strain/stress:
        // u = 1e-3 * (x + y/2 + z/2), v = 1e-3 * (x/2 + y + z/2), w = 1e-3 * (x/2 + y/2 + z)
        // E = 1e6, nu = 0.25 -> exact constant Cauchy stress:
        // sigma_xx = sigma_yy = sigma_zz = 2000.0, sigma_xy = sigma_yz = sigma_zx = 400.0
        let expected_stress: Voigt6 = [2000.0, 2000.0, 2000.0, 400.0, 400.0, 400.0];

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
        m.add_set("all", model::Set { elements: all_elems, ..model::Set::default() })
            .unwrap();
        m.add_material(
            "elastic",
            model::Material {
                elastic: Some(model::Elastic::Isotropic {
                    young: 1.0e6,
                    poisson: 0.25,
                }),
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
            },
        )
        .unwrap();
        m.add_step(model::Step::new("Step", model::Procedure::Static {}), None)
            .unwrap();

        for i in 0..8 {
            let [x, y, z] = nodes[i];
            let u = 1e-3 * (x + 0.5 * y + 0.5 * z);
            let v = 1e-3 * (0.5 * x + y + 0.5 * z);
            let w = 1e-3 * (0.5 * x + 0.5 * y + z);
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
            m.set_boundary_condition_active("Step", &set_name, true)
                .unwrap();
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
    fn bm00a_collapsed_quarter_point_hex20_quadrature_parity() {
        let qp_nodes = collapsed_quarter_point_hex20_nodes(1.0, std::f64::consts::FRAC_PI_4, 1.0);
        assert_eq!(qp_nodes.len(), 20);

        // Evaluate element stiffness matrices K_14 (Irons 14-pt degree-5) and K_27 (3x3x3 = 27-pt)
        // using `fem::shape::hex20` + `fem::quadrature::Rule::Hex(3)`:
        // 1. Assert det(J) > 0.0 at every interior quadrature point of both rules.
        // 2. Assert strain-energy parity u^T K_14 u vs. u^T K_27 u on:
        //    - a constant-strain patch field (< TOL_PATCH_STRESS), and
        //    - the Mode-I asymptotic sqrt(r) crack-tip displacement field (< TOL_QUAD_PARITY = 0.1%).
        //
        // Note: Raw untied 60x60 Frobenius norm ||K_a - K_b||_F / ||K_b||_F diverges with
        // quadrature order (~0.159 for 14-pt vs. 27-pt, ~0.174 for 27-pt vs. 64-pt) because
        // unconstrained relative separation of coincident crack-front nodes {0,3,11}, {4,7,15},
        // and {16,19} produces a non-integrable 1/(1 + xi) singularity at xi = -1.
        let e_mod = 200_000.0_f64;
        let nu = 0.3_f64;
        let lam = e_mod * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        let mu = e_mod / (2.0 * (1.0 + nu));
        let mut c_mat = [[0.0_f64; 6]; 6];
        for i in 0..3 {
            for j in 0..3 {
                c_mat[i][j] = lam;
            }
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
                assert!(det_j > 0.0, "det(J) must be positive at interior GP, got {det_j}");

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

                let mut b = [[0.0_f64; 60]; 6];
                for a in 0..20 {
                    let mut dn = [0.0_f64; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            dn[i] += d_xi[a][j] * inv_j[j][i];
                        }
                    }
                    let col = 3 * a;
                    b[0][col] = dn[0];
                    b[1][col + 1] = dn[1];
                    b[2][col + 2] = dn[2];
                    b[3][col] = dn[1];
                    b[3][col + 1] = dn[0];
                    b[4][col + 1] = dn[2];
                    b[4][col + 2] = dn[1];
                    b[5][col] = dn[2];
                    b[5][col + 2] = dn[0];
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

        let pts_14 = irons_14_hex_points();
        let pts_27 = fem::quadrature::Rule::Hex(3).points();
        let k_14 = assemble_k(&pts_14);
        let k_27 = assemble_k(&pts_27);

        // 1. Constant-strain displacement field (exact polynomial integration check).
        let mut u_const = [0.0_f64; 60];
        for (a, &[x, y, z]) in qp_nodes.iter().enumerate() {
            u_const[3 * a] = 1e-3 * (x + 0.5 * y + 0.5 * z);
            u_const[3 * a + 1] = 1e-3 * (0.5 * x + y + 0.5 * z);
            u_const[3 * a + 2] = 1e-3 * (0.5 * x + 0.5 * y + z);
        }
        let e_const_14 = quad_form(&k_14, &u_const);
        let e_const_27 = quad_form(&k_27, &u_const);
        let const_err = relative_error(e_const_14, e_const_27);
        assert!(
            const_err < TOL_PATCH_STRESS,
            "Hex20 quarter-point constant-strain energy parity {const_err} >= {TOL_PATCH_STRESS}"
        );

        // 2. Mode-I plane-strain asymptotic sqrt(r) crack-tip field.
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
        let e_mode1_14 = quad_form(&k_14, &u_mode1);
        let e_mode1_27 = quad_form(&k_27, &u_mode1);
        let mode1_err = relative_error(e_mode1_14, e_mode1_27);
        assert!(
            mode1_err < TOL_QUAD_PARITY,
            "Hex20 quarter-point Mode-I 14-pt vs. 27-pt energy parity {mode1_err} >= {TOL_QUAD_PARITY}"
        );
    }
}

// ============================================================================
// BM-00b: Volumetric Locking & Hourglass Mitigation
// Targets: crates/fem/src/hybrid.rs (hybrid_stiffness, PressureField)
//          crates/fem/src/finite.rs (mixed_responses, hex8_hourglass)
// ============================================================================

#[cfg(test)]
mod bm00b_volumetric_locking_and_hourglass {
    use super::*;

    #[test]
    fn bm00b_cooks_membrane_near_incompressible_locking() {
        let (nodes, elems) = cooks_membrane_grid(8, 8, 1.0);
        assert_eq!(elems.len(), 64);
        assert!(!nodes.is_empty());

        // Near-incompressible test parameters (OpenGeoSys / Schroder et al. benchmark):
        let _e_mpa = 240.565_f64;
        let _nu_values = [0.499_f64, 0.4999_f64];

        // WIRE:
        // 1. Assemble with `fem::hybrid::hybrid_stiffness` (`PressureField`) and
        //    `fem::finite::mixed_responses` + `fem::finite::hex8_hourglass`.
        // 2. Clamp x = 0 face, apply uniform upward shear traction on x = 48 face,
        //    constrain z = 0 and z = thickness (plane strain).
        // 3. Compare top-right tip vertical displacement against WARP3D B-bar golden value
        //    within `TOL_LOCKING_PARITY` (1.0%) and check zero spurious hourglass modes.
        todo!("Wire fem::hybrid::hybrid_stiffness + fem::finite::hex8_hourglass for BM-00b");
    }

    #[test]
    fn bm00b_thick_walled_cylinder_lame_incompressible() {
        let (r_i, r_o, p_i, e, nu) = (100.0, 200.0, 10.0, 207_000.0, 0.499);
        let (u_inner, s_rr_inner, s_tt_inner) =
            lame_thick_cylinder_plane_strain(r_i, r_i, r_o, p_i, e, nu);
        assert!(u_inner > 0.0);
        assert!((s_rr_inner + p_i).abs() < 1e-12);
        assert!(s_tt_inner > 0.0);

        // WIRE: Solve a 1-sector 3D Hex20/Hex8 hybrid cylinder slice with symmetry BCs
        // and verify inner-wall radial displacement and hoop stress match Lamé within
        // `TOL_LOCKING_PARITY` (1.0%).
        todo!("Wire thick-walled cylinder hybrid element test for BM-00b");
    }
}

// ============================================================================
// BM-00c: Small- & Finite-Strain Kinematics + J2 Plasticity
// Targets: crates/fem/src/plasticity.rs (J2, radial_return, tangent, table)
//          crates/fem/src/elastoplastic.rs (finite_isochoric)
//          crates/fem/src/finite.rs (Solid::finite_strain, geometric_stiffness)
//          crates/model/src/materials.rs (Hardening, HardeningPoint)
// ============================================================================

#[cfg(test)]
mod bm00c_kinematics_and_j2_plasticity {
    use super::*;

    #[test]
    fn bm00c_j2_radial_return_and_consistent_tangent() {
        // Piecewise-linear hardening curve representative of API 5L X65 / SA-516 Gr. 70:
        // (plastic_strain, flow_stress_mpa)
        let _hardening_table = [
            (0.00_f64, 355.0_f64),
            (0.02_f64, 420.0_f64),
            (0.10_f64, 510.0_f64),
            (0.25_f64, 560.0_f64),
        ];

        // WIRE:
        // 1. Construct `model::materials::Hardening` from `_hardening_table` (`HardeningPoint`)
        //    and initialize `fem::plasticity::J2`.
        // 2. Drive a multiaxial plastic trial strain increment through `radial_return`.
        // 3. Assert yield function |f(sigma, eps_p)| / sigma_y < TOL_YIELD_RESIDUAL (1e-10).
        // 4. Compute numerical tangent via `central_diff_tangent(&strain, 1e-7, |e| ...)`
        //    and assert `max_matrix6_rel_error(&c_alg, &c_fd) < TOL_TANGENT_FD` (1e-6).
        todo!("Wire fem::plasticity::{{J2, radial_return, tangent}} for BM-00c");
    }

    #[test]
    fn bm00c_finite_strain_simple_shear_and_uniaxial_parity() {
        // WIRE:
        // 1. Run single-element Hex8/Hex20 uniaxial tension and simple shear up to 20% strain
        //    through `fem::finite::Solid::finite_strain` + `fem::elastoplastic::finite_isochoric`.
        // 2. Verify deformation gradient F, 1st Piola-Kirchhoff stress P = det(F) * sigma * F^{-T},
        //    and Cauchy stress match WARP3D unrotated-Cauchy reference within
        //    `TOL_SMALL_STRAIN_PARITY` (0.5% small-strain) and `TOL_FINITE_STRAIN_PARITY` (1.0% finite-strain).
        todo!("Wire fem::elastoplastic::finite_isochoric + Solid::finite_strain for BM-00c");
    }
}

// ============================================================================
// BM-00d: Thermal Strain & Linear Initial Stress Isolation
// Targets: crates/fem/src/element.rs (ThermalStrain, thermal_load,
//                                     initial_stress_at, initial_stress_load)
//          crates/fem/src/finite.rs (Temperature, Heat)
//          crates/solver/src/system.rs (add_thermal_loads, Elem::initial_stress)
// ============================================================================

#[cfg(test)]
mod bm00d_thermal_and_initial_stress {
    use super::*;

    #[test]
    fn bm00d_free_and_constrained_thermal_expansion() {
        let (e_mpa, alpha, delta_t) = (200_000.0, 1.2e-5, 100.0);
        let expected_sigma_xx = analytical_constrained_thermal_stress(e_mpa, alpha, delta_t);
        assert!((expected_sigma_xx + 240.0).abs() < 1e-12);

        // WIRE:
        // Case 1 (Free expansion): Single Hex20 cube with minimal rigid-body constraints,
        //   uniform delta_T = 100 C via `fem::element::thermal_load` / `solver::system::add_thermal_loads`.
        //   Assert max |sigma_ij| < TOL_FREE_THERMAL_STRESS (1e-12) and uniform strain = alpha * delta_T.
        // Case 2 (Constrained bar): Fix x=0 and x=L faces, allow Poisson lateral expansion.
        //   Assert relative_error(sigma_xx, expected_sigma_xx) < TOL_CONSTRAINED_THERMAL (1e-10).
        todo!("Wire fem::element::ThermalStrain + solver::system::add_thermal_loads for BM-00d");
    }

    #[test]
    fn bm00d_linear_initial_stress_static_equilibrium() {
        // WIRE:
        // Apply a self-equilibrating initial stress field via `fem::element::initial_stress_load`
        // and `solver::system::Elem::initial_stress` with zero external forces.
        // Assert static equilibrium residual ||R|| / ||F_init|| < TOL_FORCE_BALANCE (1e-10).
        todo!("Wire fem::element::initial_stress_load + solver::system::Elem::initial_stress for BM-00d");
    }
}

// ============================================================================
// BM-00e: Surface Pressure & Large-Deflection Follower Loads
// Targets: crates/fem/src/face.rs (pressure, follower_pressure)
// ============================================================================

#[cfg(test)]
mod bm00e_pressure_and_follower_loads {
    use super::*;

    #[test]
    fn bm00e_large_deflection_follower_pressure_cantilever() {
        // WIRE:
        // 1. Model a slender 3D Hex20 cantilever under large-deflection surface pressure
        //    using `fem::face::follower_pressure` vs. conservative `fem::face::pressure`.
        // 2. Verify deformed normal-direction load update produces distinct response from
        //    conservative pressure and matches WARP3D follower-load deflection within
        //    `TOL_FOLLOWER_DEFLECTION` (0.5%) with quadratic NR convergence.
        todo!("Wire fem::face::pressure and fem::face::follower_pressure for BM-00e");
    }
}

// ============================================================================
// BM-00f: Sparse Direct Solver & Nonlinear Newton-Raphson Profiling
// Targets: crates/solver/src/cholesky.rs, crates/solver/src/ldlt.rs
//          crates/solver/src/nonlinear.rs (Run, increment, line_search, CriticalPoint)
// ============================================================================

#[cfg(test)]
mod bm00f_sparse_solver_and_newton_raphson {
    use super::*;

    #[test]
    fn bm00f_tier1_sparse_direct_solve_residual() {
        // WIRE:
        // Assemble a small SPD & indefinite system (~1k DOF) and solve with both
        // `solver::cholesky` and `solver::ldlt`.
        // Assert `relative_residual(&k_x, &f) < TOL_LINEAR_SOLVE_RES` (1e-12).
        todo!("Wire solver::cholesky and solver::ldlt residual check for BM-00f Tier 1");
    }

    #[test]
    #[ignore = "Run in --release mode for 10k-100k DOF wall-clock & WSL 2 RAM profiling"]
    fn bm00f_release_nonlinear_nr_and_memory_profile() {
        let start = Instant::now();

        // WIRE:
        // 1. Build a 10k-50k DOF elastic-plastic Hex20 benchmark mesh.
        // 2. Run `solver::nonlinear::Run` with `increment`, `line_search`, and `CriticalPoint`.
        // 3. Assert every converged elastic-plastic step finishes in <= MAX_NR_ITERS_PER_STEP (6)
        //    iterations with quadratic residual decay.
        let elapsed = start.elapsed();
        if let Some(peak_rss) = current_rss_bytes() {
            println!(
                "BM-00f elapsed: {:?}, peak RSS: {:.2} MiB",
                elapsed,
                peak_rss as f64 / (1024.0 * 1024.0)
            );
            assert!(
                peak_rss < MAX_WSL_RSS_BYTES,
                "Peak RSS exceeded safe WSL 2 budget"
            );
        }
        todo!("Wire solver::nonlinear::Run profiling for BM-00f");
    }
}