//! Shared tolerances, canonical Voigt `(xx, yy, zz, xy, xz, yz)` helpers, analytical
//! solutions, 3-mesh `p_obs` helper, procedural Hex8/Hex20 builders, and Linux `VmHWM` reader.

#![allow(dead_code)]

// ============================================================================
// DOC-06 Rev 4 Quantitative Pass Tolerances
// ============================================================================

/// BM-00a: Constant stress/strain patch test exactness & straight-edge area.
pub const TOL_PATCH_STRESS: f64 = 1e-12;
/// BM-00a: Collapsed quarter-point Hex20 Rule::Hex(3) vs. Rule::Hex(4) stiffness/energy parity (0.5%).
pub const TOL_QUAD_PARITY: f64 = 5e-3;

/// BM-00b: Lamé thick cylinder & analytical elastic-plastic cylinder parity (0.5%).
pub const TOL_LAME_PARITY: f64 = 5e-3;
/// BM-00b: Near-incompressible Cook's membrane parity (1.0%).
pub const TOL_LOCKING_PARITY: f64 = 1e-2;
/// BM-00b & BM-00d: Observed spatial order-of-accuracy tolerance (±10% of p_th).
pub const TOL_POBS_REL: f64 = 0.10;

/// BM-00c: J2 radial return yield surface residual.
pub const TOL_YIELD_RESIDUAL: f64 = 1e-10;
/// BM-00c: Consistent algorithmic tangent vs. central finite-difference Jacobian.
pub const TOL_TANGENT_FD: f64 = 1e-6;
/// BM-00c: Small-strain stress parity (0.5%).
pub const TOL_SMALL_STRAIN_PARITY: f64 = 5e-3;
/// BM-00c: Finite-strain stress parity up to gamma = 0.50 (1.0%).
pub const TOL_FINITE_STRAIN_PARITY: f64 = 1e-2;

/// BM-00d: Unconstrained free thermal expansion stress tolerance.
pub const TOL_FREE_THERMAL_STRESS: f64 = 1e-12;
/// BM-00d: Fully constrained thermal bar stress error tolerance.
pub const TOL_CONSTRAINED_THERMAL: f64 = 1e-10;
/// BM-00d: Linear initial-stress static force balance residual.
pub const TOL_FORCE_BALANCE: f64 = 1e-10;
/// BM-00d: Timoshenko & Goodier hollow cylinder stress parity (0.5%).
pub const TOL_THERMAL_CYLINDER: f64 = 5e-3;

/// BM-00e: Follower load-stiffness tangent vs. central finite-difference Jacobian.
pub const TOL_FOLLOWER_TANGENT_FD: f64 = 1e-6;
/// BM-00e: Large-deflection follower pressure tip deflection parity vs. Elastica (0.5%).
pub const TOL_FOLLOWER_DEFLECTION: f64 = 5e-3;

/// BM-00f: Sparse direct linear solve relative residual ||Kx - f|| / ||f||.
pub const TOL_LINEAR_SOLVE_RES: f64 = 1e-12;
/// BM-00f: Maximum Newton-Raphson iterations per elastic-plastic load step.
pub const MAX_NR_ITERS_PER_STEP: usize = 6;
/// BM-00f: 50k DOF peak solver RSS budget (4.0 GiB).
pub const MAX_RSS_50K_BYTES: u64 = 4 * 1024 * 1024 * 1024;
/// BM-00f: 100k DOF peak solver RSS budget (7.0 GiB).
pub const MAX_RSS_100K_BYTES: u64 = 7 * 1024 * 1024 * 1024;

// ============================================================================
// Common Math & Canonical Voigt6: [xx, yy, zz, xy, xz, yz]
// ============================================================================

pub type Vec3 = [f64; 3];
/// FieldCraft canonical symmetric 3D Voigt order: `[xx, yy, zz, xy, xz, yz]`.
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

/// Observed spatial order of accuracy `p_obs` from errors on two systematically refined meshes
/// (`h_coarse / h_fine = r > 1.0`) per ASME V&V 10.1 §7.1 Eq. 4.
pub fn observed_order_of_accuracy(err_coarse: f64, err_fine: f64, refinement_ratio: f64) -> f64 {
    (err_coarse.abs() / err_fine.abs().max(1e-30)).ln() / refinement_ratio.ln()
}

/// Central finite-difference verification of a 6x6 consistent algorithmic tangent `C_alg`.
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

// ============================================================================
// Analytical Solutions
// ============================================================================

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

/// Timoshenko & Goodier (1970) steady-state logarithmic thermal stress in a hollow cylinder
/// (`T(r_i) = delta_t`, `T(r_o) = 0`, plane strain `eps_z = 0`).
/// Returns `(sigma_r, sigma_theta, sigma_z)`.
pub fn timoshenko_hollow_cylinder_thermal(
    r: f64,
    r_i: f64,
    r_o: f64,
    e: f64,
    nu: f64,
    alpha: f64,
    delta_t: f64,
) -> (f64, f64, f64) {
    let ln_ba = (r_o / r_i).ln();
    let ln_br = (r_o / r).ln();
    let a2 = r_i * r_i;
    let b2 = r_o * r_o;
    let r2 = r * r;
    let coeff = (e * alpha * delta_t) / (2.0 * (1.0 - nu) * ln_ba);
    let sigma_r = coeff * (-ln_br - a2 / (b2 - a2) * (1.0 - b2 / r2) * ln_ba);
    let sigma_theta = coeff * (1.0 - ln_br - a2 / (b2 - a2) * (1.0 + b2 / r2) * ln_ba);
    let t_r = delta_t * ln_br / ln_ba;
    let sigma_z = nu * (sigma_r + sigma_theta) - e * alpha * t_r;
    (sigma_r, sigma_theta, sigma_z)
}

// ============================================================================
// Procedural Mesh Builders
// ============================================================================

/// MacNeal & Harder (1985) 3D unit-cube patch test coordinates (16 nodes).
pub fn macneal_harder_patch_nodes() -> [Vec3; 16] {
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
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
pub fn macneal_harder_patch_hex8_elements() -> [[usize; 8]; 7] {
    [
        [8, 9, 10, 11, 12, 13, 14, 15],
        [0, 1, 2, 3, 8, 9, 10, 11],
        [12, 13, 14, 15, 4, 5, 6, 7],
        [0, 1, 9, 8, 4, 5, 13, 12],
        [11, 10, 2, 3, 15, 14, 6, 7],
        [0, 8, 11, 3, 4, 12, 15, 7],
        [1, 2, 10, 9, 5, 6, 14, 13],
    ]
}

/// Builds one collapsed quarter-point 20-node wedge-like Hex20 crack-tip element
/// (face `xi = -1` / nodes 0,3,4,7 collapsed to `r = 0`; radial midside nodes at `r = L/4`).
pub fn collapsed_quarter_point_hex20_nodes(radius: f64, theta_rad: f64, dz: f64) -> [Vec3; 20] {
    let ct = theta_rad.cos();
    let st = theta_rad.sin();
    let r_qp = 0.25 * radius;
    [
        [0.0, 0.0, 0.0],
        [radius, 0.0, 0.0],
        [radius * ct, radius * st, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, dz],
        [radius, 0.0, dz],
        [radius * ct, radius * st, dz],
        [0.0, 0.0, dz],
        [r_qp, 0.0, 0.0],
        [0.5 * radius * (1.0 + ct), 0.5 * radius * st, 0.0],
        [r_qp * ct, r_qp * st, 0.0],
        [0.0, 0.0, 0.0],
        [r_qp, 0.0, dz],
        [0.5 * radius * (1.0 + ct), 0.5 * radius * st, dz],
        [r_qp * ct, r_qp * st, dz],
        [0.0, 0.0, dz],
        [0.0, 0.0, 0.5 * dz],
        [radius, 0.0, 0.5 * dz],
        [radius * ct, radius * st, 0.5 * dz],
        [0.0, 0.0, 0.5 * dz],
    ]
}

/// Generates a 1-element-thick 3D Cook's membrane Hex8 mesh (`x in [0, 48]`).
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

/// Builds a regular 3D Hex20 block mesh (`[0, lx] x [0, ly] x [0, lz]`) into `model::Model`.
pub fn build_hex20_block(
    nx: usize,
    ny: usize,
    nz: usize,
    lx: f64,
    ly: f64,
    lz: f64,
) -> model::Model {
    let mut m = model::Model::default();
    let mut node_map = std::collections::BTreeMap::<(usize, usize, usize), u32>::new();
    let mut next_node = 1_u32;

    let mut get_node = |m: &mut model::Model, ix: usize, iy: usize, iz: usize| -> u32 {
        if let Some(&lbl) = node_map.get(&(ix, iy, iz)) {
            return lbl;
        }
        let x = lx * (ix as f64) / ((2 * nx) as f64);
        let y = ly * (iy as f64) / ((2 * ny) as f64);
        let z = lz * (iz as f64) / ((2 * nz) as f64);
        let lbl = next_node;
        next_node += 1;
        m.set_node(lbl, [x, y, z]).unwrap();
        node_map.insert((ix, iy, iz), lbl);
        lbl
    };

    let mut elems = Vec::with_capacity(nx * ny * nz);
    let mut next_elem = 1_u32;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let (x0, x1, x2) = (2 * i, 2 * i + 1, 2 * i + 2);
                let (y0, y1, y2) = (2 * j, 2 * j + 1, 2 * j + 2);
                let (z0, z1, z2) = (2 * k, 2 * k + 1, 2 * k + 2);
                let conn = vec![
                    get_node(&mut m, x0, y0, z0),
                    get_node(&mut m, x2, y0, z0),
                    get_node(&mut m, x2, y2, z0),
                    get_node(&mut m, x0, y2, z0),
                    get_node(&mut m, x0, y0, z2),
                    get_node(&mut m, x2, y0, z2),
                    get_node(&mut m, x2, y2, z2),
                    get_node(&mut m, x0, y2, z2),
                    get_node(&mut m, x1, y0, z0),
                    get_node(&mut m, x2, y1, z0),
                    get_node(&mut m, x1, y2, z0),
                    get_node(&mut m, x0, y1, z0),
                    get_node(&mut m, x1, y0, z2),
                    get_node(&mut m, x2, y1, z2),
                    get_node(&mut m, x1, y2, z2),
                    get_node(&mut m, x0, y1, z2),
                    get_node(&mut m, x0, y0, z1),
                    get_node(&mut m, x2, y0, z1),
                    get_node(&mut m, x2, y2, z1),
                    get_node(&mut m, x0, y2, z1),
                ];
                let elbl = next_elem;
                next_elem += 1;
                m.set_element(elbl, model::ElementKind::Hex20, conn).unwrap();
                elems.push(elbl);
            }
        }
    }
    m.add_set("all", model::Set { elements: elems, ..model::Set::default() }).unwrap();
    m
}

/// Reads peak process RSS (`VmHWM`) in bytes on Linux/WSL 2 from `/proc/self/status`.
#[cfg(target_os = "linux")]
pub fn current_rss_bytes() -> u64 {
    let status = std::fs::read_to_string("/proc/self/status")
        .expect("Failed to read /proc/self/status for VmHWM");
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: u64 = rest
                .split_whitespace()
                .next()
                .and_then(|s| s.parse().ok())
                .expect("Failed to parse VmHWM value from /proc/self/status");
            return kb * 1024;
        }
    }
    panic!("VmHWM entry not found in /proc/self/status");
}

/// Non-Linux hosts must fail explicitly rather than silently skipping `bm00f` RSS assertions.
#[cfg(not(target_os = "linux"))]
pub fn current_rss_bytes() -> u64 {
    panic!("BM-00f VmHWM memory assertions require Linux /proc/self/status");
}
