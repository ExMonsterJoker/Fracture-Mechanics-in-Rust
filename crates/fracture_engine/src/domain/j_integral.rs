//! Small-strain mechanical domain `J`-integral volume quadrature (`dielem_a.f`).

use std::collections::BTreeSet;

use fem::dense::inverse3;
use fem::shape::{hex8, hex20};
use model::ElementKind;

use crate::domain::q_field::{FrontQOrder, element_q_values};
use crate::domain::rings::RingPlan;
use crate::frame::front::CrackFront;
use crate::frame::triad::LocalTriad;
use crate::snapshot::context::{DomainSubsetCache, FractureContext};
use crate::{FractureError, Result};

/// Integrate unnormalized small-strain mechanical domain integral `J_mech_bar`
/// over `ring_plan.elements` in deterministic sorted `elem_label` and GP order.
pub fn evaluate_small_strain_j_mech_bar(
    ctx: &FractureContext,
    cache: &DomainSubsetCache,
    triad: &LocalTriad,
    front: &CrackFront,
    ring_plan: &RingPlan,
    ring1_elements: &BTreeSet<u32>,
    front_q_order: FrontQOrder,
) -> Result<f64> {
    let mut j_mech_bar = 0.0_f64;

    for &elem_label in &ring_plan.elements {
        let entry = ctx.elements.get(&elem_label).ok_or_else(|| {
            FractureError::InvalidInput(format!("ring plan references missing element {elem_label}"))
        })?;
        let gp_slice = cache.gauss_points(elem_label).ok_or_else(|| {
            FractureError::InvalidInput(format!("cache missing Gauss points for element {elem_label}"))
        })?;

        let n_nodes = entry.nodes.len();
        let mut xyz_local = Vec::with_capacity(n_nodes);
        let mut u_local = Vec::with_capacity(n_nodes);
        for &n in &entry.nodes {
            xyz_local.push(triad.point_to_local(ctx.node_coords(n)?));
            let u_g = cache.displacement(n).ok_or_else(|| {
                FractureError::InvalidInput(format!("cache missing displacement for node {n}"))
            })?;
            u_local.push(triad.vector_to_local(u_g));
        }

        let is_ring1 = ring1_elements.contains(&elem_label);
        let q_elem = element_q_values(
            entry,
            &xyz_local,
            ring_plan,
            front,
            is_ring1,
            front_q_order,
        );

        let q_min = q_elem.iter().copied().fold(f64::INFINITY, f64::min);
        let q_max = q_elem.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if (q_max - q_min).abs() <= 1e-15 {
            continue;
        }

        let rule_pts = entry.rule.points();
        for (pt, gp) in rule_pts.iter().zip(gp_slice.iter()) {
            let shape = match entry.kind {
                ElementKind::Hex8 => hex8(pt.xi),
                ElementKind::Hex20 => hex20(pt.xi),
                other => {
                    return Err(FractureError::InvalidInput(format!(
                        "unsupported element kind {other:?}"
                    )));
                }
            };

            let mut jac = [[0.0_f64; 3]; 3];
            for (a, &dn) in shape.derivatives().iter().enumerate() {
                for k in 0..3 {
                    for m in 0..3 {
                        jac[k][m] += xyz_local[a][k] * dn[m];
                    }
                }
            }

            let Some((jac_inv, det_j)) = inverse3(&jac) else {
                return Err(FractureError::SnapshotError(fem::Error::Degenerate(
                    format!("singular Jacobian in element {elem_label}"),
                )));
            };
            if det_j <= 0.0 {
                return Err(FractureError::SnapshotError(fem::Error::Degenerate(
                    format!("non-positive det(J)={det_j:.3e} in element {elem_label}"),
                )));
            }

            let mut du_dx1 = [0.0_f64; 3];
            let mut dq_dx = [0.0_f64; 3];
            for (a, &dn) in shape.derivatives().iter().enumerate() {
                let dn_dx0 = dn[0] * jac_inv[0][0] + dn[1] * jac_inv[1][0] + dn[2] * jac_inv[2][0];
                let dn_dx1 = dn[0] * jac_inv[0][1] + dn[1] * jac_inv[1][1] + dn[2] * jac_inv[2][1];
                let dn_dx2 = dn[0] * jac_inv[0][2] + dn[1] * jac_inv[1][2] + dn[2] * jac_inv[2][2];

                du_dx1[0] += dn_dx0 * u_local[a][0];
                du_dx1[1] += dn_dx0 * u_local[a][1];
                du_dx1[2] += dn_dx0 * u_local[a][2];

                dq_dx[0] += dn_dx0 * q_elem[a];
                dq_dx[1] += dn_dx1 * q_elem[a];
                dq_dx[2] += dn_dx2 * q_elem[a];
            }

            let sig = triad.voigt_stress_to_local_mat3(&gp.sigma);
            let w_eff = gp.w_mech_0();
            let j1 = -w_eff * dq_dx[0];
            let mut j2 = 0.0_f64;
            for j in 0..3 {
                let sig_dq = sig[j][0] * dq_dx[0] + sig[j][1] * dq_dx[1] + sig[j][2] * dq_dx[2];
                j2 += sig_dq * du_dx1[j];
            }

            j_mech_bar += (j1 + j2) * pt.weight * det_j;
        }
    }

    Ok(j_mech_bar)
}
