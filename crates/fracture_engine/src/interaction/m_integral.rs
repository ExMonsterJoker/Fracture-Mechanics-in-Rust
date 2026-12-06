//! Two-state mechanical interaction volume and surface integral (`dielem_b.f`).

use std::collections::{BTreeMap, BTreeSet};

use fem::dense::inverse3;
use fem::shape::{hex8, hex20};
use model::ElementKind;

use crate::domain::q_field::{FrontQOrder, element_q_values};
use crate::domain::rings::RingPlan;
use crate::frame::curvature::CurvatureFit;
use crate::frame::front::CrackFront;
use crate::frame::triad::LocalTriad;
use crate::interaction::aux_fields::{ALL_AUX_MODES, eval_aux_field};
use crate::interaction::face_i::evaluate_interaction_face_bar;
use crate::interaction::polar::polar_coords;
use crate::result::PlaneConstraint;
use crate::snapshot::context::{DomainSubsetCache, FractureContext};
use crate::{FractureError, Result};

/// Integrate unnormalized mechanical interaction integrals `I_bar` for
/// `[ModeI, ModeII, ModeIII, TStress]` over `ring_plan.elements` plus any crack-face tractions.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_interaction_bar(
    ctx: &FractureContext,
    cache: &DomainSubsetCache,
    triad: &LocalTriad,
    front: &CrackFront,
    curvature: &CurvatureFit,
    front_local_segments: &[([f64; 3], [f64; 3])],
    ring_plan: &RingPlan,
    ring1_elements: &BTreeSet<u32>,
    front_q_order: FrontQOrder,
    young: f64,
    poisson: f64,
    plane_constraint: PlaneConstraint,
    crack_faces_by_elem: &BTreeMap<u32, Vec<usize>>,
) -> Result<[f64; 4]> {
    let mut i_vol_bar = [0.0_f64; 4];

    for &elem_label in &ring_plan.elements {
        let entry = ctx.elements.get(&elem_label).ok_or_else(|| {
            FractureError::InvalidInput(format!("ring plan references missing element {elem_label}"))
        })?;
        let gp_slice = cache.gauss_points(elem_label).ok_or_else(|| {
            FractureError::InvalidInput(format!(
                "cache missing Gauss points for element {elem_label}"
            ))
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

            let mut xyz_gp_local = [0.0_f64; 3];
            for (a, &ni) in shape.values().iter().enumerate() {
                xyz_gp_local[0] += ni * xyz_local[a][0];
                xyz_gp_local[1] += ni * xyz_local[a][1];
                xyz_gp_local[2] += ni * xyz_local[a][2];
            }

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
                let dn_dx0 =
                    dn[0] * jac_inv[0][0] + dn[1] * jac_inv[1][0] + dn[2] * jac_inv[2][0];
                let dn_dx1 =
                    dn[0] * jac_inv[0][1] + dn[1] * jac_inv[1][1] + dn[2] * jac_inv[2][1];
                let dn_dx2 =
                    dn[0] * jac_inv[0][2] + dn[1] * jac_inv[1][2] + dn[2] * jac_inv[2][2];

                du_dx1[0] += dn_dx0 * u_local[a][0];
                du_dx1[1] += dn_dx0 * u_local[a][1];
                du_dx1[2] += dn_dx0 * u_local[a][2];

                dq_dx[0] += dn_dx0 * q_elem[a];
                dq_dx[1] += dn_dx1 * q_elem[a];
                dq_dx[2] += dn_dx2 * q_elem[a];
            }

            let sig = triad.voigt_stress_to_local_mat3(&gp.sigma);
            let polar = polar_coords(xyz_gp_local, curvature, front_local_segments)?;
            let sig_dq = [
                sig[0][0] * dq_dx[0] + sig[0][1] * dq_dx[1] + sig[0][2] * dq_dx[2],
                sig[1][0] * dq_dx[0] + sig[1][1] * dq_dx[1] + sig[1][2] * dq_dx[2],
                sig[2][0] * dq_dx[0] + sig[2][1] * dq_dx[1] + sig[2][2] * dq_dx[2],
            ];
            let w = pt.weight * det_j;

            for mode in ALL_AUX_MODES {
                let aux = eval_aux_field(mode, polar.r, polar.theta, young, poisson, plane_constraint);
                let term1 = sig_dq[0] * aux.du_dx1[0]
                    + sig_dq[1] * aux.du_dx1[1]
                    + sig_dq[2] * aux.du_dx1[2];
                let mut term2 = 0.0_f64;
                let mut sig_dot_eps_aux = 0.0_f64;
                for j in 0..3 {
                    let aux_dq_j = aux.stress[j][0] * dq_dx[0]
                        + aux.stress[j][1] * dq_dx[1]
                        + aux.stress[j][2] * dq_dx[2];
                    term2 += aux_dq_j * du_dx1[j];
                    for k in 0..3 {
                        sig_dot_eps_aux += sig[j][k] * aux.strain[j][k];
                    }
                }
                let term3 = -sig_dot_eps_aux * dq_dx[0];
                i_vol_bar[mode as usize] += (term1 + term2 + term3) * w;
            }
        }
    }

    let i_face_bar = if crack_faces_by_elem.is_empty() {
        [0.0; 4]
    } else {
        evaluate_interaction_face_bar(
            ctx,
            cache,
            triad,
            front,
            curvature,
            front_local_segments,
            ring_plan,
            ring1_elements,
            front_q_order,
            young,
            poisson,
            plane_constraint,
            crack_faces_by_elem,
        )?
    };

    Ok([
        i_vol_bar[0] + i_face_bar[0],
        i_vol_bar[1] + i_face_bar[1],
        i_vol_bar[2] + i_face_bar[2],
        i_vol_bar[3] + i_face_bar[3],
    ])
}
