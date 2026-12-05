//! `q`-function field generation and `dieliq` mid-side linearization (`diexp4.f`, `dielem_a.f`).

use serde::{Deserialize, Serialize};

use crate::domain::rings::RingPlan;
use crate::frame::front::CrackFront;
use crate::snapshot::context::ElementEntry;
use model::ElementKind;

/// Polynomial order of the virtual crack-front `q` profile along the front.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FrontQOrder {
    Linear,
    Quadratic,
}

/// Station selection for pointwise `q`-function evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PointwiseStyle {
    /// Automatically evaluate every corner station along the crack front.
    Auto,
    /// Evaluate only a single station index (0-based among corner stations).
    SingleStation(usize),
}

/// Virtual crack-extension `q(X)` profile (`diexp4.f` Type 4 vs Types 1–3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum QProfile {
    /// WARP3D Type 4: uniform front advance (`q = 1` along entire straight front).
    UniformFrontAdvance,
    /// WARP3D Types 1–3: pointwise station advance.
    PointwiseStation {
        style: PointwiseStyle,
        order: FrontQOrder,
        include_midside_stations: bool,
    },
}

/// Compute element-local nodal `q` values for `entry`, applying `dieliq` mid-side
/// linearization and quarter-point `0.75` detection on Ring-1 front elements.
pub fn element_q_values(
    entry: &ElementEntry,
    elem_local_coords: &[[f64; 3]],
    ring_plan: &RingPlan,
    front: &CrackFront,
    is_ring1_front_elem: bool,
    front_q_order: FrontQOrder,
) -> Vec<f64> {
    let n_nodes = entry.nodes.len();
    let mut q = vec![0.0_f64; n_nodes];

    let corner_count = match entry.kind {
        ElementKind::Hex8 | ElementKind::Hex20 => 8,
        _ => n_nodes,
    };

    for i in 0..corner_count {
        if ring_plan.peak_nodes.contains(&entry.nodes[i]) {
            q[i] = 1.0;
        }
    }

    if entry.kind == ElementKind::Hex20 {
        for edge in ElementKind::Hex20.edges() {
            let [a, b, mid] = **edge else { continue };
            let na = entry.nodes[a];
            let nb = entry.nodes[b];
            let qa = q[a];
            let qb = q[b];

            if front_q_order == FrontQOrder::Quadratic
                && ((ring_plan.peak_nodes.contains(&na)
                    && ring_plan.zero_sheet_nodes.contains(&nb))
                    || (ring_plan.peak_nodes.contains(&nb)
                        && ring_plan.zero_sheet_nodes.contains(&na)))
            {
                q[mid] = 0.75;
            } else {
                q[mid] = 0.5 * (qa + qb);
            }
        }

        // Quarter-point detection (dielem_a.f::dieliq:1652-1724)
        if is_ring1_front_elem {
            let mut r_vals = Vec::with_capacity(n_nodes);
            let mut r_max = 0.0_f64;
            for xyz in elem_local_coords {
                let r = (xyz[0] * xyz[0] + xyz[1] * xyz[1]).sqrt();
                r_max = r_max.max(r);
                r_vals.push(r);
            }
            if r_max > 0.0 {
                for i in 8..20 {
                    let snode = entry.nodes[i];
                    if front.all_front_nodes.contains(&snode) {
                        continue;
                    }
                    if (q[i] - 0.5).abs() < 1.0e-5 && r_vals[i] < 0.4 * r_max {
                        q[i] = 0.75;
                    }
                }
            }
        }
    }

    q
}

/// Compute `q` values at each node of `front.front_nodes` for `A_q` integration.
pub fn front_nodal_q_values(
    front: &CrackFront,
    ring_plan: &RingPlan,
    front_q_order: FrontQOrder,
) -> Vec<f64> {
    let n = front.front_nodes.len();
    let mut q = vec![0.0_f64; n];

    for &ci in &front.corner_indices() {
        if ring_plan.peak_nodes.contains(&front.front_nodes[ci]) {
            q[ci] = 1.0;
        }
    }

    if front.front_order == crate::frame::front::FrontOrder::Quadratic {
        for seg in 0..front.segment_count() {
            let idx = front.segment_node_indices(seg);
            let qa = q[idx[0]];
            let qb = q[idx[2]];
            if (qa - 1.0).abs() < 1e-12 && (qb - 1.0).abs() < 1e-12 {
                q[idx[1]] = 1.0;
            } else if front_q_order == FrontQOrder::Quadratic
                && ((qa - 1.0).abs() < 1e-12 || (qb - 1.0).abs() < 1e-12)
            {
                q[idx[1]] = 0.75;
            } else {
                q[idx[1]] = 0.5 * (qa + qb);
            }
        }
    }

    q
}
