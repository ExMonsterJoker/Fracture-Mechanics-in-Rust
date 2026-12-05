//! Ring summation, symmetry scaling, `A_q` normalization, and mode decomposition (`dicmj.f`).

use crate::frame::front::SymmetryPlane;
use crate::frame::triad::LocalTriad;
use crate::result::{InteractionOutcome, PlaneConstraint, RingJTerms, StationResult};

/// Symmetry multiplier applied to domain `J` (`dicmj.f` / `DOC-01`).
///
/// Only crack-plane symmetry (`X_2 = 0`) doubles the integral; `FrontNormalX3`
/// (`X_3 = 0`) uses `1.0` because `A_q` is already integrated over the half-front.
pub fn symmetry_factor(symmetry: SymmetryPlane) -> f64 {
    match symmetry {
        SymmetryPlane::CrackPlaneX2 | SymmetryPlane::QuarterX2X3 => 2.0,
        SymmetryPlane::None | SymmetryPlane::FrontNormalX3 => 1.0,
    }
}

/// Effective elastic modulus `E'` for `K <-> J` conversions.
pub fn effective_modulus(young: f64, poisson: f64, constraint: PlaneConstraint) -> f64 {
    match constraint {
        PlaneConstraint::PlaneStrain => young / (1.0 - poisson * poisson),
        PlaneConstraint::PlaneStress => young,
    }
}

/// Assemble a [`StationResult`] from per-ring unnormalized `j_mech_bar` values.
#[allow(clippy::too_many_arguments)]
pub fn assemble_station_j(
    station_index: usize,
    front_node: u32,
    coords: [f64; 3],
    arc_length: f64,
    triad: LocalTriad,
    kappa: f64,
    e33: f64,
    ring_numbers: &[usize],
    j_mech_bars: &[f64],
    a_qs: &[f64],
    sym_factor: f64,
    e_eff: f64,
    summary_ring_range: (usize, usize),
) -> StationResult {
    let mut rings = Vec::with_capacity(ring_numbers.len());
    let mut summary_vals = Vec::new();

    for ((&ring, &j_bar), &a_q) in ring_numbers.iter().zip(j_mech_bars).zip(a_qs) {
        let j_mech = sym_factor * j_bar / a_q;
        let j_total = j_mech;
        if ring >= summary_ring_range.0 && ring <= summary_ring_range.1 {
            summary_vals.push(j_total);
        }
        rings.push(RingJTerms {
            ring,
            j_mech,
            j_therm: 0.0,
            j_init_or_j7_j8: 0.0,
            j_face: 0.0,
            j_total,
            a_q,
            symmetry_factor: sym_factor,
        });
    }

    let j_mean = if summary_vals.is_empty() {
        0.0
    } else {
        summary_vals.iter().sum::<f64>() / (summary_vals.len() as f64)
    };

    let k_j = if j_mean == 0.0 {
        0.0
    } else {
        j_mean.signum() * (j_mean.abs() * e_eff).sqrt()
    };

    let ring_spread_pct = if summary_vals.len() < 2 || j_mean.abs() <= f64::EPSILON {
        None
    } else {
        let min = summary_vals.iter().copied().fold(f64::INFINITY, f64::min);
        let max = summary_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Some(100.0 * (max - min) / j_mean.abs())
    };

    StationResult {
        station_index,
        front_node,
        coords,
        arc_length,
        triad,
        kappa,
        e33,
        rings,
        j_mean,
        k_j,
        ring_spread_pct,
        interaction: InteractionOutcome::NotRequested,
    }
}
