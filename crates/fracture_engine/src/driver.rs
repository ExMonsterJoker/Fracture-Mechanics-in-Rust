//! Stateless `PreparedDomain` driver and physical guards (`didriv.f`).

use std::collections::{BTreeMap, BTreeSet};

use fem::snapshot::GaussPointSnapshot;
use serde::{Deserialize, Serialize};

use crate::assemble::{assemble_station_j, effective_modulus, symmetry_factor};
use crate::domain::j_integral::evaluate_small_strain_j_mech_bar;
use crate::domain::q_field::{FrontQOrder, PointwiseStyle, QProfile, front_nodal_q_values};
use crate::domain::rings::{
    RingPlan, StationKind, expand_pointwise_rings, expand_uniform_rings,
};
use crate::frame::curvature::{
    CurvatureFit, CurvatureMode, compute_e33, fit_station_curvature,
};
use crate::frame::front::{CrackFront, DEFAULT_BOX_TOL_RELAT, FrontOrder, SymmetryPlane};
use crate::frame::front_area::compute_front_q_area;
use crate::frame::triad::{AdvanceHint, LocalTriad, compute_station_tangent};
use crate::result::{
    FractureStepResult, KinematicsMode, PlaneConstraint, RESULT_SCHEMA_VERSION, StepMetadata,
};
use crate::snapshot::baseline::InitialStateBaseline;
use crate::snapshot::context::{DomainSubsetCache, FractureContext};
use crate::{FiniteStrainConflict, FractureError, Result};

/// Mutually exclusive residual-stress formulation for domain `J` (`dielem_a.f`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ResidualFormulation {
    None,
    /// WARP3D `J6` / Lei et al. (2000) explicit eigenstrain gradient.
    EigenstrainGradient {
        include_j_therm: bool,
        include_j_init: bool,
    },
    /// WARP3D Appendix K `J7 + J8` for Step-0 `InitialFields::stress`.
    InitialStateJ7J8 {
        baseline: Option<InitialStateBaseline>,
        omit_j7_j8_front_elems: bool,
    },
}

/// Configuration for [`PreparedDomain::new`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DomainConfig {
    pub front_nodes: Vec<u32>,
    pub closed_loop: bool,
    pub front_order: FrontOrder,
    pub crack_plane_normal: [f64; 3],
    pub advance_hint: AdvanceHint,
    pub tangent_override: Option<BTreeMap<usize, [f64; 3]>>,
    pub curvature_mode: CurvatureMode,
    pub q_profile: QProfile,
    pub min_ring: usize,
    pub max_ring: usize,
    pub summary_ring_range: (usize, usize),
    pub symmetry: SymmetryPlane,
    pub kinematics: KinematicsMode,
    pub plane_constraint: PlaneConstraint,
    pub residual: ResidualFormulation,
    pub include_j_therm: bool,
    pub box_tol_relat: f64,
}

impl Default for DomainConfig {
    fn default() -> Self {
        Self {
            front_nodes: Vec::new(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: [0.0, 1.0, 0.0],
            advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
            tangent_override: None,
            curvature_mode: CurvatureMode::Auto,
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: 5,
            summary_ring_range: (2, 5),
            symmetry: SymmetryPlane::None,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            residual: ResidualFormulation::None,
            include_j_therm: true,
            box_tol_relat: DEFAULT_BOX_TOL_RELAT,
        }
    }
}

#[derive(Debug, Clone)]
struct PreparedStation {
    station_index: usize,
    front_node: u32,
    coords: [f64; 3],
    arc_length: f64,
    triad: LocalTriad,
    curvature: CurvatureFit,
    active_segments: Vec<usize>,
    ring_plans: Vec<RingPlan>,
    ring1_elements: BTreeSet<u32>,
    a_qs: Vec<f64>,
    front_q_order: FrontQOrder,
}

/// Immutable precomputed crack-front topology, frames, rings, and `q`-fields (`didriv.f`).
#[derive(Debug, Clone)]
pub struct PreparedDomain {
    ctx: FractureContext,
    config: DomainConfig,
    front: CrackFront,
    stations: Vec<PreparedStation>,
    halo_elements: Vec<u32>,
    young: f64,
    poisson: f64,
}

impl PreparedDomain {
    /// Validate `ctx` and `config`, enforce static physical guards, and precompute
    /// `Ring 1..=N+1`, local triads, curvature, `q`-fields, and `A_q`.
    pub fn new(ctx: &FractureContext, config: DomainConfig) -> Result<Self> {
        ctx.validate()?;

        if config.max_ring < 2 {
            return Err(FractureError::InsufficientRings {
                requested: config.max_ring,
                minimum: 2,
            });
        }
        if config.min_ring < 1 || config.min_ring > config.max_ring {
            return Err(FractureError::InvalidInput(format!(
                "invalid ring range {}..={}",
                config.min_ring, config.max_ring
            )));
        }
        if config.summary_ring_range.0 < config.min_ring
            || config.summary_ring_range.1 > config.max_ring
            || config.summary_ring_range.0 > config.summary_ring_range.1
        {
            return Err(FractureError::InvalidInput(format!(
                "summary_ring_range {:?} outside {}..={}",
                config.summary_ring_range, config.min_ring, config.max_ring
            )));
        }

        // Static FiniteStrain exclusions
        if config.kinematics == KinematicsMode::FiniteStrain {
            if !ctx.crack_faces.is_empty() {
                return Err(FractureError::UnsupportedFiniteStrainCombination(
                    FiniteStrainConflict::CrackFaceTractions,
                ));
            }
            match config.residual {
                ResidualFormulation::EigenstrainGradient { .. } => {
                    return Err(FractureError::UnsupportedFiniteStrainCombination(
                        FiniteStrainConflict::EigenstrainGradient,
                    ));
                }
                ResidualFormulation::InitialStateJ7J8 { .. } => {
                    return Err(FractureError::UnsupportedFiniteStrainCombination(
                        FiniteStrainConflict::InitialStateJ7J8,
                    ));
                }
                ResidualFormulation::None => {}
            }
        }

        let front = CrackFront::build(
            ctx,
            config.front_nodes.clone(),
            config.closed_loop,
            config.front_order,
            config.crack_plane_normal,
            config.symmetry,
            config.box_tol_relat,
        )?;

        let node_to_elems = ctx.node_to_elements();
        let mut halo_set = BTreeSet::new();
        let mut stations = Vec::new();

        match config.q_profile {
            QProfile::UniformFrontAdvance => {
                if !front.is_collinear(ctx, 1.0e-4)? {
                    return Err(FractureError::DegenerateFront(
                        "QProfile::UniformFrontAdvance (Type 4) requires a straight, open collinear crack front"
                            .to_string(),
                    ));
                }
                let origin = ctx.node_coords(front.front_nodes[0])?;
                let p_last = ctx.node_coords(front.front_nodes[front.front_nodes.len() - 1])?;
                let t_raw = if let Some(overrides) = &config.tangent_override
                    && let Some(&t) = overrides.get(&0)
                {
                    t
                } else {
                    fem::frame::sub(p_last, origin)
                };
                let hint_vec = config.advance_hint.resolve_for_station(0, origin)?;
                let triad = LocalTriad::from_normal_and_tangent(
                    origin,
                    config.crack_plane_normal,
                    t_raw,
                    hint_vec,
                )?;

                let (ring_plans, halo) =
                    expand_uniform_rings(&node_to_elems, ctx, &front, config.max_ring);
                halo_set.extend(halo);

                let ring1_elements: BTreeSet<u32> = ring_plans[0].elements.iter().copied().collect();
                let mut a_qs = Vec::with_capacity(ring_plans.len());
                for plan in &ring_plans {
                    let fq = front_nodal_q_values(&front, plan, FrontQOrder::Linear);
                    a_qs.push(compute_front_q_area(ctx, &front, &fq)?);
                }

                let active_segments: Vec<usize> = (0..front.segment_count()).collect();
                stations.push(PreparedStation {
                    station_index: 0,
                    front_node: front.front_nodes[0],
                    coords: origin,
                    arc_length: 0.0,
                    triad,
                    curvature: CurvatureFit::Straight,
                    active_segments,
                    ring_plans,
                    ring1_elements,
                    a_qs,
                    front_q_order: FrontQOrder::Linear,
                });
            }
            QProfile::PointwiseStation {
                style,
                order,
                include_midside_stations,
            } => {
                if include_midside_stations {
                    return Err(FractureError::InvalidInput(
                        "QProfile::PointwiseStation with include_midside_stations = true is not supported"
                            .to_string(),
                    ));
                }
                let corners = front.corner_indices();
                let n_corners = corners.len();
                let target_corners: Vec<usize> = match style {
                    PointwiseStyle::Auto => (0..n_corners).collect(),
                    PointwiseStyle::SingleStation(idx) => {
                        if idx >= n_corners {
                            return Err(FractureError::InvalidInput(format!(
                                "PointwiseStyle::SingleStation({idx}) out of range (n_corners={n_corners})"
                            )));
                        }
                        vec![idx]
                    }
                };

                for c_pos in target_corners {
                    let front_idx = corners[c_pos];
                    let front_node = front.front_nodes[front_idx];
                    let origin = ctx.node_coords(front_node)?;
                    let t_raw = compute_station_tangent(
                        &front,
                        ctx,
                        front_idx,
                        config.tangent_override.as_ref(),
                    )?;
                    let hint_vec = config.advance_hint.resolve_for_station(c_pos, origin)?;
                    let triad = LocalTriad::from_normal_and_tangent(
                        origin,
                        config.crack_plane_normal,
                        t_raw,
                        hint_vec,
                    )?;

                    let (kind, left_idx, right_idx) = if front.closed_loop {
                        let prev_c = if c_pos == 0 { n_corners - 1 } else { c_pos - 1 };
                        let next_c = (c_pos + 1) % n_corners;
                        (
                            StationKind::PointwiseType2,
                            Some(corners[prev_c]),
                            Some(corners[next_c]),
                        )
                    } else if c_pos == 0 {
                        (StationKind::PointwiseType1, None, Some(corners[1]))
                    } else if c_pos + 1 == n_corners {
                        (
                            StationKind::PointwiseType3,
                            Some(corners[c_pos - 1]),
                            None,
                        )
                    } else {
                        (
                            StationKind::PointwiseType2,
                            Some(corners[c_pos - 1]),
                            Some(corners[c_pos + 1]),
                        )
                    };

                    let (ring_plans, halo) = expand_pointwise_rings(
                        &node_to_elems,
                        ctx,
                        &front,
                        kind,
                        left_idx,
                        front_idx,
                        right_idx,
                        config.max_ring,
                    );
                    halo_set.extend(halo);

                    let ring1_elements: BTreeSet<u32> =
                        ring_plans[0].elements.iter().copied().collect();
                    let mut a_qs = Vec::with_capacity(ring_plans.len());
                    for plan in &ring_plans {
                        let fq = front_nodal_q_values(&front, plan, order);
                        a_qs.push(compute_front_q_area(ctx, &front, &fq)?);
                    }

                    // Curvature fit from neighboring front nodes
                    let cur_indices = collect_curvature_indices(&front, front_idx);
                    let mut local_xz = Vec::with_capacity(cur_indices.len());
                    for idx in cur_indices {
                        let p_loc = triad.point_to_local(ctx.node_coords(front.front_nodes[idx])?);
                        local_xz.push([p_loc[0], p_loc[2]]);
                    }
                    let seg_len = front.total_length / (front.segment_count().max(1) as f64);
                    let curvature =
                        fit_station_curvature(&local_xz, seg_len, config.curvature_mode);

                    let active_segments = station_active_segments(&front, c_pos, n_corners);

                    stations.push(PreparedStation {
                        station_index: c_pos,
                        front_node,
                        coords: origin,
                        arc_length: front.arc_lengths[front_idx],
                        triad,
                        curvature,
                        active_segments,
                        ring_plans,
                        ring1_elements,
                        a_qs,
                        front_q_order: order,
                    });
                }
            }
        }

        let halo_elements: Vec<u32> = halo_set.into_iter().collect();
        let (young, poisson) = verify_homogeneous_domain(ctx, &halo_elements)?;

        Ok(Self {
            ctx: ctx.clone(),
            config,
            front,
            stations,
            halo_elements,
            young,
            poisson,
        })
    }

    /// Evaluate domain `J`-integrals at the converged snapshot `snap`.
    pub fn evaluate_j(
        &self,
        snap: &dyn GaussPointSnapshot,
        meta: StepMetadata,
    ) -> Result<FractureStepResult> {
        let cache = DomainSubsetCache::populate(&self.ctx, &self.halo_elements, snap)?;

        if self.config.kinematics == KinematicsMode::FiniteStrain {
            for elem_label in cache.element_labels() {
                if let Some(pts) = cache.gauss_points(elem_label) {
                    for gp in pts {
                        if max_norm_inf(&gp.eps_thermal) > 1.0e-12 {
                            return Err(FractureError::UnsupportedFiniteStrainCombination(
                                FiniteStrainConflict::ActiveThermalStrain,
                            ));
                        }
                        if max_norm_inf(&gp.eps_initial) > 1.0e-12 {
                            return Err(FractureError::UnsupportedFiniteStrainCombination(
                                FiniteStrainConflict::ActiveInitialEigenstrain,
                            ));
                        }
                    }
                }
            }
            return Err(FractureError::InvalidInput(
                "FiniteStrain domain J evaluation is implemented in Stage 3".to_string(),
            ));
        }

        let sym = symmetry_factor(self.config.symmetry);
        let e_eff = effective_modulus(self.young, self.poisson, self.config.plane_constraint);

        let mut station_results = Vec::with_capacity(self.stations.len());
        for st in &self.stations {
            let e33 = compute_e33(&self.ctx, &cache, &self.front, &st.active_segments)?;
            let mut ring_numbers = Vec::new();
            let mut j_mech_bars = Vec::new();
            let mut a_qs = Vec::new();

            for (idx, plan) in st.ring_plans.iter().enumerate() {
                if plan.ring < self.config.min_ring || plan.ring > self.config.max_ring {
                    continue;
                }
                let j_bar = evaluate_small_strain_j_mech_bar(
                    &self.ctx,
                    &cache,
                    &st.triad,
                    &self.front,
                    plan,
                    &st.ring1_elements,
                    st.front_q_order,
                )?;
                ring_numbers.push(plan.ring);
                j_mech_bars.push(j_bar);
                a_qs.push(st.a_qs[idx]);
            }

            station_results.push(assemble_station_j(
                st.station_index,
                st.front_node,
                st.coords,
                st.arc_length,
                st.triad,
                st.curvature.kappa(),
                e33,
                &ring_numbers,
                &j_mech_bars,
                &a_qs,
                sym,
                e_eff,
                self.config.summary_ring_range,
            ));
        }

        Ok(FractureStepResult {
            schema_version: RESULT_SCHEMA_VERSION,
            step_index: meta.step_index,
            increment: cache.increment(),
            load_factor: cache.load_factor(),
            kinematics_mode: self.config.kinematics,
            plane_constraint: self.config.plane_constraint,
            summary_ring_range: self.config.summary_ring_range,
            stations: station_results,
        })
    }

    pub fn halo_elements(&self) -> &[u32] {
        &self.halo_elements
    }

    pub fn young(&self) -> f64 {
        self.young
    }

    pub fn poisson(&self) -> f64 {
        self.poisson
    }

    pub fn station_count(&self) -> usize {
        self.stations.len()
    }

    pub fn front(&self) -> &CrackFront {
        &self.front
    }

    pub fn summary_ring_range(&self) -> (usize, usize) {
        self.config.summary_ring_range
    }
}

fn verify_homogeneous_domain(ctx: &FractureContext, halo_elements: &[u32]) -> Result<(f64, f64)> {
    let mut ref_e_nu: Option<(f64, f64)> = None;
    for &elem_label in halo_elements {
        let entry = ctx.elements.get(&elem_label).ok_or_else(|| {
            FractureError::InvalidInput(format!("missing halo element {elem_label}"))
        })?;
        match ref_e_nu {
            None => ref_e_nu = Some((entry.young, entry.poisson)),
            Some((e0, nu0)) => {
                let rel_e = (entry.young - e0).abs() / e0.abs().max(1.0);
                let rel_nu = (entry.poisson - nu0).abs() / nu0.abs().max(1.0);
                if rel_e > 1.0e-12 || rel_nu > 1.0e-12 {
                    return Err(FractureError::InhomogeneousElasticDomain {
                        elem_label,
                        expected_e: e0,
                        expected_nu: nu0,
                        actual_e: entry.young,
                        actual_nu: entry.poisson,
                    });
                }
            }
        }
    }
    ref_e_nu.ok_or_else(|| {
        FractureError::DegenerateFront("no elements found in Ring 1..=N+1 halo".to_string())
    })
}

fn collect_curvature_indices(front: &CrackFront, front_idx: usize) -> Vec<usize> {
    let n = front.front_nodes.len();
    if front.closed_loop {
        if n >= 5 {
            vec![
                (front_idx + n - 2) % n,
                (front_idx + n - 1) % n,
                front_idx,
                (front_idx + 1) % n,
                (front_idx + 2) % n,
            ]
        } else {
            vec![(front_idx + n - 1) % n, front_idx, (front_idx + 1) % n]
        }
    } else if front_idx >= 2 && front_idx + 2 < n {
        vec![
            front_idx - 2,
            front_idx - 1,
            front_idx,
            front_idx + 1,
            front_idx + 2,
        ]
    } else if front_idx >= 1 && front_idx + 1 < n {
        vec![front_idx - 1, front_idx, front_idx + 1]
    } else if front_idx == 0 && n >= 3 {
        vec![0, 1, 2]
    } else if front_idx + 1 == n && n >= 3 {
        vec![n - 3, n - 2, n - 1]
    } else {
        vec![front_idx]
    }
}

fn station_active_segments(front: &CrackFront, c_pos: usize, n_corners: usize) -> Vec<usize> {
    let n_seg = front.segment_count();
    if front.closed_loop {
        let prev = if c_pos == 0 { n_seg - 1 } else { c_pos - 1 };
        let next = c_pos % n_seg;
        vec![prev, next]
    } else if c_pos == 0 {
        vec![0]
    } else if c_pos + 1 == n_corners {
        vec![n_seg - 1]
    } else {
        vec![c_pos - 1, c_pos]
    }
}

fn max_norm_inf(v: &[f64; 6]) -> f64 {
    v.iter().copied().map(f64::abs).fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::snapshot::context::ElementEntry;
    use fem::quadrature::Rule;
    use model::ElementKind;

    fn two_ring_hex8_ctx(second_young: f64) -> FractureContext {
        let mut ctx = FractureContext::default();
        for ix in 0..=2 {
            for iy in 0..=1 {
                for iz in 0..=1 {
                    let id = (ix * 4 + iy * 2 + iz + 1) as u32;
                    ctx.nodes.insert(id, [ix as f64, iy as f64, iz as f64]);
                }
            }
        }
        let n = |ix: u32, iy: u32, iz: u32| ix * 4 + iy * 2 + iz + 1;
        ctx.elements.insert(
            1,
            ElementEntry {
                kind: ElementKind::Hex8,
                nodes: vec![
                    n(0, 0, 0),
                    n(1, 0, 0),
                    n(1, 1, 0),
                    n(0, 1, 0),
                    n(0, 0, 1),
                    n(1, 0, 1),
                    n(1, 1, 1),
                    n(0, 1, 1),
                ],
                rule: Rule::Hex(2),
                young: 200_000.0,
                poisson: 0.3,
            },
        );
        ctx.elements.insert(
            2,
            ElementEntry {
                kind: ElementKind::Hex8,
                nodes: vec![
                    n(1, 0, 0),
                    n(2, 0, 0),
                    n(2, 1, 0),
                    n(1, 1, 0),
                    n(1, 0, 1),
                    n(2, 0, 1),
                    n(2, 1, 1),
                    n(1, 1, 1),
                ],
                rule: Rule::Hex(2),
                young: second_young,
                poisson: 0.3,
            },
        );
        ctx
    }

    #[test]
    fn prepared_domain_enforces_guards() {
        let ctx_inhom = two_ring_hex8_ctx(210_000.0);
        let cfg = DomainConfig {
            front_nodes: vec![1, 2],
            front_order: FrontOrder::Linear,
            max_ring: 2,
            summary_ring_range: (1, 2),
            ..DomainConfig::default()
        };
        let err = PreparedDomain::new(&ctx_inhom, cfg.clone());
        assert!(matches!(
            err,
            Err(FractureError::InhomogeneousElasticDomain { elem_label: 2, .. })
        ));

        let ctx_ok = two_ring_hex8_ctx(200_000.0);
        let mut cfg_rings = cfg.clone();
        cfg_rings.max_ring = 1;
        assert!(matches!(
            PreparedDomain::new(&ctx_ok, cfg_rings),
            Err(FractureError::InsufficientRings {
                requested: 1,
                minimum: 2
            })
        ));

        let mut cfg_fs = cfg;
        cfg_fs.kinematics = KinematicsMode::FiniteStrain;
        cfg_fs.residual = ResidualFormulation::InitialStateJ7J8 {
            baseline: None,
            omit_j7_j8_front_elems: true,
        };
        assert!(matches!(
            PreparedDomain::new(&ctx_ok, cfg_fs),
            Err(FractureError::UnsupportedFiniteStrainCombination(
                FiniteStrainConflict::InitialStateJ7J8
            ))
        ));

        let mut cfg_mid = DomainConfig {
            front_nodes: vec![1, 2],
            front_order: FrontOrder::Linear,
            max_ring: 2,
            summary_ring_range: (1, 2),
            ..DomainConfig::default()
        };
        cfg_mid.q_profile = QProfile::PointwiseStation {
            style: PointwiseStyle::Auto,
            order: FrontQOrder::Linear,
            include_midside_stations: true,
        };
        assert!(matches!(
            PreparedDomain::new(&ctx_ok, cfg_mid),
            Err(FractureError::InvalidInput(_))
        ));
    }
}
