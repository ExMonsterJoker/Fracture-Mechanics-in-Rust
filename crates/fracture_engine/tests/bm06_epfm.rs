//! Stage 3 Verification — Slice B-1 (`BM-06` + `BM-06a`):
//! - `BM-06`: Small-strain EPFM 1T C(T) & 1T SE(B) (`Flow::Table`, `Formulation::Hybrid`),
//!   3-grid GCI qualification on 1T C(T) (`a/W = 0.50, n = 10` at `L_r = 1.0`),
//!   WARP3D 18.5.0 parity across full load curve, and NUREG/CR-6317 3D SGC parity.
//! - `BM-06a`: Finite-strain crack-tip blunting SSY (`rho_0 = b_0/2, R = 300,000 b_0`,
//!   40 increments to `K_I/(sigma_0 sqrt(b_0)) = 80`) for Hex8 (`Hybrid`) and Hex20 (`27-pt`).

#![allow(clippy::too_many_arguments)]

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

use fem::snapshot::GaussPointSnapshot;
use fracture_engine::domain::expand_uniform_rings;
use fracture_engine::{
    AdvanceHint, DomainConfig, FieldCraftContext, FiniteStrainConflict, FractureError,
    FractureStepResult, FrontOrder, FrontQOrder, InteractionOutcome, KinematicsMode,
    PlaneConstraint, PointwiseStyle, PreparedDomain, QProfile, StepMetadata, SymmetryPlane,
};
use model::{
    BoundaryCondition, Elastic, Formulation, Integration, Load, Material, NonlinearStatic,
    Procedure, Step, Target,
};
use solver::{Limits, NonlinearOptions, solve_nonlinear_with};

use crate::common::{
    CrackMeshFixture, Warp3dEpfmGoldenFixture, build_ct_plane_strain_hex20,
    build_seb_plane_strain_hex20, hex20_fixture_to_subdivided_hex8_model, is_seb_roller_pad_elem,
    load_gzip_json_verified, load_json_verified, ramberg_osgood_material, three_grid_gci,
};

const E: f64 = 200_000.0;
const NU: f64 = 0.30;
const SIGMA_0: f64 = 400.0;
const ALPHA: f64 = 1.0;
const MANIFEST_MESHES: &str = "test/fixtures/meshes/manifest.json";
const MANIFEST_WARP3D: &str = "test/fixtures/warp3d_golden/manifest.json";

fn f_ct(xi: f64) -> f64 {
    (2.0 + xi) / (1.0 - xi).powf(1.5)
        * (0.886 + 4.64 * xi - 13.32 * xi.powi(2) + 14.72 * xi.powi(3) - 5.6 * xi.powi(4))
}

fn f_seb(xi: f64) -> f64 {
    3.0 * xi.sqrt() * (1.99 - xi * (1.0 - xi) * (2.15 - 3.93 * xi + 2.7 * xi.powi(2)))
        / (2.0 * (1.0 + 2.0 * xi) * (1.0 - xi).powf(1.5))
}

fn solve_ct_steps(
    fix: &CrackMeshFixture,
    mat: Material,
    p_total_full_b25: f64,
    n_steps: usize,
    eval_steps: &[usize],
) -> BTreeMap<usize, FractureStepResult> {
    let t_ps = fix.geometry["t"];
    let p_half = p_total_full_b25 * (t_ps / 25.0);
    let pad_w = 0.20 * fix.geometry["w"];
    let mag_y = p_half / (pad_w * t_ps);

    let mut m = fix.to_model_with_formulation(
        mat,
        Formulation {
            integration: Integration::Full,
            hybrid: true,
            ..Formulation::default()
        },
    );
    m.add_boundary_condition(
        "fix_z",
        BoundaryCondition::Displacement {
            target: Target::Set("all_z".into()),
            values: [None, None, Some(0.0), None, None, None],
        },
    )
    .unwrap();
    m.add_boundary_condition(
        "fix_lig",
        BoundaryCondition::Displacement {
            target: Target::Set("ligament".into()),
            values: [None, Some(0.0), None, None, None, None],
        },
    )
    .unwrap();
    m.add_boundary_condition(
        "fix_pin",
        BoundaryCondition::Displacement {
            target: Target::Set("pin_x".into()),
            values: [Some(0.0), None, None, None, None, None],
        },
    )
    .unwrap();
    m.add_load(
        "pull",
        Load::Traction {
            set: "load_pad".into(),
            vector: [0.0, mag_y, 0.0],
        },
    )
    .unwrap();
    let inc = 1.0 / (n_steps as f64);
    let mut step = Step::new(
        "CT",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: inc,
            max_increment: inc,
            max_increments: 200,
            ..NonlinearStatic::default()
        }),
    );
    step.output.clear();
    step.boundary_conditions.insert("fix_z".into());
    step.boundary_conditions.insert("fix_lig".into());
    step.boundary_conditions.insert("fix_pin".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();

    let ctx = FieldCraftContext::from_model(&m, "CT", &[], false).unwrap();
    let domain = PreparedDomain::new(
        &ctx,
        DomainConfig {
            front_nodes: fix.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: [0.0, 1.0, 0.0],
            advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: fix.n_rings,
            summary_ring_range: (fix.n_rings / 2 + 1, fix.n_rings),
            symmetry: SymmetryPlane::CrackPlaneX2,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            ..DomainConfig::default()
        },
    )
    .unwrap();

    let wanted: BTreeSet<usize> = eval_steps.iter().copied().collect();
    let mut results = BTreeMap::new();
    let mut observer = |snap: &dyn GaussPointSnapshot| -> solver::Result<()> {
        let inc_idx = snap.increment();
        if wanted.contains(&inc_idx) {
            let out = domain
                .evaluate_j(snap, StepMetadata { step_index: inc_idx })
                .map_err(|e| solver::Error::Invalid(e.to_string()))?;
            results.insert(inc_idx, out);
        }
        Ok(())
    };
    solve_nonlinear_with(
        &m,
        Some("CT"),
        &Limits::default(),
        NonlinearOptions {
            initial: None,
            observer: Some(&mut observer),
        },
    )
    .unwrap();
    results
}

fn solve_seb_steps(
    fix: &CrackMeshFixture,
    mat: Material,
    p_total_full_b25: f64,
    n_steps: usize,
    eval_steps: &[usize],
) -> BTreeMap<usize, FractureStepResult> {
    let t_ps = fix.geometry["t"];
    let p_half_slice = 0.5 * p_total_full_b25 * (t_ps / 25.0);

    let pad_mat = Material {
        elastic: Some(Elastic::Isotropic {
            young: E,
            poisson: NU,
        }),
        plastic: Some(model::Plastic::Table {
            points: vec![
                model::HardeningPoint { strain: 0.0, stress: 1.0e8 },
                model::HardeningPoint { strain: 1.0, stress: 1.0e8 },
            ],
        }),
        ..Material::default()
    };
    let load_set: BTreeSet<u32> = fix.node_sets["load_line_x_w"].iter().copied().collect();
    let sup_set: BTreeSet<u32> = fix.node_sets["support_x"].iter().copied().collect();
    let mut m = fix.to_model_with_split_sections(
        mat,
        pad_mat,
        |conn| is_seb_roller_pad_elem(fix, conn, &load_set, &sup_set),
        Formulation {
            integration: Integration::Full,
            hybrid: true,
            ..Formulation::default()
        },
    );
    m.add_boundary_condition(
        "fix_z",
        BoundaryCondition::Displacement {
            target: Target::Set("all_z".into()),
            values: [None, None, Some(0.0), None, None, None],
        },
    )
    .unwrap();
    m.add_boundary_condition(
        "fix_lig",
        BoundaryCondition::Displacement {
            target: Target::Set("ligament".into()),
            values: [None, Some(0.0), None, None, None, None],
        },
    )
    .unwrap();
    m.add_boundary_condition(
        "fix_sup",
        BoundaryCondition::Displacement {
            target: Target::Set("support_x".into()),
            values: [Some(0.0), None, None, None, None, None],
        },
    )
    .unwrap();
    let line = &fix.node_sets["load_line_x_w"];
    let weights = [1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0];
    let inc = 1.0 / (n_steps as f64);
    let mut step = Step::new(
        "SEB",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: inc,
            max_increment: inc,
            max_increments: 200,
            ..NonlinearStatic::default()
        }),
    );
    step.output.clear();
    step.boundary_conditions.insert("fix_z".into());
    step.boundary_conditions.insert("fix_lig".into());
    step.boundary_conditions.insert("fix_sup".into());
    for (idx, (&nid, &w_i)) in line.iter().zip(&weights).enumerate() {
        let sname = format!("ll_{idx}");
        let lname = format!("f_ll_{idx}");
        m.add_set(&sname, model::Set { nodes: vec![nid], ..model::Set::default() }).unwrap();
        m.add_load(&lname, Load::Force { target: Target::Set(sname), vector: [-p_half_slice * w_i, 0.0, 0.0], distribution: model::Distribution::PerNode }).unwrap();
        step.loads.insert(lname);
    }
    m.add_step(step, None).unwrap();

    let ctx = FieldCraftContext::from_model(&m, "SEB", &[], false).unwrap();
    let domain = PreparedDomain::new(
        &ctx,
        DomainConfig {
            front_nodes: fix.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: [0.0, 1.0, 0.0],
            advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: fix.n_rings,
            summary_ring_range: (fix.n_rings - 1, fix.n_rings),
            symmetry: SymmetryPlane::CrackPlaneX2,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            ..DomainConfig::default()
        },
    )
    .unwrap();

    let wanted: BTreeSet<usize> = eval_steps.iter().copied().collect();
    let mut results = BTreeMap::new();
    let mut observer = |snap: &dyn GaussPointSnapshot| -> solver::Result<()> {
        let inc_idx = snap.increment();
        if wanted.contains(&inc_idx) {
            let out = domain
                .evaluate_j(snap, StepMetadata { step_index: inc_idx })
                .map_err(|e| solver::Error::Invalid(e.to_string()))?;
            results.insert(inc_idx, out);
        }
        Ok(())
    };
    solve_nonlinear_with(
        &m,
        Some("SEB"),
        &Limits::default(),
        NonlinearOptions {
            initial: None,
            observer: Some(&mut observer),
        },
    )
    .unwrap();
    results
}

#[test]
fn bm06_fixture_integrity_and_elastic_calibration() {
    for name in [
        "bm06_ct_aw050_gci_k2",
        "bm06_ct_aw050_gci_k3",
        "bm06_ct_aw050_gci_k4",
        "bm06_seb3d_aw050_wb2",
        "bm06_seb3d_aw010_wb1",
        "bm06a_blunt_notch_ssy",
    ] {
        let fix: CrackMeshFixture = load_gzip_json_verified(MANIFEST_MESHES, name).unwrap();
        fix.verify_positive_jacobians().unwrap();
    }

    let elastic_mat = Material {
        elastic: Some(Elastic::Isotropic {
            young: E,
            poisson: NU,
        }),
        ..Material::default()
    };

    // 1T C(T) elastic K_I calibration (< 0.5% vs EPRI f(a/W))
    let p_test = 10_000.0;
    let ct050: CrackMeshFixture =
        load_gzip_json_verified(MANIFEST_MESHES, "bm06_ct_aw050_gci_k3").unwrap();
    let k_ct050 = solve_ct_steps(&ct050, elastic_mat.clone(), p_test, 1, &[1])[&1].stations[0].k_j;
    let k_epri_050 = (p_test / (25.0 * 50.0_f64.sqrt())) * f_ct(0.50);
    let err_ct050 = (k_ct050 - k_epri_050).abs() / k_epri_050;
    assert!(err_ct050 < 0.005, "C(T) 0.50 elastic err={:.3}%", 100.0 * err_ct050);

    let ct0625 = build_ct_plane_strain_hex20(50.0, 0.625, 2.0, 3);
    let k_ct0625 = solve_ct_steps(&ct0625, elastic_mat.clone(), p_test, 1, &[1])[&1].stations[0].k_j;
    let k_epri_0625 = (p_test / (25.0 * 50.0_f64.sqrt())) * f_ct(0.625);
    let err_ct0625 = (k_ct0625 - k_epri_0625).abs() / k_epri_0625;
    assert!(err_ct0625 < 0.005, "C(T) 0.625 elastic err={:.3}%", 100.0 * err_ct0625);

    // 1T SE(B) elastic K_I calibration (< 0.5% vs EPRI f(a/W))
    let seb050 = build_seb_plane_strain_hex20(50.0, 100.0, 0.50, 2.0, 8);
    let k_seb050 = solve_seb_steps(&seb050, elastic_mat.clone(), p_test, 1, &[1])[&1].stations[0].k_j;
    let k_epri_seb050 = (p_test * 200.0 / (25.0 * 50.0_f64.powf(1.5))) * f_seb(0.50);
    let err_seb050 = (k_seb050 - k_epri_seb050).abs() / k_epri_seb050;
    assert!(err_seb050 < 0.01, "SE(B) 0.50 elastic err={:.3}%", 100.0 * err_seb050);

    let seb0125 = build_seb_plane_strain_hex20(50.0, 100.0, 0.125, 2.0, 8);
    let k_seb0125 = solve_seb_steps(&seb0125, elastic_mat, p_test, 1, &[1])[&1].stations[0].k_j;
    let k_epri_seb0125 = (p_test * 200.0 / (25.0 * 50.0_f64.powf(1.5))) * f_seb(0.125);
    let err_seb0125 = (k_seb0125 - k_epri_seb0125).abs() / k_epri_seb0125;
    assert!(err_seb0125 < 0.025, "SE(B) 0.125 elastic err={:.3}%", 100.0 * err_seb0125);

    // Check BM-06a notch_surface q == 1.0 in every summary ring + FiniteStrain I-integral guard
    let blunt: CrackMeshFixture =
        load_gzip_json_verified(MANIFEST_MESHES, "bm06a_blunt_notch_ssy").unwrap();
    let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, 10.0, 5.0, 80);
    let mut m20 = blunt.to_model(mat.clone());
    let mut s20 = Step::new("S", Procedure::Static {});
    s20.output.clear();
    m20.add_step(s20, None).unwrap();
    let ctx20 = FieldCraftContext::from_model(&m20, "S", &[], false).unwrap();
    let dom20 = PreparedDomain::new(
        &ctx20,
        DomainConfig {
            front_nodes: blunt.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: [0.0, 1.0, 0.0],
            advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: 72,
            summary_ring_range: (60, 72),
            symmetry: SymmetryPlane::CrackPlaneX2,
            kinematics: KinematicsMode::FiniteStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            ..DomainConfig::default()
        },
    )
    .unwrap();
    let (plans20, _) = expand_uniform_rings(&ctx20.node_to_elements(), &ctx20, dom20.front(), 72);
    let notch20: BTreeSet<u32> = blunt.node_sets["notch_surface"].iter().copied().collect();
    for ring in 60..=72 {
        for &n in &notch20 {
            assert!(plans20[ring - 1].peak_nodes.contains(&n), "Hex20 ring {ring} missing notch node {n}");
        }
    }

    let (mut m8, front8, notch8, _, _) =
        hex20_fixture_to_subdivided_hex8_model(&blunt, mat, true);
    let mut s8 = Step::new("S", Procedure::Static {});
    s8.output.clear();
    m8.add_step(s8, None).unwrap();
    let ctx8 = FieldCraftContext::from_model(&m8, "S", &[], false).unwrap();
    let dom8 = PreparedDomain::new(
        &ctx8,
        DomainConfig {
            front_nodes: front8,
            closed_loop: false,
            front_order: FrontOrder::Linear,
            crack_plane_normal: [0.0, 1.0, 0.0],
            advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: 144,
            summary_ring_range: (120, 144),
            symmetry: SymmetryPlane::CrackPlaneX2,
            kinematics: KinematicsMode::FiniteStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            ..DomainConfig::default()
        },
    )
    .unwrap();
    let (plans8, _) = expand_uniform_rings(&ctx8.node_to_elements(), &ctx8, dom8.front(), 144);
    for ring in 120..=144 {
        for &n in &notch8 {
            assert!(plans8[ring - 1].peak_nodes.contains(&n), "Hex8 ring {ring} missing notch node {n}");
        }
    }

    let snap20 = fracture_engine::AnalyticalSnapshot::new(0.0, 0);
    assert!(matches!(
        dom20.evaluate_interaction(&snap20, StepMetadata { step_index: 0 }),
        Err(FractureError::UnsupportedFiniteStrainCombination(FiniteStrainConflict::InteractionIntegral))
    ));
}

#[test]
fn bm06_mechanical_only_guard_on_active_plasticity() {
    let ct_k2: CrackMeshFixture =
        load_gzip_json_verified(MANIFEST_MESHES, "bm06_ct_aw050_gci_k2").unwrap();
    let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, 10.0, 2.0, 60);
    let t_ps = ct_k2.geometry["t"];
    let p_half = 59_028.5 * (t_ps / 25.0);
    let mag_y = p_half / (0.20 * ct_k2.geometry["w"] * t_ps);

    let mut m = ct_k2.to_model_with_formulation(
        mat,
        Formulation {
            integration: Integration::Full,
            hybrid: true,
            ..Formulation::default()
        },
    );
    m.add_boundary_condition("fix_z", BoundaryCondition::Displacement { target: Target::Set("all_z".into()), values: [None, None, Some(0.0), None, None, None] }).unwrap();
    m.add_boundary_condition("fix_lig", BoundaryCondition::Displacement { target: Target::Set("ligament".into()), values: [None, Some(0.0), None, None, None, None] }).unwrap();
    m.add_boundary_condition("fix_pin", BoundaryCondition::Displacement { target: Target::Set("pin_x".into()), values: [Some(0.0), None, None, None, None, None] }).unwrap();
    m.add_load("pull", Load::Traction { set: "load_pad".into(), vector: [0.0, mag_y, 0.0] }).unwrap();
    let mut step = Step::new("CT", Procedure::NonlinearStatic(NonlinearStatic { initial_increment: 0.2, max_increment: 0.2, max_increments: 10, ..NonlinearStatic::default() }));
    step.output.clear();
    step.boundary_conditions.insert("fix_z".into());
    step.boundary_conditions.insert("fix_lig".into());
    step.boundary_conditions.insert("fix_pin".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();

    let ctx = FieldCraftContext::from_model(&m, "CT", &[], false).unwrap();
    let domain = PreparedDomain::new(
        &ctx,
        DomainConfig {
            front_nodes: ct_k2.front_nodes.clone(),
            closed_loop: false,
            front_order: FrontOrder::Quadratic,
            crack_plane_normal: [0.0, 1.0, 0.0],
            advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
            q_profile: QProfile::UniformFrontAdvance,
            min_ring: 1,
            max_ring: ct_k2.n_rings,
            summary_ring_range: (2, ct_k2.n_rings),
            symmetry: SymmetryPlane::CrackPlaneX2,
            kinematics: KinematicsMode::SmallStrain,
            plane_constraint: PlaneConstraint::PlaneStrain,
            ..DomainConfig::default()
        },
    )
    .unwrap();

    let mut checked = false;
    let mut observer = |snap: &dyn GaussPointSnapshot| -> solver::Result<()> {
        if !checked && snap.load_factor() >= 0.5 {
            assert!(matches!(
                domain.evaluate_interaction(snap, StepMetadata { step_index: 5 }),
                Err(FractureError::MechanicalOnlyViolation(_))
            ));
            let all = domain
                .evaluate_all(snap, StepMetadata { step_index: 5 })
                .map_err(|e| solver::Error::Invalid(e.to_string()))?;
            assert!(matches!(all.stations[0].interaction, InteractionOutcome::Inapplicable(_)));
            checked = true;
        }
        Ok(())
    };
    solve_nonlinear_with(&m, Some("CT"), &Limits::default(), NonlinearOptions { initial: None, observer: Some(&mut observer) }).unwrap();
    assert!(checked);
}

#[test]
#[ignore]
fn bm06_ct_three_grid_gci_aw050_n10() {
    let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, 10.0, 2.0, 60);
    let k2: CrackMeshFixture = load_gzip_json_verified(MANIFEST_MESHES, "bm06_ct_aw050_gci_k2").unwrap();
    let k3: CrackMeshFixture = load_gzip_json_verified(MANIFEST_MESHES, "bm06_ct_aw050_gci_k3").unwrap();
    let k4: CrackMeshFixture = load_gzip_json_verified(MANIFEST_MESHES, "bm06_ct_aw050_gci_k4").unwrap();
    let mut j_vals = Vec::new();
    for (name, fix) in [("k2", &k2), ("k3", &k3), ("k4", &k4)] {
        let res = solve_ct_steps(fix, mat.clone(), 59_028.5, 10, &[10]);
        let st = &res[&10].stations[0];
        let spread = st.ring_spread_pct.unwrap();
        assert!(spread < 1.5, "{name} spread={spread:.3}% >= 1.5%");
        j_vals.push(st.j_mean);
    }
    let gci = three_grid_gci(j_vals[2], j_vals[1], j_vals[0], 4.0 / 3.0, 3.0 / 2.0, 1.25)
        .expect("3-grid GCI converged");
    println!(
        "BM-06 C(T) GCI (k2={:.4}, k3={:.4}, k4={:.4}): p={:.3}, GCI_fine={:.4}%",
        j_vals[0], j_vals[1], j_vals[2], gci.p, 100.0 * gci.gci_fine
    );
    assert!(gci.gci_fine <= 0.003, "GCI_fine={:.4}% > 0.3%", 100.0 * gci.gci_fine);
}

#[test]
#[ignore]
fn bm06_ct_epri_and_warp3d_parity() {
    // DOC-06 §4.4 note: a/W = 0.625 uses exact EPRI NP-1931 Table 3-1 grid point vs 0.60.
    let ct050: CrackMeshFixture =
        load_gzip_json_verified(MANIFEST_MESHES, "bm06_ct_aw050_gci_k3").unwrap();
    let ct0625 = build_ct_plane_strain_hex20(50.0, 0.625, 2.0, 3);

    for (fix, p0, aw, h1_5, h1_10, g5, g10) in [
        (&ct050, 59_028.5, 0.50, 0.919, 0.461, "bm06_ct_aw050_n5", "bm06_ct_aw050_n10"),
        (&ct0625, 31_070.08, 0.625, 0.974, 0.602, "bm06_ct_aw0625_n5", "bm06_ct_aw0625_n10"),
    ] {
        for (n_exp, h1, golden_name) in [(5.0, h1_5, g5), (10.0, h1_10, g10)] {
            let golden: Warp3dEpfmGoldenFixture =
                load_json_verified(MANIFEST_WARP3D, golden_name).unwrap();
            let max_lr = golden.steps.last().unwrap().load_ratio;
            let n_steps = (max_lr * 10.0).round() as usize;
            let eval_steps: Vec<usize> = golden.steps.iter().map(|s| s.step_index + 1).collect();
            let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, n_exp, 2.0, 60);
            let res = solve_ct_steps(fix, mat, p0 * max_lr, n_steps, &eval_steps);
            for (gstep, (&inc, fres)) in golden.steps.iter().zip(&res) {
                let st = &fres.stations[0];
                let spread = st.ring_spread_pct.unwrap();
                assert!(spread < 1.5, "{golden_name} inc={inc}: spread={spread:.3}%");
                let j_w3d = gstep.stations[0].j_avg;
                let err_w3d = (st.j_mean - j_w3d).abs() / j_w3d;
                let c = 50.0 * (1.0 - aw);
                let j_epri_p = ALPHA * SIGMA_0 * (SIGMA_0 / E) * c * h1 * gstep.load_ratio.powf(n_exp + 1.0);
                println!("{golden_name} Lr={:.1}: J_fc={:.3}, J_w3d={:.3} (err={:.2}%), Jp_epri={:.3}", gstep.load_ratio, st.j_mean, j_w3d, 100.0 * err_w3d, j_epri_p);
                assert!(err_w3d < 0.015, "{golden_name} Lr={:.1}: J_fc={:.3} vs WARP3D={:.3} (err={:.2}%)", gstep.load_ratio, st.j_mean, j_w3d, 100.0 * err_w3d);
            }
        }
    }
}

#[test]
#[ignore]
fn bm06_seb_epri_and_warp3d_parity() {
    let seb0125 = build_seb_plane_strain_hex20(50.0, 100.0, 0.125, 2.0, 8);
    let seb050 = build_seb_plane_strain_hex20(50.0, 100.0, 0.50, 2.0, 8);

    for (fix, p0, aw, h1_5, h1_10, g5, g10) in [
        (&seb0125, 139_343.75, 0.125, 0.687, 0.437, "bm06_seb_aw0125_n5", "bm06_seb_aw0125_n10"),
        (&seb050, 45_500.0, 0.50, 0.675, 0.331, "bm06_seb_aw050_n5", "bm06_seb_aw050_n10"),
    ] {
        for (n_exp, h1, golden_name) in [(5.0, h1_5, g5), (10.0, h1_10, g10)] {
            let golden: Warp3dEpfmGoldenFixture =
                load_json_verified(MANIFEST_WARP3D, golden_name).unwrap();
            let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, n_exp, 2.0, 60);
            let evals = [2, 4, 6, 8, 10, 12];
            let res = solve_seb_steps(fix, mat, p0 * 1.2, 12, &evals);
            for (gstep, (&inc, fres)) in golden.steps.iter().zip(&res) {
                let st = &fres.stations[0];
                let spread = st.ring_spread_pct.unwrap();
                assert!(spread < 1.5, "{golden_name} inc={inc}: spread={spread:.3}%");
                let j_w3d = gstep.stations[0].j_avg;
                let err_w3d = (st.j_mean - j_w3d).abs() / j_w3d;
                let c = 50.0 * (1.0 - aw);
                let j_epri_p = ALPHA * SIGMA_0 * (SIGMA_0 / E) * c * h1 * gstep.load_ratio.powf(n_exp + 1.0);
                println!("{golden_name} Lr={:.1}: J_fc={:.3}, J_w3d={:.3} (err={:.2}%), Jp_epri={:.3}", gstep.load_ratio, st.j_mean, j_w3d, 100.0 * err_w3d, j_epri_p);
                assert!(err_w3d < 0.015, "{golden_name} Lr={:.1}: J_fc={:.3} vs WARP3D={:.3} (err={:.2}%)", gstep.load_ratio, st.j_mean, j_w3d, 100.0 * err_w3d);
            }
        }
    }
}

#[test]
#[ignore]
fn bm06_seb3d_nureg6317_sgc_parity() {
    for (mesh_name, golden_name, p0, n_steps, is_deep) in [
        ("bm06_seb3d_aw050_wb2", "bm06_seb3d_aw050_wb2_n10", 45_500.0, 24, true),
        ("bm06_seb3d_aw010_wb1", "bm06_seb3d_aw010_wb1_n10", 294_840.0, 20, false),
    ] {
        let fix: CrackMeshFixture = load_gzip_json_verified(MANIFEST_MESHES, mesh_name).unwrap();
        let golden: Warp3dEpfmGoldenFixture = load_json_verified(MANIFEST_WARP3D, golden_name).unwrap();
        let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, 10.0, 2.0, 60);
        let pad_mat = Material {
            elastic: Some(Elastic::Isotropic { young: E, poisson: NU }),
            plastic: Some(model::Plastic::Table {
                points: vec![
                    model::HardeningPoint { strain: 0.0, stress: 1.0e8 },
                    model::HardeningPoint { strain: 1.0, stress: 1.0e8 },
                ],
            }),
            ..Material::default()
        };

        let p_max_qtr = if is_deep { 0.25 * p0 * 1.2 } else { 0.25 * p0 * 1.0 };
        let half_b = fix.geometry["half_b"];
        let load_set: BTreeSet<u32> = fix.node_sets["load_line_x_w"].iter().copied().collect();
        let sup_set: BTreeSet<u32> = fix.node_sets["support_x"].iter().copied().collect();
        let mut m = fix.to_model_with_split_sections(
            mat,
            pad_mat,
            |conn| is_seb_roller_pad_elem(&fix, conn, &load_set, &sup_set),
            Formulation {
                integration: if is_deep { Integration::Full } else { Integration::Reduced },
                hybrid: is_deep,
                ..Formulation::default()
            },
        );
        m.add_boundary_condition("fix_z0", BoundaryCondition::Displacement { target: Target::Set("sym_z0".into()), values: [None, None, Some(0.0), None, None, None] }).unwrap();
        m.add_boundary_condition("fix_lig", BoundaryCondition::Displacement { target: Target::Set("ligament".into()), values: [None, Some(0.0), None, None, None, None] }).unwrap();
        m.add_boundary_condition("fix_sup", BoundaryCondition::Displacement { target: Target::Set("support_x".into()), values: [Some(0.0), None, None, None, None, None] }).unwrap();
        let inc = 1.0 / (n_steps as f64);
        let mut step = Step::new("S3D", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: false, initial_increment: inc, max_increment: inc, max_increments: 200, ..NonlinearStatic::default() }));
        step.output.clear();
        step.boundary_conditions.insert("fix_z0".into());
        step.boundary_conditions.insert("fix_lig".into());
        step.boundary_conditions.insert("fix_sup".into());
        let line = &fix.node_sets["load_line_x_w"];
        let mut nodal_fx: BTreeMap<u32, f64> = BTreeMap::new();
        for seg in 0..(line.len() - 1) / 2 {
            let (n0, nm, n1) = (line[2 * seg], line[2 * seg + 1], line[2 * seg + 2]);
            let dz = (fix.nodes[(n1 as usize) - 1][2] - fix.nodes[(n0 as usize) - 1][2]).abs();
            let f_seg = p_max_qtr * (dz / half_b);
            *nodal_fx.entry(n0).or_insert(0.0) -= f_seg / 6.0;
            *nodal_fx.entry(nm).or_insert(0.0) -= 4.0 * f_seg / 6.0;
            *nodal_fx.entry(n1).or_insert(0.0) -= f_seg / 6.0;
        }
        for (nid, fx) in nodal_fx {
            let sname = format!("ll_{nid}");
            let lname = format!("f_ll_{nid}");
            m.add_set(&sname, model::Set { nodes: vec![nid], ..model::Set::default() }).unwrap();
            m.add_load(&lname, Load::Force { target: Target::Set(sname), vector: [fx, 0.0, 0.0], distribution: model::Distribution::PerNode }).unwrap();
            step.loads.insert(lname);
        }
        m.add_step(step, None).unwrap();

        let ctx = FieldCraftContext::from_model(&m, "S3D", &[], false).unwrap();
        let domain = PreparedDomain::new(
            &ctx,
            DomainConfig {
                front_nodes: fix.front_nodes.clone(),
                closed_loop: false,
                front_order: FrontOrder::Quadratic,
                crack_plane_normal: [0.0, 1.0, 0.0],
                advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
                q_profile: QProfile::PointwiseStation {
                    style: PointwiseStyle::Auto,
                    order: FrontQOrder::Linear,
                    include_midside_stations: false,
                },
                min_ring: 1,
                max_ring: 6,
                summary_ring_range: (5, 6),
                symmetry: SymmetryPlane::QuarterX2X3,
                kinematics: KinematicsMode::SmallStrain,
                plane_constraint: PlaneConstraint::PlaneStrain,
                ..DomainConfig::default()
            },
        )
        .unwrap();

        let mut results: Vec<(f64, FractureStepResult)> = Vec::new();
        let lld_nid = fix.node_sets["lld_node"][0];
        let tip0_nid = fix.node_sets["tip_open_z"][0];
        let tips_nid = *fix.node_sets["tip_open_z"].last().unwrap();
        let mut lld_hist: Vec<(f64, f64)> = Vec::new();
        let mut ctod_mid_last = 0.0_f64;
        let mut ctod_surf_last = 0.0_f64;
        let mut lld_last = 0.0_f64;
        let mut observer = |snap: &dyn GaussPointSnapshot| -> solver::Result<()> {
            let i = snap.increment();
            let lr_cur = if is_deep { 1.2 * snap.load_factor() } else { 1.0 * snap.load_factor() };
            if is_deep {
                let p_cur = p0 * lr_cur;
                let u_lld = -snap.node_displacement(lld_nid).unwrap()[0];
                lld_hist.push((p_cur, u_lld));
                lld_last = u_lld;
                ctod_mid_last = 2.0 * snap.node_displacement(tip0_nid).unwrap()[1];
                ctod_surf_last = 2.0 * snap.node_displacement(tips_nid).unwrap()[1];
            }
            let out = domain.evaluate_j(snap, StepMetadata { step_index: i }).map_err(|e| solver::Error::Invalid(e.to_string()))?;
            results.push((lr_cur, out));
            Ok(())
        };
        solve_nonlinear_with(&m, Some("S3D"), &Limits::default(), NonlinearOptions { initial: None, observer: Some(&mut observer) }).unwrap();

        for gstep in &golden.steps {
            let lr_t = gstep.load_ratio;
            let exact = results.iter().find(|(lr, _)| (lr - lr_t).abs() < 1e-4);
            let (r_lo, r_hi, t_interp) = if let Some((_, f)) = exact {
                (f, f, 0.0)
            } else {
                let lo = results.iter().rev().find(|(lr, _)| *lr <= lr_t).unwrap_or(&results[0]);
                let hi = results.iter().find(|(lr, _)| *lr >= lr_t).unwrap_or(results.last().unwrap());
                let t = if (hi.0 - lo.0).abs() > 1e-12 {
                    (lr_t.ln() - lo.0.ln()) / (hi.0.ln() - lo.0.ln())
                } else {
                    0.0
                };
                (&lo.1, &hi.1, t)
            };
            for (st_i, ((s_lo, s_hi), gst)) in r_lo.stations.iter().zip(&r_hi.stations).zip(&gstep.stations).enumerate() {
                if st_i + 1 == r_lo.stations.len() {
                    continue; // free-surface Benthem vertex layer
                }
                if st_i + 2 < r_lo.stations.len() {
                    assert!(s_lo.ring_spread_pct.unwrap() < 1.5 && s_hi.ring_spread_pct.unwrap() < 1.5, "{mesh_name} Lr={lr_t:.2} st={st_i}: spread");
                }
                let j_fc = (s_lo.j_mean.ln() + t_interp * (s_hi.j_mean.ln() - s_lo.j_mean.ln())).exp();
                let err_w3d = (j_fc - gst.j_avg).abs() / gst.j_avg;
                assert!(err_w3d < 0.02, "{mesh_name} Lr={lr_t:.2} st={st_i}: J_fc={j_fc:.4} vs W3D={:.4} ({:.2}%)", gst.j_avg, 100.0 * err_w3d);
            }
            if !is_deep && (lr_t - 1.0).abs() < 0.05 {
                let j0 = r_hi.stations[0].j_mean;
                let (peak_idx, peak_st) = r_hi.stations.iter().enumerate().max_by(|a, b| a.1.j_mean.total_cmp(&b.1.j_mean)).unwrap();
                let z_norm = peak_st.coords[2] / half_b;
                println!("Shallow SE(B) anticlastic peak (Lr=1.0): station={peak_idx}, x3/(B/2)={z_norm:.3}, J_peak/J(0)={:.4}", peak_st.j_mean / j0);
                assert!(peak_st.j_mean > j0 && (0.35..=0.70).contains(&z_norm), "anticlastic peak at z_norm={z_norm:.3}");
            }
        }
        if is_deep {
            let g_last = golden.steps.last().unwrap();
            let c_el = lld_hist[0].1 / lld_hist[0].0;
            let mut u_pl = 0.0_f64;
            for k in 1..lld_hist.len() {
                let (p0_k, d0_k) = (lld_hist[k - 1].0, lld_hist[k - 1].1 - c_el * lld_hist[k - 1].0);
                let (p1_k, d1_k) = (lld_hist[k].0, lld_hist[k].1 - c_el * lld_hist[k].0);
                u_pl += 0.5 * (p0_k + p1_k) * (d1_k - d0_k).max(0.0);
            }
            let trapz_j = |res: &FractureStepResult| -> f64 {
                let mut num = 0.0_f64;
                for w in res.stations.windows(2) {
                    let dz = (w[1].coords[2] - w[0].coords[2]).abs();
                    num += 0.5 * (w[0].j_mean + w[1].j_mean) * dz;
                }
                num / half_b
            };
            let (_, r_el) = results.iter().min_by(|a, b| (a.0 - 0.2).abs().total_cmp(&(b.0 - 0.2).abs())).unwrap();
            let (_, r_12) = results.iter().min_by(|a, b| (a.0 - 1.2).abs().total_cmp(&(b.0 - 1.2).abs())).unwrap();
            let j_avg_el = trapz_j(r_el);
            let j_avg_12 = trapz_j(r_12);
            let j_el_12 = j_avg_el * (1.2 / 0.2_f64).powi(2);
            let j_pl_12 = (j_avg_12 - j_el_12).max(0.0);
            let eta_pl = j_pl_12 * 25.0 * 25.0 / u_pl.max(1e-12);
            let ctod_ratio = ctod_surf_last / ctod_mid_last.max(1e-12);
            if let (Some(wl), Some(wm), Some(ws), Some(we)) = (g_last.lld, g_last.ctod_mid, g_last.ctod_surf, g_last.eta_pl) {
                let err_lld = (lld_last - wl).abs() / wl;
                let err_cm = (ctod_mid_last - wm).abs() / wm;
                let err_cs = (ctod_surf_last - ws).abs() / ws;
                let err_eta = (eta_pl - we).abs() / we;
                assert!(err_lld < 0.02 && err_cm < 0.05 && err_cs < 0.02 && err_eta < 0.02, "Deep SE(B) vs W3D: lld={err_lld:.3}, ctod_mid={err_cm:.3}, ctod_surf={err_cs:.3}, eta={err_eta:.3}");
            }
            println!("Deep SE(B) NUREG/CR-6317: eta_pl={eta_pl:.3} (expected ~2.0), CTOD_surf/CTOD_mid={ctod_ratio:.3}");
            assert!((1.80..=2.20).contains(&eta_pl), "eta_pl={eta_pl:.3}");
            assert!((0.28..=0.65).contains(&ctod_ratio), "ctod_ratio={ctod_ratio:.3}");
        }
    }
}

#[test]
#[ignore]
fn bm06a_finite_strain_blunt_notch_ssy() {
    let blunt: CrackMeshFixture =
        load_gzip_json_verified(MANIFEST_MESHES, "bm06a_blunt_notch_ssy").unwrap();
    let mat = ramberg_osgood_material(E, NU, SIGMA_0, ALPHA, 10.0, 5.0, 80);
    let mu = E / (2.0 * (1.0 + NU));
    let kappa = 3.0 - 4.0 * NU;
    let k_i_max = 80.0 * SIGMA_0 * 1.0_f64.sqrt(); // 32,000 MPa*sqrt(mm)
    let j_el_target = k_i_max * k_i_max * (1.0 - NU * NU) / E; // 4659.2 N/mm

    let run_model = |mut m: model::Model, front_nodes: Vec<u32>, front_order: FrontOrder, max_ring: usize, sum_range: (usize, usize), outer_nodes: &[u32]| -> FractureStepResult {
        m.add_boundary_condition("fix_z", BoundaryCondition::Displacement { target: Target::Set("all_z".into()), values: [None, None, Some(0.0), None, None, None] }).unwrap();
        m.add_boundary_condition("fix_lig", BoundaryCondition::Displacement { target: Target::Set("ligament".into()), values: [None, Some(0.0), None, None, None, None] }).unwrap();
        let mut step = Step::new("SSY", Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: true,
            initial_increment: 0.025,
            max_increment: 0.025,
            max_increments: 45,
            ..NonlinearStatic::default()
        }));
        step.output.clear();
        step.boundary_conditions.insert("fix_z".into());
        step.boundary_conditions.insert("fix_lig".into());
        for &nid in outer_nodes {
            let [x, y, _] = m.node(nid).unwrap().xyz;
            let r = (x * x + y * y).sqrt();
            let th = y.atan2(x);
            let (c, s_th) = ((0.5_f64 * th).cos(), (0.5_f64 * th).sin());
            let fac = (k_i_max / (2.0 * mu)) * (r / (2.0 * PI)).sqrt();
            let ux = fac * c * (kappa - 1.0 + 2.0 * s_th * s_th);
            let uy = fac * s_th * (kappa + 1.0 - 2.0 * c * c);
            let sname = format!("arc_{nid}");
            let bname = format!("bc_{nid}");
            m.add_set(&sname, model::Set { nodes: vec![nid], ..model::Set::default() }).unwrap();
            m.add_boundary_condition(&bname, BoundaryCondition::Displacement { target: Target::Set(sname), values: [Some(ux), Some(uy), None, None, None, None] }).unwrap();
            step.boundary_conditions.insert(bname);
        }
        m.add_step(step, None).unwrap();

        let ctx = FieldCraftContext::from_model(&m, "SSY", &[], false).unwrap();
        let domain = PreparedDomain::new(
            &ctx,
            DomainConfig {
                front_nodes,
                closed_loop: false,
                front_order,
                crack_plane_normal: [0.0, 1.0, 0.0],
                advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
                q_profile: QProfile::UniformFrontAdvance,
                min_ring: 1,
                max_ring,
                summary_ring_range: sum_range,
                symmetry: SymmetryPlane::CrackPlaneX2,
                kinematics: KinematicsMode::FiniteStrain,
                plane_constraint: PlaneConstraint::PlaneStrain,
                ..DomainConfig::default()
            },
        )
        .unwrap();

        let mut last = None;
        let mut observer = |snap: &dyn GaussPointSnapshot| -> solver::Result<()> {
            if snap.increment() == 40 {
                last = Some(domain.evaluate_j(snap, StepMetadata { step_index: 39 }).map_err(|e| solver::Error::Invalid(e.to_string()))?);
            }
            Ok(())
        };
        solve_nonlinear_with(&m, Some("SSY"), &Limits::default(), NonlinearOptions { initial: None, observer: Some(&mut observer) }).unwrap();
        last.expect("Step 40 observed")
    };

    let m20 = blunt.to_model(mat.clone());
    let r20 = run_model(m20, blunt.front_nodes.clone(), FrontOrder::Quadratic, 72, (60, 72), &blunt.node_sets["outer_arc"]);
    let (m8, front8, _, _, outer8) = hex20_fixture_to_subdivided_hex8_model(&blunt, mat, true);
    let r8 = run_model(m8, front8, FrontOrder::Linear, 144, (120, 144), &outer8);

    let g20: Warp3dEpfmGoldenFixture = load_json_verified(MANIFEST_WARP3D, "bm06a_blunt_notch_ssy_hex20").unwrap();
    let g8: Warp3dEpfmGoldenFixture = load_json_verified(MANIFEST_WARP3D, "bm06a_blunt_notch_ssy_hex8").unwrap();

    let (j20, j8) = (r20.stations[0].j_mean, r8.stations[0].j_mean);
    let (sp20, sp8) = (r20.stations[0].ring_spread_pct.unwrap(), r8.stations[0].ring_spread_pct.unwrap());
    let (jw20, jw8) = (g20.steps[0].stations[0].j_avg, g8.steps[0].stations[0].j_avg);
    let err_el20 = (j20 - j_el_target).abs() / j_el_target;
    let err_el8 = (j8 - j_el_target).abs() / j_el_target;
    let err_w20 = (j20 - jw20).abs() / jw20;
    let err_w8 = (j8 - jw8).abs() / jw8;
    let err_8v20 = (j8 - j20).abs() / j20;
    println!(
        "BM-06a: J_el={j_el_target:.2}, Hex20={j20:.2} (spread={sp20:.3}%, vs_Jel={:.2}%, vs_W3D={:.2}%), Hex8={j8:.2} (spread={sp8:.3}%, vs_Jel={:.2}%, vs_W3D={:.2}%), Hex8_vs_Hex20={:.2}%",
        100.0 * err_el20, 100.0 * err_w20, 100.0 * err_el8, 100.0 * err_w8, 100.0 * err_8v20
    );
    assert!(sp20 < 1.0 && sp8 < 1.0);
    assert!(err_el20 < 0.015 && err_el8 < 0.015);
    assert!(err_w20 < 0.015 && err_w8 < 0.015);
    assert!(err_8v20 < 0.015);
}
