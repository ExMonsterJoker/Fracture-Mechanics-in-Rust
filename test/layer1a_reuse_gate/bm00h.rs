//! BM-00h: Patch 2 — Nonlinear Step-0 `InitialFields` (`σ^0`, `ε^0`), uncancelled
//! element-nodal `l_inf` residual normalization, `Formulation::Hybrid` + `StVenantKirchhoff`,
//! and autofrettage residual-stress re-import.

use std::collections::BTreeMap;

use fem::constitutive::MaterialModel;
use fem::element::{Formulation, Solid};
use fem::initial::InitialFields;
use fem::material::isotropic;
use model::{
    ElementKind, Hardening, InitialField, Load, Material, Model, NonlinearStatic, Plastic,
    Procedure, Section, SectionKind, Set, Step,
};
use solver::{Limits, NonlinearOptions, solve_nonlinear_with};

use crate::common::build_hex20_block;

const TOL_STEP0_RES: f64 = 1e-10;
const TOL_ELASTIC_U: f64 = 1e-12;
const TOL_AUTOFRETTAGE_SHIFT: f64 = 5e-3; // 0.5%

#[allow(clippy::too_many_arguments)]
fn shifted_legendre_plate_model(
    w: f64,
    h: f64,
    t: f64,
    nx: usize,
    ny: usize,
    nz: usize,
    mat: Material,
    formulation: model::Formulation,
    nlgeom: bool,
) -> Model {
    let mut m = build_hex20_block(nx, ny, nz, w, h, t);
    m.add_material("PlateMat", mat).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "PlateMat".into(),
            kind: SectionKind::Solid {},
            formulation,
            reference_point: None,
        },
    )
    .unwrap();

    // Constrain u_y = 0 on y = 0 and y = H so sigma_yy^0(x) is reacted at y-faces and
    // all free DOFs are in exact pointwise equilibrium at u = 0, plus minimal x/z rigid-body BCs.
    let mut y_faces = Vec::new();
    let mut n000 = None;
    let mut nw00 = None;
    let mut n0h0 = None;
    for (&lbl, node) in m.nodes() {
        let [x, y, z] = node.xyz;
        if y.abs() < 1e-9 || (y - h).abs() < 1e-9 {
            y_faces.push(lbl);
        }
        if x.abs() < 1e-9 && y.abs() < 1e-9 && z.abs() < 1e-9 {
            n000 = Some(lbl);
        }
        if (x - w).abs() < 1e-9 && y.abs() < 1e-9 && z.abs() < 1e-9 {
            nw00 = Some(lbl);
        }
        if x.abs() < 1e-9 && (y - h).abs() < 1e-9 && z.abs() < 1e-9 {
            n0h0 = Some(lbl);
        }
    }
    let n000 = n000.unwrap();
    let nw00 = nw00.unwrap();
    let n0h0 = n0h0.unwrap();

    m.add_set("y_faces", Set { nodes: y_faces, ..Set::default() }).unwrap();
    m.add_set("rb_000", Set { nodes: vec![n000], ..Set::default() }).unwrap();
    m.add_set("rb_w00", Set { nodes: vec![nw00], ..Set::default() }).unwrap();
    m.add_set("rb_0h0", Set { nodes: vec![n0h0], ..Set::default() }).unwrap();

    let mut step = Step::new(
        "Step1",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: nlgeom,
            initial_increment: 1.0,
            max_increments: 10,
            ..NonlinearStatic::default()
        }),
    );
    step.boundary_conditions = ["fix_y".into(), "fix_000".into(), "fix_w00".into(), "fix_0h0".into()].into_iter().collect();
    m.add_boundary_condition("fix_y", model::BoundaryCondition::Displacement { target: model::Target::Set("y_faces".into()), values: [None, Some(0.0), None, None, None, None] }).unwrap();
    m.add_boundary_condition("fix_000", model::BoundaryCondition::Displacement { target: model::Target::Set("rb_000".into()), values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] }).unwrap();
    m.add_boundary_condition("fix_w00", model::BoundaryCondition::Displacement { target: model::Target::Set("rb_w00".into()), values: [None, Some(0.0), Some(0.0), None, None, None] }).unwrap();
    m.add_boundary_condition("fix_0h0", model::BoundaryCondition::Displacement { target: model::Target::Set("rb_0h0".into()), values: [None, None, Some(0.0), None, None, None] }).unwrap();
    m.add_step(step, None).unwrap();
    m
}

fn legendre_initial_stress(m: &Model, w: f64, sigma0: f64) -> InitialFields {
    let mut stress_map = BTreeMap::new();
    for (&elbl, el) in m.elements() {
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|nl| m.node(*nl).unwrap().xyz).collect();
        let solid = Solid::new(ElementKind::Hex20, &xyz, Formulation::Full).unwrap();
        let mut pts = Vec::with_capacity(solid.rule().points().len());
        for pt in solid.integration_points() {
            let xi = 2.0 * solid.position(pt.xi)[0] / w - 1.0;
            let syy = sigma0 * 0.5 * (3.0 * xi * xi - 1.0);
            pts.push([0.0, syy, 0.0, 0.0, 0.0, 0.0]);
        }
        stress_map.insert(elbl, pts);
    }
    InitialFields { stress: Some(stress_map), eigenstrain: None }
}

#[test]
fn bm00h_shifted_legendre_plate_standard_and_hybrid() {
    let (w, h, t) = (100.0, 200.0, 20.0);
    let mat = Material {
        elastic: Some(model::Elastic::Isotropic { young: 206_000.0, poisson: 0.3 }),
        plastic: Some(Plastic::Bilinear {
            yield_stress: 355.0,
            hardening_modulus: 0.0,
            hardening: Hardening::Isotropic,
        }),
        ..Material::default()
    };

    for formulation in [
        model::Formulation::default(),
        model::Formulation { hybrid: true, ..model::Formulation::default() },
    ] {
        // Elastic Step 0 (sigma0 = 200 < 355 MPa)
        let m_el = shifted_legendre_plate_model(w, h, t, 4, 2, 1, mat.clone(), formulation, false);
        let init_el = legendre_initial_stress(&m_el, w, 200.0);
        let res_el = solve_nonlinear_with(
            &m_el,
            None,
            &Limits::default(),
            NonlinearOptions { initial: Some(&init_el), ..Default::default() },
        )
        .unwrap();
        let step0 = res_el.nonlinear.as_ref().unwrap().step0.as_ref().unwrap();
        assert!(step0.converged);
        assert_eq!(step0.iterations.len(), 1);
        assert!(step0.iterations[0].force < TOL_STEP0_RES, "res={}", step0.iterations[0].force);
        let u_norm: f64 = res_el.displacement.iter().flatten().map(|v| v * v).sum::<f64>().sqrt();
        if !formulation.hybrid {
            assert!(u_norm < TOL_ELASTIC_U, "u_norm={u_norm}");
        }

        // Over-yield Step 0 (sigma0 = 450 > 355 MPa)
        let m_pl = shifted_legendre_plate_model(w, h, t, 4, 2, 1, mat.clone(), formulation, false);
        let init_pl = legendre_initial_stress(&m_pl, w, 450.0);
        let res_pl = solve_nonlinear_with(
            &m_pl,
            None,
            &Limits::default(),
            NonlinearOptions { initial: Some(&init_pl), ..Default::default() },
        )
        .unwrap();
        let step0_pl = res_pl.nonlinear.as_ref().unwrap().step0.as_ref().unwrap();
        assert!(step0_pl.converged);
        assert!(step0_pl.iterations.len() <= 6, "iters={}", step0_pl.iterations.len());
        let max_vm = res_pl
            .elements
            .iter()
            .flat_map(|e| e.points.iter())
            .map(|p| {
                let s = p.stress;
                let (d0, d1, d2) = (s[0] - s[1], s[1] - s[2], s[2] - s[0]);
                (0.5 * (d0 * d0 + d1 * d1 + d2 * d2 + 6.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]))).sqrt()
            })
            .fold(0.0_f64, f64::max);
        assert!(max_vm <= 355.0 + 1e-6, "over-yield Gauss-point von Mises must relax below 355 MPa, got {max_vm}");
        let max_ep = res_pl
            .elements
            .iter()
            .flat_map(|e| e.plastic_strain.iter().copied())
            .fold(0.0_f64, f64::max);
        assert!(max_ep > 0.0, "over-yield Step 0 must record plastic strain");
    }
}

#[test]
fn bm00h_finite_strain_hybrid_and_stvenant_kirchhoff() {
    let (w, h, t) = (100.0, 200.0, 20.0);
    // Finite-strain Hybrid + J2
    let mat_j2 = Material {
        elastic: Some(model::Elastic::Isotropic { young: 206_000.0, poisson: 0.3 }),
        plastic: Some(Plastic::Bilinear {
            yield_stress: 355.0,
            hardening_modulus: 1000.0,
            hardening: Hardening::Isotropic,
        }),
        ..Material::default()
    };
    let m_hyb = shifted_legendre_plate_model(w, h, t, 4, 2, 1, mat_j2, model::Formulation { hybrid: true, ..model::Formulation::default() }, true);
    let init_hyb = legendre_initial_stress(&m_hyb, w, 200.0);
    let res_hyb = solve_nonlinear_with(
        &m_hyb,
        None,
        &Limits::default(),
        NonlinearOptions { initial: Some(&init_hyb), ..Default::default() },
    )
    .unwrap();
    let step0 = res_hyb.nonlinear.as_ref().unwrap().step0.as_ref().unwrap();
    assert!(step0.iterations.last().unwrap().force < TOL_STEP0_RES);

    // StVenantKirchhoff nlgeom = true Step-0 equilibrium + W_e,0 energy consistency
    let mat_stv = Material {
        elastic: Some(model::Elastic::Isotropic { young: 206_000.0, poisson: 0.3 }),
        ..Material::default()
    };
    let m_stv = shifted_legendre_plate_model(w, h, t, 4, 2, 1, mat_stv, model::Formulation::default(), true);
    let init_stv = legendre_initial_stress(&m_stv, w, 200.0);
    let res_stv = solve_nonlinear_with(
        &m_stv,
        None,
        &Limits::default(),
        NonlinearOptions { initial: Some(&init_stv), ..Default::default() },
    )
    .unwrap();
    assert!(res_stv.nonlinear.as_ref().unwrap().step0.as_ref().unwrap().iterations.last().unwrap().force < TOL_STEP0_RES);

    // Verify dW_e,0 / dF == P (equivalently S : dE_GL) via central finite difference
    let d = isotropic(206_000.0, 0.3).unwrap();
    let mm = MaterialModel::StVenantKirchhoff(Box::new(d));
    let s0 = [50.0, -30.0, 20.0, 15.0, -10.0, 25.0];
    let f0 = [[1.05, 0.02, -0.01], [0.01, 0.98, 0.03], [-0.02, 0.01, 1.02]];
    let resp = mm.response_with_initial(&f0, None, &[], &mut [], Some(&s0)).unwrap();
    let df = [[0.3, -0.1, 0.2], [0.15, -0.25, 0.05], [-0.1, 0.2, 0.4]];
    let h_fd = 1e-7;
    let f_plus = std::array::from_fn(|i| std::array::from_fn(|j| f0[i][j] + h_fd * df[i][j]));
    let f_minus = std::array::from_fn(|i| std::array::from_fn(|j| f0[i][j] - h_fd * df[i][j]));
    let w_plus = mm.elastic_energy_finite(&f_plus, &[], Some(&s0), None, 1.0).unwrap();
    let w_minus = mm.elastic_energy_finite(&f_minus, &[], Some(&s0), None, 1.0).unwrap();
    let dw_fd = (w_plus - w_minus) / (2.0 * h_fd);
    let pk1 = fem::snapshot::pk1_stress(&f0, &resp.stress.map(|v| {
        let det = f0[0][0]*(f0[1][1]*f0[2][2]-f0[1][2]*f0[2][1]) - f0[0][1]*(f0[1][0]*f0[2][2]-f0[1][2]*f0[2][0]) + f0[0][2]*(f0[1][0]*f0[2][1]-f0[1][1]*f0[2][0]);
        v / det
    })).unwrap();
    let dw_analytic: f64 = (0..3).map(|i| (0..3).map(|j| pk1[i][j] * df[i][j]).sum::<f64>()).sum();
    assert!((dw_fd - dw_analytic).abs() / dw_analytic.abs().max(1.0) < 1e-7, "dw_fd={dw_fd}, dw_analytic={dw_analytic}");
}

#[test]
fn bm00h_error_and_coexistence_contracts() {
    let (w, h, t) = (100.0, 200.0, 20.0);
    // NeoHookean + InitialFields::stress -> NotSupported
    let mat_neo = Material {
        elastic: Some(model::Elastic::Isotropic { young: 206_000.0, poisson: 0.3 }),
        hyperelastic: Some(model::Hyperelastic::NeoHookean {}),
        ..Material::default()
    };
    let m_neo = shifted_legendre_plate_model(w, h, t, 2, 1, 1, mat_neo, model::Formulation::default(), true);
    let init_neo = legendre_initial_stress(&m_neo, w, 100.0);
    let err_neo = solve_nonlinear_with(
        &m_neo,
        None,
        &Limits::default(),
        NonlinearOptions { initial: Some(&init_neo), ..Default::default() },
    )
    .unwrap_err();
    assert!(matches!(err_neo, solver::Error::Element { source: fem::Error::NotSupported(_), .. } | solver::Error::NotSupported(_)), "got {err_neo:?}");

    // Dual InitialField::Stress + InitialFields::stress -> Invalid
    let mat_el = Material {
        elastic: Some(model::Elastic::Isotropic { young: 206_000.0, poisson: 0.3 }),
        ..Material::default()
    };
    let mut m_dual = shifted_legendre_plate_model(w, h, t, 2, 1, 1, mat_el.clone(), model::Formulation::default(), false);
    let first_node = *m_dual.nodes().keys().next().unwrap();
    m_dual
        .set_initial_field(
            "nodal_s",
            InitialField::Stress {
                values: [(first_node, [10.0, 0.0, 0.0, 0.0, 0.0, 0.0])].into(),
                source: String::new(),
            },
        )
        .unwrap();
    let init_dual = legendre_initial_stress(&m_dual, w, 100.0);
    let err_dual = solve_nonlinear_with(
        &m_dual,
        None,
        &Limits::default(),
        NonlinearOptions { initial: Some(&init_dual), ..Default::default() },
    )
    .unwrap_err();
    assert!(matches!(err_dual, solver::Error::Invalid(_)), "got {err_dual:?}");

    // InitialField::Temperature + InitialFields::stress -> Ok
    let mut m_temp = shifted_legendre_plate_model(w, h, t, 2, 1, 1, mat_el, model::Formulation::default(), false);
    m_temp
        .set_initial_field(
            "init_t",
            InitialField::Temperature {
                values: [(first_node, 100.0)].into(),
                source: String::new(),
            },
        )
        .unwrap();
    let init_temp = legendre_initial_stress(&m_temp, w, 100.0);
    solve_nonlinear_with(
        &m_temp,
        None,
        &Limits::default(),
        NonlinearOptions { initial: Some(&init_temp), ..Default::default() },
    )
    .unwrap();
}

#[test]
fn bm00h_autofrettage_cylinder_unload_and_reimport() {
    // Quarter-symmetry thick-walled cylinder sector (R_i = 100, R_o = 200 mm, E = 207 GPa, nu = 0.3, sigma_y = 355 MPa)
    let (ri, ro, dz) = (100.0, 200.0, 10.0);
    let (nr, nt) = (6, 4);
    let mut m = Model::default();
    let mut node_grid = vec![vec![vec![0_u32; 2]; nt + 1]; nr + 1];
    let mut next_node = 1_u32;
    #[allow(clippy::needless_range_loop)]
    for k in 0..=1 {
        let z = (k as f64) * dz;
        for j in 0..=nt {
            let theta = 0.5 * std::f64::consts::PI * (j as f64) / (nt as f64);
            for i in 0..=nr {
                let r = ri + (ro - ri) * (i as f64) / (nr as f64);
                let lbl = next_node;
                next_node += 1;
                m.set_node(lbl, [r * theta.cos(), r * theta.sin(), z]).unwrap();
                node_grid[i][j][k] = lbl;
            }
        }
    }
    let mut all_elems = Vec::new();
    let mut inner_faces = Vec::new();
    let mut next_el = 1_u32;
    for j in 0..nt {
        for i in 0..nr {
            let conn = vec![
                node_grid[i][j][0],
                node_grid[i + 1][j][0],
                node_grid[i + 1][j + 1][0],
                node_grid[i][j + 1][0],
                node_grid[i][j][1],
                node_grid[i + 1][j][1],
                node_grid[i + 1][j + 1][1],
                node_grid[i][j + 1][1],
            ];
            let elbl = next_el;
            next_el += 1;
            m.set_element(elbl, ElementKind::Hex8, conn).unwrap();
            all_elems.push(elbl);
            if i == 0 {
                inner_faces.push(model::ElementFace { element: elbl, face: 6_u8 }); // xi_1 = -1 face
            }
        }
    }
    let mut sym_x = Vec::new();
    let mut sym_y = Vec::new();
    let mut sym_z = Vec::new();
    for (&lbl, node) in m.nodes() {
        if node.xyz[0].abs() < 1e-6 {
            sym_x.push(lbl);
        }
        if node.xyz[1].abs() < 1e-6 {
            sym_y.push(lbl);
        }
        sym_z.push(lbl);
    }
    m.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
    m.add_set("sym_x", Set { nodes: sym_x, ..Set::default() }).unwrap();
    m.add_set("sym_y", Set { nodes: sym_y, ..Set::default() }).unwrap();
    m.add_set("sym_z", Set { nodes: sym_z, ..Set::default() }).unwrap();
    m.add_set("bore", Set { faces: inner_faces, ..Set::default() }).unwrap();

    m.add_material(
        "Steel",
        Material {
            elastic: Some(model::Elastic::Isotropic { young: 207_000.0, poisson: 0.3 }),
            plastic: Some(Plastic::Bilinear {
                yield_stress: 355.0,
                hardening_modulus: 0.0,
                hardening: Hardening::Isotropic,
            }),
            ..Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: model::Formulation { hybrid: true, ..model::Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();

    m.add_boundary_condition("bc_x", model::BoundaryCondition::Displacement { target: model::Target::Set("sym_x".into()), values: [Some(0.0), None, None, None, None, None] }).unwrap();
    m.add_boundary_condition("bc_y", model::BoundaryCondition::Displacement { target: model::Target::Set("sym_y".into()), values: [None, Some(0.0), None, None, None, None] }).unwrap();
    m.add_boundary_condition("bc_z", model::BoundaryCondition::Displacement { target: model::Target::Set("sym_z".into()), values: [None, None, Some(0.0), None, None, None] }).unwrap();
    m.add_load("p_bore", Load::Pressure { set: "bore".into(), magnitude: 255.88 }).unwrap();

    let mut step_load_unload = Step::new(
        "Autofrettage",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: 0.25,
            max_increment: 0.25,
            max_increments: 40,
            load_path: Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]),
            ..NonlinearStatic::default()
        }),
    );
    step_load_unload.boundary_conditions = ["bc_x".into(), "bc_y".into(), "bc_z".into()].into_iter().collect();
    step_load_unload.loads.insert("p_bore".into());
    m.add_step(step_load_unload, None).unwrap();

    let res = solve_nonlinear_with(&m, Some("Autofrettage"), &Limits::default(), NonlinearOptions::default()).unwrap();

    // Extract residual stresses at p = 0 and re-import into a fresh Step-0 model with F_ext = 0
    let mut stress_map = BTreeMap::new();
    for el_res in &res.elements {
        stress_map.insert(el_res.label, el_res.points.iter().map(|p| p.stress).collect());
    }
    let init = InitialFields { stress: Some(stress_map), eigenstrain: None };

    let mut step_reimport = Step::new(
        "Reimport",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: 1.0,
            max_increments: 5,
            ..NonlinearStatic::default()
        }),
    );
    step_reimport.boundary_conditions = ["bc_x".into(), "bc_y".into(), "bc_z".into()].into_iter().collect();
    m.add_step(step_reimport, None).unwrap();

    let res2 = solve_nonlinear_with(
        &m,
        Some("Reimport"),
        &Limits::default(),
        NonlinearOptions { initial: Some(&init), ..Default::default() },
    )
    .unwrap();
    let step0 = res2.nonlinear.as_ref().unwrap().step0.as_ref().unwrap();
    assert!(step0.iterations.last().unwrap().force < TOL_STEP0_RES, "reimport res={}", step0.iterations.last().unwrap().force);

    let mut max_shift = 0.0_f64;
    for (e1, e2) in res.elements.iter().zip(&res2.elements) {
        for (p1, p2) in e1.points.iter().zip(&e2.points) {
            for k in 0..6 {
                let denom = p1.stress[k].abs().max(1.0);
                max_shift = max_shift.max((p2.stress[k] - p1.stress[k]).abs() / denom);
            }
        }
    }
    assert!(max_shift < TOL_AUTOFRETTAGE_SHIFT, "max_shift={max_shift}");
}
