//! BM-00i: Patch 3 — Lazy `GaussPointSnapshot` contract, 1st Piola–Kirchhoff stress `P`,
//! 60° rigid-body objectivity, `nlgeom = false` LEFM snapshot, `arc_length` observer firing,
//! MacNeal & Harder twisted beam, and canonical `(xx, yy, zz, xy, xz, yz)` Voigt shear ordering.

use std::collections::BTreeMap;

use fem::initial::InitialFields;
use fem::rotation::{Mat3, mul, tensor, transpose};
use fem::snapshot::{GaussPointData, pk1_stress};
use model::{
    ArcConstraint, ArcLength, BoundaryCondition, ElementKind, Hardening, Load, Material, Model,
    NonlinearStatic, Plastic, Procedure, Section, SectionKind, Set, Step, Target,
};
use solver::{Limits, NonlinearOptions, solve_nonlinear_with};

use crate::common::{build_hex20_block, relative_error};

const TOL_SCALAR_OBJ: f64 = 1e-12;
const TOL_TENSOR_OBJ: f64 = 1e-10;
const TOL_TWISTED_BEAM: f64 = 1e-2; // 1.0%
const TOL_TRI_SHEAR: f64 = 1e-12;

fn mat3_frobenius_diff(a: &Mat3, b: &Mat3) -> f64 {
    (0..3)
        .flat_map(|i| (0..3).map(move |j| (a[i][j] - b[i][j]).powi(2)))
        .sum::<f64>()
        .sqrt()
}

fn det3(m: &Mat3) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn unit_cube_with_prescribed_f(f_target: &Mat3, mat: Material, nlgeom: bool) -> (Model, u32) {
    let mut m = Model::default();
    // 2x2x2 Hex8 mesh on [0, 1]^3: 26 outer nodes prescribed, 1 interior node (0.5, 0.5, 0.5) free.
    let mut coords = Vec::new();
    for ix in 0..=2 {
        let x = 0.5 * (ix as f64);
        for iy in 0..=2 {
            let y = 0.5 * (iy as f64);
            for iz in 0..=2 {
                let z = 0.5 * (iz as f64);
                coords.push([x, y, z]);
            }
        }
    }
    for (i, xyz) in coords.iter().enumerate() {
        m.set_node((i + 1) as u32, *xyz).unwrap();
    }
    let n = |ix: usize, iy: usize, iz: usize| -> u32 { (ix * 9 + iy * 3 + iz + 1) as u32 };
    let mut elems = Vec::new();
    let mut next_el = 1_u32;
    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                m.set_element(
                    next_el,
                    ElementKind::Hex8,
                    vec![
                        n(ix, iy, iz),
                        n(ix + 1, iy, iz),
                        n(ix + 1, iy + 1, iz),
                        n(ix, iy + 1, iz),
                        n(ix, iy, iz + 1),
                        n(ix + 1, iy, iz + 1),
                        n(ix + 1, iy + 1, iz + 1),
                        n(ix, iy + 1, iz + 1),
                    ],
                )
                .unwrap();
                elems.push(next_el);
                next_el += 1;
            }
        }
    }
    m.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    m.add_material("Mat", mat).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();

    let mut bcs = Vec::new();
    for (i, xyz) in coords.iter().enumerate() {
        if (xyz[0] - 0.5).abs() < 1e-9 && (xyz[1] - 0.5).abs() < 1e-9 && (xyz[2] - 0.5).abs() < 1e-9 {
            continue;
        }
        let lbl = (i + 1) as u32;
        let sname = format!("n{lbl}");
        m.add_set(&sname, Set { nodes: vec![lbl], ..Set::default() }).unwrap();
        let ux = (f_target[0][0] - 1.0) * xyz[0] + f_target[0][1] * xyz[1] + f_target[0][2] * xyz[2];
        let uy = f_target[1][0] * xyz[0] + (f_target[1][1] - 1.0) * xyz[1] + f_target[1][2] * xyz[2];
        let uz = f_target[2][0] * xyz[0] + f_target[2][1] * xyz[1] + (f_target[2][2] - 1.0) * xyz[2];
        let bname = format!("bc{lbl}");
        m.add_boundary_condition(
            &bname,
            BoundaryCondition::Displacement {
                target: Target::Set(sname),
                values: [Some(ux), Some(uy), Some(uz), None, None, None],
            },
        )
        .unwrap();
        bcs.push(bname);
    }

    let mut step = Step::new(
        "Step1",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: nlgeom,
            initial_increment: 1.0,
            max_increments: 5,
            tolerances: model::Tolerances {
                force: 1e-12,
                displacement: 1e-12,
                ..model::Tolerances::default()
            },
            ..NonlinearStatic::default()
        }),
    );
    step.boundary_conditions = bcs.into_iter().collect();
    m.add_step(step, None).unwrap();
    (m, 1)
}

#[test]
fn bm00i_objectivity_and_pk1_non_symmetry() {
    let f0: Mat3 = [[1.15, 0.20, 0.0], [0.05, 0.95, 0.0], [0.0, 0.0, 1.0]];
    let angle = 60.0_f64.to_radians();
    let (c, s) = (angle.cos(), angle.sin());
    let q_rot: Mat3 = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let f1 = mul(&q_rot, &f0);

    for plastic in [false, true] {
        let mat = Material {
            elastic: Some(model::Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }),
            plastic: if plastic {
                Some(Plastic::Bilinear {
                    yield_stress: 250.0,
                    hardening_modulus: 2000.0,
                    hardening: Hardening::Isotropic,
                })
            } else {
                None
            },
            ..Material::default()
        };

        let (m0, el0) = unit_cube_with_prescribed_f(&f0, mat.clone(), true);
        let (m1, el1) = unit_cube_with_prescribed_f(&f1, mat, true);

        let mut gp0_opt: Option<GaussPointData> = None;
        solve_nonlinear_with(
            &m0,
            None,
            &Limits::default(),
            NonlinearOptions {
                observer: Some(&mut |snap| {
                    gp0_opt = Some(snap.element_gauss_points(el0)?[0]);
                    Ok(())
                }),
                ..Default::default()
            },
        )
        .unwrap();
        let gp0 = gp0_opt.unwrap();

        let mut gp1_opt: Option<GaussPointData> = None;
        solve_nonlinear_with(
            &m1,
            None,
            &Limits::default(),
            NonlinearOptions {
                observer: Some(&mut |snap| {
                    gp1_opt = Some(snap.element_gauss_points(el1)?[0]);
                    Ok(())
                }),
                ..Default::default()
            },
        )
        .unwrap();
        let gp1 = gp1_opt.unwrap();

        let j0 = det3(&gp0.f);
        let j1 = det3(&gp1.f);
        assert!((j1 - j0).abs() < TOL_SCALAR_OBJ, "j1={j1}, j0={j0}");
        assert!(relative_error(gp1.w_mech_0(), gp0.w_mech_0()) < TOL_SCALAR_OBJ, "w1={}, w0={}", gp1.w_mech_0(), gp0.w_mech_0());

        let sig0 = tensor(&gp0.sigma);
        let sig1 = tensor(&gp1.sigma);
        let q_sig0_qt = mul(&mul(&q_rot, &sig0), &transpose(&q_rot));
        assert!(mat3_frobenius_diff(&sig1, &q_sig0_qt) < TOL_TENSOR_OBJ);

        let p0 = pk1_stress(&gp0.f, &gp0.sigma).unwrap();
        let p1 = pk1_stress(&gp1.f, &gp1.sigma).unwrap();
        let q_p0 = mul(&q_rot, &p0);
        assert!(mat3_frobenius_diff(&p1, &q_p0) < TOL_TENSOR_OBJ);
        assert!((p0[0][1] - p0[1][0]).abs() > 1.0, "PK1 must be non-symmetric: P12={}, P21={}", p0[0][1], p0[1][0]);
    }

    // Degenerate F (det <= 0) must return Err(Degenerate)
    let bad_f: Mat3 = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    assert!(matches!(pk1_stress(&bad_f, &[0.0; 6]), Err(fem::Error::Degenerate(_))));
}

#[test]
fn bm00i_linear_lefm_snapshot_and_arc_length_observer() {
    // 1. nlgeom = false elastic LEFM snapshot + eigenstrain + unknown element error
    let f_lin: Mat3 = [[1.001, 0.002, 0.0], [0.0, 0.9997, 0.0], [0.0, 0.0, 0.9997]];
    let mat = Material {
        elastic: Some(model::Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }),
        ..Material::default()
    };
    let (m, el) = unit_cube_with_prescribed_f(&f_lin, mat, false);
    let eig_vec = vec![[1e-4, -2e-4, 3e-4, 4e-4, 5e-4, 6e-4]; 8];
    let init = InitialFields {
        stress: None,
        eigenstrain: Some(BTreeMap::from([(el, eig_vec.clone())])),
    };

    let mut observed = false;
    solve_nonlinear_with(
        &m,
        None,
        &Limits::default(),
        NonlinearOptions {
            initial: Some(&init),
            observer: Some(&mut |snap| {
                observed = true;
                assert!(matches!(snap.element_gauss_points(999_999), Err(fem::Error::Invalid(_))));
                let pts = snap.element_gauss_points(el)?;
                assert_eq!(pts.len(), 8);
                assert_eq!(pts[0].w_plastic_0, 0.0);
                assert_eq!(pts[0].plastic_strain, 0.0);
                assert_eq!(pts[0].eps_initial, eig_vec[0]);
                assert!(pts[0].w_elastic_0 > 0.0);
                assert!(snap.node_displacement(1).is_some());
                Ok(())
            }),
        },
    )
    .unwrap();
    assert!(observed);

    // 2. arc_length observer firing
    let mut m_arc = build_hex20_block(1, 1, 1, 10.0, 1.0, 1.0);
    m_arc.add_material("Mat", Material {
        elastic: Some(model::Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }),
        ..Material::default()
    }).unwrap();
    m_arc.add_section("solid", Section {
        set: "all".into(),
        material: "Mat".into(),
        kind: SectionKind::Solid {},
        formulation: model::Formulation::default(),
        reference_point: None,
    }).unwrap();
    let mut x0_nodes = Vec::new();
    let mut x1_nodes = Vec::new();
    for (&lbl, n) in m_arc.nodes() {
        if n.xyz[0].abs() < 1e-9 { x0_nodes.push(lbl); }
        if (n.xyz[0] - 10.0).abs() < 1e-9 { x1_nodes.push(lbl); }
    }
    m_arc.add_set("x0", Set { nodes: x0_nodes, ..Set::default() }).unwrap();
    m_arc.add_set("x1", Set { nodes: x1_nodes.clone(), ..Set::default() }).unwrap();
    m_arc.add_boundary_condition("fix", BoundaryCondition::Displacement {
        target: Target::Set("x0".into()),
        values: [Some(0.0), Some(0.0), Some(0.0), None, None, None],
    }).unwrap();
    m_arc.add_load("pull", Load::Force {
        target: Target::Set("x1".into()),
        vector: [1000.0 / (x1_nodes.len() as f64), 0.0, 0.0],
        distribution: Default::default(),
    }).unwrap();
    let mut step = Step::new("Arc", Procedure::NonlinearStatic(NonlinearStatic {
        nonlinear_geometry: true,
        initial_increment: 0.5,
        max_increment: 0.5,
        max_increments: 10,
        arc_length: Some(ArcLength {
            constraint: ArcConstraint::Cylindrical,
            max_load_factor: 1.0,
            displacement_limit: None,
        }),
        ..NonlinearStatic::default()
    }));
    step.boundary_conditions.insert("fix".into());
    step.loads.insert("pull".into());
    m_arc.add_step(step, None).unwrap();

    let mut arc_increments = Vec::new();
    solve_nonlinear_with(
        &m_arc,
        None,
        &Limits::default(),
        NonlinearOptions {
            observer: Some(&mut |snap| {
                arc_increments.push((snap.increment(), snap.load_factor()));
                Ok(())
            }),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!arc_increments.is_empty());
    assert_eq!(arc_increments[0].0, 1);
    assert!(arc_increments[0].1 > 0.0);
}

#[test]
fn bm00i_twisted_beam_and_tri_shear_voigt_order() {
    // 1. Distinct tri-shear unit cube: tau_xy = 100, tau_xz = 200, tau_yz = 300 MPa
    let (e, nu) = (200_000.0, 0.25);
    let g = e / (2.0 * (1.0 + nu));
    let (g_xy, g_xz, g_yz) = (100.0 / g, 200.0 / g, 300.0 / g);
    let f_shear: Mat3 = [[1.0, g_xy, g_xz], [0.0, 1.0, g_yz], [0.0, 0.0, 1.0]];
    let mat = Material {
        elastic: Some(model::Elastic::Isotropic { young: e, poisson: nu }),
        ..Material::default()
    };
    let (m_shear, el_shear) = unit_cube_with_prescribed_f(&f_shear, mat, false);
    let mut gp_shear: Option<GaussPointData> = None;
    solve_nonlinear_with(
        &m_shear,
        None,
        &Limits::default(),
        NonlinearOptions {
            observer: Some(&mut |snap| {
                gp_shear = Some(snap.element_gauss_points(el_shear)?[0]);
                Ok(())
            }),
            ..Default::default()
        },
    )
    .unwrap();
    let s = gp_shear.unwrap().sigma;
    let tol_s = TOL_TRI_SHEAR * e;
    assert!(s[0].abs() < tol_s && s[1].abs() < tol_s && s[2].abs() < tol_s, "s={s:?}");
    assert!((s[3] - 100.0).abs() < tol_s, "tau_xy={}", s[3]);
    assert!((s[4] - 200.0).abs() < tol_s, "tau_xz={}", s[4]);
    assert!((s[5] - 300.0).abs() < tol_s, "tau_yz={}", s[5]);

    // 2. MacNeal & Harder (1985) 3D twisted beam (12 x 1.1 x 0.32, 90 deg twist, E=29e6, nu=0.22)
    let (l, b, t) = (12.0, 1.1, 0.32);
    let (nx, ny, nz) = (12, 2, 1);
    let mut m_tw = build_hex20_block(nx, ny, nz, l, b, t);
    // Shift y,z to [-b/2, b/2] x [-t/2, t/2] and twist by 90 deg * (x / L)
    let node_labels: Vec<u32> = m_tw.nodes().keys().copied().collect();
    for lbl in node_labels {
        let [x, y0, z0] = m_tw.node(lbl).unwrap().xyz;
        let yc = y0 - 0.5 * b;
        let zc = z0 - 0.5 * t;
        let theta = 0.5 * std::f64::consts::PI * (x / l);
        let y = yc * theta.cos() - zc * theta.sin();
        let z = yc * theta.sin() + zc * theta.cos();
        m_tw.set_node(lbl, [x, y, z]).unwrap();
    }
    m_tw.add_material("TwMat", Material {
        elastic: Some(model::Elastic::Isotropic { young: 29.0e6, poisson: 0.22 }),
        ..Material::default()
    }).unwrap();
    m_tw.add_section("solid", Section {
        set: "all".into(),
        material: "TwMat".into(),
        kind: SectionKind::Solid {},
        formulation: model::Formulation::default(),
        reference_point: None,
    }).unwrap();
    let mut root_nodes = Vec::new();
    let mut tip_nodes = Vec::new();
    for (&lbl, n) in m_tw.nodes() {
        if n.xyz[0].abs() < 1e-9 { root_nodes.push(lbl); }
        if (n.xyz[0] - l).abs() < 1e-9 { tip_nodes.push(lbl); }
    }
    m_tw.add_set("root", Set { nodes: root_nodes, ..Set::default() }).unwrap();
    m_tw.add_set("tip", Set { nodes: tip_nodes.clone(), ..Set::default() }).unwrap();
    m_tw.add_boundary_condition("clamp", BoundaryCondition::Displacement {
        target: Target::Set("root".into()),
        values: [Some(0.0), Some(0.0), Some(0.0), None, None, None],
    }).unwrap();
    m_tw.add_load("tip_y", Load::Force {
        target: Target::Set("tip".into()),
        vector: [0.0, 1.0, 0.0],
        distribution: Default::default(),
    }).unwrap();
    let mut step = Step::new("Twist", Procedure::NonlinearStatic(NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: 1.0,
        max_increments: 2,
        ..NonlinearStatic::default()
    }));
    step.boundary_conditions.insert("clamp".into());
    step.loads.insert("tip_y".into());
    m_tw.add_step(step, None).unwrap();

    let mut tip_uy_avg = 0.0;
    let mut gp_count = 0;
    solve_nonlinear_with(
        &m_tw,
        None,
        &Limits::default(),
        NonlinearOptions {
            observer: Some(&mut |snap| {
                let mut sum = 0.0;
                for &lbl in &tip_nodes {
                    sum += snap.node_displacement(lbl).unwrap()[1];
                }
                tip_uy_avg = sum / (tip_nodes.len() as f64);
                gp_count = snap.element_gauss_points(1)?.len();
                Ok(())
            }),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(gp_count, 27);
    assert!(relative_error(tip_uy_avg, 0.001754) < TOL_TWISTED_BEAM, "tip_uy={tip_uy_avg}");
}
