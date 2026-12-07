//! BM-00f: Sparse Direct Solver (`cholesky`, `ldlt`) & Release Memory Profiling
//! Targets: `solver::cholesky::Factor`, `solver::ldlt::LdltFactor`, `solver::solve_nonlinear`

use crate::common::*;

fn build_tridiagonal_csr(n: usize, diag: f64, off: f64) -> solver::sparse::Csr {
    let mut ptr = Vec::with_capacity(n + 1);
    let mut idx = Vec::new();
    let mut val = Vec::new();
    ptr.push(0);
    for i in 0..n {
        if i > 0 {
            idx.push(i - 1);
            val.push(off);
        }
        idx.push(i);
        val.push(diag);
        if i + 1 < n {
            idx.push(i + 1);
            val.push(off);
        }
        ptr.push(idx.len());
    }
    solver::sparse::Csr { n, ptr, idx, val }
}

fn csr_matvec(a: &solver::sparse::Csr, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0_f64; a.n];
    for (i, yi) in y.iter_mut().enumerate() {
        let (cols, vals) = a.row(i);
        let mut sum = 0.0_f64;
        for (&c, &v) in cols.iter().zip(vals.iter()) {
            sum += v * x[c];
        }
        *yi = sum;
    }
    y
}

#[test]
fn bm00f_tier1_sparse_direct_cholesky_and_ldlt() {
    let n = 1000_usize;
    let f: Vec<f64> = (0..n).map(|i| ((i as f64) * 0.13).sin() + 1.0).collect();

    // 1. SPD tridiagonal system (eigenvalues: 4 - 2*cos(k*pi/(n+1)) > 2)
    let a_spd = build_tridiagonal_csr(n, 4.0, -1.0);
    let upper_spd = solver::cholesky::UpperColumns::from_symmetric(&a_spd);
    let chol = solver::cholesky::Factor::new(&upper_spd, 100_000).unwrap();
    let mut x_spd = f.clone();
    chol.solve(&mut x_spd).unwrap();
    let res_spd = relative_residual(&csr_matvec(&a_spd, &x_spd), &f);
    assert!(res_spd < TOL_LINEAR_SOLVE_RES, "cholesky res={res_spd}");

    // 2. Indefinite shifted system: diag = -1.1 -> eigenvalues -1.1 - 2*cos(k*pi/(n+1)) (all nonzero)
    let a_ind = build_tridiagonal_csr(n, -1.1, -1.0);
    let upper_ind = solver::cholesky::UpperColumns::from_symmetric(&a_ind);
    let ldlt = solver::ldlt::LdltFactor::new(&upper_ind, 100_000).unwrap();
    let mut x_ind = f.clone();
    ldlt.solve(&mut x_ind).unwrap();
    let res_ind = relative_residual(&csr_matvec(&a_ind, &x_ind), &f);
    assert!(res_ind < TOL_LINEAR_SOLVE_RES, "ldlt res={res_ind}");
    let inertia = ldlt.inertia();
    let expected_neg = (1..=n)
        .filter(|&k| -1.1 - 2.0 * ((k as f64) * std::f64::consts::PI / ((n + 1) as f64)).cos() < 0.0)
        .count();
    assert_eq!(inertia.negative, expected_neg, "inertia={inertia:?}");
}

#[test]
#[ignore = "Run in --release mode for 50k & 100k DOF wall-clock & Linux VmHWM profiling"]
fn bm00f_release_50k_and_100k_dof_profile() {
    let run_case = |nx: usize, ny: usize, nz: usize, rss_cap: u64, label: &str| {
        let start = std::time::Instant::now();
        let mut m = build_hex20_block(nx, ny, nz, 100.0, 20.0, 20.0);
        m.add_material(
            "j2",
            model::Material {
                elastic: Some(model::Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }),
                plastic: Some(model::Plastic::Bilinear {
                    yield_stress: 250.0,
                    hardening_modulus: 2000.0,
                    hardening: model::Hardening::Isotropic,
                }),
                ..model::Material::default()
            },
        )
        .unwrap();
        m.add_section(
            "solid",
            model::Section {
                set: "all".into(),
                material: "j2".into(),
                kind: model::SectionKind::Solid {},
                formulation: model::Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();

        let (mut x0, mut x1, mut y0, mut z0) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (&lbl, node) in m.nodes() {
            if node.xyz[0].abs() < 1e-12 { x0.push(lbl); }
            if (node.xyz[0] - 100.0).abs() < 1e-12 { x1.push(lbl); }
            if node.xyz[1].abs() < 1e-12 { y0.push(lbl); }
            if node.xyz[2].abs() < 1e-12 { z0.push(lbl); }
        }
        m.add_set("x0", model::Set { nodes: x0, ..model::Set::default() }).unwrap();
        m.add_set("x1", model::Set { nodes: x1, ..model::Set::default() }).unwrap();
        m.add_set("y0", model::Set { nodes: y0, ..model::Set::default() }).unwrap();
        m.add_set("z0", model::Set { nodes: z0, ..model::Set::default() }).unwrap();
        let step = model::NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: 0.1,
            min_increment: 0.05,
            max_increment: 0.1,
            max_increments: 20,
            max_iterations: 15,
            ..model::NonlinearStatic::default()
        };
        m.add_step(model::Step::new("Step", model::Procedure::NonlinearStatic(step)), None).unwrap();
        for (name, vals) in [
            ("x0", [Some(0.0), None, None, None, None, None]),
            ("y0", [None, Some(0.0), None, None, None, None]),
            ("z0", [None, None, Some(0.0), None, None, None]),
            ("x1", [Some(0.3), None, None, None, None, None]),
        ] {
            m.add_boundary_condition(
                name,
                model::BoundaryCondition::Displacement {
                    target: model::Target::Set(name.into()),
                    values: vals,
                },
            )
            .unwrap();
            m.set_boundary_condition_active("Step", name, true).unwrap();
        }

        let limits = solver::Limits {
            max_dofs: 200_000,
            max_factor_entries: 100_000_000,
            ..solver::Limits::default()
        };
        let res = solver::solve_nonlinear(&m, Some("Step"), &limits).unwrap();
        let hist = res.nonlinear.as_ref().expect("nonlinear history");
        let rss = current_rss_bytes();
        println!(
            "BM-00f {label}: dofs={}, elapsed={:?}, VmHWM={:.2} GiB",
            res.stats.dofs,
            start.elapsed(),
            rss as f64 / (1024.0 * 1024.0 * 1024.0)
        );
        for inc in &hist.increments {
            let force_res: Vec<f64> = inc.iterations.iter().map(|it| it.force).collect();
            println!(
                "  inc {} (lambda={:.3}, iters={}): force_res={force_res:?}",
                inc.number,
                inc.load_factor,
                inc.iterations.len()
            );
        }
        for inc in &hist.increments {
            assert!(
                inc.iterations.len() <= MAX_NR_ITERS_PER_STEP,
                "{label}: inc {} took {} > {MAX_NR_ITERS_PER_STEP} iters",
                inc.number,
                inc.iterations.len()
            );
            if inc.iterations.len() >= 3 {
                let r_prev = inc.iterations[inc.iterations.len() - 2].force;
                let r_last = inc.iterations[inc.iterations.len() - 1].force;
                assert!(
                    r_last < r_prev * 0.05 + 1e-12,
                    "{label}: inc {} lacked quadratic NR decay (prev={r_prev}, last={r_last})",
                    inc.number
                );
            }
        }
        assert!(rss <= rss_cap, "{label}: VmHWM {rss} > cap {rss_cap}");
    };

    // 50k DOF (~52k DOFs: 30x12x8 Hex20) checked BEFORE 100k DOF so VmHWM is unpolluted
    run_case(30, 12, 8, MAX_RSS_50K_BYTES, "50k_DOF");
    // 100k DOF (~102k DOFs: 40x14x10 Hex20)
    run_case(40, 14, 10, MAX_RSS_100K_BYTES, "100k_DOF");
}
