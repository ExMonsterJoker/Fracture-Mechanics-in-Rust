# FFS Level 3 (API 579-1 / ASME FFS-1 Part 9) — Gap Analysis: fieldcraft-WARP3D vs. WARP3D Port Requirements

## Document Control & Metadata

| Field | Detail / Reference |
| :--- | :--- |
| **Evaluated Rust Codebase** | [ExMonsterJoker/fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D) (initial Graphify audit: `develop` `57f8b98`; Phase 0 Stage 1 baseline: `develop` `eeea6683`; Stage 2 Layer 1A patches resolved on `feat/layer1a-fracture-patches` commit `326ec9a6`) |
| **Reference Fortran Codebase** | [ExMonsterJoker/warp3d](https://github.com/ExMonsterJoker/warp3d) (branch `master`, commit `25eaddd`, indexed via Graphify: 2,502 nodes, 3,591 edges) |
| **Target Port Repository** | `ExMonsterJoker/Fracture-Mechanics-in-Rust` |
| **Governing Standard** | [API 579-1/ASME FFS-1 2021](https://www.asme.org/getmedia/5726e673-eb65-456e-913d-3d0dce0359ff/asme-ffs-1_2021_toc.pdf) — Part 9: Assessment of Crack-Like Flaws (Level 3) |
| **Companion Specification** | [ffs_level3_warp3d_to_rust_spec.md](ffs_level3_warp3d_to_rust_spec.md) (`DOC-01`) |
| **Master Index** | [FFS Level 3 (WARP3D-to-Rust) — Master Documentation Index](https://docs.google.com/document/d/1ZEUryWA88cfXbj83hRr_BNXYvUcyCfBI-yM93WINJq4/edit?usp=drivesdk&ouid=117504010592185490993) *(external Google Doc; no local repository copy)* |
| **Scope Note** | Evaluates native Rust FEA capabilities on `fieldcraft-WARP3D` (`develop`) against the required WARP3D port scope; excludes the `warp3d/develop` external Fortran sidecar wrapper branch. |

---

## 1. Executive Summary

Performing API 579-1 / ASME FFS-1 Part 9 Level 3 Fitness-For-Service assessments requires coupling 3D nonlinear elastic-plastic finite element analysis (FEA) with pointwise 3D domain integrals, mixed-mode interaction integrals, and standard-compliant Failure Assessment Diagram (FAD) post-processing. This document inventories the capability gap between `fieldcraft-WARP3D` (`develop`, commit `57f8b98`) and `ExMonsterJoker/warp3d` (`master`, commit `25eaddd`); see [ffs_level3_warp3d_to_rust_spec.md](ffs_level3_warp3d_to_rust_spec.md) (`DOC-01`) for Non-Goals (§1.3), Alternatives Considered (§1.4), Risks & Limits (§1.5), Phased Roadmap (§5), and Software Verification Criteria (§6).

The target system is organized into three decoupled layers:

- **Layer 1A:** Reused 3D nonlinear FEA kernel (`fieldcraft-WARP3D`: `crates/fem`, `crates/solver`, `crates/model`, plus 3 surgical patches).
- **Layer 1B:** Stateless 3D fracture engine (`crates/fracture_engine`), consuming immutable Layer 1A snapshots to evaluate domain `J`-integrals and mechanical interaction integrals.
- **Layer 2:** Native Rust API 579-1 Part 9 Level 3 assessment engine (`crates/ffs_part9`).

A Graphify code-graph audit of [ExMonsterJoker/fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D) (`develop`, commit `57f8b98`) shows that most of the Layer 1A nonlinear 3D FEA solver foundation is implemented in native Rust (`crates/fem`, `crates/solver`, `crates/model`, `crates/mesh`). It provides Hex8/Hex20 elements, mixed pressure-displacement locking mitigation, small- and finite-strain J2 Mises plasticity with isothermal piecewise-linear hardening tables and consistent tangents, thermal strain loading, follower surface pressure loads, and a sparse Cholesky/LDLT Newton-Raphson solver with line search.

The porting gap from [ExMonsterJoker/warp3d](https://github.com/ExMonsterJoker/warp3d) consists of three areas:

1. **Three surgical extensions to the existing FEA kernel (`crates/fem` & `crates/solver`) — RESOLVED at `326ec9a6` (`feat/layer1a-fracture-patches`, Phase 0 verified at `Fracture-Mechanics-in-Rust` `d9df3d4`):** (1) Patch 1 (`3bfe1cbe`): reference-volume mechanical stress-work density `W_mech,0 = W_e,0 + W_p,0` (`plasticity::Return::plastic_work`, `elastoplastic::{HISTORY = 14, W_PLASTIC = 13, elastic_energy_small, elastic_energy_finite}`, `constitutive::MaterialModel::{plastic_work, elastic_energy_small, elastic_energy_finite}`, `finite::PointKinematics::j_theta`), (2) Patch 2 (`7d95f68b`): per-GP `initial::InitialFields`, nonlinear Step-0 self-equilibrating `initial_stress` + incompatible eigenstrain `ε^0` (`element.rs`, `hybrid.rs`, `elastoplastic.rs`, `constitutive.rs`, `finite.rs`, `solver::nonlinear::{NonlinearOptions, solve_nonlinear_with, History::step0}`), and (3) Patch 3 (`326ec9a6`): lazy, read-only `snapshot::{GaussPointData, pk1_stress, GaussPointSnapshot}` + `solver::nonlinear::StepObserver` on `solve_nonlinear_with`. (Ramberg-Osgood deformation plasticity, `mm02.f`, remains deferred out of core Layer 1A as an optional Phase 5 benchmark-only feature.)
2. **Net-new 3D Fracture Engine (`crates/fracture_engine`) — RESOLVED (Phase 1B, `5f03e3e`):** Ported the 11 WARP3D domain-integral and interaction-integral Fortran files (`mod_jintegral.f` and the 10 `di*` files `didriv.f` through `dicmj.f`) into the stateless four-submodule `crates/fracture_engine` (`snapshot/`, `frame/`, `domain/`, `interaction/`, plus `driver.rs`, `assemble.rs`, `result.rs`) with zero Layer 1A edits beyond `326ec9a6`, covering `q`-field expansion, crack-front frames, `J_mech`, `J_therm/init`, crack-face pressure `J_face`, Williams auxiliary fields, mixed-mode `K_I`/`K_II`/`K_III`, and 3D `T`-stress, verified across `BM-01a`–`BM-06b` with 0-ULP determinism.
3. **Net-new API 579-1 Part 9 Level 3 Engine (`crates/ffs_part9`, 0% present on `develop`):** Building Method A / B / C (Option 1 / 2 / 3) Failure Assessment Diagrams (FADs, with Method C using paired `(J_e, J_ep)` FEA sweeps), Annex 9G §9G.5 Direct Driving Force, Annex 9H `T`-stress constraint adjustments, structured JSON audit logging, and staged Phase 5 extensions (Method D `J-R` ductile tearing stability and non-Annex-9H `J-Q` triaxiality).

---

## 2. Subsystem-by-Subsystem Gap Matrix

**Status Key:**

* **READY**: Reusable as-is in native Rust.
* **PARTIAL**: Structural foundation exists, but requires targeted extensions.
* **MISSING**: Not present; must be ported from WARP3D Fortran or authored new in Rust.
* **DEFERRED**: Excluded from core Phase 0–4 deliverables; staged as an optional Phase 5 feature.
* **OUT OF SCOPE**: Excluded from `Fracture-Mechanics-in-Rust` per `DOC-01` §1.3 (Non-Goals).

### 2.1 Core 3D FEA Kernel & Nonlinear Solver (Layer 1A)

| Requirement | WARP3D Reference | fieldcraft-WARP3D (`develop`) | Status | Gap & Action Required |
| :--- | :--- | :--- | :--- | :--- |
| **3D Solid Elements (Hex8, Hex20) & Quadrature** | `src/dptstf.f`, `src/tanstf.f` | `crates/fem/src/shape.rs` (`hex8` L95, `hex20` L127); `crates/fem/src/quadrature.rs` (`Rule::Hex` L50, `gauss_legendre` L28) | **READY** | Reuse directly; standardize on 27-point `Rule::Hex(3)` for collapsed crack-tip Hex20 (`quadrature.rs` implements tensor-product rules `Rule::Hex(1..=4)` = 1, 8, 27, 64 points; no 14-point rule exists). |
| **Volumetric Locking Mitigation (B-bar / Mixed)** | [WARP3D Capabilities](http://www.warp3d.net/capabilities) B-bar | `crates/fem/src/hybrid.rs` (`hybrid_stiffness` L201, `PressureField` L93); `crates/fem/src/finite.rs` (`mixed_responses` L608, `hex8_hourglass` L427) | **READY** | Mixed pressure-displacement formulation serves the same anti-locking role as WARP3D B-bar; benchmark near-incompressible crack-tip parity against WARP3D. |
| **Small- & Finite-Strain Kinematics** | `src/rknstr.f` (`rknstr_sm_displ`, `rknstr_geonl`), `src/dielem_a.f` (`diqmp1`) | `crates/fem/src/finite.rs` (`Solid::finite_strain` L698, `Solid::nonlinear` L706, `geometric_stiffness` L749); `crates/fem/src/elastoplastic.rs` (`finite_isochoric` L122) | **READY** | FieldCraft uses multiplicative logarithmic finite-strain plasticity vs. WARP3D unrotated Cauchy; `fracture_engine` computes 1st Piola-Kirchhoff stress `P = det(F) · σ · F^{-T}` from `GaussPointSnapshot` `(F, σ)` per `DOC-01` §2.1. |
| **J2 Mises Incremental Plasticity & Segmental Curves** | `src/mm01.f` (`mm01_general`, `mm01_simple1`) | `crates/fem/src/plasticity.rs` (`J2` L80, `radial_return` L290, `tangent` L323, `table` L185); `crates/model/src/materials.rs` (`Hardening` L333, `HardeningPoint` L345) | **PARTIAL** | Isothermal piecewise-linear hardening tables (`Flow::Table`), linear kinematic hardening, and consistent tangents are ready; however, `Flow::Table` and `Elastic` lack temperature-dependent `E(T)`, `ν(T)`, and `σ_y(T)` (only `Flow::JohnsonCook` reads temperature). Scope Layer 1A reuse to isothermal curves or specify how temperature-dependent elastic-plastic interpolation (`DOC-01` §2.3) will be handled. |
| **Gauss-Point Stress-Work Density `W_mech,0 = W_e,0 + W_p,0`** | `src/rstgp1.f` (`rstgp1_b` L5142: `internal_energy`, `plastic_work`) | `crates/fem/src/plasticity.rs` (`Return::plastic_work`, `table_integral`); `crates/fem/src/elastoplastic.rs` (`HISTORY = 14`, `W_PLASTIC = 13`, `elastic_energy_small`, `elastic_energy_finite`); `crates/fem/src/constitutive.rs` (`MaterialModel::{plastic_work, elastic_energy_small, elastic_energy_finite}`); `crates/fem/src/finite.rs` (`PointKinematics::j_theta`) | **READY** *(Resolved at `326ec9a6`, Patch 1 `3bfe1cbe`)* | Persists cumulative reference-volume plastic work `W_p,0` per `dV_0` (scaled by `J_θ` under finite-strain thermal expansion) paired with closed-form `W_e,0`; verified by `BM-00g`. |
| **Ramberg-Osgood Deformation Plasticity** | `src/mm02.f` (`mm02`, `mm02es`, `cnst2`) | None (0 matches in `crates/fem` or `crates/model`) | **DEFERRED** | Optional Phase 5 feature-flagged benchmark extension (outside the 3 core Layer 1A patches) for path-independent `J` and EPRI / Method C (Option 3) validation. |
| **Thermal Strain & Temperature Fields** | `src/gatemps.f`, `src/gp_temp_eps.f` | `crates/fem/src/element.rs` (`ThermalStrain`, `thermal_load`, `Solid::linear_snapshot`); `crates/fem/src/finite.rs` (`Temperature`, `Heat`, `PointKinematics::eps_thermal`, `Solid::nonlinear_snapshot`); `crates/fem/src/snapshot.rs` (`GaussPointData::eps_thermal`); `crates/solver/src/system.rs` (`add_thermal_loads`) | **READY** *(Resolved at `326ec9a6`, Patch 3)* | Thermal strain works in linear and nonlinear `Solid::kinematics()`, and engineering `ε^th` is exposed read-only via `GaussPointData::eps_thermal` for `∂ε^th/∂X_1`. |
| **Initial / Weld Residual Stress (`σ^0_ij`) & Incompatible Eigenstrain (`ε^0`)** | `src/inicon.f`, `src/incomp.f` (`initial_sig_user_routine`) | `crates/fem/src/initial.rs` (`InitialFields`, `split_dev_hydro`, `check_point_field`); `crates/fem/src/element.rs` & `hybrid.rs` (`Solid::{initial_stress_load_points, stresses_from_points}`, `PressureField::{stress_with_initial, volumetric_strain_and_p0}`); `crates/fem/src/elastoplastic.rs` (`small_with_initial`, `volumetric_with_initial`, `seed_finite_isotropic`); `crates/fem/src/constitutive.rs` & `finite.rs` (`response_with_initial`, `volumetric_with_initial`, `small_strain_with_initial`, `Solid::{nonlinear_with_initial, nonlinear_stresses_with_initial}`); `crates/solver/src/{system.rs,nonlinear.rs,lib.rs}` (`NonlinearOptions`, `solve_nonlinear_with`, `History::step0`, uncancelled `Evaluation::elem_inf_scale`) | **READY** *(Resolved at `326ec9a6`, Patch 2 `7d95f68b`)* | Wired across linear-elastic (`nlgeom = false`), `Formulation::Hybrid`, `StVenantKirchhoff` (`F S^0 F^T` + `S^0 : E_GL`), and finite-strain isotropic J2 Step-0 self-equilibration; read-only `ε^0` passed unmodified to `GaussPointData::eps_initial`; verified by `BM-00h`. |
| **Read-Only Gauss-Point Snapshot Trait (`GaussPointSnapshot`)** | N/A (WARP3D uses mutable `mod_jintegral.f`) | `crates/fem/src/snapshot.rs` (`GaussPointData`, `GaussPointData::w_mech_0`, `pk1_stress`, `GaussPointSnapshot`); `crates/fem/src/{finite.rs,element.rs}` (`Solid::{nonlinear_snapshot, linear_snapshot}`); `crates/solver/src/{system.rs,lib.rs,nonlinear.rs}` (`Kernel::{nonlinear_snapshot, linear_snapshot}`, `Error::Fem`, `StepObserver`, `NonlinearOptions::observer`, `SolverSnapshot`, `solve_nonlinear_with`) | **READY** *(Resolved at `326ec9a6`, Patch 3 `326ec9a6`)* | Lazy, zero-full-mesh-allocation read-only post-processing boundary firing at Step 0, load-control, and `arc_length` commits; computes deterministic non-symmetric PK1 `P = det(F) · σ · F^{-T}`; verified by `BM-00i`. |
| **Surface Pressure & Follower Loads** | `src/elem_load_b.f`, `src/elem_load_c.f` | `crates/fem/src/face.rs` (`pressure` L20, `follower_pressure` L33) | **READY** | Global boundary and follower pressure loads are ready; still need crack-face traction surface integration inside `fracture_engine`. |
| **Nonlinear Newton-Raphson & Sparse Direct Solver** | `src/drive_assemble_solve.f`, `src/cvtest.f`, `src/chk_stp_reduce.f` | `crates/solver/src/nonlinear.rs` (`Run` L670, `increment` L910, `line_search` L1075, `CriticalPoint` L212); `crates/solver/src/cholesky.rs` & `ldlt.rs` | **READY** | Native Rust sparse LDLT/Cholesky + Newton-Raphson with line search and critical-point detection. |

---

### 2.2 3D Fracture Mechanics Engine (Layer 1B — Domain & Interaction Integrals)

| Requirement | WARP3D Reference | fieldcraft-WARP3D (`develop`) | Status | Gap & Action Required |
| :--- | :--- | :--- | :--- | :--- |
| **Master Domain Driver, Crack-Front Topology & Node Sets** | `src/mod_jintegral.f`, `src/didriv.f`, `src/distup.f` | `crates/fracture_engine/src/{driver.rs, snapshot/context.rs, frame/front.rs}` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported stateless `PreparedDomain`, `FractureContext`, crack-front ordering, segment connectivity, and symmetry flags. |
| **Topological Ring Expansion & `q`-Field** | `src/diexp4.f` (`diexp4`, `diexp13`), `src/difrar.f` (`di_front_q_area`) | `crates/fracture_engine/src/{domain/rings.rs, domain/q_field.rs, frame/front_area.rs}` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported element-ring BFS expansion (`ring = 1..=N+1`) and 1D front integration `A_q = ∫ q(s) ds`. |
| **Local Crack-Front Frame & Curvature** | `src/dimrot.f`, `src/di1dsf.f` (`di_calc_curvature`, `di_calc_e33`) | `crates/fracture_engine/src/frame/{triad.rs, curvature.rs}` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported orthonormal triad `(X_1, X_2, X_3)`, circle/spline curvature fit for semi-elliptical 3D cracks, and `ε_33` extraction. |
| **Nodal Extrapolation of `W`, `ε^th`, `ε^0`** | `src/di1dsf.f` (`di_node_vals`, `di_extrap_to_nodes`) | `crates/fracture_engine/src/domain/extrap.rs` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported `20x27` Hex20 serendipity least-squares and `8x8` Hex8 halo extrapolation for `∂W/∂X_1`, `∂ε^th/∂X_1`, `∂ε^0/∂X_1`. |
| **3D Domain `J`-Integral Integrand** | `src/dielem_a.f` (`dielem_get_j_i_ingredients_for_point`, `digrad`) | `crates/fracture_engine/src/domain/j_integral.rs` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported mechanical (`J_mech`), finite-strain PK1 `V_0`, and thermal/residual (`J_therm/init`, `J6`, `J7+J8`) volume integrands. |
| **Crack-Face Pressure Surface Term (`J_face`)** | `src/dielem_c.f` (`dielwf`, `dielrl`, `di_reorder_nodes`) | `crates/fracture_engine/src/domain/face_j.rs` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported explicit `(elem_label, face_idx)` 4×4 Gauss surface traction integration `-∫ t_j (∂u_j/∂X_1) q dA`. |
| **Interaction Integrals (`K_I`, `K_II`, `K_III`, `T`-Stress)** | `src/dielem_b.f` (`di_calc_distance`, `di_calc_aux_fields_k`), `src/dicmj.f` | `crates/fracture_engine/src/interaction/{polar.rs, aux_fields.rs, face_i.rs, m_integral.rs}`, `assemble.rs` (`5f03e3e`) | **RESOLVED (Phase 1B)** | Ported polar `(r, θ)` projection, Williams Mode I/II/III & point-force `T`-stress auxiliary fields, and mechanical-only guard. |
| **Focused Crack-Tube Hex20 Mesher** | External / `old_code/mesh_generators/*` | `crates/mesh/src/hex/mod.rs` and `crates/mesh/src/octree/mod.rs` (general sweep/mapped/octree hex meshing only) | **OUT OF SCOPE** | Excluded from port scope per `DOC-01` §1.3 (Non-Goals). `fracture_engine` consumes pre-meshed Hex8/Hex20 models and crack-front node sets via `fieldcraft-model` / `GaussPointSnapshot`; benchmark geometries are provided as static external test fixtures. |

---

### 2.3 API 579-1 Part 9 Level 3 FAD & Verification Layer (Layer 2)

| Requirement | WARP3D Reference | fieldcraft-WARP3D (`develop`) | Status | Gap & Action Required |
| :--- | :--- | :--- | :--- | :--- |
| **Method A / B / C (Option 1 / 2 / 3) FAD Builder** | N/A (not in WARP3D) | None on `develop` | **MISSING** | Implement Core Phase 4 `ffs_part9::fad` including `K_J = √(J_ep · E')`, `L_r^P = σ_ref^P / σ_ys`, Eq. 9G.4 0.2% offset normalization, `Φ` (Table 9.3), and `f_3(L_r^P) = √(J_e / J_ep)`. |
| **Direct Driving Force (Annex 9G §9G.5) & JSON Audit Trail** | N/A (not in WARP3D) | None on `develop` | **MISSING** | Implement Core Phase 4 non-proportional/chronological residual + thermal + mechanical load-history evaluation (`K_J ≤ K_mat` + collapse check) and `serde_json` audit logging. |
| **Annex 9H Constraint Adjustments (`T`-Stress / `ΔT_0`)** | N/A (not in WARP3D) | None on `develop` | **MISSING** | Implement Core Phase 4 `T_11` Master Curve toughness shift (`ΔT_0`); Annex 9H uses `T`-stress only, not `Q`. |
| **Method D (`J-R` Ductile Tearing) & Non-Annex-9H `J-Q` Module** | N/A (not in WARP3D) | None on `develop` | **MISSING** | Staged Phase 5 extensions: `J_app` vs. `J-R` tangency checks (Method D) and separate `Q`-parameter triaxiality module. |
| **WARP3D Golden Benchmark Regression Suite** | `verification/run_J_tests.py` | `crates/fracture_engine/tests/` + `test/fixtures/warp3d_golden/` (`43` goldens, `179,806 B`, `5f03e3e`) | **RESOLVED (Phase 1B)** | Automated 3-tier CI & `vv_report` regression suite validating `J`, `K_I`/`K_II`/`K_III`, and `T_11` parity against WARP3D (`< 0.5%` elastic, `< 1.5%` EPFM) plus `< 1.0%` ring `2..N` path independence (`DOC-01` §6). |

---

## 3. Strategic Porting Recommendation

Because `fieldcraft-WARP3D` (`develop`) has an existing native Rust FEA core (`crates/fem` + `crates/solver`, subject to Phase 0 `layer1a_reuse_gate` verification), do not re-implement the core FEA solver from WARP3D Fortran in `ExMonsterJoker/Fracture-Mechanics-in-Rust`. Instead:

1. **Depend on FieldCraft's `crates/fem`, `crates/solver`, and `crates/model`** via Cargo workspace dependencies as the Layer 1A solid mechanics engine.
2. **Apply 3 targeted patches to Layer 1A (completed & verified at `326ec9a6` on `feat/layer1a-fracture-patches`):**
   * Patch 1 (`3bfe1cbe`): Persist reference-volume `W_p,0` (`HISTORY = 14`, `W_PLASTIC = 13`) and compute closed-form `W_e,0` (`MaterialModel::{plastic_work, elastic_energy_small, elastic_energy_finite}`).
   * Patch 2 (`7d95f68b`): Wire per-GP `initial::InitialFields` (`σ^0`, `ε^0`) and Step-0 self-equilibration (`History::step0`, uncancelled `Evaluation::elem_inf_scale`) into `solve_nonlinear_with`.
   * Patch 3 (`326ec9a6`): Expose converged Gauss-point `(F, σ, W_e,0, W_p,0, ε̄_p, ε^th, ε^0, u)` and `pk1_stress` via `snapshot::GaussPointSnapshot` and `StepObserver` on `solve_nonlinear_with`.
3. **Restrict WARP3D Fortran porting** to the 11 domain/interaction integral files (`crates/fracture_engine`) alongside the 3 Layer 1A patches, and author the API 579-1 Part 9 Level 3 crate (`crates/ffs_part9`) natively in Rust.

See [ffs_level3_warp3d_to_rust_spec.md](ffs_level3_warp3d_to_rust_spec.md) (`DOC-01`) for Alternatives Considered (§1.4), Risks & Limits (§1.5), and Phased Build/Test Checkpoints (§5). Exact `.rs` file paths, trait/struct signatures, and numerical integration contracts are authored in per-module `/plan` documents prior to implementation.

---

## 4. Independent Benchmark Verification Overview

To ensure that both reused native solver components in `fieldcraft-WARP3D` (mixed pressure-displacement `hybrid.rs` and multiplicative finite-strain `elastoplastic.rs`) and newly ported WARP3D domain-integral modules meet API 579-1 Part 9 Level 3 accuracy standards, every gap-analysis subsystem is mapped to independent peer-reviewed journal and handbook benchmarks. For full test geometries, mesh matrices, pass tolerances, and the 3-tier CI workflow, see [benchmark_verification_plan_doc06.md](benchmark_verification_plan_doc06.md) (`DOC-06`).

| Test ID | Subsystem Validated | Primary Published Benchmark |
| :--- | :--- | :--- |
| **BM-00a–00i** | Phase 0 Layer 1A Reuse Gate (`layer1a_reuse_gate`: Hex8/Hex20, `hybrid.rs`, `elastoplastic.rs`, thermal/follower loads, solver memory, and Patches 1–3) — **PASSED** (`d9df3d4` / Layer 1A `326ec9a6`) | `DOC-01` §1.3 & §5 Phase 0 prerequisite gate (`DOC-06`) |
| **BM-01** | Native Hex20 + Ported 3D Linear-Elastic Domain `J` | [Raju & Newman (1979)](https://www.semanticscholar.org/paper/An-empirical-stress-intensity-factor-equation-for-Newman-Raju/2a8018b525ecebaff9f1201e96e47d74c1de75bf) — Semi-elliptical surface cracks in plates |
| **BM-02** | Ported Mixed-Mode Interaction Integrals (`K_I`, `K_II`, `K_III`) | [Walters, Paulino & Dodds (ASCE JEM 2006)](https://ascelibrary.org/doi/10.1061/%28ASCE%290733-9399%282006%29132%3A1%281%29) — 3D curved and inclined cracks |
| **BM-03** | Native `face.rs` + Ported 3D `T`-Stress & Crack-Face Pressure | [Nakamura & Parks (1992)](https://scispace.com/papers/determination-of-elastic-t-stress-along-three-dimensional-2cyo9ydi4w) & [Lewis & Wang (2008)](https://www.researchgate.net/publication/245199646_The_T-stress_solutions_for_through-wall_circumferential_cracks_in_cylinders_subjected_to_general_loading_conditions) |
| **BM-04** | Native Thermal Loads + Ported Thermal Domain `J` | [Shih, Moran & Nakamura (1986)](https://www.semanticscholar.org/paper/Energy-release-rate-along-a-three-dimensional-crack-Shih-Moran/1e47174e6720aa393c7877fcbfece9e5d6812770) — Thermally stressed 3D crack |
| **BM-05** | Patched Nonlinear Initial Stress + Ported Residual/Face `J` | [Gadallah, Osawa & Tanaka (2017)](https://www.scribd.com/document/725764538/Evaluation-of-stress-intensity-factor-for-a-surface-cracked-butt-welded-joint-based-on-real-welding-residual-stress) — Butt-welded surface crack |
| **BM-06** | Native `hybrid.rs`/`elastoplastic.rs` + Patched `W` + Method C (Option 3) FAD | [EPRI NP-1931 (1981)](https://www.osti.gov/biblio/6068291), [Quest EPFM Handbook (2023)](https://www.questintegrity.com/wp-content/uploads/2023/07/Development-of-a-New-EPRI-Elastic-Plastic-Fracture-Mechanics-Handbook.pdf) & [NUREG/CR-6317](https://inis.iaea.org/records/5b3vm-53337/files/28000241.pdf?download=1) |
