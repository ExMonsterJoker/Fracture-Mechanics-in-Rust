# Phase 1B Stateless 3D Fracture Engine (`crates/fracture_engine`)

*   **Author:** ExMonsterJoker
*   **Status:** Implemented & Verified (Phase 1B Complete)
*   **Date:** 2026-12-05

--------------------------------------------------------------------------------

## Overview

`crates/fracture_engine` is the Layer 1B stateless, headless 3D fracture post-processor in `Fracture-Mechanics-in-Rust`. It ports WARP3D 18.5.0's 11 domain-integral and interaction-integral modules (`mod_jintegral.f` and the 10 `di*.f` files `didriv.f` through `dicmj.f`) into an acyclic four-submodule layout (`snapshot/`, `frame/`, `domain/`, `interaction/`) plus a root orchestration facade (`driver.rs`, `assemble.rs`, `result.rs`, `lib.rs`) matching [DOC-01](../Doc01_ffs_level3_warp3d_to_rust_spec.md) §5.

The crate consumes converged finite-element fields from Layer 1A (`fieldcraft-WARP3D`, pinned commit `326ec9a6`, verified by the Phase 0 reuse gate in [phase0_layer1a_reuse_gate.md](./phase0_layer1a_reuse_gate.md)) exclusively through the read-only `fem::snapshot::GaussPointSnapshot` trait with zero further edits to Layer 1A. For each converged load step, it outputs a versioned, deterministic `FractureStepResult` containing per-station, per-ring domain $J$-integrals, mechanical interaction integrals ($K_I, K_{II}, K_{III}, T_{11}, T_{33}$), ring-spread diagnostics, and physical-guard outcomes for downstream consumption by Layer 2 (`crates/ffs_part9` API 579-1 / ASME FFS-1 Part 9 Level 3).

## The Problem

Phase 0 (`BM-00a`–`BM-00i`) established verified Layer 1A continuum outputs ($F$, $\sigma$, $W_{e,0}$, $W_{p,0}$, $\bar{\varepsilon}_p$, $\varepsilon^{\text{th}}$, $\varepsilon^0$, $u$, and `pk1_stress`), but Layer 1A contains no fracture post-processing. Porting WARP3D's `di*.f` routines naively into Rust creates six concrete failure modes:

1.  **Global mutable state and per-step recomputation:** WARP3D's `mod_jintegral.f` stores domain tables, front geometry, and ring arrays in mutable global state, while recalculating topology, triads, and Gauss-point queries on every evaluation causes 40× redundant setup on multi-step elastic-plastic runs (`BM-06a`) and 100×–300× redundant `element_gauss_points` evaluations across overlapping rings and stations.
2.  **Residual-stress formulation mismatch at pinned `326ec9a6`:** In Layer 1A at `326ec9a6`, `InitialFields::eigenstrain` is read-only metadata (`gp.eps_initial == [0.0; 6]` on `InitialFields::stress`-only runs, and `stress: None` does not execute Step 0), while `GaussPointData` exposes scalar `plastic_strain: f64` rather than a 6-component plastic strain tensor $\varepsilon^p_{ij}$. Mixing Step-0 `w_plastic_0` subtraction with explicit `gp.eps_initial` gradients double-counts residual terms and breaks path independence on Step-0 yielding and non-proportional load histories (`BM-05`, `BM-05b`).
3.  **Crack-face loading gaps and WARP3D `dielwf` corner-element defects:** `fieldcraft-model@326ec9a6` has no `Load::Hydrostatic`, rejects zero-vector nodal forces in `Load::Force::validate()`, caps step load items at `MAX_STEP_ITEMS = 10_000`, and supports per-load schedules (`NonlinearStatic::load_paths`) independent of `snap.load_factor()`. Porting WARP3D's `dielwf` nodal-force face detector also inherits its multi-loaded-face bug on elements sharing bore pressure and crack-face pressure (`BM-06b`) and requires element nodal force vectors absent from `GaussPointSnapshot`.
4.  **Under-order Hex20 extrapolation in Layer 1A:** `fem::element::extrapolation` at `326ec9a6` is trilinear-only. Using it on 27-point `Rule::Hex(3)` quadratic Hex20 elements fails the `< 1e-11` quadratic spatial-derivative code-verification gate (`BM-01a`) for $\partial W/\partial X_1$, $\partial \varepsilon^{\text{th}}/\partial X_1$, and $\partial \varepsilon^0/\partial X_1$.
5.  **Silent physical-domain violations:** Evaluating linear-elastic interaction integrals over active plasticity, thermal strain, initial stress, or inhomogeneous elastic moduli silently produces invalid $K$ and $T$-stress values. Similarly, running finite-strain kinematics with unsupported crack-face tractions, thermal/eigenstrain terms, or `InitialStateJ7J8` small-strain total-strain gradients would silently compute wrong integrals if not rejected upfront.
6.  **Fixture provenance and golden-seed conflicts:** WARP3D's `verification/test54` and `test61` are functionally graded material (`e 'fgm'`) decks that conflict with homogeneous-domain guards, while committing uncompressed 3-grid Hex20 benchmark meshes risks 100–300+ MiB of Git bloat.

## Goals

*   **Complete Stateless Port of WARP3D's 11 Fracture Modules:** Port `mod_jintegral.f` and `didriv.f`–`dicmj.f` into `crates/fracture_engine` (`snapshot/`, `frame/`, `domain/`, `interaction/`, plus root `driver.rs`, `assemble.rs`, `result.rs`, `lib.rs`) with zero edits to `fieldcraft-WARP3D` (`326ec9a6`), zero mutable global state, and `solver` kept in `[dev-dependencies]`.
*   **Maximum Layer 1A Primitive Reuse:** Reuse `model::ElementKind::faces`, `model::nodal::face_points`, `fem::shape`, `fem::quadrature`, `fem::rotation`, `fem::frame`, and `fem::snapshot::pk1_stress` directly, keeping `&dyn fem::snapshot::GaussPointSnapshot` as the sole trait object and reading uniform `model::Load::Pressure`/`Load::Traction` natively via `FieldCraftContext`.
*   **Eliminate Redundant Setup & Query Overhead:** Precompute rings `1..=N+1`, local triads, curvature, `q`-fields, `A_q`, and `L603`-ordered crack faces (face nodes reordered so the crack-front edge lies at $\eta = -1$) once in an immutable `PreparedDomain`, and evaluate each unique element's Gauss points at most once per step into an ephemeral, sorted `DomainSubsetCache`.
*   **Sound Residual-Stress, Crack-Face & Hex20 Numerics:** Enforce mutually exclusive `ResidualFormulation::{InitialStateJ7J8, EigenstrainGradient}`, isolate spatially varying polynomial crack-face pressures behind a single-source `FaceTractionField` + 4×4 Gauss `apply_consistent_face_tractions` helper returning a `CrackFaceTractionSet` token, integrate `J_face`/`I_face` with explicit `(elem_label, face_idx)` lists and Duffy singularity mapping, and precompute a static $20 \times 27$ Hex20 serendipity least-squares extrapolation matrix alongside the $8 \times 8$ trilinear inverse.
*   **Strict Physical Guards, Safety Lints & Deterministic Output:** Enforce `MechanicalOnlyViolation`, `CombinedFaceTractionAndThermal`, `InhomogeneousElasticDomain`, and `UnsupportedFiniteStrainCombination` (including rejecting `FiniteStrain` + `InitialStateJ7J8`), enforce `#![forbid(unsafe_code)]`, `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]` in library code, and clean `cargo clippy --all-targets -- -D warnings`, guarantee `0` ULP same-architecture repeatability via `BTreeMap`/sorted-`Vec` reductions, and emit versioned single-step `FractureStepResult` DTOs for Layer 2 (`crates/ffs_part9`).
*   **Full Phase 1B Verification & Provenance:** Pass all 10 consolidated Phase 1B gates (12 test IDs: `BM-01a`–`BM-06b`) in [DOC-06 Rev 4](../benchmark_verification_plan_doc06.md) Table 2.2 without loosening any tolerance, including 3-grid GCI (`BM-01`, `BM-06`), 3-mesh $p_{\text{obs}}$ (`BM-01a`, `BM-01b`), homogeneous WARP3D golden JSON parity (`test63`, `test87`, `test18`, `test50`, `run_J_tests.py` `testA`–`testR`), and compressed `.json.gz` static meshes (`<= 25 MiB` total with SHA-256 manifest).
*   **Workspace & Documentation Synchronization:** Centralize `rev = "326ec9a6"`, `edition = "2024"`, and `rust-version = "1.95"` under `[workspace.dependencies]` / `[workspace.package]` in [Cargo.toml](../../Cargo.toml), refine [phase1b_implementation_plan.md](../Implementation%20Plan/phase1b_implementation_plan.md) to match this design, sync stale doc pointers in [DOC-01](../Doc01_ffs_level3_warp3d_to_rust_spec.md) §3.2/§5, [DOC-02](../gap_analysis_doc02.md), and [AGENTS.md](../../AGENTS.md), and retire `.github/workflows/phase0_ci.yml` when `.github/workflows/ci-tier1.yml` lands.

## Non-Goals

*   Modifying `fieldcraft-WARP3D` (`326ec9a6`), `crates/model`, or `solver::solve_static` (1-step linear-elastic LEFM runs route through `solve_nonlinear_with` with `nlgeom = false`).
*   Building or embedding a 3D crack-tube mesh generator inside `Fracture-Mechanics-in-Rust` (only minimal procedural straight-mesh builders for unit/code-verification tests live under `tests/common/`).
*   Porting unused WARP3D `di*.f` features: `one_point_rule`, dynamic inertia terms, functionally graded materials (`e 'fgm'`), anisotropic thermal expansion coefficients, segmental temperature-dependent curves, killed/deleted elements, 9/12/15-node transition bricks, MPI/OpenMP parallelism, or `dielwf` nodal-force face guessing.
*   Supporting `KinematicsMode::FiniteStrain` combined with crack-face tractions, thermal/eigenstrain gradients, `ResidualFormulation::InitialStateJ7J8`, or interaction integrals (`BM-06b` runs under small strain; `BM-06a` runs mechanical-only finite strain).
*   Implementing Layer 2 API 579-1 / ASME FFS-1 Part 9 Level 3 Option 1/2/3 (Method A/B/C) FAD, §9G.5 Direct Driving Force, and Annex 9H $T$-stress constraint (Phase 4), or Method D ductile tearing stability and non-Annex-9H $J$–$Q$ triaxiality (Phase 5).

## Open Questions

None. All brainstorm blockers and Phase 1B implementation decisions are resolved:
*   **Finite-strain + `InitialStateJ7J8`:** Rejected statically in `PreparedDomain::new` and at runtime via `UnsupportedFiniteStrainCombination`.
*   **`Flow::Table` vs. `mm02.f` (`BM-06`, `BM-06b`):** Incremental $J_2$ (`Flow::Table`) is gated against WARP3D `mises` (`< 0.65%` C(T), `< 1.5%` SE(B)/pipe); `mm02.f` deformation plasticity (and `BM-06b` `a/c = 1/3`) are deferred to Phase 5 (`DOC-06 §3.7`).
*   **`BM-06a` True SSY Domain:** Gated at $R = 300\,000\,b_0$ over 40 steps to $K_I/(\sigma_0\sqrt{b_0}) = 80$ ($\delta_t/b_0 \approx 4.9\times$), avoiding WARP3D updated-Lagrangian tip inversion at Step 26/40.
*   **`DOC-06 §4.4` Category 3/4 Dispositions:** `BM-03` (Lewis & Wang S8R cross-checked under `PlaneStress`; 3D solid `PlaneStrain` vs. WARP3D), `BM-04` (`Y_th = +0.1326, +0.0950, +0.0665`), `BM-05` (`Y_P2 = 0.7955, 0.5700, 0.3992`; `Y_cos = 1.0856, 0.9517, 0.7300`), and `BM-06b` (`API 579-1` Table 9B.12 + `API 579-A (2025)` Table 6 cross-check) are recorded in `DOC-06 §3` and `vv_report.rs`.

## Critical User Journeys (CUJs)

### CUJ 1: Isolated Code Verification & Linear-Elastic Fracture Evaluation (`BM-01a`–`BM-03`)

*   **Given:** A pre-meshed Hex8 or Hex20 crack model (either a synthetic `AnalyticalSnapshot` for `BM-01a` or a converged `nlgeom = false` run from `solver::solve_nonlinear_with` for `BM-01`–`BM-03`), crack-front node lists, optional uniform or `CrackFaceTractionSet` crack-face pressures, and homogeneous elastic moduli `(E, nu)`.
*   **When:** The caller builds a `FractureContext` (directly or via `FieldCraftContext::from_model` / `from_model_with_tractions`), compiles a `PreparedDomain::new(&ctx, &cfg)` once, and invokes `evaluate_j`, `evaluate_interaction`, or `evaluate_all` on the converged `&dyn GaussPointSnapshot`.
*   **Then:** `crates/fracture_engine` queries each `Ring 1..=N+1` element at most once into an ephemeral `DomainSubsetCache`, enforces all static and runtime guards, and returns a deterministic `FractureStepResult` whose domain $J$, mixed-mode $(K_I, K_{II}, K_{III})$, and $(T_{11}, T_{33})$ values match analytical/journal oracles and homogeneous WARP3D golden fixtures within `DOC-06 Rev 4` tolerances.

### CUJ 2: Multi-Step Thermal, Residual-Stress & Elastic-Plastic History Evaluation (`BM-04`, `BM-05`, `BM-05b`, `BM-06`–`BM-06b`)

*   **Given:** A nonlinear `solve_nonlinear_with` run with empty `step.output` (preventing unused full-mesh frame retention), configured with thermal loads (`BM-04`), Step-0 self-equilibrating `InitialFields::stress` and a non-monotonic `NonlinearStatic::load_path` (`BM-05`/`BM-05b`), small-strain $J_2$ plasticity (`BM-06`/`BM-06b`), or finite-strain blunt-notch blunting (`BM-06a`).
*   **When:** A `StepObserver` invokes `PreparedDomain::evaluate_j` or `evaluate_all` on each converged load step without mutating solver state—evaluating Step-0 residual equilibration on an already-open crack (`BM-05`, $F_{\text{ext}} = 0$) with a zero pre-crack baseline (`baseline: None`, preserving Step-0 $W_{p,0}$ so residual $J_{I,\text{res}}$ is non-zero), while capturing an immutable `InitialStateBaseline` at step $n_{\text{is}}$ only when subtracting pre-existing background plastic work on subsequent steps $n > n_{\text{is}}$ (`BM-05b` / Step 1+ `InitialStateJ7J8`).
*   **Then:** Domain $J$ maintains path independence across outer rings (`BM-04` thermal `J6`, `BM-05`/`BM-05b` `J7+J8` or `EigenstrainGradient` `J6`, `BM-06`–`BM-06b` EPFM $W_{\text{mech},0}$ and PK1 $V_0$), `evaluate_all` returns `InteractionOutcome::Inapplicable(MechanicalOnlyViolation)` whenever plasticity, thermal strain, or residual stress is active, and `PreparedDomain::new` rejects unsupported finite-strain combinations before the solver loop starts.

### CUJ 3: Deterministic Layer 2 Handoff & Three-Tier CI Verification

*   **Given:** Converged elastic and elastic-plastic `FractureStepResult` histories produced by `crates/fracture_engine` alongside checked-in `.json.gz` static meshes (`<= 25 MiB`) and homogeneous WARP3D golden JSONs with SHA-256 digests.
*   **When:** Layer 2 (`crates/ffs_part9`) deserializes or consumes per-station `FractureStepResult` records across load steps, and GitHub Actions runs Tier 1 (`ci-tier1.yml`, `< 30 s`), Tier 2 (`ci-tier2-pr.yml`), and Tier 3 (`ci-tier3-nightly.yml`).
*   **Then:** Repeated runs on the same architecture produce `0` ULP bit-identical results, Layer 2 pairs elastic and EPFM histories into $(J_e, J_{\text{ep}})$ and $(K_I, T_{11}, T_{33})$ with configurable `summary_ring_range` and signed `k_j` ($\operatorname{sign}(J_{\text{mean}})\sqrt{|J_{\text{mean}}| E'}$), and Tier 3 emits `artifacts/vv_report.json` and `artifacts/vv_report.md` recording Git SHAs and fixture SHA-256 digests.

## Technical Plan (Architecture)

### 1. Workspace Layout & Acyclic Four-Submodule DAG

Root [Cargo.toml](../../Cargo.toml) transitions to a Cargo workspace (`members = [".", "crates/fracture_engine"]`) keeping the Phase 0 integration gate (`test/layer1a_reuse_gate/main.rs`) unchanged. `[workspace.package]` centralizes `edition = "2024"` and `rust-version = "1.95"`, and `[workspace.dependencies]` centralizes `fem`, `model`, and `solver` pinned to `ExMonsterJoker/fieldcraft-WARP3D` `rev = "326ec9a6"`, alongside `serde` (`derive`) and `serde_json`.

`crates/fracture_engine/Cargo.toml` depends on `fem`, `model`, `serde`, and `serde_json` in `[dependencies]`, while keeping `solver`, pure-Rust `flate2` (`default-features = false, features = ["rust_backend"]`, backed by `miniz_oxide`), and pure-Rust `sha2` strictly in `[dev-dependencies]`. Library code enforces `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]` in `crates/fracture_engine/src/lib.rs`, matching `fieldcraft-WARP3D`.

Inside `crates/fracture_engine/src/`, modules form a strict acyclic dependency graph matching [DOC-01](../Doc01_ffs_level3_warp3d_to_rust_spec.md) §5:

```mermaid
flowchart LR
    L1A["Layer 1A (326ec9a6): fem::snapshot::GaussPointSnapshot, fem::shape/quadrature/rotation/frame, model"] --> SNAP["snapshot/ (context, baseline, analytical, fieldcraft)"]
    SNAP --> FRAME["frame/ (front, triad, curvature, front_area)"]
    SNAP --> DOM["domain/ (rings, q_field, extrap, j_integral, face_j)"]
    FRAME --> DOM
    SNAP --> INT["interaction/ (polar, aux_fields, face_i, m_integral)"]
    FRAME --> INT
    DOM --> INT
    SNAP --> ROOT["Root Facade (driver.rs, assemble.rs, result.rs, lib.rs)"]
    FRAME --> ROOT
    DOM --> ROOT
    INT --> ROOT
    ROOT --> L2["Layer 2 Consumer: crates/ffs_part9 (FractureStepResult)"]
```

| WARP3D 18.5.0 File | Key Fortran Routines Ported | Target `crates/fracture_engine` Module(s) |
| :--- | :--- | :--- |
| `mod_jintegral.f` | Domain configuration, ring tables, `q` types, symmetry flags | `snapshot/context.rs`, `driver.rs` (`DomainConfig`, `PreparedDomain`) |
| `distup.f` | Crack-front node sequence, open/closed loop, coincident tip clustering | `frame/front.rs` |
| `dimrot.f` | Orthonormal triad (`dimrott`), global-to-local transforms (`dimrot_coord_displ`, `di1dsfc`) | `frame/triad.rs` |
| `difrar.f` | Virtual front advance area $A_q = \int q(s)\,ds$ (`di_front_q_area`, `di1dsfb`) | `frame/front_area.rs` |
| `di1dsf.f` | Circle/spline curvature (`di_calc_curvature`), $\varepsilon_{33}$ (`di_calc_e33`), nodal extrapolation (`di_node_vals`, `di_extrap_to_nodes`) | `frame/curvature.rs`, `domain/extrap.rs` |
| `diexp4.f` | Node-sharing ring BFS (`1..=N+1`), Type 4 (`diexp4`) & Types 1–3 (`diexp13`), `dieliq` mid-side linearization | `domain/rings.rs`, `domain/q_field.rs` |
| `dielem_a.f` | Small-strain & PK1 $V_0$ $\bar{J}_{\text{mech}}$, $\bar{J}_6$ (thermal/eigenstrain), Appendix K $\bar{J}_7 + \bar{J}_8$ | `domain/j_integral.rs` |
| `dielem_c.f` | Explicit `(elem_label, face_idx)` $\bar{J}_{\text{face}}$, `L603` reordering (`di_reorder_nodes`), Duffy $\bar{I}_{\text{face}}$ (`di_calc_surface_i`) | `domain/face_j.rs`, `interaction/face_i.rs` |
| `dielem_b.f` | Closest-point `(r, theta)` (`di_calc_r_theta`, `di_calc_distance`), Williams Modes I–III & unit-point-force $T$-stress with curvature terms | `interaction/polar.rs`, `interaction/aux_fields.rs`, `interaction/m_integral.rs` |
| `dicmj.f` | Ring summation, $X_2$ symmetry scaling, $A_q$ normalization, $K_I/K_{II}/K_{III}$, $T_{11}/T_{33}$, signed $K_J$ | `assemble.rs`, `result.rs` |
| `didriv.f` | Master orchestration, physical guards, single-pass `DomainSubsetCache` | `driver.rs` |

### 2. Snapshot Boundary, Concrete `FractureContext` & Crack-Face Traction Token (`snapshot/`)

`&dyn fem::snapshot::GaussPointSnapshot` (`load_factor`, `increment`, `element_gauss_points`, `node_displacement`) is the sole trait object in the crate. All static geometry, material, and crack-face metadata lives in a concrete, `BTreeMap`-backed `FractureContext`:

*   **Geometry & Element Metadata:** `nodes: BTreeMap<u32, [f64; 3]>`, `elements: BTreeMap<u32, ElementEntry>` containing ordered node labels, `model::ElementKind` (`Hex8` or `Hex20`), resolved `fem::quadrature::Rule` (`Rule::Hex(2)` or `Rule::Hex(3)`, validated against `pts.len()` at runtime), and per-element elastic properties `(e: f64, nu: f64)`.
*   **Crack-Face Traction Descriptor:** Explicit `crack_faces: Vec<CrackFaceLoad>` entries keyed by `(elem_label: u32, face_idx: usize)` referencing `model::ElementKind::faces()`, paired with a traction evaluator (`UniformPressure(f64)`, `UniformTraction([f64; 3])`, or `Field(FaceTractionField)`) and a load-schedule scale factor evaluator.
*   **Initial-Stress Flag:** `initial_stress_active: bool` (set by `FieldCraftContext` whenever `InitialFields::stress` is active on the run, or set explicitly on synthetic contexts) so `MechanicalOnlyViolation` catches elastic residual-stress steps even when `plastic_strain == 0.0` and `gp.eps_initial == [0.0; 6]`.

`snapshot/fieldcraft.rs` isolates all `fieldcraft-model` coupling behind two constructors and one consistent-load helper:

1.  **Native Uniform Loads (`FieldCraftContext::from_model`):** Reads uniform `model::Load::Pressure` and `model::Load::Traction` directly from the model step, maps element face indices through `model::ElementKind::faces()`, and inspects `NonlinearStatic::load_paths`. If a crack-face load uses a supported schedule, its factor $\lambda_i(t)$ is evaluated; unsupported custom schedules return a structured `FractureError::UnsupportedLoadSchedule` instead of silently multiplying by global `snap.load_factor()`.
2.  **Spatially Varying Polynomial Pressures (`FaceTractionField` + `apply_consistent_face_tractions`):** Because `fieldcraft-model@326ec9a6` has no `Load::Hydrostatic`, rejects zero vectors in `Load::Force::validate()`, and caps step items at `MAX_STEP_ITEMS = 10_000`, all spatially varying crack-face pressures (linear, parabolic, cubic for `BM-03`) route through one helper:
    *   `apply_consistent_face_tractions(&mut model, &mut step, &faces, &field)` (called prior to `model.add_step(step, None)`) integrates equivalent nodal forces using 4×4 Gauss quadrature (`fem::quadrature::gauss_legendre(4)` with `model::nodal::face_points`), skips nodes whose assembled force vector is identically `[0.0, 0.0, 0.0]`, checks total step items against `MAX_STEP_ITEMS = 10_000`, registers each named node set (`model.add_set`) and `Load::Force` (`model.add_load`) on `model`, inserts the load names into `step.loads`, and returns an opaque `CrackFaceTractionSet` token.
    *   `FieldCraftContext::from_model_with_tractions(&model, &token, ...)` consumes that token so the solver loads and `J_face`/`I_face` surface integrands always derive from one source of truth.
3.  **Test & Baseline Types:** `snapshot/analytical.rs` provides `AnalyticalSnapshot` implementing `GaussPointSnapshot` for exact Williams and point-force field injection (`BM-01a`). `snapshot/baseline.rs` defines the immutable `InitialStateBaseline { captured_increment: usize, captured_load_factor: f64, element_gp_counts: BTreeMap<u32, usize>, w_plastic_0: BTreeMap<u32, Vec<f64>> }`, captured lazily over `Ring 1..=N+1` elements only.

### 3. Precomputed `PreparedDomain` & Ephemeral `DomainSubsetCache` (`driver.rs`)

Stationary crack geometry is separated from per-step field evaluation so multi-step nonlinear runs (`BM-06a`: 40 steps) do not rebuild topology, frames, or `q`-fields, and overlapping rings/stations do not re-query `GaussPointSnapshot`:

```mermaid
flowchart TD
    CTX["FractureContext + DomainConfig"] --> PREP["PreparedDomain::new (once per stationary crack)"]
    PREP -->|"Validates (E, nu) homogeneity, FiniteStrain guards, rings 1..=N+1, triads, curvature, q, A_q, L603 faces"| PD["Immutable PreparedDomain"]
    PD -->|"evaluate_j / evaluate_interaction / evaluate_all (&self, snap, meta)"| CACHE["Ephemeral DomainSubsetCache (queries each Ring 1..=N+1 element ONCE in sorted elem_label order)"]
    CACHE --> EVAL["Halo Extrapolation -> Domain J & Optional Interaction Integrals -> Assemble"]
    EVAL --> RES["FractureStepResult (cache dropped)"]
```

*   **Compile-Time Validation (`PreparedDomain::new`):** Verifies `(E, nu)` homogeneity across all `Ring 1..=N+1` elements within relative tolerance `1e-12` (`InhomogeneousElasticDomain`), enforces `max_ring >= 2` (at least two outer rings), enforces static `KinematicsMode::FiniteStrain` exclusions (`UnsupportedFiniteStrainCombination`), verifies front continuity and symmetry-plane alignment, builds `Ring 1..=N+1`, local triads, curvature, `q`-fields, `A_q`, and `L603` face maps.
*   **Pure Step Evaluators:**
    *   `evaluate_j(&self, snap: &dyn GaussPointSnapshot, meta: StepMetadata) -> Result<FractureStepResult, FractureError>`
    *   `evaluate_interaction(&self, snap: &dyn GaussPointSnapshot, meta: StepMetadata) -> Result<FractureStepResult, FractureError>` (returns `Err(FractureError::MechanicalOnlyViolation(_))` when any non-mechanical trigger is active)
    *   `evaluate_all(&self, snap: &dyn GaussPointSnapshot, meta: StepMetadata) -> Result<FractureStepResult, FractureError>` (thin facade for Layer 2 loops: computes domain $J$, then runs interaction integrals if mechanical-only holds, or populates `InteractionOutcome::Inapplicable(MechanicalOnlyViolation)` without aborting the step loop)
*   **Single-Pass Caching & Memory Discipline:** `DomainSubsetCache::populate(&self.halo_elements, snap)` iterates `halo_elements` in sorted `elem_label` order, calls `snap.element_gauss_points(el)` once per unique element, validates `pts.len()` against the element's `Rule`, fetches `snap.node_displacement(n)` once per unique halo node, and is dropped on return. Observer-driven benchmarks keep `step.output` empty so `fieldcraft-solver`'s `keep_frame` does not retain full-mesh stress frames.

### 4. Crack-Front Topology, Orthonormal Triads & Curvature (`frame/`)

*   **Front Ordering & Coincident Tip Clustering (`frame/front.rs`, `distup.f`):** Orders open and closed-loop crack-front node sequences, tracks Hex20 mid-side nodes along curved front segments, collapses coincident tip nodes (duplicate nodes at collapsed crack tips within `distup.f` box tolerance) into logical stations, and verifies that symmetry-plane stations lie on the declared `SymmetryPlane` (`None`, `CrackPlaneX2`, `FrontNormalX3`, `QuarterX2X3`).
*   **Orthonormal Triads & Voigt Transforms (`frame/triad.rs`, `dimrot.f`):** Constructs a right-handed local frame $(X_1, X_2, X_3)$ at each station ($X_1$ advance normal in the crack plane, $X_2$ crack-plane normal, $X_3$ front tangent). Orientation is disambiguated via typed `AdvanceHint::{Direction([f64; 3]), AwayFromPoint([f64; 3]), PerStation(Vec<[f64; 3]>)}`: $X_2$ remains fixed and $X_3$ is flipped if $X_1 \cdot \text{hint} < 0$. An optional `tangent_override: Option<BTreeMap<usize, [f64; 3]>>` supports degenerate/symmetry-boundary tangents. All vector and symmetric 6-tensor rotations reuse `fem::rotation` and `fem::frame` in canonical FieldCraft Voigt order `(xx, yy, zz, xy, xz, yz)`.
*   **Curvature, Front Area & Tangential Strain (`frame/curvature.rs`, `frame/front_area.rs`, `di1dsf.f`, `difrar.f`):** Fits either an exact circle radius (recovering exact $R = a$ on penny cracks) or a 4th-order polynomial spline along adjacent front stations; fronts satisfying $|\kappa L_{\text{seg}}| \le 10^{-6}$ take the straight-front branch to avoid ill-conditioned curvature division. Computes 1D parabolic/linear virtual advance area $A_q = \int_{L_c} q(s)\,ds$ and local front tangential strain $\varepsilon_{33}(s)$ from transformed front nodal displacements.

### 5. Domain Rings, `q`-Fields, Halo Extrapolation & Domain $J$ (`domain/`)

*   **Node-Sharing Ring BFS & `q`-Fields (`domain/rings.rs`, `domain/q_field.rs`, `diexp4.f`):** Expands topological element rings `1..=N+1` from crack-front nodes using node-sharing adjacency. Rings `1..=N` form the integration domains; Ring `N+1` supplies the exterior averaging halo so nodal extrapolation on Ring `N`'s outer faces is unclipped (gracefully capped at exterior mesh boundaries). A plain-English `QProfile` enum maps WARP3D's `q` formulations:
    *   `UniformFrontAdvance` (WARP3D Type 4; validated as collinear-only front, `q = 1` across the entire front).
    *   `PointwiseStation { style: PointwiseStyle, order: FrontQOrder, include_midside_stations: bool }` (WARP3D Types 1–3; defaults to corner-node stations only, supports linear and quadratic front `q` profiles, and applies WARP3D's `dieliq` mid-side linearization so mid-side nodes on Hex20 edges average their parent corner `q` values).
*   **Hex20 Serendipity & Hex8 Halo Extrapolation (`domain/extrap.rs`, `di1dsf.f`):** Because `fem::element::extrapolation` at `326ec9a6` is trilinear-only, `domain/extrap.rs` precomputes:
    *   A static $20 \times 27$ Hex20 serendipity least-squares extrapolation matrix $M_{20\times 27} = (A^T A)^{-1} A^T$ for `Rule::Hex(3)` (where $A_{27\times 20}$ evaluates the 20 serendipity shape functions at the 27 Gauss points, recovering exact quadratic fields to `< 1e-11` for `BM-01a`).
    *   The exact $8 \times 8$ trilinear inverse matrix for `Rule::Hex(2)` on Hex8 elements.
    Element-extrapolated values of $W_{\text{eff}}$, $\varepsilon^{\text{th}}$, $\varepsilon^0$, and (under `InitialStateJ7J8`) small-strain total strain $\varepsilon$ are averaged uniformly across sharing elements over the `Ring 1..=N+1` halo, then differentiated at each Gauss point using `fem::shape` isoparametric derivatives to obtain $\partial/\partial X_1$.
*   **Mechanical, Thermal & Mutually Exclusive Residual Domain $J$ (`domain/j_integral.rs`, `dielem_a.f`):**
    *   *Small-Strain $\bar{J}_{\text{mech}}$:* $\int_V [\sigma_{ij}(\partial u_j/\partial X_1) - W_{\text{eff}}\,\delta_{1i}](\partial q/\partial X_i)\,dV$ evaluated in deterministic sorted element and Gauss-point order.
    *   *Finite-Strain $\bar{J}_{\text{mech}}$ (`KinematicsMode::FiniteStrain`, mechanical-only):* Computes non-symmetric first Piola–Kirchhoff stress $P = \det(F)\sigma F^{-T}$ via `fem::snapshot::pk1_stress(&gp.f, &gp.sigma)` (propagating $\det F \le 0$ as `FractureError::SnapshotError(fem::Error::Degenerate(_))`), transforms $P$, $\partial u/\partial X_1$, and $\partial q/\partial X_i$ into the reference local crack-front frame, and integrates $\int_{V_0} [P_{ji}(\partial u_j/\partial X_1) - W_{\text{mech},0}\,\delta_{1i}](\partial q/\partial X_i)\,dV_0$. On `BM-06a`, Hex8 `hybrid` `GaussPointData.f` exposes raw $F$ while `sigma` and `w_elastic_0` use projected dilatation $\theta$; this formulation difference is explicitly tracked in `BM-06a`'s `< 1.5%` Hex8-vs-Hex20 parity gate.
    *   *Mutually Exclusive `ResidualFormulation` Enum:*
        1.  `ResidualFormulation::None`: No residual-stress terms; $W_{\text{eff}} = W_{\text{mech},0}$. When `gp.eps_thermal` is nonzero and `include_j_therm` is enabled, evaluates $\bar{J}_{\text{therm}} = \int_V \sigma_{ij}(\partial \varepsilon^{\text{th}}_{ij}/\partial X_1) q\,dV$ (`BM-04`).
        2.  `ResidualFormulation::EigenstrainGradient`: WARP3D `J6` / Lei et al. (2000). Uses $W_{\text{eff}} = W_{\text{mech},0}$, evaluates $\bar{J}_6 = \int_V \sigma_{ij}(\partial \varepsilon^{\text{th}}_{ij}/\partial X_1 + \partial \varepsilon^0_{ij}/\partial X_1) q\,dV$ (with independent `include_j_therm` and `include_j_init` ablation toggles), and rejects any `InitialStateBaseline`.
        3.  `ResidualFormulation::InitialStateJ7J8 { baseline: Option<InitialStateBaseline>, omit_j7_j8_front_elems: bool }`: WARP3D Appendix K `J7 + J8` (default for Step-0 `InitialFields::stress` runs). Rejects nonzero `gp.eps_initial`, disables explicit `J6` to prevent double-counting (matching `dielem_a.f:890-930`, since $\sigma_{ij}\varepsilon_{ij,1} - W_{\text{eff},1}$ subsumes both residual and thermal strain gradients), defaults `omit_j7_j8_front_elems = true` to skip singular Ring-1 crack-front elements, and distinguishes two baseline modes:
            *   **Cracked-from-start Step-0 equilibration (`baseline: None`):** Used on `BM-05` Step 0 ($F_{\text{ext}} = 0$) and Step 1, and on `BM-05b` total residual + mechanical $J_{\text{mod}}$ when Step-0 yielding occurs around an already-open crack. Sets $W_p|_{n_{\text{is}}} = 0$ so $W_{\text{eff}} = W_{e,0} + W_{p,0}$; Step-0 plastic work is preserved (not zeroed out) and $\bar{J}_7 + \bar{J}_8$ recovers the non-zero residual $J_{I,\text{res}}$.
            *   **Prior pre-crack / Step-$n_{\text{is}}$ baseline subtraction (`baseline: Some(b)`):** Sets $W_{\text{eff}} = W_{e,0} + (W_{p,0} - W_{p,0}|_{n_{\text{is}}})$ for steps $n > n_{\text{is}}$ after subtracting pre-existing background plastic work captured at step $n_{\text{is}}$. `evaluate_j` validates `b.element_gp_counts` against the cache and requires `snap.increment() > b.captured_increment` (returning `FractureError::InvalidBaselineIncrement` if a Step-0 baseline is accidentally passed back into Step 0's own evaluation).
*   **Crack-Face Surface $J$ (`domain/face_j.rs`, `dielem_c.f`):** Integrates $\bar{J}_{\text{face}} = -\int_{A_{\text{cf}}} t_j (\partial u_j/\partial X_1) q\,dA$ directly over the explicit `(elem_label, face_idx)` face list using 4×4 Gauss quadrature (`fem::quadrature::gauss_legendre(4)`), verifying outward face normal orientation against local $X_2$ so bore-plus-crack-face corner elements (`BM-06b`) are never dropped.

### 6. Mechanical Interaction Integrals & Result Assembly (`interaction/`, `assemble.rs`, `result.rs`)

*   **Closest-Point Projection & Auxiliary Fields (`interaction/polar.rs`, `interaction/aux_fields.rs`, `dielem_b.f`):** Projects each Gauss point orthogonally onto the closest point on the curved crack front to obtain local $(r, \theta)$ and curvature $\kappa(s)$. Evaluates exact Williams Mode I, II, III asymptotic fields and unit-point-force ($f = 1.0$ along $X_1$) $T$-stress auxiliary fields including Walters, Paulino & Dodds (2005) / Gosz & Moran (2002) curvature derivative terms.
*   **Crack-Face Surface $I$ (`interaction/face_i.rs`, `dielem_c.f`):** Reorders face nodes via `L603` (`di_reorder_nodes`) so the crack-front edge lies at $\eta = -1$ (positive $\eta$ aligned with $-X_1$). Integrates $\bar{I}_{\text{face}} = -\int_{A_{\text{cf}}} t_j (\partial u_j^{\text{aux}}/\partial X_1) q\,dA$ with 4×4 Gauss quadrature, applying the Duffy quadratic singularity mapping $\eta = ((\eta_g + 1)/\sqrt{2})^2 - 1$ on non-quarter-point Ring-1 crack-front faces, and returning `FractureError::UnsupportedTangentialTractionInTStress` if nonzero tangential traction $|t_1| > 10^{-12} \max(\|t\|, 1.0)$ is present during $T_{11}$ `I_face` evaluation.
*   **Assembly & Conversion (`assemble.rs`, `dicmj.f`):** Sums element contributions in sorted `elem_label` order per ring, multiplies by `symmetry_factor = 2.0` for crack-plane symmetry ($X_2 = 0$) only (never for $X_3 = 0$), normalizes by $A_q$, and computes:
    *   $K_I = \frac{E'}{2} I^{(\text{I})}$, $K_{II} = \frac{E'}{2} I^{(\text{II})}$, $K_{III} = \mu I^{(\text{III})}$, with $E' = E / (1 - \nu^2)$ (`PlaneConstraint::PlaneStrain`) or $E' = E$ (`PlaneConstraint::PlaneStress`), and $\mu = E / (2(1 + \nu))$.
    *   $T_{11}(s) = \frac{E}{1 - \nu^2}[I^{(T)}/f + \nu \varepsilon_{33}(s)]$ and $T_{33}(s) = E\varepsilon_{33}(s) + \nu T_{11}(s)$.
    *   Summary ring averages over caller-configurable `summary_ring_range` (default `2..=N`; overridable for `BM-06a` far-field $r > 5\delta_t$): signed $K_J = \operatorname{sign}(J_{\text{mean}})\sqrt{|J_{\text{mean}}| E'}$ (`0.0` when `j_mean == 0.0`) and `ring_spread_pct: Option<f64>` (`None` when `|j_mean| <= f64::EPSILON` or fewer than 2 summary rings exist).

### 7. Physical Guards & Versioned `FractureStepResult` Contract

| Guard / Error Variant | Enforcement Stage | Trigger Condition | Behavior |
| :--- | :--- | :--- | :--- |
| `InhomogeneousElasticDomain` | `PreparedDomain::new` | Any `Ring 1..=N+1` element deviates in `E` or `nu` by relative tolerance `> 1e-12` | Fails fast before solver loop with offending `elem_label` and `(E, nu)` payload |
| `UnsupportedFiniteStrainCombination` | `PreparedDomain::new` + runtime backstop (`evaluate_j` / `evaluate_interaction` / `evaluate_all`) | Static: `KinematicsMode::FiniteStrain` combined with `crack_faces`, `ResidualFormulation::EigenstrainGradient`, or `ResidualFormulation::InitialStateJ7J8`. Runtime: `max_norm_inf(gp.eps_thermal) > 1e-12` or `max_norm_inf(gp.eps_initial) > 1e-12` on `evaluate_j` / `evaluate_all`, or any call to `evaluate_interaction` under `FiniteStrain` | Fails fast statically before the solver loop and blocks undeclared thermal/eigenstrain snapshots or interaction calls at runtime with the conflicting capability enum |
| `CombinedFaceTractionAndThermal` | `evaluate_j` / `evaluate_all` | Active crack-face tractions combined with `max_norm_inf(gp.eps_thermal) > 1e-12` on crack-face domain elements | Returns structured error matching WARP3D 18.5.0 |
| `MechanicalOnlyViolation` | `evaluate_interaction` / `evaluate_all` | `max(plastic_strain) > 1e-12`, OR `max(w_plastic_0) > 1e-12 * max_domain_w_elastic.max(f64::EPSILON)`, OR `max_norm_inf(eps_thermal) > 1e-12`, OR `max_norm_inf(eps_initial) > 1e-12`, OR `initial_stress_active`, OR `InitialStateBaseline` present | `evaluate_interaction` returns `Err(MechanicalOnlyViolation(diag))`; `evaluate_all` returns `Ok` with `InteractionOutcome::Inapplicable(diag)` |

`FractureStepResult` (`result.rs`) is a single-step `Serialize`/`Deserialize` DTO structured as:

*   **`FractureStepResult`:** `schema_version: u32`, caller-supplied `step_index: usize`, `increment: usize`, `load_factor: f64`, `kinematics_mode: KinematicsMode`, `plane_constraint: PlaneConstraint`, `summary_ring_range: (usize, usize)`, and `stations: Vec<StationResult>`.
*   **`StationResult`:** front coordinates, arc-length `s`, triad `(x1, x2, x3)`, curvature `kappa`, `e33`, per-ring normalized breakdowns (`rings: Vec<RingJTerms>`), summary `(j_mean, k_j, ring_spread_pct)`, and `interaction: InteractionOutcome`.
*   **`RingJTerms`:** `{ ring, j_mech, j_therm, j_init_or_j7_j8, j_face, j_total, a_q, symmetry_factor }`.
*   **`InteractionOutcome`:** either `Computed(InteractionStationResult)` (per-ring and summary `k_i, k_ii, k_iii, t_11, t_33`, `j_from_k = (k_i^2 + k_ii^2)/e_eff + k_iii^2/(2*mu)`, and `energy_consistency_rel_err: Option<f64>` populated by `evaluate_all` for `BM-02` and Layer 2 audit diagnostics) or `Inapplicable(MechanicalOnlyViolation)`. Layer 2 (`crates/ffs_part9`) pairs elastic and EPFM `FractureStepResult` histories into $(J_e, J_{\text{ep}})$ without coupling `fracture_engine` to FAD rules.

## Alternatives Considered

### Alternative 1: 14 Flat Fortran-Mirror Files (`phase1b_implementation_plan.md` §3.1) vs. 4 Cohesive Submodules (`DOC-01` §5)

*   **Pros:** Maps each WARP3D Fortran source file directly onto one top-level `.rs` file under `src/`, minimizing directory nesting.
*   **Cons:** Breaks structural alignment with [DOC-01](../Doc01_ffs_level3_warp3d_to_rust_spec.md) §5, mixes snapshot coupling with domain numerics at the same module level, and makes dependency cycles between domain $J$ and interaction integrals harder to prevent mechanically.
*   **Reason for Rejection:** Four cohesive submodules (`snapshot/`, `frame/`, `domain/`, `interaction/`) inside a strict acyclic DAG plus a root facade preserve `DOC-01` §5 alignment and prevent `domain/`–`interaction/` cycles while retaining 1-to-1 WARP3D routine traceability.

### Alternative 2: Three Decoupled Input Traits (`MeshView`, `MaterialView`, `FaceTractionView`) vs. One Concrete `FractureContext` Struct

*   **Pros:** Allows arbitrary external mesh or material backends to implement individual traits without copying metadata into an adapter struct.
*   **Cons:** Introduces three redundant trait hierarchies and generic bounds across every internal module even though `fieldcraft-model` and `BM-01a` synthetic builders are the only two producers.
*   **Reason for Rejection:** Keeping `&dyn fem::snapshot::GaussPointSnapshot` as the sole trait object and storing static metadata in one concrete `BTreeMap`-backed `FractureContext` eliminates three trait hierarchies while keeping `BM-01a` decoupled from `model::Model`.

### Alternative 3: Reading `Load::Hydrostatic` from `fieldcraft-model`

*   **Pros:** Would let linearly varying crack-face pressure reuse a native `model::Load` variant directly.
*   **Cons:** `Load::Hydrostatic` does not exist in `fieldcraft-model@326ec9a6` (`crates/model/src/loads.rs:65-134`), and quadratic/cubic `BM-03` profiles still require consistent nodal forces.
*   **Reason for Rejection:** `Load::Hydrostatic` is absent at pinned `326ec9a6`; all spatially varying crack-face pressures (linear, parabolic, cubic) route through `FaceTractionField` + 4×4 Gauss `apply_consistent_face_tractions` returning a `CrackFaceTractionSet` token.

### Alternative 4: Patching `crates/model` for Quadratic/Cubic Crack-Face Pressure

*   **Pros:** Stores spatially varying face pressure natively inside `model::Load` without nodal-force discretization helpers.
*   **Cons:** Modifies `fieldcraft-WARP3D/crates/model`, adds new serialized model schemas, and breaks the frozen Layer 1A baseline verified in Phase 0.
*   **Reason for Rejection:** Violates the zero-Layer-1A-edits invariant from [DOC-02](../gap_analysis_doc02.md) and [phase0_layer1a_reuse_gate.md](./phase0_layer1a_reuse_gate.md).

### Alternative 5: Single Residual-Stress Path Mixing Step-0 `w_plastic_0` Subtraction with `gp.eps_initial`

*   **Pros:** Avoids exposing a `ResidualFormulation` configuration enum on `DomainConfig`.
*   **Cons:** Double-counts residual terms whenever both Step-0 plastic-work subtraction and explicit `J6` eigenstrain gradients are active, and fails on `InitialFields::stress`-only runs (`BM-05`, `BM-05b`) where `gp.eps_initial` is `[0.0; 6]` and `GaussPointData` exposes no 6-component $\varepsilon^p_{ij}$ tensor.
*   **Reason for Rejection:** Mixing mutually exclusive formulations breaks `BM-05b` path independence; replaced with the mutually exclusive `ResidualFormulation::{None, InitialStateJ7J8, EigenstrainGradient}` enum.

### Alternative 6: Reusing `fem::element::extrapolation` on Hex20 `Rule::Hex(3)`

*   **Pros:** Reuses an existing Layer 1A helper with zero new matrix setup in `domain/extrap.rs`.
*   **Cons:** `fem::element::extrapolation` at `326ec9a6` is trilinear-only, which truncates quadratic fields on 27-point Hex20 elements and fails `BM-01a`'s `< 1e-11` quadratic spatial-derivative gate.
*   **Reason for Rejection:** Trilinear extrapolation cannot satisfy `BM-01a` on Hex20; replaced with a precomputed static $20 \times 27$ Hex20 serendipity least-squares matrix $(A^T A)^{-1} A^T$ alongside the exact $8 \times 8$ trilinear inverse.

### Alternative 7: Porting WARP3D's `dielwf` Nodal-Force Face Detector

*   **Pros:** Attempts to infer loaded crack faces automatically from nodal force vectors without requiring explicit `(elem_label, face_idx)` inputs.
*   **Cons:** WARP3D `dielem_c.f:264-295` silently drops corner elements with more than one loaded face (breaking `BM-06b` bore + crack-face corner elements) and relies on per-element nodal force vectors absent from `GaussPointSnapshot`.
*   **Reason for Rejection:** Explicit `(elem_label, face_idx)` crack-face lists derived from `model::ElementKind::faces()` with 4×4 Gauss + Duffy quadrature avoid `dielwf`'s multi-face bug and stay compatible with `GaussPointSnapshot`.

### Alternative 8: Supporting `KinematicsMode::FiniteStrain` Combined with `ResidualFormulation::InitialStateJ7J8`

*   **Pros:** Mirrors WARP3D `dielem_a.f:910-912` (`P_{ij} u_{i,j,1}`) for large-strain residual-stress problems.
*   **Cons:** Requires extrapolating a 9-component displacement gradient $\nabla u$ across the `Ring 1..=N+1` halo, widens the ephemeral cache, and adds an unbenchmarked code path (`BM-05`/`BM-05b` run small-strain; `BM-06a` has no initial stress).
*   **Reason for Rejection:** `KinematicsMode::FiniteStrain` + `InitialStateJ7J8` is rejected via `UnsupportedFiniteStrainCombination` in `PreparedDomain::new` (with runtime backstops on `evaluate_*`) to keep `domain/extrap.rs` scoped to verified Phase 1B physics.

### Alternative 9: Using `WARP3D/verification/test54` and `test61` as Positive Golden Fixtures

*   **Pros:** Both decks are existing WARP3D verification problems with documented outputs.
*   **Cons:** Both decks define functionally graded materials (`e 'fgm'`), which directly violate `InhomogeneousElasticDomain` in a homogeneous-domain fracture engine.
*   **Reason for Rejection:** Positive golden fixtures in `test/fixtures/warp3d_golden/` seed strictly from homogeneous isotropic WARP3D decks (`test63`, `test87`, `test18`, `test50`, and `run_J_tests.py` `testA`–`testR`), retaining `test54`/`test61` only as optional negative guard tests.

### Alternative 10: Uncompressed ASCII `.inp`/JSON Static Fixtures or C-Backed Compression (`zstd`)

*   **Pros:** Uncompressed files need no decompression dependency; `zstd` achieves slightly higher compression ratios.
*   **Cons:** Uncompressed 3-grid Hex20 meshes (`BM-01`, `BM-06`, `BM-06b`) risk 100–300+ MiB of Git history bloat, while C-backed `zstd` adds native C toolchain complexity on Windows and Linux CI.
*   **Reason for Rejection:** Static Hex20 fixtures standardize on `.json.gz` decoded via pure-Rust `flate2` (`miniz_oxide`, `[dev-dependencies]` only), capped at `<= 25 MiB` total with a SHA-256 manifest.

--------------------------------------------------------------------------------

## Non-Functional Requirements

*   **Runtime, Memory & Repository Footprint:**
    *   Tier 1 CI (`ci-tier1.yml`: `layer1a_reuse_gate`, `fracture_engine --lib`, `bm01a_code_verif`, fast `bm01c_q_symmetry`, and `clippy --all-targets -- -D warnings`) must complete in `< 30 s` on WSL 2 `Slot 5` with `sccache` and on Linux GitHub Actions runners.
    *   `PreparedDomain::new` amortizes topology, triad, curvature, `q`-field, and `L603` setup across all steps of a nonlinear run; `DomainSubsetCache` queries `snap.element_gauss_points(elem_label)` at most once per unique element in `Ring 1..=N+1` per step and is dropped immediately after evaluation.
    *   Observer-driven benchmark runs leave `step.output` empty so `fieldcraft-solver` does not retain full-mesh frames in memory.
    *   Checked-in compressed static fixtures under `test/fixtures/meshes/` must total `<= 25 MiB` with a verified SHA-256 manifest.
*   **Determinism, Safety & Lint Compliance:**
    *   All element, node, and Gauss-point maps and reductions use `BTreeMap`, `BTreeSet`, or sorted `Vec` iteration (`0` ULP bit-identical results across repeated runs on the same architecture; zero `HashMap` iteration dependence).
    *   `crates/fracture_engine/src/lib.rs` enforces `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`, with zero warnings under `cargo clippy --all-targets -- -D warnings`.
*   **Compatibility & Rollback:**
    *   Zero edits to `fieldcraft-WARP3D@326ec9a6`; existing `test/layer1a_reuse_gate` continues compiling and passing with `--locked`.
    *   `FractureStepResult` carries an explicit `schema_version: u32` field for forward-compatible Layer 2 (`crates/ffs_part9`) deserialization.
    *   `.github/workflows/phase0_ci.yml` is retired only after `.github/workflows/ci-tier1.yml` runs `layer1a_reuse_gate` alongside Tier 1 `fracture_engine` checks.

## Risks & Mitigations

*   **Voigt Shear-Index Swap (`(xx, yy, zz, xy, xz, yz)` vs. WARP3D `(xx, yy, zz, xy, yz, xz)`):** Silently corrupts $K_{II}$, $K_{III}$, and rotated 3D $J$ if Fortran indices are copied directly. *Mitigation:* Centralize all Voigt-to-`Mat3` conversions in `frame/triad.rs` reusing `fem::rotation::tensor`, and gate Stage 1/2 immediately with arbitrarily rotated $(37^\circ, -22^\circ, 61^\circ)$ `BM-01a`.
*   **Curved-Front Closest-Point Projection & Curvature $\kappa(s)$ Drift:** Inaccurate orthogonal projection or omitting Walters, Paulino & Dodds (2005) curvature derivatives breaks mixed-mode $K_{II}, K_{III}$ and penny-crack $T_{11}$. *Mitigation:* Guard straight fronts at $|\kappa L_{\text{seg}}| \le 10^{-6}$, verify exact circle radius $R = a$ and analytical $T_{11}/\sigma = -(1+2\nu)/2$ on `BM-01b`, and verify curved 5-ring tubes on `BM-01a`.
*   **Crack-Face `L603` Node Reordering & Normal Sign Flips:** Inverted face normals reverse $\bar{J}_{\text{face}}$ and break the exact superposition identity $T_{\text{tension}} = T_{\text{face}} - \sigma_0$. *Mitigation:* Verify outward face normal orientation against local $X_2$ in `domain/face_j.rs` and `interaction/face_i.rs`, and gate with `BM-03` superposition parity (`< 0.5%`).
*   **`BM-06a` Hex8 `hybrid` Raw $F$ vs. Projected Dilatation $\theta$:** At `326ec9a6`, `GaussPointData.f` on `Formulation::Hybrid` exposes raw $F$ while `sigma` and `w_elastic_0` use projected $\theta$, which can create small finite-strain PK1 differences relative to Hex20. *Mitigation:* Track this explicitly in `BM-06a`'s `< 1.5%` Hex8 (`hybrid`) vs. Hex20 (27-pt) parity test and record any systematic offset in `artifacts/vv_report.md`.
*   **Free-Surface Ring Spread & Benthem Corner-Vertex Layer:** Oversized crack tubes ($r_{\text{box}} \ge a^2/c$) or evaluating plane-strain $E'$ at $\phi < 5^\circ$ produce `> 10%` apparent ring spread. *Mitigation:* Enforce $r_{\text{box}} < a^2/c$ on all semi-elliptical surface-crack fixtures and restrict plane-strain $E'$ comparisons to $5^\circ \le \phi \le 90^\circ$ (`BM-01`, `BM-01c`).
*   **Dense Polynomial Crack-Face Meshes Hitting `MAX_STEP_ITEMS = 10_000`:** Registering per-node `Load::Force` items across a fine crack face could exceed `fieldcraft-model`'s 10,000-item step cap. *Mitigation:* `apply_consistent_face_tractions` skips exact-zero force nodes, checks remaining step-item headroom before insertion, and returns a structured `FractureError::StepLoadLimitExceeded` if exceeded.
*   **Unstripped BS 7910 / Annex 9D Weld Residual Polynomials:** Importing non-self-equilibrating upper-bound weld envelopes into unconstrained meshes causes artificial Step-0 elastic relaxation. *Mitigation:* Strip membrane and bending components to strictly self-equilibrating fields (or model matching structural restraint) in `BM-05` fixtures.

## Additional Resources

*   [Doc01_ffs_level3_warp3d_to_rust_spec.md](../Doc01_ffs_level3_warp3d_to_rust_spec.md) (`DOC-01` master specification and §5 crate architecture)
*   [gap_analysis_doc02.md](../gap_analysis_doc02.md) (`DOC-02` Layer 1A reuse & zero-edit boundary)
*   [benchmark_verification_plan_doc06.md](../benchmark_verification_plan_doc06.md) (`DOC-06 Rev 4` verification gates, tolerances, and 3-tier CI policy)
*   [Phase 1A_1B Verification Benchmarks.md](../Phase%201A_1B%20Verification%20Benchmarks.md) (analytical, EPRI, Wang, and NUREG/CR-6317 oracle tables)
*   [phase0_layer1a_reuse_gate.md](./phase0_layer1a_reuse_gate.md) (Phase 0 Layer 1A reuse gate and surgical patch contracts at `326ec9a6`)
*   [phase1b_implementation_plan.md](../Implementation%20Plan/phase1b_implementation_plan.md) (Phase 1B stage-by-stage execution roadmap, to be aligned with this design)
*   WARP3D 18.5.0 Fortran reference source (`mod_jintegral.f`, `didriv.f`–`dicmj.f`, `verification/run_J_tests.py`)

## Future Improvements

*   **Layer 2 API 579-1 / ASME FFS-1 Part 9 Level 3 Engine (`crates/ffs_part9`):** Consume `FractureStepResult` histories to implement Option 1/2/3 (Method A/B/C) FAD, §9G.5 Direct Driving Force, and Annex 9H $T$-stress constraint (Phase 4), followed by Method D ductile tearing stability and non-Annex-9H $J$–$Q$ triaxiality (Phase 5).
*   **Finite-Strain `InitialStateJ7J8` Support:** Add 9-component displacement-gradient ($\nabla u$) halo extrapolation matching WARP3D `dielem_a.f:910-912` if Layer 2 later requires large-strain crack-tip blunting combined with Step-0 residual stress.
*   **Phase 5 Constitutive & Thermal Extensions:** Add `mm02.f` Ramberg–Osgood deformation plasticity parity, temperature-dependent $E(T)/\sigma_y(T)$ tables, and hardened-state Step-0 history seeding ($\bar{\varepsilon}_p^0, \alpha^0$) after Phases 1B–4 exit.
*   **Native Polynomial Surface Pressure in Upstream `fieldcraft-model`:** If a future `fieldcraft-WARP3D` release adds native spatially varying face pressures, retire `apply_consistent_face_tractions` inside `snapshot/fieldcraft.rs` without changing `FractureContext` or downstream modules.

--------------------------------------------------------------------------------

## Detailed Implementation Plan

All changes execute strictly inside `Fracture-Mechanics-in-Rust` (`./`) in five sequential stages (`Stage 0`–`Stage 4`). Zero files are modified in `fieldcraft-WARP3D` (`326ec9a6`), and `.cargo/config.toml` (`Slot 5`, `sccache`, `incremental = false`, `jobs = 8`) stays untouched and untracked.

### Target Files to Create/Modify

#### Stage 0 — Workspace Scaffolding, Snapshot Boundary & Fixture Infrastructure

##### 1. `./Cargo.toml` (Modify)
*   **Type / Scope:** Workspace root Cargo manifest.
*   **Proposed Changes:** Convert the root manifest to a Cargo workspace (`[workspace] members = [".", "crates/fracture_engine"]`), centralize `[workspace.package]` (`edition = "2024"`, `rust-version = "1.95"`) and `[workspace.dependencies]` (`fem`, `model`, `solver` pinned to `ExMonsterJoker/fieldcraft-WARP3D` `rev = "326ec9a6"`, `serde` with `derive`, `serde_json`), and retain `[[test]] name = "layer1a_reuse_gate"` at `test/layer1a_reuse_gate/main.rs` unchanged.

##### 2. `./crates/fracture_engine/Cargo.toml` (Create)
*   **Type / Scope:** Library crate manifest (`crates/fracture_engine`).
*   **Proposed Changes:** Inherit `edition` and `rust-version` from workspace; depend on `fem`, `model`, `serde`, and `serde_json` under `[dependencies]`; place `solver`, pure-Rust `flate2` (`default-features = false, features = ["rust_backend"]`), and pure-Rust `sha2` strictly under `[dev-dependencies]`.

##### 3. `./crates/fracture_engine/src/lib.rs` (Create)
*   **Type / Scope:** Crate root & public API facade.
*   **Proposed Changes:** Enforce `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`; declare the acyclic submodule tree (`pub mod snapshot; pub mod frame; pub mod domain; pub mod interaction;`) and root modules (`mod assemble; pub mod driver; pub mod result;`); define `FractureError` (covering `InhomogeneousElasticDomain`, `UnsupportedFiniteStrainCombination`, `CombinedFaceTractionAndThermal`, `MechanicalOnlyViolation`, `InvalidBaselineIncrement`, `UnsupportedLoadSchedule`, `StepLoadLimitExceeded`, `UnsupportedTangentialTractionInTStress`, `InsufficientRings`, `DegenerateFront`, `RulePointCountMismatch`, `SnapshotError(fem::Error)`).

##### 4. `./crates/fracture_engine/src/snapshot/mod.rs` & `./crates/fracture_engine/src/snapshot/context.rs` (Create)
*   **Type / Scope:** Leaf snapshot contract and ephemeral cache.
*   **Proposed Changes:** Define concrete `BTreeMap`-backed `FractureContext` (`nodes`, `elements` with `model::ElementKind`, resolved `fem::quadrature::Rule`, and `(e, nu)`, explicit `crack_faces: Vec<CrackFaceLoad>`, and `initial_stress_active: bool`) plus `DomainSubsetCache` querying `snap.element_gauss_points(elem_label)` once per unique `Ring 1..=N+1` element in sorted `elem_label` order and validating `pts.len()` against `Rule`.

##### 5. `./crates/fracture_engine/src/snapshot/fieldcraft.rs` (Create)
*   **Type / Scope:** Isolated `fieldcraft-model` adapter and polynomial crack-face helper.
*   **Proposed Changes:** Implement `FieldCraftContext::from_model` (reading uniform `model::Load::Pressure`/`Load::Traction` via `ElementKind::faces()` and validating/evaluating `NonlinearStatic::load_paths`), `FaceTractionField`, `apply_consistent_face_tractions(&mut model, &mut step, &faces, &field)` (4×4 Gauss `model::nodal::face_points`, skipping `[0.0; 3]` nodal forces, checking `MAX_STEP_ITEMS = 10_000`, registering named node sets via `model.add_set` and `Load::Force` via `model.add_load`, inserting load names into `step.loads`, returning `CrackFaceTractionSet`), and `FieldCraftContext::from_model_with_tractions`.

##### 6. `./crates/fracture_engine/src/snapshot/baseline.rs` & `./crates/fracture_engine/src/snapshot/analytical.rs` (Create)
*   **Type / Scope:** Residual baseline DTO and `BM-01a` analytical test double.
*   **Proposed Changes:** Implement immutable `InitialStateBaseline` (`captured_increment`, `captured_load_factor`, `element_gp_counts`, `w_plastic_0` over `Ring 1..=N+1`) with `capture(&PreparedDomain, &dyn GaussPointSnapshot)` and validation helpers; implement `AnalyticalSnapshot` (`GaussPointSnapshot` test double injecting exact `(F, sigma, W_e,0, W_p,0, eps_th, eps_0, u)` for `BM-01a`).

##### 7. `./crates/fracture_engine/tests/common/mod.rs` (Create)
*   **Type / Scope:** Shared integration test helpers and fixture loader.
*   **Proposed Changes:** Implement `observed_order_p`, `three_grid_gci` (ASME V&V 10.1 §7.1–§7.2), `ring_spread`, minimal procedural straight Hex8/Hex20 builders (5-ring crack tube, SECP, center-cracked plate), and a centralized workspace-root loader decoding `.json.gz` static meshes via `flate2` (`miniz_oxide`) and verifying SHA-256 digests via `sha2` against the fixture manifests.

##### 8. `./test/fixtures/meshes/manifest.json` & `./test/fixtures/warp3d_golden/manifest.json` (Create)
*   **Type / Scope:** Checked-in static fixture provenance manifests and compressed fixtures (`*.json.gz`, `*.json`).
*   **Proposed Changes:** Store GCI-qualified `.json.gz` Hex20 meshes (`BM-01b`, `BM-01` 3-grid triplet enforcing $r_{\text{box}} < a^2/c$, `BM-02`, `BM-03`, `BM-04` cylinder, `BM-05` weld, `BM-06` 3-grid triplet + SE(B), `BM-06a` blunt-notch, `BM-06b` pipe) capped at `<= 25 MiB` total with SHA-256 digests; store offline-extracted JSON golden fixtures seeded strictly from homogeneous isotropic WARP3D 18.5.0 decks (`test63`, `test87` [Tier 2/3], `test18`, `test50`, `run_J_tests.py` `testA`–`testR`), plus optional negative guard inputs (`test54`, `test61`).

--------------------------------------------------------------------------------

#### Stage 1 — Crack-Front Frames, Rings, `q`-Fields, Hex20 Extrapolation & Linear-Elastic Domain $J$ (`DOC-01` Phase 1)

##### 9. `./crates/fracture_engine/src/frame/{mod.rs,front.rs,triad.rs,curvature.rs,front_area.rs}` (Create)
*   **Type / Scope:** Crack-front geometry, local orthonormal frames, curvature, and front area (`distup.f`, `dimrot.f`, `di1dsf.f`, `difrar.f`).
*   **Proposed Changes:**
    *   `front.rs`: Order open and closed-loop front node sequences, track Hex20 mid-side nodes, cluster coincident tip nodes within box tolerance, validate `SymmetryPlane` alignment.
    *   `triad.rs`: Construct right-handed $(X_1, X_2, X_3)$ frames using typed `AdvanceHint::{Direction, AwayFromPoint, PerStation}` (holding $X_2$ fixed, flipping $X_3$ if $X_1 \cdot \text{hint} < 0$) and optional `tangent_override`; centralize global-to-local vector and canonical Voigt `(xx, yy, zz, xy, xz, yz)` tensor transforms reusing `fem::rotation` and `fem::frame`.
    *   `curvature.rs`: Circle-radius fit and 4th-order spline curvature with $|\kappa L_{\text{seg}}| \le 10^{-6}$ straightness branch, plus front tangential strain $\varepsilon_{33}(s)$ (`di_calc_e33`).
    *   `front_area.rs`: 1D linear/parabolic virtual advance area $A_q = \int q(s)\,ds$.

##### 10. `./crates/fracture_engine/src/domain/{mod.rs,rings.rs,q_field.rs,extrap.rs,j_integral.rs}` (Create)
*   **Type / Scope:** Domain topology, `q`-field generation, halo extrapolation, and small-strain $\bar{J}_{\text{mech}}$ (`diexp4.f`, `di1dsf.f`, `dielem_a.f`).
*   **Proposed Changes:**
    *   `rings.rs` & `q_field.rs`: Node-sharing BFS expanding `Ring 1..=N+1` (truncated at mesh boundaries without error); `QProfile::{UniformFrontAdvance, PointwiseStation}` (collinear validation for Type 4; corner-node default, linear/quadratic front `q`, and `dieliq` mid-side linearization for Types 1–3).
    *   `extrap.rs`: Precomputed static $20 \times 27$ Hex20 serendipity least-squares matrix $(A^T A)^{-1} A^T$ for `Rule::Hex(3)` and exact $8 \times 8$ trilinear inverse for `Rule::Hex(2)`, applied uniformly across the `Ring 1..=N+1` halo and differentiated via `fem::shape` isoparametric derivatives.
    *   `j_integral.rs`: Deterministic small-strain $\bar{J}_{\text{mech}}$ volume quadrature in sorted `elem_label` and GP order.

##### 11. `./crates/fracture_engine/src/{result.rs,assemble.rs,driver.rs}` (Create)
*   **Type / Scope:** Versioned result DTOs, ring summation, and stateless driver (`dicmj.f`, `didriv.f`).
*   **Proposed Changes:** Define `DomainConfig`, `KinematicsMode`, `PlaneConstraint`, `SymmetryPlane`, `ResidualFormulation`, `StepMetadata`, `FractureStepResult` (`schema_version`), `StationResult`, `RingJTerms`, and `InteractionOutcome`; implement `PreparedDomain::new` (enforcing `InhomogeneousElasticDomain`, `max_ring >= 2`, and static `UnsupportedFiniteStrainCombination`), `evaluate_j`, $X_2$ symmetry `2.0` scaling, $A_q$ normalization, signed `k_j`, and configurable `summary_ring_range`.

##### 12. `./crates/fracture_engine/tests/{bm01a_code_verif.rs,bm01c_q_symmetry.rs,bm01b_closed_loop.rs,bm01_surface_crack.rs}` (Create)
*   **Type / Scope:** Stage 1 verification integration tests (`DOC-06 Rev 4`).
*   **Proposed Changes:** Implement `BM-01a` (Williams $J$ `< 0.05%`, rotation `< 0.01%`, 3-mesh curved $p_{\text{obs}}$, Hex8/Hex20 polynomial $\partial W/\partial X_1$ `< 1e-11`), `BM-01c` (symmetry `< 1e-10`, Type 4 vs. 1–3 `< 0.2%`, lin vs. quad `< 0.5%`, $\nu = 0.0$ vs. $\nu = 0.30$ Benthem vertex), `BM-01b` (Mode I penny & elliptical `< 0.5%`, exact $R = a$, 3-mesh $p_{\text{obs}}$ within $\pm 15\%$), and `BM-01` (semi-elliptical 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$, Raju-Newman `< 1.5%`, Newman-Raju `< 3.0%`, WARP3D `< 0.5%`).

--------------------------------------------------------------------------------

#### Stage 2 — Crack-Face Surface Integrals & Mechanical Interaction Integrals (`DOC-01` Phase 2)

##### 13. `./crates/fracture_engine/src/domain/face_j.rs` (Create)
*   **Type / Scope:** Crack-face surface $J$ quadrature (`dielem_c.f`).
*   **Proposed Changes:** Integrate $\bar{J}_{\text{face}} = -\int_{A_{\text{cf}}} t_j (\partial u_j/\partial X_1) q\,dA$ over explicit `(elem_label, face_idx)` lists with 4×4 Gauss quadrature (`fem::quadrature::gauss_legendre(4)`), verify outward normal orientation against local $X_2$, evaluate per-load `load_paths` scale factors, and enforce `CombinedFaceTractionAndThermal`.

##### 14. `./crates/fracture_engine/src/interaction/{mod.rs,polar.rs,aux_fields.rs,face_i.rs,m_integral.rs}` (Create)
*   **Type / Scope:** Mechanical interaction integrals (`dielem_b.f`, `dielem_c.f`).
*   **Proposed Changes:**
    *   `polar.rs`: Orthogonal closest-point projection onto straight/curved crack fronts to compute $(r, \theta)$ and local curvature $\kappa(s)$.
    *   `aux_fields.rs`: Exact Williams Modes I, II, III and unit-point-force ($f = 1.0$) $T$-stress auxiliary fields with Walters, Paulino & Dodds (2005) / Gosz & Moran (2002) curvature derivative terms.
    *   `face_i.rs`: `L603` front-edge face node reordering ($\eta = -1$ on crack front), 4×4 Gauss quadrature with Duffy quadratic singularity mapping $\eta = ((\eta_g + 1)/\sqrt{2})^2 - 1$ on non-quarter-point Ring-1 faces, and `UnsupportedTangentialTractionInTStress` guard for nonzero $|t_1|$ in $T_{11}$ `I_face`.
    *   `m_integral.rs`: Two-state interaction volume integrand and surface combination.

##### 15. `./crates/fracture_engine/src/{assemble.rs,driver.rs,result.rs}` (Modify)
*   **Type / Scope:** Mode decomposition, mechanical-only guards, and `evaluate_all` facade (`dicmj.f`, `didriv.f`).
*   **Proposed Changes:** Add `evaluate_interaction` and `evaluate_all`; enforce `MechanicalOnlyViolation` (all 6 triggers including unit-safe `w_plastic_0` and `initial_stress_active`) and reject `KinematicsMode::FiniteStrain` on `evaluate_interaction`; compute $(K_I, K_{II}, K_{III}, T_{11}, T_{33})$, `j_from_k`, and `energy_consistency_rel_err` in `InteractionStationResult`.

##### 16. `./crates/fracture_engine/tests/{bm01a_code_verif.rs,bm01b_closed_loop.rs}` (Modify) & `./crates/fracture_engine/tests/{bm02_mixed_mode.rs,bm03_tstress_face.rs}` (Create)
*   **Type / Scope:** Stage 2 verification gates.
*   **Proposed Changes:** Extend `BM-01a` with simultaneous $(K_I, K_{II}, K_{III}, T_{11}, T_{33})$ (`< 0.05%`) and `BM-01b` with penny $T_{11}/\sigma = -(1+2\nu)/2$ (`< 0.5%`) and tilted/elliptical shear (`< 1.0%`); add `BM-02` (slanted + curved Walters/Gosz-Moran cracks, energy consistency `< 0.5%`, published SIFs `< 1.0%`, WARP3D `< 0.5%`) and `BM-03` (uniform/linear/parabolic/cubic crack-face pressure via `apply_consistent_face_tractions` + `CrackFaceTractionSet`, Wang/Lewis-Wang `< 1.5%`, superposition shift `< 0.5%`).

--------------------------------------------------------------------------------

#### Stage 3 — Thermal `J6`, Mutually Exclusive Residual `J7+J8`/`J6`, Small-Strain EPFM & Finite-Strain PK1 $V_0$ (`DOC-01` Phase 3)

##### 17. `./crates/fracture_engine/src/{domain/extrap.rs,domain/j_integral.rs,driver.rs}` (Modify)
*   **Type / Scope:** Thermal, residual-stress, EPFM, and finite-strain domain $J$ (`dielem_a.f`, `di1dsf.f`, `didriv.f`).
*   **Proposed Changes:** Extend `domain/extrap.rs` to halo-extrapolate $\varepsilon^{\text{th}}$, $\varepsilon^0$, and small-strain total strain $\varepsilon$; implement `ResidualFormulation::{None, EigenstrainGradient, InitialStateJ7J8}` (distinguishing `baseline: None` for open-crack Step 0 from `baseline: Some(b)` validated with `snap.increment() > b.captured_increment` and `element_gp_counts`, `omit_j7_j8_front_elems = true` on Ring 1, disabling explicit `J6` under `InitialStateJ7J8`, rejecting mixed inputs); expose `include_j_therm`/`include_j_init` ablation toggles; add `KinematicsMode::FiniteStrain` PK1 $V_0$ branch via `fem::snapshot::pk1_stress` and runtime `UnsupportedFiniteStrainCombination` backstop checking `eps_thermal`/`eps_initial`.

##### 18. `./crates/fracture_engine/tests/{bm04_thermal.rs,bm05_residual.rs,bm06_epfm.rs}` (Create)
*   **Type / Scope:** Stage 3 thermal, residual-stress, EPFM, and finite-strain gates (`step.output` left empty on observer runs).
*   **Proposed Changes:**
    *   `bm04_thermal.rs`: Isothermal thermal-shock SECP & hollow cylinder (`J_therm` OFF diverges `> 15%`, ON spread `< 1.0%`, weight-function `< 1.5%`, WARP3D `< 1.0%`).
    *   `bm05_residual.rs`: Step-0 $P_2$/cosine SECP (`baseline: None` at Step 0 preserving $W_{p,0}$ and recovering non-zero $J_{I,\text{res}}$), Gadallah butt-weld (`< 1.5%`), and `BM-05b` non-monotonic `NonlinearStatic::load_path` (`0 -> 1.0 -> 0.5 -> 1.1`, omitting $J_{\text{init}}$ diverges `> 30%`, Rings 2–6 spread `< 2.0%`, `evaluate_all` returns `InteractionOutcome::Inapplicable`).
    *   `bm06_epfm.rs`: `BM-06` 1T C(T) 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$ + SE(B) (`Flow::Table` $N \ge 50$ vs. WARP3D `mises` `< 0.65%` C(T) / `< 1.5%` SE(B), NUREG/CR-6317 `< 2.0%`; `mm02.f` deferred to Phase 5 per `DOC-06 §3.7`), `BM-06a` 40-step finite-strain blunt-notch SSY ($R = 300\,000\,b_0$ to $K_I/(\sigma_0\sqrt{b_0}) = 80$, custom `summary_ring_range` $r > 5\delta_t$, spread `< 1.0%`, vs. $K_I^2/E'$, WARP3D, and Hex8 `hybrid` vs. Hex20 `< 1.5%`), and `BM-06b` small-strain pressurized pipe ($a/c = 0.4$) bore + crack-face pressure (`API 579-1` Table 9B.12 `< 2.5%`, WARP3D `mises` `< 1.5%`, `API 579-A (2025)` Table 6 cross-check, `mm02.f` & `a/c = 1/3` deferred per `DOC-06 §3.7`).

--------------------------------------------------------------------------------

#### Stage 4 — Three-Tier CI, Determinism/Guard Audit & Documentation Sync

##### 19. `./crates/fracture_engine/tests/{stage0_scaffolding.rs,bm01a_code_verif.rs}` (Determinism & Negative Guards)
*   **Type / Scope:** Tier 1 determinism & negative guard verification suite.
*   **Proposed Changes:** Assert `0` ULP bit-identity across repeated evaluations on the same architecture (`bm01a_code_verif`); verify negative tests for `InhomogeneousElasticDomain` (including optional `test54`/`test61` FGM guard), `UnsupportedFiniteStrainCombination` (static + runtime `eps_thermal`/`eps_initial` + `evaluate_interaction`), `CombinedFaceTractionAndThermal`, `MechanicalOnlyViolation` (all 6 triggers), `InvalidBaselineIncrement`, `UnsupportedLoadSchedule`, `StepLoadLimitExceeded`, and `UnsupportedTangentialTractionInTStress` (`stage0_scaffolding`).

##### 20. `./.github/workflows/{ci-tier1.yml,ci-tier2-pr.yml,ci-tier3-nightly.yml}` (Create), `./crates/fracture_engine/examples/vv_report.rs` (Create), & `./.github/workflows/phase0_ci.yml` (Delete)
*   **Type / Scope:** Three-tier GitHub Actions Linux CI (`DOC-06 Rev 4` §4), provenance report emitter, and Phase 0 workflow retirement.
*   **Proposed Changes:**
    *   `ci-tier1.yml` (push to `main`/`develop` & PR, `< 30 s`, Rust `>= 1.95`, `--release --locked`): run `layer1a_reuse_gate`, `fracture_engine --lib`, `stage0_scaffolding`, `bm01a_code_verif`, `bm01c_q_symmetry`, and `cargo clippy --workspace --all-targets --locked -- -D warnings`.
    *   `ci-tier2-pr.yml` (PRs to `develop`/`main`): run `BM-01b`, full `BM-01c`, and `BM-01`–`BM-05` + WARP3D golden JSON parity.
    *   `examples/vv_report.rs`: minimal, single-purpose provenance emitter binary (`cargo run -p fracture_engine --release --locked --example vv_report`) that reads both fixture manifests and Tier 1–3 test summary outputs directly (no generic reporting framework) to emit workspace and `fieldcraft-WARP3D` Git SHAs, fixture SHA-256 digests, and benchmark metrics into `artifacts/vv_report.json` and `artifacts/vv_report.md`.
    *   `ci-tier3-nightly.yml` (nightly/tags/`workflow_dispatch`): run `bm00f` 50k/100k DOF RSS, 3-grid GCI suites (`BM-01`, `BM-06`), `BM-01b` $p_{\text{obs}}$, `BM-05b`, `BM-06`–`BM-06b`, then invoke `cargo run -p fracture_engine --release --locked --example vv_report` and upload `artifacts/vv_report.json` and `artifacts/vv_report.md`.
    *   Delete `phase0_ci.yml` once `ci-tier1.yml` and `ci-tier3-nightly.yml` assume full ownership of `layer1a_reuse_gate` and `bm00f`.

##### 21. `./Docs/Implementation Plan/phase1b_implementation_plan.md`, `./Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md`, `./Docs/gap_analysis_doc02.md`, & `./AGENTS.md` (Modify)
*   **Type / Scope:** Governance and workspace documentation synchronization.
*   **Proposed Changes:** Update `phase1b_implementation_plan.md` to mirror this design's 4-submodule DAG, `FractureContext`, `PreparedDomain`, `ResidualFormulation`, `.json.gz` fixtures, and 21-item file layout; sync `DOC-01` §3.2 module names to match §5's 4 submodules; update `DOC-02` Phase 1B status notes; update `AGENTS.md` Layer 1A commit pointer (`eeea6683` -> `326ec9a6`) and crate-scoped `fracture_engine` test commands.

--------------------------------------------------------------------------------

### Verification Plan

*   **Compilation & Build (WSL 2 `Slot 5` with `sccache` and Linux CI, Rust `>= 1.95`):**
    *   `cargo check --workspace --all-targets --locked --message-format=short`
*   **Static Analysis & Linting:**
    *   `cargo clippy --workspace --all-targets --locked -- -D warnings` — zero warnings; zero violations of `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`.
*   **Phase 0 Non-Regression Gate:**
    *   `cargo test --locked --test layer1a_reuse_gate --release --message-format=short` — all tests pass with zero modifications to `fieldcraft-WARP3D@326ec9a6`.
*   **Tier 1 Unit & Code-Verification Suite (`< 30 s`):**
    *   `cargo test -p fracture_engine --lib --locked --message-format=short`
    *   `cargo test -p fracture_engine --test stage0_scaffolding --test bm01a_code_verif --test bm01c_q_symmetry --release --locked --message-format=short`
*   **Tier 2 Reference & WARP3D Parity Suite (release profile):**
    *   `cargo test -p fracture_engine --release --locked --test bm01b_closed_loop --test bm01_surface_crack --test bm02_mixed_mode --test bm03_tstress_face --test bm04_thermal --test bm05_residual --message-format=short`
*   **Tier 3 Heavy EPFM, 3-Grid GCI & Provenance Suite (`--ignored`, release profile):**
    *   `cargo test -p fracture_engine --release --locked --test bm01b_closed_loop --test bm01_surface_crack --test bm05_residual --test bm06_epfm -- --ignored --message-format=short`
    *   `cargo run -p fracture_engine --release --locked --example vv_report` — verify checked-in `test/fixtures/meshes/` total size `<= 25 MiB`, verify all `sha2` digests in both fixture manifests, and emit `artifacts/vv_report.json` and `artifacts/vv_report.md`.

--------------------------------------------------------------------------------

*Drafted with EGM*
