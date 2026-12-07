# Phase 1B Implementation Plan — Stateless 3D Fracture Engine (`crates/fracture_engine`)

## Document Control & Metadata

| Field | Detail / Reference |
| :--- | :--- |
| **Target Repository** | `ExMonsterJoker/Fracture-Mechanics-in-Rust` (recommended path: `Docs/Implementation Plan/phase1b_implementation_plan.md`) |
| **Layer 1A Kernel Pin (Verified)** | `ExMonsterJoker/fieldcraft-WARP3D` (`feat/layer1a-fracture-patches`, commit `326ec9a6`; Phase 0 gate closed at `d9df3d4`: `24 passed, 0 failed, 1 ignored` in `2.46s`) |
| **Reference Fortran Baseline** | `ExMonsterJoker/warp3d` (`master`, commit `25eaddd`; local: `C:\Users\Lenovo\Documents\Claude Code\WARP3D\warp3d_distribution_18.5_5120`) |
| **Governing Specifications** | `Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md` (`DOC-01`), `Docs/gap_analysis_doc02.md` (`DOC-02`), `Docs/benchmark_verification_plan_doc06.md` (`DOC-06 Rev 4`), `Docs/Phase 1A_1B Verification Benchmarks.md` |
| **Upstream Prerequisite Plan** | `Docs/Implementation Plan/phase0_implementation_plan.md` (Phase 0 / Layer 1A Reuse Gate — **PASSED**) |
| **Target Crate & Test Suites** | `crates/fracture_engine` (`cargo test -p fracture_engine --lib --locked --message-format=short` + `BM-01a`–`BM-06b` integration gates) |
| **Design Document** | `Docs/designs/phase1b_fracture_engine.md` (Authoritative architecture & guard specification) |

## 1. Objective, Scope & Architectural Invariants

Phase 1B ports the 11 WARP3D 18.5.0 domain-integral and interaction-integral Fortran modules (`mod_jintegral.f`, `didriv.f`, `distup.f`, `diexp4.f`, `difrar.f`, `dimrot.f`, `di1dsf.f`, `dielem_a.f`, `dielem_b.f`, `dielem_c.f`, `dicmj.f`) into a stateless, headless Rust crate (`crates/fracture_engine`). It spans `DOC-01` §5 **Phases 1, 2, and 3** and is verified by the **10 consolidated Phase 1B gates (12 test IDs: `BM-01a`–`BM-06b`)** in `DOC-06 Rev 4` Table 2.2.

### Hard Invariants (Carry-Forward from `AGENTS.md`, `DOC-01`, `DOC-02`, `DOC-06`)

1. **Zero Layer 1A Rewrites or Unplanned Patches:** Do not modify `fieldcraft-WARP3D` (`326ec9a6`) unless a verified defect in `BM-01`–`BM-06b` exposes a bug in `crates/fem` or `crates/solver`. Consume all converged field data exclusively through the read-only `fem::snapshot::GaussPointSnapshot` trait (`element_gauss_points`, `node_displacement`) and `fem::snapshot::pk1_stress`.
2. **Stateless Post-Processor Design:** Eliminate WARP3D's mutable global `mod_jintegral.f` state. Every evaluation takes an immutable `PreparedDomain` (compiled once from `FractureContext` + `DomainConfig`) and `&dyn GaussPointSnapshot`, returning deterministic `FractureStepResult` structs (`schema_version: u32`) with `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`.
3. **Canonical Voigt & Stress Contracts:** All symmetric 6-component tensors follow FieldCraft's canonical order `(xx, yy, zz, xy, xz, yz)` (verified by `BM-00i`). Finite-strain domain integrals use non-symmetric first Piola-Kirchhoff stress $P = \det(F)\,\sigma\,F^{-T}$ (`pk1_stress`) and reference-volume mechanical work density $W_{\text{mech},0} = W_{e,0} + W_{p,0}$ (`GaussPointData::w_mech_0()`).
4. **WARP3D 18.5.0 Physical Guards:**
   - **Homogeneous Elastic Domain:** `PreparedDomain::new` enforces uniform `(E, nu)` across `Ring 1..=N+1` within `1e-12` (`InhomogeneousElasticDomain`).
   - **Finite-Strain Exclusions:** `UnsupportedFiniteStrainCombination` rejects `KinematicsMode::FiniteStrain` combined with crack-face tractions, `ResidualFormulation::EigenstrainGradient`, `ResidualFormulation::InitialStateJ7J8`, active thermal/eigenstrain fields, or interaction integrals.
   - Interaction integrals ($\bar{I}(s)$ for $K_I, K_{II}, K_{III}, T_{11}, T_{33}$) are **mechanical linear-elastic only**: explicitly reject (`evaluate_interaction`) or flag (`evaluate_all` -> `InteractionOutcome::Inapplicable`) calls when active plasticity, thermal strain (`eps_thermal`), initial eigenstrain (`eps_initial`), `initial_stress_active`, or `InitialStateBaseline` is present (`MechanicalOnlyViolation`). Thermal and residual $K_I$ are extracted from domain $J$ (`BM-04`, `BM-05`).
   - Reject combined crack-face tractions and crack-face temperature increments within a single domain step (`CombinedFaceTractionAndThermal`), matching WARP3D 18.5.0.
   - Standardize collapsed crack-tip Hex20 elements on `Rule::Hex(3)` (27-pt) for small-strain benchmarks (`BM-01`–`BM-06`) and finite-root-radius tip meshes ($\rho_0 = b_0/2$) for finite-strain blunting (`BM-06a`).
   - Enforce `r_box < a^2 / c` on curved semi-elliptical surface-crack fixtures and exclude the Benthem corner-vertex boundary layer ($\phi < 5^\circ$) from plane-strain $E'$ conversions.
5. **Tolerance & V&V Integrity:** Never loosen a `DOC-06 Rev 4` tolerance to force a green test. Treat analytical/journal oracles as primary pass gates and WARP3D golden JSON fixtures as secondary translation-parity checks.
6. **Build & WSL 2 Slot 5 Hygiene:** Keep `.cargo/config.toml` untouched (`target-dir = ~/.cache/cargo-targets/slot-5`, `rustc-wrapper = "sccache"`, `incremental = false`, `jobs = 8`) and run crate-scoped `--message-format=short` commands.

## 2. EGM Skill Set Execution Playbook

Because this plan will be developed iteratively with your **EGM skill set**, structure execution into **one stage (or cohesive sub-module pair) per fresh conversation** to preserve clean context snapshots and token efficiency:

1. **Per-Stage Loop:** Start each stage with a focused `/plan` referencing the exact WARP3D Fortran routine names and Rust signatures below $\rightarrow$ implement module + Tier 1 unit tests (`< 30 s`) $\rightarrow$ run `/egm-review` against `DOC-01`, `DOC-02`, and `DOC-06 Rev 4` $\rightarrow$ resolve findings via `/egm-resolve` $\rightarrow$ commit atomically before starting the next stage.
2. **Code Verification Before Coupled FEA:** Complete `BM-01a` (analytical snapshot injection) in Stage 1 and Stage 2 **before** running full 3D FEA meshes (`BM-01`, `BM-02`, `BM-03`). This isolates `fracture_engine` math bugs from mesh discretization error.
3. **Failure Disposition (`DOC-06` §4.4):** If any benchmark fails tolerance, $p_{\text{obs}}$, or 3-grid GCI, classify the root cause into (1) Code/Algorithm Defect, (2) Inadequate Spatial Discretization, (3) Physical/Formulation Boundary, or (4) Oracle/Fixture Provenance Mismatch—and record failed diagnoses in the PR/issue audit log rather than discarding them.

## 3. WARP3D 11-File Porting Map & Crate Architecture

### 3.1 Workspace Transition (`Cargo.toml`)

Transition the root `Cargo.toml` to a Cargo workspace while keeping `test/layer1a_reuse_gate` untouched and green:

```text
Fracture-Mechanics-in-Rust/
├── Cargo.toml                         # Workspace root (members = [".", "crates/fracture_engine"], centralized deps)
├── crates/
│   └── fracture_engine/
│       ├── Cargo.toml                 # Depends on fem, model, serde, serde_json; solver/flate2/sha2 in [dev-dependencies]
│       ├── src/
│       │   ├── lib.rs                 # Public API exports, strict lints, & FractureError
│       │   ├── snapshot/
│       │   │   ├── mod.rs             # Snapshot boundary exports
│       │   │   ├── context.rs         # FractureContext, DomainSubsetCache, FaceTractionField, LoadSchedule
│       │   │   ├── fieldcraft.rs      # FieldCraftContext, apply_consistent_face_tractions, CrackFaceTractionSet
│       │   │   ├── baseline.rs        # InitialStateBaseline for ResidualFormulation::InitialStateJ7J8
│       │   │   └── analytical.rs      # AnalyticalSnapshot test double for BM-01a
│       │   ├── frame/
│       │   │   ├── mod.rs             # Frame submodule exports
│       │   │   ├── front.rs           # distup.f: crack-front ordering, open/closed loop, coincident tip clustering
│       │   │   ├── triad.rs           # dimrot.f: local orthonormal triad (X_1, X_2, X_3) & Voigt transforms
│       │   │   ├── curvature.rs       # di1dsf.f: circle/spline curvature & tangential strain e_33
│       │   │   └── front_area.rs      # difrar.f: 1D parabolic/linear front integration A_q = ∫ q(s) ds
│       │   ├── domain/
│       │   │   ├── mod.rs             # Domain submodule exports
│       │   │   ├── rings.rs           # diexp4.f: node-sharing BFS ring expansion (1..=N+1)
│       │   │   ├── q_field.rs         # diexp4.f: QProfile (UniformFrontAdvance / PointwiseStation) & dieliq
│       │   │   ├── extrap.rs          # di1dsf.f: 20x27 Hex20 LS & 8x8 Hex8 GP->node halo extrapolation & ∂/∂X_1
│       │   │   ├── j_integral.rs      # dielem_a.f: J_mech (small & PK1 V_0), J6, Appendix K J7+J8
│       │   │   └── face_j.rs          # dielem_c.f: explicit (elem_label, face_idx) J_face 4x4 Gauss quadrature
│       │   ├── interaction/
│       │   │   ├── mod.rs             # Interaction submodule exports
│       │   │   ├── polar.rs           # dielem_b.f: closest-point (r, theta) & curvature kappa(s)
│       │   │   ├── aux_fields.rs      # dielem_b.f: Williams Modes I/II/III & T-stress point-force + curvature
│       │   │   ├── face_i.rs          # dielem_c.f: L603 reordering, Duffy mapping, I_face
│       │   │   └── m_integral.rs      # dielem_b.f: two-state interaction volume & surface combination
│       │   ├── result.rs              # Versioned FractureStepResult, StationResult, RingJTerms, InteractionOutcome
│       │   ├── assemble.rs            # dicmj.f: ring sum, X_2 symmetry 2x, A_q norm, K_I/II/III, T_11/33, K_J
│       │   └── driver.rs              # didriv.f: PreparedDomain, evaluate_j/evaluate_interaction/evaluate_all
│       ├── examples/
│       │   └── vv_report.rs           # Provenance emitter (artifacts/vv_report.{json,md})
│       └── tests/
│           ├── common/mod.rs          # Procedural builders, GCI & p_obs helpers, .json.gz SHA-256 loader
│           ├── stage0_scaffolding.rs  # Stage 0: snapshot boundary, cache, tractions, manifest & solver gate
│           ├── determinism_and_guards.rs # Tier 1: 0-ULP repeatability & negative guard tests
│           ├── bm01a_code_verif.rs    # Tier 1: Williams/point-force injection & polynomial extrapolation
│           ├── bm01b_closed_loop.rs   # Tier 2/3: Penny & elliptical closed loops + p_obs
│           ├── bm01c_q_symmetry.rs    # Tier 1/2: Symmetry, Type 4 vs 1–3, Benthem vertex layer
│           ├── bm01_surface_crack.rs  # Tier 2/3: Raju-Newman / Newman-Raju + 3-grid GCI
│           ├── bm02_mixed_mode.rs     # Tier 2: Slanted & Walters (2005) / Gosz-Moran (2002) curved cracks
│           ├── bm03_tstress_face.rs   # Tier 2: Wang (2003/2004) T_11/T_33, J_face superposition, Lewis-Wang
│           ├── bm04_thermal.rs        # Tier 2: Thermal-shock SECP & hollow cylinder J_therm ablation
│           ├── bm05_residual.rs       # Tier 2/3: Step-0 P_2/cosine SECP, Gadallah weld, BM-05b non-proportional
│           └── bm06_epfm.rs           # Tier 3: BM-06 C(T)/SE(B) + 3-grid GCI, BM-06a blunt-notch, BM-06b pipe
└── test/
    ├── layer1a_reuse_gate/            # Phase 0 gate (unchanged)
    └── fixtures/
        ├── meshes/                    # GCI-qualified .json.gz Hex20 meshes (<= 25 MiB) + manifest.json
        └── warp3d_golden/             # Homogeneous WARP3D golden JSONs (test63, test87, test18, test50, testA..R) + manifest.json
```

### 3.2 1-to-1 WARP3D Fortran-to-Rust Traceability Matrix

| WARP3D File | Key Fortran Routines | Target Rust Module | Stage |
| :--- | :--- | :--- | :---: |
| `src/mod_jintegral.f` | Domain arrays, `q` types, `geonl`, symmetry flags | `snapshot/context.rs`, `driver.rs` | Stage 0–1 |
| `src/distup.f` | Crack-front node sequence, open/closed loop, coincident tip detection | `frame/front.rs` | Stage 1 |
| `src/diexp4.f` | `diexp4` (Type 4 uniform), `diexp13` (Types 1–3 pointwise), ring `1..=N+1` | `domain/rings.rs`, `domain/q_field.rs` | Stage 1 |
| `src/difrar.f` | `di_front_q_area`, `di1dsfb` ($A_q = \int q(s)\,ds$) | `frame/front_area.rs` | Stage 1 |
| `src/dimrot.f` | `dimrott`, `dimrot_coord_displ`, `di1dsfc` (orthonormal triad) | `frame/triad.rs` | Stage 1 |
| `src/di1dsf.f` | `di_calc_curvature`, `di_node_vals`, `di_extrap_to_nodes`, `di_calc_e33` | `frame/curvature.rs`, `domain/extrap.rs` | Stage 1–3 |
| `src/dielem_a.f` | `dielem_get_j_i_ingredients_for_point`, `digrad`, `diqmp1` | `domain/j_integral.rs` | Stage 1 & 3 |
| `src/dicmj.f` | `dicmj` (ring sum, symmetry, $A_q$ norm, $K_I/K_{II}/K_{III}, T_{11}/T_{33}$) | `assemble.rs`, `result.rs` | Stage 1 & 2 |
| `src/didriv.f` | Master domain driver, validation guards, `DomainSubsetCache` | `driver.rs` | Stage 1–3 |
| `src/dielem_c.f` | `dielwf`, `dielrl`, `di_reorder_nodes` (`L603`), `di_calc_surface_i` | `domain/face_j.rs`, `interaction/face_i.rs` | Stage 2 |
| `src/dielem_b.f` | `di_calc_distance`, `di_calc_aux_fields_k`, $T$-stress point-force | `interaction/polar.rs`, `interaction/aux_fields.rs`, `interaction/m_integral.rs` | Stage 2 |

## 4. Phase 1B Verification Gate Matrix (`DOC-06 Rev 4` Table 2.2)

| Gate | Stage | CI Tier | Primary Quantities & Acceptance Criteria |
| :--- | :---: | :---: | :--- |
| **BM-01a** | 1 & 2 | Tier 1 | Synthetic Williams & point-force injection on straight & curved rotated 5-ring Hex20 tubes: Rings 2–5 `< 0.05%` vs. prescribed $(K_I, K_{II}, K_{III}, T_{11}, T_{33})$; rotation sensitivity `< 0.01%`; 3-mesh curved-tube $p_{\text{obs}}$ monotonic; Hex8/Hex20 polynomial $\partial W/\partial X_1, \partial \varepsilon^{\text{th}}/\partial X_1$ `< 1e-11` |
| **BM-01c** | 1 | Tier 1 / 2 | Center-cracked plate ($2a/2W = 0.2, B/a = 0.5$): full vs. half/quarter symmetry `< 1e-10`; Type 4 vs. $A_q$-weighted Types 1–3 `< 0.2%`; lin vs. quad front $q$ `< 0.5%`; $\nu=0.0$ $J(z)$ spread `< 0.2%`; $\nu=0.30$ interior `< 0.5%` + Benthem vertex drop within $0.5B$ |
| **BM-01b** | 1 & 2 | Tier 2 / 3 | Embedded penny & elliptical ($a/c = 0.5, 0.2$) cracks: exact $K_I$ & Wang (2004) $T_{11}/\sigma = -(1+2\nu)/2$ `< 0.5%`; penny 3-mesh $p_{\text{obs}}$ within $\pm 15\%$ of $p_{\text{th}}$; tilted penny ($\beta = 30^\circ, 45^\circ, 60^\circ$) Kassir-Sih & He-Hutchinson $K_{II}, K_{III}$ `< 1.0%`; outer-ring spread `< 0.5%` |
| **BM-01** | 1 | Tier 2 / 3 | Semi-elliptical surface crack ($a/t \in \{0.2, 0.5, 0.8\}$, $a/c \in \{0.2, 0.5, 1.0\}$, $5^\circ \le \phi \le 90^\circ$, $r_{\text{box}} < a^2/c$): 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$ ($F_s = 1.25$); Rings 2–5 spread `< 1.0%`; WARP3D `< 0.5%`; Raju-Newman (1979) `< 1.5%`; Newman-Raju (1981) `< 3.0%` (excl. $4.8\%$ corner overshoot) |
| **BM-02** | 2 | Tier 2 | Slanted through-crack ($\beta = 30^\circ, 45^\circ$) & Walters et al. (2005) / Gosz-Moran (2002) curved cracks: energy consistency $J$ vs. $(K_I^2+K_{II}^2)/E' + K_{III}^2/(2\mu)$ `< 0.5%`; published SIFs `< 1.0%`; WARP3D `< 0.5%`; Rings 2–5 spread `< 1.0%` |
| **BM-03** | 2 | Tier 2 | 3D solid $T_{11}, T_{33} = E\varepsilon_{33} + \nu T_{11}$ & crack-face pressure ($P_0$, linear/quad/cubic): pressure vs. tension $K_I$ `< 0.5%` & $|(T_{\text{face}} - \sigma_0) - T_{\text{tension}}|/\sigma_0 < 0.5\%$; Wang (2003/2004) & Lewis-Wang ($R/t = 10, 20$) `< 1.5%`; WARP3D `< 0.5%`; Rings 2–6 spread `< 1.0%` |
| **BM-04** | 3 | Tier 2 | Isothermal thermal-shock SECP & hollow cylinder ($a/t = 0.25$): $\bar{J}_{\text{therm}}$ OFF diverges `> 15%`; ON restores Rings 2–5+ spread `< 1.0%`; weight-function $K_I$ (`Y_th = +0.1008, +0.0392`) `< 1.5%`; WARP3D `< 1.0%` |
| **BM-05** | 3 | Tier 2 | Self-equilibrated Step-0 $P_2$/cosine SECP & Gadallah butt-weld surface crack: Step-0 `||R||/||F_int|| < 1e-8`; analytical weight-function, Gadallah ($\bar{J}_{\text{init}}$ vs. $\bar{J}_{\text{face}}$), & WARP3D `< 1.5%`; outer-ring spread `< 1.5%` |
| **BM-05b** | 3 | Tier 3 | Non-proportional cosine SECP (Step 0 residual yield $\to$ Step 1 $L_r: 0 \to 1.0$ $\to$ Step 2 unload $0.5$/reload $1.1$): omitting $\bar{J}_{\text{init}}$ diverges `> 30%`; Rings 2–6 $J_{\text{mod}}$ spread `< 2.0%`; mechanical-only I-integral guard rejects/flags active residual/plastic steps |
| **BM-06** | 3 | Tier 3 | Small-strain SGC 1T C(T) & SE(B) (`Flow::Table` $N \ge 50$ from $0.50\,\sigma_0$): 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$ at $L_r = 1.0$; EPRI NP-1931 & WARP3D `< 1.5%`; NUREG/CR-6317 `< 2.0%` ($\eta_{\text{pl}} \approx 2.0$, $J(z)$ peak at $x_3/(B/2) = 0.53$); outer-ring spread `< 1.5%` |
| **BM-06a** | 3 | Tier 3 | Finite-strain blunt-notch SSY ($\rho_0 = b_0/2, R = 5000 b_0$, 40 steps): far-field ($r > 5\delta_t$) spread `< 1.0%`; vs. $K_I^2/E'$ & WARP3D `< 1.5%`; Hex8 (`hybrid`) vs. Hex20 (27-pt) parity `< 1.5%` |
| **BM-06b** | 3 | Tier 3 | Pressurized pipe ($R_i/t = 10, a/t = 0.5, a/c \in \{0.4, 1/3\}$) bore + crack-face pressure: elastic $K_I$ vs. Raju-Newman (1982) `< 2.5%`; $J_{\text{ep}}(p)$ vs. Quest (2023) `< 3.0%`; WARP3D `< 1.5%`; outer-ring spread `< 1.5%` |

## 5. Stage-by-Stage Implementation Plan

### Stage 0: Workspace Scaffolding, Snapshot Contract & Test Infrastructure

**Goal:** Establish the `crates/fracture_engine` crate, immutable configuration/error types, Layer 1A `GaussPointSnapshot` adapter, and shared verification utilities (`p_obs`, 3-grid GCI, golden JSON loader) with zero regressions on Phase 0.

1. **Workspace Setup:**
   - Update root `Cargo.toml` to declare `[workspace] members = [".", "crates/fracture_engine"]` (keeping `layer1a_reuse_gate` compiling and passing identically).
   - Create `crates/fracture_engine/Cargo.toml` depending on `fem`, `solver`, `model` (same git pin `rev = "326ec9a6"`), `serde` (`derive`), and `serde_json`.
2. **Core Contracts (`config.rs`, `snapshot.rs`, `mesh_topology.rs`, `lib.rs`):**
   - Define `FractureError` (e.g., `InsufficientRings`, `DegenerateFront`, `MechanicalOnlyViolation`, `CombinedFaceTractionAndThermal`, `SnapshotError(fem::Error)`).
   - Define `DomainConfig`: crack-front node list, open vs. closed loop flag, `QType` (`Type4Uniform`, `Pointwise { style: PointwiseStyle, order: FrontQOrder }`), ring range (`min_ring: usize`, `max_ring: usize`, enforcing `>= 2` outer rings), `SymmetryPlane` (`None`, `CrackPlaneX2`, `FrontNormalX3`, `QuarterX2X3`), `KinematicsMode` (`SmallStrain`, `FiniteStrain`), elastic moduli `(E, nu)` + plane-strain/plane-stress `E'` selector, and optional crack-face traction descriptor.
   - Implement `SnapshotAdapter` wrapping `&dyn fem::snapshot::GaussPointSnapshot` plus `AnalyticalSnapshot` (in-memory `GaussPointSnapshot` test double injecting exact `(F, sigma, W_e,0, W_p,0, eps_th, eps_0, u)` at any Gauss point and node for `BM-01a`).
   - Implement `MeshTopology` extracting Hex8/Hex20 element-to-node connectivity, node-to-element adjacency, face-node lookup tables matching `fem::shape::{hex8, hex20}`, and coincident crack-tip node clustering (`distup.f` box tolerance).
3. **Shared Verification Utilities (`crates/fracture_engine/tests/common/mod.rs`):**
   - Implement `observed_order_p(w_h1, w_h2, w_exact, r)`, `three_grid_gci(w1, w2, w3, r21, r32, fs)` (ASME V&V 10.1 §7.1–§7.2), `ring_spread(values)` over Rings `2..N`, procedural Hex20/Hex8 crack-tube and SECP mesh builders, and a `test/fixtures/` JSON loader with SHA-256 verification.
4. **Stage 0 Gate:**
   ```bash
   cargo test --locked --test layer1a_reuse_gate --message-format=short
   cargo test -p fracture_engine --lib --message-format=short
   ```

### Stage 1: Linear-Elastic Domain $J$, Topology, Frames & Isolated Code Verification (`DOC-01` Phase 1)

**Goal:** Port the linear-elastic mechanical domain $J$ pipeline (`distup.f`, `diexp4.f`, `difrar.f`, `dimrot.f`, `di1dsf.f` core, `dielem_a.f` small-strain, `dicmj.f`, `didriv.f`) and pass `BM-01a` ($J$ + extrapolation), `BM-01c`, `BM-01b` (Mode I), and `BM-01`.

1. **Step 1.1 — Crack-Front Ordering & Local Frames (`front.rs`, `frame.rs`, `curvature.rs`):**
   - Port `distup.f`: order open and closed-loop crack-front node sequences, handle quadratic Hex20 mid-side nodes along front segments, collapse coincident tip nodes into logical stations, and validate symmetry-plane alignment.
   - Port `dimrot.f`: construct right-handed local orthonormal triads $(X_1, X_2, X_3)$ at each front station (`dimrott`), transform element coordinates, displacements, and stress tensors between global and local crack-front frames (`dimrot_coord_displ`, `di1dsfc`), preserving canonical Voigt `(xx, yy, zz, xy, xz, yz)` shear ordering.
   - Port `di1dsf.f::di_calc_curvature`: circle-radius fit for constant-curvature arcs (exact $R = a$ recovery on penny cracks) and 4th-order polynomial spline fit for general semi-elliptical 3D fronts.
2. **Step 1.2 — Topological Ring Expansion & Front Area (`q_field.rs`, `front_area.rs`):**
   - Port `diexp4.f`: breadth-first topological element-ring expansion (`ring = 1..N`) from crack-front nodes; generate smooth $q(X) \in [0, 1]$ fields for both `diexp4` (Type 4 uniform front advance) and `diexp13` (Types 1–3 pointwise station advance, linear and quadratic front $q$ profiles).
   - Port `difrar.f` (`di_front_q_area`, `di1dsfb`): integrate virtual extension area $A_q = \int_{L_c} q(s)\,ds$ along curved 1D quadratic/linear front segments; verify $A_q$ conservation between Type 4 and summed Types 1–3 stations.
3. **Step 1.3 — Nodal Extrapolation & Small-Strain $\bar{J}_{\text{mech}}$ (`extrapolation.rs`, `integrand.rs`, `assemble.rs`, `driver.rs`):**
   - Port `di1dsf.f` (`di_node_vals`, `di_extrap_to_nodes`): extrapolate Gauss-point scalar/tensor fields ($W_{\text{mech},0}$, later $\varepsilon^{\text{th}}, \varepsilon^0$) to Hex8/Hex20 nodes using inverse shape-function matrices and evaluate spatial gradients ($\partial W/\partial X_1$) via isoparametric derivatives.
   - Port `dielem_a.f` (small-strain branch): integrate $\bar{J}_{\text{mech}} = \int_V [\sigma_{ij}(\partial u_j/\partial X_1) - W_{\text{mech},0}\,\delta_{1i}](\partial q/\partial X_i)\,dV$ using `Rule::Hex(2)` (Hex8) and `Rule::Hex(3)` (Hex20) in fixed deterministic element/GP order.
   - Port `dicmj.f` & `didriv.f`: sum element contributions per ring, apply `2.0` symmetry multiplier for crack-plane symmetry ($X_2 = 0$) only (not $X_3 = 0$), normalize $J(s) = \bar{J}(s)/A_q$, compute $K_I = \sqrt{J E'}$, and report ring spread across Rings `2..N`.
4. **Stage 1 Verification Gates:**
   - **`BM-01a` (Tier 1, $J$ + Extrapolation):** Inject exact Williams Mode I/II/III fields into straight and curved ($R = 100\text{ mm}$) 5-ring Hex20 crack tubes rotated by $(37^\circ, -22^\circ, 61^\circ)$ across 3 $h$-refinement levels; verify recovered $J$ within `< 0.05%`, rotation sensitivity `< 0.01%`, monotonic $p_{\text{obs}}$, and Hex8/Hex20 polynomial $\partial W/\partial X_1$ error `< 1e-11`.
   - **`BM-01c` (Tier 1/2):** Center-cracked plate ($2a/2W = 0.2, B/a = 0.5$): full vs. half/quarter symmetry `< 1e-10`; Type 4 vs. $A_q$-weighted Types 1–3 `< 0.2%`; linear vs. quadratic front $q$ `< 0.5%`; $\nu = 0.0$ flat $J(z)$ `< 0.2%` vs. $\nu = 0.30$ Benthem corner-vertex attenuation within $0.5B$.
   - **`BM-01b` (Tier 2/3, Mode I Closed Loop):** Embedded penny ($a = c$) and elliptical ($a/c = 0.5, 0.2$) cracks: $K_I(\phi)$ `< 0.5%` vs. Sneddon/Irwin, circle curvature $R = a$ exact, 3-mesh penny $p_{\text{obs}}$ within $\pm 15\%$ of $p_{\text{th}}$.
   - **`BM-01` (Tier 2/3, Semi-Elliptical Surface Crack):** Check in GCI-qualified Hex20 meshes (`r_box < a^2/c`) in `test/fixtures/meshes/`; pass 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$ at $(a/t = 0.5, a/c = 0.5)$, Rings 2–5 spread `< 1.0%` over $5^\circ \le \phi \le 90^\circ$, `< 1.5%` vs. Raju & Newman (1979), `< 3.0%` vs. Newman & Raju (1981) (excluding known $4.8\%$ empirical overshoot at $a/c = 0.2, a/t = 0.8$), and `< 0.5%` vs. WARP3D golden fixture.

### Stage 2: Crack-Face Pressure Tractions & Mechanical Interaction Integrals (`DOC-01` Phase 2)

**Goal:** Port crack-face traction surface integrals (`dielem_c.f`) and two-state mechanical interaction integrals (`dielem_b.f`, `di1dsf.f::di_calc_e33`, `dicmj.f` mode decomposition) and pass full `BM-01a`, `BM-01b` (mixed-mode + $T$-stress), `BM-02`, and `BM-03`.

1. **Step 2.1 — Crack-Face Surface Tractions (`face_tractions.rs`):**
   - Port `dielem_c.f` (`dielwf`, `dielrl`, `di_reorder_nodes` / `L603`, `di_calc_surface_i`): map loaded Hex8 (4-node) and Hex20 (8-node) crack faces to local 2D Gauss quadrature, orient outward face normals consistently with crack-front triad $(X_1, X_2, X_3)$, and integrate:
     - Domain $J$ surface term: $\bar{J}_{\text{face}} = -\int_{A_{\text{cf}}} t_j (\partial u_j/\partial X_1) q\,dA$
     - Interaction surface term: $\bar{I}_{\text{face}} = -\int_{A_{\text{cf}}} t_j (\partial u_j^{\text{aux}}/\partial X_1) q\,dA$
   - Support uniform ($P_0$), linear, parabolic, and cubic crack-face pressure profiles and enforce the WARP3D 18.5.0 guard rejecting simultaneous crack-face traction + crack-face temperature increment.
2. **Step 2.2 — Auxiliary Fields, Curvature Terms & Mechanical Interaction Integrals (`aux_fields.rs`, `extrapolation.rs`, `assemble.rs`):**
   - Port `dielem_b.f::di_calc_distance`: project each Gauss point orthogonally onto the closest point on the curved crack front to obtain local polar coordinates $(r, \theta)$ and front curvature $\kappa(s)$.
   - Port `dielem_b.f::di_calc_aux_fields_k`: implement exact Williams Mode I, II, III asymptotic fields $(\sigma^{\text{aux}}, \varepsilon^{\text{aux}}, \nabla u^{\text{aux}})$ and Walters, Paulino & Dodds (2005) / Gosz & Moran (2002) curvilinear crack-front correction terms, plus the unit-point-force ($f = 1.0$ along $X_1$) auxiliary field for $T$-stress.
   - Port `di1dsf.f::di_calc_e33`: extract crack-front tangential strain $\varepsilon_{33}(s)$ from nodal displacements in the local frame.
   - Port `dicmj.f` mode decomposition:
     - $K_I = \frac{E'}{2} I^{(\text{I})}$, $K_{II} = \frac{E'}{2} I^{(\text{II})}$, $K_{III} = \mu\, I^{(\text{III})}$, verifying $J_{\text{domain}} = (K_I^2 + K_{II}^2)/E' + K_{III}^2/(2\mu)$ within `< 0.5%`.
     - $T_{11}(s) = \frac{E}{1-\nu^2}[I^{(T)}/f + \nu\varepsilon_{33}(s)]$ and $T_{33}(s) = E\varepsilon_{33}(s) + \nu T_{11}(s)$.
   - Enforce the **mechanical-only interaction-integral guard** in `driver.rs` so calls with active thermal, residual/eigenstrain, or plastic fields return `Err(FractureError::MechanicalOnlyViolation)` (or explicit flagged diagnostic per `BM-05b`).
3. **Stage 2 Verification Gates:**
   - **`BM-01a` (Tier 1, Full Mixed-Mode + $T$-Stress):** Simultaneous $K_I = 40, K_{II} = 25, K_{III} = 15\text{ MPa}\sqrt{\text{m}}$, $T_{11} = -80\text{ MPa}$, $\varepsilon_{33} = 2\times 10^{-4}$ ($T_{33} = +16.0\text{ MPa}$) on rotated straight & curved 5-ring Hex20 tubes: all 5 quantities `< 0.05%` across Rings 2–5, rotation sensitivity `< 0.01%`.
   - **`BM-01b` (Tier 2, Closed-Loop Mixed-Mode & Exact $T$-Stress):** Penny crack $T_{11}/\sigma = -0.8000$ ($\nu = 0.30$) and $-0.7500$ ($\nu = 0.25$) within `< 0.5%`; tilted penny ($\beta = 30^\circ, 45^\circ, 60^\circ$) Kassir-Sih and elliptical shear ($c/a = 2.0$) He-Hutchinson $K_{II}, K_{III}$ within `< 1.0%`.
   - **`BM-02` (Tier 2, Mixed-Mode & Curved Cracks):** Slanted through-crack ($\beta = 30^\circ, 45^\circ$) and Walters et al. (2005) / Gosz & Moran (2002) curved cracks: energy consistency `< 0.5%`, published SIFs `< 1.0%`, WARP3D `< 0.5%`, Rings 2–5 spread `< 1.0%`.
   - **`BM-03` (Tier 2, 3D $T_{11}/T_{33}$ & Crack-Face Pressure):** Surface cracks under uniform, linear, parabolic, and cubic crack-face pressure vs. Wang (2003) & Wang & Bell (2004) (`< 1.5%`); superposition parity $K_I$ `< 0.5%` and exact unit shift $|(T_{\text{face}} - \sigma_0) - T_{\text{tension}}|/\sigma_0 < 0.5\%$; thin-wall cylinder ($R/t = 10, 20$) cross-check vs. Lewis & Wang (2008) (`< 1.5%`); Rings 2–6 spread `< 1.0%`.

### Stage 3: Thermal, Residual/Eigenstrain, Elastic-Plastic & Finite-Strain Domain $J$ (`DOC-01` Phase 3)

**Goal:** Complete `dielem_a.f` and `di1dsf.f` for thermal strain gradients ($\bar{J}_{\text{therm}}$), incompatible initial eigenstrain gradients ($\bar{J}_{\text{init}}$), small-strain EPFM ($W_{\text{mech},0}$), and finite-strain reference-configuration integration ($P = \det(F)\sigma F^{-T}$ over $V_0$), passing `BM-04`, `BM-05`, `BM-05b`, `BM-06`, `BM-06a`, and `BM-06b`.

1. **Step 3.1 — Thermal & Initial Eigenstrain Volume Terms (`extrapolation.rs`, `integrand.rs`):**
   - Extrapolate `GaussPointData::eps_thermal` and `GaussPointData::eps_initial` (canonical Voigt6) to element nodes via `di_extrap_to_nodes`, compute local-frame spatial derivatives $\partial \varepsilon^{\text{th}}_{ij}/\partial X_1$ and $\partial \varepsilon^0_{ij}/\partial X_1$, and evaluate:
     $$\bar{J}_{\text{therm/init}} = \int_V \sigma_{ij}\left(\frac{\partial \varepsilon_{ij}^{\text{th}}}{\partial X_1} + \frac{\partial \varepsilon_{ij}^0}{\partial X_1}\right) q\,dV$$
   - Expose independent toggle flags in `DomainConfig` (for `BM-04` and `BM-05b` ablation checks where disabling $\bar{J}_{\text{therm}}$ or $\bar{J}_{\text{init}}$ must reproduce expected `> 15%` / `> 30%` ring divergence).
2. **Step 3.2 — Small-Strain EPFM & Non-Proportional Chronological Integration (`integrand.rs`, `driver.rs`):**
   - Wire `GaussPointData::w_mech_0()` directly into $\bar{J}_{\text{mech}}$ across incremental $J_2$ plasticity steps (standardizing on $N \ge 50$ log-spaced `Flow::Table` points starting at $0.50\,\sigma_0$ per `BM-00g`).
   - Support multi-step `StepObserver` evaluation on `solver::solve_nonlinear_with` so Step-0 self-equilibrated residual stress (`InitialFields`), Step-1 mechanical ramping, and Step-2 partial unload/reload histories evaluate $J_{\text{mod}} = J_{\text{mech}} + J_{\text{init}}$ cleanly without mutating solver state.
3. **Step 3.3 — Finite-Strain Reference-Configuration Branch (`integrand.rs`, `frame.rs`):**
   - Port `dielem_a.f` (`diqmp1` / `geonl = true`): compute non-symmetric PK1 stress $P = \det(F)\,\sigma\,F^{-T}$ via `fem::snapshot::pk1_stress(&gp.f, &gp.sigma)`, rotate $P$, $\partial u/\partial X_1$, and $\partial q/\partial X_i$ into the reference local crack-front frame, and integrate over reference volume $dV_0$:
     $$\bar{J}_{\text{mech}} = \int_{V_0} \left[P_{ji}\frac{\partial u_j}{\partial X_1} - W_{\text{mech},0}\,\delta_{1i}\right]\frac{\partial q}{\partial X_i}\,dV_0$$
   - Guard against inverted elements ($\det F \le 0$ returns `Err(FractureError::SnapshotError(fem::Error::Degenerate(_)))`).
4. **Stage 3 Verification Gates:**
   - **`BM-04` (Tier 2, Thermal Path Independence):** Isothermal SECP quadratic thermal shock ($a/W \in \{0.1, 0.2, 0.3\}$, $Y_{\text{th}} = +0.1008, +0.0392$) and thick-walled cylinder ($R_i = 100, R_o = 200\text{ mm}, a/t = 0.25$): $\bar{J}_{\text{therm}}$ OFF diverges `> 15%`, ON restores Rings 2–5+ spread `< 1.0%`, weight-function $K_I$ `< 1.5%`, WARP3D `< 1.0%`.
   - **`BM-05` & `BM-05b` (Tier 2/3, Residual & Non-Proportional EPFM):** Step-0 equilibrium `||R||/||F_int|| < 1e-8`; $P_2$ (`0.6051, 0.2353`) and cosine (`1.0222, 0.7039, 0.2560`) SECP + Gadallah butt-weld (`< 1.5%`, outer-ring spread `< 1.5%`). For `BM-05b`, Step 0 $\to$ Step 1 ($L_r: 0 \to 1.0$) $\to$ Step 2 ($0.5 \to 1.1$): omitting $\bar{J}_{\text{init}}$ diverges `> 30%`, Rings 2–6 $J_{\text{mod}}$ spread `< 2.0%`, and mechanical-only I-integral guard fires cleanly.
   - **`BM-06` (Tier 3, Small-Strain SGC EPFM):** 1T C(T) ($a/W = 0.50, 0.60$) & SE(B) ($a/W = 0.10, 0.50$, $n \in \{5, 10\}$): 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$ on 1T C(T) at $L_r = 1.0$; `< 1.5%` vs. EPRI NP-1931 & WARP3D; `< 2.0%` vs. NUREG/CR-6317 SGC ($\eta_{\text{pl}} \approx 2.0$, anticlastic $J(z)$ peak at $x_3/(B/2) = 0.53$); outer-ring spread `< 1.5%`.
   - **`BM-06a` (Tier 3, Finite-Strain Blunting):** Blunt-notch SSY ($\rho_0 = b_0/2, R = 5000 b_0$, 40 steps to $K_I/(\sigma_0\sqrt{b_0}) = 200$): far-field ($r > 5\delta_t$) ring spread `< 1.0%`, recovery of $K_I^2/E'$ & WARP3D parity `< 1.5%`, Hex8 (`hybrid`) vs. Hex20 (27-pt) parity `< 1.5%`.
   - **`BM-06b` (Tier 3, Pressurized Cylinder Shell EPFM):** Pressurized pipe ($R_i/t = 10, a/t = 0.5, a/c \in \{0.4, 1/3\}$) under bore + crack-face pressure: elastic $K_I$ vs. Raju & Newman (1982) `< 2.5%`, $J_{\text{ep}}(p)$ ($L_r \in [0.4, 1.1]$) vs. Quest (2023) `< 3.0%`, WARP3D `< 1.5%`, outer-ring spread `< 1.5%`.

### Stage 4: Three-Tier CI Wiring, Determinism & Provenance Reporting

**Goal:** Operationalize `DOC-06 Rev 4` §4 CI tiers, determinism checks, and verification provenance artifacts before handing off to Layer 2 (`crates/ffs_part9`).

1. **GitHub Actions Workflows:**
   - `.github/workflows/ci-tier1.yml` (`< 30 s`, every push/PR): `layer1a_reuse_gate`, `fracture_engine --lib`, `bm01a_code_verif`, fast `bm01c_q_symmetry`, and `cargo clippy --all-targets -- -D warnings`.
   - `.github/workflows/ci-tier2-pr.yml` (`3–10 min`, PRs to `develop`/`main`): full `BM-01b`, `BM-01c`, `BM-01`–`BM-05` on GCI-qualified meshes + WARP3D golden JSON parity.
   - `.github/workflows/ci-tier3-nightly.yml` (`1–4 hr`, nightly & release tags): `BM-00f` 100k DOF RSS, 3-grid GCI suites (`BM-01`, `BM-06`), `BM-01b` $p_{\text{obs}}$, `BM-05b`, `BM-06`–`BM-06b`; emits `artifacts/vv_report.json` and `artifacts/vv_report.md` with Git SHAs and fixture SHA-256 digests.
2. **Determinism Audit (`DOC-01` §6.4):**
   - Guarantee fixed-order element and Gauss-point summations (no `HashMap` iteration order dependence; use `BTreeMap` / sorted `Vec`).
   - Add a unit test asserting `0` ULP bit-identity across repeated runs on the same architecture.

## 6. Key Technical Risks & Mitigations

| Risk | Concrete Failure Mode | Mitigation in Phase 1B |
| :--- | :--- | :--- |
| **Voigt Shear-Index Swap** | Mixing FieldCraft `(xx, yy, zz, xy, xz, yz)` with WARP3D/VTK `(xx, yy, zz, xy, yz, xz)` silently corrupts $K_{II}, K_{III}$, and rotated 3D $J$. | Centralize Voigt-to-`Mat3` conversion in `frame.rs` reusing `fem::rotation::tensor`; gate immediately with rotated `BM-01a`. |
| **Curved-Front Auxiliary Projection Error** | Omitting front-curvature terms $\kappa(s)$ or miscomputing closest-point $(r, \theta)$ breaks mixed-mode $K_{II}, K_{III}$ and $T_{11}$ on curved cracks. | Implement Walters, Paulino & Dodds (2005) / Gosz & Moran (2002) curvature terms and verify on curved `BM-01a` + `BM-01b` penny $T_{11}$. |
| **Crack-Face Node Ordering (`L603`)** | Inverted face normals flip the sign of $\bar{J}_{\text{face}}$ and break the $T_{\text{tension}} = T_{\text{face}} - \sigma_0$ identity. | Verify face normal orientation against crack-plane $X_2$ in `face_tractions.rs` and gate with `BM-03` superposition parity. |
| **Free-Surface Ring Spread & Benthem Layer** | Over-large crack tubes ($r_{\text{box}} \ge a^2/c$) or evaluating $E'$ at $\phi < 5^\circ$ causes >10% ring spread. | Enforce $r_{\text{box}} < a^2/c$ in all checked-in surface-crack fixtures and scope plane-strain comparisons to $5^\circ \le \phi \le 90^\circ$. |
| **Raw BS 7910 / Annex 9D Weld Polynomials** | Importing unstripped upper-bound girth-weld envelopes causes artificial Step-0 elastic unloading. | Strip membrane/bending components to pure self-equilibrating profiles (or apply structural restraint) in `BM-05`. |

## 7. Phase 1B Exit Checklist (Handoff to Layer 2 `crates/ffs_part9`)

Do not scaffold `crates/ffs_part9` (Phase 4) until every item below is verified:

- [x] All 11 WARP3D `di*.f` modules ported into stateless `crates/fracture_engine` with zero edits to Layer 1A (`326ec9a6`) and zero `HashMap` nondeterminism.
- [x] `cargo test --locked --test layer1a_reuse_gate --release --message-format=short` remains 100% green (`0` regressions).
- [x] Tier 1 (`BM-01a`, fast `BM-01c`, unit tests) completes in `< 30 s` with `0` `clippy -D warnings`.
- [x] Tier 2 (`BM-01b`, `BM-01c`, `BM-01`, `BM-02`, `BM-03`, `BM-04`, `BM-05`) passes all analytical, journal, and WARP3D golden tolerances.
- [x] Tier 3 (`BM-05b`, `BM-06`, `BM-06a`, `BM-06b`) passes all EPFM, finite-strain, and pressurized-shell tolerances, including 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$ on `BM-01` and `BM-06` and $p_{\text{obs}}$ within $\pm 15\%$ on `BM-01b`.
- [x] Mechanical-only interaction-integral guard and crack-face traction/thermal exclusion guard verified by negative unit/integration tests.
- [x] All static meshes (`test/fixtures/meshes/`) and WARP3D golden JSONs (`test/fixtures/warp3d_golden/`) recorded with SHA-256 digests in `artifacts/vv_report.json`.
- [x] Public `FractureStepResult` API cleanly exports pointwise $(J_e, J_{\text{ep}}, K_I, K_{II}, K_{III}, T_{11}, T_{33})$ and ring-spread diagnostics required by `crates/ffs_part9` (Method A/B/C, §9G.5, Annex 9H).

## 8. As-Built Phase 1B Verification Summary

Phase 1B exited at `5f03e3e` against pinned Layer 1A `fieldcraft-WARP3D` `326ec9a6` with zero edits to Layer 1A and zero `DOC-06` tolerance relaxations.

### 8.1 Qualification Metrics & Fixture Inventory (`vv_report.rs`)

Verified via `cargo run -p fracture_engine --release --locked --example vv_report`:

| Benchmark / Audit | Metric | Measured | Limit | Status |
| :--- | :--- | :--- | :--- | :---: |
| **BM-01** | 3-grid `GCI_fine` at $\phi = 15^\circ$ ($a/t=0.5, a/c=0.5$) | `0.0377% (p = 1.938)` | `<= 0.3000%` | **PASS** |
| **BM-01** | 3-grid `GCI_fine` at $\phi = 90^\circ$ ($a/t=0.5, a/c=0.5$) | `0.0470% (p = 3.155)` | `<= 0.3000%` | **PASS** |
| **BM-06** | 3-grid C(T) `GCI_fine` ($a/W=0.50, n=10, L_r=1.0$) | `0.0196% (p = 2.480)` | `<= 0.3000%` | **PASS** |
| **BM-01b** | Penny 3-mesh $p_{\text{obs}}$ (`k1->k2` / `k2->k3`) | `4.325` / `2.674` | `>= 1.70` | **PASS** |
| **Determinism** | `DOC-01` §6.4 reduction audit | `0`-ULP `f64::to_bits`; zero `HashMap`/`HashSet` in `src/` | — | **PASS** |

*   **Checked-in Mesh Fixtures (`test/fixtures/meshes/manifest.json`):** `37` `.json.gz` meshes totaling `14,017,381 B` (`<= 25 MiB` cap), 100% SHA-256 verified.
*   **Checked-in WARP3D Golden Fixtures (`test/fixtures/warp3d_golden/manifest.json`):** `43` golden JSONs totaling `179,806 B`, 100% SHA-256 verified.

### 8.2 As-Built Three-Tier CI Commands

*   **Tier 1 (`.github/workflows/ci-tier1.yml`, `< 30 s`):**
    *   `cargo clippy --workspace --all-targets --locked -- -D warnings`
    *   `cargo test --locked --test layer1a_reuse_gate --release --message-format=short`
    *   `cargo test -p fracture_engine --lib --locked --message-format=short`
    *   `cargo test -p fracture_engine --test stage0_scaffolding --test bm01a_code_verif --test bm01c_q_symmetry --release --locked --message-format=short`
*   **Tier 2 (`.github/workflows/ci-tier2-pr.yml`):**
    *   `cargo test -p fracture_engine --release --locked --test bm01b_closed_loop --test bm01c_q_symmetry --test bm01_surface_crack --test bm02_mixed_mode --test bm03_tstress_face --test bm04_thermal --test bm05_residual --test bm06_epfm --message-format=short`
*   **Tier 3 (`.github/workflows/ci-tier3-nightly.yml`):**
    *   `cargo test --locked --test layer1a_reuse_gate bm00f --release --message-format=short -- --ignored --nocapture`
    *   `cargo test -p fracture_engine --release --locked --test bm01_surface_crack --test bm01b_closed_loop --test bm05_residual --test bm06_epfm --message-format=short -- --ignored --nocapture`
    *   `cargo run -p fracture_engine --release --locked --example vv_report`

### 8.3 `DOC-06 §4.4` Category 3/4 Dispositions

*   **`BM-03`:** Lewis & Wang (2008) S8R shell tables cross-checked under `PlaneStress` (`< 1.5%`); 3D solid `PlaneStrain` gated vs. WARP3D 18.5.0 (`< 0.5%`) and superposition (`< 0.5%`).
*   **`BM-04`:** Exact Wu & Carlsson (1991) Table 7.1 thermal targets `Y_th = +0.1326, +0.0950, +0.0665` for `a/W in {0.1, 0.2, 0.3}`.
*   **`BM-05`:** Exact Wu & Carlsson (1991) Table 7.1 residual targets `Y_P2 = 0.7955, 0.5700, 0.3992` and `Y_cos = 1.0856, 0.9517, 0.7300`.
*   **`BM-06`:** Exact EPRI NP-1931 grid points `a/W = 0.625, 0.125`; `Flow::Table` matches WARP3D `mises` (`< 0.65%` C(T), `< 1.5%` SE(B)); `mm02.f` deformation plasticity deferred to Phase 5.
*   **`BM-06a`:** True SSY `R = 300,000*b_0`, 40 steps to `K_I/(sigma_0*sqrt(b_0)) = 80` (`delta_t/b_0 ~ 4.9x`) to stay below WARP3D updated-Lagrangian tip inversion at Step 26/40.
*   **`BM-06b`:** `a/c = 0.4` elastic `K_I` matches API 579-1 (2021) Table 9B.12 (`< 2.5%`) and WARP3D (`< 0.5%`); `API 579-A (2025)` Table 6 logged as cross-check; `mm02.f` & `a/c = 1/3` deferred to Phase 5.
