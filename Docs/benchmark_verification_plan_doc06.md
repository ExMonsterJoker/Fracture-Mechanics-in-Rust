# FFS Level 3 (API 579-1 / ASME FFS-1 Part 9) — Journal & Standard Benchmark Verification Plan (DOC-06)

## Document Control & Metadata

| Metadata Field | Document Reference & Specification Details |
| :--- | :--- |
| **Document ID** | DOC-06 (Revision 2) |
| **Technical Spec (DOC-01)** | [Doc01_ffs_level3_warp3d_to_rust_spec.md](./Doc01_ffs_level3_warp3d_to_rust_spec.md) |
| **Gap Analysis (DOC-02)** | [gap_analysis_doc02.md](./gap_analysis_doc02.md) |
| **Detailed Benchmark Tables & Oracles** | [Phase 1A_1B Verification Benchmarks.md](./Phase%201A_1B%20Verification%20Benchmarks.md) |
| **API 579 Part 9 Reference** | [api579_part9_level3_ref.md](./Reference/api579_part9_level3_ref.md) |
| **Native Rust FEA Baseline** | [ExMonsterJoker/fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D) (DOC-01/DOC-02 baseline: branch `develop`, commit `57f8b98`; verified local checkout: branch `warp3d/develop`, commit `f5c41f52`) |
| **Reference Fortran Solver** | [ExMonsterJoker/warp3d](https://github.com/ExMonsterJoker/warp3d) (branch `master`, commit `25eaddd`) |
| **Target Port Repository** | [ExMonsterJoker/Fracture-Mechanics-in-Rust](https://github.com/ExMonsterJoker/Fracture-Mechanics-in-Rust) |

---

## 1. Purpose, Scope & Verification Strategy

This verification plan defines the Verification and Validation (V&V) test suite for [ExMonsterJoker/Fracture-Mechanics-in-Rust](https://github.com/ExMonsterJoker/Fracture-Mechanics-in-Rust). Following ASME V&V 10-2019 software verification practice, the suite separates verification into three explicit tiers:

1. **Code Verification (Layer 1A & Isolated Layer 1B Analytical Gates):**
   Validate `fieldcraft-WARP3D` continuum kernels (mixed displacement-pressure `hybrid.rs` and multiplicative logarithmic finite-strain $J_2$ plasticity `elastoplastic.rs`), the three mandatory Layer 1A surgical patches, and isolated `crates/fracture_engine` domain/interaction integrals using exact closed-form solutions and direct `GaussPointSnapshot` field injection prior to coupled 3D FEA runs.
2. **Solution Verification (Independent Peer-Reviewed & Handbook Oracles):**
   Verify tolerance-bounded agreement of 3D stress intensity factors ($K_I, K_{II}, K_{III}$), $T$-stresses ($T_{11}, T_{33}$), elastic-plastic $J_{\text{ep}}$, and Part 9 Level 3 FAD evaluations against independent journal solutions and EPRI / NAFEMS / API 579-2 benchmarks, documenting formulation limits (e.g., Benthem corner boundary layers and finite-strain logarithmic vs. Green-Naghdi shear divergence) where physics dictates them.
3. **Cross-Code Translation Parity (`WARP3D 18.5`):**
   Compare outputs against pre-computed `WARP3D` golden fixtures extracted from `verification/run_J_tests.py` exclusively as secondary translation-parity checks rather than standalone physical oracles.

### 1.1 Architectural Boundary, Surgical Patches & Notation

Per [DOC-01](./Doc01_ffs_level3_warp3d_to_rust_spec.md) (§1.2) and [DOC-02](./gap_analysis_doc02.md) (§1, §2.1), the codebase comprises three decoupled layers:

- **Layer 1A (`fieldcraft-WARP3D`):** Reuses `crates/fem` (`fieldcraft-fem`), `crates/solver` (`fieldcraft-solver`), and `crates/model` (`fieldcraft-model`), accessed via `Cargo.toml` aliases `fem`, `solver`, and `model`. Modifications to Layer 1A are capped at three surgical patches:
  1. **Patch 1 (`PointState` $W_{\text{mech}}$):** Accumulate Gauss-point mechanical stress-work density $W_{\text{mech}} = \int \sigma_{ij}\,d\varepsilon_{ij}^{\text{mech}}$ per unit current volume inside `fem::plasticity::PointState` and `fem::elastoplastic` history (`Flow::Table` compatible).
  2. **Patch 2 (Nonlinear Step-0 `initial_stress` & $\varepsilon^0$):** Wire Step-0 self-equilibrating initial stress $\sigma_{ij}^0$ and incompatible initial eigenstrain $\varepsilon_{ij}^0$ into `Solid::nonlinear()`, `hybrid.rs`, and `Solid::finite_strain`.
  3. **Patch 3 (`GaussPointSnapshot` Trait):** Expose a read-only post-processing trait returning converged fields $(F, \sigma, W_{\text{mech}}, \varepsilon^{\text{th}}, \varepsilon^0, u)$ in FieldCraft Voigt shear order `(xx, yy, zz, xy, xz, yz)` and non-symmetric first Piola-Kirchhoff stress $P = \det(F)\,\sigma\,F^{-T}$.
- **Layer 1B (`crates/fracture_engine`):** Stateless post-processor consuming `GaussPointSnapshot` data to compute 3D domain $J$-integrals and mechanical two-state interaction integrals (11 ported WARP3D `di*` files).
- **Layer 2 (`crates/ffs_part9`):** Native API 579-1 / ASME FFS-1 Part 9 Level 3 engine (Method A/B/C, Annex 9G §9G.5 Direct Driving Force, Annex 9H $T$-stress constraint shifts, JSON audit trail; with Method D tearing stability and non-Annex-9H $J$-$Q$ staged in Phase 5).

**Inline Symbol Glossary:**
- $W_{\text{mech}}$: Mechanical stress-work density at a Gauss point (never bare `W`); $W_{\text{plate}}$, $W_{\text{spec}}$: plate or specimen width.
- $(X_1, X_2, X_3)$: Local orthonormal crack-front triad ($X_1$ advance normal in crack plane, $X_2$ crack-plane normal, $X_3$ front tangent).
- $\bar{J}_{\text{mech}}, \bar{J}_{\text{therm}}, \bar{J}_{\text{init}}, \bar{J}_{\text{face}}$: Volume/surface domain-integral contributions for mechanical work, thermal strain gradient, initial eigenstrain gradient, and crack-face traction.
- **Rings `2..N`**: Concentric focused Hex20 mesh rings around the crack front used for path-independence checks (inner singular Ring 1 is excluded).
- $E' = E/(1-\nu^2)$: Plane-strain effective modulus for interior front evaluations ($5^\circ \le \phi \le 90^\circ$); $\mu = E/[2(1+\nu)]$: shear modulus.
- $L_r$, $K_r$, FAL, $Q$: Primary load ratio, toughness ratio, Failure Assessment Line ($K_r = f(L_r)$), and hydrostatic $J$-$Q$ triaxiality parameter (Phase 5).

### 1.2 Goals & Non-Goals

Cross-linking [DOC-01](./Doc01_ffs_level3_warp3d_to_rust_spec.md) (§1.3), this V&V plan specifically governs:
- **Goals:** Gate Layer 1A reuse and all 3 surgical patches before Layer 1B porting; isolate `fracture_engine` math via analytical snapshot injection (`BM-01a`) before coupled 3D FEA; separate Phase 0–4 deliverables from Phase 5 extensions (`mm02.f`, Method D, $J$-$Q$); maintain deterministic CI across Tiers 1–3.
- **Non-Goals:** Benchmarking full FieldCraft GUI/WASM targets, creep (`Part 10`), dynamic crack propagation, cycle-by-cycle `mm05.f` kinematic plasticity, or automated 3D crack-tube mesh generation (out of scope per DOC-02 §2.2).

### 1.3 Verification Alternatives Considered

| Verification Choice | Trade-Off Considered | Disposition |
| :--- | :--- | :--- |
| **WARP3D Parity Only vs. Analytical & Journal Oracles** | Checking only against WARP3D fixtures catches translation bugs but masks shared formulation errors and circularity in WARP3D-derived handbooks (`NUREG/CR-6317`, `API TR 579-A`). | Adopted dual oracles: analytical/journal pass gates + WARP3D secondary parity |
| **Static Hex20 Fixtures vs. Procedural Rust Builders** | Crack-tube meshing is excluded from scope, while block/plate/cylinder meshes are trivial to generate deterministically in Rust without bloating Git. | Procedural builders for regular geometries; checked-in Hex20 `.inp`/neutral fixtures under `test/fixtures/meshes/` for curved cracks |
| **`Flow::Table` ($N \ge 50$) vs. Early `mm02.f` Port** | Implementing Ramberg-Osgood (`mm02.f`) early conflicts with DOC-01/DOC-02 phasing, whereas $N \ge 50$ log-spaced `Flow::Table` points match continuous Ramberg-Osgood $W_p$ within `< 0.05%`. | Standardized on `Flow::Table` ($N \ge 50$) for Phases 0–4; deferred `mm02.f` to Phase 5 |

### 1.4 Verification Risks & Mitigations

| Risk | Consequence | Mitigation |
| :--- | :--- | :--- |
| **Circular Oracle Dependence** | Using WARP3D-generated `API TR 579-A` or `NUREG/CR-6317` alone masks shared modeling errors. | Exclude `API TR 579-A` as a physical oracle; anchor `BM-06`–`BM-06b` to EPRI NP-1931, Dodds & Healy (1991), and Quest (2023), treating `NUREG/CR-6317` as secondary SGC parity. |
| **Collapsed-Wedge Finite-Strain Inversion** | Large-strain blunting inverts collapsed quarter-point wedges at sharp tips (Annex 9G §9G.3.7). | Restrict collapsed wedges to small-strain tests (`BM-01`–`BM-06`); use finite-root-radius notch meshes (`BM-06a`, §9G.3.6) for finite strain. |
| **Isothermal Constitutive Kernel Constraint** | Layer 1A `Elastic` and `Flow::Table` lack $E(T)$ and $\sigma_y(T)$ temperature tables in Phases 0–3. | Lock `BM-00d` and `BM-04` to isothermal $E, \nu, \alpha$; gate Cast3M `thpl1` thermoplastic tests until $E(T)/\sigma_y(T)$ support lands. |
| **Large-Mesh Memory Ceiling in CI** | High-DOF 3D Hex20 runs can exhaust workstation or runner RAM. | Enforce portable solver RSS scaling caps in `BM-00f` (Tier 2/Tier 3) and isolate `< 30 s` fast checks in Tier 1. |

---

## 2. Master Benchmark Verification Matrices (Authoritative Summary)

These tables are the **authoritative specification** of benchmark phase assignment, subsystem scope, primary checks, and acceptance tolerances; every value matches Section 3 identically.

### 2.1 Layer 1A Native Kernel & Surgical Patch Matrix (Phase 0 — Reuse Gate)

`BM-00a`–`BM-00f` validate **unpatched Layer 1A** capabilities independently before porting `fracture_engine`. `BM-00g`–`BM-00i` validate the **three surgical patches**.

| Test ID | Phase / Scope | Reused Native Entrypoints & Internal Targets (DOC-02) | Benchmark & Reference | Primary Quantities Checked | Acceptance Tolerance |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **BM-00a** | Phase 0 (Unpatched) | `fem::shape::{hex8, hex20}`, `fem::quadrature::{Rule, Rule::points}` (internal unit test `hexahedron_and_face_rules`) | MacNeal & Harder (1985); Henshell & Shaw (1975); Barsoum (1976); NASA NTRS 19770013561 | 3D 7-element distorted patch constant stresses; collapsed quarter-point Hex20 $\det J > 0$ & straight-edge area across `Rule::Hex(2)` (8-pt) and `Rule::Hex(3)` (27-pt); quarter-point stiffness/energy convergence `Rule::Hex(3)` (27-pt) vs. `Rule::Hex(4)` (64-pt), standardizing crack-tip Hex20 on `Rule::Hex(3)` | Patch stress/strain error `< 1e-12`; $\det J > 0$ at all GPs; straight-edge area exact `< 1e-12`; `Rule::Hex(3)` vs. `Rule::Hex(4)` stiffness/energy parity `< 0.5%` |
| **BM-00b** | Phase 0 (Unpatched) | `fem::element::{Solid, Formulation}`, `solver::{solve_static, solve_nonlinear}` (internal: `hybrid.rs::{hybrid_stiffness, PressureField}`, `finite.rs::mixed_responses`) | MacNeal & Harder (1985) Lamé cylinder; Schröder et al. (2020) & OpenGeoSys Cook's Membrane; Abaqus 3.2.14 / analytical Mises cylinder | Thick-walled cylinder bore $u_r, \sigma_\theta$ ($\nu = 0.49, 0.499, 0.4999$); Cook's membrane tip $u_y$ & smooth hydrostatic pressure; elastic-plastic cylinder $p_y, p(c), p_c$; cross-check vs. WARP3D B-bar | Lamé & analytical plastic cylinder `< 0.5%`; Cook's membrane `< 1.0%` vs. converged ref & WARP3D B-bar; smooth pressure field (no checkerboarding) |
| **BM-00c** | Phase 0 (Unpatched) | `fem::plasticity::{J2, Flow, PointState, J2::radial_return, J2::tangent}` (internal: `plasticity.rs::table`), `fem::elastoplastic::{finite_isochoric, small}`, `fem::finite::Solid::{finite_strain, geometric_stiffness}`, `model::materials::{Hardening, HardeningPoint}` | Simo (1992); Miehe, Apel & Lambrecht (2002); Nagtegaal & de Jong (1982); Dodds & Healy (1991, SRS-558) | Yield residual; consistent algorithmic tangent vs. central FD Jacobian; uniaxial coaxial ($\tau, \sigma, P$); finite-strain simple shear monotonicity & parity vs. WARP3D unrotated Cauchy ($\gamma \le 0.50$) | Yield residual `< 1e-10`; tangent vs. FD `< 1e-6`; small-strain parity `< 0.5%`; finite-strain parity `< 1.0%` ($\gamma \le 0.50$) |
| **BM-00d** | Phase 0 (Unpatched) | `fem::element::{ThermalStrain, Solid::thermal_load, Solid::initial_stress_load}` (internal: `initial_stress_at`), `fem::finite::Temperature` (internal: `Heat`), `solver::system::Elem::{thermal_strain, initial_stress}` | NAFEMS Test LE11 (1990); Timoshenko & Goodier (1970) hollow cylinder (isothermal $E, \nu$) | Unconstrained thermal bar expansion; constrained bar $\sigma = -E\alpha\Delta T$; linear initial-stress static force balance; LE11 $\sigma_{zz}(A)$; logarithmic hollow-cylinder stresses | Free bar `< 1e-12`; constrained bar `< 1e-10`; linear initial-stress residual `< 1e-10`; NAFEMS LE11 `< 2.0%` (fine Hex20 vs. `-105.0 MPa`); hollow cylinder `< 0.5%` |
| **BM-00e** | Phase 0 (Unpatched) | `fem::face::{pressure, follower_pressure}`, `fem::finite::Solid::nonlinear` (internal follower load stiffness) | Schweizerhof & Ramm (1984); Shvartsman (2007); analytical Elastica & ring buckling | Circular ring 3:4 hydrostatic follower vs. dead buckling $p_{\text{cr}}$; large-deflection cantilever dead vs. follower tip $(u_x, u_y, \theta_{\text{tip}})$; NR convergence order | Ring $p_{\text{cr}}$ `< 1.0%`; cantilever tip `< 0.5%` vs. Elastica & WARP3D; quadratic NR convergence order preserved |
| **BM-00f** | Phase 0 (Unpatched) | `solver::cholesky::{UpperColumns, Factor}`, `solver::ldlt::LdltFactor`, `solver::nonlinear::{solve_nonlinear, CriticalPoint}` (internal: `Run`, `Run::increment`, `Run::line_search`) | NAFEMS Perforated Strip; Sze, Liu & Lo (2004) Hinged Cylindrical Roof | Linear relative residual `||Kx - f|| / ||f||`; strip collapse $p^*$; hinged roof `CriticalPoint` & LDLT negative pivots; 10k–100k DOF Hex20 NR scaling & portable peak solver RSS | Linear residual `< 1e-12`; strip collapse `< 1.5%`; quadratic NR convergence order preserved and `<= 6` iterations per step; peak solver RSS `<= 4.0 GiB` (50k DOFs) and `<= 7.0 GiB` (100k DOFs) |
| **BM-00g** | Phase 0 (**Patch 1**) | `fem::plasticity::{PointState, Flow::Table}`, `fem::elastoplastic` stress-work $W_{\text{mech}}$ history | Simo (1992); Miehe et al. (2002); Kumar, German & Shih (1981, EPRI NP-1931) | Monotonic coaxial $W_e, W_p, W_{\text{tot}}$; cyclic unload recovery $\Delta W_{\text{mech}} = -W_e$ preserving $W_p$; Bauschinger reverse yield; Ramberg-Osgood `Flow::Table` ($N \ge 50$ log-spaced from $0.50\,\sigma_0$) | $W_e, W_p, W_{\text{tot}}$ exact `< 1e-9`; `Flow::Table` ($N \ge 50$) $W_p$ error `< 0.05%` |
| **BM-00h** | Phase 0 (**Patch 2**) | `fem::finite::Solid::nonlinear`, `fem::hybrid` (internal `hybrid.rs`), `fem::finite::Solid::finite_strain` Step-0 $\sigma^0, \varepsilon^0$ | Analytical Mises autofrettage cylinder; Lei, O'Dowd & Webster (2000) | Uncracked plate shifted-Legendre self-equilibrated Step-0 residual (elastic $\sigma_0 < \sigma_y$ and over-yield relaxation $\sigma_0 > \sigma_y$ in standard + `hybrid.rs`); autofrettage unload/re-import Step-0 equilibrium | Step-0 `||R|| / ||F_int|| < 1e-10`; elastic `||u|| < 1e-12` in 1 iter; over-yield relaxation `<= 6` NR iters; autofrettage re-import stress shift `< 0.5%` |
| **BM-00i** | Phase 0 (**Patch 3**) | Read-only `GaussPointSnapshot` trait $(F, \sigma, W_{\text{mech}}, \varepsilon^{\text{th}}, \varepsilon^0, u)$ & PK1 $P = \det(F)\,\sigma\,F^{-T}$ | Moran & Shih (1987); MacNeal & Harder (1985) Twisted Beam; FieldCraft Issue #90 Voigt order | Scalar ($J, W_{\text{mech}}$) & tensor ($\sigma, P$) $60^\circ$ rotation objectivity; PK1 non-symmetry ($P_{12} \ne P_{21}$); 3D Voigt shear ordering `(xx, yy, zz, xy, xz, yz)` | Scalar objectivity `< 1e-12`; tensor objectivity `< 1e-10`; exact $P_{12} \ne P_{21}$ within `< 1e-10`; twisted beam `< 1.0%` & tri-shear cube exact `< 1e-12` |

### 2.2 Layer 1B Fracture Engine Matrix (`crates/fracture_engine`, Phases 1–3 & Phase 5)

| Test ID | Phase | Benchmark Suite & Primary Reference | Subsystem Verified (`di*.f` & Layer 1A) | Primary Quantities Checked | Acceptance Tolerance |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **BM-01a** | Phase 1/2 (Code Verif.) | Analytical Williams & Point-Force Snapshot Injection — ASME V&V 10-2019; Shih et al. (1986); Nakamura & Parks (1992) | Isolated `fracture_engine` (`didriv.f`, `distup.f`, `dimrot.f`, `diexp4.f`, `difrar.f`, `di1dsf.f::di_extrap_to_nodes`, `dielem_a.f`, `dielem_b.f`, `dicmj.f`) via direct `GaussPointSnapshot` injection | Recovered $K_I, K_{II}, K_{III}, T_{11}, T_{33}$ on straight & curved rotated 5-ring Hex20 crack tubes; Hex8/Hex20 polynomial $\partial W_{\text{mech}}/\partial X_1$ & $\partial \varepsilon^{\text{th}}/\partial X_1$ extrapolation | Rings 2–5 `< 0.05%` vs. prescribed $(K, T)$; rotation sensitivity `< 0.01%`; polynomial gradient error `< 1e-11` |
| **BM-01b** | Phase 1/2 (Closed Loop) | Embedded Penny & Elliptical Cracks — Sneddon (1946); Irwin (1962); Kassir & Sih; He & Hutchinson; Wang (2004) | `distup.f`, `di1dsf.f::di_calc_curvature`, `difrar.f::di1dsfb`, `dielem_a.f`, `dielem_b.f`, `dicmj.f::dicmj` | Penny ($a=c$) & elliptical ($a/c = 0.5, 0.2$) exact $K_I(\phi)$ & penny $T_{11}/\sigma = -(1+2\nu)/2$; tilted penny ($\beta = 30^\circ, 45^\circ, 60^\circ$) & elliptical shear mixed-mode $K_I, K_{II}, K_{III}$; circle curvature $R=a$ | Exact $K_I$ & $T_{11}$ `< 0.5%`; Kassir-Sih & He-Hutchinson $K_{II}, K_{III}$ `< 1.0%`; outer-ring spread `< 0.5%` |
| **BM-01c** | Phase 1 (q-Field) | Symmetry, q-Functions & Free-Surface Vertex — Li et al. (1985); Dodds & Vargas (1988); Nakamura & Parks (1988); Benthem (1977) | `distup.f` (symmetry flags), `diexp4.f` vs. Types 1–3, `difrar.f::di1dsfb` ($A_q$) | Full vs. half/quarter symmetry parity; Type 4 average vs. $A_q$-weighted Types 1–3 integral; linear vs. quadratic front $q$; $\nu = 0.0$ flat $J(z)$ vs. $\nu = 0.30$ free-surface vertex layer ($r_{\text{box}} < a^2/c$) | Symmetry parity `< 1e-10`; Type 4 vs. pointwise integral `< 0.2%`; linear vs. quadratic $q$ `< 0.5%`; $\nu = 0.0$ $J(z)$ spread `< 0.2%` (`< 0.5%` interior at $\nu = 0.30$) |
| **BM-01** | Phase 1 | Semi-Elliptical Surface Crack in Plate — Raju & Newman (1979) FEA & Newman & Raju (1981) Empirical | Hex20 (`Rule::Hex(3)`) + `diexp4.f::diexp4`, `difrar.f::di1dsfb`, `dimrot.f::{dimrott, dimrot_coord_displ, di1dsfc}`, `dielem_a.f`, `dicmj.f::dicmj` | $K_I(\phi) = \sqrt{J \cdot E'}$ ($E'=E/(1-\nu^2)$) across $5^\circ \le \phi \le 90^\circ$ ($\phi < 5^\circ$ excluded), $r_{\text{box}} < a^2/c$; tension ($a/t = 0.2, 0.5, 0.8$) & pure bending ($a/t = 0.2, 0.5$, or $S_t \ge S_b$ for $0.8$) | Rings 2–5 spread `< 1.0%`; vs. WARP3D `< 0.5%`; vs. Raju & Newman (1979) FEA `< 1.5%`; vs. Newman & Raju (1981) empirical `< 3.0%` (excluding $4.8\%$ formula overshoot at $a/c = 0.2, a/t = 0.8$) |
| **BM-02** | Phase 2 | 3D Mixed-Mode & Curved Cracks — Walters, Paulino & Dodds (2005); Gosz, Dolbow & Moran (1998); Gosz & Moran (2002) | `dielem_b.f::{di_calc_distance, di_calc_aux_fields_k}`, `di1dsf.f::di_calc_curvature`, `dielem_a.f`, `dicmj.f::dicmj` | Slanted through-crack ($\beta = 30^\circ, 45^\circ$), inclined non-planar & traction-loaded curved cracks $K_I(s), K_{II}(s), K_{III}(s)$; total $J_{\text{domain}}$ vs. $(K_I^2+K_{II}^2)/E' + K_{III}^2/(2\mu)$ | Energy consistency `< 0.5%`; vs. published SIFs `< 1.0%`; vs. WARP3D `< 0.5%`; Rings 2–5 spread `< 1.0%` |
| **BM-03** | Phase 2 | 3D Solid $T$-Stress & Crack-Face Pressure — Nakamura & Parks (1992); Wang (2003); Wang & Bell (2004); Lewis & Wang (2008) ($R/t = 10, 20$) | `fem::face` + `dielem_b.f` ($T$-stress), `dielem_c.f::di_calc_surface_i` ($\bar{J}_{\text{face}}$), `di1dsf.f::di_calc_e33` | 3D solid $T_{11}(s)$, $T_{33}(s) = E\varepsilon_{33} + \nu T_{11}$, biaxiality $B = T_{11}\sqrt{\pi a}/K_I$, crack-face pressure $\bar{J}_{\text{face}}$; pressure vs. remote tension superposition; thin-wall cylinder $T_{11}$ cross-check | Superposition: $K_I(\phi)$ parity `< 0.5%` and $|(T_{\text{face}} - \sigma_0) - T_{\text{tension}}|/\sigma_0 < 0.5%$; vs. Wang (2003/2004) & Lewis & Wang ($R/t = 10, 20$) `< 1.5%`; vs. WARP3D `< 0.5%`; Rings 2–6 spread `< 1.0%` |
| **BM-04** | Phase 3 | Thermally Stressed 3D Crack — Shih, Moran & Nakamura (1986); Nied & Erdogan (1983); Tada (2000) SECP Weight Function | `fem::element::{ThermalStrain, Solid::thermal_load}` + `di1dsf.f` ($\partial \varepsilon^{\text{th}}/\partial X_1$) + `dielem_a.f` ($\bar{J}_{\text{therm}}$) | Isothermal $E, \nu, \alpha$ SECP quadratic thermal shock & hollow-cylinder circumferential crack $J(s)$ & $K_I$; $\bar{J}_{\text{therm}}$ OFF vs. ON ablation | $\bar{J}_{\text{therm}}$ OFF divergence `> 15%`; $\bar{J}_{\text{therm}}$ ON Rings 2–5+ spread `< 1.0%`; vs. analytical weight-function $K_I$ `< 1.5%`; vs. WARP3D `< 1.0%` |
| **BM-05** | Phase 3 | Self-Equilibrated Residual Stress — Lei, O'Dowd & Webster (2000); Gadallah, Osawa & Tanaka (2017); BS 7910 Annex Q / API 579 9D | Patched Step-0 `initial_stress` + `dielem_a.f` ($\bar{J}_{\text{init}}$), `dielem_c.f` ($\bar{J}_{\text{face}}$), `di1dsf.f` ($\partial \varepsilon^0/\partial X_1$) | Step-0 equilibrium ($F_{\text{ext}} = 0$); self-equilibrated $P_2$/cosine SECP $K_{I,\text{res}}$ & butt-welded surface crack $K_{I,\text{res}}(\phi)$, combined mechanical + residual $J(s)$ | Step-0 equilibrium `||R|| / ||F_int|| < 1e-8` (or `||R|| / ||R_0|| < 1e-8`); vs. analytical weight function, Gadallah et al., and WARP3D `< 1.5%`; outer-ring spread `< 1.5%` |
| **BM-05b** | Phase 3 (Non-Prop.) | Non-Proportional Residual + EPFM — Lei (2005); Lei et al. (2000); Moran & Shih (1987); Annex 9G §9G.5 | `dielem_a.f` ($\bar{J}_{\text{mech}} + \bar{J}_{\text{init}}$ incremental $W_{\text{mech}}$), `dielem_b.f` mechanical-only guard | Step 0 residual yielding $\to$ Step 1 ramp ($L_r = 0 \to 1.0$) $\to$ Step 2 unload ($0.5$) & reload ($1.1$); $J_{\text{mod}}$ path independence; I-integral guard | Omitting $\bar{J}_{\text{init}}$ diverges `> 30%`; Rings 2–6 $J_{\text{mod}}$ spread `< 2.0%`; mechanical-only I-integral guard flags/rejects active residual/plastic steps |
| **BM-06** | Phase 3 (`Flow::Table`); Phase 5 (`mm02.f`) | Small-Strain EPFM C(T) & SE(B) — Kumar, German & Shih (1981, EPRI NP-1931); NUREG/CR-6317 (SGC secondary parity) | `fem::hybrid` + `fem::elastoplastic` + Patch 1 $W_{\text{mech}}$ (`Flow::Table`, $N \ge 50$ log-spaced from $0.50\,\sigma_0$) + `dielem_a.f` (small-strain SGC) | Small-strain SGC 1T C(T) & SE(B) $J_{\text{ep}}(P)$, local $J(z)$ anticlastic peak at $x_3/(B/2) = 0.53$, deep-notch $\eta_{\text{pl}} \approx 2.0$, CTOD drop | vs. EPRI NP-1931 & WARP3D golden `< 1.5%`; vs. NUREG/CR-6317 SGC `< 2.0%`; outer-ring spread `< 1.5%` |
| **BM-06a** | Phase 3 (Finite Strain) | Finite-Strain Crack-Tip Blunting — Dodds & Healy (1991, SRS-558); Annex 9G §9G.3.6 | `fem::hybrid` (Hex8) & `fem::finite` (Hex20) + `elastoplastic::finite_isochoric` + Patch 3 PK1 $P$ + `dielem_a.f` ($V_0$) | Blunt-notch SSY boundary layer ($\rho_0 = b_0/2, R = 5000 b_0$) far-field ($r > 5\delta_t$ to $R/2$) $J$, $J_{\text{el}} = K_I^2/E'$, Hex8 vs. Hex20 parity | Far-field ($r > 5\delta_t$) ring spread `< 1.0%`; vs. $K_I^2/E'$ & WARP3D `< 1.5%`; Hex8 (`hybrid`) vs. Hex20 (27-pt) parity `< 1.5%` |
| **BM-06b** | Phase 3 (Shell EPFM) | Pressurized Cylinder Axial Surface Crack — Quest Integrity (2023); Raju & Newman (1982) | `fem::hybrid` + `fem::face` (bore + crack-face pressure) + `dielem_a.f` + `dielem_c.f` | Pressurized pipe ($R_i/t = 10$, $a/t = 0.5$, $a/c \in \{0.4, 1/3\}$) elastic $K_I(\phi)$ & elastic-plastic $J_{\text{ep}}(p)$ ($L_r \in [0.4, 1.1]$) | Elastic $K_I$ vs. Raju & Newman (1982) `< 2.5%`; $J_{\text{ep}}(p)$ vs. Quest (2023) `< 3.0%`; outer-ring spread `< 1.5%`; vs. WARP3D `< 1.5%` |

### 2.3 Layer 2 API 579-1 Part 9 Level 3 Engine Matrix (`crates/ffs_part9`, Phase 4 & Phase 5)

| Test ID | Phase | Benchmark Suite & Standard Reference | Subsystem Verified | Primary Quantities Checked | Acceptance Tolerance |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **BM-L2a** | Phase 4 | Level 3 Methods A, B & C (Option 3 FAD) — API 579-1 Eq. 9.22, Eq. 9.19, Annex 9G Eq. (9G.4); API 579-2 Examples 9.11 & 9.12 | `crates/ffs_part9::fad` (with Layer 1B $J_e, J_{\text{ep}}, K_I^P$) | Method C $K_r(L_r) = K_I^P/K_J$ using Eq. (9G.4) $0.2\%$-offset $L_r$ normalization; smooth monotonic FAL across $L_r = 1.0$; Example 9.11/9.12 points; negative-$K_I$ clamping & `DOC-01` §6.2 edge cases | Closed-form Eq. 9.19/9.22/9G.4 `< 1e-10`; API 579-2 Examples 9.11 & 9.12 `< 1.0%`; monotonic decreasing $K_r(L_r)$ without oscillation near $L_r = 1.0$ |
| **BM-L2b** | Phase 4 | Direct Driving Force, Annex 9H & Audit Trail — API 579-1 Annex 9G §9G.5, Annex 9H Eqs. (9H.1–9H.17); DOC-01 §6.4 | `crates/ffs_part9::{direct, constraint, audit}` | §9G.5 $K_J \le K_{\text{mat}}$ + separate collapse check; Annex 9H $T_\sigma$, $\Delta T_0$, constraint-modified $K_{\text{mat}}(P_f, L)$; deterministic `serde_json` + Markdown V&V header | Annex 9H closed-form `< 1e-10`; same-arch bit-identity (`< 1e-10` cross-arch); 100% JSON schema & SHA-256 fixture digest coverage |
| **BM-L2c** | Phase 5 (Staged) | Ductile Tearing & Triaxiality — Method D (§9.4.4.1(d), Annex 9F §9F.4.13); non-Annex-9H $J$-$Q$ (O'Dowd & Shih; NUREG/CR-6317) | `crates/ffs_part9::stability` | Fishhook locus tangency instability; $Q$ ($r = 2 J/\sigma_0$) vs. $J/(b \sigma_0)$ trajectory parity | Power-law tangency point `< 0.5%`; $J$-$Q$ trajectory parity `< 2.0%` vs. NUREG/CR-6317 / WARP3D |

---

## 3. Detailed Benchmark Specifications

Full tabulated reference values (collapsed-wedge Jacobians, Newman-Raju tables, Wang & Bell $T$-stress rows, EPRI $h_1$ values, and Elastica deflections) live in [Phase 1A_1B Verification Benchmarks.md](./Phase%201A_1B%20Verification%20Benchmarks.md) and are cross-linked below rather than duplicated verbatim.

### 3.0 Layer 1A Execution Scope, Fixture Strategy & Patch Gates (`BM-00a`–`BM-00i`)

Layer 1A gates execute headless without building FieldCraft GUI, rendering, or WASM targets:
- In `ExMonsterJoker/Fracture-Mechanics-in-Rust`:
  - Tier 1 fast gate: `cargo test --test layer1a_reuse_gate --message-format=short`
  - Large-mesh scaling profile (`BM-00f`): `cargo test --test layer1a_reuse_gate bm00f --release -- --ignored --message-format=short`
- When running upstream unit tests inside `ExMonsterJoker/fieldcraft-WARP3D`:
  - `cargo test -p fieldcraft-fem -p fieldcraft-solver --lib --release --message-format=short`

#### Mesh & Fixture Strategy

Because automatic 3D crack-tube mesh generation is out of scope per [DOC-02](./gap_analysis_doc02.md) (§2.2), benchmarks split deterministically by geometry complexity:

| Generation Strategy | Repository Path / Module | Covered Benchmarks |
| :--- | :--- | :--- |
| **Procedural Rust Builders** | `test/layer1a_reuse_gate.rs` and `crates/fracture_engine/tests/` | `BM-00a`–`BM-00i`, `BM-01a`, `BM-01c`, `BM-04` SECP, `BM-05` / `BM-05b` SECP |
| **Checked-In Static Hex20 Meshes** | `test/fixtures/meshes/` (neutral JSON / Abaqus `.inp` meshes, enforcing $r_{\text{box}} < a^2/c$ for curved surface cracks) | `BM-01b`, `BM-01`, `BM-02`, `BM-03`, `BM-04` cylinder, `BM-05` weld, `BM-06`, `BM-06a`, `BM-06b` |
| **WARP3D Golden Output Fixtures** | `test/fixtures/warp3d_golden/` (versioned JSON extracted offline from plain-text `WARP3D/verification/run_J_tests.py` logs) | `BM-01`–`BM-06b` secondary parity assertions |

- **BM-00a (Patch & Collapsed Wedge Quadrature):** Validates the MacNeal & Harder (1985) 7-element distorted `[0, 1]^3` cube ($E = 10^6, \nu = 0.25$, exact constant stress $\sigma_{ii} = 2000.0$, $\tau_{ij} = 400.0$, error `< 1e-12`) alongside a single collapsed quarter-point Hex20 wedge ($L = 1.0, t = 1.0$, face $\xi = -1$ collapsed, radial mid-side nodes at $L/4$, $2\alpha \in \{22.5^\circ, 30^\circ, 45^\circ, 60^\circ\}$). Confirms $\det J > 0$ at all Gauss points and exact straight-edge cross-sectional area (`< 1e-12`) across `Rule::Hex(2)` (8-pt) and `Rule::Hex(3)` (27-pt), and verifies collapsed quarter-point stiffness and strain-energy convergence between `Rule::Hex(3)` (27-pt) and `Rule::Hex(4)` (64-pt) within `< 0.5%`, standardizing all crack-tip Hex20 elements on `Rule::Hex(3)` (see [Phase 1A_1B Verification Benchmarks.md](./Phase%201A_1B%20Verification%20Benchmarks.md) §2 for wedge tables).
- **BM-00b (Volumetric Locking Mitigation):** Pairs the MacNeal & Harder plane-strain Lamé thick cylinder ($R_1 = 3.0, R_2 = 9.0, E = 1000.0, p = 1.0$, $\nu \in \{0.49, 0.499, 0.4999\}$, `< 0.5%`), OpenGeoSys ($\nu = 0.499$) and Schröder et al. (2020) Cook's membrane (`< 1.0%`), and the Abaqus 3.2.14 / analytical elastic-plastic cylinder ($R_i = 100\text{ mm}, R_o = 200\text{ mm}, E = 207\text{ GPa}, \sigma_y = 355\text{ MPa}$, `< 0.5%`), confirming smooth pressure recovery via `Solid` mixed (`hybrid_stiffness`, `mixed_responses`) formulations without checkerboard oscillation. Reduced-integration hourglass controls do not apply to FieldCraft's full-integration mixed solid kernels.
- **BM-00c (J2 Plasticity & Simple Shear Parity):** Validates small- and finite-strain `J2::radial_return`, `J2::tangent`, `finite_isochoric`, and `small` on uniaxial coaxial tension ($E = 200\text{ GPa}, \nu = 0.3, \sigma_{y0} = 250\text{ MPa}, H = 2000\text{ MPa}$), biaxial loading, and homogeneous simple shear against Simo (1992), Miehe et al. (2002), Nagtegaal & de Jong (1982), and Dodds & Healy (1991). Yield residual `< 1e-10`, tangent vs. central FD `< 1e-6`, small-strain parity `< 0.5%`, and finite-strain Hencky vs. WARP3D Green-Naghdi shear parity `< 1.0%` bounded to $\gamma \le 0.50$ (above which the two finite-rotation models physically diverge).
- **BM-00d (3D Thermoelasticity & Linear Step-0 Patch):** Combines unconstrained free-expansion (`< 1e-12`), constrained thermal bar (`< 1e-10`), and linear `initial_stress_load` equilibrium (`< 1e-10`) with NAFEMS Test LE11 (`< 2.0%` fine Hex20 vs. `-105.0 MPa`) and the Timoshenko & Goodier steady-state hollow cylinder ($R_i = 100\text{ mm}, R_o = 200\text{ mm}, \Delta T = -200^\circ\text{C}$, isothermal $E = 200\text{ GPa}, \nu = 0.3$, `< 0.5%`).
- **BM-00e (Follower vs. Dead Pressure):** Verifies Schweizerhof & Ramm (1984) circular ring 3:4 hydrostatic-vs-dead buckling ($R = 1000\text{ mm}$, $p_{\text{cr}}$ within `< 1.0%`) and the Shvartsman (2007) / Elastica large-deflection cantilever ($L = 1000\text{ mm}$, `< 0.5%` tip parity, quadratic NR convergence order preserved).
- **BM-00f (Sparse Direct Solve, Limit-Load Collapse & RSS Scaling):** Evaluates `cholesky`, `ldlt::LdltFactor`, `solve_nonlinear`, and `CriticalPoint` on the NAFEMS perforated strip ($p^* = 121.5\text{ MPa}$ plane stress, $133.65\text{ MPa}$ plane strain, `< 1.5%`), Sze, Liu & Lo (2004) hinged cylindrical roof (`CriticalPoint` limit-point/LDLT negative-pivot detection), and 10k–100k DOF Hex20 meshes (`||Kx - f|| / ||f|| < 1e-12`, quadratic NR convergence order preserved in `<= 6` iterations per step, portable peak solver RSS `<= 4.0 GiB` at 50k DOFs and `<= 7.0 GiB` at 100k DOFs; the 7.8 GiB WSL2 host limit belongs in developer runbooks rather than portable acceptance gates).
- **BM-00g (Patch 1 — Stress-Work Density $W_{\text{mech}}$ & `Flow::Table`):** Validates monotonic coaxial finite-strain tension $W_e, W_p, W_{\text{tot}}$ (`< 1e-9`), cyclic load-unload-reverse recovery ($\Delta W_{\text{mech}} = -W_e$ keeping irreversible $W_p$ intact) with Bauschinger reverse yield, and $N \ge 50$ log-spaced Ramberg-Osgood `Flow::Table` segments starting at $0.50\,\sigma_0$ ($W_p$ error `< 0.05%`).
- **BM-00h (Patch 2 — Nonlinear Step-0 `initial_stress` & $\varepsilon^0$):** Validates shifted-Legendre self-equilibrated residual stress ($W_{\text{plate}} = 100\text{ mm}, H = 200\text{ mm}, t = 20\text{ mm}, \sigma_y = 355\text{ MPa}$) in both `Solid::nonlinear()` and `hybrid.rs` for elastic ($\sigma_0 = 200\text{ MPa}$, `||u|| < 1e-12`, 1 iter, `||R|| / ||F_int|| < 1e-10`) and over-yield ($\sigma_0 = 450\text{ MPa}$, `<= 6` NR iters), plus autofrettage cylinder re-import (`< 0.5%` stress shift).
- **BM-00i (Patch 3 — `GaussPointSnapshot`, PK1 $P$ & Voigt Indexing):** Applies non-coaxial finite deformation $F_0$ followed by a $60^\circ$ rigid-body rotation $Q$ to check scalar objectivity (`|J_1 - J_0| < 1e-12`, `|W_{\text{mech},1} - W_{\text{mech},0}| < 1e-12`), tensor objectivity (`||sigma_1 - Q sigma_0 Q^T||_F < 1e-10`, `||P_1 - Q P_0||_F < 1e-10`), exact non-symmetry ($P_{12} \ne P_{21}$ within `< 1e-10` of analytical values), and `(xx, yy, zz, xy, xz, yz)` shear ordering via the MacNeal & Harder twisted beam (`< 1.0%`) and tri-shear cube (`< 1e-12`).

### 3.1 Isolated Code Verification, Closed-Loop & Free-Surface Gates (`BM-01a`, `BM-01b`, `BM-01c`)

- **BM-01a (Analytical Snapshot Injection — Code Verification):** Bypasses Layer 1A FEA and injects exact closed-form Williams series and point-force auxiliary fields ($E = 200\text{ GPa}, \nu = 0.3, K_I = 40, K_{II} = 25, K_{III} = 15\text{ MPa}\sqrt{\text{m}}, T_{11} = -80\text{ MPa}, \varepsilon_{33} = 2\times 10^{-4}$) into straight and curved ($R = 100\text{ mm}$) rotated 5-ring Hex20 crack tubes, plus Hex8/Hex20 polynomial $W_{\text{mech}}(X)$ and $\varepsilon^{\text{th}}(X)$ fields into `di1dsf.f::di_extrap_to_nodes`. Pass criteria: `< 0.05%` across Rings 2–5, `< 0.01%` rotation sensitivity, and `< 1e-11` polynomial derivative error.
- **BM-01b (Embedded Closed-Loop Penny & Elliptical Cracks):** Embeds circular ($a=c$) and elliptical ($a/c = 0.5, 0.2$) cracks inside a large elastic cube ($a/W_{\text{plate}} = 0.08, E = 200\text{ GPa}, \nu \in \{0.25, 0.30\}$) under remote tension and tilted mixed-mode angles ($\beta \in \{30^\circ, 45^\circ, 60^\circ\}$), exercising `distup.f` closed loops and `di1dsf.f::di_calc_curvature`. Pass criteria: `< 0.5%` vs. Irwin/Sneddon exact $K_I$ and Wang (2004) $T_{11}/\sigma = -(1+2\nu)/2$; `< 1.0%` vs. Kassir-Sih & He-Hutchinson $K_{II}, K_{III}$; outer-ring spread `< 0.5%`.
- **BM-01c ($q$-Function, Symmetry & Benthem Vertex Layer):** Analyzes a center-cracked plate ($2a/2W_{\text{plate}} = 0.2, B/a = 0.5$) across full, half, and quarter meshes at $\nu = 0.0$ and $\nu = 0.30$ with $r_{\text{box}} < a^2/c$. Pass criteria: symmetry scaling `< 1e-10`; Type 4 average (`diexp4.f`) vs. $A_q$-weighted Types 1–3 sum `< 0.2%`; linear vs. quadratic front $q$-interpolation `< 0.5%`; $\nu = 0.0$ flat $J(z)$ spread `< 0.2%` and $\nu = 0.30$ interior spread `< 0.5%` reproducing Nakamura & Parks (1988) free-surface attenuation within $0.5 B$.

### 3.2 BM-01: Semi-Elliptical Surface Crack in Plate under Tension & Bending

- **References:** Raju & Newman (1979) (*EFM* 11(4):817–829, Table 1 tension FEA) and Newman & Raju (1981) (*EFM* 15(1–2):185–192, empirical tension/bending equations); tabulated targets in [Phase 1A_1B Verification Benchmarks.md](./Phase%201A_1B%20Verification%20Benchmarks.md) §3.
- **Test Matrix:**
  - **Geometry:** Quarter-symmetry Hex20 (`Rule::Hex(3)`) flat plate with thickness $t$, half-width $W_{\text{plate}} \ge 8c$, half-length $L \ge 8c$, centered semi-elliptical crack depth $a$ and half-length $c$, crack-tube radius obeying $r_{\text{box}} < a^2/c$, and minimum 5 concentric focused rings (`Rings 2..5`).
  - **Ratios:** $a/t \in \{0.2, 0.5, 0.8\}$ and $a/c \in \{0.2, 0.5, 1.0\}$.
  - **Material & Loading:** $E = 207\text{ GPa}, \nu = 0.3$; remote uniform tension ($\sigma_0 = 100\text{ MPa}$) across all $(a/t, a/c)$, and pure out-of-plane bending ($\sigma_b = 100\text{ MPa}$) for $a/t \in \{0.2, 0.5\}$ (superimposing uniform tension $S_t \ge S_b$ at $a/t = 0.8$ to prevent compressive crack-face closure without contact).
- **Subsystems Isolated:** Native Hex20 stiffness (`fem::shape::hex20`), `diexp4.f::diexp4`, `difrar.f::di1dsfb`, `dimrot.f::{dimrott, dimrot_coord_displ, di1dsfc}`, `dielem_a.f`, and `dicmj.f::dicmj` ($K_I = \sqrt{J \cdot E'}$, with plane-strain $E' = E/(1-\nu^2)$ scoped to $5^\circ \le \phi \le 90^\circ$).
- **Quantitative Pass Criteria:**
  - **Domain Independence:** Rings 2–5 spread in $J$ `< 1.0%` across $5^\circ \le \phi \le 90^\circ$ ($\phi < 5^\circ$ excluded due to Benthem's $r^{-0.452}$ corner singularity).
  - **Code Parity:** `< 0.5%` vs. WARP3D golden fixture.
  - **Benchmark Accuracy:** `< 1.5%` vs. Raju & Newman (1979) FEA tables; `< 3.0%` vs. Newman & Raju (1981) empirical equation (excluding the known $4.8\%$ empirical overshoot at $a/c = 0.2, a/t = 0.8$).

### 3.3 BM-02: 3D Mixed-Mode (I + II + III) & Non-Planar Curved Cracks

- **References:** Walters, Paulino & Dodds (2005) (*EFM* 72(11):1635–1663, homogeneous 3D curved cracks with face tractions — *not* the 2006 FGM paper), Gosz, Dolbow & Moran (1998), and Gosz & Moran (2002).
- **Test Matrix:** Slanted through-crack ($\beta = 30^\circ, 45^\circ$), inclined non-planar elliptical crack, and traction-loaded curved crack ($E = 200\text{ GPa}, \nu = 0.25$) under remote tension / surface tractions.
- **Subsystems Isolated:** `dielem_b.f::{di_calc_distance, di_calc_aux_fields_k}`, `di1dsf.f::di_calc_curvature`, `dielem_a.f`, and `dicmj.f::dicmj`.
- **Quantitative Pass Criteria:**
  - **Energy Consistency:**
    $$J_{\text{total}} = \frac{K_I^2 + K_{II}^2}{E'} + \frac{K_{III}^2}{2\mu} \quad \text{within } < 0.5\% \text{ tolerance}$$
  - **Published Accuracy, Spread & Parity:** $K_I(s), K_{II}(s), K_{III}(s)$ within `< 1.0%` of published Walters et al. (2005) / Gosz & Moran (2002) curves, `< 0.5%` vs. WARP3D golden fixtures, and Rings 2–5 spread `< 1.0%`.

### 3.4 BM-03: 3D Solid $T$-Stress ($T_{11}, T_{33}$) & Pressurized Crack-Face Benchmark

- **References:** Nakamura & Parks (1992) (*IJSS* 29(13):1597–1611), Wang (2003) (*EFM* 70(6):731–756, 3D Hex20 tension/bending $T$-stress), Wang & Bell (2004) (*EFM* 71(9):1477–1496, 3D Hex20 uniform/linear/parabolic/cubic crack-face pressure); Lewis & Wang (2008) (`ABAQUS S8R` shells) restricted to thin-wall $R/t \in \{10, 20\}$ mid-thickness $T_{11}$ cross-checks (thick-wall $R/t = 5$ shell comparison omitted). Tabulated $V_i = T/\sigma_0$ targets live in [Phase 1A_1B Verification Benchmarks.md](./Phase%201A_1B%20Verification%20Benchmarks.md) §3.
- **Test Matrix:** Quarter-symmetric Hex20 surface-cracked plates ($W_{\text{plate}}/c = 16, L/W_{\text{plate}} = 1, a/t \in \{0.2, 0.4, 0.6, 0.8\}, a/c \in \{0.2, 0.4, 0.6, 1.0\}$, evaluated over $5^\circ \le \phi \le 90^\circ$) and thin-wall hollow cylinders ($R/t \in \{10, 20\}$), $E = 206\text{ GPa}, \nu = 0.3$, under uniform ($P_0$), linear $P_0(1 - y/a)$, parabolic, and cubic crack-face pressure plus combined remote tension/bending.
- **Subsystems Isolated:** `fem::face::{pressure, follower_pressure}`, `dielem_b.f` ($T$-stress), `dielem_c.f::di_calc_surface_i` ($\bar{J}_{\text{face}}$), and `di1dsf.f::di_calc_e33` ($T_{33} = E\varepsilon_{33} + \nu T_{11}$).
- **Quantitative Pass Criteria:**
  - **Pressure Superposition:** Uniform crack-face pressure $p = \sigma_0$ vs. remote tension $\sigma = \sigma_0$ must match $K_I(\phi)$ within `< 0.5%` and satisfy the exact non-singular unit shift $T_{\text{tension}} = T_{\text{face}} - \sigma_0$ (verified as $|(T_{\text{face}} - \sigma_0) - T_{\text{tension}}| / \sigma_0 < 0.5\%$).
  - **T-Stress Accuracy & Parity:** $T_{11}(s)$, $T_{33}(s)$, and biaxiality $B = T_{11}\sqrt{\pi a}/K_I$ within `< 1.5%` of Wang (2003), Wang & Bell (2004), Nakamura & Parks (1992), and Lewis & Wang (2008) ($R/t \in \{10, 20\}$), and `< 0.5%` vs. WARP3D.
  - **Ring Variation:** Rings 2–6 spread `< 1.0%`.

### 3.5 BM-04: Thermally Stressed 3D Crack Domain Path-Independence

- **References:** Shih, Moran & Nakamura (1986) (*Int. J. Fract.* 30(2):79–102), Nied & Erdogan (1983), and Tada (2000) SECP weight function.
- **Test Matrix:**
  - **Geometries:** 3D plane-strain single-edge cracked plate (SECP: $W_{\text{spec}} = 100\text{ mm}, 2H = 400\text{ mm}, t = 20\text{ mm}, a/W_{\text{spec}} \in \{0.1, 0.2, 0.3\}$) and thick-walled cylinder ($R_i = 100\text{ mm}, R_o = 200\text{ mm}$) with internal circumferential crack ($a/t = 0.25$).
  - **Material & Thermal Field:** Locked to isothermal $E = 200\text{ GPa}, \nu = 0.3, \alpha = 1.2 \times 10^{-5}/^\circ\text{C}$ matching Layer 1A capabilities (temperature-dependent $\alpha(T)/E(T)$ cases remain gated outside Phases 1–3). SECP quadratic thermal shock $\Delta T(x) = T_0(1 - (2x/W_{\text{spec}} - 1)^2)$ ($T_0 = 200^\circ\text{C}$); cylinder inner-wall shock $\Delta T = -200^\circ\text{C}$.
- **Subsystems Isolated:** `fem::element::{ThermalStrain, Solid::thermal_load}`, `fem::finite::Temperature`, `solver::system::Elem::thermal_strain`, `di1dsf.f` ($\partial \varepsilon^{\text{th}}_{ij}/\partial X_1$), and `dielem_a.f` ($\bar{J}_{\text{therm}}$).
- **Quantitative Pass Criteria:**
  - **Thermal Correction Impact:** Disabling $\bar{J}_{\text{therm}}$ must produce ring divergence `> 15%` across Rings 1–5. Enabling $\bar{J}_{\text{therm}}$ must restore Rings 2–5+ path-independence to `< 1.0%`.
  - **Analytical & Code Parity:** SECP normalized $Y_{\text{th}}$ (`+0.1008` at $a/W_{\text{spec}} = 0.1$, `+0.0392` at $0.2$) within `< 1.5%` of analytical weight-function $K_I$; total thermal $J(s)$ within `< 1.0%` vs. WARP3D.

### 3.6 BM-05 & BM-05b: Self-Equilibrated Residual Stress & Non-Proportional EPFM

- **References:** Lei, O'Dowd & Webster (2000) (*Int. J. Fract.* 106:195–216), Gadallah, Osawa & Tanaka (2017) (*Ocean Eng.* 138:123–139), BS 7910 Annex Q / API 579 Annex 9D (requiring membrane/bending stripping if unconstrained), Lei (2005) (*EFM* 72(4):577–596), and Moran & Shih (1987).
- **Test Matrix & Subsystems Isolated:**
  - **BM-05 (Residual Equilibrium + LEFM/Superposition):** Step-0 `initial_stress` ($F_{\text{ext}} = 0$) imported into the SECP ($W_{\text{spec}} = 100\text{ mm}, a/W_{\text{spec}} \in \{0.1, 0.2, 0.3\}$, parabolic $P_2$ and cosine eigenstrain fields, $E = 206\text{ GPa}, \nu = 0.3, \sigma_y = 355\text{ MPa}$) and Gadallah et al. butt-welded plate surface crack, followed by Step-1 remote tension/bending. Exercises Patch 2 (`Solid::nonlinear()`, `hybrid.rs`), `di1dsf.f` ($\partial \varepsilon^0/\partial X_1$), `dielem_a.f` ($\bar{J}_{\text{init}}$), and `dielem_c.f` ($\bar{J}_{\text{face}}$).
  - **BM-05b (Non-Proportional Elastic-Plastic Residual History — Annex 9G §9G.5):** Cosine-eigenstrain SECP ($a/W_{\text{spec}} = 0.2, \sigma_0 = 0.8\,\sigma_y$, Ramberg-Osgood `Flow::Table` $n = 10$): Step 0 equilibrates residual field with initial crack-tip yielding; Step 1 ramps tension $L_r: 0 \to 1.0$; Step 2 partially unloads ($L_r = 0.5$) and reloads ($L_r = 1.1$). Exercises $\bar{J}_{\text{mech}} + \bar{J}_{\text{init}}$ incremental $W_{\text{mech}}$ and the `dielem_b.f` mechanical-only interaction-integral guard.
- **Quantitative Pass Criteria:**
  - **BM-05 Step-0 Equilibrium:** Out-of-balance residual norm `||R|| / ||F_int|| < 1e-8` (or `||R|| / ||R_0|| < 1e-8` on Step 0 where $F_{\text{ext}} = 0$).
  - **BM-05 Accuracy & Spread:** Residual $K_{I,\text{res}}(\phi)$ and combined $J(s)$ within `< 1.5%` of analytical weight-function values, Gadallah et al. superposition ($\bar{J}_{\text{init}}$ vs. $\bar{J}_{\text{face}}$), and WARP3D; outer-ring spread `< 1.5%`.
  - **BM-05b Non-Proportional Stability & Guard:** Omitting $\bar{J}_{\text{init}}$ diverges `> 30%`; Rings 2–6 spread of $J_{\text{mod}} = J_{\text{mech}} + J_{\text{init}}$ remains `< 2.0%` during active yielding; mechanical-only interaction-integral guard explicitly rejects or flags $I$-integral extraction on active residual/plastic steps.

### 3.7 BM-06, BM-06a & BM-06b: Small-Strain EPFM, Finite-Strain Blunting & Pressurized Shell EPFM

All three EPFM gates use `Flow::Table` ($N \ge 50$ log-spaced true stress-strain points starting at $0.50\,\sigma_0$) in Phase 3; Ramberg-Osgood `mm02.f` deformation plasticity is deferred to Phase 5 per [DOC-01](./Doc01_ffs_level3_warp3d_to_rust_spec.md) (§5). Tabulated EPRI $h_1$ factors live in [Phase 1A_1B Verification Benchmarks.md](./Phase%201A_1B%20Verification%20Benchmarks.md) §3.

- **BM-06 (Small-Strain SGC C(T) & SE(B) — Phase 3; optional `mm02.f` parity Phase 5):**
  - **Geometry & Material:** 1T `C(T)` ($W_{\text{spec}} = 50\text{ mm}, B = 25\text{ mm}, a/W_{\text{spec}} = 0.50, 0.60$) and 1T `SE(B)` ($W_{\text{spec}} = 50\text{ mm}, B = 25\text{ mm}, S = 4W_{\text{spec}}, a/W_{\text{spec}} = 0.10, 0.50$; plus NUREG/CR-6317 $W_{\text{spec}}/B \in \{1, 2, 4\}$ side-grooved/plane-sided matrices), $E/\sigma_0 = 500, \sigma_0 = 400\text{ MPa}, \nu = 0.3, \alpha = 1.0, n \in \{5, 10\}$.
  - **Pass Criteria:** $J_{\text{ep}}(P)$ within `< 1.5%` of Kumar, German & Shih (1981, EPRI NP-1931) and WARP3D golden fixtures; `< 2.0%` vs. NUREG/CR-6317 SGC secondary parity (deep-notch $\eta_{\text{pl}} \approx 2.0$, shallow square SE(B) $J(z)$ peak at $x_3/(B/2) = 0.53$, and ~50% CTOD midplane-to-surface drop); outer-ring spread `< 1.5%`.
- **BM-06a (Finite-Strain Crack-Tip Blunting — Phase 3):**
  - **Geometry & Material:** Plane-strain semi-circular blunt notch ($\rho_0 = b_0/2$, Annex 9G §9G.3.6) inside $R = 5000 b_0$ (smallest tip element $b_0/12$, $E/\sigma_0 = 500, \nu = 0.3, n = 10$) loaded via asymptotic Mode I boundary displacements in 40 increments to $K_I / (\sigma_0 \sqrt{b_0}) = 200$.
  - **Subsystems Isolated:** `fem::hybrid` (Hex8), `fem::finite` (Hex20, `Rule::Hex(3)`), `fem::elastoplastic::finite_isochoric`, Patch 3 non-symmetric $P = \det(F)\sigma F^{-T}$, and `dielem_a.f` reference-configuration integration ($V_0$).
  - **Pass Criteria:** Far-field rings ($r > 5\delta_t$ to $R/2$) spread `< 1.0%`; far-field recovery of $J_{\text{el}} = K_I^2(1-\nu^2)/E$ and WARP3D parity within `< 1.5%`; Hex8 (`hybrid`) vs. Hex20 (27-pt) parity `< 1.5%`.
- **BM-06b (Pressurized Cylindrical Shell EPFM — Phase 3):**
  - **Geometry & Loading:** Pressurized pipe ($R_i/t = 10$) with internal axial semi-elliptical surface flaw ($a/t = 0.5, a/c \in \{0.4, 1/3\}, E/\sigma_0 = 500, n \in \{5, 10\}$) under simultaneous bore and crack-face pressure (`fem::face` + `dielem_c.f`). Excludes WARP3D-generated `API TR 579-A` tables as a physical oracle.
  - **Pass Criteria:** Elastic $K_I(\phi)$ within `< 2.5%` of Raju & Newman (1982); $J_{\text{ep}}(p)$ across $L_r \in [0.4, 1.1]$ within `< 3.0%` of Quest Integrity (2023) curves and `< 1.5%` vs. WARP3D; outer-ring spread `< 1.5%`.

### 3.8 Layer 2 Assessment Verification (`crates/ffs_part9`, Phase 4 & Phase 5)

- **BM-L2a (Phase 4 — Methods A, B, C & Option 3 FAD):** Evaluates `crates/ffs_part9::fad` across Method A (Eq. 9.22), Method B (Eq. 9.19), and Method C (Annex 9G §9G.4 Option 3 FAD):
  $$K_r(L_r) = \frac{K_I^P}{K_J}, \qquad K_r(L_r = 1) = \left[1 + \frac{0.002\,E_y}{\sigma_{ys}} + \frac{1}{2}\left(1 + \frac{0.002\,E_y}{\sigma_{ys}}\right)^{-1}\right]^{-1/2} \quad \text{(Eq. 9G.4)}$$
  where FEA primary load $(\sigma^P)_{L_r=1}$ is interpolated at $K_r = K_r(L_r=1)$ per [api579_part9_level3_ref.md](./Reference/api579_part9_level3_ref.md) (§3.3) to normalize $L_r = \sigma^P / (\sigma^P)_{L_r=1}$. Pass criteria: `< 1e-10` vs. closed-form Eq. 9.19/9.22/9G.4 equations; `< 1.0%` vs. API 579-2 Examples 9.11 & 9.12; smooth monotonic decreasing FAL near $L_r = 1.0$ without numerical oscillation; 100% pass on `DOC-01` §6.2 edge cases (negative-$K_I$ clamping, $L_r=0$, $L_r > L_{r(\max)}^P$ cutoff, `< 2` contour ring error).
- **BM-L2b (Phase 4 — §9G.5 Direct Driving Force, Annex 9H & Audit Log):** Verifies chronological §9G.5 $K_J \le K_{\text{mat}}$ + separate plastic collapse evaluation, Annex 9H $T_\sigma$, $\Delta T_0$, and Master Curve $K_{\text{mat}}(P_f, L)$ formulas (`< 1e-10`), deterministic IEEE 754 output (`0` ULP same-arch, `< 1e-10` cross-arch), and complete `serde_json` audit log emission.
- **BM-L2c (Phase 5 — Staged Method D & $J$-$Q$):** Verifies Method D ($J$-$R$ fishhook tangency instability within `< 0.5%`) and non-Annex-9H $J$-$Q$ trajectories ($Q$ at $r = 2J/\sigma_0$ vs. NUREG/CR-6317 / WARP3D within `< 2.0%`).

---

## 4. Automated CI & Regression Workflow

The verification suite runs through a three-tiered continuous integration (CI) workflow executed via GitHub Actions and local headless test scripts:

| Workflow / Harness Path | Trigger | Execution Budget |
| :--- | :--- | :--- |
| `.github/workflows/ci-tier1.yml` | Every `git push` & Pull Request | `< 30 seconds` |
| `.github/workflows/ci-tier2-pr.yml` | Pull Requests to `develop` / `main` | `3–10 minutes` |
| `.github/workflows/ci-tier3-nightly.yml` | Scheduled nightly & release tags | `1–4 hours` |

```text
+-----------------------------------------------------------------------------------+
|                            Tier 1: Commit-Level CI                                |
|   - Workflow: .github/workflows/ci-tier1.yml (< 30 s)                             |
|   - Commands: cargo test --test layer1a_reuse_gate --message-format=short         |
|               cargo test -p fracture_engine --lib --message-format=short          |
|               cargo test -p ffs_part9 --lib --message-format=short (Phase 4+)     |
|   - Scope: Unit/patch/snapshot gates, BM-00a/c/g/i, fast BM-00b/d/e/f/h, BM-01a/c |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
|                       Tier 2: WARP3D Golden Parity Regression                     |
|   - Workflow: .github/workflows/ci-tier2-pr.yml (3–10 min)                        |
|   - Scope: Full BM-00b/d/e/f, BM-01b/c, BM-01..BM-05 (meshes + JSON goldens)      |
|   - Parity: Checked-in test/fixtures/warp3d_golden/*.json (from run_J_tests.py)   |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
|                    Tier 3: Full EPFM & Level 3 V&V Validation                     |
|   - Workflow: .github/workflows/ci-tier3-nightly.yml (1–4 hr)                     |
|   - Scope: Full BM-00f (100k DOF), BM-00h (autofrettage), BM-05b, BM-06..BM-06b,  |
|            BM-L2a..BM-L2c (no API TR 579-A oracle)                                |
|   - Artifacts: Deterministic serde_json + Markdown V&V reports with SHA-256 table |
+-----------------------------------------------------------------------------------+
```

### 4.1 Tier 1: Fast Unit, Patch & Analytical Verification (`< 30 s`)

- Executes on every `git push` and PR via `.github/workflows/ci-tier1.yml`:
  - `cargo test --test layer1a_reuse_gate --message-format=short`
  - `cargo test -p fracture_engine --lib --message-format=short`
  - `cargo test -p ffs_part9 --lib --message-format=short` (Phase 4 onward)
- **Fast Sub-Check Scoping:** `BM-00a` (patch + single wedge), `BM-00b` (Lamé cylinder + coarse Cook's mesh), `BM-00c` ($J_2$ return/tangent/shear), `BM-00d` (free/constrained bars + hollow cylinder), `BM-00e` (coarse follower cantilever), `BM-00f` (small-mesh linear residual + NR check), `BM-00g` (monotone/cyclic $W_{\text{mech}}$ + `Flow::Table`), `BM-00h` (elastic & strip Step-0), `BM-00i` (objectivity + twisted beam + Voigt shear), `BM-01a` (Williams & point-force snapshot injection + Hex8/Hex20 polynomial extrapolation), `BM-01c` (coarse symmetry/$q$-invariance), and `BM-L2a`/`BM-L2b` unit/edge-case tests.

### 4.2 Tier 2: WARP3D Golden Parity Regression (Every PR)

- Executes on PRs targeting `develop` or `main` via `.github/workflows/ci-tier2-pr.yml`.
- **Coverage:** Runs full `BM-00b`, `BM-00d` (NAFEMS LE11), `BM-00e`, `BM-00f` (perforated strip + hinged roof), `BM-01b`, `BM-01c` (full 3D), and `BM-01`–`BM-05` using checked-in meshes in `test/fixtures/meshes/`.
- **WARP3D Golden Extraction:** `WARP3D/verification/run_J_tests.py` parses plain-text WARP3D solver logs rather than native JSON; those plain-text outputs are extracted offline into versioned JSON golden files under `test/fixtures/warp3d_golden/` and asserted against every Table 2.2 tolerance.

### 4.3 Tier 3: Full Elastic-Plastic & Level 3 V&V Validation (Nightly / Release)

- Executes on a scheduled nightly cadence and runs before version releases via `.github/workflows/ci-tier3-nightly.yml`.
- **Coverage:** Full 10k–100k DOF `BM-00f` RSS scaling, `BM-00h` full autofrettage cycle, `BM-05b`, `BM-06` (`C(T)` and `SE(B)` EPRI + NUREG/CR-6317 SGC), `BM-06a` (blunt-notch finite-strain SSY), `BM-06b` (Quest 2023 pressurized pipe EPFM), and `BM-L2a`–`BM-L2c` Level 3 FAD, §9G.5, and Annex 9H suites (excluding `API TR 579-A` as a physical oracle).
- **Deterministic V&V Compliance Artifacts:** Emits `artifacts/vv_report.json` (`serde_json`) and `artifacts/vv_report.md` summarizing pass/fail status, measured vs. tolerance metrics, and provenance metadata—recording the Git commit SHAs of `Fracture-Mechanics-in-Rust` and `fieldcraft-WARP3D` plus SHA-256 digests of all golden and mesh fixtures in the JSON header for reproducible traceability without PKI signing overhead.
