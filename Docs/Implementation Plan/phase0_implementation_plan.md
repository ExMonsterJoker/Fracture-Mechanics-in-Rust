# Phase 0 Implementation Plan — Layer 1A Reuse Gate (`BM-00a`–`BM-00i`)

## Document Control & Metadata

| Field | Detail / Reference |
| :--- | :--- |
| **Target Repository** | `ExMonsterJoker/Fracture-Mechanics-in-Rust` (`Docs/phase0_implementation_plan.md`) |
| **Layer 1A Kernel Baseline** | `ExMonsterJoker/fieldcraft-WARP3D` (Stage 1: `develop` `eeea6683`; Stage 2 verified pin: `feat/layer1a-fracture-patches` `326ec9a6`, Phase 0 gate commit `d9df3d4`) |
| **Governing Specifications** | `Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md` (`DOC-01`), `Docs/gap_analysis_doc02.md` (`DOC-02`), `Docs/benchmark_verification_plan_doc06.md` (`DOC-06 Rev 4`), `Docs/designs/phase0_layer1a_reuse_gate.md` |
| **Detailed Benchmark Tables** | `Docs/Phase 1A_1B Verification Benchmarks.md` |
| **Test Harness Entry Point** | `test/layer1a_reuse_gate/main.rs` (`cargo test --test layer1a_reuse_gate`) |

## 1. Objective & Architectural Strategy

Phase 0 verifies and validates all reused native Rust FEA modules from `fieldcraft-WARP3D` (`crates/fem`, `crates/solver`, `crates/model`) and the three surgical Layer 1A patches **before** any Fortran-to-Rust porting starts in `crates/fracture_engine` (Layer 1B).

- **Repository Isolation:** Keep `Fracture-Mechanics-in-Rust` as a standalone headless Cargo package (avoiding FieldCraft GUI/egui/WASM targets and workspace lock contention) while pinning Layer 1A to a dedicated `git worktree` of `fieldcraft-WARP3D` off `develop`.
- **Two-Pass Discipline:** Complete Stage 1 (`BM-00a`–`BM-00f`) against **unmodified** `develop` first, then apply Stage 2 (`BM-00g`–`BM-00i`) as three isolated commits on `feat/layer1a-fracture-patches`. Never mix unpatched reuse verification with patch development.
- **Tolerance Integrity:** Every quantitative threshold matches `DOC-06 Rev 2`. Never loosen a tolerance to force a passing test; document physical or formulation bounds explicitly.

## 2. Phase 0 Gate Matrix

| Gate | Stage | Target Modules (`fieldcraft-*`) | CI Tier | Primary Quantities & Acceptance Criteria |
| :--- | :--- | :--- | :--- | :--- |
| **BM-00a** | Stage 1 (Unpatched) | `fem::shape::{hex8, hex20}`, `fem::quadrature::Rule` | Tier 1 | Patch stress `< 1e-12`; collapsed wedge $\det J > 0$ & area `< 1e-12` (`Hex(2)`, `Hex(3)`); `Hex(3)` vs. `Hex(4)` parity `< 0.5%` |
| **BM-00d** | Stage 1 (Unpatched) | `fem::element::{ThermalStrain, thermal_load, initial_stress_load}`, `solver::system` | Tier 1 | Free bar `< 1e-12`; constrained `< 1e-10`; linear init-stress `< 1e-10`; NAFEMS LE11 `< 2.0%`; hollow cylinder `< 0.5%` |
| **BM-00f** | Stage 1 (Unpatched) | `solver::{cholesky, ldlt, nonlinear::{solve_nonlinear, CriticalPoint}}` | Tier 1 + Release | Linear res `< 1e-12`; strip collapse `< 1.5%`; hinged roof `CriticalPoint`; NR `<= 6` iters; RSS `<= 4.0 GiB` (50k) / `<= 7.0 GiB` (100k DOF) |
| **BM-00c** | Stage 1 (Unpatched) | `fem::plasticity::{J2, Flow, PointState}`, `fem::elastoplastic`, `fem::finite::Solid` | Tier 1 | Yield `< 1e-10`; tangent vs. central FD `< 1e-6`; small-strain `< 0.5%`; finite-strain shear ($\gamma \le 0.50$) `< 1.0%` |
| **BM-00b** | Stage 1 (Unpatched) | `fem::element::{Solid, Formulation}`, `hybrid.rs`, `finite::mixed_responses` | Tier 1 | Lamé & elastic-plastic cylinder `< 0.5%`; Cook's membrane `< 1.0%`; smooth pressure recovery (no checkerboarding) |
| **BM-00e** | Stage 1 (Unpatched) | `fem::face::{pressure, follower_pressure}`, `fem::finite::Solid::nonlinear` | Tier 1 / 2 | Circular ring 3:4 buckling $p_{\text{cr}}$ `< 1.0%`; Elastica cantilever tip `< 0.5%`; quadratic NR convergence |
| **BM-00g** | Stage 2 (**Patch 1**) | `fem::plasticity::PointState`, `fem::elastoplastic` ($W_{\text{mech}}$ history) | Tier 1 | Coaxial $W_e, W_p, W_{\text{tot}}$ & elastic unload recovery `< 1e-9`; `Flow::Table` ($N \ge 50$) $W_p$ error `< 0.05%` |
| **BM-00h** | Stage 2 (**Patch 2**) | `Solid::nonlinear()`, `hybrid.rs`, `Solid::finite_strain` (Step-0 $\sigma^0, \varepsilon^0$) | Tier 1 | Step-0 `||R||/||F_int|| < 1e-10`; elastic `||u|| < 1e-12` (1 iter); over-yield `<= 6` iters; autofrettage re-import `< 0.5%` |
| **BM-00i** | Stage 2 (**Patch 3**) | Read-only `fem::GaussPointSnapshot` trait + PK1 $P = \det(F)\sigma F^{-T}$ | Tier 1 | $60^\circ$ scalar objectivity `< 1e-12`, tensor `< 1e-10`; $P_{12} \ne P_{21}$ `< 1e-10`; twisted beam `< 1.0%`; tri-shear `< 1e-12` |

## 3. Stage 0: Workspace Setup & Harness Alignment

### 3.1 Pin Layer 1A Baseline in `Cargo.toml` (Stage 1) & Ephemeral `--config` Overrides (Stage 2)

During Stage 1 (`BM-00a`–`BM-00f`), `Fracture-Mechanics-in-Rust/Cargo.toml` pins `fieldcraft-{fem,solver,model}` to `git = "https://github.com/ExMonsterJoker/fieldcraft-WARP3D.git", rev = "eeea6683"` with `.cargo/config.toml` untracked and `.gitignore`d (and free of `[patch]` sections). During Stage 2 local iteration in `../fieldcraft-layer1a` (`feat/layer1a-fracture-patches`), pass temporary Cargo CLI `--config` overrides and run upstream regression tests with `CARGO_TARGET_DIR=/home/lenovo/.cache/cargo-targets/slot-3`:

```bash
cargo test -p fieldcraft-fem -p fieldcraft-solver --release --message-format=short
```

### 3.2 Modularize the Integration Test Harness

Split the single `test/layer1a_reuse_gate.rs` file into a clean module tree while preserving the exact `Cargo.toml` test target (`name = "layer1a_reuse_gate"`, `path = "test/layer1a_reuse_gate/main.rs"`):

```text
test/layer1a_reuse_gate/
├── main.rs        # Module declarations only
├── common.rs      # Tolerances, Voigt6, math helpers, procedural mesh builders, RSS reader
├── bm00a.rs       # Patch test & collapsed Hex20 quadrature
├── bm00b.rs       # Volumetric locking (Lamé, Cook's membrane, plastic cylinder)
├── bm00c.rs       # J2 plasticity, consistent tangent, finite-strain simple shear
├── bm00d.rs       # Thermoelasticity, NAFEMS LE11, linear initial stress
├── bm00e.rs       # Follower vs. dead pressure (ring buckling, Elastica cantilever)
├── bm00f.rs       # Sparse Cholesky/LDLT, perforated strip, hinged roof, RSS profiling
├── bm00g.rs       # Patch 1: W_mech accumulation & Flow::Table parity
├── bm00h.rs       # Patch 2: Nonlinear Step-0 initial_stress & eigenstrain
└── bm00i.rs       # Patch 3: GaussPointSnapshot, PK1 non-symmetry, Voigt order
```

### 3.3 Resolve Known Scaffold Drifts Before Implementing Stage 1

1. **Voigt shear ordering:** Inspect `crates/fem` to confirm canonical 6-component shear indexing (`(xx, yy, zz, xy, xz, yz)` per `DOC-06` §1.1 / FieldCraft Issue #90 vs. `[xx, yy, zz, xy, yz, zx]` currently commented in `test/layer1a_reuse_gate.rs` line 85) and align `common.rs`.
2. **BM-00a quadrature parity:** Retain the passing 14-pt vs. 27-pt check and add the `DOC-06 Rev 2` sweeps over $2\alpha \in \{22.5^\circ, 30^\circ, 45^\circ, 60^\circ\}$: $\det J > 0$ and straight-edge area `< 1e-12` on `Rule::Hex(2)` & `Rule::Hex(3)`, plus `Rule::Hex(3)` (27-pt) vs. `Rule::Hex(4)` (64-pt) stiffness/energy parity `< 0.5%`.
3. **AGENTS.md path casing:** Fix `@docs/...` to `@Docs/...` in `AGENTS.md` lines 24–26 for case-sensitive WSL 2 filesystems.
4. **Baseline sanity check:**
   ```bash
   cargo test --test layer1a_reuse_gate bm00a --message-format=short -- --nocapture
   ```

## 4. Stage 1: Unpatched Layer 1A Verification (`BM-00b`–`BM-00f`)

Do **not** modify `../fieldcraft-layer1a` during Stage 1. Implement tests in order of lowest API complexity to highest.

### Step 1.1 — `BM-00d`: 3D Thermoelasticity & Linear Step-0 Initial Stress

- **Target APIs:** `fem::element::{ThermalStrain, Solid::thermal_load, Solid::initial_stress_load}`, `fem::finite::Temperature`, `solver::system::Elem::{thermal_strain, initial_stress}`, `solver::solve_static`.
- **Tests to implement (`bm00d.rs`):**
  1. Unconstrained Hex20 cube under uniform $\Delta T = 100^\circ\text{C}$ with minimal rigid-body BCs: verify $\max |\sigma_{ij}| < 10^{-12}$ and uniform thermal strain $\varepsilon = \alpha \Delta T$.
  2. Axially constrained bar ($E = 200\text{ GPa}, \alpha = 1.2\times 10^{-5}/^\circ\text{C}, \Delta T = 100^\circ\text{C}$): verify $\sigma_{xx} = -E\alpha\Delta T = -240.0\text{ MPa}$ within `< 1e-10`.
  3. Linear self-equilibrating `initial_stress_load` with $F_{\text{ext}} = 0$: verify `||R|| / ||F_init|| < 1e-10`.
  4. Timoshenko & Goodier steady-state hollow cylinder ($R_i = 100\text{ mm}, R_o = 200\text{ mm}, \Delta T = -200^\circ\text{C}$, isothermal $E = 200\text{ GPa}, \nu = 0.3$): radial/hoop stress error `< 0.5%`.
  5. NAFEMS Test LE11 fine Hex20 mesh: $\sigma_{zz}(A)$ within `< 2.0%` of `-105.0 MPa`.

### Step 1.2 — `BM-00f` (Tier 1): Sparse Direct Linear Solvers

- **Target APIs:** `solver::cholesky::{UpperColumns, Factor}`, `solver::ldlt::LdltFactor`.
- **Tests to implement (`bm00f.rs`, Tier 1):**
  1. Assemble a ~1k DOF SPD stiffness matrix and solve via `cholesky::Factor`; assert `relative_residual(&k_x, &f) < 1e-12`.
  2. Assemble a ~1k DOF symmetric indefinite system and solve via `ldlt::LdltFactor`; assert `relative_residual(&k_x, &f) < 1e-12` and accurate negative pivot count.

### Step 1.3 — `BM-00c`: J2 Plasticity & Finite-Strain Kinematics

- **Target APIs:** `fem::plasticity::{J2, Flow, PointState, J2::radial_return, J2::tangent}`, `fem::elastoplastic::{small, finite_isochoric}`, `fem::finite::Solid::{finite_strain, geometric_stiffness}`, `model::materials::{Hardening, HardeningPoint}`.
- **Tests to implement (`bm00c.rs`):**
  1. Multiaxial `radial_return` with piecewise-linear `Hardening` table: assert yield residual $|f(\sigma, \varepsilon_p)| / \sigma_y < 10^{-10}$.
  2. Consistent algorithmic tangent `J2::tangent` vs. `central_diff_tangent(&strain, 1e-7, ...)`: assert `max_matrix6_rel_error < 1e-6`.
  3. Single-element Hex8/Hex20 uniaxial coaxial tension ($E = 200\text{ GPa}, \nu = 0.3, \sigma_{y0} = 250\text{ MPa}, H = 2000\text{ MPa}$) and biaxial loading: small-strain stress parity `< 0.5%` vs. Simo (1992) / WARP3D.
  4. Homogeneous finite-strain simple shear up to $\gamma = 0.50$: verify monotonic shear stress response and `< 1.0%` parity against WARP3D unrotated Cauchy (Dodds & Healy, 1991; explicitly bounding check to $\gamma \le 0.50$ where Hencky and Green-Naghdi models agree).

### Step 1.4 — `BM-00b`: Volumetric Locking Mitigation

- **Target APIs:** `fem::element::{Solid, Formulation}`, `hybrid.rs` (`hybrid_stiffness`, `PressureField`), `finite.rs` (`mixed_responses`), `solver::{solve_static, solve_nonlinear}`.
- **Note:** Drop the `hex8_hourglass` TODO from the initial stub—reduced-integration hourglass controls do not apply to FieldCraft's full-integration mixed solid kernels (`DOC-06` §3.0).
- **Tests to implement (`bm00b.rs`):**
  1. MacNeal & Harder plane-strain Lamé thick cylinder ($R_1 = 3.0, R_2 = 9.0, E = 1000.0, p = 1.0, \nu \in \{0.49, 0.499, 0.4999\}$): bore $u_r$ and $\sigma_\theta$ within `< 0.5%` of analytical Lamé solution.
  2. Cook's membrane (`cooks_membrane_grid`, $\nu \in \{0.499, 0.4999\}$): top-right tip $u_y$ within `< 1.0%` of Schröder et al. (2020) / OpenGeoSys / WARP3D B-bar, plus smooth hydrostatic pressure check (no checkerboarding).
  3. Elastic-plastic pressurized cylinder (Abaqus 3.2.14: $R_i = 100\text{ mm}, R_o = 200\text{ mm}, E = 207\text{ GPa}, \sigma_y = 355\text{ MPa}$): yield pressure $p_y$, plastic front $p(c)$, and collapse pressure $p_c$ within `< 0.5%`.

### Step 1.5 — `BM-00e` & `BM-00f` (Nonlinear & Release Profiling)

- **Target APIs:** `fem::face::{pressure, follower_pressure}`, `fem::finite::Solid::nonlinear`, `solver::nonlinear::{solve_nonlinear, CriticalPoint}`.
- **Tests to implement:**
  1. `bm00e.rs`: Schweizerhof & Ramm circular ring ($R = 1000\text{ mm}$) hydrostatic follower vs. dead buckling ratio (3:4, $p_{\text{cr}}$ within `< 1.0%`) and Shvartsman / Elastica large-deflection cantilever ($L = 1000\text{ mm}$, tip $(u_x, u_y, \theta_{\text{tip}})$ within `< 0.5%` + quadratic NR convergence order).
  2. `bm00f.rs` (nonlinear): NAFEMS perforated strip collapse load ($p^* = 121.5\text{ MPa}$ plane stress, $133.65\text{ MPa}$ plane strain, `< 1.5%`) and Sze, Liu & Lo (2004) hinged cylindrical roof verifying `CriticalPoint` and LDLT negative-pivot detection.
  3. `bm00f.rs` (`#[ignore]` release profile): 50k and 100k DOF elastic-plastic Hex20 benchmarks asserting `<= 6` NR iterations/step with quadratic residual decay and peak RSS `<= 4.0 GiB` (50k DOF) / `<= 7.0 GiB` (100k DOF) via `current_rss_bytes()`.

## 5. Stage 2: Three Surgical Patches & Patch Gates (`BM-00g`–`BM-00i`)

Execute each patch as **one isolated commit** on `feat/layer1a-fracture-patches` inside `../fieldcraft-layer1a`, paired immediately with its gate test in `Fracture-Mechanics-in-Rust`. After every patch, verify zero upstream regressions with:

```bash
cargo test -p fieldcraft-fem -p fieldcraft-solver --release --message-format=short
```

### Step 2.1 — Patch 1 ($W_{\text{mech},0}$) & Gate `BM-00g`

- **Layer 1A Patch (`crates/fem/src/plasticity.rs`, `crates/fem/src/elastoplastic.rs`, `crates/fem/src/constitutive.rs`, `crates/fem/src/finite.rs`):**
  - Track cumulative reference-volume plastic work $W_{p,0}$ per $dV_0$ in committed history (`HISTORY = 14`, `W_PLASTIC = 13`, scaled by $J_\theta = \det F_\theta$ under finite-strain thermal expansion) paired with closed-form reference-volume elastic strain energy $W_{e,0}$ (`W_mech,0 = W_e,0 + W_p,0`).
  - Ensure elastic unloading recovers $\Delta W_{\text{mech},0} = -W_{e,0}$ while preserving irreversible accumulated $W_{p,0}$.
- **Gate (`bm00g.rs`):**
  1. Monotonic coaxial finite-strain tension: exact $W_{e,0}, W_{p,0}, W_{\text{mech},0}$ error `< 1e-9`.
  2. Cyclic load-unload-reverse cycle: verify $\Delta W_{\text{mech},0} = -W_{e,0}$ on unload ($W_{p,0}$ unchanged) and accurate Bauschinger reverse yield.
  3. Ramberg-Osgood `Flow::Table` discretization ($N \ge 50$ log-spaced points starting at $0.50\,\sigma_0$): $W_{p,0}$ error `< 0.05%` vs. analytical EPRI NP-1931 integral.

### Step 2.2 — Patch 2 (Nonlinear Step-0 `InitialFields` & $\varepsilon^0$) & Gate `BM-00h`

- **Layer 1A Patch (`crates/fem/src/initial.rs`, `element.rs`, `hybrid.rs`, `elastoplastic.rs`, `constitutive.rs`, `finite.rs`, `crates/solver/src/system.rs`, `nonlinear.rs`):**
  - Wire Step-0 self-equilibrating initial stress $\sigma_{ij}^0$ (via `model.initial_fields()` or per-GP `InitialFields`) and read-only incompatible eigenstrain $\varepsilon_{ij}^0$ into `solve_nonlinear_with`, `Formulation::Hybrid`, `StVenantKirchhoff` ($F S^0 F^T$ push-forward with $+ S^0 : E_{\text{GL}}$ consistency), and finite-strain isotropic J2 (`seed_finite_isotropic` + unscaled $\ln J + p^0/K$) with uncancelled element-nodal $\ell_\infty$ residual normalization (`History.step0`).
- **Gate (`bm00h.rs`):**
  1. Shifted-Legendre self-equilibrated plate ($W_{\text{plate}} = 100\text{ mm}, H = 200\text{ mm}, t = 20\text{ mm}, \sigma_y = 355\text{ MPa}$) in both standard and `hybrid.rs` formulations:
     - Elastic ($\sigma_0 = 200\text{ MPa}$): `||R|| / ||F_int|| < 1e-10`, `||u|| < 1e-12` in 1 iteration.
     - Over-yield relaxation ($\sigma_0 = 450\text{ MPa}$): `||R|| / ||F_int|| < 1e-10` in `<= 6` NR iterations.
  2. Autofrettage thick-walled cylinder unload and Step-0 re-import: stress shift `< 0.5%` (Lei, O'Dowd & Webster, 2000).

### Step 2.3 — Patch 3 (`GaussPointSnapshot` Trait & `solve_nonlinear_with`) & Gate `BM-00i`

- **Layer 1A Patch (`crates/fem/src/snapshot.rs`, `element.rs`, `finite.rs`, `crates/solver/src/nonlinear.rs`):**
  - Add a lazy, read-only `GaussPointSnapshot` post-processing trait and `StepObserver` callback on `NonlinearOptions<'a>` / `solve_nonlinear_with` exposing converged per-Gauss-point fields $(F, \sigma, W_{e,0}, W_{p,0}, \bar{\varepsilon}_p, \varepsilon^{\text{th}}, \varepsilon^0, u)$ in FieldCraft's canonical Voigt order `(xx, yy, zz, xy, xz, yz)`.
  - Provide deterministic `pk1_stress(f, sigma)` computing non-symmetric first Piola-Kirchhoff stress $P = \det(F)\,\sigma\,F^{-T}$.
- **Gate (`bm00i.rs`):**
  1. Non-coaxial finite deformation $F_0$ followed by $60^\circ$ rigid-body rotation $Q$:
     - Scalar objectivity: $|J_1 - J_0| < 10^{-12}$, $|W_{\text{mech},1} - W_{\text{mech},0}| < 10^{-12}$.
     - Tensor objectivity: $\|\sigma_1 - Q\sigma_0 Q^T\|_F < 10^{-10}$, $\|P_1 - QP_0\|_F < 10^{-10}$.
     - Non-symmetry check: $P_{12} \ne P_{21}$ matching analytical PK1 values within `< 1e-10`.
  2. Voigt shear-order verification: MacNeal & Harder twisted beam (`< 1.0%`) and tri-shear unit cube (`< 1e-12`).

## 6. Stage 3: Phase 0 Exit Checklist (Handoff to Layer 1B)

Do not scaffold `crates/fracture_engine` until every item below is checked off:

- [x] `cargo test --locked --test layer1a_reuse_gate --release --message-format=short` passes all Tier 1 gates (`BM-00a`–`BM-00i`) in `< 30 s` (`24 passed, 0 failed, 1 ignored` in `2.46s` at `d9df3d4` / `326ec9a6`).
- [x] `cargo test --locked --test layer1a_reuse_gate bm00f --release -- --ignored --message-format=short` passes 50k/100k DOF RSS and NR iteration budgets (`50k_DOF`: `1.06 GiB VmHWM`, `22.68s`; `100k_DOF`: `1.98 GiB VmHWM`, `48.10s`; `<= 1` NR iter/step).
- [x] `cargo test -p fieldcraft-fem -p fieldcraft-solver --release --message-format=short` in `../fieldcraft-layer1a` passes with zero regressions (and `cargo clippy --all-targets -- -D warnings` reports 0 warnings).
- [x] `feat/layer1a-fracture-patches` contains exactly 3 clean, atomic commits (`3bfe1cbe` Patch 1 `W_mech,0`, `7d95f68b` Patch 2 Step-0 `InitialFields`/$\varepsilon^0$, `326ec9a6` Patch 3 `GaussPointSnapshot`) with zero edits to `crates/model` or GUI/WASM crates.
- [x] Zero `DOC-06` tolerances loosened; all physical/formulation bounds documented inline.
- [x] Ready to scaffold `crates/fracture_engine` and begin Phase 1 with **`BM-01a` (analytical Williams snapshot injection)** via `GaussPointSnapshot`.
