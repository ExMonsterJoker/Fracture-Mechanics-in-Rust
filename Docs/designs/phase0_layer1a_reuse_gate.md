# Phase 0 Layer 1A Reuse Gate & Three Surgical Patch Contracts

*   **Author:** ExMonsterJoker
*   **Status:** Proposed
*   **Date:** 2026-12-05

--------------------------------------------------------------------------------

## Overview

`Fracture-Mechanics-in-Rust` implements a headless 3D fracture mechanics and API 579-1 / ASME FFS-1 Part 9 Level 3 Fitness-for-Service (FFS) engine by reusing the native 3D solid mechanics crates (`fieldcraft-fem`, `fieldcraft-solver`, `fieldcraft-model`) from `fieldcraft-WARP3D` as Layer 1A, rather than rewriting finite element assembly, plasticity, or sparse linear algebra from WARP3D Fortran.

Phase 0 (`BM-00a`–`BM-00i`) is the prerequisite verification and contract-hardening gate that runs before any WARP3D `di*.f` domain or interaction integral code is ported into `crates/fracture_engine` (Layer 1B). It splits into two strictly separated stages:

1.  **Stage 1 (`BM-00a`–`BM-00f`):** Verify reused Layer 1A continuum, plasticity, thermoelastic, locking-mitigation, follower-load, and sparse-solver behavior against an unmodified, pinned `fieldcraft-WARP3D` `develop` commit (`eeea6683`, once pushed to `origin/develop`, with local Cargo `[patch]` overrides disabled and Linux CI running Rust `>= 1.95`).
2.  **Stage 2 (`BM-00g`–`BM-00i`):** Land and gate three isolated commits on branch `feat/layer1a-fracture-patches` (with zero edits to `crates/model` or FieldCraft GUI/WASM crates):
    *   *Patch 1:* Reference-volume mechanical stress-work density ($W_{\text{mech},0}$).
    *   *Patch 2:* Nonlinear Step-0 self-equilibrating initial stress ($\sigma^0$) and incompatible eigenstrain ($\varepsilon^0$).
    *   *Patch 3:* Lazy, read-only `GaussPointSnapshot` boundary exposed through a unified nonlinear solver entrypoint.

Target consumers of this design are the Phase 0 integration harness (`test/layer1a_reuse_gate/`), GitHub Actions Linux CI, local WSL 2 development builds (Cargo `Slot 5`, the fixed local target-dir cache slot `~/.cache/cargo-targets/slot-5` with `sccache`), and the upcoming stateless Layer 1B post-processor (`crates/fracture_engine`).

## The Problem

Porting Layer 1B fracture integrals (`crates/fracture_engine`) directly onto `fieldcraft-WARP3D` without first establishing a verified Layer 1A contract fails for four reasons:

1.  **Missing fracture-required continuum outputs in unpatched Layer 1A:**
    *   *Stress-work density ($W_{\text{mech},0}$):* 3D elastic-plastic domain $J$-integrals over the reference volume $V_0$ require Gauss-point mechanical stress-work density per unit reference volume, $W_{\text{mech},0} = W_{e,0} + W_{p,0}$. Unpatched `fieldcraft-fem` does not persist mechanical work across implicit Newton increments, and earlier specification drafts conflated current-volume density with reference-volume density. A spatial trapezoidal accumulator also breaks rigid-rotation objectivity (`BM-00i`), incurs large single-step yield-kink error (`BM-00g`), and doubles per-Gauss-point history memory (`BM-00f`).
    *   *Nonlinear Step-0 residual stress ($\sigma^0$) and incompatible eigenstrain ($\varepsilon^0$):* Residual-stress $J$-integral analysis (Lei, O'Dowd & Webster 2000; `BM-05` residual-stress $J$-integral benchmarks and `BM-05b` non-proportional elastic-plastic $J$-integral benchmarks) requires equilibrating a self-equilibrated stress field under zero external load at Step 0 while retaining an independent incompatible eigenstrain $\varepsilon^0$. Unpatched `fieldcraft-solver` bypasses initial stress on `nlgeom = false` purely elastic runs, rejects `Formulation::Hybrid` with initial stress, and normalizes a self-equilibrated residual by the cancelled global internal force vector (`0 / 0` or `1.0`).
    *   *Converged Gauss-point post-processing boundary:* Layer 1B must read converged $(F, \sigma, W_{\text{mech},0}, \varepsilon^{\text{th}}, \varepsilon^0, \bar{\varepsilon}_p, X_0, u)$ and non-symmetric first Piola–Kirchhoff stress $P = \det(F)\,\sigma\,F^{-T}$ without mutating solver state, without allocating full-mesh snapshots across 90–98% non-crack elements, and across both `nlgeom = false` elastic LEFM runs and finite-strain nonlinear runs.
2.  **Unverified build reproducibility and scaffold drift:**
    *   [Cargo.toml](../../Cargo.toml) currently uses a relative local path (`../fieldcraft-WARP3D/crates/...`) that breaks on fresh clones and Linux CI, while `.cargo/config.toml` is tracked in Git with workstation-specific `Slot 5` paths.
    *   `fieldcraft-WARP3D` `develop` commit `eeea6683` requires Rust `edition = "2024"`, `resolver = "3"`, and MSRV `1.95`, and is not yet pushed to `origin/develop` (which still sits at `57f8b98d`).
    *   The existing scaffold in [layer1a_reuse_gate.rs](../../test/layer1a_reuse_gate.rs) uses `[xx, yy, zz, xy, yz, zx]` shear ordering instead of FieldCraft's canonical `(xx, yy, zz, xy, xz, yz)` order, which passed only because the initial patch test had equal shears (`400.0`). [AGENTS.md](../../AGENTS.md) also references `@docs/...` instead of `@Docs/...` on case-sensitive Linux/WSL 2 filesystems.
3.  **Redundant structural QA scope in Benchmark & Verification Plan (`DOC-06` Rev 3):**
    *   `fieldcraft-WARP3D` `develop` already maintains upstream verification suites for general structural FEA (`verification.rs`, `hybrid.rs`, `plasticity.rs`, `nonlinear_thermal.rs`, `arc_length.rs`, `benchmarks.rs`). Re-implementing generic non-fracture structural QA problems (such as NAFEMS LE11, circular ring buckling, hinged roof, and NAFEMS perforated strip) as blocking Stage 1 gates in `Fracture-Mechanics-in-Rust` duplicates upstream coverage without testing fracture-specific contracts.
4.  **Silent patch-interaction traps:**
    *   Adding `InitialFields::stress` onto finite-strain `StVenantKirchhoff` via $F S^0 F^T$ push-forward without including $+ S^0 : E_{\text{GL}}$ in Patch 1's $W_{e,0}$ breaks thermodynamic consistency between stress and strain energy density. Similarly, evaluating incremental work after history commit drops $\Delta W_{p,0}$, and evaluating finite-strain thermal expansion without scaling by $J_\theta = \det F_\theta$ corrupts reference-volume $W_{\text{mech},0}$.

## Goals

*   **Reproducible Pinned Builds (Stage 0):** Push `fieldcraft-WARP3D` `develop` commit `eeea6683` to `origin/develop`; pin `Fracture-Mechanics-in-Rust` [Cargo.toml](../../Cargo.toml) to `rev = "eeea6683"` for Stage 1 (updating `[[test]]` path to `test/layer1a_reuse_gate/main.rs` and enforcing `--locked` CI/pinned runs on Rust `>= 1.95`); untrack and `.gitignore` `.cargo/config.toml` (keeping it free of `[patch]` and using Cargo CLI `--config` overrides during local Stage 2 iteration); update [AGENTS.md](../../AGENTS.md) path casing and commit SHA (`57f8b98` -> `eeea6683`); fix the scaffold Voigt shear order to `(xx, yy, zz, xy, xz, yz)`; and modularize `test/layer1a_reuse_gate/` into `main.rs`, `common.rs`, and `bm00a.rs`–`bm00i.rs`.
*   **Governance Alignment (`DOC-06` Rev 4):** Update [benchmark_verification_plan_doc06.md](../benchmark_verification_plan_doc06.md) to Revision 4 so general structural QA benchmarks already covered in upstream `fieldcraft-WARP3D` are recorded as upstream-owned / optional Tier 2, while preserving all `DOC-06` tolerances, reference-volume $W_{\text{mech},0}$ definitions, and mandatory 3-mesh observed order-of-accuracy ($p_{\text{obs}}$) checks on Lamé (`BM-00b`) and Timoshenko hollow cylinder (`BM-00d`).
*   **Unpatched Stage 1 Reuse Gate (`BM-00a`–`BM-00f`):** Verify every fracture-critical unpatched Layer 1A capability exclusively through public `model`/`fem`/`solver` APIs, including mandatory Linux `/proc/self/status` `VmHWM` memory assertions in `bm00f` (`<= 4.0 GiB` at 50k DOF, `<= 7.0 GiB` at 100k DOF, panicking explicitly on non-Linux hosts rather than passing silently).
*   **Three Isolated, Reversible Surgical Patches (Stage 2, `BM-00g`–`BM-00i`):** Land Patch 1 ($W_{\text{mech},0}$), Patch 2 (`InitialFields` including `StVenantKirchhoff` $F S^0 F^T$ push-forward with $+ S^0 : E_{\text{GL}}$ consistency in $W_{e,0}$), and Patch 3 (lazy `GaussPointSnapshot` + unified `solve_nonlinear_with`) as three isolated commits on `feat/layer1a-fracture-patches` with zero edits to `crates/model` or GUI/WASM crates, zero upstream `fieldcraft-fem`/`fieldcraft-solver` test regressions, and full compliance with upstream lints (`#![forbid(unsafe_code)]`, `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`).
*   **Phase 0 Exit Readiness:** Complete all Tier 1 gates (`BM-00a`–`BM-00i`) in `< 30 s` and release profiling (`BM-00f`) before scaffolding `crates/fracture_engine` or starting `BM-01a` (the Phase 1 synthetic Williams-field code verification benchmark).

## Non-Goals

*   Depending on `fieldcraft-WARP3D` branch `warp3d/develop` or any external WARP3D Fortran sidecar crate.
*   Adding new serialized fields or schemas to `crates/model` for incompatible eigenstrain $\varepsilon^0$ or per-Gauss-point `InitialFields`.
*   Duplicating `InitialFields` or `GaussPointSnapshot` plumbing onto `solver::solve_static` (1-step elastic LEFM runs route through `solve_nonlinear_with`).
*   Supporting `W_mech,0` or `InitialFields::stress` on `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, or finite-strain kinematic J2 (`elastoplastic/logarithmic.rs`) in Phase 0 (these return `Err(Error::NotSupported)` or `None`).
*   Re-implementing upstream-covered general structural QA benchmarks (NAFEMS LE11, circular ring 3:4 buckling, Sze-Liu-Lo hinged roof, NAFEMS perforated strip) as blocking Stage 1 gates inside `Fracture-Mechanics-in-Rust`.
*   Scaffolding `crates/fracture_engine` (Layer 1B), porting any WARP3D `di*.f` file, implementing `mm02.f` Ramberg–Osgood plasticity, or adding temperature-dependent $E(T)/\sigma_y(T)$ tables in Phase 0.

## Open Questions

None. All Phase 0 baseline, patch-contract, and governance decisions are finalized.

## Critical User Journeys (CUJs)

### CUJ 1: Stage 1 Unpatched Layer 1A Reuse Verification (Local WSL 2 & GitHub Actions Linux CI)

*   **Given:** `fieldcraft-WARP3D` `develop` commit `eeea6683` is pushed to `origin/develop`, `Fracture-Mechanics-in-Rust` [Cargo.toml](../../Cargo.toml) pins `fieldcraft-{fem,solver,model}` to `rev = "eeea6683"` with no local `[patch]` active, `.cargo/config.toml` is untracked and `.gitignore`d, and the environment has Rust `>= 1.95` on Linux/WSL 2.
*   **When:** A developer or GitHub Actions runs `cargo test --locked --test layer1a_reuse_gate --message-format=short` for Stage 1 (`BM-00a`–`BM-00f`) and `cargo test --locked --test layer1a_reuse_gate bm00f --release -- --ignored --message-format=short` for the 50k/100k DOF memory profile.
*   **Then:** All Stage 1 fracture-contract benchmarks pass within `DOC-06` Rev 4 tolerances (including 3-mesh $p_{\text{obs}}$ convergence on Lamé `BM-00b` and hollow cylinder `BM-00d`, exact Voigt `(xx, yy, zz, xy, xz, yz)` shear ordering, and mandatory Linux `VmHWM` assertions in `bm00f`), confirming unpatched Layer 1A readiness without compiling any FieldCraft GUI or WASM crate.

### CUJ 2: Stage 2 Isolated Layer 1A Patch Verification (`feat/layer1a-fracture-patches`)

*   **Given:** Stage 1 has passed on unmodified `eeea6683`, and a dedicated worktree `../fieldcraft-layer1a` is checked out on branch `feat/layer1a-fracture-patches` rooted at `eeea6683`.
*   **When:** Each of the three surgical patches (Commit 1: $W_{\text{mech},0}$, Commit 2: `InitialFields` and Step-0 equilibrium, Commit 3: lazy `GaussPointSnapshot` + `solve_nonlinear_with`) is applied sequentially, verified against upstream `cargo test -p fieldcraft-fem -p fieldcraft-solver --release --message-format=short`, and gated against `BM-00g`, `BM-00h`, and `BM-00i`.
*   **Then:**
    *   Each commit passes all upstream tests with zero regressions, zero lint violations, and zero edits to `crates/model` or GUI/WASM crates.
    *   `BM-00g` verifies `< 1e-9` exact coaxial stress-work density, cyclic elastic recovery, and `< 0.05%` `Flow::Table` parity.
    *   `BM-00h` verifies Step-0 normalized element-nodal $\ell_\infty$ residual `< 1e-10`, elastic `||u|| < 1e-12`, over-yield `<= 6` iterations, finite-strain hybrid Step-0 equilibrium, and `< 0.5%` autofrettage re-import parity.
    *   `BM-00i` verifies $60^\circ$ scalar objectivity `< 1e-12`, tensor objectivity `< 1e-10`, non-symmetric $P_{12} \ne P_{21}$, and tri-shear/twisted-beam Voigt parity.

### CUJ 3: Layer 1B Stateless Fracture Engine Handoff (`BM-01a` Readiness)

*   **Given:** All Phase 0 gates (`BM-00a`–`BM-00i`) have passed and `crates/fracture_engine` is ready to begin Phase 1.
*   **When:** A Layer 1B caller passes an observer via `NonlinearOptions` to `solver::nonlinear::solve_nonlinear_with` (for 1-step `nlgeom = false` elastic LEFM or nonlinear elastoplastic/residual-stress steps) and requests Gauss-point data only for elements in crack rings `1..N`.
*   **Then:** The caller reads converged $(F, \sigma, W_{e,0}, W_{p,0}, \bar{\varepsilon}_p, \varepsilon^{\text{th}}, \varepsilon^0, X_0, u)$ and deterministic $P = \det(F)\,\sigma\,F^{-T}$ in canonical `(xx, yy, zz, xy, xz, yz)` order with zero full-mesh snapshot allocation and zero solver-state mutation.

## Technical Plan (Architecture)

### 1. Component Topology & Two-Stage Dependency Boundary

`Fracture-Mechanics-in-Rust` stays a standalone headless Cargo package depending strictly on `fieldcraft-model`, `fieldcraft-fem`, and `fieldcraft-solver` (aliased as `model`, `fem`, and `solver`). No FieldCraft GUI, render, GPU, or WASM crate enters the dependency graph, and `crates/model` stays untouched across all of Phase 0.

```mermaid
flowchart LR
    subgraph "Stage 0 / Stage 1 (Unmodified eeea6683)"
        M["fieldcraft-model (untouched)"] --> F["fieldcraft-fem"]
        M --> S["fieldcraft-solver"]
        F --> S
    end

    subgraph "Stage 2 (feat/layer1a-fracture-patches: 3 Isolated Commits)"
        P1["Patch 1: W_mech,0 (plasticity.rs, elastoplastic.rs, constitutive.rs, finite.rs)"]
        P2["Patch 2: InitialFields + Step 0 (initial.rs, element.rs, hybrid.rs, finite.rs, nonlinear.rs)"]
        P3["Patch 3: GaussPointSnapshot + solve_nonlinear_with (snapshot.rs, nonlinear.rs)"]
        P1 --> P2 --> P3
    end

    subgraph "Consumers"
        T["test/layer1a_reuse_gate/ (BM-00a..BM-00i)"]
        L1B["Layer 1B: crates/fracture_engine (Phase 1+, BM-01a)"]
    end

    F --> P1
    S --> P2
    P3 -->|"SolverSnapshot (lazy, borrowed)"| T
    P3 -->|"SolverSnapshot (lazy, borrowed)"| L1B
```

*   **Build & Cache Isolation:** Remove `.cargo/config.toml` from Git tracking (`git rm --cached`) and add it to `.gitignore` so local WSL 2 `Slot 5` / `sccache` settings never leak into GitHub Actions Linux CI. Keep `.cargo/config.toml` permanently free of `[patch]` sections. Pin `Cargo.toml` to `git = "https://github.com/ExMonsterJoker/fieldcraft-WARP3D.git", rev = "eeea6683"` during Stage 1 (enforcing `--locked` on CI and final pinned runs with Rust `>= 1.95` for `edition = "2024"` / `resolver = "3"`). During Stage 2 Commit 1–3 local iteration in worktree `../fieldcraft-layer1a` (branch `feat/layer1a-fracture-patches` rooted at `eeea6683`), supply temporary overrides via Cargo CLI `--config 'patch."https://github.com/ExMonsterJoker/fieldcraft-WARP3D.git".fieldcraft-fem.path="../fieldcraft-layer1a/crates/fem"'` (plus `fieldcraft-solver` and `fieldcraft-model`), then pin the final Stage 2 commit SHA in `Cargo.toml` once pushed.
*   **Test Harness Modularization:** Replace the single `test/layer1a_reuse_gate.rs` with `test/layer1a_reuse_gate/{main.rs, common.rs, bm00a.rs..bm00i.rs}` while keeping the Cargo test target name `layer1a_reuse_gate`. Standardize `common.rs` on FieldCraft's canonical Voigt shear order `(xx, yy, zz, xy, xz, yz)` and implement a Linux-only `/proc/self/status` `VmHWM` reader (`#[cfg(not(target_os = "linux"))] panic!(...)`) so `bm00f` memory assertions never pass silently on non-Linux hosts.

### 2. Patch 1 — Reference-Volume Mechanical Stress-Work Density ($W_{\text{mech},0}$)

Implicit elastoplasticity in `fieldcraft-fem` persists per-Gauss-point plastic state in a fixed-width history vector (13 scalars covering plastic stretch/strain, backstress, and equivalent plastic strain) and evaluates constitutive responses without retaining prior stress/strain tensors. Rather than storing prior tensors for spatial trapezoidal integration, Patch 1 decomposes reference-volume mechanical work into an exact hyperelastic potential plus an exact return-map dissipation scalar:

$$W_{\text{mech},0} = W_{e,0}(\text{converged state}) + W_{p,0}(\text{persisted scalar})$$

*   **History Extension:** Extend the implicit plasticity history vector by one scalar slot (`+8` bytes per Gauss point; `~2.2 MiB` on a 100k DOF Hex20 mesh) to persist cumulative reference-volume plastic work $W_{p,0}$. Expose `MaterialModel::plastic_work(&self, history: &[f64]) -> Option<f64>` alongside `plastic_strain`. Preserve existing plastic work across purely elastic increments (`ret == None`) so full unloading recovers $\Delta W_{\text{mech},0} = -W_{e,0}$.
*   **Closed-Form Elastic Strain Energy $W_{e,0}$ (0 extra history floats, frame-objective to `< 1e-15`):**
    *   *Small-strain J2:* $W_{e,0} = G \|\text{dev}\,\varepsilon_e\|^2 + \frac{1}{2} K (\text{tr}\,\varepsilon_e)^2$, using post-return elastic strain $\varepsilon_e = \varepsilon_{\text{mech}} - \varepsilon_p + \mathbb{C}^{-1}:\sigma^0$ (hybrid volumetric term: $U(\theta) = \frac{1}{2} K (\theta - 1 + p^0 / K)^2$).
    *   *Finite-strain isotropic J2:* From eigenvalues $\lambda_A^2$ of post-return $b_e = F C_p^{-1} F^T$ ($\varepsilon_{e,A} = \frac{1}{2}\ln\lambda_A^2$) and unscaled dilatation $x = J_m$ (standard) or $x = \theta$ (hybrid):
        $$W_{e,0} = J_\theta \left[G \sum_{A=1}^{3} (\text{dev}\,\varepsilon_{e,A})^2 + \frac{1}{2} K \left(\ln x + \frac{p^0}{K}\right)^2\right]$$
        Under rigid rotation $F \mapsto Q F$, $b_e \mapsto Q b_e Q^T$ preserves eigenvalues $\lambda_A^2$ and $J_m$ identically.
    *   *Purely elastic & `StVenantKirchhoff`:*
        *   Small-strain linear elasticity ($D$): $\frac{1}{2}\varepsilon_{\text{mech}}:D:\varepsilon_{\text{mech}} + \sigma^0:\varepsilon_{\text{mech}} + \frac{1}{2}\sigma^0:D^{-1}:\sigma^0$ (equals $\frac{1}{2}\sigma:\varepsilon_{\text{mech}}$ when $\sigma^0 = 0$).
        *   Finite-strain `StVenantKirchhoff`: $W_{e,0} = J_\theta \left[\frac{1}{2} E_{\text{GL}} : D : E_{\text{GL}} + S^0 : E_{\text{GL}} + \frac{1}{2} S^0 : D^{-1} : S^0\right]$, keeping $\partial W_{e,0}/\partial E_{\text{GL}} = D : E_{\text{GL}} + S^0 = S$ thermodynamically consistent with Patch 2's $F S^0 F^T$ push-forward.
    *   *Out-of-scope constitutive models:* `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, and finite-strain kinematic J2 return `None` / `Err(Error::NotSupported)` in Phase 0.
*   **Exact Return-Map Plastic Work $\Delta W_{p,0}$:**
    *   Capture the pre-update backstress $\alpha_n$ **before** radial return mutates backstress, and compute the exact per-material-volume increment $\Delta W_p$:
        *   *Isotropic linear hardening:* $\left(y_0 + H\left(\bar{\varepsilon}_0 + \frac{1}{2}\Delta\bar{\varepsilon}_p\right)\right)\Delta\bar{\varepsilon}_p$.
        *   *Isotropic piecewise-linear `Flow::Table`:* exact piecewise-linear trapezoidal sum over every table segment intersecting $[\bar{\varepsilon}_0, \bar{\varepsilon}_0 + \Delta\bar{\varepsilon}_p]$, eliminating yield-kink and segment-crossing error at any step size.
        *   *Linear kinematic hardening:* $\left(y_0 + \sqrt{\frac{3}{2}}(\alpha_n : n) + \frac{1}{2} H_k \Delta\bar{\varepsilon}_p\right)\Delta\bar{\varepsilon}_p$ using tensor contraction $\alpha_n : n = \sum_{k=0}^2 \alpha_{n,k} n_k + 2 \sum_{k=3}^5 \alpha_{n,k} n_k$. Do not assert $\Delta W_p \ge 0$ because Bauschinger reverse yield can release stored backstress energy ($\alpha_n : n < 0$).
    *   *Thermal volume scaling ownership:* Under finite-strain multiplicative thermal expansion $F = F_m F_\theta$, scale the incremental plastic work delta by $J_\theta = \det F_\theta$ before committing so history always tracks reference-volume $W_{p,0}$ per $dV_0$ ($J_\theta = 1.0$ at small strain or without thermal loads).

### 3. Patch 2 — Nonlinear Step-0 `InitialFields` ($\sigma^0, \varepsilon^0$) & Residual Normalization

Patch 2 reuses `fieldcraft-model`'s existing `InitialField::Stress` and `InitialField::Temperature` for nodal initial fields (preserving `crates/model` untouched) and adds solver-side per-Gauss-point `InitialFields` in `crates/fem`:

```rust
pub struct InitialFields {
    pub stress: Option<BTreeMap<u32, Vec<[f64; 6]>>>,      // keyed by element label; (xx, yy, zz, xy, xz, yz)
    pub eigenstrain: Option<BTreeMap<u32, Vec<[f64; 6]>>>, // incompatible eps^0 (engineering shears)
}
```

*   **Conflict & Input Validation (`crates/solver/src/nonlinear.rs`):** Return `Err(Error::Invalid)` if `model.initial_fields()` contains `InitialField::Stress` while `InitialFields::stress` is also `Some` (allowing `InitialField::Temperature` alongside `InitialFields::stress`), if any value is non-finite, or if a per-element slice length disagrees with the element's quadrature point count (`rule().points().len()`). Return `Err(Error::NotSupported)` for 2D `Plane` or `Twist` elements when `InitialFields` is active.
*   **Material & Element Wiring (both nonlinear and `nlgeom = false` elastic branches):**
    *   Decompose $\sigma^0 = s^0 + p^0 I$ with $p^0 = (\sigma^0_{xx} + \sigma^0_{yy} + \sigma^0_{zz})/3$.
    *   *Small-strain J2 (standard & hybrid):* Add $s^0$ to the trial deviator before radial return (leaving the consistent tangent unchanged and preventing Step-1 double counting because Step-0 plastic relaxation writes $\varepsilon_p^{(0)}$ into committed history). Add $p^0$ to pressure in standard elements and project $U'(\theta) + p^0$ in hybrid mixed responses.
    *   *Small-strain elastic (`nlgeom = false`, standard & hybrid):* Enable `Formulation::Hybrid` with initial stress, validate per-GP slice lengths against `rule().points().len()` (separate from nodal length validation), and project $p^0$ onto the discontinuous pressure basis ($M \hat{p}^0 = \int N_p p^0 dV$) identically in both internal-force load assembly and stress recovery.
    *   *Finite-strain isotropic J2:* Seed committed Step-0 history once before Step 0 with $C_p^{-1} = \exp(s^0 / G)$ via symmetric eigendecomposition of $s^0 / G$ ($\det C_p^{-1} = 1$ because $\text{tr}\,s^0 = 0$). Never re-seed on `Step 1..N`. Keep dilatation $x = J_m$ (standard) or $x = \theta$ (hybrid) unscaled and add $p^0 / x$ to $U'(x)$ and $-p^0 / x^2$ to $U''(x)$ (matching $U(x) = \frac{1}{2} K (\ln x + p^0 / K)^2$, giving exact Kirchhoff pressure $x U'(x) = K \ln x + p^0 = p^0$ at $x = 1$).
    *   *Finite-strain `StVenantKirchhoff`:* Push forward $S^0 = \sigma^0$ as $\tau^0 = F S^0 F^T$, adding $\tau^0$ to Kirchhoff stress $\tau$ (material tangent unchanged; geometric stiffness receives total $\tau = \tau_{\text{el}} + \tau^0$ for exact consistent tangent and rigid-rotation objectivity).
    *   *Out-of-scope constitutive models:* Return `Err(Error::NotSupported)` when `InitialFields::stress` is active on `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, or finite-strain kinematic J2.
    *   *Independent incompatible eigenstrain ($\varepsilon^0$):* Stored read-only on `InitialFields` and exposed unmodified by `GaussPointSnapshot::eps_initial`; never derived from $-C^{-1}:\sigma^0$ and never subtracted inside mechanical equilibrium assembly.
*   **Step-0 Equilibrium & Uncancelled Residual Normalization (`crates/solver/src/nonlinear.rs`):**
    *   When `initial.stress.is_some()` (or `model.initial_fields()` contains `InitialField::Stress`), execute a Step-0 Newton equilibration pass at $\lambda = 0$ ($F_{\text{ext}} = 0$, prescribed displacements $= 0$) prior to the load-control or `arc_length` loop.
    *   Compute the deterministic **uncancelled element-nodal $\ell_\infty$ force scale** $F_{\text{int}}^{\text{elem},\infty} = \max_e \|f_{\text{int},e}\|_\infty$ (evaluated in element-label order, matching the solver's $\ell_\infty$ residual measure) to seed the Step-0 force scale so a self-equilibrated field whose global $F_{\text{int}}$ cancels to zero does not divide by `0` or fall back to the stiffness round-off floor.
    *   Record Step-0 convergence in a dedicated `History.step0: Option<Increment>` field (leaving `History.increments` 1-based for `Step 1..N` and `max_increments` checks unaffected). Replace `history.frames[0]` with the converged Step-0 `Frame` (`load_factor = 0.0`). If Step 0 already satisfies the round-off criterion at $u = 0$, push a single zero-correction `Iteration` record (`displacement = 0.0, energy = 0.0, line_search = 1.0`) into `step0.iterations` so callers can always inspect the Step-0 normalized residual.
    *   Reset the solver force scale to `0.0` (preserving the stiffness round-off floor) immediately after Step 0 commits so Step-0 pre-stress never inflates `Step 1..N` convergence scaling.
    *   Keep Step-0 over-yield plastic relaxation in committed plastic work (no reset before Step 1) to preserve Lei, O'Dowd & Webster (2000) path independence for both Step-0 $J_{\text{res}}$ and Step-1 $J_{\text{res+mech}}$ (while elastic / yield-satisfying autofrettage re-import produces $\Delta\varepsilon_p^{(0)} = 0 \implies \Delta W_{p,0}^{(0)} = 0$).

### 4. Patch 3 — Lazy `GaussPointSnapshot` & `solve_nonlinear_with`

Patch 3 defines a read-only, element-addressed snapshot boundary in `crates/fem/src/snapshot.rs` and wires it into a single backward-compatible nonlinear solver entrypoint in `crates/solver/src/nonlinear.rs`:

```mermaid
flowchart LR
    Caller["Caller (BM-00i / fracture_engine)"] --> Entry["solve_nonlinear_with(model, step, limits, options)"]
    Entry --> C0["Commit Point 0: Step-0 Equilibrium (lambda = 0, step0)"]
    Entry --> C1["Commit Point 1: Load-Control Increment (inc = 1..N)"]
    Entry --> C2["Commit Point 2: Arc-Length Increment (inc = 1..N)"]
    C0 & C1 & C2 --> Snap["SolverSnapshot<'a> (~80 B stack borrow)"]
    Snap -->|"elem_label in Rings 1..N"| Eval{"kinematics(e)"}
    Eval -->|"Some(Finite | Small)"| NL["Solid::nonlinear_snapshot (read-only scratch)"]
    Eval -->|"None (nlgeom=false elastic LEFM)"| Lin["Solid::linear_snapshot (F=I+grad u, D, sigma^0)"]
    NL & Lin --> GPD["Vec<GaussPointData> + pk1_stress(F, sigma)"]
```

*   **Snapshot Contract (`crates/fem/src/snapshot.rs`):**
    *   `GaussPointData` exposes `xyz_ref: [f64; 3]`, `f: Mat3`, `sigma: [f64; 6]`, `w_elastic_0: f64`, `w_plastic_0: f64` (plus `w_mech_0(&self) -> f64`), `plastic_strain: f64` (required by `BM-05b`'s mechanical-only interaction-integral guard), `eps_thermal: [f64; 6]` (engineering $[\alpha_x \Delta T, \alpha_y \Delta T, \alpha_z \Delta T, 0, 0, 0]$), and `eps_initial: [f64; 6]`, all in canonical `(xx, yy, zz, xy, xz, yz)` order.
    *   `pk1_stress(f: &Mat3, sigma: &[f64; 6]) -> Result<Mat3>` deterministically computes non-symmetric first Piola–Kirchhoff stress $P = \det(F)\,\sigma\,F^{-T}$ (returning `Err(Error::Degenerate)` if $\det F \le 0$).
    *   `GaussPointSnapshot` trait exposes `load_factor() -> f64`, `increment() -> usize`, `element_gauss_points(elem_label: u32) -> Result<Vec<GaussPointData>>` (returning `Err(fieldcraft_fem::Error::Invalid(...))` for missing element labels and `Err(fieldcraft_fem::Error::NotSupported(...))` for non-solid `Plane`/`Twist` elements), and `node_displacement(node_label: u32) -> Option<[f64; 3]>`.
*   **Zero-Overhead Lazy Evaluation (`SolverSnapshot<'a>`):** Borrows `(&Mesh, &Problem, &u, &committed, lambda, increment, Option<&InitialFields>)` on the stack and evaluates only elements explicitly requested by `element_gauss_points(elem_label)`. Never mutates `committed` (uses a single element-local scratch copy) and never allocates full-mesh Gauss-point vectors.
*   **Unified Solver Entrypoint (`crates/solver/src/nonlinear.rs` & `lib.rs`):**
    ```rust
    pub type StepObserver<'a> = &'a mut dyn FnMut(&dyn GaussPointSnapshot) -> Result<()>;

    #[derive(Default)]
    pub struct NonlinearOptions<'a> {
        pub initial: Option<&'a InitialFields>,
        pub observer: Option<StepObserver<'a>>, // added in Commit 3
    }

    pub fn solve_nonlinear_with(
        model: &Model,
        step: Option<&str>,
        limits: &Limits,
        options: NonlinearOptions<'_>,
    ) -> Result<StaticResult>
    ```
    Add `#[error(transparent)] Fem(#[from] fieldcraft_fem::Error)` to `fieldcraft_solver::Error` so `StepObserver` closures propagate `snap.element_gauss_points(...)?` and `pk1_stress(...)?` directly. `solve_nonlinear` delegates directly to `solve_nonlinear_with(model, step, limits, NonlinearOptions::default())`. Using `NonlinearOptions<'a>` with `Default` in Commit 2 allows Commit 3 to add `observer` without breaking Commit 2 callers. The observer fires after state commit at all three commit sites: Step-0 equilibrium (`increment = 0`, when Step 0 runs), every converged load-control increment, and every converged `arc_length` increment. All new code in `fieldcraft-fem` and `fieldcraft-solver` must adhere to `#![forbid(unsafe_code)]`, `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`, and label-ordered deterministic parallel reductions.

## Alternatives Considered

### Alternative 1: Depend on `fieldcraft-WARP3D` Branch `warp3d/develop`

*   **Pros:** Reuses the existing `warp3d` sidecar branch already checked out locally and exposes WARP3D-adjacent runner utilities.
*   **Cons:** Couples `Fracture-Mechanics-in-Rust` to an external Fortran sidecar branch that diverges from upstream `develop` and complicates rebasing or upstreaming the three Layer 1A patches.
*   **Reason for Rejection:** Phase 0 must stay decoupled from the external WARP3D Fortran sidecar so the three Layer 1A patches remain minimal, rebaseable, and upstreamable onto `develop`.

### Alternative 2: Pin Stage 1 to `origin/develop` (`57f8b98d`) or Fast-Forward Directly to `upstream/develop` (`d57d0e56`)

*   **Pros:** `57f8b98d` is already pushed to `origin/develop` and cited in earlier docs; `d57d0e56` includes 123 newer upstream commits (ASME/API steel grades, SO(3) utilities, factorization planning).
*   **Cons:** `57f8b98d` omits solver fixes landed before `eeea6683` (including extrapolated-start convergence `144ecb7d`); jumping 123 commits to `d57d0e56` invalidates the audited `eeea6683` code references and adds unverified scope before Phase 0 starts.
*   **Reason for Rejection:** Pushing and pinning local `develop` HEAD (`eeea6683`) provides a single unambiguous, already-audited Stage 1 SHA while keeping Stage 2 rebase scope bounded.

### Alternative 3: Hardcode Sibling Path `../fieldcraft-layer1a` in `Cargo.toml` or Track `[patch]` in `.cargo/config.toml`

*   **Pros:** Zero git-fetch latency during local patch iteration on one workstation.
*   **Cons:** Fails on fresh clones and GitHub Actions Linux CI where `../fieldcraft-layer1a` does not exist, and an always-on `[patch]` silently overrides Stage 1's unmodified `rev = "eeea6683"` pin.
*   **Reason for Rejection:** Breaks reproducible builds and CI, and violates the two-stage boundary between unpatched Stage 1 and patched Stage 2; ephemeral Cargo CLI `--config` flags provide local iteration without touching `.cargo/config.toml`.

### Alternative 4: Accumulate `W_mech,0` per Unit Current Volume in `PointState` or via `Increment::plastic_work` (`q * d_eps_p`)

*   **Pros:** Smallest surface diff inside `plasticity.rs` and aligns with the older `DOC-06` Rev 3 wording.
*   **Cons:** Reference-configuration domain $J$-integrals over $V_0$ require density per unit reference volume $dV_0$ (current volume introduces a $\det F$ error); `PointState` is reconstructed on the stack in implicit `elastoplastic.rs` and never persisted across Newton increments; `q * d_eps_p` omits backstress work $\alpha : d\varepsilon_p$ under linear kinematic hardening.
*   **Reason for Rejection:** Physically wrong volume basis for $V_0$ domain integrals, non-persistent in implicit solves, and inaccurate under kinematic hardening.

### Alternative 5: Spatial Trapezoidal Integration `0.5 * (tau_n + tau_{n+1}) : d_eps_mech` (WARP3D Eq. 4.3.4)

*   **Pros:** Mirrors WARP3D's hypoelastic work update formula directly.
*   **Cons:** Averaging spatial Kirchhoff stress $\tau_n$ and $\tau_{n+1}$ breaks rigid-rotation objectivity (`BM-00i` `< 1e-12`), any step crossing the yield kink incurs $O(\Delta\varepsilon^2)$ error (20–40% on coarse steps, failing `BM-00g` `< 1e-9`), and storing prior stress and strain doubles `HISTORY` from `13` to `26` (+104 B/GP).
*   **Reason for Rejection:** Fails `BM-00i` objectivity and `BM-00g` single-step kink accuracy while adding 13x the history memory overhead of hyperelastic $W_{e,0}$ + exact return-map $W_{p,0}$ (`+8` B/GP).

### Alternative 6: Derive Incompatible Eigenstrain as `eps^0 = C^-1 : sigma^0`

*   **Pros:** Avoids passing a second `eigenstrain` field on `InitialFields`.
*   **Cons:** Has the opposite elastic sign (`-C^-1 : sigma^0`) and breaks whenever plastic yielding occurs (`BM-00h` over-yield relaxation or autofrettage) or when crack faces open (Lei, O'Dowd & Webster 2000 requires fixed incompatible $\varepsilon^0$ independent of current stress).
*   **Reason for Rejection:** Invalid after yielding or crack opening and breaks residual-stress $J$-integral path independence.

### Alternative 7: Nodal-Only `InitialFields` Map or Duplicating `ElementField6::Nodal` in `crates/fem`

*   **Pros:** Nodal-only avoids per-GP maps; adding `ElementField6::Nodal` in `crates/fem` mirrors `fieldcraft-model`.
*   **Cons:** Nodal averaging introduces smoothing error across elastic-plastic boundaries during autofrettage re-import (`BM-00h` `< 0.5%`) and cannot represent exact quadratic shifted-Legendre fields on Hex8 elements, while `ElementField6::Nodal` duplicates `fieldcraft-model::InitialField::Stress`.
*   **Reason for Rejection:** Reusing `model.initial_fields()` for nodal stress and scoping `fem::InitialFields` to per-Gauss-point maps eliminates both smoothing loss and API duplication.

### Alternative 8: Reject `InitialFields::stress` on All Non-J2 Finite-Strain Materials, or Extend `F S^0 F^T` to `NeoHookean`/`Polynomial`

*   **Pros:** Rejecting all elastic finite-strain models shrinks Patch 2 slightly; extending `F S^0 F^T` to all hyperelastic models avoids returning `Error::NotSupported`.
*   **Cons:** Rejecting `StVenantKirchhoff` blocks `nlgeom = true` elastic residual-stress runs; adding $S^0$ to `NeoHookean`/`Polynomial` is only a small-strain linearization around $F = I$ rather than an exact compatible pre-stretch, and neither model is exercised in Phases 0–4.
*   **Reason for Rejection:** Finite-strain elastic pre-stress via $F S^0 F^T$ (+ $S^0 : E_{\text{GL}}$ in $W_{e,0}$) is scoped strictly to `StVenantKirchhoff`, while `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, and finite-strain kinematic J2 return `Error::NotSupported`.

### Alternative 9: Eager Full-Mesh `GaussPointSnapshot` on `StaticResult` or Placing `DomainSubsetSnapshot` in `crates/fem`

*   **Pros:** Allows post-hoc inspection of any element in `StaticResult` without an observer callback.
*   **Cons:** Full-mesh eager snapshots allocate ~54 MiB and waste CPU evaluating 90–98% non-domain elements on 100k DOF meshes, while `DomainSubsetSnapshot` couples fracture-specific crack-ring containers into general-purpose `fieldcraft-fem`.
*   **Reason for Rejection:** Replaced by minimal, lazy element-addressed `SolverSnapshot<'a>` in `crates/fem`/`crates/solver` and one `solve_nonlinear_with` entrypoint (`DomainSubsetSnapshot` belongs in Phase 1 `crates/fracture_engine`).

### Alternative 10: Duplicate `InitialFields` and `GaussPointSnapshot` Plumbing onto `solver::solve_static`

*   **Pros:** Keeps 1-step linear LEFM callers on `solve_static`.
*   **Cons:** Duplicates element evaluation, initial-stress wiring, and snapshot maintenance across two solver drivers.
*   **Reason for Rejection:** 1-step linear-elastic LEFM runs (`nlgeom = false`) route through the single `solve_nonlinear_with` entrypoint via its `None` kinematics branch.

## Non-Functional Requirements

*   **Memory & Runtime Budgets:**
    *   Peak solver RSS (`VmHWM` read from `/proc/self/status` on Linux) must stay `<= 4.0 GiB` at 50k DOF and `<= 7.0 GiB` at 100k DOF (Hex20) in `bm00f` release profiling. Non-Linux hosts must panic explicitly in the RSS helper rather than passing silently.
    *   Patch 1 history growth is bounded to `+1` `f64` per Gauss point (`+8` B/GP, `~2.2 MiB` on a 100k DOF Hex20 mesh).
    *   Patch 3 `SolverSnapshot<'a>` uses `~80` bytes on the stack with zero full-mesh allocation, evaluating only elements requested by `element_gauss_points(elem_label)`.
    *   Tier 1 Phase 0 gates (`BM-00a`–`BM-00i`) must complete in `< 30 s` on `Slot 5` with `sccache`.
*   **Determinism, Lint & Unsafe/Panic Compliance:**
    *   All parallel element evaluations and reductions (including the uncancelled element-nodal $\ell_\infty$ force scale $\max_e \|f_{\text{int},e}\|_\infty$) must preserve fixed element-label accumulation order so results are bit-identical across thread counts.
    *   All code added to `fieldcraft-fem` and `fieldcraft-solver` must pass `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`.
*   **Backward Compatibility & Rollback:**
    *   `solver::nonlinear::solve_nonlinear` keeps its exact public signature and behavior by delegating to `solve_nonlinear_with(model, step, limits, NonlinearOptions::default())`.
    *   `crates/model` and all FieldCraft GUI/WASM crates remain unmodified.
    *   Stage 2 lands as three isolated commits on `feat/layer1a-fracture-patches` (Patch 1, Patch 2, Patch 3) so any patch can be reverted, bisected, or rebased onto `develop` independently.

## Risks & Mitigations

*   **Step-0 Newton Convergence on Strongly Over-Yield $\sigma^0$:** Large self-equilibrated residual stresses far above virgin yield $\sigma_{y0}$ can fail single-step Step-0 Newton convergence or require work-hardened history seeding. *Mitigation:* Bound Phase 0 `BM-00h` to virgin-yield relaxation (`450 MPa` vs. `355 MPa` yield, `<= 6` NR iterations) and defer hardened-state history seeding ($\bar{\varepsilon}_p^0, \alpha^0$) to `Future Improvements` if Phase 3+ weld/autofrettage cases exceed virgin yield.
*   **CI Runner Memory Ceiling for 100k DOF `bm00f`:** Standard 2-vCPU GitHub Actions runners (`7 GiB` RAM) may OOM on the 100k DOF Hex20 release profile. *Mitigation:* Isolate `bm00f` 50k/100k profiling under `#[ignore]` for `workflow_dispatch` / nightly runs and local WSL 2 profiling, keeping Tier 1 PR/push checks `< 30 s` and `< 1 GiB`.
*   **Platform Portability of `/proc/self/status` `VmHWM`:** Reading `/proc/self/status` is Linux/WSL 2 specific and would silently pass if mocked to `0` on Windows/macOS. *Mitigation:* Guard the RSS helper with `#[cfg(not(target_os = "linux"))] panic!(...)` so non-Linux hosts fail explicitly on `bm00f --ignored`.
*   **Out-of-Scope Element & Material Combinations:** Callers passing `Plane`/`Twist` elements or `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, or finite-strain kinematic J2 with `InitialFields` or `W_mech,0` could silently get wrong answers if not rejected. *Mitigation:* Return explicit `Err(Error::NotSupported)` (or `None` on optional energy queries) at every boundary.

## Additional Resources

*   [Doc01_ffs_level3_warp3d_to_rust_spec.md](../Doc01_ffs_level3_warp3d_to_rust_spec.md) (`DOC-01` master specification)
*   [gap_analysis_doc02.md](../gap_analysis_doc02.md) (`DOC-02` Layer 1A reuse & patch scope)
*   [benchmark_verification_plan_doc06.md](../benchmark_verification_plan_doc06.md) (`DOC-06` verification matrices and tolerances)
*   [Phase 1A_1B Verification Benchmarks.md](../Phase%201A_1B%20Verification%20Benchmarks.md) (detailed numerical benchmark oracles)

## Future Improvements

*   **`DomainSubsetSnapshot` & `BM-01a` Analytical Fixture (`crates/fracture_engine`):** Implement an owned crack-ring subset container and analytical Williams-field constructor inside `crates/fracture_engine` at the start of Phase 1 (`BM-01a`), consuming Patch 3's minimal `GaussPointSnapshot` trait.
*   **Hardened-State Re-Import (`InitialFields` History Seeding):** Extend `InitialFields` with optional initial equivalent plastic strain $\bar{\varepsilon}_p^0$ and backstress $\alpha^0$ if Phase 3+ workflows require re-importing work-hardened weld or autofrettage residual stress fields whose stresses exceed virgin $\sigma_{y0}$.
*   **Upstream Rebase onto Latest `tangency-labs/fieldcraft` `develop`:** Once Phase 0 exits and Layer 1A patches stabilize, rebase `feat/layer1a-fracture-patches` onto the latest `upstream/develop` (`d57d0e56`+) to pick up ASME/API steel grades and newer solver updates.
*   **Phase 5 Constitutive Extensions:** Add Ramberg–Osgood (`mm02.f`) plasticity, `Flow::JohnsonCook` work integration, finite-strain kinematic J2, and temperature-dependent $E(T)/\sigma_y(T)$ tables after Phases 0–4 exit.

--------------------------------------------------------------------------------

## Detailed Implementation Plan

All changes execute in strict stage order across two repositories: `Fracture-Mechanics-in-Rust` (`./`) and the dedicated `fieldcraft-WARP3D` worktree (`../fieldcraft-layer1a`, branch `feat/layer1a-fracture-patches` rooted at `eeea6683`). Zero edits are made to `../fieldcraft-layer1a/crates/model` or any FieldCraft GUI, render, GPU, or WASM crate.

### Target Files to Create/Modify

#### Stage 0 — Workspace Hygiene, Baseline Pin & Governance Alignment (`Fracture-Mechanics-in-Rust`)

##### 1. `./.gitignore` (Create)
*   **Type / Scope:** Git configuration.
*   **Proposed Changes:** Ignore `.cargo/config.toml` and `/target/` so workstation-specific `Slot 5` and `sccache` paths are never committed.

##### 2. `./.cargo/config.toml` (Untrack via `git rm --cached`; retain locally)
*   **Type / Scope:** Local Cargo build configuration.
*   **Proposed Changes:** Untrack from Git so fresh clones and GitHub Actions Linux CI do not inherit `/home/lenovo/.cache/cargo-targets/slot-5`. Keep the local copy permanently free of `[patch]` sections (`target-dir`, `rustc-wrapper = "sccache"`, `incremental = false`, `jobs = 8` only); pass temporary Stage 2 local overrides via Cargo CLI `--config` flags.

##### 3. `./Cargo.toml` (Modify)
*   **Type / Scope:** Package manifest.
*   **Proposed Changes:**
    *   Replace `path = "../fieldcraft-WARP3D/crates/{fem,solver,model}"` with `git = "https://github.com/ExMonsterJoker/fieldcraft-WARP3D.git", rev = "eeea6683"` for Stage 1 (after pushing `eeea6683` to `origin/develop`).
    *   Update `[[test]]` path from `test/layer1a_reuse_gate.rs` to `test/layer1a_reuse_gate/main.rs`.
    *   Set `edition = "2024"` (which implies Cargo `resolver = "3"`) and `rust-version = "1.95"`.
    *   After Stage 2 commits are pushed to `feat/layer1a-fracture-patches`, update `rev` to the final Stage 2 commit SHA.

##### 4. `./AGENTS.md` (Modify)
*   **Type / Scope:** Workspace agent instructions.
*   **Proposed Changes:** Fix case-sensitive Linux/WSL 2 doc pointers (`@docs/ffs_level3_warp3d_to_rust_spec.md` -> `@Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md`, `@docs/gap_analysis_doc02.md` -> `@Docs/gap_analysis_doc02.md`, `@docs/benchmark_verification_plan_doc06.md` -> `@Docs/benchmark_verification_plan_doc06.md`), update Layer 1A baseline commit (`57f8b98` -> `eeea6683`), update Patch 1 wording to reference-volume $W_{\text{mech},0}$, and update Phase 0 gate range to `BM-00a`–`BM-00i`.

##### 5. `./.github/workflows/phase0_ci.yml` (Create)
*   **Type / Scope:** GitHub Actions Linux CI workflow.
*   **Proposed Changes:**
    *   Trigger Tier 1 checks on `push` and `pull_request` to `main` using `ubuntu-latest` and Rust `>= 1.95`.
    *   Run `cargo test --locked --test layer1a_reuse_gate --message-format=short` with zero local `[patch]` overrides.
    *   Provide a `workflow_dispatch` and weekly `schedule` job running `cargo test --locked --test layer1a_reuse_gate bm00f --release -- --ignored --message-format=short`.

##### 6. `./Docs/benchmark_verification_plan_doc06.md` (Modify)
*   **Type / Scope:** Governance specification (`DOC-06` Rev 4).
*   **Proposed Changes:** Update to Revision 4: update baseline commit to `eeea6683`; align §1.1 and `BM-00g` $W_{\text{mech}}$ wording to reference-volume density $W_{\text{mech},0}$ per $dV_0$; record uncancelled element-nodal $\ell_\infty$ force scale $\max_e \|f_{\text{int},e}\|_\infty$ for `BM-00h`; classify upstream-covered general structural QA cases (NAFEMS LE11, circular ring 3:4 buckling, Sze-Liu-Lo hinged roof, NAFEMS perforated strip) as upstream-owned (`fieldcraft-WARP3D` `crates/solver/tests/`) / optional Tier 2 while retaining `BM-00e` Hex20 Elastica cantilever, all fracture-contract tolerances, and 3-mesh $p_{\text{obs}}$ gates on `BM-00b` and `BM-00d`.

##### 7. `./Docs/Implementation Plan/phase0_implementation_plan.md` (Modify)
*   **Type / Scope:** Phase 0 working plan alignment.
*   **Proposed Changes:** Sync with this design document: `eeea6683` Git pin, untracked `[patch]`-free `.cargo/config.toml`, reference-volume $W_{\text{mech},0}$, reusing `model.initial_fields()` + per-GP `InitialFields`, unscaled $J/\theta$ finite-strain volumetric pre-stress, `StVenantKirchhoff` $F S^0 F^T$ push-forward with $+ S^0 : E_{\text{GL}}$, `NonlinearOptions<'a>`, minimal `GaussPointSnapshot`, and upstream regression command without `--lib`.

##### 8. `./test/layer1a_reuse_gate.rs` (Delete)
*   **Type / Scope:** Superseded single-file integration test scaffold.
*   **Proposed Changes:** Delete after migrating and correcting `bm00a` into `./test/layer1a_reuse_gate/` so Cargo resolves the new module directory deterministically.

##### 9. `./test/layer1a_reuse_gate/main.rs` (Create)
*   **Type / Scope:** Integration test target root.
*   **Proposed Changes:** Declare `mod common;` and `mod bm00a;` through `mod bm00f;` in Stage 1, then add `mod bm00g;`, `mod bm00h;`, `mod bm00i;` alongside Stage 2 Commits 1–3.

##### 10. `./test/layer1a_reuse_gate/common.rs` (Create)
*   **Type / Scope:** Shared Phase 0 test harness utilities.
*   **Proposed Changes:**
    *   Define canonical Voigt `(xx, yy, zz, xy, xz, yz)` indexing helpers (fixing the old scaffold's `[xy, yz, zx]` swap).
    *   Define tolerance constants matching `DOC-06` Rev 4.
    *   Provide deterministic procedural Hex8/Hex20 builders (cube, distorted 7-element patch, thick cylinder sector, plate, cantilever/beam, Cook's membrane).
    *   Implement a 3-mesh observed order-of-accuracy ($p_{\text{obs}}$) helper.
    *   Implement a Linux `/proc/self/status` `VmHWM` reader guarded with `#[cfg(not(target_os = "linux"))] panic!(...)`.

--------------------------------------------------------------------------------

#### Stage 1 — Unpatched Layer 1A Reuse Gate (`Fracture-Mechanics-in-Rust`, pinned to unmodified `eeea6683`)

##### 11. `./test/layer1a_reuse_gate/bm00a.rs` (Create)
*   **Type / Scope:** Stage 1 integration gate (Hex8/Hex20 shape functions & collapsed quadrature).
*   **Proposed Changes:** Port the 7-element distorted patch test using **distinct** shear components (`tau_xy != tau_xz != tau_yz`, error `< 1e-12`) to verify canonical `(xx, yy, zz, xy, xz, yz)` ordering; add collapsed quarter-point Hex20 sweeps over $2\alpha \in \{22.5^\circ, 30^\circ, 45^\circ, 60^\circ\}$ asserting $\det J > 0$ and straight-edge area `< 1e-12` on `Rule::Hex(2)` and `Rule::Hex(3)`; verify `Rule::Hex(3)` (27-pt) vs. `Rule::Hex(4)` (64-pt) stiffness/energy parity `< 0.5%`.

##### 12. `./test/layer1a_reuse_gate/bm00b.rs` (Create)
*   **Type / Scope:** Stage 1 integration gate (volumetric locking & `Formulation::Hybrid`).
*   **Proposed Changes:** Implement MacNeal & Harder plane-strain Lamé thick cylinder ($\nu \in \{0.49, 0.499, 0.4999\}$, bore $u_r$ and $\sigma_\theta$ `< 0.5%`, plus 3-mesh $h$-refinement $p_{\text{obs}}$ within $\pm 10\%$ of $p_{\text{th}}$), Cook's membrane ($\nu \in \{0.499, 0.4999\}$, tip $u_y < 1.0\%$, smooth non-checkerboarding hydrostatic pressure), and Abaqus 3.2.14 elastic-plastic pressurized cylinder ($p_y, p(c), p_c < 0.5\%$) through public `model`/`fem`/`solver` APIs.

##### 13. `./test/layer1a_reuse_gate/bm00c.rs` (Create)
*   **Type / Scope:** Stage 1 integration gate (J2 plasticity & finite-strain kinematics).
*   **Proposed Changes:** Verify multiaxial `J2::radial_return` with piecewise-linear `Hardening` table (`|f| / sigma_y < 1e-10`), `J2::tangent` vs. central finite-difference Jacobian (`< 1e-6`), single-element Hex8/Hex20 small-strain uniaxial/biaxial parity (`< 0.5%`), and finite-strain simple shear monotonicity & parity vs. unrotated Cauchy up to $\gamma = 0.50$ (`< 1.0%`).

##### 14. `./test/layer1a_reuse_gate/bm00d.rs` (Create)
*   **Type / Scope:** Stage 1 integration gate (thermoelasticity & linear initial stress).
*   **Proposed Changes:** Verify unconstrained Hex20 uniform thermal expansion (`max |sigma| < 1e-12`), axially constrained bar (`sigma_xx = -E alpha dT` `< 1e-10`), linear self-equilibrating `initial_stress_load` (`< 1e-10`), and Timoshenko hollow cylinder radial/hoop stress (`< 0.5%` plus 3-mesh $h$-refinement $p_{\text{obs}}$ within $\pm 10\%$ of $p_{\text{th}}$).

##### 15. `./test/layer1a_reuse_gate/bm00e.rs` (Create)
*   **Type / Scope:** Stage 1 integration gate (follower crack-face pressure contract).
*   **Proposed Changes:**
    *   Verify `fem::face::follower_pressure` vs. dead `fem::face::pressure` force and consistent load-stiffness tangent against central finite differences (`< 1e-6`) on deformed Hex8/Hex20 faces.
    *   Verify the Hex20 Euler–Bernoulli Elastica cantilever (`L = 1000 mm, b = 10 mm, h = 10 mm, E = 200 GPa, nu = 0.0`, uniform surface pressure `q = p * b` up to `q L^3 / (EI) = 10.0`), checking follower tip response (`u_x/L = -0.64533, u_y/L = 0.83015, theta_tip = 89.15°`) vs. dead load (`u_x/L = -0.34365, u_y/L = 0.70020, theta_tip = 60.31°`) within `< 0.5%` and quadratic NR convergence (circular ring 3:4 buckling remains upstream-owned per `DOC-06` Rev 4).

##### 16. `./test/layer1a_reuse_gate/bm00f.rs` (Create)
*   **Type / Scope:** Stage 1 integration gate (sparse Cholesky/LDLT & release RSS scaling).
*   **Proposed Changes:** Tier 1: verify ~1k DOF SPD `cholesky::Factor` and symmetric indefinite `ldlt::LdltFactor` relative residual `< 1e-12` and negative-pivot count. Release `#[ignore]`: run 50k and 100k DOF elastic-plastic Hex20 solves asserting `<= 6` NR iterations/step with quadratic residual decay and mandatory Linux `VmHWM <= 4.0 GiB` (50k) / `<= 7.0 GiB` (100k).

--------------------------------------------------------------------------------

#### Stage 2, Commit 1 — Patch 1 (`W_mech,0`) & Gate `BM-00g`

##### 17. `../fieldcraft-layer1a/crates/fem/src/plasticity.rs` (Modify)
*   **Type / Scope:** Layer 1A constitutive kernel (`fieldcraft-fem`).
*   **Proposed Changes:** Add `pub plastic_work: f64` to `Return`. In `J2::radial_return`, copy `alpha_n = state.back` before mutating `state.back[k] += shift * n[k]`, and compute exact per-material-volume $\Delta W_p$:
    *   `Flow::Linear { kinematic: false }`: $(y_0 + H(\bar{\varepsilon}_0 + \frac{1}{2}\Delta\bar{\varepsilon}_p))\Delta\bar{\varepsilon}_p$.
    *   `Flow::Linear { kinematic: true }`: $(y_0 + \sqrt{3/2}(\alpha_n : n) + \frac{1}{2} H_k \Delta\bar{\varepsilon}_p)\Delta\bar{\varepsilon}_p$ with Voigt tensor contraction $\sum_{k=0}^2 \alpha_{n,k} n_k + 2\sum_{k=3}^5 \alpha_{n,k} n_k$ (no $\Delta W_p \ge 0$ assertion).
    *   `Flow::Table`: exact piecewise-linear trapezoidal sum over table segments intersecting $[\bar{\varepsilon}_0, \bar{\varepsilon}_0 + \Delta\bar{\varepsilon}_p]$.
    *   `Flow::JohnsonCook`: unsupported in Phase 0 (`plastic_work = 0.0` / `MaterialModel::plastic_work` returns `None`).

##### 18. `../fieldcraft-layer1a/crates/fem/src/elastoplastic.rs` (Modify)
*   **Type / Scope:** Layer 1A implicit plasticity history & elastic energy (`fieldcraft-fem`).
*   **Proposed Changes:** Increase `pub const HISTORY: usize = 14;` and add `pub const W_PLASTIC: usize = 13;`. In both `finite_isochoric` and `small`, when `radial_return` returns `Some(r)`, write `updated[W_PLASTIC] = value(committed, W_PLASTIC) + r.plastic_work`; when `radial_return` returns `None`, copy `committed[..HISTORY]` into `updated[..HISTORY]` so `updated[W_PLASTIC]` is preserved even when callers pass a fresh scratch buffer. Add pure helpers `elastic_energy_small` and `elastic_energy_finite` evaluating exact closed-form Hencky/linear elastic strain energy (with hybrid volumetric $U(\theta)$ option).

##### 19. `../fieldcraft-layer1a/crates/fem/src/constitutive.rs` (Modify)
*   **Type / Scope:** Layer 1A `MaterialModel` interface (`fieldcraft-fem`).
*   **Proposed Changes:** Add `MaterialModel::plastic_work(&self, history: &[f64]) -> Option<f64>` and closed-form reference-volume elastic energy methods covering `StVenantKirchhoff` (with optional pre-stress term $+ S^0 : E_{\text{GL}} + \frac{1}{2} S^0 : D^{-1} : S^0$ wired in Commit 2) and `Plastic` (using unscaled $(\ln J_m + p^0 / K)^2$ / $(\ln \theta + p^0 / K)^2$ for finite-strain isotropic J2). Return `None` for `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, and finite-strain kinematic J2 (`elastoplastic/logarithmic.rs`).

##### 20. `../fieldcraft-layer1a/crates/fem/src/finite.rs` (Modify)
*   **Type / Scope:** Layer 1A finite-strain thermal split (`fieldcraft-fem`).
*   **Proposed Changes:** Add `j_theta: f64` (`1.0` when `Kinematics::Small` or `thermal.is_none()`, `heat.volume()` when `Kinematics::Finite` with thermal) to `PointKinematics`. After evaluating a plastic material point in both `Solid::nonlinear_points` and `Solid::mixed_responses`, scale the incremental plastic work delta `(updated[W_PLASTIC] - committed[W_PLASTIC])` by `p.j_theta` before storing back to `updated[W_PLASTIC]` so history always tracks reference-volume $W_{p,0}$ per $dV_0$.

##### 21. `./test/layer1a_reuse_gate/bm00g.rs` (Create)
*   **Type / Scope:** Stage 2 Commit 1 gate (`BM-00g`).
*   **Proposed Changes:** Test `fieldcraft-fem` directly (`Solid::nonlinear`, `MaterialModel::plastic_work`, and closed-form elastic energy helpers—independent of Commit 3's `GaussPointSnapshot`) against the oracles in [Phase 1A_1B Verification Benchmarks.md](../Phase%201A_1B%20Verification%20Benchmarks.md#L88-L92):
    *   Monotonic coaxial finite-strain tension (`E = 200 GPa, nu = 0.3, sigma_y0 = 250 MPa, H = 2000 MPa`): $W_{e,0}, W_{p,0}, W_{\text{mech},0}$ `< 1e-9` at $\varepsilon_{\log} \in \{0.005, 0.100, 0.200\}$ and single-step yield-kink exactness.
    *   Small-strain load-unload-reverse cycle (`E = 200 GPa, nu = 0.3, sigma_y0 = 250 MPa, H = 2000 MPa`, strain `0 -> 0.02 -> sigma = 0 -> -0.02`): $\Delta W_{\text{mech},0} = -W_{e,0}$ on unload with $W_{p,0}$ preserved; reverse yield at `-287.129 MPa` (isotropic) vs. `-212.871 MPa` (linear kinematic).
    *   Finite-strain thermal $J_\theta$ scaling.
    *   Ramberg–Osgood `Flow::Table` discretization (`E/sigma_0 = 500, sigma_0 = 400 MPa, alpha = 1, n in {5, 10}, eps_p in [0, 0.20]`, $N \ge 50$ log-spaced from $0.50\sigma_0$, $W_{p,0}$ error `< 0.05%`).

--------------------------------------------------------------------------------

#### Stage 2, Commit 2 — Patch 2 (`InitialFields` & Step-0 Equilibrium) & Gate `BM-00h`

##### 22. `../fieldcraft-layer1a/crates/fem/src/initial.rs` (Create)
*   **Type / Scope:** Layer 1A per-Gauss-point initial-field types (`fieldcraft-fem`).
*   **Proposed Changes:** Define `InitialFields` (`stress: Option<BTreeMap<u32, Vec<[f64; 6]>>>`, `eigenstrain: Option<BTreeMap<u32, Vec<[f64; 6]>>>`), with finite-value validation, per-element Gauss-point length checking against `rule().points().len()`, and deviatoric/hydrostatic split helper `split_dev_hydro(sigma0) -> ([f64; 6], f64)`.

##### 23. `../fieldcraft-layer1a/crates/fem/src/lib.rs` (Modify)
*   **Type / Scope:** Crate root exports (`fieldcraft-fem`).
*   **Proposed Changes:** Export `pub mod initial;` in Commit 2 (and `pub mod snapshot;` in Commit 3).

##### 24. `../fieldcraft-layer1a/crates/fem/src/element.rs` & `../fieldcraft-layer1a/crates/fem/src/hybrid.rs` (Modify)
*   **Type / Scope:** Layer 1A small-strain solid & hybrid kernels (`fieldcraft-fem`).
*   **Proposed Changes:**
    *   Remove the `Formulation::Hybrid` rejection in `Solid::check_initial` (retaining nodal length validation for nodal slices).
    *   Add `Solid::check_initial_points(&self, initial: &[[f64; 6]]) -> Result<()>` validating `initial.len() != self.rule().points().len()` and finite values.
    *   Add per-GP initial-stress internal-force and stress-recovery entrypoints (`initial_stress_load_points`, `stresses_from_points`) taking `Option<&[[f64; 6]]>`.
    *   In `hybrid.rs` and `Solid::pressure_field`, project volumetric initial pressure $p^0$ onto the discontinuous pressure basis ($M \hat{p}^0 = \int N_p p^0 dV$) identically across both `initial_stress_load_points` and `stresses_from_points` so linear-elastic hybrid elements equilibrate and recover $\sigma = D_{\text{dev}}\varepsilon + s^0 + (p_{\text{mech}} + N_p \cdot \hat{p}^0) I$ without locking.

##### 25. `../fieldcraft-layer1a/crates/fem/src/elastoplastic.rs` (Modify)
*   **Type / Scope:** Layer 1A J2 pre-stress hooks (`fieldcraft-fem`).
*   **Proposed Changes:**
    *   Add `elastoplastic::small_with_initial` accepting `initial: Option<(&[f64; 6], f64)>` (`small` forwards `None`), adding $s^0$ to `trial_deviator` before `radial_return` and $p^0$ to bulk pressure.
    *   Add Step-0 history seeder `seed_finite_isotropic` ($C_p^{-1} = \exp(s^0/G)$ via symmetric eigendecomposition).
    *   Keep `j` unscaled in `volumetric_with_initial(j2, j, p0, small)` adding `p^0 / j` to `dp` and `-p^0 / (j * j)` to `ddp` for `Kinematics::Finite` (corresponding to $U(j) = \frac{1}{2} K (\ln j + p^0 / K)^2$).
    *   Return `Err(Error::NotSupported)` when `InitialFields::stress` is active with finite-strain kinematic J2 (`Flow::Linear { kinematic: true }`) or `Flow::JohnsonCook`.

##### 26. `../fieldcraft-layer1a/crates/fem/src/constitutive.rs` & `../fieldcraft-layer1a/crates/fem/src/finite.rs` (Modify)
*   **Type / Scope:** Layer 1A nonlinear element pre-stress wiring (`fieldcraft-fem`).
*   **Proposed Changes:**
    *   Wire `initial_stress: Option<&[[f64; 6]]>` into `Solid::nonlinear_with_initial`, `Solid::mixed_responses`, and `Solid::nonlinear_stresses_with_initial` (existing signatures forward `None`).
    *   For `Kinematics::Finite`: apply $F S^0 F^T$ push-forward on `StVenantKirchhoff` (with $+ S^0 : E_{\text{GL}} + \frac{1}{2} S^0 : D^{-1} : S^0$ in $W_{e,0}$); keep `J` and `theta` unscaled on isotropic J2 with `dp += p^0 / x` and `ddp -= p^0 / (x * x)`; and return `Err(Error::NotSupported)` on `NeoHookean`, `Polynomial`, `Flow::JohnsonCook`, and finite-strain kinematic J2.
    *   For `Kinematics::Small`: project $U'(\theta) + p^0$ in `mixed_responses` and forward $(s^0, p^0)$ to J2 / linear elastic.

##### 27. `../fieldcraft-layer1a/crates/solver/src/system.rs`, `../fieldcraft-layer1a/crates/solver/src/nonlinear.rs` & `../fieldcraft-layer1a/crates/solver/src/lib.rs` (Modify)
*   **Type / Scope:** Layer 1A nonlinear driver & Step-0 equilibrium (`fieldcraft-solver`).
*   **Proposed Changes:**
    *   In `system.rs`, wire `model.initial_fields()` nodal stress and per-GP `InitialFields` through `Kernel::Solid` (returning `Err(Error::NotSupported)` for `Plane`/`Twist` when `InitialFields` is active).
    *   In `nonlinear.rs`, introduce `pub struct NonlinearOptions<'a>` (`#[derive(Default)]` with `pub initial: Option<&'a InitialFields>`) and `pub fn solve_nonlinear_with(model: &Model, step: Option<&str>, limits: &Limits, options: NonlinearOptions<'_>) -> Result<StaticResult>` (`solve_nonlinear` delegates to `NonlinearOptions::default()`).
    *   Validate `InitialFields` and reject simultaneous `InitialField::Stress` on `model.initial_fields()` + `initial.stress` (`Err(Error::Invalid)`), while allowing `InitialField::Temperature` alongside `initial.stress`.
    *   Resolve per-element initial stresses once at setup, seed finite-strain isotropic J2 Step-0 history once before Step 0, and wire `initial.stress` into **both** `Some(kin)` and `None` branches of `Problem::element` and `stresses`.
    *   Compute the deterministic label-ordered uncancelled element-nodal $\ell_\infty$ scale $F_{\text{int}}^{\text{elem},\infty} = \max_e \|f_{\text{int},e}\|_\infty$ to seed `run.force_scale` for Step 0, then reset `run.force_scale = 0.0` (preserving `run.force_floor`) immediately after Step 0 commits.
    *   Execute Step-0 Newton equilibration at $\lambda = 0$ prior to load-control / `arc_length` loops; record Step 0 in `History.step0: Option<Increment>` (leaving `History.increments` 1-based), replace `history.frames[0]` with the converged Step-0 `Frame`, push a zero-correction `Iteration` when starting within `ROUND_OFF * tol.force`, and preserve Step-0 `w_plastic_0` in `committed` (no reset before Step 1).
    *   In `lib.rs`, re-export `NonlinearOptions` and `solve_nonlinear_with`.

##### 28. `./test/layer1a_reuse_gate/bm00h.rs` (Create)
*   **Type / Scope:** Stage 2 Commit 2 gate (`BM-00h`).
*   **Proposed Changes:** Drive `solver::nonlinear::solve_nonlinear_with(model, step, limits, NonlinearOptions { initial: Some(&initial), ..Default::default() })` and assert `History.step0` normalized $\ell_\infty$ residual `< 1e-10` and iteration counts:
    *   Shifted-Legendre self-equilibrated plate (`W = 100 mm, H = 200 mm, t = 20 mm, sigma_y = 355 MPa`) in standard and `Formulation::Hybrid` for elastic ($\sigma_0 = 200\text{ MPa}$: residual `< 1e-10`, `||u|| < 1e-12` in `1` iter) and over-yield ($\sigma_0 = 450\text{ MPa}$: residual `< 1e-10` in `<= 6` NR iters, Step-0 $W_{p,0} > 0$ preserved).
    *   Finite-strain `Formulation::Hybrid` + `InitialFields::stress` Step-0 equilibrium (`||R|| < 1e-10` with unscaled $\theta$ and $+p^0/\theta$).
    *   `StVenantKirchhoff` (`nlgeom = true`) $F S^0 F^T$ equilibrium and $+ S^0 : E_{\text{GL}}$ energy consistency.
    *   `NeoHookean` returns `Err(Error::NotSupported)`; `InitialField::Temperature` + `InitialFields::stress` succeeds; dual `InitialField::Stress` + `InitialFields::stress` returns `Err(Error::Invalid)`.
    *   Elastic-plastic autofrettage cylinder unload and Gauss-point re-import (`< 0.5%` stress shift).

--------------------------------------------------------------------------------

#### Stage 2, Commit 3 — Patch 3 (`GaussPointSnapshot` + `solve_nonlinear_with`) & Gate `BM-00i`

##### 29. `../fieldcraft-layer1a/crates/fem/src/snapshot.rs` (Create)
*   **Type / Scope:** Layer 1A read-only post-processing boundary (`fieldcraft-fem`).
*   **Proposed Changes:** Define `GaussPointData` (`xyz_ref`, `f`, `sigma`, `w_elastic_0`, `w_plastic_0`, `plastic_strain`, `eps_thermal`, `eps_initial`, plus `w_mech_0(&self) -> f64`), `pk1_stress(f: &Mat3, sigma: &[f64; 6]) -> Result<Mat3>` ($P = \det(F)\,\sigma\,F^{-T}$, `Err(Error::Degenerate)` if $\det F \le 0$), and the minimal `GaussPointSnapshot` trait (`load_factor`, `increment`, `element_gauss_points` returning `Error::Invalid` for unknown element labels and `Error::NotSupported` for `Plane`/`Twist`, and `node_displacement`).

##### 30. `../fieldcraft-layer1a/crates/fem/src/finite.rs` & `../fieldcraft-layer1a/crates/fem/src/element.rs` (Modify)
*   **Type / Scope:** Layer 1A per-element read-only snapshot evaluation (`fieldcraft-fem`).
*   **Proposed Changes:**
    *   Add `Solid::nonlinear_snapshot(...) -> Result<Vec<GaussPointData>>` using an element-local scratch history slice, reading `w_plastic_0` and `plastic_strain` from `committed`, computing `w_elastic_0` with $J_\theta$, `sigma = tau / J`, `f` (using $F = I + \nabla_0 u$ when `Kinematics::Small`), engineering `eps_thermal`, and `eps_initial`, with `Formulation::IncompatibleModes` indexing per-GP initial fields over `self.rule().points().len()` after condensing internal modes $\alpha$.
    *   Add `Solid::linear_snapshot(...) -> Result<Vec<GaussPointData>>` for the `nlgeom = false` elastic LEFM `None` branch, computing $F = I + \nabla_0 u$, Cauchy stress with $\sigma^0$ and thermal strain (including condensed incompatible modes $\alpha$ when `Formulation::IncompatibleModes`), analytical $W_{e,0}$, `w_plastic_0 = 0.0`, `plastic_strain = 0.0`, `eps_thermal`, and `eps_initial`.

##### 31. `../fieldcraft-layer1a/crates/solver/src/system.rs`, `../fieldcraft-layer1a/crates/solver/src/nonlinear.rs` & `../fieldcraft-layer1a/crates/solver/src/lib.rs` (Modify)
*   **Type / Scope:** Layer 1A unified nonlinear entrypoint & lazy snapshot (`fieldcraft-solver`).
*   **Proposed Changes:**
    *   In `system.rs`, forward `Kernel::nonlinear_snapshot` and `Kernel::linear_snapshot` for `Kernel::Solid` (returning `Err(Error::NotSupported)` for `Plane`/`Twist`).
    *   In `lib.rs`, add `#[error(transparent)] Fem(#[from] fieldcraft_fem::Error)` to `fieldcraft_solver::Error` and re-export `StepObserver`.
    *   In `nonlinear.rs`, implement stack-borrowed `SolverSnapshot<'a>` (evaluating only requested `elem_label` via label index lookup across both `Some(kin)` and `None` branches); define `pub type StepObserver<'a>` and add `pub observer: Option<StepObserver<'a>>` to `NonlinearOptions<'a>` (zero edits to Commit 2 callers such as `bm00h.rs`); invoke `observer` at Step-0 commit (`increment = 0`), every converged load-control increment, and every converged `arc_length` increment.

##### 32. `./test/layer1a_reuse_gate/bm00i.rs` (Create)
*   **Type / Scope:** Stage 2 Commit 3 gate (`BM-00i`).
*   **Proposed Changes:** Pass an observer via `NonlinearOptions { observer: Some(&mut ...), ..Default::default() }` to verify end-to-end `GaussPointSnapshot` delivery:
    *   Non-coaxial finite deformation $F_0$ followed by $60^\circ$ rigid-body rotation $Q$: `|J_1 - J_0| < 1e-12`, `|W_1 - W_0| < 1e-12`, `||sigma_1 - Q sigma_0 Q^T||_F < 1e-10`, `||P_1 - Q P_0||_F < 1e-10`, and non-symmetric $P_{12} \ne P_{21}$ matching analytical PK1 `< 1e-10`.
    *   `nlgeom = false` elastic LEFM snapshot (`kinematics == None`) and `arc_length` observer firing.
    *   MacNeal & Harder twisted beam (`< 1.0%`) and distinct tri-shear unit cube (`tau_xy = 100, tau_xz = 200, tau_yz = 300 MPa`, `< 1e-12`) confirming `(xx, yy, zz, xy, xz, yz)` shear ordering.

--------------------------------------------------------------------------------

### Verification Plan

*   **Stage 0 & Stage 1 Build and Tier 1 Gate (`Fracture-Mechanics-in-Rust`, unmodified `eeea6683`, local `[patch]` off):**
    *   `cargo test --locked --test layer1a_reuse_gate --message-format=short` — all `BM-00a`–`BM-00f` Tier 1 checks must pass in `< 30 s` on `Slot 5` and GitHub Actions Linux CI (Rust `>= 1.95`).
    *   `cargo test --locked --test layer1a_reuse_gate bm00f --release -- --ignored --message-format=short` — 50k DOF (`<= 4.0 GiB` `VmHWM`) and 100k DOF (`<= 7.0 GiB` `VmHWM`) Hex20 solves must converge in `<= 6` NR iterations/step on Linux.
*   **Stage 2 Upstream Regression & Lint Gate (`../fieldcraft-layer1a`, run after EVERY commit; use Cargo CLI `--config` overrides during local `Fracture-Mechanics-in-Rust` iteration):**
    *   `cargo test -p fieldcraft-fem -p fieldcraft-solver --release --message-format=short` — must pass all unit tests **and** integration suites (`crates/solver/tests/{verification,hybrid,plasticity,nonlinear_thermal,arc_length,benchmarks}.rs`) with zero regressions.
    *   `cargo clippy -p fieldcraft-fem -p fieldcraft-solver --all-targets -- -D warnings` — must report zero violations of `#![forbid(unsafe_code)]` and `#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]`.
    *   `git diff --stat eeea6683..HEAD` — must show zero diffs in `crates/model` or any GUI/render/GPU/WASM crate, and `git log --oneline eeea6683..HEAD` must show three isolated commits.
*   **Stage 2 Patch Gates & Phase 0 Exit (`Fracture-Mechanics-in-Rust`):**
    *   After testing Stage 2 locally against `../fieldcraft-layer1a` via Cargo CLI `--config` overrides, push `feat/layer1a-fracture-patches` to `origin` and update `./Cargo.toml` to pin the final Commit 3 SHA so the final verification run and GitHub Actions Linux CI execute against the exact pushed Git revision.
    *   `cargo test --locked --test layer1a_reuse_gate --message-format=short` — all Tier 1 gates (`BM-00a`–`BM-00i`) must pass in `< 30 s` with zero loosened `DOC-06` Rev 4 tolerances.
    *   Re-run `cargo test --locked --test layer1a_reuse_gate bm00f --release -- --ignored --message-format=short` after Commit 3 to verify `+8` B/GP history and lazy `SolverSnapshot<'a>` stay within the `4.0 GiB` / `7.0 GiB` `VmHWM` caps.
