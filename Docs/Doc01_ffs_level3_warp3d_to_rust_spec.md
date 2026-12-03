# FFS Level 3 (API 579-1 / ASME FFS-1 Part 9) — WARP3D-to-Rust Technical Requirements Specification

## Document Control & Metadata

| Field | Detail |
| :--- | :--- |
| **Layer 1A FEA Baseline** | [ExMonsterJoker/fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D) (`develop`, commit `57f8b98`) |
| **Layer 1B Fracture Reference** | [ExMonsterJoker/warp3d](https://github.com/ExMonsterJoker/warp3d) (`master`, commit `25eaddd`, indexed via Graphify — a static code-graph indexer: 2,502 code nodes, 3,591 edges) |
| **Target Rust Repository** | `ExMonsterJoker/Fracture-Mechanics-in-Rust` |
| **Governing Standard** | [API 579-1/ASME FFS-1 2021](https://www.asme.org/getmedia/5726e673-eb65-456e-913d-3d0dce0359ff/asme-ffs-1_2021_toc.pdf) — Part 9: Assessment of Crack-Like Flaws (Level 3) |
| **Scope** | Layer 1A `fieldcraft-WARP3D` Reuse (3 Surgical Patches), Layer 1B Stateless 3D Domain $J$ & Mechanical Interaction Integrals ($K_I, K_{II}, K_{III}, T_{11}, T_{33}$), Layer 2 API 579-1 Part 9 Level 3 Engine (Method A/B/C/D, §9G.5 Direct Driving Force, Annex 9H $T$-Stress, Staged Non-Annex-9H $J$-$Q$) |
| **Purpose** | Technical requirements specification, Layer 1A reuse boundary, WARP3D fracture porting map, and phased architecture |

## 1. Executive Summary, Problem Statement & Architectural Boundary

### 1.1 Problem Statement

Performing API 579-1 / ASME FFS-1 Part 9 Level 3 Fitness-For-Service (FFS) assessments requires coupling 3D nonlinear elastic-plastic finite element analysis (FEA) with pointwise 3D crack-front domain integrals, mixed-mode interaction integrals, and standard-compliant Failure Assessment Diagram (FAD) post-processing. Legacy WARP3D Fortran workflows couple domain integral evaluation directly to mutable solver step state (`mod_jintegral.f`), require external scripts for Part 9 FAD construction, and duplicate nonlinear 3D FEA infrastructure that already exists in `ExMonsterJoker/fieldcraft-WARP3D` (`develop`, commit `57f8b98`).

This specification defines the requirements and porting boundary for `ExMonsterJoker/Fracture-Mechanics-in-Rust`: reusing `fieldcraft-WARP3D` as the Layer 1A 3D nonlinear FEA kernel, porting the 11 WARP3D `di*` domain and interaction integral modules into a stateless Layer 1B Rust crate (`crates/fracture_engine`), and building a native Rust API 579-1 Part 9 Level 3 evaluation engine (`crates/ffs_part9`).

### 1.2 Architectural Boundary & Data Flow

The target system is organized into three decoupled layers:

- **Layer 1A — Reused 3D Nonlinear FEA Kernel (`fieldcraft-WARP3D`, `develop` `57f8b98`)**: Reuses `crates/fem`, `crates/solver`, and `crates/model` directly for Hex8/Hex20 solid elements, mixed pressure-displacement volumetric anti-locking (`hybrid.rs`), small- and finite-strain $J_2$ Mises plasticity with piecewise-linear true stress-strain hardening tables and isotropic + linear kinematic hardening (`plasticity.rs`, `elastoplastic.rs`), thermal strain loading (`element.rs`, `system.rs`), follower surface pressure (`face.rs`), and sparse Cholesky/LDLT Newton-Raphson with line search (`cholesky.rs`, `ldlt.rs`, `nonlinear.rs`). Edits to Layer 1A are strictly limited to **3 surgical patches**:
  1. Accumulate Gauss-point mechanical stress-work density $W = \int \sigma_{ij}\,d\varepsilon_{ij}^{\text{mech}}$ in `PointState` (`crates/fem/src/plasticity.rs` and `elastoplastic.rs`).
  2. Wire Step-0 self-equilibrating `initial_stress` ($\sigma_{ij}^0$) into the nonlinear solver path (`element.rs`, `system.rs`, `nonlinear.rs`).
  3. Expose a read-only `GaussPointSnapshot` post-processing trait returning converged step fields $(F, \sigma, W, \varepsilon^{\text{th}}, \varepsilon^0, u)$.
- **Layer 1B — Stateless 3D Fracture Engine (`crates/fracture_engine`)**: Consumes immutable Layer 1A `GaussPointSnapshot` data per converged load step without mutating solver state; ports the 11 WARP3D `di*` modules for crack-front topology, $q$-field ring expansion, crack-face tractions, 3D domain $J$-integrals, and mechanical two-state interaction integrals ($K_I, K_{II}, K_{III}, T_{11}, T_{33}$).
- **Layer 2 — API 579-1 Part 9 Level 3 Assessment Engine (`crates/ffs_part9`)**: Consumes Layer 1B fracture outputs ($J_e, J_{\text{ep}}, K_I, K_{II}, K_{III}, T_{11}, T_{33}$) and Layer 1A load-step histories to evaluate Method A (alias: BS 7910/R-6 Option 1), Method B (alias: Option 2), Method C (Annex 9G §9G.4, alias: Option 3), Direct Driving Force (Annex 9G §9G.5), and Annex 9H $T$-stress constraint adjustments, followed by staged Phase 5 extensions for Method D ($J$-$R$ ductile tearing) and a separate non-Annex-9H $J$-$Q$ triaxiality module.

```text
+-----------------------------------+     GaussPointSnapshot (immutable)      +------------------------------------+
| Layer 1A: fieldcraft-WARP3D       | --------------------------------------> | Layer 1B: crates/fracture_engine   |
| (fem, solver, model + 3 patches)  |   (F, sigma, W, eps_th, eps_0, u)       | (Stateless 11 di* domain/M-int)    |
+-----------------------------------+                                         +------------------------------------+
                                                                                                |
                                                                               J_e, J_ep, K_I/II/III, T_11, T_33
                                                                                                v
                                                                              +------------------------------------+
                                                                              | Layer 2: crates/ffs_part9          |
                                                                              | (Method A/B/C/D, §9G.5, Annex 9H,  |
                                                                              |  staged J-Q, JSON Audit Log)       |
                                                                              +------------------------------------+
```

### 1.3 Goals & Non-Goals

**Goals:**
- Validate Layer 1A reuse via the pre-port `layer1a_reuse_gate` (`BM-00a`..`BM-00f`) before porting `fracture_engine`.
- Port WARP3D's 11 `di*` domain and mechanical interaction integral modules into `crates/fracture_engine` as a stateless post-processor.
- Deliver API 579-1 Part 9 Level 3 Method A, Method B, Method C (§9G.4), Direct Driving Force (§9G.5), Annex 9H $T$-stress constraint adjustments, and structured JSON audit logs in `crates/ffs_part9`, with Method D ($J$-$R$ ductile tearing) and non-Annex-9H $J$-$Q$ staged in Phase 5.

**Non-Goals (Explicit Exclusions):**
- Rewriting core 3D FEA elements, plasticity, or sparse linear solvers in `ExMonsterJoker/Fracture-Mechanics-in-Rust`.
- API 579-1 Annex 9I (crack-front averaging), Annex 9J (MAT determination), §9.5 (subcritical fatigue/SCC crack growth and Leak-Before-Break), §9.4.4.2 full Monte Carlo probabilistic / Partial Safety Factor (PSF) engines, and Method E (BS 7910 / EDF Energy R-6 native procedures).
- API 579-1 Part 10 high-temperature creep crack growth, cyclic Armstrong-Frederick plasticity (`mm05.f`), crystal plasticity (`mm10`), GTN damage (`mm03`), cohesive zone elements, or dynamic crack propagation.
- GUI, WASM rendering, or general-purpose 3D CAD/mesh generation tooling.

### 1.4 Alternatives Considered

| Alternative | Technical & Scope Trade-Off | Disposition |
| :--- | :--- | :--- |
| **Full WARP3D Fortran FEA Rewrite (`crates/fea_kernel`)** | Re-implementing 16+ core FEA Fortran files (`rknstr.f`, `mm01.f`, `gptns1.f`, `drive_assemble_solve.f`, `cvtest.f`) duplicates 70–80% of `fieldcraft-WARP3D` (`DOC-02`), increases verification surface, and violates `AGENTS.md` §1. | Rejected |
| **WARP3D Fortran FFI / Sidecar Wrapper** | Calling WARP3D via C/Fortran FFI retains imperative global state (`mod_jintegral.f`), prevents memory-safe Rust integration with `fieldcraft-WARP3D` snapshots, and complicates cross-platform builds. | Rejected |
| **API TR 579-A Tabulated EPFM $J$-Methods Only** | Fast parametric lookup ($H, \beta$) without bespoke 3D FEA, but restricted to standard plates/cylinders/spheres at $\phi = 0^\circ, 90^\circ$ and cannot model arbitrary 3D nozzles, weld residual histories, or mixed-mode fronts. | Rejected as sole engine |

### 1.5 Risks & Limits

| Risk / Limit | Impact | Mitigation |
| :--- | :--- | :--- |
| **Collapsed Crack-Tip Element Inversion Under Finite Strain** | Large-strain kinematics frequently invert collapsed wedge elements at sharp crack tips (Annex 9G §9G.3.7). | Segment modeling by regime: use small-strain for focused collapsed-wedge meshes (§9G.3.5(b)) and finite-strain only with finite-root-radius tip meshes (§9G.3.6); do not implement speculative adaptive remeshing. |
| **Domain Path-Dependence Under Non-Proportional Loading** | Standard Method C FAD and Rice $J$ lose validity under non-proportional thermal + weld residual + mechanical histories. | Route non-proportional or chronological load histories to Annex 9G §9G.5 Direct Driving Force and enforce $\bar{J}_{\text{therm/init}}$ domain corrections. |
| **Newton-Raphson Cutback Non-Convergence Near Plastic Collapse** | Steep yielding near $L_{r(\max)}^P$ can stall global equilibrium iterations. | Rely on `fieldcraft-solver` line search, critical-point detection, and step cutback; surface explicit non-convergence errors rather than accepting unconverged steps. |
| **3D Sparse Solver Memory Scaling** | Fine 3D Hex20 crack-tube meshes (10k–100k DOFs) can exceed workstation memory limits. | Constrain Tier 1/Tier 2 solver footprints within the 7.8 GB WSL 2 RAM budget verified by `DOC-06` BM-00f. |

## 2. API 579-1 / ASME FFS-1 Part 9 Level 3 Methodology & Governing Equations

### 2.1 3D Domain $J$-Integral (Mechanical, Thermal, Residual/Initial Strain, Crack-Face Pressure & Finite Strain)

The pointwise value of the $J$-integral along a continuous 3D crack front, parameterized by arc length $s$, is normalized by the local virtual extension area:

$$J(s) = \frac{\bar{J}(s)}{A_q}, \qquad A_q = \int_{L_c} q(s)\,ds$$

where $q(X)$ is a smooth scalar weight function equal to $1.0$ on inner crack-front nodes and transitioning to $0.0$ on the outer domain boundary. The total 3D domain integral decomposes into three energy contributions:

$$\bar{J} = \bar{J}_{\text{mech}} + \bar{J}_{\text{therm/init}} + \bar{J}_{\text{face}}$$

#### Mechanical Volume Term (Small-Strain Formulation)

$$\bar{J}_{\text{mech}} = \int_V \left[\sigma_{ij}\frac{\partial u_j}{\partial X_1} - W\,\delta_{1i}\right]\frac{\partial q}{\partial X_i}\,dV$$

where $W = \int \sigma_{ij}\,d\varepsilon_{ij}^{\text{mech}}$ is the mechanical stress-work density accumulated per unit current volume at each Gauss integration point. The local orthonormal crack-front coordinate frame $(X_1, X_2, X_3)$ at point $s$ is defined as:

- $X_1$: Local crack-propagation vector (normal to front, in crack plane).
- $X_2$: Local crack-plane normal vector.
- $X_3$: Local tangent vector along the crack front.

#### Finite-Strain Formulation

When finite strains are enabled, the domain integral is evaluated in the reference (undeformed) configuration $V_0$ using the deformation gradient $F_{ij} = \delta_{ij} + \partial u_i/\partial X_j$ and first Piola-Kirchhoff stress $P_{ji}$:

$$\bar{J}_{\text{mech}} = \int_{V_0} \left[P_{ji}\frac{\partial u_j}{\partial X_1} - W\det(F)\,\delta_{1i}\right]\frac{\partial q}{\partial X_i}\,dV_0$$

Here $W$ is defined per unit current volume (so $W\det(F) = W_0$ is the work density per unit reference volume $V_0$). The Layer 1A→1B kinematic contract is defined at the `GaussPointSnapshot` boundary $(F, \sigma / P, W)$ independent of `fieldcraft-fem`'s multiplicative logarithmic plasticity vs. WARP3D's unrotated Cauchy frame.

#### Thermal and Initial/Residual Strain Domain Term

To preserve domain path-independence in the presence of spatial thermal gradients or self-equilibrating initial weld residual stress fields, the volume integral includes explicit derivative terms for thermal strain $\varepsilon_{ij}^{\text{th}}$ and incompatible initial eigenstrain $\varepsilon_{ij}^0$:

$$\bar{J}_{\text{therm/init}} = \int_V \sigma_{ij}\left(\frac{\partial \varepsilon_{ij}^{\text{th}}}{\partial X_1} + \frac{\partial \varepsilon_{ij}^0}{\partial X_1}\right) q\,dV$$

where thermal strain is defined by temperature-dependent secant expansion $\varepsilon_{ij}^{\text{th}} = \alpha(T)(T - T_{\text{ref}})\delta_{ij}$.

#### Crack-Face Pressure / Traction Surface Term

When pressure acts directly on internal crack surfaces (e.g., internal fluid pressure inside a surface crack), the surface traction integral over loaded crack face $A_{\text{cf}}$ is appended:

$$\bar{J}_{\text{face}} = -\int_{A_{\text{cf}}} t_j \frac{\partial u_j}{\partial X_1} q\,dA$$

where $t_j$ is the surface traction vector on the crack face. For half-symmetry models with **crack-plane symmetry** ($X_2 = 0$), $\bar{J}$ is multiplied by a symmetry scale factor of $2.0$ (symmetry perpendicular to the crack front at $X_3 = 0$ halves both $\bar{J}$ and $A_q$, requiring no factor of $2.0$). Consistent with WARP3D 18.5.0, crack-face tractions and temperature increments on crack-face nodes must not be combined in a single unverified domain step.

### 2.2 Two-State Interaction Integral ($M$-Integral) for Mixed-Mode SIFs & $T$-Stress

Extraction of individual Stress Intensity Factors ($K_I, K_{II}, K_{III}$) and crack-front constraint ($T$-stress) uses two-state domain interaction integrals following Walters, Paulino & Dodds (ASCE JEM 2006) and WARP3D 18.5.0.

#### Superposition & Mechanical Interaction Integral Formulation

Actual finite element fields $(\sigma_{ij}, \varepsilon_{ij}, u_i)$ are superposed with analytical Williams linear-elastic asymptotic auxiliary fields $(\sigma_{ij}^{\text{aux}}, \varepsilon_{ij}^{\text{aux}}, u_i^{\text{aux}})$ for pure Mode I, II, III states or point-force $T$-stress states. To maintain exact parity with WARP3D 18.5.0, the interaction integral supports **mechanical loads only** (thermal and initial-strain gradient terms are omitted from $\bar{I}(s)$; thermal/residual $K_I$ is obtained from the domain $J$-integral in Section 2.1 per BM-04 and BM-05):

$$\bar{I}(s) = \int_V \left[\sigma_{ij}\frac{\partial u_j^{\text{aux}}}{\partial X_1} + \sigma_{ij}^{\text{aux}}\frac{\partial u_j}{\partial X_1} - \sigma_{jk}\varepsilon_{jk}^{\text{aux}}\delta_{1i}\right]\frac{\partial q}{\partial X_i}\,dV - \int_{A_{\text{cf}}} t_j\frac{\partial u_j^{\text{aux}}}{\partial X_1}q\,dA$$

$$I(s) = \frac{\bar{I}(s)}{A_q}$$

#### Mode Decomposition Relationships

$$K_I = \frac{E'}{2} I^{(\text{Mode I})}, \qquad K_{II} = \frac{E'}{2} I^{(\text{Mode II})}, \qquad K_{III} = \mu\, I^{(\text{Mode III})}$$

where shear modulus $\mu = E / [2(1 + \nu)]$, and effective modulus $E' = E / (1 - \nu^2)$ for plane strain conditions (interior crack front) or $E' = E$ for plane stress conditions (free-surface intersections). Elastic mode decomposition must satisfy the elastic domain $J$-integral identity:

$$J_{\text{elastic}} = \frac{K_I^2 + K_{II}^2}{E'} + \frac{K_{III}^2}{2\mu}$$

#### 3D $T$-Stress Extraction

Evaluating $\bar{I}(s)$ with the Walters, Paulino & Dodds (2006) / WARP3D `dielem_b.f` unit-point-force auxiliary field ($f = 1.0$ along $X_1$) yields the normal constraint stress $T_{11}$ and out-of-plane constraint stress $T_{33}$ along the crack front:

$$T_{11}(s) = \frac{E}{1 - \nu^2}\left[\frac{I^{(T)}}{f} + \nu\,\varepsilon_{33}(s)\right], \qquad T_{33} = E\,\varepsilon_{33} + \nu\,T_{11}$$

### 2.3 Elastic-Plastic Constitutive Equations (Layer 1A — `fieldcraft-fem` Reuse)

#### Incremental $J_2$ Mises Plasticity (Core Required Model)

- **Yield function:** $\Phi(\sigma, \bar{\varepsilon}^p) = \sigma_e - \sigma_y(\bar{\varepsilon}^p) = 0$, where von Mises equivalent stress is $\sigma_e = \sqrt{\frac{3}{2} s_{ij}s_{ij}}$ and deviatoric stress is $s_{ij} = \sigma_{ij} - \frac{1}{3}\sigma_{kk}\delta_{ij}$.
- **Associative flow & tangent:** $d\varepsilon_{ij}^p = d\lambda \frac{3}{2}\frac{s_{ij}}{\sigma_e}$, integrated via radial return with exact consistent elastoplastic tangent moduli $C^{\text{ep}} = \partial\Delta\sigma/\partial\Delta\varepsilon$ in `fieldcraft-fem/src/plasticity.rs` and `elastoplastic.rs`.
- **Hardening models:** Isotropic piecewise-linear true stress vs. true plastic strain tables with temperature-dependent $E(T), \nu(T), \sigma_y(T), \alpha(T)$ (standard for monotonic fracture assessments per Annex 9G §9G.3.10). `fieldcraft-fem` (`plasticity.rs`) also provides linear kinematic hardening (`PointState.back`, `Return.kinematic`), while nonlinear cyclic Armstrong-Frederick hardening (`mm05.f`) is excluded.

#### Deformation Plasticity — Ramberg-Osgood (Optional / Benchmark-Only Extension)

Ramberg-Osgood deformation plasticity (`src/mm02.f`) is deferred out of core Layer 1A as an optional benchmark-only extension (`C-10`):

$$\frac{\varepsilon}{\varepsilon_0} = \frac{\sigma}{\sigma_0} + \alpha_{\text{RO}}\left(\frac{\sigma}{\sigma_0}\right)^n$$

where $\sigma_0$ is the reference yield stress, $\varepsilon_0 = \sigma_0 / E$ is the reference elastic strain, $\alpha_{\text{RO}}$ is the yield-offset coefficient, and $n$ is the hardening exponent (mapped from API 579-1 Annex 2E §2E.3.3.1 $(H_{\text{RO}}, n_{\text{RO}})$ parameterization via $n = 1/n_{\text{RO}}$ and $\alpha_{\text{RO}} = (\sigma_0/H_{\text{RO}})^n / \varepsilon_0$). When enabled, it is solved at each Gauss point using scalar Newton-Raphson for $\sigma_e$ with consistent tangents per API 579-1 Annex 2E and WARP3D `src/mm02.f`.

#### Thermal & Initial Strain Increments

Mechanical strain increments isolate thermal expansion via $\Delta\varepsilon_{\text{mech}} = \Delta\varepsilon_{\text{total}} - \Delta\varepsilon_{\text{th}}$, where $\Delta\varepsilon_{\text{th}} = [\alpha_{n+1}(T_{n+1} - T_{\text{ref}}) - \alpha_n(T_n - T_{\text{ref}})]I$. Initial weld residual stresses $\sigma_{ij}^0$ are assigned at Step 0 to compute self-equilibrating residual forces prior to mechanical loading, and converged Gauss-point fields $(F, \sigma, W, \varepsilon^{\text{th}}, \varepsilon^0, u)$ are exported to Layer 1B via the read-only `GaussPointSnapshot` trait.

### 2.4 API 579-1 Part 9 Level 3 Assessment Methods (`crates/ffs_part9`)

#### Shared FAD Coordinates, Interaction Factor ($\Phi$), and $L_{r(\max)}^P$ Cut-Off

- **Primary Load Ratio (Abscissa):** $L_r^P = \sigma_{\text{ref}}^P / \sigma_{ys} = P_l / P_{ly}$ (using Annex 9C — API 579-1 reference stress solutions — Eqs. 9C.24–9C.25, or FEA-inferred reference stress in Method C).
- **Toughness Ratio (Ordinate):**
  $$K_r = \frac{K_I^P + \Phi\, K_I^{SR}}{K_{\text{mat}}} \quad (\text{Eqs. } 9.18 / 9\text{G}.7)$$
  where $K_I^P < 0 \Rightarrow K_I^P = 0$ and $K_I^{SR} < 0 \Rightarrow K_I^{SR} = 0$.
- **Plasticity Interaction Factor ($\Phi$, §9.4.3.2 Step 10):** Compute $a_{\text{eff}} = a + \frac{1}{6\pi}(K_I^{SR}/\sigma_{ys})^2$, $\Phi_0 = (a_{\text{eff}}/a)^{0.5}$, $K_J^{SR} = \Phi_0 K_I^{SR}$, $X = K_J^{SR} L_r^P / K_I^P$, interpolate $\xi(L_r^P, X)$ from API 579-1 Table 9.3, and set $\Phi = \Phi_0 \cdot \xi$.
- **Plastic Collapse Cut-Off ($L_{r(\max)}^P$, API 579-1 Figure 9.19):**

| Material Category | $L_{r(\max)}^P$ |
| :--- | :---: |
| Yield-point plateau ($n > 15$) or unknown hardening | $1.00$ |
| ASTM A508 steel | $1.15$ |
| Carbon-Manganese (C-Mn) steels | $1.25$ |
| Austenitic stainless steels | $1.80$ |
| Other materials (at assessment temperature, Annex 2E) | $\sigma_f / \sigma_{ys} = (\sigma_{ys} + \sigma_{uts}) / (2\sigma_{ys})$ |

where $\sigma_f$ is flow stress and $\sigma_{uts}$ is ultimate tensile strength.

#### Method A — Generic FAD (§9.4.4.1(a), cross-standard alias: BS 7910/R-6 Option 1)

$$K_r(L_r^P) = \left[1 - 0.14(L_r^P)^2\right]\left\{0.3 + 0.7\exp\left[-0.65(L_r^P)^6\right]\right\} \quad \text{for } L_r^P \le L_{r(\max)}^P \quad (\text{Eq. } 9.22)$$

For the special case $L_{r(\max)}^P = 1.0$: $K_r(L_r^P) = \left[1.0 - (L_r^P)^{2.5}\right]^{0.20}$ (Eq. 9.23).

#### Method B — Material-Specific FAD (§9.4.4.1(b), cross-standard alias: Option 2)

Constructed from the uniaxial true stress-strain curve ($\varepsilon_{\text{ref}}$ at true stress $\sigma_t = L_r^P \sigma_{ys}$) for base metal and weld metal only (not permitted for HAZ flaws):

$$K_r(L_r^P) = \left[\frac{E\,\varepsilon_{\text{ref}}}{L_r^P\,\sigma_{ys}} + \frac{(L_r^P)^3\,\sigma_{ys}}{2\,E\,\varepsilon_{\text{ref}}}\right]^{-1/2} \quad (0 < L_r^P \le L_{r(\max)}^P,\text{ Eq. } 9.19), \qquad K_r(0) = 1.0 \quad (\text{Eq. } 9.20)$$

#### Method C — Geometry- & Material-Specific $J$-Based FAD (Annex 9G §9G.4.2, cross-standard alias: Option 3)

Constructed per API 579-1 §9.4.4.1(c) and Annex 9G §9G.4.2 from a **single proportional primary-load-only** 3D EPFM FEA sweep (excluding secondary/residual loads):

1. Convert $J_{\text{ep}}(s)$ at each primary load step to $K_J(s) = \sqrt{J_{\text{ep}}(s)\,E'}$ (Eq. 9G.1).
2. Obtain linear-elastic $K_I^P$ from the initial linear-elastic slope of $K_J$ vs. $\sigma^P$ (or a single LEFM run).
3. Evaluate the Method C Failure Assessment Line (FAL):
   $$f_3(L_r^P) = \frac{K_I^P}{K_J} = \sqrt{\frac{J_e}{J_{\text{ep}}}} \quad \text{for } L_r^P \le L_{r(\max)}^P, \qquad f_3(L_r^P) = 0 \quad \text{for } L_r^P > L_{r(\max)}^P \quad (\text{Eq. } 9\text{G}.2)$$
4. Normalize the abscissa $L_r^P$ using $0.2\%$ offset yield strain (Eqs. 9G.3–9G.6):
   $$K_r(L_r = 1) = \left[1 + \frac{0.002\,E_y}{\sigma_{ys}} + \frac{1}{2}\left(1 + \frac{0.002\,E_y}{\sigma_{ys}}\right)^{-1}\right]^{-1/2} \quad (\text{Eq. } 9\text{G}.4)$$
   Interpolate $(\sigma^P)_{L_r=1}$ where FEA $K_r$ equals Eq. (9G.4), then set $F_{\text{ref}} = \sigma_{ys}/(\sigma^P)_{L_r=1}$ and $L_r^P = \sigma^P / (\sigma^P)_{L_r=1}$.

Assessment acceptance requires $K_r \le f_3(L_r^P)$, $L_r^P \le L_{r(\max)}^P$, and mandatory §9.4.4.2 uncertainty evaluation.

```text
       1.2 +-------------------------------------------------------+
           | *  Method C FAL: f_3(L_r^P) = sqrt(J_e / J_ep)        |
       1.0 |---+=======================\                           |
           |   |                        \   SAFE REGION            |
       0.8 |---|                         \                         |
 K_r       |   |                          \                        |
       0.6 |---|                           \                       |
           |   |                            \                      |
       0.4 |---|                             \   UNSAFE REGION     |
           |   |  (L_r^P, K_r) Assessment Pt  \                    |
       0.2 |---|        *                      \                   |
           |   |                                |                  |
       0.0 +---+---+---+---+---+---+---+---+----+---+---+---+---+--+
               0.0 0.2 0.4 0.6 0.8 1.0 1.2 1.4 L_r(max)^P
                                L_r^P
```

#### Direct $J$-Integral Driving Force Method (Annex 9G §9G.5)

Used for non-proportional or chronological load histories (weld residual stress $\rightarrow$ hydrotest $\rightarrow$ thermal/operating/upset cycles) without FAD stress classification:

1. Impose initial/residual stresses with crack faces constrained until Step-0 equilibrium is achieved, then release crack-face constraints.
2. Apply the chronological service load sequence and evaluate $J_{\text{ep}}$ at each step.
3. Verify fracture stability $K_J = \sqrt{J_{\text{ep}} E'} \le K_{\text{mat}}$ (with engineering safety margin) and perform a separate primary-load plastic collapse check per Annex 2C/2D.

#### Annex 9H Constraint Adjustments ($T$-Stress & Master Curve $\Delta T_0$)

Applies to surface-breaking flaws in carbon and low-alloy steels in the ductile-brittle transition region (uses $T$-stress only, not $Q$-parameter). From $T_\sigma = T_\sigma^P + T_\sigma^{SR}$ (or Layer 1B $T_{11}$):

$$\Delta T_0 = \begin{cases} T_\sigma / (10\text{ MPa}/^\circ\text{C}) & T_\sigma < 0 \\ 0 & T_\sigma \ge 0 \end{cases}, \qquad T_0^{CM} = T_0 + \Delta T_0 \quad (\text{Eqs. } 9\text{H}.8\text{–}9\text{H}.12)$$

Constraint-modified Master Curve toughness $K_{\text{mat}}(P_f, L)$ is evaluated at $T_0^{CM}$ per Eqs. (9H.13–9H.17).

#### Staged Phase 5 Extensions

- **Method D — Ductile Tearing Instability (§9.4.4.1(d), Annex 9F §9F.4.13):** Evaluates power-law tearing resistance $J_R = J_{1\text{mm}}(\Delta a)^m$ (Eq. 9F.130) along crack-extension increments $(a_i + \sum\Delta a_j)$ on a Method A, B, or C FAD; instability occurs at tangency between the assessment locus and the FAD curve.
- **Non-Annex-9H $J$-$Q$ Triaxiality Module:** Separate from Annex 9H; computes $Q = (\sigma_{\theta\theta} - \sigma_{\theta\theta}^{\text{SSY}}) / \sigma_0$ at $r = 2J/\sigma_0, \theta = 0$ for `DOC-06` BM-06 / NUREG/CR-6317 validation.

## 3. Layer 1A Reuse Map & WARP3D Fracture Porting Map

### 3.1 Layer 1A Reused `fieldcraft-WARP3D` Subsystems & 3 Surgical Patches

| Subsystem | WARP3D Reference | `fieldcraft-WARP3D` Target (`develop`, `57f8b98`) | Disposition |
| :--- | :--- | :--- | :--- |
| **Hex8 / Hex20 Elements & Quadrature** | `src/dptstf.f`, `src/tanstf.f` | `crates/fem/src/shape.rs`, `quadrature.rs` | Reuse as-is |
| **Volumetric Locking Mitigation** | WARP3D B-bar formulation | `crates/fem/src/hybrid.rs` (mixed pressure-displacement), `finite.rs` | Reuse as-is |
| **Small- & Finite-Strain $J_2$ Plasticity** | `src/rknstr.f`, `src/mm01.f`, `src/gptns1.f` | `crates/fem/src/plasticity.rs`, `elastoplastic.rs`, `finite.rs`, `crates/model/src/materials.rs` | Reuse as-is |
| **Thermal Strain & Surface Tractions** | `src/gatemps.f`, `gp_temp_eps.f`, `elem_load_b/c.f` | `crates/fem/src/element.rs`, `face.rs`, `crates/solver/src/system.rs` | Reuse as-is |
| **Sparse Direct Solver & Newton-Raphson** | `src/drive_assemble_solve.f`, `cvtest.f`, `chk_stp_reduce.f` | `crates/solver/src/cholesky.rs`, `ldlt.rs`, `nonlinear.rs` | Reuse as-is |
| **Patch 1: Stress-Work Density $W$** | `src/rstgp1.f` (`internal_energy`, `plastic_work`) | `crates/fem/src/plasticity.rs` (`PointState`), `elastoplastic.rs` | Surgical patch |
| **Patch 2: Step-0 Nonlinear Initial Stress** | `src/inicon.f` | `crates/fem/src/element.rs`, `crates/solver/src/system.rs`, `nonlinear.rs` | Surgical patch |
| **Patch 3: Read-Only Snapshot Trait** | N/A | `crates/fem` (`GaussPointSnapshot`: `F`, `sigma`, `W`, `eps_th`, `eps_0`, `u`) | Surgical patch |
| **Ramberg-Osgood (`mm02.f`)** | `src/mm02.f` | None | Deferred (optional benchmark-only) |

### 3.2 Layer 1B Stateless Fracture Engine (`crates/fracture_engine`) Porting Map

`crates/fracture_engine` is a stateless post-processor consuming immutable `GaussPointSnapshot` slices from Layer 1A (eliminating WARP3D's mutable `mod_jintegral.f` global state). In the table below, `geonl` denotes geometric nonlinearity (finite-strain kinematics).

| WARP3D Source File | Algorithmic Role | Target `fracture_engine` Module |
| :--- | :--- | :--- |
| `src/mod_jintegral.f` | Immutable domain configuration, ring sets, `q`-values, `geonl` flag, front area | `fracture_engine::config` & `snapshot` |
| `src/didriv.f` | Master domain $J$ driver, domain validation, crack-face element detection, proportionality check | `fracture_engine::driver` |
| `src/distup.f` | Crack-front node sequence initialization and tip path ordering | `fracture_engine::front` |
| `src/diexp4.f` | Topological node-ring expansion (`ring = 1..N`) and scalar $q$-field construction | `fracture_engine::q_field` |
| `src/difrar.f` | Integrated virtual extension segment area $A_q = \int q(s)\,ds$ along 1D parabolic front | `fracture_engine::front_area` |
| `src/dimrot.f` | Local orthonormal crack-front triad $(X_1, X_2, X_3)$ and coordinate/displacement transforms | `fracture_engine::frame` |
| `src/di1dsf.f` | Nodal extrapolation of stress, strain, $W$, $\varepsilon^{\text{th}}$, $\varepsilon^0$; $\varepsilon_{33}$ & curved-front spline fit | `fracture_engine::extrapolation` |
| `src/dielem_a.f` | Gauss-point evaluation of $\bar{J}_{\text{mech}}$, $\bar{J}_{\text{therm/init}}$, rotation tensor $Q$, $\partial u_i/\partial X_j$ | `fracture_engine::integrand` |
| `src/dielem_b.f` | Polar $(r, \theta)$ projection and Williams Mode I/II/III & unit-point-force $T$-stress auxiliary fields | `fracture_engine::aux_fields` |
| `src/dielem_c.f` | Crack-face traction surface integral $\bar{J}_{\text{face}} = -\int t_j(\partial u_j/\partial X_1)q\,dA$ (`L603` node ordering) | `fracture_engine::face_tractions` |
| `src/dicmj.f` | Ring summation, crack-plane symmetry scaling, $A_q$ normalization, extraction of $J, K_I, K_{II}, K_{III}, T_{11}, T_{33}$ | `fracture_engine::assemble` |
| `verification/run_J_tests.py` | Reference parity test orchestrator comparing computed $J$, SIFs, and $T$-stress against WARP3D outputs | `test/warp3d_golden_benchmarks` |

## 4. Explicit Out-of-Scope WARP3D Modules (Do Not Port)

The following modules in `ExMonsterJoker/warp3d` are excluded from the porting scope:

| Excluded Module / Source File | Mathematical / Functional Description | Justification for Exclusion |
| :--- | :--- | :--- |
| `src/mm10_a.f`, `mm10_b.f`, `mm10_c.f`, `src/mod_crystals.f` | Single-crystal and polycrystalline plastic slip formulations (`mm10`). | Microstructural crystal plasticity is outside structural FFS Part 9 scope. |
| `src/mm03.f` | Gurson-Tvergaard-Needleman (GTN) dilatant void growth model. | Void growth damage models are not used in API 579 Level 3 FAD evaluation. |
| `src/mm04.f` | Hydrogen-assisted cavitation and void nucleation models. | Specialized environmental degradation kinetics beyond Part 9 baseline. |
| `src/mm06.f` | Norton-Bailey power-law high-temperature creep model. | High-temperature creep crack growth falls under API 579 Part 10. |
| `src/mm05.f` | Cyclic Armstrong-Frederick nonlinear kinematic hardening plasticity. | Primary FAD assessment relies on monotonic constitutive response; cyclic model omitted. |
| `src/cohes_elem.f`, `src/reopen.f` | Interface cohesive zone formulations (CZM) and traction-separation laws. | Stationary crack-front $J$-integral and FAD evaluation assume sharp continuum crack fronts. |
| `src/chkcrack.f`, `chkcrack_ctoa.f`, `chkcrack_smcs.f`, `src/incrack.f` | Dynamic node release, CTOA, and SMCS crack growth. | API 579 Level 3 tearing stability checks compare driving force against material $J$-$R$ curves statically. |
| `old_code/*`, `patwarp/*` | Legacy Patran neutral file translators and MPI message-passing code. | Model I/O uses `fieldcraft-model` and `serde_json`, and the single-node shared-memory solver scope omits distributed MPI. |

## 5. Proposed Rust Crate Architecture & Phased Porting Roadmap

### Proposed Crate Workspace Structural Layout

`ExMonsterJoker/Fracture-Mechanics-in-Rust` will transition from its current single-package `Cargo.toml` to a two-crate workspace depending on `fieldcraft-WARP3D` (`crates/fem`, `crates/solver`, `crates/model`) and `serde` / `serde_json`, keeping the repository's existing `test/` integration directory. Consistent with `AGENTS.md` §3, this specification fixes the crate boundaries, the 3 `fieldcraft-WARP3D` patch targets, and the `GaussPointSnapshot` field contract `(F, sigma, W, eps_th, eps_0, u)`, while exact `.rs` file paths and Rust API signatures are authored in per-module `/plan` documents before implementation.

```text
Fracture-Mechanics-in-Rust/
├── Cargo.toml                  # Workspace manifest (depends on ../fieldcraft-WARP3D/crates/{fem,solver,model}, serde, serde_json)
├── crates/
│   ├── fracture_engine/        # Layer 1B: Stateless 3D Domain J & Mechanical Interaction Integrals
│   │   └── src/
│   │       ├── snapshot/       # Immutable Layer 1A GaussPointSnapshot adapter & domain config
│   │       ├── domain/         # q-field expansion, A_q area, J_mech, J_therm/init, J_face, ring summation
│   │       ├── interaction/    # Williams auxiliary fields, Mode I/II/III SIFs, unit-force T-stress
│   │       └── frame/          # Local orthonormal crack-front triad & curved-front spline fit
│   └── ffs_part9/              # Layer 2: API 579-1 Part 9 Level 3 Assessment Engine
│       └── src/
│           ├── fad/            # Method A (Eq. 9.22), Method B (Eq. 9.19), Method C (Annex 9G §9G.4), Phi (Table 9.3)
│           ├── direct/         # Annex 9G §9G.5 Direct Driving Force + collapse check
│           ├── constraint/     # Annex 9H T-stress / Delta-T_0 Master Curve adjustments
│           ├── stability/      # Staged Phase 5: Method D (J-R ductile tearing) & non-Annex-9H J-Q
│           └── audit/          # Structured JSON audit log serialization (serde_json)
└── test/                       # layer1a_reuse_gate.rs + WARP3D & API 579-2 benchmark suites
```

### Phased Porting Roadmap

```text
+-----------------------------------------------------------------------------------+
| PHASE 0: Layer 1A Reuse Gate & 3 Surgical Patches (fieldcraft-WARP3D)             |
| - Pass BM-00a..BM-00f in test/layer1a_reuse_gate.rs                               |
| - Patch PointState W, Step-0 nonlinear initial_stress, GaussPointSnapshot trait   |
| - Exit: cargo test --test layer1a_reuse_gate --message-format=short               |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
| PHASE 1: Stateless Linear-Elastic Domain J (crates/fracture_engine)               |
| - q-field expansion (diexp4.f), A_q area (difrar.f), crack-front frame (dimrot.f) |
| - Mechanical J_mech calculation (dielem_a.f, dicmj.f) from GaussPointSnapshot     |
| - Exit: cargo test -p fracture_engine --lib + BM-01 (< 0.5% vs. WARP3D)           |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
| PHASE 2: Crack-Face Pressure & Mechanical Interaction Integrals                   |
| - Crack-face pressure surface tractions J_face (dielem_c.f)                       |
| - Williams auxiliary fields, Mode I/II/III SIFs, T_11/T_33 (dielem_b.f, di1dsf.f) |
| - Exit: cargo test -p fracture_engine --lib + BM-02, BM-03                        |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
| PHASE 3: Elastic-Plastic, Thermal & Weld Residual Domain J                        |
| - Thermal strain & Step-0 initial-stress domain gradient terms J_therm/J_init     |
| - Finite-strain & J2 EPFM J_ep extraction using patched W in GaussPointSnapshot   |
| - Exit: cargo test -p fracture_engine --lib + BM-04, BM-05, small/finite-strain J |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
| PHASE 4: Core API 579-1 Part 9 Level 3 Engine (crates/ffs_part9)                  |
| - Method A, Method B, Method C (Eq. 9G.4, Phi Table 9.3, Fig. 9.19 L_r^max)       |
| - Annex 9G §9G.5 Direct Driving Force, Annex 9H T-stress / Delta-T_0, JSON audit  |
| - Exit: cargo test -p ffs_part9 --lib + API 579-2 Examples 9.11 & 9.12            |
+-----------------------------------------------------------------------------------+
                                          |
                                          v
+-----------------------------------------------------------------------------------+
| PHASE 5: Staged Layer 2 Extensions & Optional Benchmark Features                  |
| - Method D (ductile tearing J-R tangency) & non-Annex-9H J-Q triaxiality module   |
| - Optional Ramberg-Osgood (mm02.f) feature flag for EPRI deformation benchmarks   |
| - Exit: cargo test -p ffs_part9 --lib + BM-06 (EPRI NP-1931 & NUREG/CR-6317)      |
+-----------------------------------------------------------------------------------+
```

## 6. Software Verification & Acceptance Criteria

To pass software verification for the API 579-1 Part 9 Level 3 implementation, the Rust crates must satisfy the following quantitative criteria.

### 6.1 Domain Path Independence

Pointwise values of $J, K_I, K_{II}, K_{III}$, and $T_{11}$ across outer domain rings `2..N` ($N \ge 5$) must satisfy:

$$\frac{\max_{r \in [2, N]} V_r - \min_{r \in [2, N]} V_r}{\text{mean}_{r \in [2, N]} V_r} < 1.0\%$$

Ring 1 (the immediate crack-tip element ring) is excluded due to crack-tip strain singularity gradients.

### 6.2 Benchmark Parity & Test Plan

Outputs must match `ExMonsterJoker/warp3d` (`master`, commit `25eaddd`) across `verification/run_J_tests.py` (evaluated pointwise at every crack-front node/station) and satisfy `Docs/benchmark_verification_plan_doc06.md` (`BM-00a`..`BM-00f`, `BM-01`..`BM-06`) and API 579-2 Examples 9.11 & 9.12:

- **Linear-Elastic Benchmarks (`BM-01`..`BM-03`):** Pointwise $J(s), K_I(s), K_{II}(s), K_{III}(s)$, and $T_{11}(s)$ within $0.5\%$ of WARP3D.
- **Elastic-Plastic Benchmarks (`BM-06`):** Non-linear $J_{\text{ep}}$ and Method C FAD curves within $1.5\%$ of WARP3D, segmented into **small-strain** for focused collapsed-wedge tip meshes (Annex 9G §9G.3.5(b)) and **finite-strain** for finite-root-radius tip meshes (§9G.3.6).
- **Thermal & Weld Residual Benchmarks (`BM-04`, `BM-05`):** Domain $J$ with thermal gradients and Step-0 initial weld residual stresses within $1.5\%$ of WARP3D (thermal and crack-face traction cases verified separately).
- **Part 9 Assessment Engine (`crates/ffs_part9`):** Verified against API 579-2 Examples 9.11 and 9.12, plus mandatory edge-case unit tests covering negative $K_I^P / K_I^{SR}$ clamping to $0.0$, $L_r^P = 0.0$ handling in Eqs. (9.19)–(9.20), $L_r^P > L_{r(\max)}^P$ cut-off enforcement, error handling when fewer than 2 contour rings exist, rejection of thermal loads in the mechanical-only interaction integral, and explicit Newton-Raphson cutback failure reporting.

### 6.3 Energy Consistency Cross-Check

For linear-elastic benchmark runs, the elastic domain $J$-integral must match the energy release rate derived from interaction integral mode decomposition within $0.5\%$:

$$\frac{\left| J_{\text{domain}} - \left( \frac{K_I^2 + K_{II}^2}{E'} + \frac{K_{III}^2}{2\mu} \right) \right|}{J_{\text{domain}}} < 0.005$$

where $\mu = E / [2(1 + \nu)]$, and $E' = E / (1 - \nu^2)$ for plane strain (interior crack front) or $E' = E$ for plane stress (free-surface intersections).

### 6.4 Determinism & Audit Traceability

- **IEEE 754 Determinism:** Layer 1A/1B must produce bit-identical `f64` results across repeated runs on the same architecture (via `fieldcraft-WARP3D`'s `libm` math and fixed-order parallel reductions) and agree within $< 10^{-10}$ relative tolerance across `x86_64` and `ARM64`. Layer 2 (`crates/ffs_part9`) algebraic FAD and constraint evaluations must execute with strict non-FMA IEEE 754 arithmetic for cross-architecture bit-identity.
- **JSON Audit Trail Generation:** `crates/ffs_part9` must emit a single structured JSON audit log (`serde_json`) documenting:
  1. Input material curves, $L_{r(\max)}^P$ category, and geometric flaw parameters.
  2. Converged FEA load-step histories ($J_e, J_{\text{ep}}$, Method C normalizing stress $(\sigma^P)_{L_r=1}$, and §9G.5 limit load $P_L$ when applicable).
  3. Computed assessment point trajectories $(L_r^P, K_r, \Phi)$.
  4. Explicit Method C FAD coordinates for assessment traceability.
