# API 579-1 / ASME FFS-1 Part 9 — Level 3 Crack-Like Flaw Assessment Reference

**Primary Standards & Technical Basis**
- **API 579-1 / ASME FFS-1 (2021 Edition)** — Part 9 (Assessment of Crack-Like Flaws), Annex 2E (Material Properties for Stress Analysis), Annex 9D (Residual Stresses), Annex 9E (Crack Opening Areas), Annex 9F (Material Properties for Crack-Like Flaws), Annex 9G (Computational FEA Fracture Mechanics), Annex 9H (Constraint Effects), Annex 9I (Alternative Mode I SIF), Annex 9J (MAT via Part 9 FAD).
- **API 579-2 / ASME FFS-2 (2nd Edition)** — Fitness-For-Service Example Problem Manual (Examples 9.11 & 9.12).
- **API Technical Report 579-A (2025)** — FEA-Based Level 2 Reference Stress & New Level 3 Elastic-Plastic $J$-Integral Method.
- **API Technical Report 579-B (1st Edition, 2026)** — Updated Embedded Elliptical Crack SIF (`KPECE2`) FEA Guidelines.
- **WARP3D 18.5.0 User Manual** — 3D Domain Integral, Interaction Integral, and Initial-State Framework Mapping.

---

## 1. Scope, Applicability, and Method Overview

### 1.1 When a Level 3 Assessment Is Required (§9.2.3, §9.4.1)

A Part 9 Level 3 Assessment provides the best estimate of structural integrity for pressurized components (vessels, piping, tanks) operating below the creep regime (see Part 10 for creep) and is used when Level 1 or Level 2 methods do not apply or yield overly conservative results. Level 3 is specifically required or indicated when:

1. **Complex Geometry or Loading**: Advanced stress analysis (e.g., 3D FEA) is needed to resolve the stress state at the flaw (nozzles, tees, structural discontinuities, complex thermal/mechanical loads).
2. **Active or Potential Subcritical Crack Growth**: Cyclic loading (fatigue) or environmental mechanisms (SCC, hydrogen-assisted cracking, corrosion fatigue) require a remaining-life assessment (§9.5) or on-stream monitoring (§9.7).
3. **High Gradients or Material Mismatch**: Steep primary/secondary stress gradients, toughness gradients, or yield/tensile strength mismatch between weld metal, HAZ, and base metal.
4. **Shock Chilling or Brittle Fracture Beyond Level 1/2**: Per Part 3 (§3.4.4.1), equipment subject to shock chilling or active cracking mechanisms requires a Level 3 fracture mechanics evaluation.

### 1.2 Summary of Level 3 Assessment Methods

| Method | Code Reference | FAD / Criterion Basis | Primary Use Case | Key Limitations |
| :--- | :--- | :--- | :--- | :--- |
| **Method A** | §9.4.4.1(a) | Generic Level 2 FAD (Fig. 9.19, Eq. 9.22) | Level 3 uncertainty (PSFs/probabilistic), subcritical growth, or FEA uncracked stresses with standard FAD | Uses generic hardening curve; conservative for high-hardening or complex plastic collapse |
| **Method B** | §9.4.4.1(b) | Material-specific FAD from uniaxial true $\sigma$–$\varepsilon$ curve (Eq. 9.19) | Base metal or weld metal with measured/known stress-strain curve (including yield plateau) | **Not permitted for HAZ flaws**; requires accurate material stress-strain curve |
| **Method C** | §9.4.4.1(c), Annex 9G §9G.4 | Geometry-, loading-, and material-specific FAD from 3D EPFM FEA ($J$-integral) | Complex components, non-standard geometries, high-accuracy plastic collapse & driving force | Requires primary/secondary stress separation & proportional primary loading |
| **Method D** | §9.4.4.1(d), Annex 9F §9F.4.13 | Ductile tearing analysis ($J$-$R$ curve plotted on Method A, B, or C FAD) | Upper-shelf ferritic steels & austenitic stainless steels exhibiting stable ductile tearing | Only for materials with verified stable ductile tearing; dynamic $J$-$R$ needed for dynamic loads |
| **Method E** | §9.4.4.1(e) | Recognized external procedures: **BS 7910** or **EDF Energy R-6** | Cross-code verification or specialized assessment options covered by BS 7910 / R-6 | Must satisfy all native limitations of BS 7910 or R-6 (note: assessment levels differ per §9.4.1.2) |
| **Direct Driving Force** | Annex 9G §9G.5 | Direct EPFM FEA comparison: $K_J \le K_{\text{mat}}$ + separate plastic collapse check | Non-proportional loading, cyclic ratcheting, weld residual stress history without stress classification | No built-in safety margin; requires separate primary-load plastic collapse analysis (Annex 2C/2D) |
| **Tabulated EPFM $J$-Method** | API TR 579-A (2025) §6.2 | Parametric 2-term FEA $J$-integral ($H$, $\beta$ lookup tables, Eq. 20) | Rapid Level 3 $J$-integral evaluation for plates, cylinders, spheres & weld mismatch without bespoke FEA | Tabulated only at $\phi = 0^\circ$ and $90^\circ$ for surface cracks; Annex 9I averaging does not apply |

---

## 2. Core FAD Mechanics & Level 2 Baseline Shared by Level 3 (§9.4.3.2)

Methods A, B, C, and D build upon the Level 2 FAD coordinate definitions.

### 2.1 Assessment Coordinates ($L_r^P$ and $K_r$)

- **Load Ratio (Abscissa)** — based strictly on **primary stresses**:
  $$L_r^P = \frac{\sigma_{\text{ref}}^P}{\sigma_{ys}} = \frac{P_l}{P_{ly}} \quad \text{(Eq. 9C.24–9C.25)}$$
- **Toughness Ratio (Ordinate)**:
  $$K_r = \frac{K_I^P + \Phi K_I^{SR}}{K_{\text{mat}}} \quad \text{(Eq. 9.18 / 9G.7)}$$
  - If $K_I^P < 0$, set $K_I^P = 0$. If $K_I^{SR} < 0$, set $K_I^{SR} = 0$.
  - For surface cracks, evaluate at least at the deepest point ($\phi = 90^\circ$) and surface points ($\phi = 0^\circ$), and intermediate angles (e.g., $45^\circ$) where gradients exist.

### 2.2 Generic FAD Envelope (Figure 9.19) & Plastic Collapse Cut-Off ($L_{r(\max)}^P$)

- **Standard Generic FAD Curve** (used in Level 2 and Level 3 Method A):
  $$K_r = \left[1 - 0.14\left(L_r^P\right)^2\right]\left\{0.3 + 0.7\exp\left[-0.65\left(L_r^P\right)^6\right]\right\} \quad \text{for } L_r^P \le L_{r(\max)}^P \quad \text{(Eq. 9.22)}$$
- **Special Case for $L_{r(\max)}^P = 1.0$**:
  $$K_r = \left[1.0 - \left(L_r^P\right)^{2.5}\right]^{0.20} \quad \text{(Eq. 9.23)}$$

| Material Category | $L_{r(\max)}^P$ Cut-Off (Figure 9.19) |
| :--- | :--- |
| Materials with a yield point plateau (strain hardening exponent $n > 15$) | $1.00$ |
| Unknown strain hardening characteristics | $1.00$ |
| ASTM A508 steel | $1.15$ |
| Carbon-Manganese (C-Mn) steels | $1.25$ |
| Austenitic stainless steels | $1.80$ |
| Other materials (evaluated at assessment temperature, Annex 2E) | $\sigma_f / \sigma_{ys}$ |

*Note*: Per Annex 9C (§9C.2.5.2(b)), $L_{r(\max)}^P$ may be increased for redundant structures if analysis confirms local ligament plasticity is contained until global collapse, while verifying cleavage fracture is not induced in ferritic steels.

### 2.3 Plasticity Interaction Factor ($\Phi$) for Secondary & Residual Stresses (§9.4.3.2 STEP 10)

Compute $\Phi$ separately for flaw depth $a$ and half-length $c$ (through-wall flaws use $c$ only):

1. **Effective crack size** (plane strain, Eq. 9.13):
   $$a_{\text{eff}} = a + \frac{1}{6\pi}\left(\frac{K_I^{SR}}{\sigma_{ys}}\right)^2$$
2. **Baseline factor $\Phi_0$**:
   $$\Phi_0 = \left(\frac{a_{\text{eff}}}{a}\right)^{0.5}$$
3. **Plasticity-corrected secondary/residual SIF**:
   $$K_J^{SR} = \Phi_0 K_I^{SR}$$
4. **Interaction parameter $X$**:
   $$X = K_J^{SR}\frac{L_r^P}{K_I^P}$$
5. **Lookup $\xi(L_r^P, X)$** from **Table 9.3** (bilinear interpolation) and compute:
   $$\Phi = \Phi_0 \cdot \xi$$

#### Condensed Reference — Table 9.3 ($\xi$ as a Function of $L_r^P$ and $X$)

| $L_r^P$ | $X=0$ | $X=0.1$ | $X=0.3$ | $X=0.5$ | $X=1.0$ | $X=2.0$ | $X=3.0$ | $X=4.0$ | $X \ge 5.0$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **0.0** | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| **0.1** | 1.000 | 1.007 | 1.015 | 1.024 | 1.050 | 1.084 | 1.097 | 1.108 | 1.122 |
| **0.2** | 1.000 | 1.018 | 1.033 | 1.041 | 1.066 | 1.110 | 1.128 | 1.144 | 1.166 |
| **0.4** | 1.000 | 1.059 | 1.071 | 1.071 | 1.099 | 1.157 | 1.184 | 1.209 | 1.248 |
| **0.6** | 1.000 | 1.131 | 1.129 | 1.129 | 1.161 | 1.218 | 1.248 | 1.284 | 1.337 |
| **0.8** | 1.000 | 1.210 | 1.200 | 1.196 | 1.210 | 1.241 | 1.267 | 1.316 | 1.355 |
| **0.9** | 1.000 | 1.206 | 1.191 | 1.180 | 1.178 | 1.190 | 1.218 | 1.259 | 1.272 |
| **1.0** | 1.000 | 1.123 | 1.102 | 1.087 | 1.070 | 1.069 | 1.098 | 1.104 | 1.073 |
| **1.1** | 1.000 | 0.941 | 0.921 | 0.905 | 0.884 | 0.882 | 0.879 | 0.842 | 0.801 |
| **1.2** | 1.000 | 0.703 | 0.688 | 0.677 | 0.661 | 0.649 | 0.613 | 0.583 | 0.561 |
| **1.4** | 1.000 | 0.374 | 0.371 | 0.368 | 0.363 | 0.359 | 0.357 | 0.354 | 0.351 |
| **1.6** | 1.000 | 0.319 | 0.318 | 0.317 | 0.317 | 0.320 | 0.320 | 0.322 | 0.319 |
| **1.8** | 1.000 | 0.296 | 0.295 | 0.294 | 0.294 | 0.296 | 0.295 | 0.295 | 0.292 |
| **$\ge 2.0$** | 1.000 | 0.268 | 0.267 | 0.266 | 0.266 | 0.266 | 0.262 | 0.256 | 0.266 |

*(Full Table 9.3 includes finer grid rows at $L_r^P = 0.01\text{–}0.18$ and columns at $X = 0.02\text{–}0.08, 0.2, 0.4, 1.5, 2.5, 3.5, 4.5$.)*

---

## 3. Level 3 Assessment Methods (Methods A–E, §9.4.4.1)

### 3.1 Method A — Generic FAD (§9.4.4.1(a))
- Uses the Level 2 procedure (§9.4.3.2) and the generic FAD curve (Fig. 9.19, Eq. 9.22).
- Distinguished from Level 2 by incorporating Level 3 stress analysis (e.g., FEA uncracked stresses), subcritical crack growth (§9.5), and mandatory uncertainty evaluation (§9.4.4.2: sensitivity analysis, PSFs, or probabilistic analysis).

### 3.2 Method B — Material-Specific FAD (§9.4.4.1(b))
Suitable for **base metal and weld metal only** (must **not** be used for flaws in the HAZ):

1. **STEP 1 — Engineering Stress-Strain Data**: Obtain uniaxial data at the assessment temperature ($0.2\%$ offset $\sigma_{ys}$, $\sigma_{uts}$, $E$). Accurately sample the curve at $\sigma_{\text{eng}}/\sigma_{ys} = 0.7, 0.8, 0.98, 1.0, 1.02, 1.1, 1.2$, and in intervals of $0.1$ up to $\sigma_{uts}$.
2. **STEP 2 — True Stress-Strain Conversion**: Convert to true stress-strain per Annex 2E (§2E.3.3.1, Eqs. 2E.37–2E.38).
3. **STEP 3 — Construct Material-Specific FAD**:
   $$K_r(L_r^P) = \left[\frac{E\,\varepsilon_{\text{ref}}}{L_r^P\,\sigma_{ys}} + \frac{(L_r^P)^3\,\sigma_{ys}}{2\,E\,\varepsilon_{\text{ref}}}\right]^{-1/2} \quad \text{for } 0.0 < L_r^P \le L_{r(\max)}^P \quad \text{(Eq. 9.19)}$$
   $$K_r(L_r^P) = 1.0 \quad \text{for } L_r^P = 0.0 \quad \text{(Eq. 9.20)}$$
   where $\varepsilon_{\text{ref}}$ is the true strain on the uniaxial true stress-strain curve at true stress $\sigma_t = L_r^P \sigma_{ys}$.
4. **STEP 4 — Plasticity Interaction Factor ($\Phi$)**: Determine using Level 2 (§9.4.3.2 STEP 10) or Annex 9A Ref. [39].
5. **STEP 5 — Complete Assessment**: Follow Level 2 STEP 12 using the Method B FAD envelope.

### 3.3 Method C — Geometry- & Material-Specific $J$-Based FAD (Annex 9G §9G.4.2)

Constructs a bespoke FAD curve for the exact component geometry, flaw shape, material stress-strain curve, and primary loading using elastic-plastic FEA:

1. **STEP 1 — Stress Classification**: Categorize all loads as primary, secondary, or residual. *(Rule of thumb: If the load can cause overload/rupture/buckling or does not relax under local net-section yielding—such as long-range piping thermal expansion—classify it as **primary**. When in doubt, treat as primary.)*
2. **STEP 2 — Build EPFM FEA Model**: Model the cracked component per §9G.3 with **primary loads only**.
3. **STEP 3 — Incremental Loading**: Increase primary load(s) monotonically and proportionally (e.g., constant $\sigma_m^P / \sigma_b^P$ ratio) and compute the $J$-integral at each load step along the crack front.
4. **STEP 4 — Convert $J$ to $K_J$** (plane strain, Eq. 9G.1):
   $$K_J = \sqrt{\frac{J\,E_y}{1 - \nu^2}}$$
5. **STEP 5 — Linear Elastic $K_I^P$**: Obtain $K_I^P$ versus applied primary stress from the initial linear-elastic slope of $K_J$ vs. $\sigma^P$ or from a separate linear-elastic FEA run.
6. **STEP 6 — Compute FAD Ordinate ($K_r$)** at each load step (Eq. 9G.2):
   $$K_r = \frac{K_I^P}{K_J}$$
7. **STEP 7 — Normalize Abscissa ($L_r$)** (Eqs. 9G.3–9G.6):
   - Compute $K_r$ at $L_r = 1.0$ (using $0.2\%$ offset yield strain):
     $$K_r(L_r = 1) = \left[1 + \frac{0.002\,E_y}{\sigma_{ys}} + \frac{1}{2}\left(1 + \frac{0.002\,E_y}{\sigma_{ys}}\right)^{-1}\right]^{-1/2} \quad \text{(Eq. 9G.4)}$$
   - Interpolate the applied primary stress $(\sigma^P)_{L_r=1}$ (or load $P_{L_r=1}$) where the FEA $K_r$ equals Eq. (9G.4).
   - Compute the FEA-inferred reference stress geometry factor and load ratio at all steps:
     $$F_{\text{ref}} = \frac{\sigma_{ys}}{(\sigma^P)_{L_r=1}}, \qquad \sigma_{\text{ref}} = F_{\text{ref}}\,\sigma^P, \qquad L_r = \frac{\sigma_{\text{ref}}}{\sigma_{ys}} = \frac{\sigma^P}{(\sigma^P)_{L_r=1}} \quad \text{(Eqs. 9G.3, 9G.5, 9G.6)}$$
   - *Benchmark Note (API 579-2 Example 9.11, Table E9.11-2)*: For $E_y = 195{,}000\text{ MPa}$ and $\sigma_{ys} = 205\text{ MPa}$, Eq. (9G.4) yields $K_r(L_r=1) = 0.5703$, locating $L_r = 1$ at $P = 8.477\text{ MPa}$ ($70.64\%$ of max load), from which all $L_r$ values scale linearly with $P$.
8. **STEP 8 — Plot Method C FAD**: Plot $K_r$ vs. $L_r$ truncated at $L_{r(\max)}^P$ from Fig. 9.19.
9. **STEPS 9–10 — Operating Primary Coordinates**: Evaluate $L_r$ and $K_I^P$ at the operating load.
10. **STEP 11 — Secondary/Residual SIF ($K_I^{SR}$)**: Compute $K_I^{SR}$ using a linear-elastic FEA model (with elastic quarter-point tip elements per §9G.3.5(a)) if the secondary/residual through-wall stress distribution differs from the primary stress distribution.
11. **STEPS 12–14 — Compute $\Phi$, $K_r$, and Plot**: Compute $\Phi$ (Level 2 STEP 10), evaluate $K_r = (K_I^P + \Phi K_I^{SR})/K_{\text{mat}}$ (Eq. 9G.7), and plot $(L_r, K_r)$ on the STEP 8 FAD.
12. **STEP 15 — Uncertainty & Evaluation**: Apply PSFs (to flaw size in FEA and/or loads/toughness in Steps 9 & 13), Monte Carlo probabilistic sampling, or deterministic best-estimate evaluation (e.g., burst-test prediction).

### 3.4 Method D — Ductile Tearing Instability Analysis (§9.4.4.1(d))

Applicable **only** to materials exhibiting stable ductile tearing (e.g., ferritic steels on the upper shelf, austenitic stainless steels).

1. **STEP 1 — Obtain $J$-$R$ Curve**: Measure per ASTM E1820 at assessment temperature (use dynamic $J$-$R$ for dynamic loads) or estimate per Annex 9F §9F.4.13.
2. **STEP 2 — Select Base FAD**: Construct a FAD using Method A, B, or C.
3. **STEP 3 — Generate Crack-Extension Locus**: Increment crack depth $a = a_i + \sum \Delta a_j$ (and apply $\Delta a_j$ to flaw half-length $c$ for surface/embedded flaws). At each increment $a_{JR} = \sum \Delta a_j$, read $J_R(a_{JR})$, convert to $K_{\text{mat}}(a_{JR})$ via Eq. (9F.36), and compute $(L_r^P, K_r)$.
4. **STEP 4 — Stability & Tangency Evaluation (Figure 9.20)**:
   - **All points inside FAD**: No unstable crack growth.
   - **Initial points outside, subsequent points inside**: Finite stable ductile tearing occurs and arrests.
   - **All points outside FAD**: Ductile tearing instability predicted.
   - **Instability Limit (Fixed Load)**: The assessment locus typically forms a **"fishhook"** curve (because rising $J_R$ initially lowers $K_r$ faster than increasing crack size raises $K_I$ and $L_r$). **Ductile instability occurs when the locus is tangent to the FAD curve.**

#### Annex 9F §9F.4.13 Power-Law $J$-$R$ Curve Models (Non-Degraded Materials)

$$J_R = J_{1\text{mm}}\,(\Delta a)^m \quad (\text{kJ/m}^2,\text{ mm}) \quad \text{(Eq. 9F.130)}$$
$$J_R = J_{1\text{mm}}\left(\frac{\Delta a}{0.039}\right)^m \quad (\text{in-lb/in}^2,\text{ in}) \quad \text{(Eq. 9F.131)}$$

Conservative (15th-percentile) exponent $m$ from upper-shelf Charpy energy ($CVN$):
$$m = 0.432\left(\frac{CVN}{100}\right)^{0.256} - \frac{\sigma_{ys}}{4664} + 0.03 \quad (\text{J, MPa}) \quad \text{(Eq. 9F.132)}$$
$$m = 0.432\left(\frac{CVN}{73.7}\right)^{0.256} - \frac{\sigma_{ys}}{676} + 0.03 \quad (\text{ft-lb, ksi}) \quad \text{(Eq. 9F.133)}$$

#### Table 9F.3M — Typical $J$-$R$ Tearing Resistance Data ($J_R = C_R (\Delta a)^{n_R}$, SI Units)

| Material | Temp ($^\circ\text{C}$) | Thickness ($\text{mm}$) | $J_i$ ($\text{kJ/m}^2$) | $C_R$ ($\text{kJ/m}^2/\text{mm}^{n_R}$) | $n_R$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Generic CS-1 | 288 | 25 | 61 | 129 | 0.277 |
| Generic CS-2 | 288 | 25 | 105 | 185 | 0.274 |
| Generic CS-3 | 288 | 25 | 184 | 311 | 0.344 |
| Type 304 SS | 24 | 25 | 1138 | 1070 | 0.519 |
| Generic SS / SMAW | 288 | 25 | 173 | 298 | 0.391 |
| Generic SS / SAW | 288 | 25 | 114 | 193 | 0.431 |
| A508 Cl. 3 | 288 | 35 | 78 | 208 | 0.329 |
| A106 Gr. B (NPS 8 pipe) | 49 | 14 | 508 | 773 | 0.334 |
| TP 304 SS (NPS 4 pipe) | 24 | 9 | 1401 | 1443 | 0.435 |

### 3.5 Method E — Recognized External Standards (§9.4.4.1(e))
Permits direct application of **BS 7910** or **EDF Energy R-6** (Part 1, Table 1.1). The engineer must adhere to all native rules and limitations of the chosen standard and document all assumptions (§9.4.4.3).

---

## 4. Direct $J$-Integral Driving Force Method (Annex 9G §9G.5)

Avoids FAD stress-classification rules and proportional-loading assumptions; handles arbitrary load histories (e.g., welding residual stress $\rightarrow$ hydrotest/warm prestress $\rightarrow$ operating/upset cycles):

1. **STEP 1 — Build EPFM FEA Model**: Construct the 3D cracked model per §9G.3.
2. **STEP 2 — Impose Initial / Residual Stresses**: Map weld residual stresses (per Annex 9D or weld simulation) onto the cracked mesh. **Keep the crack faces closed (constrained) until stress mapping and equilibrium are complete**, then release constraints to open the crack.
3. **STEP 3 — Apply Chronological Service Load History**: Apply hydrotest, normal operating, thermal, and upset loads in exact service sequence; evaluate $J$ at each step (run multiple cycles if ratcheting in $J$ is possible).
4. **STEP 4 — Fracture Stability Check**: Convert $J$ to $K_J = \sqrt{J E_y / (1-\nu^2)}$ (Eq. 9G.1) and compare directly against $K_{\text{mat}}$ (with appropriate engineering safety margin, as §9G.5 contains no built-in PSF).
5. **STEP 5 — Separate Plastic Collapse Check**: Analyze the **cracked** component under **primary loads only** to demonstrate protection against plastic collapse using any method allowed in Annex 2C §2C.2 / Annex 2D (Limit Load or Elastic-Plastic Collapse).

---

## 5. Computational FEA Modeling Guidelines (Annex 9G §9G.3 & API TR 579-B)

| Modeling Aspect | API 579 Annex 9G / TR 579-B Guidance |
| :--- | :--- |
| **Crack-Tip Mesh Design (§9G.3.3)** | Focused "spider-web" concentric rings around the crack front (e.g., 12 contour rings in TR 579-B) to enable clean domain-integral evaluation and path-independence verification. |
| **LEFM Singular Elements (§9G.3.5(a))** | Quadratic hexes collapsed to wedges along the crack front: **coincident tip nodes tied together**, mid-side nodes moved to the **quarter-point ($1/4$)** position toward the tip $\rightarrow$ exact $1/\sqrt{r}$ stress singularity. |
| **EPFM Singular Elements (§9G.3.5(b))** | Quadratic or linear hexes collapsed to wedges: **coincident tip nodes left free (untied)** to allow blunting; for quadratic elements, leave mid-side nodes at the **mid-point ($1/2$)** $\rightarrow$ $1/r$ strain singularity (blunted notch). Linear elements (e.g., B-bar `l3disop`) avoid volumetric locking but require finer meshes. |
| **Small-Strain vs. Large-Strain (§9G.3.7)** | **Small-strain** is the standard recommendation for focused collapsed meshes (large-strain frequently causes element inversion at collapsed tips). Large-strain is typically paired with a **Finite Radius** (initial root radius) crack-tip mesh (§9G.3.6). |
| **Contour Convergence (§9G.3.8, TR 579-B)** | Verify path independence across successive outer rings. Omit the 1st ring (adjacent to tip) when averaging $J$. Under widespread plasticity or shallow cracks, extend contour domains (or use elongated/egg-shaped domains) so yielded regions are enclosed. |
| **Thermal & Residual Strains (§9G.3.9)** | Standard Rice $J$ is **path-dependent** under thermal or initial residual strains; the FEA solver **must** include the thermal/initial-strain domain integral terms to restore path independence. |
| **Hardening Model (§9G.3.10)** | **Isotropic hardening** (linear or nonlinear true $\sigma$–$\varepsilon$) is most valid for monotonic fracture assessments tied to standard toughness tests. Kinematic or mixed hardening captures reversed cyclic plasticity better, but correlation with monotonic $K_{\text{mat}}$ is less established. |
| **CTOD Extraction (§9G.3.2, Fig. 9G.6)** | Use CTOD when $J$-validity assumptions break down (large deformation, severe non-proportional or reversed cyclic loading). Define CTOD via $45^\circ$ intercept lines from the original crack tip; requires $>1$ element along the crack sidewall before the intercept point. |
| **Crack-Face Tractions (TR 579-B §4.2)** | Apply crack-face pressure for pressurized internal/through-wall cracks. For linear/cubic traction profiles with negative regions, superimpose uniform tension to prevent crack-face closure and subtract the uniform contribution in post-processing. |

---

## 6. Next-Generation Level 3 $J$-Integral Method (API TR 579-A, 2025)

API TR 579-A (2025) introduces a tabulated 3D elastic-plastic $J$-integral Level 3 option derived from thousands of 3D EPFM FEA runs (Ramberg-Osgood $n=7$, $E=30{,}000\text{ ksi}$, $\sigma_{ys}=60\text{ ksi}$, verified insensitive to $n$ over practical ranges) for flat plates, cylindrical shells (axial & circumferential), and spherical shells.

### 6.1 Parametric FAD & $J$-Integral Equations

- **Reference Stress Definition** (Eq. 16):
  $$\sigma_{\text{ref}} = H\,\sigma\left(\frac{0.002\,E}{\sigma_{ys}}\right)^{1/(n-1)}, \qquad L_r = \frac{\sigma_{\text{ref}}}{\sigma_{ys}}$$
- **PRCI 2-Parameter FAD Form** (adopted in TR 579-A, target $\text{RMSE} < 0.01$, Eq. 18):
  $$K_r = \frac{K_I}{K_J} = \left[1 + L_r^{n-1} + \frac{\beta\,L_r^2}{1 + L_r^{n-1}}\right]^{-0.5}$$
- **Direct Elastic-Plastic $J$ and $K_J$ Driving Force** (Primary-Only Load, Eqs. 19–20):
  $$J_{\text{tot}} = J_{\text{el}}\left[1 + \left(\frac{\sigma_{\text{ref}}}{\sigma_{ys}}\right)^{n-1} + \frac{\beta\left(\sigma_{\text{ref}}/\sigma_{ys}\right)^2}{1 + \left(\sigma_{\text{ref}}/\sigma_{ys}\right)^{n-1}}\right]$$
  $$K_J = K_I\left[1 + \left(\frac{\sigma_{\text{ref}}}{\sigma_{ys}}\right)^{n-1} + \frac{\beta\left(\sigma_{\text{ref}}/\sigma_{ys}\right)^2}{1 + \left(\sigma_{\text{ref}}/\sigma_{ys}\right)^{n-1}}\right]^{0.5}$$
- **EPRI 4-Parameter Form** (for extreme deep/long cracks such as $a/t = 0.8, c/a = 32$, Eq. 21):
  $$K_r = \left[1 + L_r^{n-1} + \frac{\beta\,L_r^m}{1 + (\gamma\,L_r)^{n-1}}\right]^{-0.5}$$

### 6.2 TR 579-A §6.2 Level 3 Assessment Procedure

1. **STEP 1**: Compute elastic $K_I$ (primary & secondary) per Annex 9B. *(Do **not** use Annex 9I crack-front averaging; TR 579-A tabulates $H$ and $\beta$ at discrete points $\phi = 0^\circ$ and $\phi = 90^\circ$ only.)*
2. **STEP 2**: Look up plastic geometry factors $H$ and $\beta$ from TR 579-A tables (at $\phi = 0^\circ$ and $90^\circ$ for surface cracks; middle $1/3$ average for axial through-wall; max front $J$ for circumferential through-wall).
3. **STEP 3**: Adjust $H$ and $\beta$ for internal pressure on circumferential cracks (Eq. 51) and combined membrane + bending loads via phase-angle vector summation for $H$ (Eq. 35 or 54) and quadratic interpolation for $\beta$ (Eq. 38 or 58).
4. **STEP 4 — Weld Strength Mismatch Adjustment (§5.5, Eqs. 71–75)**:
   $$\mu = \frac{\sigma_{ys}^W - \sigma_{ys}}{\sigma_{ys}}$$
   - **Undermatch ($\mu < 0$)**: $H_W = H(1 + \mu)$ and $F_W = F(1 + \mu)$ *(note: reduces denominator/increases effective reference stress; verify sign convention in bespoke FEA for high mismatch)*.
   - **Overmatch ($\mu > 0$)**: $H_W = H(1 + 0.6\mu)$ and $F_W = F(1 + 0.6\mu)$.
   - *Note*: For critical weld mismatch assessments, bespoke EPFM FEA modeling actual weld/HAZ/base stress-strain curves and weld geometry is recommended.
5. **STEP 5**: Compute $K_J$ at $\phi = 0^\circ$ and $90^\circ$ using Eq. (20) (primary-only) or the **WRC Bulletin 617** Level 3 procedure (primary + secondary).
6. **STEP 6**: Compare $K_J$ against $K_{\text{mat}}$.

---

## 7. Material Constitutive Models & Fracture Toughness (Annex 2E & Annex 9F)

### 7.1 Monotonic True Stress-Strain Models (Annex 2E)

- **Engineering-to-True Conversion** (valid up to $\sigma_t \le \sigma_{uts,t}$; perfectly plastic beyond $\sigma_{uts,t}$, Eqs. 2E.37–2E.38):
  $$\sigma_t = (1 + \varepsilon_{es})\,\sigma_{es}, \qquad \varepsilon_t = \ln(1 + \varepsilon_{es})$$
- **Ramberg-Osgood True Stress-Strain Model** (§2E.3.3.1, Eqs. 2E.36, 2E.39, 2E.42–2E.43):
  $$\varepsilon_t = \frac{\sigma_t}{E_y} + \left(\frac{\sigma_t}{H_{RO}}\right)^{1/n_{RO}}, \qquad \sigma_{uts,t} = \sigma_{uts}\exp(n_{RO})$$
  $$n_{RO} = \frac{1}{A_{RO}}\left[\ln\left(\frac{\sigma_{uts}}{\sigma_{ys}}\right)\right]^{B_{RO}} \quad \left(1.2 \le \frac{\sigma_{uts}}{\sigma_{ys}} \le 2.0\right), \qquad H_{RO} = \frac{\sigma_{uts}\exp(n_{RO})}{n_{RO}^{n_{RO}}}$$

| Yield Offset Strain $\varepsilon_{ys}$ | $A_{RO}$ | $B_{RO}$ |
| :---: | :---: | :---: |
| $0.002$ ($0.2\%$ offset) | $3.93$ | $0.754$ |
| $0.005$ | $3.27$ | $0.690$ |
| $0.010$ | $2.86$ | $0.610$ |

- **MPC True Stress-Strain Curve Model** (§2E.3.1, Eqs. 2E.16–2E.30): Smoothly blends micro-strain ($\gamma_1$, exponent $m_1$) and macro-strain ($\gamma_2$, exponent $m_2$) regions using $\tanh(H)$ with $R = \sigma_{ys}/\sigma_{uts}$, $K = 1.5R^{1.5} - 0.5R^{2.5} - R^{3.5}$, $\sigma_{uts,t} = \sigma_{uts}\exp(m_2)$, and $\varepsilon_{uts,t} = m_2$ (with $m_2, \varepsilon_p$ from Table 2E.8).

### 7.2 Fracture Toughness Conversions & Estimation (Annex 9F)

- **Plane-Strain $J$-to-$K$ and CTOD-to-$K$ Conversions** (Eqs. 9F.36–9F.38, 9F.76–9F.78):
  $$K_{Jc} = \sqrt{\frac{J_{\text{crit}}\,E_{yT}}{1 - \nu^2}}, \qquad J_{\text{crit}} = m_{\text{CTOD}}\,\sigma_{fT}\,\delta_{\text{crit}}, \qquad K_{\delta c} = \sqrt{\frac{m_{\text{CTOD}}\,\sigma_{fT}\,\delta_{\text{crit}}\,E_{yT}}{1 - \nu^2}}$$
  where $\sigma_{fT} = (\sigma_{ysT} + \sigma_{utsT})/2$ and $m_{\text{CTOD}} = 1.4$ (default if unknown).
- **Thickness / Crack-Front Size Adjustment to 25 mm (1 in)** (Eqs. 9F.79–9F.80):
  $$K_{\text{mat}(25\text{ mm})} = 20 + \left(K_{\text{mat}(B)} - 20\right)\left(\frac{B}{25}\right)^{0.25} \quad (\text{MPa}\sqrt{\text{m}},\text{ mm})$$
- **Wallin Master Curve (2021 Update, Ferritic Transition Region)**:
  $$K_{Jc} = 20 + \left\{11 + 77\exp\left[0.0190(T - T_0)\right]\right\}\left[\ln\left(\frac{1}{1 - P_f}\right)\left(\frac{25}{L}\right)\right]^{0.25} \quad (\text{MPa}\sqrt{\text{m}},\,^\circ\text{C},\,\text{mm})$$
  $$K_{Jc} = 18.2 + \left\{9.9 + 70.1\exp\left[0.0106(T - T_0)\right]\right\}\left[\ln\left(\frac{1}{1 - P_f}\right)\left(\frac{1}{L}\right)\right]^{0.25} \quad (\text{ksi}\sqrt{\text{in}},\,^\circ\text{F},\,\text{in})$$
- **Upper-Shelf Capping** (Eq. 9F.126): $K_{\text{mat}} = \min\left[K_{\text{mat}-TR},\, K_{\text{mat}-US}\right]$.
- **5% Lower-Bound Upper-Shelf $J_{1\text{mm}}$ from $CVN_{US}$** (Eqs. 9F.88–9F.90):
  $$J_{1\text{mm}} = 0.53\,(C_{V-US})^{1.28}\;(\text{kJ/m}^2,\text{ J}), \qquad J_{\text{crit}} = 0.7\,J_{1\text{mm}}$$

---

## 8. Constraint Effects, Crack-Front Averaging & MAT (Annexes 9H, 9I, 9J)

### 8.1 Constraint Effects in the Ductile-Brittle Transition (Annex 9H)

Applies **only** to surface-breaking flaws in carbon and low-alloy steels (excluding clad/weld-overlay) operating in the ductile-brittle transition region where stresses can be linearized over $x \in [0, a]$:

1. **Linearize Stresses over $[0, a]$** (Eqs. 9H.1–9H.2) to obtain $\sigma_m^{P,S,R}$ and $\sigma_b^{P,S,R}$.
2. **Look up $\tau_m, \tau_b$** from Tables 9H.1–9H.5 (clamp minimum to $-1.0$).
3. **Compute $T$-Stress** (Eqs. 9H.3–9H.7):
   $$T_\sigma^P = \tau_m\sigma_m^P + \tau_b\sigma_b^P, \qquad T_\sigma^S = \tau_m\sigma_m^S + \tau_b\sigma_b^S, \qquad T_\sigma^R = \tau_m\sigma_m^R + \tau_b\sigma_b^R$$
   $$T_\sigma^{SR} = \max\left[(T_\sigma^S + T_\sigma^R),\; -0.4\sigma_{ys}\right], \qquad T_\sigma = T_\sigma^P + T_\sigma^{SR}$$
4. **Master Curve Index Shift ($\Delta T_0$)** (Eqs. 9H.8–9H.12):
   $$\Delta T_0 = \begin{cases} T_\sigma / (10\text{ MPa}/^\circ\text{C}) & T_\sigma < 0 \\ 0 & T_\sigma \ge 0 \end{cases} \qquad \text{(US: } T_\sigma / (0.806\text{ ksi}/^\circ\text{F})\text{)}, \qquad T_0^{CM} = T_0 + \Delta T_0$$
5. **Constraint-Modified Toughness** (Eqs. 9H.13–9H.17, with $L = \min[2c,\,100\text{ mm}]$ and recommended $P_f = 0.05$):
   $$K_{\text{median}(25\text{ mm})} = 30 + 70\exp\left[0.019(T - T_0^{CM})\right] \quad (\text{MPa}\sqrt{\text{m}},\,^\circ\text{C})$$
   $$K_{\text{mat}}(P_f, L) = 20 + \left(K_{\text{median}(25\text{ mm})} - 20\right)\left[\left(\frac{25}{L}\right)\frac{\ln\left(\frac{1}{1-P_f}\right)}{\ln(2)}\right]^{0.25}$$

### 8.2 Annex 9I & Annex 9J Notes
- **Annex 9I**: Reduces conservatism in brittle transition-region assessments by integrating $K_I$ over the crack front rather than using peak values. **Not applicable** to the TR 579-A Level 3 $J$-integral method.
- **Annex 9J**: Determines Minimum Allowable Temperature (MAT) iteratively via the Part 9 FAD using a reference flaw (conservative default: $a = \min(0.25t,\,25\text{ mm})$, $2c = 6a$) and Master Curve $K_{\text{mat}}(T_{\text{assume}})$.

---

## 9. Uncertainty, Remaining Life, LBB & Documentation (§9.4.4.2, §9.5, §9.8)

### 9.1 Mandatory Uncertainty Evaluation (§9.4.4.2, §2.4.3)
Every Level 3 Method **shall** evaluate input parameter uncertainty (stress, flaw size, fracture toughness) using one of:
1. **Sensitivity Analysis (§2.4.3.1)**: Vary independent inputs individually and in combination to verify acceptable margins under realistic variations.
2. **Partial Safety Factors (§2.4.3.3)**: Apply probabilistically calibrated PSFs (for load, toughness, and flaw size) to mean input values for a target probability of failure (in API 579-1, PSFs are used **only** in Part 9 Level 3).
3. **Probabilistic Analysis (§2.4.3.2)**: Characterize inputs as random variables and compute probability of failure via Monte Carlo simulation or FORM.

### 9.2 Subcritical Crack Growth & Remaining Life (§9.5.1.2)
1. Perform a Level 3 Assessment for the initial flaw $(a_0, c_0)$; evaluate remediation (§9.6) first.
2. Select an appropriate crack growth law (fatigue $da/dN$, SCC $da/dt$, hydrogen-assisted, or corrosion fatigue per Annex 9F §9F.5) or evaluate LBB (§9.5.2).
3. Compute stresses for all future operating regimes (normal, start-up, upset, shutdown).
4. Numerically increment flaw depth $a$ (from deepest-point $K_I$) and half-length $c$ (from surface-point $K_I$) using block/rainflow cycle counting:
   - **Paris Law with Temperature & Threshold** (Eqs. 9F.137–9F.139):
     $$\frac{da}{dN} = C\,(R_E\,\Delta K)^n \quad (\Delta K > \Delta K_{th}), \qquad R_E = \max\left[\frac{E_y}{E_{yT}},\, 1.0\right]$$
   - **BS 7910 Two-Stage Upper-Bound Steel in Air (Table 9F.7M, Mean $+ 2\sigma$, $\text{mm/cycle}$, $\text{MPa}\sqrt{\text{m}}$)**:
     - $R < 0.5$: Stage A $C_1 = 7.59\times10^{-14},\, n_1 = 8.16$; Stage B $C_2 = 1.41\times10^{-8},\, n_2 = 2.88$ (transition $\Delta K = 9.96$).
     - $R \ge 0.5$: Stage A $C_1 = 9.38\times10^{-10},\, n_1 = 5.10$; Stage B $C_2 = 2.70\times10^{-8},\, n_2 = 2.88$ (transition $\Delta K = 4.55$).
   - *Alternative (§9.5.1.3)*: ASME BPVC Section VIII, Div. 3, Article KD-4 and Nonmandatory Appendix D (with KD-412 margin and $f(R_k)$ mean-stress correction).
5. Re-run the Level 3 FAD check at each incremented crack size until the point exits the FAD or recategorizes as through-wall (§9.3.6.6).
6. Verify remaining life (with in-service margin) exceeds the required operating period, establish validated NDE monitoring (§9.7), and re-verify actual growth rate at the next inspection.

### 9.3 Leak-Before-Break (LBB) Procedure & Limitations (§9.5.2)
- **4-Step Procedure (§9.5.2.3)**: (1) Show initial flaw will not fracture; (2) Compute Critical Leak Length (CLL) of a full through-wall crack via §9.4.3/§9.4.4; (3) Compute Crack Opening Area (COA) per Annex 9E with plasticity modifier $\gamma_p$ (Eqs. 9E.31–9E.32, valid for $0 \le L_r \le 1.2$):
  $$\text{COA} = \gamma_p \cdot \text{COA}_{\text{elastic}}, \qquad \gamma_p = 1.008 - 0.33015 L_r^2 + 5.53696 L_r^4 - 3.96974 L_r^6 + 2.00844 L_r^8$$
  (4) Compute leak rate and confirm detectability by the installed leak detection system.
- **Disqualifying Conditions (§9.5.2.2)**: Undetectable leaks (insulated or tight cracks), high surface/residual stresses promoting long surface growth (e.g., non-PWHT girth/nozzle welds), rapid crack growth rates, pneumatic high-pressure gas, hazardous fluids, or light hydrocarbons prone to autorefrigeration.

### 9.4 Mandatory Level 3 Documentation Checklist (§9.8.2)
Document all 11 items: (1) Loading conditions & stress categorization; (2) Material properties, sources & environmental degradation; (3) Flaw characterization, NDE sizing uncertainty & recategorization; (4) Assessment level, assumptions & deviations; (5) Partial Safety Factors used; (6) Reference stress source (handbook vs. FEA; local vs. global collapse); (7) SIF solution source; (8) FAD basis (generic, material-specific, or $J$-derived); (9) Subcritical crack growth models & constants; (10) In-service margins & FAD plots for all load cases; (11) Sensitivity study parameters & results.

---

## 10. WARP3D 18.5.0 & FieldCraft Implementation Mapping

Reference mapping for executing API 579 Part 9 Level 3 (Method C / §9G.5) workflows in WARP3D 18.5.0 and Rust-based FEA tooling (`fieldcraft-WARP3D` / `Fracture-Mechanics-in-Rust`):

| API 579 Level 3 Requirement | WARP3D 18.5.0 Capability / Syntax | Implementation Notes & Gotchas |
| :--- | :--- | :--- |
| **3D EPFM $J$-Integral (Annex 9G §9G.4–9G.5)** | `domain <name>` ... `compute domain integral` | Must be invoked **immediately** after each converged `compute displacements` step (WARP3D does not store prior step solutions). Use `q-values automatic rings <r1>-<r2>` and omit Ring 1 when averaging. |
| **Linear-Elastic $K_I, K_{II}, K_{III}$ & $T$-Stress (Annex 9H)** | `compute domain interaction integral` with `plane strain output for interaction integral` | Computes $K_I, K_{II}, K_{III}$ and $T_{11}, T_{33}$ for mechanical loads only. **Does not support thermal loading**—use `compute domain integral` for thermal $J \rightarrow K_I$. |
| **Crack-Tip Elements (§9G.3.5)** | Collapsed `q3disop` (Hex20) or `l3disop` (Hex8 B-bar) wedges | **LEFM**: tied/repeated front nodes + quarter-point mid-side nodes. **EPFM**: unique coincident nodes (untied) to allow blunting; mid-side nodes at $1/2$. Use `tangent vector tx ty tz` where curved fronts meet symmetry planes or free surfaces. |
| **Residual & Thermal Stresses (§9G.3.9, §9G.5.2)** | `initial conditions` (initial stresses) or `initial state` step $n_{is}$ (Appendix K) | Activates domain-integral terms **$J_7$ and $J_8$** (Eqs. K.1–K.4) to strip pre-crack plastic work $W^p|_{n_{is}}$ and restore path independence. Keep crack faces constrained until after initial-state equilibrium step $n_{is}$, then release. |
| **Crack-Face Pressure** | Equivalent nodal forces on crack face (or exact uniform traction in II) | DI computes $J_5$ from equivalent nodal forces on crack faces; **cannot distinguish simultaneous crack-face tractions and temperature increments on crack-face nodes**—apply or verify separately. |
| **Automated Method C FAD Stepping (§9G.4.2)** | `J adaptive on Kr decrease <dK> Kr limit <val> J increase <dJ>` | Automatically adjusts load step sizes in the elastic-to-contained-yielding regime (via $\Delta K_r$) and switches to $\Delta(J/J_{\text{el}})$ in the fully plastic regime. |
| **Consistent SI Unit Conversion** | Model units: `mm`, `MPa`, `$^\circ\text{C}$` | Displacements in $\text{mm}$, forces in $\text{N}$, $J$ in $\text{N/mm} = \text{kJ/m}^2$ ($175\text{ kJ/m}^2 = 1\text{ kip-in/in}^2$). Printed $K$ values from `J to K` must be divided by $\sqrt{10^3}$ to obtain $\text{MPa}\sqrt{\text{m}}$ ($1\text{ MPa}\sqrt{\text{m}} = 0.91\text{ ksi}\sqrt{\text{in}}$). |
