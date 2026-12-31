# PC-001172: Temperature Overshoots That Commit Greenland and West Antarctica to Ice-Sheet Loss

## 1. Problem Statement & Scope

We address the open question in `PC-001172`: conditional on temperature trajectory and ice-sheet physical response, which combinations of peak warming $P$ (global mean surface temperature, GMT, above pre-industrial), duration $D$ spent above a sustained-warming reference threshold, and post-overshoot stabilization temperature $T_{\rm post}$ separate eventual recovery of substantial ice from a committed long-term transition to a substantially smaller ice sheet, for both **Greenland (GrIS)** and **West Antarctica (WAIS, Amundsen Sea / Thwaites–Pine Island-like sector)**?

**Exact scope (reduced-dimension process-based PDEs, not 3D coupled ESMs).**
We construct, benchmark, and run two spatially resolved, nonlinear, mass-conserving 1D ice-sheet PDE models (five structural/threshold configurations total):
- **Greenland (GrIS):** 1D Shallow-Ice-Approximation (SIA, Glen's flow law $n=3$) PDE with an active-set semismooth Newton solver, two distinct surface mass balance (SMB) schemes, two distinct bedrock geometries, Clausius–Clapeyron precipitation scaling, snow/ice albedo feedback, and viscoelastic-relaxed local glacial isostatic adjustment (GIA), calibrated to Bochow et al. (2023) published CMIP6 scaling factors and threshold/volume benchmarks (`G1_asym_pdd`, `G2_radial_debm`).
- **West Antarctica (WAIS, Amundsen/Thwaites–Pine Island sector):** 1D coupled Arbitrary Lagrangian–Eulerian (ALE) moving-grounding-line marine ice-sheet flowline PDE in stretched coordinate $\sigma = x/x_g(t) \in [0,1]$, solving implicitly for $(h_0, \dots, h_{n_x-1}, x_g)$ with combined Weertman sliding ($m=1/3$) + Glen SIA deformation, the Schoof (2007) analytical boundary-layer grounding-line flux law, exact moving-boundary ungrounding flux $+h_g\,\dot x_g$, a self-consistent 1D confined ice-shelf buttressing model driven by quadratic sub-shelf melt, first-order ocean-cavity thermal lag (reflecting Mathiot et al. 2026), Clausius–Clapeyron snowfall scaling (Winkelmann et al. 2026), and continuous ice-plus-seawater Archimedes marine GIA (`W1_lowTc`, `W2_modTc`, `W2_cav`).

What this study **does** establish: quantitative conditional $(P, D, T_{\rm post})$ commitment boundaries, transient sea-level rise (SLR) on recovering pathways, trajectory-shape dependence (6 shapes sharing identical $(P, D_{\rm ref}, T_{\rm post})$), physical-response sensitivities, and large-overshoot steepening beyond the conceptual fold-bifurcation inverse-square law (Ritchie et al. 2021) within these reduced-dimension process-based PDEs. What this study **does not** establish: 3D continent-wide ice-sheet projections, marine ice-cliff instability (MICI), full 3D elastic-lithosphere flexural GIA and associated rate-induced tipping (Feldmann et al. 2025), multi-millennial orbital insolation drift (Willeit et al. 2026), ocean-circulation/AMOC feedbacks, or other Antarctic drainage basins beyond the Amundsen/Thwaites-like retrograde sill-trough geometry.

---

## 2. Literature Context & Novelty Check (up to December 2026)

Sources directly opened and read in this work:
- **Bochow et al. (2023)**, *Nature* 622, 528–536 (`PMC10584691`, https://doi.org/10.1038/s41586-023-06503-9; Author Correction `PMC10686818`): Two 3D Greenland models (`PISM-dEBM-simple` with intermediate states; `Yelmo-REMBO` binary bistable) under 100-yr warming ramps and $\Delta t_{\rm conv}=100$–$10{,}000\text{ yr}$ cooling ramps; finds critical GMT $1.7\text{–}2.3\,^\circ\text{C}$ above PI, CMIP6 scaling $\Delta\mathrm{GMT}_{\rm PI} = \Delta T_{\rm JJA}/1.19 + 0.5\,^\circ\text{C}$, $\Delta T_{\rm DJF}/\Delta T_{\rm JJA}=1.61$, $\Gamma=6.0\text{ K km}^{-1}$, precipitation $+3.6\%\text{ K}^{-1}$, and multi-meter transient SLR even on recovering pathways. Does **not** map WAIS or a standardized 3D $(P, D, T_{\rm post})$ boundary across trajectory shapes.
- **Winkelmann et al. (2026)**, *Nature Climate Change* (`PMC12975511`, https://doi.org/10.1038/s41558-025-02554-0): PISM quasi-equilibrium thresholds across 18 Antarctic IMBIE drainage basins (`Extended Data Table 2`: Thwaites/Pine Island loses 10–50% at $1\,^\circ\text{C}$, 75–90% at $2\,^\circ\text{C}$ above PI; Methods, *"Climatic boundary conditions"*, gives precipitation scaling $\alpha'=\ln(1.05)\approx 0.049\text{ K}^{-1}$, i.e., $+5\%\text{ K}^{-1}$). No transient overshoot boundaries.
- **Mathiot et al. (2026)**, *The Cryosphere* 20, 6241–6262 (https://tc.copernicus.org/articles/20/6241/2026/tc-20-6241-2026.pdf): Coupled NEMO–Elmer/Ice global ocean–AIS response to one abrupt 55-yr SSP5-8.5 (2300) perturbation and 70-yr reversal; shelf cavity temperatures adjust and reverse over decades (~20–100 yr), while Ross, Amundsen, Filchner, Ronne, and DML grounding lines keep retreating.
- **Swierczek-Jereczek et al. (2026)**, *EGUsphere* preprint (https://egusphere.copernicus.org/preprints/2026/egusphere-2025-6566/egusphere-2025-6566.pdf): Adaptive online quasi-equilibrium AIS hysteresis identifying MISI, perimeter feedback, and GIA. No overshoot $(P, D, T_{\rm post})$ map.
- **Feldmann et al. (2025)**, *EGUsphere* preprint (https://doi.org/10.5194/egusphere-2025-5859): Idealized ice-sheet–viscoelastic-Earth ensemble showing that compared to a fixed bed, the B-tipping threshold increases by at least $80\%$ ($0.8\to 1.5\text{ m yr}^{-1}$) for the strongest (East-Antarctic type) Earth structures, whereas for the weakest (West-Antarctic type) Earth structures the increase is more than one order of magnitude larger, and R-tipping occurs in half the ensemble.
- **Willeit et al. (2026)**, *EarthArXiv* preprint, April 2026 (non-peer-reviewed; https://doi.org/10.31223/x5nn2m): 10,000-yr CLIMBER-X + dynamic GrIS simulations across SSPs; finds 10-kyr GrIS ice loss scales with peak warming ($\sim 1.5\text{ m SLE}\,^\circ\text{C}^{-1}$ above $\sim 1.5\,^\circ\text{C}$ with variable orbit) because in natural-drawdown SSPs peak warming correlates with the 10-kyr mean overshoot above $\Delta T_{\rm Grl,JJA}^{\rm tip}\approx 1.9\,^\circ\text{C}$ (`Extended Data Fig. 7`). Covers correlated SSPs for Greenland only; no controlled $(P, D, T_{\rm post})$ boundary or WAIS.
- **Ritchie et al. (2021)**, *Nature* 592, 517–523 (`N530416PP.pdf`), **Lux-Gottschalk & Ritchie (2025)**, *ESD* 16, 1153–1168, **Ritchie et al. (2025)**, *ESD* 16, 1523–1526, and **Ritchie et al. (2026)**, *Environ. Res. Lett.* 21, 043001: Conceptual fold-bifurcation inverse-square law $(P-T_c)D^2 \approx \text{const}$ (Section 7 of Ritchie 2026 explicitly notes that moving beyond the simple fold dynamical context to process-based dynamics remains open).

**Data-access note:** Zenodo API records (`8155423`, `17466786`, `18682049`, `15641330`) returned HTTP 403 and TIPMIP data are restricted to registered forum members here; no access controls were bypassed. All quantitative parameter calibrations use open PMC XML tables/Methods from Bochow et al. (2023) and Winkelmann et al. (2026) and Copernicus PDFs.

**Standard glaciological equations/benchmarks referenced:** Vialov (1958) flat-bed SIA profile, Schoof (2007) *JGR* 112 F03S28 Eq. (29) boundary-layer flux, Pattyn et al. (2012) MISMIP EXP 1, Calov & Greve (2005) analytical PDD integral, Reeh (1991) refreezing factor ($0.6$), Zeitz et al. (2021) / Garbe et al. (2023) dEBM-simple, Cuffey & Paterson (2010) cold-ice Glen factor, and Favier et al. (2019) quadratic sub-shelf melt parameterization.

**What is new here:** To our knowledge across the literature searched up to December 2026, no prior study systematically maps the 3D $(P, D, T_{\rm post})$ commitment boundary, recoverable transient SLR, 6-shape trajectory sensitivity, and scaling exponents (reported under both $D_{\rm crit}(T_c)$ and $D_{\rm crit}(T_{\rm ref})$) for **both** a calibrated GrIS SIA PDE (two SMB/geometry structures) and a calibrated WAIS moving-grounding-line MISI PDE (including warm-cavity Mode-2 switching) within one reproducible framework.

---

## 3. Model Equations, Discretization & Calibration

### 3.1 Greenland Ice Sheet PDE (`gris_sia.py`)

Vertically integrated mass conservation for ice thickness $H(x,t) \ge 0$ and surface elevation $s = b + H$:
$$\frac{\partial H}{\partial t} = -\frac{1}{w}\frac{\partial (w q)}{\partial x} + \dot b(x, s, T_{\rm GMT}(t)), \qquad q = -\frac{2 E_{\rm SIA} A_{\rm Glen}}{n+2}(\rho_i g)^n H^{n+2}\left|\frac{\partial s}{\partial x}\right|^{n-1}\frac{\partial s}{\partial x}$$
with $n=3$, $\rho_i=910\text{ kg m}^{-3}$, $\rho_w=1028\text{ kg m}^{-3}$, $\rho_m=3300\text{ kg m}^{-3}$, $g=9.81\text{ m s}^{-2}$, $A_{\rm Glen}=3.5\times 10^{-25}\text{ Pa}^{-3}\text{ s}^{-1}$ (cold-ice $-10\,^\circ\text{C}$ reference), and $E_{\rm SIA}=3.0$. Edge metric $w=2\pi r$ for `radial_sym` and constant $y_{\rm eff}=1740\text{ km}$ for `asym_we`. Delayed local GIA follows $\partial_t b = -(b - b_{\rm free} + (\rho_i/\rho_m)H)/\tau_{\rm GIA}$ (exact exponential update per step; $\tau_{\rm GIA}=3000\text{ yr}$ default). Flotation/ocean calving imposes $H=0$ on ocean cells ($b_{\rm free} < -400\text{ m}$) and removes ice where $b<0$ and $H < -(\rho_w/\rho_i)b$.

The obstacle problem $H \ge 0$ is discretized via conservative finite volumes and Backward-Euler time stepping solved by **active-set semismooth Newton** with an exact tridiagonal analytical Jacobian (verified against finite differences to $6.7\times 10^{-7}$ relative error), smooth $0\text{–}5\text{ m}$ upwind donor gate, and Armijo-style backtracking. Slope regularization uses $\varepsilon_s^2 = 10^{-12}$ and $|\partial_x s|\le 0.5$.

Climate forcing follows Bochow et al. (2023) Eq. (1) and Methods:
$$\Delta T_{\rm JJA} = 1.19\,(\Delta\mathrm{GMT}_{\rm PI} - 0.5\,^\circ\text{C}), \quad \Delta T_{\rm DJF} = 1.61\,\Delta T_{\rm JJA}, \quad \Gamma = 6.0\text{ K km}^{-1},$$
$$P(x,t) = P_0(x)\exp\!\left(\gamma_P\left[\Delta T_{\rm mean} - \Gamma(\max(0,s)-1500\text{ m})\right]\right), \quad \gamma_P = \ln(1.036)\text{ K}^{-1}.$$
Seasonal temperatures use $n_{\rm season}=24$ quadrature points with a linear rain/snow split over $[-1, +3]\,^\circ\text{C}$ and refreezing capped at $R_f=0.6$ of annual snowfall.

Two structural models are calibrated to near-identical $T_c$ so differences isolate geometry and SMB physics:
- **`G1_asym_pdd` (PISM-dEBM-like):** 1D W–E transect $[-500, 500]\text{ km}$ with high unloaded eastern mountains ($+1750\text{ m}$), central basin ($-250\text{ m}$ dip), low western rim ($+150\text{ m}$), coastal drops at $\pm 380\text{ km}$, and analytical Calov & Greve (2005) PDD melt ($\sigma_T=5.0\text{ K}$, $f_{\rm snow}=3$, $f_{\rm ice}=8\text{ mm w.e. PDD}^{-1}$). At $\Delta\mathrm{GMT}_{\rm PI}=0.5\,^\circ\text{C}$: $V_0 = 7.410\text{ m SLE}$ (BedMachine v5: $7.42\text{ m SLE}$), $s_{\max}=3221\text{ m}$, $T_c = 2.067\,^\circ\text{C}$, and ice-free regrowth at $0.5\,^\circ\text{C}$ is $5.66\%$ ($0.419\text{ m SLE}$, eastern highland cap).
- **`G2_radial_debm` (Yelmo-REMBO-like):** Axisymmetric dome $[0, 800]\text{ km}$ (coast at $670\text{ km}$) with diurnal energy-balance melt using exact Milankovitch daily-mean TOA insolation at $72^\circ\text{N}$, $\tau_a=0.55$, $\alpha_{\rm snow}=0.80$, $\alpha_{\rm ice}=0.48$, $c_1=20\text{ W m}^{-2}\text{ K}^{-1}$, $c_2=-50\text{ W m}^{-2}$, and synoptic $\sigma=3.5\text{ K}$ (snowpack-weighted bare-ice fraction; `melt_ice = f_bare * sum(m_ice_step)` is added to `melt_snow` over the full season rather than partitioning energy strictly by bare-ice days, a slight energy double-counting absorbed into threshold calibration). At $0.5\,^\circ\text{C}$: $V_0 = 7.206\text{ m SLE}$, $s_{\max}=3123\text{ m}$, $T_c = 2.221\,^\circ\text{C}$, and ice-free regrowth at $0.5\,^\circ\text{C}$ is $0.00\%$ (binary hysteresis).

### 3.2 West Antarctic Marine Ice-Sheet PDE (`wais_misi.py`)

Coupled Arbitrary Lagrangian–Eulerian (ALE) flowline mass conservation on moving cells $[\sigma_{i-1/2} x_g(t), \sigma_{i+1/2} x_g(t)]$ with $\sigma = x/x_g(t) \in [0,1]$ (domain $L_{\max}=650\text{ km}$, catchment width $W_{\rm basin}=1115\text{ km}$, $\rho_i=917\text{ kg m}^{-3}$, $\rho_w=1028\text{ kg m}^{-3}$, $A_{\rm Glen}=2.0\times 10^{-25}\text{ Pa}^{-3}\text{ s}^{-1}$, $m=1/3$ Weertman sliding):
- Integrating $\partial_t h + \partial_x q = a$ over each moving cell gives the exact discrete conservation law
  $$\Delta\sigma\left(x_g^{n+1} h_i^{n+1} - x_g^n h_i^n\right) + \Delta t\left(q_{i+1/2} - q_{i-1/2}\right) - (x_g^{n+1}-x_g^n)\left(\sigma_{i+1/2} h_{i+1/2} - \sigma_{i-1/2} h_{i-1/2}\right) = \Delta t\, a\, \bar x_g \Delta\sigma,$$
  with $q_0=0$ at $\sigma=0$, interior flux $q = -(D_{\rm Weert} + D_{\rm SIA})\partial_x s$, 2nd-order centered grid-motion thickness $h_{i+1/2}=\frac{1}{2}(h_i+h_{i+1})$ ($\mathrm{Pe}\ll 2$), and moving grounding-line boundary flux $q_g \Delta t - \bar h_g(x_g^{n+1}-x_g^n)$ at $\sigma=1$, where $\bar h_g = \frac{1}{2}(h_f(x_g^n) + h_f(x_g^{n+1}))$ and $q_g = q_{\rm Schoof}(h_f(x_g^n), \Theta)$:
  $$q_{\rm Schoof} = \left[\frac{A_{\rm Glen}(\rho_i g)^{n+1}(1-\rho_i/\rho_w)^n}{4^n C_{\rm slide}}\right]^{\frac{1}{m+1}}\Theta^{\frac{n}{m+1}} h_f^{\frac{m+n+3}{m+1}}.$$
  Summing over all $n_x$ cells telescopes interior fluxes identically, enforcing the exact moving-grounding-line mass budget
  $$\frac{d V_{\rm grounded}}{dt} = a x_g - q_g + h_g \frac{dx_g}{dt}$$
  to Newton tolerance ($\sim 10^{-12}$–$10^{-11}$ relative error).
- The $(n_x + 1)$ unknowns $(h_0^{n+1}, \dots, h_{n_x-1}^{n+1}, x_g^{n+1})$ are solved simultaneously via bordered-tridiagonal Newton–Raphson coupled directly to the 2nd-order flotation condition $\frac{3}{2}h_{n_x-1} - \frac{1}{2}h_{n_x-2} = h_f(x_g)$ (with $C^\infty$ 1-m softplus floor at $50\text{ m}$ for terrestrial interior beds) and adaptive substepping when $|\Delta x_g| > \max(3\text{ km}, 0.6\,\Delta x)$.
- Unloaded (vacuum) Bedmap2-inspired Amundsen/Thwaites bedrock features interior highlands ($+200\text{ m}$), a deep retrograde trough ($-1550\text{ m}$ centered at $235\text{ km}$, half-width $95\text{ km}$), a coastal sill ($x_{\rm sill}=425\text{ km}$, half-width $65\text{ km}$), and offshore drop ($-1250\text{ m}$). Fixed-coordinate marine GIA ($n_{\rm bed}=300$, $\tau_{\rm GIA}=2000\text{ yr}$) includes **continuous ice-plus-seawater Archimedes loading**:
  $$\tau_{\rm GIA}\frac{\partial b}{\partial t} = -\left[b - b_{\rm free} + \frac{L(x,t)}{\rho_m}\right], \qquad L(x,t) = \begin{cases} \rho_i H(x,t), & x \le x_g(t), \\ \rho_w \max(0, -b(x,t)), & x > x_g(t), \end{cases}$$
  so $L(x_g^-) = \rho_i h_f(x_g) = \rho_w(-b(x_g)) = L(x_g^+)$ is continuous across the grounding line, eliminating discrete bed-node cliff pinning and enabling monotonic joint $(n_x, n_{\rm bed}, \Delta t)$ convergence.
- Ocean cavity anomaly lags GMT via $\tau_{\rm oc}\dot T_{\rm oc} = s_{\rm oc}T_{\rm GMT} - T_{\rm oc} + \Delta T_{\rm jump}\mathbf{1}_{T_{\rm GMT}\ge T_{\rm jump}}$ ($\tau_{\rm oc}=40\text{ yr}$, $s_{\rm oc}=0.60$). Quadratic sub-shelf melt $\dot m = 3.0 + 20.0\max(0, 0.5 + T_{\rm oc})^2\text{ m yr}^{-1}$ thins/shortens a confined 1D shelf (half-width $W_s=35\text{ km}$, max length $180\text{ km}$, wall-drag factor $F_{\rm scale}$), producing $\Theta\in[0.18, 0.98]$ via 30-iteration bisection on the monotone fixed point. Surface accumulation scales as $a(T) = 0.55\exp(\ln(1.05)\,T_{\rm GMT})\text{ m ice yr}^{-1}$.

Three recalibrated configurations (all holding steady-state ice sheets on the seaward flank of the coastal sill — 10 vs 25 kyr spinup agrees to $0.012\text{ km}$ and $0.10\%$ VAF — and showing ~84–85% VAF collapse over a ~370 km runaway MISI retreat):
- **`W1_lowTc`:** $C_{\rm slide}=5.0\times 10^6$, $b_{\rm sill}=760\text{ m}$, $F_{\rm scale}=6.5$, $W_{\rm basin}=1115\text{ km}$: $V_0=1.112\text{ m SLE}$, $x_{g0}=472.3\text{ km}$, $T_c=0.734\,^\circ\text{C}$, cooling-branch regrowth at $0\,^\circ\text{C}$ is $16.1\%$ ($0.179\text{ m SLE}$).
- **`W2_modTc`:** $C_{\rm slide}=6.2\times 10^6$, $b_{\rm sill}=790\text{ m}$, $F_{\rm scale}=9.5$, $W_{\rm basin}=1115\text{ km}$: $V_0=1.318\text{ m SLE}$, $x_{g0}=476.8\text{ km}$, $T_c=1.308\,^\circ\text{C}$, cooling-branch regrowth at $0\,^\circ\text{C}$ is $15.4\%$ ($0.203\text{ m SLE}$).
- **`W2_cav`:** `W2_modTc` plus an idealized Mode-1$\to$Mode-2 warm CDW cavity step ($\Delta T_{\rm jump}=0.80\text{ K}$ for $T_{\rm GMT}\ge 1.10\,^\circ\text{C}$): $T_c=1.099\,^\circ\text{C}$ ($-0.209\,^\circ\text{C}$ shift).

### 3.3 Standardized Overshoot Trajectories (`trajectories.py`)

Six shapes share identical $(P, D, T_{\rm post})$ parameters relative to a reference warming level $T_{\rm ref}$ ($1.5\,^\circ\text{C}$ for GrIS; $0.7\,^\circ\text{C}$ for `W1_lowTc`; $1.0\,^\circ\text{C}$ for `W2_modTc`/`W2_cav`):
`triangle_sym` (50/50), `asym_fast_up` (20/80), `asym_slow_up` (80/20), `plateau` (10% rise / 80% flat at $P$ / 10% fall), `raised_cosine` ($\sin^2$, same degree-year area above $T_{\rm ref}$ as triangle when $T_{\rm post}\le T_{\rm ref}$), and `exp_tail` (15% linear rise + exponential decay toward $T_{\rm post}$ crossing $T_{\rm ref}$ at exact $t_0+D$; defined only for $T_{\rm post} < T_{\rm ref}$). Pre-ramps are $50\text{ yr}$ (GrIS, $T_0=0.5\,^\circ\text{C}$) and $20\text{ yr}$ (WAIS, $T_0=0.0\,^\circ\text{C}$).

**Meaning of the control duration $D$ (stored as `D_crit_15` / `D_crit_ref`):**
- When $T_{\rm post} \le T_{\rm ref}$, $T(t)$ cools back across $T_{\rm ref}$ at $t_0 + D$ and continues linearly to $T_{\rm post}$, so $D$ is the **exact finite duration strictly above $T_{\rm ref}$** (verified numerically to $<0.02\text{ yr}$ at $D=500\text{ yr}$).
- When $T_{\rm ref} < T_{\rm post} < P$ (the two highest post-overshoot slices: $T_{\rm post}=1.8\,^\circ\text{C}$ in `G1_asym_pdd` and $T_{\rm post}=1.15\,^\circ\text{C}$ in `W2_modTc`), temperature never returns below $T_{\rm ref}$ after the pre-ramp, so the actual time above $T_{\rm ref}$ is infinite. Cooling stops continuously as soon as $T(t)$ reaches $T_{\rm post}$ (at $t_{\rm settle}=t_{\rm peak}+t_{\rm down}(P-T_{\rm post})/(P-T_{\rm ref})$ for piecewise-linear triangles, and analogously for `plateau` and `raised_cosine`), with no undershoot to $T_{\rm ref}$ and no upward jump. In this regime, $D$ is the **nominal (extrapolated) base width at $T_{\rm ref}$** — the duration the warming and cooling ramps (slopes $+(P-T_{\rm ref})/(\text{frac}_{\rm up}D)$ and $-(P-T_{\rm ref})/((1-\text{frac}_{\rm up})D)$) would span at $T_{\rm ref}$ if cooling were extrapolated linearly below $T_{\rm post}$. For `triangle_sym`, it sets the warming time from $T_{\rm ref}$ to $P$ as $0.5\,D$, the cooling time from $P$ to $T_{\rm post}$ as $0.5\,D\,(P-T_{\rm post})/(P-T_{\rm ref})$, the exact finite duration strictly above $T_{\rm post}$ as $D(T_{\rm post}) = D\,(P-T_{\rm post})/(P-T_{\rm ref})$, and the exact finite duration strictly above $T_c$ (since $T_{\rm post} < T_c < P$) as $D(T_c) = D\,(P-T_c)/(P-T_{\rm ref})$ (verified numerically to $<0.02\text{ yr}$).

Commitment is defined by final volume fraction $<0.5$ after equilibration ($\ge 30\text{ kyr}$ post-overshoot for GrIS, $\ge 6\text{ kyr}$ for WAIS); the critical control duration $D_{\rm crit}$ is found by 9–10 iterations of log-space bisection (half-bracket error $\pm 0.7\%$ recorded per row in CSVs), and exact $D_{\rm crit}(T_c)$ is reported alongside $D_{\rm crit}$ (`D_crit_15` / `D_crit_ref`) for every boundary point.

---

## 4. Exact Analytical Benchmarks, Mass Conservation & Bochow (2023) Check

From `data/benchmarks.json` (and Fig. 1):

| Benchmark | $n_x=40$ | $n_x=80$ (relied) | $n_x=160$ | $n_x=320$ |
|---|---:|---:|---:|---:|
| GrIS Vialov (1958) $\Delta H_{\max}$ err at $L_{\rm disc}$ (%) | $+1.916$ | $+1.003$ | $+0.511$ | $+0.262$ |
| GrIS Vialov (1958) $L_2$ rel. error | $0.06031$ | $0.03440$ | $0.01916$ | $0.01074$ |
| WAIS MISMIP EXP 1 $x_g$ vs $1231.819\text{ km}$ (%) | $-0.0044$ | $-0.0046$ | $-0.0046$ | $-0.0046$ |

- **Mass conservation (explicitly verifying $h_g\,\dot x_g$):**
  - GrIS wet-cell single-step maximum residual over 100 steps is $3.80\times 10^{-15}$ (steady-state $|V_{\rm end}-V_0|/V_0 = 4.82\times 10^{-5}$ due to slight residual 30-kyr spinup drift).
  - WAIS `W2_modTc` 5-kyr mild transient at $T=0.5\,^\circ\text{C}$ ($x_g: 476.8 \to 468.9\text{ km}$): relative error is **$6.19\times 10^{-11}$** with the exact moving-boundary budget $\int(a x_g - q_g + h_g \dot x_g)\,dt$ (omitting $h_g\dot x_g$ leaves a $7.94\times 10^{-3}$ error).
  - WAIS `W2_modTc` 2-kyr **active runaway MISI collapse** at $T=2.0\,^\circ\text{C}$ ($x_g: 476.8 \to 72.3\text{ km}$, where $\int h_g\,dx_g$ accounts for **$63.7\%$** of total grounded volume loss): relative error is **$2.24\times 10^{-12}$** with $h_g\dot x_g$ included (vs **$61.0\%$** error if $h_g\dot x_g$ is omitted).
- **Note on Vialov $L_{\rm disc}$ and MISMIP:** Because the GrIS coastal mask cuts at cell edges ($L_{\rm disc}=375.00\text{ km}$ for $n_x=40,80$ vs $381.25\text{ km}$ for $n_x=160,320$), Vialov errors against exact $L_{\rm disc}$ halve cleanly at each doubling ($O(\Delta x)$); against nominal $380\text{ km}$ they are $+1.24\%, +0.34\%, +0.68\%, +0.43\%$. For MISMIP EXP 1, the coupled ALE solver matches the exact $1231.819\text{ km}$ grounding line to $-0.0046\%$ ($\sim 56\text{ m}$, finite 25-kyr approach residual) across all $n_x = 40\text{–}320$.
- **Bochow et al. (2023) protocol comparison (`data/bochow_comparison.csv`, Fig. 3c):** Under 100-yr rise + $\Delta t_{\rm conv}$ fall to $T_{\rm post}=0.5\,^\circ\text{C}$, `G1_asym_pdd` recovers even from $P=8.0\,^\circ\text{C}$ at $\Delta t_{\rm conv}=100\text{ yr}$ (peak SLR $0.573\text{ m SLE}$), recovers up to $P=6.0\,^\circ\text{C}$ at $\Delta t_{\rm conv}=1000\text{ yr}$ (peak SLR $1.785\text{ m SLE}$), and **tips** at $(P=8.0\,^\circ\text{C}, \Delta t_{\rm conv}=1000\text{ yr}, T_{\rm post}=0.5\,^\circ\text{C})$ (`frac_end=0.0566`, peak SLR $7.029\text{ m SLE}$, final $6.991\text{ m SLE}$). `G2_radial_debm` at $\Delta t_{\rm conv}=1000\text{ yr}$ likewise recovers at $(6.0, 0.5)$ (peak $2.457\text{ m}$) and tips at $(6.0, 1.5)$ and $(8.0, 0.5)$. At $\Delta t_{\rm conv}=10{,}000\text{ yr}$, `G1` collapses for all $P\ge 3.0\,^\circ\text{C}$ ($7.08\text{–}7.41\text{ m SLE}$ peak SLR) — matching Bochow et al. (2023) qualitatively and at the right meter/century scale.

![Hysteresis loops and exact benchmark convergence](fig1_hysteresis_and_benchmarks.png)

---

## 5. Main Results

### 5.1 Three-Dimensional $(P, D, T_{\rm post})$ Commitment Boundaries & Recoverable Transient SLR

Representative symmetric-triangle values from `data/boundaries_gris.csv` and `data/boundaries_wais.csv` (durations $D_{\rm crit}(T_c)$ are time strictly above each model's exact $T_c$; peak transient SLR is evaluated at $0.9\,D_{\rm crit}$, inside the recovering region; Fig. 2 and Fig. 3b):

**Greenland `G1_asym_pdd` ($T_c=2.067\,^\circ\text{C}$, $V_0=7.410\text{ m SLE}$, `frac_lo`–`frac_hi` spans $0.67\text{–}1.00$ vs $0.05\text{–}0.07$):**

| $T_{\rm post}$ (°C) | $P=2.3$ | $P=3.0$ | $P=4.0$ | $P=6.0$ | $P=8.0$ | Peak SLR at $0.9D_{\rm crit}$, $P=8$ (m) |
|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $3103$ yr | $2638$ yr | $1950$ yr | $1081$ yr | $642$ yr | $2.45$ |
| $0.5$ | $3103$ yr | $2560$ yr | $1784$ yr | $960$ yr | $545$ yr | $1.99$ |
| $1.0$ | $3058$ yr | $2413$ yr | $1608$ yr | $791$ yr | $443$ yr | $1.72$ |
| $1.5$ | $3013$ yr | $2111$ yr | $1287$ yr | $597$ yr | $324$ yr | $1.22$ |
| $1.8$ | $2675$ yr | $1690$ yr | $1015$ yr | $464$ yr | $241$ yr | $1.00$ |

- Raising $T_{\rm post}$ from $0.0$ to $1.8\,^\circ\text{C}$ ($0.27\,^\circ\text{C}$ below $T_c$) cuts $D_{\rm crit}(T_c)$ at $P=8\,^\circ\text{C}$ by **$62.5\%$** ($642 \to 241\text{ yr}$) and reduces the maximum recoverable transient SLR from **$2.45\text{ m}$ to $1.00\text{ m SLE}$** (at $T_{\rm post}=1.8\,^\circ\text{C}$, the exact finite duration above $T_{\rm post}$ spans $D_{\rm crit}(1.8\,^\circ\text{C}) = 5734 \to 252\text{ yr}$ across $P=2.3\to 8.0\,^\circ\text{C}$, and $0.9\,D_{\rm crit}$ peak SLR stays tightly bounded at $0.94\text{–}1.00\text{ m SLE}$).
- `G1_asym_pdd` exhibits **intermediate stable/long-lived states** right below full collapse (`frac_lo = 0.674` at $(2.3,0.5)$, `0.760` at $(4.0,1.0)$, `0.819` at $(2.3,1.5)$), analogous to `PISM-dEBM` in Bochow et al. (2023), whereas `G2_radial_debm` exhibits pure binary collapse (`0.94–1.00` $\to$ `0.00`).
- Once matched on $T_c$, `G2_radial_debm` ($T_c=2.221\,^\circ\text{C}$) gives similar $D_{\rm crit}(T_c)$ (at $P=7.0\,^\circ\text{C}, T_{\rm post}=0.5\,^\circ\text{C}$: $658\text{ yr}$; at $T_{\rm post}=1.5\,^\circ\text{C}$: $496\text{ yr}$), but allows larger recoverable transient SLR ($2.72\text{ m SLE}$ at $P=7, T_{\rm post}=0.5$). At $P=2.4\,^\circ\text{C}$ ($\Delta P=0.18\,^\circ\text{C}$), `G2` exceeded the search ceiling $D_{1.5}>20{,}000\text{ yr}$ ($D_{T_c}>3971\text{ yr}$), reported as `above_hi`.

**West Antarctica (recalibrated coupled-ALE `W1_lowTc`, `W2_modTc`, `W2_cav`; all 54 points bracketed):**

| Model ($T_c$, $V_0$) | $T_{\rm post}$ (°C) | Low $P$ | Mid $P$ | High $P$ | Peak SLR at $0.9D_{\rm crit}$ (m) |
|---|---:|---:|---:|---:|---:|
| `W1_lowTc` ($0.734\,^\circ\text{C}$, $1.11\text{ m}$) | $0.00$ | $1635$ yr ($P=0.9$) | $495$ yr ($P=2.2$) | $228$ yr ($P=4.0$) | $0.27\text{–}0.31$ |
| `W1_lowTc` | $0.60$ | $1591$ yr ($P=0.9$) | $443$ yr ($P=2.2$) | $204$ yr ($P=4.0$) | $0.25\text{–}0.29$ |
| `W2_modTc` ($1.308\,^\circ\text{C}$, $1.32\text{ m}$) | $0.00$ | $1210$ yr ($P=1.5$) | $627$ yr ($P=2.8$) | $288$ yr ($P=5.0$) | $0.33\text{–}0.37$ |
| `W2_modTc` | $1.15$ | $1177$ yr ($P=1.5$) | $539$ yr ($P=2.8$) | $251$ yr ($P=5.0$) | $0.31\text{–}0.36$ |
| `W2_cav` ($1.099\,^\circ\text{C}$, $1.32\text{ m}$) | $0.50$ | $397$ yr ($P=1.4$) | $300$ yr ($P=2.5$) | $222$ yr ($P=3.8$) | $0.33\text{–}0.36$ |

Three sharp structural contrasts between WAIS and GrIS (note that restoring the exact $+h_g\,\dot x_g$ ungrounding flux shortens WAIS critical durations by ~35–44% across moderate-to-high peaks relative to omitting it, and eliminates the spurious non-monotonicity previously seen in `W2_modTc`):
1. **Weaker $T_{\rm post}$ leverage in WAIS:** Raising $T_{\rm post}$ from $0.0$ to $0.6\,^\circ\text{C}$ (`W1`, at $P=4.0\,^\circ\text{C}$) or $1.15\,^\circ\text{C}$ (`W2`, at $P=5.0\,^\circ\text{C}$) trims $D_{\rm crit}(T_c)$ by only **$10.5\text{–}12.9\%$** ($228\to 204\text{ yr}$ in `W1`; $288\to 251\text{ yr}$ in `W2`, vs **$62.5\%$** in GrIS `G1`), because commitment occurs as soon as the grounding line retreats across the sill onto the steep retrograde slope, where self-reinforcing MISI ($q_{\rm Schoof}\propto h_f^{4.75}$) takes over.
2. **Warm-cavity Mode-2 collapse cuts safe duration sharply:** Adding the $0.80\text{ K}$ cavity step at $1.10\,^\circ\text{C}$ (`W2_cav` vs `W2_modTc`) cuts $D_{\rm crit}(T_c)$ at $P=1.8\,^\circ\text{C}, T_{\rm post}=0.5\,^\circ\text{C}$ from $1083$ to **$360\text{ yr}$ ($-66.7\%$)** and $D_{\rm crit}(1.5\,^\circ\text{C})$ from $661$ to **$154\text{ yr}$ ($-76.6\%$)**.
3. **Monotonic WAIS boundaries and smooth hysteresis:** With the corrected mass budget and continuous seawater-loaded GIA, both the WAIS equilibrium warm branches (`W2_modTc`: `1.000 -> 0.998 -> 0.957 -> 0.898 -> 0.869 -> 0.143`) and all `D_crit(T_c)` curves (`W2_modTc` at $T_{\rm post}=0$: $1210 \to 1083 \to 852 \to 627 \to 415 \to 288\text{ yr}$) decrease monotonically with warming.

![3D overshoot boundaries across GrIS and WAIS](fig2_overshoot_boundaries.png)

### 5.2 Power-Law Scaling Against the Inverse-Square Fold Law ($\beta = 0.5$): Both Duration Definitions

Fitting $D_{\rm crit} = C\,(P - T_c)^{-\beta}$ (`data/scaling_fits.json`) must distinguish between the **bisected control duration** $D_{\rm crit,ref}$ (exact time above $T_{\rm ref}$ when $T_{\rm post}\le T_{\rm ref}$, and nominal extrapolated base width at $T_{\rm ref}$ when $T_{\rm post} > T_{\rm ref}$; Section 3.3) and the **exact finite duration above threshold** $D_{\rm crit}(T_c) = D_{\rm crit,ref}\,(P - T_c)/(P - T_{\rm ref})$:

| Model ($T_{\rm ref}, T_c$) | $T_{\rm post}$ (°C) | $\beta_{\rm all}$ ($D_{T_c}$ / $D_{\rm ref}$) | $\beta_{\rm near}$, $\Delta P\le 1.2$ ($D_{T_c}$ / $D_{\rm ref}$) | $\beta_{\rm far}$, $\Delta P\ge 1.5$ ($D_{T_c}$ / $D_{\rm ref}$) |
|---|---:|---:|---:|---:|
| `G1_asym_pdd` ($1.50, 2.067$) | $0.0$ / $0.5$ / $1.8^*$ | $0.461$ / $0.805$ ; $0.512$ / $0.855$ ; $0.721$ / $1.064$ | $0.115$ / $0.667$ ; $0.136$ / $0.688$ ; $0.328$ / $0.880$ | **$0.989$ / $1.137$ ; $1.054$ / $1.202$ ; $1.278$ / $1.425$** |
| `G2_radial_debm` ($1.50, 2.221$) | $0.0$ / $0.5$ / $1.5$ | $0.546$ / $0.863$ ; $0.581$ / $0.898$ ; $0.692$ / $1.009$ | — | **$1.011$ / $1.177$ ; $1.066$ / $1.232$ ; $1.230$ / $1.396$** |
| `W1_lowTc` ($0.70, 0.734$) | $0.0$ / $0.35$ / $0.6$ | $0.670$ / $0.726$ ; $0.677$ / $0.734$ ; $0.697$ / $0.754$ | $0.454$ / $0.545$ ; $0.463$ / $0.554$ ; $0.497$ / $0.588$ | **$0.973$ / $0.985$ ; $1.011$ / $1.023$ ; $0.973$ / $0.985$** |
| `W2_modTc` ($1.00, 1.308$) | $0.0$ / $0.5$ / $1.15^*$ | $0.490$ / $0.780$ ; $0.491$ / $0.781$ ; $0.530$ / $0.820$ | $0.218$ / $0.655$ ; $0.218$ / $0.655$ ; $0.282$ / $0.719$ | **$0.929$ / $1.022$ ; $0.929$ / $1.022$ ; $0.894$ / $0.986$** |
| `W2_cav` ($1.00, 1.099$) | $0.0$ / $0.5$ / $0.9$ | $0.255$ / $0.369$ ; $0.260$ / $0.374$ ; $0.268$ / $0.382$ | $0.114$ / $0.295$ ; $0.114$ / $0.295$ ; $0.130$ / $0.311$ | — |

$^*$On the two $T_{\rm post} > T_{\rm ref}$ slices, $D_{\rm ref}$ is the nominal extrapolated base width at $T_{\rm ref}$ (actual time above $T_{\rm ref}$ is infinite). Fitting against the exact finite duration strictly above $T_{\rm post}$, $D_{\rm crit}(T_{\rm post}) = D_{\rm ref}(P - T_{\rm post})/(P - T_{\rm ref})$, gives intermediate exponents (`data/scaling_fits.json`): `G1` ($T_{\rm post}=1.8\,^\circ\text{C}$) $\beta_{\rm all}=0.933, \beta_{\rm near}=0.701, \beta_{\rm far}=1.354$; `W2` ($T_{\rm post}=1.15\,^\circ\text{C}$) $\beta_{\rm all}=0.713, \beta_{\rm near}=0.572, \beta_{\rm far}=0.944$.

Two strict conclusions supported under both definitions:
1. **Near-threshold flattening is definition- and protocol-dependent (NOT a universal departure from $\beta = 0.5$):** Multiplying $D_{\rm crit,ref}$ by $(P - T_c)/(P - T_{\rm ref})$ analytically shifts the local log-slope by $-(T_c - T_{\rm ref})/(P - T_{\rm ref})$, reducing near-threshold exponents by $\sim 0.4\text{–}0.55$ whenever $T_{\rm ref} < T_c$. Thus at $T_{\rm post}=0$ ($\Delta P \le 1.2\,^\circ\text{C}$), `G1` gives $\beta_{\rm near}=0.115$ against $D_{\rm crit}(T_c)$ but **$0.667$** against $D_{\rm crit}(T_{\rm ref})$, and `W2_modTc` gives $0.218$ against $D_{\rm crit}(T_c)$ but **$0.655$** against $D_{\rm crit}(T_{\rm ref})$ (while `W1_lowTc`, where $T_c - T_{\rm ref} = 0.034\,^\circ\text{C}$ is tiny, sits right around $0.5$: $0.454$ vs $0.545$). Note also that even a direct $T_{\rm ref}=T_c$ triangle test on `G1` ($T_{\rm post}=0$) yields $\beta_{\rm near}=0.157$ because continuing the cooling ramp below $T_c$ at slope $(P-T_c)/(D/2)$ stretches the post-$T_c$ cooling tail as $(P-T_c)^{-1}$. Accordingly, across the four non-cavity models, **we do not claim a definition-independent near-threshold flattening below $0.5$**; only the step-forced `W2_cav` model stays flat under both definitions ($\beta_{\rm near} = 0.11\text{–}0.13$ for $D_{T_c}$, $0.30\text{–}0.31$ for $D_{\rm ref}$) because the imposed $0.80\text{ K}$ ocean-cavity jump triggers a large forcing discontinuity immediately above $T_c = 1.10\,^\circ\text{C}$.
2. **Large-overshoot steepening ($\beta_{\rm far} > 0.5$) holds robustly under BOTH definitions:** For $\Delta P \ge 1.5\,^\circ\text{C}$, every non-cavity model enters an ablation/melt-rate-limited regime substantially steeper than the fold law $\beta = 0.5$: GrIS reaches $\beta_{\rm far} = 0.99\text{–}1.28$ ($D_{T_c}$) and $1.14\text{–}1.43$ ($D_{\rm ref}$), and WAIS reaches $\beta_{\rm far} = 0.89\text{–}1.01$ ($D_{T_c}$) and $0.99\text{–}1.02$ ($D_{\rm ref}$) — and $0.94\text{–}1.35$ for $D_{\rm crit}(T_{\rm post})$ on the two $T_{\rm post} > T_{\rm ref}$ slices — roughly **$1.8\text{–}2.9\times$ steeper** than $\beta = 0.5$ (consistent with the ablation/mean-overshoot scaling noted in Willeit et al. 2026). Extrapolating a $\beta = 0.5$ fold law from modest overshoots therefore **overestimates** safe overshoot duration at high peak warming under every duration definition tested.
- **Refined-grid verification ($n_x=160$ for GrIS):** Recomputing `G1` at $P=4.0, 8.0\,^\circ\text{C}$ confirms both the $T_{\rm post}$ shift ($T_{\rm post}=1.5/0.5$ ratio $0.700$ at $P=4$, $0.577$ at $P=8$) and the steep large-overshoot slope ($4\to 8\,^\circ\text{C}$ chord exponent $1.083$ at $T_{\rm post}=0.5$ and $1.256$ at $T_{\rm post}=1.5$).

### 5.3 Trajectory-Shape Dependence (`data/shapes.csv`, Fig. 3a)

Comparing all 6 shapes at matched $(P, D_{\rm ref}, T_{\rm post})$ across 7 `(model, P, T_post)` cases reveals three quantitative patterns:

| Case (`model, P, T_post`) | `slr_peak_90` min–max (m SLE) | `slr_peak_90` spread | `plateau` vs `tri`: $\Delta D_{\rm crit}(T_c)$ | `plateau` vs `tri`: $\Delta\text{deg-yr}(T_c)$ | `asym_fast` vs `asym_slow` $D_{\rm crit}(T_c)$ |
|---|---:|---:|---:|---:|---:|
| `G1 (3.0, 0.5)` | $1.220\text{–}1.898$ | $+55.6\%$ | $-12.9\%$ | $+62.4\%$ | $2449$ vs $2841$ yr ($-13.8\%$) |
| `G1 (4.0, 0.5)` | $1.527\text{–}1.938$ | $+26.9\%$ | $-32.8\%$ | $+23.5\%$ | $1731$ vs $1921$ yr ($-9.9\%$) |
| `G1 (4.0, 1.5)` (5 shapes) | $1.199\text{–}1.208$ | $+0.8\%$ | $-40.4\%$ | $+9.6\%$ | $1325$ vs $1268$ yr ($+4.6\%$) |
| `G2 (4.0, 0.5)` | $2.061\text{–}2.695$ | $+30.7\%$ | $-26.9\%$ | $+35.2\%$ | $1641$ vs $1691$ yr ($-2.9\%$) |
| `W2 (2.0, 0.5)` | $0.354\text{–}0.386$ | $+9.1\%$ | $-18.8\%$ | $+50.5\%$ | $1047$ vs $924$ yr ($+13.3\%$) |
| `W2 (2.5, 0.5)` | $0.353\text{–}0.379$ | $+7.4\%$ | $-29.7\%$ | $+29.0\%$ | $783$ vs $700$ yr ($+11.7\%$) |
| `W2 (2.5, 1.0)` (5 shapes) | $0.328\text{–}0.342$ | $+4.3\%$ | $-31.6\%$ | $+25.4\%$ | $751$ vs $645$ yr ($+16.5\%$) |

1. **Peak transient SLR at $0.9\,D_{\rm crit}$ is NOT invariant across trajectory shapes:** Across all 6 shapes, `slr_peak_90` varies by **up to $+55.6\%$** (`G1 (3.0, 0.5)`: $1.220\text{ m}$ for `exp_tail` vs $1.898\text{ m}$ for `plateau`), $+26.9\%$ in `G1 (4.0, 0.5)`, $+30.7\%$ in `G2 (4.0, 0.5)`, and $+7.4\text{–}9.1\%$ in `W2` at $T_{\rm post}=0.5\,^\circ\text{C}$. Tight clustering occurs **only** in the narrow-margin high-$T_{\rm post}$ cases where $T_{\rm post}=T_{\rm ref}$ (`exp_tail` undefined): `G1 (4.0, 1.5)` ($1.199\text{–}1.208\text{ m}$, $+0.8\%$) and `W2 (2.5, 1.0)` ($0.328\text{–}0.342\text{ m}$, $+4.3\%$). We therefore **do not** interpret commitment as a shape-invariant scalar critical mass loss $\Delta V_{\rm crit}(T_{\rm post})$; spatial ice geometry, GIA state, and post-peak tail duration all shift the transient SLR reached at $0.9\,D_{\rm crit}$.
2. **Asymmetry sign reversal:** At wide return margins in GrIS (`G1 (3.0, 0.5)` and `(4.0, 0.5)`), `asym_fast_up` (20/80, long cooling tail) is **stricter** than `asym_slow_up` (80/20) by $9.9\text{–}13.8\%$ in $D_{\rm crit}(T_c)$. At narrow GrIS return margins (`G1 (4.0, 1.5)`) and across all three WAIS `W2` cases, the sign **flips**: `asym_slow_up` is stricter ($1268$ vs $1325\text{ yr}$ in `G1`; $700$ vs $783\text{ yr}$, $-10.5\%$, in `W2 (2.5, 0.5)`), because prolonged pre-peak warming thins the shelf and advances retreat before the peak arrives.
3. **Plateau vs exponential tail:** Across all 7 cases, `plateau` shortens $D_{\rm crit}(T_c)$ by **$12.9\text{–}40.4\%$** relative to `triangle_sym` (`12.9–40.4%` in GrIS, `18.8–31.6%` in WAIS) while requiring **$9.6\text{–}62.4\%$ more** excess degree-years above $T_c$ (`9.6–62.4%` in GrIS, `25.4–50.5%` in WAIS; e.g., `G1 (3.0, 0.5)`: $1941$ vs $1195\text{ K yr}$, $+62.4\%$; `G1 (4.0, 1.5)`: $1364$ vs $1244\text{ K yr}$, $+9.6\%$). In GrIS, `exp_tail` requires the **lowest** excess degree-years above $T_c$ ($-17.1\%$ at `G1 (3.0, 0.5)`, $-16.7\%$ at `G1 (4.0, 0.5)`, $-10.7\%$ at `G2 (4.0, 0.5)`) because its slow tail keeps forcing elevated during recovery; in recalibrated WAIS `W2` (where $T_{\rm post}$ has weak leverage), `exp_tail` matches `triangle_sym` within $+1\text{–}3\%$ while `asym_slow_up` yields the lowest excess degree-years ($-4.1\%$).

![Trajectory shapes, transient SLR, and Bochow comparison](fig3_shapes_and_transient_slr.png)

### 5.4 Physical-Response Sensitivities (`data/sensitivities_*.csv`, Fig. 4a–b)

**GrIS `G1_asym_pdd` (baseline $V_0=7.41\text{ m}$, $T_c=2.07\,^\circ\text{C}$, $D_{\rm crit}(4.0,0.5)=2306.5\text{ yr}$ above $1.5\,^\circ\text{C}$):**
- **GIA timescale:** Instant rebound ($\tau_{\rm GIA}=0$) raises $T_c\to 2.31\,^\circ\text{C}$ and $D_{\rm crit}\to 5705\text{ yr}$ ($+147\%$); $1\text{ kyr}\to 3150\text{ yr}$; $10\text{ kyr}\to 2018\text{ yr}$; rigid bed ($\tau_{\rm GIA}=\infty$) drops $T_c\to 1.27\,^\circ\text{C}$ and $D_{\rm crit}\to 625\text{ yr}$ ($-73\%$).
- **Snow/ice albedo shift:** Removing bare-ice melt contrast ($f_{\rm ice}=f_{\rm snow}=3\text{ mm/PDD}$) raises $T_c$ by **$+1.39\,^\circ\text{C}$** (to $3.46\,^\circ\text{C}$, $D_{\rm crit}>20{,}000\text{ yr}$); raising $f_{\rm ice}=10.5$ drops $T_c\to 1.68\,^\circ\text{C}$ ($D_{\rm crit}=1456\text{ yr}$).
- **Arctic amplification, ice viscosity, lapse rate:** `amp_jja` $1.00/1.45 \implies T_c=2.37/1.78\,^\circ\text{C}$ ($D_{\rm crit}=3343/1591\text{ yr}$); $E_{\rm SIA}=1.0/6.0 \implies T_c=2.63/1.71\,^\circ\text{C}$ ($D_{\rm crit}=4845/1478\text{ yr}$). At `lapse_5.0`, Greenland fails to sustain a full dome at present-day $0.5\,^\circ\text{C}$ ($V_0=0.37\text{ m}$), leaving only the East-Greenland residual cap ($T_c=2.83\,^\circ\text{C}$, $D_{\rm crit}>20{,}000\text{ yr}$; omitted from Fig. 4a ratio bars); at `lapse_7.0`, $T_c=3.45\,^\circ\text{C}$ ($D_{\rm crit}=12{,}163\text{ yr}$).
- **Elevation-coupled Clausius–Clapeyron $\gamma_P$:** Stronger $\gamma_P$ ($0\%\to 3.6\%\to 7\%\text{ K}^{-1}$) *lowers* $T_c$ ($2.31\to 2.07\to 1.86\,^\circ\text{C}$, $D_{\rm crit}=2756\to 2306\to 2048\text{ yr}$) because above the $1500\text{ m}$ reference height the lapse-rate cooling term dries the summit interior ($V_0: 7.70\to 7.41\to 7.17\text{ m SLE}$), thinning the initial ice sheet.

**WAIS `W2_modTc` (recalibrated baseline $V_0=1.318\text{ m}$, $x_{g0}=476.8\text{ km}$, $T_c=1.305\,^\circ\text{C}$, $D_{\rm crit}(2.5,0.5)=918.9\text{ yr}$ above $1.0\,^\circ\text{C}$):**
- **Low-viscosity GIA vs rigid loaded bed:** $\tau_{\rm GIA}=250\text{ yr}$ raises $T_c$ to **$1.91\,^\circ\text{C}$** ($+0.61\,^\circ\text{C}$, $D_{\rm crit}=2669\text{ yr}$, qualitatively consistent with Feldmann et al. 2025 without elastic flexural R-tipping); $1\text{ kyr}\to 1.53\,^\circ\text{C}$ ($D_{\rm crit}=1027\text{ yr}$); $5\text{ kyr}\to 1.10\,^\circ\text{C}$ ($811\text{ yr}$); and freezing the present-day loaded bed (`tau_gia_inf_loaded`, $V_0=1.318\text{ m}$) drops $T_c\to 0.90\,^\circ\text{C}$ ($D_{\rm crit}=823\text{ yr}$, $-10.5\%$). *(For comparison, `tau_gia_inf_rigid` initialized on the unloaded vacuum bed $b=b_{\rm free}$ gives $V_0=2.83\text{ m}, T_c\ge 3.5\,^\circ\text{C}$.)*
- **Ocean/shelf controls:** `s_oc` $0.45/0.80 \implies T_c=1.80/0.96\,^\circ\text{C}$ ($D_{\rm crit}=2109/479\text{ yr}$); `gamma_melt=12/32` $\implies T_c=2.00/0.83\,^\circ\text{C}$ ($3108/429\text{ yr}$); `shelf_W=25/50 km` $\implies T_c=1.94/0.78\,^\circ\text{C}$ ($2706/406\text{ yr}$).
- **Ocean lag $\tau_{\rm oc}$ & snowfall $\gamma_{\rm acc}$:** Varying $\tau_{\rm oc}$ from $0$ to $200\text{ yr}$ leaves $T_c$ invariant ($1.305\text{–}1.312\,^\circ\text{C}$) and lengthens $D_{\rm crit}(2.5,0.5)$ from $894$ to $1085\text{ yr}$ ($+21.4\%$). Increasing snowfall sensitivity $0\%\to 5\%\to 10\%\text{ K}^{-1}$ raises $T_c$ ($1.20\to 1.31\to 1.43\,^\circ\text{C}$) and $D_{\rm crit}$ ($811\to 919\to 1055\text{ yr}$, $+30.1\%$).

---

## 6. Numerical Convergence & Refinements Beyond Relied Setting

From `data/convergence.csv` (Fig. 4c), testing both `GrIS G1 (4.0, 0.5)` and `WAIS W2 (2.5, 0.5)` with **joint grid, bed-grid, and time-step refinements beyond the relied $n_x=80$ setting**:

| Model | Tag | $n_x$ | $\Delta t_{\rm ov}/\Delta t_{\rm tail}$ (yr) | $t_{\rm total}$ (kyr) | $n_{\rm seas}$ or $n_{\rm bed}$ | $V_0$ (m SLE) | $D_{\rm crit,ref}$ (yr) | vs $n_x=240$ |
|---|---|---:|---|---:|---:|---:|---:|---:|
| `G1` | coarse | 40 | 50 / 400 | 40 | 24 | 7.382 | 2935.7 | $+39.7\%$ |
| `G1` | **relied** | **80** | **25 / 200** | **40** | **24** | **7.410** | **2315.0** | **$+10.1\%$** |
| `G1` | refined_1 | 160 | 12.5 / 100 | 40 | 24 | 7.399 | 2165.4 | $+3.0\%$ |
| `G1` | refined_2_beyond | 240 | 6.25 / 50 | 40 | 24 | 7.402 | 2102.1 | $0.0\%$ |
| `G1` | horizon 25 / 80 kyr | 80 | 25 / 200 | 25 / 80 | 24 | 7.410 | 2315.0 / 2315.0 | — |
| `G1` | $n_{\rm seas}=12 / 48$ | 80 | 25 / 200 | 40 | 12 / 48 | 7.410 | 2315.0 / 2315.0 | — |
| `W2` | coarse (joint) | 40 | 5.0 / 20 | 10 | 150 | 1.3179 | 909.4 | $-0.69\%$ |
| `W2` | **relied (joint)** | **80** | **2.5 / 10** | **10** | **300** | **1.3183** | **915.7** | **$0.00\%$** |
| `W2` | refined_1 (joint) | 160 | 1.25 / 5 | 10 | 600 | 1.3186 | 915.7 | $0.00\%$ |
| `W2` | refined_2_beyond (joint) | 240 | 0.625 / 2.5 | 10 | 900 | 1.3187 | 915.7 | $0.00\%$ |
| `W2` | horizon 6 / 20 kyr | 80 | 2.5 / 10 | 6 / 20 | 300 | 1.3183 | 915.7 / 915.7 | — |
| `W2` | $n_{\rm bed}=150 / 600$ | 80 | 2.5 / 10 | 10 | 150 / 600 | 1.3182 / 1.3183 | 909.4 / 915.7 | $-0.69\% / 0.00\%$ |

**Discretization error bars:** Horizon length ($25\text{–}80\text{ kyr}$ GrIS, $6\text{–}20\text{ kyr}$ WAIS) and seasonal quadrature ($12\text{–}48$) have zero effect to 5 digits (likewise, extending the horizon to $80\text{ kyr}$ at `G1 (2.3/8.0, 1.8)` and $25\text{ kyr}$ at `W2 (1.5/5.0, 1.15)` leaves the $T_{\rm post} > T_{\rm ref}$ boundaries unchanged to 5 digits). For `G1`, spatial refinement produces an absolute discretization offset at $n_x=80$ of **$+10.1\%$** relative to $n_x=240$ ($+3.0\%$ at $n_x=160$). For recalibrated coupled-ALE `W2_modTc` with continuous seawater-loaded GIA, refining $(n_x, n_{\rm bed}, \Delta t)$ jointly from $(40, 150, 5/20)$ through $(80, 300, 2.5/10)$ and $(160, 600, 1.25/5)$ to $(240, 900, 0.625/2.5)$ converges monotonically in $V_0$ ($1.3179\to 1.3183\to 1.3186\to 1.3187\text{ m SLE}$) and $0.9 D_{\rm crit}$ peak SLR ($0.3759\to 0.3720\to 0.3702\to 0.3696\text{ m SLE}$), while $D_{\rm crit,ref}$ matches **$915.69\text{ yr}$** identically across `relied`, `refined_1`, and `refined_2_beyond` (within the $\pm 0.35\%$ 10-iteration bisection tolerance; even `coarse` is within $-0.69\%$). Independent `n_bed` checks up to `n_bed=1200` at $n_x=80$ confirm $V_0=1.3182\text{–}1.3183\text{ m SLE}$ and $x_{g0}=476.70\text{–}476.99\text{ km}$, and extending spinup from 10 to 25 kyr shifts $x_{g0}$ by only $0.012\text{ km}$ ($V_0: 1.3176\to 1.3189\text{ m SLE}$, $+0.10\%$).

![Physical-response sensitivities and numerical convergence](fig4_sensitivities_and_convergence.png)

---

## 7. Weakest Step & Remaining Limitations

**Weakest step:** Reduction of 3D ice-sheet–ocean–atmosphere dynamics to **1D idealized geometries and parameterized boundary conditions** (specifically, WAIS `W1`/`W2`'s 1D confined-shelf buttressing scaling `shelf_F_scale` and idealized Amundsen sill-trough profile, and GrIS's $+10.1\%$ $n_x=80$ discretization offset and omission of 3D outlet-glacier discharge, polar-amplification spatial pattern changes, and multi-millennial orbital insolation forcing). Quantitative absolute years $D_{\rm crit}$ reported here are therefore **model-conditional boundaries for the calibrated 1D PDEs**, not operational policy deadlines for the real Greenland or West Antarctic ice sheets.

---

## 8. Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u run_gris_wais.py --workers 2
python3 make_figures.py
```

(`run_gris_wais.py` also supports `--wais-only`, `--tpost-above-tref-only`, and `--from-section N` to rerun targeted subsets while reusing unchanged CSVs. Runtime on 2 CPU cores, $<400\text{ MB}$ RAM: ~2.5 min for `T_post > T_ref` boundary rows + scaling fits, ~30 min for WAIS + scaling fits, ~65 min full GrIS + WAIS run from scratch.)
Files in this folder: `README.md`, `solution.md`, `result.json`, `gris_sia.py`, `wais_misi.py`, `trajectories.py`, `run_gris_wais.py`, `make_figures.py`, `data/{benchmarks.json, scaling_fits.json, hysteresis.csv, boundaries_gris.csv, boundaries_wais.csv, bochow_comparison.csv, shapes.csv, sensitivities_gris.csv, sensitivities_wais.csv, convergence.csv}`, and `fig1`–`fig4` PNGs.
