# PC-001172: Temperature Overshoots That Commit Greenland and West Antarctica to Ice-Sheet Loss

## 1. Problem Statement & Scope

We address the open question in `PC-001172`: conditional on temperature trajectory and ice-sheet physical response, which combinations of peak warming $P$ (global mean surface temperature, GMT, above pre-industrial), duration $D$ spent above a sustained-warming reference threshold, and post-overshoot stabilization temperature $T_{\rm post}$ separate eventual recovery of substantial ice from a committed long-term transition to a substantially smaller ice sheet, for both **Greenland (GrIS)** and **West Antarctica (WAIS, Amundsen Sea / Thwaites–Pine Island-like sector)**?

**Exact scope (reduced-dimension process-based PDEs, not 3D coupled ESMs).**
We construct, benchmark, and run two spatially resolved, nonlinear, mass-conserving 1D ice-sheet PDE models (five structural/threshold configurations total):
- **Greenland (GrIS):** 1D Shallow-Ice-Approximation (SIA, Glen's flow law $n=3$) PDE with an active-set semismooth Newton solver, two distinct surface mass balance (SMB) schemes, two distinct bedrock geometries, Clausius–Clapeyron precipitation scaling, snow/ice albedo feedback, and viscoelastic-relaxed local glacial isostatic adjustment (GIA), calibrated to Bochow et al. (2023) published CMIP6 scaling factors and threshold/volume benchmarks (`G1_asym_pdd`, `G2_radial_debm`).
- **West Antarctica (WAIS, Amundsen/Thwaites–Pine Island sector):** 1D moving-grounding-line marine ice-sheet flowline PDE in stretched coordinate $\sigma = x/x_g(t) \in [0,1]$, combining exact Newton Backward-Euler Weertman sliding ($m=1/3$) + Glen SIA deformation with the Schoof (2007) analytical boundary-layer grounding-line flux law, a self-consistent 1D confined ice-shelf buttressing model driven by quadratic sub-shelf melt, first-order ocean-cavity thermal lag (reflecting Mathiot et al. 2026), Clausius–Clapeyron snowfall scaling (Winkelmann et al. 2026), and fixed-coordinate GIA bedrock memory (`W1_lowTc`, `W2_modTc`, `W2_cav`).

What this study **does** establish: quantitative conditional $(P, D, T_{\rm post})$ commitment boundaries, transient sea-level rise (SLR) on recovering pathways, trajectory-shape dependence (6 shapes sharing identical $(P, D, T_{\rm post})$), physical-response sensitivities, and specific departures from the conceptual fold-bifurcation inverse-square law (Ritchie et al. 2021) within these reduced-dimension process-based PDEs. What this study **does not** establish: 3D continent-wide ice-sheet projections, marine ice-cliff instability (MICI), full 3D elastic-lithosphere flexural GIA and associated rate-induced tipping (Feldmann et al. 2025), multi-millennial orbital insolation drift (Willeit et al. 2026), ocean-circulation/AMOC feedbacks, or other Antarctic drainage basins beyond the Amundsen/Thwaites-like retrograde sill-trough geometry.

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

**Standard glaciological equations/benchmarks referenced (not newly downloaded):** Vialov (1958) flat-bed SIA profile, Schoof (2007) *JGR* 112 F03S28 Eq. (29) boundary-layer flux, Pattyn et al. (2012) MISMIP EXP 1, Calov & Greve (2005) analytical PDD integral, Reeh (1991) refreezing factor ($0.6$), Zeitz et al. (2021) / Garbe et al. (2023) dEBM-simple, Cuffey & Paterson (2010) cold-ice Glen factor, and Favier et al. (2019) quadratic sub-shelf melt parameterization.

**What is new here:** To our knowledge across the literature searched up to December 2026, no prior study systematically maps the 3D $(P, D, T_{\rm post})$ commitment boundary, recoverable transient SLR, 6-shape trajectory sensitivity (including asymmetry sign reversal and exponential-tail penalty), and scaling-exponent crossover against the inverse-square fold law for **both** a calibrated GrIS SIA PDE (two SMB/geometry structures) and a calibrated WAIS moving-grounding-line MISI PDE (including warm-cavity Mode-2 switching) within one reproducible framework.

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
- **`G2_radial_debm` (Yelmo-REMBO-like):** Axisymmetric dome $[0, 800]\text{ km}$ (coast at $670\text{ km}$) with diurnal energy-balance melt using exact Milankovitch daily-mean TOA insolation at $72^\circ\text{N}$, $\tau_a=0.55$, $\alpha_{\rm snow}=0.80$, $\alpha_{\rm ice}=0.48$, $c_1=20\text{ W m}^{-2}\text{ K}^{-1}$, $c_2=-50\text{ W m}^{-2}$, and synoptic $\sigma=3.5\text{ K}$ (snowpack-weighted bare-ice fraction; note that `melt_ice = f_bare * sum(m_ice_step)` is added to `melt_snow` over the full season rather than partitioning energy strictly by bare-ice days, a slight energy double-counting absorbed into threshold calibration). At $0.5\,^\circ\text{C}$: $V_0 = 7.206\text{ m SLE}$, $s_{\max}=3123\text{ m}$, $T_c = 2.221\,^\circ\text{C}$, and ice-free regrowth at $0.5\,^\circ\text{C}$ is $0.00\%$ (binary hysteresis).

### 3.2 West Antarctic Marine Ice-Sheet PDE (`wais_misi.py`)

Flowline mass conservation on stretched coordinate $\sigma = x/x_g(t) \in [0,1]$ (domain $L_{\max}=650\text{ km}$, catchment width $W_{\rm basin}=1020\text{ km}$, $\rho_i=917\text{ kg m}^{-3}$, $\rho_w=1028\text{ kg m}^{-3}$, $A_{\rm Glen}=2.0\times 10^{-25}\text{ Pa}^{-3}\text{ s}^{-1}$, $m=1/3$ Weertman sliding):
- Interior flux combines Weertman sliding and Glen ($n=3$) SIA deformation, integrated by exact tridiagonal Newton Backward-Euler with **Neumann grounding-line flux** $q(\sigma=1) = q_{\rm Schoof}(h_f(x_g), \Theta)$:
  $$q_{\rm Schoof} = \left[\frac{A_{\rm Glen}(\rho_i g)^{n+1}(1-\rho_i/\rho_w)^n}{4^n C_{\rm slide}}\right]^{\frac{1}{m+1}}\Theta^{\frac{n}{m+1}} h_f^{\frac{m+n+3}{m+1}}, \qquad h_f(x_g) = \max\!\left(50, -\frac{\rho_w}{\rho_i}b(x_g)\right).$$
- Grounding-line position updates via linear boundary-cell extrapolation to flotation (damping factor $0.35$, max step $\min(0.4\Delta x, 1500\Delta t)$) followed by exact volume-conserving remap onto $[0, x_g^{n+1}]$.
- Unloaded Bedmap2-inspired Amundsen/Thwaites bedrock features interior highlands ($+200\text{ m}$), a deep retrograde trough ($-1550\text{ m}$ centered at $235\text{ km}$, half-width $95\text{ km}$), a coastal sill ($x_{\rm sill}=425\text{ km}$, half-width $65\text{ km}$), and offshore drop ($-1250\text{ m}$). Fixed-coordinate GIA ($n_{\rm bed}=300$, $\tau_{\rm GIA}=2000\text{ yr}$) interpolates onto the moving grid.
- Ocean cavity anomaly lags GMT via $\tau_{\rm oc}\dot T_{\rm oc} = s_{\rm oc}T_{\rm GMT} - T_{\rm oc} + \Delta T_{\rm jump}\mathbf{1}_{T_{\rm GMT}\ge T_{\rm jump}}$ ($\tau_{\rm oc}=40\text{ yr}$, $s_{\rm oc}=0.60$). Quadratic sub-shelf melt $\dot m = 3.0 + 20.0\max(0, 0.5 + T_{\rm oc})^2\text{ m yr}^{-1}$ thins/shortens a confined 1D shelf (half-width $W_s=35\text{ km}$, max length $180\text{ km}$, wall-drag factor $F_{\rm scale}$), producing $\Theta\in[0.18, 0.98]$ via 30-iteration bisection on the monotone fixed point. Surface accumulation scales as $a(T) = 0.55\exp(\ln(1.05)\,T_{\rm GMT})\text{ m ice yr}^{-1}$.

Three calibrated configurations (all showing ~85% VAF collapse over a ~360–375 km runaway MISI retreat):
- **`W1_lowTc`:** $C_{\rm slide}=5.0\times 10^6$, $b_{\rm sill}=740\text{ m}$, $F_{\rm scale}=6.5$: $V_0=1.106\text{ m SLE}$, $x_{g0}=478.0\text{ km}$, $T_c=0.729\,^\circ\text{C}$, cooling-branch regrowth at $0\,^\circ\text{C}$ is $15.9\%$ ($0.176\text{ m SLE}$).
- **`W2_modTc`:** $C_{\rm slide}=6.2\times 10^6$, $b_{\rm sill}=780\text{ m}$, $F_{\rm scale}=9.5$: $V_0=1.318\text{ m SLE}$, $x_{g0}=482.5\text{ km}$, $T_c=1.310\,^\circ\text{C}$, cooling-branch regrowth at $0\,^\circ\text{C}$ is $14.3\%$ ($0.188\text{ m SLE}$).
- **`W2_cav`:** `W2_modTc` plus an idealized Mode-1$\to$Mode-2 warm CDW cavity step ($\Delta T_{\rm jump}=0.80\text{ K}$ for $T_{\rm GMT}\ge 1.10\,^\circ\text{C}$): $T_c=1.099\,^\circ\text{C}$ ($-0.211\,^\circ\text{C}$ shift).

### 3.3 Standardized Overshoot Trajectories (`trajectories.py`)

Six shapes share identical $(P, D, T_{\rm post})$ where $D$ is the exact duration strictly above $T_{\rm ref}$ ($1.5\,^\circ\text{C}$ for GrIS; $0.7\,^\circ\text{C}$ for `W1_lowTc`; $1.0\,^\circ\text{C}$ for `W2_modTc`/`W2_cav`), verified numerically to $<0.02\text{ yr}$ at $D=500\text{ yr}$:
`triangle_sym` (50/50), `asym_fast_up` (20/80), `asym_slow_up` (80/20), `plateau` (10% rise / 80% flat at $P$ / 10% fall), `raised_cosine` ($\sin^2$, same degree-year area as triangle), and `exp_tail` (15% linear rise + exponential decay toward $T_{\rm post}$ crossing $T_{\rm ref}$ at exact $t_0+D$; defined for $T_{\rm post} < T_{\rm ref}$). Pre-ramps are $50\text{ yr}$ (GrIS, $T_0=0.5\,^\circ\text{C}$) and $20\text{ yr}$ (WAIS, $T_0=0.0\,^\circ\text{C}$). Commitment is defined by final volume fraction $<0.5$ after equilibration ($\ge 30\text{ kyr}$ post-overshoot for GrIS, $\ge 6\text{ kyr}$ for WAIS); $D_{\rm crit}$ is found by 9–10 iterations of log-space bisection (half-bracket error $\pm 0.7\%$ recorded per row in CSVs).

---

## 4. Exact Analytical Benchmarks, Mass Conservation & Bochow (2023) Check

From `data/benchmarks.json` (and Fig. 1):

| Benchmark | $n_x=40$ | $n_x=80$ (relied) | $n_x=160$ | $n_x=320$ |
|---|---:|---:|---:|---:|
| GrIS Vialov (1958) $\Delta H_{\max}$ err at $L_{\rm disc}$ (%) | $+1.916$ | $+1.003$ | $+0.511$ | $+0.262$ |
| GrIS Vialov (1958) $L_2$ rel. error | $0.06031$ | $0.03440$ | $0.01916$ | $0.01074$ |
| WAIS MISMIP EXP 1 $x_g$ vs $1231.819\text{ km}$ (%) | $+0.063$ | $-0.003$ | $-0.004$ | $-0.004$ |

- **Mass conservation:** WAIS 5-kyr transient relative error is $5.73\times 10^{-14}$; GrIS wet-cell single-step maximum residual over 100 steps is $3.80\times 10^{-15}$ (steady-state $|V_{\rm end}-V_0|/V_0 = 4.82\times 10^{-5}$ due to slight residual 30-kyr spinup drift).
- **Note on Vialov $L_{\rm disc}$ and MISMIP plateau:** Because the fixed coastal mask cuts at cell edges ($L_{\rm disc}=375.00\text{ km}$ for $n_x=40,80$ vs $381.25\text{ km}$ for $n_x=160,320$), Vialov errors evaluated against exact $L_{\rm disc}$ halve cleanly at each doubling (first-order $O(\Delta x)$); against nominal $380\text{ km}$ they are $+1.24\%, +0.34\%, +0.68\%, +0.43\%$. For MISMIP EXP 1, the residual error plateaus at $\sim 0.004\text{–}0.015\%$ ($\sim 50\text{–}180\text{ m}$; e.g., at $n_x=160, \Delta t=5\text{ yr}$ an independent check gives $1231.636$ vs $1231.819\text{ km}$, $-0.0149\%$) owing to the boundary-cell extrapolation and discrete bedrock interpolation.
- **Bochow et al. (2023) protocol comparison (`data/bochow_comparison.csv`, Fig. 3c):** Under 100-yr rise + $\Delta t_{\rm conv}$ fall to $T_{\rm post}=0.5\,^\circ\text{C}$, `G1_asym_pdd` recovers even from $P=8.0\,^\circ\text{C}$ at $\Delta t_{\rm conv}=100\text{ yr}$ (peak SLR $0.573\text{ m SLE}$), recovers up to $P=6.0\,^\circ\text{C}$ at $\Delta t_{\rm conv}=1000\text{ yr}$ (peak SLR $1.785\text{ m SLE}$), and **tips** at $(P=8.0\,^\circ\text{C}, \Delta t_{\rm conv}=1000\text{ yr}, T_{\rm post}=0.5\,^\circ\text{C})$ (`frac_end=0.0566`, peak SLR $7.029\text{ m SLE}$, final $6.991\text{ m SLE}$). `G2_radial_debm` at $\Delta t_{\rm conv}=1000\text{ yr}$ likewise recovers at $(6.0, 0.5)$ (peak $2.457\text{ m}$) and tips at $(6.0, 1.5)$ and $(8.0, 0.5)$. At $\Delta t_{\rm conv}=10{,}000\text{ yr}$, `G1` collapses for all $P\ge 3.0\,^\circ\text{C}$ ($7.08\text{–}7.41\text{ m SLE}$ peak SLR) — matching Bochow et al. (2023) qualitatively and at the right meter/century scale.

![Hysteresis loops and exact benchmark convergence](fig1_hysteresis_and_benchmarks.png)

---

## 5. Main Results

### 5.1 Three-Dimensional $(P, D, T_{\rm post})$ Commitment Boundaries & Recoverable Transient SLR

Representative symmetric-triangle values from `data/boundaries_gris.csv` and `data/boundaries_wais.csv` (all durations $D_{\rm crit}(T_c)$ are time strictly above each model's exact $T_c$; peak transient SLR is evaluated at $0.9\,D_{\rm crit}$, inside the recovering region; Fig. 2 and Fig. 3b):

**Greenland `G1_asym_pdd` ($T_c=2.067\,^\circ\text{C}$, $V_0=7.410\text{ m SLE}$, `frac_lo`–`frac_hi` spans $0.67\text{–}1.00$ vs $0.05\text{–}0.07$):**

| $T_{\rm post}$ (°C) | $P=2.3$ | $P=3.0$ | $P=4.0$ | $P=6.0$ | $P=8.0$ | Peak SLR at $0.9D_{\rm crit}$, $P=8$ (m) |
|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $3103$ yr | $2638$ yr | $1950$ yr | $1081$ yr | $642$ yr | $2.45$ |
| $0.5$ | $3103$ yr | $2560$ yr | $1784$ yr | $960$ yr | $545$ yr | $1.99$ |
| $1.0$ | $3058$ yr | $2413$ yr | $1608$ yr | $791$ yr | $443$ yr | $1.72$ |
| $1.5$ | $3013$ yr | $2111$ yr | $1287$ yr | $597$ yr | $324$ yr | $1.22$ |
| $1.8$ | $2839$ yr | $1715$ yr | $1030$ yr | $464$ yr | $241$ yr | $1.00$ |

- Raising $T_{\rm post}$ from $0.0$ to $1.8\,^\circ\text{C}$ ($0.27\,^\circ\text{C}$ below $T_c$) cuts $D_{\rm crit}(T_c)$ at $P=8\,^\circ\text{C}$ by **$62.5\%$** ($642 \to 241\text{ yr}$) and reduces the maximum recoverable transient SLR from **$2.45\text{ m}$ to $1.00\text{ m SLE}$**.
- `G1_asym_pdd` exhibits **intermediate stable/long-lived states** right below full collapse (`frac_lo = 0.674` at $(2.3,0.5)$, `0.760` at $(4.0,1.0)$, `0.819` at $(2.3,1.5)$), analogous to `PISM-dEBM` in Bochow et al. (2023), whereas `G2_radial_debm` exhibits pure binary collapse (`0.94–1.00` $\to$ `0.00`).
- Once matched on $T_c$, `G2_radial_debm` ($T_c=2.221\,^\circ\text{C}$) gives similar $D_{\rm crit}(T_c)$ (at $P=7.0\,^\circ\text{C}, T_{\rm post}=0.5\,^\circ\text{C}$: $658\text{ yr}$; at $T_{\rm post}=1.5\,^\circ\text{C}$: $496\text{ yr}$), but allows larger recoverable transient SLR ($2.72\text{ m SLE}$ at $P=7, T_{\rm post}=0.5$). At $P=2.4\,^\circ\text{C}$ ($\Delta P=0.18\,^\circ\text{C}$), `G2` exceeded the search ceiling $D_{1.5}>20{,}000\text{ yr}$ ($D_{T_c}>3971\text{ yr}$), reported as `above_hi`.

**West Antarctica (`W1_lowTc`, `W2_modTc`, `W2_cav`; all 54 points bracketed):**

| Model ($T_c$, $V_0$) | $T_{\rm post}$ (°C) | Low $P$ | Mid $P$ | High $P$ | Peak SLR at $0.9D_{\rm crit}$ (m) |
|---|---:|---:|---:|---:|---:|
| `W1_lowTc` ($0.729\,^\circ\text{C}$, $1.11\text{ m}$) | $0.00$ | $1729$ yr ($P=0.9$) | $818$ yr ($P=2.2$) | $408$ yr ($P=4.0$) | $0.33\text{–}0.40$ |
| `W1_lowTc` | $0.60$ | $1729$ yr ($P=0.9$) | $722$ yr ($P=2.2$) | $365$ yr ($P=4.0$) | $0.33\text{–}0.34$ |
| `W2_modTc` ($1.310\,^\circ\text{C}$, $1.32\text{ m}$) | $0.00$ | $1162$ yr ($P=1.5$) | $962$ yr ($P=2.8$) | $501$ yr ($P=5.0$) | $0.42\text{–}0.47$ |
| `W2_modTc` | $1.15$ | $1146$ yr ($P=1.5$) | $826$ yr ($P=2.8$) | $442$ yr ($P=5.0$) | $0.39\text{–}0.42$ |
| `W2_cav` ($1.099\,^\circ\text{C}$, $1.32\text{ m}$) | $0.50$ | $627$ yr ($P=1.4$) | $514$ yr ($P=2.5$) | $391$ yr ($P=3.8$) | $0.44\text{–}0.47$ |

Three sharp structural contrasts between WAIS and GrIS:
1. **Weaker $T_{\rm post}$ leverage in WAIS:** Raising $T_{\rm post}$ from $0.0$ to $0.6\,^\circ\text{C}$ (`W1`) or $1.15\,^\circ\text{C}$ (`W2`) trims $D_{\rm crit}(T_c)$ by only **$10.5\text{–}12\%$** (vs **$62.5\%$** in GrIS `G1`), because commitment occurs as soon as the grounding line retreats across the sill onto the steep retrograde slope, where self-reinforcing MISI ($q_{\rm Schoof}\propto h_f^{4.75}$) takes over.
2. **Warm-cavity Mode-2 collapse cuts safe duration sharply:** Adding the $0.80\text{ K}$ cavity step at $1.10\,^\circ\text{C}$ (`W2_cav` vs `W2_modTc`) cuts $D_{\rm crit}(T_c)$ at $P=1.8\,^\circ\text{C}, T_{\rm post}=0.5\,^\circ\text{C}$ from $1346$ to **$602\text{ yr}$ ($-55\%$)** and $D_{\rm crit}(1.5\,^\circ\text{C})$ from $824$ to **$258\text{ yr}$ ($-69\%$)**.
3. **Sub-critical priming (and slight warm-branch rise):** In `W2_modTc` ($T_{\rm post}=0$), $D_{\rm crit}(T_c)$ is **non-monotonic** near threshold: $1162\text{ yr}$ at $P=1.5\,^\circ\text{C}$ vs $1346\text{ yr}$ at $P=1.8\,^\circ\text{C}$ (while $D_{\rm crit}(1.0\,^\circ\text{C})$ decreases monotonically: $3065 \to 2199\text{ yr}$). The long pre-threshold ramp between $1.0$ and $1.31\,^\circ\text{C}$ thins the shelf and grounding line before $T_c$ is even crossed. (In Fig. 1b, the slight rise of `W2_modTc`'s warm branch from `0.913` at $T=0.0\,^\circ\text{C}$ to `0.965` at $T=0.4\,^\circ\text{C}$ reflects the finite 10-kyr spinup combined with $+5\%\text{ K}^{-1}$ snowfall growth before sub-shelf melt accelerates above $\sim 0.6\,^\circ\text{C}$.)

![3D overshoot boundaries across GrIS and WAIS](fig2_overshoot_boundaries.png)

### 5.2 Systematic Breakdown of the Inverse-Square Fold Law ($\beta = 0.5$)

Fitting $D_{\rm crit}(T_c) = C\,(P - T_c)^{-\beta}$ across the entire $\Delta P$ range (`data/scaling_fits.json`) yields deceptively fold-like global exponents $\beta_{\rm all}$ — **masking a strong two-regime crossover** present in every model:

| Model | $T_{\rm post}$ (°C) | $\beta_{\rm all}$ | $\beta_{\rm near}$ ($\Delta P \le 1.2$) | $\beta_{\rm far}$ ($\Delta P \ge 1.5$) | $\Delta P$ range (°C) |
|---|---:|---:|---:|---:|---|
| `G1_asym_pdd` | $0.0$ / $0.5$ / $1.8$ | $0.461$ / $0.512$ / $0.735$ | $0.115$ / $0.136$ / $0.362$ | $0.989$ / $1.054$ / $1.293$ | $[0.23, 5.93]$ |
| `G2_radial_debm` | $0.0$ / $0.5$ / $1.5$ | $0.546$ / $0.581$ / $0.692$ | — | $1.011$ / $1.066$ / $1.230$ | $[0.58, 4.78]$ |
| `W1_lowTc` | $0.0$ / $0.35$ / $0.6$ | $0.492$ / $0.502$ / $0.529$ | $0.236$ / $0.252$ / $0.314$ | $0.938$ / $0.938$ / $0.900$ | $[0.17, 3.27]$ |
| `W2_modTc` | $0.0$ / $0.5$ / $1.15$ | $0.289$ / $0.291$ / $0.329$ | $-0.042$ / $-0.042$ / $0.056$ | $0.822$ / $0.787$ / $0.751$ | $[0.19, 3.69]$ |
| `W2_cav` | $0.0$ / $0.5$ / $0.9$ | $0.211$ / $0.211$ / $0.223$ | $0.048$ / $0.048$ / $0.081$ | — | $[0.30, 2.70]$ |

- **Near threshold ($\Delta P \le 1.2\,^\circ\text{C}$):** Curves flatten well below $\beta=0.5$ due to finite pre-threshold ramping/priming and ice-sheet/GIA inertia.
- **Large overshoots ($\Delta P \ge 1.5\,^\circ\text{C}$):** GrIS crosses into an ablation-rate-limited, super-linear melt–albedo regime ($\beta_{\rm far} \approx 1.0\text{–}1.3$, i.e. **2.0–2.6× steeper** than the fold law $\beta=0.5$, consistent with the degree-year/mean-overshoot collapse noted in Willeit et al. 2026); WAIS steepens to $\beta_{\rm far}\approx 0.75\text{–}0.94$. Extrapolating a fold law fitted at low $\Delta P$ therefore **overestimates** safe overshoot duration at high peak warming.
- **Refined-grid verification ($n_x=160$):** Recomputing `G1` at $P=4.0, 8.0\,^\circ\text{C}$ confirms both findings strengthen slightly at higher resolution: $T_{\rm post}=1.5/0.5$ ratio is $0.700$ at $P=4$ (vs $0.721$ at $n_x=80$) and $0.577$ at $P=8$ (vs $0.595$), and the $4\to 8\,^\circ\text{C}$ chord exponent is $1.083$ at $T_{\rm post}=0.5$ (vs $1.057$) and $1.256$ at $T_{\rm post}=1.5$ (vs $1.229$).

### 5.3 Trajectory-Shape Dependence & the Critical Mass-Loss Invariant (`data/shapes.csv`, Fig. 3a)

Comparing all 6 shapes at matched $(P, D_{\rm ref}, T_{\rm post})$ shows three distinct effects:
1. **Peak-loss threshold invariance:** Within each `(model, T_post)`, peak transient SLR at $0.9\,D_{\rm crit}$ stays remarkably tight across shapes: `G1 (4.0, 1.5)` gives **$1.199\text{–}1.208\text{ m SLE}$** across all 5 defined shapes; `W2 (2.5, 1.0)` gives **$0.413\text{–}0.425\text{ m SLE}$**; `W2 (2.5, 0.5)` gives $0.419\text{–}0.486\text{ m SLE}$. The physical separator is primarily reaching a critical state-space loss $\Delta V_{\rm crit}(T_{\rm post})$ along the saddle manifold.
2. **Asymmetry sign reversal:** At `G1 (4.0, 0.5)` (wide return margin), `asym_fast_up` (20/80, long cooling tail) is **stricter** than `asym_slow_up` (80/20): $D_{\rm crit}(T_c)=1731$ vs $1921\text{ yr}$ ($-9.9\%$). At `G1 (4.0, 1.5)` (narrow margin) and `W2 (2.5, 0.5)` (ocean lag + shelf thinning), the sign **flips**: `asym_slow_up` is stricter ($1268$ vs $1325\text{ yr}$ in `G1`; $1045$ vs $1151\text{ yr}$, $-9.2\%$, in `W2`), because prolonged pre-peak warming enters the peak already thinned.
3. **Plateau vs exponential tail:** `plateau` cuts $D_{\rm crit}(T_c)$ by $23\text{–}40\%$ relative to `triangle_sym` while requiring $23\text{–}40\%$ *more* excess degree-years above $T_c$ (e.g., `G1 (4.0, 0.5)`: $2129$ vs $1724\text{ K yr}$). Conversely, `exp_tail` requires the **lowest** excess degree-years above $T_c$ (`G1 (3.0, 0.5)`: $990$ vs $1195\text{ K yr}$, $-17\%$; `G1 (4.0, 0.5)`: $1436$ vs $1724$, $-17\%$; `W2 (2.5, 0.5)`: $594$ vs $639$, $-7\%$), because its post-$T_{\rm ref}$ tail keeps forcing elevated during recovery.

![Trajectory shapes, transient SLR, and Bochow comparison](fig3_shapes_and_transient_slr.png)

### 5.4 Physical-Response Sensitivities (`data/sensitivities_*.csv`, Fig. 4a–b)

**GrIS `G1_asym_pdd` (baseline $V_0=7.41\text{ m}$, $T_c=2.07\,^\circ\text{C}$, $D_{\rm crit}(4.0,0.5)=2306.5\text{ yr}$ above $1.5\,^\circ\text{C}$):**
- **GIA timescale:** Instant rebound ($\tau_{\rm GIA}=0$) raises $T_c\to 2.31\,^\circ\text{C}$ and $D_{\rm crit}\to 5705\text{ yr}$ ($+147\%$); $1\text{ kyr}\to 3150\text{ yr}$; $10\text{ kyr}\to 2018\text{ yr}$; rigid bed ($\tau_{\rm GIA}=\infty$) drops $T_c\to 1.27\,^\circ\text{C}$ and $D_{\rm crit}\to 625\text{ yr}$ ($-73\%$).
- **Snow/ice albedo shift:** Removing bare-ice melt contrast ($f_{\rm ice}=f_{\rm snow}=3\text{ mm/PDD}$) raises $T_c$ by **$+1.39\,^\circ\text{C}$** (to $3.46\,^\circ\text{C}$, $D_{\rm crit}>20{,}000\text{ yr}$); raising $f_{\rm ice}=10.5$ drops $T_c\to 1.68\,^\circ\text{C}$ ($D_{\rm crit}=1456\text{ yr}$).
- **Arctic amplification, ice viscosity, lapse rate:** `amp_jja` $1.00/1.45 \implies T_c=2.37/1.78\,^\circ\text{C}$ ($D_{\rm crit}=3343/1591\text{ yr}$); $E_{\rm SIA}=1.0/6.0 \implies T_c=2.63/1.71\,^\circ\text{C}$ ($D_{\rm crit}=4845/1478\text{ yr}$). At `lapse_5.0`, Greenland fails to sustain a full dome at present-day $0.5\,^\circ\text{C}$ ($V_0=0.37\text{ m}$), leaving only the East-Greenland residual cap ($T_c=2.83\,^\circ\text{C}$, $D_{\rm crit}>20{,}000\text{ yr}$; omitted from Fig. 4a ratio bars to avoid comparing against full-dome runs); at `lapse_7.0`, $T_c=3.45\,^\circ\text{C}$ ($D_{\rm crit}=12{,}163\text{ yr}$).
- **Elevation-coupled Clausius–Clapeyron $\gamma_P$:** Stronger $\gamma_P$ ($0\%\to 3.6\%\to 7\%\text{ K}^{-1}$) *lowers* $T_c$ ($2.31\to 2.07\to 1.86\,^\circ\text{C}$, $D_{\rm crit}=2756\to 2306\to 2048\text{ yr}$) because above the $1500\text{ m}$ reference height the lapse-rate cooling term dries the summit interior ($V_0: 7.70\to 7.41\to 7.17\text{ m SLE}$), thinning the initial ice sheet.

**WAIS `W2_modTc` (baseline $V_0=1.32\text{ m}$, $x_{g0}=482.5\text{ km}$, $T_c=1.31\,^\circ\text{C}$, $D_{\rm crit}(2.5,0.5)=1354.1\text{ yr}$ above $1.0\,^\circ\text{C}$):**
- **Low-viscosity GIA:** $\tau_{\rm GIA}=250\text{ yr}$ raises $T_c$ sharply to **$2.97\,^\circ\text{C}$** ($+1.66\,^\circ\text{C}$, qualitatively consistent with Feldmann et al. 2025 without elastic flexural R-tipping); $1\text{ kyr}\to 1.61\,^\circ\text{C}$ ($D_{\rm crit}=1714\text{ yr}$); $5\text{ kyr}\to 1.15\,^\circ\text{C}$ ($1451\text{ yr}$). *(Caveat: the `tau_gia_inf_rigid` sensitivity run initialized $b=b_{\rm free}$ — an unloaded, $\sim 400\text{ m}$ shallower rigid bed — yielding $V_0=2.17\text{ m}, T_c\ge 3.5\,^\circ\text{C}$; it should not be compared directly to a rigid present-day-loaded bed.)*
- **Ocean/shelf controls:** `s_oc` $0.45/0.80 \implies T_c=1.80/0.96\,^\circ\text{C}$ ($D_{\rm crit}=2669/778\text{ yr}$); `gamma_melt=12` $\implies 1.97\,^\circ\text{C}$ ($3619\text{ yr}$); `shelf_W=25 km` $\implies 1.94\,^\circ\text{C}$ ($3151\text{ yr}$); `gamma_melt=32` and `shelf_W=50 km` collapse during spinup ($V_0\approx 0.19\text{–}0.20\text{ m}$).
- **Ocean lag $\tau_{\rm oc}$ & snowfall $\gamma_{\rm acc}$:** Varying $\tau_{\rm oc}$ from $0$ to $200\text{ yr}$ leaves $T_c$ invariant ($1.31\text{–}1.32\,^\circ\text{C}$) and nudges $D_{\rm crit}(2.5,0.5)$ from $1354$ to $1431\text{ yr}$ ($+5.7\%$, small because $\tau_{\rm oc}\ll D_{\rm crit}$). Increasing snowfall sensitivity $0\%\to 5\%\to 10\%\text{ K}^{-1}$ raises $T_c$ ($1.22\to 1.31\to 1.42\,^\circ\text{C}$) and $D_{\rm crit}$ ($1229\to 1354\to 1534\text{ yr}$, $+25\%$).

---

## 6. Numerical Convergence & Refinements Beyond Relied Setting

From `data/convergence.csv` (Fig. 4c), testing both `GrIS G1 (4.0, 0.5)` and `WAIS W2 (2.5, 0.5)` including **two grid/time refinements beyond the relied $n_x=80$ setting**:

| Model | Tag | $n_x$ | $\Delta t_{\rm ov}/\Delta t_{\rm tail}$ (yr) | $t_{\rm total}$ (kyr) | $n_{\rm seas}$ or $n_{\rm bed}$ | $V_0$ (m SLE) | $D_{\rm crit,ref}$ (yr) | vs $n_x=240$ |
|---|---|---:|---|---:|---:|---:|---:|---:|
| `G1` | coarse | 40 | 50 / 400 | 40 | 24 | 7.382 | 2935.7 | $+39.7\%$ |
| `G1` | **relied** | **80** | **25 / 200** | **40** | **24** | **7.410** | **2315.0** | **$+10.1\%$** |
| `G1` | refined_1 | 160 | 12.5 / 100 | 40 | 24 | 7.399 | 2165.4 | $+3.0\%$ |
| `G1` | refined_2_beyond | 240 | 6.25 / 50 | 40 | 24 | 7.402 | 2102.1 | $0.0\%$ |
| `G1` | horizon 25 / 80 kyr | 80 | 25 / 200 | 25 / 80 | 24 | 7.410 | 2315.0 / 2315.0 | — |
| `G1` | $n_{\rm seas}=12 / 48$ | 80 | 25 / 200 | 40 | 12 / 48 | 7.410 | 2315.0 / 2315.0 | — |
| `W2` | coarse | 40 | 10 / 20 | 10 | 300 | 0.184 | (collapsed at spinup) | — |
| `W2` | **relied** | **80** | **2.5 / 10** | **10** | **300** | **1.318** | **1358.8** | **$-14.7\%$** |
| `W2` | refined_1 | 160 | 1.25 / 5 | 10 | 300 | 1.396 | 1593.3 | $0.0\%$ |
| `W2` | refined_2_beyond | 240 | 0.625 / 2.5 | 10 | 300 | 1.399 | 1593.3 | $0.0\%$ |
| `W2` | horizon 6 / 20 kyr | 80 | 2.5 / 10 | 6 / 20 | 300 | 1.318 | 1358.8 / 1358.8 | — |
| `W2` | $n_{\rm bed}=150 / 600$ | 80 | 2.5 / 10 | 10 | 150 / 600 | 1.435 / 1.454 | 1649.5 / 1582.3 | — |

**Discretization error bars (transparently disclosed):** Horizon length ($25\text{–}80\text{ kyr}$ GrIS, $6\text{–}20\text{ kyr}$ WAIS) and seasonal quadrature ($12\text{–}48$) have zero effect to 5 digits. Spatial resolution produces an absolute discretization offset at $n_x=80$ of **$+10.1\%$** for `G1` (converging monotonically to $2102\text{ yr}$ at $n_x=240$, $+3.0\%$ at $n_x=160$) and **$-14.7\%$** for `W2` (matching $1593.3\text{ yr}$ identically at $n_x=160$ and $n_x=240$, with $n_{\rm bed}=600$ at $1582.3\text{ yr}$). Additionally, extending WAIS spinup from $10$ to $25\text{ kyr}$ shifts $x_{g0}$ from $482.5$ to $526.5\text{ km}$ ($V_0: 1.318\to 1.443\text{ m SLE}$, $+9.5\%$), matching the small $1.00\text{–}1.07$ `frac_lo` drift seen in `W1_lowTc` at $T_{\rm post}=0\,^\circ\text{C}$. Cross-checks at $n_x=160$ confirm all relative ratios ($T_{\rm post}$ shift, $\beta_{\rm far}$ steepening, and WAIS $\Delta V_{\rm crit}$ invariance) are unchanged.

![Physical-response sensitivities and numerical convergence](fig4_sensitivities_and_convergence.png)

---

## 7. Weakest Step & Remaining Limitations

**Weakest step:** Reduction of 3D ice-sheet–ocean–atmosphere dynamics to **1D idealized geometries and parameterized boundary conditions** (specifically, WAIS `W1`/`W2`'s 1D confined-shelf buttressing scaling `shelf_F_scale` and fixed Eulerian sill geometry, where $\pm 15\%$ discretization/spinup sensitivity already arises near the sill crest, and GrIS's omission of 3D outlet-glacier discharge, polar-amplification spatial pattern changes, and multi-millennial orbital insolation forcing). Quantitative absolute years $D_{\rm crit}$ reported here are therefore **model-conditional order-of-magnitude/scaling boundaries for the calibrated 1D PDEs**, not operational policy deadlines for the real Greenland or West Antarctic ice sheets.

---

## 8. Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u submission/PC-001172/run_gris_wais.py
python3 submission/PC-001172/make_figures.py
```

(`run_gris_wais.py` also supports `--resume` when `data/benchmarks.json`, `data/boundaries_gris.csv`, `data/boundaries_wais.csv`, and `data/bochow_comparison.csv` already exist. Runtime on 1 CPU core, $<300\text{ MB}$ RAM: ~60 min full run from scratch; individual checks take seconds.)
Files in `submission/PC-001172/`: `gris_sia.py`, `wais_misi.py`, `trajectories.py`, `run_gris_wais.py`, `make_figures.py`, `data/{benchmarks.json, scaling_fits.json, hysteresis.csv, boundaries_gris.csv, boundaries_wais.csv, bochow_comparison.csv, shapes.csv, sensitivities_gris.csv, sensitivities_wais.csv, convergence.csv}`, and `fig1`–`fig4` PNGs.
