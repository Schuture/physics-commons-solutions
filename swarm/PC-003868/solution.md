# PC-003868: Converged Zero-Duration Commitment Risk Limits and Radial-Grid / Direct-Duration Verification for the Greenland Ice Sheet

**Proposed verdict:** `partial` (converged $n_r=121$ [$\Delta r=8.33\,\mathrm{km}$] zero-duration commitment-risk limits with 95% confidence intervals and strict impossibility thresholds across four stabilisation levels from a calibrated 24-structure process-based 1D radial GrIS PDE ensemble, together with full 24-structure spatial convergence verification through $n_r=241$ [$\Delta r=4.17\,\mathrm{km}$] and direct-in-$D$ crossing diagnostics; all earlier $n_r=41$ [$\Delta r=25\,\mathrm{km}$] 7-point $\log D$ finite safe-duration contours, bootstrap CIs, power-law exponents, and high-$P$ fold-law ratios are retracted and reported as undetermined pending completion of full high-$N$ direct-in-$D$ contour runs at $n_r \ge 121$).

---

## 1. Exact Claim and Scope

For the **Greenland Ice Sheet (GrIS)** subjected to global mean surface temperature ($\Delta\mathrm{GMT}_{\mathrm{PI}}$) overshoot pathways rising from $0.5\,^\circ\mathrm{C}$ (1980–2000 reference) past $T_{\mathrm{target}} = 1.5\,^\circ\mathrm{C}$ above pre-industrial to peak warming $P \in [1.75, 7.5]\,^\circ\mathrm{C}$ for duration $D$ (parabolic nominal profile) and returning linearly over $\max(50,\, 50(1.5 - T_{\mathrm{stab}}))\,\mathrm{yr}$ to stabilise at $T_{\mathrm{stab}} \in \{0.50, 1.00, 1.25, 1.50\}\,^\circ\mathrm{C}$ for $t_{\mathrm{end}} = 40\,\mathrm{kyr}$, we evaluate tipping probabilities ($V_{\mathrm{final}} < 0.25\,V_0$, full collapse) in a **24-structure multi-physics 1D axisymmetric radial GrIS PDE ensemble** (3 SMB $\times$ 2 dynamics $\times$ 2 beds $\times$ 2 GIA) calibrated to Bochow et al. (2023), Willeit et al. (2026), PISM `pism-debm-simple`, and 11 open CMIP6 NetCDF4 runs.

**Key verified quantitative findings after Round-2 radial-grid and direct-duration revision:**

1. **Radial-grid convergence requires $n_r \ge 121$ ($\Delta r \le 8.33\,\mathrm{km}$); earlier $n_r = 41$ ($25\,\mathrm{km}$) results were under-resolved (Section 7):**
   - Full-ensemble ($N=1200$, all 24 structures, unchanged `TCAL_BASE`) checks across $n_r = 41 \to 61 \to 81 \to 121$ show monotonic increases in full-collapse probability: $D=0$ risk rises $0.0100 \to 0.0117 \to 0.0175 \to 0.0200$ at $0.50\,^\circ\mathrm{C}$ (identical $0.0200$ at $n_r=161$), $0.0467 \to 0.0692 \to 0.0750 \to 0.0842$ at $1.00\,^\circ\mathrm{C}$, $0.1075 \to 0.1317 \to 0.1408 \to 0.1550$ at $1.25\,^\circ\mathrm{C}$, and $0.1767 \to 0.2108 \to 0.2292 \to 0.2433$ at $1.50\,^\circ\mathrm{C}$; at $(4.0\,^\circ\mathrm{C}, 889\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$, $p_{0.25}$ rises $0.0950 \to 0.1125 \to 0.1225 \to 0.1267$, and $(4.0\,^\circ\mathrm{C}, 700\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$ reaches $0.1025$ already at $n_r=81$.
   - Paired 24-structure convergence tests ($N=240$) through $n_r = 241$ ($\Delta r = 4.17\,\mathrm{km}$) demonstrate that full-collapse probabilities settle to within $\le 0.008$ across $n_r = 121 \to 161 \to 241$ on 7 of 8 diagnostic points (and $0.0000$ shift from $n_r=161 \to 241$ on $D=0$ at $0.50\,^\circ\mathrm{C}$, $D=0$ at $1.50\,^\circ\mathrm{C}$, $(4.0\,^\circ\mathrm{C}, 1050\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$, and $(4.0\,^\circ\mathrm{C}, 2000\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$), while $\Delta t = 20 \to 10\,\mathrm{yr}$ at $n_r = 121$ yields $0/240$ flips on $D=0$ ($1.00\,^\circ\mathrm{C}$) and $(4.0\,^\circ\mathrm{C}, 889\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$.
2. **Converged zero-duration commitment-risk limits at $n_r = 121$ ($\Delta r = 8.33\,\mathrm{km}$, $N = 2400$ stratified, 95% Wilson CIs; Section 5.1):**
   - $T_{\mathrm{stab}} = 0.50\,^\circ\mathrm{C}$: **$0.0171\,[0.0126, 0.0231]$** ($N=1200$: $0.0200\,[0.0135, 0.0296]$, identical $0.0200$ at $n_r=161$) $\implies$ strictly $< 5\%$.
   - $T_{\mathrm{stab}} = 1.00\,^\circ\mathrm{C}$: **$0.0821\,[0.0718, 0.0937]$** ($N=1200$: $0.0842\,[0.0698, 0.1012]$) $\implies$ **$5\%$ is strictly exceeded at $D=0$ ($0\,\mathrm{yr}$)**; **$10\%$ is undetermined** (the $N=1200$ 95% CI straddles $0.10$ and paired $n_r=161 \to 241$ checks show $+0.004$ residual shift).
   - $T_{\mathrm{stab}} = 1.25\,^\circ\mathrm{C}$: **$0.1504\,[0.1367, 0.1653]$** ($N=1200$: $0.1550\,[0.1356, 0.1766]$) $\implies$ **both $5\%$ and $10\%$ are strictly exceeded at $D=0$ ($0\,\mathrm{yr}$)**.
   - $T_{\mathrm{stab}} = 1.50\,^\circ\mathrm{C}$: **$0.2412\,[0.2246, 0.2588]$** ($N=1200$: $0.2433\,[0.2199, 0.2684]$) $\implies$ **$5\%$ and $10\%$ are strictly exceeded at $D=0$ ($0\,\mathrm{yr}$)** and **$25\%$ is undetermined** (zero-duration risk straddles $25\%$).
   - Preserving a statistically resolved $\le 5\%$ overshoot window in this ensemble strictly requires long-term stabilisation **below $1.00\,^\circ\mathrm{C}$** (e.g., $0.50\,^\circ\mathrm{C}$).
3. **Retraction of coarse-grid and 7-point $\log D$ interpolated finite durations (Section 5.2–5.3):**
   - Direct evaluations at $n_r=41$ ($N=1200$) confirm that convex lower tails biased 7-point $\log D$ secant interpolation downward outside the previously quoted bootstrap intervals: $(4.0\,^\circ\mathrm{C}, 1015\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$ gives $p_{0.25}=0.0425$ (previously reported $944\,[883, 1015]\,\mathrm{yr}$) and $(6.0\,^\circ\mathrm{C}, 520\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$ gives $p_{0.25}=0.0458$ (previously reported $453\,[431, 477]\,\mathrm{yr}$). At $n_r=121$, direct $N=1200$ evaluation at $(4.0\,^\circ\mathrm{C}, 1050\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$ gives $p_{0.25}=0.0567\,[0.0449, 0.0712]$ (verified $0/1200$ mismatches between conservative screened `eval_subset_parallel` and unscreened full evaluation).
   - Because all prior finite safe-duration contours, 95% CIs, power-law exponents $\alpha$, and high-$P$ fold-law ratios depended on the under-resolved $n_r=41$ 7-point $\log D$ grid, **all finite positive safe durations, power-law exponents, and fold-law ratios are retracted and reported as undetermined** until the updated direct-in-$D$ adaptive pipeline (`src/run_ensemble.py`) completes at high $N$ and $n_r \ge 121$.
4. **Converged $n_r=121$ emergent thresholds and timescales ($N=600$, Section 4.3):**
   - $\mathrm{GMT}_{\mathrm{crit}}(<0.25 V_0)$: median **$2.25\,^\circ\mathrm{C}$**, P5–P95 **$[1.00, 3.51]\,^\circ\mathrm{C}$**, P25–P75 $[1.75, 2.75]\,^\circ\mathrm{C}$.
   - $\tau_{e\text{-fold}}$ (continuous integration at $T_{\mathrm{crit}}+1\,^\circ\mathrm{C}$): median **$3140\,\mathrm{yr}$**, P5–P95 **$[2180, 4381]\,\mathrm{yr}$**.

**Scope exclusions:** No 3D thermomechanical multi-institution ESM/ice-sheet ensemble (TIPMIP), no dynamic regional atmosphere/ocean/AMOC coupling, fixed orbital insolation, no tipping-element interactions, and all finite safe-overshoot durations remain undetermined until full high-$N$ direct-in-$D$ runs at $n_r \ge 121$ complete.

---

## 2. Prior Literature and Open-Question Positioning

| Study | Access / Identifier | What it establishes | What remains open for PC-003868 |
|---|---|---|---|
| Bochow et al. (2023) *Nature* 622, 528–536 (+ Author Correction PMC10686818) | PMC10584691 (`doi:10.1038/s41586-023-06503-9`) | Deterministic overshoots in PISM-dEBM-simple (20 km) and Yelmo-REMBO (16 km); CMIP6 37-model regional scaling ($a_{\mathrm{JJA}}=1.19$, DJF/JJA $=1.61$, $\gamma_p=3.6\%\,\mathrm{K}^{-1}$). | Deterministic only; no probabilistic $(P, D)$ risk contours or internal variability. |
| Lux-Gottschalk & Ritchie (2025) *ESD* 16, 1153–1168 | Full PDF (`doi:10.5194/esd-16-1153-2025`) | Parametric UQ in conceptual fold ODE and 5-box AMOC model. | Omits stochastic variability and spatial PDE structural spread; AMOC not GrIS. |
| Faure Ragani & Dijkstra (2025) *ESD* 16, 1287–1301 | Full PDF (`doi:10.5194/esd-16-1287-2025`) | Deterministic global ocean model (THCM) AMOC overshoot boundary. | Deterministic, single model, AMOC not GrIS. |
| Ritchie et al. (2026) *ERL* 21, 043001 + `PaulRitchie89/Overshoots_review` | Full PDF (`doi:10.1088/1748-9326/ae3cad`) & repo | Fold inverse-square law with Armstrong McKay (2022) / Lenton (2023) ranges. | First-order fold law + literature ranges only; Sec. 7 leaves process-based probabilistic boundaries open. |
| Willeit et al. (2026) EarthArXiv preprint | Full 32-pp PDF (`doi:10.31223/X5NN2M`) | Coupled CLIMBER-X + Yelmo (8 km) 10-kyr SSP projections ($\Delta T_{\mathrm{glob}}^{\mathrm{tip}} \approx 1.6\,^\circ\mathrm{C}$). | Single ice-sheet model structure, deterministic, SSP emission pathways rather than probabilistic $(P, D, T_{\mathrm{stab}})$ contours. |

---

## 3. Empirical CMIP6 Climate and Internal-Variability Calibration

Eleven open CMIP6 monthly NetCDF4 datasets from `esgf-node.ornl.gov` (`src/analyze_cmip6.py`, `data/cmip6_calibration.json`) provide empirical internal variability across 5 `piControl` GCMs (900 model-years: CESM2, CanESM5, IPSL-CM6A-LR, MIROC-ES2L, UKESM1-0-LL; mean $\sigma_{\mathrm{JJA}} = 0.567\,\mathrm{K}$ `[0.398, 0.682]`, $\phi_1 = 0.165$ `[0.029, 0.332]`, decadal variance ratio $1.17\times$ above AR(1)) and `ssp585` scaling cross-checks consistent with Bochow et al. (2023)'s 37-model fit ($a_{\mathrm{JJA}}=1.19$, $a_{\mathrm{DJF}}/a_{\mathrm{JJA}}=1.61$, $\gamma_p=3.6\%\,\mathrm{K}^{-1}$).

---

## 4. Multi-Physics Process-Based GrIS Model Ensemble

### 4.1 Governing PDE and CRN Subset Evaluation (`src/gris_pde.py`)

We solve the 1D axisymmetric radial SIA (+ optional regularized-Coulomb sliding) mass-conservation PDE on $r \in [0, 1000\,\mathrm{km}]$ ($R_{\mathrm{calv}} = 755\,\mathrm{km}$) with anomaly-anchored lapse-rate/precipitation feedbacks across 24 distinct model structures (`3 SMB [dEBM-simple, PDD, EBM-coupled] x 2 dynamics [SIA, SIA+Coulomb] x 2 beds [RIM, FLAT] x 2 GIA [16-mode Hankel Lingle-Clark, ELRA]`, plus `No-GIA` ablation). In addition to `eval_batch_parallel`, `src/gris_pde.py` now provides `eval_subset_parallel`, which integrates arbitrary member subsets while seeding each member's `xoshiro256**` AR(1) noise stream from its original member index, guaranteeing bit-for-bit CRN preservation for conservative 3D monotone screening (`LO_CUT=0.05`, `HI_CUT=0.85`, verified $0/1200$ mismatches against unscreened evaluation at $(4.0\,^\circ\mathrm{C}, 1050\,\mathrm{yr}, 0.50\,^\circ\mathrm{C}, n_r=121)$).

### 4.2 Converged $n_r = 121$ ($\Delta r = 8.33\,\mathrm{km}$) Structural Calibration (`data/structural_models.json`)

With unchanged `TCAL_BASE` offsets spun up for $40\,\mathrm{kyr}$ at $n_r=121$ ($\Delta r=8.33\,\mathrm{km}$, $\Delta t=20\,\mathrm{yr}$):

| Structural group (4 structures each) | $T_{\mathrm{cal}}$ ($^\circ\mathrm{C}$) | $V_0$ (m SLE) | $H_{\max}$ (m) | $\Delta T_{\mathrm{JJA}}^{\mathrm{crit}}$ ($<0.25 V_0$) | $\mathrm{GMT}^{\mathrm{crit}}$ ($<0.25 V_0$) | $\tau_{e\text{-fold}}$ at $T_c+1\,^\circ\mathrm{C}$ (yr) |
|---|---:|---:|---:|---:|---:|---:|
| `dEBM-simple \| RIM` | $+2.55$ | $6.88\text{–}7.11$ | $3369\text{–}3474$ | $2.0\,^\circ\mathrm{C}$ | $2.18\,^\circ\mathrm{C}$ | LC: $4100$; ELRA: $3740\text{–}3760$ |
| `dEBM-simple \| FLAT` | $+0.85$ | $6.97\text{–}7.45$ | $2900\text{–}2966$ | $1.4\,^\circ\mathrm{C}$ | $1.68\,^\circ\mathrm{C}$ | LC: $3920\text{–}4180$; ELRA: $3080\text{–}3480$ |
| `PDD \| RIM` | $+3.60$ | $7.25\text{–}7.58$ | $3398\text{–}3501$ | $2.2\text{–}2.4\,^\circ\mathrm{C}$ | $2.35\text{–}2.52\,^\circ\mathrm{C}$ | LC: $4100$; ELRA: $3240\text{–}3260$ |
| `PDD \| FLAT` | $+2.00$ | $7.06\text{–}7.54$ | $2913\text{–}2975$ | $1.4\,^\circ\mathrm{C}$ | $1.68\,^\circ\mathrm{C}$ | LC: $4000\text{–}4340$; ELRA: $3000\text{–}3520$ |
| `EBM-coupled \| RIM` | $-1.05$ | $6.72\text{–}6.96$ | $3360\text{–}3469$ | $1.6\,^\circ\mathrm{C}$ | $1.85\,^\circ\mathrm{C}$ | LC: $3820\text{–}3840$; ELRA: $3500\text{–}3520$ |
| `EBM-coupled \| FLAT` | $-3.05$ | $7.29\text{–}7.72$ | $2915\text{–}2979$ | $1.4\text{–}1.6\,^\circ\mathrm{C}$ | $1.68\text{–}1.85\,^\circ\mathrm{C}$ | LC: $4200\text{–}4540$; ELRA: $3560\text{–}4020$ |
| `No-GIA` ablation (`dEBM\|SIA\|RIM`) | $+2.55$ | $5.48$ (at $0\,^\circ\mathrm{C}$) | — | $0.4\,^\circ\mathrm{C}$ | $0.84\,^\circ\mathrm{C}$ | — |

### 4.3 Emergent Equilibrium Distributions at $n_r=121$ ($N=600$)

Across $N=600$ stratified ensemble draws (25 per structure) at $n_r=121$:
- $\mathrm{GMT}_{\mathrm{crit}}(<0.25 V_0)$: P5 $= 1.00\,^\circ\mathrm{C}$, P10 $= 1.25\,^\circ\mathrm{C}$, P25 $= 1.75\,^\circ\mathrm{C}$, **median $= 2.25\,^\circ\mathrm{C}$**, P75 $= 2.75\,^\circ\mathrm{C}$, P90 $= 3.25\,^\circ\mathrm{C}$, P95 $= 3.51\,^\circ\mathrm{C}$.
- $\tau_{e\text{-fold}}$: P5 $= 2180\,\mathrm{yr}$, P25 $= 2720\,\mathrm{yr}$, **median $= 3140\,\mathrm{yr}$**, P75 $= 3580\,\mathrm{yr}$, P95 $= 4381\,\mathrm{yr}$.

---

## 5. Converged Zero-Duration Risk Limits and Status of Overshoot Boundaries

### 5.1 Zero-Duration Commitment Risk at $n_r = 121$ ($\Delta r = 8.33\,\mathrm{km}$)

| $T_{\mathrm{stab}}$ | $n_r=41$ ($25\,\mathrm{km}$, $N=1200$, retracted) | $n_r=81$ ($12.5\,\mathrm{km}$, $N=1200$) | **$n_r=121$ ($8.33\,\mathrm{km}$, $N=1200$)** [95% Wilson CI] | **$n_r=121$ ($8.33\,\mathrm{km}$, $N=2400$)** [95% Wilson CI] | Paired det. shift ($N=600$) | Status against $r = 0.05, 0.10, 0.25$ |
|---|---:|---:|---:|---:|---:|---|
| **$0.50\,^\circ\mathrm{C}$** | 0.0100 | 0.0175 | **0.0200** `[0.0135, 0.0296]`$^\dagger$ | **0.0171** `[0.0126, 0.0231]` | $+0.0000$ | Strictly $< 0.05$ |
| **$1.00\,^\circ\mathrm{C}$** | 0.0467 | 0.0750 | **0.0842** `[0.0698, 0.1012]` | **0.0821** `[0.0718, 0.0937]` | $+0.0050$ | **Strictly $> 0.05$ (`0 yr`)**; **$10\%$ undetermined**; $< 0.25$ |
| **$1.25\,^\circ\mathrm{C}$** | 0.1075 | 0.1408 | **0.1550** `[0.1356, 0.1766]` | **0.1504** `[0.1367, 0.1653]` | $+0.0033$ | **Strictly $> 0.10$ (`0 yr` for $5\%, 10\%$)**; $< 0.25$ |
| **$1.50\,^\circ\mathrm{C}$** | 0.1767 | 0.2292 | **0.2433** `[0.2199, 0.2684]` | **0.2412** `[0.2246, 0.2588]` | $+0.0117$ | **Strictly $> 0.10$ (`0 yr` for $5\%, 10\%$)**; **$25\%$ undetermined** |

*$^\dagger$ Identical $0.0200\,[0.0135, 0.0296]$ verified at $n_r=161$ ($N=1200$).*

### 5.2 Retraction of Coarse-Grid / 7-Point Interpolated Finite Durations and Direct-$D$ Diagnostics

Direct evaluations on the $N=1200$ ensemble confirmed both sources of error identified in review:
1. **Radial-grid shift:** At $(4.0\,^\circ\mathrm{C}, 889\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$, $p_{0.25}$ rose from $0.0950$ ($n_r=41$) $\to 0.1125$ ($n_r=61$) $\to 0.1225$ ($n_r=81$) $\to 0.1267\,[0.1090, 0.1467]$ ($n_r=121$); $(4.0\,^\circ\mathrm{C}, 700\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$ rose from $0.0700$ ($n_r=41$) $\to 0.0900$ ($n_r=61$) $\to 0.1025$ ($n_r=81$).
2. **7-point $\log D$ interpolation bias:** At $n_r=41$ ($N=1200$), direct evaluations at $(4.0\,^\circ\mathrm{C}, 1015\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$ yield $p_{0.25} = 0.0425$ (vs earlier $944\,[883, 1015]\,\mathrm{yr}$ interpolated from $D=800 \to 1500\,\mathrm{yr}$) and at $(6.0\,^\circ\mathrm{C}, 520\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$ yield $p_{0.25} = 0.0458$ (vs earlier $453\,[431, 477]\,\mathrm{yr}$). Convexity of $p(D)$ in the lower tail biases secant interpolation on a sparse duration grid systematically downward. At $n_r=121$, direct $N=1200$ evaluation at $(4.0\,^\circ\mathrm{C}, 1050\,\mathrm{yr}, 0.50\,^\circ\mathrm{C})$ gives $p_{0.25} = 0.0567\,[0.0449, 0.0712]$ (and $(4.0\,^\circ\mathrm{C}, 2000\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$ gives $p_{0.25} = 0.2942\,[0.2691, 0.3206]$).

Accordingly, in this revised claim:
- **Zero-duration impossibility boundaries (`0 yr`) are resolved** for $(1.00\,^\circ\mathrm{C}, 5\%)$, $(1.25\,^\circ\mathrm{C}, 5\%\text{ and }10\%)$, and $(1.50\,^\circ\mathrm{C}, 5\%\text{ and }10\%)$.
- **$(1.00\,^\circ\mathrm{C}, 10\%)$ and $(1.50\,^\circ\mathrm{C}, 25\%)$ are undetermined** because zero-duration risk straddles the target risk threshold.
- **All finite positive safe-duration contours, their 95% confidence intervals, power-law exponents $\alpha$, and high-$P$ fold-law ratios are reported as undetermined** pending full high-$N$ direct-in-$D$ completion of `src/run_ensemble.py` at $n_r \ge 121$.

---

## 6. 2D Asymmetric Cross-Check

The $25\times 45$ ($\Delta x = 53\,\mathrm{km}$) 2D Cartesian asymmetric GrIS model (`src/gris_2d_check.py`, `data/gris_2d_check.json`, $V_0=8.37\,\mathrm{m\,SLE}$, $H_{\max}=3448\,\mathrm{m}$) reproduces south-first asymmetric retreat (at $\Delta T_{\mathrm{JJA}}=2.2\,^\circ\mathrm{C}$, South $=0.15$ vs North $=0.85$, total $=5.00\,\mathrm{m\,SLE}$; full collapse at $2.6\,^\circ\mathrm{C}$, $V=0.09\,\mathrm{m\,SLE}$).

---

## 7. Full 24-Structure Radial-Grid and Timestep Convergence Verification

### 7.1 Paired 24-Structure Radial-Grid Convergence ($N = 240$, 10/structure, $\Delta t = 20\,\mathrm{yr}$)

| Grid $n_r$ ($\Delta r$) | $D=0, 0.50\,^\circ\mathrm{C}$ | $D=0, 1.00\,^\circ\mathrm{C}$ | $D=0, 1.25\,^\circ\mathrm{C}$ | $D=0, 1.50\,^\circ\mathrm{C}$ | $(4.0, 889, 1.00)$ | $(4.0, 1050, 0.50)$ | $(4.0, 2000, 1.00)$ | $(4.0, 3500, 1.00)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $n_r=41$ ($25.0\,\mathrm{km}$) | 0.0083 | 0.0542 | 0.1083 | 0.1792 | 0.0958 | 0.0583 | — | — |
| $n_r=61$ ($16.7\,\mathrm{km}$) | 0.0208 | 0.0750 | 0.1417 | 0.2042 | 0.1167 | 0.0667 | — | — |
| $n_r=81$ ($12.5\,\mathrm{km}$) | 0.0208 | 0.1000 | 0.1500 | 0.2208 | 0.1208 | 0.0667 | 0.2708 | 0.5292 |
| **$n_r=121$ ($8.33\,\mathrm{km}$)** | **0.0250** | **0.1000** | **0.1500** | **0.2333** | **0.1208** | **0.0625** | **0.2708** | **0.5000** |
| **$n_r=161$ ($6.25\,\mathrm{km}$)** | **0.0250** | **0.1000** | **0.1500** | **0.2458** | **0.1208** | **0.0625** | **0.2625** | **0.4958** |
| **$n_r=241$ ($4.17\,\mathrm{km}$)** | **0.0250** | **0.1042** | **0.1583** | **0.2458** | **0.1250** | **0.0625** | **0.2625** | **0.5000** |
| Shift $121 \to 241$ (flips/240) | `0.0000` (0) | `+0.0042` (+1) | `+0.0083` (+2) | `+0.0125` (+3) | `+0.0042` (+1) | `0.0000` (0) | `-0.0083` (-2) | `0.0000` (+3/-3) |

**Timestep verification at $n_r=121$ (paired 24-structure $N=240$, $\Delta t=20 \to 10\,\mathrm{yr}$):** $D=0$ at $1.00\,^\circ\mathrm{C}$: $0.1000 \to 0.1000$ ($0/240$ flips); $(4.0\,^\circ\mathrm{C}, 889\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$: $0.1208 \to 0.1208$ ($0/240$ flips); $(4.0\,^\circ\mathrm{C}, 1500\,\mathrm{yr}, 1.00\,^\circ\mathrm{C})$: $0.1833 \to 0.1917$ ($+2/240$ flips).

**Mechanism of coarse-grid bias (deterministic bisection up to $n_r=481$, $\Delta r=2.08\,\mathrm{km}$):**
1. $O(\Delta r)$ ablation-margin resolution lowers equilibrium $\Delta T_{\mathrm{JJA}}^{\mathrm{crit}}$ monotonically from coarse to fine grids (`dEBM|SIA|RIM|LC`: $2.069 \to 1.909 \to 1.865 \to 1.844 \to 1.779\,^\circ\mathrm{C}$ across $n_r=41 \to 81 \to 121 \to 161 \to 481$; `dEBM|SIA|FLAT|LC`: $1.526 \to 1.328 \to 1.292 \to 1.272 \to 1.236\,^\circ\mathrm{C}$).
2. On `FLAT` beds after deep retreat ($V_{\min} \approx 1.0\,\mathrm{m\,SLE}$ at $D \approx 3000\text{–}4500\,\mathrm{yr}$), coarse Eulerian cells pin re-advancing margins because bare-land negative SMB absorbs incoming diffusive flux across $\Delta r$, causing individual `FLAT` members to unpin and re-advance between $n_r=81$ and $n_r=161$ (while $V_{\min}$ is already converged by $n_r=81$ and the full 24-structure ensemble probability settles within $\le 0.008$ by $n_r=121\text{–}161$).

---

## 8. Weakest Step and What Remains Open

1. **Unfinished full high-$N$ direct-in-$D$ contour table at $n_r \ge 121$:** Upgrading from $n_r=41$ to $n_r=121$ increases per-trajectory cost by $\sim 4.2\times$. While the converged $n_r=121$ $D=0$ baselines ($N=2400$), full 24-structure convergence through $n_r=241$, and the exact CRN-preserving direct-in-$D$ pipeline (`eval_subset_parallel` + `MonotoneScreenedEvaluator`) are implemented and verified, completing all finite safe-duration contours at $N \ge 1200$ and $n_r \ge 121$ remains open (so finite durations are honestly reported as undetermined here).
2. **Idealized 1D/2D model physics:** Fixed orbit, fixed ocean, parameterized albedo feedback, and lack of 3D coupled ESM+ice-sheet ensembles (TIPMIP) and other tipping elements remain open.

---

## 9. Reproducibility and File Manifest

- `src/gris_pde.py`: 24-structure 1D radial GrIS PDE with `eval_batch_parallel`, `eval_subset_parallel`, and `compute_emergent_parallel`.
- `src/run_ensemble.py`: updated $n_r=121$ ($\Delta r=8.33\,\mathrm{km}$) pipeline with 3D monotone screening and direct-in-$D$ adaptive crossing refinement (`MonotoneScreenedEvaluator`).
- `src/make_figures.py`: plotting script for `figs/fig1`–`fig5`.
- `src/analyze_cmip6.py` & `data/cmip6_calibration.json`: empirical CMIP6 calibration.
- `src/gris_2d_check.py` & `data/gris_2d_check.json`: 2D asymmetric cross-check.
- `data/structural_models.json`: converged $n_r=121$ equilibrium curves and thresholds for all 24 structures.
