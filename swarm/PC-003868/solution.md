# PC-003868: Probabilistic Peak-Warming and Duration Safe-Overshoot Boundaries for the Greenland Ice Sheet

**Proposed verdict:** `partial` (multi-physics, uncertainty-propagated probabilistic $(P, D)$ safe-overshoot boundaries with 95% confidence intervals derived from a calibrated 24-structure process-based 1D radial PDE ensemble for the Greenland Ice Sheet with empirical CMIP6 internal-variability/forcing calibration and a 2D asymmetric PDE cross-check, while full multi-institution 3D coupled ESM+ice-sheet overshoot ensembles such as TIPMIP remain publicly unreleased and Zenodo model archives are HTTP-403 gated here).

---

## 1. Exact Claim and Scope

For the **Greenland Ice Sheet (GrIS)** subjected to global mean surface temperature ($\Delta\mathrm{GMT}_{\mathrm{PI}}$) overshoot pathways that rise from $0.5\,^\circ\mathrm{C}$ (1980–2000 reference) past a target $T_{\mathrm{target}} = 1.5\,^\circ\mathrm{C}$ above pre-industrial, reach peak warming $P \in [1.75, 7.5]\,^\circ\mathrm{C}$, remain above $1.5\,^\circ\mathrm{C}$ for duration $D \in [100, 6000]\,\mathrm{yr}$ (nominal parabolic profile; also tested for cosine, flat-top plateau, and asymmetric slow-cooling profiles), and then return linearly over $\max(50,\, 50(1.5 - T_{\mathrm{stab}}))\,\mathrm{yr}$ to stabilise at $T_{\mathrm{stab}} \in \{0.50, 1.00, 1.25, 1.50\}\,^\circ\mathrm{C}$ for $t_{\mathrm{end}} = 40\,\mathrm{kyr}$ (tested $20\text{–}100\,\mathrm{kyr}$), we compute the probabilistic tipping boundary $D_{\max}(P \mid r, T_{\mathrm{stab}})$ such that $P_{\mathrm{tip}}(P, D \mid T_{\mathrm{stab}}) \le r$ for $r \in \{0.05, 0.10, 0.25, 0.50\}$, propagating four uncertainty sources through a **24-structure multi-physics 1D axisymmetric radial GrIS PDE ensemble** ($n_r = 41$, $\Delta r = 25\,\mathrm{km}$, $\Delta t = 20\,\mathrm{yr}$, **$N_{\mathrm{MC}} = 1200$** stratified draws across the full $4 \times 8 \times 7$ grid plus paired $D=0$ [50 draws per structure], supplemented by a dedicated **$N_{\mathrm{MC}} = 2400$** zero-duration baseline [100 draws per structure] and a 6-seed $N=1152$ check pooling to $N=6912$) calibrated to Bochow et al. (2023), Willeit et al. (2026), PISM `pism-debm-simple` source equations, and 11 open CMIP6 NetCDF4 runs (900 model-years of `piControl` across 5 GCMs + 3 `ssp585` `tas`/`pr` pairs).

**Key quantitative findings (primary converged metric: full collapse $V_{\mathrm{final}} < 0.25\,V_0$, i.e. $\gtrsim 5.1\text{–}5.8\,\mathrm{m}$ committed SLR; durations reported only where resolved at 95% confidence):**

1. **Stabilisation-level floor ($D = 0$, no-overshoot commitment risk, $N_{\mathrm{MC}} = 2400$):** Even with zero overshoot above $1.5\,^\circ\mathrm{C}$, the ensemble gives $P_{\mathrm{tip}}(<0.25 V_0 \mid D=0) = 0.0054$ (95% Wilson CI $[0.0032, 0.0092]$) at $T_{\mathrm{stab}} = 0.50\,^\circ\mathrm{C}$, **$0.0567$ ($[0.0481, 0.0666]$)** at $1.00\,^\circ\mathrm{C}$, **$0.1042$ ($[0.0926, 0.1170]$)** at $1.25\,^\circ\mathrm{C}$, and **$0.1842$ ($[0.1692, 0.2002]$)** at $1.50\,^\circ\mathrm{C}$ (paired deterministic $N=1200$ baselines without AR(1) noise: $0.0042, 0.0500, 0.1017, 0.1783$, showing $+0.000$ to $+0.013$ noise-induced tipping near the threshold; grid $N=1200$ paired $D=0$ values agree within sampling error: $0.0100, 0.0467, 0.1075, 0.1767$; a 6-seed $N=1152$ check pooling to $N=6912$ gives $0.0473\,[0.0426, 0.0526]$ at $1.00\,^\circ\mathrm{C}$ and $0.1007\,[0.0938, 0.1080]$ at $1.25\,^\circ\mathrm{C}$). Consequently:
   - At **$T_{\mathrm{stab}} = 1.00\,^\circ\mathrm{C}$**, zero-duration risk already straddles or exceeds $5\%$, so the **$5\%$ safe-duration contour is undetermined** (lower 95% confidence bound is $0\,\mathrm{yr}$ across all peaks); preserving a statistically resolved $\le 5\%$ overshoot window in this ensemble requires long-term stabilisation **below $1.00\,^\circ\mathrm{C}$** (such as $0.50\,^\circ\mathrm{C}$).
   - At **$T_{\mathrm{stab}} = 1.25\,^\circ\mathrm{C}$**, the **$5\%$ risk limit is strictly exceeded at $D=0$** ($0\,\mathrm{yr}$) and the **$10\%$ safe-duration contour is undetermined** (zero-duration risk straddles/exceeds $10\%$).
   - At **$T_{\mathrm{stab}} = 1.50\,^\circ\mathrm{C}$**, both the **$5\%$ and $10\%$ risk limits are strictly exceeded at $D=0$** ($0\,\mathrm{yr}$).
2. **Resolved safe duration contours $D_{\max}(P \mid r, T_{\mathrm{stab}})$ with 95% paired stratified bootstrap CIs ($B=4000$, $N=1200$):**
   - At $T_{\mathrm{stab}} = 0.50\,^\circ\mathrm{C}$ ($r = 0.05$): $D_{\max} = 3524\,[3243, 3858]\,\mathrm{yr}$ ($P=1.75\,^\circ\mathrm{C}$), $2505\,[2136, 3030]\,\mathrm{yr}$ ($2.25\,^\circ\mathrm{C}$), $1736\,[1632, 1850]\,\mathrm{yr}$ ($2.75\,^\circ\mathrm{C}$), $1505\,[1244, 1571]\,\mathrm{yr}$ ($3.25\,^\circ\mathrm{C}$), $944\,[883, 1015]\,\mathrm{yr}$ ($4.0\,^\circ\mathrm{C}$), $654\,[569, 800]\,\mathrm{yr}$ ($5.0\,^\circ\mathrm{C}$), $453\,[431, 477]\,\mathrm{yr}$ ($6.0\,^\circ\mathrm{C}$), $319\,[280, 384]\,\mathrm{yr}$ ($7.5\,^\circ\mathrm{C}$).
   - At $r = 0.10$, safe durations shrink by $1.4\text{–}1.7\times$ from $T_{\mathrm{stab}} = 0.50$ to $1.00\,^\circ\mathrm{C}$: e.g., at $P=2.25, 2.75, 4.0, 5.0, 6.0, 7.5\,^\circ\mathrm{C}$, $D_{\max}$ falls from $3549, 2403, 1348, 892, 591, 432\,\mathrm{yr}$ ($0.50\,^\circ\mathrm{C}$) to $2336\,[1979, 2851]$, $1693\,[1518, 1890]$, $889\,[808, 977]$, $552\,[488, 634]$, $425\,[383, 454]$, $257\,[232, 287]\,\mathrm{yr}$ ($1.00\,^\circ\mathrm{C}$; plus $3805\,[3164, 4627]\,\mathrm{yr}$ at $P=1.75\,^\circ\mathrm{C}$).
   - At $r = 0.25$ across $T_{\mathrm{stab}} = 0.50 \to 1.00 \to 1.25 \to 1.50\,^\circ\mathrm{C}$, resolved durations shrink by $1.8\text{–}2.2\times$: at $P=2.75\,^\circ\mathrm{C}$ from $4187 \to 3726 \to 3318 \to 2370\,[1967, 2913]\,\mathrm{yr}$; at $4.0\,^\circ\mathrm{C}$ from $2054 \to 1755 \to 1560 \to 1074\,[923, 1256]\,\mathrm{yr}$; at $7.5\,^\circ\mathrm{C}$ from $609 \to 487 \to 427 \to 282\,[242, 332]\,\mathrm{yr}$.
3. **Strong departure from the fold inverse-square law:** Power-law fits $D_{\max}(P) \propto (P - 1.5\,^\circ\mathrm{C})^{-\alpha}$ strictly over resolved points ($P \ge 2.75\,^\circ\mathrm{C}$) yield $\alpha = 1.12$ ($r=0.05$ at $0.50\,^\circ\mathrm{C}$), $1.12\text{–}1.20$ ($r=0.10$ at $0.50\text{–}1.00\,^\circ\mathrm{C}$), $1.23\text{–}1.35$ ($r=0.25$), and $1.42\text{–}1.55$ ($r=0.50$) (all $R^2 \ge 0.983$), steeper than the large-$P$ fold asymptote $\sim P^{-1/2}$. Even when the Ritchie et al. (2026) fold formula is **re-calibrated** with our ensemble's own emergent $(T_{\mathrm{crit}}, \tau_{e\text{-fold}})$ distribution ($N=600$, medians $2.25\,^\circ\mathrm{C}$ and $2820\,\mathrm{yr}$), it **overestimates** resolved safe high-peak durations ($P=5.0\text{–}7.5\,^\circ\mathrm{C}$) by **$4.83\text{–}6.65\times$** ($T_{\mathrm{stab}}=0.50\,^\circ\mathrm{C}, r=0.05$), **$6.08\text{–}10.74\times$** ($1.00\,^\circ\mathrm{C}, r=0.10$), and **$5.40\text{–}11.44\times$** ($1.50\,^\circ\mathrm{C}, r=0.25$), because spatially distributed energy-balance/PDD melt expands superlinearly over the ice sheet during large peaks and couples to delayed GIA uplift.
4. **Uncertainty-source hierarchy (4-way decomposition, $N=240$):** At $(P=4.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr}, T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C})$, single-factor main effects on final SLR SD are: **(1) threshold/climate-forcing parameters $1.575\,\mathrm{m}$** ($44.3\%$ of full variance), **(2) model structural spread $0.774\,\mathrm{m}$** ($10.7\%$ main effect; 24-structure ANOVA $\eta^2 = 0.155\text{–}0.180$ across the 4 tested points), **(3) timescale/rheology/GIA parameters $0.303\,\mathrm{m}$** ($1.6\%$), and **(4) CMIP6 AR(1) internal variability $0.001\,\mathrm{m}$** standalone far from the fold — rising to $+0.008$ (AR(1)) and $+0.029$ (red multidecadal noise) in tipping probability near the threshold $(2.5\,^\circ\mathrm{C}, 400\,\mathrm{yr}, T_{\mathrm{stab}}=1.25\,^\circ\mathrm{C})$.
5. **Trajectory-shape asymmetry ($N=240$):** For identical $(P=5.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr}, T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C})$, $P_{\mathrm{tip}}(<0.25 V_0)$ varies by **$3.2\times$** across pathway shapes: asymmetric fast-rise/slow-cooling ($0.188\,[0.143, 0.242]$) $<$ cosine ($0.225\,[0.177, 0.282]$) $<$ parabolic ($0.388\,[0.328, 0.450]$) $<$ flat-top plateau ($0.596\,[0.533, 0.656]$).

**Scope exclusions:** No 3D thermomechanical multi-institution ESM/ice-sheet ensemble (e.g., TIPMIP), no dynamic regional atmosphere/ocean coupling (fixed AMOC, constant present-day ocean boundary, fixed orbital insolation), no tipping-element interactions, no dynamic calving-cliff/subglacial-hydrology evolution, and the secondary partial-loss metric $P_{\mathrm{tip}}(<0.80 V_0)$ is explicitly flagged as grid-sensitive (Section 7). All quantitative bounds hold **strictly for the stated 24-structure PDE ensemble, parameter priors, parabolic nominal pathway, and fixed-orbit assumption**.

---

## 2. Prior Literature and Open-Question Positioning

Sources **actually opened and read** during this study:

| Study | Access / Identifier | What it establishes | What remains open for PC-003868 |
|---|---|---|---|
| Bochow et al. (2023) *Nature* 622, 528–536 (+ Author Correction PMC10686818) | PMC10584691 XML (`doi:10.1038/s41586-023-06503-9`) | Deterministic overshoot runs of two 3D models: **PISM-dEBM-simple** (20 km; intermediate 50–90% states for $\Delta T_{\mathrm{JJA}} \in (1.0, 2.2]\,^\circ\mathrm{C}$, collapse $>2.2\,^\circ\mathrm{C}$) and **Yelmo-REMBO** (16 km; binary, collapse $>1.4\,^\circ\mathrm{C}$). Lingle–Clark GIA ($D=5\times 10^{24}\,\mathrm{N\,m}$, $\eta=10^{21}\,\mathrm{Pa\,s}$), CMIP6 37-model scaling $\Delta\mathrm{GMT}_{\mathrm{PI}} = \Delta T_{\mathrm{JJA}}/1.19 + 0.5\,^\circ\mathrm{C}$, winter/summer $1.61$, precip $3.6\%\,\mathrm{K}^{-1}$. | Deterministic only; no probabilistic $(P, D)$ risk contours, no internal variability, fixed 100/1000/10,000 yr convergence times from year 2100. |
| Lux-Gottschalk & Ritchie (2025) *ESD* 16, 1153–1168 | Full PDF (`doi:10.5194/esd-16-1153-2025`) | Parametric UQ (threshold + linear restoring force / diffusive timescale $t_d$) in conceptual fold ODE and 5-box AMOC model (Wood et al. 2019). | Explicitly omits stochastic internal variability ("without stochastic variability in the system", p. 1164), omits model structural spread, conceptual/box model only, AMOC not GrIS. |
| Faure Ragani & Dijkstra (2025) *ESD* 16, 1287–1301 | Full PDF (`doi:10.5194/esd-16-1287-2025`) | Deterministic implicit global ocean model (THCM) characterizing safe/unsafe AMOC overshoot boundary via North Atlantic salt balance. | Deterministic, single model, no probability/noise/ensemble, AMOC not GrIS. |
| Ritchie et al. (2026) *ERL* 21, 043001 + GitHub `PaulRitchie89/Overshoots_review` | Full PDF (IIASA eprint 21338; `doi:10.1088/1748-9326/ae3cad`) & cloned repo `GTP_paper_overshoots_Fig4.py` | Evaluates 12 tipping elements using fold inverse-square law $D_{\mathrm{crit}}^2 = 6 \tau^2 T_c (P - T_{\mathrm{stab}})/(P - T_c)^2$ with `exponnorm` fits to Armstrong McKay (2022) / Lenton (2023) ranges (GrIS: $T_c = 1.5\,[0.8, 3.0]\,^\circ\mathrm{C}$, $\tau = 10{,}000\,[1000, 15{,}000]\,\mathrm{yr}$). Sec. 7 explicitly calls for process-based, spatially explicit probabilistic overshoot boundaries. | First-order fold law + literature ranges only; no process-based model, no internal variability, no structural spread. |
| Willeit et al. (2026) EarthArXiv preprint (Apr 2026) | Full 32-pp PDF (`doi:10.31223/X5NN2M`) | Coupled CLIMBER-X ($5^\circ\times 5^\circ$) + Yelmo (8 km DIVA) + SEMIX + VILMA 10-kyr projections under 6 SSPs + SSP534-over, ECS $2\text{–}5\,^\circ\mathrm{C}$, 4 perturbed parameters ($\alpha=0.3, 0.5$; $\Gamma=4, 6\,\mathrm{K/km}$; `enh`=2, 4; $c_{f,\mathrm{ref}}\pm 20\%$). Finds $\Delta T_{\mathrm{glob}}^{\mathrm{tip}}\approx 1.6\,^\circ\mathrm{C}$, $\Delta T_{\mathrm{Grl,JJA}}^{\mathrm{tip}}\approx 1.9\,^\circ\mathrm{C}$, intermediate state $\sim 4.5\,\mathrm{m\,SLE}$, fixed-orbit temporary overshoot margin $\sim 1\,^\circ\mathrm{C}$, and orbital-forced $\mathrm{SLR}_{10\mathrm{kyr}} \approx 0.2 + 0.2\,\Delta T_{\mathrm{peak}} + 1.5\max(0, \Delta T_{\mathrm{peak}}-1.5)$. | Single ice-sheet model structure (Yelmo), deterministic (no internal variability), SSP emission pathways rather than probabilistic $(P, D, T_{\mathrm{stab}})$ risk boundaries or variance decomposition. |
| PISM `juliusgarbe/pism-debm-simple` source | Cloned GitHub repo (`localITM.cc`, `pism_config.cdl`) | Exact Krebs-Kanzow (2018) / Zeitz (2021) dEBM-simple melt/albedo/refreezing equations and PDD defaults used by Bochow et al. (2023). | Source code only; no overshoot probabilities. |

*Note on data access:* `tipmip.org` outputs are private and not publicly released here, and Zenodo records checked in triage (`8155423`, `17466786`, `18682049`, `15641330`, `19312031`) returned HTTP 403. Open CMIP6 NetCDF4 files on `esgf-node.ornl.gov` THREDDS were directly accessible (HTTP 200) and read via `h5py`. Secondary references cited inside Bochow (2023), Ritchie (2026), or `localITM.cc` are quoted strictly as tabulated/reported in those opened sources.

---

## 3. Empirical CMIP6 Climate and Internal-Variability Calibration

Eleven open CMIP6 monthly NetCDF4 datasets were downloaded directly from `esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/...` and analyzed by `src/analyze_cmip6.py` (`data/cmip6_calibration.json`; Greenland core box $60^\circ\text{–}84^\circ\mathrm{N},\, 60^\circ\text{–}18^\circ\mathrm{W}$, cosine-latitude weighted; `piControl` series linearly detrended before AR estimation):

### 3.1 `piControl` Internal Variability (900 total model-years, 5 independent GCMs)

| Model | Variant / File | Years | Drift ($^\circ\mathrm{C}$/cen) | $\sigma_{\mathrm{JJA}}$ (K) | AR(1) $\phi_1$ | 10-yr std / AR(1) | 20-yr std / AR(1) | $\sigma_{\mathrm{GMT}}$ (K) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CESM2 | `r1i1p1f1` `050001-059912` (`v20190320`) | 100 | $+0.356$ | 0.527 | 0.029 | 1.08 | 1.07 | 0.125 |
| CanESM5 | `r1i1p1f1` `520101-540012` (`v20190429`) | 200 | $+0.014$ | 0.559 | 0.127 | 1.25 | 1.47 | 0.107 |
| IPSL-CM6A-LR | `r1i1p1f1` `355001-384912` (`v20200326`) | 300 | $+0.254$ | 0.670 | 0.332 | 1.41 | 1.83 | 0.141 |
| MIROC-ES2L | `r1i1p1f2` `185001-204912` (`v20190823`) | 200 | $-0.086$ | 0.398 | 0.195 | 1.31 | 1.58 | 0.121 |
| UKESM1-0-LL | `r1i1p1f2` `245001-254912` (`v20200828`) | 100 | $+1.102$ | 0.682 | 0.140 | 0.78 | 0.79 | 0.111 |
| **Ensemble mean / range** | **5 GCMs** | **900** | — | **0.567** `[0.398, 0.682]` | **0.165** `[0.029, 0.332]` | **1.17** | **1.35** | **0.121** |

Four of five models (all 200–300 yr runs) exhibit 10-yr/20-yr decadal variance above pure AR(1) (up to $1.41\times$ and $1.83\times$ in `IPSL-CM6A-LR`), motivating our explicit red-noise sensitivity test ($\phi_1 = 0.80$, $\sigma_{\mathrm{JJA}} \times 1.167 = 0.662\,\mathrm{K}$). UKESM1-0-LL's 100-yr slice carries a $+1.10\,^\circ\mathrm{C}$/century linear drift (removed by detrending prior to variance/ACF estimation).

### 3.2 `ssp585` Regional Amplification and Precipitation Scaling Cross-Check

| Model | Window | $a_{\mathrm{JJA}} = \Delta T_{\mathrm{JJA}}/\Delta\mathrm{GMT}$ | $a_{\mathrm{DJF}}/a_{\mathrm{JJA}}$ | $\gamma_p$ ($\%\,\mathrm{K}_{\mathrm{JJA}}^{-1}$) |
|---|---|---:|---:|---:|
| CanESM5 (`v20190429`) | 2015–2100 (86 yr) | 0.989 | 1.910 | 6.27 |
| MIROC-ES2L (`v20220314`) | 2015–2100 (86 yr) | 0.860 | 2.265 | 5.88 |
| UKESM1-0-LL (`v20190507`) | 2015–2049 (35 yr) | 1.543 | 0.777 | 2.16 |
| **3-model mean** | — | **1.131** (SD 0.363) | **1.651** | **4.77** (SD 2.27) |
| **Bochow et al. (2023) 37-model fit** | Hist + SSP585 | **1.19** | **1.61** | **3.60** |

Because the 35-yr UKESM1-0-LL slice inflates the 3-model SD, our ensemble centers priors at Bochow's 37-model means ($a_{\mathrm{JJA}} = 1.19$, $a_{\mathrm{DJF}}/a_{\mathrm{JJA}} = 1.61$, $\gamma_p = 0.036\,\mathrm{K}^{-1}$) with inter-model SDs capped to realistic multi-model values ($\sigma_a = 0.20$, $\sigma_{\gamma_p} = 0.015\,\mathrm{K}^{-1}$). Exact THREDDS URLs for all 11 files are listed in Appendix A.

---

## 4. Multi-Physics Process-Based GrIS Model Ensemble

### 4.1 Governing PDE (`src/gris_pde.py`)

We solve the 1D axisymmetric radial Shallow Ice Approximation (SIA) mass-conservation PDE on $r \in [0, 1000\,\mathrm{km}]$ with coastline calving cutoff $R_{\mathrm{calv}} = 755\,\mathrm{km}$ (and marine flotation cutoff $H < -(\rho_w/\rho_i) b$ when $b < 0$), Glen's law $n = 3$, $\rho_i = 910\,\mathrm{kg\,m^{-3}}$, $\rho_w = 1028\,\mathrm{kg\,m^{-3}}$, $\rho_m = 3300\,\mathrm{kg\,m^{-3}}$, $g = 9.81\,\mathrm{m\,s^{-2}}$, $A_{\mathrm{eff}} = 2.4\times 10^{-24}\,\mathrm{Pa^{-3}\,s^{-1}}$:

$$\frac{\partial H}{\partial t} = -\frac{1}{r}\frac{\partial}{\partial r}\!\left(r q\right) + \dot{m}(r, t), \qquad s = b + H, \qquad V_{\mathrm{SLE}} = \frac{\rho_i}{\rho_w A_{\mathrm{ocean}}}\int_0^{R_{\mathrm{dom}}} 2\pi r H\,dr.$$

Time integration uses a conservative staggered-grid nonlinear **backward-Euler Picard solver** (2 iterations, adaptive sub-stepping for $dt_s D_{\max}/\Delta r^2 > 3$) with zero-allocation Thomas tridiagonal solve. For large-ensemble evaluation ($N_{\mathrm{MC}} = 1200\text{–}2400$), `eval_batch_parallel` evaluates all members in parallel across threads using an exact cubic Hermite table for `calov_greve(sigma=5.0, T)` (max error $2.0\times 10^{-9}$ vs `scipy.special.erfc`), exact mid-year symmetry for PDD and EBM-coupled bulk sums, precomputed per-step Coulomb bed factors, and independent per-member `xoshiro256**` AR(1) block-average noise streams guaranteeing exact Common Random Numbers (CRN) across all $(P, D, T_{\mathrm{stab}}, t_{\mathrm{end}}, \Delta t)$ evaluations (verified across all 24 structures to agree with `run_trajectory_fast` to $7.7\times 10^{-8}\,\mathrm{m\,SLE}$).

**Anomaly-anchored lapse-rate and precipitation feedbacks:** All ensemble trajectories anchor temperature and precipitation to each structure's equilibrium surface $s_0(r) = b_0(r) + H_0(r)$:

$$T_{\mathrm{JJA}}(r,t) = T_{\mathrm{ref}}(r, s_0) - \Gamma_T\big(s(r,t)-s_0(r)\big) + \Delta T_{\mathrm{JJA}}(t),$$
$$P(r,t) = P_{\mathrm{ref}}(r, s_0)\exp\!\Big(\gamma_p\big[\Delta T_{\mathrm{ann}}(t) - \Gamma_T(s(r,t)-s_0(r))\big]\Big),$$

where $\Delta T_{\mathrm{JJA}} = a_{\mathrm{JJA}}(\Delta\mathrm{GMT}_{\mathrm{PI}} - 0.5\,^\circ\mathrm{C}) + \xi_t$ and $\Delta T_{\mathrm{ann}} = \frac{1}{2}(1 + a_{\mathrm{DJF}}/a_{\mathrm{JJA}}) a_{\mathrm{JJA}}(\Delta\mathrm{GMT}_{\mathrm{PI}} - 0.5\,^\circ\mathrm{C}) + \frac{1}{2}\xi_t$.

### 4.2 Twenty-Four Distinct Model Structures ($3 \times 2 \times 2 \times 2$)

1. **SMB physics (3):** `dEBM-simple` (Krebs-Kanzow/Bochow 2023 diurnal insolation-temperature-albedo balance), `PDD` (Calov–Greve positive degree-day), and `EBM-coupled` (REMBO-inspired bulk energy balance with local atmospheric albedo-warming feedback $\beta_{\mathrm{atm}}=1.5\,\mathrm{K}$).
2. **Ice dynamics (2):** pure `SIA` vs `SIA+Coulomb` regularized-Coulomb pseudo-plastic sliding (Bochow 2023 $\phi(b)$, $q_s=0.5$, $u_0=100\,\mathrm{m\,yr^{-1}}$).
3. **Bedrock morphology (2):** `RIM` (recessed interior basin $+430\,\mathrm{m}$ with coastal highland rim $+520\,\mathrm{m}$ at $520\,\mathrm{km}$) vs `FLAT` (smooth parabolic bed without coastal rim pin).
4. **GIA physics (2 + ablation):** `Lingle-Clark` 16-mode zero-order Hankel viscoelastic half-space ($D=5\times 10^{24}\,\mathrm{N\,m}$, $\eta=10^{21}\,\mathrm{Pa\,s}$) vs local `ELRA` relaxation ($\tau_{\mathrm{GIA}}=3000\,\mathrm{yr}$), plus a `No-GIA` ablation initialized on the depressed present-day bed.

### 4.3 Calibration Summary and Emergent Thresholds (`data/structural_models.json`)

Each $(\text{SMB}, \text{bed})$ pair uses a single scalar temperature offset $T_{\mathrm{cal}}$ spun up for $40\,\mathrm{kyr}$ at $\mathrm{GMT}_{\mathrm{PI}} = 0.5\,^\circ\mathrm{C}$ to match present-day GrIS volume ($7.42\,\mathrm{m\,SLE}$, BedMachine v5):

![24-structure equilibrium stability](figs/fig1_structural_stability.png)

| Structural group | $T_{\mathrm{cal}}$ ($^\circ\mathrm{C}$) | $V_0$ (m SLE) | $H_{\max}$ (m) | $\Delta T_{\mathrm{JJA}}^{\mathrm{crit}}$ ($<0.25 V_0$) | $\mathrm{GMT}^{\mathrm{crit}}$ ($<0.25 V_0$) | $\tau_{e\text{-fold}}$ at $T_c+1\,^\circ\mathrm{C}$ (yr) | Intermediate state |
|---|---:|---:|---:|---:|---:|---:|---|
| `dEBM-simple \| RIM` (4) | $+2.55$ | $6.83\text{–}7.23$ | $3360\text{–}3499$ | $2.2\,^\circ\mathrm{C}$ | $2.35\,^\circ\mathrm{C}$ | LC: $3660\text{–}3680$; ELRA: $3420\text{–}3440$ | Yes (4/4) |
| `dEBM-simple \| FLAT` (4) | $+0.85$ | $7.18\text{–}7.35$ | $2909\text{–}2971$ | $1.6\,^\circ\mathrm{C}$ | $1.85\,^\circ\mathrm{C}$ | LC: $3540\text{–}3900$; ELRA: $2800\text{–}3200$ | Yes (4/4) |
| `PDD \| RIM` (4) | $+3.60$ | $7.28\text{–}7.35$ | $3394\text{–}3510$ | $2.6\,^\circ\mathrm{C}$ | $2.69\,^\circ\mathrm{C}$ | LC: $3300$; ELRA: $2980\text{–}3000$ | Yes (4/4) |
| `PDD \| FLAT` (4) | $+2.00$ | $7.26\text{–}7.80$ | $2919\text{–}2988$ | $1.6\,^\circ\mathrm{C}$ | $1.85\,^\circ\mathrm{C}$ | LC: $3640\text{–}3880$; ELRA: $2780\text{–}3180$ | Yes (4/4) |
| `EBM-coupled \| RIM` (4) | $-1.05$ | $6.74\text{–}6.83$ | $3359\text{–}3472$ | $2.0\,^\circ\mathrm{C}$ | $2.18\,^\circ\mathrm{C}$ | LC: $3080\text{–}3100$; ELRA: $2800\text{–}2820$ | Yes (4/4) |
| `EBM-coupled \| FLAT` (4) | $-3.05$ | $7.30\text{–}7.77$ | $2918\text{–}2986$ | $1.6\text{–}1.8\,^\circ\mathrm{C}$ | $1.85\text{–}2.01\,^\circ\mathrm{C}$ | LC: $3580\text{–}3800$; ELRA: $3200\text{–}3620$ | Yes (4/4) |
| **`No-GIA` ablation (`dEBM\|SIA\|RIM`)** | $+2.55$ | $5.84$ (at $0\,^\circ\mathrm{C}$) | — | **$0.8\,^\circ\mathrm{C}$** | **$1.17\,^\circ\mathrm{C}$** | — | Collapsed by $0.8\,^\circ\mathrm{C}$ |

Across a balanced stratified subset of **$N = 600$** members from the main ensemble (25 per structure; parameter priors unchanged: $a_{\mathrm{JJA}}\sim\mathcal{N}_{\mathrm{tr}}(1.19, 0.20; [0.85, 1.65])$, $a_{\mathrm{DJF}}/a_{\mathrm{JJA}}\sim\mathcal{N}_{\mathrm{tr}}(1.61, 0.15; [1.2, 2.1])$, $\gamma_p\sim\mathcal{N}_{\mathrm{tr}}(0.036, 0.015; [0.01, 0.07])$, $\Gamma_T\sim U(4.5, 7.0)\,\mathrm{K\,km^{-1}}$, $\alpha_{\mathrm{ice}}\sim U(0.41, 0.53)$, $\mathrm{DDF}_{\mathrm{ice}}\sim U(0.0074, 0.0102)\,\mathrm{m\,i.e.\,K^{-1}\,d^{-1}}$, $\Delta T_{\mathrm{res}}\sim\mathcal{N}_{\mathrm{tr}}(0, 0.40; [-0.9, 1.1])\,^\circ\mathrm{C}$, $E_{\mathrm{SIA}}\sim\mathrm{LogN}(\ln 3, 0.35)$ clipped $[1.5, 6.0]$, sliding strength $\sim U(0.75, 1.25)$, $\eta_m\sim\mathrm{LogU}(0.3, 3.0)\times 10^{21}\,\mathrm{Pa\,s}$, $\tau_{\mathrm{GIA}}\sim\mathrm{LogU}(1500, 5000)\,\mathrm{yr}$, CMIP6 $\sigma_{\mathrm{JJA}}\sim U(0.398, 0.682)\,\mathrm{K}$, $\phi_1\sim U(0.029, 0.332)$), the emergent equilibrium distributions (scan $0.00\text{–}4.50\,^\circ\mathrm{C}$, step $0.25\,^\circ\mathrm{C}$, $99.83\%$ tipped by $4.5\,^\circ\mathrm{C}$) are:

- $\mathrm{GMT}_{\mathrm{crit}}(<0.25 V_0)$: median **$2.25\,^\circ\mathrm{C}$**, P5–P95 **$[1.225, 3.75]\,^\circ\mathrm{C}$**, P25–P75 $[1.75, 3.00]\,^\circ\mathrm{C}$.
- $\mathrm{GMT}_{\mathrm{crit}}(<0.80 V_0)$: median **$2.00\,^\circ\mathrm{C}$**, P5–P95 **$[0.75, 3.25]\,^\circ\mathrm{C}$**, P25–P75 $[1.50, 2.50]\,^\circ\mathrm{C}$.
- $\tau_{e\text{-fold}}$ (at $T_{\mathrm{crit}} + 1\,^\circ\mathrm{C}$, continuous $20\,\mathrm{yr}$ integration): median **$2820\,\mathrm{yr}$**, P5–P95 **$[2060, 3820]\,\mathrm{yr}$**, P25–P75 $[2480, 3190]\,\mathrm{yr}$ (**$3.5\times$ shorter** than Armstrong McKay 2022 central $10{,}000\,\mathrm{yr}$).

*Honest note on emergent threshold center:* Our full-collapse median ($2.25\,^\circ\mathrm{C}$) sits above Armstrong McKay (2022)'s $1.5\,^\circ\mathrm{C}$ and Willeit (2026)'s $1.6\,^\circ\mathrm{C}$ because the ensemble anchors `dEBM|RIM` collapse to Bochow's PISM-dEBM complete-loss threshold ($2.35\,^\circ\mathrm{C}$); member-by-member pairing with the re-calibrated fold law isolates functional-form departure from this prior-location difference.

---

## 5. Probabilistic $(P, D)$ Boundaries, Confidence Intervals, Fold-Law Comparison, and Variance Decomposition

![Probabilistic safe-overshoot maps](figs/fig2_prob_overshoot_maps.png)

### 5.1 Zero-Duration Commitment Risk and Multi-Seed Verification (`data/gris_overshoot_prob.json`)

To resolve low-risk boundaries cleanly and diagnose seed sensitivity near $r = 0.05$ and $r = 0.10$, we evaluate the $D = 0$ no-overshoot baseline with (i) the main $N = 1200$ grid ensemble, (ii) an independent high-$N$ ensemble ($N = 2400$, plus paired $N = 1200$ deterministic runs without AR(1) noise), and (iii) six independent seeds (`20261225` and `1`–`5`) at $N = 1152$ each (pooled $N = 6912$):

| $T_{\mathrm{stab}}$ | High-$N$ $D=0$ ($N=2400$) $P_{0.25}$ [95% Wilson CI] | Grid $D=0$ ($N=1200$) $P_{0.25}$ [95% CI] | Deterministic $D=0$ ($N=1200$, paired shift) | 6-seed $N=1152$ check (pooled $N=6912$) | Status against $r = 0.05, 0.10, 0.25$ |
|---|---:|---:|---:|---|---|
| **$0.50\,^\circ\mathrm{C}$** | **0.0054** `[0.0032, 0.0092]` | 0.0100 `[0.0057, 0.0174]` | 0.0042 (`+0.0000`) | — | Strictly $<0.05$ (all $r$ resolved) |
| **$1.00\,^\circ\mathrm{C}$** | **0.0567** `[0.0481, 0.0666]` | 0.0467 `[0.0361, 0.0601]` | 0.0500 (`+0.0075`) | `0.0373–0.0677`; pooled **0.0473** `[0.0426, 0.0526]` | **Straddles/exceeds $0.05$** ($5\%$ undetermined); strictly $<0.10$ |
| **$1.25\,^\circ\mathrm{C}$** | **0.1042** `[0.0926, 0.1170]` | 0.1075 `[0.0912, 0.1263]` | 0.1017 (`+0.0050`) | `0.0920–0.1215`; pooled **0.1007** `[0.0938, 0.1080]` | **Strictly $>0.05$** (`0 yr`); **straddles/exceeds $0.10$** ($10\%$ undetermined); strictly $<0.25$ |
| **$1.50\,^\circ\mathrm{C}$** | **0.1842** `[0.1692, 0.2002]` | 0.1767 `[0.1561, 0.1993]` | 0.1783 (`+0.0125`) | — | **Strictly $>0.10$** (`0 yr` for $5\%, 10\%$); strictly $<0.25$ |

Direct verification at $N = 2400$ of the three 5%-risk points at $T_{\mathrm{stab}} = 1.00\,^\circ\mathrm{C}$ from the earlier $N=144$ submission confirms they were not supported: $(1.75\,^\circ\mathrm{C}, 1608\,\mathrm{yr})$ yields $P_{0.25} = 0.0642\,[0.0550, 0.0747]$, $(4.0\,^\circ\mathrm{C}, 414\,\mathrm{yr})$ yields $0.0629\,[0.0539, 0.0733]$, and $(7.5\,^\circ\mathrm{C}, 203\,\mathrm{yr})$ yields $0.0729\,[0.0632, 0.0840]$ — all strictly above $0.05$ at 95% confidence.

### 5.2 Safe Duration Limits $D_{\max}(P \mid r, T_{\mathrm{stab}})$ with 95% Confidence Intervals (yr, primary metric $V_{\mathrm{final}} < 0.25 V_0$)

Confidence intervals are computed via **paired stratified nonparametric bootstrap** ($B = 4000$ resamples within each of the 24 strata, preserving CRN coupling across $D \in \{0, 100, 200, 400, 800, 1500, 3000, 6000\}\,\mathrm{yr}$, with Pool-Adjacent-Violators isotonic projection in $D$ and exact order-statistic $[2.5\%, 97.5\%]$ quantiles). **Resolution rule:**
- **`0`**: zero-duration risk strictly exceeds $r$ at 95% confidence on both the $N=1200$ grid and $N=2400$ baseline ($D_{\mathrm{hi}} = 0$).
- **`>6000`**: entire 95% CI exceeds $6000\,\mathrm{yr}$ ($D_{\mathrm{lo}} > 6000\,\mathrm{yr}$).
- **`D_max [D_lo, D_hi]`**: resolved finite safe duration — zero-duration risk strictly below $r$ at 95% confidence on both ensembles AND $100 \le D_{\mathrm{lo}} \le D_{\max} \le D_{\mathrm{hi}} \le 6000\,\mathrm{yr}$.
- **`undet.`**: undetermined — either zero-duration risk straddles/exceeds $r$ (so $D_{\mathrm{lo}} = 0\,\mathrm{yr}$: all $P$ at $1.00\,^\circ\mathrm{C}, r=0.05$ and $1.25\,^\circ\mathrm{C}, r=0.10$), or the upper 95% CI extends past $6000\,\mathrm{yr}$ (lower 95% bound noted below).

| $T_{\mathrm{stab}}$ ($N=2400$ $D=0$) | $r$ | $P=1.75$ | $2.25$ | $2.75$ | $3.25$ | $4.00$ | $5.00$ | $6.00$ | $7.50\,^\circ\mathrm{C}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **$0.50\,^\circ\mathrm{C}$** (`0.0054`) | $0.05$ | **3524** `[3243,3858]` | **2505** `[2136,3030]` | **1736** `[1632,1850]` | **1505** `[1244,1571]` | **944** `[883,1015]` | **654** `[569,800]` | **453** `[431,477]` | **319** `[280,384]` |
| | $0.10$ | undet.$^\dagger$ | **3549** `[3345,3763]` | **2403** `[2202,2665]` | **1818** `[1734,1909]` | **1348** `[1224,1508]` | **892** `[857,929]` | **591** `[554,640]` | **432** `[419,446]` |
| | $0.25$ | $>6000$ | $>6000$ | **4187** `[3960,4436]` | **3126** `[2940,3288]` | **2054** `[1971,2145]` | **1396** `[1314,1500]` | **954** `[921,988]` | **609** `[586,637]` |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | **5625** `[5321,5987]` | **3594** `[3427,3763]` | **2222** `[2146,2302]` | **1531** `[1460,1603]` | **987** `[955,1021]` |
| **$1.00\,^\circ\mathrm{C}$** (`0.0567`) | $0.05$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ |
| | $0.10$ | **3805** `[3164,4627]` | **2336** `[1979,2851]` | **1693** `[1518,1890]` | **1288** `[1078,1530]` | **889** `[808,977]` | **552** `[488,634]` | **425** `[383,454]` | **257** `[232,287]` |
| | $0.25$ | $>6000$ | undet.$^\dagger$ | **3726** `[3486,3984]` | **2635** `[2422,2900]` | **1755** `[1664,1844]` | **1119** `[1052,1194]` | **813** `[750,850]` | **487** `[466,510]` |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | **5110** `[4836,5438]` | **3241** `[3058,3422]` | **2002** `[1927,2080]` | **1338** `[1279,1407]` | **850** `[810,889]` |
| **$1.25\,^\circ\mathrm{C}$** (`0.1042`) | $0.05$ | **0** | **0** | **0** | **0** | **0** | **0** | **0** | **0** |
| | $0.10$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ | undet.$^*$ |
| | $0.25$ | $>6000$ | undet.$^\dagger$ | **3318** `[3057,3578]` | **2206** `[2015,2431]` | **1560** `[1426,1654]` | **955** `[891,1024]` | **641** `[584,710]` | **427** `[404,450]` |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | **4783** `[4514,5088]` | **3012** `[2821,3199]` | **1862** `[1784,1940]` | **1206** `[1153,1262]` | **765** `[723,814]` |
| **$1.50\,^\circ\mathrm{C}$** (`0.1842`) | $0.05, 0.10$ | **0** | **0** | **0** | **0** | **0** | **0** | **0** | **0** |
| | $0.25$ | $>6000$ | **4002** `[3401,4735]` | **2370** `[1967,2913]` | **1719** `[1536,1922]` | **1074** `[923,1256]` | **690** `[559,826]` | **468** `[420,523]` | **282** `[242,332]` |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | **4463** `[4187,4787]` | **2725** `[2539,2950]` | **1686** `[1598,1775]` | **1091** `[1040,1148]` | **661** `[624,703]` |

*$^*$ Zero-duration risk straddles or exceeds $r$ ($D_{\mathrm{lo}} = 0\,\mathrm{yr}$ across all $P$); upper 95% bootstrap bounds span $190\text{–}1951\,\mathrm{yr}$ at $(1.00\,^\circ\mathrm{C}, r=0.05)$ and $128\text{–}2121\,\mathrm{yr}$ at $(1.25\,^\circ\mathrm{C}, r=0.10)$, so no positive safe duration is resolved. $^\dagger$ Upper 95% CI exceeds the $6000\,\mathrm{yr}$ grid limit; resolved 95% lower bounds are $\ge 4772\,\mathrm{yr}$ at $(0.50\,^\circ\mathrm{C}, r=0.10, P=1.75)$, $\ge 5290\,\mathrm{yr}$ at $(1.00\,^\circ\mathrm{C}, r=0.25, P=2.25)$, and $\ge 4586\,\mathrm{yr}$ at $(1.25\,^\circ\mathrm{C}, r=0.25, P=2.25)$.*

### 5.3 Comparison to the Fold Inverse-Square Law Baseline (`Overshoots_review/GTP_paper_overshoots_Fig4.py`)

Comparing against **(i) `F_L`** (Ritchie et al. 2026 `exponnorm` fits to Armstrong McKay 2022 ranges $T_c = 1.5\,[0.8, 3.0]\,^\circ\mathrm{C}, \tau = 10{,}000\,[1000, 15{,}000]\,\mathrm{yr}$) and **(ii) `F_R`** (same formula plugged directly with our ensemble's own mid-bin-corrected emergent $(T_{\mathrm{crit}}-0.125\,^\circ\mathrm{C}, \tau_{e\text{-fold}})$ pairs, $N=600$):

- **Scaling exponent $\alpha$** in $D_{\max}(P) \propto (P - 1.5\,^\circ\mathrm{C})^{-\alpha}$ (fitted strictly over resolved contours for $P \ge 2.75\,^\circ\mathrm{C}$, all $R^2 \ge 0.983$): $\alpha = 1.12, 1.12, 1.23, 1.42$ at $T_{\mathrm{stab}}=0.50\,^\circ\mathrm{C}$ ($r=0.05, 0.10, 0.25, 0.50$); $1.20, 1.28, 1.46$ at $1.00\,^\circ\mathrm{C}$ ($r=0.10, 0.25, 0.50$); $1.31, 1.50$ at $1.25\,^\circ\mathrm{C}$ ($r=0.25, 0.50$); $1.35, 1.55$ at $1.50\,^\circ\mathrm{C}$ ($r=0.25, 0.50$) — all much steeper than the large-$P$ fold asymptote ($0.5$).
- **Ratio $D_{\max}^{\mathrm{F_R}} / D_{\max}^{\mathrm{PDE}}$ at resolved high peaks ($P = 5.0, 6.0, 7.5\,^\circ\mathrm{C}$):** `4.83, 6.61, 6.65` ($T_{\mathrm{stab}}=0.50\,^\circ\mathrm{C}, r=0.05$); `4.04, 5.50, 7.04` ($0.50\,^\circ\mathrm{C}, r=0.10$); `6.08, 7.44, 10.74` ($1.00\,^\circ\mathrm{C}, r=0.10$); `4.29, 4.89, 7.24` ($1.00\,^\circ\mathrm{C}, r=0.25$); `4.53, 5.83, 7.98` ($1.25\,^\circ\mathrm{C}, r=0.25$); `5.40, 7.29, 11.44` ($1.50\,^\circ\mathrm{C}, r=0.25$). Even after exact $(T_{\mathrm{crit}}, \tau_{e\text{-fold}})$ re-calibration, the fold law overestimates resolved safe high-$P$ durations by **$\sim 3.8\text{–}11.4\times$**.
- **At $(P=4.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr})$:** `PDE p025` [95% CI] vs `F_L` vs `F_R` is `0.115 [0.098, 0.134] / 0.000 / 0.013` ($T_{\mathrm{stab}}=0.50$), `0.187 [0.166, 0.210] / 0.094 / 0.050` ($1.00$), `0.235 [0.212, 0.260] / 0.284 / 0.110` ($1.25$), and `0.298 [0.273, 0.325] / 0.499 / 0.177` ($1.50$).

![Contours, emergent thresholds, and main effects](figs/fig3_contours_emergent_vardecomp.png)

### 5.4 Four-Way Variance Decomposition ($N = 240$)

| Point $(P, D, T_{\mathrm{stab}})$ | Full $P_{0.25}$ [95% CI] | SLR SD (m) | $\eta^2_{\mathrm{all\,24}}$ | $\eta^2_{\mathrm{bed}}$ | $\eta^2_{\mathrm{SMB}}$ | $\eta^2_{\mathrm{GIA}}$ | $\eta^2_{\mathrm{dyn}}$ | $\Delta P_{0.25}$ fixed (`struct` / `thresh` / `time` / `noise`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $(3.25, 1500, 1.00)$ | 0.104 `[0.072, 0.149]` | 2.043 | 0.180 | 0.033 | 0.028 | 0.000 | 0.008 | $-0.083 / -0.104 / +0.004 / -0.013$ |
| $(4.00, 1500, 1.00)$ | 0.175 `[0.132, 0.228]` | 2.368 | 0.166 | 0.021 | 0.033 | 0.006 | 0.001 | $-0.087 / -0.129 / +0.008 / -0.004$ |
| $(5.00, 1500, 1.00)$ | 0.338 `[0.281, 0.400]` | 2.735 | 0.160 | 0.000 | 0.032 | 0.006 | 0.000 | $-0.037 / -0.037 / +0.004 / -0.004$ |
| $(4.00, 1500, 1.50)$ | 0.296 `[0.242, 0.356]` | 2.612 | 0.155 | 0.024 | 0.024 | 0.000 | 0.002 | $-0.125 / -0.029 / -0.004 / -0.013$ |

Single-factor main effects at $(4.0, 1500, 1.00)$ ($N=240$, varying ONLY one source) give final SLR SD (fraction of full variance): **`thresh` $1.575\,\mathrm{m}$ ($44.3\%$), `struct` $0.774\,\mathrm{m}$ ($10.7\%$), `timescale` $0.303\,\mathrm{m}$ ($1.6\%$), `noise` $0.001\,\mathrm{m}$ ($0.0\%$)** (interaction terms supply the remaining $\sim 43\%$). Structural axis tipping probabilities at $(4.0, 1500, 1.00)$: SMB `dEBM-simple` $0.100$, `PDD` $0.113$, `EBM-coupled` $0.313$; dynamics `SIA` $0.150$, `SIA+Coulomb` $0.200$; bed `RIM` $0.175$ (`mean_slr`: $2.17\,\mathrm{m}$), `FLAT` $0.175$ ($2.85\,\mathrm{m}$); GIA `Lingle-Clark` $0.175$ ($2.69\,\mathrm{m}$), `ELRA` $0.175$ ($2.33\,\mathrm{m}$).

---

## 6. Sensitivities, Willeit (2026) Comparison, and 2D Asymmetric Cross-Check

![Sensitivities, Willeit 2026 comparison, and convergence](figs/fig4_sensitivities_willeit_conv.png)

- **Trajectory shape ($T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C}$, $N=240$, CMIP6 AR(1)):** At $(5.0\,^\circ\mathrm{C}, 1500\,\mathrm{yr})$, $P_{0.25}$ = `asymmetric` **$0.188$** `[0.143, 0.242]`, `cosine` **$0.225$** `[0.177, 0.282]`, `parabolic` **$0.388$** `[0.328, 0.450]`, `plateau` **$0.596$** `[0.533, 0.656]` ($3.2\times$ span); at $(6.0\,^\circ\mathrm{C}, 800\,\mathrm{yr})$: $0.121, 0.125, 0.225, 0.463$ ($3.8\times$ span).
- **Red-noise / multidecadal persistence ($N=240$):** At near-threshold $(2.5\,^\circ\mathrm{C}, 400\,\mathrm{yr}, T_{\mathrm{stab}}=1.25\,^\circ\mathrm{C})$, $P_{0.25}$ rises modestly from $0.129$ `[0.093, 0.178]` (deterministic) $\to 0.138$ `[0.100, 0.187]` (CMIP6 AR(1)) $\to 0.158$ `[0.118, 0.210]` (red $\phi_1=0.80$, $\sigma=0.662\,\mathrm{K}$); $P_{0.80}$ rises $0.213 \to 0.225 \to 0.254$. On multi-millennial GrIS timescales, internal atmospheric variability shifts tipping probability by $\sim 1\text{–}3$ percentage points, far smaller than threshold and structural uncertainty.
- **Comparison to Willeit et al. (2026) EarthArXiv (`doi:10.31223/X5NN2M`, $N=240$):** For $D=1000\,\mathrm{yr}$ overshoots returning to $T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C}$ over $10\,\mathrm{kyr}$, ensemble mean $\mathrm{SLR}_{10\mathrm{kyr}}$ is $0.62\,\mathrm{m}$ ($P=1.0$), $0.71\,\mathrm{m}$ ($1.5$), $0.86\,\mathrm{m}$ ($2.0$), $1.05\,\mathrm{m}$ ($2.5$), $1.28\,\mathrm{m}$ ($3.0$), $1.82\,\mathrm{m}$ ($4.0$), $2.69\,\mathrm{m}$ ($5.0$). Willeit et al.'s Eq. (1) ($0.40, 0.50, 1.35, 2.20, 3.05, 4.75, 6.45\,\mathrm{m}$) is steeper above $1.5\,^\circ\mathrm{C}$ because CLIMBER-X+Yelmo includes increasing high-latitude summer orbital insolation and multi-millennial SSP $\mathrm{CO_2}$ tails rather than a fixed-orbit $1000\,\mathrm{yr}$ return to $1.0\,^\circ\mathrm{C}$.
- **2D Cartesian asymmetric GrIS cross-check (`src/gris_2d_check.py`, `data/gris_2d_check.json`):** A $25\times 45$ ($\Delta x = 53\,\mathrm{km}$) elongated Greenland-proportioned SIA+dEBM-simple+ELRA PDE with $60^\circ\text{–}82^\circ\mathrm{N}$ insolation/temperature gradients and elevated East Greenland mountains ($V_0=8.37\,\mathrm{m\,SLE}$, $H_{\max}=3448\,\mathrm{m}$) reproduces south-first asymmetric retreat (at $\Delta T_{\mathrm{JJA}}=2.2\,^\circ\mathrm{C}$, South $= 0.15$ vs North $= 0.85$, total $= 5.00\,\mathrm{m\,SLE}$; full collapse at $2.6\,^\circ\mathrm{C}$, $V=0.09\,\mathrm{m\,SLE}$). For overshoots at $T_{\mathrm{stab}}=1.0\,^\circ\mathrm{C}$, the single-structure 2D model loses less ice than the 1D multi-structure ensemble mean at moderate overshoots (e.g. $P=4.5, D=1000$: $1.10\,\mathrm{m}$ vs 1D bilinear-interpolated $2.41\,\mathrm{m}$ in $\log D$, $2.32\,\mathrm{m}$ linear-$D$) and transitions more sharply to full collapse at $P=6.0, D=4000$ ($8.35\,\mathrm{m}$ vs 1D $6.71\,\mathrm{m}$ in $\log D$, $6.67\,\mathrm{m}$ linear-$D$).

![2D Cartesian asymmetric cross-check](figs/fig5_2d_cross_check.png)

---

## 7. Convergence Verification

Evaluated at $(P=4.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr}, T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C})$ (`grid_dt` uses 96 paired CRN draws over 4 representative structures; `t_end` uses $N=240$ and `N_MC` uses the full 24-structure ensemble up to $N=2400$):

| Axis | Resolution / Setting | $P_{\mathrm{tip}}(<0.25 V_0)$ [95% CI] | $P_{\mathrm{tip}}(<0.80 V_0)$ | Mean SLR (m) | Status |
|---|---|---:|---:|---:|---|
| Spatial / $\Delta t$ | $n_r=41$ ($25.0\,\mathrm{km}$), $\Delta t=40\,\mathrm{yr}$ | 0.1979 | 0.6458 | 2.940 | coarse |
| Spatial / $\Delta t$ | **$n_r=41$ ($25.0\,\mathrm{km}$), $\Delta t=20\,\mathrm{yr}$ (nominal)** | **0.1979** | **0.6562** | **2.940** | **nominal** |
| Spatial / $\Delta t$ | $n_r=61$ ($16.7\,\mathrm{km}$), $\Delta t=20\,\mathrm{yr}$ | 0.2292 | 0.5417 | 2.787 | refined |
| Spatial / $\Delta t$ | $n_r=81$ ($12.5\,\mathrm{km}$), $\Delta t=20\,\mathrm{yr}$ | 0.2292 | 0.4167 | 2.390 | refined |
| Spatial / $\Delta t$ | $n_r=81$ ($12.5\,\mathrm{km}$), $\Delta t=10\,\mathrm{yr}$ | 0.2292 | 0.4167 | 2.377 | refined |
| Spatial / $\Delta t$ | $n_r=81$ ($12.5\,\mathrm{km}$), $\Delta t=5\,\mathrm{yr}$ | 0.2292 | 0.3750 | 2.348 | +1 beyond |
| Spatial / $\Delta t$ | **$n_r=161$ ($6.25\,\mathrm{km}$), $\Delta t=10\,\mathrm{yr}$** | **0.2292** | **0.2292** | **1.960** | **+2 beyond** |
| Horizon $t_{\mathrm{end}}$ | $20\,\mathrm{kyr}$ ($N=240$) | 0.1792 | 0.6167 | 2.587 | — |
| Horizon $t_{\mathrm{end}}$ | **$40\,\mathrm{kyr}$ (nominal, $N=240$)** | **0.1792** | **0.5917** | **2.562** | **nominal** |
| Horizon $t_{\mathrm{end}}$ | $60\,\mathrm{kyr}$ ($N=240$) | 0.1792 | 0.5875 | 2.556 | refined |
| Horizon $t_{\mathrm{end}}$ | **$100\,\mathrm{kyr}$ ($N=240$)** | **0.1750** | **0.5875** | **2.549** | **+1 beyond** |
| Monte Carlo $N_{\mathrm{MC}}$ | $144$ (earlier submission) | $0.1389 \pm 0.0291$ `[0.0917, 0.2048]` | 0.5417 | 2.345 | under-resolved |
| Monte Carlo $N_{\mathrm{MC}}$ | $288$ | $0.1875 \pm 0.0227$ `[0.1466, 0.2366]` | 0.5903 | 2.652 | refined |
| Monte Carlo $N_{\mathrm{MC}}$ | $576$ | $0.1649 \pm 0.0151$ `[0.1369, 0.1974]` | 0.6128 | 2.614 | refined |
| Monte Carlo $N_{\mathrm{MC}}$ | **$1200$ (nominal grid)** | **$0.1867 \pm 0.0111$ `[0.1656, 0.2097]`** | **0.5967** | **2.645** | **nominal** |
| Monte Carlo $N_{\mathrm{MC}}$ | **$2400$ (+1 beyond)** | **$0.1837 \pm 0.0077$ `[0.1688, 0.1997]`** | **0.5992** | **2.621** | **+1 beyond** |

**Critical convergence disclosure:**
1. **Primary metric $P_{\mathrm{tip}}(<0.25 V_0)$ is converged in grid, $\Delta t$, $t_{\mathrm{end}}$, and $N_{\mathrm{MC}}$:** identical at **`0.2292`** from $n_r=61$ ($16.7\,\mathrm{km}$) through $n_r=161$ ($6.25\,\mathrm{km}$) and across $\Delta t = 20, 10, 5\,\mathrm{yr}$ (within $0.031$ of nominal $n_r=41$'s $0.1979$); stable at $0.175\text{–}0.179$ across $t_{\mathrm{end}} = 20\text{–}100\,\mathrm{kyr}$; and converged in Monte Carlo sampling from $N=1200$ ($0.1867 \pm 0.0111$) to $N=2400$ ($0.1837 \pm 0.0077$).
2. **Secondary partial-loss metric $P_{\mathrm{tip}}(<0.80 V_0)$ is NOT grid-converged** and drops monotonically from $0.656$ ($25\,\mathrm{km}$) $\to 0.542$ ($16.7\,\mathrm{km}$) $\to 0.417$ ($12.5\,\mathrm{km}$) $\to 0.229$ ($6.25\,\mathrm{km}$). We therefore **do not claim converged quantitative bounds for $P_{\mathrm{tip}}(<0.80 V_0)$** and treat it solely as a qualitative indicator.

---

## 8. Weakest Step and What Remains Open

**Weakest step:** Two coupled idealizations dominate systematic uncertainty:
1. **1D axisymmetric radial geometry and parameterized climate/ocean forcing rather than a 3D multi-institution coupled ESM+ice-sheet ensemble (e.g., TIPMIP):** The primary ensemble uses idealized `RIM`/`FLAT` beds at $25\,\mathrm{km}$ radial resolution (causing $P_{0.80}$ discretization sensitivity and a $-0.031$ offset in $P_{0.25}$ relative to $6.25\text{–}16.7\,\mathrm{km}$), fixed orbital insolation (omitting the multi-millennial insolation rise in Willeit et al. 2026), fixed present-day ocean forcing, and no dynamic atmosphere/AMOC coupling beyond $\beta_{\mathrm{atm}}$.
2. **Prior calibration and unresolved boundary regimes:** Anchoring `dEBM|RIM` to Bochow's complete-loss threshold ($2.35\,^\circ\mathrm{C}$) centers the ensemble's emergent full-collapse median at $2.25\,^\circ\mathrm{C}$ (above Armstrong McKay 2022's $1.5\,^\circ\mathrm{C}$ and Willeit 2026's $1.6\,^\circ\mathrm{C}$), and at $T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C}$ ($r=0.05$) and $1.25\,^\circ\mathrm{C}$ ($r=0.10$) the zero-duration risk itself straddles/exceeds the target risk limit so finite safe durations cannot be resolved.

**What remains open:** Replacing this 24-structure 1D/2D PDE ensemble with a **publicly released multi-institution 3D coupled ESM+ice-sheet overshoot ensemble (such as TIPMIP)** incorporating dynamic atmosphere/ocean/AMOC feedbacks, bed-resolved outlet glaciers, orbital forcing, and finer resolution ($\le 6\text{–}8\,\mathrm{km}$) to converge intermediate-state thresholds ($<0.80 V_0$) — and repeating for the other real-world tipping elements (WAIS, AMOC, SPG, Amazon, permafrost).

---

## 9. Reproducibility and File Manifest

All code, data, and figures live in this folder:
- `src/analyze_cmip6.py`: analyzes 11 CMIP6 NetCDF4 files via `h5py` $\to$ `data/cmip6_calibration.json`.
- `src/gris_pde.py`: multi-physics 1D radial GrIS PDE (3 SMB $\times$ 2 dynamics $\times$ 2 beds $\times$ 2 GIA + `No-GIA`, Picard SIA solver, 16-mode Hankel Lingle–Clark operator, `run_trajectory_fast`, `eval_batch_parallel`, `compute_emergent_parallel`, continuous `measure_tau_efold_continuous`, anomaly-anchored $s_0$ feedbacks).
- `src/gris_2d_check.py`: $25\times 45$ 2D Cartesian asymmetric GrIS cross-check $\to$ `data/gris_2d_check.json`.
- `src/run_ensemble.py`: master reproducible pipeline (`SEED=20261225`, `N_MC_GRID=1200`, `N_MC_D0=2400`, 2 CPU cores via `NUMBA_NUM_THREADS=2`, $<500\,\mathrm{MB}$ RAM, ~45 min) $\to$ `data/structural_models.json`, `data/gris_overshoot_prob.json`.
- `src/make_figures.py`: generates `figs/fig1_structural_stability.png` through `figs/fig5_2d_cross_check.png`.

Exact reproduction command (run from the folder root):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=2
python3 -u src/gris_2d_check.py && \
python3 -u src/run_ensemble.py && \
python3 -u src/make_figures.py
```

### Appendix A: ESGF CMIP6 Dataset Provenance (`esgf-node.ornl.gov`)
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/NCAR/CESM2/piControl/r1i1p1f1/Amon/tas/gn/v20190320/tas_Amon_CESM2_piControl_r1i1p1f1_gn_050001-059912.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/CCCma/CanESM5/piControl/r1i1p1f1/Amon/tas/gn/v20190429/tas_Amon_CanESM5_piControl_r1i1p1f1_gn_520101-540012.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/IPSL/IPSL-CM6A-LR/piControl/r1i1p1f1/Amon/tas/gr/v20200326/tas_Amon_IPSL-CM6A-LR_piControl_r1i1p1f1_gr_355001-384912.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/MIROC/MIROC-ES2L/piControl/r1i1p1f2/Amon/tas/gn/v20190823/tas_Amon_MIROC-ES2L_piControl_r1i1p1f2_gn_185001-204912.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/MOHC/UKESM1-0-LL/piControl/r1i1p1f2/Amon/tas/gn/v20200828/tas_Amon_UKESM1-0-LL_piControl_r1i1p1f2_gn_245001-254912.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/CCCma/CanESM5/ssp585/r1i1p1f1/Amon/{tas,pr}/gn/v20190429/{tas,pr}_Amon_CanESM5_ssp585_r1i1p1f1_gn_201501-210012.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/MIROC/MIROC-ES2L/ssp585/r1i1p1f2/Amon/{tas,pr}/gn/v20220314/{tas,pr}_Amon_MIROC-ES2L_ssp585_r1i1p1f2_gn_201501-210012.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp585/r1i1p1f2/Amon/{tas,pr}/gn/v20190507/{tas,pr}_Amon_UKESM1-0-LL_ssp585_r1i1p1f2_gn_201501-204912.nc`
