# PC-003868: Probabilistic Peak-Warming and Duration Safe-Overshoot Boundaries for the Greenland Ice Sheet

**Proposed verdict:** `partial` (rigorous multi-physics, uncertainty-propagated probabilistic $(P, D)$ safe-overshoot boundaries derived from a calibrated 24-structure process-based PDE ensemble for the Greenland Ice Sheet with empirical CMIP6 internal-variability/forcing calibration and a 2D asymmetric PDE cross-check, while full multi-institution 3D coupled ESM+ice-sheet overshoot ensembles such as TIPMIP remain publicly unreleased and Zenodo model archives are HTTP-403 gated here).

---

## 1. Exact Claim and Scope

For the **Greenland Ice Sheet (GrIS)** subjected to global mean surface temperature ($\Delta\mathrm{GMT}_{\mathrm{PI}}$) overshoot pathways that rise from $0.5\,^\circ\mathrm{C}$ (1980–2000 reference) past a target $T_{\mathrm{target}} = 1.5\,^\circ\mathrm{C}$ above pre-industrial, reach peak warming $P \in [1.75, 7.5]\,^\circ\mathrm{C}$, remain above $1.5\,^\circ\mathrm{C}$ for duration $D \in [100, 6000]\,\mathrm{yr}$ (nominal parabolic profile; also tested for cosine, flat-top plateau, and asymmetric slow-cooling profiles), and then return linearly over $\max(50,\, 50(1.5 - T_{\mathrm{stab}}))\,\mathrm{yr}$ to stabilise at $T_{\mathrm{stab}} \in \{0.50, 1.00, 1.25, 1.50\}\,^\circ\mathrm{C}$ for $t_{\mathrm{end}} = 40\,\mathrm{kyr}$ (tested $20\text{–}100\,\mathrm{kyr}$), we compute the probabilistic tipping boundary $D_{\max}(P \mid r, T_{\mathrm{stab}})$ such that $P_{\mathrm{tip}}(P, D \mid T_{\mathrm{stab}}) \le r$ for $r \in \{0.05, 0.10, 0.25, 0.50\}$, propagating four uncertainty sources through a **24-structure multi-physics 1D axisymmetric radial GrIS PDE ensemble** ($n_r = 41$, $\Delta r = 25\,\mathrm{km}$, $\Delta t = 20\,\mathrm{yr}$, $N_{\mathrm{MC}} = 144$ stratified draws; 6 draws per structure) calibrated to Bochow et al. (2023), Willeit et al. (2026), PISM `pism-debm-simple` source equations, and 11 open CMIP6 NetCDF4 runs (900 model-years of `piControl` across 5 GCMs + 3 `ssp585` `tas`/`pr` pairs).

**Key quantitative findings (primary converged metric: full collapse $V_{\mathrm{final}} < 0.25\,V_0$, i.e. $\gtrsim 5.1\text{–}5.8\,\mathrm{m}$ committed SLR):**

1. **Stabilisation-level floor ($D = 0$, no-overshoot commitment risk):** Even with zero overshoot above $1.5\,^\circ\mathrm{C}$, the ensemble gives $P_{\mathrm{tip}}(<0.25 V_0 \mid D=0) = 0.014$ at $T_{\mathrm{stab}} = 0.50\,^\circ\mathrm{C}$, $0.042$ at $1.00\,^\circ\mathrm{C}$, $0.069$ at $1.25\,^\circ\mathrm{C}$, and $0.167$ at $1.50\,^\circ\mathrm{C}$ (deterministic threshold fractions without AR(1) noise: $0.014, 0.035, 0.063, 0.146$, showing $+0.007$ to $+0.021$ noise-induced tipping near the threshold). Consequently, at **$T_{\mathrm{stab}} = 1.25\,^\circ\mathrm{C}$** the $5\%$ risk limit is violated for **all** overshoots, and at **$T_{\mathrm{stab}} = 1.50\,^\circ\mathrm{C}$** both the $5\%$ and $10\%$ risk limits are violated for **all** overshoots — quantitatively confirming the precautionary conclusion of Ritchie et al. (2026) / Stokes et al. (2025) that long-term return to $\le 1.0\,^\circ\mathrm{C}$ is required to preserve a finite $\le 5\%$ overshoot window (within Monte Carlo SE $\pm 0.017$ at $T_{\mathrm{stab}} = 1.00\,^\circ\mathrm{C}$).
2. **Safe duration contours $D_{\max}(P \mid r, T_{\mathrm{stab}})$ shrink steeply with $T_{\mathrm{stab}}$ and $P$:**
   - At $T_{\mathrm{stab}} = 0.50\,^\circ\mathrm{C}$ ($r = 0.05$): $D_{\max} = 4146\,\mathrm{yr}$ ($P=1.75\,^\circ\mathrm{C}$), $1955\,\mathrm{yr}$ ($2.75\,^\circ\mathrm{C}$), $1017\,\mathrm{yr}$ ($4.0\,^\circ\mathrm{C}$), $804\,\mathrm{yr}$ ($5.0\,^\circ\mathrm{C}$), $500\,\mathrm{yr}$ ($6.0\,^\circ\mathrm{C}$), $401\,\mathrm{yr}$ ($7.5\,^\circ\mathrm{C}$).
   - At $T_{\mathrm{stab}} = 1.00\,^\circ\mathrm{C}$ ($r = 0.05$): $D_{\max}$ drops by $1.9\text{–}2.6\times$ to $1608, 834, 414, 407, 207, 203\,\mathrm{yr}$ at the same peaks; for $r = 0.10$: $3291\,\mathrm{yr}$ ($2.25\,^\circ\mathrm{C}$), $1045\,\mathrm{yr}$ ($4.0\,^\circ\mathrm{C}$), $760\,\mathrm{yr}$ ($5.0\,^\circ\mathrm{C}$), $460\,\mathrm{yr}$ ($6.0\,^\circ\mathrm{C}$), $354\,\mathrm{yr}$ ($7.5\,^\circ\mathrm{C}$).
   - At $T_{\mathrm{stab}} = 1.25\,^\circ\mathrm{C}$ ($r = 0.10$): $D_{\max}$ shrinks further to $1530\,\mathrm{yr}$ ($2.75\,^\circ\mathrm{C}$), $845\,\mathrm{yr}$ ($4.0\,^\circ\mathrm{C}$), $452\,\mathrm{yr}$ ($5.0\,^\circ\mathrm{C}$), $348\,\mathrm{yr}$ ($6.0\,^\circ\mathrm{C}$), $224\,\mathrm{yr}$ ($7.5\,^\circ\mathrm{C}$).
   - At $T_{\mathrm{stab}} = 1.50\,^\circ\mathrm{C}$ ($r = 0.25$): $D_{\max} = 3158\,\mathrm{yr}$ ($2.75\,^\circ\mathrm{C}$), $1399\,\mathrm{yr}$ ($4.0\,^\circ\mathrm{C}$), $861\,\mathrm{yr}$ ($5.0\,^\circ\mathrm{C}$), $521\,\mathrm{yr}$ ($6.0\,^\circ\mathrm{C}$), $306\,\mathrm{yr}$ ($7.5\,^\circ\mathrm{C}$).
3. **Strong departure from the fold inverse-square law:** Power-law fits $D_{\max}(P) \propto (P - 1.5\,^\circ\mathrm{C})^{-\alpha}$ for $P \ge 2.75\,^\circ\mathrm{C}$ yield $\alpha = 1.01\text{–}1.04$ ($r=0.05$), $1.13\text{–}1.22$ ($r=0.10$), $1.26\text{–}1.45$ ($r=0.25$), and $1.42\text{–}1.57$ ($r=0.50$), steeper than the large-$P$ fold scaling $D_{\mathrm{crit}} \propto (P - T_{\mathrm{stab}})^{1/2}/(P - T_c) \sim P^{-1/2}$. Even when the Ritchie et al. (2026) fold formula is **re-calibrated** with our ensemble's own uncensored emergent $(T_{\mathrm{crit}}, \tau_{\mathrm{efold}})$ distribution (medians $2.50\,^\circ\mathrm{C}$ and $2810\,\mathrm{yr}$), the fold formula **overestimates** safe durations by **$4.15\text{–}6.30\times$** at $T_{\mathrm{stab}}=0.50\,^\circ\mathrm{C}, r=0.05, P=5.0\text{–}7.5\,^\circ\mathrm{C}$ and **$4.69\text{–}14.84\times$** at $T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C}, r=0.05\text{–}0.10$, because spatially distributed energy-balance/PDD melt expands superlinearly over the ice sheet during large peaks and couples to delayed GIA uplift.
4. **Uncertainty-source hierarchy (4-way decomposition):** At $(P=4.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr}, T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C})$, single-factor main effects on final SLR SD are: **(1) threshold/climate-forcing parameters $1.563\,\mathrm{m}$** ($48.9\%$ of full variance), **(2) model structural spread $0.774\,\mathrm{m}$** ($12.0\%$ main effect; ANOVA $\eta^2 = 0.164\text{–}0.273$ across the 4 tested points, led by bedrock regime $\eta^2 = 0.005\text{–}0.122$, GIA $0.006\text{–}0.022$, SMB $0.004\text{–}0.020$, sliding $0.0001$), **(3) timescale/rheology/GIA parameters $0.339\,\mathrm{m}$** ($2.3\%$), and **(4) CMIP6 AR(1) internal variability $0.001\,\mathrm{m}$** standalone far from the fold — rising to $+0.014$ (AR(1)) and $+0.021$ (red multidecadal noise) in tipping probability near the threshold $(2.5\,^\circ\mathrm{C}, 400\,\mathrm{yr}, T_{\mathrm{stab}}=1.25\,^\circ\mathrm{C})$.
5. **Trajectory-shape asymmetry:** For identical $(P=5.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr}, T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C})$, $P_{\mathrm{tip}}(<0.25 V_0)$ varies by **$3.4\times$** across pathway shapes: asymmetric fast-rise/slow-cooling ($0.167$) $<$ cosine ($0.208$) $<$ parabolic ($0.306$) $<$ flat-top plateau ($0.569$).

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

*Note on data access:* `tipmip.org` outputs are private/not publicly released here, and Zenodo records checked in triage (`8155423`, `17466786`, `18682049`, `15641330`, `19312031`) returned HTTP 403. Open CMIP6 NetCDF4 files on `esgf-node.ornl.gov` THREDDS were directly accessible (HTTP 200) and read via `h5py`. Note: secondary references cited inside Bochow (2023), Ritchie (2026), or `localITM.cc` (e.g., Armstrong McKay 2022, Lenton 2023, Robinson 2012, Stokes 2025, Krebs-Kanzow 2018, Zeitz 2021) are quoted strictly as tabulated/reported in those opened sources.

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

Notice that 4 of 5 models (all 200–300 yr runs) exhibit **10-yr/20-yr decadal variance above pure AR(1)** (up to $1.41\times$ and $1.83\times$ in the 300-yr `IPSL-CM6A-LR` run), motivating our explicit red-noise sensitivity test ($\phi_1 = 0.80$, $\sigma_{\mathrm{JJA}} \times 1.167 = 0.662\,\mathrm{K}$). Note UKESM1-0-LL's 100-yr slice carries a $+1.10\,^\circ\mathrm{C}$/century linear drift (removed by detrending prior to variance/ACF estimation).

### 3.2 `ssp585` Regional Amplification and Precipitation Scaling Cross-Check

| Model | Window | $a_{\mathrm{JJA}} = \Delta T_{\mathrm{JJA}}/\Delta\mathrm{GMT}$ | $a_{\mathrm{DJF}}/a_{\mathrm{JJA}}$ | $\gamma_p$ ($\%\,\mathrm{K}_{\mathrm{JJA}}^{-1}$) |
|---|---|---:|---:|---:|
| CanESM5 (`v20190429`) | 2015–2100 (86 yr) | 0.989 | 1.910 | 6.27 |
| MIROC-ES2L (`v20220314`) | 2015–2100 (86 yr) | 0.860 | 2.265 | 5.88 |
| UKESM1-0-LL (`v20190507`) | 2015–2049 (35 yr) | 1.543 | 0.777 | 2.16 |
| **3-model mean** | — | **1.131** (SD 0.363) | **1.651** | **4.77** (SD 2.27) |
| **Bochow et al. (2023) 37-model fit** | Hist + SSP585 | **1.19** | **1.61** | **3.60** |

The 3-model CMIP6 check agrees closely in central tendency with Bochow et al.'s (2023) 37-model regression; because the 35-yr UKESM1-0-LL slice inflates the 3-model SD, our ensemble centers priors at Bochow's 37-model means ($a_{\mathrm{JJA}} = 1.19$, $a_{\mathrm{DJF}}/a_{\mathrm{JJA}} = 1.61$, $\gamma_p = 0.036\,\mathrm{K}^{-1}$) with inter-model SDs capped to realistic multi-model values ($\sigma_a = 0.20$, $\sigma_{\gamma_p} = 0.015\,\mathrm{K}^{-1}$).

*(Exact THREDDS URLs for all 11 files are recorded in `src/analyze_cmip6.py` provenance and in `data/cmip6_calibration.json` filenames; full URLs listed in Appendix A.)*

---

## 4. Multi-Physics Process-Based GrIS Model Ensemble

### 4.1 Governing PDE (`src/gris_pde.py`)

We solve the 1D axisymmetric radial Shallow Ice Approximation (SIA) mass-conservation PDE on $r \in [0, 1000\,\mathrm{km}]$ with coastline calving cutoff $R_{\mathrm{calv}} = 755\,\mathrm{km}$ (and marine flotation cutoff $H < -(\rho_w/\rho_i) b$ when $b < 0$), Glen's law $n = 3$, $\rho_i = 910\,\mathrm{kg\,m^{-3}}$, $\rho_w = 1028\,\mathrm{kg\,m^{-3}}$, $\rho_m = 3300\,\mathrm{kg\,m^{-3}}$, $g = 9.81\,\mathrm{m\,s^{-2}}$, $A_{\mathrm{eff}} = 2.4\times 10^{-24}\,\mathrm{Pa^{-3}\,s^{-1}}$:

$$\frac{\partial H}{\partial t} = -\frac{1}{r}\frac{\partial}{\partial r}\!\left(r q\right) + \dot{m}(r, t), \qquad s = b + H, \qquad V_{\mathrm{SLE}} = \frac{\rho_i}{\rho_w A_{\mathrm{ocean}}}\int_0^{R_{\mathrm{dom}}} 2\pi r H\,dr.$$

Time integration uses a conservative staggered-grid nonlinear **backward-Euler Picard solver** (2 iterations, adaptive sub-stepping for $dt_s D_{\max}/\Delta r^2 > 3$) with zero-allocation Thomas tridiagonal solve (`run_trajectory_fast` verified to match `run_trajectory` to $8.88\times 10^{-16}\,\mathrm{m\,SLE}$). Fixing the single-pass lagged-diffusivity oscillation initially detected at $n_r=81, 161$ restored strict grid and time-step convergence (Section 7).

**Anomaly-anchored lapse-rate and precipitation feedbacks:** To eliminate spurious Day-0 warming/drying shocks when perturbing $\Gamma_T$ or $\gamma_p$ away from the spinup state (an early self-audit caught $\mathrm{corr}(\mathrm{tip}@0.50\,^\circ\mathrm{C}, \Gamma_T) = -0.437$ and $+0.299$ for $\gamma_p$ when applied from sea level), all ensemble trajectories anchor temperature and precipitation to each structure's equilibrium surface $s_0(r) = b_0(r) + H_0(r)$:

$$T_{\mathrm{JJA}}(r,t) = T_{\mathrm{ref}}(r, s_0) - \Gamma_T\big(s(r,t)-s_0(r)\big) + \Delta T_{\mathrm{JJA}}(t),$$
$$P(r,t) = P_{\mathrm{ref}}(r, s_0)\exp\!\Big(\gamma_p\big[\Delta T_{\mathrm{ann}}(t) - \Gamma_T(s(r,t)-s_0(r))\big]\Big),$$

where $\Delta T_{\mathrm{JJA}} = a_{\mathrm{JJA}}(\Delta\mathrm{GMT}_{\mathrm{PI}} - 0.5\,^\circ\mathrm{C}) + \xi_t$ and $\Delta T_{\mathrm{ann}} = \frac{1}{2}(1 + a_{\mathrm{DJF}}/a_{\mathrm{JJA}}) a_{\mathrm{JJA}}(\Delta\mathrm{GMT}_{\mathrm{PI}} - 0.5\,^\circ\mathrm{C}) + \frac{1}{2}\xi_t$. After anchoring, the Day-0 correlation dropped to $+0.113$ ($\Gamma_T$) and $-0.150$ ($\gamma_p$), with $P_{\mathrm{tip}}(0.50\,^\circ\mathrm{C}, D=0) = 0.014$ (down from $0.118$).

### 4.2 Twenty-Four Distinct Model Structures ($3 \times 2 \times 2 \times 2$)

1. **SMB physics (3):**
   - `dEBM-simple`: 12-point annual Krebs-Kanzow diurnal insolation-temperature-albedo balance (`localITM.cc`, $S_0=1367\,\mathrm{W\,m^{-2}}$, $\phi=17.5^\circ$, $\tau_a(s)=0.57+3.7\times 10^{-5}s$, Bochow 2023 $c_1=20\,\mathrm{W\,m^{-2}\,K^{-1}}$, $c_2=-50\,\mathrm{W\,m^{-2}}$, $\alpha_{\mathrm{snow}}=0.82$, $\alpha_{\mathrm{ice}}=0.47$, linear refreezing ramp $-4.5$ to $+4.85\,^\circ\mathrm{C}$, $\sigma_d=5.0\,\mathrm{K}$).
   - `PDD`: Positive Degree-Day (`TemperatureIndex.cc`, Calov–Greve expectation, $\mathrm{DDF}_{\mathrm{snow}}=3.30$, $\mathrm{DDF}_{\mathrm{ice}}=8.79\,\mathrm{mm\,i.e.\,K^{-1}\,d^{-1}}$, $r_f=0.60$).
   - `EBM-coupled`: REMBO-inspired bulk energy balance adding bare-ice/land transition fraction $f_{\mathrm{bare}}$ and local atmospheric albedo-warming feedback $\beta_{\mathrm{atm}}(\alpha_{\mathrm{snow}}-\alpha_{\mathrm{eff}})$ ($\beta_{\mathrm{atm}}=1.5\,\mathrm{K}$).
2. **Ice dynamics (2):** pure `SIA` ($q = -\Gamma_{\mathrm{SIA}} H^5 |\partial s/\partial r|^2 \partial s/\partial r$) vs `SIA+Coulomb` adding regularized-Coulomb pseudo-plastic sliding (Bochow 2023 $\phi(b)$ linear from $0.5^\circ$ at $b\le -700\,\mathrm{m}$ to $40^\circ$ at $b\ge 700\,\mathrm{m}$, $q_s=0.5$, $u_0=100\,\mathrm{m\,yr^{-1}}$).
3. **Bedrock / bistability morphology (2):** `RIM` (recessed interior basin $+430\,\mathrm{m}$ unloaded with coastal highland rim $+520\,\mathrm{m}$ at $520\,\mathrm{km}$ — stabilizing intermediate states, PISM-dEBM-like) vs `FLAT` (smooth parabolic bed without rim pin — sharper collapse, Yelmo-REMBO-like).
4. **GIA physics (2 + ablation):** `Lingle-Clark` viscoelastic thin elastic plate on viscous half-space solved via 16-mode zero-order Hankel spectral operator ($\tau(k) = 2\eta k/(\rho_m g + D k^4)$, $D=5\times 10^{24}\,\mathrm{N\,m}$, $\eta=10^{21}\,\mathrm{Pa\,s}$; 16 vs 32 modes verified to $0.0001\,\mathrm{m}$) vs local `ELRA` relaxation ($\tau_{\mathrm{GIA}}=3000\,\mathrm{yr}$), plus a `No-GIA` ablation initialized on the depressed present-day bed.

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

Two notable structural results emerge immediately (with continuous `measure_tau_efold_continuous` integration at $20\,\mathrm{yr}$ resolution preserving the viscoelastic mode state $w_m$): (a) removing GIA uplift (starting from the depressed present-day bed) collapses the ice sheet by $\Delta T_{\mathrm{JJA}} = 0.8\,^\circ\mathrm{C}$ vs $2.2\,^\circ\mathrm{C}$ with GIA, directly reproducing Bochow et al.'s (2023) qualitative finding; (b) **Lingle–Clark viscoelastic half-space GIA yields collapse timescales ($\tau_{e\text{-fold}} = 3080\text{–}3900\,\mathrm{yr}$) comparable to, and only slightly slower ($1.05\text{–}1.31\times$ per paired model) than, local ELRA ($\tau_{e\text{-fold}} = 2780\text{–}3620\,\mathrm{yr}$)** at $T_{\mathrm{crit}} + 1\,^\circ\mathrm{C}$, because surface melt dominates rapid retreat once the threshold is exceeded by $1\,^\circ\mathrm{C}$.

Across the full 144-member uncertainty ensemble (parameter priors: $a_{\mathrm{JJA}}\sim\mathcal{N}_{\mathrm{tr}}(1.19, 0.20; [0.85, 1.65])$, $a_{\mathrm{DJF}}/a_{\mathrm{JJA}}\sim\mathcal{N}_{\mathrm{tr}}(1.61, 0.15; [1.2, 2.1])$, $\gamma_p\sim\mathcal{N}_{\mathrm{tr}}(0.036, 0.015; [0.01, 0.07])$, $\Gamma_T\sim U(4.5, 7.0)\,\mathrm{K\,km^{-1}}$, $\alpha_{\mathrm{ice}}\sim U(0.41, 0.53)$, $\mathrm{DDF}_{\mathrm{ice}}\sim U(0.0074, 0.0102)\,\mathrm{m\,i.e.\,K^{-1}\,d^{-1}}$, residual offset $\Delta T_{\mathrm{res}}\sim\mathcal{N}_{\mathrm{tr}}(0, 0.40; [-0.9, 1.1])\,^\circ\mathrm{C}$, $E_{\mathrm{SIA}}\sim\mathrm{LogN}(\ln 3, 0.35)$ clipped $[1.5, 6.0]$, sliding strength $\sim U(0.75, 1.25)$, $\eta_m\sim\mathrm{LogU}(0.3, 3.0)\times 10^{21}\,\mathrm{Pa\,s}$, $\tau_{\mathrm{GIA}}\sim\mathrm{LogU}(1500, 5000)\,\mathrm{yr}$, CMIP6 $\sigma_{\mathrm{JJA}}\sim U(0.398, 0.682)\,\mathrm{K}$, $\phi_1\sim U(0.029, 0.332)$), the **uncensored emergent distributions** (scan $0.00\text{–}4.50\,^\circ\mathrm{C}$, step $0.25\,^\circ\mathrm{C}$, $100\%$ tipped by $4.5\,^\circ\mathrm{C}$) are:

- $\mathrm{GMT}_{\mathrm{crit}}(<0.25 V_0)$: median **$2.50\,^\circ\mathrm{C}$**, P5–P95 **$[1.25, 3.75]\,^\circ\mathrm{C}$**, P25–P75 $[2.00, 3.00]\,^\circ\mathrm{C}$.
- $\mathrm{GMT}_{\mathrm{crit}}(<0.80 V_0)$: median **$2.00\,^\circ\mathrm{C}$**, P5–P95 **$[1.00, 3.50]\,^\circ\mathrm{C}$**, P25–P75 $[1.50, 2.50]\,^\circ\mathrm{C}$.
- $\tau_{e\text{-fold}}$ (at $T_{\mathrm{crit}} + 1\,^\circ\mathrm{C}$, continuous $20\,\mathrm{yr}$ integration): median **$2810\,\mathrm{yr}$**, P5–P95 **$[2140, 3865]\,\mathrm{yr}$**, P25–P75 $[2520, 3145]\,\mathrm{yr}$ (**$3.6\times$ shorter** than Armstrong McKay 2022 central $10{,}000\,\mathrm{yr}$; consistent with Bochow 2023's $<5000\,\mathrm{yr}$ complete loss at $7\,^\circ\mathrm{C}$).

*Honest note on emergent threshold center:* Our full-collapse median ($2.50\,^\circ\mathrm{C}$) sits above Armstrong McKay (2022)'s $1.5\,^\circ\mathrm{C}$ and Willeit (2026)'s $1.6\,^\circ\mathrm{C}$ because the ensemble anchors the `dEBM|RIM` collapse to Bochow's PISM-dEBM complete-loss threshold ($2.35\,^\circ\mathrm{C}$); our onset/partial-loss median ($2.00\,^\circ\mathrm{C}$, P10 $= 1.25\,^\circ\mathrm{C}$) tracks the lower edge. Exact member-by-member pairing with the re-calibrated fold law removes this prior-location difference when testing functional-form departure.

---

## 5. Probabilistic $(P, D)$ Boundaries, Fold-Law Comparison, and Variance Decomposition

![Probabilistic safe-overshoot maps](figs/fig2_prob_overshoot_maps.png)

### 5.1 Safe Duration Limits $D_{\max}(P \mid r, T_{\mathrm{stab}})$ (yr, primary metric $V_{\mathrm{final}} < 0.25 V_0$)

Log-$D$ linear interpolation on the $8\times 7$ grid (`data/gris_overshoot_prob.json`). `0` = risk already exceeded at $D=0$ (no-overshoot commitment); `>6000` = safe across the tested range.

| $T_{\mathrm{stab}}$ ($D=0$ risk) | Risk $r$ | $P=1.75$ | $2.25$ | $2.75$ | $3.25$ | $4.00$ | $5.00$ | $6.00$ | $7.50\,^\circ\mathrm{C}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **$0.50\,^\circ\mathrm{C}$** ($0.014$) | $0.05$ | 4146 | 2735 | 1955 | 1512 | 1017 | 804 | 500 | 401 |
| | $0.10$ | $>6000$ | 3895 | 3021 | 1995 | 1508 | 939 | 735 | 445 |
| | $0.25$ | $>6000$ | $>6000$ | 4435 | 3474 | 2035 | 1500 | 997 | 608 |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | 5613 | 3435 | 2274 | 1484 | 979 |
| **$1.00\,^\circ\mathrm{C}$** ($0.042$) | $0.05$ | 1608 | 1542 | 834 | 820 | 414 | 407 | 207 | 203 |
| | $0.10$ | $>6000$ | 3291 | 1934 | 1608 | 1045 | 760 | 460 | 354 |
| | $0.25$ | $>6000$ | $>6000$ | 3991 | 3000 | 1874 | 1167 | 873 | 520 |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | 5102 | 3000 | 2011 | 1289 | 834 |
| **$1.25\,^\circ\mathrm{C}$** ($0.069$) | $0.05$ | **0** | **0** | **0** | **0** | **0** | **0** | **0** | **0** |
| | $0.10$ | 3446 | 1979 | 1530 | 1029 | 845 | 452 | 348 | 224 |
| | $0.25$ | $>6000$ | $>6000$ | 3657 | 2580 | 1667 | 1074 | 700 | 457 |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | 4836 | 2867 | 1942 | 1211 | 777 |
| **$1.50\,^\circ\mathrm{C}$** ($0.167$) | $0.05, 0.10$ | **0** | **0** | **0** | **0** | **0** | **0** | **0** | **0** |
| | $0.25$ | $>6000$ | 5144 | 3158 | 1936 | 1399 | 861 | 521 | 306 |
| | $0.50$ | $>6000$ | $>6000$ | $>6000$ | 4547 | 2603 | 1669 | 1120 | 632 |

*(Note: Monte Carlo binomial SE on grid probabilities is $\sqrt{p(1-p)/144} \le 0.042$, e.g. $\pm 0.018$ at $p=0.05$, $\pm 0.025$ at $p=0.10$.)*

### 5.2 Comparison to the Fold Inverse-Square Law Baseline (`Overshoots_review/GTP_paper_overshoots_Fig4.py`)

We compare against **(i) `F_L`** (Ritchie et al. 2026 `exponnorm` fits to Armstrong McKay 2022 ranges $T_c = 1.5\,[0.8, 3.0]\,^\circ\mathrm{C}, \tau = 10{,}000\,[1000, 15{,}000]\,\mathrm{yr}$) and **(ii) `F_R`** (same formula plugged directly with our ensemble's own mid-bin-corrected emergent $(T_{\mathrm{crit}}-0.125\,^\circ\mathrm{C}, \tau_{e\text{-fold}})$ pairs):

- **Scaling exponent $\alpha$** in $D_{\max}(P) \propto (P - 1.5\,^\circ\mathrm{C})^{-\alpha}$ ($P \ge 2.75\,^\circ\mathrm{C}$): $\alpha = 1.04, 1.18, 1.26, 1.42$ at $T_{\mathrm{stab}}=0.50\,^\circ\mathrm{C}$ ($r=0.05, 0.10, 0.25, 0.50$); $1.01, 1.13, 1.30, 1.46$ at $1.00\,^\circ\mathrm{C}$; $1.22, 1.33, 1.48$ at $1.25\,^\circ\mathrm{C}$; $1.45, 1.57$ at $1.50\,^\circ\mathrm{C}$ — all steeper than the large-$P$ fold asymptote ($0.5$).
- **Ratio $D_{\max}^{\mathrm{F_R}} / D_{\max}^{\mathrm{PDE}}$ at $P = 5.0, 6.0, 7.5\,^\circ\mathrm{C}$:** `4.15, 6.30, 6.26` ($T_{\mathrm{stab}}=0.50\,^\circ\mathrm{C}, r=0.05$); `7.67, 14.84, 9.18` ($1.00\,^\circ\mathrm{C}, r=0.05$); `4.69, 7.24, 8.64` ($1.00\,^\circ\mathrm{C}, r=0.10$); `7.37, 9.05, 12.52` ($1.25\,^\circ\mathrm{C}, r=0.10$); `4.98, 6.96, 10.81` ($1.50\,^\circ\mathrm{C}, r=0.25$). Thus, even after matching $(T_{\mathrm{crit}}, \tau_{e\text{-fold}})$, the fold law overpredicts safe high-peak overshoot durations by **$\sim 4\text{–}15\times$**.
- **At $(P=4.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr})$:** `PDE p025` vs `F_L` vs `F_R` is `0.097 / 0.000 / 0.014` ($T_{\mathrm{stab}}=0.50$), `0.132 / 0.094 / 0.035` ($1.00$), `0.201 / 0.284 / 0.062` ($1.25$), and `0.257 / 0.499 / 0.146` ($1.50$). Relative to `F_L`, the PDE is **more hazardous** at low $T_{\mathrm{stab}}$ (shorter $\tau_{e\text{-fold}}$ and superlinear high-$P$ melt) and **less hazardous** for full collapse at $T_{\mathrm{stab}}=1.50\,^\circ\mathrm{C}$ (higher emergent full-collapse $T_{\mathrm{crit}}$ median $2.50\,^\circ\mathrm{C}$ vs $1.5\,^\circ\mathrm{C}$).

![Contours, emergent thresholds, and main effects](figs/fig3_contours_emergent_vardecomp.png)

### 5.3 Four-Way Variance Decomposition

| Point $(P, D, T_{\mathrm{stab}})$ | Full $P_{0.25}$ | SLR SD (m) | $\eta^2_{\mathrm{all\,24}}$ | $\eta^2_{\mathrm{bed}}$ | $\eta^2_{\mathrm{GIA}}$ | $\eta^2_{\mathrm{SMB}}$ | $\eta^2_{\mathrm{dyn}}$ | $\Delta P_{0.25}$ fixed (`struct` / `thresh` / `time` / `noise`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $(3.25, 1500, 1.00)$ | 0.130 | 2.236 | 0.224 | 0.087 | 0.006 | 0.004 | 0.000 | $-0.109 / -0.120 / -0.005 / -0.005$ |
| $(4.00, 1500, 1.00)$ | 0.172 | 2.368 | 0.248 | 0.056 | 0.022 | 0.015 | 0.000 | $-0.089 / -0.146 / +0.016 / -0.005$ |
| $(5.00, 1500, 1.00)$ | 0.365 | 2.694 | 0.164 | 0.005 | 0.009 | 0.020 | 0.000 | $-0.083 / -0.109 / +0.010 / -0.010$ |
| $(4.00, 1500, 1.50)$ | 0.281 | 2.592 | 0.273 | 0.122 | 0.013 | 0.019 | 0.000 | $-0.141 / -0.047 / +0.005 / -0.005$ |

*(Note: fixing `struct` pins to reference `dEBM|SIA|RIM|Lingle-Clark`, which has lower tipping probability than the average structure; single-factor main effects remove that reference-choice shift!)* At $(4.0, 1500, 1.00)$ ($N=144$), varying **only one** source gives final SLR SD (fraction of full variance): **`thresh` $1.563\,\mathrm{m}$ ($48.9\%$), `struct` $0.774\,\mathrm{m}$ ($12.0\%$), `timescale` $0.339\,\mathrm{m}$ ($2.3\%$), `noise` $0.001\,\mathrm{m}$ ($0.0\%$)** (interaction terms supply the remaining $\sim 37\%$ from nonlinear threshold crossings). Structural axis tipping probabilities at $(4.0, 1500, 1.00)$: SMB `dEBM-simple` $0.083$, `PDD` $0.167$, `EBM-coupled` $0.229$; dynamics `SIA` $0.167$, `SIA+Coulomb` $0.153$; bed `RIM` $0.167$, `FLAT` $0.153$ (but `mean_slr`: $2.18$ vs $2.64\,\mathrm{m}$); GIA `Lingle-Clark` $0.167$, `ELRA` $0.153$ (`mean_slr`: $2.64$ vs $2.18\,\mathrm{m}$).

---

## 6. Sensitivities, Willeit (2026) Comparison, and 2D Asymmetric Cross-Check

![Sensitivities, Willeit 2026 comparison, and convergence](figs/fig4_sensitivities_willeit_conv.png)

- **Trajectory shape ($T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C}$, $N=144$, CMIP6 AR(1)):** At $(5.0\,^\circ\mathrm{C}, 1500\,\mathrm{yr})$, $P_{0.25}$ = `asymmetric` **$0.167$**, `cosine` **$0.208$**, `parabolic` **$0.306$**, `plateau` **$0.569$** ($3.4\times$ span); at $(6.0\,^\circ\mathrm{C}, 800\,\mathrm{yr})$: $0.097, 0.111, 0.194, 0.403$ ($4.1\times$ span).
- **Red-noise / multidecadal persistence:** At near-threshold $(2.5\,^\circ\mathrm{C}, 400\,\mathrm{yr}, T_{\mathrm{stab}}=1.25\,^\circ\mathrm{C})$, $P_{0.25}$ rises modestly from $0.083$ (deterministic) $\to 0.097$ (CMIP6 AR(1)) $\to 0.104$ (red $\phi_1=0.80$, $\sigma=0.662\,\mathrm{K}$); $P_{0.80}$ rises $0.257 \to 0.278 \to 0.292$. On century–millennial GrIS timescales, internal atmospheric variability shifts tipping probability by only $\sim 1\text{–}2$ percentage points (consistent with the $2.1\text{–}3.9\,\mathrm{kyr}$ filter), far smaller than threshold and structural uncertainty.
- **Comparison to Willeit et al. (2026) EarthArXiv (`doi:10.31223/X5NN2M`):** For $D=1000\,\mathrm{yr}$ overshoots returning to $T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C}$ over $10\,\mathrm{kyr}$, ensemble mean $\mathrm{SLR}_{10\mathrm{kyr}}$ is $0.65\,\mathrm{m}$ ($P=1.0$), $0.75\,\mathrm{m}$ ($1.5$), $0.88\,\mathrm{m}$ ($2.0$), $1.08\,\mathrm{m}$ ($2.5$), $1.36\,\mathrm{m}$ ($3.0$), $1.94\,\mathrm{m}$ ($4.0$), $2.85\,\mathrm{m}$ ($5.0$). Willeit et al.'s Eq. (1) ($0.40, 0.50, 1.35, 2.20, 3.05, 4.75, 6.45\,\mathrm{m}$) is steeper above $1.5\,^\circ\mathrm{C}$ because CLIMBER-X+Yelmo includes **increasing high-latitude summer orbital insolation** and **multi-millennial SSP $\mathrm{CO_2}$ tails** rather than a fixed-orbit $1000\,\mathrm{yr}$ return to $1.0\,^\circ\mathrm{C}$; our fixed-orbit ensemble's modest loss up to $P \approx 2.5\text{–}3.0\,^\circ\mathrm{C}$ matches Willeit et al.'s reported fixed-orbit temporary overshoot margin ($\sim 1\,^\circ\mathrm{C}$ above $\sim 1.6\,^\circ\mathrm{C}$, i.e. $\sim 2.6\,^\circ\mathrm{C}$ peak).
- **2D Cartesian asymmetric GrIS cross-check (`src/gris_2d_check.py`, `data/gris_2d_check.json`):** A $25\times 45$ ($\Delta x = 53\,\mathrm{km}$) elongated Greenland-proportioned SIA+dEBM-simple+ELRA PDE with $60^\circ\text{–}82^\circ\mathrm{N}$ insolation/temperature gradients and elevated East Greenland mountains ($V_0=8.37\,\mathrm{m\,SLE}$, $H_{\max}=3448\,\mathrm{m}$) reproduces **south-first asymmetric retreat** (at $\Delta T_{\mathrm{JJA}}=2.2\,^\circ\mathrm{C}$, South $= 0.15$ vs North $= 0.85$, total $= 5.00\,\mathrm{m\,SLE}$; full collapse at $2.6\,^\circ\mathrm{C}$, $V=0.09\,\mathrm{m\,SLE}$ — matching Bochow 2023 Extended Data Fig. 1). For overshoots at $T_{\mathrm{stab}}=1.0\,^\circ\mathrm{C}$, the single-structure 2D model loses less ice than the 1D multi-structure ensemble mean at moderate overshoots (e.g. $P=4.5, D=1000$: $1.10\,\mathrm{m}$ vs 1D bilinear-interpolated $2.25\,\mathrm{m}$, reflecting East Greenland highland pinning and `ELRA` without `FLAT`/low-threshold members) and transitions more sharply to full collapse at $P=6.0, D=4000$ ($8.35\,\mathrm{m}$ vs 1D bilinear $6.70\,\mathrm{m}$).

![2D Cartesian asymmetric cross-check](figs/fig5_2d_cross_check.png)

---

## 7. Convergence Verification

Evaluated at $(P=4.0\,^\circ\mathrm{C}, D=1500\,\mathrm{yr}, T_{\mathrm{stab}}=1.00\,^\circ\mathrm{C})$ (`grid_dt` uses 96 paired CRN draws over 4 representative structures; `t_end` and `N_MC` use the full 24-structure ensemble):

| Axis | Resolution / Setting | $P_{\mathrm{tip}}(<0.25 V_0)$ | $P_{\mathrm{tip}}(<0.80 V_0)$ | Mean SLR (m) | Status |
|---|---|---:|---:|---:|---|
| Spatial / $\Delta t$ | $n_r=41$ ($25.0\,\mathrm{km}$), $\Delta t=40\,\mathrm{yr}$ | 0.1979 | 0.6458 | 2.939 | coarse |
| Spatial / $\Delta t$ | **$n_r=41$ ($25.0\,\mathrm{km}$), $\Delta t=20\,\mathrm{yr}$ (nominal)** | **0.1875** | **0.6562** | **2.923** | **nominal** |
| Spatial / $\Delta t$ | $n_r=61$ ($16.7\,\mathrm{km}$), $\Delta t=20\,\mathrm{yr}$ | 0.2292 | 0.5312 | 2.760 | refined |
| Spatial / $\Delta t$ | $n_r=81$ ($12.5\,\mathrm{km}$), $\Delta t=20\,\mathrm{yr}$ | 0.2292 | 0.4062 | 2.344 | refined |
| Spatial / $\Delta t$ | $n_r=81$ ($12.5\,\mathrm{km}$), $\Delta t=10\,\mathrm{yr}$ | 0.2292 | 0.4271 | 2.337 | refined |
| Spatial / $\Delta t$ | $n_r=81$ ($12.5\,\mathrm{km}$), $\Delta t=5\,\mathrm{yr}$ | 0.2292 | 0.3646 | 2.304 | +1 beyond |
| Spatial / $\Delta t$ | **$n_r=161$ ($6.25\,\mathrm{km}$), $\Delta t=10\,\mathrm{yr}$** | **0.2292** | **0.2292** | **1.959** | **+2 beyond** |
| Horizon $t_{\mathrm{end}}$ | $20\,\mathrm{kyr}$ | 0.1389 | 0.5625 | 2.375 | — |
| Horizon $t_{\mathrm{end}}$ | **$40\,\mathrm{kyr}$ (nominal)** | **0.1319** | **0.5625** | **2.364** | **nominal** |
| Horizon $t_{\mathrm{end}}$ | $60\,\mathrm{kyr}$ | 0.1389 | 0.5556 | 2.348 | refined |
| Horizon $t_{\mathrm{end}}$ | **$100\,\mathrm{kyr}$** | **0.1389** | **0.5417** | **2.341** | **+1 beyond** |
| Monte Carlo $N_{\mathrm{MC}}$ | **$144$ (nominal grid)** | **0.1319 ± 0.0282** | **0.5625 ± 0.0413** | **2.364** | **nominal** |
| Monte Carlo $N_{\mathrm{MC}}$ | $288$ | 0.1875 ± 0.0230 | 0.5938 ± 0.0289 | 2.654 | refined |
| Monte Carlo $N_{\mathrm{MC}}$ | $576$ | 0.1667 ± 0.0155 | 0.6128 ± 0.0203 | 2.619 | refined |
| Monte Carlo $N_{\mathrm{MC}}$ | **$1152$** | **0.2023 ± 0.0118** | **0.6172 ± 0.0143** | **2.777** | **+3 beyond** |

**Critical convergence disclosure:**
1. **Primary metric $P_{\mathrm{tip}}(<0.25 V_0)$ is converged in grid, $\Delta t$, and $t_{\mathrm{end}}$:** identical at **`0.2292`** from $n_r=61$ ($16.7\,\mathrm{km}$) through $n_r=161$ ($6.25\,\mathrm{km}$) and across $\Delta t = 20, 10, 5\,\mathrm{yr}$ (within $0.042$ of nominal $n_r=41$'s $0.1875$); unchanged ($0.132\text{–}0.139$) across $t_{\mathrm{end}} = 20\text{–}100\,\mathrm{kyr}$.
2. **Secondary partial-loss metric $P_{\mathrm{tip}}(<0.80 V_0)$ is NOT grid-converged** and drops monotonically from $0.656$ ($25\,\mathrm{km}$) $\to 0.531$ ($16.7\,\mathrm{km}$) $\to 0.406$ ($12.5\,\mathrm{km}$) $\to 0.229$ ($6.25\,\mathrm{km}$) (`mean_slr`: $2.92 \to 1.96\,\mathrm{m}$). Physically, on the $25\,\mathrm{km}$ radial grid a single outer margin ring represents $\sim 0.5\text{–}0.7\,\mathrm{m\,SLE}$ ($\sim 8\text{–}10\%$ of $V_0$), producing coarse-grid step pinning across the $20\%$-loss cutoff. We therefore **do not claim converged quantitative bounds for $P_{\mathrm{tip}}(<0.80 V_0)$** and treat it solely as an upper-bound qualitative indicator of intermediate-state sensitivity.
3. **Monte Carlo sampling noise:** At $(4.0, 1500, 1.00)$, nominal $N_{\mathrm{MC}}=144$ gave $0.132 \pm 0.028$, sitting $\sim 2.3\sigma$ below the $N_{\mathrm{MC}}=1152$ estimate ($0.202 \pm 0.012$). Thus, individual grid-cell contours carry $\pm 0.02\text{–}0.04$ sampling uncertainty (up to $\sim 100\text{–}300\,\mathrm{yr}$ horizontal uncertainty in $D_{\max}$).

---

## 8. Weakest Step and What Remains Open

**Weakest step:** Two coupled idealizations dominate the systematic uncertainty:
1. **1D axisymmetric radial geometry and parameterized climate/ocean forcing rather than a 3D multi-institution coupled ESM+ice-sheet ensemble (e.g., TIPMIP):** The primary ensemble uses idealized `RIM`/`FLAT` beds at $25\,\mathrm{km}$ radial resolution (causing $P_{0.80}$ discretization sensitivity and a slight $-0.042$ offset in $P_{0.25}$ relative to $6.25\text{–}16.7\,\mathrm{km}$), fixed orbital insolation (omitting the multi-millennial insolation rise that Willeit et al. 2026 show strengthens 10-kyr GrIS loss), fixed present-day ocean forcing, and no dynamic atmosphere/AMOC/albedo coupling beyond the parameterized $\beta_{\mathrm{atm}}$ term. The single-structure 2D cross-check ($25\times 45$) partially validates geometry but lacks 24-structure uncertainty propagation.
2. **Prior calibration and finite $N_{\mathrm{MC}}=144$:** Anchoring `dEBM|RIM` to Bochow's complete-loss threshold ($2.35\,^\circ\mathrm{C}$) places the ensemble's emergent full-collapse median ($2.50\,^\circ\mathrm{C}$) above Armstrong McKay (2022) ($1.5\,^\circ\mathrm{C}$) and Willeit (2026) ($1.6\,^\circ\mathrm{C}$), and the nominal $N_{\mathrm{MC}}=144$ grid carries $\mathrm{SE}\le 0.042$ (with a $0.132$ vs $0.202$ realization fluctuation at $(4.0, 1500, 1.00)$).

**What remains open:** Replacing the 24-structure 1D/2D PDE ensemble with a **publicly released multi-institution 3D coupled ESM+ice-sheet overshoot ensemble (such as TIPMIP)** incorporating dynamic atmosphere/ocean/AMOC feedbacks, bed-resolved outlet glaciers, orbital forcing, higher resolution ($\le 6\text{–}8\,\mathrm{km}$) to converge intermediate-state thresholds ($<0.80 V_0$), and larger Monte Carlo sampling ($N_{\mathrm{MC}} \ge 1000$ across the full $(P, D, T_{\mathrm{stab}})$ grid) — and repeating the exercise for other real-world tipping elements (WAIS, AMOC, SPG, Amazon, permafrost).

---

## 9. Reproducibility and File Manifest

All code, data, and figures live under `submission/PC-003868/`:
- `src/analyze_cmip6.py`: downloads/reads 11 CMIP6 NetCDF4 files via `h5py` $\to$ `data/cmip6_calibration.json`.
- `src/gris_pde.py`: multi-physics 1D radial GrIS PDE (3 SMB $\times$ 2 dynamics $\times$ 2 beds $\times$ 2 GIA + `No-GIA`, Picard SIA solver, 16-mode Hankel Lingle–Clark operator, zero-alloc `run_trajectory_fast`, continuous `measure_tau_efold_continuous`, anomaly-anchored $s_0$ feedbacks).
- `src/gris_2d_check.py`: $25\times 45$ 2D Cartesian asymmetric GrIS cross-check $\to$ `data/gris_2d_check.json`.
- `src/run_ensemble.py`: master reproducible pipeline (`SEED=20261225`, 1 CPU core, $<500\,\mathrm{MB}$ RAM, ~16.4 min) $\to$ `data/structural_models.json`, `data/gris_overshoot_prob.json`.
- `src/make_figures.py`: generates `figs/fig1_structural_stability.png` through `figs/fig5_2d_cross_check.png`.

Exact reproduction command (from repository root; uses existing `data/cmip6_calibration.json` if raw NetCDF4 files in `.tmp/` are absent):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -u submission/PC-003868/src/gris_2d_check.py && \
python3 -u submission/PC-003868/src/run_ensemble.py && \
python3 -u submission/PC-003868/src/make_figures.py
```

### Appendix A: ESGF CMIP6 Dataset Provenance (`esgf-node.ornl.gov`)
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/NCAR/CESM2/piControl/r1i1p1f1/Amon/tas/gn/v20190320/tas_Amon_CESM2_piControl_r1i1p1f1_gn_050001-059912.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/CCCma/CanESM5/piControl/r1i1p1f1/Amon/tas/gn/v20190429/tas_Amon_CanESM5_piControl_r1i1p1f1_gn_520101-540012.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/IPSL/IPSL-CM6A-LR/piControl/r1i1p1f1/Amon/tas/gr/v20200326/tas_Amon_IPSL-CM6A-LR_piControl_r1i1p1f1_gr_355001-384912.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/MIROC/MIROC-ES2L/piControl/r1i1p1f2/Amon/tas/gn/v20190823/tas_Amon_MIROC-ES2L_piControl_r1i1p1f2_gn_185001-204912.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/CMIP/MOHC/UKESM1-0-LL/piControl/r1i1p1f2/Amon/tas/gn/v20200828/tas_Amon_UKESM1-0-LL_piControl_r1i1p1f2_gn_245001-254912.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/CCCma/CanESM5/ssp585/r1i1p1f1/Amon/{tas,pr}/gn/v20190429/{tas,pr}_Amon_CanESM5_ssp585_r1i1p1f1_gn_201501-210012.nc`
- `https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/MIROC/MIROC-ES2L/ssp585/r1i1p1f2/Amon/{tas,pr}/gn/v20220314/{tas,pr}_Amon_MIROC-ES2L_ssp585_r1i1p1f2_gn_201501-210012.nc`
- `http://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6/ScenarioMIP/MOHC/UKESM1-0-LL/ssp585/r1i1p1f2/Amon/{tas,pr}/gn/v20190507/{tas,pr}_Amon_UKESM1-0-LL_ssp585_r1i1p1f2_gn_201501-204912.nc`
