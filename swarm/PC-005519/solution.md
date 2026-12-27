# Existence of Genuine Bimodality in the Quasar Radio-Loudness Distribution (`PC-005519`)

## Executive Summary & Scoped Result

We investigate whether the rest-frame radio-loudness distribution of optically selected quasars, defined strictly via total rest-frame monochromatic flux densities as
$$R \equiv \frac{f_{\nu,\,5\,\mathrm{GHz}}}{f_{\nu,\,4400\,\text{\AA}}}, \qquad y \equiv \log_{10} R,$$
exhibits two reproducible maxima separated by a genuine minimum near the conventional $R = 10$ ($\log_{10} R = 1.0$) boundary, and we quantify how modeling host-galaxy star formation (SF) and relativistic Doppler beaming affects the inferred mode count.

Our primary population is **$N = 38{,}403$** purely optically selected SDSS DR16Q BOSS/eBOSS quasars ($0.2 \le z < 3.4$, radio-targeted `FIRST` subsamples rigorously excluded via targeting bitmasks, zero coordinate duplicates within $2''$) across the LoTSS DR1 HETDEX footprint ($\delta \ge 45^\circ$), matched to forced LoTSS 144 MHz photometry (Gürkan et al. 2019), multi-component core+lobe FIRST 1.4 GHz (Helfand et al. 2015), and VLASS Epoch 1 Quick Look 3.0 GHz (Gordon et al. 2021). Of these, **$N = 36{,}263$** populate **15 explicit $(z, M_i[z=2])$ bins** ($0.2 \le z < 3.4$, $-28 \le M_i[z=2] < -22$) and **$N = 24{,}217$** populate **8 core multi-frequency bins** ($0.2 \le z < 2.6$). Every empirical tail result is independently replicated out-of-sample on **$N = 15{,}415$** purely optically selected BOSS/eBOSS quasars in a completely disjoint sky patch ($\mathrm{RA}\in[185^\circ, 205^\circ],\,\delta\in[30^\circ, 40^\circ]$) using LoTSS DR2 (Shimwell et al. 2022) + FIRST + VLASS.

### Definite Quantitative Answers

1. **Two-component yet unimodal — no two reproducible maxima and no minimum near $R = 10$:**
   - Across all 15 $(z, M_i)$ bins ($N = 36{,}263$), a single Gaussian or Skew-Normal is decisively ruled out ($\Delta\mathrm{BIC}_{M_1 - M_2} = +60.5$ to $+704.6$), confirming the existence of an extended radio-loud (RL) AGN jet tail ($\sim 2\text{--}5\%$ at $\log_{10} R \ge 2.0$) distinct from the radio-quiet (RQ) host-SF/weak-AGN core.
   - However, **two components do not produce two modes**: across all 15 LoTSS 144 MHz bins, a strictly unimodal heavy-tailed density (`M1-skt`) beats a 2-Gaussian mixture (`M2`) by BIC in **10/15 bins**; unconstrained `M2` is already strictly unimodal ($2\Delta\ln\mathcal{L}_{\rm M2} = 0.00$) in **9/15 bins**; the global 15-bin sum of bimodality likelihood ratios is only $\sum 2\Delta\ln\mathcal{L}_{\rm M2} = 10.43$ ($\max = 3.81$); and a fully non-parametric penalized log-spline Unimodal Envelope vs. Free Spline test yields $2\Delta\mathrm{Obj} \le 2.05$ in every single bin ($\sum = 13.28$ across 15 bins).
   - In exact Joint 3-Frequency (LoTSS + FIRST + VLASS) rest-frame 5 GHz fits across the 8 core bins ($N = 24{,}217$), **7/8 bins ($96.7\%$ of quasars)** give non-parametric $2\Delta\mathrm{Obj} \le 2.32$ (5 bins $\le 0.59$). The sole small-$N$ outlier (`z[0.8,1.4) M[-26,-25)`, $N = 807$, only 57 tail quasars, $2\Delta\mathrm{Obj} = 7.40$) **fails out-of-sample replication** in the disjoint LoTSS DR2 sky patch (antitonic PAV Poisson LRT $p = 0.750$, Hartigan dip $p = 0.990$).
   - **Parametric bootstrap LRT** ($B = 200$, converged across $B = 100, 200, 400$): all 5 tested bins have $p_{\rm boot} \ge 0.065$ (`0.065, 0.080, 1.000, 0.125, 1.000`), none passing even uncorrected $\alpha = 0.05$.
   - **Model-free PAV antitonic Poisson LRT ($B = 5{,}000$, converged to $10{,}000$) and Hartigan dip test on the complete $\log_{10} R \ge 0.50$ tail:** At $R = 10$ ($\log_{10} R = 1.0$), the density is still **steeply monotonically falling** in every bin. Pooled HETDEX true 5 GHz counts per $0.25\,$dex from $\log_{10} R = 0.50$ to $4.00$ ($N_{\ge 0.5} = 3{,}496$ out of $30{,}529$ quasars) are `1800, 661, 251, 116, 104, 90, 99, 93, 81, 66, 63, 37, 20, 15` ($G^2 = 0.43, p = 0.778$; Hartigan dip $p = 0.999$). Disjoint LoTSS DR2 true 5 GHz counts ($N_{\ge 0.5} = 931$ out of $12{,}096$) are `279, 206, 133, 68, 58, 36, 29, 25, 30, 24, 18, 13, 9, 3` ($G^2 = 0.46, p = 0.752$; dip $p = 0.990$).
   - **Data-matched injection-recovery upper bound on any hidden population-wide valley ($0.2 \le z < 2.6$):** Fitting the baseline core+tail mixture directly to the pooled HETDEX 5 GHz counts ($N_{\rm tot} = 30{,}529$, $N_{\ge 0.5} = 3{,}496$; exact 15-bin Poisson MLE $w = 0.0312, \mu_1 = -0.1147, \sigma_1 = 0.4645$, matching observed $N(y \ge 1.5) = 668$ to $667.2$), the PAV test ($G^2_{\rm obs} = 0.43$) has $99.8\text{--}100\%$ detection power at $95\%$ CL for any dip ratio $D \equiv p(x_{\min})/\min(p_{\max,1}, p_{\max,2}) \le 0.55$, **excludes any population-wide valley across $0.2 \le z < 2.6$ with $D \le 0.70$ at $\ge 99.8\%$ confidence** ($P(G^2 > G^2_{\rm obs}) = 0.998$ at $\mu_2 = 2.0$ [$x_{\min} = +1.40$, $79.1\%$ 95%-det. power] and $1.000$ at $\mu_2 = 2.45$ [$x_{\min} = +1.57$, $92.0\%$ 95%-det. power]), and reaches $P(G^2 > G^2_{\rm obs}) = 0.921$ ($\mu_2 = 2.0$) to $0.998$ ($\mu_2 = 2.45$) at $D = 0.85$.

2. **Four concrete mechanisms explain apparent bimodality in prior literature:**
   - *(i) Radio-targeting contamination:* SDSS-I/II Legacy quasars (`Btarg1 == -1`) exhibit **$1.8\times$ to $19.3\times$** higher FIRST detection fractions at fixed $(z, M_i)$ than purely optically selected BOSS/eBOSS quasars (`19.6%` vs `1.8%` in `z[0.8,1.4) M[-25,-24)`).
   - *(ii) Shallow high-frequency censoring (FIRST/VLASS alone):* Left-censoring at $\log_{10} R_{\lim} \approx 0.9\text{--}1.8$ leaves the RQ peak unconstrained, allowing 2-Gaussian fits to collapse $\sigma_1 \to 0.08\text{--}0.25\,$dex and fabricate deep valleys ($D = 0.0001\text{--}0.18$).
   - *(iii) Naive uniform K-correction over-deconvolution ($\sigma_\alpha$) at 144 MHz:* Because $|\log_{10}[5/(0.144(1+z))]| \approx 1.2\text{--}1.4\,$dex, deconvolving broad AGN $\sigma_\alpha = 0.35$ across the whole distribution shrinks the tight host-SF core from $\sigma_1 = 0.49$ to $0.16\,$dex (`z[0.2,0.8) M[-24,-23)`), fabricating $2\Delta\ln\mathcal{L}: 3.81 \to 8.47$ and $D: 0.44 \to 0.0004$. Joint 3-band 5 GHz modeling eliminates this artifact ($2\Delta\ln\mathcal{L} = 0.57, D = 0.86$).
   - *(iv) Parametric 2-Gaussian rigidity on flat shoulders & conflating $K=2$ components with 2 modes:* In `z[0.8,1.4) M[-24,-23)` Joint-5GHz, rigid `M2` yields $2\Delta\ln\mathcal{L} = 6.64$ and MCMC $P(\mathrm{bimodal}) = 0.99$ (median $D = 0.59$), whereas a non-parametric unimodal envelope fits the same flat shoulder within $2\Delta\mathrm{Obj} = 2.32$ and empirical PAV gives $p = 0.370$.

3. **Quantitative effect of host star-formation floor on mode count:**
   - Across all 15 bins, the primary RQ/SF peak follows $\mu_1(z, M_i) = (-0.930 \pm 0.105) + (1.408 \pm 0.232)\log_{10}(1+z) + (0.149 \pm 0.022)(M_i + 25)$ (rms $0.055\,$dex), implying $L_{\rm SF} \propto L_{\rm opt}^{0.63}(1+z)^{1.41}$.
   - In exact linear-flux additive decompositions ($R_{\rm tot} = R_{\rm SF} + R_{\rm AGN}$), adding a bimodal AGN component (`SF + BiAGN`) is **rejected by $\Delta\mathrm{BIC} = +6.3$ to $+21.0$ in all 8 core bins** relative to unimodal AGN models (`SF + PowerLaw` with $\gamma = 1.32\text{--}1.39$, `SF + Schechter`, or `SF + Single-LN-Jet`). Thus **subtracting host SF never requires a bimodal pure-AGN jet distribution (pure-AGN mode count $= 1$)**.
   - Counterfactual shifting of $\mu_{\rm SF}$ by $\Delta\mu_{\rm SF} \in [-0.6, +0.6]\,$dex on `z[0.2,0.8) M[-24,-23)` demonstrates that any shallow secondary bump in `SF + Single-LN-Jet` arises solely from superposing two unimodal emitters (SF + jet), with any apparent minimum migrating linearly with host SFR from $x_{\min} = 1.00$ ($D = 0.13$) to $x_{\min} = 2.05$ ($D = 0.96$) while the pure-AGN mode count stays strictly $1$.

4. **Quantitative effect of relativistic Doppler boosting on mode count:**
   - On the unbiased bright LoTSS sample ($F_{144} \ge 5\,$mJy, $N = 725$, $N_{3\text{-band}} = 511$), **$62.2\%$** of quasars display concave-upward 3-band curvature ($\mathrm{med}[\alpha_{1400}^{3000} - \alpha_{144}^{1400}] = +0.104$, $+0.134$ for steep-spectrum $\alpha_{144}^{1400} < -0.5$ sources). Physical core+lobe Doppler beaming beats a single straight power law (`1G`) by $\Delta\mathrm{BIC} = -19.7$ ($p=2$: $\Gamma = 3.18, f_{c,5} = 0.220, \alpha_{\rm core} = +0.34$) and $\Delta\mathrm{BIC} = -17.3$ ($p=3$: $\Gamma = 1.96, f_{c,5} = 0.103, \alpha_{\rm core} = +0.33$), boosting observed $\log_{10} R \ge 2.0$ tail counts by **$+37.2\%$** from 144 MHz (`288`) to true 5 GHz (`395`).
   - Our two-regime forward beaming grid ($p \in \{2, 3\}, \Gamma \in [1, 10]$) demonstrates a sharp physical dichotomy:
     - **On a unimodal parent:** Neither Regime A (Core + Isotropic Lobe) nor Regime B (Compact Beamed Core) creates a second mode across all 48 tested configurations (`uni_parent_modes == 1, D = 1.000` everywhere).
     - **On an intrinsically bimodal parent ($D_0 = 0.250$):** Regime A (Core + Isotropic Lobe, $f_{c,5} \in [0.02, 0.50]$, normalized continuously at $\Gamma = 1$) **moderately softens yet preserves 2 distinct modes across all $\Gamma \in [1, 10]$** ($D$ rises smoothly from $0.250$ to $0.258 / 0.317 / 0.464$ at $p=2$ and $0.258 / 0.321 / 0.476$ at $p=3$) because the isotropic lobe floors off-axis sources; by contrast, Regime B (Compact Beamed Core without an isotropic lobe floor) **rapidly fills and completely erases the dip via off-axis de-beaming**, driving $D: 0.250 \to 0.624\ (\Gamma=2) \to 0.973\ (\Gamma=3) \to 1.000$ (strictly unimodal for $\Gamma \ge 5$ at $p=2$, and already by $\Gamma \ge 3$ at $p=3$). Empirically, moving from beaming-weak 144 MHz to beaming-sensitive true 5 GHz reduces pooled PAV non-monotonicity $G^2$ from $11.16\ (p = 0.023) \to 3.51\ (p = 0.548)$ at $z < 1.4$ and $2.29 \to 0.43\ (p = 0.778)$ overall (and $3.09 \to 0.46$ in disjoint LoTSS DR2).

---

## 1. Curated Dataset, Optical Selection, Multi-Component Radio Aggregation & Noise Audit (Pillar 1)

All source catalogs are retrieved programmatically from the VizieR CfA mirror (`vizier.cfa.harvard.edu`) by [`build_catalog.py`](file://build_catalog.py) and stored as compact offline-ready Parquet tables in [`submission/PC-005519/data/`](file://data/):

- **Primary HETDEX sample ([`hetdex_quasars.parquet`](file://data/hetdex_quasars.parquet), $3.4\,$MB):** SDSS DR16Q (`VII/289/dr16q`, Lyke et al. 2020) cross-matched ($\le 2''$, deduplicated to zero pairs $<2''$) with the LoTSS DR1 HETDEX forced-photometry quasar catalog (`J/A+A/622/A11/catalog`, Gürkan et al. 2019; Shimwell et al. 2019, $\delta \ge 45^\circ$), FIRST (`VIII/92/first14`, Helfand et al. 2015, sidelobe probability $p(S) < 0.05$), and VLASS Epoch 1 Quick Look (`J/ApJS/255/30/comp`, Gordon et al. 2021, `DupFlag < 2 & QualFlag == 0`, with Gordon+21's $+15\%$ flux-scale correction $S_{3\,\mathrm{GHz}} = S_{\rm raw}/0.85$ as fiducial and raw flux tested in Pillar 7). Total matched catalog: $N = 42{,}567$; after valid optical/radio cuts ($0.2 \le z < 3.4, M_i[z=2] < 0, f_{4400} > 0, \sigma_{144} > 0$):
  - **Purely optically selected BOSS/eBOSS (`is_boss_eboss & ~radio_only`):** **$N = 38{,}403$** (primary analysis sample).
  - **SDSS-I/II Legacy (`Btarg1 == -1`):** $N = 3{,}428$ (excluded from primary sample; audited below).
  - **Purely FIRST-targeted BOSS/eBOSS (`radio_only`):** $N = 140$ ($100\%$ FIRST-matched; excluded).
- **Disjoint out-of-sample validation sample ([`val_lotss2_quasars.parquet`](file://data/val_lotss2_quasars.parquet), $1.1\,$MB):** SDSS DR16Q in $\mathrm{RA}\in[185^\circ, 205^\circ],\,\delta\in[30^\circ, 40^\circ]$ ($\sim 164\,\mathrm{deg}^2$, completely disjoint from HETDEX $\delta \ge 45^\circ$) restricted to the active LoTSS DR2 footprint (`J/A+A/659/A1/catalog`, Shimwell et al. 2022, nearest LoTSS DR2 source $< 5'$), cross-matched identically to LoTSS DR2, FIRST, and VLASS: **$N = 15{,}415$** purely optically selected BOSS/eBOSS quasars ($0.2 \le z < 3.4$, zero duplicates $< 1''$).

### 1.1 Optical Selection & SDSS-I/II Radio-Targeting Bias

In SDSS DR16Q, BOSS (`Btarg1`) and eBOSS (`eBOSST0/1/2`) targeting bitmasks cleanly isolate purely optical/color/variability/WISE targets from FIRST-radio targets (`QSO_KNOWN_MIDQZ` / `QSO_FIRST_BOSS` / `QSO_EBOSS_FIRST`). By contrast, legacy SDSS-I/II quasars (`Btarg1 == -1`, where two's-complement bit testing must be masked by `vals > 0`) retain unflagged `TARGET_QSO_FIRST` radio-selected quasars. Table 1.1 demonstrates that including SDSS-I/II inflates the FIRST detection fraction by **$1.8\times$ to $19.3\times$** at fixed $(z, M_i)$:

| $(z, M_i[z=2])$ Bin | $N_{\rm SDSS\text{-}I/II}$ | FIRST Frac (SDSS-I/II) | $N_{\rm BOSS/eBOSS}$ | FIRST Frac (BOSS/eBOSS) | Inflation Ratio |
|---|---:|---:|---:|---:|---:|
| $z\in[0.2,0.8),\ M_i\in[-24,-23)$ | 319 | 7.21% | 1,157 | 3.03% | **2.38×** |
| $z\in[0.8,1.4),\ M_i\in[-26,-25)$ | 653 | 7.35% | 807 | 3.59% | **2.05×** |
| $z\in[0.8,1.4),\ M_i\in[-25,-24)$ | 163 | 19.63% | 3,410 | 1.82% | **10.80×** |
| $z\in[0.8,1.4),\ M_i\in[-24,-23)$ | 34 | 8.82% | 4,672 | 1.50% | **5.89×** |
| $z\in[1.4,2.0),\ M_i\in[-26,-25)$ | 311 | 13.83% | 3,346 | 1.85% | **7.46×** |
| $z\in[1.4,2.0),\ M_i\in[-25,-24)$ | 21 | 23.81% | 5,427 | 1.23% | **19.29×** |
| $z\in[2.0,2.6),\ M_i\in[-27,-26)$ | 57 | 14.04% | 1,835 | 4.14% | **3.39×** |
| $z\in[2.0,2.6),\ M_i\in[-26,-25)$ | 27 | 3.70% | 3,563 | 2.02% | **1.83×** |

### 1.2 Multi-Component Extended Lobe Recovery, Optical $f_{4400}$ & Reddening Audit

- **Extended FR-II Lobe Recovery:** Because FIRST ($5''$) and VLASS ($2.5''$) resolve extended FR-II double lobes that lack bright cores at the optical position, simple $2.5''$ core matching misses a substantial fraction of genuinely radio-loud quasars. Summing all components within $2.5''$ plus symmetric double-lobe pairs within $30''$ whose flux-weighted centroid lies within $6''$ of the optical quasar raises recovery among bright LoTSS quasars ($F_{144} \ge 200\,$mJy, $N = 240$) from **$77.9\% \to 97.5\%$** in FIRST and **$82.5\% \to 92.5\%$** in VLASS.
- **Rest-Frame $4400\,\text{\AA}$ Monochromatic Flux Density:** Computed by log-linearly interpolating Galactic-extinction-corrected SDSS $(u, g, r, i, z)$ broadband fluxes directly across the two bracketing bands for $\lambda_{\rm obs} = 4400(1+z)\,\text{\AA} \in [3551, 8932]\,\text{\AA}$ ($z \le 1.03$), and falling back directly to the Galactic-extinction-corrected $i$-band power-law K-correction ($\alpha_{\rm opt} = -0.5$) for $z > 1.03$ (`build_catalog.py`, `compute_optical_4400`). For $z < 1.03$ ($N = 6{,}693$), our SED-interpolated $f_{4400}$ agrees with the canonical $i$-band ($\alpha_{\rm opt} = -0.5$) estimator to median $+0.0058\,$dex and $\mathrm{IQR}/1.349 = 0.0442\,$dex; both estimators and an explicit $\sigma_{K,\mathrm{opt}} = 0.10\,$dex optical K-correction scatter are tested in Pillar 7.
- **Optical Color & Flux Completeness:** RL quasars ($\log_{10} R_{144} \ge 1.0$) are slightly redder in $(g - i)_0$ than RQ quasars ($\Delta(g-i)_0 = -0.014$ to $+0.145\,$mag across the 6 brightest core bins, consistent with dust-reddened radio-excess quasars in Yue et al. 2024). Faint bins (`z[0.8,1.4) M[-24,-23)`: $16.9\%$ at $i_0 < 20.5$; `z[1.4,2.0) M[-25,-24)`: $21.0\%$) sit near the BOSS/eBOSS magnitude limit, whereas bright bins (`z[0.8,1.4) M[-26,-25)`: $100.0\%$; `z[1.4,2.0) M[-26,-25)`: $95.2\%$; `z[0.2,0.8) M[-24,-23)`: $93.1\%$; `z[0.8,1.4) M[-25,-24)`: $87.8\%$) are highly complete; restricting to $i_0 < 20.5$ is explicitly tested in Pillar 7.

### 1.3 Forced-Flux Noise Tail Calibration (Non-Gaussian Interferometric Noise)

Across all $N = 38{,}403$ BOSS/eBOSS forced-photometry measurements in LoTSS DR1, negative-SNR fractions are $P(\mathrm{SNR} < 0) = 20.65\%$, $P(\mathrm{SNR} < -2) = 2.58\%$, $P(\mathrm{SNR} < -3) = 0.635\%$ (**$4.7\times$** above the pure zero-signal Gaussian expectation $0.135\%$), $P(\mathrm{SNR} < -4) = 0.143\%$, and $P(\mathrm{SNR} < -5) = 0.031\%$, reflecting residual interferometric sidelobes and confusion around bright sources. Table 1.2 compares noise models on the rich reference bin `z[0.8,1.4) M[-25,-24)` ($N = 3{,}410$):

| Noise Model ($\sigma_{\rm tot} = \sqrt{(\kappa\sigma_{144})^2 + (0.10\,S)^2}$) | $\ln\mathcal{L}_{M_2}$ | $\Delta\ln\mathcal{L}$ vs Gauss(1.0) | $w_{\rm RL}$ | $\mu_1$ | $\sigma_1$ | $\mu_2$ | $\sigma_2$ | $2\Delta\ln\mathcal{L}_{\rm M2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gaussian ($\kappa = 1.00$) | $-1009.25$ | $0.0$ | 0.114 | $-0.330$ | 0.511 | $-0.320$ | 1.828 | 0.000 |
| Gaussian ($\kappa = 1.25$) | $-878.20$ | $+131.1$ | 0.028 | $-0.355$ | 0.521 | $+1.896$ | 0.962 | 0.001 |
| Gaussian ($\kappa = 1.35$) | $-852.41$ | $+156.8$ | 0.033 | $-0.357$ | 0.504 | $+1.661$ | 1.066 | 0.000 |
| Student-$t$ ($\nu = 6, \kappa = 1.05$) | $-884.75$ | $+124.5$ | 0.028 | $-0.352$ | 0.518 | $+1.899$ | 0.960 | 0.006 |
| **Student-$t$ ($\nu = 5, \kappa = 1.05$, fiducial)** | **$-878.71$** | **$+130.5$** | **0.029** | **$-0.354$** | **0.511** | **$+1.831$** | **0.990** | **0.000** |
| Student-$t$ ($\nu = 4, \kappa = 0.95$) | $-900.29$ | $+109.0$ | 0.113 | $-0.330$ | 0.478 | $-0.320$ | 1.821 | 0.000 |

Heavy-tailed Student-$t(\nu = 5, \kappa = 1.05)$ improves the log-likelihood by **$+130.5$** over naive Gaussian ($\kappa = 1.00$), matches the negative-SNR tail without distorting the RQ core, and yields identical unimodality ($2\Delta\ln\mathcal{L}_{\rm M2} \le 0.006$) across all 6 noise models.

---

## 2. Exact Mathematical Formulations & Limiting-Case Verification

All inference methods are implemented in [`rl_models.py`](file://rl_models.py) and executed deterministically by [`run_all.py`](file://run_all.py).

1. **Zero-Aliasing Cell-Integrated LoTSS 144 MHz Likelihood Kernel:** For quasar $i$ with forced linear flux $F_{144,i}$, RMS $\sigma_{144,i}$, optical $f_{4400,i}$, and conversion factor $c_i(\alpha) = f_{4400,i}\,[0.144(1+z_i)/5.0]^{\alpha}$, true flux at grid cell $y_g \pm \Delta y/2$ is $S_{i,g} = c_i 10^{y_g}$ with total scale $s_{i,g} = \sqrt{(\kappa\sigma_{144,i})^2 + (f_{\rm cal} S_{i,g})^2}$. Whenever the cell spans $\Delta u_{i,g} = (S_{i,g}^+ - S_{i,g}^-)/s_{i,g} \ge 0.25$ (which occurs for every high-SNR detection), midpoint quadrature aliases severely; we therefore replace midpoint evaluation with the exact analytical cell-CDF integral
   $$K_{i,g} = \frac{F_{t_5}(u_{i,g}^-) - F_{t_5}(u_{i,g}^+)}{\ln 10\, S_{i,g}}, \qquad u_{i,g}^\pm = \frac{F_{144,i} - S_{i,g}^\pm}{s_{i,g}},$$
   using a closed-form cancellation-free Student-$t(\nu=5)$ CDF with symmetry flip for $u > 0$ and 4-term asymptotic expansion for $|u|/\sqrt{5} > 15$. This guarantees exact likelihood normalization and convergence to $2.4\times 10^{-5}$ relative log-likelihood across $G = 165 \to 329 \to 657$.

2. **Left-Censored High-Frequency (FIRST / VLASS) & Exact Joint 3-Frequency Rest-Frame 5 GHz Kernel:** For flux-limited high-frequency surveys (FIRST $S_{\rm lim,1.4} = \max(1.0, 5\sigma_{1.4} + 0.25)\,$mJy; VLASS $S_{\rm lim,3.0} = \max(0.75/0.85, 5\sigma_{3.0})\,$mJy), detections enter via log-flux Gaussian PDFs and non-detections via left-censored Gaussian CDFs (with small completeness miss floor $\epsilon_{\rm miss} = 0.005$ in joint fits, verified against $\epsilon_{\rm miss} = 0$ in Pillar 7). The Joint 3-Band rest-frame 5 GHz kernel marginalizes spectral index $\alpha$ over $p(\alpha)$ strictly independent of $y_5$ (guaranteeing zero artificial boundary steps in $y_5$) via $N_\alpha = 45$-point Gauss–Legendre quadrature on $[-1.6, +0.8]$:
   $$K^{(3)}_{i,g} = \int_{-1.6}^{+0.8} p(\alpha)\,K^{(144)}_{i,g}(\alpha)\,P(F_{1400,i}^{\rm cens}\mid y_g,\alpha)\,P(F_{3000,i}^{\rm cens}\mid y_g,\alpha)\,d\alpha,$$
   with fiducial steep+flat prior $p(\alpha) = 0.70\,\mathcal{N}(-0.73, 0.18^2) + 0.30\,\mathcal{N}(-0.10, 0.30^2)$ (cross-checked against universal Gaussian and fixed $\alpha = -0.70$ in Pillar 7).

3. **Parametric & Non-Parametric Unimodal-Envelope Models:**
   - Parametric family: `M1` (1-Gaussian, $k=2$), `M1-skew` (Skew-Normal, $k=3$, strictly unimodal), `M1-skt` (split Gaussian-left / Student-$t$-right power-law tail, $k=4$, strictly unimodal), `M2-uni` (2-Gaussian constrained strictly to 1 mode, $k=5$), and `M2-bi` (unconstrained 2-Gaussian, $k=5$, optimized with exact-gradient L-BFGS-B).
   - Non-parametric family: penalized log-linear B-spline $\ln p(y) = B(y)f - \ln Z$ on $n_{\rm knots} = 33$ uniform knots across $[-2.0, +4.4]$ with curvature penalty $\lambda\sum (\Delta^2 f_j)^2$ ($\lambda = 2.0$, exact analytic gradients), comparing the unconstrained Free Spline against the **Strictly Unimodal Envelope** ($f = M(d^{\odot 2})$ guaranteeing monotonicity up to knot $k_0$ and non-increasing beyond $k_0$, scanned over $k_0$), yielding $2\Delta\mathrm{Obj} = 2(\mathrm{Obj}_{\rm uni} - \mathrm{Obj}_{\rm free})$.

4. **Model-Free PAV Antitonic Poisson LRT:** Above radio completeness ($\log_{10} R \ge 0.50$, 14 bins of width $0.25\,$dex in $[0.50, 4.00)$), any unimodal density whose primary peak lies at $\log_{10} R < 0.5$ must have monotonically non-increasing Poisson intensities $\lambda_0 \ge \lambda_1 \ge \cdots \ge \lambda_{13}$. The exact constrained MLE $\hat{\lambda}^{\rm iso}$ is given by the Pool Adjacent Violators (PAV) algorithm, with deviance $G^2 = 2\sum_{j: y_j > 0} y_j \ln(y_j / \hat{\lambda}^{\rm iso}_j)$ calibrated by $B = 5{,}000$ parametric Poisson bootstraps from $\hat{\lambda}^{\rm iso}$.

5. **Exact Split-at-$R/2$ Linear-Flux SF+AGN Convolution & Two-Regime Relativistic Beaming:**
   - For $R_{\rm tot} = R_{\rm SF} + R_{\rm AGN}$ with $u = \log_{10} R_{\rm SF} \sim \mathcal{N}(\mu_{\rm SF}, \sigma_{\rm SF}^2)$ and $v = \log_{10} R_{\rm AGN} \sim g_A(v)$, splitting the integral at $R_{\rm tot}/2$ ($u \le y - \log_{10} 2$ and $v < y - \log_{10} 2$) bounds the Jacobian $10^y/(10^y - 10^x) \in [1, 2]$ everywhere; evaluated via 64-point mapped Gauss–Legendre quadrature with zero staircase ripple.
   - **Regime A (Core + Isotropic Steep Lobe):** $R_{5,\mathrm{tot}} = R_{\rm unbeamed}\,[1 + f_{c,5}(\delta(\theta)^p + \delta(\pi-\theta)^p)]/(1 + 2f_{c,5})$, $\delta(\theta) = [\Gamma(1 - \beta\cos\theta)]^{-1}$, $\cos\theta \sim U(0,1)$, normalized by $(1 + 2f_{c,5})$ so $\Gamma = 1$ is the exact continuous identity ($R_{5,\mathrm{tot}} = R_{\rm unbeamed}$), integrated via change of variable $1 - \cos\theta = t^2$ with 120-point Gauss–Legendre quadrature resolving the $\theta \sim 1/\Gamma$ beaming cone.
   - **Regime B (Compact Beamed Core, no isotropic lobe floor):** $R_{5,\mathrm{core}} = R_{\rm int}\,[\delta(\theta)^p + \delta(\pi-\theta)^p]/2$ (exact identity at $\Gamma = 1$).

6. **Limiting-Case Self-Tests (verified automatically on every run of `run_all.py`):**
   - `t5_pdf` max rel. err vs `scipy.stats.t.pdf` on $|u| \le 10^4$: **$2.59\times 10^{-15}$**.
   - `t5_cdf` max rel. err vs `scipy.stats.t.cdf` on $|u| \le 10^4$: **$1.61\times 10^{-9}$**.
   - Split-$R/2$ SF+AGN density normalization integral: **`1.000000000000`**.
   - Doppler boosting integrals & $\Gamma \to 1$ continuity: Core+Lobe integral **`1.000000000000`**, Core+Lobe $\Gamma = 1.0002$ vs. $\Gamma = 1$ continuity error **`5.20e-6`**, Compact Core integral **`1.000000000000`**, Compact Core $\Gamma = 1$ identity error **`0.0`**.
   - PAV antitonic LRT on monotone counts `[100,60,30,15,10,5,2,1]`: $G^2 = 0.0$; on bimodal counts `[100,30,5,5,25,30,10,2]`: $G^2 = 34.75$.

---

## 3. All 15 $(z, M_i)$ Bins in Beaming-Weak LoTSS 144 MHz (Pillar 2)

Table 3.1 presents the complete exact cell-CDF ($G = 329, \Delta y = 0.025$) LoTSS 144 MHz results across all **15 explicit $(z, M_i[z=2])$ bins** ($N = 36{,}263$ purely optically selected BOSS/eBOSS quasars; saved in [`pillar2_lotss_15bins.csv`](file://outputs/pillar2_lotss_15bins.csv)).

| $(z, M_i[z=2])$ Bin | $N$ | $\log R_{5\sigma}$ | $\Delta\mathrm{BIC}_{M_1-M_2}$ | $\Delta\mathrm{BIC}_{\mathrm{skt}-M_2}$ | $2\Delta\ln\mathcal{L}_{M_2}$ | $\mu_1$ | $\sigma_1$ | $w_{\rm RL}$ | $M_2$ Modes ($D$) | $x_{\min,M_2}$ | $\mathrm{NP}\ 2\Delta\mathrm{Obj}$ | $\mathrm{NP}\ D$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | +0.10 | +231.5 | +18.0 | 3.81 | $-0.29$ | 0.49 | 0.019 | 2 (0.44) | +1.45 | 1.54 | 0.51 |
| `z[0.2,0.8)_M[-23,-22)` | 1,434 | +0.35 | +116.8 | **$-14.2$** | **0.00** | $-0.43$ | 0.52 | 0.061 | **1 (1.00)** | — | 0.71 | 0.56 |
| `z[0.8,1.4)_M[-26,-25)` | 807 | $-0.08$ | +205.0 | +14.7 | 2.93 | $-0.47$ | 0.48 | 0.039 | 2 (0.60) | +1.17 | 0.88 | 0.64 |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | +0.17 | +519.6 | +6.1 | **0.00** | $-0.35$ | 0.51 | 0.029 | **1 (1.00)** | — | 1.64 | 0.76 |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | +0.47 | +704.6 | +1.0 | 1.91 | $-0.24$ | 0.48 | 0.020 | 2 (0.82) | +1.55 | 2.05 | 0.72 |
| `z[0.8,1.4)_M[-23,-22)` | 1,460 | +0.67 | +163.0 | **$-17.9$** | **0.00** | $-0.19$ | 0.46 | 0.047 | **1 (1.00)** | — | 0.51 | 0.83 |
| `z[1.4,2.0)_M[-27,-26)` | 592 | $-0.12$ | +60.5 | **$-0.7$** | 0.59 | $-0.51$ | 0.54 | 0.021 | 2 (0.35) | +1.27 | 0.46 | 0.71 |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | +0.14 | +392.3 | **$-15.9$** | **0.00** | $-0.39$ | 0.48 | 0.107 | **1 (1.00)** | — | 0.00 | 0.98 |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | +0.46 | +552.4 | **$-35.6$** | **0.00** | $-0.24$ | 0.47 | 0.082 | **1 (1.00)** | — | 0.56 | 0.97 |
| `z[1.4,2.0)_M[-24,-23)` | 2,248 | +0.71 | +224.3 | **$-40.9$** | 0.84 | $-0.11$ | 0.46 | 0.015 | 2 (0.83) | +1.63 | 0.72 | 0.83 |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | +0.10 | +323.1 | **$-0.9$** | **0.00** | $-0.36$ | 0.47 | 0.178 | **1 (1.00)** | — | 1.02 | 0.66 |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | +0.43 | +408.5 | **$-11.1$** | 0.35 | $-0.28$ | 0.51 | 0.024 | 2 (0.94) | +1.60 | 0.05 | 0.93 |
| `z[2.0,2.6)_M[-25,-24)` | 2,991 | +0.76 | +131.8 | **$-23.0$** | **0.00** | $-0.14$ | 0.48 | 0.131 | **1 (1.00)** | — | 0.48 | 1.00 |
| `z[2.6,3.4)_M[-28,-26)` | 1,792 | +0.23 | +241.6 | +0.4 | **0.00** | $-0.39$ | 0.55 | 0.040 | **1 (1.00)** | — | 1.27 | 0.65 |
| `z[2.6,3.4)_M[-26,-25)` | 1,529 | +0.64 | +136.3 | **$-10.9$** | **0.00** | $-0.25$ | 0.55 | 0.035 | **1 (1.00)** | — | 1.40 | 0.66 |
| **Total / Global (15 bins)** | **36,263** | — | **all $\ge +60.5$** | **10/15 $< 0$** | **$\sum = 10.43$** | — | — | — | **9/15 unimodal** | — | **$\sum = 13.28$** | **all $\le 2.05$** |

**Key findings from Pillar 2:**
- Even in the deepest low-frequency survey (median $5\sigma$ sensitivity $\log_{10} R_{5\sigma} = -0.12$ to $+0.76$, well below $R = 10$), **no bin exhibits statistically significant bimodality** ($\max 2\Delta\ln\mathcal{L}_{M_2} = 3.81$, $\max \mathrm{NP}\ 2\Delta\mathrm{Obj} = 2.05$; global sums $10.43$ and $13.28$ across 15 independent bins).
- **Primary RQ/SF peak scaling:** Weighted regression across all 15 bins yields
  $$\mu_1(z, M_i) = (-0.930 \pm 0.105) + (1.408 \pm 0.232)\log_{10}(1+z) + (0.149 \pm 0.022)(M_i[z=2] + 25), \qquad \mathrm{rms} = 0.055\,\mathrm{dex}.$$
  Since $M_i \propto -2.5\log_{10} L_{\rm opt}$, the slope $+0.149$ implies $\log_{10} R_{\rm SF} \propto -0.37\log_{10} L_{\rm opt}$, i.e., $L_{\rm SF} \propto L_{\rm opt}^{0.63}(1+z)^{1.41}$ — directly matching the sub-linear host-SF–AGN luminosity scaling and cosmic SFRD evolution reported by Gürkan et al. (2019) and Macfarlane et al. (2021).

---

## 4. Multi-Frequency Comparison: Joint 3-Band 5 GHz vs. FIRST & VLASS and K-Correction Over-Deconvolution (Pillar 3)

Table 4.1 contrasts our exact Joint 3-Band rest-frame 5 GHz deconvolved densities (`universal_steep_flat`, Gauss–Legendre $N_\alpha = 45$) against single-survey left-censored FIRST 1.4 GHz and VLASS 3.0 GHz fits across all 8 core $(z, M_i)$ bins ($N = 24{,}217$; saved in [`pillar3_multifreq_8bins.csv`](file://outputs/pillar3_multifreq_8bins.csv)) and visualizes the LoTSS vs. Joint-5GHz Unimodal Envelope and Free Spline densities in **Figure 1**.

| $(z, M_i[z=2])$ Bin | $N$ | $N_{\rm FI}$ / $N_{\rm VL}$ | Tail $\log R \ge 2$ (`144/FI/VL/5GHz`) | `J3` $M_2\ 2\Delta\ln\mathcal{L}$ ($D$) | `J3` $\mathrm{NP}\ 2\Delta\mathrm{Obj}$ ($D$) | `FIRST`-only $\sigma_1$ ($D$) | `VLASS`-only $\sigma_1$ ($D$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | 36 / 27 | 17 / 18 / 18 / 20 | 0.57 (0.86) | 0.41 (0.77) | 0.65 (0.59) | 1.23 (1.00) |
| `z[0.8,1.4)_M[-26,-25)` | 807 | 32 / 27 | 17 / 25 / 24 / 26 | 7.94 (0.22) | 7.40 (0.25)* | 0.72 (0.18) | 0.18 (0.0001) |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | 75 / 71 | 46 / 50 / 47 / 57 | 0.04 (0.99) | 0.05 (1.00) | 0.84 (0.79) | 0.24 (0.13) |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | 77 / 66 | 60 / 65 / 61 / 75 | 6.64 (0.52) | 2.32 (0.59) | 0.24 (0.028) | 0.25 (0.017) |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | 67 / 60 | 28 / 42 / 40 / 42 | 0.00 (1.00) | 0.14 (0.91) | 0.85 (0.90) | 0.25 (0.18) |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | 74 / 68 | 42 / 53 / 55 / 62 | 0.00 (1.00) | 0.59 (0.98) | 0.13 (0.76) | 0.29 (0.15) |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | 78 / 69 | 33 / 52 / 53 / 53 | 0.05 (0.99) | 1.48 (0.68) | 0.93 (0.81) | 0.24 (0.033) |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | 75 / 67 | 45 / 56 / 58 / 60 | 1.16 (0.87) | 0.29 (0.85) | 0.08 (0.47) | 0.27 (0.040) |
| **Sum / Core 8 Bins** | **24,217** | **514 / 455** | **288 / 361 / 356 / 395 (+37.2%)** | **7/8 unimodal/flat** | **7/8 $\le 2.32$** | **collapsed $\sigma_1$** | **collapsed $\sigma_1$** |

*\*Note: `z[0.8,1.4)_M[-26,-25)` ($N=807$, only $57$ tail quasars) is the sole bin with `J3 NP 2dObj > 2.32`; Section 5 shows it fails out-of-sample replication in disjoint LoTSS DR2 (PAV $p = 0.750$, Hartigan dip $p = 0.990$).*

![Deconvolved rest-frame log R densities across 8 core bins](outputs/fig1_deconvolved_densities.png)
*Figure 1: Deconvolved rest-frame $\log_{10} R$ densities across the 8 core $(z, M_i)$ bins comparing LoTSS 144 MHz (black solid = Unimodal Envelope, blue dashed = Free Spline) and Joint 3-Band 5 GHz (red solid = Unimodal Envelope, orange dotted = Free Spline). Vertical dashed line marks $R = 10$ ($\log_{10} R = 1.0$). Across 7/8 bins ($96.7\%$ of quasars), the Free Spline tracks the Unimodal Envelope tightly ($2\Delta\mathrm{Obj} \le 2.32$) with a steeply falling wing at $R = 10$ followed by a flat-to-gently-declining RL shoulder.*

### 4.1 Shallow High-Frequency Censoring Collapse & Spectral-Index Flattening

- **FIRST-only and VLASS-only censoring collapse:** Because FIRST ($1\,$mJy) and VLASS ($\sim 0.9\,$mJy) detect only $1.3\text{--}4.3\%$ of quasars in these bins, the entire RQ core lies below the left-censoring wall. Consequently, `M2` collapses the unconstrained core width to $\sigma_1 = 0.08\text{--}0.29\,$dex (Table 4.1, right columns) and fabricates extreme valleys ($D = 0.0001\text{--}0.18$) even in bins (`z[1.4,2.0) M[-26,-25)`, `z[2.0,2.6) M[-27,-26)`) that are strictly unimodal ($2\Delta\ln\mathcal{L} = 0.00\text{--}0.05$) once LoTSS forced photometry anchors the RQ core.
- **Empirical spectral-index flattening & $+37.2\%$ high-frequency tail boost:** Across the 8 core bins, quasars with $\log_{10} R \ge 2.0$ increase by **$+37.2\%$** from LoTSS 144 MHz (`288`) to multi-frequency 5 GHz (`395`; FIRST `361`, VLASS `356`). Stratifying $5\sigma$ LoTSS detections by $\log_{10} R_{144}$ directly traces the transition from flat-core-dominated intermediate-R quasars to steep-lobe-dominated extreme-R quasars:

| $\log_{10} R_{144}$ Bin | $N_{\rm LoTSS,5\sigma}$ | $N_{\rm FIRST}$ (Frac) | Median $\alpha_{144}^{1400}$ | IQR/1.349 ($\alpha$) | Median $\Delta\log_{10} R_{1400 - 144}$ |
|---|---:|---:|---:|---:|---:|
| `[0.5, 1.0)` | 1,486 | 92 (6.2%) | $+0.016$ | 0.429 | $+0.708$ |
| `[1.0, 1.5)` | 463 | 137 (29.6%) | $-0.058$ | 0.384 | $+0.634$ |
| `[1.5, 2.0)` | 200 | 133 (66.5%) | $-0.326$ | 0.326 | $+0.370$ |
| `[2.0, 2.5)` | 171 | 142 (83.0%) | $-0.515$ | 0.399 | $+0.183$ |
| `[2.5, 3.0)` | 135 | 124 (91.9%) | $-0.683$ | 0.211 | $+0.017$ |
| `[3.0, 4.0)` | 120 | 117 (97.5%) | $-0.738$ | 0.154 | $-0.038$ |

### 4.2 Naive Uniform K-Correction Over-Deconvolution Artifact at 144 MHz

Table 4.2 quantifies the danger of blindly deconvolving a broad AGN spectral-index dispersion $\sigma_\alpha$ uniformly across 144 MHz measurements, where the frequency lever arm $\Delta_K = |\log_{10}[5/(0.144(1+z))]| \approx 1.20\text{--}1.31\,$dex magnifies $\sigma_K = \sigma_\alpha \Delta_K$:

| Bin | Uniform $\sigma_\alpha$ | $\sigma_K$ (dex) | Inferred $\sigma_{1,\rm int}$ (dex) | $2\Delta\ln\mathcal{L}_{M_2}$ | $x_{\min,M_2}$ | $M_2$ Dip Ratio $D$ |
|---|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 0.00 | 0.000 | 0.486 | 3.81 | +1.45 | 0.440 |
| `z[0.2,0.8)_M[-24,-23)` | 0.15 | 0.197 | 0.445 | 4.65 | +1.35 | 0.304 |
| `z[0.2,0.8)_M[-24,-23)` | 0.25 | 0.328 | 0.359 | 6.04 | +1.13 | 0.103 |
| `z[0.2,0.8)_M[-24,-23)` | **0.35** | **0.460** | **0.159** | **8.47** | **+0.55** | **0.0004** |
| `z[0.8,1.4)_M[-25,-24)` | 0.00 | 0.000 | 0.511 | 0.00 | — | 1.000 |
| `z[0.8,1.4)_M[-25,-24)` | 0.15 | 0.181 | 0.478 | 0.08 | +1.47 | 0.978 |
| `z[0.8,1.4)_M[-25,-24)` | 0.25 | 0.301 | 0.413 | 0.65 | +1.20 | 0.863 |
| `z[0.8,1.4)_M[-25,-24)` | 0.35 | 0.421 | 0.289 | 0.71 | +0.77 | 0.550 |

Because the host-SF synchrotron core has a narrow intrinsic spectral-index spread ($\sigma_{\alpha,\rm SF} \approx 0.15$), deconvolving broad AGN $\sigma_\alpha = 0.35$ ($\sigma_K = 0.46\,$dex $\approx \sigma_{1,\rm obs}$) collapses $\sigma_{1,\rm int}$ to $0.16\,$dex and manufactures a spurious deep valley ($D = 0.0004$). By measuring individual multi-frequency fluxes in FIRST + VLASS simultaneously, our Joint 3-Band 5 GHz kernel avoids this artifact completely ($2\Delta\ln\mathcal{L} = 0.57, D = 0.86$ in `z[0.2,0.8) M[-24,-23)`).

---

## 5. Convergent Statistical Tests, Out-of-Sample Disjoint Sky Validation & Dip-Depth Exclusion Bound (Pillar 4)

### 5.1 Model-Free PAV Antitonic Poisson LRT & Hartigan Dip Test: Primary vs. Disjoint Sky

Table 5.1 compares the complete high-$R$ tail ($\log_{10} R \ge 0.50$, 14 bins of $0.25\,$dex in $[0.50, 4.00)$) between HETDEX and the completely disjoint LoTSS DR2 sky patch ([`pillar4_pav_validation.csv`](file://outputs/pillar4_pav_validation.csv)).

| Slice | HETDEX $N_{\ge 0.5}$ / $N_{\rm tot}$ | HETDEX 144 $G^2$ ($p$) | HETDEX 5GHz $G^2$ ($p$) | HETDEX Dip $p$ | Disjoint VAL $N_{\ge 0.5}$ / $N_{\rm tot}$ | VAL 144 $G^2$ ($p$) | VAL 5GHz $G^2$ ($p$) | VAL Dip $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 100 / 1,157 | 2.93 (0.833) | 2.56 (0.877) | 0.992 | 40 / 409 | 0.51 (0.707) | 6.97 (0.249) | 0.987 |
| `z[0.8,1.4)_M[-26,-25)` | 57 / 807 | 4.58 (0.662) | 14.49 (0.111) | 0.020* | 19 / 218 | 6.59 (0.239) | **4.39 (0.750)** | **0.990** |
| `z[0.8,1.4)_M[-25,-24)` | 283 / 3,410 | 5.38 (0.292) | 0.79 (0.955) | 0.992 | 121 / 1,217 | 8.77 (0.107) | 8.26 (0.164) | 0.867 |
| `z[0.8,1.4)_M[-24,-23)` | 512 / 4,672 | 11.50 (0.055) | 6.79 (0.370) | 0.922 | 134 / 2,076 | 6.52 (0.380) | 4.56 (0.518) | 0.985 |
| `z[1.4,2.0)_M[-26,-25)` | 231 / 3,346 | 3.33 (0.620) | 1.75 (0.827) | 0.996 | 114 / 1,171 | 14.27 (0.005) | 2.12 (0.780) | 0.841 |
| `z[1.4,2.0)_M[-25,-24)` | 563 / 5,427 | 7.48 (0.185) | 0.87 (0.926) | 0.996 | 169 / 2,251 | 1.48 (0.821) | 3.17 (0.533) | 0.970 |
| `z[2.0,2.6)_M[-27,-26)` | 181 / 1,835 | 4.01 (0.520) | 13.66 (0.017)* | 0.607 | 73 / 631 | 3.82 (0.718) | **3.09 (0.745)** | **0.992** |
| `z[2.0,2.6)_M[-26,-25)` | 394 / 3,563 | 4.40 (0.445) | 1.49 (0.847) | 0.924 | 130 / 1,440 | 7.56 (0.225) | 6.30 (0.384) | 0.825 |
| **POOLED $z\in[0.2,1.4)$** | 988 / 10,313 | 11.16 (0.023) | **3.51 (0.548)** | 0.983 | 324 / 4,024 | 2.25 (0.704) | **6.62 (0.168)** | 0.992 |
| **POOLED $z\in[1.4,2.6)$** | 2,031 / 17,754 | 4.72 (0.108) | **1.92 (0.499)** | 0.993 | 560 / 6,956 | 5.14 (0.181) | **0.40 (0.885)** | 0.990 |
| **POOLED ALL $z\in[0.2,2.6)$** | **3,496 / 30,529** | **2.29 (0.271)** | **0.43 (0.778)** | **0.999** | **931 / 12,096** | **3.09 (0.367)** | **0.46 (0.752)** | **0.990** |

*\*Neither of the two single-bin fluctuations in HETDEX (`z[0.8,1.4) M[-26,-25)` and `z[2.0,2.6) M[-27,-26)`) survives Bonferroni correction across 8 bins ($\alpha/8 = 0.0063$) and both completely disappear out-of-sample in disjoint LoTSS DR2 ($p = 0.750, 0.745$; Hartigan dip $p = 0.990, 0.992$).*

![Model-free tail counts and injection-recovery upper bound](outputs/fig2_tail_reproducibility_and_power.png)
*Figure 2: (Left) Model-free complete tail density per $10^4$ optically selected BOSS/eBOSS quasars in $0.25\,$dex bins across HETDEX 144 MHz, HETDEX true 5 GHz, and the disjoint LoTSS DR2 validation sky patch. At $R = 10$ ($\log_{10} R = 1.0$), all three curves are steeply monotonically falling. (Right) Data-matched injection-recovery exclusion and 95%-detection power curves on the pooled HETDEX 5 GHz tail ($N_{\ge 0.5} = 3{,}496, G^2_{\rm obs} = 0.43$), excluding any population-wide valley across $0.2 \le z < 2.6$ with $D \le 0.70$ at $\ge 99.8\%$ confidence ($0.921\text{--}0.998$ at $D = 0.85$).*

### 5.2 Parametric Bootstrap LRT, Injection-Recovery Upper Bound & Vectorized MCMC Posterior

**Table 5.2a — Parametric Bootstrap LRT (LoTSS 144 MHz, $B = 200$ under constrained unimodal `M2-uni` null):**

| Bin | $t_{\rm obs} = 2\Delta\ln\mathcal{L}$ | $B$ | $p_{\rm boot}$ | Boot $q_{50}$ | Boot $q_{95}$ | Frac Zero |
|---|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 3.80 | 200 | **0.065** | 0.01 | 4.17 | 0.470 |
| `z[0.8,1.4)_M[-26,-25)` | 2.92 | 200 | **0.080** | 0.02 | 3.33 | 0.470 |
| `z[0.8,1.4)_M[-25,-24)` | 0.00 | 200 | **1.000** | 0.02 | 4.42 | 0.475 |
| `z[0.8,1.4)_M[-24,-23)` | 1.74 | 200 | **0.125** | 0.01 | 3.04 | 0.485 |
| `z[1.4,2.0)_M[-25,-24)` | 0.00 | 200 | **1.000** | 0.00 | 0.00 | 0.980 |

**Table 5.2b — Data-Matched Injection-Recovery Power & Exclusion Bound ($N_{\rm tot} = 30{,}529$, $N_{\ge 0.5} = 3{,}496$, $G^2_{\rm obs} = 0.43$, null $95\%$ threshold $G^2_{95} = 6.12$; baseline 15-bin Poisson MLE $w = 0.0312, \mu_1 = -0.1147, \sigma_1 = 0.4645$ matches observed $N(y \ge 1.5) = 668$ to $667.2$; $1{,}000$ Poisson realizations per point):**

| Scenario | Injected $D$ | $x_{\min}$ | $x_{\max,2}$ | Exp. $N(y \ge 1.5)$ | Median $G^2_{\rm inj}$ | $P(G^2 > G^2_{\rm obs})$ | $95\%$ Detection Power |
|---|---:|---:|---:|---:|---:|---:|---:|
| Valley at $\log R \approx 1.4$ ($\mu_2 = 2.00$) | 0.10 / 0.25 / 0.40 | +1.42 / +1.38 / +1.38 | +2.00 | 931 / 896 / 860 | 370.7 / 153.5 / 69.6 | **1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 1.000** |
| Valley at $\log R \approx 1.4$ ($\mu_2 = 2.00$) | **0.55** | +1.38 | +2.00 | 824 | 30.19 | **1.000** | **0.998** |
| Valley at $\log R \approx 1.4$ ($\mu_2 = 2.00$) | **0.70** | +1.40 | +2.00 | 786 | 10.76 | **0.998** | **0.791** |
| Valley at $\log R \approx 1.4$ ($\mu_2 = 2.00$) | **0.85** | +1.47 | +2.00 | 740 | 2.93 | 0.921 | 0.203 |
| Valley at $\log R \approx 1.6$ ($\mu_2 = 2.45$) | 0.10 / 0.25 / 0.40 | +1.52 / +1.50 / +1.50 | +2.45 | 936 / 914 / 883 | 364.6 / 154.8 / 72.5 | **1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 1.000** |
| Valley at $\log R \approx 1.6$ ($\mu_2 = 2.45$) | **0.55** | +1.52 | +2.45 | 842 | 32.89 | **1.000** | **1.000** |
| Valley at $\log R \approx 1.6$ ($\mu_2 = 2.45$) | **0.70** | +1.57 | +2.45 | 784 | 14.18 | **1.000** | **0.920** |
| Valley at $\log R \approx 1.6$ ($\mu_2 = 2.45$) | **0.85** | +1.65 | +2.45 | 690 | 6.87 | **0.998** | 0.558 |

**Table 5.2c — Vectorized `emcee` Bayesian Mode-Existence Posterior (`M2`, 32 walkers $\times$ 4,800 steps, `burn = 1,200`, zero `< 50*tau` warnings across all 8 chains):**

| Bin | Band | $N_{\rm prod}/\tau_{\max}$ | $\max \hat{R}$ | $P(\text{bimodal})$ | $P(D < 0.5)$ | Dip $D$ [$q_{16}, q_{50}, q_{84}$] | $x_{\min}\mid\mathrm{bi}$ [$q_{16}, q_{50}, q_{84}$] | $P(x_{\min}\in[0.8,1.2])$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | LoTSS 144 | 93.9× | 1.014 | 0.939 | 0.428 | `[0.31, 0.55, 0.88]` | `[1.40, 1.50, 1.55]` | 0.000 |
| `z[0.2,0.8)_M[-24,-23)` | Joint 5 GHz | 140.0× | 1.007 | 0.729 | **0.050** | `[0.66, 0.93, 1.00]` | `[1.00, 1.10, 1.15]` | 0.701 |
| `z[0.8,1.4)_M[-25,-24)` | LoTSS 144 | 71.1× | 1.015 | 0.227 | **0.000** | `[0.98, 1.00, 1.00]` | `[1.50, 1.55, 1.65]` | 0.000 |
| `z[0.8,1.4)_M[-25,-24)` | Joint 5 GHz | 132.0× | 1.008 | 0.465 | **0.000** | `[0.91, 1.00, 1.00]` | `[1.10, 1.15, 1.20]` | 0.417 |
| `z[0.8,1.4)_M[-24,-23)` | LoTSS 144 | 79.7× | 1.013 | 0.806 | **0.017** | `[0.71, 0.88, 1.00]` | `[1.50, 1.55, 1.60]` | 0.000 |
| `z[0.8,1.4)_M[-24,-23)` | Joint 5 GHz | 121.8× | 1.008 | 0.987* | 0.316* | `[0.42, 0.59, 0.80]` | `[1.10, 1.15, 1.20]` | 0.926* |
| `z[1.4,2.0)_M[-25,-24)` | LoTSS 144 | 86.4× | 1.012 | **0.010** | **0.000** | `[1.00, 1.00, 1.00]` | `[1.65, 1.70, 1.80]` | 0.000 |
| `z[1.4,2.0)_M[-25,-24)` | Joint 5 GHz | 95.7× | 1.010 | **0.061** | **0.000** | `[1.00, 1.00, 1.00]` | `[1.25, 1.30, 1.35]` | 0.005 |

*\*Illustrative parametric misspecification: in `z[0.8,1.4) M[-24,-23)` Joint-5GHz, the rigid 2-Gaussian model cannot reproduce a sharp core + flat shelf without placing a shallow Gaussian dip near $+1.15$, inflating parametric $P(\mathrm{bi}) = 0.987$; yet our model-free non-parametric Unimodal Envelope fits the exact same bin within $2\Delta\mathrm{Obj} = 2.32$, and empirical PAV gives $p = 0.370$ (disjoint VAL $p = 0.518$).*

---

## 6. Physical Additive Host Star-Formation Floor + AGN Jet Decomposition (Pillar 5)

To isolate how the host star-formation floor affects the inferred mode count, we fit four physical linear-flux additive models ($R_{\rm tot} = R_{\rm SF} + R_{\rm AGN}$, exact Gauss–Legendre split-$R/2$ convolution) in LoTSS 144 MHz across all 8 core bins ([`pillar5_sf_agn_physics.csv`](file://outputs/pillar5_sf_agn_physics.csv)):
- `SF + PL` ($k=4$): Log-normal host SF + Macfarlane et al. (2021) power-law AGN jet ($\rho(R_{\rm AGN}) \propto R^{-\gamma}$).
- `SF + Sch` ($k=5$): Log-normal host SF + Schechter-cutoff power-law AGN jet ($\rho \propto R^{-\gamma} e^{-R/R_{\rm cut}}$, strictly nesting `SF + PL`).
- `SF + LN` ($k=5$): Log-normal host SF + fraction $f_{\rm jet}$ of a **single unimodal** Log-Normal AGN jet.
- `SF + BiAGN` ($k=7$): Log-normal host SF + **two-component (potentially bimodal)** AGN jet.

| Bin | $N$ | $\Delta\mathrm{BIC}_{\rm PL}$ | $\Delta\mathrm{BIC}_{\rm Sch}$ | $\Delta\mathrm{BIC}_{\rm LN}$ | $\Delta\mathrm{BIC}_{\rm BiAGN}$ | $\gamma_{\rm PL}$ | $\log f_{100}$ | `Tot` Modes (`LN`, $D$) | Pure-AGN Modes (`LN`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | +5.9 | +11.1 | **0.0** | **+12.8** | 1.36 | $-2.04$ | 2 (0.44) | **1** |
| `z[0.8,1.4)_M[-26,-25)` | 807 | +6.1 | +8.4 | **0.0** | **+12.1** | 1.32 | $-1.82$ | 2 (0.60) | **1** |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | +3.2 | +4.3 | **0.0** | **+14.6** | 1.35 | $-2.00$ | **1 (1.00)** | **1** |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | +12.9 | +17.6 | **0.0** | **+16.6** | 1.37 | $-2.06$ | 2 (0.83) | **1** |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | **0.0** | +4.9 | +4.6 | **+15.4** | 1.39 | $-2.13$ | **1 (1.00)** | **1** |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | **0.0** | +4.8 | +4.2 | **+21.0** | 1.39 | $-2.16$ | **1 (1.00)** | **1** |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | +0.7 | **0.0** | +1.9 | **+6.3** | 1.34 | $-1.80$ | **1 (1.00)** | **1** |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | +9.1 | +8.0 | **0.0** | **+17.3** | 1.35 | $-1.99$ | 2 (0.95) | **1** |

**Counterfactual Host-SF Floor Shift (on `z[0.2,0.8)_M[-24,-23)` `SF + LN` MLE, holding the unimodal AGN jet fixed):**

| $\Delta\mu_{\rm SF}$ (dex) | Shifted $\mu_{\rm SF}$ | Total $p(\log_{10} R)$ Modes | Total $x_{\min}$ | Total Dip Ratio $D$ | Pure-AGN Mode Count |
|---:|---:|---:|---:|---:|---:|
| $-0.60$ | $-0.90$ | 2 | **+1.00** | **0.128** | **1** |
| $-0.30$ | $-0.60$ | 2 | +1.20 | 0.249 | **1** |
| $0.00$ (obs.) | $-0.30$ | 2 | +1.45 | 0.442 | **1** |
| $+0.30$ | $+0.00$ | 2 | +1.70 | 0.704 | **1** |
| $+0.60$ | $+0.30$ | 2 | **+2.05** | **0.961** | **1** |

**Physical conclusion on host SF:** (1) `SF + BiAGN` is rejected by $\Delta\mathrm{BIC} = +6.3$ to $+21.0$ in every single bin — **the SF-subtracted pure AGN jet distribution never requires 2 modes**. (2) Whenever a mild secondary bump appears in total $R_{\rm tot}$ at low redshift (`SF + LN`: $D = 0.44\text{--}0.83$), it arises exclusively from superposing a unimodal host-SF peak with a unimodal jet component, and the minimum location $x_{\min}$ is not fixed at $R = 10$ but tracks $\mu_{\rm SF}(z, M_i)$ linearly (`+1.00 -> +2.05`), naturally washing out as $\mu_{\rm SF}$ rises toward higher $z$ and fainter $M_i$ (as observed directly in Pillar 2).

---

## 7. Relativistic Doppler Beaming Calibration & Two-Regime Forward Mode-Count Analysis (Pillar 6)

### 7.1 Direct 3-Band Spectral-Curvature & Beaming Calibration ($N = 725$)

Using the unbiased LoTSS-selected bright quasar sample ($F_{144} \ge 5\,$mJy, $N = 725$, with 607 FIRST detections, 527 VLASS detections, and **511 simultaneous 3-band detections**), we directly measure empirical spectral curvature and fit four nested 3-band spectral models (including realistic multi-epoch calibration/variability errors of $0.10/0.12\,$dex across 1995 FIRST, 2015 LoTSS, and 2018 VLASS, plus $\epsilon_{\rm miss} = 0.005$):

- **Empirical 3-band curvature ($N = 511$):** Median $\alpha_{144}^{1400} = -0.550$, median $\alpha_{1400}^{3000} = -0.450$, median upward curvature $\alpha_{1400}^{3000} - \alpha_{144}^{1400} = \mathbf{+0.104}$ ($+0.134$ for steep-spectrum $\alpha_{144}^{1400} < -0.5$ sources), with **$62.2\%$ concave-upward** — the hallmark of a steep extended lobe at 144 MHz plus a flat relativistically beamed core emerging at 1.4–3.0 GHz.

| 3-Band Spectral Model ($N = 725$) | $k$ | $\ln\mathcal{L}$ | BIC | $\Delta\mathrm{BIC}$ vs `1G` | Best-Fit Parameters |
|---|---:|---:|---:|---:|---|
| `1Gauss` (single straight power law) | 2 | $-871.90$ | 1757.0 | $0.0$ | $\mu_\alpha = -0.593,\ \sigma_\alpha = 0.452$ |
| `Beaming (p=2, continuous jet)` | 5 | $-852.19$ | **1737.3** | **$-19.7$** | $\Gamma = 3.18,\ f_{c,5} = 0.220,\ \alpha_{\rm ext} = -0.68\pm 0.46,\ \alpha_{\rm core} = +0.34$ |
| `Beaming (p=3, discrete blobs)` | 5 | $-853.38$ | **1739.7** | **$-17.3$** | $\Gamma = 1.96,\ f_{c,5} = 0.103,\ \alpha_{\rm ext} = -0.67\pm 0.46,\ \alpha_{\rm core} = +0.33$ |
| `2Gauss` (empirical 2-component $\alpha$) | 5 | $-835.68$ | **1704.3** | **$-52.7$** | $w_2 = 0.727,\ m_1 = -0.714\ (\sigma=0.094),\ m_2 = -0.549\ (\sigma=0.531)$ |

Exact nesting at $f_{c,5} = 10^{-6}$ verifies $\ln\mathcal{L}_{\rm beam}(f_{c,5} \to 0) = -871.78$ vs. `1Gauss` $-871.90$ ($\mathrm{diff} = +0.119$). Physical core+lobe beaming decisively improves over a single straight power law ($\Delta\mathrm{BIC} = -19.7$ and $-17.3$), while empirical `2Gauss` fits better still because $37.8\%$ of bright quasars are concave-downward peaked-spectrum (GPS/CSS) or ultra-steep sources.

### 7.2 Two-Regime Forward Beaming Grid: Effect on Mode Count

We apply exact Gauss–Legendre Doppler beaming to (i) a smooth strictly unimodal parent ($90\%$ SF $+ 10\%$ [SF + smooth unimodal AGN $\mathcal{N}(-0.20, 1.35^2)$], `modes = 1, D = 1.000`) and (ii) an intrinsically bimodal parent calibrated via bisection to exact $D_0 = 0.2500$ ($\sigma_{\rm jet} = 0.5254, x_{\min} = +1.225, x_{\max,2} = +2.200$):

| Regime & Index | $\Gamma = 1$ | $\Gamma = 2$ | $\Gamma = 3$ | $\Gamma = 5$ | $\Gamma = 7$ | $\Gamma = 10$ | Unimodal Parent Modes (all $\Gamma$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Regime A:** Core+Lobe ($p=2, f_{c,5}=0.02$) | 0.250 (2) | 0.251 (2) | 0.252 (2) | 0.255 (2) | 0.256 (2) | 0.258 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=2, f_{c,5}=0.15$) | 0.250 (2) | 0.271 (2) | 0.289 (2) | 0.305 (2) | 0.312 (2) | 0.317 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=2, f_{c,5}=0.50$) | 0.250 (2) | 0.330 (2) | 0.387 (2) | 0.433 (2) | 0.451 (2) | 0.464 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=3, f_{c,5}=0.02$) | 0.250 (2) | 0.246 (2) | 0.249 (2) | 0.255 (2) | 0.257 (2) | 0.258 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=3, f_{c,5}=0.15$) | 0.250 (2) | 0.275 (2) | 0.299 (2) | 0.313 (2) | 0.318 (2) | 0.321 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=3, f_{c,5}=0.50$) | 0.250 (2) | 0.366 (2) | 0.425 (2) | 0.458 (2) | 0.470 (2) | 0.476 (2) | **1 (strictly unimodal)** |
| **Regime B:** Compact Core ($p=2$) | 0.250 (2) | 0.624 (2) | 0.973 (2) | **1.000 (1)** | **1.000 (1)** | **1.000 (1)** | **1 (strictly unimodal)** |
| **Regime B:** Compact Core ($p=3$) | 0.250 (2) | 0.909 (2) | **1.000 (1)** | **1.000 (1)** | **1.000 (1)** | **1.000 (1)** | **1 (strictly unimodal)** |

*Cells report beamed dip ratio $D$ and `(mode count)` across all 48 explicitly evaluated grid configurations for the intrinsically bimodal $D_0 = 0.250$ parent.*

![Effect of relativistic Doppler beaming on mode count and dip ratio](outputs/fig3_doppler_beaming_effect.png)
*Figure 3: (Left) Continuous evolution of dip ratio $D(\Gamma)$ starting from exact $D_0 = 0.25$ under Core + Isotropic Lobe beaming (Regime A, solid $p=2$ and dashed $p=3$, gently softening yet preserving 2 modes across all $\Gamma \in [1, 10]$) vs. Compact Beamed Core orientation smearing (Regime B, erasing the dip to $D = 1.000$ by $\Gamma = 3$–$5$). (Right) Corresponding density curves under Regime B ($p = 2$) illustrating how off-axis de-beaming fills the valley near $R \approx 10$–$20$ while on-axis boosting extends the high-$R$ blazar tail.*

**Physical synthesis of Doppler beaming:** (1) Beaming **never manufactures a second mode** from a unimodal parent across all 48 explicitly evaluated grid points. (2) If the intrinsic radio-loud jet population were bimodal and **lobe-dominated** (Regime A), an intrinsic dip would **survive intact** ($D = 0.25\text{--}0.48$, strictly 2 modes across $\Gamma = 1\text{--}10$) in both low-frequency LoTSS 144 MHz and high-frequency 5 GHz (yet we see no dip even at 144 MHz!). (3) Conversely, for **compact core-dominated jets** (Regime B, which dominate intermediate-$R$ quasars at 5 GHz), orientation smearing rapidly erases any intrinsic dip by $\Gamma \ge 3\text{--}5$ — quantitatively matching our empirical finding that pooled PAV non-monotonicity drops from $G^2_{144} = 11.16 \to G^2_{5\,\mathrm{GHz}} = 3.51$ at $z < 1.4$ and $2.29 \to 0.43$ overall.

---

## 8. Numerical Convergence (+1 Step Beyond Fiducial), Systematics Sensitivity & BH-Mass Stratification (Pillar 7)

### 8.1 Numerical Convergence (Every Knob Verified One Step Beyond Fiducial)

| Numerical Knob (Reference Bin) | Coarse Step | **Fiducial** | **+1 Beyond Fiducial** | Max Shift (Fiducial $\to$ +1) |
|---|---:|---:|---:|---:|
| Density grid $G$ (`z[0.8,1.4) M[-25,-24)`, LoTSS) | $G=165$: $\ln\mathcal{L}=-878.337$, $\mathrm{NP}=1.640$ | **$G=329$**: $\ln\mathcal{L}=-878.713$, $\mathrm{NP}=1.636$ | **$G=657$**: $\ln\mathcal{L}=-878.692$, $\mathrm{NP}=1.635$ | $\Delta\ln\mathcal{L} = 0.021$ ($2.4\times 10^{-5}$), $\Delta\mathrm{NP}=0.001$ |
| Gauss–Legendre $N_\alpha$ (`z[0.8,1.4) M[-25,-24)`, Joint 5 GHz) | $15\to 25$: $-1246.647 \to -1237.729$ | **$N_\alpha = 45$**: $\ln\mathcal{L} = -1237.1526$, $\mu_1 = -0.2117$ | **$N_\alpha = 75$**: $\ln\mathcal{L} = -1237.1552$, $\mu_1 = -0.2117$ | $\Delta\ln\mathcal{L} = 0.0026$ ($2.1\times 10^{-6}$), $\Delta\mu_1 = 10^{-7}$ |
| Spline knots $n_{\rm knots}$ (`z[0.2,0.8) M[-24,-23)`, $\lambda=2$) | $21$: $2\Delta\mathrm{Obj}=1.095$, $D=0.644$ | **$33$**: $2\Delta\mathrm{Obj}=1.535$, $D=0.509$ | **$49$**: $2\Delta\mathrm{Obj}=1.710$, $D=0.493$ | $\Delta(2\Delta\mathrm{Obj}) = 0.175$, $\Delta D = 0.016$ |
| Spline penalty $\lambda$ (`z[0.2,0.8) M[-24,-23)`, $n_{\rm knots}=33$) | $\lambda=8.0$: $2\Delta\mathrm{Obj}=1.074$ | **$\lambda=2.0$**: $2\Delta\mathrm{Obj}=1.535$ | **$\lambda=0.5$**: $2\Delta\mathrm{Obj}=1.680$ | All $\le 1.68$ (unimodal) |
| Parametric bootstrap $B$ (`z[0.2,0.8) M[-24,-23)`) | $B=100$: $p=0.060$, $q_{95}=4.06$ | **$B=200$**: $p=0.065$, $q_{95}=4.17$ | **$B=400$**: $p=0.058$, $q_{95}=4.03$ | $|\Delta p| = 0.0075$ |
| PAV Poisson bootstrap $B_{\rm PAV}$ (Pooled HETDEX 5 GHz) | $2{,}000$: $p=0.791$ | **$5{,}000$**: $p=0.778$ | **$10{,}000$**: $p=0.784$ | $|\Delta p| = 0.0053$ |
| Vectorized `emcee` steps (`z[0.8,1.4) M[-25,-24)`, LoTSS) | $2{,}400$: $P(\mathrm{bi})=0.243$, $45.2\times\tau$, $\hat{R}=1.029$ | **$4{,}800$**: $P(\mathrm{bi})=0.239$, $81.2\times\tau$, $\hat{R}=1.013$ | **$8{,}000$**: $P(\mathrm{bi})=0.230$, $122.3\times\tau$, $\hat{R}=1.009$ | $|\Delta P(\mathrm{bi})| = 0.009$, $D_{q50}=1.000$ |
| Finer $(z, M_i)$ binning ($\Delta z=0.4, \Delta M_i=0.75$, 11 bins) | — | 15 bins ($\Delta z=0.6, \Delta M_i=1.0$) | 11 sub-bins ($N = 411\text{--}2{,}804$) | All 11 sub-bins $\mathrm{NP}\ 2\Delta\mathrm{Obj} \le 2.20$ (`9/11` $M_2\ 2\Delta\ln\mathcal{L} \le 0.90$) |

### 8.2 Systematics & Selection Sensitivity (`z[0.8,1.4)_M[-25,-24)`)

| Analysis Variant | $N$ | $M_2\ 2\Delta\ln\mathcal{L}$ | $\mathrm{NP}\ 2\Delta\mathrm{Obj}$ | $\mu_1$ | $M_2$ Dip $D$ |
|---|---:|---:|---:|---:|---:|
| **LoTSS Fiducial** (`BOSS, SED f4400, t5, fcal=0.10`) | 3,410 | 0.000 | 1.64 | $-0.354$ | 1.000 |
| Optical $i$-band $f_{4400}$ ($\alpha_{\rm opt} = -0.5$) | 3,410 | 0.001 | 1.72 | $-0.353$ | 0.999 |
| Optical K-correction scatter ($\sigma_{K,\mathrm{opt}} = 0.10\,$dex) | 3,410 | 0.002 | 1.23 | $-0.354$ | 0.999 |
| Flux calibration floor $f_{\rm cal} = 0.00$ | 3,410 | 0.000 | 1.80 | $-0.357$ | 1.000 |
| Flux calibration floor $f_{\rm cal} = 0.15$ | 3,410 | 0.000 | 1.49 | $-0.349$ | 1.000 |
| Bright optically complete cut ($i_0 < 20.5$) | 2,994 | 0.002 | 1.22 | $-0.363$ | 0.999 |
| Clean map RMS ($\sigma_{144} \le 0.20\,$mJy) | 3,288 | 0.000 | 0.00 | $-0.355$ | 1.000 |
| Include SDSS-I/II Legacy (`ALL-OPT`) | 3,573 | 0.000 | 1.06 | $-0.353$ | 1.000 |
| **Joint 3-Band Fiducial** (`steep+flat, VL/0.85, eps=0.005`) | 3,410 | 0.037 | 0.05 | $-0.212$ | 0.991 |
| Joint 3-Band Universal Gaussian $p(\alpha)$ | 3,410 | 0.000 | 0.12 | $-0.244$ | 1.000 |
| Joint 3-Band Fixed steep $\alpha = -0.70$ | 3,410 | 0.593 | 0.67 | $-0.357$ | 0.939 |
| Joint 3-Band Raw VLASS flux (no `/0.85`) | 3,410 | 0.003 | 0.04 | $-0.212$ | 0.998 |
| Joint 3-Band Zero miss floor ($\epsilon_{\rm miss} = 0.0$) | 3,410 | 0.000 | 0.09 | $-0.210$ | 1.000 |

### 8.3 Black-Hole-Mass Stratification ($0.8 \le z < 2.0, -26 \le M_i < -24$)

| $\log_{10}(M_{\rm BH}/M_\odot)$ Slice | $N$ | Frac $\log_{10} R_5 \ge 1$ | Frac $\log_{10} R_5 \ge 2$ | PAV $G^2_{5\,\mathrm{GHz}}$ ($p$) | LoTSS $M_2\ 2\Delta\ln\mathcal{L}$ ($D$) |
|---|---:|---:|---:|---:|---:|
| $\log M_{\rm BH} < 8.5$ | 1,195 | 2.68% | 1.09% | 8.46 (0.323) | 0.007 (0.994) |
| $8.5 \le \log M_{\rm BH} < 9.0$ | 2,844 | 2.53% | 1.16% | 1.70 (0.913) | 0.000 (1.000) |
| $\log M_{\rm BH} \ge 9.0$ | 1,652 | **5.63%** | **3.15%** | 4.59 (**0.522**) | **0.000 (1.000)** |

Confirming Yue et al. (2025) and Jackson et al. (2026), massive black holes ($\log M_{\rm BH} \ge 9.0$) nearly triple the $\log_{10} R_5 \ge 2.0$ radio-loud fraction (`3.15%` vs `1.09%`), yet **remain strictly unimodal** (PAV $p = 0.522$, $M_2\ 2\Delta\ln\mathcal{L} = 0.000, D = 1.000$).

---

## 9. Literature Comparison, Scope, Limitations & Reproducibility

### 9.1 Relation to Prior Literature (All 23 Directly Audited Papers)

- **Early SDSS/2dF/FIRST dichotomy debates:** Ivezić et al. (2002, `astro-ph/0202408`) and Baloković et al. (2012, `1209.1099`) found two components in SDSS+FIRST (often interpreted as bimodal), whereas Cirasuolo et al. (2003a, `astro-ph/0301526`; 2003b, `astro-ph/0306415`), White et al. (2007, `astro-ph/0607335`), and Kratzer & Richards (2015, `1405.2344`) argued for a continuous distribution; Kellermann et al. (2016, `1608.04586`) reported a dip at 6 GHz in 178 local $z < 0.3$ PG quasars where host SF dominates the RQ peak, and Xiao et al. (2022, `2202.07199`) examined multi-survey AGN radio loudness. Our Pillar 1, Pillar 3, and Pillar 5 analyses unify these contradictory claims by quantitatively showing how SDSS-I/II FIRST-targeting bias ($2\text{--}19\times$), FIRST/VLASS left-censoring collapse, and lower low-$z$ host-SF floors ($\Delta\mu_{\rm SF} = -0.6 \Rightarrow x_{\min} = +1.00, D = 0.13$) generate apparent dips that disappear in clean, deep, binning-controlled optically selected samples.
- **LoTSS / MIGHTEE / Quaia-VLASS / Local Universe (2019–2026):** Gürkan et al. (2019, `1811.07933`) and Macfarlane et al. (2021, `2107.09141`) showed via LoTSS DR1 HETDEX that SDSS quasars follow a continuous SF + power-law jet distribution without a deep gap (confirmed via spectral stacking by Arnaudova et al. 2024, `2401.08774`, via Bayesian SF+jet modeling for red quasars and $M_{\rm BH}$ by Yue et al. 2024, `2403.07074` and Yue et al. 2025, `2501.07629`, via LoTSS disc-wind-jet trends by Jackson et al. 2026, `2510.25833`, via MIGHTEE 1.3 GHz by White et al. 2025, `2507.12046`, and in local AGN by Wójtowicz et al. 2026, `2601.15189`), while Keller et al. (2024, `2402.08732`) at $z > 6$ and Arsenov et al. (2025, `2411.19531`) on Quaia+VLASS kept the existence of genuine rest-frame 5 GHz bimodality explicitly open. Our work advances beyond all prior studies by combining **zero-aliasing cell-CDF LoTSS forced photometry**, **exact constant-in-$y_5$ Joint 3-Band (LoTSS+FIRST+VLASS) rest-frame 5 GHz likelihoods**, **non-parametric unimodal-envelope spline & PAV antitonic Poisson LRTs**, **disjoint LoTSS DR2 out-of-sample replication**, **injection-recovery upper bounds ($D \le 0.70$ excluded at $\ge 99.8\%$ CL across $0.2 \le z < 2.6$)**, **exact linear-flux SF+AGN counterfactuals**, and **3-band-calibrated two-regime relativistic Doppler beaming** in one fully reproducible framework.

### 9.2 Exact Scope, Limitations & Weakest Step

- **Exact scope:** Our conclusions apply strictly to **optically selected Type-1 SDSS BOSS/eBOSS quasars in $0.2 \le z < 3.4$ and $-28 \le M_i[z=2] < -22$** ($N = 38{,}403$ primary HETDEX + $N = 15{,}415$ disjoint LoTSS DR2). They do **not** claim to exclude a local low-$z$ ($z < 0.2$) low-luminosity Seyfert/PG-quasar dip (where a lower host-SF floor could open a shallow SF–jet superposition gap as quantified in Section 6), nor dust-reddened / obscured / high-$z$ ($z > 4$) quasar populations selected outside SDSS optical color/variability criteria.
- **Weakest step:** In our Joint 3-Frequency 5 GHz likelihood (`Pillar 3`), individual quasars below the FIRST/VLASS flux limits ($\log_{10} R \lesssim 1.0$) are anchored by forced 144 MHz photometry converted to rest-frame 5 GHz via a population spectral-index prior $p(\alpha)$ calibrated at bright fluxes rather than direct microjansky 5 GHz forced photometry for every radio-quiet quasar; similarly, our beaming calibration assumes single-epoch-averaged power-law cores with an empirical multi-epoch variability floor rather than simultaneous multi-frequency VLBI + sub-mJy 5 GHz imaging.
- **What remains open (`still_open`):** Deep ($\sigma \le 5\,\mu\mathrm{Jy}$) wide-field rest-frame 5 GHz forced photometry (e.g., SKA1-MID / ngVLA / deep uGMRT+MeerKAT+VLA Tier-1 fields) matched to spectroscopic optical/IR quasar surveys (DESI + Euclid/LSST) to measure individual rest-frame 5 GHz fluxes directly down to $\log_{10} R \approx -1$ without 144 MHz $\to$ 5 GHz spectral-index extrapolation, together with sub-arcsecond VLBI/e-MERLIN separation of compact nuclear AGN jets from kpc-scale host star formation at $R \in [0.3, 30]$ and dedicated tests on low-$z$ ($z < 0.2$) and $z > 4$ quasar samples.

### 9.3 Reproducibility & Artifact Manifest

- **Offline single-thread CLI reproduction (~16.3 min, 1 CPU thread, `<1 GB` RAM, bit-for-bit deterministic):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005519/run_all.py
  ```
  *(Supports optional `--data-dir` and `--out-dir` flags for isolated verification.)*
- **Optional full catalog rebuild from VizieR CfA:**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005519/build_catalog.py
  ```
- **Deliverable files in [`submission/PC-005519/`](file://):**
  - Code: [`build_catalog.py`](file://build_catalog.py), [`rl_models.py`](file://rl_models.py), [`run_all.py`](file://run_all.py)
  - Data: [`data/hetdex_quasars.parquet`](file://data/hetdex_quasars.parquet), [`data/val_lotss2_quasars.parquet`](file://data/val_lotss2_quasars.parquet)
  - Outputs: [`outputs/summary.json`](file://outputs/summary.json), [`outputs/pillar2_lotss_15bins.csv`](file://outputs/pillar2_lotss_15bins.csv), [`outputs/pillar3_multifreq_8bins.csv`](file://outputs/pillar3_multifreq_8bins.csv), [`outputs/pillar4_pav_validation.csv`](file://outputs/pillar4_pav_validation.csv), [`outputs/pillar5_sf_agn_physics.csv`](file://outputs/pillar5_sf_agn_physics.csv), [`outputs/fig1_deconvolved_densities.png`](file://outputs/fig1_deconvolved_densities.png), [`outputs/fig2_tail_reproducibility_and_power.png`](file://outputs/fig2_tail_reproducibility_and_power.png), [`outputs/fig3_doppler_beaming_effect.png`](file://outputs/fig3_doppler_beaming_effect.png).

---

## References (All 23 Directly Audited Primary Papers)

1. Arnaudova, M. I., et al. (2024), *Exploring the radio-loudness of SDSS quasars with spectral stacking*, `arXiv:2401.08774`.
2. Arsenov, N., et al. (2025), *Radio-loudness statistics of quasars from Quaia-VLASS*, ApJS 280, 23, `arXiv:2411.19531`.
3. Baloković, M., et al. (2012), *Disclosing the Radio Loudness Distribution Dichotomy in Quasars: An Unbiased Monte Carlo Approach Applied to the SDSS-FIRST Quasar Sample*, ApJ 759, 30, `arXiv:1209.1099`.
4. Cirasuolo, M., et al. (2003a), *The Radio Loud / Radio Quiet dichotomy: news from the 2dF QSO Redshift Survey*, MNRAS 341, 993, `arXiv:astro-ph/0301526`.
5. Cirasuolo, M., et al. (2003b), *Is there a Dichotomy in the Radio Loudness Distribution of Quasars?*, MNRAS 346, 447, `arXiv:astro-ph/0306415`.
6. Gordon, Y. A., et al. (2021), *A Quick Look at the 3 GHz Radio Sky I. Source Statistics from the Very Large Array Sky Survey*, ApJS 255, 30 (`J/ApJS/255/30/comp`), `arXiv:2102.11753`.
7. Gürkan, G., et al. (2019), *LoTSS/HETDEX: Optical quasars I. Low-frequency radio properties of optically selected quasars*, A&A 622, A11 (`J/A+A/622/A11/catalog`), `arXiv:1811.07933`.
8. Helfand, D. J., White, R. L., & Becker, R. H. (2015), *The Last of FIRST: The Final Catalog and Source Identifications*, ApJ 801, 26 (`VIII/92/first14`), `arXiv:1501.01555`.
9. Ivezić, Ž., et al. (2002), *Optical and Radio Properties of Extragalactic Sources Observed by the FIRST and SDSS Surveys*, AJ 124, 2364, `arXiv:astro-ph/0202408`.
10. Jackson, C. L., et al. (2026), *Exploring the quasar disc-wind-jet connection with LoTSS and SDSS*, MNRAS, `arXiv:2510.25833`.
11. Keller, P. M., et al. (2024), *Radio-loud fraction of $z > 6$ quasars*, MNRAS, stae418, `arXiv:2402.08732`.
12. Kellermann, K. I., et al. (2016), *Radio Loud and Radio Quiet Quasars*, ApJ 831, 168, `arXiv:1608.04586`.
13. Kratzer, R. M., & Richards, G. T. (2015), *Mean and Extreme Radio Properties of Quasars and the Origin of Radio Emission*, AJ 149, 61, `arXiv:1405.2344`.
14. Lyke, B. W., et al. (2020), *The Sloan Digital Sky Survey Quasar Catalog: Sixteenth Data Release*, ApJS 250, 8 (`VII/289/dr16q`), `arXiv:2007.09001`.
15. Macfarlane, C., et al. (2021), *The radio loudness of SDSS quasars from the LOFAR Two-metre Sky Survey: ubiquitous jet activity and constraints on star formation*, MNRAS 506, 5888, `arXiv:2107.09141`.
16. Shimwell, T. W., et al. (2019), *The LOFAR Two-metre Sky Survey - II. First data release*, A&A 622, A1, `arXiv:1811.07926`.
17. Shimwell, T. W., et al. (2022), *The LOFAR Two-metre Sky Survey -- V. Second data release*, A&A 659, A1 (`J/A+A/659/A1/catalog`), `arXiv:2202.11733`.
18. White, R. L., et al. (2007), *Signals from the Noise: Image Stacking for Quasars in the FIRST Survey*, ApJ 654, 99, `arXiv:astro-ph/0607335`.
19. White, S. V., et al. (2025), *MIGHTEE: A first look at MIGHTEE quasars*, MNRAS 542, 3636, `arXiv:2507.12046`.
20. Wójtowicz, A., et al. (2026), *Implications of the continuous radio-loudness distribution among AGNs in the local Universe*, A&A 708, A27, `arXiv:2601.15189`.
21. Xiao, H., et al. (2022), *The radio dichotomy of active galactic nuclei*, ApJ 936, 146, `arXiv:2202.07199`.
22. Yue, B.-H., et al. (2024), *A novel Bayesian approach for decomposing the radio emission of quasars: I. Modelling the radio excess in red quasars*, MNRAS, `arXiv:2403.07074`.
23. Yue, B.-H., et al. (2025), *A novel Bayesian approach for decomposing the radio emission of quasars: II. Link between quasar radio emission and black hole mass*, MNRAS, `arXiv:2501.07629`.
