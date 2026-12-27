# PC-004027: Pre-Supernova Outburst Occurrence Fractions by Core-Collapse Subtype and Quantitative Physical Mechanism Budgets

## Executive Summary

We address the two linked questions of **PC-004027** — (1) estimating efficiency-corrected pre-supernova optical precursor occurrence fractions across core-collapse supernova (CCSN) subtypes over explicit pre-explosion time windows, luminosity limits, and outburst durations, and (2) quantitatively testing wave-driven heating, impulsive single-star nuclear-burning eruptions, eruption–CSM shock collisions, and binary compact-object (CO) accretion/inspiral against the observed precursor energy–luminosity–timescale budget — using two independent, reproducible computational pillars:

1. **Pillar 1 — Homogeneous ZTF Pre-Explosion Forced-Photometry Survey & Hierarchical Inference (`317` clean SNe, `147,361` pre-explosion observations):**
   - We unify, deduplicate, and homogeneously calibrate (Planck 2018 cosmology + Schlafly & Finkbeiner 2011 Milky Way extinction, independently validated on 45 overlapping SN–band pairs with Pearson $r = 0.9742$ and post-correction flux ratio $0.965 \pm 0.052$) the raw ZTF pre-explosion forced-photometry light curves of **Strotjohann et al. (2021, VizieR `J/ApJ/907/99`, `arXiv:2010.11196`)** and **Bruch et al. (2023, VizieR `J/ApJ/952/119`, `arXiv:2212.03313`)**, performing the **first systematic precursor search and mock-outburst injection/recovery efficiency inference on Bruch et al.'s `98` normal non-flash SNe II, `14` new flash SNe II (`33` total), and `8` new SNe IIb (`10` total)** alongside `132` SNe IIn, `12` SNe Ibn, `25` SLSNe-II, and `7` Type Ia-CSM controls.
   - Our multi-timescale (`7`, `30`, `90` d; dual half-shifted grids; $\mathrm{SNR} \ge 5.0$, $\ge 2$ nights) detector recovers **19/19 (100%)** of Strotjohann et al. (2021) Table 4 precursors, forensically identifies and excises **two sibling-SN contaminants** (`SN 2018ggu` at $2.95''$ from `SN 2020umi`; `SN 2018big` at $3.73''$ from `SN 2019nvm`) and **one nuclear dual-field artifact** (`SN 2020pnn`), and flags a **previously unreported coherent multi-band pre-explosion bump in Flash SN II `SN 2019mge` (`ZTF19abjioie`)** ($t = -40$ to $-10$ d, $M_r \approx -17.3$ mag, $g - r \approx +1.3$, $\mathrm{SNR}_r = 12.0$, $\mathrm{SNR}_g = 4.8$, with an explicit $0.14''$ nuclear-proximity caveat).
   - **Key Subtype Occurrence Results (30-day top-hat, $g-r = 0$, Jeffreys $\mathrm{Beta}(0.5, 0.5)$ prior with exact singularity-free prior-quantile quadrature and exact continuous LF-weighted efficiency strictly over $M \in [-17.5, M_{\rm lim}]$):**
     - **Final 3 months (`W90`: $[-90, -3]$ d, $M_r \le -14$ mag / $\nu L_{\nu,r} \ge 8.2\times 10^{40}\,\mathrm{erg\,s^{-1}}$):**
       - **SN IIn**: $f_{\rm IIn} = \mathbf{35.5\%}$ ($68\%$ CI: $27.3\text{–}44.8\%$; $k=12$, $N_{\rm eff,LF}=32.60$).
       - **Normal SN II (non-flash)**: $k=0$, **95% UL $< 3.1\%$** (LF-weighted, $N_{\rm eff,LF}=62.07$) / **$< 5.3\%$** (model-independent worst-case boundary, $N_{\rm eff,bnd}=35.60$).
       - **Flash SN II**: $k=0$, **95% UL $< 7.3\%$** (LF-weighted, $N_{\rm eff,LF}=25.41$) / **$< 10.1\%$** (boundary, $N_{\rm eff,bnd}=17.93$).
       - **SN IIb**: $k=0$, **95% UL $< 21.7\%$** (LF-weighted) / **$< 26.7\%$** (boundary).
       - **SN Ibn**: $k=0$ at $M_r \le -14$, **95% UL $< 42.1\%$** (LF-weighted); $k=1$ (`SN 2019uo` at $M_r = -12.93$) in `W365` at $M_r \le -12$ yields $f_{\rm Ibn} = 73.6\%$ ($68\%$ CI: $33.1\text{–}97.1\%$).
     - **Final year (`W365`: $[-365, -3]$ d, $M_r \le -14$ mag):**
       - **SN IIn**: $f_{\rm IIn} = \mathbf{32.4\%}$ ($68\%$ CI: $26.2\text{–}39.0\%$) from the exact **2D $(M, t)$ time-accelerating inhomogeneous Poisson MCMC**, and $46.1\%$ ($68\%$ CI: $35.6\text{–}57.7\%$) under 1D uniform-time continuous LF-weighted injection (the difference reflects strong pre-explosion time clustering).
       - **Normal SN II (non-flash)**: **95% UL $< 4.2\%$** (LF-weighted) / **$< 7.6\%$** (boundary); even down to $M_r \le -13$ ($\tau = 90$ d), **$< 4.6\%$** (LF-weighted) / **$< 12.8\%$** (boundary).
       - **Flash SN II**: **95% UL $< 11.8\%$** (LF-weighted) / **$< 17.4\%$** (boundary); **$< 12.3\%$** (LF-weighted) at $M_r \le -13, \tau = 90$ d.
       - **Subtype Contrasts (`W365`, $M_r \le -14$):** Type IIn SNe have decisive Bayesian evidence for a higher luminous precursor fraction than both Normal non-flash SNe II ($\ln B_{10} = +11.40$, $P(f_{\rm IIn} > f_{\rm II,nonflash}) > 0.99999$, 95% lower bound on ratio $> 10.2\times$) and Flash SNe II ($\ln B_{10} = +4.71$, $P(f_{\rm IIn} > f_{\rm II,flash}) = 0.99969$, ratio $> 3.7\times$). Even if **every unvetted B23 candidate** (`SN 2019mge`, `SN 2019ewb`, `SN 2020ykb`) were astrophysical, $f_{\rm IIn}$ still exceeds $f_{\rm II,nonflash}$ ($4.8\%$) and $f_{\rm II,flash}$ ($7.3\%$) by $\sim 6\text{–}10\times$.
     - **Continuous 2D $(M, t)$ Type IIn Evolution (`emcee` with exact analytical cell integrals & unclipped `W730` slice efficiencies; converged across 1000/2000/4000 steps):**
       - Luminosity-function slope $\alpha = \mathbf{0.317^{+0.079}_{-0.079}}$ ($dN/dL \propto L^{-1.79 \pm 0.20}$, $P(\alpha > 0) = 1.0000$).
       - Pre-explosion acceleration index $\gamma = \mathbf{0.839^{+0.161}_{-0.167}}$ ($95\%$ CI: $[0.510, 1.157]$, **$P(\gamma > 0) = 1.0000$**), implying the Type IIn precursor rate density at $-30$ d is **$6.9\times$ higher** ($68\%$ CI: $4.7\text{–}10.0\times$) than at $-300$ d.
       - Cross-checks cleanly against **Reguitti et al. (2024, `arXiv:2403.10398`)** ($7/24 = 29.2\%$ raw in $z < 0.015$ SNe IIn, control-time $t_d/t_c = 0.15\text{–}0.30$): our nearby ZTF $z < 0.025$ subset shows $3/10 = 30\%$ raw at $M \le -12.8$, while our full flux-limited ZTF sample ($z_{\rm med}=0.075$) yields $f_{\rm IIn}(\text{W365}, M \le -14) = 32.4\%$ ($68\%$ CI: $26.2\text{–}39.0\%$) and $f_{\rm IIn}(\text{W730}, M \le -13) = 64.7\%$ ($68\%$ CI: $54.1\text{–}74.9\%$, 2D Poisson), with an explicit Malmquist/luminosity caveat documented via our volume-matched subsample check.

2. **Pillar 2 — Quantitative First-Principles Physical Energy–Luminosity–Timescale Budget (`33` audited confirmed precursors + `3` deep non-detection anchors):**
   - **M1 (Wave-Driven Heating; Wu & Fuller 2021 `2011.05453`, 2022 `2205.03319`; Leung et al. 2021 `2110.01565`)**: Fails strictly on **33/33 (100%)** confirmed detected precursors across every tested bolometric correction ($\mathrm{BC} \in [1.0, 3.0]$) and radiative efficiency ($\epsilon_{\rm wave} \in [0.1, 0.5]$), even when evaluating multi-episode events (e.g., `SN 2019mom`) conservatively against the brightest episode's onset time ($t_{\rm peak,onset} = 6.5$ d $\le 45$ d shell-merger cap). At baseline ($\mathrm{BC}=1.5$ for single-band optical data, $\epsilon_{\rm wave}=0.2$), wave heating falls short by a median factor of **$47.7\times$ in radiated energy** (IQR $5.0\text{–}225\times$) and **$24.0\times$ in peak luminosity** (IQR $15.6\text{–}77.1\times$). Even for the faintest confirmed normal/flash SN II precursor (`SN 2020tlf`, $L_{\rm bol} = 10^{40}\,\mathrm{erg\,s^{-1}}$, $E_{\rm rad} = 10^{47}\,\mathrm{erg}$; Jacobson-Galán et al. 2022 `2109.12136`), wave heating falls short by $2.5\times$ in luminosity and $5.0\times$ in radiated energy — restricting wave heating to sub-luminous ($M \gtrsim -11$) envelope inflation or to acting as the *trigger* for binary mass transfer.
   - **M2 (Pure Single-Star Impulsive Eruption / Steady Wind; Matsumoto & Metzger 2022 `2206.08377`; Tsuna et al. 2024 `2401.02389` Eq. 5; Zha & Lin 2026 `2601.09063`)**: Viable for **9/33 (27.3%)** precursors — exclusively moderate-luminosity ($M \sim -11.5$ to $-14.0$, $\Delta t \le 250$ d) H-rich events (`SN 2020tlf`, `SN 2020pvb`, `SN 2018eru`, `SN 2019bxq`, `SN 2019fmb`, `SN 2020edh`, `SN 2013gc`, `SN 2016aiy`, `SN 2016cvk`), requiring near-complete RSG envelope unbinding ($f_{\rm dep} = E_{\rm dep}/E_{\rm bind} \sim 2\text{–}5$; Zha & Lin 2026) and failing on **0/7 (0%)** stripped-envelope (`Ibn`, `Ibn/IIn`, `Ic-bl`) precursors because adiabatic cooling in compact stars caps pure-eruption durations at $\lesssim 5$ d.
   - **M3 (Eruption–CSM Shock Interaction; Inoue & Maeda 2026 `2612.27554`; Matsumoto & Metzger 2022 `2206.08377`)**: Viable for **27/33 (81.8%)** precursors — including compact Wolf–Rayet ($M_{\rm ZAMS}\gtrsim 25\,M_\odot$, $v_{\rm ej}\gtrsim 1000\,\mathrm{km\,s^{-1}}$) Type Ibn outbursts (`SN 2006jc`, `SN 2019uo`, `SN 2021foa`, `SN 2025kzr`) and months-long luminous IIn outbursts — **provided** an inner trigger supplies $E_{\rm kin} = E_{\rm bol}/\epsilon_{\rm sh} \sim 10^{48}\text{–}5\times 10^{49}\,\mathrm{erg}$ (well above wave heating). Crucially, single-shell shock collision **fails on 6/33 events**: the five multi-year ($\Delta t \approx 970\text{–}4380$ d) sustained/rising precursors (`SN 2011fh`, `SN 2023fyq`, `SN 2023zkd`, `SN 2023vbg`, and broad-lined Type Ic `SN 2026gzf`) and the hyper-energetic Ibn/IIn `SN 2022pda` ($E_{\rm ej} \approx 1.5\times 10^{50}\,\mathrm{erg}$).
   - **M4 (Binary Compact-Object Super-Eddington Accretion & Inspiral; Tsuna et al. 2024 `2401.02389`, 2026 `2607.20599`)**: Directly evaluating Tsuna et al. (2024) Eqs. (7)–(18) demonstrates **$9\text{–}221\times$ gravitational energy amplification** of modest ($10^{46}\text{–}10^{47}\,\mathrm{erg}$) wave-level stellar ejections by a $10\,M_\odot$ BH (or $9\times$ for a $1.4\,M_\odot$ NS around an RSG, while a $1.4\,M_\odot$ NS around a $v_{\rm esc}\approx 1130\,\mathrm{km\,s^{-1}}$ compact WR star fails the $r_{\rm disk} > r_{\rm in}$ criterion!). Together with dynamical mass-transfer inspiral (Tsuna et al. 2026), M4 spans **33/33 (100%)** at $\mathrm{BC}=1.5$ ($91\text{–}97\%$ at $\mathrm{BC}=2\text{–}3$).
   - **Pillar 1 $\leftrightarrow$ Pillar 2 Volumetric Rate Consistency Test**: Weighting our Pillar 1 occurrence rates by local CCSN subtype fractions ($\sim 6\%$ IIn, $\sim 1\%$ Ibn, $\sim 45\%$ non-flash II, $\sim 25\%$ flash II) yields a volumetric bright-precursor rate ($M_r \le -14$, final year) from SNe IIn of **$1.94\%$** ($68\%$ CI: $1.57\text{–}2.34\%$, 2D Poisson; $2.76\%$ [$2.14\text{–}3.46\%$] 1D W365; $0.69\%$ [$0.25\text{–}1.45\%$] volume-matched nearby), with non-flash SNe II contributing $< 1.91\%$ (95% UL LF-weighted; $< 3.41\%$ boundary) and Ibn $< 0.39\%$. Thus **$\sim 1\text{–}3\%$ of all CCSNe** exhibit bright ($M_r \le -14$) final-year precursors — matching the predicted **$\sim 1\text{–}10\%$ close-binary compact-object companion fraction** (Tsuna et al. 2024 Sec. V.1) and the massive WR/LBV tail, while ruling out bright outbursts in the bulk of normal RSGs.

---

## 1. Data Construction, Cross-Calibration, and Forensic Audit

### 1.1 Unified ZTF Pre-Explosion Forced-Photometry Sample

We combine two public ZTF forced-photometry catalogs retrieved from the VizieR CfA mirror (`vizier.cfa.harvard.edu`):

1. **Strotjohann et al. (2021, `J/ApJ/907/99`, `arXiv:2010.11196`; S21)**: 227 interacting/flash-ionized SNe discovered Jan 2018 – Jun 2020. After removing 18 objects with unconfirmed classifications/redshifts (`SpT == '-'`), 13 without pre-explosion data passing S21 quality cuts (`chi2 < 1.4`, `chi2* < 1.4`, $\ge 20$ pre-explosion points per reference image), and 1 background AGN (`SN 2019meh`, separation $0.04''$), 195 SNe retain `69,809` clean pre-explosion observations (`dt < -1 d`) in ZTF $g, r, i$.
2. **Bruch et al. (2023, `J/ApJ/952/119`, `arXiv:2212.03313`; B23)**: 148 "Real Infant" H-rich CCSNe (127 normal SNe II, 10 SNe IIb, 11 SNe IIn) with `93,119` pre-explosion ZTF $g, r$ forced-photometry measurements extending back to $-972.5$ d (median earliest epoch $-512$ d, median 457.5 pre-explosion points per SN). Bruch et al. used pre-explosion forced photometry strictly to constrain the last non-detection within $<2.5$ d of explosion and **never searched these light curves for precursors**.

Cross-matching by normalized ZTF identifier reveals **24 overlapping SNe** between S21 and B23. We deduplicate and reconcile classifications cleanly (preferring S21 IPAC-cut light curves on overlap SNe):
- `SN 2019smj` (`ZTF19aceqlxc`): S21 spectroscopic `Ia-CSM` overrides B23 `SN IIn`.
- `SN 2018leh` (`ZTF18adbmrug`): B23 reclassified to `Flash SN II` (developed broad P-Cygni) from S21 `IIn`.
- `SN 2018dfi`, `SN 2019ehk`: B23 spectroscopic `Flash SN IIb` overrides generic S21 `flash`.
- `SN 2019twk` (`ZTF19aclobbu`): retained in `II_flash` (S21) with reconciliation note.

### 1.2 Independent Verification of Milky Way Extinction & Cosmological Unification

Epoch-by-epoch comparison of the 24 overlapping SNe (45 SN–band pairs with $\ge 20$ matched JD epochs) uncovered a critical calibration difference between the two VizieR tables:
- S21 `table2` fluxes (in maggies, $m_{\rm AB} = -2.5\log_{10} F$) are **already corrected for Milky Way extinction** (Schlafly & Finkbeiner 2011 + Cardelli et al. 1989), baseline-subtracted, and error-rescaled per reference image.
- B23 `table1` fluxes are **uncorrected for Milky Way extinction** (and its `omag - MAG` difference equals the exact Planck 2013 distance modulus $\mu_{\rm P13}(z)$ with `dm_g - dm_r = 0.00000 ± 0.00003` mag).

We retrieved Schlafly & Finkbeiner (2011) $E(B-V)$ from the IRSA Dust API for all 148 B23 SNe ([b23_ebv_sf11.csv](file://data/b23_ebv_sf11.csv); 0 nulls, median $0.0325$, max $0.4629$ mag) and applied $10^{+0.4 R_\lambda E(B-V)}$ ($R_g = 3.793$, $R_r = 2.585$). Across the 45 overlapping SN–band pairs ([calibration_validation.json](file://results/calibration_validation.json)):
- Observed S21/B23 flux-fluctuation ratios correlate with predicted MW extinction factors at **Pearson $r = 0.9742$** (e.g., `SN 2020cnv` with $E(B-V)=0.268$: observed ratio $2.265$ vs predicted $2.552$ in $g$, $1.816$ vs $1.894$ in $r$).
- Post-correction median ratio `S21 / B23_extcorr` = **$0.9653 \pm 0.0517$** (MAD), with median epoch-to-epoch correlation $r = 0.9507$.

All B23-only light curves then undergo identical preprocessing: dropping early commissioning $g$-band images (`JD < 2458230`, S21 step 5), dropping error outliers (`e_Flux >= 7x median`, S21 step 7), Strotjohann+21 iterative-median baseline removal (30% core nights), MAD empirical error rescaling ($\mathrm{scale} \ge 1.0$), adding the median S21 reference-image noise floor ($\sigma_{\rm sys} = 1.5\times 10^{-10}\times 10^{0.4 A_\lambda}$ maggies), and placing all 317 usable SNe on **Planck 2018 cosmology** ($H_0 = 67.4$, $\Omega_m = 0.315$; Planck 2013 checked in sensitivity). Across `134,831` quiescent pre-explosion points, the standardized residuals have **$\mathrm{std} = 1.011$** and $q_{99.9} = 3.30$, confirming well-calibrated errors.

| Subtype | Clean Usable $N_{\rm SN}$ | S21 / B23 Split | Median $z$ (IQR) | Median $N_{\rm obs,pre}$ | Median Earliest Epoch (d) |
|---|---:|---:|---:|---:|---:|
| **SN IIn** | 132 | 130 / 2 | 0.075 (0.043–0.115) | 220 | $-464$ |
| **Normal SN II (non-flash)** | 98 | 0 / 98 | 0.037 (0.026–0.050) | 429 | $-543$ |
| **Flash SN II** | 33 | 19 / 14 | 0.033 (0.021–0.050) | 384 | $-494$ |
| **SLSN-II** | 25 | 25 / 0 | 0.222 (0.187–0.285) | 183 | $-411$ |
| **SN Ibn** | 12 | 12 / 0 | 0.053 (0.040–0.060) | 252 | $-406$ |
| **SN IIb** | 10 | 2 / 8 | 0.033 (0.027–0.038) | 337 | $-312$ |
| **Type Ia-CSM (control)** | 7 | 7 / 0 | 0.060 (0.059–0.117) | 353 | $-376$ |
| **Total (CCSNe + Ia-CSM)** | **317 (310 + 7)** | **195 / 122** | — | **147,361 obs** | — |

### 1.3 Forensic Audit of Bruch+23 Pre-Explosion Excursions & Unreported Candidate `SN 2019mge`

Running our blind multi-timescale detector (`7`, `30`, `90` d, dual half-shifted grids, $\mathrm{SNR} \ge 5.0$, $\ge 2$ nights) across all 148 B23 SNe recovered the known IIn precursor **`SN 2020dcs`** ($\mathrm{SNR}_r = 10.4$, $M_r = -14.8$ at $-19$ d) and audited every significant excursion:

1. **Confirmed Sibling-SN Contaminants (Excised):**
   - **`SN 2020umi` (`ZTF20acfkzcg`, non-flash SN II)**: An 80-day flat-plateau $r$-band detection at $-755$ to $-670$ d ($\mathrm{SNR}=10.9$, $M_r\approx -14.2$) is confirmed via NED to be PSF-wing leakage from **sibling Type IIP `SN 2018ggu`** in CGCG 235-031 at $2.95''$ separation (Sep–Dec 2018). We mask $[-775, -655]$ d, preserving the remaining 650 d of clean photometry.
   - **`SN 2019nvm` (`ZTF19abqhobb`, flash SN II)**: A $-400$ d excursion in raw B23 forced photometry is PSF leakage from **sibling Type Ia `SN 2018big`** in UGC 10858 at $3.73''$ separation; S21's PSF-$\chi^2 < 1.4$ cut removes it cleanly (`max SNR = 2.26`).
2. **Confirmed Nuclear/Dual-Field Artifact (Excised):**
   - **`SN 2020pnn` (`ZTF20abmihnc`, non-flash SN II)**: Separation $1.53''$ from `WISEA J180404.65+220214.4`, extreme error rescaling (`scale = 3.05`), same-night scatter $4.7\sigma$ (max $32.4\sigma$), and 5 negative vs 2 positive $\ge 5\sigma$ bins. Excluded from the clean sample (leaving 98 non-flash SNe II).
3. **Newly Flagged High-Significance Multi-Band Precursor Candidate — `SN 2019mge` (`ZTF19abjioie`, Flash SN II, $z = 0.087$):**
   - Following $>500$ d of flat zero-flux baseline ($\mathrm{scale}_r=1.21$, $\mathrm{scale}_g=1.02$, zero negative $\ge 3.5\sigma$ bins), `SN 2019mge` rises smoothly from $t = -40$ d to a peak at $t = -21.6$ d ($M_r = -17.3$ mag, $\mathrm{SNR}_r = 12.0$ in 30 d / $11.2$ in 7 d bins; simultaneously detected in $g$ at $M_g \approx -16.0$ mag, $\mathrm{SNR}_g = 4.8$, red color $g - r \approx +1.3$ mag), declines back near zero at $t = -5$ d, and then rises steeply to $M_r \approx -19.1$ mag ($g - r \approx -0.2$) with narrow flash-ionization features persisting to $+11.4$ d (Bruch et al. 2023 Table 2). See [fig2_iin_2d_evolution_and_sn2019mge.png](file://figures/fig2_iin_2d_evolution_and_sn2019mge.png).
   - **Explicit Nuclear Caveat:** `SN 2019mge` lies $0.14''$ from the nucleus of `WISEA J171648.73+390852.9`. While 500 d of quiescent baseline disfavors stochastic AGN noise and the light curve strongly resembles an SN 2009ip-like / interacting flash-II precursor, lacking IPAC difference-image cutouts we treat `SN 2019mge` as a **flagged candidate** excluded from our strict vetted baseline and explicitly toggled in sensitivity tests.
4. **Additional Unvetted Marginal Excursions (Sensitivity-Tested):**
   - `SN 2019ewb` (non-flash SN II, B23): choppy multi-night bump at $-387$ to $-343$ d (Apr–May 2018 early ZTF, $\mathrm{SNR}_r=7.6$, $\mathrm{SNR}_g=4.6$).
   - `SN 2020ykb` (non-flash SN II, B23): marginal $g$-only $\mathrm{SNR}=5.12$ at $-6.1$ d near EED.
   - `SN 2020ult` (non-flash SN II, B23): marginal $r$-only $\mathrm{SNR}=6.28$ at $-730$ d (outside `W365`, in `W730`).
   - `SN 2020cxu` (SN IIn, S21): unvetted dual-band excursion ($\mathrm{SNR}_r = 5.55$, $\mathrm{SNR}_g = 4.77$ at $-40$ d, $M_r = -15.0$) captured by our half-shifted 30 d bin.

---

## 2. Pillar 1: Detection-Efficiency-Corrected Hierarchical Precursor Occurrence Fractions

### 2.1 Methodology & Exact Singularity-Free Statistical Inference

1. **Detector & Negative-Flux False-Alarm Calibration**: On every SN within window $[t_{\rm lo}, t_{\rm hi}]$, we evaluate inverse-variance-weighted bins of width $b \in \{7, 30, 90\}$ d on both nominal and $+b/2$ shifted grids across all bands, requiring $\ge 2$ observations spanning $\ge 2$ distinct nights and $\mathrm{SNR}_b = \bar{f}_b / \sqrt{\sigma_{\text{stat},b}^2 + \sigma_{\text{sys},b}^2} \ge 5.0$. Running the identical detector on sign-flipped fluxes (`-flux_mgy`) yields empirical false-alarm rates of $p_{\rm FA} = 0.0069$ (`2/291`) in `W90`, $0.0284$ (`9/317`) in `W365`, and $0.0410$ (`13/317`) in `W730`. On real data, our detector recovers **19/19 (100%)** of Strotjohann et al. (2021) Table 4 precursors ([detected_precursors_audit.csv](file://results/detected_precursors_audit.csv)).
2. **Vectorized Per-SN Mock-Outburst Injection/Recovery**: For each SN $i$ and each cell of `(window, M_peak, tau_dur)`, we inject $N_{\rm inj} = 200$ (converged against $50, 100, 500$) synthetic outbursts at random peak times $t_{\rm pk} \sim \mathrm{Uniform}(t_{\rm lo}, t_{\rm hi})$ directly onto SN $i$'s exact observation timestamps, bands, rescaled statistical errors, and correlated per-reference-image systematic offsets, computing exact recovery efficiency $\epsilon_i(W, M, \tau) \in [0, 1]$ via sparse matrix multiplication (`flux_sim @ W_snr_T`).
3. **Exact Continuous LF-Weighted Cumulative Efficiency & Singularity-Free Quadrature**:
   - Mixing luminous detections ($M = -17$) with efficiencies evaluated at the faint boundary ($M_{\rm lim} = -14$) biases inferred rates upward because distant SNe have $\epsilon_i(-14) = 0$ yet $\epsilon_i(-17) \approx 0.85$. Likewise, equal-width discrete sums centered on integer magnitudes over-weight the faintest endpoint half-bin $[M_{\rm lim}, M_{\rm lim}+0.5]$ when detections are cut strictly at $M \le M_{\rm lim}$. We eliminate both biases by computing:
     1. **Differential 1-mag bin rates** ($M \in [M_0 - 0.5, M_0 + 0.5]$),
     2. **Continuous LF-weighted cumulative efficiencies** strictly over $M \in [-17.5, M_{\rm lim}]$,
        $$\bar{\epsilon}_i(\le M_{\rm lim}) = \frac{\int_{-17.5}^{M_{\rm lim}} 10^{\alpha_{\rm LF} M}\,\epsilon_i(M)\,dM}{\int_{-17.5}^{M_{\rm lim}} 10^{\alpha_{\rm LF} M}\,dM},$$
        evaluated via 200-node composite midpoint quadrature and piecewise-linear interpolation of $\epsilon_i(M)$ across the simulated grid using our data-driven IIn slope $\alpha_{\rm LF} = 0.317$ (testing $\alpha_{\rm LF} \in \{0.0, 0.24, 0.317, 0.41\}$), and
     3. **Model-independent worst-case boundary 95% upper limits** evaluated strictly at $\epsilon_i(M_{\rm lim})$ for zero-detection subtypes (valid for *any* precursor luminosity function with $M \le M_{\rm lim}$).
   - For the exact hierarchical likelihood $P(y_i=1 \mid f_c) = f_c \epsilon_i + (1 - f_c) p_{\rm FA}$ under $\mathrm{Beta}(a, b)$ prior, we evaluate on $N_{\rm grid} = 1000$ exact **prior quantile nodes** $f_k = F_{\mathrm{Beta}(a,b)}^{-1}\!\big(\frac{k+0.5}{N_{\rm grid}}\big)$ (each carrying equal prior weight $1/N_{\rm grid}$), eliminating the $f^{-0.5}$ and $(1-f)^{-0.5}$ endpoint singularities of Jeffreys $\mathrm{Beta}(0.5, 0.5)$ and verified via built-in self-test against analytical `scipy.stats.beta` to $< 2\times 10^{-3}$.

### 2.2 Differential & Cumulative Precursor Occurrence Fractions by CCSN Subtype

**Table 1: Type IIn Differential 1-Mag Bin Occurrence Fractions ($\tau = 30$ d, top-hat, $g-r = 0$).**

| Window | $M_r$ Bin (mag) | $k_{\rm det}$ | $N_{\rm eff}$ | $f_{\rm IIn}$ Median | 68% CI |
|---|---|---:|---:|---:|---:|
| `W90` ($[-90, -3]$ d) | $[-17.5, -16.5]$ | 2 | 69.48 | **3.1%** | 1.5–5.7% |
| `W90` | $[-16.5, -15.5]$ | 1 | 49.40 | **2.4%** | 0.9–5.2% |
| `W90` | $[-15.5, -14.5]$ | 7 | 30.88 | **22.2%** | 15.4–30.2% |
| `W90` | $[-14.5, -13.5]$ | 3 | 13.43 | **23.5%** | 13.3–36.9% |
| `W90` | $[-13.5, -12.5]$ | 1 | 4.33 | **23.2%** | 8.7–45.4% |
| `W365` ($[-365, -3]$ d) | $[-17.5, -16.5]$ | 2 | 64.26 | **3.4%** | 1.6–6.2% |
| `W365` | $[-16.5, -15.5]$ | 1 | 43.00 | **2.8%** | 1.0–6.0% |
| `W365` | $[-15.5, -14.5]$ | 8 | 24.98 | **31.5%** | 22.4–42.1% |
| `W365` | $[-14.5, -13.5]$ | 3 | 10.53 | **31.8%** | 17.8–50.6% |
| `W365` | $[-13.5, -12.5]$ | 2 | 3.19 | **58.8%** | 30.6–88.6% |

**Table 2: Cumulative Efficiency-Corrected Occurrence Fractions Across All Subtypes ($\tau = 30$ d, top-hat, $g-r = 0$, Jeffreys prior).** Full grid over $\tau \in \{10, 30, 90\}$ d and $M_r \in [-17, -12]$ in [subtype_occurrence_fractions.csv](file://results/subtype_occurrence_fractions.csv).

| Window | $M_r$ Limit | Subtype | $N_{\rm SN}$ | $k_{\rm det}$ | $N_{\rm eff,LF}$ | $N_{\rm eff,bnd}$ | $f_{\rm occ}$ Median (68% CI) | 95% UL (LF-wtd) | 95% UL (Boundary) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`W90`** ($[-90, -3]$ d) | $\le -14$ | **SN IIn** | 132 | 12 | 32.60 | 13.43 | **35.5% (27.3–44.8%)** | — | — |
| `W90` | $\le -14$ | **Normal SN II (non-flash)** | 98 | 0 | 62.07 | 35.60 | 0.4% (0.03–1.6%) | **< 3.1%** | **< 5.3%** |
| `W90` | $\le -14$ | **Flash SN II** | 33 | 0 | 25.41 | 17.93 | 0.9% (0.08–3.8%) | **< 7.3%** | **< 10.1%** |
| `W90` | $\le -14$ | **SN IIb** | 10 | 0 | 7.84 | 6.16 | 2.8% (0.25–11.8%) | **< 21.7%** | **< 26.7%** |
| `W90` | $\le -14$ | **SN Ibn** | 12 | 0 | 4.00 | 1.46 | 5.7% (0.5–23.4%) | **< 42.1%** | **< 75.5%** |
| `W90` | $\le -14$ | **SLSN-II / Ia-CSM** | 25 / 7 | 0 / 0 | 0.14 / 0.46 | 0.0 / 0.0 | unconstrained | < 99% | < 99% |
| **`W365`** ($[-365, -3]$ d) | $\le -14$ | **SN IIn** (1D uniform-t) | 132 | 13 | 27.61 | 10.53 | **46.1% (35.6–57.7%)** | — | — |
| `W365` | $\le -14$ | **SN IIn** (2D Poisson, pref.) | 132 | 18 (fit) | 2D map | — | **32.4% (26.2–39.0%)** | — | — |
| `W365` | $\le -14$ | **Normal SN II (non-flash)** | 98 | 0 | 44.74 | 24.90 | 0.5% (0.04–2.2%) | **< 4.2%** | **< 7.6%** |
| `W365` | $\le -14$ | **Flash SN II** | 33 | 0 | 15.70 | 10.47 | 1.5% (0.13–6.2%) | **< 11.8%** | **< 17.4%** |
| `W365` | $\le -14$ | **SN IIb** | 10 | 0 | 4.39 | 2.99 | 5.3% (0.5–22.2%) | **< 40.9%** | **< 59.7%** |
| `W365` | $\le -14$ | **SN Ibn** | 12 | 0 | 4.69 | 1.55 | 5.0% (0.4–21.0%) | **< 38.8%** | **< 88.1%** |
| **`W365`** ($\tau=90$ d) | $\le -13$ | **Normal SN II (non-flash)** | 98 | 0 | 41.31 | 14.42 | 0.6% (0.05–2.4%) | **< 4.6%** | **< 12.8%** |
| `W365` ($\tau=90$ d) | $\le -13$ | **Flash SN II** | 33 | 0 | 15.01 | 8.09 | 1.5% (0.13–6.5%) | **< 12.3%** | **< 22.2%** |
| `W365` ($\tau=30$ d) | $\le -12$ | **SN Ibn** (`SN 2019uo`) | 12 | 1 | 1.48 | 0.01 | **73.6% (33.1–97.1%)** | — | — |
| **`W365_90`** ($[-365,-90]$ d) | $\le -14$ | **SN IIn** (early window) | 132 | 3 | 26.07 | 10.02 | **12.0% (6.6–19.6%)** | — | — |

**Duration scaling (`W365`, $M_r \le -14$):** Shorter bursts ($\tau = 10$ d) have lower cadence efficiency ($N_{\rm eff,LF} = 31.99$ for non-flash SN II, yielding 95% UL $< 6.0\%$ LF / $< 13.7\%$ boundary; $11.75$ for Flash SN II, $< 15.9\%$ LF), while long 90-day plateaus achieve much tighter limits (`Normal SN II` $< 3.2\%$ LF / $< 4.8\%$ boundary; `Flash SN II` $< 9.2\%$ LF / $< 13.0\%$ boundary; `SN Ibn` $< 26.3\%$ LF / $< 54.0\%$ boundary; `SN IIb` $< 28.7\%$ LF / $< 37.0\%$ boundary). See [fig1_subtype_occurrence_fractions.png](file://figures/fig1_subtype_occurrence_fractions.png).

### 2.3 Pairwise Subtype Contrasts & Continuous 2D $(M, t)$ Rate Evolution

- **Subtype Contrasts** ([subtype_contrasts.csv](file://results/subtype_contrasts.csv), $\tau=30$ d, $M_r \le -14$):
  - **`IIn` vs `Normal SN II (non-flash)`**: `W90`: $\ln B_{10} = +11.46$, $P(f_{\rm IIn} > f_{\rm II,nf}) > 0.99999$, 95% lower bound on ratio $> 10.9\times$; `W365`: $\ln B_{10} = +11.40$, $P > 0.99999$, ratio $> 10.2\times$.
  - **`IIn` vs `Flash SN II`**: `W90`: $\ln B_{10} = +5.63$, $P = 0.99991$, ratio $> 4.6\times$; `W365`: $\ln B_{10} = +4.71$, $P = 0.99969$, ratio $> 3.7\times$.
  - **`IIn` vs `SN IIb`**: `W90`: $\ln B_{10} = +1.40$, $P = 0.9857$, ratio $> 1.5\times$; `W365`: $\ln B_{10} = +0.90$, $P = 0.9569$ (95% lower bound $> 1.06\times$).
  - **`IIn` vs `SN Ibn`**: `W365`: $\ln B_{10} = +0.99$, $P = 0.9622$ (small $N=12$ Ibn sample cannot yet exclude a comparable or modestly lower bright-precursor rate).
- **Continuous 2D $(M, t)$ Inhomogeneous Poisson MCMC for Type IIn SNe** (`d^2 N / (dM dt) = R_0 10^{\alpha(M+14)} (|t|/90\,\mathrm{d})^{-\gamma}` fitted to all 18 confirmed ZTF IIn precursors in $[-730, -3]$ d using exact analytical cell integrals $\int_{M_m-0.5}^{M_m+0.5} 10^{\alpha(M+14)} dM \times \int_{t_j}^{t_{j+1}} (t/90)^{-\gamma} dt$ over the unclipped `W730` $5\times 5$ efficiency map `n_eff_2d` with deterministic `emcee` seeding):
  - **Luminosity slope**: $\alpha = 0.317^{+0.079}_{-0.079}$ ($95\%$ CI $[0.160, 0.475]$, $P(\alpha > 0) = 1.0000$), corresponding to a power-law luminosity function $dN/dL \propto L^{-(1 + 2.5\alpha)} = L^{-1.79 \pm 0.20}$.
  - **Pre-explosion acceleration index**: $\gamma = 0.839^{+0.161}_{-0.167}$ ($95\%$ CI $[0.510, 1.157]$, **$P(\gamma > 0) = 1.0000$**). The instantaneous Type IIn precursor rate at $-30$ d is **$6.9\times$ higher** ($68\%$ CI: $4.7\text{–}10.0\times$; $95\%$ CI: $3.2\text{–}14.4\times$) than at $-300$ d — directly explaining why `W90` ($35.5\%$) contains 12 of the 13 `W365` $M_r \le -14$ detections while `W365_90` yields only $12.0\%$.
  - **Integrated Poisson Occurrence Fractions** ($f = 1 - e^{-\mathbb{E}[N]}$):
    - `W90`, $M_r \le -14$: $f_{\rm IIn} = 21.4\%$ ($68\%$ CI: $16.4\text{–}27.2\%$).
    - `W365`, $M_r \le -14$: $f_{\rm IIn} = \mathbf{32.4\%}$ ($68\%$ CI: $26.2\text{–}39.0\%$; $\mathbb{E}[N] = 0.39^{+0.10}_{-0.09}$).
    - `W365`, $M_r \le -13$: $f_{\rm IIn} = \mathbf{57.1\%}$ ($68\%$ CI: $47.2\text{–}67.0\%$; $\mathbb{E}[N] = 0.85^{+0.26}_{-0.21}$).
    - `W730`, $M_r \le -13$: $f_{\rm IIn} = \mathbf{64.7\%}$ ($68\%$ CI: $54.1\text{–}74.9\%$).
  - **Cross-Check vs Prior Surveys**:
    - **Strotjohann et al. (2021, `2010.11196`)**: Measured *duty cycle* (fraction of 7-day bins active: $26\%$ [12–49%] at $M_r \le -13$ in the final 90 d, $5\%$ earlier; factor $\sim 6\times$ acceleration). Our event-level hierarchical inference translates the same underlying photometry into exact per-SN occurrence fractions and quantifies the continuous acceleration index $\gamma = 0.84 \pm 0.16$ (factor $6.9\times$ between $-300$ d and $-30$ d, matching Strotjohann+21's $\sim 6\times$ acceleration closely).
    - **Reguitti et al. (2024, `2403.10398`)**: Found $7/24 = 29.2\%$ raw precursors in $z < 0.015$ SNe IIn over multi-year archives ($t_d/t_c = 0.15\text{–}0.30$ control-time ratio) and argued that observational gaps make 29% a lower bound. In exact agreement, our ZTF $z < 0.025$ subset shows $3/10 = 30.0\%$ raw at $M \le -12.8$ (`SN 2019bxq`, `SN 2019fmb`, `SN 2020dcs`), and our efficiency-corrected 2D Poisson fraction reaches $32.4\%$ ($M \le -14$, 1 yr) to $57\text{–}65\%$ ($M \le -13$, 1–2 yr).
    - **Ofek et al. (2014, `1401.5468`)**: Reported $> 50\%$ of SNe IIn having $M \le -14$ precursors within 1/3 yr (99% CL, 16 PTF SNe). Our 132-SN ZTF analysis refines this to $21\text{–}36\%$ in the final 3 months and $32\text{–}46\%$ in the final year, while identifying a Malmquist luminosity selection effect in our volume-matched subsample ($\epsilon(-14) \ge 0.25$, $N=16$, $z \lesssim 0.028$: $f_{\rm IIn} = 11.6\%$ [4.2–24.2%], consistent with Strotjohann+21 Table 5 showing luminous $M_{\rm SN} < -18.5$ SNe IIn produce brighter precursors than faint SNe IIn).

### 2.4 Convergence & Systematic Sensitivity Tables (One Step Beyond Relied-Upon Resolution)

All numerical discretizations were tested at least one full step beyond our baseline (`N_inj=200 -> 500`; `n_grid=1000 -> 2000`; `MCMC=2000 -> 4000`). Full table in [convergence_and_sensitivity.csv](file://results/convergence_and_sensitivity.csv) and [fig4_sensitivity_and_volumetric_budget.png](file://figures/fig4_sensitivity_and_volumetric_budget.png).

**Table 3: Convergence & Sensitivity Audit (`W365`, $M_r \le -14$, $\tau = 30$ d).**

| Axis | Variant | $f_{\rm IIn}$ Med (68% CI) | `II_nonflash` 95% UL (or Med) | `II_flash` 95% UL (or Med) |
|---|---|---:|---:|---:|
| **`N_inj` convergence** | `N_inj = 50` | 0.4568 (0.353–0.572) | < 0.0425 | < 0.1198 |
| | `N_inj = 100` | 0.4527 (0.350–0.567) | < 0.0423 | < 0.1183 |
| | **`N_inj = 200` (baseline)** | **0.4599 (0.356–0.576)** | **< 0.0426** | **< 0.1185** |
| | **`N_inj = 500` (+1 step)** | **0.4577 (0.354–0.574)** | **< 0.0425** | **< 0.1180** |
| **Quadrature grid** | `n_grid = 500 / 1000 / 2000` | **0.4606 / 0.4606 / 0.4606** | **< 0.0424 (identical)** | **< 0.1183 (identical)** |
| **2D MCMC steps** | `1000 / 2000 / 4000` ($\gamma$, $\alpha$) | $\gamma$: 0.835 / **0.839** / 0.825; $\alpha$: 0.312 / **0.317** / 0.312 | split-half $|\Delta\mu|/\sigma \le 0.06$ (2k), $\le 0.012$ (4k) | — |
| **Template shape** | Gaussian ($\mathrm{FWHM}=30$ d) | 0.4819 (0.374–0.602) | < 0.0439 | < 0.1208 |
| | FRED eruption | 0.5581 (0.434–0.694) | < 0.0489 | < 0.1290 |
| **Precursor color** | $g - r = +0.5$ (Reguitti+24 LBV) | 0.5032 (0.390–0.629) | < 0.0450 | < 0.1254 |
| | $g - r = +1.0$ (cool/reddened) | 0.5210 (0.404–0.651) | < 0.0458 | < 0.1272 |
| **Noise model** | Empirical residual bootstrap | 0.4609 (0.356–0.578) | < 0.0427 | < 0.1188 |
| **SNR threshold** | $\mathrm{SNR} \ge 4.5 / 5.5 / 6.0$ | 0.432 / 0.488 / 0.513 | < 0.040 / 0.044 / 0.046 | < 0.114 / 0.123 / 0.128 |
| **Cosmology** | Planck 2013 ($H_0=67.3$) | 0.4601 (0.356–0.576) | < 0.0423 | < 0.1186 |
| **LF slope $\alpha_{\rm LF}$** | $\alpha = 0.0$ (flat) / $0.24$ / $0.41$ | 0.339 / 0.429 / 0.497 | < 0.035 / 0.041 / 0.045 | < 0.101 / 0.114 / 0.123 |
| **Prior** | Flat $\mathrm{Beta}(1,1)$ / Weak $\mathrm{Beta}(0.1,1)$ | 0.462 / 0.439 | < 0.065 / < 0.013 | < 0.174 / < 0.036 |
| **False alarm** | Empirical $p_{\rm FA} = 0.0284$ | 0.4303 (0.312–0.561) | < 0.0439 | < 0.1222 |
| **Flagged cands** | Include `SN 2019mge` (Flash II) | 0.4606 | < 0.0424 | $k=1$: **7.3%** (2.6–15.6%) |
| | Include ALL unvetted B23 (`2019ewb+2020ykb+2019mge`) | 0.4606 | $k=2$: **4.8%** (2.3–8.7%) | $k=1$: **7.3%** (2.6–15.6%) |
| | Include S21 cand `SN 2020cxu` (IIn) | 0.4943 (0.387–0.613) | < 0.0424 | < 0.1183 |
| **Volume-matched** | Nearby $\epsilon(-14) \ge 0.25$ ($N_{\rm IIn}=16$) | 0.1155 (0.042–0.242) | < 0.0702 ($N=36$) | < 0.1612 ($N=18$) |

---

## 3. Pillar 2: Quantitative Physical Energy–Luminosity–Timescale Mechanism Budgets

### 3.1 Audited Observed Precursor Catalog & Deep Non-Detection Anchors

We compiled `33` confirmed precursors (`25` IIn, `4` Ibn, `2` transitional Ibn/IIn, `1` broad-lined Type Ic `SN 2026gzf`, and `1` Flash SN II `SN 2020tlf`) plus `1` candidate (`SN 2019mge`) strictly from opened primary papers and VizieR `J/ApJ/907/99` Table 4 ([audited_precursors_catalog.csv](file://data/audited_precursors_catalog.csv)), explicitly flagging whether each published $(L, E)$ is already bolometric (`SN 2020tlf`, `SN 2020pvb`, `SN 2025kzr`) vs single-band optical (where bolometric correction $\mathrm{BC} \in \{1.0, 1.5, 2.0, 3.0\}$ is applied).
- **Special Provenance Notes:**
  - **`SN 2026gzf` (`Ic-bl`, Chen et al. 2026 `arXiv:2606.10009`)**: A stripped-envelope broad-lined Type Ic supernova with an early light-curve excess ($M_{\rm CSM}\approx 0.02\,M_\odot$) and a 12-year Pan-STARRS1 precursor brightening from $M_w\approx -13.2$ (`-12` to `-3` yr) to $M_w\approx -13.8$ (final 3 yr). As cautioned in Chen et al. (2026) Sec. 5.4, the unknown quiescent progenitor flux in the reference stack makes these precursor magnitudes *lower limits* on the total progenitor/outburst luminosity (strengthening the M1/M2/M3 deficit).
  - **Multi-Episode S21 Table 4 Precursors (e.g., `SN 2019mom`)**: `SN 2019mom` exhibits both an earlier $-342.5$ d episode ($M_r = -15.1$) and a brighter final episode starting at $t_{\rm peak,onset} = -6.5$ d ($M_r = -16.0$). When testing M1 (wave heating), we conservatively match each event's peak luminosity against its brightest episode's onset time (`t_peak_ep_onset_d`) and single-episode energy (`E_peak_ep_opt_erg`), granting `SN 2019mom` M1's most favorable $\le 45$ d shell-merger wave cap — yet it still fails M1 by $3.75\times$ in energy and $51.6\times$ in peak luminosity.

Key deep nearby non-detections from opened literature anchor the faint end:
- **`SN 2023ixf`** (Flash SN II, 6.85 Mpc; Dong et al. 2023 `2307.02539`): 5 yr pre-explosion limits exclude $M_r \le -9$ (100 d), $M_r \le -8$ (200 d), `SN 2020tlf`-like precursors ($-11.5$), and eruptive $M_{\rm CSM} > 0.015\,M_\odot$.
- **`SN 2024ggi`** (Flash SN II, 7.2 Mpc; Géron et al. 2026 `2609.31844`): 8 yr ATLAS limits exclude precursors to 80% thresholds of $M = -11.28$ (2 d) and $M = -8.98$ (300 d).
- **`SN 2022ablq`** (SN Ibn, 63 Mpc; Pellegrino et al. 2024 `2407.18291`): no precursor brighter than $M \approx -14$ over 2 yr despite X-ray-inferred $\dot{M} \sim 0.05\text{–}0.5\,M_\odot\,\mathrm{yr}^{-1}$.

### 3.2 First-Principles Evaluation of Four Candidate Mechanisms

We test every confirmed precursor across four physically parameterized models ([run_physics_budget.py](file://code/run_physics_budget.py), [physics_per_event_eval.csv](file://results/physics_per_event_eval.csv), [fig3_physics_energy_luminosity_budget.png](file://figures/fig3_physics_energy_luminosity_budget.png)):

1. **M1 — Wave-Driven Heating** (Wu & Fuller 2021 `2011.05453`, 2022 `2205.03319`; Leung et al. 2021 `2110.01565`): Non-linear wave breaking and neutrino damping cap transmitted IGW energy at $E_{\rm wave} \le 10^{47}\,\mathrm{erg}$ ($0.1\text{–}10$ yr before collapse, O/Ne burning; $L_{\rm rad} \le 4\times 10^{39}\,\mathrm{erg\,s^{-1}}$ for RSGs, $\le 8\times 10^{39}\,\mathrm{erg\,s^{-1}}$ for stripped stars) and up to $E_{\rm wave} \le 10^{48}\,\mathrm{erg}$ ($< 45$ d, high-mass $M_{\rm ZAMS}\ge 30\,M_\odot$ convective shell mergers; $L_{\rm rad} \le 1.5\text{–}3\times 10^{40}\,\mathrm{erg\,s^{-1}}$).
2. **M2 — Pure Single-Star Impulsive Eruption / Steady Wind** (Matsumoto & Metzger 2022 `2206.08377` Eqs. `L_Popov`, `t_Popov`; Tsuna et al. 2024 `2401.02389` Eq. 5 $L_{\rm prec,0} \approx (\eta^2/3) L_{\rm Edd}$; Zha & Lin 2026 `2601.09063` sudden energy deposition $f_{\rm dep}=E_{\rm dep}/E_{\rm bind}$): H-rich single eruptions are capped at $L \lesssim 1.5\times 10^{41}\,\mathrm{erg\,s^{-1}}$, $E_{\rm rad} \lesssim 1.5\times 10^{48}\,\mathrm{erg}$, $\Delta t \lesssim 250$ d; compact stripped WR/He/Ic-bl stars cool adiabatically in $\Delta t \lesssim 5$ d ($E_{\rm rad} \lesssim 10^{46}\,\mathrm{erg}$).
3. **M3 — Eruption–CSM Shock Interaction** (Inoue & Maeda 2026 `2612.27554`; Matsumoto & Metzger 2022 `2206.08377` Sec. 5): Eruptive shell ($m_{\rm ej}, v_{\rm ej} \approx v_{\rm esc}$) colliding with dense pre-existing CSM ($D \sim 10^{17}\,\mathrm{g\,cm^{-1}}$) radiates $E_{\rm bol} = \epsilon_{\rm sh} E_{\rm kin}$ up to $L \sim 1.5\text{–}3\times 10^{42}\,\mathrm{erg\,s^{-1}}$ over $\Delta t \sim 5\text{–}150$ d (compact stripped WR/He, $E_{\rm kin} \le 10^{49}\,\mathrm{erg}$) or $5\text{–}365$ d (H-rich LBV IIn, $E_{\rm kin} \le 5\times 10^{49}\,\mathrm{erg}$), failing for sustained multi-year ($>365$ d) rising precursors (Inoue & Maeda 2026 Sec. IV.6).
4. **M4 — Binary Compact-Object Super-Eddington Accretion & Inspiral** (Tsuna et al. 2024 `2401.02389` Eqs. 7–18; Tsuna et al. 2026 `2607.20599`): Bondi capture of an initial $10^{46}\text{–}10^{47}\,\mathrm{erg}$ stellar outburst onto a $1.4\text{–}10\,M_\odot$ NS/BH companion at $a_{\rm bin} \sim 3\text{–}30\,R_\star$ launches an ADAF disk wind powering $L \sim 10^{40}\text{–}3\times 10^{42}\,\mathrm{erg\,s^{-1}}$ and $E_{\rm rad}$ up to $3\times 10^{49}\,\mathrm{erg}$, while dynamical runaway mass transfer / inspiral reproduces multi-year ($1\text{–}15$ yr) brightening precursors (`SN 2023fyq`, `SN 2023zkd`, `SN 2021qqp`, `SN 2026gzf`).

**Table 4: Quantitative Feasibility & Sensitivity Across 33 Audited Confirmed Precursors.**

| Mechanism | Baseline Feasibility ($\mathrm{BC}=1.5, \epsilon_w=0.2, \epsilon_s=0.3$) | IIn ($N=25$) | Ibn ($N=4$) | Ibn/IIn ($N=2$) | Ic-bl ($N=1$) | Flash II ($N=1$) | Sensitivity Range ($\mathrm{BC}\in[1,3], \epsilon\in[0.1,0.5]$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **M1: Wave Heating** | **0 / 33 (0.0%)** *(med. $47.7\times$ E, $24.0\times$ L shortfall)* | 0/25 | 0/4 | 0/2 | 0/1 | 0/1 | **0.0% across ALL 12 grid cells** |
| **M2: Pure Single-Star Eruption** | **9 / 33 (27.3%)** | 8/25 | 0/4 | 0/2 | 0/1 | 1/1 | 15.2% – 30.3% |
| **M3: Eruption–CSM Shock** | **27 / 33 (81.8%)** *(fails 5 multi-yr + `2022pda`)* | 22/25 | 3/4 | 1/2 | 0/1 | 1/1 | 63.6% – 84.8% |
| **M4: Binary CO Accretion / Inspiral** | **33 / 33 (100.0%)** | 25/25 | 4/4 | 2/2 | 1/1 | 1/1 | 90.9% – 100.0% |

**Table 5: First-Principles Tsuna et al. (2024) Eqs. (7)–(18) Binary CO Amplification Grid ($\xi=1.5, p=0.5$).** *$L_{\rm wind}$ denotes the peak disk-wind kinetic injection luminosity (Eq. 17); per Tsuna et al. (2024) Sec. III.2, radiative diffusion through the dense CSM smears the emergent optical signal over $t_{\rm diff} \gg t_\bullet$ for compact progenitors (e.g., Compact WR + BH with $t_\bullet = 0.1$ d), reducing the observed peak optical luminosity orders of magnitude below the instantaneous kinetic injection luminosity while conserving the order-of-magnitude radiated energy budget.*

| Binary Configuration | $v_{\rm esc}$ ($\mathrm{km\,s^{-1}}$) | $t_\bullet$ (d) | Trigger $E_{\rm kin,0}$ (erg) | Peak Disk-Wind Kinetic Injection $L_{\rm wind}$ ($\mathrm{erg\,s^{-1}}$) | Total $E_{\rm wind}$ (erg) | Energy Amplification $E_{\rm wind}/E_{\rm kin,0}$ |
|---|---:|---:|---:|---:|---:|---:|
| RSG ($15\,M_\odot, 500\,R_\odot$) + BH ($10\,M_\odot$, $5 R_\star$) | 107.0 | 125.4 | $1.14\times 10^{46}$ | $2.00\times 10^{41}$ | $1.08\times 10^{48}$ | **95.2$\times$** |
| RSG ($15\,M_\odot, 500\,R_\odot$) + BH ($10\,M_\odot$, $3 R_\star$) | 107.0 | 75.3 | $3.41\times 10^{46}$ | $1.63\times 10^{42}$ | $5.30\times 10^{48}$ | **155.3$\times$** |
| RSG ($15\,M_\odot, 500\,R_\odot$) + NS ($1.4\,M_\odot$, $5 R_\star$) | 107.0 | 125.4 | $1.14\times 10^{46}$ | $1.90\times 10^{40}$ | $1.03\times 10^{47}$ | **9.1$\times$** |
| Extended He ($3.5\,M_\odot, 30\,R_\odot$) + BH ($10\,M_\odot$, $5 R_\star$) | 211.0 | 3.8 | $4.43\times 10^{46}$ | $5.94\times 10^{43}$ | $9.79\times 10^{48}$ | **221.3$\times$** |
| Compact WR ($10\,M_\odot, 3\,R_\odot$) + BH ($10\,M_\odot$, $5 R_\star$) | 1127.7 | 0.1 | $6.32\times 10^{47}$ | $1.86\times 10^{45}$ *(diffused over $t_{\rm diff}\gg t_\bullet$)* | $5.74\times 10^{48}$ | **9.1$\times$** |
| Compact WR ($10\,M_\odot, 3\,R_\odot$) + NS ($1.4\,M_\odot$, $5 R_\star$) | 1127.7 | 0.1 | $6.32\times 10^{47}$ | $0$ ($r_{\rm disk} < r_{\rm in}$) | $0$ | **0.0$\times$ (no disk)** |

**Physical Synthesis:**
1. **No single single-star mechanism accounts for the full precursor population.** Pure wave heating (M1) is ruled out as the primary power source for all bright ($M \lesssim -12$) precursors ($0/33$), though wave-driven envelope expansion ($E_{\rm wave} \sim 10^{46}\text{–}10^{47}\,\mathrm{erg}$) naturally acts as the *trigger* initiating binary mass transfer or compact-object Bondi capture in M4.
2. **Timescale–energy bifurcation separates two distinct bright-precursor channels:**
   - **Short/medium ($\Delta t \approx 10\text{–}150$ d) eruptive bursts** — including compact WR Type Ibn precursors (`SN 2006jc`, `SN 2019uo`, `SN 2021foa`, `SN 2025kzr`) and months-long IIn outbursts — are quantitatively consistent with **both** eruption–CSM shock interaction (M3, requiring an inner non-wave trigger of $10^{48}\text{–}10^{49}\,\mathrm{erg}$ such as core shell mergers / nuclear flashes / PPI) **and** Bondi-capture BH/NS disk-wind accretion (M4, noting that `SN 2006jc`'s detected surviving non-LBV companion requires a hierarchical triple if powered by a CO binary; Tsuna et al. 2024 Sec. V.1). Notably, our exact evaluation of Tsuna et al. Eq. (14) shows that a $1.4\,M_\odot$ NS cannot form an accretion disk ($r_{\rm disk} < r_{\rm in}$) around a fast ($1130\,\mathrm{km\,s^{-1}}$) compact WR eruption, favoring either BH companions or M3 shock interaction for compact WR Ibn events.
   - **Multi-year ($\Delta t \approx 10^3\text{–}4\times 10^3$ d) sustained/brightening precursors** (`SN 2011fh`, `SN 2023fyq`, `SN 2023zkd`, `SN 2023vbg`, and broad-lined Type Ic `SN 2026gzf`) cannot be powered by single-shell shock collision (M3) or pure single eruptions (M2) and directly point to **dynamical binary mass transfer / CO inspiral (M4)** (or repeated LBV super-Eddington continuum instabilities in massive H-rich stars).
3. **Volumetric Rate Consistency (Pillar 1 $\leftrightarrow$ Pillar 2):** Combining our efficiency-corrected final-year $M_r \le -14$ occurrence rates with standard local CCSN subtype fractions ($\sim 6\%$ IIn, $\sim 1\%$ Ibn, $\sim 45\%$ non-flash II, $\sim 25\%$ flash II) implies that SNe IIn contribute **$1.94\%$** ($68\%$ CI: $1.57\text{–}2.34\%$, 2D Poisson; $2.76\%$ [$2.14\text{–}3.46\%$] 1D W365; $0.69\%$ [$0.25\text{–}1.45\%$] volume-matched nearby) of all CCSNe with bright precursors, while non-flash SNe II contribute $< 1.91\%$ (95% UL LF-weighted; $< 3.41\%$ boundary) and SNe Ibn $< 0.39\%$. The resulting total volumetric rate of bright final-year precursors ($\sim 1\text{–}3\%$ of all CCSNe) is quantitatively consistent with the **$\sim 1\text{–}10\%$ close-binary compact-object companion rate** predicted by population synthesis (Tsuna et al. 2024 Sec. V.1), whereas the $>36\%$ confined-CSM flash-SN II population (Bruch et al. 2023) is overwhelmingly optically quiet above $M_r = -13$ to $-14$ mag (corroborated by `SN 2023ixf` and `SN 2024ggi`).

---

## 4. Exact Scope, Limitations, and What Remains Open

1. **No Overclaiming on Unvetted Candidates or Distant Subtypes:**
   - Because VizieR `J/ApJ/952/119` provides forced photometry without IPAC difference-image cutouts, our flagged B23 candidates (`SN 2019mge`, `SN 2019ewb`, `SN 2020ykb`, `SN 2020ult`) remain *unconfirmed candidates* pending image-level inspection; all conclusions are proven invariant under their inclusion or exclusion.
   - `SLSN-II` ($N=25$, $z_{\rm med}=0.222$) and `Ia-CSM` ($N=7$) have $N_{\rm eff} < 1$ at $M_r \ge -15$ in ZTF and remain unconstrained except at extreme luminosities ($M_r \lesssim -17$). The `SN Ibn` sample ($N=12$) has modest effective depth ($N_{\rm eff,LF} \approx 4.7$ at $M_r \le -14$), leaving $f_{\rm Ibn}(M_r \le -14) < 39\%$ (95% UL LF-weighted; $< 88\%$ boundary).
2. **Malmquist / SN-Luminosity Bias in Flux-Limited ZTF SNe IIn:**
   - Our volume-matched nearby check ($\epsilon(-14) \ge 0.25$, $N=16$, $z \lesssim 0.028$) yields a lower bright-precursor fraction ($11.6\%$ [4.2–24.2%]) than the full flux-limited IIn sample ($32.4\%$ 2D Poisson), reflecting the luminosity correlation noted in Strotjohann et al. (2021) Table 5. Future volume-complete LSST samples (`arXiv:2408.13314`) are needed to measure the bivariate $P(M_{\rm prec} \mid M_{\rm SN})$ distribution cleanly.
3. **Host-Galaxy Extinction & Bolometric Uncertainties:**
   - Precursor fluxes are corrected for Milky Way extinction but not unknown local host/CSM dust extinction (which would make true precursors slightly brighter and push M1/M2 deficits even larger).
4. **Remaining Open Physical Question (`verdict = partial`):**
   - While our joint observational + theoretical audit decisively rules out pure wave heating (M1) for bright precursors, separates multi-year binary/LBV activity from single-shell shocks, and quantifies subtype occurrence fractions across all major CCSN classes, **optical photometry alone cannot uniquely break the degeneracy between inner nuclear-burning/shell-merger shock triggers (M3) and compact-object binary accretion (M4) on individual months-long IIn outbursts**. Resolving their exact branching ratio requires systematic pre-explosion X-ray/radio/NIR monitoring, post-SN deep imaging for surviving companions, and LSST-scale samples of Ibn, IIb, and nearby volume-complete IIn/II SNe.

---

## 5. Reproducibility & File Inventory

All code, compact offline-reproducible data (`3.03 MB` unified pre-explosion archive), result tables, and summary figures reside in `submission/PC-004027/`:

- **One-Command Deterministic CLI Reproduction (1 CPU thread, ~2.0 min runtime, offline-ready, bit-exact):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004027/code/run_all.py --skip-build --n-inj 200
  ```
  *(To rebuild from fresh VizieR CfA `J/ApJ/907/99` + `J/ApJ/952/119` downloads, pass `--refetch` without `--skip-build`.)*
- **Code:** [build_master_catalog.py](file://code/build_master_catalog.py), [run_precursor_rates.py](file://code/run_precursor_rates.py), [run_physics_budget.py](file://code/run_physics_budget.py), [make_figures.py](file://code/make_figures.py), [run_all.py](file://code/run_all.py).
- **Data:** [master_sn_catalog.csv](file://data/master_sn_catalog.csv), [unified_pre_lc.parquet](file://data/unified_pre_lc.parquet), [b23_ebv_sf11.csv](file://data/b23_ebv_sf11.csv), [s21_table4.csv](file://data/s21_table4.csv), [audited_precursors_catalog.csv](file://data/audited_precursors_catalog.csv).
- **Results:** [precursor_rates_summary.json](file://results/precursor_rates_summary.json), [subtype_occurrence_fractions.csv](file://results/subtype_occurrence_fractions.csv), [differential_mag_rates.csv](file://results/differential_mag_rates.csv), [subtype_contrasts.csv](file://results/subtype_contrasts.csv), [convergence_and_sensitivity.csv](file://results/convergence_and_sensitivity.csv), [detected_precursors_audit.csv](file://results/detected_precursors_audit.csv), [calibration_validation.json](file://results/calibration_validation.json), [physics_budget_summary.json](file://results/physics_budget_summary.json), [physics_per_event_eval.csv](file://results/physics_per_event_eval.csv), [physics_sensitivity_table.csv](file://results/physics_sensitivity_table.csv).
- **Figures:** [fig1_subtype_occurrence_fractions.png](file://figures/fig1_subtype_occurrence_fractions.png), [fig2_iin_2d_evolution_and_sn2019mge.png](file://figures/fig2_iin_2d_evolution_and_sn2019mge.png), [fig3_physics_energy_luminosity_budget.png](file://figures/fig3_physics_energy_luminosity_budget.png), [fig4_sensitivity_and_volumetric_budget.png](file://figures/fig4_sensitivity_and_volumetric_budget.png).

---

## 6. Opened Primary References

All papers cited above were directly opened and read in full (or abstract for `1908.02323`):
- Bruch et al. (2023), *ApJ* 952, 119, `arXiv:2212.03313` (VizieR `J/ApJ/952/119`)
- Cai et al. (2026), *A&A*, `arXiv:2605.25823` (SN 2022pda)
- Chen et al. (2026), `arXiv:2606.10009` (SN 2026gzf Ic-bl decadal pre-explosion activity)
- de Wet et al. (2026), *A&A*, `arXiv:2606.18962` / `doi:10.1051/0004-6361/202661498` (SN 2025kzr)
- Dong et al. (2023), *ApJ* 957, 28, `arXiv:2307.02539` (SN 2023ixf precursor limits)
- Dong et al. (2024), *ApJ*, `arXiv:2405.04583` (SN 2023fyq)
- Elias-Rosa et al. (2024), *A&A*, `arXiv:2402.02924` (SN 2020pvb)
- Fuller (2017), *MNRAS* 470, 1642, `arXiv:1704.08696`; Fuller & Ro (2018), *MNRAS* 476, 1853, `arXiv:1710.04251`
- Gagliano & Berger (2024), *ApJ*, `arXiv:2408.13314` (LSST precursor prospects)
- Gagliano et al. (2025), *ApJ*, `arXiv:2502.19469` (SN 2023zkd)
- Géron et al. (2026), `arXiv:2609.31844` (SN 2024ggi precursor limits)
- Goto et al. (2025), *ApJ*, `arXiv:2504.15988` (SN 2023vbg)
- Inoue & Maeda (2026), `arXiv:2612.27554` (shock-powered Ibn precursors & 2006jc/2019uo/2021foa/2022pda/2025kzr modeling)
- Jacobson-Galán et al. (2022), *ApJ* 924, 15, `arXiv:2109.12136` (SN 2020tlf)
- Leung, Wu & Fuller (2021), *ApJ* 923, 41, `arXiv:2110.01565`
- Matsumoto & Metzger (2022), *ApJ* 936, 114, `arXiv:2206.08377`
- Ofek et al. (2014), *ApJ* 789, 104, `arXiv:1401.5468`
- Pastorello & Fraser (2019), *Nat. Astron.* 3, 676, `arXiv:1908.02323`
- Pellegrino et al. (2024), *ApJ*, `arXiv:2407.18291` (SN 2022ablq)
- Reguitti et al. (2024), *A&A*, `arXiv:2403.10398` (27 nearby SNe IIn)
- Shiode & Quataert (2014), *ApJ* 780, 96, `arXiv:1308.5978`
- Strotjohann et al. (2021), *ApJ* 907, 99, `arXiv:2010.11196` (VizieR `J/ApJ/907/99`)
- Tsuna, Matsumoto, Wu & Fuller (2024), *ApJ* 966, 30, `arXiv:2401.02389`
- Tsuna, Macleod & Villar (2026), `arXiv:2607.20599`
- Wu & Fuller (2021), *ApJ* 906, 3, `arXiv:2011.05453`; Wu & Fuller (2022), *ApJ* 930, 119, `arXiv:2205.03319`
- Zha & Lin (2026), *ApJ*, `arXiv:2601.09063`
