# PC-004027: Pre-Supernova Outburst Occurrence Fractions by Core-Collapse Subtype and Quantitative Physical Mechanism Budgets

## Executive Summary

We address the two linked open questions of **PC-004027** — (1) estimating depth- and cadence-corrected pre-supernova optical precursor occurrence fractions across core-collapse supernova (CCSN) subtypes for explicit pre-explosion time windows, luminosity limits, and outburst durations, and (2) quantitatively comparing late-stage wave-driven heating, impulsive single-star eruptions, eruption–CSM shock collisions, and binary compact-object (CO) accretion/inspiral against the observed precursor energy–luminosity–timescale budget — using two reproducible computational pillars:

1. **Pillar 1 — Homogeneous ZTF Pre-Explosion Forced-Photometry Survey, Difference-Image Vetting, & Hierarchical Inference (`317` clean SNe, `147,361` pre-explosion observations):**
   - We unify, deduplicate, and homogeneously calibrate (Planck 2018 cosmology + Schlafly & Finkbeiner 2011 Milky Way extinction, independently validated on 45 overlapping SN–band pairs with Pearson $r = 0.9742$ and post-correction flux ratio $0.965 \pm 0.052$) the raw ZTF pre-explosion forced-photometry light curves of **Strotjohann et al. (2021, VizieR `J/ApJ/907/99`, `arXiv:2010.11196`)** and **Bruch et al. (2023, VizieR `J/ApJ/952/119`, `arXiv:2212.03313`)**, performing a systematic precursor search and mock-outburst injection/recovery inference on Bruch et al.'s `98` normal non-flash SNe II, `14` new flash SNe II (`33` total), and `8` new SNe IIb (`10` total) alongside `132` SNe IIn, `12` SNe Ibn, `25` SLSNe-II, and `7` Type Ia-CSM controls.
   - Our multi-timescale (`7`, `30`, `90` d; dual half-shifted grids; $\mathrm{SNR} \ge 5.0$, $\ge 2$ nights) detector recovers **19/19 (100%)** of Strotjohann et al. (2021) Table 4 precursors and forensically excises two sibling-SN contaminants (`SN 2018ggu` at $2.95''$ from `SN 2020umi`; `SN 2018big` at $3.73''$ from `SN 2019nvm`) and one nuclear dual-field artifact (`SN 2020pnn`).
   - **Direct IRSA ZTF Difference-Image Vetting of Bruch+23 `W90`/`W365` Candidates ([vet_b23_diffimages.py](file://code/vet_b23_diffimages.py), [b23_diffimg_vetting.csv](file://results/b23_diffimg_vetting.csv), [fig5_b23_diffimg_vetting.png](file://figures/fig5_b23_diffimg_vetting.png)):**
     - **`SN 2019ewb` (`ZTF19aatqzrb`, non-flash SN II, $-387$ to $-343$ d)**: **Definitively rejected as a host-galaxy subtraction dipole.** Stacking 25 public ZTF $r$-band difference images (`field 793`) shows a strong positive–negative dipole (`wide [-3.99, +7.48]`) offset $1.92''$ north of the SN ($2.08''$ from the SN peak centroid, aligned with the $1.73''$ inclined host core).
     - **`SN 2019mge` (`ZTF19abjioie`, Flash SN II, $-40$ to $-10$ d)**: **Confirmed real point-source transient.** Stacking 25 ZTF $r$-band (`ap_SNR = +9.55, pk = +8.47`, $0.15''$ from SN peak, zero dipole, flat quiescent baseline `-0.47`) and 25 $g$-band (`ap_SNR = +4.00`) difference images confirms genuine red ($g-r \approx +1.3$, $M_r \approx -17.3$) emission returning near zero at $-5$ d before explosion, while retaining the $0.14\text{–}0.17''$ host-nucleus proximity caveat.
     - **`SN 2020ykb` (`ZTF20acocohy`, non-flash SN II, $-8.1$ to $-4.1$ d)**: **Confirmed real faint emission at the SN site, ambiguous with early SN rise.** Stacking clean host-free ZTF fields `253+254` confirms point-source flux (`g`: `ap_SNR = +5.43`, $0.11''$ from SN peak; `r`: `+4.22`; combined 8 exposures $2.35 \pm 0.27$ nMgy, `+8.67 sigma`, after flat $-15$ to $-10$ d baseline $0.54 \pm 0.41$ nMgy) continuing through $3.48 \pm 0.68$ nMgy at Bruch+23's EED ($t = -0.1\text{ to }0$ d) directly into $13.44 \pm 0.82$ nMgy at $+0.9\text{ to }+2.0$ d — ambiguous between an ~8 d precursor shelf and a slow early SN rise (late EED).
   - **Key Subtype Occurrence Results ($\tau = 30$ d top-hat, $M_r \le -14$ mag / $\nu L_{\nu,r} \ge 8.2\times 10^{40}\,\mathrm{erg\,s^{-1}}$, $g-r = 0$, Jeffreys $\mathrm{Beta}(0.5, 0.5)$ prior):**
     - **SN IIn (reported with ONE consistent estimator across both nested windows; monotonic by construction):**
       - **Preferred — Continuous 2D $(M, t)$ Inhomogeneous Poisson MCMC** (joint fit to 18 confirmed ZTF IIn precursors in $[-730, -3]$ d; $\alpha = 0.317 \pm 0.079$, $\gamma = 0.839^{+0.161}_{-0.167}$, $P(\gamma > 0) = 1.0000$, $6.9\times$ higher rate at $-30$ d vs $-300$ d):
         - Final 3 months (`W90`: $[-90, -3]$ d): **$f_{\rm IIn} = 21.4\%$** ($68\%$ CI: $16.4\text{–}27.2\%$; $95\%$ CI: $12.2\text{–}33.0\%$).
         - Final year (`W365`: $[-365, -3]$ d): **$f_{\rm IIn} = 32.4\%$** ($68\%$ CI: $26.2\text{–}39.0\%$; $95\%$ CI: $20.6\text{–}45.1\%$).
         - Final 2 years (`W730`: $[-730, -3]$ d): **$f_{\rm IIn} = 38.3\%$** ($68\%$ CI: $31.0\text{–}45.6\%$).
       - **Alternative — 1D Uniform-Time Continuous LF-Weighted Hierarchical Estimator** (same estimator applied to zero-detection subtypes):
         - `W90`: **$35.5\%$** ($68\%$ CI: $27.3\text{–}44.8\%$; $k=12, N_{\rm eff,LF}=32.60$); `W365`: **$46.1\%$** ($68\%$ CI: $35.6\text{–}57.7\%$; $k=13, N_{\rm eff,LF}=27.61$).
     - **Normal SN II (non-flash, $N=98$) & Flash SN II ($N=33$) — quoting BOTH strict vetted ($k=0$) AND difference-image-confirmed ambiguous-candidate-counted limits (plus unvetted raw bounds):**
       - **`W90` ($[-90, -3]$ d, $M_r \le -14$):**
         - **Normal non-flash SN II**: strict $k=0$ (`SN 2020ykb` as early rise): **95% UL $< 3.1\%$** LF / **$< 5.3\%$** boundary; counting `SN 2020ykb` ($k=1$, identical to all-unvetted in `W90`): **$f = 1.9\%$ ($0.7\text{–}4.1\%$); 95% UL $< 6.1\%$** LF.
         - **Flash SN II**: strict $k=0$ (excluding nuclear `SN 2019mge`): **95% UL $< 7.3\%$** LF / **$< 10.1\%$** boundary; counting `SN 2019mge` ($k=1$, identical to all-unvetted): **$f = 4.5\%$ ($1.6\text{–}9.7\%$); 95% UL $< 14.3\%$** LF.
       - **`W365` ($[-365, -3]$ d, $M_r \le -14$):**
         - **Normal non-flash SN II**: strict $k=0$ (`SN 2019ewb` dipole rejected, `SN 2020ykb` early rise): **95% UL $< 4.2\%$** LF / **$< 7.6\%$** boundary; counting ambiguous `SN 2020ykb` ($k=1$, `SN 2019ewb` rejected): **$f = 2.6\%$ ($0.9\text{–}5.7\%$); 95% UL $< 8.5\%$** LF; all raw unvetted B23 detections counted ($k=2$): **$f = 4.8\%$ ($2.3\text{–}8.7\%$); 95% UL $< 11.9\%$** LF.
         - **Flash SN II**: strict $k=0$: **95% UL $< 11.8\%$** LF / **$< 17.4\%$** boundary; counting difference-image-confirmed `SN 2019mge` ($k=1$, identical to all-unvetted): **$f = 7.3\%$ ($2.6\text{–}15.6\%$); 95% UL $< 23.0\%$** LF.
     - **Other CCSN Subtypes (`W90` / `W365`, $M_r \le -14$, $k=0$):**
       - **SN IIb ($N=10$)**: 95% UL **$< 21.7\%$** LF / **$< 26.7\%$** boundary (`W90`); **$< 40.9\%$** LF / **$< 59.7\%$** boundary (`W365`).
       - **SN Ibn ($N=12$)**: 95% UL **$< 42.1\%$** LF / **$< 75.5\%$** boundary (`W90`); **$< 38.8\%$** LF / **$< 88.1\%$** boundary (`W365`); at $M_r \le -12$ in `W365`, $k=1$ (`SN 2019uo` at $M_r=-12.93$) gives $f_{\rm Ibn} = 73.6\%$ ($33.1\text{–}97.1\%$).
     - **Comparison with Strotjohann et al. (2021, Sec. IV.2 & Fig. 8):** Strotjohann et al. (2021) reported both 7-day duty cycles and per-SN fractions for long-lasting ($\gtrsim 30$ d) $r$-band precursors within 90 d: $4\%$ ($1.1\text{–}14\%$) at $M_r \le -16$, $\sim 10\%$ at $M_r \le -15$, and $25\%$ ($5\text{–}69\%$, 95% CI) at $M_r \le -13$. Directly replicating their Fig. 8 estimator on our S21 data yields $k = 1/4 = 25.0\%$ ($4.6\text{–}69.9\%$, `SN 2019fmb`) at $M_r \le -13$ because requiring $\ge 2$ of 3 30-day $r$-band bins deeper than $-13$ restricts to the 4 nearest SNe IIn ($z_{\rm med} = 0.0165$). Our preferred 2D Poisson `W90` fractions agree closely across all thresholds ($4.0\%$ at $-16$, $10.0\%$ at $-15$, and $40.8\%$ [$95\%$ CI: $24.1\text{–}60.5\%$] at $-13$, within S21's $5\text{–}69\%$ CI), whereas our 1D uniform-time `W90, M <= -13` cell ($64.0\%$ at $\tau=30$ d; $49.4\%$ at $\tau=90$ d) is higher because it extrapolates bright-end detections from the full flux-limited sample ($z_{\rm med} = 0.075$) down to $-13$ under a single LF slope $\alpha = 0.317$.

2. **Pillar 2 — Quantitative First-Principles Physical Mechanism Budgets with Independent Bounds (`33` audited confirmed precursors + `3` deep non-detection anchors):**
   - **M1 (Wave-Driven Heating; Wu & Fuller 2021, 2022; Leung et al. 2021)**: Fails strictly on **33/33 (100%)** confirmed precursors across all tested $\mathrm{BC} \in [1, 3]$ and $\epsilon_{\rm wave} \in [0.1, 0.5]$, with median **$47.7\times$ energy** and **$24.0\times$ peak luminosity** shortfalls at baseline ($\mathrm{BC}=1.5, \epsilon_{\rm wave}=0.2$).
   - **M2 (Pure Single-Star Impulsive Eruption; Matsumoto & Metzger 2022; Zha & Lin 2026)**: Viable for **9/33 (27.3%)** precursors ($15.2\text{–}30.3\%$ across $\mathrm{BC}\in[1,3]$) — exclusively moderate H-rich events, 0/7 stripped-envelope.
   - **M3 (Eruption–CSM Shock Interaction; Inoue & Maeda 2026; Matsumoto & Metzger 2022)**: Viable for **27/33 (81.8%)** precursors ($63.6\text{–}84.8\%$ across sensitivity grid), **provided** a non-wave inner trigger supplies $E_{\rm kin} = 10^{48}\text{–}5\times 10^{49}\,\mathrm{erg}$, failing all 5 multi-year ($970\text{–}4380$ d) events plus `SN 2022pda`.
   - **M4 (Binary Compact-Object Super-Eddington Accretion & Inspiral — INDEPENDENT First-Principles Bounds, NO Catalog Tuning):**
     - **M4a — Detached-Binary Bondi-Capture Disk Wind (Tsuna et al. 2024 Eqs. 7–18, Table 5 fiducial grid $M_\bullet \le 10\,M_\odot$, $a_{\rm bin} \ge 3\,R_*$, $M_{\rm CSM} \le 0.3\,M_\odot$ $\implies$ derived cap $E_{\rm wind,max} = 9.79\times 10^{48}\,\mathrm{erg}$, $L \le 2\times 10^{42}\,\mathrm{erg\,s^{-1}}$, $\Delta t \le 365$ d)**: Accommodates **25/33 (75.8%)** strictly at $\mathrm{BC}=1.5$ (**28/33 [84.8%]** under the Table 5 energy cap alone; **24/33** at $\eta_{\rm rad}=0.5$).
     - **M4a $\cup$ M4b — Fiducial Spinless $10\,M_\odot$ BH Combined (Table 5 Bondi capture + new Table 6 Tsuna, MacLeod & Villar 2026 Eqs. 7–19 & 35–41 runaway inspiral with Lu et al. 2023 L2-capped disk feeding $\dot{M}_{\rm acc} \le 10^{-2}\,M_\odot\,\mathrm{yr}^{-1}$ H-rich / $2\times 10^{-2}$ H-poor)**: Accommodates **28/33 (84.8%)** at $\mathrm{BC}=1.5$ ($72.7\text{–}93.9\%$ across $\mathrm{BC}\in[1,3]$) allowing polar escape ($L \le L_{\rm in,max}$), or **27/33 (81.8%)** under strict spherical trapping ($L \le L_{\rm rad,max}$). Five events **exceed** the fiducial spinless $10\,M_\odot$ BH bounds: `SN 2023zkd` ($3.7\times$ above the 4-yr H-rich $E_{\rm rad}$ cap, independently reproducing Tsuna et al. 2026 Sec. 4.1), `SN 2023vbg` ($1.19\times$), and the three brightest months-long ZTF IIn precursors (`SN 2019aafe`, `SN 2019vkl`, `SN 2019zrk`, $1.07\text{–}1.53\times$ above Table 5's $9.79\times 10^{48}\,\mathrm{erg}$).
     - **M4-ext (Extended Parameter Regime — Assumption, Not Fiducial Finding)**: Extending to low-metallicity $20\text{–}30\,M_\odot$ BHs and $M_{\rm CSM} \sim 1\,M_\odot$ LBV shells (Tables 5–6 extensions: $E_{\rm wind} = 3.13\times 10^{49}\,\mathrm{erg}$, 4-yr inspiral $E_{\rm rad} = 1.95\times 10^{49}\,\mathrm{erg}$) reaches **32/33 (97.0%)** under spherical radiative reprocessing, while accommodating **`SN 2023zkd` (33/33)** additionally requires assuming a spinning-BH jet, $>30\,M_\odot$ BH, or higher radiative efficiency than the spherical trapping estimate.

---

## 1. Data Construction, Cross-Calibration, and Difference-Image Vetting

### 1.1 Unified ZTF Pre-Explosion Forced-Photometry Sample

We combine two public ZTF forced-photometry catalogs retrieved from VizieR (`vizier.cfa.harvard.edu`):

1. **Strotjohann et al. (2021, `J/ApJ/907/99`, `arXiv:2010.11196`; S21)**: 227 interacting/flash-ionized SNe discovered Jan 2018 – Jun 2020. After removing 18 objects with unconfirmed classifications/redshifts (`SpT == '-'`), 13 without pre-explosion data passing S21 quality cuts (`chi2 < 1.4`, `chi2* < 1.4`, $\ge 20$ pre-explosion points per reference image), and 1 background AGN (`SN 2019meh`, separation $0.04''$), 195 SNe retain `69,809` clean pre-explosion observations (`dt < -1 d`) in ZTF $g, r, i$.
2. **Bruch et al. (2023, `J/ApJ/952/119`, `arXiv:2212.03313`; B23)**: 148 "Real Infant" H-rich CCSNe (127 normal SNe II, 10 SNe IIb, 11 SNe IIn) with `93,119` pre-explosion ZTF $g, r$ forced-photometry measurements extending back to $-972.5$ d (median earliest epoch $-512$ d, median 457.5 pre-explosion points per SN). Bruch et al. used pre-explosion forced photometry strictly to constrain the last non-detection within $<2.5$ d of explosion and did not search these light curves for precursors.

Cross-matching by normalized ZTF identifier reveals **24 overlapping SNe** between S21 and B23. We deduplicate and reconcile classifications cleanly (preferring S21 IPAC-cut light curves on overlap SNe):
- `SN 2019smj` (`ZTF19aceqlxc`): S21 spectroscopic `Ia-CSM` overrides B23 `SN IIn`.
- `SN 2018leh` (`ZTF18adbmrug`): B23 reclassified to `Flash SN II` (broad P-Cygni) from S21 `IIn`.
- `SN 2018dfi`, `SN 2019ehk`: B23 spectroscopic `Flash SN IIb` overrides generic S21 `flash`.
- `SN 2019twk` (`ZTF19aclobbu`): retained in `II_flash` (S21) with reconciliation note.

### 1.2 Independent Verification of Milky Way Extinction & Cosmological Unification

Epoch-by-epoch comparison of the 24 overlapping SNe (45 SN–band pairs with $\ge 20$ matched JD epochs) confirmed that S21 `table2` fluxes (in maggies) are already corrected for Milky Way extinction (Schlafly & Finkbeiner 2011 + Cardelli et al. 1989), baseline-subtracted, and error-rescaled per reference image, whereas B23 `table1` fluxes are uncorrected for Milky Way extinction (with `omag - MAG` equal to the Planck 2013 distance modulus $\mu_{\rm P13}(z)$).

We retrieved Schlafly & Finkbeiner (2011) $E(B-V)$ from the IRSA Dust API for all 148 B23 SNe ([b23_ebv_sf11.csv](file://data/b23_ebv_sf11.csv); 0 nulls, median $0.0325$, max $0.4629$ mag) and applied $10^{+0.4 R_\lambda E(B-V)}$ ($R_g = 3.793$, $R_r = 2.585$). Across the 45 overlapping SN–band pairs ([calibration_validation.json](file://results/calibration_validation.json)), observed S21/B23 flux-fluctuation ratios correlate with predicted MW extinction factors at **Pearson $r = 0.9742$**, with post-correction median ratio `S21 / B23_extcorr` = **$0.9653 \pm 0.0517$** (MAD) and median epoch correlation $r = 0.9507$.

All B23-only light curves undergo matching preprocessing: dropping early commissioning $g$-band images (`JD < 2458230`), dropping error outliers (`e_Flux >= 7x median`), Strotjohann+21 iterative-median baseline removal (30% core nights), MAD empirical error rescaling ($\mathrm{scale} \ge 1.0$), adding the median S21 reference-image noise floor ($\sigma_{\rm sys} = 1.5\times 10^{-10}\times 10^{0.4 A_\lambda}$ maggies), and placing all 317 usable SNe on **Planck 2018 cosmology** ($H_0 = 67.4$, $\Omega_m = 0.315$). Quiescent standardized residuals have $\mathrm{std} = 1.011$ and $q_{99.9} = 3.30$.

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

### 1.3 Forensic Audit & Direct IRSA ZTF Difference-Image Vetting of Bruch+23 Candidates

Running our blind multi-timescale detector (`7`, `30`, `90` d, dual half-shifted grids, $\mathrm{SNR} \ge 5.0$, $\ge 2$ nights) across all 148 B23 SNe recovered the known IIn precursor **`SN 2020dcs`** ($\mathrm{SNR}_r = 10.4$, $M_r = -14.8$ at $-19$ d), identified two sibling-SN PSF-leakage contaminants (**`SN 2020umi`** contaminated at $-755$ to $-670$ d by sibling Type IIP `SN 2018ggu` at $2.95''$, masked cleanly; **`SN 2019nvm`** contaminated in raw B23 by sibling Type Ia `SN 2018big` at $3.73''$, clean in S21) and one nuclear dual-field artifact (**`SN 2020pnn`**, excluded), and triggered on three B23 Type II SNe within `W90`/`W365`: **`SN 2019ewb`**, **`SN 2020ykb`**, and **`SN 2019mge`** (plus marginal noisy single-band scatter in `SN 2020ult` at $-725$ d in `W730`, outside `W365`, and unvetted S21 IIn candidate `SN 2020cxu` at $-40$ d).

To vet `SN 2019ewb`, `SN 2020ykb`, and `SN 2019mge` directly at the image level, we retrieved public single-exposure ZTF science (`sciimg.fits`) and difference-image cutouts (`scimrefdiffimg.fits.fz`, $45''$ stamps) from the IRSA Image Archive API (`irsa.ipac.caltech.edu/ibe/`) across the quiescent baseline, candidate bump, and post-explosion SN-peak epochs, aligned each stamp via WCS, and built inverse-variance-weighted coadds ([vet_b23_diffimages.py](file://code/vet_b23_diffimages.py), bundled compact stamps in [b23_diffimg_stamps.npz](file://data/b23_diffimg_stamps.npz), full metrics in [b23_diffimg_vetting.csv](file://results/b23_diffimg_vetting.csv) and [fig5_b23_diffimg_vetting.png](file://figures/fig5_b23_diffimg_vetting.png)):

**Table 1: IRSA ZTF Difference-Image Vetting of Bruch+23 `W90`/`W365` Pre-Explosion Candidates.**

| Object (Subtype) | Band (Field) | Quiescent Diff ($N$, apSNR) | Candidate Bump Diff ($N$, apSNR, pkSNR) | Wide Dipole Range ($r\le 6''$) | Centroid Offset (Bump / SN Peak / Rel.) | Vetting Verdict |
|---|---|---:|---:|---:|---:|---|
| **`SN 2019mge`** (Flash II) | `zr` (724) | 15, $-0.47$ | **25, $+9.55$, $+8.47$** | $[-2.79, +8.47]$ | $0.20''$ / $0.15''$ / **$0.15''$** | **Confirmed real point source** (retains $0.14\text{–}0.17''$ nuclear caveat) |
| **`SN 2019mge`** (Flash II) | `zg` (724) | 15, $-1.07$ | **25, $+4.00$, $+3.04$** | $[-1.98, +3.04]$ | $1.17''$ / $0.18''$ / $1.32''$ | Independent $g$-band confirmation ($g-r \approx +1.3$) |
| **`SN 2019ewb`** (Non-flash II) | `zr` (793) | 15, $-0.45$ | 25, $+4.52$, $+3.23$ | **$[-3.99, +7.48]$** | **$1.92''$** / $0.21''$ / **$2.08''$** | **REJECTED: host-galaxy subtraction dipole** (host core at $1.73''$) |
| **`SN 2020ykb`** (Non-flash II) | `zg` (253+254) | 11, $+0.89$ | **5, $+5.43$, $+2.62$** | $[-2.02, +2.76]$ | $0.05''$ / $0.09''$ / **$0.11''$** | **Confirmed real flux**, ambiguous with early SN rise ($-8$ to $0$ d) |
| **`SN 2020ykb`** (Non-flash II) | `zr` (253+254) | 9, $+2.19$ | **3, $+4.22$, $+2.37$** | $[-2.40, +2.37]$ | — / $0.15''$ / — | Independent $r$-band confirmation in host-free field |

Key vetting findings (with epoch-level robustness tests bundled in [sn2019mge_diffimg_lc.csv](file://data/sn2019mge_diffimg_lc.csv), [sn2019ewb_diffimg_epochs.csv](file://data/sn2019ewb_diffimg_epochs.csv), [sn2020ykb_diffimg_lc.csv](file://data/sn2020ykb_diffimg_lc.csv), and [b23_diffimg_vetting.json](file://results/b23_diffimg_vetting.json)):
1. **`SN 2019ewb` (`ZTF19aatqzrb`, non-flash SN II, $-387$ to $-343$ d, Apr–May 2018):** Definitively excluded as a **seeing-driven host-galaxy subtraction dipole artifact**. The 25-image coadd displays a pronounced negative lobe north and positive lobe south of the bright inclined host galaxy core (`sci` centroid $1.73''$ north of the SN), with the positive residual centered $1.92''$ from the SN ($2.08''$ from the SN peak centroid). Epoch-by-epoch inspection confirms that the spurious aperture flux correlates strongly with ZTF seeing FWHM (`1.92–3.31"`, Pearson $r = +0.616, p = 0.0011$; Spearman $\rho = +0.656, p = 0.0004$), vanishing completely in good seeing ($< 2.5''$, $N=8$: mean $\mathrm{apSNR} = +0.02$) while rising to $+2.20$ in poor seeing ($\ge 2.5''$, $N=17$).
2. **`SN 2019mge` (`ZTF19abjioie`, Flash SN II, $z=0.087$, $-40$ to $-10$ d):** Confirmed as a **real, clean, monopolar astrophysical point source** in both $r$ (`+9.55 sigma` aperture, `+8.47 sigma` peak, $0.15''$ from SN peak, zero dipole) and $g$ (`+4.00 sigma`) following $>500$ d of flat baseline (`-0.18 ± 0.09 nMgy` across 56 `zr` images over `[-65, -42] d`). Single-image outlier tests rule out cosmic rays or bad subtractions: **25/25** bump exposures are positive (**24/25** individually $\ge 2\sigma$), the pixel-by-pixel **median coadd** retains `apSNR = +8.32, pk = +7.93` (zero dipole), and aperture SNR shows mildly negative seeing correlation ($r = -0.285, p = 0.168$), opposite to a host-PSF artifact. Epoch-by-epoch `zr` difference-image photometry traces a coherent rise (`[-42,-30] d`: `2.57 ± 0.21 nMgy`), peak (`[-30,-20] d`: `3.55 ± 0.21 nMgy`, `+17.3 sigma`), fade (`[-20,-10] d`: `2.66 ± 0.30 nMgy`), and pre-explosion dip near zero at `-5.6` to `-4.5` d (`0.30 ± 0.68 nMgy`, `+0.45 sigma`) before the SN rises to $M_r \approx -19.1$ mag with flash lines to $+11.4$ d ([fig2_iin_2d_evolution_and_sn2019mge.png](file://figures/fig2_iin_2d_evolution_and_sn2019mge.png)). Because the compact host nucleus is also coincident at $0.14\text{–}0.17''$, a coincidental nuclear flare cannot be excluded at ZTF resolution, so we quote Flash SN II limits **both** excluding ($k=0$) and counting ($k=1$) `SN 2019mge`.
3. **`SN 2020ykb` (`ZTF20acocohy`, non-flash SN II, $z=0.090$, $-8.1$ to $-4.1$ d):** In clean host-free ZTF fields `253+254` (excluding field `1248`, which has a CCD-edge masked defect during quiescent epochs), epoch-by-epoch difference-image photometry ([sn2020ykb_diffimg_lc.csv](file://data/sn2020ykb_diffimg_lc.csv)) shows flat zero baseline over $-15$ to $-10$ d ($0.54 \pm 0.41$ nMgy, `SNR = +1.34`, 7 exposures), abrupt onset of real emission over $-8.1$ to $-4.1$ d ($2.35 \pm 0.27$ nMgy, **`SNR = +8.67`** across 8 clean `g+r` exposures; $0.11''$ from SN peak; extinction-corrected $M_g = -16.61 \pm 0.15$, $M_r = -16.82 \pm 0.21$, blue/neutral $(g-r)_0 = +0.20 \pm 0.26$ mag vs `SN 2019mge`'s red $g-r \approx +1.3$), continuation at Bruch+23's EED ($t = -0.1$ to $0.0$ d: $3.48 \pm 0.68$ nMgy, `+5.14 sigma`), and a $4\times$ jump at $+0.9$ to $+2.0$ d ($13.44 \pm 0.82$ nMgy, `+16.33 sigma`, rising to $M \approx -19.2$). Quantitative light-curve model fitting across all 25 clean `g+r` difference-image epochs (`[-15, +2] d`) strongly disfavors a single unbroken power-law rise (band-scaled fireball $n=2$: $\chi^2=115.6$, $\mathrm{BIC}=125.2$; free $n \in [0.5,4]$: $\chi^2=82.4$, $\mathrm{BIC}=95.3$) relative to a two-component flat shelf (`~2.3 nMgy` from $-9$ d) plus abrupt SN rise near Bruch+23's EED ($\chi^2=35.8\text{–}42.4$, $\mathrm{BIC}=51.9\text{–}58.5$, $\Delta\mathrm{BIC} = -36.8$ to $-43.4$; independently confirmed in `zg`-only, $N=14$, $\Delta\mathrm{BIC}=-40.2$). Because the blue flux never returns to zero before explosion, it remains genuinely ambiguous between an ~8 d precursor shelf and a two-component early SN shock-cooling/CSM-interaction rise. We therefore quote non-flash SN II limits **both** treating `SN 2020ykb` as early rise ($k=0$) and counting it as a precursor ($k=1$), alongside the raw unvetted bound ($k=2$ in `W365`).

---

## 2. Pillar 1: Detection-Efficiency-Corrected Hierarchical Precursor Occurrence Fractions

### 2.1 Methodology & Exact Singularity-Free Statistical Inference

1. **Detector & Negative-Flux False-Alarm Calibration**: On every SN within $[t_{\rm lo}, t_{\rm hi}]$, we evaluate inverse-variance-weighted bins of width $b \in \{7, 30, 90\}$ d on nominal and $+b/2$ shifted grids across all bands, requiring $\ge 2$ observations spanning $\ge 2$ nights and $\mathrm{SNR}_b = \bar{f}_b / \sqrt{\sigma_{\text{stat},b}^2 + \sigma_{\text{sys},b}^2} \ge 5.0$. Sign-flipped fluxes (`-flux_mgy`) give empirical false-alarm rates $p_{\rm FA} = 0.0069$ (`2/291`) in `W90`, $0.0284$ (`9/317`) in `W365`, and $0.0410$ (`13/317`) in `W730`. On real data, the detector recovers **19/19 (100%)** of S21 Table 4 precursors ([detected_precursors_audit.csv](file://results/detected_precursors_audit.csv)).
2. **Vectorized Per-SN Mock-Outburst Injection/Recovery**: For each SN $i$ and `(window, M_peak, tau_dur)` cell, we inject $N_{\rm inj} = 200$ (converged against $50, 100, 500$) synthetic outbursts at $t_{\rm pk} \sim \mathrm{Uniform}(t_{\rm lo}, t_{\rm hi})$ onto SN $i$'s exact observation timestamps, bands, rescaled statistical errors, and correlated per-reference-image systematic offsets to compute $\epsilon_i(W, M, \tau) \in [0, 1]$.
3. **Continuous LF-Weighted Efficiency & Singularity-Free Beta Quadrature**: To avoid magnitude-mismatch and endpoint half-bin bias, we compute: (i) differential 1-mag bin rates $[M_0-0.5, M_0+0.5]$, (ii) continuous LF-weighted cumulative efficiencies strictly over $M \in [-17.5, M_{\rm lim}]$,
   $$\bar{\epsilon}_i(\le M_{\rm lim}) = \frac{\int_{-17.5}^{M_{\rm lim}} 10^{\alpha_{\rm LF} M}\,\epsilon_i(M)\,dM}{\int_{-17.5}^{M_{\rm lim}} 10^{\alpha_{\rm LF} M}\,dM},$$
   using our data-driven IIn slope $\alpha_{\rm LF} = 0.317$ (200-node composite midpoint quadrature with piecewise-linear interpolation of $\epsilon_i(M)$), and (iii) model-independent worst-case boundary 95% upper limits at $\epsilon_i(M_{\rm lim})$ for zero-detection ($k=0$) subtypes. Hierarchical $\mathrm{Beta}(a, b)$ posteriors are evaluated on $N_{\rm grid} = 1000$ exact prior-quantile nodes $f_k = F_{\mathrm{Beta}(a,b)}^{-1}((k+0.5)/N_{\rm grid})$, verified against analytical `scipy.stats.beta` to $<2\times 10^{-3}$.
4. **Consistent Single-Estimator Nested-Window Inference for Type IIn SNe**: Because Type IIn precursor rates accelerate strongly toward core collapse ($\gamma = 0.84 \pm 0.16$), uniform-time 1D injection over `W365` places 75% of mock bursts in $[-365, -90]$ d where coverage is shallower, inflating the 1D `W365` fraction relative to the 2D time-accelerating rate. To ensure strict nested-window monotonicity ($f(\text{W90}) \le f(\text{W365}) \le f(\text{W730})$), our **primary Type IIn estimator** is the continuous **2D $(M, t)$ inhomogeneous Poisson MCMC** fitted jointly to all 18 confirmed ZTF IIn precursors in $[-730, -3]$ d (`d^2 N / (dM dt) = R_0 10^{\alpha(M+14)} (|t|/90\,\mathrm{d})^{-\gamma}`), integrated over the exact same posterior draws for every window via $f = 1 - e^{-\mathbb{E}[N]}$. We also report the 1D uniform-time estimator consistently for **both** `W90` and `W365` alongside it.

### 2.2 Differential & Cumulative Occurrence Fractions by CCSN Subtype (with Both B23 Limit Sets)

**Table 2: Cumulative Efficiency-Corrected Occurrence Fractions Across All Subtypes ($\tau = 30$ d, top-hat, $g-r = 0$, Jeffreys prior).** Full grid over $\tau \in \{10, 30, 90\}$ d and $M_r \in [-17, -12]$ in [subtype_occurrence_fractions.csv](file://results/subtype_occurrence_fractions.csv); differential 1-mag Type IIn rates in [differential_mag_rates.csv](file://results/differential_mag_rates.csv); complete B23 candidate scenarios in [b23_candidate_limits.csv](file://results/b23_candidate_limits.csv).

| Window | $M_r$ Limit | Subtype (Estimator / Vetting Case) | $N_{\rm SN}$ | $k_{\rm det}$ | $N_{\rm eff,LF}$ | $N_{\rm eff,bnd}$ | $f_{\rm occ}$ Median (68% CI) | 95% UL (LF-wtd) | 95% UL (Boundary) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`W90`** ($[-90, -3]$ d) | $\le -14$ | **SN IIn (2D Poisson, preferred)** | 132 | 18 (2D fit) | 2D map | — | **21.4% (16.4–27.2%)** | — | — |
| `W90` | $\le -14$ | **SN IIn (1D uniform-t)** | 132 | 12 | 32.60 | 13.43 | **35.5% (27.3–44.8%)** | — | — |
| `W90` | $\le -14$ | **Normal SN II non-flash** (strict $k=0$, `2020ykb` early rise) | 98 | 0 | 62.07 | 35.60 | 0.4% (0.03–1.6%) | **< 3.1%** | **< 5.3%** |
| `W90` | $\le -14$ | **Normal SN II non-flash** (incl. `SN 2020ykb` / unvetted) | 98 | 1 | 62.07 | — | **1.9% (0.7–4.1%)** | **< 6.1%** | — |
| `W90` | $\le -14$ | **Flash SN II** (strict $k=0$, excl. nuclear `2019mge`) | 33 | 0 | 25.41 | 17.93 | 0.9% (0.08–3.8%) | **< 7.3%** | **< 10.1%** |
| `W90` | $\le -14$ | **Flash SN II** (incl. diff-img `SN 2019mge` / unvetted) | 33 | 1 | 25.41 | — | **4.5% (1.6–9.7%)** | **< 14.3%** | — |
| `W90` | $\le -14$ | **SN IIb** | 10 | 0 | 7.84 | 6.16 | 2.8% (0.25–11.8%) | **< 21.7%** | **< 26.7%** |
| `W90` | $\le -14$ | **SN Ibn** | 12 | 0 | 4.00 | 1.46 | 5.7% (0.5–23.4%) | **< 42.1%** | **< 75.5%** |
| `W90` | $\le -14$ | **SLSN-II / Ia-CSM** | 25 / 7 | 0 / 0 | 0.14 / 0.46 | 0.0 / 0.0 | unconstrained | < 99% | < 99% |
| **`W365`** ($[-365, -3]$ d) | $\le -14$ | **SN IIn (2D Poisson, preferred)** | 132 | 18 (2D fit) | 2D map | — | **32.4% (26.2–39.0%)** | — | — |
| `W365` | $\le -14$ | **SN IIn (1D uniform-t)** | 132 | 13 | 27.61 | 10.53 | **46.1% (35.6–57.7%)** | — | — |
| `W365` | $\le -14$ | **Normal SN II non-flash** (strict $k=0$, `19ewb` rej., `20ykb` rise) | 98 | 0 | 44.74 | 24.90 | 0.5% (0.04–2.2%) | **< 4.2%** | **< 7.6%** |
| `W365` | $\le -14$ | **Normal SN II non-flash** (diff-img vetted: incl. `SN 2020ykb`) | 98 | 1 | 44.74 | — | **2.6% (0.9–5.7%)** | **< 8.5%** | — |
| `W365` | $\le -14$ | **Normal SN II non-flash** (all raw unvetted B23: `19ewb+20ykb`) | 98 | 2 | 44.74 | — | **4.8% (2.3–8.7%)** | **< 11.9%** | — |
| `W365` | $\le -14$ | **Flash SN II** (strict $k=0$, excl. nuclear `2019mge`) | 33 | 0 | 15.70 | 10.47 | 1.5% (0.13–6.2%) | **< 11.8%** | **< 17.4%** |
| `W365` | $\le -14$ | **Flash SN II** (incl. diff-img `SN 2019mge` / unvetted) | 33 | 1 | 15.70 | — | **7.3% (2.6–15.6%)** | **< 23.0%** | — |
| `W365` | $\le -14$ | **SN IIb** | 10 | 0 | 4.39 | 2.99 | 5.3% (0.5–22.2%) | **< 40.9%** | **< 59.7%** |
| `W365` | $\le -14$ | **SN Ibn** | 12 | 0 | 4.69 | 1.55 | 5.0% (0.4–21.0%) | **< 38.8%** | **< 88.1%** |
| `W365` ($\tau=90$ d) | $\le -13$ | **Normal SN II / Flash SN II** ($k=0$) | 98 / 33 | 0 / 0 | 41.3 / 15.0 | 14.4 / 8.1 | 0.6% / 1.5% | **< 4.6% / < 12.3%** | **< 12.8% / < 22.2%** |
| `W365` ($\tau=30$ d) | $\le -12$ | **SN Ibn** (`SN 2019uo`) | 12 | 1 | 1.48 | 0.01 | **73.6% (33.1–97.1%)** | — | — |
| **`W730`** ($[-730, -3]$ d) | $\le -14$ | **SN IIn (2D Poisson, preferred)** | 132 | 18 (2D fit) | 2D map | — | **38.3% (31.0–45.6%)** | — | — |

**Impact of Counting B23 Candidates on Pairwise Subtype Contrasts (`M_r <= -14`, $\tau = 30$ d, [b23_candidate_limits.csv](file://results/b23_candidate_limits.csv), reporting both shared-likelihood 1D Bayes factors and direct posterior comparisons against our preferred 2D Poisson SN IIn posterior):**
- **`IIn` vs `Normal SN II (non-flash)`:**
  - Strict $k=0$: `W90` 1D $\ln B_{10} = +11.46$, $P_{\rm 1D} > 0.99999$ (ratio $> 10.9\times$) / **2D Poisson** $P_{\rm 2D} = 0.99999$ (ratio $> 6.6\times$); `W365` 1D $\ln B_{10} = +11.40$, $P_{\rm 1D} > 0.99999$ ($> 10.2\times$) / **2D Poisson** $P_{\rm 2D} > 0.99999$ ($> 7.3\times$).
  - Counting `SN 2020ykb` ($k=1$, `SN 2019ewb` dipole rejected): `W90` 1D $\ln B_{10} = +8.68$, $P_{\rm 1D} > 0.99999$ ($> 5.3\times$) / **2D Poisson** $P_{\rm 2D} = 0.99986$ ($> 3.2\times$); `W365` 1D $\ln B_{10} = +8.61$, $P_{\rm 1D} > 0.99999$ ($> 5.0\times$) / **2D Poisson** $P_{\rm 2D} = 0.99997$ ($> 3.6\times$).
  - All unvetted B23 ($k=2$ in `W365`): 1D $\ln B_{10} = +6.74$, $P_{\rm 1D} = 0.99998$ ($> 3.5\times$) / **2D Poisson** $P_{\rm 2D} = 0.99981$ ($> 2.5\times$).
- **`IIn` vs `Flash SN II`:**
  - Strict $k=0$: `W90` 1D $\ln B_{10} = +5.63$, $P_{\rm 1D} = 0.99991$ ($> 4.6\times$) / **2D Poisson** $P_{\rm 2D} = 0.99840$ ($> 2.8\times$); `W365` 1D $\ln B_{10} = +4.71$, $P_{\rm 1D} = 0.99969$ ($> 3.7\times$) / **2D Poisson** $P_{\rm 2D} = 0.99835$ ($> 2.6\times$).
  - Counting difference-image-confirmed `SN 2019mge` ($k=1$): `W90` 1D $\ln B_{10} = +3.21$, $P_{\rm 1D} = 0.99891$ ($> 2.3\times$) / **2D Poisson** $P_{\rm 2D} = 0.98444$ ($> 1.4\times$); `W365` 1D $\ln B_{10} = +2.41$, $P_{\rm 1D} = 0.99653$ ($> 1.8\times$) / **2D Poisson** $P_{\rm 2D} = 0.98346$ ($> 1.3\times$).
- Thus, **contrary to an earlier overstatement**, including the difference-image-confirmed ambiguous candidates (`SN 2019mge`, `SN 2020ykb`) substantially weakens quantitative upper limits (by $\sim 2\times$), Bayes factors, ratio lower bounds, and volumetric ceilings, even though the qualitative ordering ($f_{\rm IIn} > f_{\rm II,flash}, f_{\rm II,nonflash}$) persists at $P_{\rm 1D} \ge 0.9965$ ($P_{\rm 2D} \ge 0.983$). (See [fig1_subtype_occurrence_fractions.png](file://figures/fig1_subtype_occurrence_fractions.png).)

### 2.3 Continuous 2D $(M, t)$ Type IIn Evolution & Quantitative Comparison vs Strotjohann et al. (2021) and Reguitti et al. (2024)

Fitting `d^2 N / (dM dt) = R_0 10^{\alpha(M+14)} (|t|/90\,\mathrm{d})^{-\gamma}` to all 18 confirmed ZTF IIn precursors in $[-730, -3]$ d using exact analytical cell integrals over the unclipped `W730` $5\times 5$ efficiency map yields:
- **Luminosity slope**: $\alpha = 0.317 \pm 0.079$ ($95\%$ CI $[0.160, 0.475]$, $P(\alpha > 0) = 1.0000$; $dN/dL \propto L^{-1.79 \pm 0.20}$).
- **Pre-explosion acceleration index**: $\gamma = 0.839^{+0.161}_{-0.167}$ ($95\%$ CI $[0.510, 1.157]$, $P(\gamma > 0) = 1.0000$), implying a **$6.9\times$ higher** ($68\%$ CI $4.7\text{–}10.0\times$) instantaneous rate at $-30$ d vs $-300$ d.
- **Goodness-of-fit, discretization, & non-parametric time-profile checks**: Posterior-predictive Poisson deviance tests confirm the separable 2D power-law fit is statistically well-specified across the 25-cell 2D grid ($p_{\rm PPC} = 0.57$), marginal luminosity ($p_{\rm PPC} = 0.51$), and marginal time ($p_{\rm PPC} = 0.65$), with no significant $(M, |t|)$ correlation (Spearman $\rho = +0.282, p = 0.257$). Replacing 1-mag piecewise-constant cells with 100-node piecewise-linear $M$-interpolation (`n_steps_2000_fine_interp_check`) shifts $\alpha$ from $0.317$ to $0.306$, $\gamma$ from $0.839$ to $0.820$, `W90` ($M \le -14$) from $21.4\%$ to $20.9\%$, and `W365` ($M \le -14$) from $32.4\%$ to $31.9\%$ ($<0.5$ percentage points). Relaxing the parametric $t^{-\gamma}$ profile completely into a **non-parametric piecewise-time 2D Poisson MCMC** (`piecewise_time_nonparametric_check` in [precursor_rates_summary.json](file://results/precursor_rates_summary.json); 3 independent constant-rate macro-intervals `[3,90]`, `[90,365]`, `[365,730] d` + shared $\alpha = 0.320$) confirms strictly monotonic, consistent fractions of **$24.3\%$ ($18.8\text{–}30.6\%$)** in `W90`, **$31.5\%$ ($25.4\text{–}38.1\%$)** in `W365`, and **$40.7\%$ ($33.4\text{–}48.4\%$)** in `W730` at $M_r \le -14$ (and $45.5\%$ [$95\%$ CI $27.8\text{–}65.2\%$] at $M_r \le -13$ in `W90`), with a model-independent **$9.7\times$ ($68\%$ CI $5.3\text{–}19.0\times$)** instantaneous rate jump in the final 90 d relative to `[90, 365] d`.
- **Why 1D uniform-time (`35.5%` / `46.1%`) exceeds 2D Poisson (`21.4%` / `32.4%`):** Four effects combine: (1) uniform-time injection in `W365` under-weights the well-observed final 90 d where 12/13 detections occur; (2) Poisson conversion $f = 1 - e^{-\mathbb{E}[N]}$ vs $\mathbb{E}[N]$ ($\mathbb{E}[N]=0.241 \to 21.4\%$, $0.391 \to 32.4\%$); (3) `SN 2019qny`'s `W730` peak falls at $-96.1$ d (outside `W90`, whereas the dedicated `W90` scan captures its $-45.2$ d tail, $k=12$ vs $11$); and (4) the smooth separable 2D power law across $[-730, -3]$ d smooths over the local $M \approx -15$ excess in `W90` (predicting $8.1$ MLE detections in `W90`, $M \le -14$, vs $11\text{–}12$ observed, and $12.1$ in `W365` vs $13$ observed).

**Table 3: Direct Comparison vs Strotjohann et al. (2021, Sec. IV.2 & Fig. 8) Per-SN Fractions in `W90` ($[-90, -3]$ d, [strotjohann21_comparison.csv](file://results/strotjohann21_comparison.csv)).**

| $M_r$ Limit | Strotjohann+21 Fig. 8 Published ($r$-band, $\gtrsim 30$ d, 95% CI) | Our Exact S21 Fig. 8 Replication ($k/N$, $z_{\rm med}$, 95% Wilson CI) | Our 2D Poisson `W90` (Preferred, 95% CI) | Our 1D Uniform-t `W90` ($\tau=30$ d / $\tau=90$ d) | Our 2D Poisson `W365` (1 yr) |
|---|---:|---:|---:|---:|---:|
| **$M_r \le -16$** | **$4\%$** ($1.1\text{–}14\%$) | $3/44 = 6.8\%$ ($z_{\rm med}=0.040$; $2.4\text{–}18.2\%$) | **$4.0\%$** ($1.6\text{–}8.2\%$) | $5.2\%$ / $4.3\%$ | $6.4\%$ |
| **$M_r \le -15$** | **$\sim 10\%$** | $2/28 = 7.1\%$ ($z_{\rm med}=0.032$; $2.0\text{–}22.7\%$) | **$10.0\%$** ($5.0\text{–}17.5\%$) | $15.0\%$ / $12.0\%$ | $15.7\%$ |
| **$M_r \le -14$** | *(Fig. 8 curve)* | $0/9 = 0.0\%$ ($z_{\rm med}=0.021$; $0.0\text{–}29.9\%$) | **$21.4\%$** ($12.2\text{–}33.0\%$) | $35.5\%$ / $27.9\%$ | $32.4\%$ |
| **$M_r \le -13$** | **$25\%$** ($5\text{–}69\%$) | **$1/4 = 25.0\%$** ($z_{\rm med}=0.0165$; $4.6\text{–}69.9\%$, `SN 2019fmb`) | **$40.8\%$** ($24.1\text{–}60.5\%$) | **$64.0\%$ / $49.4\%$** | $57.1\%$ |

**Diagnosing Strotjohann+21 (`25%`) vs our 2D Poisson (`40.8%`) and 1D cell (`64.0%`) at $M_r \le -13$ in `W90`:**
- Strotjohann et al. (2021) did compute per-SN fractions (not only duty cycles!) in their Sec. IV.2 & Fig. 8 by binning $r$-band light curves into three 30-day bins in $[-90, 0]$ d, requiring $\ge 2$ bins, and taking the second-deepest bin's limiting magnitude.
- Directly replicating that exact procedure recovers **$k = 1 / N = 4 = 25.0\%$ ($95\%$ Wilson CI $4.6\text{–}69.9\%$, `SN 2019fmb`)** — showing that S21's $25\%$ relies exclusively on the **4 nearest SNe IIn ($z_{\rm med} = 0.0165$)** sensitive to $-13$ mag, excluding all distant bright detections. Because nearby, lower-luminosity SNe IIn exhibit fewer bright precursors (S21 Fig. 9; our volume-matched $\epsilon(-14)\ge 0.25$ subsample gives $f_{\rm IIn} = 11.6\%$ [$4.2\text{–}24.2\%$] at $M \le -14$ in `W365`), S21's $1/4$ probes the nearby faint-SN regime.
- At $M_r \le -16$ and $-15$ (where S21's sensitive subset is $N=28\text{–}44$), our preferred **2D Poisson `W90`** matches S21 almost identically ($4.0\%$ vs $4\%$, $10.0\%$ vs $\sim 10\%$), and at $M_r \le -13$ gives **$40.8\%$ ($95\%$ CI $24.1\text{–}60.5\%$)** — squarely inside S21's $5\text{–}69\%$ CI.
- By contrast, our **1D uniform-time `W90`, $M_r \le -13$ cell** gives $64.0\%$ ($\tau=30$ d; $49.4\%$ for $\tau=90$ d, closer to S21's "long-lasting" $\gtrsim 30$ d criterion) because it combines all 132 flux-limited SNe IIn ($z_{\rm med}=0.075$) and extrapolates the bright-end detections ($k=12$ at $M \le -14$) down to $M = -13$ with $\alpha = 0.317$, dropping $N_{\rm eff,LF}$ from $32.60$ to $19.54$ while $k$ rises from $12$ to $14$.
- **Reguitti et al. (2024, `arXiv:2403.10398`) & Ofek et al. (2014, `arXiv:1401.5468`):** Our nearby $z < 0.025$ ZTF subset shows $3/10 = 30.0\%$ raw precursors at $M \le -12.8$, matching Reguitti+24's $7/24 = 29.2\%$ raw in $z < 0.015$ SNe IIn, while our 2D Poisson fractions reach $32.4\%$ ($M \le -14$, 1 yr) to $57.1\text{–}64.7\%$ ($M \le -13$, 1–2 yr), refining Ofek+14's $>50\%$ PTF limit and highlighting the Malmquist luminosity dependence.

### 2.4 Convergence & Systematic Sensitivity Audit

All numerical discretizations were verified one step beyond baseline (`N_inj=50/100/200/500`, `n_grid=500/1000/2000`, `MCMC=1000/2000/4000`, plus `fine_interp` 2D check). Full table in [convergence_and_sensitivity.csv](file://results/convergence_and_sensitivity.csv) and [fig4_sensitivity_and_volumetric_budget.png](file://figures/fig4_sensitivity_and_volumetric_budget.png).

**Table 4: Convergence & Sensitivity Audit (`W365`, $M_r \le -14$, $\tau = 30$ d, 1D LF-weighted).**

| Axis | Variant | $f_{\rm IIn}$ Med (68% CI) | `II_nonflash` 95% UL (or Med) | `II_flash` 95% UL (or Med) |
|---|---|---:|---:|---:|
| **`N_inj` convergence** | `N_inj = 50 / 100 / 200 / 500` | 0.457 / 0.453 / **0.460** / **0.458** | < 0.0425 / 0.0423 / **0.0426** / **0.0425** | < 0.1198 / 0.1183 / **0.1185** / **0.1180** |
| **Quadrature grid** | `n_grid = 500 / 1000 / 2000` | **0.4606 (identical)** | **< 0.0424 (identical)** | **< 0.1183 (identical)** |
| **2D MCMC steps** | `1000 / 2000 / 4000` / `fine_interp` | $\gamma$: 0.835 / **0.839** / 0.825 / 0.820; $\alpha$: 0.312 / **0.317** / 0.312 / 0.306 | split-half $|\Delta\mu|/\sigma \le 0.06$ (2k), $\le 0.012$ (4k) | `W365` $f_{\rm IIn}$: 32.3 / **32.4** / 32.1 / 31.9% |
| **Template shape** | Gaussian ($\mathrm{FWHM}=30$ d) / FRED | 0.482 / 0.558 | < 0.0439 / < 0.0489 | < 0.1208 / < 0.1290 |
| **Precursor color** | $g - r = +0.5$ / $+1.0$ | 0.503 / 0.521 | < 0.0450 / < 0.0458 | < 0.1254 / < 0.1272 |
| **Noise & Cosmology** | Empirical bootstrap / Planck 2013 | 0.458 / 0.460 | < 0.0425 / < 0.0423 | < 0.1182 / < 0.1186 |
| **SNR threshold** | $\mathrm{SNR} \ge 4.5 / 5.5 / 6.0$ | 0.432 / 0.488 / 0.513 | < 0.040 / 0.044 / 0.046 | < 0.114 / 0.123 / 0.128 |
| **LF slope $\alpha_{\rm LF}$** | $\alpha = 0.0 / 0.24 / 0.41$ | 0.339 / 0.429 / 0.497 | < 0.035 / 0.041 / 0.045 | < 0.101 / 0.114 / 0.123 |
| **Prior & $p_{\rm FA}$** | $\mathrm{Beta}(1,1)$ / $\mathrm{Beta}(0.1,1)$ / $p_{\rm FA}=0.028$ | 0.462 / 0.439 / 0.430 | < 0.065 / < 0.013 / < 0.044 | < 0.174 / < 0.036 / < 0.122 |
| **B23 candidates** | +`SN 2019mge` only (Flash II) | 0.461 | < 0.0424 ($k=0$) | $k=1$: **7.3%** (UL **< 23.0%**) |
| | Diff-img vetted: +`2019mge` + `2020ykb` (`19ewb` rej.) | 0.461 | $k=1$: **2.6%** (UL **< 8.5%**) | $k=1$: **7.3%** (UL **< 23.0%**) |
| | All raw unvetted B23 (`19ewb+20ykb+19mge`) | 0.461 | $k=2$: **4.8%** (UL **< 11.9%**) | $k=1$: **7.3%** (UL **< 23.0%**) |
| | +S21 cand `SN 2020cxu` (IIn) | 0.494 (0.387–0.613) | < 0.0424 | < 0.1183 |
| **Volume-matched** | Nearby $\epsilon(-14) \ge 0.25$ ($N_{\rm IIn}=16$) | **0.1155** (0.042–0.242) | < 0.0702 ($N=36$) | < 0.1612 ($N=18$) |

---

## 3. Pillar 2: Quantitative Physical Mechanism Budgets with Independent Bounds

### 3.1 Audited Observed Precursor Catalog & Deep Non-Detection Anchors

We compiled `33` confirmed precursors (`25` IIn, `4` Ibn, `2` transitional Ibn/IIn, `1` broad-lined Type Ic `SN 2026gzf`, and `1` Flash SN II `SN 2020tlf`) plus `1` difference-image-confirmed nuclear candidate (`SN 2019mge`) strictly from opened primary papers and VizieR `J/ApJ/907/99` Table 4 ([audited_precursors_catalog.csv](file://data/audited_precursors_catalog.csv)), flagging published bolometric events (`SN 2020tlf`, `SN 2020pvb`, `SN 2025kzr`) vs single-band optical measurements ($\mathrm{BC} \in \{1.0, 1.5, 2.0, 3.0\}$). Multi-episode events like `SN 2019mom` are tested conservatively in M1 against their brightest-episode onset time ($t_{\rm peak,onset} = 6.5$ d $\le 45$ d shell-merger cap), and `SN 2026gzf`'s Pan-STARRS1 magnitudes are lower limits due to unknown quiescent reference flux (Chen et al. 2026 Sec. 5.4). Deep nearby non-detections (`SN 2023ixf`, Dong et al. 2023; `SN 2024ggi`, Géron et al. 2026; `SN 2022ablq`, Pellegrino et al. 2024) anchor the optically quiet faint end.

### 3.2 First-Principles Evaluation of Four Mechanisms (Independent M4a & M4b Derivation)

We evaluate every confirmed precursor across four physically parameterized models ([run_physics_budget.py](file://code/run_physics_budget.py), [physics_per_event_eval.csv](file://results/physics_per_event_eval.csv), [physics_sensitivity_table.csv](file://results/physics_sensitivity_table.csv), [fig3_physics_energy_luminosity_budget.png](file://figures/fig3_physics_energy_luminosity_budget.png)):

1. **M1 — Wave-Driven Heating** (Wu & Fuller 2021, 2022; Leung et al. 2021): $E_{\rm wave} \le 10^{47}\,\mathrm{erg}$ ($0.1\text{–}10$ yr O/Ne burning; $L_{\rm rad} \le 4\times 10^{39}\,\mathrm{erg\,s^{-1}}$ RSG, $\le 8\times 10^{39}$ stripped) and $\le 10^{48}\,\mathrm{erg}$ ($<45$ d high-mass convective shell mergers; $L_{\rm rad} \le 1.5\text{–}3\times 10^{40}\,\mathrm{erg\,s^{-1}}$).
2. **M2 — Pure Single-Star Impulsive Eruption / Steady Wind** (Matsumoto & Metzger 2022; Tsuna et al. 2024 Eq. 5; Zha & Lin 2026): H-rich single eruptions capped at $L \le 1.5\times 10^{41}\,\mathrm{erg\,s^{-1}}$, $E_{\rm rad} \le 1.5\times 10^{48}\,\mathrm{erg}$, $\Delta t \le 250$ d; compact stripped stars cool adiabatically in $\Delta t \le 5$ d ($E_{\rm rad} \le 10^{46}\,\mathrm{erg}$).
3. **M3 — Eruption–CSM Shock Interaction** (Inoue & Maeda 2026; Matsumoto & Metzger 2022 Sec. 5): Eruptive shell colliding with dense CSM radiates $E_{\rm bol} = \epsilon_{\rm sh} E_{\rm kin}$ up to $L \le 1.5\text{–}3\times 10^{42}\,\mathrm{erg\,s^{-1}}$ over $\Delta t = 5\text{–}150$ d (compact WR/He, $E_{\rm kin} \le 10^{49}\,\mathrm{erg}$) or $5\text{–}365$ d (H-rich LBV IIn, $E_{\rm kin} \le 5\times 10^{49}\,\mathrm{erg}$), failing sustained multi-year ($>365$ d) precursors and requiring a non-wave inner trigger.
4. **M4 — Binary Compact-Object Accretion & Inspiral (Derived Independently of the Catalog):** Rather than imposing a catalog-tuned $3\times 10^{49}\,\mathrm{erg}$ cap, we derive M4's physical ceilings directly from the governing equations of **Tsuna et al. (2024, `2401.02389` Eqs. 7–18)** and **Tsuna, MacLeod & Villar (2026, `2607.20599` Eqs. 7–19 & 35–41)** prior to evaluating the catalog:
   - **M4a (Detached-Binary Bondi-Capture Disk Wind; Table 5):** For fiducial detached binaries ($M_\bullet \le 10\,M_\odot$, $a_{\rm bin} \ge 3\,R_*$, $M_{\rm CSM} \le 0.3\,M_\odot$, $\xi=1.5, p=0.5$), Eqs. (7)–(18) yield a maximum wind energy of **$E_{\rm wind,max} = 9.79\times 10^{48}\,\mathrm{erg}$** (Extended He + $10\,M_\odot$ BH; $5.30\times 10^{48}\,\mathrm{erg}$ for RSG + $10\,M_\odot$ BH at $3\,R_*$ — using composition-matched Table 5 caps gives the identical **25/33** since no H-rich event lies between $5.30\times 10^{48}$ and $9.79\times 10^{48}\,\mathrm{erg}$), $L_{\rm rad} \le 2\times 10^{42}\,\mathrm{erg\,s^{-1}}$, and single-episode $\Delta t \le 365$ d. A continuous dense parameter-space sweep over detached H-rich RSGs ($M_\star \in [10, 25]\,M_\odot, R_\star \in [200, 1000]\,R_\odot, a_{\rm bin} \ge \max(3\,R_\star, 1.2\,a_{\rm RL}), r_{\rm B}/a_{\rm bin} \le 0.5, f_{\rm cap} \le 0.5, M_{\rm CSM} \le 0.3\,M_\odot$; `continuous_m4_envelope_and_sensitivity` in [physics_budget_summary.json](file://results/physics_budget_summary.json)) confirms a continuous supremum of **$9.89\times 10^{48}\,\mathrm{erg}$** at $p=0.5$ ($7.19\times 10^{48}\,\mathrm{erg}$ at $p=0.6$ $\to$ identical **25/33** M4a and **28/33** union; $1.34\times 10^{49}\,\mathrm{erg}$ at $p=0.4$ $\to$ 27/33 M4a and 30/33 union), verifying our bounds are not artifacts of discrete Table 5 sampling.
   - **M4b (Runaway Unstable Mass Transfer / CO Inspiral; Table 6):** For multi-year ($\Delta t > 365$ d) continuous/brightening precursors, Tsuna et al. (2026) couple dynamical mass transfer $|\dot{M}_*(t)| \propto (t_m - t)^{-\delta}$ ($\delta = 1.4$) to Lu et al. (2023) L2-overflow-capped disk feeding ($\dot{M}_{\rm acc} \le 10^{-2}(M_\bullet/10\,M_\odot)\,M_\odot\,\mathrm{yr}^{-1}$ for H-rich; $2\times$ higher for H-poor due to lower opacity), giving inner disk-wind power (Eq. 38)
     $$L_{\rm in} = \frac{G M_\bullet \dot{M}_{\rm acc}}{2 r_{\rm ISCO}}\left[\left(\frac{r_{\rm ISCO}}{r_{\rm outflow}}\right)^{1/2} - \frac{r_{\rm ISCO}}{r_{\rm outflow}}\right], \qquad r_{\rm outflow} = \min(r_{\rm sph}, r_{\rm disk}),$$
     and wind-reprocessed radiative luminosity $L_{\rm rad} \approx \frac{1}{2} f_{\rm L2} L_{\rm in} (r_{\rm in}/r_{\rm tr})^{2/3}$ (Eqs. 18–19, 41). Integrating directly over each multi-year event's duration $\Delta t$ for a **fiducial spinless $10\,M_\odot$ BH** yields **$E_{\rm rad,4yr} \le 8.48\times 10^{48}\,\mathrm{erg}$** ($L_{\rm in,max} \le 2.7\times 10^{41}\,\mathrm{erg\,s^{-1}}$, spherical $L_{\rm rad,max} \le 8.1\times 10^{40}\,\mathrm{erg\,s^{-1}}$; varying $\delta \in [1.0, 1.8]$ shifts $E_{\rm rad,4yr}$ only over $6.97\text{–}8.82\times 10^{48}\,\mathrm{erg}$, keeping `SN 2023zkd` $3.4\text{–}4.3\times$ over cap) for H-rich donors and **$E_{\rm rad,4yr} \le 1.06\times 10^{49}\,\mathrm{erg}$** (up to **$2.68\times 10^{49}\,\mathrm{erg}$** over 12 yr) for He/WR donors.
   - **M4-ext (Extended Parameter Regime — Assumption):** Scaling Tables 5–6 to low-metallicity $20\text{–}30\,M_\odot$ BHs and $M_{\rm CSM} \sim 1\,M_\odot$ LBV shells gives $E_{\rm wind} = 3.13\times 10^{49}\,\mathrm{erg}$ (Bondi capture) and 4-yr H-rich inspiral $E_{\rm rad} = 1.95\times 10^{49}\,\mathrm{erg}$ ($E_{\rm in} = 6.95\times 10^{49}\,\mathrm{erg}$). Even at the strict optical lower limit ($\mathrm{BC}=1.0$, zero bolometric correction), fiducial spinless $10\,M_\odot$ BH bounds still fail `SN 2023zkd` ($2.48\times$ over cap) and `SN 2019aafe` ($1.02\times$). Accommodating `SN 2023zkd` ($E_{\rm bol} = 3.0\times 10^{49}\,\mathrm{erg}$ at $\mathrm{BC}=1.5$) additionally requires assuming a spinning-BH jet, $>30\,M_\odot$ BH, or higher radiative efficiency than spherical trapping — independently confirming Tsuna et al. (2026, Sec. 4.1).

**Table 5: First-Principles Tsuna et al. (2024) Eqs. (7)–(18) Binary CO Bondi-Capture Grid ($\xi=1.5, p=0.5$).** *For compact progenitors with $t_\bullet \ll t_{\rm diff}$, radiative diffusion smears $L_{\rm wind}$ over $t_{\rm diff} \gg t_\bullet$ while conserving the order-of-magnitude energy budget.*

| Binary Configuration (Regime) | $v_{\rm esc}$ ($\mathrm{km\,s^{-1}}$) | $t_\bullet$ (d) | Trigger $E_{\rm kin,0}$ (erg) | Peak $L_{\rm wind}$ ($\mathrm{erg\,s^{-1}}$) | Total $E_{\rm wind}$ (erg) | Amplification $E_{\rm wind}/E_{\rm kin,0}$ |
|---|---:|---:|---:|---:|---:|---:|
| RSG ($15\,M_\odot, 500\,R_\odot$) + BH ($10\,M_\odot$, $5 R_\star$, $0.1 M_\odot$) *(fiducial)* | 107.0 | 125.4 | $1.14\times 10^{46}$ | $2.00\times 10^{41}$ | $1.08\times 10^{48}$ | **95.2$\times$** |
| RSG ($15\,M_\odot, 500\,R_\odot$) + BH ($10\,M_\odot$, $3 R_\star$, $0.3 M_\odot$) *(fiducial)* | 107.0 | 75.3 | $3.41\times 10^{46}$ | $1.63\times 10^{42}$ | $5.30\times 10^{48}$ | **155.3$\times$** |
| RSG ($15\,M_\odot, 500\,R_\odot$) + NS ($1.4\,M_\odot$, $5 R_\star$, $0.1 M_\odot$) *(fiducial)* | 107.0 | 125.4 | $1.14\times 10^{46}$ | $1.90\times 10^{40}$ | $1.03\times 10^{47}$ | **9.1$\times$** |
| Extended He ($3.5\,M_\odot, 30\,R_\odot$) + BH ($10\,M_\odot$, $5 R_\star$, $0.1 M_\odot$) *(fiducial)* | 211.0 | 3.8 | $4.43\times 10^{46}$ | $5.94\times 10^{43}$ | **$9.79\times 10^{48}$** | **221.3$\times$** |
| Compact WR ($10\,M_\odot, 3\,R_\odot$) + BH ($10\,M_\odot$, $5 R_\star$, $0.05 M_\odot$) *(fiducial)* | 1127.7 | 0.1 | $6.32\times 10^{47}$ | $1.86\times 10^{45}$ *(diffused)* | $5.74\times 10^{48}$ | **9.1$\times$** |
| Compact WR ($10\,M_\odot, 3\,R_\odot$) + NS ($1.4\,M_\odot$, $5 R_\star$, $0.05 M_\odot$) *(fiducial)* | 1127.7 | 0.1 | $6.32\times 10^{47}$ | $0$ ($r_{\rm disk} < r_{\rm in}$) | $0$ | **0.0$\times$ (no disk)** |
| Massive RSG/LBV ($30\,M_\odot, 500\,R_\odot$) + BH ($10\,M_\odot$, $3 R_\star$, $1.0 M_\odot$) *(extended)* | 151.3 | 53.2 | $2.28\times 10^{47}$ | $5.06\times 10^{42}$ | $1.16\times 10^{49}$ | 51.1$\times$ |
| Massive RSG/LBV ($30\,M_\odot, 300\,R_\odot$) + Heavy BH ($20\,M_\odot$, $3 R_\star$, $1.0 M_\odot$) *(extended)* | 195.3 | 24.7 | $3.79\times 10^{47}$ | $2.93\times 10^{43}$ | $3.13\times 10^{49}$ | 82.6$\times$ |

**Table 6: First-Principles Tsuna, MacLeod & Villar (2026) Eqs. (7)–(19) & (35)–(41) Runaway Mass-Transfer / Inspiral Grid ($\delta = 1.4$).**

| Binary Configuration (Regime) | Dur (yr) | $a_{\rm bin}$ ($R_\odot$) | $L_{\rm in,max}$ ($\mathrm{erg\,s^{-1}}$) | $L_{\rm rad,max}$ ($\mathrm{erg\,s^{-1}}$) | Total $E_{\rm in}$ (erg) | Radiated $E_{\rm rad}$ (erg) |
|---|---:|---:|---:|---:|---:|---:|
| HG/RSG ($30\,M_\odot, 100\,R_\odot$) + $10\,M_\odot$ BH *(fiducial)* | 4.0 | 210 | $1.86\times 10^{41}$ | $6.78\times 10^{40}$ | $2.34\times 10^{49}$ | $6.99\times 10^{48}$ |
| RSG ($15\,M_\odot, 500\,R_\odot$) + $10\,M_\odot$ BH *(fiducial)* | 4.0 | 1206 | $1.86\times 10^{41}$ | $8.12\times 10^{40}$ | $2.26\times 10^{49}$ | **$8.48\times 10^{48}$** |
| He star ($5\,M_\odot, 30\,R_\odot$) + $1.4\,M_\odot$ NS *(fiducial)* | 4.0 | 61 | $4.79\times 10^{40}$ | $1.89\times 10^{40}$ | $6.04\times 10^{48}$ | $1.94\times 10^{48}$ |
| He star ($5\,M_\odot, 30\,R_\odot$) + $10\,M_\odot$ BH *(fiducial)* | 4.0 | 94 | $3.42\times 10^{41}$ | $1.04\times 10^{41}$ | $4.31\times 10^{49}$ | **$1.06\times 10^{49}$** |
| Compact He/WR ($10\,M_\odot, 10\,R_\odot$) + $10\,M_\odot$ BH *(fiducial)* | 12.0 | 26 | $5.83\times 10^{41}$ | $1.20\times 10^{41}$ | $1.32\times 10^{50}$ | **$2.68\times 10^{49}$** |
| Low-$Z$ HG ($40\,M_\odot, 100\,R_\odot$) + $25\,M_\odot$ BH *(extended)* | 4.0 | 238 | $4.64\times 10^{41}$ | $1.47\times 10^{41}$ | $5.84\times 10^{49}$ | $1.40\times 10^{49}$ |
| Low-$Z$ RSG ($40\,M_\odot, 300\,R_\odot$) + $30\,M_\odot$ BH *(extended)* | 4.0 | 742 | $5.57\times 10^{41}$ | $2.07\times 10^{41}$ | $6.95\times 10^{49}$ | **$1.95\times 10^{49}$** |

**Table 7: Quantitative Mechanism Feasibility Across 33 Audited Confirmed Precursors (Independent Bounds).**

| Mechanism | Baseline ($\mathrm{BC}=1.5, \epsilon_w=0.2, \epsilon_s=0.3$) | IIn ($N=25$) | Ibn ($N=4$) | Ibn/IIn ($N=2$) | Ic-bl ($N=1$) | Flash II ($N=1$) | Sensitivity ($\mathrm{BC}\in[1,3], \epsilon\in[0.1,0.5]$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **M1: Wave Heating** | **0 / 33 (0.0%)** *(med. $47.7\times$ E, $24.0\times$ L shortfall)* | 0/25 | 0/4 | 0/2 | 0/1 | 0/1 | **0.0% across ALL 12 cells** |
| **M2: Pure Single-Star Eruption** | **9 / 33 (27.3%)** | 8/25 | 0/4 | 0/2 | 0/1 | 1/1 | 15.2% – 30.3% |
| **M3: Eruption–CSM Shock** | **27 / 33 (81.8%)** *(needs non-wave trigger)* | 22/25 | 3/4 | 1/2 | 0/1 | 1/1 | 63.6% – 84.8% |
| **M4a: Bondi Capture (Table 5, $\le 9.8\times 10^{48}$ erg, $\le 365$ d)** | **25 / 33 (75.8%)** *(28/33 by energy alone; 24/33 at $\eta_{\rm rad}=0.5$)* | 19/25 | 3/4 | 2/2 | 0/1 | 1/1 | 72.7% – 81.8% |
| **M4a $\cup$ M4b: Fiducial Spinless $10\,M_\odot$ BH (Tables 5–6)** | **28 / 33 (84.8%)** *(27/33 under strict spherical $L_{\rm rad}$)* | 20/25 | 4/4 | 2/2 | 1/1 | 1/1 | 72.7% – 93.9% |
| **M4-ext: Extended ($20\text{–}30\,M_\odot$ BH / $1\,M_\odot$ LBV shell)** *(assumption)* | **32 / 33 (97.0%)** *(33/33 only w/ spinning-BH jet for `2023zkd`)* | 24/25 | 4/4 | 2/2 | 1/1 | 1/1 | 93.9% – 97.0% *(97–100% w/ jet)* |

**Volumetric Rate Consistency (Pillar 1 $\leftrightarrow$ Pillar 2, Final Year, $M_r \le -14$):** Weighting by local CCSN subtype fractions ($\sim 6\%$ IIn, $\sim 1\%$ Ibn, $\sim 45\%$ non-flash II, $\sim 25\%$ flash II) yields a Type IIn volumetric bright-precursor rate of **$1.94\%$** ($68\%$ CI: $1.57\text{–}2.34\%$, preferred 2D Poisson; $2.76\%$ [$2.14\text{–}3.46\%$] 1D uniform-t; $0.69\%$ [$0.25\text{–}1.45\%$] volume-matched nearby), with Ibn $< 0.39\%$. Non-flash SNe II contribute **$< 1.91\%$** (strict $k=0$, LF-weighted; $< 3.41\%$ boundary) or **$< 3.81\%$** counting ambiguous `SN 2020ykb` ($< 5.37\%$ unvetted), while Flash SNe II contribute **$< 2.96\%$** (strict $k=0$) or **$< 5.74\%$** counting difference-image-confirmed `SN 2019mge` ([fig4_sensitivity_and_volumetric_budget.png](file://figures/fig4_sensitivity_and_volumetric_budget.png)). The Type IIn contribution ($\sim 1\text{–}2\%$ of all CCSNe) matches the predicted $\sim 1\text{–}10\%$ close-binary CO companion rate (Tsuna et al. 2024 Sec. V.1), though counting `SN 2019mge` and `SN 2020ykb` relaxes the normal/flash SN II volumetric ceilings to $\sim 4\text{–}6\%$ each.

---

## 4. Exact Scope, Limitations, and What Remains Open

1. **Remaining Candidate Ambiguities After Difference-Image Vetting:**
   - While IRSA ZTF difference imaging definitively removes `SN 2019ewb` as a $1.92''$ host-subtraction dipole, `SN 2019mge` remains ambiguous at ZTF resolution between a genuine Flash SN II precursor and a coincidental nuclear flare ($0.14\text{–}0.17''$ from the host core), and `SN 2020ykb` remains ambiguous between an ~8 d precursor shelf and an early slow SN rise. **Quantitative upper limits, Bayes factors, and volumetric bounds are NOT invariant under counting these two confirmed transients** (limits double from $4.2\%$ to $8.5\%$ for non-flash II and from $11.8\%$ to $23.0\%$ for flash II in `W365`), so both sets are reported throughout.
2. **Distant/Small Subtypes & Malmquist Luminosity Selection:**
   - `SLSN-II` ($N=25, z_{\rm med}=0.222$) and `Ia-CSM` ($N=7$) are unconstrained at $M_r \ge -15$; `SN Ibn` ($N=12$) and `SN IIb` ($N=10$) have weak final-year limits ($< 38.8\%$ and $< 40.9\%$ LF-weighted).
   - Our nearby volume-matched Type IIn subset ($\epsilon(-14) \ge 0.25$, $N=16$, $z \lesssim 0.028$) gives a lower fraction ($11.6\%$ [$4.2\text{–}24.2\%$]) than the full flux-limited sample ($32.4\%$ 2D Poisson), mirroring Strotjohann et al. (2021) Fig. 9 and explaining why S21's nearby $N=4$ Fig. 8 estimate ($25\%$) lies below our full-sample $M \le -13$ extrapolations.
3. **Physical Model Boundaries & Open Questions (`verdict = partial`):**
   - Local host/CSM dust extinction is unmodeled in optical precursor fluxes (correcting for it would further increase true luminosities and worsen M1/M2 deficits).
   - Under independent fiducial spinless $10\,M_\odot$ BH bounds, binary accretion/inspiral accommodates **28/33 (84.8%)** confirmed precursors (25/33 for Bondi capture alone), leaving 5 extreme events (`SN 2023zkd`, `SN 2023vbg`, `SN 2019aafe`, `SN 2019vkl`, `SN 2019zrk`) that require extended parameters ($20\text{–}30\,M_\odot$ low-$Z$ BHs, $M_{\rm CSM} \sim 1\,M_\odot$ LBV shells, and/or spinning-BH jets) or non-binary mechanisms.
   - Optical photometry alone cannot break the degeneracy between non-wave inner nuclear-burning/shell-merger shock triggers (M3) and compact-object accretion (M4a) for individual months-long Type IIn outbursts; LSST-scale volume-complete samples plus pre-SN X-ray/radio/NIR monitoring and post-SN companion searches remain necessary.

---

## 5. Reproducibility & File Inventory

All code, compact offline-reproducible data (`3.2 MB` total, including `132 KB` coadded ZTF difference-image stamps), result tables, and summary figures reside in this submission folder:

- **One-Command Deterministic CLI Reproduction (1 CPU thread, ~2 min runtime, offline-ready):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/run_all.py --skip-build --n-inj 200
  ```
  *(Pass `--refetch` without `--skip-build` to rebuild forced photometry from VizieR CfA `J/ApJ/907/99` + `J/ApJ/952/119`; pass `--refetch-diffimg` to re-download raw ZTF difference-image cutouts directly from IRSA IBE.)*
- **Code:** [build_master_catalog.py](file://code/build_master_catalog.py), [vet_b23_diffimages.py](file://code/vet_b23_diffimages.py), [run_precursor_rates.py](file://code/run_precursor_rates.py), [run_physics_budget.py](file://code/run_physics_budget.py), [make_figures.py](file://code/make_figures.py), [run_all.py](file://code/run_all.py).
- **Data:** [master_sn_catalog.csv](file://data/master_sn_catalog.csv), [unified_pre_lc.parquet](file://data/unified_pre_lc.parquet), [b23_ebv_sf11.csv](file://data/b23_ebv_sf11.csv), [s21_table4.csv](file://data/s21_table4.csv), [audited_precursors_catalog.csv](file://data/audited_precursors_catalog.csv), [b23_diffimg_stamps.npz](file://data/b23_diffimg_stamps.npz), [sn2019mge_diffimg_lc.csv](file://data/sn2019mge_diffimg_lc.csv), [sn2019ewb_diffimg_epochs.csv](file://data/sn2019ewb_diffimg_epochs.csv), [sn2020ykb_diffimg_lc.csv](file://data/sn2020ykb_diffimg_lc.csv).
- **Results:** [precursor_rates_summary.json](file://results/precursor_rates_summary.json), [subtype_occurrence_fractions.csv](file://results/subtype_occurrence_fractions.csv), [differential_mag_rates.csv](file://results/differential_mag_rates.csv), [subtype_contrasts.csv](file://results/subtype_contrasts.csv), [b23_candidate_limits.csv](file://results/b23_candidate_limits.csv), [strotjohann21_comparison.csv](file://results/strotjohann21_comparison.csv), [b23_diffimg_vetting.csv](file://results/b23_diffimg_vetting.csv), [b23_diffimg_vetting.json](file://results/b23_diffimg_vetting.json), [convergence_and_sensitivity.csv](file://results/convergence_and_sensitivity.csv), [detected_precursors_audit.csv](file://results/detected_precursors_audit.csv), [calibration_validation.json](file://results/calibration_validation.json), [physics_budget_summary.json](file://results/physics_budget_summary.json), [physics_per_event_eval.csv](file://results/physics_per_event_eval.csv), [physics_sensitivity_table.csv](file://results/physics_sensitivity_table.csv).
- **Figures:** [fig1_subtype_occurrence_fractions.png](file://figures/fig1_subtype_occurrence_fractions.png), [fig2_iin_2d_evolution_and_sn2019mge.png](file://figures/fig2_iin_2d_evolution_and_sn2019mge.png), [fig3_physics_energy_luminosity_budget.png](file://figures/fig3_physics_energy_luminosity_budget.png), [fig4_sensitivity_and_volumetric_budget.png](file://figures/fig4_sensitivity_and_volumetric_budget.png), [fig5_b23_diffimg_vetting.png](file://figures/fig5_b23_diffimg_vetting.png).

---

## 6. Primary References

- Bruch et al. (2023), *ApJ* 952, 119, `arXiv:2212.03313` (VizieR `J/ApJ/952/119`)
- Cai et al. (2026), *A&A*, `arXiv:2605.25823` (SN 2022pda)
- Chen et al. (2026), `arXiv:2606.10009` (SN 2026gzf Ic-bl decadal precursor)
- de Wet et al. (2026), *A&A*, `arXiv:2606.18962` / `doi:10.1051/0004-6361/202661498` (SN 2025kzr)
- Dong et al. (2023), *ApJ* 957, 28, `arXiv:2307.02539` (SN 2023ixf precursor limits)
- Dong et al. (2024), *ApJ*, `arXiv:2405.04583` (SN 2023fyq)
- Elias-Rosa et al. (2024), *A&A*, `arXiv:2402.02924` (SN 2020pvb)
- Fuller (2017), *MNRAS* 470, 1642, `arXiv:1704.08696`; Fuller & Ro (2018), *MNRAS* 476, 1853, `arXiv:1710.04251`
- Gagliano & Berger (2024), *ApJ*, `arXiv:2408.13314` (LSST precursor prospects)
- Gagliano et al. (2025), *ApJ* 989, 182, `arXiv:2502.19469` (SN 2023zkd)
- Géron et al. (2026), `arXiv:2609.31844` (SN 2024ggi precursor limits)
- Goto et al. (2025), *ApJ*, `arXiv:2504.15988` (SN 2023vbg)
- Inoue & Maeda (2026), `arXiv:2612.27554` (shock-powered Ibn precursors)
- Jacobson-Galán et al. (2022), *ApJ* 924, 15, `arXiv:2109.12136` (SN 2020tlf)
- Leung, Wu & Fuller (2021), *ApJ* 923, 41, `arXiv:2110.01565`
- Lu, Fuller, Quataert & Bonnerot (2023), *MNRAS* 519, 1409, `doi:10.1093/mnras/stac3621` (L2 overflow in super-Eddington binary mass transfer)
- Matsumoto & Metzger (2022), *ApJ* 936, 114, `arXiv:2206.08377`
- Ofek et al. (2014), *ApJ* 789, 104, `arXiv:1401.5468`
- Pastorello & Fraser (2019), *Nat. Astron.* 3, 676, `arXiv:1908.02323`
- Pellegrino et al. (2024), *ApJ*, `arXiv:2407.18291` (SN 2022ablq)
- Piro & Lu (2020), *ApJ* 894, 2, `doi:10.3847/1538-4357/ab83f6`
- Reguitti et al. (2024), *A&A*, `arXiv:2403.10398` (27 nearby SNe IIn)
- Shiode & Quataert (2014), *ApJ* 780, 96, `arXiv:1308.5978`
- Strotjohann et al. (2021), *ApJ* 907, 99, `arXiv:2010.11196` (VizieR `J/ApJ/907/99`)
- Tsuna, Matsumoto, Wu & Fuller (2024), *ApJ* 966, 30, `arXiv:2401.02389`
- Tsuna, Macleod & Villar (2026), `arXiv:2607.20599`
- Wu & Fuller (2021), *ApJ* 906, 3, `arXiv:2011.05453`; Wu & Fuller (2022), *ApJ* 930, 119, `arXiv:2205.03319`
- Zha & Lin (2026), *ApJ*, `arXiv:2601.09063`
