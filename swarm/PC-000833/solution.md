# Predicting Immersion-Freezing Ice-Nucleating Aerosol in Mixed-Phase Clouds and High-Latitude Cold-Air Outbreaks (PC-000833)

*(Proposed verdict: `partial` — harmonizes and cross-validates polar spectral INP predictions and observationally anchored species decompositions across 71–83 °N and 71–72 °S, without running a global 3D CTM or dynamically predicting global aerosol loadings.)*

## Summary Claim

Using 344 unique aerosol filter samples (7,309 sample × 1 K temperature bins; 4,013 uncensored positive, 3,285 left-censored, and 11 right-censored observations) harmonized from four open PANGAEA polar archives spanning 71–83 °N and 71–72 °S across all four seasons, we construct and cross-validate a **four-component, Poisson-saturated, Tobit left-censored immersion-freezing INP model** combining K-feldspar mineral dust (`D_min`, Atkinson et al. 2013), shallow-slope soil-organic dust (`D_org`, Herbert et al. 2025), sea spray aerosol (`SSA`, McCluskey et al. 2018a/b), and a saturating warm-temperature biological/proteinaceous pool (`BIO`, sigmoid fixed *a priori* at `T_mid = −12.0 °C`, steepness `0.65 K⁻¹`).

Key quantitative results (all strictly out-of-sample unless marked in-sample):
1. **Temperature-spectrum skill vs. published global-model benchmark:** In 5-fold sample-blocked CV, we evaluate **both** the prior-regularized model (`Full_4comp`, `prior_ssa ± 0.5 dex`, which converges to `S_SSA = 84.0 µm² cm⁻³` on Arctic coastal data) **and** the **physically anchored model (`Full_4comp_fixedSSA`, `S_SSA = 9.22 µm² cm⁻³` from COMBLE-MIP Zeppelin `PSD_ZSM` for Arctic coastal, `12.0` for PS106, `0.15` illustrative for Neumayer III)** used in Tables 3–4:
   - `Full_4comp_fixedSSA`: `RMSE = 0.646 dex` (`MBE = −0.204`, `ΔP_bias = −4.54 K`) on Arctic coastal (Wex et al. 2019), `0.563 dex` (`−0.165`, `−2.68 K`, 97.5% ≤ 3×LOD) on PS106 shipborne (Hartmann et al. 2020), and `0.842 dex` (`−0.156`, `−0.13 K`, 76.4% ≤ 3×LOD) on Neumayer III INDA+LINA (Eckermann et al. 2025, −32 to −4 °C).
   - `Full_4comp` (prior-regularized, free `S_SSA`): `0.640 / 0.562 / 0.849 dex` (`ΔP_bias = −2.62 / −2.69 / −0.00 K`).
   - Single-species K-feldspar alone gives `1.388 / 1.359 / 1.455 dex` (`ΔP_bias = −16.45 / −14.08 / −11.56 K`), reproducing the warm-T negative bias in UKESM1 (Herbert et al. 2025 Table 1: Arctic `1.85 dex` Harrison 2019, `1.10 dex` optimized).
2. **Cross-region, cross-season, and cross-campaign generalization (`Full_4comp_fixedSSA`):** Trained solely on Arctic coastal stations, the anchored model predicts **PS106 shipborne Arctic Ocean** spectra with `RMSE = 0.641 dex` (`MBE = −0.001`, `0.579 dex` for `T ≤ −18 °C`, 98.5% ≤ 3×LOD; prior-regularized: `0.564`, `0.467` for `T ≤ −18 °C`) and **PAMARCMiP 2018 spring airborne CAO-season** flights with `RMSE = 0.556 dex` (`MBE = −0.270`, `ΔP_bias = −1.74 K`, 93.2% ≤ 3×LOD; prior-regularized: `0.558`, `ΔP_bias = +0.52 K`). Leave-one-station-out RMSE (`fixedSSA`) is `0.601–0.690 dex` (Alert `0.683`, Ny-Ålesund `0.690`, Utqiagvik `0.637`, Villum `0.601`); leave-one-season-out RMSE is `0.554` (MAM), `0.644` (DJF), `0.665` (SON), and `0.845` (JJA, `MBE = −0.727` — exposing the boreal-summer bioaerosol pulse).
3. **Detection-floor (left-censoring) bias quantified:** Low-volume shipborne PS106 filters show only 17.1% (31/181) detection at −10 °C and 42.5% (77/181) at −15 °C (median frozen fraction `f_ice = 0.0111 ≈ 1/90` droplets at −10 °C). Naive positive-only fitting overpredicts Arctic Ocean `N_INP` by **`+0.60 dex` (4.0×)** at −10 °C (`−2.76` vs. Tobit `−3.37 log₁₀ L⁻¹`), **`+0.60 dex`** at −12 °C, and **`+0.51 dex`** at −15 °C, vanishing by −20 °C (`+0.09 dex`) and −25 °C (`0.00 dex`).
4. **Identifiability, profile likelihood, and species decomposition:** Affine functions of `T` always have `|r| = 1` in `log₁₀` space; the meaningful identifiability diagnostics are the normalized linear-space design-matrix condition number on −23 to −2 °C (**`cond = 122.73`**) and the profile likelihood over `S_SSA`. On `Arctic_Coastal_ALL`, the unconstrained MLE peaks at `S_SSA = 86.81 µm² cm⁻³` (`S_dm = 0`, `S_do = 0`, `A_bio = 1.67×10⁻³ L⁻¹`, `NLL = 1295.16`), reflecting that the observed cold-tail slope (~`−0.23 dex K⁻¹`) matches McCluskey (2018) / Ullrich (2017) more closely than steep Atkinson (2013) K-feldspar (`−0.451 dex K⁻¹`). Fixing `S_SSA = 9.22 µm² cm⁻³` (Zeppelin `PSD_ZSM`) incurs **`2ΔNLL = +39.51`** (`~6.3σ` statistical tension; `+23.80` at `S_SSA = 30.0`, `+33.00` at `17.45`, `+44.64` at `3.0`), demonstrating genuine tension between the observed cold-tail slope, measured `S_SSA`, and steep K-feldspar. Anchored species decompositions:
   - **Background Arctic coastal (annual, `S_SSA = 9.22 µm² cm⁻³`):** at −15 °C, `BIO` accounts for **92.6%** (`A_bio` rises 4.0× from DJF `1.32×10⁻³` to JJA `5.27×10⁻³ L⁻¹`), `SSA` **4.5%**, and dust **2.9%** (sums to 100.0%); at −20 °C, dust (`D_min + D_org`) accounts for **74.6%** (95% bootstrap CI `[62.4%, 83.4%]`), `SSA` **10.0%** (`[6.9%, 14.0%]`), and `BIO` 15.4% (`S_SSA` bracket `3–30 µm² cm⁻³` shifts −20 °C dust to `45.5%–82.1%` and SSA to `3.1%–37.7%`).
   - **Spring Norwegian/Barents Sea CAO (COMBLE-MIP, Andenes CAO `S_SSA = 17.45 µm² cm⁻³`):** at −20 °C, total `N_INP = 10⁻¹·⁹⁶ L⁻¹` (63% dust, 24% SSA, 13% bio), rising to `10⁻¹·⁸¹ L⁻¹` (45% dust, 45% SSA, 10% bio) under an illustrative **2.67×** total SSA concentration scaling (scaling both Mode 2+3 by `(20/15)^3.41 = 2.67×`, noting Jaeglé 2011 scales emission *flux* rather than equilibrium concentration), and to `10⁻¹·⁴¹ L⁻¹` (89% dust, 7% SSA, 4% bio) during a 5× high-latitude dust plume.
   - **Antarctic coast (Neumayer III, illustrative INP-constrained `S_SSA = 0.15 µm² cm⁻³` — no Antarctic PSD cited):** INP concentrations are ~2.5 orders of magnitude lower than the Arctic (`10⁻⁴·⁹² L⁻¹` at −15 °C, `10⁻⁴·³⁴ L⁻¹` at −20 °C). Across `S_SSA = 0.05–0.50 µm² cm⁻³`, RMSE stays flat (`0.823–0.834 dex`) while −20 °C dust fraction swings from `44.7%` to `0.3%` and SSA from `19.7%` to `89.0%` (`1.50` degrades to `RMSE = 0.929, MBE = +0.335`). Against **126 matched unheated vs. 95 °C-heated filter pairs** (28 filters, of which **31/126** have `K_hea > K_unh`, 39 zero-clipped, 36 one-clipped), we report **both** clipped and unclipped means alongside medians/IQRs: `T > −17 °C` (`n=27`, 3 reversed): clipped `0.796`, **unclipped `0.660`**, median `1.000` (all 11 pairs at `T ≥ −14 °C` come from just **2 filters**) vs. model `0.873`; −20 to −17 °C (`n=74`, 21 reversed): clipped `0.423`, **unclipped `0.045`**, median `0.423` vs. model `0.474`; `T < −20 °C` (`n=25`, 7 reversed): clipped `0.504`, **unclipped `0.064`**, median `0.494` vs. model `0.128`. Notably, the companion study **Wex, Eckermann et al. (2025, GRL 52, e2024GL112583)** reports no clear annual cycle or strong biological signal at Neumayer III — contrasting with our formal sigmoid attribution (`87% BIO` at −15 °C, DJF `A_bio = 3.42×10⁻⁵` vs. `4.5–7.2×10⁻⁶ L⁻¹` in MAM/JJA/SON), which likely reflects sparse warm-T detections and boundary-clipped heat-test noise rather than an established biogenic summer peak.

---

## Scope and Honest Limitations

- **Why `verdict = partial`:** We predict polar temperature spectra and evaluate cross-station/season/campaign skill across **71–83 °N** and **71–72 °S**, and provide physically anchored species decompositions for background polar and COMBLE CAO cases. We do **not** run a global 3D chemistry–transport model (CTM) or predict aerosol loadings dynamically from emissions, transport, and deposition; effective loadings `(S_dm, S_do, A_bio)` are fitted per region/season.
- **Cold-tail extrapolation & `d_d` sensitivity:** Arctic Wex (2019) filters end at −23 °C (`Arctic_Coastal_JJA` has only **5 bins ≤ −20 °C**, min −21 °C; `SON` has only **3 bins**, min −21 °C!), causing unstable summer/autumn `S_dm` (`0.371 / 0.335` vs. `0.052 µm² cm⁻³` MAM) that should **not** be interpreted as a 7× physical summer dust increase. All `T < −23 °C` Arctic and `T < −30 °C` Antarctic predictions are flagged `extrapolated=True` in `data/spectral_predictions.csv` (`12` rows per Arctic/COMBLE scenario, `5` per Antarctic scenario). Moreover, monodisperse dust diameter `d_d` strongly controls the Poisson-saturated cold tail (`Arctic_Coastal_MAM`, `fixedSSA = 9.22`, see Table 5b: `−25 °C` shifts from `+0.02` to `−1.15 dex` across `d_d = 0.5–5.0 µm`).
- **Blocked/skipped URLs (no anti-bot bypass):** GloPINE Zenodo (`18245406` / `16745514`, HTTP 403) and `nature.com/articles/s41612-025-01291-7` (HTTP 503).

---

## Harmonized Open Observational Dataset

Stored offline in `data/inp_observations_1K.csv` (1.01 MB) and `data/neumayer_heated_pairs.csv` (13 KB), aggregated to 1 K bins per filter (`filter_id` keeps INDA and LINA runs of each Neumayer III filter in the same CV fold):

| Dataset / Archive | DOI | Platform / Location | Period | Filters | Bins (pos / left / right) | T range (°C, all / ok) |
|---|---|---|---|---:|---:|---|
| Wex et al. (2019) Alert | `10.1594/PANGAEA.899656` | Coastal, 82.50 °N, 62.33 °W | Apr 2015–Apr 2016 | 38 | 596 (401 / 195 / 0) | −23 to −2 |
| Wex et al. (2019) Ny-Ålesund | `10.1594/PANGAEA.899696` | Coastal, 78.92 °N, 11.93 °E | Mar–Sep 2012 | 13 | 240 (164 / 76 / 0) | −23 to −2 |
| Wex et al. (2019) Utqiagvik | `10.1594/PANGAEA.899698` | Coastal, 71.30 °N, 156.60 °W | Jun 2012–May 2013 | 41 | 605 (374 / 231 / 0) | −20 to −2 |
| Wex et al. (2019) Villum | `10.1594/PANGAEA.899700` | Coastal, 81.60 °N, 16.67 °W | Dec 2013–Dec 2015 | 11 | 165 (101 / 64 / 0) | −21 to −2 |
| Hartmann et al. (2020) PS106 | `10.1594/PANGAEA.919194` | Shipborne, 54.5–78.3 °N (`lat=75.0` placeholder in CSV) | May–Jul 2017 | 181 | 4,639 (2,189 / 2,439 / 11) | −28 to −2 / −28 to −7 |
| Hartmann et al. (2019) PAMARCMiP | `10.1594/PANGAEA.899625`–`899634` | Airborne, 79.92–81.60 °N | Mar–Apr 2018 | 10 | 223 (120 / 103 / 0) | −24 to −2 / −24 to −8 |
| Eckermann et al. (2025) Neumayer III | `10.1594/PANGAEA.974200`, `974202` (+`974189`, `974203`, `974192`) | Coastal ice shelf, 70.65 °S, 8.26 °W | Dec 2019–Dec 2021 | 38 | 706 (583 / 123 / 0) | −32 to −4 |
| Eckermann et al. (2025) Princess Elisabeth | `10.1594/PANGAEA.974241` | Inland, 71.95 °S, 23.35 °E | Summer 2020–21 | 12 | 135 (81 / 54 / 0) | −28 to −11 / −28 to −11 |

Processing notes:
- **PS106:** `N_INP(T) = −ln(1 − f_ice) × V_water / (V_drop × V_air) / 1000` [L⁻¹] (Vali 1971); `f_ice = 0` left-censored at sample single-droplet `LOD_L`; `f_ice = 1` right-censored at `400 × LOD_L`.
- **Neumayer III blind floor:** True left-censoring threshold computed from `N_unsubtracted − N_subtracted` (`974189 − 974200` INDA, `974203 − 974202` LINA): median blind floors `−6.84` (−15 °C), `−5.21` (−18 °C), `−4.43 / −4.99` (−20 °C), `−3.75 / −4.05` (−22 °C), `−3.16` (−25 °C), `−2.37` (−30 °C). Replacing the single-droplet minimum cut Neumayer III RMSE from `1.018` to `0.849 dex` and MBE from `−0.514` to `−0.174 dex`.
- **Heated vs. unheated pairs:** `f_labile = (K_unh − K_hea) / K_unh`, `K = max(−ln(1 − f) − K_blind, 0)` from `974188`, `974193`, `974181`, restricted to `max(f_blind + 0.03, 0.05) < f_unh < 0.99` (`n = 126` pairs across 28 filters; 31 reversed `K_hea > K_unh`).

---

## Model Formulation

$$N_{\mathrm{INP}}(T_C) = S_{\mathrm{dm}} f_{\mathrm{KF}} \mathcal{B}(n_{s,\mathrm{A13}}, d_d) + S_{\mathrm{do}} \mathcal{B}(n_{s,\mathrm{H25}}, d_d) + S_{\mathrm{SSA}} \mathcal{B}(n_{s,\mathrm{M18}}, d_s) + A_{\mathrm{bio}} \left[1 + \exp\big(0.65\,(T_C + 12.0)\big)\right]^{-1}$$

$$\mathcal{B}(n_s, d_p) = \frac{10^{-9}}{\pi d_p^2}\left(1 - e^{-n_s(T)\,\pi d_p^2}\right)$$

with `d_d = 1.0 µm` (base; swept `0.5–5.0 µm`), `d_s = 0.5 µm`, `f_KF = 0.05` (Herbert et al. 2025). Basis `n_s(T)` formulas (`m⁻²`):
- **Atkinson et al. (2013) K-feldspar:** `10⁴ exp(−1.038 T_K + 275.26)` (log₁₀ slope `−0.451 K⁻¹`; Poisson-saturated above `n_s π d_d² = 4.83×10⁴` at −35 °C).
- **Ullrich et al. (2017) bulk dust (ablation):** `exp(150.577 − 0.517 T_K)` (log₁₀ slope `−0.225 K⁻¹`).
- **Herbert et al. (2025, ACP 25:291) soil-organic dust:** paper quotes `exp(−0.4 T_K + 110.777)` (−10 to −30 °C, log₁₀ slope `−0.174 K⁻¹`); verified as `cm⁻²` against 5% Atkinson (2013) at −20 °C (`1.36×10⁴` vs. `1.33×10⁴ cm⁻²`), multiplied by `10⁴` for `m⁻²`.
- **McCluskey et al. (2018a/b) SSA:** `exp(−0.545 T_C + 1.0125)` (log₁₀ slope `−0.237 K⁻¹`). Cross-checked against Wilson et al. (2015) PMOA (`PMOC × exp(11.2186 − 0.44593 T_C) m⁻³`, Herbert 2025 Eq. 3 & Chatziparaschos 2025 Eq. 3): at −20 °C and `S_SSA = 9.22 µm² cm⁻³`, McCluskey predicts `1.37 m⁻³`, equivalent to `PMOC = 0.0025 µg m⁻³`.
- **BIO sigmoid:** Fixed *a priori* (`T_mid = −12.0 °C`, `steep = 0.65 K⁻¹`) with zero CV leakage. Across the tested grid (`T_mid ∈ [−14, −9] °C`, `steep ∈ [0.40, 0.75] K⁻¹`), Arctic Coastal 5-fold CV RMSE spans **`[0.639, 0.755] dex`** (worst `+0.116 dex`, `ΔP_bias = −5.95 K` at `T_mid = −14 °C, steep = 0.40 K⁻¹`; best `0.639` at `−11.5 °C, 0.75 K⁻¹`).

**Physical SSA anchors:** From COMBLE-MIP `PSD_ZSM` (Williams et al. 2024, ACP 24:11791): Mode 2 (`105.5 mg⁻¹`, `ρ=1.27 kg m⁻³`, `D_g=0.14 µm`, `σ_g=1.6`, 50% SSA → `6.42 µm² cm⁻³`) + Mode 3 (`1.6 mg⁻¹`, `D_g=0.50 µm`, `σ_g=1.7`, 100% SSA → `2.80 µm² cm⁻³`) = **`9.22 µm² cm⁻³`** (Zeppelin bg); Andenes CAO Mode 3 (`8 cm⁻³` → `11.03 µm² cm⁻³`) gives **`17.45 µm² cm⁻³`**. PS106 uses assumed open-ocean `12.0 µm² cm⁻³` (bracket `3–30`); Neumayer III uses INP-constrained illustrative `0.15 µm² cm⁻³` (no Antarctic PSD cited; bracket `0.05–1.50`).

---

## Key Quantitative Results

### 1. Five-Fold Sample-Blocked CV Ablation (RMSE / MBE [dex] / `ΔP_bias` [K] / `NLL/obs` / `≤ 3×LOD`)

| Model | Arctic Coastal (103 filters) | Arctic Ocean PS106 (181 filters) | Antarctic Neumayer III (38 filters) |
|---|---|---|---|
| `KF_Atkinson2013` only | 1.388 / −0.119 / −16.45 / 1.174 / 0.993 | 1.359 / −0.149 / −14.08 / 0.858 / 0.986 | 1.455 / −0.323 / −11.56 / 1.656 / 0.553 |
| `Dust_Ullrich2017` only | 0.725 / −0.197 / −5.20 / 0.867 / 0.954 | 0.653 / −0.141 / −4.35 / 0.567 / 0.971 | 0.919 / −0.216 / −2.32 / 1.291 / 0.667 |
| `SoilOrg_Herbert2025` only | 0.683 / −0.280 / −2.65 / 0.915 / 0.906 | 0.571 / −0.184 / −1.75 / 0.554 / 0.957 | 0.890 / −0.206 / +0.43 / 1.263 / 0.667 |
| `SSA_McCluskey2018` only | 0.745 / −0.184 / −5.81 / 0.870 / 0.963 | 0.687 / −0.136 / −4.99 / 0.582 / 0.978 | 0.940 / −0.222 / −3.03 / 1.311 / 0.675 |
| `Dust+SoilOrg+BIO` | 0.648 / −0.202 / −4.85 / 0.829 / 0.917 | 0.564 / −0.164 / −2.68 / 0.531 / 0.975 | 0.851 / −0.179 / +0.02 / 1.209 / 0.764 |
| `Full_4comp` (prior, free `S_SSA`) | 0.640 / −0.194 / −2.62 / 0.813 / 0.920 | 0.562 / −0.163 / −2.69 / 0.529 / 0.975 | 0.849 / −0.178 / −0.00 / 1.210 / 0.789 |
| **`Full_4comp_fixedSSA`** (Tables 3–4) | **0.646 / −0.204 / −4.54 / 0.826 / 0.917** | **0.563 / −0.165 / −2.68 / 0.530 / 0.975** | **0.842 / −0.156 / −0.13 / 1.211 / 0.764** |

*Reference benchmark (Herbert et al. 2025 Table 1, UKESM1, `log₁₀` space):* Arctic `Harrison 2019 = 1.85 (−1.4)`, `Atkinson 2013 = 1.69 (−0.8)`, `O'Sullivan 2014 = 1.19 (+0.4)`, `Optimized = 1.10 (+0.4)`; Global `Optimized = 0.71 (0.0, ΔP_bias = −0.6 K)`; Southern Ocean `Optimized = 0.54 (−0.2)`. (Global forward CTM vs. regional fitted effective loadings; not strictly apples-to-apples, shown for context.)

### 2. Spatial, Seasonal, and Cross-Campaign Out-of-Sample CV (`Full_4comp_fixedSSA`, with prior-regularized in parentheses)

- **Leave-one-station-out (Arctic coastal):** Alert `0.683 (−0.315)` (prior `0.670`), Ny-Ålesund `0.690 (−0.397)` (`0.669`), Utqiagvik `0.637 (+0.093)` (`0.637`), Villum `0.601 (−0.258)` (`0.609`).
- **Leave-one-season-out (Arctic coastal):** DJF `0.644 (+0.035)` (`0.640`), MAM `0.554 (+0.066)` (`0.540`), JJA `0.845 (−0.727)` (`0.851`), SON `0.665 (−0.413)` (`0.657`).
- **Cross-campaign generalization:**
  - Arctic Coastal → **PS106 shipborne** (all T): `RMSE = 0.641`, `MBE = −0.001`, `ΔP_bias = −4.60 K`, `98.5% ≤ 3×LOD` (prior: `0.564`, `97.6%`).
  - Arctic Coastal → **PS106 shipborne (`T ≤ −18 °C`)**: `RMSE = 0.579`, `MBE = +0.189` (prior: `0.467`, `−0.102`).
  - Arctic Coastal → **PAMARCMiP airborne spring (CAO season)**: `RMSE = 0.556`, `MBE = −0.270`, `ΔP_bias = −1.74 K`, `93.2% ≤ 3×LOD` (prior: `0.558`, `ΔP_bias = +0.52 K`).
  - Neumayer III (`0.15`) → **Princess Elisabeth** (inland East Antarctica): `RMSE = 0.835`, `MBE = −0.621`.

### 3. Seasonal & Regional Anchored Species-Resolved Fits (Filter-Block Bootstrap 95% CIs)

| Regime (filters; `n≤−20 °C`) | `S_dm` (µm² cm⁻³) | `S_do` | `S_SSA`* | `A_bio` (L⁻¹) | `log₁₀ N(−15 °C)` [95% CI] | `log₁₀ N(−20 °C)` [95% CI] | −20 °C `f_dust / f_SSA / f_bio` | In-sample RMSE |
|---|---:|---:|---:|---:|---|---|---|---:|
| Arctic Coastal DJF (28; 19) | 0.112 | 0.000 | 9.22 | 1.32e-3 | −2.88 [−3.08, −2.65] | −1.76 [−1.90, −1.57] | 0.85 / 0.08 / 0.07 | 0.673 |
| Arctic Coastal MAM (30; 30) | 0.052 | 0.000 | 9.22 | 1.49e-3 | −2.84 [−2.97, −2.70] | −2.01 [−2.18, −1.75] | 0.71 / 0.14 / 0.15 | 0.567 |
| Arctic Coastal JJA (22; **5†**) | 0.371† | 0.000 | 9.22 | 5.27e-3 | −2.30 [−2.45, −2.12] | −1.25 [−1.79, −0.30] | 0.88 / 0.03 / 0.09 | 0.496 |
| Arctic Coastal SON (23; **3†**) | 0.335† | 0.000 | 9.22 | 2.88e-3 | −2.54 [−2.70, −2.33] | −1.31 [−1.81, −0.46] | 0.91 / 0.03 / 0.06 | 0.572 |
| Arctic Coastal ALL (103) | 0.077 | 0.000 | 9.22 | 2.11e-3 | −2.70 [−2.81, −2.60] | −1.86 [−2.01, −1.70] | 0.75 / 0.10 / 0.15 | 0.640 |
| Arctic Ocean PS106 MJJ (181) | 0.019 | 0.060 | 12.0 | 1.25e-3 | −2.63 [−2.74, −2.53] | −1.86 [−1.94, −1.79] | 0.78 / 0.13 / 0.09 | 0.560 |
| PAMARCMiP Airborne MAM (10) | 0.046 | 0.133 | 9.22 | ~0 | −2.59 | −1.59 | 0.95 / 0.05 / 0.00 | 0.506 |
| Antarctic NM ALL (38) | 8.7e-5 | 0.000 | 0.15‡ | 1.2e-5 | −4.92 [−5.30, −4.62] | −4.34 [−4.46, −4.20] | 0.25 / 0.49 / 0.26 | 0.823 |

*Fixed `S_SSA` anchor; †sparse cold tail (`min T = −21 °C`, only 3–5 bins ≤ −20 °C), so elevated `S_dm` in JJA/SON is poorly constrained and not a proven 7× summer dust increase; ‡illustrative INP-constrained anchor (no Antarctic PSD cited). Note Chatziparaschos et al. (2025, ACP 25:9085) reports *column-burden* shares (NH high-lat >89% dust, SH subpolar/polar marine organics 17–36% above −20 °C), cited only as qualitative regional context rather than a surface −20 °C equivalence.

### 4. Cold-Air Outbreak Scenarios (`T = −30 to −10 °C`; full grid in `data/spectral_predictions.csv`)

Format: `log₁₀(N_INP [L⁻¹]) (D% / S% / B%)`. Arctic `T < −23 °C` rows are extrapolated (`extrapolated=True`).

| Scenario | −30 °C | −25 °C | −20 °C | −15 °C | −10 °C |
|---|---:|---:|---:|---:|---:|
| `Arctic_bg_DJF` | +0.32 (85/15/0) | +0.15 (98/1/0) | −1.76 (85/8/7) | −2.88 (6/7/87) | −3.54 (0/2/98) |
| `Arctic_bg_MAM` | +0.06 (72/28/0) | −0.17 (97/3/0) | −2.01 (71/14/15) | −2.84 (3/6/91) | −3.49 (0/2/98) |
| `COMBLE_CAO_MAM_base` (`S_SSA=17.45`) | +0.16 (58/42/0) | −0.16 (94/6/0) | −1.96 (63/24/13) | −2.82 (3/11/86) | −3.48 (0/3/97) |
| `COMBLE_CAO_MAM_strongwind` (2.67× Mode 2+3 `S_SSA=46.54`) | +0.39 (34/66/0) | −0.12 (86/14/0) | −1.81 (45/45/10) | −2.75 (2/25/73) | −3.46 (0/9/91) |
| `COMBLE_CAO_MAM_HLD_plume_5x` | +0.68 (87/13/0) | +0.52 (99/1/0) | −1.41 (89/7/4) | −2.78 (12/10/78) | −3.48 (0/3/96) |
| `Antarctic_SO_bg` (`S_SSA=0.15`) | −2.18 (22/78/0) | −2.83 (76/23/1) | −4.34 (26/48/26) | −4.92 (1/12/87) | −5.57 (0/4/96) |
| `Antarctic_SO_CAO_gale` (3× SSA) | −1.77 (8/92/0) | −2.67 (52/48/1) | −4.04 (13/74/13) | −4.82 (0/29/70) | −5.54 (0/10/90) |

### 5. Convergence, Dust-Diameter, and Profile-Likelihood Diagnostics (`fixed_ssa = 9.22`)

- **Bootstrap convergence (`Arctic_Coastal_ALL`, `fixedSSA = 9.22`):**
  - `B = 100`: `−15 °C: −2.6945 (CIw 0.1792)`, `−20 °C: −1.8425 (CIw 0.3731)`
  - `B = 250`: `−15 °C: −2.6971 (CIw 0.2122)`, `−20 °C: −1.8540 (CIw 0.3308)`
  - `B = 500`: `−15 °C: −2.6970 (CIw 0.2131)`, `−20 °C: −1.8570 (CIw 0.3520)`
  - `B = 1000` *(one beyond relied-on `400`)*: `−15 °C: −2.6993 (CIw 0.2164)`, `−20 °C: −1.8559 (CIw 0.3484)`.
- **Temperature-bin width convergence (`fixedSSA = 9.22`, properly collapsing mixed `ok`/`left` rows per `(filter_id, T_bin)`):**
  - `1 K` (`n = 1,606`): `−10 °C: −3.3391`, `−15 °C: −2.7003`, `−20 °C: −1.8639`
  - `2 K` (`n = 854`): `−10 °C: −3.3143`, `−15 °C: −2.6820`, `−20 °C: −2.0324`
  - `4 K` (`n = 529`): `−10 °C: −3.2688`, `−15 °C: −2.6427`, `−20 °C: −2.2623` (coarse 4 K binning smears the sharp −18 to −23 °C K-feldspar rise, confirming 1 K binning is needed below −18 °C).
- **Table 5b — Monodisperse dust diameter `d_d` sensitivity (`Arctic_Coastal_MAM`, `fixedSSA = 9.22`):**

| `d_d` (µm) | NLL | `S_dm` (µm² cm⁻³) | `log₁₀ N(−25 °C)` | `log₁₀ N(−30 °C)` | `f_dust(−30 °C)` |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 370.12 | 0.0516 | +0.02 | +0.56 | 0.91 |
| **1.0 (base)** | **369.91** | **0.0525** | **−0.17** | **+0.06** | **0.72** |
| 2.0 | 369.16 | 0.0558 | −0.61 | −0.26 | 0.41 |
| 5.0 | 366.02 | 0.0762 | −1.15 | −0.43 | 0.13 |

- **`S_SSA` profile likelihood (`Arctic_Coastal_ALL`):** `free_MLE (86.81)`: `NLL = 1295.16 (2ΔNLL = 0.00, RMSE = 0.635)`; `30.0`: `1307.06 (+23.80, 0.637)`; `17.45 (CAO)`: `1311.66 (+33.00, 0.639)`; `9.22 (ZSM)`: `1314.91 (+39.51, 0.640)`; `3.0`: `1317.48 (+44.64, 0.641)`.
- **Antarctic `S_SSA` anchor bracket (`Neumayer III ALL`):** `0.05`: `RMSE = 0.824, MBE = −0.175, f_dust(−20 °C) = 0.45, f_SSA = 0.20`; `0.15`: `0.823, −0.155, 0.25, 0.49`; `0.50`: `0.834, −0.036, 0.00, 0.89`; `1.50`: `0.929, +0.335, 0.00, 0.98`.

---

## References

**Opened full-text (HTTP 200 XML/HTML):** Murray, Carslaw & Field (2021, *ACP* 21:665); Herbert et al. (2025, *ACP* 25:291); Chatziparaschos et al. (2025, *ACP* 25:9085); Costa-Surós et al. (2026, *ACP* 26:2667); Herbert et al. (2026, *ESSD* 18:6465); Welti et al. (2020, *ACP* 20:15191); Williams et al. (2024, *ACP* 24:11791, XML abstract + COMBLE-MIP `aerosol-specification.ipynb`); Harrison et al. (2019, *ACP* 19:11343); O'Sullivan et al. (2014, *ACP* 14:1853).

**Search/abstract-only verified:** Wex, Eckermann et al. (2025, *GRL* 52, e2024GL112583, *Antarctica's Unique Atmosphere: Really Low INP Concentrations* — no clear annual cycle or strong summer bioaerosol signal at Neumayer III); Atkinson et al. (2013, *Nature*); Ullrich et al. (2017, *JAS*); McCluskey et al. (2018a/b, *JAS/GRL*); Wilson et al. (2015, *Nature*, verbatim Eq. 3 in Herbert 2025 & Chatziparaschos 2025); Vali (1971); Jaeglé et al. (2011, referenced in COMBLE-MIP `main_configuration.md`).

**Open PANGAEA archives downloaded:** Wex et al. (2019) `899656`, `899696`, `899698`, `899700`; Hartmann et al. (2019) `899625`–`899634`; Hartmann et al. (2020) `919194`; Eckermann et al. (2025) `974181`, `974188`, `974189`, `974190`, `974191`, `974192`, `974193`, `974200`, `974202`, `974203`, `974241`.

**Blocked/skipped (no bypass):** Zenodo `18245406` / `16745514` (HTTP 403); `nature.com/articles/s41612-025-01291-7` (HTTP 503).

---

## Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
bash submission/PC-000833/reproduce.sh
```

Runs offline in ~71 s on 1 CPU core (< 200 MB RAM) using `submission/PC-000833/data/`, regenerating `model_results.json`, `fitted_inp_params.json`, and `spectral_predictions.csv`.
