# Predicting Immersion-Freezing Ice-Nucleating Aerosol in Mixed-Phase Clouds and High-Latitude Cold-Air Outbreaks (PC-000833)

*(Proposed verdict: `partial` — harmonizes and cross-validates polar immersion-freezing INP temperature spectra across 71–83 °N and 71–72 °S using left-censored Tobit three-component and empirical polynomial models, quantifies warm-temperature left-censoring bias on shipborne filters, constrains sea-spray surface area with independent co-located PANGAEA aerosol observations across all three domains [PS106 Berner impactor, Neumayer III LAS+airchem, and Freud et al. 2017 pan-Arctic 20–500 nm PSDs at all four Wex et al. 2019 stations], and reports conditional species-share scenarios alongside unconstrained free-fit ranges; does not run a global 3D transport model or measure speciated coarse+fine `S_SSA` on every Arctic coastal filter.)*

## Summary Claim

Using 344 unique aerosol filter samples (7,309 sample × 1 K temperature bins; 4,013 uncensored positive, 3,285 left-censored, and 11 right-censored observations) harmonized from four open PANGAEA polar archives spanning 71–83 °N and 71–72 °S across all four seasons, we evaluate **three-component, Poisson-saturated, Tobit left-censored immersion-freezing INP models** (`Dust + SSA + BIO`) combining a single dust parameterization — either **Ullrich et al. (2017) bulk desert dust (`3comp_U17`)** or **Atkinson et al. (2013) K-feldspar (`3comp_KF`, `f_KF = 0.05`)** — with **McCluskey et al. (2018a/b) sea spray aerosol (`SSA`)** and a saturating warm-temperature biological/proteinaceous pool (`BIO`, sigmoid fixed *a priori* at `T_mid = −12.0 °C`, steepness `0.65 K⁻¹`). The **Herbert et al. (2025, ACP 25:291, Sect. 5.4)** curve `n_s(T) = exp(−0.4 T_K + 110.777) cm⁻²` (−10 to −30 °C) is an optimized hypothetical parameterization of *total dust* INP activity that leaves open whether its shallow slope (`−0.174 dex K⁻¹`) comes from organic material or another INP species; it is evaluated separately as a single-curve baseline (`Dust_Herbert2025_opt`) and as an alternative dust basis (`3comp_H25opt`), never added onto K-feldspar and never attributed as an organic contribution.

Key quantitative results (all strictly out-of-sample unless marked in-sample):

1. **Within-domain predictive skill vs. stronger baselines (gains from species structure are small):** Across 5-fold sample-blocked CV on Arctic coastal (`Wex et al. 2019`, 103 filters), Arctic Ocean shipborne (`PS106`, Hartmann et al. 2020, 181 filters), and Antarctic coastal (`Neumayer III`, Eckermann et al. 2025, 38 filters) datasets:
   - **`3comp_U17` (fixed-SSA `9.22 / 12.0 / 0.15 µm² cm⁻³`):** RMSE = **`0.639 / 0.562 / 0.880 dex`** (free-SSA: `0.640 / 0.562 / 0.878 dex`; 5-seed mean ± SD: `0.639 ± 0.004 / 0.562 ± 0.001 / 0.874 ± 0.004`).
   - **`3comp_KF` (fixed-SSA):** RMSE = **`0.646 / 0.579 / 0.842 dex`** (free-SSA: `0.640 / 0.562 / 0.852 dex`; 5-seed mean ± SD: `0.646 ± 0.003 / 0.579 ± 0.001 / 0.840 ± 0.003`).
   - **Stronger single-curve and empirical baselines on the exact same folds:**
     - Single `Dust_Herbert2025_opt`: **`0.683 / 0.571 / 0.890 dex`**; single `Dust_Ullrich2017`: `0.725 / 0.654 / 0.919 dex`; single `KF_Atkinson2013` (weak steep-mineral reference): `1.388 / 1.359 / 1.455 dex`.
     - Censored linear-in-`T` (`Tobit_linear_T`): `0.724 / 0.589 / 0.905 dex`.
     - Censored quadratic-in-`T` (`Tobit_quad_T`): **`0.660 / 0.573 / 0.876 dex`** (NLL/obs `0.762 / 0.537 / 1.246`).
     - Censored cubic-in-`T` (`Tobit_cubic_T`): **`0.639 / 0.570 / 0.839 dex`** (NLL/obs `0.738 / 0.537 / 1.200`).
     - Non-parametric 1 K-bin Tobit oracle (`Oracle_1K_bin`): `0.648 / 0.566 / 0.896 dex` (NLL/obs `0.748 / 0.531 / 1.232`), showing that pooled temperature-only RMSE is already bounded by irreducible inter-filter variance.
   - **Honest assessment:** Within-domain 5-fold CV gains from the 3-component species models over single `Dust_Herbert2025_opt` and `Tobit_quad_T` are **small** (`≤ 0.044 dex` in RMSE, and negative on PS106 for `3comp_KF_fixedSSA` and on Neumayer III for `3comp_U17_fixedSSA`), and a 4-parameter empirical `Tobit_cubic_T` matches or outperforms every species model on Arctic coastal and Neumayer III RMSE and held-out Tobit NLL/obs. Variance decomposition into between-filter vertical shifts (`82.1% / 69.6% / 44.0%` of MSE) vs. within-filter spectral-shape error (`RMSE_shape`: `3comp_U17_fixedSSA` `0.265 / 0.309 / 0.658` vs. `Tobit_cubic_T` `0.255 / 0.313 / 0.624`, `Tobit_quad_T` `0.269 / 0.317 / 0.659`, and `Dust_Herbert2025_opt` `0.290 / 0.339 / 0.685 dex`) confirms that within-domain gains remain small (`≤ 0.03 dex`) even after removing inter-filter vertical offsets. Adding seasonal variation solely to the warm-`T` biological pool while sharing a single year-round dust loading (`SharedDust_SeasBio_U17`, 5 parameters) lowers Arctic coastal 5-fold CV RMSE to **`0.601 dex`**, edging out 12-parameter `Season_Tobit_quad_T` (`0.615 dex`) and matching 16-parameter `Season_Tobit_cubic_T` (`0.602 dex`) with 3× fewer parameters (though seasonal polynomials retain lower held-out NLL/obs: `0.700–0.719` vs. `0.784`).
2. **Cross-campaign transfer, unseen-years validation, and out-of-range temperature extrapolation:** Where unconstrained empirical polynomials fail sharply is out-of-range cold-tail extrapolation. Trained on Arctic coastal stations (`Wex 2019`, 2012–2016, `T = −23 to −2 °C`) and evaluated zero-shot on (a) shipborne PS106 (`T = −28 to −2 °C`) and (b) an independent unseen two-year Villum archive (`Sze et al. 2023`, `10.1594/PANGAEA.953838`, 2018–2020, 181 filters, 2,725 bins, `T = −30 to −4 °C`):
   - On **PS106**, `Tobit_quad_T` bends downward below −23 °C (`1.565 dex` overall, **`2.535 dex`** on `T ≤ −24 °C`, `MBE = −2.444`); `Tobit_cubic_T` degrades to `0.842 dex` overall (`1.233 dex` on `T ≤ −24 °C`, and **`2.579 dex`** on PS106 `T ≥ −20 → T < −20 °C`). Monotonic `3comp_U17_fixedSSA` stays stable at **`0.575 dex`** overall (`0.485 dex` for `T ≤ −18 °C`, **`0.417 dex`** for `T ≤ −24 °C`, `97.6% ≤ 3×LOD`; `0.451 dex` on PS106 warm → cold), and `3comp_KF_fixedSSA` gives `0.641 / 0.579 / 0.591 dex`.
   - On **unseen-years Villum (`Sze et al. 2023`, 2018–2020)**, `3comp_U17_fixedSSA` achieves the lowest pooled overall RMSE (**`0.637 dex`**; `0.643` in-range `T ≥ −23 °C`; **`0.489 dex`** on extrapolated `T ≤ −24 °C`, `n = 59` filters), decisively beating `Tobit_quad_T` (`0.796` overall / **`1.644 dex`** extrapolated, `p = 2.4×10⁻¹¹`), `Tobit_cubic_T` (`0.710 / 1.425 dex`, `p = 2.4×10⁻¹¹`), `Tobit_linear_T` (`0.723 / 0.930`), and `3comp_KF_fixedSSA` (`0.689 / 1.058`, showing steep K-feldspar overpredicts the Arctic cold tail at `d_d = 1 µm`). Better still, evaluating **seasonal** zero-shot transfer (`DJF/MAM/JJA/SON` trained on Wex 2019 → Sze 2023), the 5-parameter species-sharing model **`SharedDust_SeasBio_U17`** (1 year-round dust loading + 4 seasonal biological loadings) reaches **`0.580 dex`** overall (`DJF 0.445`, `MAM 0.703`, `JJA 0.454`, `SON 0.667`; `T ≤ −24 °C` `0.494`), beating 12-parameter `Season_Tobit_quad_T` (`0.770`, `T ≤ −24 °C` `1.719`, `p = 8.0×10⁻²⁰`), 16-parameter `Season_Tobit_cubic_T` (`0.657`, `1.339`, `p = 3.8×10⁻⁷`), and 4-parameter `Season_Dust_H25opt` (`0.598`, `p = 3.4×10⁻⁵`), while improving `T ≤ −24 °C` extrapolation over unshared 8-parameter `Season_3comp_U17_fix` (`0.494` vs. `0.588 dex`) by regularizing Wex 2019's sparse JJA/SON cold tails.
   - However, simple monotonic single-curve baselines also avoid polynomial blow-up (`Dust_Herbert2025_opt` alone: `0.631 / 0.528 dex` on PS106 and `0.660` overall / **`0.377 dex`** on Sze 2023 `T ≤ −24 °C`, edging out `3comp_U17` on that cold tail by `0.112 dex`, `p = 0.036`; `Tobit_linear_T`: `0.651 / 0.519` on PS106), so even in cold-tail transfer the gain of `3comp_U17` over the best single monotonic curve is modest (`~0.02–0.11 dex`), and on PAMARCMiP (`−24 to −2 °C`) `Tobit_linear_T` (`0.527 dex`) slightly outperforms `3comp_U17_fixedSSA` (`0.575 dex`) and `3comp_KF_fixedSSA` (`0.556 dex`).
3. **Detection-floor (left-censoring) bias quantified:** Low-volume shipborne PS106 filters show only `17.1%` (`31/181`) positive detections at −10 °C and `42.5%` (`77/181`) at −15 °C (median `f_ice = 0.0111 ≈ 1/90` droplets at −10 °C). Naive positive-only fitting overpredicts Arctic Ocean `N_INP` relative to Tobit censored MLE by **`+0.59 / +0.58 / +0.47 dex`** at `−10 / −12 / −15 °C` under `3comp_U17_fixedSSA` (`+0.55 / +0.55 / +0.54 dex` under `3comp_KF_fixedSSA`; `+0.59–0.60 / +0.58–0.59 / +0.48–0.51 dex` under free fits; `+1.03 / +0.75 / +0.42 dex` under `Tobit_quad_T`), vanishing by −25 °C (`−0.08 to +0.00 dex`).
4. **Independent co-located PANGAEA aerosol constraints across all three domains, plus conditional species scenarios with full free-fit ranges:**
   - **PS106 shipborne — direct co-located constraint (`179/181` filters time-matched to 5-stage Berner impactor `10.1594/PANGAEA.932569`, Zeppenfeld et al. 2021):** Measured dry sea-salt surface area aboard RV *Polarstern* has filter-weighted median **`1.09 µm² cm⁻³`** (dry impaction, IQR `0.45–2.09`, mean `2.77`, max `24.9` in North Atlantic transit `< 76 °N`; coarse stages `≥ 0.42 µm` median `0.66`, `≥ 1.2 µm` median `0.21 µm² cm⁻³`) or **`1.45 µm² cm⁻³`** (75–80% RH impaction, IQR `0.60–2.78`, mean `3.69`, max `33.2`; total inorganic ion surface area median `4.93 µm² cm⁻³`). This is **`20–88×` smaller** than the unconstrained free fit (`S_SSA = 96.4 µm² cm⁻³` under `3comp_U17` [`0.0%` dust, `90.1%` SSA, `9.9%` BIO]; `71.7 µm² cm⁻³` under `3comp_KF` [`9.5% / 77.4% / 13.0%`]). Plugged into McCluskey (2018a/b), measured `S_SSA(i)` directly accounts for only **`1.09–1.45%`** (`1.1–1.5%`) of observed PS106 INPs at −20 °C; sample-matched `3comp_U17` gives median −20 °C shares of **`91.0%` dust / `1.0%` SSA / `8.0%` BIO** (`90.6 / 1.3 / 8.0%` at 75–80% RH; `2ΔNLL = +13.3 / +11.6` vs. free fit; 5-fold CV RMSE **`0.556 dex`** vs. `0.567 / 0.564 / 0.566` for `Tobit_quad_T / cubic / Dust_H25opt` on the same 179 filters), whereas `3comp_KF` gives `64.1 / 2.1 / 33.8%` (`2ΔNLL = +198.1`). Across the full sensitivity bracket (`1.09–12.0 µm² cm⁻³` to free fit `96.4`), conditional PS106 −20 °C shares span **`0.0–91.0%` dust, `1.0–90.1%` SSA, `8.0–9.9%` BIO** (`3comp_U17`) or **`9.5–64.1%` dust, `2.1–77.4%` SSA, `13.0–33.8%` BIO** (`3comp_KF`), showing that the free fit's `77–90%` SSA share is physically ruled out under McCluskey (2018a/b) unless Arctic marine `n_s(T)` exceeds McCluskey by ~20–60×. Moreover, the raw −20 °C correlation `r(log₁₀ N_INP, S_SSA) = +0.398` (`p = 1.3×10⁻⁷`) is confounded by the ship's latitude gradient (`r(S_SSA, lat) = −0.753`, `r(N_INP, lat) = −0.459`, `p = 6.1×10⁻¹⁰`): controlling for latitude, the partial Spearman correlation disappears (`r = +0.061, p = 0.434`).
   - **Neumayer III Antarctic coast — direct co-located constraint (`38/38` filters time-matched to 2019–2021 daily SPUSO air chemistry `10.1594/PANGAEA.922770/935343/945533`, Weller 2020–2022, calibrated against 2017 LAS 90–5000 nm dry PSD `10.1594/PANGAEA.899430` + `893176`):** On `297` paired 2017 days, LAS volume × `2.16 g cm⁻³` achieves exact chemical mass closure (`ratio = 0.926` total; `0.908` for `≥ 250 nm` vs. `3.256 Na⁺`), with winter (`n = 130` MJJAS days) `r(Na⁺, S_tot) = 0.901` and `r(Na⁺, S_gt250) = 0.894`. Across all 38 matched INP filters (`Na⁺` median `180.9 ng m⁻³`, IQR `88.4–286.6`), calibrated dry sea-salt surface area is **`1.96 µm² cm⁻³`** (`≥ 250 nm`, IQR `0.96–3.11`; independently corroborated by co-located nephelometer scattering `S_neph(≥ 250 nm) = 2.70 µm² cm⁻³`, IQR `1.47–3.44`, `r = 0.736`), **`3.58 µm² cm⁻³`** (`90–5000 nm`, IQR `1.75–5.67`), and **`0.89 µm² cm⁻³`** (`≥ 500 nm`, IQR `0.43–1.41`). Total Neumayer III `N_INP` sits ~2.5 dex below the Arctic (`10⁻⁴·⁹¹` to `10⁻⁴·⁹² L⁻¹` at −15 °C; `10⁻⁴·²⁵` to `10⁻⁴·³⁴ L⁻¹` at −20 °C). Plugging the actual measured dry sea-salt surface area directly into McCluskey (2018a/b) **systematically overpredicts** Neumayer III INPs across all temperatures: `MBE = +0.334 dex` overall (`+0.591 dex` at −20 °C, `2ΔNLL = +370.3 / +421.0`) for `≥ 250 nm` and `+0.595 dex` overall (`+0.851 dex` at −20 °C, `2ΔNLL = +542.2 / +593.0`) for `90–5000 nm` (even `≥ 500 nm` overpredicts by `+0.246 dex` at −20 °C, `2ΔNLL = +175.5 / +222.9`), while filter-level `Na⁺`, `nss-Ca²⁺`, and `MSA` show no significant correlation with `N_INP` (`|r| ≤ 0.23, p > 0.20`). Thus, coastal Antarctic sea salt (largely blowing snow / frost flowers from sea ice) is ~7–12× less ice-active per unit dry surface area than open-ocean McCluskey (2018a/b) (`α_M18 = S_eff,free / S_meas = 0.15` for `≥ 250 nm`, `0.08` for `90–5000 nm`). Treating `S_SSA,eff = 0.15 µm² cm⁻³` strictly as an *effective McCluskey-equivalent active area* (~4–8% of measured dry sea-salt area) gives conditional −20 °C shares of `41.9%` dust / `39.8%` SSA / `18.3%` BIO under `3comp_U17` (`2ΔNLL = +1.73`; **full range across `0.05–1.50` incl. free `0.293` [`0.0% / 80.4% / 19.6%`]: `0.0–70.0%` dust, `12.8–97.7%` SSA, `2.3–19.6%` BIO**) or `25.1% / 48.8% / 26.1%` under `3comp_KF` (`2ΔNLL = +12.49`; **full range across free `0.015` [`54.3% / 6.1% / 39.6%`] to `1.50`: `0.0–54.3%` dust, `6.1–97.7%` SSA, `2.3–39.6%` BIO**). Against **126 matched unheated vs. 95 °C-heated pairs** (28 filters; `31/126` reversed `K_hea > K_unh`), clipped vs. unclipped means are `0.796` vs. `0.660` (`n=27`, `T > −17 °C`, all 11 pairs at `T ≥ −14 °C` from 2 filters), `0.423` vs. `0.045` (`n=74`, −20 to −17 °C), and `0.504` vs. `0.064` (`n=25`, `T < −20 °C`) vs. formal model `BIO` fractions `0.749 / 0.333 / 0.108` (`3comp_U17`, free `0.776 / 0.356 / 0.115`) and `0.874 / 0.477 / 0.130` (`3comp_KF`, free `0.977 / 0.680 / 0.174`), warranting caution given Wex, Eckermann et al. (2025, *GRL* 52, e2024GL112583)'s finding of no strong seasonal biological signal at Neumayer III.
   - **Arctic coastal stations (`ALL`, 103 filters, Wex et al. 2019 — pan-Arctic submicron PSD upper-bound check from Freud et al. 2017 `10.1594/PANGAEA.877328/877329/877330/877332` + strictly conditional scenarios):** The unconstrained MLE peaks at `S_SSA = 86.8 µm² cm⁻³` (`0.0%` dust, `88.6%` SSA, `11.4%` BIO at −20 °C; `0.0% / 36.7% / 63.3%` at −15 °C), preferred over the climatological Zeppelin `PSD_ZSM` anchor (`9.22 µm² cm⁻³`) by **`2ΔNLL = +39.52`** (`3comp_KF`) and **`+9.28`** (`3comp_U17`, `cos(U17, M18) = 0.9997`, `cond = 128.27`), and rises to `247.9` (JJA) and `196.4 µm² cm⁻³` (SON) in seasonal free fits. Across **`78,623` hourly homogenized dry `20–500 nm` SMPS/DMPS spectra** at all four exact Wex et al. (2019) stations (`N_int / CP = 1.0000` verified at every site), **total dry submicron aerosol surface area `S_tot (20–500 nm)` (all species combined, including winter/spring sulfate Arctic haze)** has annual station medians of only **`6.42`** (Alert), **`6.56`** (Villum), **`7.06`** (Ny-Ålesund/Zeppelin, 474 m a.s.l. vs. Gruvebadet 50 m), and **`18.16 µm² cm⁻³`** (Utqiagvik) — dropping to **`3.06–7.39`** (JJA) and **`2.98–8.88 µm² cm⁻³`** (SON) — and across **`20` exact time-matched Wex filters (`≥ 24 h` overlap:** 8 Ny-Ålesund, 11 Utqiagvik, 1 Villum), `S_tot (20–500 nm)` has median **`18.18 µm² cm⁻³`** (IQR `9.89–23.48`, **max `30.22`**). Thus the unconstrained free fit demands `4.8–13.5×` annually and **`22.1–81.0×` in JJA/SON** more SSA surface area than total measured submicron aerosol of all species combined (far beyond typical coarse-mode SSA of `~0.7–2.8 µm² cm⁻³`), and filter-level `N_INP` is *negatively* correlated with matched `S_tot` (`r = −0.786, p = 1.1×10⁻⁴` at −15 °C; `r = −0.845, p = 7.4×10⁻⁵` at −18 °C; consistent with Wex et al. 2019 Table 1 null/negative `Na`/`Cl`/`sulfate` correlations). Because Freud et al. (2017) measures total submicron (`20–500 nm`) aerosol rather than speciated coarse+fine `S_SSA` on every filter, it rules out the unconstrained free fit (`86.8–248 µm² cm⁻³`) as physically realizable pure McCluskey sea spray while leaving exact filter-level `S_SSA` unmeasured; accordingly, all Arctic coastal shares remain strictly conditional scenarios paired with the full free-fit range: at −20 °C, `S_SSA = 9.22 µm² cm⁻³` gives `77.0%` dust / `10.5%` SSA / `12.5%` BIO under `3comp_U17` (`6.42–18.16` station-median total-submicron bracket: `66.8–80.2%` dust, `7.3–20.6%` SSA, `12.5%` BIO; **full range across `S_SSA = 3.0` to free `86.8`: `0.0–84.1%` dust, `3.4–88.6%` SSA, `11.4–12.6%` BIO**) and `74.6% / 10.0% / 15.3%` under `3comp_KF` (`6.42–18.16` bracket: `62.7–78.1%` / `6.8–21.2%` / `15.1–16.0%`; **full range: `0.0–82.1%` dust, `3.1–88.6%` SSA, `11.4–16.7%` BIO**). At −15 °C, conditional `S_SSA = 9.22` shares are `33.2% / 3.9% / 62.9%` under `3comp_U17` (**full range incl. free: `0.0–36.1%` dust, `1.3–36.7%` SSA, `62.6–63.9%` BIO**) and `2.9% / 4.5% / 92.6%` under `3comp_KF` (**full range: `0.0–3.4%` dust, `1.5–36.7%` SSA, `63.3–95.2%` BIO**). Under COMBLE-MIP spring CAO perturbations (`S_SSA = 17.45 µm² cm⁻³`), conditional −20 °C shares are `69% / 22% / 9%` (`3comp_U17`, `10⁻¹·⁹³ L⁻¹`) or `63% / 24% / 13%` (`3comp_KF`, `10⁻¹·⁹⁶ L⁻¹`), versus the spring free fit `10⁻¹·⁹⁵ L⁻¹` (`S_SSA = 67.1`, `0% / 90% / 10%`; full conditional+free CAO range: `0–92%` dust, `6–90%` SSA, `2–15%` BIO).

---

## Scope and Honest Limitations

- **Why `verdict = partial`:** We harmonize and cross-validate polar INP temperature spectra across **71–83 °N** and **71–72 °S**, quantify shipborne detection-floor bias, benchmark physical three-component models against empirical Tobit polynomials and the 1 K-bin oracle floor, and confront McCluskey (2018a/b) against independent co-located PANGAEA aerosol observations across all three domains (PS106 Berner impactor `179/181` filters, Neumayer III LAS+airchem `38/38` filters, and Freud et al. 2017 pan-Arctic `20–500 nm` PSDs at all four Wex et al. 2019 stations, `78,623 hr` + `20` exact `≥ 24 h` time-matched filters). We do **not** run a global 3D chemistry–transport model (CTM) or predict aerosol loadings dynamically from emissions, transport, and removal, and we do **not** have speciated coarse+fine `S_SSA` measurements matched to all 103 Arctic coastal filters.
- **Why species attribution remains model- and anchor-dependent:** Across all three polar domains, independent aerosol observations expose sharp discrepancies for an unscaled McCluskey (2018a/b) SSA basis: on PS106, measured dry `S_SSA` (`1.09–1.45 µm² cm⁻³`) is `20–88×` below the free fit (`72–96 µm² cm⁻³`), bounding McCluskey-SSA to `1.1–1.5%` at −20 °C unless Arctic marine `n_s(T)` is ~20–60× higher; on Neumayer III, measured dry `S_SSA` (`1.96–3.58 µm² cm⁻³`) causes McCluskey (2018a/b) alone to *overpredict* total INPs by `+0.33 to +0.60 dex` (`+0.59 to +0.85 dex` at −20 °C); and on Arctic coastal stations, total dry submicron aerosol surface area `S_tot (20–500 nm)` of all species combined (`6.42–18.16 µm² cm⁻³` annually, `2.98–8.88` in JJA/SON) rules out the unconstrained free fit (`86.8–248 µm² cm⁻³`) as pure McCluskey sea spray, while lacking speciated coarse+fine `S_SSA` leaves shares strictly conditional. Fixed-`S_SSA` bootstrap 95% CIs capture filter-sampling variance only and are never presented without the full free-fit range.
- **Cold-tail extrapolation & `d_d` sensitivity:** Arctic Wex (2019) filters end at −23 °C (`Arctic_Coastal_JJA` has only **5 bins ≤ −20 °C**, min −21 °C; `SON` has only **3 bins**, min −21 °C), so JJA/SON dust loadings are poorly constrained. All `T < −23 °C` Arctic and `T < −30 °C` Antarctic predictions are flagged `extrapolated=True` in `data/spectral_predictions.csv`. Monodisperse dust diameter `d_d` (`0.5–5.0 µm`) shifts extrapolated −25 °C predictions by `1.17 dex` under steep `3comp_KF` (`+0.02` to `−1.15`) but only `0.06 dex` under `3comp_U17` (`−0.89` to `−0.95`; `0.45 dex` at −30 °C, Table 6b).
- **Blocked/skipped URLs (no anti-bot bypass):** GloPINE Zenodo (`18245406` / `16745514`, HTTP 403) and `nature.com/articles/s41612-025-01291-7` (HTTP 503).

---

## Harmonized Open Observational Dataset

Stored offline in `data/inp_observations_1K.csv` (1.01 MB), `data/neumayer_heated_pairs.csv` (13 KB), external unseen-years validation `data/villum_sze2023_1K.csv` (174 KB; 181 filters, 2,725 bins, 2018–2020, `10.1594/PANGAEA.953838`), and six compact co-located aerosol tables (`data/ps106_berner_stages.csv`, `data/ps106_filter_times.csv`, `data/neumayer_2017_las_daily.csv`, `data/neumayer_matched_aerosol.csv`, `data/arctic_coastal_freud_stations.csv`, `data/arctic_coastal_freud_matched.csv`; 58 KB combined):

| Dataset / Archive | DOI | Platform / Location | Period | Filters / Rows | Bins (pos / left / right) | T range (°C, all / ok) |
|---|---|---|---|---:|---:|---|
| Wex et al. (2019) Alert | `10.1594/PANGAEA.899656` | Coastal, 82.50 °N, 62.33 °W | Apr 2015–Apr 2016 | 38 | 596 (401 / 195 / 0) | −23 to −2 |
| Wex et al. (2019) Ny-Ålesund | `10.1594/PANGAEA.899696` | Coastal, 78.92 °N, 11.93 °E | Mar–Sep 2012 | 13 | 240 (164 / 76 / 0) | −23 to −2 |
| Wex et al. (2019) Utqiagvik | `10.1594/PANGAEA.899698` | Coastal, 71.30 °N, 156.60 °W | Jun 2012–May 2013 | 41 | 605 (374 / 231 / 0) | −20 to −2 |
| Wex et al. (2019) Villum | `10.1594/PANGAEA.899700` | Coastal, 81.60 °N, 16.67 °W | Dec 2013–Dec 2015 | 11 | 165 (101 / 64 / 0) | −21 to −2 |
| Freud et al. (2017) Pan-Arctic PSDs | `10.1594/PANGAEA.877328`, `877329`, `877330`, `877332` | Alert, Utqiagvik, Villum, Zeppelin/Ny-Ålesund (20–500 nm dry) | 2007–2015 | **78,623 hr** + **20/103** `≥24 h` matched | Station annual/seasonal + exact window `S_tot` | — |
| Hartmann et al. (2020) PS106 | `10.1594/PANGAEA.919194` | Shipborne, 54.5–83.0 °N | May–Jul 2017 | 181 | 4,639 (2,189 / 2,439 / 11) | −28 to −2 / −28 to −7 |
| Zeppenfeld et al. (2021) PS106 Berner ions | `10.1594/PANGAEA.932569` | Shipborne 5-stage (0.05–10 µm) | May–Jul 2017 | 15×5 stages | Matched to **179/181** PS106 filters | — |
| Hartmann et al. (2019) PAMARCMiP | `10.1594/PANGAEA.899625`–`899634` | Airborne, 79.92–81.60 °N | Mar–Apr 2018 | 10 | 223 (120 / 103 / 0) | −24 to −2 / −24 to −8 |
| Eckermann et al. (2025) Neumayer III | `10.1594/PANGAEA.974200`, `974202` (+`974189`, `974203`, `974192`) | Coastal ice shelf, 70.65 °S, 8.26 °W | Dec 2019–Dec 2021 | 38 | 706 (583 / 123 / 0) | −32 to −4 |
| Weller & Jurányi (2019–2022) NM LAS & Airchem | `10.1594/PANGAEA.899430`, `893176`, `922770`, `935343`, `945533` | SPUSO LAS (90–5000 nm) + daily ions + neph | 2017 & 2019–2021 | 297 cal days + **38/38** filters | Matched to all 38 NM filters | — |
| Eckermann et al. (2025) Princess Elisabeth | `10.1594/PANGAEA.974241` | Inland, 71.95 °S, 23.35 °E | Summer 2020–21 | 12 | 135 (81 / 54 / 0) | −28 to −11 / −28 to −11 |

Processing notes:
- **PS106 INP & Berner `S_SSA`:** `N_INP(T) = −ln(1 − f_ice) × V_water / (V_drop × V_air) / 1000` [L⁻¹] (Vali 1971); `f_ice = 0` left-censored at sample single-droplet `LOD_L`; `f_ice = 1` right-censored at `400 × LOD_L`. For each Berner stage $k$ with aerodynamic cutoffs $[d_{a,k,\min}, d_{a,k,\max}]$, dry sea-salt mass is $M_{\mathrm{ss},k} = 3.256\,[\mathrm{Na}^+]_k$ [ng m⁻³] and dry surface area is $S_k = 6\times 10^{-3} M_{\mathrm{ss},k} / (\rho_{\mathrm{ss}}\, d_{g,k})$ [µm² cm⁻³] ($\rho_{\mathrm{ss}} = 2.16\ \mathrm{g\ cm^{-3}}$), evaluated for both dry impaction ($d_{g,k} = d_{a,k}/\sqrt{2.16}$, `S_ssa_dry_A`) and 75–80% ambient-RH impaction ($d_{g,k} = d_{a,k}/(1.8\sqrt{1.18})$, `S_ssa_dry_B`), overlap-weighted onto each INP filter window (`179/181` filters).
- **Neumayer III blind floor, heated pairs, and LAS–ion calibration:** True left-censoring threshold from `N_unsubtracted − N_subtracted` (`974189 − 974200` INDA, `974203 − 974202` LINA); `f_labile = (K_unh − K_hea) / K_unh` (`n = 126` pairs across 28 filters; 31 reversed). From 2017 LAS 3340 dry PSD (`899430`, 64 log₁₀ bins, 90–5000 nm, RH ≪ 30%) paired with 2017 daily ions (`893176`, `n = 297` days), integrated LAS mass (`V_tot × 2.16`) closes daily chemical mass (`3.256 Na⁺ + SO₄²⁻ + MSA`) at median ratio `0.926` (`0.908` for `≥ 250 nm` vs. `3.256 Na⁺`), calibrating winter (`n = 130` MJJAS days, `r = 0.894–0.901`) `S/M_ss = 6.07 / 3.33 / 1.51 µm² cm⁻³ per µg m⁻³` (total / `≥ 250 nm` / `≥ 500 nm`), independently cross-checked against co-located nephelometer scattering `scgreen` (`r = 0.736`, `0.97 µm² cm⁻³ per Mm⁻¹`).
- **Arctic coastal pan-Arctic PSD (`Freud et al. 2017`, `877328/877329/877330/877332`):** All four stations share 29 uniform `Δlog₁₀ D_p = 0.05000` bins (`20.0–502.38 nm` dry mobility diameter); base-10 normalization is verified directly against each file's reported total concentration `CP` (`median(N_int / CP) = 1.0000` at all four sites). Hourly total dry submicron surface area `S_tot = Σ π D_p² (dN/dlog₁₀ D_p) Δlog₁₀ D_p` is averaged onto exact Wex et al. (2019) filter intervals (`20` filters with `≥ 24 h` overlap: 8 Ny-Ålesund, 11 Utqiagvik, 1 Villum) and summarized by station and season across all `78,623` hours. Note: `S_tot` includes all submicron chemical species (not SSA alone) and excludes `> 500 nm` coarse particles, and Ny-Ålesund DMPS is at Zeppelin (474 m a.s.l.) vs. Gruvebadet (50 m a.s.l.).

---

## Model Formulation and Empirical Baselines

### Three-Component Physical Model (`Dust + SSA + BIO`)

$$N_{\mathrm{INP}}(T_C) = S_{\mathrm{dust}}\,\mathcal{B}_{\mathrm{dust}}(T_C, d_d) + S_{\mathrm{SSA}}\,\mathcal{B}(n_{s,\mathrm{M18}}, d_s) + A_{\mathrm{bio}}\left[1 + \exp\big(0.65\,(T_C + 12.0)\big)\right]^{-1}$$

$$\mathcal{B}(n_s, d_p) = \frac{10^{-9}}{\pi d_p^2}\left(1 - e^{-n_s(T)\,\pi d_p^2}\right)$$

with `d_d = 1.0 µm` (base; swept `0.5–5.0 µm`) and `d_s = 0.5 µm`. Crucially, **only one dust parameterization is included at a time** (no double-counting of dust):
- **`3comp_U17` — Ullrich et al. (2017) bulk desert dust:** `n_s(T) = exp(150.577 − 0.517 T_K)` [`m⁻²`], log₁₀ slope `−0.225 K⁻¹`.
- **`3comp_KF` — Atkinson et al. (2013) K-feldspar (`f_KF = 0.05`):** `n_s(T) = 10⁴ exp(−1.038 T_K + 275.26)` [`m⁻²`], log₁₀ slope `−0.451 K⁻¹`, Poisson-saturated at cold `T` (`n_s π d_d² = 1.50` at −25 °C, `269` at −30 °C).
- **`3comp_H25opt` / `Dust_Herbert2025_opt` (ablation & single-curve baseline) — Herbert et al. (2025, ACP 25:291, Sect. 5.4) optimized hypothetical total-dust parameterization:** `n_s(T) = exp(−0.4 T_K + 110.777)` [`cm⁻²`] for −10 to −30 °C (multiplied by `10⁴` for `m⁻²`; log₁₀ slope `−0.174 K⁻¹`, verified against 5% Atkinson 2013 at −20 °C: `1.36×10⁴` vs. `1.33×10⁴ cm⁻²`). Herbert et al. (2025, Sect. 5.4) introduces this curve as a replacement parameterization of total dust INP activity and explicitly states that further work is required to establish whether the shallow slope comes from organic material or another INP species; it is therefore never added to K-feldspar and never reported as an organic contribution.
- **McCluskey et al. (2018a/b) SSA:** `n_s(T) = exp(−0.545 T_C + 1.0125)` [`m⁻²`] (per unit dry SSA surface area; log₁₀ slope `−0.237 K⁻¹`). Cross-checked against Wilson et al. (2015) PMOA: at −20 °C and `S_SSA = 9.22 µm² cm⁻³`, McCluskey predicts `1.37 m⁻³`, equivalent to `PMOC = 0.00247 µg m⁻³`.
- **BIO sigmoid:** Fixed *a priori* (`T_mid = −12.0 °C`, `steep = 0.65 K⁻¹`) with zero CV selection leakage. Across the tested grid (`T_mid ∈ [−14, −9] °C`, `steep ∈ [0.40, 0.75] K⁻¹`), Arctic coastal 5-fold CV RMSE spans `[0.638, 0.733] dex` (`3comp_U17_fixedSSA`) and `[0.645, 0.892] dex` (`3comp_KF_fixedSSA`).

### Empirical Censored Baselines

On the exact same CV folds and transfer splits we fit censored log₁₀-normal Tobit polynomials of degree `d ∈ {1, 2, 3}` (`Tobit_linear_T`, `Tobit_quad_T`, `Tobit_cubic_T`; 2, 3, and 4 mean parameters plus `σ`) and a non-parametric per-1 K-bin Tobit oracle (`Oracle_1K_bin`) to estimate the irreducible between-filter variance floor.

**Reference `S_SSA` anchors for conditional tables:** COMBLE-MIP Zeppelin springtime median `PSD_ZSM` (Williams et al. 2024, ACP 24:11791): Mode 2 (50% SSA → `6.42 µm² cm⁻³`) + Mode 3 bg (`2.80 µm² cm⁻³`) = **`9.22 µm² cm⁻³`**; Andenes CAO Mode 3 (`8 cm⁻³` → `11.03 µm² cm⁻³`) gives **`17.45 µm² cm⁻³`**. For PS106 and Neumayer III, the conditional reference anchors (`12.0` and `0.15 µm² cm⁻³`) are directly confronted against the co-located measured dry sea-salt surface areas (`1.09–1.45` and `1.96–3.58 µm² cm⁻³`) in Section 3 below.

---

## Key Quantitative Results

### 1. Five-Fold Sample-Blocked CV vs. Stronger Empirical, Oracle, and Single-Curve Baselines

Format: `RMSE / MBE [dex] / ΔP_bias [K] / NLL/obs / ≤ 3×LOD`.

| Model | Arctic Coastal (103 filters) | Arctic Ocean PS106 (181 filters) | Antarctic Neumayer III (38 filters) |
|---|---|---|---|
| **Non-parametric `Oracle_1K_bin`** | 0.648 / −0.102 / −0.61 / 0.748 / 0.931 | 0.566 / −0.163 / −2.78 / 0.531 / 0.978 | 0.896 / −0.178 / +0.10 / 1.232 / 0.862 |
| **Empirical `Tobit_linear_T`** (2 params) | 0.724 / −0.198 / −5.20 / 0.867 / 0.951 | 0.589 / −0.164 / −2.64 / 0.549 / 0.964 | 0.905 / −0.204 / +0.01 / 1.276 / 0.667 |
| **Empirical `Tobit_quad_T`** (3 params) | **0.660 / −0.115 / +2.20 / 0.762 / 0.949** | **0.573 / −0.166 / −2.79 / 0.537 / 0.972** | **0.876 / −0.192 / +0.72 / 1.246 / 0.642** |
| **Empirical `Tobit_cubic_T`** (4 params) | **0.639 / −0.099 / −2.00 / 0.738 / 0.935** | **0.570 / −0.167 / −2.68 / 0.537 / 0.973** | **0.839 / −0.181 / −0.08 / 1.200 / 0.870** |
| `KF_Atkinson2013` only | 1.388 / −0.119 / −16.45 / 1.174 / 0.993 | 1.359 / −0.149 / −14.08 / 0.858 / 0.986 | 1.455 / −0.323 / −11.56 / 1.656 / 0.553 |
| `Dust_Ullrich2017` only | 0.725 / −0.197 / −5.20 / 0.867 / 0.954 | 0.654 / −0.141 / −4.35 / 0.567 / 0.971 | 0.919 / −0.216 / −2.32 / 1.291 / 0.667 |
| **`Dust_Herbert2025_opt` only** | **0.683 / −0.280 / −2.65 / 0.915 / 0.906** | **0.571 / −0.184 / −1.75 / 0.554 / 0.957** | **0.890 / −0.206 / +0.43 / 1.263 / 0.667** |
| `SSA_McCluskey2018` only | 0.745 / −0.184 / −5.81 / 0.870 / 0.963 | 0.687 / −0.136 / −4.99 / 0.582 / 0.978 | 0.940 / −0.222 / −3.03 / 1.311 / 0.675 |
| `U17 + BIO` (2-comp) | 0.639 / −0.197 / −2.32 / 0.816 / 0.920 | 0.562 / −0.166 / −2.41 / 0.533 / 0.972 | 0.880 / −0.195 / +0.52 / 1.247 / 0.724 |
| `KF + BIO` (2-comp) | 0.648 / −0.202 / −4.85 / 0.829 / 0.917 | 0.586 / −0.179 / −2.79 / 0.552 / 0.976 | 0.849 / −0.178 / +0.03 / 1.205 / 0.772 |
| `H25opt + BIO` (2-comp) | 0.644 / −0.230 / +0.62 / 0.852 / 0.908 | 0.571 / −0.184 / −1.75 / 0.554 / 0.957 | 0.896 / −0.204 / +0.96 / 1.266 / 0.667 |
| `SSA + BIO` (2-comp) | 0.640 / −0.192 / −2.70 / 0.813 / 0.920 | 0.562 / −0.164 / −2.53 / 0.531 / 0.973 | 0.878 / −0.194 / +0.41 / 1.245 / 0.675 |
| **`3comp_U17_fixedSSA`** | **0.639 / −0.197 / −2.34 / 0.816 / 0.920** | **0.562 / −0.166 / −2.43 / 0.533 / 0.972** | **0.880 / −0.198 / +0.48 / 1.246 / 0.683** |
| `3comp_U17_freeSSA` | 0.640 / −0.192 / −2.70 / 0.813 / 0.920 | 0.562 / −0.164 / −2.53 / 0.531 / 0.973 | 0.878 / −0.194 / +0.41 / 1.245 / 0.675 |
| **`3comp_KF_fixedSSA`** | **0.646 / −0.204 / −4.54 / 0.826 / 0.917** | **0.579 / −0.184 / −2.75 / 0.544 / 0.978** | **0.842 / −0.156 / −0.13 / 1.211 / 0.764** |
| `3comp_KF_freeSSA` | 0.640 / −0.192 / −2.70 / 0.813 / 0.920 | 0.562 / −0.162 / −2.70 / 0.529 / 0.976 | 0.852 / −0.180 / +0.02 / 1.211 / 0.780 |
| `3comp_H25opt_fixedSSA` | 0.646 / −0.233 / +0.41 / 0.843 / 0.915 | 0.572 / −0.185 / −1.95 / 0.550 / 0.959 | 0.891 / −0.229 / +0.81 / 1.252 / 0.724 |
| `3comp_H25opt_freeSSA` | 0.640 / −0.192 / −2.70 / 0.813 / 0.920 | 0.562 / −0.164 / −2.53 / 0.531 / 0.973 | 0.878 / −0.194 / +0.41 / 1.245 / 0.675 |

*Paired filter-cluster bootstrap (`B = 2000`) and Wilcoxon signed-rank tests (`3comp_U17_fixedSSA` minus baseline; negative `Δ` favors species model):* On Arctic coastal 5-fold CV (`n = 103` filters), `3comp_U17_fixedSSA` vs. `Tobit_quad_T` has `ΔRMSE = −0.021 [−0.046, +0.003] dex` (`p = 0.22`, not significant) and significantly *worse* held-out NLL (`ΔNLL/obs = +0.053 [+0.032, +0.074]`, `p = 4.9×10⁻⁶`); vs. `Tobit_cubic_T`, `ΔRMSE = −0.000 [−0.025, +0.025]` (`p = 0.27`) and `ΔNLL/obs = +0.077 [+0.053, +0.101]` (`p = 2.0×10⁻⁷`); vs. `Dust_Herbert2025_opt`, `ΔRMSE = −0.044 [−0.062, −0.025]` (`p = 2.4×10⁻⁵`). On PS106 (`n = 181` filters), gains over `Dust_Herbert2025_opt`, `Tobit_quad_T`, and `Tobit_cubic_T` are tiny but consistent (`ΔRMSE = −0.009 / −0.012 / −0.008 dex`, `p ≤ 6.4×10⁻⁴`). On Neumayer III (`n = 38` filters, `37` ok), `3comp_U17_fixedSSA` has `ΔRMSE = −0.010 [−0.035, +0.015]` (`p = 0.057`) vs. `Dust_Herbert2025_opt` and `+0.004 [−0.034, +0.053]` (`p = 0.35`) vs. `Tobit_quad_T` (`+0.041`, `p = 0.031` vs. `Tobit_cubic_T`), while `3comp_KF_fixedSSA` ties `Tobit_cubic_T` (`ΔRMSE = +0.003 [−0.081, +0.101]`, `p = 0.92`).

*5-seed CV stability (`mean ± SD` RMSE):* Arctic coastal `Dust_Herbert2025_opt = 0.6829 ± 0.0026`, `Tobit_quad_T = 0.6614 ± 0.0052`, `Tobit_cubic_T = 0.6386 ± 0.0047`, `3comp_U17_fixedSSA = 0.6392 ± 0.0035`, `3comp_KF_fixedSSA = 0.6455 ± 0.0034`; PS106 `0.5709 ± 0.0005`, `0.5732 ± 0.0007`, `0.5700 ± 0.0007`, `0.5618 ± 0.0006`, `0.5794 ± 0.0006`; Neumayer III `0.8878 ± 0.0039`, `0.8612 ± 0.0098`, `0.8302 ± 0.0048`, `0.8743 ± 0.0041`, `0.8399 ± 0.0026`.

*Season-aware 5-fold CV on Arctic Coastal (exact same 5 folds):* `SharedDust_SeasBio_U17` (5 params: 1 shared `S_dust` + 4 seasonal `A_bio`) achieves **`0.6014 dex`** (`NLL/obs = 0.784`), vs. `Season_3comp_U17_fix` (8 params: `0.6029`, `0.787`), `Season_3comp_KF_fix` (8 params: `0.6153`, `0.800`), `Season_Tobit_quad_T` (12 params: `0.6154`, `0.719`), and `Season_Tobit_cubic_T` (16 params: `0.6023`, `0.700`).

*Context (Herbert et al. 2025 Table 1, UKESM1 forward global CTM, not apples-to-apples with regional fitted loadings):* Arctic `Harrison 2019 = 1.85 (−1.4)`, `Atkinson 2013 = 1.69 (−0.8)`, `O'Sullivan 2014 = 1.19 (+0.4)`, `Optimized = 1.10 (+0.4)`; Global `Optimized = 0.71 (0.0, ΔP_bias = −0.6 K)`; Southern Ocean `Optimized = 0.54 (−0.2)`.

### 2. Spatial, Seasonal, Cross-Campaign, and Out-of-Range Extrapolation CV (RMSE [dex])

| Transfer / Holdout Test | `Tobit_linear_T` | `Tobit_quad_T` | `Tobit_cubic_T` | `Dust_H25opt` | `3comp_U17_fix` | `3comp_KF_fix` |
|---|---:|---:|---:|---:|---:|---:|
| LOSO station: Alert | 0.769 | 0.690 | 0.674 | 0.713 | **0.668** | 0.683 |
| LOSO station: Ny-Ålesund | 0.732 | 0.652 | **0.620** | 0.733 | 0.670 | 0.690 |
| LOSO station: Utqiagvik | 0.673 | 0.676 | 0.665 | 0.651 | **0.637** | **0.637** |
| LOSO station: Villum | 0.740 | 0.639 | **0.594** | 0.663 | 0.606 | 0.601 |
| LOSO season: DJF | 0.718 | 0.714 | 0.690 | 0.643 | **0.639** | 0.644 |
| LOSO season: MAM | 0.677 | 0.621 | 0.581 | 0.549 | **0.536** | 0.554 |
| LOSO season: JJA | 0.952 | 0.816 | **0.783** | 0.940 | 0.850 | 0.845 |
| LOSO season: SON | 0.730 | **0.642** | 0.648 | 0.715 | 0.656 | 0.665 |
| **AC (`−23..−2`) → PS106 ALL (`−28..−2`)** | 0.651 | **1.565** | **0.842** | 0.631 | **0.575** | 0.641 |
| **AC (`−23..−2`) → PS106 (`T ≤ −18 °C`)** | 0.572 | **1.764** | **0.890** | 0.526 | **0.485** | 0.579 |
| **AC (`−23..−2`) → PS106 extrap (`T ≤ −24 °C`)** | 0.519 | **2.535** | **1.233** | 0.528 | **0.417** | 0.591 |
| AC (`−23..−2`) → PAMARCMiP (`−24..−2`) | **0.527** | 0.895 | 0.551 | 0.607 | 0.575 | 0.556 |
| NM (`−32..−4`) → Princess Elisabeth (`−28..−11`) | 0.871 | 0.902 | 0.875 | 0.873 | 0.871 | **0.835** |
| **PS106 warm (`T ≥ −20`) → cold (`T < −20`)** | 0.603 | 0.662 | **2.579** | 0.537 | **0.451** | 0.702 |
| NM warm (`T ≥ −22`) → cold (`T < −22`) | 1.593 | **0.775** | 0.963 | 0.877 | 0.865 | 0.861 |
| **Unseen-years AC (`2012–16`) → Sze (2023) Villum ALL (`2018–20`, `−30..−4`)** | 0.723 | **0.796** | 0.710 | 0.660 | **0.637** | 0.689 |
| **Unseen-years AC → Sze (2023) Villum extrap (`T ≤ −24`, `n = 59` filt)** | 0.930 | **1.644** | **1.425** | **0.377** | 0.489 | 1.058 |
| **Seasonal unseen-years AC → Sze (2023) ALL (`5p SharedDust` vs. `12p/16p` seas. poly)** | — | **0.770** | **0.657** | 0.598 | **0.580** (`5p`) | 0.696 (`8p`) |

*Takeaway:* Within the training temperature support (LOSO and 5-fold within-filter shape), empirical polynomials remain competitive with or slightly better than the 3-component models (`RMSE_shape` on filters with `≥ 3` positive bins: Arctic coastal `Tobit_cubic_T 0.255` vs. `3comp_U17 0.265`, `Tobit_quad_T 0.269`, `Dust_H25opt 0.290`; PS106 `3comp_U17 0.309` vs. `Tobit_cubic_T 0.313`, `Tobit_quad_T 0.317`; Neumayer `3comp_KF 0.621` vs. `Tobit_cubic_T 0.624`, `3comp_U17 0.658`). Under **out-of-range cold-tail extrapolation**, unconstrained polynomials fail sharply across filters while monotonic `3comp_U17_fixedSSA` stays accurate: on `AC → PS106 T ≤ −24 °C` (`n = 165` filters), paired filter-bootstrap `ΔRMSE` is **`−2.118 [−2.164, −2.070] dex`** (`Wilcoxon p = 7.9×10⁻²⁹`) vs. `Tobit_quad_T`, **`−0.816 [−0.894, −0.735] dex`** (`p = 1.2×10⁻¹⁷`) vs. `Tobit_cubic_T`, **`−0.111 [−0.126, −0.092] dex`** (`p = 3.6×10⁻¹⁹`) vs. `Dust_Herbert2025_opt`, and `−0.102 [−0.163, −0.038]` (`p = 0.77`) vs. `Tobit_linear_T`; on `PS106 T ≥ −20 → T < −20 °C` (`n = 179` filters, `178` ok), paired `ΔRMSE` is **`−2.128 [−2.239, −2.016]`** (`p = 7.4×10⁻²⁸`) vs. `Tobit_cubic_T`, **`−0.211 [−0.235, −0.187]`** (`p = 3.4×10⁻²⁵`) vs. `Tobit_quad_T`, **`−0.152 [−0.172, −0.131]`** (`p = 8.8×10⁻²³`) vs. `Tobit_linear_T`, and **`−0.086 [−0.100, −0.071]`** (`p = 4.2×10⁻¹⁹`) vs. `Dust_Herbert2025_opt`; on unseen-years `AC → Sze (2023) Villum` (`n = 181` filters all-`T` / `59` filters `T ≤ −24 °C`), `3comp_U17_fixedSSA` beats `Tobit_quad_T` (`−0.159`, `p = 1.6×10⁻²⁰` / **`−1.155`**, `p = 2.4×10⁻¹¹`) and `Tobit_cubic_T` (`−0.072`, `p = 6.2×10⁻⁶` / **`−0.935`**, `p = 2.4×10⁻¹¹`), beats `Dust_Herbert2025_opt` overall (`−0.023`, `p = 3.7×10⁻⁵`), and trails `Dust_Herbert2025_opt` slightly on the `T ≤ −24 °C` tail (`+0.112`, `p = 0.036`). Single monotonic curves (`Tobit_linear_T`, `Dust_Ullrich2017`, `Dust_Herbert2025_opt`) avoid polynomial blow-up, keeping the species-model gain over the best single monotonic curve modest (`~0.02–0.11 dex`).

### 3. Direct Co-Located Aerosol Constraints (All Three Domains) and Profile-Likelihood Conditional Ranges

#### 3a. Sample-Matched Co-Located Aerosol Constraints (`PANGAEA.932569`, `899430/893176/922770/935343/945533` & `877328–877332`)

| Campaign (matched) | Co-located Aerosol Surface-Area Estimate | Median [IQR] (µm² cm⁻³) | Direct McCluskey (2018) / Free-Fit Confrontation | Sample-Matched Fit / Correlation Outcome |
|---|---|---|---|---|
| **PS106** (`179/181`) | Berner 5-stage dry impaction (`S_ssa_dry_A`; `≥ 0.42 µm` `0.66`) | **1.09** [0.45, 2.09] | **1.09%** of obs −20 °C INPs (20–88× below free `S_SSA = 72–96`) | `3comp_U17`: **91.0/1.0/8.0%** (`+13.3`, CV `0.556`); `3comp_KF`: 64.1/2.1/33.8% (`+198.1`, CV `0.579`) |
| **PS106** (`179/181`) | Berner 5-stage 75–80% RH (`S_ssa_dry_B`) | **1.45** [0.60, 2.78] | **1.45%** of obs −20 °C INPs (total inorganic ions median `4.93`) | `3comp_U17`: **90.6/1.3/8.0%** (`+11.6`, CV `0.556`); `3comp_KF`: 63.5/2.8/33.7% (`+190.5`) |
| **Neumayer III** (`38/38`) | LAS-calibrated `Na⁺` (`D_p ≥ 500 nm`) | **0.89** [0.43, 1.41] | **Overpredicts by `+0.25 dex`** at −20 °C (all-`T` MBE `−0.011`) | `3comp_U17`: `+175.5` (MBE `+0.139`); `3comp_KF`: `+222.9` (MBE `+0.161`) |
| **Neumayer III** (`38/38`) | LAS-calibrated `Na⁺` (`D_p ≥ 250 nm`; neph `2.70`) | **1.96** [0.96, 3.11] | **Overpredicts by `+0.59 dex`** at −20 °C (all-`T` MBE **`+0.334`**) | `3comp_U17`: `+370.3` (MBE `+0.420`); `3comp_KF`: `+421.0` (MBE `+0.420`) |
| **Neumayer III** (`38/38`) | LAS-calibrated `Na⁺` (`90–5000 nm` total) | **3.58** [1.75, 5.67] | **Overpredicts by `+0.85 dex`** at −20 °C (all-`T` MBE **`+0.595`**) | `3comp_U17`: `+542.2` (MBE `+0.649`); `3comp_KF`: `+593.0` (MBE `+0.649`) |
| **Arctic Coastal** (`78,623 hr`; `20` `≥24 h`) | Freud (2017) total dry submicron `S_tot (20–500 nm)`, ALL species | **6.42–18.16** ann. (**18.18** [9.89, 23.48], max `30.22` matched; JJA `3.06–7.39`, SON `2.98–8.88`) | Free-fit `S_SSA` (`86.8` pooled; `247.9` JJA; `196.4` SON) is **`4.8–13.5×` ann. (`22.1–81.0×` JJA/SON)** total submicron `S_tot` | Time-matched `r(log₁₀ N_INP, log₁₀ S_tot) = −0.786` (`p=1.1×10⁻⁴`, `ρ=−0.812`) at −15 °C (`n=18`) and `−0.845` (`p=7.4×10⁻⁵`) at −18 °C (`n=15`) |

*Ion correlations, Arctic coastal PSD check, & Antarctic seasonal sea-ice test:* On PS106 (`n = 164` at −20 °C), raw `r(log₁₀ N_INP, S_SSA) = +0.398` (`p = 1.3×10⁻⁷`) is driven by latitude (`r(N_INP, lat) = −0.459`, `p = 6.1×10⁻¹⁰`; `r(S_SSA, lat) = −0.753`); partial `r(N_INP, S_SSA | lat) = +0.061` (`p = 0.434`). Berner stage log-uniform vs. midpoint `<1/d>` differs by only `4.5–5.1%`, and accounting for chlorine depletion (`Na+Cl+Mg+0.252 Na`) yields `1.02 µm² cm⁻³` vs. `1.09 µm² cm⁻³`. On the four Wex et al. (2019) Arctic coastal stations, Freud et al. (2017) annual (JJA / SON) medians of total dry submicron `S_tot (20–500 nm)` are `6.42` (`3.06 / 2.98`, Alert), `6.56` (`3.08 / 3.92`, Villum), `7.06` (`6.37 / 3.28`, Ny-Ålesund/Zeppelin), and `18.16 µm² cm⁻³` (`7.39 / 8.88`, Utqiagvik); even within Ny-Ålesund alone (`n = 8` matched filters, `56–94 h` overlap), `S_tot` drops 15-fold from April Arctic haze (`21.4 µm² cm⁻³`) to August–September (`1.4–1.8 µm² cm⁻³`) while `N_INP` rises (`r = −0.698, ρ = −0.762, p = 0.028` at −15 °C; `r = −0.967, p = 0.0017` at −18 °C, `n = 6`), mirroring Wex et al.'s (2019, Table 1) negative/null correlations with bulk `Na`, `Cl`, and `sulfate`. On Neumayer III (`n = 31–42`), `Na⁺`, `nss-Ca²⁺`, and `MSA` all show `|r| ≤ 0.23` (`p > 0.20`) across −15, −20, and −25 °C; crucially, stratifying by season directly tests the sea-ice-salt mechanism: in austral summer **DJF** (`n = 11`, open coastal waters, peak `MSA = 116.0 ng m⁻³`, `Na⁺ = 78.8 ng m⁻³`, `S_SSA(≥ 250 nm) = 0.86 µm² cm⁻³`), McCluskey (2018a/b) matches observed −20 °C INPs to within **`−0.03 dex`** (`−3.89` vs. `−3.86`; all-`T` MBE `−0.19` for `≥ 250 nm`, `+0.07` for total), whereas across **MAM → JJA → SON** as `MSA` collapses (`46.8 → 1.7 → 10.6 ng m⁻³`) and sea-ice `Na⁺` quadruples (`154.7 → 195.6 → 302.6 ng m⁻³`; `S_SSA(≥ 250 nm) = 1.68 → 2.12 → 3.28 µm² cm⁻³`), observed `N_INP(−20 °C)` edges slightly *lower* (`−4.06 → −4.10 → −4.14`), driving systematic McCluskey overprediction of **`+0.46`, `+0.60`, and `+0.83 dex`** at −20 °C (all-`T` MBE `+0.56 / +0.61 / +0.51` for `≥ 250 nm`; `+0.82 / +0.87 / +0.77` for total).

#### 3b. Profile Likelihood Over `S_SSA` and Full Conditional-Scenario Share Ranges (Including Free Fit)

Linear-space basis diagnostics on −23 to −2 °C: `3comp_U17` has `cond = 128.27` and `cos(U17, M18) = 0.9997` (near-collinear slopes: `−0.225` vs. `−0.237 dex K⁻¹`), while `3comp_KF` has `cond = 10.69` and `cos(KF, M18) = 0.9639` (`−0.451` vs. `−0.237 dex K⁻¹`).

| Domain & Model | Anchor / Scenario (`S_SSA`, µm² cm⁻³) | NLL | `2ΔNLL` vs. free | In-sample RMSE | `log₁₀ N(−20 °C)` | −20 °C `D / S / B` (%) | −15 °C `D / S / B` (%) |
|---|---|---:|---:|---:|---:|---|---|
| **Arctic Coastal ALL** (`3comp_U17`) | **free MLE (`86.8`)** | **1295.15** | **0.00** | 0.636 | −1.836 | **0.0 / 88.6 / 11.4** | **0.0 / 36.7 / 63.3** |
| | `3.0` (low) | 1300.18 | +10.07 | 0.634 | −1.884 | 84.1 / 3.4 / 12.5 | 36.1 / 1.3 / 62.6 |
| | **`9.22` (ZSM ref)** | 1299.79 | **+9.28** | 0.634 | −1.883 | **77.0 / 10.5 / 12.5** | **33.2 / 3.9 / 62.9** |
| | `17.45` (CAO ref) | 1299.27 | +8.23 | 0.634 | −1.882 | 67.6 / 19.8 / 12.5 | 29.3 / 7.4 / 63.3 |
| | `30.0` (high) | 1298.47 | +6.64 | 0.634 | −1.880 | 53.5 / 33.9 / 12.6 | 23.3 / 12.8 / 63.9 |
| | *Full range (incl. free)* | — | *0 to +10.1* | — | *−1.88 to −1.84* | ***0.0–84.1 / 3.4–88.6 / 11.4–12.6*** | ***0.0–36.1 / 1.3–36.7 / 62.6–63.9*** |
| **Arctic Coastal ALL** (`3comp_KF`) | **free MLE (`86.8`)** | **1295.15** | **0.00** | 0.636 | −1.836 | **0.0 / 88.6 / 11.4** | **0.0 / 36.7 / 63.3** |
| | `3.0` (low) | 1317.47 | +44.65 | 0.641 | −1.841 | 82.1 / 3.1 / 14.8 | 3.4 / 1.5 / 95.2 |
| | **`9.22` (ZSM ref)** | 1314.91 | **+39.52** | 0.640 | −1.864 | **74.6 / 10.0 / 15.3** | **2.9 / 4.5 / 92.6** |
| | `17.45` (CAO ref) | 1311.66 | +33.01 | 0.639 | −1.892 | 63.7 / 20.3 / 16.0 | 2.3 / 8.4 / 89.3 |
| | `30.0` (high) | 1307.05 | +23.81 | 0.637 | −1.926 | 45.5 / 37.7 / 16.7 | 1.5 / 14.2 / 84.4 |
| | *Full range (incl. free)* | — | *0 to +44.7* | — | *−1.93 to −1.84* | ***0.0–82.1 / 3.1–88.6 / 11.4–16.7*** | ***0.0–3.4 / 1.5–36.7 / 63.3–95.2*** |
| **PS106 MJJ** (`3comp_U17`) | **free MLE (`96.4`)** | **2448.47** | **0.00** | 0.559 | −1.797 | **0.0 / 90.1 / 9.9** | **0.0 / 40.3 / 59.7** |
| | **matched Berner (`1.09–1.45` med)** | — | **+11.7 to +13.3** | 0.554 | −1.77 | **90.6–91.0 / 1.0–1.3 / 8.0** | — |
| | `12.0` (ref) | 2456.44 | +15.93 | 0.559 | −1.773 | 81.0 / 10.6 / 8.4 | 43.0 / 4.9 / 52.1 |
| | *Full range (matched to free)* | — | *0 to +18.2* | — | *−1.80 to −1.77* | ***0.0–91.0 / 1.0–90.1 / 8.0–9.9*** | ***0.0–47.6 / 1.2–40.3 / 51.2–59.7*** |
| **PS106 MJJ** (`3comp_KF`) | **free MLE (`71.7`)** | **2435.57** | **0.00** | 0.559 | −1.860 | **9.5 / 77.4 / 13.0** | **0.3 / 30.6 / 69.1** |
| | **matched Berner (`1.09–1.45` med)** | — | **+190.5 to +198.1** | 0.577 | −2.09 | **63.5–64.1 / 2.1–2.8 / 33.7–33.8** | — |
| | `12.0` (ref) | 2510.34 | +149.54 | 0.576 | −2.063 | 50.0 / 20.7 / 29.3 | 1.0 / 4.9 / 94.0 |
| | *Full range (matched to free)* | — | *0 to +202.8* | — | *−2.09 to −1.86* | ***9.5–64.1 / 2.1–77.4 / 13.0–33.8*** | ***0.3–1.1 / 1.2–30.6 / 69.1–97.7*** |
| **Neumayer III ALL** (`3comp_U17`) | **free MLE (`0.293`)** | **860.28** | **0.00** | 0.852 | −4.264 | **0.0 / 80.4 / 19.6** | **0.0 / 23.4 / 76.6** |
| | **`0.15` (eff. active area)** | 861.15 | **+1.73** | 0.854 | −4.250 | **41.9 / 39.8 / 18.3** | **14.4 / 11.9 / 73.7** |
| | *Full range (`0.05–1.50` + free)* | — | *0 to +264.9* | — | *−4.26 to −3.64* | ***0.0–70.0 / 12.8–97.7 / 2.3–19.6*** | ***0.0–24.8 / 3.9–75.6 / 24.4–76.6*** |
| **Neumayer III ALL** (`3comp_KF`) | **free MLE (`0.015`)** | **834.91** | **0.00** | 0.826 | −4.448 | **54.3 / 6.1 / 39.6** | **0.9 / 1.1 / 98.0** |
| | **`0.15` (eff. active area)** | 841.15 | **+12.49** | 0.823 | −4.339 | **25.1 / 48.8 / 26.1** | **0.5 / 12.2 / 87.3** |
| | *Full range (`free–1.50`)* | — | *0 to +315.7* | — | *−4.45 to −3.64* | ***0.0–54.3 / 6.1–97.7 / 2.3–39.6*** | ***0.0–0.9 / 1.1–75.6 / 24.4–98.0*** |

### 4. Seasonal & Regional Total Spectra and Conditional vs. Free-Fit Scenarios

Total `log₁₀ N_INP` 95% CIs are from filter-block bootstrap (`B = 400`, `200` on PS106) and are robust across `S_SSA` anchors; species shares are shown as **conditional (`fixed S_SSA`) vs. unconstrained free fit** (sampling-only CIs at fixed `S_SSA` are stored in `data/model_results.json` with explicit warning that they exclude `S_SSA` and dust-basis uncertainty).

| Regime (filters; `n≤−20 °C`) | Model | `S_dust` (µm² cm⁻³) | `A_bio` (L⁻¹) | `log₁₀ N(−15 °C)` [95% CI] | `log₁₀ N(−20 °C)` [95% CI] | −20 °C Cond. `D/S/B` vs. Free `D/S/B` (`S_SSA_free`) | `2ΔNLL` |
|---|---|---:|---:|---|---|---|---:|
| Arctic Coastal DJF (28; 19) | `3comp_U17` | 0.0296 | 8.80e-4 | −2.78 [−2.94, −2.59] | −1.89 [−2.00, −1.80] | 82/11/7 vs. 0/94/6 (`88.8`) | +3.2 |
| Arctic Coastal MAM (30; 30) | `3comp_U17` | 0.0226 | 1.10e-3 | −2.78 [−2.89, −2.65] | −1.98 [−2.09, −1.86] | 77/13/10 vs. 0/90/10 (`67.1`) | +2.2 |
| Arctic Coastal JJA (22; **5†**) | `3comp_U17` | 0.0683† | 4.40e-3 | −2.24 [−2.40, −2.09] | −1.52 [−1.88, −1.27] | 81/4/14 vs. 0/90/10 (`248`) | +4.6 |
| Arctic Coastal SON (23; **3†**) | `3comp_U17` | 0.0559† | 2.11e-3 | −2.46 [−2.61, −2.32] | −1.63 [−1.86, −1.37] | 85/6/9 vs. 0/94/6 (`196`) | +4.5 |
| Arctic Coastal ALL (103) | `3comp_U17` | 0.0281 | 1.65e-3 | −2.64 [−2.73, −2.55] | −1.88 [−1.98, −1.79] | 77/10/12 vs. 0/89/11 (`86.8`) | +9.3 |
| Arctic Coastal ALL (103) | `3comp_KF` | 0.0771 | 2.11e-3 | −2.70 [−2.81, −2.60] | −1.86 [−2.01, −1.70] | 75/10/15 vs. 0/89/11 (`86.8`) | +39.5 |
| PS106 MJJ (181) | `3comp_U17` | 0.0381 | 1.42e-3 | −2.62 [−2.72, −2.53] | −1.77 [−1.83, −1.72] | 81/11/8 vs. 0/90/10 (`96.4`; matched `91/1/8`) | +15.9 |
| PS106 MJJ (181) | `3comp_KF` | 0.0327 | 2.55e-3 | −2.62 [−2.74, −2.51] | −2.06 [−2.12, −2.01] | 50/21/29 vs. 10/77/13 (`71.7`; matched `64/2/34`) | +149.5 |
| PAMARCMiP MAM (10) | `3comp_U17` | 0.0821 | 5.47e-4 | −2.56 | −1.50 | 94/4/2 vs. 0/97/3 (`205`) | +0.7 |
| PAMARCMiP MAM (10) | `3comp_KF` | 0.1389 | 2.00e-3 | −2.71 | −1.66 | 84/6/9 vs. 1/96/3 (`200`) | +25.7 |
| Antarctic NM ALL (38) | `3comp_U17` | 6.57e-5 | 1.04e-5 | −4.91 [−5.28, −4.61] | −4.25 [−4.41, −4.08] | 42/40/18 vs. 0/80/20 (`0.293`) | +1.7 |
| Antarctic NM ALL (38) | `3comp_KF` | 8.68e-5 | 1.20e-5 | −4.92 [−5.30, −4.62] | −4.34 [−4.46, −4.20] | 25/49/26 vs. 54/6/40 (`0.015`) | +12.5 |

*†Sparse cold tail (`min T = −21 °C`, only 3–5 bins ≤ −20 °C), so JJA/SON `S_dust` is poorly constrained. Conditional anchors: `9.22` Arctic coastal/PAMARCMiP, `12.0` PS106 (with Berner-matched `1.09` noted), `0.15` Antarctic NM effective McCluskey-equivalent active area (~4–8% of measured dry sea-salt area `1.96–3.58 µm² cm⁻³`).*

### 5. Conditional Cold-Air Outbreak Sensitivity Scenarios (`T = −30 to −10 °C`; full grid in `data/spectral_predictions.csv`)

Format: `log₁₀(N_INP [L⁻¹]) (D% / S% / B%)`. Arctic `T < −23 °C` rows are extrapolated (`extrapolated=True`). Unconstrained free-fit baselines are included directly for comparison.

| Conditional Scenario | Model | −30 °C | −25 °C | −20 °C | −15 °C | −10 °C |
|---|---|---:|---:|---:|---:|---:|
| `Arctic_bg_DJF` (`S_SSA=9.22`) | `3comp_U17` | +0.30 (84/16/0) | −0.79 (86/13/1) | −1.89 (83/11/7) | −2.78 (48/5/46) | −3.59 (24/2/74) |
| `Arctic_bg_MAM` (`S_SSA=9.22`) | `3comp_U17` | +0.21 (80/20/0) | −0.89 (83/16/1) | −1.98 (77/13/10) | −2.78 (37/5/58) | −3.54 (16/2/82) |
| `Arctic_bg_MAM_freeSSA` (`S_SSA=67.1`) | `U17` / `KF` | +0.37 (0/100/0) | −0.81 (0/99/1) | −1.95 (0/90/10) | −2.78 (0/40/60) | −3.54 (0/15/85) |
| `COMBLE_CAO_MAM_base` (`S_SSA=17.45`) | `3comp_U17` | +0.28 (68/32/0) | −0.83 (72/27/1) | −1.93 (69/22/9) | −2.76 (35/10/55) | −3.53 (16/4/80) |
| `COMBLE_CAO_MAM_strongwind` (`2.67×`, `46.54`) | `3comp_U17` | +0.46 (44/56/0) | −0.67 (50/50/1) | −1.79 (50/43/7) | −2.69 (30/22/47) | −3.51 (15/10/76) |
| `COMBLE_CAO_MAM_HLD_plume_5x` | `3comp_U17` | +0.85 (91/9/0) | −0.24 (93/7/0) | −1.35 (92/6/2) | −2.38 (73/4/23) | −3.32 (48/2/49) |
| `COMBLE_CAO_MAM_base` (`S_SSA=17.45`) | `3comp_KF` | +0.16 (58/42/0) | −0.16 (94/6/0) | −1.96 (63/24/13) | −2.82 (3/11/86) | −3.48 (0/3/97) |
| `COMBLE_CAO_MAM_strongwind` (`2.67×`, `46.54`) | `3comp_KF` | +0.39 (34/66/0) | −0.12 (86/14/0) | −1.81 (45/45/10) | −2.75 (2/25/72) | −3.46 (0/9/91) |
| `COMBLE_CAO_MAM_HLD_plume_5x` | `3comp_KF` | +0.68 (87/13/0) | +0.52 (99/1/0) | −1.41 (89/7/4) | −2.78 (12/10/78) | −3.48 (0/3/96) |
| `Antarctic_SO_bg` (`S_SSA,eff=0.15`) | `3comp_U17` | −2.05 (42/58/0) | −3.18 (47/52/2) | −4.25 (42/40/18) | −4.91 (14/12/74) | −5.61 (5/4/91) |
| `Antarctic_SO_bg_freeSSA` (`S_SSA=0.293`) | `3comp_U17` | −1.99 (0/100/0) | −3.17 (0/98/2) | −4.26 (0/80/20) | −4.91 (0/23/77) | −5.60 (0/8/92) |
| `Antarctic_SO_bg` (`S_SSA,eff=0.15`) | `3comp_KF` | −2.18 (21/79/0) | −2.85 (75/24/1) | −4.34 (25/49/26) | −4.92 (1/12/87) | −5.57 (0/4/96) |
| `Antarctic_SO_bg_freeSSA` (`S_SSA=0.015`) | `3comp_KF` | −2.55 (82/18/0) | −2.73 (97/2/1) | −4.45 (54/6/40) | −4.90 (1/1/98) | −5.52 (0/0/100) |
| `Antarctic_SO_CAO_gale` (`3× SSA_eff=0.45`) | `3comp_U17` | −1.71 (19/81/0) | −2.87 (23/76/1) | −4.00 (23/66/10) | −4.82 (12/29/60) | −5.58 (5/11/84) |
| `Antarctic_SO_CAO_gale` (`3× SSA_eff=0.45`) | `3comp_KF` | −1.77 (8/92/0) | −2.68 (51/49/1) | −4.04 (13/74/13) | −4.82 (0/29/70) | −5.54 (0/10/90) |

*Note: All perturbation rows (`COMBLE_CAO_*`, `Antarctic_SO_CAO_gale`) are conditional sensitivity scenarios starting from fixed-`S_SSA` background fits rather than unconstrained attributions (`Arctic_bg_DJF` free fit at `S_SSA = 88.8` gives `0/94/6` at −20 °C; adding the Andenes CAO coarse-SSA increment `+8.23 µm² cm⁻³` to the spring free fit `S_SSA = 67.1` gives `−1.91`, `0/91/9` at −20 °C). `strongwind` scales Mode 2+3 `S_SSA` by `(20/15)^3.41 = 2.67×` as an illustrative concentration perturbation (Jaeglé et al. 2011 scales emission flux rather than equilibrium concentration).*

### 6. Convergence and Monodisperse Dust-Diameter Sensitivity (`S_SSA = 9.22`)

- **Bootstrap convergence (`Arctic_Coastal_ALL`, `fixedSSA = 9.22`):**
  - `3comp_U17`: `B = 100`: `−15 °C: −2.6406 (CIw 0.1906)`, `−20 °C: −1.8837 (CIw 0.1928)`; `B = 250`: `−2.6389 (0.1875)`, `−1.8847 (0.1778)`; `B = 500`: `−2.6378 (0.2014)`, `−1.8816 (0.1743)`; `B = 1000`: `−2.6375 (0.1971)`, `−1.8818 (0.1742)`.
  - `3comp_KF`: `B = 100`: `−15 °C: −2.7020 (CIw 0.1918)`, `−20 °C: −1.8572 (CIw 0.3426)`; `B = 250`: `−2.6997 (0.2120)`, `−1.8591 (0.3292)`; `B = 500`: `−2.6990 (0.2343)`, `−1.8581 (0.3251)`; `B = 1000`: `−2.6985 (0.2168)`, `−1.8597 (0.3298)`.
- **Temperature-bin width convergence (`fixedSSA = 9.22`, collapsing mixed `ok`/`left` rows per `(filter_id, T_bin)`):**
  - `3comp_U17`: `1 K` (`n = 1,606`): `−10 / −15 / −20 °C = −3.3807 / −2.6395 / −1.8828`; `2 K` (`n = 854`): `−3.3587 / −2.6385 / −1.9339`; `4 K` (`n = 529`): `−3.3190 / −2.6272 / −2.0097`.
  - `3comp_KF`: `1 K`: `−3.3391 / −2.7003 / −1.8639`; `2 K`: `−3.3143 / −2.6820 / −2.0324`; `4 K`: `−3.2688 / −2.6428 / −2.2622`.
- **Table 6b — Monodisperse dust diameter `d_d` sensitivity (`Arctic_Coastal_MAM`, conditional `fixedSSA = 9.22`; unconstrained free fit has `f_dust = 0.00` at all `d_d`):**

| `d_d` (µm) | `3comp_U17` NLL / `S_dust` / `−25 °C` / `−30 °C` / `f_dust(−30)` | `3comp_KF` NLL / `S_dust` / `−25 °C` / `−30 °C` / `f_dust(−30)` |
|---:|---|---|
| 0.5 | 361.65 / 0.0226 / −0.89 / +0.23 / 0.81 | 370.11 / 0.0516 / +0.02 / +0.56 / 0.91 |
| **1.0 (base)** | **361.64 / 0.0226 / −0.89 / +0.21 / 0.80** | **369.91 / 0.0525 / −0.17 / +0.06 / 0.72** |
| 2.0 | 361.64 / 0.0226 / −0.90 / +0.12 / 0.75 | 369.15 / 0.0558 / −0.61 / −0.27 / 0.41 |
| 5.0 | 361.60 / 0.0229 / −0.95 / −0.21 / 0.47 | 366.02 / 0.0762 / −1.15 / −0.43 / 0.13 |

---

## References

**Opened full-text (HTTP 200 XML/HTML):** Herbert et al. (2025, *ACP* 25:291); Wex et al. (2019, *ACP* 19:5293); Hartmann et al. (2021, *ACP* 21:11613); Jurányi & Weller (2019, *ACP* 19:14417); Chatziparaschos et al. (2025, *ACP* 25:9085); Costa-Surós et al. (2026, *ACP* 26:2667); Murray, Carslaw & Field (2021, *ACP* 21:665); Welti et al. (2020, *ACP* 20:15191); Williams et al. (2024, *ACP* 24:11791, XML abstract + COMBLE-MIP `aerosol-specification.ipynb`); Harrison et al. (2019, *ACP* 19:11343).

**Search/abstract/metadata verified:** Freud et al. (2017, *ACP* 17:8101); Sze et al. (2023, *ACP* 23:4741); O'Sullivan et al. (2014, *ACP* 14:1853); Wex, Eckermann et al. (2025, *GRL* 52, e2024GL112583); Atkinson et al. (2013, *Nature*); Ullrich et al. (2017, *JAS*); McCluskey et al. (2018a/b, *JAS/GRL*); Wilson et al. (2015, *Nature*, verbatim Eq. 3 in Herbert 2025 & Chatziparaschos 2025); Vali (1971); Jaeglé et al. (2011).

**Open PANGAEA archives used:** Wex et al. (2019) `899656`, `899696`, `899698`, `899700`; Freud et al. (2017) `877328`, `877329`, `877330`, `877332`; Sze et al. (2023) `953838`; Hartmann et al. (2019) `899625`–`899634`; Hartmann et al. (2020) `919194`; Zeppenfeld et al. (2021) `932569`; Eckermann et al. (2025) `974181`, `974188`, `974189`, `974190`, `974191`, `974192`, `974193`, `974200`, `974202`, `974203`, `974241`; Weller & Jurányi (2019) `899430`; Weller (2018–2022) `893176`, `922770`, `935343`, `945533`.

**Blocked/skipped (no bypass):** Zenodo `18245406` / `16745514` (HTTP 403); `nature.com/articles/s41612-025-01291-7` (HTTP 503).

---

## Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
bash reproduce.sh
```

Runs offline in ~120 s on 1 CPU core (< 200 MB RAM) using `data/`, regenerating `data/model_results.json`, `data/fitted_inp_params.json`, and `data/spectral_predictions.csv` deterministically.
