# PC-016012 — Can Stratospheric Aerosol Injection Increase Net Antarctic Ice-Sheet Mass Loss? (Offline 2-ESM / LARMIP-2 Estimate: Sign Depends on the Basal-Melt Law)

**Short answer (proposed verdict: `partial result`, scoped to tested ESMs, scenarios, and ice-sheet response models):**
**In our offline 2-ESM, 3-scenario, 16-LARMIP-2 assessment of four-latitude stratospheric aerosol injection (SAI) on SSP2-4.5 (obs-normalized reference SMB $= 2200\;\mathrm{Gt\,yr^{-1}}$), the sign of the cumulative grounded Antarctic ice-sheet (AIS) mass change depends on the basal-melt law — and under LARMIP-2's uniform linear melt sensitivities ($\beta = 7\text{–}16\;\mathrm{m\,yr^{-1}\,K^{-1}}$), the two Earth system models disagree in sign at 2135:**

- **Under present-day-calibrated two-stage ISMIP6 quadratic basal melt (`MeanAnt` median, sector sensitivities $1.39\text{–}6.88\;\mathrm{m\,yr^{-1}\,K^{-1}}$, all below LARMIP-2's $7\text{–}16\;\mathrm{m\,yr^{-1}\,K^{-1}}$), both ESMs are positive (SAI increases net grounded-ice loss):**
  - **CESM2-WACCM6 `ARISE-SAI-1.5` vs `SSP2-4.5`** ($n=10$ paired members, 2035–2069; 2060–2069 anomaly held constant post-2069): median $\Delta\mathrm{SLE}_{\mathrm{net}} = +3.89\;\mathrm{mm}$ at 2069 (16/16 LARMIP-2 models $>0$) and $+16.10\;\mathrm{mm}$ at 2135 (15/16 $>0$, only `UA_UNN` $<0$); `+3.12` / `+9.05 mm` under present-day-anchored `PIGL_med` (13/16 / 10/16 $>0$); `+3.85` / `+15.56 mm` under `hybrid` (16/16 / 15/16 $>0$); terminating SAI in 2070 leaves `+3.89` / `+2.20 mm` (16/16 / 14/16 $>0$).
  - **CESM2-WACCM6 `LOWER-0.5` vs `SSP2-4.5`** ($n=5$ paired members, $\Delta T_{\mathrm{glob}} = -1.475\;\mathrm{K}$): `+6.63 mm` at 2069 (16/16 $>0$) and `+26.89 mm` at 2135 (16/16 $>0$) under `MeanAnt_med` (`+5.12` / `+18.69 mm` under present-day-anchored `PIGL_med`; `+6.58` / `+24.44 mm` under `hybrid`).
  - **UKESM1-0-LL `arise-sai-1p5` vs `ssp245`** ($n=5$ paired members, $\Delta T_{\mathrm{glob}} = -1.637\;\mathrm{K}$): `+10.90 mm` at 2069 (16/16 $>0$) and `+47.70 mm` at 2135 (16/16 $>0$) under `MeanAnt_med` (`+8.26` / `+35.65 mm` under `PIGL_med`; `+9.40` / `+40.54 mm` under `hybrid`; adding a `35%` or `100%` surface-melt runoff offset to `P−E` keeps `MeanAnt_med` at `+8.46` / `+39.32 mm` and `+3.94` / `+23.74 mm`).
- **Under LARMIP-2's uniform linear basal-melt sensitivities ($\beta = 7.0,\;11.5,\;16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$) with the same obs-normalized SMB (`2200 Gt yr⁻¹`), both CESM2 scenarios flip negative by 2135 (SAI saves grounded ice) while UKESM1 remains positive:**
  - **CESM2 `ARISE-SAI-1.5`:** `+2.11 / +0.43 / −1.25 mm` at 2069 (14/16, 9/16, 6/16 $>0$) and **`−6.75 / −26.78 / −46.82 mm`** at 2135 (5/16, 1/16, 0/16 $>0$; median crossovers at 2112, 2072, 2065; break-even $\beta_{\mathrm{crit}} = 5.49\;\mathrm{m\,yr^{-1}\,K^{-1}}$).
  - **CESM2 `LOWER-0.5`:** `+2.90 / −0.50 / −3.91 mm` at 2069 (12/16, 8/16, 4/16 $>0$) and **`−17.04 / −52.91 / −88.78 mm`** at 2135 (5/16, 0/16, 0/16 $>0$; crossovers at 2097, 2063, 2052; $\beta_{\mathrm{crit}} = 4.86\;\mathrm{m\,yr^{-1}\,K^{-1}}$).
  - **UKESM1 `arise-sai-1p5`:** `+9.56 / +7.72 / +5.87 mm` at 2069 (16/16, 13/16, 12/16 $>0$) and **`+40.83 / +31.63 / +22.43 mm`** at 2135 (16/16, 14/16, 10/16 $>0$; no crossover; $\beta_{\mathrm{crit}} = 26.97\;\mathrm{m\,yr^{-1}\,K^{-1}}$; `+35%` runoff offset stays positive at `+32.45 / +23.24 / +14.04 mm`).
- **Additional baseline-anchoring sensitivity (both ESMs, real `2015–2024` `SSP2-4.5` ocean baselines):** Anchoring the two-stage quadratic melt law to each ESM's `2015–2024` baseline (accounting for `+0.10` to `+0.56 K` of `SSP2-4.5` warming in CESM2 and `+0.18` to `+0.75 K` in UKESM1 by `2050–2069`) keeps `MeanAnt_med` (`+5.59`, `+7.12`, and `+43.56 mm` at 2135; `10/16, 10/16, 16/16 > 0`) and `hybrid` (`+4.99`, `+3.34`, `+17.49 mm`) positive across all three scenarios, leaves `MeanAnt_p95` near zero in CESM2 (`−0.29` / `−2.23 mm`) while strongly positive in UKESM1 (`+40.36 mm`), and flips `PIGL_med` negative in **both** ESMs (`−95.85`, `−157.21`, and `−9.74 mm`, `0/16, 0/16, 7/16 > 0`).

Thus a positive ("Yes, SAI increases net grounded-ice loss in both ESMs") conclusion holds **only** under the calibrated `MeanAnt` (and present-day-anchored) two-stage quadratic basal-melt choice — not across the full range of standard basal-melt parameterizations.

**Sign convention used throughout:**
$$\Delta M_{\mathrm{net}}(t) \equiv M_{\mathrm{SAI}}(t) - M_{\mathrm{ref}}(t)\;[\mathrm{Gt}], \qquad \Delta\mathrm{SLE}_{\mathrm{net}}(t) \equiv -\frac{\Delta M_{\mathrm{net}}(t)}{361.8}\;[\mathrm{mm\;SLE}].$$
Thus **$\Delta\mathrm{SLE}_{\mathrm{net}} > 0$ ($\Delta M_{\mathrm{net}} < 0$) means SAI *increases* net grounded ice loss** (worse for sea level), whereas $\Delta\mathrm{SLE}_{\mathrm{net}} < 0$ ($\Delta M_{\mathrm{net}} > 0$) means SAI saves grounded ice.

---

## 1. Exact Scope, Claim, and Assumptions

**Claim:** Combining unauthenticated open-access Earth System Model (ESM) outputs from two independent models (`CESM2-WACCM6` `ARISE-SAI-1.5` and `LOWER-0.5`; `UKESM1-0-LL` `arise-sai-1p5`, all paired against `SSP2-4.5` on 2035–2069), all 16 primary LARMIP-2 ice-sheet linear response functions (Levermann et al., 2020), both two-stage ISMIP6 quadratic basal-melt calibration (Jourdain et al., 2020) and LARMIP-2 uniform linear sensitivities ($\beta = 7\text{–}16\;\mathrm{m\,yr^{-1}\,K^{-1}}$), an analytical two-lag sign-reversal theorem, and a conservative single-sector Robel–Schoof–Haseloff marine flowline ODE (plus a moving-grid 1D SIA+Schoof PDE):

1. **Direct ESM forcing asymmetry:** Across all three paired scenarios, four-latitude SAI cuts Antarctic net SMB at **$\approx 134\text{–}153\;\mathrm{Gt\,yr^{-1}\,K^{-1}}$ of global cooling** (`-134.31 Gt/yr` for `-0.879 K` in CESM2 `ARISE-1.5`; `-196.97 Gt/yr` for `-1.475 K` in CESM2 `LOWER-0.5`; `-224.84 Gt/yr` `P−E` for `-1.637 K` in UKESM1 `arise-sai-1p5`), accompanied by weakened Southern Annular Mode (`SAM = -1.13` to `-1.60 hPa`) and westerlies (`U10 = -0.13` to `-0.18 m/s`). Meanwhile, deep-shelf (`400–700 m`) thermal forcing cooling is weak in the Amundsen Sea (`-0.004 ± 0.006 K` in CESM2 `ARISE-1.5`, `-0.026 ± 0.007 K` in CESM2 `LOWER-0.5`, `-0.100 ± 0.036 K` in UKESM1) and circumpolar Southern Ocean south of $65^\circ\mathrm{S}$ (`-0.027` to `-0.063 K`), yielding ocean-to-air cooling ratios $\chi \equiv \Delta\mathrm{TF}_o / \Delta T_{a,\mathrm{AIS60}}$ of **`0.003–0.079` in the Amundsen shelf (`400–700 m`) and `0.023–0.050` circumpolar (`SO < 65°S, 400–700 m`)**. Crucially, the two ESMs differ in regional shelf-cooling pattern: CESM2 cools the **Weddell** (`-0.161 K` in `ARISE-1.5`, `-0.327 K` in `LOWER-0.5`) and **Peninsula** (`-0.090` / `-0.170 K`) shelves substantially, whereas UKESM1 shows slight warming there (`+0.009` and `+0.014 K`) while cooling EAIS (`-0.167 K`) and Amundsen (`-0.100 K`).
2. **Basal-melt-law dependence of net grounded AIS mass change on SSP2-4.5:**
   - **Two-stage ISMIP6 quadratic (`MeanAnt_med`, `hybrid`, and present-day-anchored `PIGL_med`):** All three scenarios and all 15 tested joint `ESM-member × 16-LARMIP-2` quadratic ensembles ($n=80\text{–}160$ pairs each) yield median $\Delta\mathrm{SLE}_{\mathrm{net}} > 0$ at both 2069 ($P[\Delta\mathrm{SLE}_{\mathrm{net}}>0] = 0.80\text{–}1.00$) and 2135 ($P = 0.69\text{–}1.00$). However, `MeanAnt_med`'s sector sensitivities (`1.39–6.88 m yr⁻¹ K⁻¹`, area-weighted `2.70 m yr⁻¹ K⁻¹`) all lie below the LARMIP-2 linear range, and when the two-stage calibration in both ESMs is anchored to each ESM's real `2015–2024` `SSP2-4.5` ocean baseline (incorporating `2015–2069` subsurface warming), `MeanAnt_med` remains positive across all three scenarios (`+5.59 / +7.12 / +43.56 mm` at 2135, `10/16, 10/16, 16/16 > 0`), `MeanAnt_p95` sits near zero in CESM2 (`-0.29 / -2.23 mm`) vs `+40.36 mm` in UKESM1, and `PIGL_med` flips negative in both ESMs (`-95.85 / -157.21 / -9.74 mm`, `0/16, 0/16, 7/16 > 0`).
   - **Uniform linear LARMIP-2 sensitivities ($\beta = 7.0\text{–}16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$, obs-normalized SMB $= 2200\;\mathrm{Gt\,yr^{-1}}$):** At 2135, **CESM2 flips negative** (`-6.75` to `-46.82 mm` for `ARISE-1.5`, joint $P(>0) = 0.36\text{–}0.03$; `-17.04` to `-88.78 mm` for `LOWER-0.5`, joint $P(>0) = 0.24\text{–}0.00$) because `53–57%` of its linear dynamic saving comes from the strongly cooled Weddell sector, whereas **UKESM1 remains positive** (`+40.83` to `+22.43 mm`, joint $P(>0) = 0.98\text{–}0.69$; `+32.45` to `+14.04 mm` with `+35%` runoff offset) because Weddell and Peninsula slightly warm and its SMB penalty is larger.
   - **Calibration artifact (distinct from structural melt-law choice):** Feeding *uncalibrated* raw ~1° ESM `refTF` (`3.9–4.6 °C`) directly into a quadratic melt law violates present-day basal melt observations by `~5–10×` and produces unphysical baseline melt rates and spurious dynamic savings (e.g., CESM2 raw `MeanAnt_med` 2135 `= -49.56 mm`, raw `PIGL_med = -905.77 mm`). By contrast, the divergence between calibrated two-stage quadratic laws and LARMIP-2 uniform linear `7–16 m yr⁻¹ K⁻¹` reflects a genuine structural sensitivity to how cold-cavity basal melt responds to subsurface temperature changes (Section 4.4).
3. **Analytical sign-reversal conditions, timing, and coastal surface melt:**
   - **Analytical step-cooling law:** For step atmospheric cooling with net SMB rate loss $|\Delta S_{\mathrm{net}}|$ and lagged ocean/shelf discharge response ($\tau_o,\tau_s$), defining $\Pi \equiv (\chi\,\eta_b\,|\partial B/\partial\mathrm{TF}|)/|\partial S_{\mathrm{net}}/\partial T_a|$, SAI *never* saves ice unless **$\Pi > 1$ ($\chi > \chi_{\mathrm{crit}}$)**; even when $\Pi > 1$, cumulative net mass loss exceeds the no-SAI baseline until the crossover time $t_\times \approx \frac{\Pi}{\Pi-1}(\tau_o+\tau_s)$.
   - **LARMIP-2 threshold across melt laws:** Across the 16 LARMIP-2 models, the implied 100-yr effective discharge-to-basal-melt ratio is $\eta_b = 0.1114$ median (`[0.0550, 0.2212]` 5th–95th percentile; min `0.0491` `GRIS_LSC`, max `0.2552` `UA_UNN`). This yields continental uniform $\chi_{\mathrm{crit}} = 0.307$ (`2stage_MeanAnt_med`; `p83=0.176`, `p95=0.154`), `0.093` (`2stage_PIGL_med`), and **`0.118 / 0.072 / 0.052`** for uniform linear $\beta = 7.0 / 11.5 / 16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ — explaining analytically why switching from `MeanAnt_med` to uniform linear `7–16` pushes CESM2's cooled Weddell/EAIS shelves across $\Pi = 1$ while UKESM1 stays below $\Pi = 1$.
   - **Pathway, timing, and coastal surface melt:** In the idealized single-sector nonlinear Schoof ODE, `SSP2-4.5` low-melt regimes mirror the sign reversal (`χ = 0` increases loss; `χ ≥ 0.25` saves ice), whereas a **high-melt `SSP5-8.5` regime with strong grounded coastal surface-melt sensitivity** (`surf_melt_sens = 0.015 · ΔT_a²`, *without* triggering shelf hydrofracture collapse since `shelf_alive = 1.0` across all 120 runs) flips the sign so SAI saves ice **even at $\chi = 0$** — especially when deployed early ($t_0 = 2035$ vs $2070$) before grounding-line retreat accelerates.

**What is NOT claimed:** Results do not settle the net sign unconditionally across basal-melt laws, nor do they cover interactive two-way coupled ice-sheet–ESM runs, eddy-resolving ice-shelf cavity dynamics, high-latitude/single-hemisphere/tropical-only direct ESM SAI outputs (beyond the parameterized Moore 2024 `G6sulfur`-like sensitivity test), post-2069 coupled ESM evolution, continental 3D nonlinear ice dynamics / hydrofracture / marine-ice-cliff instability, or basal-melt changes driven by wind-induced upwelling beyond what coarse (~1°) `CESM2-WACCM6` and `UKESM1-0-LL` resolve.

---

## 2. Literature Context and Open Data Sources

### 2.1 Literature opened/read vs abstract-only citations

| Source | Status | Exact facts used |
|---|---|---|
| Futerman et al. (2025), *ESD* 16:939 ([xml](https://esd.copernicus.org/articles/16/939/2025/esd-16-939-2025.xml)) | **Opened & read** | Poses the tipping-element question; labels AIS+SRM verbatim `"Worse-No) Overall: unknown (???)"`. |
| Moore et al. (2024), *Earth's Future* 12(6), e2024EF004424 ([pdf](https://lacris.ulapland.fi/ws/portalfiles/portal/40331746/Earth_s_Future_-_2024_-_Moore_-_Multi_Model_Simulation_of_Solar_Geoengineering_Indicates_Avoidable_Destabilization_of_the-1.pdf)) | **Opened & read** | 6-ESM `G6sulfur`/`G6solar` vs `SSP585`/`SSP245`: 0 occurrences of `"snowfall"`, `"accumulation"`, or `"surface mass balance"`. States verbatim that 300–600 m at 66°S *"cool by a few tenths of degree by 2090 in all ESM under G6sulfur"*. Cites Rignot & Jacobs (2002) (`0.1°C` → `1 m/yr`) and McCusker et al. (2015) (`+0.5°C` tropical SAI vs `−0.5°C` solar dimming in Amundsen 200–500 m). |
| Jourdain et al. (2020), *TC* 14:3111 ([xml](https://tc.copernicus.org/articles/14/3111/2020/tc-14-3111-2020.xml)) | **Opened & read** | Table 1 constants ($\rho_i=918$, $\rho_{sw}=1028\;\mathrm{kg\,m^{-3}}$, $L_f=3.34\times10^5\;\mathrm{J\,kg^{-1}}$, $c_{pw}=3974\;\mathrm{J\,kg^{-1}\,K^{-1}}$); Table 2 nonlocal $\gamma_0$ (`MeanAnt`: `9620/14500/21000`, `PIGL`: `88000/159000/471000 m/yr`); basal melt `1325 ± 175 Gt/yr` (Rignot); two-stage $\delta T_{\mathrm{sector}}$ calibration. |
| Levermann et al. (2020), *ESD* 11:35–76 ([xml](https://esd.copernicus.org/articles/11/35/2020/esd-11-35-2020.xml)) + [GitHub `ALevermann/larmip2020`](https://github.com/ALevermann/larmip2020) (`5899fad89dbda7e25ed53eb4ad820cb7318caa9a`) | **Opened & cloned** | 16 primary ice-sheet models (`BM02/BM04/BM08` + `BISI_LBL_1KM`, 240 `RF_*.dat` files saved locally), 5 regions (`R1=EAIS, R2=Ross, R3=Amundsen, R4=Weddell, R5=Peninsula`), exact convolution `SL[t] = sum_{tp=0}^{t-1} M[tp]*RF[t-tp]` [m SLE], uniform linear melt sensitivity `7–16 m yr⁻¹ K⁻¹` (from Jenkins 1991; Payne et al. 2007). |
| Seroussi et al. (2020), *TC* 14:3033 ([xml](https://tc.copernicus.org/articles/14/3033/2020/tc-14-3033-2020.xml)) | **Opened & read** | ISMIP6-Antarctica benchmark context (`−7.8` to `30.0 cm SLE` under RCP8.5 to 2100). |
| **Corrà et al. (2025), EGU General Assembly 2025, EGU25-9630** (`10.5194/egusphere-egu25-9630`) | **Full abstract retrieved** (OpenAlex; conference abstract only, Copernicus portal offline during revision) | PISM forced by CESM2 (compared with ISMIP6 and HadGEM2-ES SRM): reports that on centennial timescales SAI may be counterproductive for mitigating sea-level rise due to reduced Antarctic SMB relative to SSP2-4.5; notes sensitivity to ice-shelf thinning, grounding-line dynamics, sliding law, and ESM choice. |
| **Favier et al. (2019), *GMD* 12:2255** (`10.5194/gmd-12-2255-2019`); **Burgard et al. (2022), *TC* 16:4931** (`10.5194/tc-16-4931-2022`); **Lambert & Burgard (2025), *TC* 19:2495** (`10.5194/tc-19-2495-2025`) | **Full abstracts/metadata retrieved** (OpenAlex / web search; Copernicus portal offline during revision) | Independent cavity-resolving ocean-model assessments: coupled NEMO–Elmer/Ice shows a quadratic (rather than linear) dependency on TF is required (Favier et al., 2019); circum-Antarctic cross-validation concludes the linear parameterization cannot be recommended while slope-independent quadratic performs best (Burgard et al., 2022); yet intermodel melt-sensitivity spread across calibrated basal-melt laws remains wide (67%–240% per +1 °C; Lambert & Burgard, 2025). |
| Goddard et al. (2023) `10.1029/2023JD039434`; Sutter et al. (2023) `10.1038/s41558-023-01738-w`; Zhao et al. (2025) `10.1029/2025EF006736`; Adhikari et al. (2026) `10.1029/2024JF007855` | **Abstract/metadata only** (OpenAlex; full PDFs 403/503, not bypassed) | Qualitative positioning only — no unread PDF numbers are quoted here. |

*(Inaccessible endpoints encountered and not bypassed: Zenodo API 403, NOAA PDF 403, eScholarship PDF 403, Nature 503, ESGF LLNL 429 / DKRZ timeout; Copernicus Office web portal temporarily offline on 2026-12-27.)*

#### Relationship to Corrà et al. (2025, EGU25-9630)
Corrà et al. (2025, [doi:10.5194/egusphere-egu25-9630](https://doi.org/10.5194/egusphere-egu25-9630)) forced the 3D Parallel Ice Sheet Model (PISM) with CESM2 (alongside ISMIP6 ensembles and HadGEM2-ES SRM runs) and already reported that *"on centennial timescales, SAI may be counterproductive in mitigating sea level rise due to the reduced Antarctic surface mass balance compared to the SSP2-4.5 scenario"*, emphasizing that ice-shelf thinning, grounding-line dynamics, sliding-law parameterization, and ESM choice strongly influence simulated outcomes.

Our offline estimates complement and extend EGU25-9630 in four concrete ways (while lacking its 3D dynamic PISM grounding-line and sliding-law physics):
1. **Open, reproducible paired-ESM budgets across two CMIP6-era ARISE ESMs and three scenarios:** We publish open, reproducible forcing decompositions for `CESM2-WACCM6 ARISE-SAI-1.5` ($n=10$), `CESM2-WACCM6 LOWER-0.5` ($n=5$), and `UKESM1-0-LL arise-sai-1p5` ($n=5$) — adding `UKESM1-0-LL` and `LOWER-0.5` to CESM2, quantifying the SMB penalty scaling (`134–153 Gt yr⁻¹ K⁻¹`), runoff/circulation anomalies, and sector-by-sector 3D subsurface $\Delta\mathrm{TF}$ (whereas EGU25-9630 is a conference abstract without published forcing or SLE tables).
2. **16-ice-sheet-model structural spread jointly propagated with ESM internal variability:** Rather than a single ice-sheet model (PISM), we convolve forcing across all 16 LARMIP-2 ice-sheet models (`80–160` ESM-member × ice-model pairs per scenario). Notably, the four LARMIP-2 `PISM` configurations span nearly the full ensemble spread (`PISM_VUW = +1.74`, `PISM_DMI = +5.73`, `PISM_PIK = +16.65`, `PISM_AWI = +18.70 mm` at 2135 in `CESM2 ARISE-1.5 2stage_MeanAnt_med`, matching the sign of EGU25-9630, while flipping to `−4.96` to `−85.75 mm` under uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$; in `UKESM1`, all four `PISM` variants are `+34.62` to `+48.98 mm` under `MeanAnt_med`, and 3 of 4 remain positive — `+9.38` to `+36.17 mm`, only `PISM_VUW = −12.91 mm` — even under uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$). Comparing the 4-model `PISM` subset directly against the 12 non-PISM LARMIP-2 models (`extra_diagnostics.json["pism_vs_nonpism_and_dT_dS_decomp"]`) confirms identical signs across every scenario and melt law, with `PISM` sitting toward the higher-dynamic-sensitivity half (`MeanAnt_med`: `+11.19` vs `+16.10 mm` in `ARISE-1.5`, `+18.89` vs `+26.89 mm` in `LOWER-0.5`, `+44.17` vs `+48.02 mm` in `UKESM1`; uniform linear `11.5`: `−40.72` vs `−26.78 mm`, `−77.55` vs `−51.07 mm`, and `+20.38` vs `+32.61 mm`).
3. **Explicit basal-melt-law and baseline-anchoring sensitivity:** We quantify both calibrated two-stage ISMIP6 quadratic laws (present-day- and `2015–2024`-anchored) and LARMIP-2 uniform linear sensitivities (`7–16 m yr⁻¹ K⁻¹`) side-by-side, showing *why* CESM2 and UKESM1 agree under `MeanAnt` yet disagree in sign under uniform linear `7–16 m yr⁻¹ K⁻¹` (CESM2's strong Weddell/EAIS cooling vs UKESM1's slight Weddell/Peninsula warming and larger SMB cut).
4. **Analytical sign-reversal criterion and idealized 1D timing/pattern phase diagrams:** We derive the closed-form two-lag threshold ($\Pi > 1$, $\chi_{\mathrm{crit}}$, crossover time $t_\times$) and explore intervention start year ($t_0 = 2025\text{–}2090$), spatial-pattern ratio $\chi$, 2070 termination vs continuation, and low-melt `SSP2-4.5` vs high-melt `SSP5-8.5` coastal surface-melt regimes.

### 2.2 Open climate-model datasets extracted (unauthenticated AWS S3 HTTP 200)

All raw NetCDF files were streamed/reduced locally and immediately deleted; compact JSON summaries (`8.0 MB`) and LARMIP-2 response tables live in [data/](file://data/) (`9.2 MB` total).

1. **NCAR `CESM2-WACCM6`** (`https://ncar-cesm2-arise.s3.us-east-2.amazonaws.com/`):
   - `ARISE-SAI-1.5` vs `CESM2-WACCM-SSP245`, **10 paired members (`001–010`)**, 2035–2069 (`SSP2-4.5` extends to 2099 for `001–005`).
   - `LOWER-0.5` vs `CESM2-WACCM-SSP245`, **5 paired members (`001–005`)**, 2035–2069 land/atm (subset: `QICE, QICE_MELT, SNOW, QRUNOFF_ICE, TREFHT, PRECSL, PRECSC, PRECL, PRECC, PSL, U10`), plus 3D ocean sampled at 8 sparse years (`2050, 2053, 2056, 2059, 2062, 2065, 2068, 2069`, 4 mo/yr). Note raw `LOWER-0.5` files start in Dec (`13` monthly records; index `0` skipped to preserve calendar alignment).
   - **POP2 `SALT` CF scaling:** Raw POP2 `SALT` is stored in `kg/kg` with CF `scale_factor = 1000.0` (`0.03473 kg/kg → 34.73 psu`). All ocean extraction scripts ([extract_cesm2_ocean.py](file://extract_cesm2_ocean.py), [extract_cesm2_lower05_ocn3d.py](file://extract_cesm2_lower05_ocn3d.py)) and downstream `_s_psu()` converters apply this factor; rounding of pre-patch `SALT` in `data/` leaves `≤0.0003 K` uncertainty in $T_f$.
   - **CLM5 land-ice SMB closure check:** `max |QICE − (QICE_FRZ − QICE_MELT)| = 1.0 × 10⁻⁴ Gt/yr` across all `ARISE-SAI-1.5` members (`closure_check` in [results_summary.json](file://results_summary.json)). Note `cam.PRECSL` integrates *all ocean + land* south of $60^\circ\mathrm{S}$ (`ref = 14,947 Gt/yr`) and is used only for atmospheric diagnostics, never for grounded SMB.
2. **Met Office `UKESM1-0-LL`** (`https://met-office-ukesm1-arise.s3.eu-west-2.amazonaws.com/`):
   - `arise-sai-1p5` vs `ssp245`, **5 paired members (`r1i1p1f2, r2i1p1f2, r3i1p1f2, r4i1p1f2, r8i1p1f2`)**, 2035–2069 (`tas, prsn, pr, evspsbl, psl, tauu, snm, sbl`), plus 3D ocean `thetao, so` (`2050, 2052, 2055, 2058, 2060, 2062, 2064, 2066, 2068, 2069`, 4 mo/yr), `ssp245` historical-reference 3D ocean (`2015, 2018, 2021, 2024`, 4 mo/yr, [data/ukesm1_ocn3d_ssp245_hist.json](file://data/ukesm1_ocn3d_ssp245_hist.json)), and `ssp245` late-century `2070–2099` ocean + `pr, evspsbl, tas` ([data/ukesm1_ssp245_2070_2099.json](file://data/ukesm1_ssp245_2070_2099.json), 2069 `pr` overlap error `5.0 × 10⁻⁵ Gt/yr`).
   - Because `UKESM1` lacks a direct land-ice runoff/SMB variable analogous to CLM5 `QICE`, we compute land-only `P−E = pr − evspsbl` (`AIS_60_land`) and bracket avoided surface-melt runoff via `0%`, `35%`, and `100%` of `−Δsnm` (`Δsnm = −106.45 Gt/yr`).

---

## 3. Direct Paired ESM Forcing Anomalies (`SAI − SSP2-4.5`, 2050–2069)

### 3.1 Atmosphere, surface mass balance, and circulation

![ESM forcing decomposition](file://fig1_esm_forcing_decomp.png)

| Metric (`SAI − SSP2-4.5`, mean ± SE) | `CESM2 ARISE-1.5` ($n=10$) | `CESM2 LOWER-0.5` ($n=5$) | `UKESM1 arise-sai-1p5` ($n=5$) |
|---|---:|---:|---:|
| $\Delta T_{\mathrm{glob}}$ [K] | $-0.879 \pm 0.023$ | $-1.475 \pm 0.020$ | $-1.637 \pm 0.040$ |
| $\Delta T_{\mathrm{SO40}}$ [K] | $-0.845 \pm 0.029$ | $-1.362 \pm 0.016$ | $-1.039 \pm 0.063$ |
| $\Delta T_{\mathrm{AIS60}}$ (land for UKESM1) [K] | $-1.191 \pm 0.058$ | $-1.942 \pm 0.028$ | $-1.258 \pm 0.100$ |
| Polar amp. ($\Delta T_{\mathrm{AIS60}}/\Delta T_{\mathrm{glob}}$) | `1.36×` | `1.32×` | `0.77×` (buffered) |
| Net SMB (`clm.QICE` or `P−E`) [Gt/yr] | **$-134.31 \pm 11.91$** (`ref 3274.0`, `-4.10%`) | **$-196.97 \pm 17.65$** (`ref 3281.5`, `-6.00%`) | **$-224.84 \pm 21.99$** (`ref 2512.5`, `-8.93%`) |
| Snowfall (`SNOW` / `prsn`) [Gt/yr] | $-195.36 \pm 11.25$ (`ref 3610.3`, `-5.41%`) | $-287.70 \pm 18.54$ (`ref 3618.2`, `-7.95%`) | $-237.91 \pm 22.03$ (`ref 2870.8`, `-8.27%`) |
| Rainfall / `QRUNOFF_ICE` [Gt/yr] | $-50.57 \pm 1.58$ / $-80.41 \pm 3.61$ | — / $-116.73 \pm 6.35$ | `pr`: $-251.42 \pm 21.94$ (`evspsbl`: $-26.58$) |
| `QICE_MELT` / `snm` [Gt/yr] | $-21.16 \pm 1.50$ (`-32.20%`) | $-35.51 \pm 2.26$ (`-53.56%`) | `snm`: $-106.45 \pm 9.18$ (`-35.00%`) |
| `QICE_FRZ` / `QSNOMELT_ICE` [Gt/yr] | $-155.47 \pm 11.86$ / $-218.30 \pm 7.14$ | — / — | `sbl`: $-16.72 \pm 1.36$ |
| `PDD` ($\sigma=3.5$) `AIS_60` / `AP_Bell` | $-48.69 \pm 2.20$ / $-59.47 \pm 3.90$ | $-77.16 \pm 1.99$ / $-105.92 \pm 7.11$ | — |
| `SAM` [hPa] (DJF) | $-1.127 \pm 0.149$ (`-1.015 ± 0.259`) | $-1.595 \pm 0.206$ (`-1.632 ± 0.227`) | $-1.523 \pm 0.245$ |
| `ASL` mean [hPa] | $+0.512 \pm 0.198$ | $+0.468 \pm 0.305$ | — |
| `U10` 50–65°S / Amundsen shelf [m/s] | $-0.127 \pm 0.015$ / $-0.111 \pm 0.020$ | $-0.177 \pm 0.022$ / $-0.179 \pm 0.031$ | `tauu`: $-0.008$ / $-0.004$ $\mathrm{N\,m^{-2}}$ |

*(All `CESM2` `QICE`, `SNOW`, `QRUNOFF_ICE`, `TREFHT`, `SAM`, and `U10` anomalies have `frac_neg = 1.00` — same sign in every ensemble member.)*

**Two physical findings stand out:**
1. **Cooling-amount scaling & hydrological fast adjustment:** Across all three simulations, the Antarctic net-SMB penalty scales almost linearly with global cooling: **`152.8` (`ARISE-1.5`), `133.5` (`LOWER-0.5`), and `137.3 Gt yr⁻¹ K⁻¹` (`UKESM1`)** (~`140 Gt yr⁻¹ K⁻¹`). Comparing `CESM2` GHG-only warming (`SSP2-4.5` vs `2015–2034`) against SAI cooling reveals smaller hydrological sensitivity under solar/aerosol forcing (consistent with fast radiative suppression of precipitation):

| `CESM2` / `UKESM1` regime | `ΔT_AIS60` [K] | Snowfall `% K⁻¹` (wrt `ΔT_AIS60`) | Net SMB `% K⁻¹` (wrt `ΔT_AIS60`) | Snowfall `% K⁻¹` (wrt `ΔT_glob`) |
|---|---:|---:|---:|---:|
| `CESM2 SSP2-4.5` 2050–69 vs 2015–34 ($n=10$) | $+1.433$ | `5.21` (`3359.6→3610.3`) | `4.03` (`3095.1→3274.0`) | — |
| `CESM2 SSP2-4.5` 2070–99 vs 2015–34 ($n=5$) | $+2.518$ | `5.30` (`3359.9→3808.3`) | `3.53` (`3098.8→3374.4`) | — |
| `CESM2 ARISE-1.5` vs `SSP2-4.5` (2050–69) | $-1.191$ | `4.54` | `3.44` | `6.15` |
| `CESM2 LOWER-0.5` vs `SSP2-4.5` (2050–69) | $-1.942$ | `4.09` | `3.09` | `5.39` |
| `UKESM1 arise-sai-1p5` vs `ssp245` (2050–69) | $-1.258$ (land) | `6.58` (`prsn`) | `7.10` (`P−E`) | `5.05` (`prsn`) |

   Because moisture exported onto the ice sheet responds strongly to lower-latitude sea-surface temperatures, `UKESM1`'s muted Antarctic land cooling (`0.77×` global) inflates `% K⁻¹` wrt `ΔT_AIS60_land` while aligning closely with `CESM2` when normalized by `ΔT_glob` (`5.05` vs `5.39–6.15 %/K_glob`).
2. **Circulation sign contrast vs tropical SAI:** Both `CESM2` and `UKESM1` multi-latitude `ARISE` strategies **weaken** the SAM (`-1.13` to `-1.60 hPa`) and Southern Ocean westerlies (`-0.13` to `-0.18 m/s`), unlike earlier tropical-only stratospheric sulfate runs cited by Moore et al. (2024) (e.g., McCusker et al., 2015) where intensified polar vortex/westerly winds enhanced warm-water upwelling onto the Amundsen shelf.
3. **Window sensitivity (ramp-up vs quasi-equilibrium):** Early controller ramp-up gives near-zero or tiny positive SMB anomalies (`2035–2049`: `CESM2 QICE = +9.45 Gt/yr`, `UKESM1 P−E = -42.87 Gt/yr`), strengthening rapidly into `2050–2069` (`-134.31` / `-224.84`), `2060–2069` (`-160.73` / `-267.37`), and `2035–2069` (`-72.69` / `-146.85 Gt/yr`).

### 3.2 3D Southern Ocean thermal forcing ($\Delta\mathrm{TF} = \Delta(T - T_f(S, z))$, Millero 1978)

| Sector & Depth (`shelf` = coastal band) | `CESM2 ARISE-1.5` $\Delta\mathrm{TF}$ [K] (`refTF` °C) | `CESM2 LOWER-0.5` $\Delta\mathrm{TF}$ [K] | `UKESM1 arise-sai-1p5` $\Delta\mathrm{TF}$ [K] (`refTF` °C) |
|---|---:|---:|---:|
| `Amundsen_shelf 400–700 m` | $-0.004 \pm 0.006$ (`4.64`) | $-0.026 \pm 0.007$ (`4.64`) | $-0.100 \pm 0.036$ (`4.52`) |
| `Amundsen_shelf 300–600 m` | $-0.013 \pm 0.005$ (`4.57`) | $-0.047 \pm 0.004$ (`4.57`) | $-0.147 \pm 0.043$ (`4.36`) |
| `Amundsen_shelf 200–500 m` | $-0.043 \pm 0.006$ (`4.38`) | $-0.107 \pm 0.011$ (`4.39`) | $-0.223 \pm 0.066$ (`4.05`) |
| `AP_Bell_shelf 400–700 m` | $-0.090 \pm 0.013$ (`4.22`) | $-0.170 \pm 0.027$ (`4.22`) | $+0.014 \pm 0.016$ (`3.76`) |
| `Weddell_shelf 400–700 m` | $-0.161 \pm 0.021$ (`3.92`) | $-0.327 \pm 0.057$ (`3.94`) | $+0.009 \pm 0.016$ (`1.28`) |
| `Ross_shelf 300–600 m` | $-0.038 \pm 0.010$ (`2.18`) | $-0.096 \pm 0.019$ (`2.19`) | $-0.040 \pm 0.038$ (`2.08`) |
| `Wilkes_Aur_shelf 300–600 m` | $-0.098 \pm 0.013$ (`3.31`) | $-0.137 \pm 0.020$ (`3.31`) | $-0.174 \pm 0.047$ (`2.69`) |
| `DML_shelf 300–600 m` | $-0.072 \pm 0.016$ (`4.64`) | $-0.125 \pm 0.016$ (`4.64`) | $-0.126 \pm 0.044$ (`1.52`) |
| `Amery_EAISW_shelf 300–600 m` | $-0.222 \pm 0.030$ (`4.16`) | $-0.294 \pm 0.052$ (`4.19`) | $-0.201 \pm 0.050$ (`1.94`) |
| `SO_65_all 0–100 m` | $-0.170 \pm 0.009$ (`0.59`, $\Delta S=+0.042$) | $-0.268 \pm 0.008$ ($\Delta S=+0.095$) | $-0.216 \pm 0.025$ (`0.87`, $\Delta S=+0.076$) |
| `SO_65_all 400–700 m` | $-0.027 \pm 0.005$ (`4.36`, $\Delta S=-0.005$) | $-0.056 \pm 0.006$ ($\Delta S=-0.007$) | $-0.063 \pm 0.014$ (`3.80`, $\Delta S=+0.003$) |

Notice three critical features: (i) **strong surface salinification** south of $65^\circ\mathrm{S}$ (`+0.042` to `+0.095 psu`, `+0.156 psu` on `LOWER-0.5` shelves) from increased sea-ice formation/brine rejection under cooling — though at deep-shelf depths (`300–700 m`), decomposing $\Delta\mathrm{TF} = \Delta T - \Delta T_f(\Delta S)$ (`extra_diagnostics.json["pism_vs_nonpism_and_dT_dS_decomp"]`) confirms temperature $\Delta T$ accounts for `>94%` of $\Delta\mathrm{TF}$ everywhere (`|−ΔT_f(ΔS)| ≤ 0.0024 K`) except UKESM1's near-zero Weddell anomaly (`ΔT = +0.0054 K`, `ΔS = +0.0705 psu → −ΔT_f = +0.0041 K`); (ii) **warm subsurface model bias** (`refTF = 3.9–4.6°C` in coarse ~1° grids vs observed cold/warm cavity contrasts of `~0.35–2.8°C`); and (iii) **opposite regional cooling and baseline-warming patterns between CESM2 and UKESM1**: under SAI, CESM2 cools Weddell (`-0.161` to `-0.327 K`) and Peninsula (`-0.090` to `-0.170 K`) strongly while UKESM1 warms them slightly (`+0.009` and `+0.014 K`); conversely, under `SSP2-4.5` (`2015–2024` → `2050–2069`/`2060–2069`), CESM2 warms Weddell most (`+0.560 K`) and Amundsen least (`+0.109 K`), whereas UKESM1 warms Amundsen most (`+0.754 K` in `2050–2069`, `+0.853 K` in `2060–2069`) and Weddell least (`+0.179 K`). Comparing direct ARISE-SAI ocean-to-global cooling ratios ($\Delta\mathrm{TF}_r/\Delta T_{\mathrm{glob}}$, `2050–2069`) against LARMIP-2's 19-CMIP5 GHG-warming `OceanScaling` dataset (`OS_R1..R4.dat`, `extra_diagnostics.json["larmip2_cmip5_ocean_scaling_comparison"]`) highlights why CESM2 and UKESM1 diverge: in `Amundsen` (`+0.005`, `+0.018`, `+0.061` vs CMIP5 unlagged median `0.160 [0.090, 0.230] K/K`) and `Ross` (`+0.043`, `+0.065`, `+0.024` vs `0.190 [0.070, 0.310] K/K`), all three SAI scenarios cool far less per degree of global cooling than CMIP5 GHG warming, whereas in **Weddell** (`CMIP5` median `0.200 [0.130, 0.260] K/K`, median lag `0 yr`), CESM2 cools at CMIP5-like strength (`+0.183` `ARISE-1.5`, `+0.222 K/K` `LOWER-0.5`) while UKESM1 shows no cooling (`−0.006 K/K`).

---

## 4. Coupled 16-Model LARMIP-2 Mass-Balance Projections

### 4.1 Basal-melt parameterizations and sector sensitivities ($\partial m_r/\partial\mathrm{TF}$)

We test **both** basal-melt parameterization families side-by-side:
1. **Two-stage ISMIP6 quadratic calibration (Jourdain et al., 2020):** With nonlocal quadratic basal melt $m = \gamma_0 C\,\max(\mathrm{TF},0)^2$ where $C = \left(\frac{\rho_{sw} c_{pw}}{\rho_i L_f}\right)^2 = 1.7753 \times 10^{-4}\;\mathrm{K^{-2}}$ (Jourdain et al., 2020 Table 1), reproducing each sector's present-day basal melt $m_{0,r} = B_{0,r} / (\rho_i A_r)$ (total $B_0 = 1325\;\mathrm{Gt\,yr^{-1}}$ over $A = 1.56\times10^6\;\mathrm{km}^2$) fixes an effective thermal forcing $\mathrm{TF}_{\mathrm{eff},r} = \sqrt{m_{0,r}/(\gamma_0 C)}$. Local melt sensitivity at present day is $\partial m_r/\partial\mathrm{TF} = 2\sqrt{\gamma_0 C m_{0,r}} \propto \sqrt{\gamma_0}$, so switching from `MeanAnt_med` ($\gamma_0 = 14{,}500$) to `PIGL_med` ($\gamma_0 = 159{,}000\;\mathrm{m\,yr^{-1}}$) raises local slope by $\sqrt{159000/14500} = 3.31\times$ (not $11\times$).
2. **Uniform linear LARMIP-2 sensitivities (Levermann et al., 2020):** $\Delta m_r(t) = \beta\,\Delta\mathrm{TF}_r(t)$ with $\beta \in \{7.0,\;11.5,\;16.0\}\;\mathrm{m\,yr^{-1}\,K^{-1}}$ applied uniformly across all five sectors (the empirically based LARMIP-2 range drawn from Jenkins 1991 and Payne et al. 2007).

#### Table 4.1 — Sector basal-melt sensitivities ($\partial m/\partial\mathrm{TF}$ and $\partial B/\partial\mathrm{TF}$) across parameterizations

| Region (`R`) | $B_0$ [Gt/yr] | $A_{\mathrm{shelf}}$ [$\mathrm{km^2}$] | $m_0$ [m/yr] | `2-st MeanAnt_med` $\mathrm{TF}_{\mathrm{eff}}$ / $\partial m/\partial\mathrm{TF}$ / $\partial B/\partial\mathrm{TF}$ | `2-st PIGL_med` $\mathrm{TF}_{\mathrm{eff}}$ / $\partial m/\partial\mathrm{TF}$ / $\partial B/\partial\mathrm{TF}$ | `LARMIP-2 linear` $\beta$ ($\partial B/\partial\mathrm{TF}$) |
|---|---:|---:|---:|---:|---:|---:|
| R1 `EAIS` | 340 | `310,000` | 1.195 | `0.681 K` / **`3.51`** / `998.1` | `0.206 K` / **`11.61`** / `3305.2` | `7.0–16.0` (`1992–4553`) |
| R2 `Ross` | 85 | `490,000` | 0.189 | `0.271 K` / **`1.39`** / `627.4` | `0.082 K` / **`4.62`** / `2077.7` | `7.0–16.0` (`3149–7197`) |
| R3 `Amundsen` | 380 | `90,000` | 4.599 | `1.337 K` / **`6.88`** / `568.6` | `0.404 K` / **`22.79`** / `1882.8` | `7.0–16.0` (`578–1322`) |
| R4 `Weddell` | 185 | `500,000` | 0.403 | `0.396 K` / **`2.04`** / `935.1` | `0.119 K` / **`6.75`** / `3096.4` | `7.0–16.0` (`3213–7344`) |
| R5 `Peninsula` | 335 | `170,000` | 2.147 | `0.913 K` / **`4.70`** / `733.7` | `0.276 K` / **`15.57`** / `2429.6` | `7.0–16.0` (`1092–2497`) |
| **Total / Area-wtd** | **1325** | **`1.56×10⁶`** | — | **wtd `2.70` m/yr/K** (`3862.9 Gt/yr/K`) | **wtd `8.93` m/yr/K** (`12791.7 Gt/yr/K`) | **`7.0–16.0`** (`10025–22913 Gt/yr/K`) |

*Units: $\partial m/\partial\mathrm{TF}$ in $\mathrm{m\,yr^{-1}\,K^{-1}}$, $\partial B/\partial\mathrm{TF}$ in $\mathrm{Gt\,yr^{-1}\,K^{-1}}$ (`extra_diagnostics.json["sector_melt_sensitivities"]`). Note that **all five** `2-st MeanAnt_med` sector sensitivities (`1.39` to `6.88 m yr⁻¹ K⁻¹`; `MeanAnt_p95`: `1.68` to `8.28 m yr⁻¹ K⁻¹`) lie below the LARMIP-2 `7–16 m yr⁻¹ K⁻¹` interval, whereas `2-st PIGL_med` spans `4.62` to `22.79 m yr⁻¹ K⁻¹` (`PIGL_p95`: `7.95` to `39.22 m yr⁻¹ K⁻¹`).*

We convolve $\Delta m_r(t)$ with all 16 primary LARMIP-2 `BM08` response functions (`2035–2169`, holding the 2060–2069 anomaly constant for *sustained* or setting to 0 for *terminated 2070*). Sector ocean mappings: R1 = mean(`DML`, `Amery_EAISW`, `Wilkes_Aur` `300–600 m`), R2 = `Ross 300–600 m`, R3 = `Amundsen 400–700 m`, R4 = `Weddell 400–700 m`, R5 = `AP_Bell 400–700 m`.

### 4.2 Side-by-side comparison: calibrated quadratic vs uniform linear LARMIP-2 (`mm SLE`, `> 0` = SAI increases mass loss)

![LARMIP-2 net mass balance across melt laws](file://fig2_larmip2_net_mass_balance.png)

#### Table 4.2a — Direct side-by-side summary across all three scenarios (obs-normalized SMB $= 2200\;\mathrm{Gt\,yr^{-1}}$, sustained post-2069)

| Scenario & Basal-Melt Law | 2069 med (`n>0`) | 2069 SMB / dyn | 2100 med | 2135 med (`n>0`) | 2135 SMB / dyn | $t_\times$ |
|---|---:|---:|---:|---:|---:|---:|
| **`CESM2 ARISE-1.5`** (`n=10`; break-even $\beta_{\mathrm{crit,2135}} = 5.49\;\mathrm{m\,yr^{-1}\,K^{-1}}$) | | | | | | |
| 2-st `MeanAnt_med` (`1.39–6.88 m/yr/K`) | **+3.89** (16/16) | `+4.72 / -0.84` | +10.19 | **+16.10** (15/16) | `+24.43 / -8.33` | None |
| 2-st `MeanAnt_p95` (`1.68–8.28 m/yr/K`) | +3.76 (16/16) | `+4.72 / -0.96` | +9.59 | +14.94 (14/16) | `+24.43 / -9.49` | None |
| 2-st `PIGL_med` (present-day anchored†) | +3.12 (13/16) | `+4.72 / -1.60` | +6.28 | +9.05 (10/16) | `+24.43 / -15.37` | None |
| 2-st `hybrid` (`PIGL` Amundsen, `MeanAnt` rest) | +3.85 (16/16) | `+4.72 / -0.87` | +9.85 | +15.56 (15/16) | `+24.43 / -8.87` | None |
| Uniform linear $\beta = 7.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | +2.11 (14/16) | `+4.72 / -2.62` | +1.64 | **−6.75** (5/16) | `+24.43 / -31.17` | **2112** |
| Uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | +0.43 (9/16) | `+4.72 / -4.30` | −6.29 | **−26.78** (1/16) | `+24.43 / -51.21` | **2072** |
| Uniform linear $\beta = 16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | −1.25 (6/16) | `+4.72 / -5.98` | −14.22 | **−46.82** (0/16) | `+24.43 / -71.25` | **2065** |
| **`CESM2 LOWER-0.5`** (`n=5`; break-even $\beta_{\mathrm{crit,2135}} = 4.86\;\mathrm{m\,yr^{-1}\,K^{-1}}$) | | | | | | |
| 2-st `MeanAnt_med` (`1.39–6.88 m/yr/K`) | **+6.63** (16/16) | `+8.19 / -1.56` | +16.55 | **+26.89** (16/16) | `+38.76 / -11.87` | None |
| 2-st `MeanAnt_p95` (`1.68–8.28 m/yr/K`) | +6.43 (16/16) | `+8.19 / -1.76` | +15.73 | +25.77 (15/16) | `+38.76 / -13.00` | None |
| 2-st `PIGL_med` (present-day anchored†) | +5.12 (13/16) | `+8.19 / -3.08` | +11.62 | +18.69 (10/16) | `+38.76 / -20.07` | None |
| 2-st `hybrid` (`PIGL` Amundsen, `MeanAnt` rest) | +6.58 (16/16) | `+8.19 / -1.61` | +15.36 | +24.44 (15/16) | `+38.76 / -14.32` | None |
| Uniform linear $\beta = 7.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | +2.90 (12/16) | `+8.19 / -5.29` | −0.77 | **−17.04** (5/16) | `+38.76 / -55.80` | **2097** |
| Uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | −0.50 (8/16) | `+8.19 / -8.69` | −15.76 | **−52.91** (0/16) | `+38.76 / -91.67` | **2063** |
| Uniform linear $\beta = 16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | −3.91 (4/16) | `+8.19 / -12.10` | −30.75 | **−88.78** (0/16) | `+38.76 / -127.54` | **2052** |
| **`UKESM1 arise-sai-1p5`** (`n=5`; break-even $\beta_{\mathrm{crit,2135}} = 26.97\;\mathrm{m\,yr^{-1}\,K^{-1}}$) | | | | | | |
| 2-st `MeanAnt_med` (`1.39–6.88 m/yr/K`) | **+10.90** (16/16) | `+12.44 / -1.54` | +28.38 | **+47.70** (16/16) | `+55.15 / -7.45` | None |
| 2-st `MeanAnt_p95` (`1.68–8.28 m/yr/K`) | +10.61 (16/16) | `+12.44 / -1.82` | +27.62 | +46.35 (16/16) | `+55.15 / -8.79` | None |
| 2-st `PIGL_med` (present-day anchored†) | +8.26 (14/16) | `+12.44 / -4.18` | +21.49 | +35.65 (15/16) | `+55.15 / -19.50` | None |
| 2-st `hybrid` (`PIGL` Amundsen, `MeanAnt` rest) | +9.40 (16/16) | `+12.44 / -3.04` | +24.03 | +40.54 (16/16) | `+55.15 / -14.61` | None |
| Uniform linear $\beta = 7.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | +9.56 (16/16) | `+12.44 / -2.88` | +24.78 | **+40.83** (16/16) | `+55.15 / -14.31` | None |
| Uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | +7.72 (13/16) | `+12.44 / -4.72` | +19.82 | **+31.63** (14/16) | `+55.15 / -23.52` | None |
| Uniform linear $\beta = 16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | +5.87 (12/16) | `+12.44 / -6.57` | +14.86 | **+22.43** (10/16) | `+55.15 / -32.72` | None |

*†See Section 4.4 for the symmetric `2015–2024` historical-baseline-anchored two-stage quadratic check in both ESMs (`MeanAnt_med` remains positive at `+5.59 / +7.12 / +43.56 mm`, `hybrid` at `+4.99 / +3.34 / +17.49 mm`, `MeanAnt_p95` sits near zero in CESM2 at `−0.29 / −2.23 mm` vs `+40.36 mm` in UKESM1, while `PIGL_med` flips negative in both ESMs to `−95.85 / −157.21 / −9.74 mm`).*

#### Table 4.2b — Additional sensitivity, termination, runoff-bracket, and calibration-artifact checks (`mm SLE`)

| Sensitivity Case (`obsNorm` unless noted) | 2069 med (`n>0`) | 2069 SMB / dyn | 2100 med | 2135 med (`n>0`) | 2135 SMB / dyn | $t_\times$ |
|---|---:|---:|---:|---:|---:|---:|
| `CESM2 ARISE-1.5` 2-st `MeanAnt_med` (**term. 2070**) | +3.89 (16/16) | `+4.72 / -0.84` | +2.87 | +2.20 (14/16) | `+4.72 / -2.52` | None |
| `CESM2 ARISE-1.5` linear `7.0 / 11.5 / 16.0` (**term. 2070**) | `+2.11/+0.43/−1.25` | `+4.72 / -2.62..-5.98` | `−1.40/−5.34/−9.29` | **`−3.46 / −8.73 / −13.99`** (2,0,0/16) | `+4.72 / -8.19..-18.72` | 2084/71/65 |
| `CESM2 LOWER-0.5` 2-st `MeanAnt_med` (**term. 2070**) | +6.63 (16/16) | `+8.19 / -1.56` | +5.02 | +4.04 (14/16) | `+8.19 / -4.16` | None |
| `CESM2 LOWER-0.5` linear `7.0 / 11.5 / 16.0` (**term. 2070**) | `+2.90/−0.50/−3.91` | `+8.19 / -5.29..-12.10` | `−4.14/−12.06/−19.99` | **`−8.18 / −18.70 / −29.22`** (1,0,0/16) | `+8.19 / -16.37..-37.41` | 2079/63/52 |
| `UKESM1 ARISE-1.5` 2-st `MeanAnt_med` (**term. 2070**) | +10.90 (16/16) | `+12.44 / -1.54` | +10.04 | +9.61 (16/16) | `+12.44 / -2.83` | None |
| `UKESM1 ARISE-1.5` linear `7.0 / 11.5 / 16.0` (**term. 2070**) | `+9.56/+7.72/+5.87` | `+12.44 / -2.88..-6.57` | `+8.23/+5.52/+2.81` | **`+6.95 / +3.41 / −0.12`** (15,10,8/16) | `+12.44 / -5.50..-12.56` | None |
| `UKESM1` `+35% runoff` 2-st `MeanAnt_med` / `PIGL_med` | +8.46 / +5.83 (16,14) | `+10.01 / -1.54,-4.18` | +23.15 / +16.26 | +39.32 / +27.26 (16,14/16) | `+46.76 / -7.45,-19.50` | None |
| `UKESM1` `+35% runoff` linear `7.0 / 11.5 / 16.0` | `+7.13/+5.28/+3.43` | `+10.01 / -2.88..-6.57` | `+19.55/+14.59/+9.63` | **`+32.45 / +23.24 / +14.04`** (16,12,9/16) | `+46.76 / -14.31..-32.72` | None |
| `UKESM1` `+100% runoff` 2-st `MeanAnt_med` | +3.94 (14/16) | `+5.48 / -1.54` | +13.44 | +23.74 (16/16) | `+31.19 / -7.45` | None |
| `UKESM1` `+100% runoff` linear `7.0 / 11.5 / 16.0` | `+2.61/+0.76/−1.09` | `+5.48 / -2.88..-6.57` | `+9.84/+4.88/−0.08` | **`+16.87 / +7.67 / −1.53`** (13,9,7/16) | `+31.19 / -14.31..-32.72` | None/None/2112 |
| `CESM2 ARISE-1.5` raw SMB 2-st `MeanAnt_med` / `PIGL_med` | +6.20 / +5.43 (16,14) | `+7.03 / -0.84,-1.60` | +17.02 / +13.10 | +28.03 / +20.98 (16,13/16) | `+36.35 / -8.33,-15.37` | None |
| `CESM2 ARISE-1.5` raw SMB linear `7.0 / 11.5 / 16.0` | `+4.42/+2.74/+1.06` | `+7.03 / -2.62..-5.98` | `+8.46/+0.53/−7.40` | `+5.18 / −14.86 / −34.90` (10,5,1/16) | `+36.35 / -31.17..-71.25` | None/2106/2078 |
| `CESM2` `B0 +20%` / `B0 −20%` (2-st `MeanAnt_med`) | +3.79 / +4.00 | `+4.72 / -0.93,-0.73` | +9.76 / +10.66 | +15.10 / +17.21 (14,16/16) | `+24.43 / -9.33,-7.22` | None |
| `CESM2` `SMB 1900` / `SMB 2500` (2-st `MeanAnt_med`) | +3.25 / +4.53 | `+4.08,+5.37 / -0.84` | +8.28 / +12.10 | +12.77 / +19.43 (14,16/16) | `+21.10,+27.76 / -8.33` | None |
| *Uncalibrated raw `refTF`* `MeanAnt_med` (raw SMB, artifact) | −0.25 (8/16) | `+7.03 / -7.29` | −12.40 | −49.56 (0/16) | `+36.35 / -85.92` | 2069 |
| *Uncalibrated raw `refTF`* `PIGL_med` (raw SMB, artifact) | −72.86 (0/16) | `+7.03 / -79.89` | −343.30 | −905.77 (0/16) | `+36.35 / -942.13` | 2045 |
| *Moore `G6sulfur`-like*† 2-st `MeanAnt_med` / `hybrid` / `PIGL_med` | `+4.31/+2.11/+0.55` | — | — | `+5.52 / −6.33 / −13.46` (63,31,13%) | — | None/2098/2074 |

*†`LOWER-0.5` 3D ocean starts at `2050`, so both `analyze_sai_antarctica.py` (`interp_ts`) and `extra_diagnostics.py` ramp sector $\Delta\mathrm{TF}$ linearly from `0` at `2035` to the `2050` sampled anomaly. `Moore G6sulfur-like` in [extra_diagnostics.py](file://extra_diagnostics.py) applies an idealized linear ramp to `-0.30 K` (Amundsen) and `-0.20 K` (other sectors) by 2069 paired with an idealized 15-yr ramp to the `CESM2 ARISE-1.5` obs-normalized `2050–2069` mean SMB anomaly (`-90.25 Gt/yr`), NOT direct GeoMIP6 netCDF output. Across the 16 individual models in `CESM2 obsNorm 2-st MeanAnt_med`, 2135 spans `-2.45 mm` (`UA_UNN`, sole model `< 0`) and `+1.74 mm` (`PISM_VUW`) up to `+19.46 mm` (`CISM_NCA`) and `+20.91 mm` (`GRIS_LSC`); under `CESM2 obsNorm linear 11.5`, 2135 spans `-112.11 mm` (`UA_UNN`) to `+0.37 mm` (`GRIS_LSC`, sole model `> 0`).*

### 4.3 Joint `ESM-member × 16-LARMIP-2` distributions (`extra_diagnostics.json`)

Propagating internal climate variability *jointly* with ice-sheet-model structural spread confirms both the robustness of the positive sign under two-stage quadratic `MeanAnt`/`hybrid` AND the cross-ESM sign split under uniform linear `7–16 m yr⁻¹ K⁻¹` (units: `mm SLE`, `p50 [p17, p83]`, `P(>0)`):

#### Table 4.3 — Joint `ESM-member × 16-LARMIP-2` ensembles (`obsNorm`, sustained)

| Joint Ensemble (`obsNorm`, $n_{\mathrm{pairs}} = 160$ ARISE-1.5, $80$ LOWER-0.5 / UKESM1) | 2069 `p50 [p17, p83]` (`P>0`) | 2135 `p50 [p17, p83]` (`P>0`) |
|---|---:|---:|
| **`CESM2 ARISE-1.5`** `2-st MeanAnt_med` | `+3.75 [+2.44, +6.06]` (`0.963`) | **`+15.43 [+3.34, +22.14]`** (`0.912`) |
| `CESM2 ARISE-1.5` `2-st PIGL_med` / `PIGL_p95` (present-day anchored) | `+5.10 [+1.35, +7.75]` (`0.881`) / `+5.91` (`0.881`) | `+12.43 [-8.41, +22.07]` (`0.706`) / `+13.98` (`0.713`) |
| `CESM2 ARISE-1.5` `2-st hybrid` | `+3.86 [+2.32, +6.07]` (`0.956`) | `+15.00 [+1.79, +22.01]` (`0.869`) |
| `CESM2 ARISE-1.5` **uniform linear $\beta = 7.0$** | `+2.25 [-2.09, +4.77]` (`0.769`) | **`-8.37 [-35.12, +7.05]`** (`0.356`) |
| `CESM2 ARISE-1.5` **uniform linear $\beta = 11.5$** | `+0.61 [-5.88, +4.42]` (`0.544`) | **`-27.17 [-72.70, -5.29]`** (`0.113`) |
| `CESM2 ARISE-1.5` **uniform linear $\beta = 16.0$** | `-0.97 [-9.73, +4.36]` (`0.425`) | **`-47.08 [-108.52, -16.02]`** (`0.031`) |
| **`CESM2 LOWER-0.5`** `2-st MeanAnt_med` | `+6.08 [+4.07, +8.63]` (`1.000`) | **`+24.83 [+12.16, +32.65]`** (`0.963`) |
| `CESM2 LOWER-0.5` `2-st PIGL_med` / `PIGL_p95` (present-day anchored) | `+4.72 [+0.38, +7.45]` (`0.850`) / `+4.08` (`0.800`) | `+14.02 [-10.85, +27.09]` (`0.725`) / `+12.72` (`0.688`) |
| `CESM2 LOWER-0.5` `2-st hybrid` | `+6.42 [+3.97, +8.58]` (`0.988`) | `+21.90 [+7.13, +31.26]` (`0.912`) |
| `CESM2 LOWER-0.5` **uniform linear $\beta = 7.0$** | `+2.54 [-2.57, +5.76]` (`0.738`) | **`-19.26 [-63.80, +7.38]`** (`0.237`) |
| `CESM2 LOWER-0.5` **uniform linear $\beta = 11.5$** | `-0.24 [-8.26, +3.63]` (`0.450`) | **`-57.10 [-128.97, -15.42]`** (`0.013`) |
| `CESM2 LOWER-0.5` **uniform linear $\beta = 16.0$** | `-3.52 [-14.46, +2.09]` (`0.275`) | **`-94.43 [-193.67, -37.60]`** (`0.000`) |
| **`UKESM1 ARISE-1.5`** `2-st MeanAnt_med` | `+11.06 [+6.67, +13.64]` (`0.988`) | **`+48.16 [+30.02, +60.57]`** (`1.000`) |
| `UKESM1 ARISE-1.5` `2-st PIGL_med` / `PIGL_p95` | `+8.58 [+2.16, +12.12]` (`0.900`) / `+8.08` (`0.850`) | `+36.77 [+17.28, +52.67]` (`0.925`) / `+33.69` (`0.900`) |
| `UKESM1 ARISE-1.5` `2-st hybrid` | `+9.72 [+4.75, +12.83]` (`0.950`) | `+43.31 [+21.64, +56.82]` (`0.938`) |
| `UKESM1 ARISE-1.5` **uniform linear $\beta = 7.0$** | `+9.54 [+5.14, +11.81]` (`0.925`) | **`+38.85 [+20.85, +51.21]`** (`0.975`) |
| `UKESM1 ARISE-1.5` **uniform linear $\beta = 11.5$** | `+7.79 [+0.21, +10.41]` (`0.825`) | **`+26.45 [-1.23, +42.89]`** (`0.825`) |
| `UKESM1 ARISE-1.5` **uniform linear $\beta = 16.0$** | `+5.51 [-4.10, +9.16]` (`0.775`) | **`+16.92 [-23.44, +36.03]`** (`0.688`) |
| `UKESM1` `+35% runoff` `2-st MeanAnt_med` / `PIGL_med` | `+9.19` (`0.963`) / `+6.60` (`0.825`) | `+39.62` (`0.975`) / `+27.14` (`0.887`) |
| `UKESM1` `+35% runoff` **uniform linear $\beta = 7.0 / 11.5 / 16.0$** | `+7.51/+5.57/+3.68` (`0.90/0.80/0.66`) | **`+28.53 / +16.78 / +6.15`** (`0.90/0.74/0.56`) |
| `UKESM1` `+100% runoff` `2-st MeanAnt_med` / **linear $\beta = 16.0$** | `+5.75` (`0.800`) / `-0.15` (`0.487`) | `+23.97` (`0.800`) / `-16.85` (`0.375`) |

*Subtle Jensen's-inequality nuance:* In `CESM2 ARISE-1.5` present-day-anchored `PIGL_med`, the joint 2069 median (`+5.10 mm`) exceeds the ensemble-mean-forcing median (`+3.12 mm`) because `quadratic_melt_rate` clamps $\max(0, \mathrm{TF}_{\mathrm{eff}}+\Delta\mathrm{TF})$ and `PIGL_med` has very low cold-cavity $\mathrm{TF}_{\mathrm{eff}}$ (`0.082 K` Ross, `0.119 K` Weddell, `0.206 K` EAIS), so member-level negative $\Delta\mathrm{TF}$ excursions hit the zero-melt floor while positive excursions grow quadratically.

### 4.4 Why the quadratic and uniform-linear basal-melt laws disagree — physical assessment and baseline-anchoring check

![Basal-melt law sensitivity matrix and regional dynamic budget](file://fig5_melt_law_sensitivity_matrix.png)

Why do `2-st MeanAnt_med` and uniform linear $\beta = 7\text{–}16\;\mathrm{m\,yr^{-1}\,K^{-1}}$ produce opposite 2135 signs in CESM2 (`+16.10` / `+26.89 mm` vs `−6.75..−46.82` / `−17.04..−88.78 mm`) while agreeing in UKESM1 (`+47.70 mm` vs `+40.83..+22.43 mm`)? Three quantitative diagnostics clarify both the physical argument favoring cavity-differentiated quadratic laws **and** why the net sign nonetheless remains parameterization-dependent:

1. **Sector decomposition of the linear dynamic saving (`extra_diagnostics.json["sector_dynamic_decomposition_2135"]`):**
   - In **CESM2 `ARISE-1.5`** (`2060–2069` tail), **`52.7%`** (`−26.98 mm` at $\beta=11.5$) of the total linear dynamic saving comes from the **Weddell** sector (`R4`, $\Delta\mathrm{TF} = -0.216\;\mathrm{K}$) and **`28.7%`** (`−14.70 mm`) from **EAIS** (`R1`, $\Delta\mathrm{TF} = -0.184\;\mathrm{K}$), while **Amundsen** (`R3`, $\Delta\mathrm{TF} = -0.011\;\mathrm{K}$) contributes only **`1.0%`** (`−0.49 mm`). In **CESM2 `LOWER-0.5`**, **Weddell** ($\Delta\mathrm{TF} = -0.406\;\mathrm{K}$) accounts for **`56.7%`** (`−51.95 mm` at $\beta=11.5$), **EAIS** `21.2%`, **Ross** `10.9%`, and **Amundsen** only `2.0%`.
   - In **UKESM1 `arise-sai-1p5`**, **Weddell** (`+0.009 K`, `+1.44 mm`) and **Peninsula** (`+0.014 K`, `+0.14 mm`) slightly *warm*, so dynamic savings come only from **EAIS** (`−15.93 mm`), **Amundsen** (`−5.42 mm`), and **Ross** (`−4.13 mm`), yielding only `−2.05 mm` per $\mathrm{m\,yr^{-1}\,K^{-1}}$ against `+55.15 mm` of SMB loss (hence break-even $\beta_{\mathrm{crit}} = 26.97\;\mathrm{m\,yr^{-1}\,K^{-1}}$, far above `7–16`). Using year-by-year UKESM1 ocean interpolation with a `2060–2069` sustained tail (matching CESM2's treatment; `extra_diagnostics.json["ukesm1_yearbyyear_tail_check"]`) leaves every UKESM1 median within `0.8 mm` (`+47.57 mm` `MeanAnt_med`, `+41.19 / +32.22 / +23.25 mm` uniform linear `7.0 / 11.5 / 16.0`).
2. **Physical evidence favoring quadratic or cavity-differentiated scalings in cold cavities:**
   - Independent 3D cavity-resolving ocean–ice-sheet assessments find that basal melt scales nonlinearly with thermal forcing: Favier et al. (2019, *GMD* 12:2255) report that *"a quadratic as opposed to linear dependency on thermal forcing is required"* to match coupled NEMO–Elmer/Ice simulations, and Burgard et al. (2022, *TC* 16:4931) conclude from circum-Antarctic cavity-resolving ocean-model cross-validation that *"the linear parameterisation cannot be recommended as the resulting integrated ice-shelf melt is comparably furthest from the reference"*, whereas slope-independent quadratic parameterizations perform best.
   - Levermann et al. (2020) themselves note that applying a uniform `7–16 m yr⁻¹ K⁻¹` sensitivity (from Jenkins 1991 and Payne et al. 2007) neglects observed spatial melt-rate contrasts. In our CESM2 runs, applying $\beta = 7\text{–}16\;\mathrm{m\,yr^{-1}\,K^{-1}}$ uniformly to the cold Weddell sector (present-day mean melt $m_0 = 0.403\;\mathrm{m\,yr^{-1}}$) implies Weddell melt reductions of `−1.51` to `−3.46 m/yr` (`ARISE-1.5`) and `−2.84` to `−6.50 m/yr` (`LOWER-0.5`) — `3.8–16×` larger than present-day Weddell melt. Clamping linear melt anomalies so total melt cannot drop below zero relative to present day ($\Delta m_r \ge -m_{0,r}$) flips both CESM2 scenarios back positive (`+9.52` to `+8.29 mm` for `ARISE-1.5`, `+20.96` to `+18.35 mm` for `LOWER-0.5` at 2135, `extra_diagnostics.json["linear_zero_floor_check"]`). Likewise, assigning warm-cavity sensitivities inside LARMIP-2's `7–16 m yr⁻¹ K⁻¹` range to Amundsen (`14 m yr⁻¹ K⁻¹`) and Peninsula (`10 m yr⁻¹ K⁻¹`) while keeping lower cold-cavity sensitivities in Ross/Weddell (`1.5 m yr⁻¹ K⁻¹`) and EAIS (`5 m yr⁻¹ K⁻¹`) — or using 1-stage observational $\mathrm{TF}_0$ with `MeanAnt_med` (`1.80–14.42 m yr⁻¹ K⁻¹`) — keeps all three scenarios positive at 2135 (`+13.10 / +19.74 / +41.48 mm` and `+12.87 / +21.27 / +41.71 mm`, `12/16, 12/16, 16/16 > 0`; `extra_diagnostics.json["cavity_differentiated_check"]`). Similarly, calibrating power-law melt $m_r = m_{0,r}(\max(\mathrm{TF}_{0,r}+\Delta\mathrm{TF}_r, 0)/\mathrm{TF}_{0,r})^p$ across $p \in \{1.0, 1.5, 2.0\}$ (cavity-anchored linear, plume, and quadratic) or using Jourdain `local_MeanAnt_med` ($\gamma_0 = 11{,}100\;\mathrm{m\,yr^{-1}}$) keeps all three scenarios `16/16` positive at 2135 (`+16.91` to `+20.23 mm` `ARISE-1.5`, `+27.65` to `+31.29 mm` `LOWER-0.5`, `+48.56` to `+52.74 mm` `UKESM1`; `extra_diagnostics.json["power_law_and_local_meanant"]`). Thus the CESM2 sign flip under uniform linear `7–16 m yr⁻¹ K⁻¹` specifically requires applying warm-cavity-like sensitivities to the cold Weddell (and EAIS) shelves.
   - **Depth-band and ocean-mask robustness (`extra_diagnostics.json["depth_band_and_mask_sensitivity"]`):** The cross-ESM sign split under uniform linear `7–16 m yr⁻¹ K⁻¹` and cross-ESM positive sign under `2-st MeanAnt_med` hold across **every** coastal-shelf depth band (`200–500 m`, `300–600 m`, `400–700 m`, and LARMIP-2 draft-matched `200–500 m` for Ross/Amundsen with `300–600 m` elsewhere): at `200–500 m` (where Amundsen cooling is `2–10×` stronger), `MeanAnt_med` stays `+12.74 / +22.76 / +43.91 mm` (`12, 13, 16/16`), while uniform linear `7–16` stays negative for CESM2 (`−21.32` to `−80.13 mm` `ARISE-1.5`; `−35.06` to `−129.96 mm` `LOWER-0.5`) and positive for UKESM1 (`+35.83` to `+10.99 mm`; LARMIP-2 draft-matched `+35.01` to `+9.11 mm`). Only when offshore open-ocean cells (`all` mask, including deep gyres beyond `2000 m`) dilute CESM2's coastal-shelf Weddell cooling does CESM2 turn positive under uniform linear sensitivities (`+13.98 / +7.27 / +0.55 mm` for `ARISE-1.5`; `+19.44 / +7.01 / −5.41 mm` for `LOWER-0.5`).
3. **Why we nonetheless restrict the 'Yes' rather than claiming `2-st MeanAnt_med` is uniquely definitive — historical-baseline (`2015–2024`), probabilistic protocol, and post-2069 evolving-`SSP2-4.5` checks:**
   - First, all five `2-st MeanAnt_med` sector sensitivities (`1.39–6.88 m yr⁻¹ K⁻¹`) lie below the LARMIP-2 interval, and even across calibrated modern basal-melt models (quadratic, box, plume, downscaling), melt sensitivity to ocean temperature changes spans a wide range (`67%–240%` for `+1 °C`; Lambert & Burgard, 2025, *TC* 19:2495).
   - Second, **anchoring two-stage quadratic melt to each ESM's real `2015–2024` baseline** — computing $\Delta m_r(t) = m(\mathrm{TF}_{\mathrm{eff},r} + \Delta\mathrm{TF}_{\mathrm{SAI}-\mathrm{hist}}) - m(\mathrm{TF}_{\mathrm{eff},r} + \Delta\mathrm{TF}_{\mathrm{SSP}-\mathrm{hist}})$ using `SSP2-4.5` warming (`CESM2`: `+0.560 K` Weddell, `+0.322 K` Peninsula, `+0.300 K` EAIS, `+0.109 K` Amundsen, `+0.097 K` Ross; `UKESM1`: `+0.754 K` Amundsen, `+0.490 K` Peninsula, `+0.388 K` Ross, `+0.256 K` EAIS, `+0.179 K` Weddell) — avoids the artificial present-day zero-melt floor (`extra_diagnostics.json["cesm2_hist_baseline_2stage"]`, `["ukesm1_hist_baseline_2stage"]`):

| Historical-Anchored (`2015–2024`) Two-Stage Quadratic (`obsNorm`, sustained) | `CESM2 ARISE-1.5` 2069 / 2135 (`n>0`) | `CESM2 LOWER-0.5` 2069 / 2135 (`n>0`) | `UKESM1 arise-sai-1p5` 2069 / 2135 (`n>0`) |
|---|---:|---:|---:|
| `2-st MeanAnt_med` (`2015–2024` anchored) | `+3.16` / **`+5.59`** (`14, 10/16`) | `+5.27` / **`+7.12`** (`14, 10/16`) | `+10.17` / **`+43.56`** (`16, 16/16`) |
| `2-st hybrid` (`2015–2024` anchored) | `+3.12` / **`+4.99`** (`14, 10/16`) | `+5.15` / **`+3.34`** (`14, 9/16`) | `+5.28` / **`+17.49`** (`12, 11/16`) |
| `2-st MeanAnt_p95` (`2015–2024` anchored) | `+2.72` / **`−0.29`** (`14, 8/16`, $t_\times=2132$) | `+4.43` / **`−2.23`** (`14, 8/16`, $t_\times=2128$) | `+9.56` / **`+40.36`** (`16, 16/16`) |
| `2-st PIGL_med` (`2015–2024` anchored) | `−4.31` / **`−95.85`** (`2, 0/16`, $t_\times=2045$) | `−9.22` / **`−157.21`** (`2, 0/16`, $t_\times=2045$) | `+0.26` / **`−9.74`** (`10, 7/16`, $t_\times=2083$) |

   Thus `MeanAnt_med` and `hybrid` remain positive across all three scenarios even after accounting for `2015–2069` `SSP2-4.5` ocean warming, `MeanAnt_p95` sits at the sign boundary in CESM2 while staying strongly positive in UKESM1, and `PIGL_med` flips negative in **both** ESMs once the artificial present-day zero-melt floor is removed.
   - Third, **full probabilistic protocol comparison (`extra_diagnostics.json["probabilistic_mc_comparison"]`, $N=5000$ draws jointly across ESM members × 16 LARMIP-2 models × basal-melt parameter distribution)** contrasts the exact LARMIP-2 uniform $\beta \sim U[7, 16]\;\mathrm{m\,yr^{-1}\,K^{-1}}$ protocol (both continentally uniform and sector-independent $\beta_r \sim U[7, 16]$) directly against the full ISMIP6 `MeanAnt` log-normal $\gamma_0$ distribution (`p05=9620, p50=14500, p95=21000`):

| Probabilistic Joint Protocol (2135 `p50 [p17, p83]` mm, `P>0`) | `CESM2 ARISE-1.5` | `CESM2 LOWER-0.5` | `UKESM1 arise-sai-1p5` |
|---|---:|---:|---:|
| `ISMIP6 MeanAnt` log-normal (present-day anchored) | **`+15.50 [+3.30, +22.21]`** (`0.906`) | **`+24.80 [+11.49, +32.72]`** (`0.964`) | **`+47.93 [+29.28, +60.44]`** (`1.000`) |
| `ISMIP6 MeanAnt` log-normal (`2015–2024` anchored) | **`+4.18 [-14.27, +15.57]`** (`0.595`) | **`+5.53 [-23.72, +21.14]`** (`0.589`) | **`+43.55 [+22.62, +55.51]`** (`0.969`) |
| `LARMIP-2 U[7, 16]` continentally uniform $\beta$ | **`-27.14 [-71.29, -1.51]`** (`0.143`) | **`-53.77 [-132.54, -13.22]`** (`0.067`) | **`+26.39 [-0.79, +44.01]`** (`0.828`) |
| `LARMIP-2 U[7, 16]` sector-independent $\beta_r$ | **`-26.75 [-72.36, -3.15]`** (`0.124`) | **`-56.59 [-131.64, -14.46]`** (`0.043`) | **`+26.54 [-0.72, +44.14]`** (`0.829`) |
| `ISMIP6 PIGL_med` (`2015–2024` anchored) | **`-96.84 [-204.16, -41.83]`** (`0.000`) | **`-169.99 [-336.47, -81.27]`** (`0.000`) | **`-15.97 [-83.46, +21.58]`** (`0.400`) |

   - Fourth, **post-2069 evolving-`SSP2-4.5` counterfactuals (`2070–2099`, actual simulated `SSP2-4.5` trajectories for both ESMs, $n=5$; `extra_diagnostics.json["cesm2_post2069_evolving_ssp245"]`, `["ukesm1_post2069_evolving_ssp245"]`):** Holding `ARISE-1.5` / `LOWER-0.5` stabilized at their `2060–2069` absolute climates while `SSP2-4.5` continues along its actual `2070–2099` warming widens the divergence between the two ESMs:
     - In **CESM2** (`001–005`), continuing `SSP2-4.5` warming increases both the 2135 SMB penalty (`+27.92 → +35.11 mm` in `ARISE-1.5`; `+38.76 → +45.95 mm` in `LOWER-0.5`) and deep-shelf cooling contrast (`2090–2099` Weddell `−0.542 / −0.713 K`, EAIS `−0.361 / −0.414 K`, Amundsen `−0.110 / −0.139 K`). Present-day-anchored `2-st MeanAnt_med` stays positive (`+22.16 mm` [`14/16`] / `+30.73 mm` [`15/16`]), whereas `2015–2024`-anchored `MeanAnt_med` remains positive at 2100 (`+7.03 / +9.28 mm`) but flips slightly negative by 2135 (`−3.18 mm` [`6/16`] / `−3.31 mm` [`7/16`]), and uniform linear `7.0 / 11.5 / 16.0` deepens to `−21.21 / −57.41 / −93.62 mm` (`ARISE-1.5`) and `−33.97 / −85.35 / −136.73 mm` (`LOWER-0.5`).
     - In **UKESM1** ($n=5$), `2070–2099` `SSP2-4.5` further grows Antarctic `P−E` (raising the 2135 SMB penalty from `+55.15 → +73.78 mm`) while subsurface warming largely saturates outside a modest Weddell shift (`−0.120 K`), making **every** basal-melt law more positive: `2-st MeanAnt_med` `+65.74 mm` (`16/16`), `2015–2024`-anchored `MeanAnt_med` `+60.32 mm` (`16/16`), uniform linear `7.0 / 11.5 / 16.0` **`+55.07 / +43.04 / +31.02 mm`** (`16/16, 14/16, 10/16`), and even `2015–2024`-anchored `PIGL_med` rises from `−16.05` to `−4.25 mm` (`+3.38 mm` at 2100).
   - Fifth, **exact orthogonal 4-way variance decomposition across `ARISE-SAI-1.5`** (equal ESM weights across `CESM2` $n=10$ and `UKESM1` $n=5$, crossing 4 melt laws `{2-st MeanAnt_med, linear 7.0, 11.5, 16.0}` $\times$ 16 LARMIP-2 ice-sheet models $\times$ internal ESM members; `extra_diagnostics.json["variance_decomposition_arise15"]`, exact Law of Total Variance sum `= 1.000000000000`): at **2069** (`SD = 7.03 mm`), internal ESM variability (`31.6%`) and ice-sheet model spread (`25.8%`) lead over ESM choice (`18.9%`) and basal-melt law (`13.8%` main + `6.9%` Law×Ice + `0.7%` ESM×Law / 3-way); by **2135** (`SD = 44.35 mm`), internal variability falls to **`8.9%`**, while **ESM choice (`35.4%`)**, **basal-melt law (`21.4%` main + `9.8%` interactions involving melt law = `31.2%`)**, and **ice-sheet model (`22.3%` main)** together account for **`91.1%`** of total variance. Together, these diagnostics confirm that the centennial sign genuinely depends on the ESM's Southern Ocean pattern, the basal-melt law, baseline anchoring, and post-2069 evolution.

---

## 5. Analytical Sign-Reversal Theory and Nonlinear Single-Sector Dynamics

### 5.1 Two-lag closed-form sign-reversal condition

For a step atmospheric cooling $\Delta T_a < 0$ at $t=0$ causing net SMB rate reduction $|\Delta S_{\mathrm{net}}| > 0$ and equilibrium avoided grounding-line discharge $\Delta D_{\mathrm{eq}} = \Pi\,|\Delta S_{\mathrm{net}}|$ mediated by first-order ocean-cavity ($\tau_o$) and ice-shelf buttressing ($\tau_s$) lags ($\tau_o \ne \tau_s$), exact integration yields ([ice_flowline.py](file://ice_flowline.py#L115-L138)):
$$\frac{\Delta M_{\mathrm{net}}(t)}{|\Delta S_{\mathrm{net}}|} = (\Pi - 1)\,t - \Pi\left[(\tau_o + \tau_s) - \frac{\tau_o^2 e^{-t/\tau_o} - \tau_s^2 e^{-t/\tau_s}}{\tau_o - \tau_s}\right], \qquad \Pi \equiv \frac{\chi\,\eta_b\,|\partial B/\partial\mathrm{TF}|}{|\partial S_{\mathrm{net}}/\partial T_a|}.$$
(The degenerate cases $\tau_o=\tau_s$, $\tau_o=0$, and $\tau_s=0$ are handled smoothly in code.)

- **Necessary condition to ever save ice:** $\Pi > 1 \iff \chi > \chi_{\mathrm{crit}} = |\partial S_{\mathrm{net}}/\partial T_a| / (\eta_b\,|\partial B/\partial\mathrm{TF}|)$.
- **Asymptotic crossover time** (when $\Pi > 1$): $t_\times \approx \frac{\Pi}{\Pi - 1}(\tau_o + \tau_s)$. Even for $\Pi = 2$ and $\tau_o + \tau_s = 60\;\mathrm{yr}$, SAI yields *more* grounded mass loss than no-SAI for **$\approx 120$ years**.
- **Implied LARMIP-2 $\eta_b$ (100-yr unit step) and $\chi_{\mathrm{crit}}$ across basal-melt laws:** Over 100 yr, $1\;\mathrm{m\,yr^{-1}}$ uniform basal melt removes $143{,}208\;\mathrm{Gt}$ of shelf ice; dividing LARMIP-2 cumulative dynamic loss by this gives $\eta_b$: `[p05, p17, p50, p83, p95] = [0.0550, 0.0687, 0.1114, 0.1946, 0.2212]` (`GRIS_LSC = 0.0491`, `UA_UNN = 0.2552`). Using $|\partial S_{\mathrm{net}}/\partial T_a| = 132.0\;\mathrm{Gt\,yr^{-1}\,K^{-1}}$ (`extra_diagnostics.py`), the implied continental uniform $\chi_{\mathrm{crit}}$ is **`0.307`** (`2-st MeanAnt_med`; `p83=0.176`, `p95=0.154`), **`0.093`** (`2-st PIGL_med`), and **`0.118 / 0.072 / 0.052`** for uniform linear $\beta = 7.0 / 11.5 / 16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$. This directly explains the melt-law sign dependence: `ARISE-1.5` deep-shelf $\chi$ values (`0.003–0.079` Amundsen, `0.023–0.050` `<65°S`, `0.11–0.17` in CESM2 Weddell/EAIS) lie far below `MeanAnt_med`'s `0.307`, but in CESM2 cross the `0.052–0.118` threshold of uniform linear `7–16 m yr⁻¹ K⁻¹`. *(Reconciliation with Fig. 3A: Fig. 3A plots the illustrative analytical curve at `dB/dTF = 850 Gt/yr/K, η_b = 0.30`, giving `χ_crit = 132 / (850 × 0.30) = 0.518`; using LARMIP-2's full two-stage `MeanAnt_med` `dB/dTF = 3862.9 Gt/yr/K` with its lower `η_b = 0.1114` gives `χ_crit = 0.307`.)*
- **Exact multi-sector spatial-pattern generalization (`extra_diagnostics.json["sector_eta_b_and_pi_multi"]`):** Evaluating each LARMIP-2 sector individually over 100 yr reveals a sharp contrast between per-Gt discharge efficiency ($\eta_{b,r}$) and per-(`m yr⁻¹`) sea-level response: **Amundsen** (`R3`) has the highest per-Gt discharge efficiency (**$\eta_{b,\mathrm{Amundsen}} = 0.2226$**, `2.0×` continental `0.1114`), followed by **Weddell** (`0.1188`), **EAIS** (`0.1156`), **Ross** (`0.0825`), and **Peninsula** (`0.0232`); yet because of its vast `500,000 km²` shelf area, **Weddell** produces **`15.08 mm SLE`** per `m yr⁻¹` of uniform basal melt — **`3.0×` larger than Amundsen's `5.08 mm`** (`Ross = 10.26`, `EAIS = 9.09`, `Peninsula = 1.00 mm`). Combining these exact sector $\eta_{b,r}$ values with each ESM's sustained `2060–2069` forcing gives the multi-sector criterion $\Pi_{\mathrm{multi}} \equiv \sum_{r=1}^5 \eta_{b,r}\,(\partial B_r/\partial\mathrm{TF})\,(-\Delta\mathrm{TF}_r) / |\Delta S_{\mathrm{net,obsNorm}}|$, which predicts the exact simulated 2135 sign across **12/12** scenario–melt-law pairs (`CESM2 ARISE-1.5`: `0.471` `MeanAnt_med` vs `1.297 / 2.130 / 2.963` linear `7/11.5/16`, with Weddell alone supplying `0.763–1.743`; `CESM2 LOWER-0.5`: `0.513` vs `1.468 / 2.411 / 3.354`; `UKESM1`: `0.140` vs `0.246 / 0.404 / 0.562`) and recovers the full convolved break-even $\beta_{\mathrm{crit}}$ within `1.6%–5.5%` (`5.40`, `4.77`, `28.46` vs `5.49`, `4.86`, `26.97 m yr⁻¹ K⁻¹`).

### 5.2 Nonlinear single-sector Robel–Schoof–Haseloff ODE (`SSP2-4.5` vs `SSP5-8.5` enhanced coastal surface melt)

![Phase diagram timing and spatial pattern](file://fig3_phase_diagram_timing_pattern.png)

To test retrograde MISI dynamics, moving grounding-line volume conservation, buttressing ($\theta_0 = 0.45$, $\theta_{\min} = 0.15$), deployment timing $t_0 \in \{2025, 2035, 2050, 2070, 2090\}$, and enhanced grounded coastal surface melt (absent from LARMIP-2), we integrate a **single Amundsen-like sector** ($W=200\;\mathrm{km}$, $x_{g0}=445\;\mathrm{km}$, $L_s=80\;\mathrm{km}$, $H_{s0}=450\;\mathrm{m}$, $\tau_o=30\;\mathrm{yr}$, $\gamma_0=14{,}500$; note single-sector $S_0/B_0$ is smaller than continental AIS, so single-sector $\chi_{\mathrm{crit}}$ is lower than continental `0.307`). **Important caveat:** although the ODE includes a hydrofracture trigger (`M_hf_crit = 0.725 m/yr`), at `T_shelf_0 = -8°C` and `ΔT_a = 4.5 K` (`T_sh = -3.5°C`), shelf surface melt reaches only `~0.40 m/yr`, so **`shelf_alive = 1.00` in all 120/120 sweep runs (no shelf collapse triggered)**; the `SSP5-8.5` sign flip below comes solely from grounded coastal surface-melt runoff (`surf_melt_sens = 0.015 · ΔT_a²`).

| Retrograde-bed sector (`ΔM = M_SAI − M_ref` [Gt], **`< 0` = SAI worse**) | $t_0$ | $\chi=-0.20$ | $\chi=0.00$ | $\chi=+0.25$ | $\chi=+0.50$ | $\chi=+1.20$ |
|---|---:|---:|---:|---:|---:|---:|
| `SSP2-4.5` low melt ($2.0\;\mathrm{K}$, `surf_ms=0`), **2100** | 2035 | `-483.6` | **`-153.3`** | **`+230.1`** | `+581.0` | — |
| `SSP2-4.5` low melt, **2220** | 2035 | `-2626.4` | **`-815.1`** | **`+4848.3`** | `+11515.2` | — |
| `SSP2-4.5` low melt, **2100 / 2220** | 2070 | — | `-34.0 / -338.3` | — | — | — |
| `SSP5-8.5` high melt ($4.5\;\mathrm{K}$, `surf_ms=0.015`), **2100** | 2035 | `-598.5` | **`+144.8`** | `+1260.9` | `+2208.9` | `+4027.4` |
| `SSP5-8.5` high melt, **2220** | 2035 | `+595.5` | **`+1343.4`** | `+3211.5` | `+13437.7` | `+27868.6` |
| `SSP5-8.5` high melt, **2100 / 2220** | 2070 | `+25.2 / +963.8` | **`+97.3 / +1033.6`** | `+193.9 / +1142.9` | `+287.2 / +1294.3` | `+531.5 / +9773.2` |

*(Prograde-bed runs show the same sign flip: `SSP2-4.5 t0=2035 χ=0 → -166.1 / -527.4 Gt`, `SSP5-8.5 t0=2035 χ=0 → +152.0 / +854.5 Gt` at 2100 / 2220; retrograde beds amplify the magnitude of both regimes via MISI feedback, up to `~27.9 Tt` saved at `χ=1.20` by 2220.)*

**Key insight:** Under low-emissions `SSP2-4.5` (where coastal surface melt is modest), avoided snowfall dominates unless $\chi$ is positive enough; under high-melt `SSP5-8.5`, avoiding surface melt/thinning reverses the sign even at $\chi=0$ (and even $\chi=-0.20$ by 2220), with earlier deployment ($t_0=2035$) saving more ice than late deployment ($t_0=2070$) — consistent qualitatively with the premise of `10.1029/2024JF007855` (abstract only). Furthermore, both the nonlinear retrograde-bed ODE and the 1D moving-grid SIA+Schoof PDE (`nx=80`, `extra_diagnostics.json["nonlinear_ode_cold_vs_warm_cavity"]`, 100 yr, $\Delta T_a = -1.2\;\mathrm{K}$) directly reproduce our cold-cavity basal-melt-law contrast: in a cold Weddell-like cavity ($\mathrm{TF}_0 = 0.4^\circ\mathrm{C}$, $\Delta\mathrm{TF} = -0.22\;\mathrm{K}$), quadratic `MeanAnt_med` ($\partial m/\partial\mathrm{TF} = 2.06\;\mathrm{m\,yr^{-1}\,K^{-1}}$) loses grounded ice (`ΔVAF = −184.7 Gt` ODE / `−213.0 Gt` PDE, SAI worse), whereas matching LARMIP-2's midpoint slope (`11.5 m yr⁻¹ K⁻¹`) flips the sign to strongly saving ice (`+525.6 Gt` ODE / `+526.5 Gt` PDE), while in a warm Amundsen-like cavity ($\mathrm{TF}_0 = 2.5^\circ\mathrm{C}$, $\Delta\mathrm{TF} = -0.10\;\mathrm{K}$) both quadratic `MeanAnt_med` (`12.87 m yr⁻¹ K⁻¹`) and `11.5 m yr⁻¹ K⁻¹` save ice (`+237.6 / +177.5 Gt` ODE; `+228.3 / +166.0 Gt` PDE).

---

## 6. Convergence, Linearity, and Limiting-Case Verification

![Scaling, enhanced surface melt, and convergence](file://fig4_scaling_hydrofrac_conv.png)

### 6.1 Numerical & sampling convergence (with refinements beyond baseline)

1. **Ocean seasonal sampling (`ARISE 001`, 2055–2064, 12 mo/yr reference vs 4/2/1 mo/yr):**
   - `Amundsen_shelf 400–700 m`: `m12 = 2.3099°C`, `m4_err = -0.00013°C`, `m2_err = +0.00013°C`, `m1_err = +0.00016°C`.
   - `SO_65_all 400–700 m`: `m12 = 2.0026°C`, `m4_err = -0.00009°C`.
   - `Amundsen_shelf 0–100 m`: `m12 = -1.6703°C`, `m4_err = -0.00611°C` (`m2_err = +0.13115°C`, `m1_err = -0.11959°C`). Deep shelf 4-mo/yr sampling introduces `< 0.001 K` error.
2. **LARMIP-2 melt-amplitude linearity (`BM02` / `BM04` / `BM08`, 14 models with all 3, `CESM2 ARISE-1.5`):**
   - Under `2-st MeanAnt_med`: 2069 median `+5.159` (`92.9%`) / `+5.215` (`100%`) / `+5.056 mm` (`100%`); 2135 median `+14.916` (`92.9%`) / `+14.245` (`100%`) / `+15.621 mm` (`92.9%`) — `< 5%` spread across a `4×` basal-melt perturbation.
   - Under uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$ (`extra_diagnostics.json["bm_linearity_linear115"]`): 2135 median `−33.42` (`14.3%`) / `−38.37` (`14.3%`) / `−27.38 mm` (`7.1%`) — confirming the negative sign under uniform linear sensitivity holds across all three LARMIP-2 forcing amplitudes.
3. **LARMIP-2 spatial-resolution check (`BISI_LBL` vs `BISI_LBL_1KM`, `CESM2 obsNorm 2-st MeanAnt_med`):**
   - 2069: `+4.340` vs `+4.447 mm`; 2100: `+10.081` vs `+10.730 mm`; 2135: `+13.360` vs `+14.620 mm` (1-km refinement slightly increases net mass loss by `+9.4%`).
4. **Coupled ODE timestep convergence (retrograde MISI, `ΔT_a=-1 K, ΔTF=-0.5 K`, `t=150 yr`):**

| `dt` [yr] | `dVAF(150)` [Gt] | `x_g(150)` [km] | Conservation error [Gt] |
|---:|---:|---:|---:|
| 2.0 | `4110.7097` | `462.0638` | `+0.06135` |
| 1.0 | `4110.6777` | `462.0637` | `-0.03038` |
| 0.5 | `4110.6797` | `462.0637` | `-0.01856` |
| 0.25 | `4110.6808` | `462.0637` | `-0.01667` |
| 0.125 | `4110.6806` | `462.0637` | `-0.01740` (`4.2×10⁻⁶` rel.) |

5. **1D moving-grid finite-volume SIA (Glen `n=3`) + Schoof-GL PDE spatial convergence (Picard-iterated backward Euler, `dt=0.5 yr`, `t=100 yr`):**

| `nx` | `dVAF(100)` [Gt] | Δ from finer | `x_g(100)` [km] | Conservation error [Gt] |
|---:|---:|---:|---:|---:|
| 40 | `2173.762` | — | `474.3870` | `-8.647` |
| 80 | `2175.206` | `+1.444` | `476.1714` | `-8.450` |
| 160 | `2175.953` | `+0.747` | `477.0757` | `-8.346` |
| 320 | `2176.320` | `+0.367` | `477.5125` | `-8.294` |
| 640 | `2176.498` | `+0.178` | `477.7233` | `-8.269` (`0.38%` rel.) |

   Clean `2.00×` error halving (`O(nx⁻¹)`: `1.444 → 0.747 → 0.367 → 0.178`) all the way to `nx = 640`.

### 6.2 Limiting cases

- **Zero forcing:** `max |dVAF| = 0.0 Gt` (`results_summary.json["convergence"]["limits"]`).
- **Surface-only cooling** (`ΔT_a = -1 K, ΔTF = 0`, prograde, 100 yr): `dVAF(100) = -303.767 Gt` (negative = loses `303.8 Gt` of grounded ice from reduced snowfall).
- **Ocean-only cooling** (`ΔT_a = 0, ΔTF = -0.8 K`, prograde, 100 yr): `dVAF(100) = +3034.639 Gt` (positive = saves `3034.6 Gt` of grounded ice from reduced basal melt).
- **Unbuttressed shelf** ($\theta_0 = 1.0$, `ΔTF = -0.8 K`): `dVAF = 0.0 Gt` (no buttressing coupling to transmit melt change to grounding-line flux).
- **Analytical two-lag degenerate limits vs RK4 (`dt = 0.02 yr`, `extra_diagnostics.json["analytical_invariants"]`):** $\tau_o = \tau_s = 30\;\mathrm{yr}$ ($\Pi=2.5$), $\tau_o = 0$ ($\tau_s = 25\;\mathrm{yr}, \Pi=2.0$), $\tau_s = 0$ ($\tau_o = 40\;\mathrm{yr}, \Pi=3.0$), and critical $\Pi = 1.0$ all match direct RK4 integration at $t = 200\;\mathrm{yr}$ to `1.1 × 10⁻¹¹`–`7.3 × 10⁻¹¹` Gt.

---

## 7. Weakest Step & Open Risks

1. **Basal-melt parameterization and baseline-anchoring uncertainty (sign-critical in CESM2, and for `PIGL` in both ESMs):** As shown in Section 4, switching from present-day-anchored `2-st MeanAnt_med` (sector sensitivities `1.39–6.88 m yr⁻¹ K⁻¹`) to uniform linear LARMIP-2 sensitivities (`7–16 m yr⁻¹ K⁻¹`) flips the 2135 median sign in both CESM2 scenarios (while UKESM1 stays positive), and anchoring `2-st PIGL_med` to each ESM's real `2015–2024` `SSP2-4.5` ocean baseline flips **both** ESMs negative (`−95.85 / −157.21 mm` in CESM2 from Weddell/EAIS warming; `−9.74 mm` in UKESM1 from Amundsen `+0.754 K` warming). Resolving this requires eddy- and cavity-resolving ocean–ice-sheet coupling.
2. **Post-2069 forcing continuation:** Both `ARISE-SAI-1.5` and `LOWER-0.5` end in 2069, so primary 2070–2169 *sustained* continuations hold the 2060–2069 anomaly constant (Section 4.4's evolving-`SSP2-4.5` counterfactuals incorporate actual `2070–2099` `SSP2-4.5` trajectories for both ESMs — widening the CESM2/UKESM1 split — but must still hold SAI climates stabilized at `2060–2069`).
3. **Coarse-resolution (~1°) ocean grids without ice-shelf cavities:** Neither `CESM2-WACCM6` nor `UKESM1-0-LL` resolves eddy-mediated CDW intrusion across the shelf break or cavity circulation, and both show warm subsurface biases (`refTF ≈ 3.9–4.6°C` vs obs). Two-stage $\delta T_{\mathrm{sector}}$ calibration corrects the baseline melt rate bias but cannot recover missing mesoscale/cavity dynamics.
4. **Missing direct land-ice SMB/runoff variable in `UKESM1-0-LL`:** Handled with a `0% / 35% / 100%` runoff-fraction bracket on `Δsnm` (`P−E` stays positive in every `MeanAnt` case and under uniform linear `7–16 m yr⁻¹ K⁻¹` at `0%` and `35%` runoff; only the extreme `100%` runoff + $\beta=16.0$ corner dips slightly to `−1.53 mm`).
5. **No 3D continental nonlinear ice-sheet simulation:** LARMIP-2 is linear (no retrograde MISI runaway, grounding-line retreat feedback, sliding-law variation, or hydrofracture/cliff failure). Enhanced coastal surface melt and MISI are examined only in the idealized 1D single-sector Schoof ODE/PDE (shelf hydrofracture collapse did not trigger at `T_shelf_0 = -8°C`, `ΔT_a = 4.5 K`).
6. **Sector-level basal-melt allocation (`B0 = 1325 Gt/yr`, `1.56×10⁶ km²`):** Approximate division across the 5 LARMIP-2 sectors (checked with `B0 ±20%`, shifting 2135 `MeanAnt_med` median by `~1 mm SLE`). Also note the idealized ramp in `Moore G6sulfur-like` (`extra_diagnostics.py`) and limited strategy/pathway coverage (only 2 ESMs on `SSP2-4.5` with four-latitude SAI were directly extracted).

---

## 8. Reproduction Command and File Inventory

**Offline reproduction from saved `data/` (~5–6 min, 1 CPU, <1 GB RAM, run from this folder):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 ice_flowline.py
python3 analyze_sai_antarctica.py
python3 extra_diagnostics.py
```

**Online data re-extraction scripts** (unauthenticated AWS S3 HTTP GET / Range reads; slow, only needed to rebuild `data/` from scratch):
- [extract_cesm2_land_atm.py](file://extract_cesm2_land_atm.py)
- [extract_cesm2_ocean.py](file://extract_cesm2_ocean.py) (`--mode conv` regenerates `ocn_seasonal_conv_check.json`)
- [extract_cesm2_lower05_ocn3d.py](file://extract_cesm2_lower05_ocn3d.py)
- [extract_ukesm1.py](file://extract_ukesm1.py)
- [extract_ukesm1_ocn3d.py](file://extract_ukesm1_ocn3d.py) (`--mode hist` regenerates `data/ukesm1_ocn3d_ssp245_hist.json`; `--mode post2069` regenerates `data/ukesm1_ssp245_2070_2099.json`)

**Core outputs:** [results_summary.json](file://results_summary.json), [extra_diagnostics.json](file://extra_diagnostics.json), [fig1_esm_forcing_decomp.png](file://fig1_esm_forcing_decomp.png), [fig2_larmip2_net_mass_balance.png](file://fig2_larmip2_net_mass_balance.png), [fig3_phase_diagram_timing_pattern.png](file://fig3_phase_diagram_timing_pattern.png), [fig4_scaling_hydrofrac_conv.png](file://fig4_scaling_hydrofrac_conv.png), [fig5_melt_law_sensitivity_matrix.png](file://fig5_melt_law_sensitivity_matrix.png).
