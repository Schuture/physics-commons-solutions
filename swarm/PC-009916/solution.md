# PC-009916: Dependence of Zero-Emissions Temperature Commitment on Prior Warming Across Ten TIPMIP Phase 1 Earth System Models

## 1. Executive Summary & Exact Claim

We quantify the multi-model evolution and spread of the zero-emissions commitment difference
$$\Delta\mathrm{ZEC}_m(t) \equiv \mathrm{ZEC}_m(t \mid 4\,^\circ\mathrm{C}) - \mathrm{ZEC}_m(t \mid 2\,^\circ\mathrm{C})$$
and its warming-level-normalized slope $S_m(t) \equiv \Delta\mathrm{ZEC}_m(t) / (T_{0,m,4} - T_{0,m,2})$ across **10 coupled Earth System Models (ESMs)** executing the TIPMIP Phase 1 protocol (`esm-piControl`, `esm-up2p0`, `esm-up2p0-gwl2p0`, `esm-up2p0-gwl4p0`): `ACCESS-ESM1-5`, `CESM2`, `CNRM-ESM2-2`, `EC-Earth3-ESM-1`, `GFDL-ESM2M`, `GISSE2.1-G-CC2`, `IPSL-CM6-ESMCO2`, `MIROC-ES2L`, `NorESM2-LM`, and `UKESM1-2`. Nine models use raw annual NetCDF time series (with full carbon-cycle and physical diagnostics); `CNRM-ESM2-2` is incorporated by deterministic pixel digitization and ramp-to-branch alignment of the open-access high-resolution published Figures 3 and 4 of Jones et al. (2026, *Geosci. Model Dev.* 19, 6941–6966), validated quantitatively across all 8 overlapping ESMs, because direct automated requests to the Zenodo ASCII deposit (`doi:10.5281/zenodo.17055322`) returned HTTP 403 and `CNRM-ESM2-2` is not yet published on ESGF or in `eikekoehn/TIPMIP_carbon_cycle`.

**Main quantitative findings** (primary definition: 31-yr centered cessation baseline across stitched ramp-up + zero-emission run, 31-yr centered evaluation window for $t \ge 20$ yr and symmetric clipped 21-yr centered window `[0, 20]` at $t = 10$ yr):

1. **Predominantly positive sign across all 10 ESMs, with a baseline-dependent mid-century dip in `CNRM-ESM2-2`:**
   - $\Delta\mathrm{ZEC}_m(t) > 0$ in **10/10 models** at all sampled multi-decadal/centennial horizons from year 30 to year 250 (`yr 30, 50, 100, 150, 200, 250`; exact two-sided binomial $p = 0.0020$), in **9/9 models** available across every integer year **255–284** (`yr 280`, $p = 0.0039$; `GFDL-ESM2M` 2 °C ends at year 270, so its full 31-yr evaluation window ends at year 254), and in **3/3 long runs** across every integer year **285–484** (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`; `UKESM1-2` alone extends to year 485).
   - At integer-year resolution over years 23–254, $\Delta\mathrm{ZEC}_m(t) > 0$ in **10/10 models** for years **23–130** and **145–254**, and in **9/10 models** during **years 131–144** when `CNRM-ESM2-2` briefly dips at or below zero (minimum $-0.022$ K at year 137 under reconstructed `31c`; in raw annual data this trough spans approximately years 128–148). This sign change is **baseline-dependent**: under a backward 31-yr baseline (`31b`), `CNRM-ESM2-2` stays strictly positive throughout years 20–284 ($\min = +0.113$ K), whereas under forward baselines (`20f` or Jones et al.'s Fig. 4c LOWESS $t=0$ baseline) it is negative both early (years 20–55) and mid-century (years 120–158). Within the 9-model raw-annual sub-ensemble (excluding `CNRM-ESM2-2`), $\Delta\mathrm{ZEC}_m(t) > 0$ in 9/9 models for every integer year 23–254 and 8/8 for years 255–284.
2. **Magnitude and multi-model spread ($n=10$ to yr 254, $n=9$ to yr 284, $n=3$ to yr 484):**
   - **Year 50 ($n=10$):** $\mathrm{ZEC}_2 = +0.019 \pm 0.118$ K, $\mathrm{ZEC}_4 = +0.225 \pm 0.143$ K, **$\Delta\mathrm{ZEC}_{50} = +0.206 \pm 0.087$ K** (median $+0.209$ K, range $[+0.06, +0.35]$ K, leave-one-out mean $[+0.189, +0.222]$ K, pooled `piControl` internal-variability SD of the mean $0.044$ K incl. calibrated `CNRM-ESM2-2`; $S_{50} = +0.101 \pm 0.043\ \mathrm{K\,K^{-1}}$). (`CNRM-ESM2-2`: $+0.055$ K; 9 raw-annual ESMs: $+0.222 \pm 0.073$ K.)
   - **Year 100 ($n=10$):** **$\Delta\mathrm{ZEC}_{100} = +0.299 \pm 0.111$ K** (range $[+0.14, +0.49]$ K; $S_{100} = +0.147 \pm 0.055\ \mathrm{K\,K^{-1}}$). (`CNRM-ESM2-2`: $+0.221$ K; 9 raw-annual ESMs: $+0.307 \pm 0.115$ K.)
   - **Year 150 ($n=10$):** **$\Delta\mathrm{ZEC}_{150} = +0.326 \pm 0.159$ K** (range $[+0.02, +0.59]$ K, LOO $[+0.297, +0.360]$ K; $S_{150} = +0.160 \pm 0.079\ \mathrm{K\,K^{-1}}$). (`CNRM-ESM2-2`: $+0.018$ K; 9 raw-annual ESMs: $+0.360 \pm 0.124$ K.)
   - **Year 200 ($n=10$):** **$\Delta\mathrm{ZEC}_{200} = +0.426 \pm 0.188$ K** (range $[+0.16, +0.71]$ K; $S_{200} = +0.209 \pm 0.093\ \mathrm{K\,K^{-1}}$). (`CNRM-ESM2-2`: $+0.159$ K; 9 raw-annual ESMs: $+0.455 \pm 0.173$ K.)
   - **Year 250 ($n=10$):** $\mathrm{ZEC}_2 = +0.032 \pm 0.283$ K, $\mathrm{ZEC}_4 = +0.507 \pm 0.417$ K, **$\Delta\mathrm{ZEC}_{250} = +0.475 \pm 0.268$ K** (median $+0.389$ K, range $[+0.12, +1.00]$ K, LOO $[+0.417, +0.514]$ K, pooled IV SD of mean $0.052$ K; $S_{250} = +0.234 \pm 0.131\ \mathrm{K\,K^{-1}}$). (`CNRM-ESM2-2`: $+0.123$ K; 9 raw-annual ESMs: $+0.514 \pm 0.252$ K, range $[+0.27, +1.00]$ K.) The propagated figure-reconstruction uncertainty on the 10-model mean is $0.002\text{–}0.004$ K across years 10–280 (validated blindly across 8 overlapping ESMs).
   - **Year 280 ($n=9$):** **$\Delta\mathrm{ZEC}_{280} = +0.508 \pm 0.326$ K** (median $+0.392$ K, range $[+0.09, +1.12]$ K; $S_{280} = +0.250 \pm 0.159\ \mathrm{K\,K^{-1}}$; 8 raw-annual ESMs: $+0.560 \pm 0.306$ K).
   - **Years 300–480 ($n=3$):** $\Delta\mathrm{ZEC}$ continues rising from $+0.611 \pm 0.294$ K (yr 300) to $+0.785 \pm 0.367$ K (yr 480; range $[+0.36, +1.00]$ K). Note that the apparent step between year 250 ($n=10$, $+0.475$ K) and year 300 ($n=3$, $+0.611$ K) partly reflects a $+0.132$ K sub-ensemble composition shift (at year 250, the 3 long runs already average $+0.568 \pm 0.260$ K vs. $+0.436 \pm 0.281$ K in the remaining 7 models); within the same 3 models, $\Delta\mathrm{ZEC}$ grows consistently by $+35\text{–}42\%$ from year 250 to year 480 (mean $+0.568 \to +0.785$ K, $+0.217$ K / $+38.1\%$; `ACCESS-ESM1-5` $+36.2\%$, `EC-Earth3-ESM-1` $+34.5\%$, `UKESM1-2` $+41.5\%$), with no clear saturation even by year 480.
   - **Exact common-filter 10-model check (Jones et al. 2026 Fig. 4c LOWESS `frac=0.20, it=3`, branch-start baseline, zero baseline-reconstruction approximation):** yields $\Delta\mathrm{ZEC}_{50} = +0.193 \pm 0.109$ K ($9/10 > 0$), $\Delta\mathrm{ZEC}_{100} = +0.296 \pm 0.116$ K ($10/10 > 0$), $\Delta\mathrm{ZEC}_{150} = +0.325 \pm 0.191$ K ($9/10 > 0$), $\Delta\mathrm{ZEC}_{200} = +0.422 \pm 0.209$ K ($10/10 > 0$), and $\Delta\mathrm{ZEC}_{250} = +0.471 \pm 0.289$ K (range $[+0.05, +0.99]$ K, $10/10 > 0$).
   - **Spread variance decomposition (forced vs. internal variability, Table 1c):** Over years 10–100, the observed 10-model single-realization SD ($\pm 0.053\text{–}0.111$ K) lies below the single-member `piControl` internal-variability noise floor ($\mathrm{RMS}_{\rm IV} = 0.064\text{–}0.151$ K), while the 10-model mean is already robustly positive (10,000-resample bootstrap 95% CI $[+0.154, +0.255]$ K at yr 50 and $[+0.235, +0.367]$ K at yr 100). Genuine forced inter-model spread emerges clearly above internal variability from year 150 onward: $\hat{\sigma}_{\rm forced} = 0.098$ K ($27.2\%$ of variance) at yr 200, **$0.211$ K ($62.2\%$ of variance; 9-raw: $0.198$ K)** at yr 250 (bootstrap 95% CI on mean $[+0.326, +0.636]$ K, on SD $[0.133, 0.346]$ K), and **$0.290$ K ($79.4\%$ of variance; 8-raw: $0.273$ K)** at yr 280.
   - Crucially, **differencing cancels a large model-specific baseline offset across the entire 250-year horizon**: across all 10 models, $\mathrm{ZEC}_2$ and $\mathrm{ZEC}_4$ are strongly correlated across models at every horizon from year 30 to year 250 ($r = +0.746$ to $+0.898$, all $p \le 0.013$; year 250 $r = +0.773, p = 0.0088$; year 280 $n=9$: $r = +0.753, p = 0.0191$), reducing cross-model variance by **$70\text{–}82\%$** relative to uncorrelated branches ($71.8\%$ at yr 250, $\mathrm{SD} = 0.268$ vs. uncorrelated $0.504$ K) and keeping $\mathrm{SD}(\Delta\mathrm{ZEC})$ strictly *smaller* than both $\mathrm{SD}(\mathrm{ZEC}_2)$ and $\mathrm{SD}(\mathrm{ZEC}_4)$ at every horizon from year 30 ($\pm 0.056$ vs. $0.059 / 0.084$ K) through year 250 ($\pm 0.268$ vs. $0.283 / 0.417$ K). Even models with negative ZEC at both warming levels (`IPSL-CM6-ESMCO2`, `MIROC-ES2L`) exhibit $\Delta\mathrm{ZEC}_{250} = +0.39$ K and $+0.32$ K.
3. **Physical mechanism (exact two-layer EBM decomposition, Meinshausen 2020 CO₂ forcing — covers 9 models only, excluding `CNRM-ESM2-2`):**
   - **Scope note:** The two-layer EBM attribution, carbon-budget partitioning, AMOC, approximate `thetao` ocean heat uptake, and Williams (2025) normalized diagnostics cover **the 9 ESMs with full public carbon-cycle and physical diagnostics only** (`CNRM-ESM2-2` lacks public carbon-flux, stock, `thetao`, AMOC, and CMIP6 `abrupt-4xCO2` data). From Jones et al. (2026) Fig. 3(b) and Fig. 4(b), two model features help explain `CNRM-ESM2-2`'s small and oscillatory $\Delta\mathrm{ZEC}$: it has the largest centennial-scale `piControl` variability of all 9 models in Fig. 3(b) (LOWESS SD $0.094$ K, calibrating to single-pair $\Delta\mathrm{ZEC}$ IV SD $\approx 0.23$ K), and its year-250 fractional CO₂ drawdown barely weakens between 2 °C ($18.1\%$) and 4 °C ($17.1\%$).
   - **Ensemble-mean attribution across the 9 ESMs is robust across all 8 EBM/forcing variants:** at year 250, Variant A (CMIP6 full-length `abrupt-4xCO2` fits) yields $\overline{\Delta\mathrm{ZEC}}_{\rm EBM} = +0.580 \pm 0.374$ K (vs 9-ESM $+0.514 \pm 0.252$ K), and uniform 150-yr CMIP6 fits (`A-150`) yield $+0.468 \pm 0.243$ K. Across every variant, lagged **ocean thermal commitment** is the largest single positive term ($+0.389 \pm 0.270$ K in Variant A; $+0.300 \pm 0.173$ K in `A-150`; $+0.226$ to $+0.443$ K across all variants), reflecting deep-ocean heat uptake $N(t)$ roughly doubling between 2 °C and 4 °C (independently supported by approximate `thetao` ocean heat uptake ratios $N_4/N_2 = 2.13\text{–}2.63$ during years 200–250 across 4 depth-coordinate ESMs; uniform-area upper bound $1.97\text{–}2.46$).
   - **Important caveat on cross-model correlations ($n=9$):** While full-length Variant A correlates strongly with ESM $\Delta\mathrm{ZEC}_{250}$ ($r_{\rm ebm}=+0.767, p=0.0158$; $r_{\rm thm}=+0.816, p=0.0073$), **this correlation is sensitive to `NorESM2-LM`'s bound-hitting 500-yr fit and mixed fit lengths** (150 vs 500–999 yr): under uniform 150-yr CMIP6 fits (`A-150`), correlations drop to $r_{\rm ebm}=+0.415$ ($p=0.267$) and $r_{\rm thm}=+0.437$ ($p=0.240$); dropping `NorESM2-LM` from Variant A ($n=8$) likewise yields $r_{\rm ebm}=+0.449$ ($p=0.264$) and $r_{\rm thm}=+0.586$ ($p=0.127$). Under Variant B (transient TIPMIP $\lambda_0$), $r_{\rm thm}=+0.872$ ($p=0.0021$; $n=8$ excl. `NorESM2-LM`: $+0.772, p=0.025$) while $r_{\rm ebm}=+0.798$ ($n=8$: $+0.582, p=0.130$). Under common-parameter Variant C, $r_{\rm thm}=-0.048$ ($p=0.903$), showing that forcing-trajectory differences alone do not explain the inter-model spread in $\Delta T_{\rm therm}$.
   - **Secondary driver (net carbon-forcing difference, 9 ESMs):** $\Delta T_{\rm carb} = +0.191 \pm 0.159$ K in Variant A ($+0.168 \pm 0.131$ K in `A-150`), composed of **weakening fractional total CO₂ drawdown** (9-model mean $1 - C_{250}/C_0$ falls from **$19.7\%$ [$19.66\%$]** at 2 °C to **$15.0\%$ [$14.96\%$]** at 4 °C; split into **land sink saturation/reversal** $+0.156 \pm 0.154$ K and **ocean sink saturation** $+0.107 \pm 0.147$ K, notably `+0.40 K` in `GISSE2.1-G-CC2` whose AMOC collapses by $-18.0$ Sv at 4 °C), **partially offset by non-logarithmic (state-dependent) CO₂ radiative forcing** ($-0.071 \pm 0.014$ K, consistently negative across all 9 models).
   - **Residual (9 ESMs)** (state-dependent feedback, pattern effect, AMOC, internal variability): mean $-0.066 \pm 0.242$ K in Variant A ($+0.046 \pm 0.268$ K in `A-150`, $-0.091 \pm 0.298$ K in Variant C), shifting to $+0.142 \pm 0.152$ K in Variant B (when $\lambda_0$ is fitted directly to transient TIPMIP `tas`, giving stronger damping than `abrupt-4xCO2`).

---

## 2. Data Provenance, Quality Control, and Scope

All numerical inputs are compact JSON extracts in `data/` derived directly from four open public sources:

| File | Upstream Source | Version / SHA | Contents |
|---|---|---|---|
| `data/tipmip_annual_data.json` | `github.com/eikekoehn/TIPMIP_carbon_cycle` (`01_postprocessed_data/`) | `18b82693cc622227256945ec11c6e76a0fa35cc8` | 9 ESMs (`esm-piControl`, `esm-up2p0`, `esm-up2p0-gwl2p0`, `esm-up2p0-gwl4p0`): `tas`, `co2mass`, `fgco2`, `nbp`, `fco2antt`, `cLand`, `cVeg`, `cSoil`, AMOC at 26.5°N (8 models), approx. `thetao` OHC (4 depth-coord models) |
| `data/cnrm_esm2_2_jones2026_digitized.json` | Jones et al. (2026), *GMD* 19, 6941–6966, open-access high-res Figs. 3 & 4 (`gmd-19-6941-2026-f03/f04-high-res.png`) | f03 SHA-256 `4748b826...`, f04 SHA-256 `78aca54c...` | Digitized `CNRM-ESM2-2` smoothed `ramp-up`, `2 °C`, `4 °C`, `piControl` GMSAT & Fig. 4(a,b) CO₂ drawdown, plus 8-model pure PNG digitization validation (`digitize_jones2026_cnrm.py`) |
| `data/ukesm12_multigwl.json` | `github.com/laura-gibbs/UKESM_TIPMIP_analysis` (`data_global_stats/`) | `5290491afc0fbf9a24125a2cd29e09ec7a04b773` | UKESM1.2 3-member ensembles at 1.5, 2.0, 3.0, 4.0, 5.0 K (15 zero-emission runs + 3 ramps) |
| `data/cmip6_abrupt4xco2.json` | `github.com/chrisroadmap/fair-calibrate` (`data/cmip6-hbf/cmip_data/`) | `44313bdc5b3916a274797402fe8d2b16190929f4` | Annual `abrupt-4xCO2` `tas` and $N = \text{rsdt}-\text{rsut}-\text{rlut}$ anomalies for 9 CMIP6 family members |

**Ensemble coverage vs. Jones et al. (2026) Figs. 3–4:** Our 10-ESM ensemble now includes **all 9 ESMs** shown in Jones et al. (2026, *GMD* 19, 6941–6966, Figs. 3–4) — including `CNRM-ESM2-2` — plus `IPSL-CM6-ESMCO2` from `eikekoehn/TIPMIP_carbon_cycle`.

**`CNRM-ESM2-2` extraction provenance and validation (`digitize_jones2026_cnrm.py`):**
- Direct automated retrieval of Bossert (2025, `https://doi.org/10.5281/zenodo.17055322`) returned HTTP 403, and `CNRM-ESM2-2` is not published on ESGF (`tipmip-hub/tipmip-info`) or in `eikekoehn/TIPMIP_carbon_cycle` / `tipmip-hub/tipmip-gwl`. We therefore digitized `CNRM-ESM2-2` (unique legend RGB `(24, 91, 72)`, Euclidean distance $\ge 30.7$ from all other model colors) from the open-access CC-BY-4.0 lossless high-resolution PNGs of Jones et al. (2026) Fig. 3 ($2494 \times 1730$, $0.00579\ \mathrm{K\,px^{-1}}$ in panel b) and Fig. 4 ($2502 \times 1726$, $0.00187\ \mathrm{K\,px^{-1}}$ in panel c; max linear tick-calibration residual $\le 0.58$ px across all panels).
- Comparing all 8 overlapping ESMs from `tipmip_annual_data.json` against Fig. 4(c) identifies the exact smoothing filter plotted in Jones et al. (2026): **Cleveland LOWESS (`frac=0.20, it=3`)** normalized to $t=0$ of each branch (matching `CESM2`, `EC-Earth3-ESM-1`, `GISSE2.1-G-CC2`, `NorESM2-LM`, `ACCESS-ESM1-5`, and `UKESM1-2` to median $0.3\text{–}1.7$ px, i.e., $0.0006\text{–}0.0032$ K; pure PNG digitization RMS across all 8 overlapping ESMs $= 0.0125$ K).
- Aligning `CNRM-ESM2-2`'s Fig. 3(b) branches to its high-resolution Fig. 4(c) curves by least squares recovers branch years and start temperatures $b_2 = 99.4$ yr ($T_{\rm start,2} = 2.001$ °C, RMS $= 0.0067$ K) and $b_4 = 194.8$ yr ($T_{\rm start,4} = 4.125$ °C, RMS $= 0.0153$ K), from which the stitched 31-yr centered cessation baseline is reconstructed using the Fig. 3(b) ramp-up (`[b-15..b-1]`) and Fig. 4(c) branch (`[0..15]`), giving $T_{0,2} = 1.960$ °C and $T_{0,4} = 4.007$ °C ($\Delta T_0 = 2.047$ K). Blind validation of this exact `LOWESS -> stitched 31c` reconstruction across all 8 overlapping ESMs gives RMS errors of $0.015\text{–}0.036$ K per model ($0.031$ K at yr 50, $0.028$ K at yr 150, $0.032$ K at yr 250; Table 6c), corresponding to a propagated uncertainty of only $0.002\text{–}0.004$ K on the 10-model ensemble mean.

**Data QC & caveat verification (9 raw-annual ESMs):**
- **Cross-repo check (`UKESM1-2`):** Köhn `UKESM1-2` matches Gibbs `cy838` (2 °C) to $\max|\Delta T| = 0.0044$ K, ramp `cx209` to $0.0047$ K, and `cz376` (4 °C) to mean difference $0.0032$ K (single-year max $0.035$ K at year 471).
- **`co2mass` → ppm conversion:** Uses IUPAC/IPCC $1\ \mathrm{ppm} = 2.124\ \mathrm{PgC} = 7.78255 \times 10^{12}\ \mathrm{kg\ CO_2}$ ($M_{\rm CO_2}/M_{\rm C} = 44.0095/12.011$). Cross-checked against direct `co2` (`IPSL-CM6-ESMCO2`, max diff $0.60$ ppm across the 4 analyzed runs) and `co2s` (`MIROC-ES2L`, exact constant factor `1.03205`, so concentration ratio $C(t)/C_0$ agrees to $<0.01\%$).
- **Unit check & carbon-budget closure (yr 0–250, 9 ESMs):** Every unit string (`mmol/m^3 cm/s x m2` for `CESM2` `fgco2`, `gC/m^2/s x m2` for `CESM2` `nbp`, `kgC/m2/s x m2` for `GISSE2.1-G-CC2` `fgco2`/`nbp`, `kg m-2 s-1 x m2` for others) was converted explicitly using each model's calendar days/yr (`360`, `365`, or `365.25`). Final budget residuals $\Delta C_{\rm atm} + \Delta C_{\rm ocn} + \Delta C_{\rm land}$ at year 250 are $<10$ GtC (out of 136–434 GtC) in 8/9 models (Table 5). For `EC-Earth3-ESM-1` and `IPSL-CM6-ESMCO2`, `cLand` stock change replaces `cum_nbp` (resolving the coastal `sftlf` mismatch noted in Köhn's README, reducing EC-Earth3 residuals from $+52/+75$ GtC to $+0.8/+2.4$ GtC). For `ACCESS-ESM1-5`, `nbp`/`cLand` are absent on branches, so `cVeg + cSoil` is used (residuals $+10.4/+20.9$ GtC).
- **CMIP6 model-family mapping (9 ESMs):** Exact matches exist for 5 models (`ACCESS-ESM1-5`, `CESM2`, `MIROC-ES2L`, `NorESM2-LM`, `UKESM1-0-LL` as closest UKESM1-2 sibling). Closest family members are used for `EC-Earth3-ESM-1` (`EC-Earth3-Veg`), `GISSE2.1-G-CC2` (`GISS-E2-1-G`), and `IPSL-CM6-ESMCO2` (`IPSL-CM6A-LR`). `GFDL-ESM4` (CMIP6) is explicitly a surrogate for `GFDL-ESM2M` (CMIP5).

---

## 3. Multi-Model Evolution of ZEC(2 °C), ZEC(4 °C), and $\Delta\mathrm{ZEC}(t)$ (Ten Models)

For the 9 raw-annual ESMs, branches are aligned to `esm-up2p0` by `co2mass` continuity (branch offsets $b_2, b_4$ match `set_params.py` within 1–2 yr), and preindustrial mean $T_{\rm pi}$ is taken over each full `esm-piControl` (drifts $-0.039$ to $+0.026\ \mathrm{K\,century^{-1}}$). Realized cessation GWLs (31-yr centered) across all 10 ESMs span $1.68\text{–}2.09$ K (2 °C branch) and $3.79\text{–}4.10$ K (4 °C branch), so $T_{0,4} - T_{0,2} \approx 1.95\text{–}2.11$ K (including `CNRM-ESM2-2`: $1.96$ K, $4.01$ K, $\Delta T_0 = 2.05$ K).

### Table 1. Ten-model ensemble evolution (primary: 31-yr centered baseline & window; includes `CNRM-ESM2-2`†)

| Year | $n$ | $\mathrm{ZEC}_2$ [K] | $\mathrm{ZEC}_4$ [K] | $\Delta\mathrm{ZEC}$ mean ± SD [K] | Median [min, max] [K] | Pooled IV SD‡ [K] | Sign $>0$ ($p_{\rm binom}$) | $S = \Delta\mathrm{ZEC}/\Delta T_0$ [K K⁻¹] | 9-raw mean ± SD [K] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10* | 10 | $+0.077 \pm 0.016$ | $+0.134 \pm 0.044$ | $+0.057 \pm 0.053$ | $+0.069$ $[-0.05, +0.12]$ | 0.020 | 8/10 (0.1094) | $+0.028 \pm 0.026$ | $+0.055 \pm 0.056$ |
| 20 | 10 | $+0.066 \pm 0.029$ | $+0.173 \pm 0.063$ | $+0.107 \pm 0.059$ | $+0.104$ $[-0.02, +0.19]$ | 0.028 | 9/10 (0.0215) | $+0.053 \pm 0.029$ | $+0.111 \pm 0.061$ |
| 30 | 10 | $+0.046 \pm 0.059$ | $+0.190 \pm 0.084$ | $+0.144 \pm 0.056$ | $+0.159$ $[+0.04, +0.23]$ | 0.037 | **10/10 (0.0020)** | $+0.071 \pm 0.028$ | $+0.152 \pm 0.053$ |
| **50** | 10 | $+0.019 \pm 0.118$ | $+0.225 \pm 0.143$ | **$+0.206 \pm 0.087$** | $+0.209$ $[+0.06, +0.35]$ | 0.044 | **10/10 (0.0020)** | **$+0.101 \pm 0.043$** | $+0.222 \pm 0.073$ |
| **100** | 10 | $+0.011 \pm 0.141$ | $+0.310 \pm 0.219$ | **$+0.299 \pm 0.111$** | $+0.279$ $[+0.14, +0.49]$ | 0.048 | **10/10 (0.0020)** | **$+0.147 \pm 0.055$** | $+0.307 \pm 0.115$ |
| **150** | 10 | $+0.054 \pm 0.173$ | $+0.379 \pm 0.273$ | **$+0.326 \pm 0.159$** | $+0.346$ $[+0.02, +0.59]$ | 0.048 | **10/10 (0.0020)** | **$+0.160 \pm 0.079$** | $+0.360 \pm 0.124$ |
| 200 | 10 | $+0.016 \pm 0.223$ | $+0.441 \pm 0.330$ | $+0.426 \pm 0.188$ | $+0.367$ $[+0.16, +0.71]$ | 0.051 | **10/10 (0.0020)** | $+0.209 \pm 0.093$ | $+0.455 \pm 0.173$ |
| **250** | 10 | $+0.032 \pm 0.283$ | $+0.507 \pm 0.417$ | **$+0.475 \pm 0.268$** | $+0.389$ $[+0.12, +1.00]$ | 0.052 | **10/10 (0.0020)** | **$+0.234 \pm 0.131$** | $+0.514 \pm 0.252$ |
| 280 | 9 | $+0.011 \pm 0.278$ | $+0.519 \pm 0.479$ | $+0.508 \pm 0.326$ | $+0.392$ $[+0.09, +1.12]$ | 0.049 | **9/9 (0.0039)** | $+0.250 \pm 0.159$ | $+0.560 \pm 0.306$ ($n=8$) |
| 300 | 3 | $+0.086 \pm 0.281$ | $+0.697 \pm 0.569$ | $+0.611 \pm 0.294$ | $+0.778$ $[+0.27, +0.78]$ | 0.083 | 3/3 (0.2500) | $+0.305 \pm 0.147$ | $+0.611 \pm 0.294$ |
| 350 | 3 | $+0.146 \pm 0.295$ | $+0.748 \pm 0.712$ | $+0.602 \pm 0.419$ | $+0.808$ $[+0.12, +0.88]$ | 0.062 | 3/3 (0.2500) | $+0.300 \pm 0.209$ | $+0.602 \pm 0.419$ |
| 400 | 3 | $+0.103 \pm 0.321$ | $+0.796 \pm 0.665$ | $+0.693 \pm 0.362$ | $+0.855$ $[+0.28, +0.95]$ | 0.054 | 3/3 (0.2500) | $+0.345 \pm 0.180$ | $+0.693 \pm 0.362$ |
| 450 | 3 | $+0.078 \pm 0.332$ | $+0.890 \pm 0.715$ | $+0.812 \pm 0.390$ | $+0.995$ $[+0.36, +1.08]$ | 0.053 | 3/3 (0.2500) | $+0.405 \pm 0.195$ | $+0.812 \pm 0.390$ |
| 480 | 3 | $+0.089 \pm 0.312$ | $+0.874 \pm 0.674$ | $+0.785 \pm 0.367$ | $+0.993$ $[+0.36, +1.00]$ | 0.053 | 3/3 (0.2500) | $+0.391 \pm 0.183$ | $+0.785 \pm 0.367$ |

\*Year 10 uses the symmetric clipped 21-yr centered window `[0, 20]` (`half_w = min(15, 10) = 10`) for the 9 raw-annual ESMs. †`CNRM-ESM2-2` is reconstructed from Jones et al. (2026) Figs. 3(b) & 4(c) through yr 284 (matching the 300-yr models' full 31-yr window limit); at yr 280 $n=9$ includes `CNRM-ESM2-2` and excludes `GFDL-ESM2M` (2 °C ends at yr 270). ‡Pooled IV SD of the ensemble mean combines exact `esm-piControl` sliding-window SDs for the 9 raw-annual ESMs (for `NorESM2-LM`, `lag188` is used at yr 250) with the Fig. 3(b) `piControl`-LOWESS-calibrated SD for `CNRM-ESM2-2` ($\approx 0.23$ K at yr 50–250; 9-model exact pooled IV SD is $0.042, 0.046, 0.047, 0.051, 0.052, 0.049$ K at yr 50, 100, 150, 200, 250, 280). Long runs ($n=3$) are `ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, and `UKESM1-2`.

**Integer-year sign check & leave-one-out stability ($n=10$):**
- Across all integer years **23–254** ($n=10$), $\Delta\mathrm{ZEC}_m(t) > 0$ in **10/10 models** for years **23–130** and **145–254**, and in **9/10 models** for years **131–144** when `CNRM-ESM2-2` dips at or below zero ($\min = -0.022$ K at yr 137; consistent with the raw-ASCII trough around yr 128–148). For years **255–284** ($n=9$), $\Delta\mathrm{ZEC}_m(t) > 0$ in **9/9 models** every integer year; for years **285–484** ($n=3$), in **3/3 models** every integer year (`UKESM1-2` alone extends to yr 485).
- **Leave-one-out stability, distributional robustness, multi-century growth, and multi-test inference ($n=10$):** LOO mean of $\Delta\mathrm{ZEC}$: yr 50 $[+0.189, +0.222]$ K; yr 150 $[+0.297, +0.360]$ K; yr 250 $[+0.417, +0.514]$ K. Distributional summaries at year 250 confirm that the positive shift is not driven by either extreme or ensemble-membership choice: median $+0.389$ K, IQR $0.374$ K ($[+0.288, +0.663]$ K), 10% trimmed mean dropping both `CNRM-ESM2-2` and `NorESM2-LM` $+0.453 \pm 0.185$ K, non-parametric Hodges-Lehmann median $+0.465$ K (exact $95.1\%$ Walsh CI $[+0.276, +0.693]$ K), and the exact Jones et al. (2026) 9-model subset (excluding `IPSL-CM6-ESMCO2`) gives $+0.484 \pm 0.283$ K (yr 50: $+0.199 \pm 0.089$ K; yr 280, $n=8$: $+0.534 \pm 0.338$ K). Weighting shared-component modeling families equally yields consistent yr-250 means and unanimous positive signs: $+0.451 \pm 0.224$ K ($9/9 > 0$) merging `CESM2`/`NorESM2-LM` (CAM/CLM), $+0.418 \pm 0.214$ K ($8/8 > 0$) also merging `ACCESS-ESM1-5`/`UKESM1-2` (UM atmosphere), and $+0.470 \pm 0.209$ K ($6/6 > 0$, range $[+0.26, +0.72]$ K) also merging `CNRM-ESM2-2`/`EC-Earth3-ESM-1`/`IPSL-CM6-ESMCO2` (NEMO ocean). Across all 10 models, the year 50–250 linear trend is positive in **10/10 models** (mean $+0.133 \pm 0.127\ \mathrm{K\,century^{-1}}$, range $+0.005$ to $+0.384\ \mathrm{K\,century^{-1}}$; $\Delta\mathrm{ZEC}_{250}/\Delta\mathrm{ZEC}_{50} = 1.09\text{–}4.84\times$, ensemble-mean $2.31\times$), and **7/10 models** continue growing positively between years 100 and 250 ($+0.118 \pm 0.174\ \mathrm{K\,century^{-1}}$ vs. $+0.299 \pm 0.111\ \mathrm{K\,century^{-1}}$ in years 0–100; `EC-Earth3-ESM-1`, `GFDL-ESM2M`, and `CNRM-ESM2-2` flatten or oscillate slightly downward after yr 100). Fitting the continuous 10-model mean over years 20–254 yields an exponential-approach timescale $\tau = 124$ yr ($A = 0.521$ K, RMSE $0.022$ K; logarithmic fit $b = +0.153$ K, RMSE $0.023$ K), while on the 3 long runs over years 20–484 logarithmic growth ($b = +0.212$ K, RMSE $0.040$ K) outperforms single-exponential saturation ($\tau = 161$ yr, RMSE $0.046$ K), and relative spread $\mathrm{CV} = \mathrm{SD}/\mathrm{mean}$ stays near $0.37\text{–}0.49$ through year 200 before rising to $0.56$ (yr 250) and $0.64$ (yr 280). Realized warming-level differences do not confound the spread ($\mathrm{corr}(\Delta T_0, \Delta\mathrm{ZEC}_{250}) = -0.001, p = 0.999$). Exact $2^{10}$-sign-flip permutation and Wilcoxon signed-rank tests confirm $p = 0.0020$ at every sampled horizon yr 30–250 (one-sample $t$-test $p \le 3.3 \times 10^{-4}$ at yr 20–250; $p_{\rm perm} = 0.0039$ at yr 280), and the 95% $t$-CI of the ensemble mean stays strictly positive at every integer year 20–284 (lowest mean during `CNRM-ESM2-2`'s trough: $+0.300$ K at yr 130, lower 95% CI $+0.188$ K).

### Table 1b. `CNRM-ESM2-2` trajectory and baseline dependence (reconstructed from Jones et al. 2026 Figs. 3b & 4c)

| Baseline definition | yr 50 [K] | yr 100 [K] | yr 150 [K] | yr 200 [K] | yr 250 [K] | yr 280 [K] | Min in yr 20–284 [K] | Years $\le 0$ (yr 20–254) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`31c` stitched (PRIMARY)** | **$+0.055$** | **$+0.221$** | **$+0.018$** | **$+0.159$** | **$+0.123$** | **$+0.093$** | $-0.022$ (yr 137) | **131–144** ($n=14$) |
| `31b` backward (ramp `[b-31:b]`) | $+0.190$ | $+0.355$ | $+0.152$ | $+0.293$ | $+0.257$ | $+0.227$ | $+0.113$ (yr 137) | **None** |
| `20f` forward (branch `[0:20]`) | $-0.018$ | $+0.147$ | $-0.056$ | $+0.085$ | $+0.050$ | $+0.019$ | $-0.095$ (yr 137) | 20–54, 121–157 ($n=72$) |
| `f04` LOWESS $t=0$ (Fig. 4c exact) | $-0.022$ | $+0.143$ | $-0.060$ | $+0.081$ | $+0.045$ | $+0.015$ | $-0.099$ (yr 137) | 20–55, 120–158 ($n=75$) |

*Physical interpretation of `CNRM-ESM2-2`:* Its `esm-piControl` in Jones et al. (2026) Fig. 3(b) exhibits pronounced ~100–150 yr centennial oscillations (LOWESS SD $0.094$ K, range $[-0.12, +0.24]$ K — the largest of all 9 models in Fig. 3b, compared with $0.018\text{–}0.091$ K in the 8 overlapping ESMs). Scaling by the empirical 8-model ratio of exact 31-yr $\Delta\mathrm{ZEC}$ IV SD to `piControl` LOWESS SD ($2.4\text{–}2.5$ at yr 50–250) yields an implied single-pair $\Delta\mathrm{ZEC}$ internal-variability SD of $\approx 0.23$ K for `CNRM-ESM2-2`. Thus, its $\sim 0.24$ K peak-to-trough swing between year 100 ($+0.22$ K) and year 137 ($-0.02$ K) is consistent with $\sim 1\sigma$ centennial internal variability superimposed on a small positive forced commitment, reinforced by unusually weak CO₂-drawdown saturation in Fig. 4(b) (verified across the 8 overlapping ESMs to plot LOWESS total fractional change $(C(t) - C_0)/C_0$; at yr 250 `CNRM-ESM2-2` shows $18.1\%$ on the solid 2 °C curve vs. $17.1\%$ on the dashed 4 °C curve, cross-checked against Fig. 4a/3a). Without invoking any EBM parameters, the Meinshausen (2020) CO₂ forcing formula implies that non-logarithmic radiative forcing ($-0.061\ \mathrm{W\,m^{-2}}$) cancels $\sim 86\%$ of this $+0.071\ \mathrm{W\,m^{-2}}$ drawdown weakening, leaving near-zero net year-250 CO₂-drawdown forcing difference ($\Delta(\Delta F_{\rm draw}) \approx +0.011\ \mathrm{W\,m^{-2}}$, vs. $+0.155\text{ to }+0.590\ \mathrm{W\,m^{-2}}$ in 7 of the 9 raw-annual ESMs).

### Table 1c. Variance decomposition of ten-model spread and bootstrap 95% CIs (10,000 resamples)

| Year | $n$ | Mean [95% CI] [K] | Total SD [95% CI] [K] | Single-member $\mathrm{RMS}_{\rm IV}$ [K] | Forced SD $\hat{\sigma}_{\rm forced}$ [K] | Forced var. share | Raw sub-ens. $\hat{\sigma}_{\rm forced}$ [K] |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 10 | $+0.057$ $[+0.024, +0.086]$ | $0.053$ $[0.023, 0.069]$ | $0.064$ | $0.000$ | $0.0\%$ | $0.015$ |
| 20 | 10 | $+0.107$ $[+0.071, +0.140]$ | $0.059$ $[0.026, 0.081]$ | $0.090$ | $0.000$ | $0.0\%$ | $0.000$ |
| 30 | 10 | $+0.144$ $[+0.110, +0.176]$ | $0.056$ $[0.027, 0.072]$ | $0.116$ | $0.000$ | $0.0\%$ | $0.000$ |
| 50 | 10 | $+0.206$ $[+0.154, +0.255]$ | $0.087$ $[0.045, 0.113]$ | $0.139$ | $0.000$ | $0.0\%$ | $0.000$ |
| 100 | 10 | $+0.299$ $[+0.235, +0.367]$ | $0.111$ $[0.060, 0.138]$ | $0.151$ | $0.000$ | $0.0\%$ | $0.000$ |
| 150 | 10 | $+0.326$ $[+0.231, +0.416]$ | $0.159$ $[0.073, 0.214]$ | $0.151$ | $0.050$ | $9.9\%$ | $0.000$ |
| 200 | 10 | $+0.426$ $[+0.315, +0.538]$ | $0.188$ $[0.108, 0.229]$ | $0.161$ | $0.098$ | $27.2\%$ | $0.084$ |
| **250** | 10 | **$+0.475$** $[+0.326, +0.636]$ | **$0.268$** $[0.133, 0.346]$ | $0.165$ | **$0.211$** | **$62.2\%$** | $0.198$ |
| **280** | 9 | **$+0.508$** $[+0.320, +0.717]$ | **$0.326$** $[0.171, 0.420]$ | $0.148$ | **$0.290$** | **$79.4\%$** | $0.273$ |

Here $\hat{\sigma}_{\rm forced} \equiv \sqrt{\max(0, s_{\rm tot}^2 - \overline{\sigma_{\rm IV}^2})}$. Thus, while the ensemble-mean signal is statistically positive from the first decades onward, apparent cross-model spread over the first century is dominated by single-member internal variability, and genuine structural inter-model divergence dominates from year 250 onward. Inter-horizon rank stability across the 10 models independently corroborates this transition: years 30–100 show no statistically significant correlation with year-250 rankings (yr 50: $r = +0.417, p = 0.231$, Spearman $\rho = +0.515, p = 0.128$; yr 100: $r = +0.269, p = 0.452$, $\rho = +0.261, p = 0.467$), whereas the structural hierarchy locks in from year 150 onward (yr 150 vs. 250: $r = +0.712, p = 0.021$, $\rho = +0.758, p = 0.011$; yr 200 vs. 250: $r = +0.883, p = 0.0007$, $\rho = +0.855, p = 0.0016$; yr 250 vs. 280, $n=9$: $r = +0.991, \rho = +0.933$). Moreover, raw `piControl` $\mathrm{RMS}_{\rm IV}$ is a conservative upper bound on forced-state internal variability: quadratic detrending of `esm-piControl` lowers 9-model year-250 $\mathrm{RMS}_{\rm IV}$ from $0.156$ to $0.129$ K (raising forced variance share to $73.9\%$, $\hat{\sigma}_{\rm forced} = 0.217$ K), and in `UKESM1-2`'s 3-member suite empirical spread at 4 K ($0.030\text{–}0.064$ K across yr 50–250) is less than half that at 2 K ($0.114\text{–}0.150$ K; single-pair SD $0.131\text{–}0.161$ K vs. raw `piControl` $0.124\text{–}0.239$ K).

### Table 1d. Per-model evolution of $\Delta\mathrm{ZEC}_m(t)$ across all ten TIPMIP ESMs (primary `31c` windows, K)

| Model | $\Delta T_0$ [K] | yr 30 | yr 50 | yr 100 | yr 150 | yr 200 | yr 250 | yr 280 | yr 480 | OLS 50–250 [K cy⁻¹] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ACCESS-ESM1-5` | 1.99 | $+0.16$ | $+0.26$ | $+0.43$ | $+0.50$ | $+0.71$ | $+0.73$ | $+0.74$ | $+1.00$ | $+0.248$ |
| `CESM2` | 2.05 | $+0.13$ | $+0.13$ | $+0.31$ | $+0.35$ | $+0.35$ | $+0.38$ | $+0.39$ | — | $+0.108$ |
| `CNRM-ESM2-2`† | 2.05 | $+0.07$ | $+0.06$ | $+0.22$ | $+0.02$ | $+0.16$ | $+0.12$ | $+0.09$ | — | $+0.015$ |
| `EC-Earth3-ESM-1` | 2.00 | $+0.23$ | $+0.21$ | $+0.29$ | $+0.27$ | $+0.23$ | $+0.27$ | $+0.22$ | $+0.36$ | $+0.012$ |
| `GFDL-ESM2M` | 2.11 | $+0.17$ | $+0.25$ | $+0.41$ | $+0.34$ | $+0.39$ | $+0.28$ | — | — | $+0.005$ |
| `GISSE2.1-G-CC2` | 2.09 | $+0.04$ | $+0.11$ | $+0.14$ | $+0.38$ | $+0.50$ | $+0.55$ | $+0.62$ | — | $+0.244$ |
| `IPSL-CM6-ESMCO2` | 2.04 | $+0.12$ | $+0.27$ | $+0.23$ | $+0.20$ | $+0.32$ | $+0.39$ | $+0.30$ | — | $+0.068$ |
| `MIROC-ES2L` | 1.95 | $+0.16$ | $+0.21$ | $+0.20$ | $+0.23$ | $+0.33$ | $+0.32$ | $+0.32$ | — | $+0.072$ |
| `NorESM2-LM` | 2.05 | $+0.18$ | $+0.21$ | $+0.26$ | $+0.37$ | $+0.60$ | $+1.00$ | $+1.12$ | — | $+0.384$ |
| `UKESM1-2` | 2.02 | $+0.19$ | $+0.35$ | $+0.49$ | $+0.59$ | $+0.68$ | $+0.70$ | $+0.76$ | $+0.99$ | $+0.177$ |

†Reconstructed from Jones et al. (2026) Figs. 3(b) & 4(c).

**Protocol & definition sensitivity (10-model ensemble and 9-model raw-annual sub-ensemble):**

| Definition | Ensemble | Year 50 [K] | Year 150 [K] | Year 250 [K] (range; $>0$) |
|---|---|---:|---:|---|
| **`31c_eval31_nodrift` (PRIMARY)** | **$n=10$** | **$+0.206 \pm 0.087$** ($10/10$) | **$+0.326 \pm 0.159$** ($10/10$) | **$+0.475 \pm 0.268$** ($[+0.12, +1.00]$; $10/10$) |
| `31b_eval31_nodrift` (backward 31-yr) | $n=10$ | $+0.245 \pm 0.112$ ($10/10$) | $+0.365 \pm 0.155$ ($10/10$) | $+0.515 \pm 0.264$ ($[+0.25, +1.05]$; $10/10$) |
| `20f_eval21_nodrift` (forward 20-yr) | $n=10$ | $+0.140 \pm 0.082$ ($9/10$) | $+0.275 \pm 0.175$ ($9/10$) | $+0.434 \pm 0.271$ ($[+0.05, +0.92]$; $10/10$) |
| **Exact Fig. 4c LOWESS (`frac=0.20, it=3`)** | **$n=10$** | $+0.193 \pm 0.109$ ($9/10$) | $+0.325 \pm 0.191$ ($9/10$) | $+0.471 \pm 0.289$ ($[+0.05, +0.99]$; $10/10$) |
| `31c_eval31_nodrift` (PRIMARY) | $n=9$ raw | $+0.222 \pm 0.073$ | $+0.360 \pm 0.124$ | $+0.514 \pm 0.252$ ($[+0.27, +1.00]$; $9/9$) |
| `31c_eval31_piDrift` (linear piControl drift removed) | $n=9$ raw | $+0.222 \pm 0.073$ | $+0.360 \pm 0.124$ | $+0.514 \pm 0.252$ ($9/9$) |
| `31c_eval21_nodrift` | $n=9$ raw | $+0.212 \pm 0.061$ | $+0.365 \pm 0.132$ | $+0.530 \pm 0.267$ ($9/9$) |
| `31c_eval11_nodrift` | $n=9$ raw | $+0.216 \pm 0.086$ | $+0.372 \pm 0.135$ | $+0.521 \pm 0.268$ ($9/9$) |
| `31b_eval31_nodrift` | $n=9$ raw | $+0.252 \pm 0.117$ | $+0.389 \pm 0.144$ | $+0.544 \pm 0.263$ ($9/9$) |
| `20f_eval21_nodrift` (Gibbs-like) | $n=9$ raw | $+0.158 \pm 0.063$ | $+0.311 \pm 0.139$ | $+0.477 \pm 0.250$ ($9/9$) |
| `11f_eval21_nodrift` | $n=9$ raw | $+0.209 \pm 0.083$ | $+0.362 \pm 0.130$ | $+0.528 \pm 0.244$ ($9/9$) |
| `yr0_eval31_nodrift` (single-year baseline) | $n=9$ raw | $+0.247 \pm 0.208$ | $+0.384 \pm 0.189$ | $+0.539 \pm 0.217$ ($9/9$) |

Using a 20-yr forward baseline (`20f`) lowers the 10-model mean $\Delta\mathrm{ZEC}$ by $\approx 0.04\text{–}0.07$ K because the first 20 yr of the 4 °C branch warm faster than 2 °C; `piControl` linear drift subtraction changes nothing to 3 decimal places. Notice also that the **exact apple-to-apple 10-model LOWESS (`frac=0.20, it=3`)** comparison (which requires zero baseline-reconstruction approximation for `CNRM-ESM2-2`) gives a year-250 mean of $+0.471 \pm 0.289$ K (within $0.004$ K of our primary 10-model estimate $+0.475 \pm 0.268$ K).

**UKESM1.2 3-member multi-GWL internal-variability validation** (`UKESM_TIPMIP_analysis`, 20-yr forward baseline, 20-yr centered eval window):
- 1.5 K: $Z_{50} = +0.043 \pm 0.169$, $Z_{150} = +0.046 \pm 0.176$, $Z_{250} = +0.124 \pm 0.106$ K
- 2.0 K: $Z_{50} = +0.109 \pm 0.127$, $Z_{150} = +0.075 \pm 0.150$, $Z_{250} = +0.129 \pm 0.117$ K
- 3.0 K: $Z_{50} = +0.095 \pm 0.035$, $Z_{150} = +0.380 \pm 0.074$, $Z_{250} = +0.539 \pm 0.173$ K
- 4.0 K: $Z_{50} = +0.215 \pm 0.037$, $Z_{150} = +0.474 \pm 0.059$, $Z_{250} = +0.633 \pm 0.062$ K
- 5.0 K: $Z_{50} = +0.105 \pm 0.113$, $Z_{150} = +0.384 \pm 0.179$, $Z_{250} = +0.565 \pm 0.142$ K
The 3-member mean $\Delta\mathrm{ZEC}_{250}(4\mathrm{K}-2\mathrm{K}) = +0.504$ K (secant slope $+0.252\ \mathrm{K\,K^{-1}}$, vs. $+0.70$ K in single member `cy838`/`cz376` under 31c; single-pair IV SD $= 0.133$ K vs. conservative `piControl` estimate $0.239$ K, non-overlapping $0.252$ K). Piecewise slopes across warming levels are strongly non-linear ($+0.010\ \mathrm{K\,K^{-1}}$ for $1.5 \to 2.0$ K, $+0.410$ for $2.0 \to 3.0$ K, $+0.094$ for $3.0 \to 4.0$ K, and $-0.068\ \mathrm{K\,K^{-1}}$ for $4.0 \to 5.0$ K, slightly non-monotonic above 4 K), underscoring that $S_{250}$ in Table 1 is a 2–4 °C secant slope rather than a linear law valid outside that interval.

---

## 4. Two-Layer Energy-Balance Model Decomposition (Nine Models Only)

**Scope:** This section and Section 5 cover **the 9 ESMs with full public carbon-cycle and physical diagnostics only** (excluding `CNRM-ESM2-2`, which lacks public carbon-flux, carbon-stock, `thetao`, AMOC, and CMIP6 `abrupt-4xCO2` calibration data).

We integrate the standard two-layer EBM (Held et al. / Geoffroy et al. / Armour 2024):
$$C_{\rm ml}\frac{dT}{dt} = F(t) + \lambda_0 T - \varepsilon\gamma(T - T_d), \qquad C_d\frac{dT_d}{dt} = \gamma(T - T_d), \qquad N = F + \lambda_0 T - (\varepsilon - 1)\gamma(T - T_d),$$
using an **exact augmented $4\times 4$ matrix exponential** for piecewise-linear forcing (`scipy.linalg.expm`). Pure-$\mathrm{CO}_2$ forcing uses the exact **Meinshausen et al. (2020)** Table 3 expression (verified line-by-line against `fair==2.2.5` `fair/forcing/ghg.py`: $a_1=-2.4785\times 10^{-7}$, $b_1=7.5906\times 10^{-4}$, $c_1=-2.1492\times 10^{-3}\sqrt{N_{\rm pi}}$, $d_1=5.2488$, $N_{\rm pi}=270$ ppb), tested against **Etminan et al. (2016)** and pure logarithmic forcing.

Because the EBM is strictly linear in $F(t)$, we decompose $\mathrm{ZEC}_{\rm EBM}(t \mid b) = \mathrm{ZEC}_{\rm therm}(t \mid b) + \mathrm{ZEC}_{\rm carb}(t \mid b)$ exactly (holding $F$ constant at $F_0 = F(t_{0,b})$ after cessation for the thermal term, and imposing $F_{\rm draw} = F - F_{\rm const}$ for the carbon term; max linearity error across all 9 models $= 7.99\times 10^{-15}$ K). Further, writing $C_4^{\rm sf}(t) = C_{4,0} \cdot [C_2(t)/C_{2,0}]$ splits $\Delta\mathrm{ZEC}_{\rm carb}$ identically into:
- $\Delta\mathrm{ZEC}_{\rm nonlog}$: state-dependent (non-logarithmic) CO₂ forcing difference evaluated at *identical* fractional drawdown, and
- $\Delta\mathrm{ZEC}_{\rm sinksat}$: difference caused purely by weaker fractional drawdown $C_4/C_{4,0} \ne C_2/C_{2,0}$ (evaluated at $C_{4,0}$), further partitioned via the carbon budget into $\Delta\mathrm{ZEC}_{\rm land}$ and $\Delta\mathrm{ZEC}_{\rm ocn}$.

### Table 2. Multi-model mean decomposition of $\Delta\mathrm{ZEC}$ across EBM & forcing variants (9 models only, K)

| Variant | Year | ESM (9-mod) | EBM | $\Delta T_{\rm therm}$ | $\Delta T_{\rm carb}$ | [non-log, land, ocn] | Residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A: CMIP6 fits, Meinshausen 2020** | 50 | $+0.222 \pm 0.073$ | $+0.219 \pm 0.077$ | $+0.091 \pm 0.059$ | $+0.128 \pm 0.047$ | $[-0.025, +0.108, +0.045]$ | $+0.003 \pm 0.110$ |
| **A: CMIP6 fits, Meinshausen 2020** | 150 | $+0.360 \pm 0.124$ | $+0.446 \pm 0.222$ | $+0.262 \pm 0.169$ | $+0.184 \pm 0.103$ | $[-0.052, +0.152, +0.084]$ | $-0.086 \pm 0.217$ |
| **A: CMIP6 fits, Meinshausen 2020** | **250** | **$+0.514 \pm 0.252$** | **$+0.580 \pm 0.374$** | **$+0.389 \pm 0.270$** | **$+0.191 \pm 0.159$** | **$[-0.071, +0.156, +0.107]$** | **$-0.066 \pm 0.242$** |
| A-etm: Etminan 2016 RF | 250 | $+0.514 \pm 0.252$ | $+0.588 \pm 0.377$ | $+0.390 \pm 0.272$ | $+0.198 \pm 0.161$ | $[-0.067, +0.157, +0.107]$ | $-0.074 \pm 0.245$ |
| A-log: Pure log model $F_{2\times}$ | 250 | $+0.514 \pm 0.252$ | $+0.495 \pm 0.267$ | $+0.285 \pm 0.199$ | $+0.210 \pm 0.125$ | $[0.000, +0.125, +0.086]$ | $+0.019 \pm 0.190$ |
| **A-150: Uniform 150-yr CMIP6 fits** | 250 | $+0.514 \pm 0.252$ | $+0.468 \pm 0.243$ | $+0.300 \pm 0.173$ | $+0.168 \pm 0.131$ | $[-0.066, +0.137, +0.098]$ | $+0.046 \pm 0.268$ |
| A-nrfix: NorESM fixed $C_{\rm ml}=8,\varepsilon=1.2$* | 250 | $+0.514 \pm 0.252$ | $+0.615 \pm 0.461$ | $+0.407 \pm 0.313$ | $+0.208 \pm 0.193$ | $[-0.075, +0.170, +0.113]$ | $-0.100 \pm 0.306$ |
| B: TIPMIP-calibrated $\lambda_0$ | 250 | $+0.514 \pm 0.252$ | $+0.373 \pm 0.204$ | $+0.226 \pm 0.133$ | $+0.147 \pm 0.122$ | $[-0.057, +0.116, +0.088]$ | $+0.142 \pm 0.152$ |
| C: Common mean CMIP6 EBM | 250 | $+0.514 \pm 0.252$ | $+0.605 \pm 0.237$ | $+0.396 \pm 0.089$ | $+0.209 \pm 0.170$ | $[-0.071, +0.145, +0.135]$ | $-0.091 \pm 0.298$ |
| D: Common UKESM1.0-LL (log $F_{2\times}=3.7$) | 250 | $+0.514 \pm 0.252$ | $+0.773 \pm 0.271$ | $+0.443 \pm 0.083$ | $+0.330 \pm 0.217$ | $[0.000, +0.174, +0.155]$ | $-0.258 \pm 0.322$ |

*\*Disclosed bound hit:* in `A-nrfix`, `NorESM2-LM` hits the lower forcing bound $F_{4\times}=4.5\ \mathrm{W\,m^{-2}}$ ($F_{2\times}=2.25$, ECS $=4.88$ K), which is unphysically low; `A-150` uses the uniform 150-yr Geoffroy (2013) window across all 9 models (where `NorESM2-LM` gives $\lambda=-1.430$, $F_{2\times}=4.66$, ECS $=3.26$ K — still sensitive to its strong curvature).

*Structural interpretation:* Note the sign shift of the residual between Variant A ($-0.066$ K) and Variant B ($+0.142$ K). Variant B fits $\lambda_0$ directly to the transient TIPMIP ramp+branches, yielding systematically stronger damping ($\lambda_{\rm TIPMIP}$ is $0.14\text{–}0.55\ \mathrm{W\,m^{-2}\,K^{-1}}$ more negative than CMIP6 `abrupt-4xCO2` $\lambda_0$, reflecting the stronger transient pattern effect and/or forcing-definition difference). Regardless of parameterization, across the 9 modeled ESMs **$\Delta T_{\rm therm}$ is the largest single positive term at year 250 across all variants ($+0.23$ to $+0.44$ K)** — and remains strictly larger than $\Delta T_{\rm carb}$ under every single leave-one-out exclusion (Variant A LOO $\Delta T_{\rm therm} \in [+0.320, +0.432]$ K vs. $\Delta T_{\rm carb} \in [+0.160, +0.229]$ K; `A-150` LOO $[+0.263, +0.332]$ vs. $[+0.153, +0.203]$ K), when simultaneously excluding `NorESM2-LM` and the CMIP5 surrogate `GFDL-ESM2M` ($n=7$: `A-150` $+0.304$ vs. $+0.144$ K, residual $+0.031$ K), and on the 5 exact/sibling CMIP6 matches alone ($n=5$: `A-150` $+0.394$ vs. $+0.191$ K, residual $+0.044$ K) — while **$\Delta T_{\rm nonlog}$ is consistently negative ($-0.057$ to $-0.075$ K)** because Meinshausen/Etminan radiative sensitivity $dF/d\ln C$ rises by $\sim 8\text{–}10\%$ from $C_{2,0}$ to $C_{4,0}$, making drawdown slightly more cooling at 4 °C. Across the 3 long runs extending to year 480 (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`), Variant A $\Delta T_{\rm therm}$ rises to $+0.451 \pm 0.394$ K (vs. $\Delta T_{\rm carb} = +0.134 \pm 0.213$ K), while the constant-$\lambda_0$ residual grows from $+0.081$ K (yr 300) to $+0.199 \pm 0.382$ K (yr 480; led by `UKESM1-2` $+0.539$ K and `EC-Earth3-ESM-1` $+0.274$ K), highlighting the growing role of multi-century feedback/pattern-effect changes and deep-ocean heat-capacity calibration beyond year 250. Mechanistically, under uniform 150-yr fits (`A-150`, avoiding `NorESM2-LM`'s bound-hitting 500-yr $\tau_{\rm slow} = 1144$ yr), the two-layer EBM eigenmodes have $\tau_{\rm fast} = 3.9 \pm 1.3$ yr and slow deep-ocean equilibration $\tau_{\rm slow} = 248 \pm 91$ yr ($165\text{–}392$ yr across 8 models; $89$ yr in shallow `EC-Earth3-Veg`), so only $48\text{–}82\%$ of the asymptotic constant-forcing thermal commitment difference $\Delta T_{\rm therm}(\infty)$ is realized by year 250 across those 8 models (ratio of 9-model means $+0.300 / +0.487\ \mathrm{K} = 61.6\%$; rising by year 480 to $83.0\%$ in `ACCESS-ESM1-5` and $94.6\%$ in `UKESM1-2`).

### Table 3. Per-model year-250 decomposition (Variant A, 9 models) and CMIP6 EBM parameters (plus `CNRM-ESM2-2` ESM row)

| Model | $\lambda_0$ | $\gamma$ | $C_{\rm ml}$ | $C_d$ | $\varepsilon$ | $F_{2\times}$ | $\mathrm{ZEC}_2$ | $\mathrm{ZEC}_4$ | $\Delta\mathrm{ZEC}$ | EBM | $\Delta T_{\rm thm}$ | $\Delta T_{\rm crb}$ | [nl, land, ocn] | Resid | IV SD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ACCESS-ESM1-5` | $-0.771$ | 0.698 | 7.79 | 84.5 | 1.349 | 3.27 | $+0.33$ | $+1.07$ | $+0.73$ | $+0.89$ | $+0.60$ | $+0.29$ | $[-0.07,+0.22,+0.14]$ | $-0.16$ | 0.07 |
| `CESM2` | $-0.603$ | 0.640 | 8.77 | 99.8 | 1.084 | 3.46 | $+0.42$ | $+0.81$ | $+0.38$ | $+0.78$ | $+0.52$ | $+0.26$ | $[-0.07,+0.20,+0.13]$ | $-0.40$ | 0.12 |
| `EC-Earth3-ESM-1` | $-0.850$ | 0.715 | 5.58 | 34.3 | 0.942 | 3.53 | $-0.16$ | $+0.11$ | $+0.27$ | $+0.23$ | $+0.05$ | $+0.18$ | $[-0.08,+0.33,-0.06]$ | $+0.04$ | 0.30 |
| `GFDL-ESM2M`* | $-1.242$ | 0.684 | 6.23 | 113.3 | 0.875 | 3.28 | $+0.35$ | $+0.63$ | $+0.28$ | $+0.52$ | $+0.27$ | $+0.25$ | $[-0.08,+0.23,+0.10]$ | $-0.24$ | 0.15 |
| `GISSE2.1-G-CC2` | $-1.366$ | 0.835 | 5.22 | 158.1 | 0.821 | 3.57 | $-0.07$ | $+0.47$ | $+0.55$ | $+0.43$ | $+0.19$ | $+0.24$ | $[-0.06,-0.10,+0.40]$ | $+0.11$ | 0.04 |
| `IPSL-CM6-ESMCO2` | $-0.660$ | 0.415 | 8.62 | 81.2 | 1.085 | 3.25 | $-0.36$ | $+0.03$ | $+0.39$ | $+0.27$ | $+0.38$ | $-0.11$ | $[-0.07,+0.02,-0.06]$ | $+0.13$ | 0.15 |
| `MIROC-ES2L` | $-1.382$ | 0.735 | 8.50 | 168.8 | 0.738 | 3.52 | $-0.37$ | $-0.04$ | $+0.32$ | $+0.34$ | $+0.18$ | $+0.16$ | $[-0.06,+0.04,+0.19]$ | $-0.01$ | 0.05 |
| `NorESM2-LM`† | $-0.425$ | 0.712 | 4.00 | 172.6 | 2.200 | 2.95 | $-0.01$ | $+0.99$ | $+1.00$ | $+1.38$ | $+0.94$ | $+0.44$ | $[-0.09,+0.37,+0.16]$ | $-0.38$ | 0.04‡ |
| `UKESM1-2` | $-0.672$ | 0.653 | 6.80 | 63.4 | 0.834 | 3.39 | $+0.14$ | $+0.84$ | $+0.70$ | $+0.39$ | $+0.38$ | $+0.02$ | $[-0.05,+0.10,-0.04]$ | $+0.31$ | 0.24 |
| `CNRM-ESM2-2`§ | — | — | — | — | — | — | $+0.04$ | $+0.17$ | $+0.12$ | — | — | — | — | — | ~0.23§ |

\*`GFDL-ESM4` CMIP6 surrogate. †Hits optimization bounds $C_{\rm ml}=4.0, \varepsilon=2.2$ due to strong fast/slow pattern effect in 500-yr `abrupt-4xCO2`; see Variant `A-nrfix` sensitivity above. ‡`lag188` estimate from 250-yr `esm-piControl`. §`CNRM-ESM2-2` ESM ZEC values are reconstructed from Jones et al. (2026) Figs. 3(b) & 4(c), and IV SD is calibrated from Fig. 3(b) `piControl` LOWESS SD ($0.094$ K); EBM attribution is not extended to `CNRM-ESM2-2` and covers the 9 models above only.

---

## 5. Independent Ocean Heat Uptake, Carbon Budget, AMOC, and Williams (2025) Diagnostics (Nine Models Only)

### Table 4. Approximate `thetao` ocean heat uptake $N(t)$ vs. EBM Variant A (4 depth-coordinate ESMs, W m⁻², `piControl`-drift-corrected)

Because 3D `areacello(z)` is not archived in the postprocessed repo, global OHC is computed with an approximate ocean-basin hypsometry factor (uniform-area upper bound in brackets).

| Model | 2 °C $N_{0\text{–}30}$ | 2 °C $N_{200\text{–}250}$ | 4 °C $N_{0\text{–}30}$ | 4 °C $N_{200\text{–}250}$ | $N_4 / N_2$ (yr 200–250) | EBM $N_4 / N_2$ |
|---|---:|---:|---:|---:|---:|---:|
| `CESM2`* | 0.94 [0.98] | 0.39 [0.43] (EBM 0.38) | 1.70 [1.80] | 0.99 [1.06] (EBM 0.75) | **2.50** [2.46] | 1.97 |
| `EC-Earth3-ESM-1` | 0.67 [0.77] | 0.20 [0.28] (EBM $-0.08$) | 1.16 [1.34] | 0.52 [0.67] (EBM $-0.08$) | **2.63** [2.37] | 1.10† |
| `GFDL-ESM2M` | 1.17 [1.39] | 0.43 [0.52] (EBM 0.26) | 1.71 [2.01] | 0.92 [1.14] (EBM 0.58) | **2.13** [2.22] | 2.20 |
| `IPSL-CM6-ESMCO2` | 0.64 [0.82] | 0.25 [0.39] (EBM 0.22) | 1.08 [1.32] | 0.55 [0.76] (EBM 0.41) | **2.21** [1.97] | 1.85 |

*`CESM2` `piControl` `thetao` drift is $+0.09\ \mathrm{W\,m^{-2}}$ (largest of the 4 models; already subtracted). †`EC-Earth3-Veg` 150-yr `abrupt-4xCO2` fit yielded an overly shallow $C_d = 34.3\ \mathrm{W\,yr\,m^{-2}\,K^{-1}}$; the real `EC-Earth3-ESM-1` deep ocean keeps absorbing heat with $N_4/N_2 = 2.63$ (hypsometric) / $2.37$ (uniform) at years 200–250.

### Table 5. Carbon budget (yr 0–250, GtC), fractional drawdown, and AMOC at 26.5°N (Sv; 9 models only)

| Model | $f_{\rm draw}$ (2 °C, 4 °C) | 2 °C ($\Delta A, \Delta O, \Delta L$, res) | 4 °C ($\Delta A, \Delta O, \Delta L$, res) | Land src | AMOC $\Delta$ (2 °C, 4 °C, diff) |
|---|---:|---:|---:|---|---:|
| `ACCESS-ESM1-5` | 17.5%, 11.1% | $(-216.6,+217.0,+10.1,+10.4)$ | $(-216.2,+302.7,-65.6,+20.9)$ | `cVeg+cSoil` | $(-1.0,-2.3,-1.4)$ |
| `CESM2` | 18.3%, 13.9% | $(-208.4,+148.2,+54.8,-5.3)$ | $(-235.5,+188.0,+38.0,-9.6)$ | `cum_nbp` | $(-2.8,-9.0,-6.2)$ |
| `EC-Earth3-ESM-1` | 21.8%, 18.5% | $(-247.2,+175.9,+72.1,+0.8)$ | $(-312.6,+277.4,+37.5,+2.4)$ | `cLand_stock` | $(-2.9,-5.5,-2.6)$ |
| `GFDL-ESM2M` | 23.4%, 16.6% | $(-335.2,+325.1,+5.9,-4.3)$ | $(-434.3,+552.0,-121.2,-3.5)$ | `cum_nbp` | $(-0.1,-3.8,-3.7)$ |
| `GISSE2.1-G-CC2` | 17.1%, 9.9% | $(-214.6,+254.0,-36.7,+2.7)$ | $(-240.0,+241.5,-1.1,+0.4)$ | `cum_nbp` | $(-1.8,-18.0,-16.2)$ |
| `IPSL-CM6-ESMCO2` | 18.6%, 19.4% | $(-192.1,+162.8,+22.6,-6.6)$ | $(-299.4,+258.0,+33.6,-7.8)$ | `cLand_stock` | $(-0.9,-0.4,+0.5)$ |
| `MIROC-ES2L` | 20.6%, 15.7% | $(-290.5,+296.0,+1.3,+6.8)$ | $(-392.5,+409.2,-9.5,+7.2)$ | `cum_nbp` | n/a |
| `NorESM2-LM` | 25.4%, 16.0% | $(-373.0,+287.0,+81.0,-5.0)$ | $(-397.5,+416.2,-27.7,-9.0)$ | `cum_nbp` | $(-3.1,-8.8,-5.8)$ |
| `UKESM1-2` | 14.1%, 13.5% | $(-135.6,+117.2,+19.3,+1.0)$ | $(-185.9,+173.9,+12.3,+0.4)$ | `cum_nbp` | $(-2.2,-4.9,-2.7)$ |

*(Figure-derived note for `CNRM-ESM2-2`, not included in Table 5 means: Jones et al. 2026 Fig. 4b gives year-250 fractional CO₂ drawdown $f_{\rm draw} = 18.1\%$ at 2 °C and $17.1\%$ at 4 °C, converging near $19.2\%$ by year 300; flux partitioning is not available.)*

**Key highlights (9 models):** Three models undergo large land-carbon sink reversals between 2 °C and 4 °C (`GFDL-ESM2M`: $+5.9 \to -121.2$ GtC; `NorESM2-LM`: $+81.0 \to -27.7$ GtC; `ACCESS-ESM1-5`: $+10.1 \to -65.6$ GtC; note in `ACCESS-ESM1-5`, the residual difference $+20.9 - 10.4 = +10.5$ GtC adds $\approx +0.046$ K into `d_ocn_sat = +0.14 K`, versus $\le 0.028$ K in all other 8 models). `GISSE2.1-G-CC2` is the *only* model whose absolute ocean CO₂ uptake falls at 4 °C ($+254.0 \to +241.5$ GtC), coinciding with an $-18.0$ Sv AMOC collapse ($23.4 \to 5.4$ Sv). Across the 8 models with AMOC output, however, `ddAMOC_250` shows no linear correlation with global $\Delta\mathrm{ZEC}_{250}$ ($r = -0.105, p = 0.805$) or Variant-A residual ($r = +0.030, p = 0.943$).

**Cross-model correlation sensitivity at year 250 (9 models, explicitly qualifying `NorESM2-LM` and fit-window leverage):**
- Variant A full-length ($n=9$): $r_{\rm ebm}=+0.767$ ($p=0.0158$), $r_{\rm thm}=+0.816$ ($p=0.0073$), CMIP6 ECS $r=+0.607$ ($p=0.083$), $\Delta T_{\rm carb}$ $r=+0.417$ ($p=0.264$).
- Variant A full-length, **excluding `NorESM2-LM` ($n=8$)**: $r_{\rm ebm}=+0.449$ ($p=0.264$), $r_{\rm thm}=+0.586$ ($p=0.127$).
- **Uniform 150-yr CMIP6 fits (`A-150`, $n=9$)**: $r_{\rm ebm}=+0.415$ ($p=0.267$), $r_{\rm thm}=+0.437$ ($p=0.240$).
- Variant B (transient TIPMIP $\lambda_0$): $r_{\rm ebm}=+0.798$ ($p=0.0099$; $n=8$ excl. `NorESM2-LM`: $+0.582, p=0.130$), $r_{\rm thm}=+0.872$ ($p=0.0021$; $n=8$: $+0.772, p=0.025$).
- Variant C (common mean EBM, $n=9$): $r_{\rm ebm}=+0.257$ ($p=0.505$), $r_{\rm thm}=-0.048$ ($p=0.903$).

Thus, while **ensemble-mean dominance of $\Delta T_{\rm therm}$ is robust across all variants for the 9 modeled ESMs**, attributing 67% of the *inter-model variance* to Variant-A $\Delta T_{\rm therm}$ is fragile and depends heavily on `NorESM2-LM`'s 500-yr fit.

**Comparison with Williams et al. (2025) normalized framework (9 models)** (`bg-22-7167-2025`, ZECMIP 1000 PgC yr-50: `ZEC_50 = -0.11 ± 0.19 K`, range $[-0.30, +0.28]$ K, geometric ZEC $0.93 \pm 0.11$; note that below we combine EBM Variant A `N` with ESM `T` in `R/F` and `1/λ_eff`, so `1/λ_eff` is an effective diagnostic ratio rather than direct ESM TOA feedback):
- TIPMIP yr 50 (2 °C): geomZEC $= 1.006 \pm 0.061$ = thm ($1.139 \pm 0.060$) $\times$ rad ($1.037 \pm 0.012$) $\times$ carb ($0.852 \pm 0.043$).
- TIPMIP yr 50 (4 °C): geomZEC $= 1.059 \pm 0.040$ = thm ($1.102 \pm 0.040$) $\times$ rad ($1.021 \pm 0.008$) $\times$ carb ($0.941 \pm 0.025$).
- TIPMIP yr 250 (2 °C): geomZEC $= 1.023 \pm 0.158$ (excess CO₂ fraction falls to $0.646 \pm 0.043$, i.e., **$-35.4\%$** removed).
- TIPMIP yr 250 (4 °C): geomZEC $= 1.139 \pm 0.109$ (excess CO₂ fraction falls to $0.804 \pm 0.055$, i.e., only **$-19.6\%$** removed).

---

## 6. Convergence Tests and Figure-Reconstruction Validation

### Table 6a. Two-layer EBM time-step convergence (reference: exact matrix exponential at $\Delta t = 0.05$ yr)

| Scheme | $\Delta t$ [yr] | $\max\lvert T - T_{\rm ref}\rvert$ [K] | $\max\lvert \Delta\mathrm{ZEC}_{250} - \mathrm{ref}\rvert$ [K] |
|---|---:|---:|---:|
| Forward Euler | 1.0000 | $1.123 \times 10^{-2}$ | $1.518 \times 10^{-3}$ |
| Forward Euler | 0.5000 | $5.013 \times 10^{-3}$ | $7.494 \times 10^{-4}$ |
| Forward Euler | 0.2500 | $2.408 \times 10^{-3}$ | $3.725 \times 10^{-4}$ |
| Forward Euler | 0.1250 | $1.181 \times 10^{-3}$ | $1.857 \times 10^{-4}$ |
| Forward Euler | 0.0625 | $5.852 \times 10^{-4}$ | $9.273 \times 10^{-5}$ |
| RK4 | 1.0000 | $2.596 \times 10^{-5}$ | $8.537 \times 10^{-7}$ |
| RK4 | 0.5000 | $1.314 \times 10^{-6}$ | $4.320 \times 10^{-8}$ |
| RK4 | 0.2500 | $7.397 \times 10^{-8}$ | $2.431 \times 10^{-9}$ |
| RK4 | 0.1250 | $4.388 \times 10^{-9}$ | $1.440 \times 10^{-10}$ |
| RK4 | 0.0625 | $2.672 \times 10^{-10}$ | $8.576 \times 10^{-12}$ |
| **Exact matrix exp (used)** | **1.0000** | **$5.373 \times 10^{-13}$** | **$2.194 \times 10^{-13}$** |
| Exact matrix exp | 0.1250 | $4.894 \times 10^{-13}$ | $1.994 \times 10^{-13}$ |

### Table 6b. CMIP6 `abrupt-4xCO2` fit-window convergence (long runs)

| Model | $n = 150$ yr | $n = 300$ yr | $n = 500$ yr | Full ($900/999$ yr) |
|---|---|---|---|---|
| `CESM2` | $\lambda=-0.686$, $C_d=72.9$, ECS $=6.00$ K | $\lambda=-0.680$, $C_d=80.4$, ECS $=5.77$ K | $\lambda=-0.662$, $C_d=87.5$, ECS $=5.58$ K | $\lambda=-0.603$, $C_d=99.8$, ECS $=5.74$ K |
| `IPSL-CM6A-LR` | $\lambda=-0.755$, $C_d=52.4$, ECS $=4.43$ K | $\lambda=-0.700$, $C_d=69.2$, ECS $=4.72$ K | $\lambda=-0.675$, $C_d=76.4$, ECS $=4.88$ K | $\lambda=-0.660$, $C_d=81.2$, ECS $=4.92$ K |
| `NorESM2-LM` | $\lambda=-1.430$, $C_d=140.6$, ECS $=3.26$ K | $\lambda=-0.628$, $C_d=164.3$, ECS $=5.35$ K | $\lambda=-0.425$, $C_d=172.6$, ECS $=6.96$ K | — |

### Table 6c. Blind 8-model validation of `LOWESS(frac=0.20, it=3) -> stitched 31c` reconstruction and pure PNG digitization

| Horizon [yr] | $n$ | Bias (rec − exact) [K] | RMS [K] | Max $\lvert\text{err}\rvert$ [K] | Propagated 10-model mean error [K] |
|---:|---:|---:|---:|---:|---:|
| 10 | 8 | $-0.0107$ | $0.0240$ | $0.0372$ | $0.0024$ |
| 20 | 8 | $-0.0199$ | $0.0365$ | $0.0607$ | $0.0036$ |
| 30 | 8 | $-0.0101$ | $0.0265$ | $0.0597$ | $0.0026$ |
| 50 | 8 | $-0.0194$ | $0.0310$ | $0.0743$ | $0.0031$ |
| 100 | 8 | $-0.0039$ | $0.0316$ | $0.0702$ | $0.0032$ |
| 150 | 8 | $-0.0022$ | $0.0276$ | $0.0604$ | $0.0028$ |
| 200 | 8 | $-0.0142$ | $0.0221$ | $0.0477$ | $0.0022$ |
| 250 | 8 | $-0.0066$ | $0.0321$ | $0.0641$ | $0.0032$ |
| 280 | 7 | $-0.0013$ | $0.0151$ | $0.0314$ | $0.0015$ |

Pure PNG pixel-digitization error of $\Delta\mathrm{ZEC}$ across all 8 overlapping ESMs in Fig. 4(c) relative to exact `LOWESS(frac=0.20, it=3)` is **RMS $= 0.0125$ K** (max $0.0332$ K over 40 sampled points at yr 50–250; $0.0018\text{–}0.0062$ K on `MIROC-ES2L`, `GISSE2.1-G-CC2`, `CESM2`, `EC-Earth3-ESM-1`). For `31b` and `20f`, 8-model `LOWESS`-reconstruction RMS at yr (50, 150, 250) is $(0.025, 0.017, 0.020)$ K and $(0.050, 0.055, 0.030)$ K respectively.

**Four additional independent cross-checks of the `CNRM-ESM2-2` figure reconstruction:**
1. **Full end-to-end PNG-only validation (6 exact-300/500-yr overlapping ESMs):** Extracting Fig. 3(b) branch endpoints, ramp-up, vertical alignment, and Fig. 4(c) curves purely from pixels (`f03.png + f04.png` only) and comparing reconstructed `31c` $\Delta\mathrm{ZEC}$ directly against ground-truth raw annual NetCDF `31c` yields bias $+0.003, +0.008, +0.013, -0.009, +0.004$ K and total RMS **$0.044, 0.043, 0.050, 0.032, 0.049$ K** at yr 50, 100, 150, 200, 250 (propagated 10-model mean uncertainty $\le 0.005$ K).
2. **Tikhonov linear-operator deconvolution & exact `LOWESS/31c` transfer function:** Validated blindly across the 7 overlapping 300-yr ESMs with $0.003$ K synthetic pixel noise, deconvolution ($\alpha \in \{5, 20\}$) lowers `LOWESS -> 31c` evaluation RMS by $\sim 19\%$ ($0.0161 \to 0.0130$ K at $\alpha = 5$; $0.0157 \to 0.0129$ K at $\alpha = 20$). Applied to `CNRM-ESM2-2`, it leaves yr 50–250 values within $0.003$ K of our primary reconstruction ($+0.056\text{–}0.057, +0.224, +0.021\text{–}0.022, +0.161, +0.125$ K) while sharpening its mid-century trough from yr 131–144 to **yr 128–146** (min $-0.031$ K). Analytically, the exact ratio of `LOWESS(frac=0.20, n=300)` gain to 31-yr boxcar gain is $0.833$ at period $P = 80$ yr ($0.886$ at $100$ yr) vs. $0.975$ at $P = 200$ yr, quantitatively explaining why `CNRM-ESM2-2`'s sharp $\sim 80$-yr oscillation between yr 97 and yr 137 is attenuated by $\sim 17\%$ relative to raw `31c` (mapping $+0.221$ K at yr 100 to $\sim +0.25$ K and widening yr 131–144 to $\sim 128\text{–}148$) while multi-century levels at yr 200–250 agree within $0.001\text{–}0.003$ K.
3. **Independent Fig. 3(b)-only cross-check & integer branch-year sensitivity:** Computing `CNRM-ESM2-2`'s `31c` $\Delta\mathrm{ZEC}$ solely from Fig. 3(b) agrees with the primary Fig. 4(c)-aligned series to **RMS $= 0.0131$ K** across yr 50–280 at $(b_2, b_4) = (99.4, 194.8)$ yr (yr 250 $+0.129$ K) and **RMS $= 0.0190$ K** using Fig. 3(b) branch endpoints alone (`end - 299`: $b_2 = 98.2, b_4 = 193.3$ yr; yr 250 $+0.139$ K). Evaluating exact integer branch-year combinations $(99, 195)$, $(100, 195)$, and $(99, 194)$ shifts `CNRM-ESM2-2` across yr 50–250 by at most $\pm 0.006$ K (yr 250: $+0.117, +0.126, +0.129$ K; negative window $130\text{–}145$, $133\text{–}143$, $135\text{–}142$; $\le 0.0006$ K on the 10-model mean), and a common $\pm 1$ yr timing shift cancels to $\pm 0.003$ K.
4. **Digitization hyperparameter stability & Monte Carlo propagation:** Varying `perp_thresh` ($7, 9, 11$), `alpha_min` ($0.35, 0.40, 0.45$), and `PCHIP` vs. linear interpolation changes `CNRM-ESM2-2` at yr 50–250 by $\le 0.0010$ K. Propagating the conservative end-to-end 6-model PNG RMS ($\sigma_{\rm e2e} = 0.044, 0.043, 0.050, 0.032, 0.049$ K at yr 50, 100, 150, 200, 250) via 50,000 Monte Carlo draws perturbs the 10-model year-250 mean by only $\pm 0.0049$ K, SD by $\pm 0.0071$ K, and median by $\pm 0.0000$ K, while $10/10 > 0$ holds with probability $99.4\%$ at yr 250 ($100.0\%$ at yr 100 and 200; $89.7\%$ at yr 50; $64.0\%$ at yr 150 near the end of `CNRM-ESM2-2`'s mid-century trough).

---

## 7. Reproduction Commands

```bash
# Primary analysis (reads data/*.json, writes analysis_outputs.json in ~20 s on 1 CPU core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 analyze_tipmip_zec.py

# Optional regeneration of data/cnrm_esm2_2_jones2026_digitized.json from open-access GMD Figs. 3-4:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 digitize_jones2026_cnrm.py
```

Uses only `numpy`, `scipy`, `Pillow` (for optional PNG regeneration), and the compact JSON datasets in `data/`.
