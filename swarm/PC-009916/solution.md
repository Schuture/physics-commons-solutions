# PC-009916: Dependence of Zero-Emissions Temperature Commitment on Prior Warming Across TIPMIP Phase 1 Earth System Models

## 1. Executive Summary & Exact Narrowed Claim

We quantify the multi-model evolution and spread of the zero-emissions commitment difference
$$\Delta\mathrm{ZEC}_m(t) \equiv \mathrm{ZEC}_m(t \mid 4\,^\circ\mathrm{C}) - \mathrm{ZEC}_m(t \mid 2\,^\circ\mathrm{C})$$
and its warming-level-normalized slope $S_m(t) \equiv \Delta\mathrm{ZEC}_m(t) / (T_{0,m,4} - T_{0,m,2})$ across TIPMIP Phase 1 coupled Earth System Models (`esm-piControl`, `esm-up2p0`, `esm-up2p0-gwl2p0`, `esm-up2p0-gwl4p0`). Because direct requests from our network to Bossert (2025, `doi:10.5281/zenodo.17055322`, hosting `GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv`) return an IP-level `HTTP 403 Forbidden` anti-bot verification gate (which we do not bypass) and no other public repository hosts annual `CNRM-ESM2-2` TIPMIP outputs, we **narrow and strictly separate our quantitative claims into three reproducible evidentiary tiers** (primary definition for raw annual data: 31-yr centered cessation baseline across stitched ramp-up + zero-emission run, 31-yr centered evaluation window for $t \ge 20$ yr and symmetric clipped 21-yr centered window `[0, 20]` at $t = 10$ yr):

1. **Tier 1 — Exact raw-annual `31c` commitment and physical attribution across 9 ESMs (`eikekoehn/TIPMIP_carbon_cycle` commit `18b82693`):**
   - Covers `ACCESS-ESM1-5`, `CESM2`, `EC-Earth3-ESM-1`, `GFDL-ESM2M`, `GISSE2.1-G-CC2`, `IPSL-CM6-ESMCO2`, `MIROC-ES2L`, `NorESM2-LM`, and `UKESM1-2` (single member each; exact raw annual NetCDF time series).
   - **Exact integer-year sign consistency:** $\Delta\mathrm{ZEC}_m(t) > 0$ in **9/9 models for every integer year 23–254** (exact two-sided binomial / permutation / Wilcoxon $p = 0.0039$ at yr 30–250), in **8/8 models for every integer year 255–284** (yr 280 $p = 0.0078$; `GFDL-ESM2M` 2 °C ends at yr 270, so its last full 31-yr window is yr 254), and in **3/3 long runs for every integer year 285–484** (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`; `UKESM1-2` alone extends to yr 485).
   - **Magnitude and spread ($n=9$ to yr 254, $n=8$ to yr 284, $n=3$ to yr 484):** Multi-model mean ± SD [range] grows from $+0.055 \pm 0.056$ K at yr 10 ($7/9 > 0$) and $+0.152 \pm 0.053$ K at yr 30 to **$+0.222 \pm 0.073$ K** ($[+0.11, +0.35]$ K, bootstrap 95% CI $[+0.179, +0.267]$ K, pooled `piControl` IV SD of mean $0.042$ K; $S_{50} = +0.110 \pm 0.036\ \mathrm{K\,K^{-1}}$) at yr 50, **$+0.307 \pm 0.115$ K** ($[+0.14, +0.49]$ K) at yr 100, **$+0.360 \pm 0.124$ K** ($[+0.20, +0.59]$ K) at yr 150, **$+0.455 \pm 0.173$ K** ($[+0.23, +0.71]$ K) at yr 200, **$+0.514 \pm 0.252$ K** (median $+0.394$ K, range $[+0.27, +1.00]$ K, LOO $[+0.453, +0.545]$ K, bootstrap 95% CI $[+0.375, +0.681]$ K, SD 95% CI $[0.127, 0.323]$ K, pooled IV SD $0.052$ K; $S_{250} = +0.253 \pm 0.123\ \mathrm{K\,K^{-1}}$) at yr 250, **$+0.560 \pm 0.306$ K** ($[+0.22, +1.12]$ K, $n=8$) at yr 280, and **$+0.785 \pm 0.367$ K** ($[+0.36, +1.00]$ K, $n=3$) at yr 480.
   - **Forced spread emergence & variance cancellation ($n=9$):** Observed single-member SD remains at or below the raw `piControl` internal-variability noise floor ($\mathrm{RMS}_{\rm IV} = 0.078\text{–}0.141$ K) through year 150, then separates clearly above internal variability: de-biased forced SD $\hat{\sigma}_{\rm forced} = 0.084$ K ($23.5\%$ of variance) at yr 200, **$0.198$ K ($61.8\%$ of variance; quadratic-detrended `piControl`: $0.217$ K / $73.9\%$)** at yr 250, and **$0.273$ K ($79.8\%$ of variance)** at yr 280. Across years 30–250, $\mathrm{ZEC}_2$ and $\mathrm{ZEC}_4$ correlate strongly across all 9 models ($r = +0.811$ to $+0.936$, all $p \le 0.0080$; yr 250 $r = +0.811, p = 0.0080$), reducing cross-model variance by **$75.1\text{–}86.0\%$** ($76.5\%$ at yr 250) and keeping $\mathrm{SD}(\Delta\mathrm{ZEC})$ strictly smaller than both $\mathrm{SD}(\mathrm{ZEC}_2)$ and $\mathrm{SD}(\mathrm{ZEC}_4)$ through year 250 ($\pm 0.252$ vs. $0.300 / 0.424$ K).
   - **Physical attribution (9 ESMs only, Sections 4–5):** Exact matrix-exponential two-layer EBM decomposition (Meinshausen 2020 CO₂ forcing) identifies lagged **ocean thermal commitment** as the largest ensemble-mean positive term at year 250 across all 8 tested variants ($+0.389 \pm 0.270$ K in Variant A full-length CMIP6 fits, total EBM $+0.580 \pm 0.374$ K; $+0.300 \pm 0.173$ K in uniform 150-yr `A-150`, total $+0.468 \pm 0.243$ K; $+0.226$ to $+0.443$ K overall; independently supported by approximate `thetao` ocean heat uptake ratios $N_4/N_2 = 2.13\text{–}2.63$ hypsometric / $1.97\text{–}2.46$ uniform during yr 200–250 across 4 depth-coordinate ESMs), plus weaker fractional total CO₂ drawdown (9-model mean falling from $19.7\%$ at 2 °C to $15.0\%$ at 4 °C; net $\Delta T_{\rm carb} = +0.191 \pm 0.159$ K in Variant A, split into $+0.156$ land, $+0.107$ ocean, and a robustly negative $-0.071 \pm 0.014$ K non-logarithmic CO₂-forcing offset), with residual $-0.066 \pm 0.242$ K (Variant A), $+0.046 \pm 0.268$ K (`A-150`), and $+0.142 \pm 0.152$ K (Variant B transient TIPMIP $\lambda_0$). Cross-model EBM correlations ($n=9$) are sensitive to `NorESM2-LM`'s bound-hitting 500-yr fit and mixed fit windows ($r_{\rm thm}=+0.816 / r_{\rm ebm}=+0.767$ in full-length Variant A vs. $r_{\rm thm}=+0.437, p=0.240 / r_{\rm ebm}=+0.415, p=0.267$ in `A-150`, and $r_{\rm thm}=+0.586, p=0.127 / r_{\rm ebm}=+0.449, p=0.264$ excluding `NorESM2-LM`).

2. **Tier 2 — Exact common-filter 10-model comparison including `CNRM-ESM2-2` (Jones et al. 2026 Fig. 4c `LOWESS(frac=0.20, it=3)`):**
   - Evaluates all 10 ESMs (the 9 raw-annual ESMs plus `CNRM-ESM2-2` digitized from the lossless high-resolution Fig. 4c PNG of Jones et al. 2026) under the **exact same filter and branch-start baseline**, with **zero deconvolution or baseline-stitching approximation** (pure PNG pixel-reading RMS $= 0.0125$ K verified across all 8 overlapping ESMs $\implies \sim 0.0013$ K on the 10-model mean).
   - Under uniform $\le 300$-yr `LOWESS(frac=0.20, it=3)` (matching `CNRM-ESM2-2`'s 300-yr Fig. 4c curve), 10-model $\Delta\mathrm{ZEC}$ mean ± SD [range] is $+0.139 \pm 0.076$ K (`9/10 > 0`) at yr 30, **$+0.193 \pm 0.109$ K** ($[-0.02, +0.38]$ K, `9/10 > 0`) at yr 50, **$+0.296 \pm 0.116$ K** ($[+0.14, +0.52]$ K, `10/10 > 0`, $p = 0.0020$) at yr 100, **$+0.325 \pm 0.191$ K** ($[-0.06, +0.63]$ K, `9/10 > 0`) at yr 150, **$+0.422 \pm 0.209$ K** ($[+0.08, +0.71]$ K, `10/10 > 0`) at yr 200, **$+0.471 \pm 0.289$ K** ($[+0.05, +0.99]$ K, `10/10 > 0`, $p = 0.0020$) at yr 250, and **$+0.511 \pm 0.342$ K** ($[+0.02, +1.09]$ K, `9/9 > 0`, $p = 0.0039$, excl. `GFDL-ESM2M`) at yr 280 (full-branch-length Fig. 4c sensitivity: $+0.462 \pm 0.304$ K at yr 250, $+0.504 \pm 0.352$ K at yr 280). On this uniform-300 LOWESS baseline, all 9 raw-annual models stay positive for every integer year 20–269 (and 270–284 excl. `GFDL-ESM2M`), while `CNRM-ESM2-2` alone is $\le 0$ during years 20–55 and 120–158 (`10/10 > 0` for 175/250 integer years: 56–119 and 159–269; `9/9 > 0` for 270–284).

3. **Tier 3 — Figure-reconstructed 10-model `31c` sensitivity (explicitly narrowed pending raw Zenodo CSV) & ready-to-run `--cnrm-csv` pipeline:**
   - Reconstructing `CNRM-ESM2-2`'s stitched `31c` baseline from Jones et al. (2026) Figs. 3(b) & 4(c) yields 10-model `31c` ensemble means ± SD of **$+0.206 \pm 0.087$ K** (yr 50), **$+0.299 \pm 0.111$ K** (yr 100), **$+0.326 \pm 0.159$ K** (yr 150), **$+0.426 \pm 0.188$ K** (yr 200), **$+0.475 \pm 0.268$ K** (range $[+0.12, +1.00]$ K; LOO $[+0.417, +0.514]$ K; de-biased forced SD $0.211$ K / $62.2\%$ of variance; $S_{250} = +0.234 \pm 0.131\ \mathrm{K\,K^{-1}}$) at yr 250, and **$+0.508 \pm 0.326$ K** (range $[+0.09, +1.12]$ K, $n=9$; forced SD $0.290$ K / $79.4\%$) at yr 280. Because `CNRM-ESM2-2` enters with weight $1/10$, blind 8-model `LOWESS -> 31c` validation (RMS $0.015\text{–}0.036$ K) and end-to-end 6-model PNG-only validation (RMS $0.032\text{–}0.050$ K) bound the propagated reconstruction error on the **10-model ensemble mean** to $\le 0.005$ K across years 50–250.
   - **Explicit narrowing (withdrawing unsupported integer-year `31c` claims for `CNRM-ESM2-2`):** We **do not claim** exact raw-annual `31c` integer-year sign boundaries, trough depth, or exact single-model horizon values for `CNRM-ESM2-2` from digitized figures. As proved quantitatively in Section 6 (Table 6d), `LOWESS(frac=0.20, n=300)` has effective rank $9.56$ (vs. $21.19$ for `31c` boxcar), attenuates multi-decadal $P = 40\text{–}60$ yr oscillations by $30\text{–}66\%$, and across the 8 overlapping raw-annual ESMs over years 20–254 exhibits single-model continuous max error $0.044\text{–}0.092$ K, interior trough shallowing up to $+0.039$ K, and shallow threshold-crossing interval width errors of $-35$ to $+27$ yr. Accordingly, the figure reconstruction supports only the 10-model ensemble means ($\pm 0.005$ K), the small positive centennial `CNRM-ESM2-2` commitment ($\sim +0.12 \pm 0.05$ K at yr 250), and the qualitative presence of a **baseline-dependent mid-century dip to $\le 0$** in `CNRM-ESM2-2` (absent under backward `31b`, present under `31c`, wider under forward `20f` and Fig. 4c LOWESS).
   - **Drop-in raw-annual CSV ingestion:** `analyze_tipmip_zec.py` now natively ingests raw annual `CNRM-ESM2-2` CSV/ASCII files via `--cnrm-csv PATH` (or automatically if `data/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv` is placed in `data/`), supporting wide, leading-NaN-aligned, paired-time/ISO-date-column, metadata-preamble/units-subheader, transposed row-oriented, and tidy/long layouts with automatic branch-continuity QC and unequal-branch-length handling, verified to $3.36 \times 10^{-13}$ K across 948 round-trip, auto-detection, and full-CLI assertions (`test_cnrm_csv_ingestion.py`), so exact raw-annual 10-model statistics and integer-year sign intervals are produced automatically in one command on any network where Zenodo is accessible.

---

## 2. Data Provenance, Zenodo Access Constraint, Quality Control, and Scope

All numerical inputs are compact JSON extracts in `data/` derived directly from four open public sources:

| File | Upstream Source | Version / SHA | Contents |
|---|---|---|---|
| `data/tipmip_annual_data.json` | `github.com/eikekoehn/TIPMIP_carbon_cycle` (`01_postprocessed_data/`) | `18b82693cc622227256945ec11c6e76a0fa35cc8` | 9 ESMs (`esm-piControl`, `esm-up2p0`, `esm-up2p0-gwl2p0`, `esm-up2p0-gwl4p0`): `tas`, `co2mass`, `fgco2`, `nbp`, `fco2antt`, `cLand`, `cVeg`, `cSoil`, AMOC at 26.5°N (8 models), approx. `thetao` OHC (4 depth-coord models) |
| `data/cnrm_esm2_2_jones2026_digitized.json` | Jones et al. (2026), *GMD* 19, 6941–6966, open-access high-res Figs. 3 & 4 (`gmd-19-6941-2026-f03/f04-high-res.png`) | f03 SHA-256 `4748b826...`, f04 SHA-256 `78aca54c...` | Digitized `CNRM-ESM2-2` smoothed `ramp-up`, `2 °C`, `4 °C`, `piControl` GMSAT & Fig. 4(a,b) CO₂ drawdown, plus 8-model pure PNG digitization & 6-model end-to-end validation (`digitize_jones2026_cnrm.py`) |
| `data/ukesm12_multigwl.json` | `github.com/laura-gibbs/UKESM_TIPMIP_analysis` (`data_global_stats/`) | `5290491afc0fbf9a24125a2cd29e09ec7a04b773` | UKESM1.2 3-member ensembles at 1.5, 2.0, 3.0, 4.0, 5.0 K (15 zero-emission runs + 3 ramps) |
| `data/cmip6_abrupt4xco2.json` | `github.com/chrisroadmap/fair-calibrate` (`data/cmip6-hbf/cmip_data/`) | `44313bdc5b3916a274797402fe8d2b16190929f4` | Annual `abrupt-4xCO2` `tas` and $N = \text{rsdt}-\text{rsut}-\text{rlut}$ anomalies for 9 CMIP6 family members |

**Ensemble coverage vs. Jones et al. (2026) Figs. 3–4:** Our 9 raw-annual ESMs cover 8 of the 9 models in Jones et al. (2026, *GMD* 19, 6941–6966, Figs. 3–4) plus `IPSL-CM6-ESMCO2`; adding `CNRM-ESM2-2` spans all 9 models from Jones et al. (2026) plus `IPSL-CM6-ESMCO2` ($n=10$).

**`CNRM-ESM2-2` raw-data access check & fallback provenance:**
- Direct HTTP requests from our network to `https://zenodo.org/api/records/17055322` and `https://zenodo.org/api/records/17055322/files/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv/content` (Bossert, 2025, `doi:10.5281/zenodo.17055322`) return `HTTP/1.1 403 Forbidden` with Zenodo's IP-level anti-bot verification challenge (*"Access to this resource has been restricted due to unusual traffic from your network. If you are a person, you can restore access for your IP address yourself."*). We do not bypass anti-bot challenges or transcribe unverified numbers without the file.
- An exhaustive check of all independent primary archives confirms `doi:10.5281/zenodo.17055322` is the sole public host of `CNRM-ESM2-2` annual TIPMIP GMSAT data: Jones et al. (2026) *Code and data availability* states no other original datasets were used; DataCite metadata for `10.5281/zenodo.17055322` lists no external repository; `eikekoehn/TIPMIP_carbon_cycle` remains at commit `18b82693` (9 ESMs); `eikekoehn/TipESM_simulations` covers `IPSL-CM6-ESMCO2` only; `tipmip-hub/tipmip-info` (`availability.rst`) and `tipmip-hub/tipmip-gwl` omit `CNRM-ESM2-2`; ESGF (`esgf-node.ornl.gov/esgf-1-5-bridge`) has 0 datasets for `source_id=CNRM-ESM2-2` and only `GISS-E2-1-G-CC2` under `activity_id=TIPMIP`; CEDA STAC, `UMR-CNRM` GitHub, PANGAEA, HAL, and Figshare hold no `CNRM-ESM2-2` TIPMIP outputs.
- **Fallback digitization (`digitize_jones2026_cnrm.py`):** Extracts `CNRM-ESM2-2` (unique legend RGB `(24, 91, 72)`, Euclidean color separation $\ge 30.6$) from the open-access CC-BY-4.0 lossless high-resolution PNGs of Jones et al. (2026) Fig. 3 ($2494 \times 1730$, $0.00579\ \mathrm{K\,px^{-1}}$ in panel b) and Fig. 4 ($2502 \times 1726$, $0.00187\ \mathrm{K\,px^{-1}}$ in panel c; max tick-calibration residual $\le 0.59$ px across all panels). Comparing the 8 overlapping ESMs from `tipmip_annual_data.json` against Fig. 4(c) identifies the plotted smoother as **Cleveland LOWESS (`frac=0.20, it=3`)** normalized to $t=0$ of each branch (matching overlapping ESMs to median $0.3\text{–}1.7$ px, $0.0006\text{–}0.0032$ K; pure PNG digitization RMS across all 8 overlapping ESMs $= 0.0125$ K). Least-squares alignment of Fig. 3(b) branches to Fig. 4(c) gives $b_2 = 99.4$ yr ($T_{\rm start,2} = 2.001$ °C, RMS $= 0.0067$ K) and $b_4 = 194.8$ yr ($T_{\rm start,4} = 4.125$ °C, RMS $= 0.0153$ K), yielding stitched `31c` baselines $T_{0,2} = 1.960$ °C and $T_{0,4} = 4.007$ °C ($\Delta T_0 = 2.047$ K).
- **Direct raw-CSV support (`--cnrm-csv`):** `analyze_tipmip_zec.py` includes `load_cnrm_annual_csv()` (supporting wide columnar CSV/TSV/semicolon/whitespace files with row-0, leading-NaN-aligned, or paired per-experiment year columns, optional units sub-headers, transposed row-oriented tables, tidy/long CSVs with year-offset inference, explicit `--cnrm-b2`/`--cnrm-b4` overrides, automatic exclusion of ramp-down/other-GWL columns, exact `31c`/`31b`/`20f` windowing, exact `piControl` IV SD, and `--print-summary-md`). Placing `GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv` in `data/` or passing `--cnrm-csv` automatically switches `cnrm_source_mode` from `"digitized_figures_fallback"` to `"raw_annual_csv"`.

**Data QC & caveat verification (9 raw-annual ESMs):**
- **Cross-repo check (`UKESM1-2`):** Köhn `UKESM1-2` matches Gibbs `cy838` (2 °C) to $\max|\Delta T| = 0.0044$ K, ramp `cx209` to $0.0047$ K, and `cz376` (4 °C) to mean absolute difference $0.0034$ K (single-year max $0.035$ K at year 471).
- **`co2mass` → ppm conversion:** Uses IUPAC/IPCC $1\ \mathrm{ppm} = 2.124\ \mathrm{PgC} = 7.78255 \times 10^{12}\ \mathrm{kg\ CO_2}$ ($M_{\rm CO_2}/M_{\rm C} = 44.0095/12.011$). Cross-checked against direct `co2` (`IPSL-CM6-ESMCO2`, max diff $0.60$ ppm across the 4 analyzed runs) and `co2s` (`MIROC-ES2L`, exact constant factor `1.03205`, so concentration ratio $C(t)/C_0$ agrees to $<0.01\%$).
- **Unit check & carbon-budget closure (yr 0–250, 9 ESMs):** Every unit string (`mmol/m^3 cm/s x m2` for `CESM2` `fgco2`, `gC/m^2/s x m2` for `CESM2` `nbp`, `kgC/m2/s x m2` for `GISSE2.1-G-CC2` `fgco2`/`nbp`, `kg m-2 s-1 x m2` for others) was converted explicitly using each model's calendar days/yr (`360`, `365`, or `365.25`). Final budget residuals $\Delta C_{\rm atm} + \Delta C_{\rm ocn} + \Delta C_{\rm land}$ at year 250 are $<10$ GtC (out of 136–434 GtC) in 8/9 models (Table 5). For `EC-Earth3-ESM-1` and `IPSL-CM6-ESMCO2`, `cLand` stock change replaces `cum_nbp` (resolving the coastal `sftlf` mismatch noted in Köhn's README, reducing EC-Earth3 residuals from $+52/+75$ GtC to $+0.8/+2.4$ GtC). For `ACCESS-ESM1-5`, `nbp`/`cLand` are absent on branches, so `cVeg + cSoil` is used (residuals $+10.4/+20.9$ GtC).
- **CMIP6 model-family mapping (9 ESMs):** Exact matches exist for 5 models (`ACCESS-ESM1-5`, `CESM2`, `MIROC-ES2L`, `NorESM2-LM`, `UKESM1-0-LL` as closest UKESM1-2 sibling). Closest family members are used for `EC-Earth3-ESM-1` (`EC-Earth3-Veg`), `GISSE2.1-G-CC2` (`GISS-E2-1-G`), and `IPSL-CM6-ESMCO2` (`IPSL-CM6A-LR`). `GFDL-ESM4` (CMIP6) is explicitly a surrogate for `GFDL-ESM2M` (CMIP5).

---

## 3. Multi-Model Evolution of ZEC(2 °C), ZEC(4 °C), and $\Delta\mathrm{ZEC}(t)$

For the 9 raw-annual ESMs, branches are aligned to `esm-up2p0` by `co2mass` continuity (branch offsets $b_2, b_4$ match `set_params.py` within 1–2 yr), and preindustrial mean $T_{\rm pi}$ is taken over each full `esm-piControl` (drifts $-0.039$ to $+0.026\ \mathrm{K\,century^{-1}}$). Realized cessation GWLs (31-yr centered) across the 9 raw-annual ESMs span $1.68\text{–}2.09$ K (2 °C) and $3.79\text{–}4.10$ K (4 °C), so $T_{0,4} - T_{0,2} = 1.95\text{–}2.11$ K (and figure-reconstructed `CNRM-ESM2-2`: $1.96$ K, $4.01$ K, $\Delta T_0 = 2.05$ K).

### Table 1a. Exact raw-annual nine-model ensemble evolution (primary `31c`: 31-yr centered baseline & window)

| Year | $n$ | $\mathrm{ZEC}_2$ [K] | $\mathrm{ZEC}_4$ [K] | $\Delta\mathrm{ZEC}$ mean ± SD [K] | Median [min, max] [K] | Pooled IV SD† [K] | Sign $>0$ ($p_{\rm binom}$) | $S = \Delta\mathrm{ZEC}/\Delta T_0$ [K K⁻¹] | Forced SD $\hat{\sigma}_{\rm forced}$ [K] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10* | 9 | $+0.077 \pm 0.017$ | $+0.132 \pm 0.046$ | $+0.055 \pm 0.056$ | $+0.066$ $[-0.05, +0.12]$ | 0.018 | 7/9 (0.1797) | $+0.027 \pm 0.028$ | $0.015$ |
| 20 | 9 | $+0.062 \pm 0.027$ | $+0.174 \pm 0.067$ | $+0.111 \pm 0.061$ | $+0.105$ $[-0.02, +0.19]$ | 0.026 | 8/9 (0.0391) | $+0.055 \pm 0.030$ | $0.000$ |
| 30 | 9 | $+0.038 \pm 0.056$ | $+0.191 \pm 0.090$ | $+0.152 \pm 0.053$ | $+0.163$ $[+0.04, +0.23]$ | 0.034 | **9/9 (0.0039)** | $+0.075 \pm 0.026$ | $0.000$ |
| **50** | 9 | $+0.006 \pm 0.116$ | $+0.228 \pm 0.152$ | **$+0.222 \pm 0.073$** | $+0.210$ $[+0.11, +0.35]$ | 0.042 | **9/9 (0.0039)** | **$+0.110 \pm 0.036$** | $0.000$ |
| **100** | 9 | $+0.012 \pm 0.150$ | $+0.319 \pm 0.231$ | **$+0.307 \pm 0.115$** | $+0.294$ $[+0.14, +0.49]$ | 0.046 | **9/9 (0.0039)** | **$+0.151 \pm 0.056$** | $0.000$ |
| **150** | 9 | $+0.046 \pm 0.182$ | $+0.405 \pm 0.277$ | **$+0.360 \pm 0.124$** | $+0.348$ $[+0.20, +0.59]$ | 0.047 | **9/9 (0.0039)** | **$+0.177 \pm 0.061$** | $0.000$ |
| 200 | 9 | $+0.010 \pm 0.236$ | $+0.466 \pm 0.341$ | $+0.455 \pm 0.173$ | $+0.387$ $[+0.23, +0.71]$ | 0.051 | **9/9 (0.0039)** | $+0.224 \pm 0.086$ | $0.084$ |
| **250** | 9 | $+0.031 \pm 0.300$ | $+0.545 \pm 0.424$ | **$+0.514 \pm 0.252$** | $+0.394$ $[+0.27, +1.00]$ | 0.052 | **9/9 (0.0039)** | **$+0.253 \pm 0.123$** | **$0.198$** |
| 280 | 8 | $+0.003 \pm 0.296$ | $+0.563 \pm 0.493$ | $+0.560 \pm 0.306$ | $+0.505$ $[+0.22, +1.12]$ | 0.049 | **8/8 (0.0078)** | $+0.276 \pm 0.149$ | **$0.273$** |
| 300 | 3 | $+0.086 \pm 0.281$ | $+0.697 \pm 0.569$ | $+0.611 \pm 0.294$ | $+0.778$ $[+0.27, +0.78]$ | 0.083 | 3/3 (0.2500) | $+0.305 \pm 0.147$ | — |
| 350 | 3 | $+0.146 \pm 0.295$ | $+0.748 \pm 0.712$ | $+0.602 \pm 0.419$ | $+0.808$ $[+0.12, +0.88]$ | 0.062 | 3/3 (0.2500) | $+0.300 \pm 0.209$ | — |
| 400 | 3 | $+0.103 \pm 0.321$ | $+0.796 \pm 0.665$ | $+0.693 \pm 0.362$ | $+0.855$ $[+0.28, +0.95]$ | 0.054 | 3/3 (0.2500) | $+0.345 \pm 0.180$ | — |
| 450 | 3 | $+0.078 \pm 0.332$ | $+0.890 \pm 0.715$ | $+0.812 \pm 0.390$ | $+0.995$ $[+0.36, +1.08]$ | 0.053 | 3/3 (0.2500) | $+0.405 \pm 0.195$ | — |
| 480 | 3 | $+0.089 \pm 0.312$ | $+0.874 \pm 0.674$ | $+0.785 \pm 0.367$ | $+0.993$ $[+0.36, +1.00]$ | 0.053 | 3/3 (0.2500) | $+0.391 \pm 0.183$ | — |

\*Year 10 uses the symmetric clipped 21-yr centered window `[0, 20]` (`half_w = min(15, 10) = 10`). †Exact `esm-piControl` sliding-window SDs across the 9 raw-annual ESMs (`NorESM2-LM` uses `lag188` at yr 250–280). Long runs ($n=3$) are `ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, and `UKESM1-2`; `GFDL-ESM2M` 2 °C ends at yr 270 (full 31-yr window ends at yr 254).

**Exact raw-annual integer-year sign check & distributional stability ($n=9$):**
- Across all 9 raw-annual ESMs, $\Delta\mathrm{ZEC}_m(t) > 0$ in **9/9 models for every integer year 23–254** (`yr 22` has `GISSE2.1-G-CC2` at $-0.0024$ K), in **8/8 models for every integer year 255–284**, and in **3/3 models for every integer year 285–484** (`UKESM1-2` extends to yr 485).
- At year 250 ($n=9$), LOO mean is $[+0.453, +0.545]$ K, IQR is $0.378$ K ($[+0.323, +0.702]$ K), trimmed mean (dropping min/max) is $+0.480 \pm 0.183$ K, Hodges-Lehmann median is $+0.501$ K (exact $96.1\%$ Walsh CI $[+0.323, +0.718]$ K), exact $2^9$-permutation and Wilcoxon $p = 0.0039$ (one-sample $t$-test $p = 2.8 \times 10^{-4}$), and all $9/9$ models have positive year 50–250 OLS trends ($7/9$ continue rising between years 100 and 250).
- **Variance cancellation ($n=9$):** Across years 30–250, $\mathrm{ZEC}_2$ and $\mathrm{ZEC}_4$ correlate at $r = +0.811$ to $+0.936$ (all $p \le 0.0080$; yr 50 $r = +0.885, p = 0.0015$; yr 150 $r = +0.936, p = 0.0002$; yr 250 $r = +0.811, p = 0.0080$; yr 280 $n=8$: $r = +0.811, p = 0.0145$), reducing cross-model variance by **$75.1\text{–}86.0\%$** ($76.5\%$ at yr 250) and keeping $\mathrm{SD}(\Delta\mathrm{ZEC})$ strictly smaller than both $\mathrm{SD}(\mathrm{ZEC}_2)$ and $\mathrm{SD}(\mathrm{ZEC}_4)$ through year 250. Even models with negative ZEC at both warming levels (`IPSL-CM6-ESMCO2`, `MIROC-ES2L`) exhibit $\Delta\mathrm{ZEC}_{250} = +0.39$ K and $+0.32$ K.

### Table 1b. Exact common-filter ten-model comparison including `CNRM-ESM2-2` (Jones et al. 2026 Fig. 4c `LOWESS(frac=0.20, it=3)`, branch-start baseline, zero baseline-stitching or deconvolution approximation)

| Year | $n$ | 10-model mean ± SD [K] (uniform $\le 300$-yr LOWESS) | Median [min, max] [K] | Sign $>0$ ($p_{\rm binom}$) | `CNRM-ESM2-2` [K] | 9-raw mean ± SD [K] | Full-branch LOWESS sensitivity [K] |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 10 | $+0.139 \pm 0.076$ | $+0.152$ $[-0.01, +0.25]$ | 9/10 (0.0215) | $-0.009$ | $+0.156 \pm 0.058$ | $+0.127 \pm 0.080$ |
| **50** | 10 | **$+0.193 \pm 0.109$** | $+0.207$ $[-0.02, +0.38]$ | 9/10 (0.0215) | $-0.022$ | $+0.216 \pm 0.083$ | $+0.181 \pm 0.114$ |
| **100** | 10 | **$+0.296 \pm 0.116$** | $+0.263$ $[+0.14, +0.52]$ | **10/10 (0.0020)** | $+0.143$ | $+0.313 \pm 0.109$ | $+0.283 \pm 0.132$ |
| **150** | 10 | **$+0.325 \pm 0.191$** | $+0.355$ $[-0.06, +0.63]$ | 9/10 (0.0215) | $-0.060$ | $+0.368 \pm 0.143$ | $+0.317 \pm 0.200$ |
| 200 | 10 | $+0.422 \pm 0.209$ | $+0.408$ $[+0.08, +0.71]$ | **10/10 (0.0020)** | $+0.081$ | $+0.460 \pm 0.181$ | $+0.411 \pm 0.222$ |
| **250** | 10 | **$+0.471 \pm 0.289$** | $+0.384$ $[+0.05, +0.99]$ | **10/10 (0.0020)** | $+0.045$ | $+0.519 \pm 0.262$ | $+0.462 \pm 0.304$ |
| 280 | 9 | $+0.511 \pm 0.342$ | $+0.449$ $[+0.02, +1.09]$ | **9/9 (0.0039)** | $+0.015$ | $+0.573 \pm 0.306$ | $+0.504 \pm 0.352$ |

On this exact common-filter uniform-300 LOWESS benchmark (pure PNG pixel-reading RMS $0.0125$ K across the 8 overlapping ESMs $\implies \sim 0.0013$ K on the 10-model mean), all 9 raw-annual models stay strictly positive for every integer year 20–269 (and 270–284 excl. `GFDL-ESM2M`), while `CNRM-ESM2-2` alone is $\le 0$ during years 20–55 and 120–158 (`10/10 > 0` for 175/250 years: 56–119 and 159–269; `9/9 > 0` for 270–284).

### Table 1c. Figure-reconstructed ten-model `31c` sensitivity (9 raw-annual ESMs + `CNRM-ESM2-2`† reconstructed from Jones et al. 2026 Figs. 3b & 4c; exact integer-year `31c` sign boundaries for `CNRM-ESM2-2` not claimed)

| Year | $n$ | $\mathrm{ZEC}_2$ [K] | $\mathrm{ZEC}_4$ [K] | $\Delta\mathrm{ZEC}$ mean ± SD [K] | Median [min, max] [K] | Pooled IV SD‡ [K] | $S = \Delta\mathrm{ZEC}/\Delta T_0$ [K K⁻¹] | Propagated fig. err on mean§ [K] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10* | 10 | $+0.077 \pm 0.016$ | $+0.134 \pm 0.044$ | $+0.057 \pm 0.053$ | $+0.069$ $[-0.05, +0.12]$ | 0.020 | $+0.028 \pm 0.026$ | $0.002$ |
| 20 | 10 | $+0.066 \pm 0.029$ | $+0.173 \pm 0.063$ | $+0.107 \pm 0.059$ | $+0.104$ $[-0.02, +0.19]$ | 0.028 | $+0.053 \pm 0.029$ | $0.004$ |
| 30 | 10 | $+0.046 \pm 0.059$ | $+0.190 \pm 0.084$ | $+0.144 \pm 0.056$ | $+0.159$ $[+0.04, +0.23]$ | 0.037 | $+0.071 \pm 0.028$ | $0.003$ |
| **50** | 10 | $+0.019 \pm 0.118$ | $+0.225 \pm 0.143$ | **$+0.206 \pm 0.087$** | $+0.209$ $[+0.06, +0.35]$ | 0.044 | **$+0.101 \pm 0.043$** | $0.004$ |
| **100** | 10 | $+0.011 \pm 0.141$ | $+0.310 \pm 0.219$ | **$+0.299 \pm 0.111$** | $+0.279$ $[+0.14, +0.49]$ | 0.048 | **$+0.147 \pm 0.055$** | $0.004$ |
| **150** | 10 | $+0.054 \pm 0.173$ | $+0.379 \pm 0.273$ | **$+0.326 \pm 0.159$** | $+0.346$ $[+0.02, +0.59]$ | 0.048 | **$+0.160 \pm 0.079$** | $0.005$ |
| 200 | 10 | $+0.016 \pm 0.223$ | $+0.441 \pm 0.330$ | $+0.426 \pm 0.188$ | $+0.367$ $[+0.16, +0.71]$ | 0.051 | $+0.209 \pm 0.093$ | $0.003$ |
| **250** | 10 | $+0.032 \pm 0.283$ | $+0.507 \pm 0.417$ | **$+0.475 \pm 0.268$** | $+0.389$ $[+0.12, +1.00]$ | 0.052 | **$+0.234 \pm 0.131$** | $0.005$ |
| 280 | 9 | $+0.011 \pm 0.278$ | $+0.519 \pm 0.479$ | $+0.508 \pm 0.326$ | $+0.392$ $[+0.09, +1.12]$ | 0.049 | $+0.250 \pm 0.159$ | $0.002$ |

†`CNRM-ESM2-2` is reconstructed from LOWESS-smoothed Jones et al. (2026) Figs. 3(b) & 4(c) (single-model end-to-end PNG RMS $\sigma_{\rm e2e} = 0.032\text{–}0.050$ K; Table 6c–6d). ‡Combines exact `esm-piControl` SDs for the 9 raw-annual ESMs with the Fig. 3(b) `piControl`-LOWESS-calibrated SD for `CNRM-ESM2-2` ($\approx 0.23$ K at yr 50–250). §Propagated 10-model ensemble-mean error $= \sigma_{\rm e2e}/10$ at yr 50–250 (6-model end-to-end PNG-only RMS) and blind 8-model `LOWESS -> 31c` RMS $/ 10$ at yr 10, 20, 30, 280.

**Qualitative baseline dependence & physical context for `CNRM-ESM2-2` (reconstructed from Jones et al. 2026 Figs. 3b & 4c):**

| Baseline definition | yr 50 [K] | yr 100 [K] | yr 150 [K] | yr 200 [K] | yr 250 [K] | yr 280 [K] | Qualitative mid-century dip behavior |
|---|---:|---:|---:|---:|---:|---:|---|
| `31c` stitched (reconstructed†) | $+0.055$ | $+0.221$ | $+0.018$ | $+0.159$ | $+0.123$ | $+0.093$ | Dips to $\le 0$ around yr 130–145 (exact raw-annual span/min require Zenodo CSV; §6 Table 6d) |
| `31b` backward (ramp `[b-31:b]`) | $+0.190$ | $+0.355$ | $+0.152$ | $+0.293$ | $+0.257$ | $+0.227$ | Strictly positive across yr 20–284 (reconstructed min $+0.113$ K) |
| `20f` forward (branch `[0:20]`) | $-0.018$ | $+0.147$ | $-0.056$ | $+0.085$ | $+0.050$ | $+0.019$ | Negative in both early (yr 20–54) and mid-century (yr 121–157) windows |
| `f04` LOWESS $t=0$ (Fig. 4c exact) | $-0.022$ | $+0.143$ | $-0.060$ | $+0.081$ | $+0.045$ | $+0.015$ | Negative in yr 20–55 and yr 120–158 (exact Fig. 4c curve) |

†Single-model reconstructed `31c` values carry $\pm 0.032\text{–}0.050$ K end-to-end RMS uncertainty and attenuate multi-decadal peaks/troughs (Table 6d). *Physical interpretation:* `CNRM-ESM2-2`'s `esm-piControl` in Jones et al. (2026) Fig. 3(b) exhibits the largest centennial-scale variability of all 9 models in Fig. 3(b) (LOWESS SD $0.094$ K, range $[-0.12, +0.24]$ K vs. $0.018\text{–}0.091$ K in the 8 overlapping ESMs; calibrated single-pair $\Delta\mathrm{ZEC}$ IV SD $\approx 0.23$ K), reinforced by unusually weak CO₂-drawdown saturation in Fig. 4(b) ($18.1\%$ at 2 °C vs. $17.1\%$ at 4 °C at yr 250). Without invoking any EBM parameters, the Meinshausen (2020) CO₂ forcing formula implies that non-logarithmic radiative forcing ($-0.061\ \mathrm{W\,m^{-2}}$) cancels $\sim 85\%$ of this $+0.071\ \mathrm{W\,m^{-2}}$ drawdown weakening, leaving near-zero net year-250 CO₂-drawdown forcing difference ($\Delta(\Delta F_{\rm draw}) \approx +0.011\ \mathrm{W\,m^{-2}}$, vs. $+0.155\text{ to }+0.590\ \mathrm{W\,m^{-2}}$ in 7 of the 9 raw-annual ESMs).

**Distributional robustness, model-family weighting, and multi-century growth (reconstructed $n=10$ sensitivity, corroborating $n=9$):** At year 250 ($n=10$), LOO mean is $[+0.417, +0.514]$ K, IQR $0.374$ K ($[+0.288, +0.663]$ K), 10% trimmed mean $+0.453 \pm 0.185$ K, Hodges-Lehmann $+0.465$ K (exact $95.1\%$ Walsh CI $[+0.276, +0.693]$ K), and the exact Jones et al. (2026) 9-model subset (excluding `IPSL-CM6-ESMCO2`) gives $+0.484 \pm 0.283$ K. Weighting shared-component modeling families equally yields $+0.451 \pm 0.224$ K ($9/9 > 0$) merging `CESM2`/`NorESM2-LM`, $+0.418 \pm 0.214$ K ($8/8 > 0$) also merging `ACCESS-ESM1-5`/`UKESM1-2`, and $+0.470 \pm 0.209$ K ($6/6 > 0$, range $[+0.26, +0.72]$ K) also merging `CNRM-ESM2-2`/`EC-Earth3-ESM-1`/`IPSL-CM6-ESMCO2`. Across all 10 models, $\mathrm{ZEC}_2$ and $\mathrm{ZEC}_4$ correlate strongly across yr 30–250 ($r = +0.746$ to $+0.898$, all $p \le 0.013$; yr 250 $r = +0.773, p = 0.0088$; $71.8\%$ variance reduction), keeping $\mathrm{SD}(\Delta\mathrm{ZEC})$ strictly smaller than both $\mathrm{SD}(\mathrm{ZEC}_2)$ and $\mathrm{SD}(\mathrm{ZEC}_4)$ through year 250. Realized warming-level differences do not confound the spread ($\mathrm{corr}(\Delta T_0, \Delta\mathrm{ZEC}_{250}) = -0.001, p = 0.999$). On the 3 long runs (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`), the apparent step from yr 250 ($n=9$: $+0.514$ K; $n=10$: $+0.475$ K) to yr 300 ($n=3$: $+0.611$ K) partly reflects a $+0.132$ K sub-ensemble composition shift relative to the remaining 7 models (at yr 250 the 3 long runs average $+0.568 \pm 0.260$ K vs. $+0.436 \pm 0.281$ K in the other 7), while within the same 3 models $\Delta\mathrm{ZEC}$ grows consistently by $+34\text{–}42\%$ from year 250 to year 480 ($+0.568 \to +0.785$ K, $+38.1\%$), with logarithmic growth ($b = +0.212$ K, RMSE $0.039$ K) outperforming single-exponential saturation ($\tau = 161$ yr, RMSE $0.046$ K) over yr 20–484 (vs. $\tau = 124$ yr, $A = 0.521$ K, RMSE $0.021$ K on the 10-model mean over yr 20–254).

### Table 1d. Spread variance decomposition and bootstrap 95% CIs (10,000 resamples; exact 9-model raw-annual and 10-model reconstructed sensitivity)

| Year | 9-raw $n$ | 9-raw Mean [95% CI] [K] | 9-raw SD [95% CI] [K] | 9-raw $\mathrm{RMS}_{\rm IV}$ [K] | 9-raw $\hat{\sigma}_{\rm forced}$ (% var) | 10-mod Mean [95% CI] [K] | 10-mod SD [95% CI] [K] | 10-mod $\hat{\sigma}_{\rm forced}$ (% var) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 9 | $+0.152$ $[+0.118, +0.183]$ | $0.053$ $[0.022, 0.073]$ | $0.102$ | $0.000$ ($0.0\%$) | $+0.144$ $[+0.110, +0.176]$ | $0.056$ $[0.027, 0.072]$ | $0.000$ ($0.0\%$) |
| 50 | 9 | $+0.222$ $[+0.179, +0.267]$ | $0.073$ $[0.032, 0.097]$ | $0.125$ | $0.000$ ($0.0\%$) | $+0.206$ $[+0.154, +0.255]$ | $0.087$ $[0.045, 0.113]$ | $0.000$ ($0.0\%$) |
| 100 | 9 | $+0.307$ $[+0.239, +0.380]$ | $0.115$ $[0.063, 0.143]$ | $0.139$ | $0.000$ ($0.0\%$) | $+0.299$ $[+0.235, +0.367]$ | $0.111$ $[0.060, 0.138]$ | $0.000$ ($0.0\%$) |
| 150 | 9 | $+0.360$ $[+0.287, +0.439]$ | $0.124$ $[0.060, 0.160]$ | $0.141$ | $0.000$ ($0.0\%$) | $+0.326$ $[+0.231, +0.416]$ | $0.159$ $[0.073, 0.214]$ | $0.050$ ($9.9\%$) |
| 200 | 9 | $+0.455$ $[+0.353, +0.564]$ | $0.173$ $[0.096, 0.206]$ | $0.152$ | $0.084$ ($23.5\%$) | $+0.426$ $[+0.315, +0.538]$ | $0.188$ $[0.108, 0.229]$ | $0.098$ ($27.2\%$) |
| **250** | 9 | **$+0.514$** $[+0.375, +0.681]$ | **$0.252$** $[0.127, 0.323]$ | $0.156$ | **$0.198$ ($61.8\%$)** | **$+0.475$** $[+0.326, +0.636]$ | **$0.268$** $[0.133, 0.346]$ | **$0.211$ ($62.2\%$)** |
| **280** | 8 | **$+0.560$** $[+0.370, +0.768]$ | **$0.306$** $[0.156, 0.393]$ | $0.138$ | **$0.273$ ($79.8\%$)** | **$+0.508$** $[+0.320, +0.717]$ | **$0.326$** $[0.171, 0.420]$ | **$0.290$ ($79.4\%$)** |

Here $\hat{\sigma}_{\rm forced} \equiv \sqrt{\max(0, s_{\rm tot}^2 - \overline{\sigma_{\rm IV}^2})}$. Both ensembles show the same structural transition: the ensemble mean is robustly positive from early decades, apparent spread over the first century lies within the single-member `piControl` internal-variability noise floor, and genuine forced inter-model divergence dominates from year 250 onward ($\sim 62\%$ of variance at yr 250, $\sim 79\text{–}80\%$ at yr 280). Evaluating the 9 raw-annual ESMs at every integer year pinpoints this emergence precisely: $\hat{\sigma}_{\rm forced}$ stays persistently above zero from **year 174** and exceeds $50\%$ of cross-model variance at **year 222** against raw `esm-piControl` (or persistently $>0$ from **year 161** and $>50\%$ from **year 209** against quadratic-detrended `esm-piControl`). Inter-horizon rank stability across the 10 models corroborates this transition (yr 50 vs. 250: $r = +0.417, p = 0.231$, Spearman $\rho = +0.515, p = 0.128$; yr 100 vs. 250: $r = +0.269, p = 0.452$; locking in from yr 150 onward: yr 150 vs. 250 $r = +0.712, p = 0.021$, $\rho = +0.758, p = 0.011$; yr 200 vs. 250 $r = +0.883, p = 0.0007$; yr 250 vs. 280 $r = +0.991$). Raw `piControl` $\mathrm{RMS}_{\rm IV}$ is a conservative upper bound: quadratic detrending of `esm-piControl` lowers 9-model year-250 $\mathrm{RMS}_{\rm IV}$ from $0.156$ to $0.129$ K (raising forced variance share to $73.9\%$, $\hat{\sigma}_{\rm forced} = 0.217$ K; conversely, using non-overlapping `piControl` blocks gives $\mathrm{RMS}_{\rm IV} = 0.166$ K and forced SD $0.189$ K / $56.4\%$, preserving forced-spread dominance), and in `UKESM1-2`'s 3-member suite empirical spread at 4 K ($0.030\text{–}0.064$ K across yr 50–250 under `20f`; $0.050\text{–}0.081$ K under exact stitched `31c`) is roughly half that at 2 K ($0.114\text{–}0.150$ K under `20f`; $0.099\text{–}0.152$ K under `31c`; single-pair SD $0.131\text{–}0.161$ K vs. raw `piControl` $0.124\text{–}0.239$ K).

### Table 1e. Per-model evolution of $\Delta\mathrm{ZEC}_m(t)$ across all ten TIPMIP ESMs (primary `31c` windows, K)

| Model | Data source | $\Delta T_0$ [K] | yr 30 | yr 50 | yr 100 | yr 150 | yr 200 | yr 250 | yr 280 | yr 480 | OLS 50–250 [K cy⁻¹] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ACCESS-ESM1-5` | Raw annual | 1.99 | $+0.16$ | $+0.26$ | $+0.43$ | $+0.50$ | $+0.71$ | $+0.73$ | $+0.74$ | $+1.00$ | $+0.248$ |
| `CESM2` | Raw annual | 2.05 | $+0.13$ | $+0.13$ | $+0.31$ | $+0.35$ | $+0.35$ | $+0.38$ | $+0.39$ | — | $+0.108$ |
| `EC-Earth3-ESM-1` | Raw annual | 2.00 | $+0.23$ | $+0.21$ | $+0.29$ | $+0.27$ | $+0.23$ | $+0.27$ | $+0.22$ | $+0.36$ | $+0.012$ |
| `GFDL-ESM2M` | Raw annual | 2.11 | $+0.17$ | $+0.25$ | $+0.41$ | $+0.34$ | $+0.39$ | $+0.28$ | — | — | $+0.005$ |
| `GISSE2.1-G-CC2` | Raw annual | 2.09 | $+0.04$ | $+0.11$ | $+0.14$ | $+0.38$ | $+0.50$ | $+0.55$ | $+0.62$ | — | $+0.244$ |
| `IPSL-CM6-ESMCO2` | Raw annual | 2.04 | $+0.12$ | $+0.27$ | $+0.23$ | $+0.20$ | $+0.32$ | $+0.39$ | $+0.30$ | — | $+0.068$ |
| `MIROC-ES2L` | Raw annual | 1.95 | $+0.16$ | $+0.21$ | $+0.20$ | $+0.23$ | $+0.33$ | $+0.32$ | $+0.32$ | — | $+0.072$ |
| `NorESM2-LM` | Raw annual | 2.05 | $+0.18$ | $+0.21$ | $+0.26$ | $+0.37$ | $+0.60$ | $+1.00$ | $+1.12$ | — | $+0.384$ |
| `UKESM1-2` | Raw annual | 2.02 | $+0.19$ | $+0.35$ | $+0.49$ | $+0.59$ | $+0.68$ | $+0.70$ | $+0.76$ | $+0.99$ | $+0.177$ |
| `CNRM-ESM2-2`† | Figs. 3b & 4c | 2.05 | $+0.07$ | $+0.06$ | $+0.22$ | $+0.02$ | $+0.16$ | $+0.12$ | $+0.09$ | — | $+0.015$ |

†Reconstructed from LOWESS-smoothed Jones et al. (2026) Figs. 3(b) & 4(c); individual horizon values carry end-to-end RMS uncertainty $\pm 0.032\text{–}0.050$ K (Table 6c–6d), replaceable with exact raw annual values via `--cnrm-csv`.

**Protocol & definition sensitivity (9-model exact raw-annual and 10-model common-filter / figure-reconstructed):**

| Definition | Ensemble | Year 50 [K] | Year 150 [K] | Year 250 [K] (range; $>0$) |
|---|---|---:|---:|---|
| **`31c_eval31_nodrift` (PRIMARY raw-annual)** | **$n=9$ raw** | **$+0.222 \pm 0.073$** ($9/9$) | **$+0.360 \pm 0.124$** ($9/9$) | **$+0.514 \pm 0.252$** ($[+0.27, +1.00]$; $9/9$) |
| `31c_eval31_piDrift` (linear piControl drift removed) | $n=9$ raw | $+0.222 \pm 0.073$ | $+0.360 \pm 0.124$ | $+0.514 \pm 0.252$ ($9/9$) |
| `31c_eval21_nodrift` | $n=9$ raw | $+0.212 \pm 0.061$ | $+0.365 \pm 0.132$ | $+0.530 \pm 0.267$ ($9/9$) |
| `31c_eval11_nodrift` | $n=9$ raw | $+0.216 \pm 0.086$ | $+0.372 \pm 0.135$ | $+0.521 \pm 0.268$ ($9/9$) |
| `31b_eval31_nodrift` | $n=9$ raw | $+0.252 \pm 0.117$ | $+0.389 \pm 0.144$ | $+0.544 \pm 0.263$ ($9/9$) |
| `20f_eval21_nodrift` (Gibbs-like) | $n=9$ raw | $+0.158 \pm 0.063$ | $+0.311 \pm 0.139$ | $+0.477 \pm 0.250$ ($9/9$) |
| `11f_eval21_nodrift` | $n=9$ raw | $+0.209 \pm 0.083$ | $+0.362 \pm 0.130$ | $+0.528 \pm 0.244$ ($9/9$) |
| `yr0_eval31_nodrift` (single-year baseline) | $n=9$ raw | $+0.247 \pm 0.208$ | $+0.384 \pm 0.189$ | $+0.539 \pm 0.217$ ($9/9$) |
| **Exact Fig. 4c LOWESS (`frac=0.20, it=3`, unif $\le 300$-yr)** | **$n=10$** | **$+0.193 \pm 0.109$** ($9/10$) | **$+0.325 \pm 0.191$** ($9/10$) | **$+0.471 \pm 0.289$** ($[+0.05, +0.99]$; $10/10$) |
| `31c_eval31_nodrift` (figure-reconstructed `CNRM`) | $n=10$† | $+0.206 \pm 0.087$ | $+0.326 \pm 0.159$ | $+0.475 \pm 0.268$ ($[+0.12, +1.00]$) |
| `31b_eval31_nodrift` (figure-reconstructed `CNRM`) | $n=10$† | $+0.245 \pm 0.112$ | $+0.365 \pm 0.155$ | $+0.515 \pm 0.264$ ($[+0.25, +1.05]$) |
| `20f_eval21_nodrift` (figure-reconstructed `CNRM`) | $n=10$† | $+0.140 \pm 0.082$ | $+0.275 \pm 0.175$ | $+0.434 \pm 0.271$ ($[+0.05, +0.92]$) |

Using a 20-yr forward baseline (`20f`) lowers the multi-model mean $\Delta\mathrm{ZEC}$ by $\approx 0.04\text{–}0.07$ K because the first 20 yr of the 4 °C branch warm faster than 2 °C; `piControl` linear drift subtraction changes nothing to 3 decimal places. Notice also that the exact apple-to-apple 10-model LOWESS comparison (`+0.471 ± 0.289 K` at yr 250) agrees within $0.004$ K with the figure-reconstructed `31c` 10-model mean (`+0.475 ± 0.268 K`).

**UKESM1.2 3-member multi-GWL internal-variability validation** (`UKESM_TIPMIP_analysis`, 20-yr forward baseline, 20-yr centered eval window):
- 1.5 K: $Z_{50} = +0.043 \pm 0.169$, $Z_{150} = +0.046 \pm 0.176$, $Z_{250} = +0.124 \pm 0.106$ K
- 2.0 K: $Z_{50} = +0.109 \pm 0.127$, $Z_{150} = +0.075 \pm 0.150$, $Z_{250} = +0.129 \pm 0.117$ K
- 3.0 K: $Z_{50} = +0.095 \pm 0.035$, $Z_{150} = +0.380 \pm 0.074$, $Z_{250} = +0.539 \pm 0.173$ K
- 4.0 K: $Z_{50} = +0.215 \pm 0.037$, $Z_{150} = +0.474 \pm 0.059$, $Z_{250} = +0.633 \pm 0.062$ K
- 5.0 K: $Z_{50} = +0.105 \pm 0.113$, $Z_{150} = +0.384 \pm 0.179$, $Z_{250} = +0.565 \pm 0.142$ K
The 3-member mean $\Delta\mathrm{ZEC}_{250}(4\mathrm{K}-2\mathrm{K}) = +0.504$ K under `20f` (secant slope $+0.252\ \mathrm{K\,K^{-1}}$; single-pair IV SD $= 0.133$ K vs. conservative `piControl` estimate $0.239$ K, non-overlapping $0.252$ K). Stitched under our exact primary **`31c` definition** (pairing each ramp `cx209`/`cw988`/`cw989` to its 2 K/4 K branches by `co2_GtC` continuity), the 3-member mean is $+0.155 \pm 0.173$ K (yr 50), $+0.329 \pm 0.143$ K (yr 100), $+0.432 \pm 0.138$ K (yr 150), $+0.472 \pm 0.183$ K (yr 200), and **$+0.561 \pm 0.125$ K** (members $+0.702, +0.463, +0.517$ K; independent-pair SD $0.145$ K) at yr 250 — placing the single TIPMIP member (`cy838`/`cz376`, $+0.702$ K) within $1\sigma$ of the 3-member mean, shifting the 9-model yr-250 mean by only $-0.016$ K (to $+0.499$ K) if substituted, and illustrating from a coupled initial-condition ensemble how a high-IV realization can dip slightly negative early (member 3 reaches $-0.075$ K at yr 30 before rising to $+0.517$ K at yr 250). Piecewise slopes across warming levels are strongly non-linear ($+0.010\ \mathrm{K\,K^{-1}}$ for $1.5 \to 2.0$ K, $+0.410$ for $2.0 \to 3.0$ K, $+0.094$ for $3.0 \to 4.0$ K, and $-0.068\ \mathrm{K\,K^{-1}}$ for $4.0 \to 5.0$ K, slightly non-monotonic above 4 K), underscoring that $S_{250}$ in Table 1a/1c is a 2–4 °C secant slope rather than a linear law valid outside that interval.

---

## 4. Two-Layer Energy-Balance Model Decomposition (Nine Raw-Annual Models Only)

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

*Structural interpretation and driver crossover:* Note the sign shift of the residual between Variant A ($-0.066$ K) and Variant B ($+0.142$ K). Variant B fits $\lambda_0$ directly to the transient TIPMIP ramp+branches, yielding systematically stronger damping ($\lambda_{\rm TIPMIP}$ is $0.10\text{–}0.55\ \mathrm{W\,m^{-2}\,K^{-1}}$ more negative than CMIP6 `abrupt-4xCO2` $\lambda_0$, reflecting the stronger transient pattern effect and/or forcing-definition difference). Crucially, the dominant ensemble-mean driver undergoes a clear **decadal-to-centennial crossover**: over the first half-century, weaker CO₂ drawdown ($\Delta T_{\rm carb}$) is actually the larger term (yr 50: $+0.128$ vs. $+0.091$ K in Variant A; $+0.116$ vs. $+0.076$ K in `A-150`; $+0.106$ vs. $+0.054$ K in Variant B), before plateauing near $+0.15\text{–}0.19$ K by year 150, whereas lagged deep-ocean thermal commitment ($\Delta T_{\rm therm}$) overtakes $\Delta T_{\rm carb}$ at **year 87** (Variant A), **year 100** (`A-150`), or **year 138** (Variant B) and continues rising steadily across centuries 2–5. Regardless of parameterization, across the 9 modeled ESMs **$\Delta T_{\rm therm}$ is the largest single positive term at year 250 across all variants ($+0.23$ to $+0.44$ K)** — and remains strictly larger than $\Delta T_{\rm carb}$ under every single leave-one-out exclusion (Variant A LOO $\Delta T_{\rm therm} \in [+0.320, +0.432]$ K vs. $\Delta T_{\rm carb} \in [+0.160, +0.229]$ K; `A-150` LOO $[+0.263, +0.332]$ vs. $[+0.153, +0.203]$ K), when simultaneously excluding `NorESM2-LM` and the CMIP5 surrogate `GFDL-ESM2M` ($n=7$: `A-150` $+0.304$ vs. $+0.144$ K, residual $+0.031$ K), and on the 5 exact/sibling CMIP6 matches alone ($n=5$: `A-150` $+0.394$ vs. $+0.191$ K, residual $+0.044$ K) — while **$\Delta T_{\rm nonlog}$ is consistently negative ($-0.057$ to $-0.075$ K)** because Meinshausen/Etminan radiative sensitivity $dF/d\ln C$ rises by $\sim 8\text{–}10\%$ from $C_{2,0}$ to $C_{4,0}$, making drawdown slightly more cooling at 4 °C. Across the 3 long runs extending to year 480 (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`), Variant A $\Delta T_{\rm therm}$ rises to $+0.451 \pm 0.394$ K (vs. $\Delta T_{\rm carb} = +0.134 \pm 0.213$ K), while the constant-$\lambda_0$ residual grows from $+0.081$ K (yr 300) to $+0.199 \pm 0.382$ K (yr 480; led by `UKESM1-2` $+0.539$ K and `EC-Earth3-ESM-1` $+0.274$ K), highlighting the growing role of multi-century feedback/pattern-effect changes and deep-ocean heat-capacity calibration beyond year 250. Mechanistically, under uniform 150-yr fits (`A-150`, avoiding `NorESM2-LM`'s bound-hitting 500-yr $\tau_{\rm slow} = 1144$ yr), the two-layer EBM eigenmodes have $\tau_{\rm fast} = 3.9 \pm 1.3$ yr and slow deep-ocean equilibration $\tau_{\rm slow} = 248 \pm 91$ yr ($165\text{–}392$ yr across 8 models; $89$ yr in shallow `EC-Earth3-Veg`), so only $48\text{–}82\%$ of the asymptotic constant-forcing thermal commitment difference $\Delta T_{\rm therm}(\infty)$ is realized by year 250 across those 8 models (ratio of 9-model means $+0.300 / +0.487\ \mathrm{K} = 61.6\%$; rising by year 480 to $83.0\%$ in `ACCESS-ESM1-5` and $94.6\%$ in `UKESM1-2`).

### Table 3. Per-model year-250 decomposition (Variant A, 9 models) and CMIP6 EBM parameters (plus figure-reconstructed `CNRM-ESM2-2` ESM row)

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

\*`GFDL-ESM4` CMIP6 surrogate. †Hits optimization bounds $C_{\rm ml}=4.0, \varepsilon=2.2$ due to strong fast/slow pattern effect in 500-yr `abrupt-4xCO2`; see Variant `A-nrfix` and `A-150` sensitivities above. ‡`lag188` estimate from 250-yr `esm-piControl`. §`CNRM-ESM2-2` ESM ZEC values are reconstructed from Jones et al. (2026) Figs. 3(b) & 4(c) ($\pm 0.049$ K end-to-end RMS), and IV SD is calibrated from Fig. 3(b) `piControl` LOWESS SD ($0.094$ K); EBM attribution covers the 9 raw-annual models above only.

---

## 5. Independent Ocean Heat Uptake, Carbon Budget, AMOC, and Williams (2025) Diagnostics (Nine Raw-Annual Models Only)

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

## 6. Convergence Tests, Figure-Reconstruction Validation, and `LOWESS -> 31c` Resolution Limits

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

### Table 6c. Blind 8-model horizon validation of `LOWESS(frac=0.20, it=3) -> stitched 31c` reconstruction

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

Pure PNG pixel-digitization error of $\Delta\mathrm{ZEC}$ across all 8 overlapping ESMs in Fig. 4(c) relative to exact `LOWESS(frac=0.20, it=3)` is **RMS $= 0.0125$ K** (max $0.0332$ K over 40 sampled points at yr 50–250). For `31b` and `20f`, 8-model `LOWESS`-reconstruction RMS at yr (50, 150, 250) is $(0.025, 0.017, 0.020)$ K and $(0.050, 0.055, 0.030)$ K respectively.

### Table 6d. Why `LOWESS(frac=0.20, it=3)` cannot resolve single-model `31c` integer-year zero-crossings or trough depth (operator analysis + blind 8-model continuous-year test, yr 20–254)

On $n = 300$ years (interior rows 15–284), the linear `LOWESS(frac=0.20)` operator retains only **9 singular values $> 0.5$**, **15 $> 0.1$**, and **33 $> 0.01$** (trace effective rank $\sum \sigma_i = \mathbf{9.56}$), compared with **11 $> 0.5$**, **37 $> 0.1$**, and **249 $> 0.01$** (effective rank $\mathbf{21.19}$) for the 31-year centered boxcar (`31c`). Its sinusoidal gain relative to `31c` drops from $0.975$ ($P = 200$ yr) and $0.886$ ($P = 100$ yr) to **$0.705$ at $P = 60$ yr**, **$0.590$ at $P = 50$ yr**, **$0.337$ at $P = 40$ yr**, and **$-0.040$ (complete nulling) at $P = 35$ yr**. Applied blindly (with zero PNG pixel noise) to all 8 overlapping raw-annual ESMs over years 20–254:

| Model | Continuous RMS (yr 20–254) [K] | Max $\lvert\text{err}\rvert$ [K] (yr) | Interior trough shallowing [K]* | Peak damping [K]* | Shallow dip-width error ($\theta=\min+0.035$ K) [yr] |
|---|---:|---:|---:|---:|---:|
| `ACCESS-ESM1-5` | $0.0323$ | $0.0876$ (69) | $+0.0251$ | $+0.0562$ | $27 \to 5$ ($-22$) |
| `CESM2` | $0.0209$ | $0.0476$ (161) | $-0.0010$ | $+0.0386$ | $29 \to 33$ ($+4$) |
| `EC-Earth3-ESM-1` | $0.0509$ | $0.0919$ (92) | $-0.0156$ | $+0.0678$ | $15 \to 42$ ($+27$) |
| `GFDL-ESM2M` | $0.0187$ | $0.0442$ (67) | $-0.0236$ | $+0.0078$ | $9 \to 12$ ($+3$) |
| `GISSE2.1-G-CC2` | $0.0214$ | $0.0439$ (246) | $+0.0389$ | $-0.0005$ | $35 \to 0$ ($-35$) |
| `MIROC-ES2L` | $0.0180$ | $0.0480$ (251) | $-0.0048$ | $+0.0336$ | $28 \to 37$ ($+9$) |
| `NorESM2-LM` | $0.0207$ | $0.0700$ (23) | $+0.0313$ | $+0.0037$ | $16 \to 12$ ($-4$) |
| `UKESM1-2` | $0.0274$ | $0.0658$ (240) | $-0.0033$ | $+0.0272$ | $42 \to 27$ ($-15$) |
| **8-model summary** | **mean $0.0263$** | **$0.044\text{–}0.092$** | **up to $+0.0389$** | **mean $+0.0293$** | **$-35$ to $+27$ yr** |

*Detrended over interior years 50–230 (`positive` trough shallowing = LOWESS trough is less deep than exact `31c`; `positive` peak damping = LOWESS peak is lower than exact `31c`). **Three-way error separation:** Splitting the continuous `LOWESS -> 31c` reconstruction error orthogonally across the 8 overlapping ESMs shows nearly equal contributions from (i) **cessation baseline-stitching error** (pooled RMS $0.0190$ K, reaching $0.0444$ K in high-IV `EC-Earth3-ESM-1`), (ii) **evaluation-window passband mismatch** (pooled RMS $0.0200$ K; corroborated independently on unforced 300-yr `esm-piControl` pairs across all 8 long-`piControl` ESMs: mean passband RMS $0.0175$ K, range $0.0139\text{–}0.0221$ K, worst-window max $0.0796$ K), and (iii) **pure PNG pixel digitization** (RMS $0.0125$ K), giving quadrature three-way RMS $0.0303$ K (combined pure-LOWESS RMS $0.0282$ K, correlating significantly with single-member `piControl` IV at $r = +0.730, p = 0.0399$). This proves why figure digitization supports 10-model ensemble means ($\le 0.005$ K propagated error) and qualitative baseline sensitivity, but cannot support exact integer-year `31c` sign boundaries or single-year extrema for high-IV models like `CNRM-ESM2-2`. **Constructive sub-pixel non-identifiability certificate (`verify_lowess_certificate.py`):** Even under *zero* cessation baseline-stitching error and *sub-pixel* Fig. 4(c) digitization, `LOWESS(frac=0.20)` on $n=300$ has a 271-dimensional near-nullspace ($\sigma_k < 0.015$) in which a mode with annual SD $= 0.05$ K leaves $\max_t |(L\delta)(t)| = 0.00064$ K ($0.34$ PNG pixels) yet shifts `31c` at year 138 by $\pm 0.0402$ K. Explicitly constructing two realistic annual realizations (Pair A and Pair B, annual pair-difference SD $0.168$ and $0.159$ K, inside the 9-ESM `esm-piControl` range $0.153\text{–}0.228$ K) whose exact nonlinear `LOWESS(frac=0.20, it=3)` outputs both match `CNRM-ESM2-2`'s Fig. 4(c) curve to $\mathrm{RMS} \le 0.0044$ K and agree with *each other* to $\max = 0.00153$ K ($< 1$ PNG pixel $= 0.00187$ K; $\mathrm{RMS} = 0.00056$ K) producing a $0.0836$ K `31c` swing at year 138 ($-0.0022$ vs. $-0.0858$ K), an exact sign flip at year 150 ($-0.0588$ vs. $+0.0227$ K), and a 10-year shift in the non-positive span (`127–158`, 32 yr vs. `124–145`, 22 yr). **Information-theoretic Bayes-MMSE / Wiener lower bound (`verify_lowess_certificate.py`):** Even with an *oracle* linear/Gaussian deconvolution estimator knowing each ESM's exact empirical `esm-piControl` lag-covariance matrix (exact PSD Toeplitz or AR(1)) and *zero* cessation baseline-stitching error, the minimum-possible Bayes-MMSE posterior SD of `31c` over yr 20–254 across the 9 ESMs cannot drop below $0.0068\text{–}0.0079$ K at the ideal 1-pixel raster quantization floor ($\sigma_q = 0.00187/\sqrt{12} = 0.00054$ K) or $0.0112\text{–}0.0139$ K at empirical PNG noise ($0.0125$ K; capping optimal Wiener error reduction over naive substitution at $20.9\text{–}21.7\%$, independently explaining Tikhonov's $18\text{–}19\%$ gain); scaled to `CNRM-ESM2-2`'s Fig. 3(b) variability, the Bayes-MMSE floor is $0.0101\text{–}0.0154$ K (95% max error $0.0368\text{–}0.0565$ K) at the quantization floor and $0.0158\text{–}0.0273$ K (95% max $0.0577\text{–}0.0980$ K) at empirical PNG noise, even before adding the orthogonal $0.0190$ K baseline-stitching uncertainty.

**Additional independent cross-checks:**
1. **Full end-to-end PNG-only validation (6 exact-300/500-yr overlapping ESMs):** Extracting Fig. 3(b) branch endpoints, ramp-up, vertical alignment, and Fig. 4(c) curves purely from pixels (`f03.png + f04.png` only) vs. raw annual NetCDF `31c` yields bias $+0.003, +0.008, +0.013, -0.009, +0.004$ K and total RMS **$0.044, 0.043, 0.050, 0.032, 0.049$ K** at yr 50, 100, 150, 200, 250 (propagated 10-model mean uncertainty $\le 0.005$ K).
2. **Tikhonov deconvolution & Fig. 3(b)-only / branch-timing / hyperparameter sensitivity:** Linear-operator deconvolution ($\alpha \in \{5, 20\}$) lowers 7-model evaluation RMS by $\sim 18\text{–}19\%$ ($0.0161 \to 0.0130$ K at $\alpha=5$; $0.0157 \to 0.0129$ K at $\alpha=20$) while leaving `CNRM-ESM2-2` yr 50–250 within $0.004$ K, confirming that multi-decadal variance lost to `LOWESS(0.20, it=3)` cannot be recovered stably by regularization. Independent Fig. 3(b)-only reconstruction agrees with Fig. 4(c)-aligned `CNRM-ESM2-2` to RMS $0.0131$ K (at aligned $b$) and $0.0190$ K (from Fig. 3b endpoints alone); integer branch-year combinations $(99, 195)$, $(100, 195)$, $(99, 194)$ shift `CNRM-ESM2-2` by $\le 0.0062$ K ($\le 0.0006$ K on the 10-model mean); digitization hyperparameter variation shifts values by $\le 0.0010$ K.
3. **Monte Carlo error propagation (50,000 draws of $\sigma_{\rm e2e}$):** Perturbs the 10-model year-250 mean by $\pm 0.0049$ K, SD by $\pm 0.0071$ K, and median by $\pm 0.0000$ K.
4. **Raw-annual CSV ingestion unit & CLI verification (`test_cnrm_csv_ingestion.py`):** Serializing all 9 raw-annual ESMs across wide row-0 CSV, leading-NaN-aligned CSV, semicolon/°C CSV with `#` comments, whitespace/anomaly ASCII without `piControl`, paired per-experiment year/ISO-date-column CSV with leading metadata preamble and non-numeric units sub-header, transposed row-oriented CSV, and tidy/long CSV with year-offset inference — plus three full end-to-end CLI runs (zero-flag auto-detection of `data/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv`, unequal-length 270/500-yr `GFDL-ESM2M` CSV without `piControl`, and a synthetic mid-century negative-dip CSV with `--print-summary-md` and strict RFC-8259 JSON verification), continuity-jump QC, decimal-GWL/long-duration acceptance (`GMSAT_2.0C`, `_300y`), and distractor/pre-smoothed column rejection (`esm-up2p0-gwl2p0-50y-dn2p0`, `gwl1p5`, `gwl3p0`, `gwl5p0`, `_lowess`, `_smoothed`, `_std`) — passes **948/948 assertions** with max error $3.36 \times 10^{-13}$ K.
5. **Independent non-identifiability certificate (`verify_lowess_certificate.py`):** Re-implements Cleveland `LOWESS(frac=0.20, it=3)` and the linear operator $L$ / boxcar $B_{31}$ independently of `analyze_tipmip_zec.py`, certifying (i) the 271-D linear near-nullspace bound and sub-pixel nonlinear witness pair (`max = 0.00153 K < 1 px`, `0.0836 K` yr-138 swing, yr-150 sign flip) against `analysis_outputs.json` to $< 10^{-12}$ K, and (ii) the estimator-independent Bayes-MMSE / Wiener deconvolution lower bound across all 9 ESMs' empirical PSD Toeplitz and AR(1) `esm-piControl` covariances ($0.0068\text{–}0.0079$ K at the ideal $0.54$ mK raster quantization floor; $0.0158\text{–}0.0273$ K / 95% max $0.058\text{–}0.098$ K for `CNRM-ESM2-2`-level variability at empirical PNG noise, with zero baseline error).

---

## 7. Reproduction Commands

```bash
# Primary analysis (reads data/*.json, writes analysis_outputs.json in ~24 s on 1 CPU core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default analyze_tipmip_zec.py

# Independent constructive certificate for LOWESS -> 31c non-identifiability (~2 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default verify_lowess_certificate.py

# Drop-in exact raw-annual 10-model analysis once Zenodo CSV is available locally:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default analyze_tipmip_zec.py \
    --cnrm-csv /path/to/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv \
    --cnrm-b2 99 --cnrm-b4 194 --print-summary-md

# Round-trip & CLI unit tests for raw-annual CSV ingestion (948 assertions):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default test_cnrm_csv_ingestion.py

# Optional regeneration of data/cnrm_esm2_2_jones2026_digitized.json from open-access GMD Figs. 3-4:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default digitize_jones2026_cnrm.py
```

Uses only `numpy`, `scipy`, `Pillow` (for optional PNG regeneration), and the compact JSON datasets in `data/`.
