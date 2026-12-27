# Basin-Wide Amazon Forest Stability Under Weakened Atlantic Overturning (PC-005192)

## 1. Executive Summary & Answer to the Open Question

**Question (`still_open`):** *Does increased dry-season rainfall in the south and the moisture it supplies elsewhere offset the effect of drying in the north under an AMOC slowdown or shutdown, when other drivers such as warming and land-use change are held comparable?*

**Answer (conditional, model-based partial result at fixed CO₂, background warming, and land use; single-GCM/fixed-wind `weakest_step` stated explicitly):**

1. **Southern-sourced recycled moisture (`S → N` across 5°S) does NOT fully offset northern drying in any tested scenario, season, dividing latitude, or ET elasticity.** Across two independent monthly moisture-recycling networks — Wunderling et al. (2026) SSP2-4.5 2020s (416 cells, ~0.94°×1.25°, `lat ∈ [−20.26°, +5.18°]`) and mass-reconciled UTrack ERA5 2008–2016 (Tuinenburg et al. 2020) — **moisture recycling across 5°S is strongly asymmetric southward**: `S → N` carries **2.96%** of southern ET annually (**4.92%–5.68%** in May–Sep, **0.26%–0.94%** in Dec–Feb), whereas `N → S` carries **21.18%–24.35%** annually (**42.65%–45.10%** in Dec–Feb). Total basin moisture retention is systematically larger in the north (`e_N = 0.517` vs `e_S = 0.382` in W26; `0.618` vs `0.399` in UTrack-recon 416; `0.794` vs `0.511` on the 802-cell Greater Amazon box). Under our exact two-region Neumann criterion, fully offsetting northern drying via `S → N` export requires **`δV_S / |δV_N| ≥ 55.7×`** annually (**`38.3×`** in May–Sep, **`21.9×`** even at `β_E = 1.0`).
   - **Dry-season (May–Sep) and annual offsets in the Högner-anchored scenario (`Hogner_8Sv_vs_CESM_N`):**
     * In **Wunderling 2026**, `S → N` offsets **10.91% of May–Sep** northern external drying (**5.57% annually**) at `β_E = 0.5`, **28.24% in May–Sep** (**14.42% annually**) at the physical upper bound `β_E = 1.0`, and **8.97% in May–Sep** (**4.58% annually**) under Fu–Budyko elasticity. Including soil-moisture carry-over (`τ = 1, 3 mo` at `β_E = 0.5`) lowers the May–Sep offset from **10.91% → 8.78% → 5.69%** (annual **5.57% → 4.71% → 3.56%**).
     * In **mass-reconciled UTrack ERA5**, `S → N` offsets **14.18% in May–Sep** (**7.24% annually**) at `β_E = 0.5`, **42.11% in May–Sep** (**21.51% annually**) at `β_E = 1.0`, and **11.97% in May–Sep** (**6.12% annually**) under Fu–Budyko.
   - **Spatially resolved monthly CESM1.0.5 collapse (`CESM_full_monthly_add` / `hyb`):** `S → N` offsets **4.46%–6.13%** (W26) or **9.08%–11.20%** (UTrack) of annual northern drying at `β_E = 0.5` (**9.34%–14.47%** W26 / **25.74%–34.04%** UTrack at `β_E = 1.0`). During CESM1.0.5's shifted equatorial dry season (`DJF`, when northern Amazonia loses `−295` to `−305 mm`), `S → N` is **−0.98% to −0.21%** (no relief), while in May–Sep CESM1.0.5 externally wets northern Amazonia inside `≤ 5.18°N` even as the Guiana Shield (`+5°..+9°N`) collapses to `0.29×`. Under proportional CESM1.0.5 (`CESM_full_prop`), `S → N` offsets **−0.32% annually / −0.23% May–Sep** at `β_E = 0.5` (W26). Moreover, low-level 850 hPa winds in CESM1.0.5 rotate **−4.31° southward** (`−4.70°` north of 5°S, `V_850: −1.09 → −1.60 m s⁻¹`), further opposing `S → N` export.

2. **Net *basin-wide* forest stability under AMOC weakening switches sign across five explicitly mapped physical and modeling controls:**
   - **Spatially resolved monthly seasonality & recycling-efficiency rectification:** Driving all 416 cells directly with spatially resolved monthly CESM1.0.5 precipitation (rather than extrapolating the single Region 2 box `[−8°, +2°N] × [−70°, −60°W]`) shows strong spatial heterogeneity: Region 2 (`n = 90`, `DJF 0.35×`, `JAS 2.38×`), East Amazon (`n = 66`, `DJF 0.52×`, `JAS 4.56×`), and Far North (`n = 16`, `DJF 0.36×`) undergo strong boreal-winter collapse, NW Amazon (`n = 66`) shifts more weakly (`DJF 0.77×`), and South Amazon (`lat ≤ −8°S, n = 181`) exhibits strong dry-season wetting (`MJJAS 1.60×`, `S ΔMCWD = −72` to `−81 mm` externally). Because moisture recycling is ~5× stronger in DJF (`ρ(R_m) = 0.48–0.55`) than in JAS (`0.075–0.155`), uniform `β_E = 0.5` triggers strong recycling-efficiency rectification, flipping basin-mean `ΔP` from **`+17.6` (`R_OFF`) to `−59.5 mm yr⁻¹`** (`CESM_full_monthly_add`, clipped `−45.2`) and from **`+19.2` to `−62.1 mm yr⁻¹`** (`CESM_full_monthly_hyb`, clipped `−59.9`), while worsening northern `ΔMCWD` to **`+88.5`** and **`+146.8 mm`**.
   - **Ecological resilience framework (local climate adaptation vs universal basin-wide climate thresholds) inside `≤ 5.18°N`:**
     * In the **extended bidirectional Wunderling (2026) 416-cell local-adaptation cusp network** (exact `t → ∞` Tarski fixed point, residual `≤ 4.55×10⁻¹³`), spatially resolved monthly CESM1.0.5 collapse drives **substantial basin-wide tipping amplified by recycling**: **`13.92%` (`R_OFF`) → `25.45%` (`FULL_b0.5`, `N = 53.21%`, `S = 6.32%`, `casc = 8.00%`; `19.17%` Budyko; `35.59%` UTrack; `23.79%` 100-yr window)** for direct additive monthly forcing (`CESM_full_monthly_add`), and **`15.22% → 39.09%`** (`N = 76.02%`, `S = 13.63%`, `casc = 14.43%`; `26.25%` Budyko; `49.77%` UTrack) for annual-matched hybrid multiplicative/additive forcing (`CESM_full_monthly_hyb`). Even with a `350 mm` ecological `MCWD_crit` floor, tipping jumps **`4.50% → 22.88%`** (`add`) and **`5.91% → 35.94%`** (`hyb`). Limiting the Region 2 ratio strictly to the 90 cells inside that box (`CESM_R2_box_only`) lowers tipping to **`8.35% → 17.99%`** (`12.71%` Budyko), confirming why spatially resolved forcing matters. Proportional `CESM_full_prop` tips **`0.44% → 2.57%`** (`8.13%` UTrack), and partial proportional or Högner `≤ 8 Sv` dipoles give **`0.00%`** tipping (a 0%-baseline tipping metric cannot resolve sub-zero stabilization).
     * In the **MODIS-calibrated 2D tree-cover + wildfire + dynamic recycling model** (rebuilt on full-covariance empirical Flores et al. 2024 MODIS VCF KDE potentials from 287,483 no-deforestation observations with calibrated JD2026 Lévy jump scale `σ_jump = 1.25×10⁻⁴`; baseline validated against Wunderling 2015 forest cover `82.1%` / `16.2% < 60%`: model deterministic `T₀ = 79.1%`, stochastic baseline **`4.78%` degraded** [`MAP_ON`, `S = 5.99%`, `r = 0.403`] and **`10.23%` degraded** [`MCWD_ON`, `S = 13.93%`, `r = 0.472`]), **southern dry-season relief (`S ΔMCWD(E=100) = −83` to `−96 mm`, hydrological `−74` to `−84 mm`) offsets or slightly outweighs northern fire-driven losses inside `≤ 5.18°N` under universal basin-wide climate thresholds**: `CESM_full_monthly_add` gives **`Δdeg = −2.02 ± 0.11%`** (`MCWD_ON`, `N = +1.57%`, `S = −4.54%`; `MAP_ON = −0.33 ± 0.08%`), `CESM_full_monthly_hyb` gives **`−0.38 ± 0.13%`** (`MCWD_ON`, `N = +5.02%`, `S = −4.18%`; `MAP_ON = +0.29 ± 0.09%`, flipping positive from `MAP_OFF = −0.53%`), `CESM_full_prop` gives **`−1.75 ± 0.12%`**, and `Hogner_8Sv_vs_CESM_N` gives **`−1.87 ± 0.09%`**. Moisture recycling consistently erodes the southern buffer toward destabilization (shifting `Δdeg` by **`+1.11 pp`** on `add` and **`+1.97 pp`** on `hyb`, and up to **`+4.90 pp`** at higher fire scale `σ_HI = 10⁻³`), but does not produce large net basin-wide degradation inside `≤ 5.18°N` once the baseline is calibrated and southern dry-season wetting is included.
   - **Domain northern boundary (`+5°N → +9°N`):** Extending from the `≤ 5.18°N` hydrographic basin across the Greater Amazon + Guiana Shield (`−20°S` to `+9°N`, 802 UTrack cells) captures severe year-round northern drying (`+5°..+9°N`: `−497 mm yr⁻¹`, `MJJAS 0.29×`) and flips annual basin-mean `ΔP` negative: **`−34.9 mm yr⁻¹` (`β_E = 0`) → `−46.5` (`β_E = 0.2`) → `−73.3` (`β_E = 0.5`) → `−177.0 mm yr⁻¹` (`β_E = 1.0`)** (at `+6°N`, recycling flips `+13.6` to **`−1.3 mm yr⁻¹`**). On the same 802-cell CESM1.0.5 + UTrack domain, extending from `+5°N` to `+9°N` raises deterministic MODIS-KDE forest loss (`T < 0.60`) from `3.08% → 5.00%` (`+5°N`, `R_OFF → β=0.5`) to **`8.77% → 11.08%`** (`+9°N`), and in the full stochastic fire+recycling MODIS-KDE model (`σ_JD`, `MCWD_ON`, `n_mc = 50` CRN) flips `R_OFF` from `−1.58 ± 0.14%` (`+5°N`) to **`+2.60 ± 0.14%`** (`+9°N`) while `R_ON (β_E = 0.5)` rises from **`+4.04 ± 0.18%`** (`+5°N`) to **`+8.50 ± 0.16%`** (`+9°N`).
   - **ET-elasticity seasonality (`β_S / β_N`):** Under equal elasticity (`β_S = β_N`), `e_N > e_S` ensures recycling strictly worsens basin-mean `ΔP` (`δV_S / |δV_N| ≥ 1.078` annually). Under our Fu–Budyko proxy (`β_MJJAS,S ≈ 0.87 >> β_DJF ≈ 0.21`), southern dry-season wetting receives higher ET elasticity and lifts spatially resolved CESM1.0.5 basin `ΔP` positive (**`+57.2` to `+64.0 mm yr⁻¹`** at `1.15× PET`, remaining `+44.4` to `+57.7 mm yr⁻¹` even at `2.0× PET`), while northern `ΔMCWD` still worsens by **`+65.7` to `+103.5 mm`** and Part 2 tipping remains **`19.17%–26.25%`**.
   - **Amplitude of AMOC weakening:** Partial `≤ 8 Sv` proportional or Högner dipoles produce `0.00%` tipping in Part 2 and modest net stabilization (`−1.3%` to `−1.9%`) in calibrated Part 3; spatially resolved half-collapse (`CESM_half_monthly_add`) already tips **`6.56%`** (`N = 16.08%`) in Part 2 while giving `−2.61%` in Part 3.

**Bottom line:** Within the fixed-CO₂, fixed-land-use models tested here, *southern dry-season wetting and the recycled moisture it exports northward do not fully offset northern drying* (reaching `10.9%–14.2%` in May–Sep at `β_E = 0.5` and `28.2%–42.1%` at the physical upper bound `β_E = 1.0` in Högner-anchored dipoles, and `< 1%` during CESM1.0.5's shifted DJF northern dry season). Across the *basin as a whole*, whether southern wetting offsets northern loss depends strongly on ecological resilience structure and domain extent: inside `≤ 5.18°N`, a local-adaptation cusp network shows strong net destabilization (`25.5%–39.1%` tipped with spatially resolved monthly CESM1.0.5 and recycling), whereas a MODIS-calibrated universal-threshold tree-cover and fire model shows near-neutral to slight net stabilization (`−2.02%` to `−0.38%`) despite recycling eroding `1.1–2.0 pp` of the southern buffer; extending across the Greater Amazon + Guiana Shield (`+6°..+9°N`) shifts both hydrological balance and universal-threshold forest cover strongly negative.

---

## 2. Open Data Sources & Provenance

All datasets were downloaded directly from public repositories (HTTP 200, no authentication):

1. **CESM1.0.5 AMOC-on vs AMOC-off coupled GCM output:**
   - **van Westen, Kliphuis & Dijkstra (2024)**, *Science Advances* `10.1126/sciadv.adk1189`, GitHub `RenevanWesten/SA-AMOC-Collapse/Data/CESM/`: `AMOC_transport_depth_0-1000m.nc` (yr `1–50`: **`16.03 ± 0.81 Sv`**, yr `2151–2200`: **`−0.19 ± 0.62 Sv`**, `ΔΨ = −16.22 Sv`), annual 50-yr `PREC_EVAP`, `TEMP_2m_PSL`, `Z3_UV_850_hPa` (Andes masked where `|U|,|V| ≥ 100 m s⁻¹`), `ITCZ` (`−75°..−50°W` centroid shifts **`−2.79°`** southward: `−2.65°S → −5.44°S`), and Region 2 monthly climatology `Climatology_regions_year_0001-0050.nc` / `2151-2200.nc` (`[−8°, +2°N] × [−70°, −60°W]`). On the 416 Wunderling cells: `P₀ = 1864.9 mm yr⁻¹`, `ΔP = +17.6 mm yr⁻¹ (+0.94%)`, `ΔE = +10.8 mm yr⁻¹`, `ΔT = −0.43 K`, drying area `39.0%` / wetting area `61.0%`.
   - **Spatially resolved monthly CESM1.0.5 precipitation** from **Jacques-Dumas & Dijkstra (2026)**, GitHub `ValerianJD/Codes_Amazon_AMOC/Amazon_model/` (`PREC_Amazon_year_0001-0100.nc` and `PREC_Amazon_year_2101-2200.nc`, `1200 × 30 × 25`, `lat ∈ [−33.16°, +21.79°]`, `lon ∈ [−90°, −30°]`, `mm day⁻¹`, converted with calendar days `[31,28,31,30,31,30,31,31,30,31,30,31]`). Years `1–50` and `2151–2200` match van Westen et al. (2024)'s annual `PREC_EVAP` anomaly on the 416 cells to **`r = 0.9999999999999999`** (max diff `0.44 mm yr⁻¹` from `365` vs `365.25` days). Full 100-yr means (yr `1–100` vs `2101–2200`) are retained as a sampling-window sensitivity check.
2. **Wunderling et al. (2026) Amazon 416-cell hydrological baseline, moisture-recycling network & present-day forest cover** — *Nature* 654, 114–120 (`10.1038/s41586-026-10456-0`), Figshare `10.6084/m9.figshare.28191128` (`amazon_code.zip`):
   - 416 cells (`lat ∈ [−20.26°, +5.18°]`, `lon ∈ [−78.75°, −50.00°]`, `0.9424° × 1.25°`), `hydrological_year_average_conditions` (area-weighted `P = 1966.1 mm yr⁻¹`, `E = 1165.2 mm yr⁻¹`, Oct–Sep hydrological year), `scenario_ssp245_decade2020_month01..12.nc` (`R_2020 = M_2020/E_2020`; cross-checked vs `ssp126_decade2090`, `r = 0.9799`), and `100` Beta(2.53, 2.53) adaptive-capacity samples on `[0.75, 1.25]`.
   - `deforestation_data/ssp_scenarios/forest_cover_scenarios_amazon_ssp245_2015-2099.nc`: present-day 416-cell forest cover for 2015 (**basin mean `82.07%`**, `N = 89.24%`, `S = 77.13%`; `< 60%` area = **`16.15%`**, `N = 7.74%`, `S = 21.95%`) and 2020 (`81.53%`, `< 60%` = `16.63%`).
3. **UTrack ERA5 2008–2016 1.0° Lagrangian moisture-recycling database** — Tuinenburg, Theeuwen & Staal (2020), *ESSD* 12, 3177–3188, PANGAEA `10.1594/PANGAEA.912710` (CC-BY-4.0): all 12 monthly 1.0° files decoded via `exp(−0.1 × raw)` with global row normalization, sliced to `[−22°, +12°] × [−82°, −46°]` (1295 cells; South America retention `0.522` in Aug to `0.797` in Nov), and mass-reconciled (`∑_j M_ij ≤ 0.90 P_i`, `∑_i M_ij ≤ E_j`), giving annual flow ratio **`1.119`** vs W26, `imp/P = 0.314`, and matrix correlation **`r = 0.7388`**.
4. **Flores et al. (2024) MODIS VCF no-deforestation Amazon observations & ERA5 vegetation cover** — via `ValerianJD/Codes_Amazon_AMOC/Amazon_model/`: `Dataframe_treecover_map_no-deforestation_1pc-sample.txt` and `Dataframe_treecover_mcwd_no-deforestation_1pc-sample.txt` (**287,483** MODIS VCF Amazon observations of tree cover vs MAP and MCWD), plus `Tree_cover_region_1..4.nc` (ERA5 2014–2024 high vegetation cover `cvh`: `0.976` and `0.947` in northern Regions 1–2; `0.737` and `0.734` in southern Regions 3–4).
5. **Literature directly consulted:** Högner et al. (2025), *Environ. Res. Lett.* 20, 074026 (`+4.8%/Sv` May–Sep Southern AR `< 5°S`); Akabane et al. (2024), *Nature Geoscience* 17, 1284–1290 (HS1 paleo + CCSM3 northern destabilization); Jacques-Dumas & Dijkstra (2026), `arXiv:2508.13383v2` (5-box AMOC + 1D MODIS-KDE Amazon PDE, `α=0.5, β=−1` Lévy fires, no moisture recycling); Flores et al. (2024), *Nature* 626, 555–564; Wunderling et al. (2024), *ESD* 15, 41–77. *(Multi-model NAHosMIP archives on Zenodo returned HTTP 403 and CEDA requires registration; neither was bypassed.)*

---

## 3. Part 1: Exact Linear-Response Theory, Spatially Resolved Monthly CESM1.0.5 Audit & Dry-Season Offsets (`code/01_moisture_recycling_analysis.py`)

### 3.1 Linear Moisture-Recycling Operator & Two-Region Sign-Reversal Criterion
Let $R_m(i,j)$ be the fraction of evaporation from cell $j$ that precipitates in cell $i$ during month $m$ ($\Delta P^{\text{rec}}_{i,m} = \sum_j R_m(i,j) \Delta E_{j,m}$). With ET-to-P elasticity $\beta_{E,j,m} = \partial E_{j,m}/\partial P_{j,m} \in [0, 1]$ and exogenous AMOC forcing $\Delta P^{\text{ext}}_m$:
$$\Delta P^{\text{tot}}_m = \left(I - R_m \operatorname{diag}(\beta_{E,m})\right)^{-1} \Delta P^{\text{ext}}_m = \sum_{k=0}^{\infty} \bigl(R_m \operatorname{diag}(\beta_{E,m})\bigr)^k \Delta P^{\text{ext}}_m.$$
Spectral radii satisfy $\rho(R_m) \le 0.555$ (W26; `0.075` Aug to `0.555` Dec, annual `0.347`) and $\rho(R_m) \le 0.548$ (UTrack-recon 416; annual 802-cell `0.561`).

For a two-region dipole $(\delta_N < 0,\; \delta_S > 0)$ with effective export fractions $q_{ab} = r_{a\to b}\beta_a$:
- **Northern drying fully offset ($\Delta P^{\text{tot}}_N \ge 0$):** $\delta_S / |\delta_N| \ge (1 - q_{SS}) / q_{SN}$.
- **Net basin volume non-negative ($\Delta P^{\text{tot}}_N + \Delta P^{\text{tot}}_S \ge 0$):** $\delta_S / |\delta_N| \ge (1 - q_{SS} + q_{NS}) / (1 - q_{NN} + q_{SN})$, which exceeds $1$ (recycling worsens basin-mean $\Delta P$) iff $\beta_N e_N > \beta_S e_S$, where $e_a = r_{aN} + r_{aS}$.

### 3.2 Directional Asymmetry, Soil Carry-Over & Subregional CESM1.0.5 Seasonality Audit

| Dataset & Season (`div = 5°S`) | `r_NN` | `r_NS` (`N→S`) | `r_SN` (`S→N`) | `r_SS` | `e_N` | `e_S` | `δV_S/\|δV_N\|` offset N (`β=0.5`) | `δV_S/\|δV_N\|` basin=0 (`β=0.5`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W26 416, ANN | 0.3051 | **0.2118** | **0.0296** | 0.3528 | **0.5168** | 0.3824 | **55.7×** | **1.078** |
| W26 416, MJJAS | 0.2611 | 0.0284 | 0.0492 | 0.1164 | **0.2895** | 0.1656 | **38.3×** | **1.069** |
| W26 416, DJF | 0.2653 | **0.4265** | **0.0094** | 0.5006 | **0.6918** | 0.5099 | **160.2×** | **1.104** |
| UTrack-recon 416, ANN | 0.3741 | **0.2435** | **0.0296** | 0.3696 | **0.6175** | 0.3991 | — | — |
| UTrack-recon 416, MJJAS | 0.4031 | 0.0599 | 0.0568 | 0.1620 | **0.4630** | 0.2187 | — | — |
| UTrack-recon 416, DJF | 0.2717 | **0.4510** | **0.0026** | 0.4678 | **0.7228** | 0.4704 | — | — |
| UTrack-recon 802, ANN | 0.5716 | **0.2224** | **0.0375** | 0.4731 | **0.7940** | 0.5106 | — | — |

- Dividing-latitude checks (W26 ANN): `div = −8°S` gives `S→N = 3.61%`, `N→S = 16.79%`, thresholds `47.0×` / `1.097`; `div = 0°` gives `S→N = 1.40%`, `N→S = 30.67%`, thresholds `113.2×` / `1.036`.
- **Soil-moisture carry-over** (`Hogner_8Sv_vs_CESM_N`, W26, `β_E = 0.5`, full Neumann):
  * `τ = 0 mo`: **10.91% May–Sep** / **5.57% annual** (`+3.57 mm`);
  * `τ = 1 mo`: **8.78% May–Sep** / **4.71% annual** (`+2.88 mm` MJJAS, `+3.02 mm` annual);
  * `τ = 3 mo`: **5.69% May–Sep** / **3.56% annual** (`+1.86 mm` MJJAS, `+2.29 mm` annual).
  Lagging southern dry-season rain shifts evaporation into Oct–Dec when winds blow southward, *reducing* both May–Sep and annual `S → N` offsets.

**Spatially resolved CESM1.0.5 monthly seasonality audit (yr `1–50` vs `2151–2200`):** To verify whether CESM1.0.5 Region 2 (`[−8°, +2°N] × [−70°, −60°W]`, `n = 90`) represents the remaining `145` cells north of `−8°S` (and cells south of `−8°S`), we evaluate the spatially resolved monthly CESM1.0.5 fields by subregion (Fig. 1c):

| Subregion | `n` cells | `P_on → P_off` (`mm yr⁻¹`) | Annual `ΔP` | `DJF` ratio (`P_off/P_on`) | `MJJAS` ratio | `JAS` ratio |
|---|---:|---:|---:|---:|---:|---:|
| CESM Region 2 (`[−8,2]°N, [−70,−60]°W`) | 90 | 2099 → 1803 | −295.7 | **0.35×** | 1.57× | 2.38× |
| Outside Region 2, `lat > −8°S` (all) | 145 | 2013 → 2054 | +40.7 | **0.65×** | 1.49× | 2.12× |
| — NW Amazon (`lat > −8°S, lon < −70°W`) | 66 | 2417 → 2407 | −9.6 | **0.77×** | 1.35× | 1.45× |
| — East Amazon (`lat > −8°S, lon > −60°W`) | 66 | 1748 → 1893 | +145.5 | **0.52×** | 1.85× | **4.56×** |
| — Far North (`lat > +2°N`) | 16 | 1372 → 1173 | −199.4 | **0.36×** | 1.02× | 1.65× |
| South Amazon (`lat ≤ −8°S`) | 181 | 1622 → 1780 | +157.7 | 0.98× | **1.60×** | 1.42× |
| Guiana Shield (`+5..+9°N, −68..−52°W`) | 14 (CESM) | 796 → 299 | **−496.6** | 0.71× | **0.29×** | 0.32× |

Region 2 does *not* uniformly represent the outside-box cells: NW Amazon has a substantially weaker DJF decline (`0.77×` vs `0.35×`), East Amazon and Far North both exhibit strong DJF drops (`0.52×`, `0.36×`) alongside large eastern JAS wetting (`4.56×`), the Guiana Shield collapses year-round (`MJJAS 0.29×`), and South Amazon (`lat ≤ −8°S`) receives major dry-season wetting (`MJJAS 1.60×`) omitted by the earlier single-box extrapolation. All headline runs therefore use the **spatially resolved monthly CESM1.0.5 fields** directly, testing both direct additive monthly anomalies (`CESM_full_monthly_add`, no dry-month ratio blowup) and annual-target-matched hybrid multiplicative/additive forcing (`CESM_full_monthly_hyb`, ratio where `P_on ≥ 20 mm mo⁻¹` and additive below, zero negative cell-months before recycling).

### 3.3 Scenarios (416-Cell Basin, `div = 5°S`, Annual AND May–Sep / DJF `S→N` Offsets)

| Scenario | Elasticity (Matrix) | Basin `ΔP` unclip (`clip`, `n_neg`) | N `ΔP` / S `ΔP` | `S→N` offset N (**ANN** / **MJJAS** / **DJF**) | Basin `ΔMCWD` (N / S) |
|---|---|---:|---:|---:|---:|
| `CESM_full_prop` | `R_OFF` (W26) | +19.2 (+19.2, 0) | −130.0 / +122.1 | 0.00% / 0.00% / 0.00% | +0.3 (+10.6 / −6.7) |
| `CESM_full_prop` | `β = 0.5` (W26 / UT) | +19.6 / +14.1 | −152.7 / +138.4 | **−0.32% / −0.23%** (UT: −0.23% / −0.53%) | +0.6 (+11.3 / −6.8) |
| `CESM_full_prop` | Budyko (W26) | +19.7 (+19.7, 0) | −135.0 / +126.4 | +0.06% / 0.00% / +0.04% | +0.4 (+11.2 / −7.1) |
| **`CESM_full_monthly_add`** | `R_OFF` (W26) | +17.6 (+26.8, 96) | −117.9 / +111.0 | 0.00% / N/A* / 0.00% | −27.2 (+51.1 / −81.1) |
| **`CESM_full_monthly_add`** | `β = 0.2` (W26) | **−5.5** (+5.1, 112) | −140.3 / +87.4 | 1.69% / N/A* / −0.30% | −22.9 (+64.1 / −82.8) |
| **`CESM_full_monthly_add`** | `β = 0.5` (W26) | **−59.5** (−45.2, 140) | −186.1 / +27.7 | **4.46%** / N/A* / **−0.89%** | −13.8 (**+88.5** / −84.4) |
| **`CESM_full_monthly_add`** | `β = 0.5` (UTrack) | **−46.1** | −141.8 / +19.9 | **9.08%** / N/A* / **−0.21%** | — |
| **`CESM_full_monthly_add`** | Budyko (W26 / UT) | +57.2 / +81.5 | −67.9 / +143.4 | **10.70%** (UT 13.89%) / N/A* / −0.10% | −26.5 (**+65.7** / −90.1) |
| **`CESM_full_monthly_add`** | `β = 1.0` (W26 / UT) | **−260.3** / −237.0 | −319.5 / −219.4 | **9.34%** (UT 25.74%) / N/A* / −2.44% | +24.3 (+152.2 / −63.8) |
| **`CESM_full_monthly_hyb`** | `R_OFF` (W26) | +19.2 (+19.2, **0**) | −130.0 / +122.1 | 0.00% / N/A* / 0.00% | −9.4 (+81.6 / −72.1) |
| **`CESM_full_monthly_hyb`** | `β = 0.5` (W26 / UT) | **−62.1** (−59.9, 79) / −44.4 | −210.0 / +39.8 | **6.13%** (UT 11.20%) / N/A* / **−0.98%** | +16.4 (**+146.8** / −73.6) |
| **`CESM_full_monthly_hyb`** | Budyko (W26 / UT) | +64.0 (+64.1, 22) / +92.1 | −72.7 / +158.2 | **10.51%** (UT 13.60%) / N/A* / −0.11% | −6.3 (**+103.5** / −82.1) |
| **`CESM_full_monthly_hyb`** | `β = 1.0` (W26 / UT) | **−278.1** / −242.0 | −368.4 / −215.8 | **14.47%** (UT 34.04%) / N/A* / −2.70% | +80.0 (+256.8 / −41.9) |
| `CESM_R2_box_only` (90 cells) | `β = 0.5` / Budyko (W26) | −16.2 / +25.4 | −174.8 / +93.1 | 0.40% / N/A* / −0.82% (Bud 2.41%) | +15.9 (+67.0 / −19.2) |
| **`Hogner_8Sv_vs_CESM_N`** | `β = 0.5` (W26) | +8.3 (+8.3, 0) | −71.6 / +63.3 | **5.57% / 10.91%** / 0.00% | −19.1 (+4.4 / −35.4) |
| **`Hogner_8Sv_vs_CESM_N`** | `β = 0.5` (UTrack) | +8.7 | −73.0 / +65.0 | **7.24% / 14.18%** / 0.00% | — |
| **`Hogner_8Sv_vs_CESM_N`** | `β = 1.0` (W26) | +2.2 (+2.2, 0) | −80.8 / +59.4 | **14.42% / 28.24%** / 0.00% | −20.0 (+4.6 / −37.0) |
| **`Hogner_8Sv_vs_CESM_N`** | `β = 1.0` (UTrack) | +1.8 | −86.4 / +62.7 | **21.51% / 42.11%** / 0.00% | — |
| **`Hogner_8Sv_vs_CESM_N`** | Budyko (W26 / UT) | +13.9 / +16.3 | −63.7 / +67.4 | **4.58% / 8.97%** (UT: **6.12% / 11.97%**) | −19.6 (+4.3 / −36.1) |
| `Hogner_8Sv_eqVol_ANN` | `β = 0.5` / `1.0` / Bud (W26) | **−8.2 / −28.6** / +1.8 | −103.9 / +57.7 | **4.00% / 10.48%** (`1.0`: **10.37% / 27.13%**; Bud **3.29% / 8.61%**) | −18.5 (+5.8 / −35.3) |
| `Hogner_8Sv_eqVol_MJJAS` | `β = 0.5` / `1.0` / Bud (W26) | **−2.2 / −6.3** / +3.5 | −102.7 / +67.1 | **4.00% / 4.00%** (`1.0`: **10.37% / 10.37%**; Bud **3.29% / 3.29%**) | −16.7 (+10.2 / −35.2) |

*\*N/A in MJJAS for spatially resolved monthly CESM1.0.5 because northern Amazonia inside `≤ 5.18°N` receives positive external MJJAS rainfall anomaly while its dry season shifts to DJF (see DJF column).*

- **Budyko PET heuristic multiplier (`1.0× / 1.15× / 1.5× / 2.0× max_m E_m`):** Across all four multipliers, `CESM_full_monthly_add` basin `ΔP` stays positive (`+56.5 / +57.2 / +55.0 / +44.4 mm yr⁻¹`; `hyb`: `+61.5 / +64.0 / +65.3 / +57.7 mm yr⁻¹`) because `β_MJJAS,S = 0.85–0.93 >> β_DJF = 0.18–0.40`, while northern `ΔMCWD` worsens monotonically (`+63.0 → +82.7 mm` on `add`, `+99.4 → +129.5 mm` on `hyb`). On `Hogner_8Sv_eqVol_ANN`, basin `ΔP` shifts `+2.00 / +1.84 / +1.09 / −0.62 mm yr⁻¹`.

### 3.4 Northern-Boundary Latitude Cutoff Sweep (Mass-Reconciled UTrack ERA5 + CESM1.0.5)

| `max_lat` | `n` cells | `ΔP_ext` (`%`) | `β = 0.2` (`mm yr⁻¹`) | `β = 0.5` (`mm yr⁻¹`) | `β = 1.0` (`mm yr⁻¹`) |
|---:|---:|---:|---:|---:|---:|
| `+5°N` | 720 | +33.4 (+1.93%) | +32.0 | +27.7 | +4.3 |
| **`+6°N`** | 743 | **+13.6 (+0.79%)** | +9.4 | **−1.3** | **−47.2** |
| `+7°N` | 766 | −7.3 (−0.43%) | −14.8 | **−32.5** | −104.0 |
| `+8°N` | 785 | −23.2 (−1.37%) | −33.1 | **−56.2** | −146.8 |
| `+9°N` | 802 | −34.9 (−2.08%) | −46.5 | **−73.3** | −177.0 |

At `+9°N` (802 cells), `S → N` offsets only **`0.43%`** (`β_E = 0.5`) to **`1.58%`** (`β_E = 1.0`) of northern drying, and basin drying doubles to `−73.3 mm yr⁻¹` (`−4.37%`).

---

## 4. Part 2: Extended Bidirectional Wunderling (2026) 416-Cell Cusp Network (`code/02_cusp_network_model.py`)

We extend Wunderling et al. (2026)'s local-adaptation 416-cell cusp network bidirectionally by applying exact Neumann-resolved `ΔP_tot = (I − R_m diag(β_E))⁻¹ ΔP_ext` (both stabilizing wetting and destabilizing drying) before computing cusp parameters `c_i`, while retaining dynamic forest-tipping moisture-loss coupling `W[i,j] ≥ 0` on the AMOC-perturbed monthly precipitation. Exact minimal equilibria accessible from `x = −1` are computed via **Tarski monotone fixed-point iteration** (overall `max_ode_residual = 4.55×10⁻¹³`, `≤ 1.55×10⁻¹⁵` on proportional/Högner runs; verified `0/4160` mismatches vs `t_max = 1500` RK4).

| Scenario | `R_OFF` | `VegCpl` (`β=0`) | `DirectET` (`β=0.5`) | `FULL` (`β=0.2`) | `FULL` (`β=0.5`) [N / S / casc] | `FULL` Budyko | `FULL` (`β=1.0`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `CESM_quarter_prop` / `half_prop` | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| `CESM_full_prop` | 0.44% | 1.04% | 0.65% | 1.41% | **2.57%** [6.19 / 0.07 / 1.92] | 1.33% | 6.36% |
| **`CESM_half_monthly_add`** | 3.19% | 5.54% | 4.53% | 5.86% | **6.56%** [16.08 / 0.00 / 2.03] | 5.84% | 10.01% |
| **`CESM_full_monthly_add`** (50 yr) | **13.92%** | 17.46% | 17.46% | 19.97% | **25.45%** [53.21 / 6.32 / 8.00] | **19.17%** | 52.55% |
| **`CESM_full_monthly_hyb`** (50 yr) | **15.22%** | 25.82% | 24.65% | 30.11% | **39.09%** [76.02 / 13.63 / 14.43] | **26.25%** | 64.01% |
| `CESM_full_monthly_100yr` (add) | 13.50% | 16.99% | 16.86% | 19.16% | **23.79%** [52.23 / 4.17 / 6.92] | 17.93% | 49.82% |
| `CESM_R2_box_only` (90 cells diag.) | **8.35%** | 12.30% | 10.91% | 13.85% | **17.99%** [36.55 / 5.20 / 7.08] | 12.71% | 33.05% |
| *`CESM_R2_extrap_hyp` (retired hyp.)* | *15.71%* | *20.44%* | *19.29%* | *22.30%* | *26.78% [61.02 / 3.17 / 7.49]* | *21.91%* | *50.54%* |
| `Hogner_4Sv` / `8Sv_vs_CESM_N` | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| `Hogner_16Sv_vs_CESM_N` | 0.44% | 1.01% | 0.63% | 1.31% | **2.13%** [5.23 / 0.00 / 1.51] | 1.16% | 4.23% |

- **Matrix cross-validation (`FULL_b0.5`, mass-reconciled UTrack ERA5 2008–2016 vs W26):**
  * `CESM_full_prop`: W26 `2.57%` (`SSP1-2.6 2090s: 2.48%`) vs **UTrack `8.13%`** (`N = 17.00%`, `S = 2.02%`, `casc = 7.48%`).
  * `CESM_full_monthly_add`: W26 `25.45%` vs **UTrack `35.59%`** (`N = 54.28%`, `S = 22.70%`, `casc = 17.97%`).
  * `CESM_full_monthly_hyb`: W26 `39.09%` vs **UTrack `49.77%`** (`N = 78.36%`, `S = 30.06%`, `casc = 25.23%`).
  * `CESM_R2_box_only`: W26 `17.99%` vs **UTrack `29.64%`** (`N = 50.48%`, `S = 15.27%`, `casc = 18.55%`).
- **Ecological `MCWD_crit` floor sensitivity (`0 / 250 / 350 mm`):**
  * `CESM_full_monthly_add`: `R_OFF = 13.92% / 9.26% / 4.50%` → `FULL_b0.5 = 25.45% / 24.63% / 22.88%` (`casc = 8.00% / 11.60% / 15.06%`, `5.1×` amplification at `350 mm`!), `Budyko = 19.17% / 17.17% / 13.36%`.
  * `CESM_full_monthly_hyb`: `R_OFF = 15.22% / 10.30% / 5.91%` → `FULL_b0.5 = 39.09% / 36.77% / 35.94%` (`casc = 14.43% / 17.26% / 21.87%`, `6.1×` at `350 mm`), `Budyko = 26.25% / 23.21% / 21.79%`.
  * `CESM_R2_box_only`: `R_OFF = 8.35% / 5.20% / 1.25%` → `FULL_b0.5 = 17.99% / 16.98% / 15.21%`, `Budyko = 12.71% / 11.95% / 10.79%`.
  * `CESM_full_prop`: `R_OFF = 0.44%` → `FULL_b0.5 = 2.57% / 1.81% / 1.51%`, `Budyko = 1.33% / 1.07% / 0.97%`.
- **Counterfactuals (`FULL_b0.5` vs `SN_only`):** On `CESM_full_monthly_add`, `SN_export_only = 14.06%` (vs `R_OFF = 13.92%`), `N_drying_only = 22.69%`, `S_wetting_only = 0.00%`. On `CESM_full_monthly_hyb`, `SN_export_only = 15.45%` (vs `15.22%`), `N_drying_only = 32.43%`.
- **Adaptive-capacity margin sensitivity (`CESM_full_prop`) & threshold asymmetry (Fig. 3c):** `[0.5, 1.0] σ`: `2.78% → 21.77%`; `[0.75, 1.25] σ`: `0.49% → 2.62%`; `[1.0, 1.5] σ`: `0.24% → 0.30%`. At `φ_div = 0°`, `ΔΨ = 16.22 Sv`, basin-mean `ΔP = +145.3 mm yr⁻¹`, yet `4.14%` of the basin still tips.

---

## 5. Part 3: MODIS-Calibrated 2D Tree-Cover + Wildfire + Dynamic Recycling Model (`code/03_fire_treecover_model.py`)

### 5.1 Calibration & Observational Validation Against Present-Day Amazon Forest Cover
An earlier uncalibrated analytic-potential version produced unrealistic zero-AMOC degradation (`41%–57%`, up to `76%` in the south) because it substituted an ad-hoc cubic potential for empirical MODIS potentials and omitted the `dt^(1/α) = 0.05² = 1/400` Lévy jump scaling present in Jacques-Dumas & Dijkstra (2026)'s implementation (`Potential_Amazon_model.py`). Here we rebuild Part 3 directly on:
1. **Empirical full-2D-covariance MODIS VCF KDE potentials** `U_MAP(T, MAP)` and `U_MCWD(T, MCWD)` built from all **287,483** no-deforestation Amazon observations of Flores et al. (2024) (`h_s = 3.0`, FFT full-covariance KDE verified against `scipy.stats.gaussian_kde` to `r = 0.997`, fixing JD2026's `digit_mcwd` indexing typo, paired with `MCWD` at `E = 100 mm mo⁻¹` per JD2026 Eq. 2);
2. **Exact JD2026 Eq. (4) wildfire damage** (`h_C=0.57, h_I=0.15, h_SMI=1800, β=6, γ=6, δ=4`, Poisson rate `1/7 yr⁻¹`, one-sided `α=0.5, β=−1` Lévy jumps verified against `-scipy.stats.levy_stable(0.5,-1)`: median `2.176` vs `2.225`, exact `2.198`) using JD2026's calibrated jump amplitude **`σ_jump = 0.05 × 0.05² = 1.25×10⁻⁴`** (held `dt`-independent for exact compound-Poisson convergence), plus a higher calibrated fire scale **`σ_HI = 1.0×10⁻³`** bracketing total present-day `< 60%` cover;
3. **Live 2D dynamic monthly moisture recycling** (`ΔP_amoc` via full Neumann solve + 1st-order transpiration feedback `ΔP_veg,m = R_m (f_T E_0 (T − T_0)/T_0)`, `f_T = 0.30`), run with paired CRN (`n_mc = 100`, `t_max = 200 yr`, `dt = 0.2 yr`, `dt_rec = 1.0 yr`).

**Baseline (`ΔΨ = 0`) validation against observed present-day 416-cell forest cover (Fig. 4a):**

| Dataset / Baseline Configuration | Basin Mean `T` | North Mean `T` | South Mean `T` | Area `< 60%` / Deg. (N / S) | Bias vs Obs 2015 | RMSE | Spatial `r` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Observed W26 (2015, incl. deforestation)** | **82.07%** | **89.24%** | **77.13%** | **16.15%** (7.74% / 21.95%) | — | — | — |
| Observed W26 (2020) | 81.53% | 88.74% | 76.55% | 16.63% (8.33% / 22.35%) | −0.54 pp | — | — |
| Model deterministic MODIS KDE `T₀` | **79.13%** | 81.00% | 77.84% | **1.17%** | −2.94 pp | 0.226 | 0.358 |
| **Model `MAP_ON` (`σ_JD = 1.25×10⁻⁴`)** | **76.38%** | 79.31% | 74.36% | **4.78%** (3.07% / 5.99%) | −5.69 pp | 0.226 | **0.403** |
| **Model `MCWD_ON` (`σ_JD = 1.25×10⁻⁴`)** | **73.47%** | 78.28% | 70.16% | **10.23%** (4.97% / 13.93%) | −8.60 pp | 0.228 | **0.472** |
| Model `MCWD_HI_ON` (`σ_HI = 1.0×10⁻³`) | 66.01% | 74.73% | 60.00% | 23.60% (11.34% / 32.22%) | −16.06 pp | 0.271 | 0.470 |

Against ERA5 2014–2024 `cvh` in JD2026's Amazon boxes, `MAP_ON` yields `82.4%` and `81.6%` in northern Regions 1–2 (ERA5 `97.6%`, `94.7%`; MODIS VCF saturates near ~`82%–85%` in closed-canopy rainforest) and `72.8%` in southern Region 3 (ERA5 `73.7%`, within `0.9 pp`). Thus the calibrated `σ_JD` baselines (`4.78%` `MAP`, `10.23%` `MCWD`) eliminate the earlier `41%–57%` (`76%` south) baseline degradation artifact and bracket undisturbed-to-seasonal present-day forest cover.

### 5.2 Calibrated Paired CRN Scenario Results (416-Cell `≤ 5.18°N` Basin & 802-Cell Extension)

| Scenario (416 cells, `≤ 5.18°N`) | `MAP_OFF` | `MAP_ON` (`β=0.5`) | `MAP_ON` (Bud) | `MCWD_OFF` | `MCWD_ON` (`β=0.5`) [N / S] | `MCWD_ON` (Bud) | `MCWD_HI_ON` (`σ=10⁻³`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `CESM_half_prop` | −0.74 ± 0.05% | −0.84 ± 0.05% | −0.80% | −1.13 ± 0.07% | **−1.33 ± 0.08%** [−0.26 / −2.08] | −1.29% | −1.95 ± 0.10% |
| `CESM_full_prop` | −0.84 ± 0.07% | −0.85 ± 0.08% | −0.89% | −1.66 ± 0.10% | **−1.75 ± 0.12%** [+0.24 / −3.16] | −1.77% | −3.00 ± 0.14% |
| `CESM_half_monthly_add` | −1.07 ± 0.06% | −0.83 ± 0.06% | −1.19% | −2.89 ± 0.09% | **−2.61 ± 0.09%** [−1.71 / −3.24] | −3.33% | −4.94 ± 0.12% |
| **`CESM_full_monthly_add`** | −1.04 ± 0.08% | **−0.33 ± 0.08%** | −1.45% | −3.13 ± 0.11% | **−2.02 ± 0.11%** [+1.57 / −4.54] | −3.95% | −3.57 ± 0.17% |
| **`CESM_full_monthly_hyb`** | −0.53 ± 0.08% | **+0.29 ± 0.09%** | −0.93% | −2.35 ± 0.11% | **−0.38 ± 0.13%** [+5.02 / −4.18] | −2.97% | **−0.01 ± 0.18%** |
| `CESM_R2_box_only` (90 cells) | −0.89 ± 0.07% | −0.45 ± 0.08% | −0.96% | −1.94 ± 0.10% | **−1.09 ± 0.11%** [+1.40 / −2.85] | −2.15% | −1.27 ± 0.15% |
| `Hogner_8Sv_vs_CESM_N` | −0.62 ± 0.06% | −0.64 ± 0.06% | −0.66% | −1.68 ± 0.08% | **−1.87 ± 0.09%** [−0.28 / −2.98] | −1.86% | −3.42 ± 0.10% |

**Key calibrated Part 3 findings (Fig. 4b):**
1. **Why calibrated Part 3 differs from Part 2 inside `≤ 5.18°N`:** Unlike Part 2's local-adaptation cusp network (where northern humid forests tip when displaced beyond their local variability and the wetted south cannot improve below `0%`), the MODIS KDE potential uses *basin-wide absolute* `MAP` and `MCWD` thresholds. Because spatially resolved monthly CESM1.0.5 strongly wets the southern dry season (`S ΔMCWD(E=100) = −83` to `−96 mm`), southern fire-driven degradation drops by `−4.18%` to `−4.54%`, offsetting or slightly outweighing northern degradation (`+1.57%` to `+5.02%`) inside `≤ 5.18°N`.
2. **Moisture recycling still consistently shifts spatially resolved collapse toward destabilization:** Turning on recycling (`R_ON` vs `R_OFF`) shifts `CESM_full_monthly_add` by **`+0.71 pp`** (`MAP`) / **`+1.11 pp`** (`MCWD`, `+3.08 pp` at `σ_HI`), and shifts `CESM_full_monthly_hyb` by **`+0.82 pp`** (`MAP`, flipping sign from `−0.53%` to **`+0.29 ± 0.09%`**) / **`+1.97 pp`** (`MCWD`, from `−2.35%` to `−0.38%`, and **`+4.90 pp`** at `σ_HI`, from `−4.91%` to `−0.01%` with `N = +12.09%` vs `S = −8.52%`).
3. **Robustness & UTrack cross-validation (`MCWD_ON`, `σ_JD`):**
   - UTrack ERA5 416: `CESM_full_prop = −1.75 ± 0.12%`, `CESM_full_monthly_add = −2.10 ± 0.12%`, `CESM_full_monthly_hyb = −0.72 ± 0.13%` (`N = +3.99%`, `S = −4.04%`).
   - 100-year CESM1.0.5 window (`CESM_full_monthly_100yr`): **`−2.40 ± 0.11%`** (`N = +1.14%`, `S = −4.90%`), closely matching the 50-year window (`−2.02 ± 0.11%`).
   - Fire scale `σ_jump = 0 / 1.25×10⁻⁴ / 5×10⁻⁴ / 10⁻³ / 2×10⁻³` (`base_deg = 0.0% / 10.3% / 18.3% / 23.7% / 30.1%`): `CESM_full_monthly_hyb` `Δdeg = +0.23% / −0.29% / −0.18% / +0.00% / +0.14%` (near zero throughout, as northern increase `+5.3% → +15.1%` balances southern reduction `−4.2% → −10.4%`); `CESM_full_monthly_add` stays `−2.05% → −3.99%`.
   - KDE bandwidth `h_s = 2 / 3 / 5` (`base_deg = 8.8% / 10.3% / 13.9%`): `CESM_full_monthly_add = −1.48% / −2.05% / −2.46%`; `hyb = −0.12% / −0.29% / −0.31%`.
   - Transpiration fraction `f_T = 0.0 / 0.2 / 0.3 / 0.45` on `hyb`: `Δdeg = −0.29% / −0.26% / −0.29% / −0.32%`.
4. **Extended Greater Amazon + Guiana Shield (`+5°N → +9°N`, 802 cells, deterministic & paired CRN stochastic MODIS KDE on spatially resolved monthly CESM1.0.5 + UTrack ERA5):** Adding the severely dried `+5°..+9°N` Guiana Shield (alongside the CESM1.0.5 baseline and UTrack's higher Greater-Amazon moisture retention `e_N = 0.794`) pushes *both* deterministic and stochastic fire+recycling MODIS-KDE forest loss sharply positive:
   - `max_lat = +5°N` (`720` cells, `686` forested): det `3.08% → 5.00%` (`ΔT = −0.002 → −0.020`); stoch `MCWD` (`σ_JD`, `n_mc = 50`): `R_OFF = −1.58 ± 0.14%` → **`R_ON (β_E = 0.5) = +4.04 ± 0.18%`** (`ΔT = −0.020`).
   - `max_lat = +6°N` (`743` cells, `707` forested): det `4.85% → 6.71%`; stoch: `R_OFF = −0.32 ± 0.14%` → **`+5.71 ± 0.16%`** (`ΔT = −0.028`).
   - `max_lat = +7°N` (`766` cells, `726` forested): det `6.52% → 8.62%` (`ΔT = −0.012 → −0.031`); stoch: **`R_OFF = +1.09 ± 0.12%`** → **`+6.66 ± 0.14%`** (`ΔT = −0.031`).
   - `max_lat = +8°N` (`785` cells, `742` forested): det `8.28% → 10.60%`; stoch: **`R_OFF = +2.47 ± 0.16%`** → **`+8.47 ± 0.21%`** (`ΔT = −0.038`).
   - `max_lat = +9°N` (`802` cells, `746` forested): det **`8.77% → 11.08%`** (`ΔT = −0.018 → −0.037`); stoch: **`R_OFF = +2.60 ± 0.14%`** → **`+8.50 ± 0.16%`** (`ΔT = −0.037`, recycling adds `+5.91 pp`).

---

## 6. Convergence Tables, Limiting Cases & Validation

| Test | Sequence (with ≥1 refinement beyond reported setting) | Result |
|---|---|---|
| **Neumann series** (`Part 1`, `β=0.5`) | `k = 0, 1, 2, 4, 8, 16, 32` | rel. `L₂` err: `1.74e−1, 4.05e−2, 9.86e−3, 5.72e−4, 2.19e−6, 4.39e−11, 5.95e−16` |
| **Neumann series** (`Part 1`, `β=1.0`) | `k = 0, 1, 2, 4, 8, 16, 32` | rel. `L₂` err: `3.96e−1, 1.94e−1, 9.57e−2, 2.28e−2, 1.43e−3, 7.64e−6, 4.65e−10` |
| **Spatial coarsening** (`Part 1`, `β=0.5`) | `5.0° (27) → 2.5° (94) → native ~1×1.25° (416)` | basin `ΔP`: `+20.41 → +19.80 → +19.58 mm yr⁻¹` (`S→N`: `+0.40% → +0.09% → −0.32%`) |
| **Link cutoff `cpl_limit`** (`Part 2`, `prop`) | `4.0 → 2.0 → 1.0 → 0.5 → 0.25 → 0.0 mm yr⁻¹` | `1.925% → 2.306% → 2.568% → 2.752% → 2.784% → 2.811%` |
| **ODE `t_max` vs Tarski FP** (`Part 2`, 10 ens) | `t_max = 50, 200, 500, 1500` vs Tarski | `1.723% → 2.306% → 2.403% → 2.403%` vs **`2.403%`** (`diff = 0.000%`, res `1.11e−15`) |
| **Ensemble size `n_ens`** (`Part 2`, Beta) | `50 → 100 → 200 → 400` (`1000` direct-only) | `2.31 ± 0.13% → 2.36 ± 0.09% → 2.41 ± 0.07% → 2.51 ± 0.05%` (`1000` dir: `0.651 ± 0.007%`) |
| **Time step `dt`** (`Part 3`, `hyb`, 40 CRN) | `0.40 → 0.20 → 0.10 → 0.05 yr` | `Δdeg`: `−0.296 → −0.291 → −0.291 → −0.297%` (`±0.180%`, diff `0.006 pp` at `0.05`) |
| **Recycling interval `dt_rec`** (`Part 3`, 40 CRN) | `2.0 → 1.0 → 0.5 → 0.2 yr` | `deg`: `9.968% → 9.968% → 9.968% → 9.968%` (`dT`: `−0.060229 → −0.060232`) |
| **MC size `n_mc`** (`Part 3`, `dt = 0.2`) | `25 → 50 → 100 → 200` | `Δdeg`: `−0.31 ± 0.24% → −0.29 ± 0.19% → −0.38 ± 0.13% → −0.28 ± 0.09%` |

**Limiting cases:** `ΔΨ = 0` (`Part 1` `max|ΔP| = 0.0`, `Part 2` `0.00%` res `4.44e−16`, `Part 3` no-fire `|ΔT| < 10⁻³`, `0.00%` deg); `β_E = 0` (`Part 1` exact `ΔP_ext`, `Part 2` fold `c > √(4/27)`); uniform `+10 mm mo⁻¹` (`120 → 153.03 mm yr⁻¹` at `β_E = 0.5`); Fu–Budyko derivative matches finite difference (`atol < 10⁻⁶`); FFT full-covariance MODIS KDE matches `scipy.stats.gaussian_kde` (`r = 0.997`).

---

## 7. Exact Scope, Limitations & `weakest_step`

**What is NOT claimed:** We do *not* claim a multi-GCM NAHosMIP/CMIP6 ensemble prediction, nor interactive CO₂ fertilization, greenhouse warming, land-use change, or Lagrangian wind-retracking responses. Background CO₂, land use, and temperature (aside from CESM1.0.5's `ΔT = −0.43 K` diagnostic) are held fixed as specified in the problem statement.

**`weakest_step`:** Reliance on a **single coupled GCM (`CESM1.0.5`)** for the spatially resolved monthly AMOC-off precipitation anomaly (because multi-model NAHosMIP monthly archives on Zenodo/CEDA were inaccessible without authentication) and holding the moisture-recycling matrix `R_m` **fixed at baseline atmospheric circulation** (diagnosing CESM1.0.5's `−4.31°` southward `850 hPa` wind rotation qualitatively rather than re-running UTrack particle tracking on AMOC-off 3D hourly winds). Secondary uncertainties are cross-ESM spread in dividing latitude `φ_div`, the Fu–Budyko `PET` heuristic multiplier (`1.0×–2.0×`), monthly bias-correction choice (`add` vs `hyb`), and the fundamental ecological divergence inside `≤ 5.18°N` between local-adaptation (Part 2) and universal-threshold (Part 3) forest stability models.

---

## 8. Reproduction Command

All required pre-packaged open datasets are self-contained in `data/` (`amazon_amoc_bundle.npz` 25 MB, `utrack_matched_416.npz` 25 MB; rebuildable from the public repositories listed in Section 2 via `code/00_build_data_bundle.py`). From the submission folder:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/01_moisture_recycling_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/02_cusp_network_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/03_fire_treecover_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/04_make_figures.py
```

Total runtime: ~15 minutes on 1 CPU core (`< 500 MB` RAM). Outputs: `results/part1_moisture_recycling.json`, `results/part2_cusp_network.json`, `results/part2_cell_maps.npz`, `results/part3_fire_treecover.json`, `results/part3_cell_maps.npz`, and `figures/fig1`–`fig4`.
