# Basin-Wide Amazon Forest Stability Under Weakened Atlantic Overturning (PC-005192)

## 1. Executive Summary & Answer to the Open Question

**Question (`still_open`):** *Does increased dry-season rainfall in the south and the moisture it supplies elsewhere offset the effect of drying in the north under an AMOC slowdown or shutdown, when other drivers such as warming and land-use change are held comparable?*

**Answer (conditional, model-based — proposed verdict: `result` for the fixed-CO₂, fixed-land-use, single-GCM-forcing + two-recycling-dataset + two-stability-model analysis; single-GCM/fixed-wind `weakest_step` stated explicitly):**

1. **Southern-sourced recycled moisture (`S → N`) does NOT offset northern drying in any tested scenario, season, dividing latitude, or ET elasticity.** Across two independent monthly moisture-recycling networks — Wunderling et al. (2026) SSP2-4.5 2020s (416 cells, ~0.94°×1.25°, `lat ∈ [−20.26°, +5.18°]`) and mass-reconciled UTrack ERA5 2008–2016 (Tuinenburg et al. 2020) — **moisture recycling across 5°S is strongly asymmetric southward**: `S → N` carries only **2.96%** of southern ET annually (**4.92%–5.68%** in May–Sep, **0.26%–0.94%** in Dec–Feb), whereas `N → S` carries **21.18%–24.35%** annually (**42.65%–45.10%** in Dec–Feb). Total basin moisture retention is systematically larger in the north (`e_N = 0.517` vs `e_S = 0.382` in W26; `0.618` vs `0.399` in UTrack-recon; `0.794` vs `0.511` on the 802-cell Greater Amazon box). Consequently, under our exact two-region Neumann criterion, offsetting northern drying via `S → N` moisture export requires **`δV_S / |δV_N| ≥ 55.7×`** annually (**`38.3×`** in MJJAS, **`21.9×`** even at `β_E = 1.0`). Across all Högner-scaled and CESM1.0.5 scenarios, `S → N` offsets **−0.32% to +5.57%** of northern external drying at `β_E = 0.5` (**−0.72% to +14.42%** at the physical upper bound `β_E = 1.0`; **0.06% to 4.58%** under Fu–Budyko elasticity). Moreover, low-level 850 hPa winds in CESM1.0.5 turn **−4.31° southward** over the Amazon (`−4.70°` north of 5°S, `V_850: −1.09 → −1.60 m s⁻¹`), further opposing `S → N` export.

2. **Whether net *basin-wide* forest stability improves or deteriorates switches sign across four explicitly mapped physical controls:**
   - **Domain northern boundary (`+5°N → +9°N`):** Inside the hydrographic 416-cell basin (`≤ +5.18°N`), CESM1.0.5 AMOC collapse (`ΔΨ = −16.22 Sv`) gives near-neutral external `ΔP = +17.6 mm yr⁻¹` (`+0.94%`, proportionally mapped `+19.2 mm yr⁻¹`). Extending across the Greater Amazon + Guiana Shield biome (`−20°S` to `+9°N`, 802 UTrack cells) captures the severe northern drying (`+4.7°N` to `+8.5°N`: `−292` to `−596 mm yr⁻¹`) and flips basin-mean `ΔP` negative: **`−34.9 mm yr⁻¹` (`β_E=0`) → `−46.5` (`β_E=0.2`) → `−73.3` (`β_E=0.5`) → `−177.0 mm yr⁻¹` (`β_E=1.0`)**. At `max_lat = +6°N`, recycling alone flips external `+13.6 mm yr⁻¹` to **`−1.3 mm yr⁻¹` (`β_E=0.5`)**.
   - **Seasonal phase reversal & recycling-efficiency rectification (strictly positive multiplicative forcing):** Applying CESM1.0.5 Region 2's (`[−8°S, +2°N] × [−70°W, −60°W]`) monthly `P_off/P_on` ratio multiplicatively (preserving each cell's annual target `P`, **zero negative cell-months at `β_E = 0, 0.2`, and Budyko**; only `12` cells / `+0.08 mm yr⁻¹` clipped at `β_E = 0.5`) shifts the equatorial dry season from Jun–Sep to Dec–Mar, doubling Region 2 MCWD deficit (`94.9 → 197.7 mm`). Because moisture recycling is ~5× stronger in DJF (`ρ(R_m) = 0.48–0.55`) than in JAS (`0.075–0.155`), shifting rain out of DJF into JAS destroys recycled rainfall: basin `ΔP` drops from `+19.2` (`R_OFF`) to **`+2.7` (`β_E=0.2`)**, **`−36.1` unclipped / `−36.0` clipped (`β_E=0.5`)**, **`+15.2` (Fu–Budyko, `PET = 1.15 max E_m`)**, and **`−181.5` unclipped / `−163.4` clipped (`β_E=1.0`)**, while northern `ΔMCWD` worsens by **`+88.5` to `+114.8 mm`** (`+194.8 mm` at `β_E = 1.0`).
   - **Moisture recycling + drought–fire coupling (going beyond Jacques-Dumas & Dijkstra 2026):**
     * In the **extended bidirectional Wunderling (2026) 416-cell cusp network** (exact `t → ∞` Tarski fixed point; residual `< 2×10⁻¹⁵` on `prop`/Högner, `< 5×10⁻¹³` overall), partial/Högner `≤ 8 Sv` scenarios produce **`0.00%` tipping** (note: a 0%-baseline tipping metric cannot resolve sub-zero stabilization). Under full collapse, recycling amplifies basin tipping from **`0.44% → 2.57%`** (`CESM_full_prop`, `FULL_b0.5`; **`8.13%`** with mass-reconciled UTrack) and from **`15.71% → 26.78%`** (`CESM_full_seas`, `FULL_b0.5`; **`42.04%`** with UTrack, where **27.17% of the wetted south tips via cascading northern drying**). With a `350 mm` ecological `MCWD_crit` floor, `CESM_full_seas` jumps from **`2.35%`** (`R_OFF`) to **`23.19%`** (`FULL_b0.5`, **`9.9×`**, `casc = 16.02%`) and **`18.24%`** (`Budyko`).
     * In the **2D dynamical tree-cover + stochastic Lévy wildfire + live recycling model** (direct 2D + recycling generalization of JD2026, paired CRN, 200 yr): without recycling or MCWD fire (`MAP_OFF`, JD2026-like), `CESM_full_seas` falsely appears stabilizing (**`Δdeg = −3.59 ± 0.17%`**); turning on monthly recycling (`MAP_ON`, `β_E=0.5`) flips the sign by **`+8.03 pp`** to **`+4.44 ± 0.18%`**, and adding MCWD-stressed fire (`MCWD_ON`) raises it to **`+10.38 ± 0.16%`** (`+13.97 pp` swing from `MAP_OFF`; **`+3.14 ± 0.16%`** even with Fu–Budyko; **`+10.69 ± 0.15%`** with UTrack; **`+15.21%`** for `pot_mode="min"`). On `CESM_full_prop`, `MAP_OFF = −3.53 ± 0.19%` is erased to **`−0.10 ± 0.15%`** (`MCWD_ON`, W26) and flips to **`+0.68 ± 0.15%`** with UTrack (while at lower fire amplitude `σ = 0.01–0.02`, `CESM_full_prop` becomes stabilizing at `−4.36%` / `−2.82%` because baseline southern fire saturation is reduced). Under **partial 8 Sv weakening with Högner-scale southern dry-season wetting, *no* seasonal phase reversal, and restriction to the `≤5.18°N` drainage basin** (`Hogner_8Sv_CESM_N`), net degraded forest area *decreases* by **`−3.71%` to `−5.09%`** (`S = −6.94%` to `−9.94%` vs `N = +0.97%` to `+2.33%`), aided by high baseline southern degradation (`54.5%` `MAP_ON`, `75.9%` `MCWD_ON`) that caps further southern loss and enlarges recovery room.
   - **ET-elasticity asymmetry (`β_S / β_N`) & Budyko PET heuristic:** Under equal elasticity (`β_S = β_N`), `e_N > e_S` ensures recycling strictly worsens basin-mean `ΔP` (`δV_S/|δV_N| ≥ 1.078` annually). Under our Fu–Budyko proxy (`PET = max(110, mult × max_m E_m)`), `β_S/β_N` asymmetry lifts `Hogner_8Sv_eqVol_ANN` basin `ΔP` slightly positive (`+2.00, +1.84, +1.09 mm yr⁻¹` for `mult = 1.0, 1.15, 1.5`), flipping negative (`−0.62 mm yr⁻¹`) at `mult = 2.0`, while `CESM_full_seas` drops from `+16.98` (`1.0×`) to `+15.23` (`1.15×`), `+9.61` (`1.5×`), and **`−1.24 mm yr⁻¹` (`2.0×`)** (still offsetting `< 5%` of northern drying individually).

**Bottom line:** Within the fixed-CO₂, fixed-land-use models tested here, *southern dry-season wetting and the moisture it exports downwind cannot offset northern drying in the north*. Across the *basin as a whole*, partial weakening without seasonal phase reversal inside the `≤5.18°N` drainage basin can show a modest net forest-cover benefit (`−3.7%` to `−5.1%` degraded area in the 2D fire model, `0.00%` tipping in the cusp network), **but** full AMOC collapse — once equatorial seasonal phase reversal, terrestrial moisture recycling, dry-season drought–fire feedback, or the greater Amazon/Guiana Shield (`+6°..+9°N`) are included — drives **net basin-wide destabilization**.

---

## 2. Open Data Sources & Provenance (No Paywalls or Access Controls Bypassed)

All datasets were downloaded directly from public repositories (HTTP 200, no authentication):

1. **CESM1.0.5 AMOC-on vs AMOC-off coupled GCM output** — van Westen, Kliphuis & Dijkstra (2024), *Science Advances* `10.1126/sciadv.adk1189`, GitHub `RenevanWesten/SA-AMOC-Collapse/Data/CESM/`:
   - `AMOC_transport_depth_0-1000m.nc`: yr `1–50` mean **`16.03 ± 0.81 Sv`**, yr `2151–2200` mean **`−0.19 ± 0.62 Sv`** (`ΔΨ = −16.22 Sv`).
   - Annual 50-yr `PREC_EVAP`, `TEMP_2m_PSL`, `Z3_UV_850_hPa` (Andes masked where `|U|,|V| ≥ 100 m s⁻¹`), and `ITCZ` (`−75°..−50°W` centroid shifts **`−2.79°`** southward: `−2.65°S → −5.44°S`).
   - Monthly 50-yr `Climatology_regions_year_0001-0050.nc` / `2151-2200.nc`, index `1` (Region 2 in `Climatology_global_plot.py`: `[−8°S, +2°N] × [−70°W, −60°W]`, annual `2049 → 1773 mm yr⁻¹`, `MCWD 94.9 → 197.7 mm`).
   - Interpolated to the 416 Wunderling cells: `P0 = 1864.9 mm yr⁻¹`, `ΔP = +17.6 mm yr⁻¹ (+0.94%)`, `ΔE = +10.8 mm yr⁻¹`, `ΔT = −0.43 K`, drying area `39.0%` / wetting area `61.0%`. Empirical **aggregate** ratios `ΣΔE/ΣΔP` (weighted) are **`+0.1438`** (drying `ΔP < −50 mm yr⁻¹`, `n=144`; cell-mean ratio `+0.1240`, OLS slope `+0.1310`) and **`+0.1966`** (wetting `ΔP > +50 mm yr⁻¹`, `n=221`; cell-mean ratio `+0.2590`, OLS slope `−0.0500`). Note: gridded CESM1.0.5 files are **annual** means (single coupled GCM); monthly climatology exists for Region 2.
2. **Wunderling et al. (2026) Amazon 416-cell hydrological baseline & monthly moisture-recycling network** — *Nature* 654, 114–120 (`10.1038/s41586-026-10456-0`), Figshare `10.6084/m9.figshare.28191128` (`amazon_code.zip`):
   - 416 cells (`lat ∈ [−20.26°, +5.18°]`, `lon ∈ [−78.75°, −50.00°]`, spacing `0.9424° × 1.25°`).
   - `hydrological_year_average_conditions` (mean & std monthly `P, E`; area-weighted annual `P = 1966 mm yr⁻¹`, **`E = 1165.2 mm yr⁻¹`** [unweighted `1164.2`]; Oct–Sep hydrological year matching `drought_unstable_amazon.py`).
   - `scenario_ssp245_decade2020_month01..12.nc` (`M_2020[m, target, source]`, `R_2020 = M_2020/E_2020`; cross-checked against `ssp126_decade2090`: correlation **`r = 0.9799`**; annual `imp/P = 0.278`, export/E `0.433`, max `0.632`).
   - `probabilistic_ensemble/drought_start_sample/000..099.txt` (100 Beta(2.53, 2.53) samples on `[0.75, 1.25]`).
   - Historical `e_p_moisture_network_amazon_historical.nc` (`P = 1958 mm yr⁻¹` for 1950–1980, `1949` for 1981–2014).
3. **UTrack ERA5 2008–2016 1.0° Lagrangian moisture-recycling database** — Tuinenburg, Theeuwen & Staal (2020), *ESSD* 12, 3177–3188, PANGAEA `10.1594/PANGAEA.912710` (CC-BY-4.0):
   - All 12 monthly files downloaded, decoded via `exp(−0.1 × raw)` (global row normalization removes the `exp(+0.05) = 1.051` floor bias), and sliced to `[−22°, +12°] × [−82°, −46°]` (1295 cells; South America retention `0.522` in Aug to `0.797` in Nov).
   - **Mass-reconciliation fix discovered during QA:** raw `R_ut × E_20` matches W26 in the wet season (ratio `0.92–1.12`) but violates `∑_j M_ij ≤ P_i` in July (mean `imp/P = 4.934` with `max(P_20, 1.0)`, `296/416 > 1`; **unfloored mean `18.525`, `324/416 > 1`**) due to dry-season UTrack diffusion and ERA5-vs-SSP245 precipitation mismatch. On the 802-cell extended box, raw `rowsum/P0` max is `1.153` (ANN), `1.444` (MJJAS), and `1.866` (DJF). We therefore **mass-reconcile** all UTrack matrices (`∑_j M_ij ≤ 0.90 P_i`, `∑_i M_ij ≤ E_j`), giving annual flow ratio **`1.119`** vs W26, annual `imp/P = 0.314`, and matrix correlation **`r = 0.7388`** (**`r = 0.1508`** if transposed, verifying orientation).
4. **Literature opened/read directly (PDFs/XML/code):**
   - Högner et al. (2025), *Environ. Res. Lett.* 20, 074026 (`10.1088/1748-9326/addb62`): Southern AR (`< 5°S`), dry season May–Sep, **`+4.8%/Sv`** (`+3.6 mm mo⁻¹ Sv⁻¹`, `18 mm dry-season Sv⁻¹`), 17% offset since 1982; northern/wet-season left open.
   - Akabane et al. (2024), *Nature Geoscience* 17, 1284–1290 (`10.1038/s41561-024-01578-z`): HS1 paleo core GeoB16224-1 off French Guiana + CCSM3 50% AMOC hosing (`18 → 9 Sv` pre-industrial) showing northern Amazon moist-forest habitat suitability decline linked to increased seasonality.
   - Jacques-Dumas & Dijkstra (2026), `arXiv:2508.13383v2` (5 Feb 2026): TAMS on 5-box AMOC + 1D zonally averaged Amazon tree-cover PDE (MAP+MCWD KDE potentials, `α=0.5, β=-1` Lévy fire `f(T,MAP)`, `p = dt/7 yr⁻¹`, `σ = 0.05` in Table 1; **0 occurrences of "recycling"**; two separate 5-cell CESM strips, no inter-regional moisture coupling).
   - Wunderling et al. (2024), *ESD* 15, 41–77: reviews tipping-element interactions.
   - *(Ben-Yami et al. 2024 Wiley PDF returned HTTP 403 and was not bypassed; only Högner 2025's summary and open GitHub README `mayaby/NAHosMIP_monsoons` were checked. Zenodo API returned 403; CEDA NAHosMIP gridded data require registered access.)*

---

## 3. Part 1: Exact Linear-Response Theory & Directional Moisture Recycling (`01_moisture_recycling_analysis.py`)

### 3.1 Linear Moisture-Recycling Operator & Two-Region Sign-Reversal Criterion
Let $R_m(i,j)$ be the fraction of evaporation from cell $j$ that precipitates in cell $i$ during month $m$ (area-corrected so $\Delta P^{\text{rec}}_{i,m} = \sum_j R_m(i,j) \Delta E_{j,m}$). With ET-to-P elasticity $\beta_{E,j,m} = \partial E_{j,m}/\partial P_{j,m} \in [0, 1]$ and exogenous AMOC forcing $\Delta P^{\text{ext}}_m$:
$$\Delta P^{\text{tot}}_m = \left(I - R_m \operatorname{diag}(\beta_{E,m})\right)^{-1} \Delta P^{\text{ext}}_m = \sum_{k=0}^{\infty} \bigl(R_m \operatorname{diag}(\beta_{E,m})\bigr)^k \Delta P^{\text{ext}}_m.$$
Spectral radii satisfy $\rho(R_m) \le 0.555$ (W26; `0.075` Aug to `0.555` Dec, annual `0.347`) and $\rho(R_m) \le 0.548$ (UTrack-recon 416; annual 802-cell `0.561`), guaranteeing absolute convergence.

For a two-region dipole $(\delta_N < 0,\; \delta_S > 0)$ with effective export fractions $q_{ab} = r_{a\to b}\beta_a$ ($Q = \begin{pmatrix} q_{NN} & q_{SN} \\ q_{NS} & q_{SS}\end{pmatrix}$ and $\det(I-Q) = (1-q_{NN})(1-q_{SS}) - q_{NS}q_{SN} > 0$):
- **Northern drying completely offset ($\Delta P^{\text{tot}}_N \ge 0$):** $\delta_S / |\delta_N| \ge (1 - q_{SS}) / q_{SN}$.
- **Net basin volume non-negative ($\Delta P^{\text{tot}}_N + \Delta P^{\text{tot}}_S \ge 0$):** $\delta_S / |\delta_N| \ge (1 - q_{SS} + q_{NS}) / (1 - q_{NN} + q_{SN})$. Recycling strictly *worsens* the basin-mean balance (threshold $> 1$) iff $\beta_N e_N > \beta_S e_S$, where $e_a = r_{aN} + r_{aS}$.

### 3.2 Directional Asymmetry, Soil Carry-Over & Budyko PET Sensitivity (`div = 5°S`)

| Dataset & Season | `r_NN` | `r_NS` (`N→S`) | `r_SN` (`S→N`) | `r_SS` | `e_N` | `e_S` | `δV_S/\|δV_N\|` offset N (`β=0.5`) | `δV_S/\|δV_N\|` basin=0 (`β=0.5`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W26 416, ANN | 0.3051 | **0.2118** | **0.0296** | 0.3528 | **0.5168** | 0.3824 | **55.7×** | **1.078** |
| W26 416, MJJAS | 0.2611 | 0.0284 | 0.0492 | 0.1164 | **0.2895** | 0.1656 | **38.3×** | **1.069** |
| W26 416, DJF | 0.2653 | **0.4265** | **0.0094** | 0.5006 | **0.6918** | 0.5099 | **160.2×** | **1.104** |
| UTrack-recon 416, ANN | 0.3741 | **0.2435** | **0.0296** | 0.3696 | **0.6175** | 0.3991 | — | — |
| UTrack-recon 416, MJJAS | 0.4031 | 0.0599 | 0.0568 | 0.1620 | **0.4630** | 0.2187 | — | — |
| UTrack-recon 416, DJF | 0.2717 | **0.4510** | **0.0026** | 0.4678 | **0.7228** | 0.4704 | — | — |
| UTrack-recon 802, ANN | 0.5716 | **0.2224** | **0.0375** | 0.4731 | **0.7940** | 0.5106 | — | — |

*(Annual 802-cell directional ratios use mass-reconciled `R_ext_ann`; MJJAS/DJF entries in JSON `ext_res` are raw seasonal UTrack fractions.)*
- `div = −8°S` (W26 ANN): `S→N = 3.61%`, `N→S = 16.79%`, `e_N = 0.506 > e_S = 0.342`, threshold `47.0×` (offset N) and `1.097` (basin=0).
- `div = 0°` (W26 ANN): `S→N = 1.40%`, `N→S = 30.67%`, `e_N = 0.496 > e_S = 0.431`, threshold `113.2×` (offset N) and `1.036` (basin=0).
- Asymmetric `β_E` (W26, `div = 5°S`): `β_N=0.2, β_S=0.8` (MJJAS) gives `basin=0` threshold `0.924`, offset N `23.1×`; `β_N=0.6, β_S=0.2` (ANN) gives `1.284` and `157.1×`; `β_N=β_S=1.0` (ANN) gives `1.186` and `21.9×`.
- **Soil-moisture carry-over** (`Hogner_8Sv`, `β_E = 0.5`, **aligned full Neumann** [with 1st-order in brackets]): `τ = 0 mo`: **`5.57%`** `[4.46%]` (matches Sec 3.3 exact!); `τ = 1 mo`: **`4.71%`** `[3.87%]`; `τ = 3 mo`: **`3.56%`** `[2.97%]` — lagging southern rain shifts evaporation into Oct–Dec when winds blow southward, *reducing* `S→N`.
- **Exact Fu (1981) Budyko `β_E` heuristic** (`∂E/∂P = 1 − (1 + (PET/P)^ω)^(1/ω − 1)`, `ω = 2.6`, FD-verified `< 10⁻⁶`, proxy `PET = max(110, mult × max_m E_m)`):

| `PET` multiplier | `β` (MJJAS S) | `β` (DJF all) | `CESM_full_seas` basin `ΔP` (`mm yr⁻¹`) | `CESM_full_seas` N `ΔMCWD` (`mm`) | `Hogner_8Sv_eqVol_ANN` basin `ΔP` |
|---:|---:|---:|---:|---:|---:|
| `1.00×` | 0.851 | 0.183 | +16.98 | +85.4 | +2.00 |
| `1.15×` (default) | 0.869 | 0.213 | +15.23 | +88.5 | +1.84 |
| `1.50×` | 0.903 | 0.293 | +9.61 | +96.7 | +1.09 |
| `2.00×` | 0.934 | 0.402 | **−1.24** | +108.4 | **−0.62** |

### 3.3 Scenarios (416-Cell Basin, `div = 5°S`, `mm yr⁻¹` / `mm` deficit; clipping reported explicitly)

| Scenario | Elasticity | Basin `ΔP` unclip (`clip`) | `n_neg` (clip add) | N `ΔP` | S `ΔP` | `S→N` offset N | Basin `ΔMCWD` (N / S) |
|---|---|---:|---:|---:|---:|---:|---:|
| `CESM_full_prop` | `R_OFF` | +19.21 (+19.21) | 0 (0.00) | −130.0 | +122.1 | 0.00% | +0.3 (+10.6 / −6.7) |
| `CESM_full_prop` | `β = 0.5` | +19.58 (+19.58) | 0 (0.00) | −152.7 | +138.4 | −0.32% | +0.6 (+11.3 / −6.8) |
| `CESM_full_prop` | Budyko (`1.15×`) | +19.70 (+19.70) | 0 (0.00) | −135.0 | +126.4 | +0.06% | +0.4 (+11.2 / −7.1) |
| `CESM_full_prop` (UTrack) | `β = 0.5` | +14.15 | — | −163.2 | +136.4 | −0.23% | — |
| `CESM_full_seas` (mult.) | `R_OFF` | +19.21 (+19.21) | **0 (0.00)** | −130.0 | +122.1 | 0.00% | +18.8 (+70.0 / −16.5) |
| `CESM_full_seas` (mult.) | `β = 0.2` | **+2.67 (+2.67)** | **0 (0.00)** | −151.5 | +108.9 | +0.23% | +23.8 (+83.2 / −17.2) |
| `CESM_full_seas` (mult.) | `β = 0.5` | **−36.07 (−35.99)** | 12 (0.08) | −192.9 | +72.1 | +0.64% | **+36.0 (+114.8 / −18.4)** |
| `CESM_full_seas` (mult.) | Budyko (`1.15×`) | +15.23 (+15.23) | **0 (0.00)** | −127.8 | +113.8 | +1.32% | **+24.9 (+88.5 / −18.9)** |
| `CESM_full_seas` (mult.) | `β = 1.0` | **−181.53 (−163.38)** | 174 (18.15) | −301.9 | **−98.5** | +1.65% | +70.2 (+194.8 / −15.8) |
| `Hogner_8Sv_vs_CESM_N` | `β=0.5` / `1.0` / Budyko | +8.3 / +2.2 / +13.9 | — | −71.6 / −80.8 / −63.7 | +63.3 / +59.4 / +67.4 | 5.57% / 14.42% / 4.58% | −19.1 / −20.0 / −19.6 |
| `Hogner_8Sv_eqVol_ANN` | `R_OFF` / `β=0.5` / `1.0` / Budyko | 0.0 / **−8.2** / **−28.6** / +1.8 | — | −89.2 / −103.9 / −126.6 / −91.1 | +61.5 / +57.7 / +38.9 / +65.9 | 0.0 / 4.00% / 10.37% / 3.29% | −17.7 / −18.5 / −19.4 / −19.0 |
| `Hogner_8Sv_eqVol_MJJAS` | `R_OFF` / `β=0.5` / `1.0` / Budyko | 0.0 / **−2.2** / **−6.3** / +3.5 | — | −89.2 / −102.7 / −122.5 / −90.4 | +61.5 / +67.1 / +73.8 / +68.2 | 0.0 / 4.00% / 10.37% / 3.29% | −16.0 / −16.7 / −17.3 / −17.2 |

*(See Fig. 1 and Fig. 2 in `figures/`.)*

### 3.4 Northern-Boundary Latitude Cutoff Sweep (Mass-Reconciled UTrack ERA5 + CESM1.0.5)

| `max_lat` | `n` cells | `ΔP_ext` (`%`) | `β = 0.2` (`mm yr⁻¹`) | `β = 0.5` (`mm yr⁻¹`) | `β = 1.0` (`mm yr⁻¹`) |
|---:|---:|---:|---:|---:|---:|
| `+5°N` | 720 | +33.4 (+1.93%) | +32.0 | +27.7 | +4.3 |
| **`+6°N`** | 743 | **+13.6 (+0.79%)** | +9.4 | **−1.3** | **−47.2** |
| `+7°N` | 766 | −7.3 (−0.43%) | −14.8 | **−32.5** | −104.0 |
| `+8°N` | 785 | −23.2 (−1.37%) | −33.1 | **−56.2** | −146.8 |
| `+9°N` | 802 | −34.9 (−2.08%) | −46.5 | **−73.3** | −177.0 |

At `+9°N` (802 cells, `ΔP_ext = −2.08%`), `S→N` offsets only **`0.43%`** (`β_E = 0.5`) to **`1.58%`** (`β_E = 1.0`) of northern drying, and basin drying doubles to `−73.3 mm yr⁻¹` (`−4.37%`).

---

## 4. Part 2: Extended Bidirectional Wunderling (2026) 416-Cell Cusp Network (`02_cusp_network_model.py`)

Wunderling et al. (2026) `amazon.py` only permits tipped cells to remove moisture (`ΔP ≤ 0`, `cpl ≥ 0`). We extend it bidirectionally by applying the exact Neumann-resolved `ΔP_tot = (I − R_m diag(β_E))⁻¹ ΔP_ext` (stabilizing *and* destabilizing) prior to building cusp parameters `c_i`, while retaining dynamic forest-tipping moisture-loss coupling `W[i,j] ≥ 0` built from baseline `M_20` (`M_cur_m = M_base`, i.e., baseline `E_20` links) on the AMOC-perturbed monthly precipitation. Because `W ≥ 0` is cooperative, the minimal equilibrium accessible from `x = −1` is solved exactly via **Tarski monotone fixed-point iteration** (`max_ode_residual ≤ 1.55×10⁻¹⁵` on `prop`/Högner, `8.5×10⁻¹⁴` on `CESM_full_seas FULL_b0.5`, `4.55×10⁻¹³` overall; 264–1278× faster than explicit ODE, **0/4160** mismatches vs `t_max = 2000` RK4 and verified `0/2080` vs `Radau`).

| Scenario | `R_OFF` | `VegCpl` (`β=0`) | `DirectET` (`β=0.5`) | `FULL` (`β=0.2`) | `FULL` (`β=0.5`) [N / S / casc] | `FULL` Budyko | `FULL` (`β=1.0`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `CESM_quarter_prop` / `half_prop` | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| `CESM_full_prop` | 0.44% | 1.04% | 0.65% | 1.41% | **2.57%** [6.19 / 0.07 / 1.92] | 1.33% | 6.36% |
| `CESM_half_seas` (mult.) | 0.07% | 0.11% | 0.15% | 0.17% | **0.70%** [1.73 / 0.00 / 0.56] | 0.27% | 9.84% |
| `CESM_full_seas` (mult.) | 15.71% | 20.44% | 19.29% | 22.30% | **26.78%** [61.02 / 3.17 / 7.49] | 21.91% | 50.54% |
| `Hogner_4Sv` / `8Sv_CESM_N` | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| `Hogner_16Sv_CESM_N` | 0.44% | 1.01% | 0.63% | 1.31% | **2.13%** [5.23 / 0.00 / 1.51] | 1.16% | 4.23% |

*(Note: A 0.00%-baseline tipping metric cannot resolve sub-zero stabilization in partial/Högner ≤8 Sv scenarios.)*
- **Counterfactuals (`FULL_b0.5` vs `SN_only`):** On `CESM_full_prop`, `SN_export_only = 0.45%` (vs `R_OFF = 0.44%`), `N_drying_only = 2.39%`, `S_wetting_only = 0.00%`. On `CESM_full_seas`, `SN_export_only = 15.78%` (vs `15.71%`), `N_drying_only = 27.92%`. Adding Högner southern dry-season wetting at `16.22 Sv` reduces `CESM_full_prop` tipping only from `2.57%` to `2.13%` (retaining 83% of the risk).
- **Recycling matrix sensitivity (`CESM_full_prop` / `CESM_full_seas`, `FULL_b0.5`):** W26 SSP2-4.5 2020s `2.57%` / `26.78%`; W26 SSP1-2.6 2090s `2.48%` / `—`; **mass-reconciled UTrack ERA5 2008–2016: `8.13%` [N=17.00%, S=2.02%, casc=7.48%] / `42.04%` [N=63.61%, S=27.17%, casc=22.00%]**.
- **Ecological `MCWD_crit` floor sensitivity** (removing `0 → 26 mm` artifacts in hyper-humid NW Amazon cells):
  - `CESM_full_prop`: `floor = 0 / 250 / 350 mm` → `FULL_b0.5 = 2.57% / 1.81% / 1.51%`, Budyko `1.33% / 1.07% / 0.97%` (vs `R_OFF = 0.44%`).
  - `CESM_full_seas`: `floor = 0 / 250 / 350 mm` → `R_OFF = 15.71% / 9.49% / 2.35%`, `FULL_b0.5 = 26.78% / 25.69% / 23.19%` (`casc = 7.49% / 9.83% / 16.02%`), Budyko `21.91% / 20.43% / 18.24%`.
- **Adaptive-capacity margin sensitivity (`CESM_full_prop`):** `[0.5, 1.0] σ`: `R_OFF = 2.78%` → `FULL_b0.5 = 21.77%` (`S = 9.56%`, `casc = 17.10%`); `[0.75, 1.25] σ`: `0.49% → 2.62%`; `[1.0, 1.5] σ`: `0.24% → 0.30%`.
- **Threshold asymmetry (Jensen's inequality) in `(ΔΨ, φ_div)` phase space (Fig. 3c):** At `φ_div = 0°`, `ΔΨ = 16.22 Sv`, basin-mean `ΔP = +145.3 mm yr⁻¹`, yet **`4.14%`** of the basin still tips!

---

## 5. Part 3: 2D Tree-Cover + Drought–Fire + Dynamic Recycling Model (`03_fire_treecover_model.py`)

Generalizes Jacques-Dumas & Dijkstra (2026, `arXiv:2508.13383v2`) from 2 uncoupled 1D strips (`R=0`) to the full 2D 416-cell basin with: (i) analytic double-well bistable potential (`T_low = 0.25`, `T_high = 0.80`, threshold `T = 0.60`, `MAP_fold = 1200–2200 mm yr⁻¹`, `MCWD_fold = 100–450 mm`, `τ_veg = 15 yr`); (ii) Neumann-resolved AMOC forcing plus **1st-order** live dynamic vegetation transpiration recycling `ΔP_veg,m = R_m (f_T E_0 (T − T_0)/T_0)` (`f_T = 0.30`, no secondary Neumann multiplier on `ΔP_veg`); (iii) exact JD2026 Eq. (4) wildfire damage (`h_C=0.57, h_I=0.15, h_SMI=1800, β=6, γ=6, δ=4`, Poisson rate `1/7 yr⁻¹`, one-sided `α=0.5, β=-1` Lévy noise verified against `-scipy.stats.levy_stable(0.5,-1)`: median `2.176` vs `2.225`, exact `2.198`), tested for `MAP`-only and `MCWD`-stressed fire with **paired CRN** over `t_max = 200 yr` (`n_mc = 100`).

**Baseline saturation caveat:** At `σ = 0.05` (with our `cubic_c` potential + `τ_veg = 15 yr` rather than JD2026's KDE potential, plus the infinite-mean tail of `α = 0.5` Lévy jumps), baseline (`ΔΨ = 0`) degraded area is `0.00%` (no fire), `39.76%` (`MAP_OFF`), `41.46%` (`MAP_ON`, N `22.52%` / **S `54.51%`**), `54.68%` (`MCWD_OFF`), and `56.70%` (`MCWD_ON`, N `28.83%` / **S `75.92%`**). This high southern baseline caps further southern loss and enlarges southern recovery room in `Hogner_8Sv_CESM_N` and `CESM_full_seas`; all `Δdeg` values below are strictly paired differences vs the matched `ΔΨ = 0` baseline.

| Scenario | `MAP_OFF` (JD2026-like) | `MAP_ON` (`β=0.5`) | `MAP_ON` (Budyko) | `MCWD_OFF` | `MCWD_ON` (`β=0.5`) [N / S] | `MCWD_ON` (Budyko) |
|---|---:|---:|---:|---:|---:|---:|
| `CESM_half_prop` | −2.79 ± 0.12% | −2.46 ± 0.12% | −2.62 ± 0.12% | −0.31 ± 0.10% | **+0.24 ± 0.12%** [+2.93 / −1.62] | +0.13 ± 0.12% |
| `CESM_full_prop` | −3.53 ± 0.19% | −2.30 ± 0.18% | −3.04 ± 0.17% | −0.96 ± 0.14% | **−0.10 ± 0.15%** [+9.32 / −6.58] | −0.26 ± 0.15% |
| `CESM_half_seas` (mult.) | −3.25 ± 0.12% | −0.96 ± 0.13% | −2.97 ± 0.12% | −1.55 ± 0.12% | **+0.41 ± 0.13%** [+3.11 / −1.45] | −1.36 ± 0.12% |
| **`CESM_full_seas` (mult.)** | **−3.59 ± 0.17%** | **+4.44 ± 0.18%** | −2.16 ± 0.18% | +0.40 ± 0.15% | **+10.38 ± 0.16%** [+32.29 / −4.73] | **+3.14 ± 0.16%** |
| `Hogner_8Sv_CESM_N` | −3.71 ± 0.11% | −3.88 ± 0.11% | −4.24 ± 0.11% | −4.57 ± 0.12% | **−4.78 ± 0.13%** [+2.33 / −9.67] | −5.09 ± 0.13% |

- **UTrack-recon 416 cross-validation (`MCWD_ON`, `β_E=0.5`):** `CESM_full_prop`: **`+0.68 ± 0.15%`** (N `+10.71%`, S `−6.24%`); `CESM_full_seas`: **`+10.69 ± 0.15%`** (N `+32.07%`, S `−4.05%`).
- **Structural robustness (`MCWD_ON`, `β_E=0.5`, `n_mc=50`):**
  - Potential thresholds (`tolerant [1000,500] / baseline [1200,450] / sensitive [1400,350]`): `CESM_full_seas`: **`+8.10% / +10.16% / +13.17%`**; `CESM_full_prop`: `−1.63% / −0.10% / +1.96%`.
  - Transpiration fraction `f_T = 0.0 / 0.2 / 0.3 / 0.45` (`CESM_full_seas`): `+8.05% / +9.43% / +10.16% / +10.96%`.
  - Fire amplitude `σ = 0.0 / 0.01 / 0.02 / 0.05` (`base_deg = 0.0% / 43.1% / 49.6% / 56.8%`):
    * `CESM_full_seas`: **`+0.97% / +4.01% / +6.66% / +10.16%`** (destabilizing at ALL `σ ≥ 0`!).
    * `CESM_full_prop`: **`+0.24% / −4.36% / −2.82% / −0.10%`** (stabilizing at low `σ` where fewer southern cells are saturated by baseline fire!).
  - Worst-of-two potential (`pot_mode="min"`): `CESM_full_prop` **`+2.98%`**, `CESM_full_seas` **`+15.21%`** (N `+40.44%`, S `−2.48%`).

---

## 6. Convergence Tables, Limiting Cases & Validation

| Test | Sequence (with ≥1 refinement beyond reported setting) | Result |
|---|---|---|
| **Neumann series** (`Part 1`, `β=0.5`) | `k = 0, 1, 2, 4, 8, 16, 32` | rel. `L₂` err: `1.74e−1, 4.05e−2, 9.86e−3, 5.72e−4, 2.19e−6, 4.39e−11, 5.95e−16` |
| **Neumann series** (`Part 1`, `β=1.0`) | `k = 0, 1, 2, 4, 8, 16, 32` | rel. `L₂` err: `3.96e−1, 1.94e−1, 9.57e−2, 2.28e−2, 1.43e−3, 7.64e−6, 4.65e−10` |
| **Spatial coarsening** (`Part 1`, `β=0.5`) | `5.0° (27) → 2.5° (94) → native ~1×1.25° (416)` | basin `ΔP`: `+20.41 → +19.80 → +19.58 mm yr⁻¹` (`S→N`: `+0.40% → +0.09% → −0.32%`) |
| **Link cutoff `cpl_limit`** (`Part 2`, `CESM_full_prop`) | `4.0 → 2.0 → 1.0 → 0.5 → 0.25 → 0.0 mm yr⁻¹` | `1.925% → 2.306% → 2.568% → 2.752% → 2.784% → 2.811%` (default 1.0 underestimates exact 0.0 by 9%) |
| **ODE `t_max` vs Tarski FP** (`Part 2`, 10 ens) | `t_max = 50, 200, 500, 1500` vs Tarski | `1.723% → 2.306% → 2.403% → 2.403%` vs **`2.403%`** (`diff = 0.000%`, res `1.11e−15`) |
| **Ensemble size `n_ens`** (`Part 2`, fresh Beta) | `50 → 100 → 200 → 400` (`1000` direct-only) | `2.31 ± 0.13% → 2.36 ± 0.09% → 2.41 ± 0.07% → 2.51 ± 0.05%` (`1000` dir: `0.651 ± 0.007%`) |
| **Time step `dt`** (`Part 3`, `CESM_full_seas`, 40 CRN) | `0.40 → 0.20 → 0.10 → 0.05 yr` | `Δdeg`: `+10.123 → +10.158 → +10.177 → +10.165%` (`±0.279%`, diff `0.012 pp` at `0.05`) |
| **Recycling interval `dt_rec`** (`Part 3`, 40 CRN) | `2.0 → 1.0 → 0.5 → 0.2 yr` | `deg`: `67.087% → 67.093% → 67.105% → 67.105%` (`dT`: `−0.40523 → −0.40536`) |
| **MC size `n_mc`** (`Part 3`, `dt=0.2`) | `25 → 50 → 100 → 200` | `Δdeg`: `+10.24 ± 0.35% → +10.16 ± 0.24% → +10.38 ± 0.16% → +10.30 ± 0.12%` |

**Limiting cases (all exact):** `ΔΨ = 0` (`Part 1` `max|ΔP|=0.0`, `Part 2` `0.00%` res `4.44e−16`, `Part 3` no-fire `dT=+0.00000`, `0.00%`); `β_E = 0` (`Part 1` exact `ΔP_ext`, `Part 2` fold `c > √(4/27)`); uniform `+10 mm mo⁻¹` (`120 → 153.03 mm yr⁻¹` at `β_E = 0.5`); Fu–Budyko derivative matches finite difference (`atol < 10⁻⁶`).

---

## 7. Exact Scope, Limitations & `weakest_step`

**What is NOT claimed:** We do *not* claim a multi-GCM NAHosMIP/CMIP6 ensemble prediction, nor interactive CO₂ fertilization / warming / land-use / Lagrangian wind-retracking responses. Background CO₂, land use, and temperature (aside from reporting CESM1.0.5's `ΔT = −0.43 K` cooling) are held fixed, as specified in the problem statement. Our `CESM_full_seas` scenario applies Region 2's (`−8°..+2°N, −70°..−60°W`) multiplicative monthly `P_off/P_on` ratio smoothly over `lat ≥ −8°S` because the public CESM1.0.5 gridded files are annual means only.

**`weakest_step`:** Reliance on a **single coupled GCM (`CESM1.0.5`)** for the spatial AMOC-off precipitation/wind anomaly (annual-only gridded fields combined with Region 2's monthly ratio shift, since full NAHosMIP monthly grids on CEDA require registered access) and holding the moisture-recycling matrix `R_m` **fixed at baseline circulation** (only diagnosing CESM1.0.5's `−4.31°` southward `850 hPa` wind rotation qualitatively rather than re-running UTrack particle tracking on AMOC-off 3D hourly winds). Secondary structural sensitivities include the dividing latitude spread (`φ_div`) across ESMs, the Fu–Budyko `PET` heuristic multiplier (`1.0×` to `2.0×`), and baseline southern fire saturation (`54.5%–75.9%`) in Part 3's Lévy-jump model.

---

## 8. Reproduction Command

All data are self-contained in `submission/PC-005192/data/` (`amazon_amoc_bundle.npz` 23 MB, `utrack_matched_416.npz` 25 MB; built from open downloads via `code/00_build_data_bundle.py` and `./.tmp/amazon-amoc/fetch_utrack.py`). From the repository root:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005192/code/01_moisture_recycling_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005192/code/02_cusp_network_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005192/code/03_fire_treecover_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005192/code/04_make_figures.py
```

Total runtime: ~8 minutes on 1 CPU core, `< 500 MB` RAM. Outputs: `results/part1_moisture_recycling.json`, `results/part2_cusp_network.json`, `results/part2_cell_maps.npz`, `results/part3_fire_treecover.json`, `results/part3_cell_maps.npz`, and `figures/fig1`–`fig4`.
