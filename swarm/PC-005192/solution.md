# Basin-Wide Amazon Forest Stability Under Weakened Atlantic Overturning (PC-005192)

## 1. Executive Summary & Answer to the Open Question

**Question (`still_open`):** *Does increased dry-season rainfall in the south and the moisture it supplies elsewhere offset the effect of drying in the north under an AMOC slowdown or shutdown, when other drivers such as warming and land-use change are held comparable?*

**Answer (conditional, model-based partial result at fixed CO₂, background warming, and land use; single-GCM forcing and baseline-wind recycling stated explicitly in Section 8):**

1. **Southern-sourced recycled moisture (`S → N` across 5°S) does NOT fully offset northern drying in any tested scenario, season, dividing latitude, wind-advection perturbation, or ET elasticity.** Across two independent monthly moisture-recycling networks — Wunderling et al. (2026) SSP2-4.5 2020s (416 cells, ~0.94°×1.25°, `lat ∈ [−20.26°, +5.18°]`) and mass-reconciled UTrack ERA5 2008–2016 (Tuinenburg et al. 2020) — **cross-latitude moisture recycling across 5°S is strongly asymmetric southward**: `S → N` carries **2.96%** of southern ET annually (**4.92%–5.68%** in May–Sep, **0.26%–0.94%** in Dec–Feb), whereas `N → S` carries **21.18%–24.35%** annually (**42.65%–45.10%** in Dec–Feb). Total basin moisture retention is systematically larger in the north (`e_N = 0.517` vs `e_S = 0.382` in W26; `0.618` vs `0.399` in UTrack-recon 416; `0.797` vs `0.528` on the 756-cell CRU-matched Greater Amazon land domain). By our exact two-region criterion, fully offsetting northern drying via `S → N` export requires **`ΔV_S / |ΔV_N| ≥ 67.6×`** annually (**`40.7×`** May–Sep at `β_S = 0.5`, **`20.3×`** at `β_S = 1.0`) for an observed/coupled total rainfall dipole, or **`δV_S / |δV_N| ≥ 55.7×`** annually (**`38.3×`** May–Sep at `β = 0.5`, **`18.0×`** at `β = 1.0`) for an exogenous (pre-recycling) oceanic forcing.
   - **Coupled CESM1.0.5 embedded recycling (NO ET double counting):** Because CESM1.0.5 is a coupled land–atmosphere GCM (`CLM4` static vegetation), its AMOC-off minus AMOC-on anomalies (`ΔΨ = −16.22 Sv`) already include hydrological evapotranspiration changes (`ΔE = −25.83 mm yr⁻¹` north of 5°S, `+36.03 mm yr⁻¹` south of 5°S, basin `+10.79 mm yr⁻¹`; effective annual `β_CESM,N = 0.219`, `β_CESM,S = 0.324`) and their atmospheric recycling. Diagnosing this embedded recycling directly via `ΔP_rec = R · ΔE_CESM` and implied external forcing `ΔP_ext = ΔP_CESM − R · ΔE_CESM` shows that CESM1.0.5's southern ET increase exports only **`+1.30 mm yr⁻¹` (`1.19%` of implied northern external drying; `1.10%` of total northern drying)** in W26 and **`+1.29 mm yr⁻¹` (`1.22%` of external; `1.09%` of total)** in UTrack ERA5 — and only **`+0.10 mm` (`0.04%`)** during CESM1.0.5's shifted DJF northern dry season (`N ΔP_DJF = −264.2 mm`).
   - **Högner-anchored 8 Sv dry-season dipole (`Hogner_8Sv_vs_CESM_N`):**
     * **Direct (non-amplified total-`ΔP`, `R_{N←S} β_E ΔP_S`):** In **W26**, `S → N` offsets **8.73% in May–Sep** (**4.46% annually**) at `β_E = 0.5`, **17.45% in May–Sep** (**8.91% annually**) at `β_E = 1.0`, and **8.06% in May–Sep** (**4.11% annually**) under Fu–Budyko (`τ = 1, 3 mo` soil carry-over lowers May–Sep to **7.25%, 4.85%**). In **UTrack ERA5**, direct offsets are **10.27% in May–Sep** (**5.25% annually**) at `β_E = 0.5`, **20.54% in May–Sep** (**10.49% annually**) at `β_E = 1.0`, and **9.98% in May–Sep** (**5.10% annually**) under Fu–Budyko.
     * **Exogenous-forcing Neumann upper bound (`(I − R_m diag(β_E))⁻¹ ΔP_ext`, oceanic forcing prior to recycling):** In **W26**, **10.91% May–Sep** (**5.57% annually**) at `β_E = 0.5`, **28.24% May–Sep** (**14.42% annually**) at `β_E = 1.0`, and **8.97% May–Sep** (**4.58% annually**) under Fu–Budyko (`τ = 1, 3 mo`: **8.78%, 5.69%**). In **UTrack ERA5**, **14.18% May–Sep** (**7.24% annually**) at `β_E = 0.5`, **42.11% May–Sep** (**21.51% annually**) at `β_E = 1.0`, and **11.97% May–Sep** (**6.12% annually**) under Fu–Budyko.
   - **Wind-advection check (`code/05_wind_and_structural_sensitivity.py`):** Perturbing `R_m` by CESM1.0.5's AMOC-off 850 hPa wind shift (`−4.31°` southward rotation; `−4.70°` north of 5°S) reduces annual `r_SN` from `2.96%` to **`2.51%`** (6-day Lagrangian) or **`2.15%`** (1× rotation) in W26 (`2.61%` / `2.29%` in UTrack) and lowers Högner 8 Sv May–Sep direct/exogenous offsets (`β_E = 0.5`) from `8.73%/10.91%` to **`7.20%/9.25%`** (6-day) or **`6.11%/7.62%`** (1× rotation).

2. **Without hydrological ET double counting, net *basin-wide* forest stability under coupled CESM1.0.5 AMOC collapse diverges sharply across ecological resilience frameworks, northern domain extent, bias-correction method, and AMOC amplitude:**
   - **Coupled CESM1.0.5 hydrology inside `≤ 5.18°N` (416 cells, no second ET recycling step):** Spatially resolved monthly CESM1.0.5 anomalies yield positive basin-mean `ΔP` (**`+17.6 mm yr⁻¹`** `add`, clipped `+26.8`; **`+19.2 mm yr⁻¹`** `hyb` and `prop`) because southern wetting (`+111.0` to `+122.1 mm yr⁻¹`, `S ΔMCWD_hydro = −81.1` to `−72.1 mm`, `S ΔMCWD(E=100) = −89.3` to `−78.2 mm`) exceeds northern drying in annual volume (`−117.9` to `−130.0 mm yr⁻¹`), yet northern dry-season stress intensifies sharply due to CESM1.0.5's boreal-winter phase shift (`N ΔMCWD_hydro = +51.1` mm `add`, `+81.6` mm `hyb`; `N ΔP_DJF = −264.2 mm`). Non-double-counted annual deconvolution (`ΔP_ext = ΔP_CESM − R · ΔE_CESM`) confirms basin `ΔP` stays positive (`+11.7` W26 / `+8.5 mm yr⁻¹` UTrack at `β_E = 0.5`; `S = +105.6` to `+107.5 mm yr⁻¹`).
   - **Ecological resilience framework inside `≤ 5.18°N` (coupling moisture recycling ONLY to simulated forest loss / transpiration changes not represented in CESM1.0.5's static-vegetation CLM4):**
     * In the **Wunderling (2026) 416-cell local-adaptation cusp network** (exact `t → ∞` Tarski fixed point, residual `≤ 3.41×10⁻¹³`), coupled CESM1.0.5 monthly forcing drives **substantial northern tipping amplified by forest-loss moisture-recycling cascades (`VegLoss_Rec`)**: **`13.92%` (`Local_only`) → `17.46%` (`VegLoss_Rec`, W26: `N = 42.77%`, `S = 0.01%`, `casc = 3.55%`; `17.84%` with multi-bounce `β_hyd = 0.25` on forest-loss links; `19.62%` UTrack ERA5 [`20.52%` `mb0.25`]; `16.99%` 100-yr window; `4.50% → 14.13%` with a `350 mm` `MCWD_crit` floor)** for `CESM_full_monthly_add`, and **`15.22% → 25.82%` (W26: `N = 62.54%`, `S = 0.51%`, `casc = 10.60%`; `26.77%` `mb0.25`; `30.88%` UTrack [`37.08%` `mb0.25`]; `5.91% → 21.30%` with a `350 mm` floor)** for `CESM_full_monthly_hyb`. Limiting the Region 2 shift to its 90 in-box cells (`CESM_R2_box_only`) gives **`8.35% → 12.30%`** (W26; `18.82%` UTrack); proportional `CESM_full_prop` tips **`0.44% → 1.04%`** (`1.68%` UTrack); partial `≤ 8 Sv` proportional or Högner dipoles give **`0.00%`** tipping.
     * In the **MODIS-calibrated 2D tree-cover + wildfire + dynamic vegetation-transpiration recycling model** (empirical Flores et al. 2024 MODIS VCF KDE potentials from 287,483 observations, calibrated JD2026 Lévy fire scale `σ_JD = 1.25×10⁻⁴`, validated baseline **`4.78%`** `MAP` / **`10.23%`** `MCWD` degraded vs `16.15%` observed `< 60%` cover, `r = 0.40–0.47`), **southern dry-season relief yields modest net stabilization across `≤ 5.18°N` (`VegRec`, zero ET double counting)**: `CESM_full_monthly_add` gives **`Δdeg = −3.26 ± 0.11%`** (`MCWD`, `N = +0.05%`, `S = −5.60%`; `R_OFF = −3.13 ± 0.11%`; `MAP = −1.08 ± 0.08%`; `UTrack = −3.33 ± 0.11%`), `CESM_full_monthly_hyb` gives **`−2.46 ± 0.11%`** (`MCWD`, `N = +1.99%`, `S = −5.59%`; `R_OFF = −2.35 ± 0.11%`; `MAP = −0.54 ± 0.08%`; `UTrack = −2.50 ± 0.11%`), `CESM_full_prop` gives **`−1.77 ± 0.11%`**, and `Hogner_8Sv_vs_CESM_N` gives **`−1.80 ± 0.08%`**. Once hydrological ET double counting is removed, dynamic vegetation-transpiration recycling adds a slight **`−0.11 to −0.13 pp`** extra stabilization (retained southern transpiration) rather than eroding the southern buffer (`f_T = 0.50` gives `−3.36%` `add`, `−2.50%` `hyb`; `mb0.25` on `ΔE_veg` gives `−3.30%` `add`, `−2.49%` `hyb`; consistent across potential weightings `w_MCWD ∈ {0, 0.5, 1}` and thresholds `50%–70%`).
   - **Bias-corrected & validated northern boundary extension (`+5°N → +9°N`, Greater Amazon + Guiana Shield):** Raw CESM1.0.5 is severely dry-biased in northern South America (`796 mm yr⁻¹` on Guiana Shield vs **`2134 mm yr⁻¹`** observed in CRU TS v4.08 1991–2020; `1373` vs `2333` W26 / `2532 mm yr⁻¹` CRU north of `+2°N`). Bias-correcting onto **CRU TS v4.08 (1991–2020)** monthly precipitation raises baseline spatial correlation against independent **MODIS-TERRA C6.1 MOD44B 0.5°** observed forest cover from `r = 0.175` (raw CESM) to **`r = 0.601`** deterministic and **`r = 0.691`** stochastic (`n = 756` land cells). Extending from `+5°N` to `+9°N` without ET double counting shifts coupled annual `ΔP` negative (**`+31.8 → −34.6 mm yr⁻¹`** `add` and **`+19.1 → −88.8 mm yr⁻¹`** `hyb` on all 756 land cells; **`−40.0 → −69.7`** `add` and **`−73.6 → −138.1 mm yr⁻¹`** `hyb` on the 479 observed forested cells `MODIS VCF ≥ 0.45`). In the stochastic MODIS-KDE model (`VegRec`), extending `+5°N → +9°N` shifts `Δdeg` upward on all 756 land cells from `−1.70% → +1.78 ± 0.11%` (`add`) and `−1.06% → +4.91 ± 0.11%` (`hyb`), while on observed forested cells (`n = 452 → 479`, excluding Orinoco Llanos savanna, Cerrado, and Andes) it shifts from **`−0.63% → −0.09 ± 0.07%`** (`add`, near-neutral) and **`+0.20% → +2.41 ± 0.10%`** (`hyb`, modest net destabilization).

**Bottom line:** Within the fixed-CO₂, fixed-land-use models tested here, *southern dry-season wetting and the recycled moisture it exports northward across 5°S do not fully offset northern drying* (`1.19%–1.22%` embedded in coupled CESM1.0.5 annually and `0.04%` in DJF; `8.7%–10.3%` direct or `10.9%–14.2%` exogenous in May–Sep at `β_E = 0.5`, and `17.5%–20.5%` direct or `28.2%–42.1%` exogenous at `β_E = 1.0` in Högner 8 Sv dipoles, reduced further by southward AMOC-off wind shifts). Across the *basin as a whole*, removing ET double counting clarifies that the net forest-stability sign hinges on ecological resilience structure and domain/bias-correction choice: inside `≤ 5.18°N`, local-adaptation cusp tipping shows substantial northern-dominated net destabilization amplified by forest-loss cascades (`13.92% → 17.46%` `add`, `15.22% → 25.82%` `hyb` in W26; `19.62%` / `30.88%` in UTrack), whereas the MODIS-calibrated universal-threshold fire model shows modest net stabilization (`−3.26%` `add`, `−2.46%` `hyb`), shifting toward near-neutral (`−0.09%` `add`) or modest net loss (`+2.41%` `hyb` on observed forest; `+1.78%` / `+4.91%` on all land) when bias-corrected with CRU TS v4.08 and extended north to `+9°N`.

---

## 2. Open Data Sources & Provenance

All datasets were retrieved directly from public permanent repositories (HTTP 200, no authentication) and are both pre-packaged in `data/` and rebuildable via `code/00_build_data_bundle.py` (`AUTO_DOWNLOAD=1`) and `code/00b_build_utrack_data.py`:

1. **CESM1.0.5 AMOC-on vs AMOC-off coupled GCM output:**
   - **van Westen, Kliphuis & Dijkstra (2024)**, *Science Advances* `10.1126/sciadv.adk1189`, GitHub `RenevanWesten/SA-AMOC-Collapse/Data/CESM/`: `AMOC_transport_depth_0-1000m.nc` (yr `1–50`: **`16.03 ± 0.81 Sv`**, yr `2151–2200`: **`−0.19 ± 0.62 Sv`**, `ΔΨ = −16.22 Sv`), annual 50-yr `PREC_EVAP` (both `PREC` and `EVAP`), `TEMP_2m_PSL`, `Z3_UV_850_hPa`, `ITCZ` (`−75°..−50°W` centroid shifts **`−2.79°`** southward), and Region 2 monthly climatology (`[−8°, +2°N] × [−70°, −60°W]`). On the 416 Wunderling cells: `P₀ = 1864.9 mm yr⁻¹`, `ΔP = +17.6 mm yr⁻¹ (+0.94%)`, `E₀ = 1298.4 mm yr⁻¹`, `ΔE = +10.8 mm yr⁻¹` (`N = −25.83`, `S = +36.03 mm yr⁻¹`), `ΔT = −0.43 K`.
   - **Spatially resolved monthly CESM1.0.5 precipitation** from **Jacques-Dumas & Dijkstra (2026)**, GitHub `ValerianJD/Codes_Amazon_AMOC/Amazon_model/` (`PREC_Amazon_year_0001-0100.nc` and `2101-2200.nc`, `1200 × 30 × 25`, matching van Westen et al. 2024 annual `PREC` anomalies on the 416 cells to **`r = 1.000000`**; monthly `EVAP` is not published in either archive).
2. **Wunderling et al. (2026) Amazon 416-cell hydrology, moisture-recycling network & forest cover** — *Nature* 654, 114–120 (`10.1038/s41586-026-10456-0`), Figshare `10.6084/m9.figshare.28191128` (`amazon_code.zip`): 416 cells (`lat ∈ [−20.26°, +5.18°]`, `lon ∈ [−78.75°, −50.00°]`), `hydrological_year_average_conditions` (`P = 1966.1`, `E = 1165.2 mm yr⁻¹`), `scenario_ssp245_decade2020_month01..12.nc` (cross-checked vs `ssp126_decade2090`, `r = 0.9799`), `100` Beta(2.53, 2.53) adaptive-capacity samples on `[0.75, 1.25]`, and `forest_cover_scenarios_amazon_ssp245_2015-2099.nc` (2015 basin mean `82.07%`, `< 60%` = `16.15%`).
3. **UTrack ERA5 2008–2016 1.0° Lagrangian moisture-recycling database** — Tuinenburg, Theeuwen & Staal (2020), *ESSD* 12, 3177–3188, PANGAEA `10.1594/PANGAEA.912710`: all 12 monthly 1.0° files decoded via `code/00b_build_utrack_data.py` (`exp(−0.1 × raw)`, `255 → 0`, global row normalization), sliced to South America `[−22°, +12°] × [−82°, −46°]` (1295 cells; SA retention `0.522` in Aug to `0.797` in Nov), and mass-reconciled (`∑_j M_ij ≤ 0.90 P_i`, `∑_i M_ij ≤ E_j`), giving annual flow ratio **`1.1186`** vs W26, `imp/P = 0.3142`, and matrix correlation **`r = 0.7388`**.
4. **Flores et al. (2024) MODIS VCF no-deforestation observations & ERA5 vegetation cover** — via `ValerianJD/Codes_Amazon_AMOC/Amazon_model/`: 287,483 MODIS VCF observations of tree cover vs MAP and MCWD, plus `Tree_cover_region_1..4.nc`.
5. **CRU TS v4.08 observed monthly precipitation (1991–2020)** — Harris et al. (2020), *Scientific Data* 7, 109, UEA Climatic Research Unit (`cru_ts4.08.1991.2000/2001.2010/2011.2020.pre.dat.nc.gz`, 0.5° global gauge-based climatology): used to bias-correct the extended Greater Amazon + Guiana Shield (`−20°S..+9°N`) baseline. On the 416 Wunderling cells, CRU annual `P = 2175.5` vs W26 `1966.1 mm yr⁻¹` (`r = 0.567`); north of `+2°N` (`n = 16`), CRU `2532.4` and W26 `2333.1` vs raw CESM `1372.9 mm yr⁻¹`; on the Guiana Shield (`+5°..+9°N, −68°..−52°W`), CRU **`2134.1 mm yr⁻¹`** vs raw CESM `796.1 mm yr⁻¹`.
6. **MODIS-TERRA C6.1 MOD44B 0.5° observed forest cover (2023)** — Universität Hamburg ICDC (`DOI 10.25592/uhhfdm.16656`, `MODIS-TERRA_C6.1__MOD44B__ForestCoverFraction__LPDAAC__GLOBAL__0.5degree__UHAM-ICDC__20230306__fv0.01.nc`): used to validate the bias-corrected `+5°N to +9°N` extension and separate observed forested cells (`MODIS VCF ≥ 0.45`, matching W26's 416-cell spatial pattern at `r = 0.925`) from Orinoco Llanos savanna, Cerrado, and Andes.
7. **Literature directly consulted:** Högner et al. (2025), *Environ. Res. Lett.* 20, 074026; Akabane et al. (2024), *Nature Geoscience* 17, 1284–1290; Jacques-Dumas & Dijkstra (2026), `arXiv:2508.13383v2`; Flores et al. (2024), *Nature* 626, 555–564; Wunderling et al. (2024), *ESD* 15, 41–77. *(NAHosMIP monthly archives on Zenodo returned HTTP 403 and CEDA requires registration; neither was bypassed.)*

---

## 3. Part 1: Directional Asymmetry, Non-Double-Counted CESM1.0.5 Decomposition & Dry-Season Offsets (`code/01_moisture_recycling_analysis.py`)

### 3.1 Avoiding Hydrological ET Double Counting on Coupled GCM Anomalies
Let $R_m(i,j)$ be the fraction of evaporation from cell $j$ that precipitates in cell $i$ during month $m$ ($\Delta P^{\text{rec}}_{i,m} = \sum_j R_m(i,j) \Delta E_{j,m}$).
- For an **exogenous (pre-recycling) oceanic rainfall forcing** $\Delta P^{\text{ext}}_m$ with linear ET elasticity $\beta_{E,j,m} = \partial E_{j,m}/\partial P_{j,m}$, the equilibrium coupled response satisfies:
  $$\Delta P^{\text{tot}}_m = \left(I - R_m \operatorname{diag}(\beta_{E,m})\right)^{-1} \Delta P^{\text{ext}}_m, \qquad \Delta P^{\text{tot}}_m - \Delta P^{\text{ext}}_m = R_m \Delta E^{\text{tot}}_m.$$
- **Critical distinction for coupled GCM output:** CESM1.0.5's AMOC-off minus AMOC-on anomaly $(\Delta P_{\text{CESM}}, \Delta E_{\text{CESM}})$ is **already a coupled equilibrium** ($\Delta P^{\text{tot}}$). Applying $(I - R_m \operatorname{diag}(\beta_E))^{-1}$ directly to $\Delta P_{\text{CESM}}$ double-counts hydrological ET (producing an unphysical second ET change of `~−93 mm yr⁻¹` N and `+14 mm yr⁻¹` S on top of CESM's own `−25.8` and `+36.0 mm yr⁻¹`, and spuriously cutting CESM's southern rainfall increase from `+111` to `+28 mm yr⁻¹`). We therefore **remove this step completely** for all coupled CESM1.0.5 runs:
  1. In **Part 1**, we diagnose the recycling *already embedded* in CESM1.0.5 via the exact identity $\Delta P^{\text{rec,CESM}} = R \Delta E_{\text{CESM}}$ and implied non-recycled external forcing $\Delta P^{\text{ext,CESM}} = \Delta P_{\text{CESM}} - R \Delta E_{\text{CESM}}$. To test sensitivity to alternative annual ET elasticities $\beta_E$, we apply $(I - \beta_E R)^{-1}$ **only to the deconvolved** $\Delta P^{\text{ext,CESM}}$, never to $\Delta P_{\text{CESM}}$.
  2. In **Parts 2 and 3**, coupled CESM1.0.5 monthly precipitation anomalies are applied directly (`enable_direct_rec = False`), and moisture recycling acts **solely on simulated dynamic forest-loss / tree-cover transpiration changes** that CESM1.0.5's static-vegetation land model (CLM4) does not represent.
  3. For **Högner-anchored dry-season dipoles**, we report **both** the direct single-step export $R_{N\leftarrow S} (\beta_E \Delta P_S)$ (treating Högner's empirical `+4.8%/Sv` southern wetting as an observed total rainfall change, no second matrix inversion) **and** the exogenous-forcing Neumann upper bound $(I - R_m \operatorname{diag}(\beta_E))^{-1} \Delta P^{\text{ext}}$ (treating the dipole as oceanic forcing prior to recycling).

For a two-region dipole $(\delta_N < 0,\; \delta_S > 0)$ with $q_{ab} = r_{a\to b}\beta_a$:
- **Full northern offset ($\Delta P_N \ge 0$):** requires $\Delta V_S / |\Delta V_N| \ge 1 / q_{SN}$ (direct total-`ΔP`) or $\delta V_S / |\delta V_N| \ge (1 - q_{SS}) / q_{SN}$ (exogenous Neumann).
- **Zero basin-mean $\Delta P$ (exogenous):** requires $\delta V_S / |\delta V_N| \ge (1 - q_{SS} + q_{NS}) / (1 - q_{NN} + q_{SN})$, which exceeds $1$ iff $\beta_N e_N > \beta_S e_S$, where $e_a = r_{aN} + r_{aS}$.

### 3.2 Directional Asymmetry & Subregional CESM1.0.5 Seasonality Audit

| Dataset & Season (`div = 5°S`) | `r_NN` | `r_NS` (`N→S`) | `r_SN` (`S→N`) | `r_SS` | `e_N` | `e_S` | `ΔV_S/\|ΔV_N\|` offset N (`β=0.5`, dir / exog) | `δV_S/\|δV_N\|` basin=0 (`β=0.5`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W26 416, ANN | 0.3051 | **0.2118** | **0.0296** | 0.3528 | **0.5168** | 0.3824 | **67.6× / 55.7×** | **1.078** |
| W26 416, MJJAS | 0.2611 | 0.0284 | 0.0492 | 0.1164 | **0.2895** | 0.1656 | **40.7× / 38.3×** | **1.069** |
| W26 416, DJF | 0.2653 | **0.4265** | **0.0094** | 0.5006 | **0.6918** | 0.5099 | **213.6× / 160.2×** | **1.104** |
| UTrack-recon 416, ANN | 0.3741 | **0.2435** | **0.0296** | 0.3696 | **0.6175** | 0.3991 | — | — |
| UTrack-recon 416, MJJAS | 0.4031 | 0.0599 | 0.0568 | 0.1620 | **0.4630** | 0.2187 | — | — |
| UTrack-recon 416, DJF | 0.2717 | **0.4510** | **0.0026** | 0.4678 | **0.7228** | 0.4704 | — | — |
| UTrack-recon 756 land, ANN | 0.5652 | **0.2314** | **0.0418** | 0.4862 | **0.7966** | 0.5280 | — | — |

Dividing-latitude checks (W26 ANN, `β = 0.5`): `div = −8°S` gives `r_SN = 3.61%`, `r_NS = 16.79%`, thresholds `55.5×` dir / `47.0×` exog; `div = 0°` gives `r_SN = 1.40%`, `r_NS = 30.67%`, thresholds `143.1×` dir / `113.2×` exog.

**Spatially resolved CESM1.0.5 monthly seasonality audit (yr `1–50` vs `2151–2200`, Fig. 1c):**

| Subregion | `n` cells | `P_on → P_off` (`mm yr⁻¹`) | Annual `ΔP` | `DJF` ratio (`P_off/P_on`) | `MJJAS` ratio | `JAS` ratio |
|---|---:|---:|---:|---:|---:|---:|
| CESM Region 2 (`[−8,2]°N, [−70,−60]°W`) | 90 | 2099 → 1803 | −295.7 | **0.35×** | 1.57× | 2.38× |
| Outside Region 2, `lat > −8°S` (all) | 145 | 2013 → 2054 | +40.7 | **0.65×** | 1.49× | 2.12× |
| — NW Amazon (`lat > −8°S, lon < −70°W`) | 66 | 2417 → 2407 | −9.6 | **0.77×** | 1.35× | 1.45× |
| — East Amazon (`lat > −8°S, lon > −60°W`) | 66 | 1748 → 1893 | +145.5 | **0.52×** | 1.85× | **4.56×** |
| — Far North (`lat > +2°N`, vs W26 `2333`) | 16 | 1372 → 1173 | −199.4 | **0.36×** | 1.02× | 1.65× |
| South Amazon (`lat ≤ −8°S`) | 181 | 1622 → 1780 | +157.7 | 0.98× | **1.60×** | 1.42× |
| Guiana Shield (`+5..+9°N, −68..−52°W`; CRU `2134`) | 14 (CESM) | 796 → 299 | **−496.6** | 0.71× | **0.29×** | 0.32× |

### 3.3 Coupled CESM1.0.5 Anomalies, Embedded Recycling & Högner Dry-Season Offsets

**Table 3a — Coupled CESM1.0.5 anomalies on 416 cells (direct, NO second hydrological recycling step):**

| Scenario | Basin `ΔP` (`clip`, `n_neg`) | N `ΔP` / S `ΔP` (`mm yr⁻¹`) | Basin `ΔMCWD_h` (N / S, `mm`) | `ΔMCWD(E=100)` (N / S, `mm`) |
|---|---:|---:|---:|---:|
| `CESM_full_prop` | +19.2 (+19.2, 0) | −130.0 / +122.1 | +0.3 (+10.6 / −6.7) | +7.8 / −11.9 |
| `CESM_half_monthly_add` | +8.8 (+9.5, 19) | −58.9 / +55.5 | −43.0 (−33.4 / −49.6) | −43.7 / −54.8 |
| **`CESM_full_monthly_add`** (50 yr) | **+17.6** (+26.8, 96) | **−117.9 / +111.0** | **−27.2** (**+51.1** / **−81.1**) | **+34.8 / −89.3** |
| **`CESM_full_monthly_hyb`** (50 yr) | **+19.2** (+19.2, **0**) | **−130.0 / +122.1** | **−9.4** (**+81.6** / **−72.1**) | **+67.8 / −78.2** |
| `CESM_full_monthly_100yr` (add) | +31.1 (+39.3, 91) | −94.6 / +117.8 | −28.5 (+43.6 / −78.1) | +27.5 / −87.1 |
| `CESM_R2_box_only` (90 cells diag.) | +19.2 (+19.2, 0) | −130.0 / +122.1 | +5.4 (+44.3 / −21.4) | +38.4 / −26.7 |

**Table 3b — Embedded recycling ALREADY inside coupled CESM1.0.5 (`R · ΔE_CESM`) & non-double-counted annual deconvolution (`ΔP_ext = ΔP_CESM − R · ΔE_CESM`):**

| Matrix | Coupled `ΔP` (Bas / N / S) | CESM `ΔE` (Bas / N / S) | Embedded `R·ΔE` (Bas / N / S) | Implied `ΔP_ext` (Bas / N / S) | Embedded `S→N` (`mm yr⁻¹`, % of N ext / tot) | Deconv. `β=0.25` (Bas / N / S) | Deconv. `β=0.50` (Bas / N / S) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **W26 416** | +17.6 / −117.9 / +111.0 | +10.8 / −25.8 / +36.0 | +2.1 / −8.9 / +9.7 | +15.5 / −109.0 / +101.3 | **`+1.30`** (**1.19%** / 1.10%) | +13.9 / −117.6 / +104.6 | +11.7 / −127.3 / +107.5 |
| **UTrack 416** | +17.6 / −117.9 / +111.0 | +10.8 / −25.8 / +36.0 | +1.5 / −11.8 / +10.7 | +16.1 / −106.1 / +100.4 | **`+1.29`** (**1.22%** / 1.09%) | +13.1 / −118.0 / +103.5 | +8.5 / −132.2 / +105.6 |

Because CESM1.0.5's effective southern elasticity (`β_CESM,S = 0.324`) exceeds its northern elasticity (`β_CESM,N = 0.219`, ratio `1.48`, Fig. 2a), CESM's embedded recycling adds `+1.5` to `+2.1 mm yr⁻¹` to the 416-cell basin mean while `S → N` offsets only `1.19%–1.22%` of implied northern external drying. Because CESM1.0.5 publishes annual rather than monthly `EVAP`, we bound the seasonal uncertainty explicitly across four monthly partitions of each cell's exact annual `ΔE_CESM`: `E_hydro`-weighted (`1.19%` W26 / `1.22%` UTrack ANN; `0.04%` / `0.01%` DJF), Budyko-weighted (`1.32%` / `1.45%` ANN; `0.01%` / `0.00%` DJF), an upper-bound 100%-in-May–Sep partition (`≤ 1.86%` W26 / `≤ 2.00%` UTrack ANN; `0.00%` DJF), and a 100%-in-DJF partition (`≤ 0.15%` W26 / `≤ 0.03%` UTrack DJF). Thus CESM's embedded `S → N` offset is bounded below `2.0%` annually and `0.15%` in DJF regardless of seasonal `ΔE` timing.

**Table 3c — Högner-anchored 8 Sv dry-season dipoles (416 cells, `div = 5°S`, Direct total-`ΔP` AND Exogenous Neumann):**

| Scenario | Elasticity | W26 `S→N` Direct (**ANN** / **MJJAS**) | W26 `S→N` Exog. (**ANN** / **MJJAS**) | UTrack `S→N` Direct (**ANN** / **MJJAS**) | UTrack `S→N` Exog. (**ANN** / **MJJAS**) | W26 Exog. Basin `ΔP` |
|---|---|---:|---:|---:|---:|---:|
| **`Hogner_8Sv_vs_CESM_N`** | `β = 0.5` | **4.46% / 8.73%** | **5.57% / 10.91%** | **5.25% / 10.27%** | **7.24% / 14.18%** | +8.3 |
| **`Hogner_8Sv_vs_CESM_N`** | `β = 1.0` | **8.91% / 17.45%** | **14.42% / 28.24%** | **10.49% / 20.54%** | **21.51% / 42.11%** | +2.2 |
| **`Hogner_8Sv_vs_CESM_N`** | Budyko | **4.11% / 8.06%** | **4.58% / 8.97%** | **5.10% / 9.98%** | **6.12% / 11.97%** | +13.9 |
| `Hogner_8Sv_eqVol_ANN` | `β = 0.5` / `1.0` / Bud | 3.20/8.38% · 6.41/16.76% · 2.96/7.74% | 4.00/10.48% · 10.37/27.13% · 3.29/8.61% | 3.77/9.87% · 7.54/19.74% · 3.66/9.59% | 5.20/13.62% · 15.46/40.45% · 4.40/11.50% | −8.2 / −28.6 / +1.8 |
| `Hogner_8Sv_eqVol_MJJAS` | `β = 0.5` / `1.0` / Bud | 3.20% · 6.41% · 2.96% | 4.00% · 10.37% · 3.29% | 3.77% · 7.54% · 3.66% | 5.20% · 15.46% · 4.40% | −2.2 / −6.3 / +3.5 |

- **Soil-moisture carry-over** (`Hogner_8Sv_vs_CESM_N`, W26, `β_E = 0.5`): `τ = 0 → 1 → 3 mo` reduces May–Sep `S → N` offset from **8.73% → 7.25% → 4.85%** (direct) and **10.91% → 8.78% → 5.69%** (exogenous), and annual from **4.46% → 3.87% → 2.97%** (direct) and **5.57% → 4.71% → 3.56%** (exogenous), because lagging southern rain shifts ET into Oct–Dec when winds blow southward.
- **Observed CRU TS v4.08 Penman-Monteith PET validation & PET multiplier check:** Using observed 1991–2020 CRU TS v4.08 Penman-Monteith PET (`1157.7 mm yr⁻¹` basin mean vs `1569.6 mm yr⁻¹` for the `1.15 × max_m E_m` heuristic; `β_MJJAS,S = 0.817` vs `β_DJF = 0.141`) lowers `Hogner_8Sv_vs_CESM_N` May–Sep `S → N` offsets even further to **`5.40%` direct / `5.75%` exogenous** in W26 (`6.69%` / `7.49%` in UTrack; `Hogner_8Sv_eqVol_ANN` basin `ΔP = +1.75 mm yr⁻¹`). Across heuristic PET multipliers `1.0× / 1.15× / 1.5× / 2.0× max_m E_m`, `Hogner_8Sv_vs_CESM_N` May–Sep offsets span `7.17% / 8.06% / 9.86% / 11.79%` (direct) and `7.86% / 8.97% / 11.40% / 14.35%` (exogenous); `Hogner_8Sv_eqVol_ANN` basin `ΔP` shifts `+2.00 / +1.84 / +1.09 / −0.62 mm yr⁻¹`.

### 3.4 CRU TS v4.08 Bias-Corrected Northern-Boundary Cutoff Sweep (`+5°N → +9°N`, No Double Counting)

| `max_lat` | All valid land (`n`) | CRU `P₀` (raw CESM `P₀`) | Coupled `ΔP_add` (`% CRU`) | Coupled `ΔP_hyb` (`% CRU`) | Embedded `S→N` | Forested (`MODIS ≥ 0.45`, `n`) | Forest `ΔP_add` / `ΔP_hyb` (`mm yr⁻¹`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `+5°N` | 683 | 2075 (1785) | +31.8 (+1.53%) | +19.1 (+0.92%) | 1.30% | 452 | **−40.0 / −73.6** |
| **`+6°N`** | 703 | 2090 (1779) | +12.5 (+0.60%) | **−13.2 (−0.63%)** | 1.07% | 463 | **−51.4 / −102.7** |
| `+7°N` | 722 | 2089 (1769) | **−7.2 (−0.34%)** | **−41.9 (−2.01%)** | 0.90% | 472 | **−61.3 / −121.8** |
| `+8°N` | 740 | 2080 (1752) | **−23.4 (−1.12%)** | **−67.7 (−3.25%)** | 0.80% | 477 | **−67.7 / −132.7** |
| **`+9°N`** | 756 | 2067 (1730) | **−34.6 (−1.67%)** | **−88.8 (−4.30%)** | **0.75%** | 479 | **−69.7 / −138.1** |

On the `+5°..+9°N` strip (`n = 73` land cells), raw CESM1.0.5 `P₀` is `1223 mm yr⁻¹` against observed CRU TS v4.08 `1986 mm yr⁻¹` (`796` vs `2134 mm yr⁻¹` on the Guiana Shield box). Even without ET double counting, extending north from `+5°N` to `+9°N` flips all-land annual `ΔP` negative (`+31.8 → −34.6` `add`, `+19.1 → −88.8 mm yr⁻¹` `hyb`), deepens drying across observed forested cells (`−40.0 → −69.7` `add`, `−73.6 → −138.1 mm yr⁻¹` `hyb`), and reduces embedded `S → N` offset from `1.30%` to `0.75%`.

---

## 4. Part 2: Wunderling (2026) 416-Cell Cusp Network — Forest-Loss Moisture Cascades Only (`code/02_cusp_network_model.py`)

We drive Wunderling et al. (2026)'s 416-cell local-adaptation cusp network directly with coupled CESM1.0.5 monthly precipitation anomalies (`enable_direct_rec = False`, **zero hydrological ET double counting**) and activate moisture-recycling cascades **only for simulated forest tipping (`VegLoss_Rec`, `W[i,j] ≥ 0`)**, which CESM1.0.5's static-vegetation CLM4 does not represent. As a secondary non-double-counted check (`VegLoss_Rec_mb0.25`), we apply `(I − 0.25 R_m)⁻¹` solely to the forest-loss moisture deficit `M_m` (never to `ΔP_CESM`). Exact minimal equilibria accessible from `x = −1` are solved via **Tarski monotone fixed-point iteration** (`max_ode_residual ≤ 3.41×10⁻¹³`, verified `0/4160` mismatches vs `t_max = 1500` RK4).

| Scenario | `Local_only` (no veg rec.) | **`VegLoss_Rec` W26** [N / S / casc] | `VegLoss_Rec_mb0.25` (W26) | **`VegLoss_Rec` UTrack** [N / S / casc] | `VegLoss_Rec` W26 (`350 mm` floor) |
|---|---:|---:|---:|---:|---:|
| `CESM_quarter_prop` / `half_prop` | 0.00% | 0.00% | 0.00% | — | 0.00% |
| `CESM_full_prop` | 0.44% | **1.04%** [2.55 / 0.00 / 0.60] | 1.09% | **1.68%** [4.06 / 0.04 / 1.24] | 0.86% (Local 0.44%) |
| **`CESM_half_monthly_add`** | 3.19% | **5.54%** [13.57 / 0.00 / 2.35] | 5.59% | — | — |
| **`CESM_full_monthly_add`** (50 yr) | **13.92%** | **17.46%** [42.77 / 0.01 / 3.55] | **17.84%** | **19.62%** [46.82 / 0.87 / 5.71] | **14.13%** (Local 4.50%, `3.1×`) |
| **`CESM_full_monthly_hyb`** (50 yr) | **15.22%** | **25.82%** [62.54 / 0.51 / 10.60] | **26.77%** | **30.88%** [67.85 / 5.39 / 15.66] | **21.30%** (Local 5.91%, `3.6×`) |
| `CESM_full_monthly_100yr` (add) | 13.50% | **16.99%** [41.59 / 0.02 / 3.49] | 17.34% | — | — |
| `CESM_R2_box_only` (90 cells diag.) | **8.35%** | **12.30%** [30.08 / 0.04 / 3.95] | 12.84% | **18.82%** [43.58 / 1.75 / 10.47] | **9.92%** (Local 1.25%) |
| *`CESM_R2_extrap_hyp` (retired hyp.)* | *15.71%* | *20.44% [50.10 / 0.00 / 4.73]* | *20.82%* | — | — |
| `Hogner_4Sv` / `8Sv_vs_CESM_N` | 0.00% | 0.00% | 0.00% | — | 0.00% |
| `Hogner_16Sv_vs_CESM_N` | 0.44% | **1.01%** [2.48 / 0.00 / 0.57] | 1.04% | — | — |

- **Key physical behavior without ET double counting:** Under `VegLoss_Rec`, tipped area reaches **`17.46%` (`add`) and `25.82%` (`hyb`)** in W26 (`19.62%` / `30.88%` in UTrack; `20.52%` / `37.08%` UTrack `mb0.25`), while **southern tipping remains near zero (`0.01%–0.51%` W26)** because CESM1.0.5's `+111 to +122 mm yr⁻¹` southern wetting is preserved intact. Nevertheless, unrepresented forest-loss cascades still amplify northern tipping substantially (`+3.55 pp` on `add`, `+10.60 pp` on `hyb`, and `3.1×–3.6×` amplification under a `350 mm` `MCWD_crit` floor).
- **Network & parameter robustness (`VegLoss_Rec`):** W26 `SSP1-2.6 2090s` vs `SSP2-4.5 2020s` gives `17.57%` vs `17.46%` (`add`) and `25.88%` vs `25.82%` (`hyb`). Scaling baseline moisture links by CESM1.0.5's AMOC-off ET ratio `M_20 × (E_off/E_on)` leaves tipping virtually unchanged (`17.35%` `add`, `25.62%` `hyb`, `0.78%` `prop`; `|Δ| ≤ 0.26 pp`). Non-double-counted annual deconvolution on `CESM_full_prop` (`ΔP_ext = ΔP_CESM − R·ΔE_CESM`) yields `VegLoss_Rec` tipping of `0.72% / 0.95% / 1.48% / 4.73%` at `β_E = 0.0 / 0.25 / 0.5 / 1.0`. Adaptive-capacity margin `[0.5, 1.0] / [0.75, 1.25] / [1.0, 1.5] σ` gives `16.96%→24.21%`, `13.92%→17.49%`, and `11.21%→15.29%` on `CESM_full_monthly_add` (`2.78%→14.60%`, `0.49%→1.02%`, `0.24%→0.25%` on `prop`). Counterfactuals (`N_drying_only` vs full dipole): `17.44%` vs `17.46%` (`add`) and `25.48%` vs `25.82%` (`hyb`), while `S_wetting_only = 0.00%`. In the parametric 2D phase diagram (Fig. 3c), at `φ_div = 0°`, `ΔΨ = 16.22 Sv`, basin-mean `ΔP = +128.0 mm yr⁻¹` yet `1.82%` still tips.

---

## 5. Part 3: MODIS-Calibrated 2D Tree-Cover + Wildfire + Vegetation Recycling Model (`code/03_fire_treecover_model.py`)

### 5.1 Calibration & Observational Validation (416-Cell `≤ 5.18°N` Basin)
Part 3 combines (1) full-2D-covariance empirical MODIS VCF KDE potentials `U_MAP(T, MAP)` and `U_MCWD(T, MCWD)` from 287,483 Flores et al. (2024) no-deforestation observations (`h_s = 3.0`, FFT verified vs `scipy.stats.gaussian_kde` to `r = 0.997`), (2) exact JD2026 Eq. (4) wildfire damage with compound-Poisson one-sided `α = 0.5, β = −1` Lévy jumps at JD2026's calibrated jump amplitude **`σ_JD = 0.05 × 0.05² = 1.25×10⁻⁴`** (plus `σ_HI = 1.0×10⁻³`), and (3) **dynamic vegetation-transpiration moisture recycling ONLY (`VegRec`, `enable_direct_rec = False`, ZERO ET double counting!)**: `ΔP_veg,m = R_m (f_T E_h (T − T_0)/T_0)` with `f_T = 0.30` (plus `f_T = 0.50` and multi-bounce `mb0.25` on `ΔE_veg` only), run with paired CRN (`n_mc = 100`, `t_max = 200 yr`, `dt = 0.2 yr`, `dt_rec = 1.0 yr`).

**Baseline (`ΔΨ = 0`) validation against Wunderling (2026) present-day 416-cell forest cover (Fig. 4a):**

| Dataset / Baseline Configuration | Basin Mean `T` | North Mean `T` | South Mean `T` | Area `< 60%` / Deg. (N / S) | Bias vs Obs 2015 | RMSE | Spatial `r` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Observed W26 (2015, incl. deforestation)** | **82.07%** | **89.24%** | **77.13%** | **16.15%** (7.74% / 21.95%) | — | — | — |
| Observed W26 (2020) | 81.53% | 88.74% | 76.55% | 16.63% (8.33% / 22.35%) | −0.54 pp | — | — |
| Model deterministic MODIS KDE `T₀` | **79.13%** | 81.00% | 77.84% | **1.17%** | −2.94 pp | 0.226 | 0.358 |
| **Model `MAP_VegRec` (`σ_JD = 1.25×10⁻⁴`)** | **76.38%** | 79.31% | 74.36% | **4.78%** (3.07% / 5.99%) | −5.69 pp | 0.226 | **0.403** |
| **Model `MCWD_VegRec` (`σ_JD = 1.25×10⁻⁴`)** | **73.47%** | 78.28% | 70.16% | **10.23%** (4.97% / 13.93%) | −8.60 pp | 0.228 | **0.472** |
| Model `MCWD_HI_VegRec` (`σ_HI = 1.0×10⁻³`) | 66.01% | 74.73% | 60.00% | 23.60% (11.34% / 32.22%) | −16.06 pp | 0.271 | 0.470 |

### 5.2 Paired CRN Scenario Results (416-Cell `≤ 5.18°N` Basin, Zero ET Double Counting)

| Scenario (416 cells, `≤ 5.18°N`) | `MAP_OFF` | `MAP_VegRec` | `MCWD_OFF` | **`MCWD_VegRec` (`f_T=0.3`)** [N / S] | `MCWD_VegRec` (`f_T=0.5`) | `MCWD_VegRec` (`mb0.25`) | `MCWD_HI_VegRec` (`σ=10⁻³`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `CESM_half_prop` | −0.74 ± 0.05% | −0.77 ± 0.05% | −1.13 ± 0.07% | **−1.21 ± 0.07%** [−0.25 / −1.89] | −1.25% | −1.25% | −1.81 ± 0.10% |
| `CESM_full_prop` | −0.84 ± 0.07% | −0.88 ± 0.07% | −1.66 ± 0.10% | **−1.77 ± 0.11%** [+0.03 / −3.05] | −1.85% | −1.79% | −3.02 ± 0.14% |
| `CESM_half_monthly_add` | −1.07 ± 0.06% | −1.10 ± 0.06% | −2.89 ± 0.09% | **−3.03 ± 0.09%** [−1.90 / −3.82] | −3.09% | −3.05% | −5.85 ± 0.13% |
| **`CESM_full_monthly_add`** | −1.04 ± 0.08% | **−1.08 ± 0.08%** | −3.13 ± 0.11% | **−3.26 ± 0.11%** [+0.05 / −5.60] | **−3.36%** | **−3.30%** | **−6.74 ± 0.16%** |
| **`CESM_full_monthly_hyb`** | −0.53 ± 0.08% | **−0.54 ± 0.08%** | −2.35 ± 0.11% | **−2.46 ± 0.11%** [+1.99 / −5.59] | **−2.50%** | **−2.49%** | **−4.85 ± 0.16%** |
| `CESM_R2_box_only` (90 cells) | −0.89 ± 0.07% | −0.92 ± 0.07% | −1.94 ± 0.10% | **−2.06 ± 0.10%** [+0.15 / −3.62] | −2.14% | −2.09% | −3.62 ± 0.14% |
| `Hogner_8Sv_vs_CESM_N` | −0.62 ± 0.06% | −0.67 ± 0.06% | −1.68 ± 0.08% | **−1.80 ± 0.08%** [−0.26 / −2.89] | −1.91% | −1.84% | −3.32 ± 0.10% |

- **Key calibrated Part 3 finding (Fig. 4b):** With `VegRec` coupling dynamic vegetation transpiration only (zero ET double counting), inside `≤ 5.18°N` **every scenario is net stabilizing** (`−3.26%` `add`, `−2.46%` `hyb`, `−1.77%` `prop`), and dynamic vegetation-transpiration recycling adds a slight **`−0.11 to −0.13 pp`** extra stabilization (retained southern transpiration under southern dry-season relief `S ΔMCWD(E=100) = −78` to `−89 mm`) rather than eroding the southern buffer.
- **Robustness (`MCWD_VegRec`, `σ_JD`):** UTrack ERA5 416 gives **`−1.83 ± 0.10%`** (`prop`), **`−3.33 ± 0.11%`** (`add`), and **`−2.50 ± 0.11%`** (`hyb`); 100-yr CESM window gives **`−3.38 ± 0.11%`**. Across `σ_jump = 0 / 1.25×10⁻⁴ / 5×10⁻⁴ / 10⁻³ / 2×10⁻³`, `CESM_full_monthly_hyb` shifts `+0.48% / −2.52% / −3.78% / −4.77% / −5.85%` (fire-driven baseline degradation in the south responds more strongly to southern dry-season wetting); across bandwidths `h_s = 2 / 3 / 5`, `add` is `−2.60% / −3.29% / −4.57%` and `hyb` is `−1.95% / −2.52% / −3.46%`; across `f_T = 0.0 / 0.2 / 0.3 / 0.45 / 0.6`, `hyb` is `−2.43% / −2.46% / −2.52% / −2.59% / −2.55%`.

### 5.3 Bias-Corrected & Validated Greater Amazon + Guiana Shield Extension (`+5°N → +9°N`)
Replacing raw CESM1.0.5's severely dry-biased present-day precipitation (`796 mm yr⁻¹` on Guiana Shield vs `2134 mm yr⁻¹` observed) with **CRU TS v4.08 (1991–2020)** observed monthly precipitation dramatically improves validation against independent **MODIS-TERRA C6.1 MOD44B 0.5°** observed forest cover across all `756` valid land cells (`−20°S..+9°N`): deterministic `T₀` spatial correlation jumps from **`r = 0.175`** (raw CESM, RMSE `0.338`) to **`r = 0.601`** (CRU-BC, RMSE `0.326`; `0.628` vs `0.142` for `≤ +5°N`), and the stochastic fire + `VegRec` baseline reaches **`r = 0.691`** (baseline `5.51%` degraded across all land; `1.96%` degraded on the `479` observed forested cells `MODIS VCF ≥ 0.45`, mean obs MODIS `0.674` vs model `0.809`).

| Domain & Cutoff (CRU TS 4.08 BC, `VegRec`, `n_mc = 50`) | `n` cells (`n_for0`) | Det. loss `add` / `hyb` | Stoch. `add` (`R_OFF` / `VegRec`) | Stoch. `hyb` (`R_OFF` / `VegRec`) |
|---|---:|---:|---:|---:|
| **All valid land**, `≤ +5°N` | 683 (623) | 0.32% / 0.31% | −1.62% / **−1.70%** | −1.03% / **−1.06%** |
| **All valid land**, `≤ +6°N` | 703 (643) | 0.47% / 0.30% | −1.19% / **−1.26%** | −0.37% / **−0.27%** |
| **All valid land**, `≤ +7°N` | 722 (662) | 1.06% / 1.81% | −0.39% / **−0.44%** | +1.19% / **+1.31%** |
| **All valid land**, `≤ +8°N` | 740 (680) | 1.77% / 3.68% | +0.64% / **+0.77%** | +2.97% / **+3.12%** |
| **All valid land**, **`≤ +9°N`** | 756 (696) | **2.88% / 5.89%** | +1.62% / **`+1.78 ± 0.11%`** | +4.76% / **`+4.91 ± 0.11%`** |
| **Forested (`MODIS ≥ 0.45`)**, `≤ +5°N` | 452 (452) | 0.00% / 0.00% | −0.63% / **−0.63%** | +0.16% / **+0.20%** |
| **Forested (`MODIS ≥ 0.45`)**, `≤ +7°N` | 472 (472) | 0.00% / 0.64% | −0.41% / **−0.41%** | +1.26% / **+1.31%** |
| **Forested (`MODIS ≥ 0.45`)**, **`≤ +9°N`** | 479 (479) | **0.21% / 1.67%** | −0.09% / **`−0.09 ± 0.07%`** | +2.37% / **`+2.41 ± 0.10%`** |

With CRU TS v4.08 bias correction, MODIS VCF validation, and no ET double counting, extending across `+5°N..+9°N` shifts the MODIS-KDE response unambiguously toward destabilization (`+0.54 to +2.21 pp` on observed forest; `+3.48 to +5.97 pp` on all land), with the sign at `+9°N` on observed forest ranging from **near-neutral (`−0.09%`, additive BC)** to **modest net destabilization (`+2.41%`, hybrid BC)**, and on all land from **`+1.78%` (`add`) to `+4.91%` (`hyb`)**. Three additional checks confirm robustness: (i) on the exact 416-cell overlap, driving Part 3 with CRU TS v4.08 precipitation yields higher baseline correlation against W26 2015 forest cover (`r = 0.669`, `4.26%` base deg.) and remains consistently net stabilizing (`−1.31 ± 0.09%` `add`, `−0.73 ± 0.12%` `hyb`); (ii) across observed forest-mask thresholds `MODIS VCF ≥ 0.40 / 0.45 / 0.50 / 0.60` (evaluated from the full 756-cell `VegRec` run), `≤ +9°N` stays near-neutral under `add` (`−0.14% / +0.01% / −0.36% / −0.20%`) and modestly destabilizing under `hyb` (`+2.56% / +2.56% / +1.98% / +1.72%`); and (iii) comparing `≤ +5°N` inside the coupled `≤ +9°N` run (`−1.060%`) against an isolated `≤ +5°N` run with identical fire events (`−1.132%`) isolates only `+0.071 pp` of southward cascade from Guiana Shield loss into `≤ +5°N`, confirming the northern-boundary shift arises primarily within `+5°..+9°N` itself.

---

## 6. Part 5: Wind-Advection Perturbation of `R_m` & Part 3 Structural Sensitivity (`code/05_wind_and_structural_sensitivity.py`)

- **Wind-advection perturbation of `R_m` (zero-shift identity error `< 10⁻¹³`):** Advecting baseline W26 and UTrack moisture deposition by CESM1.0.5's AMOC-off 850 hPa wind shift (`lagrangian_2d/4d/6d`, `rotation_1x/2x`) monotonically **reduces `S → N` export**:
  * **W26:** `r_SN` drops from `2.96%` (MJJAS `4.92%`) → `2.51%` (`4.14%`, `lag_6d`) → `2.15%` (`3.36%`, `rot_1x`) → `1.59%` (`2.14%`, `rot_2x`); Högner 8 Sv May–Sep offset (`β=0.5`, dir/exog) drops from `8.73%/10.91%` → **`7.20%/9.25%`** (`lag_6d`) → **`6.11%/7.62%`** (`rot_1x`) → **`4.11%/5.09%`** (`rot_2x`).
  * **UTrack 416:** `r_SN` drops from `2.96%` (MJJAS `5.68%`) → `2.61%` (`4.90%`, `lag_6d`) → `2.29%` (`4.22%`, `rot_1x`); CESM embedded `S → N` drops `1.22% → 1.12% → 0.94%`; Högner 8 Sv May–Sep drops `10.27%/14.18%` → `8.83%/12.49%` (`lag_6d`) → `7.99%/10.88%` (`rot_1x`).
  * **Part 2 `VegLoss_Rec` tipping under wind shift:** Nearly invariant (`W26 add`: `17.46% → 17.30%–17.35%`; `W26 hyb`: `25.82% → 25.98%–26.08%`; `UTrack add`: `19.62% → 19.59%–19.61%`; `UTrack hyb`: `30.88% → 32.52%–32.86%`).
- **Part 3 structural sensitivity (`VegRec`, 416 cells, `n_mc = 50`):**
  * Potential weighting `w_MCWD = 0.0 (MAP-only) / 0.5 (Combined) / 1.0 (MCWD-only)`: baseline `< 60%` = `9.96% / 10.02% / 10.28%` (`r = 0.386 / 0.442 / 0.422`); `CESM_full_monthly_add` stays **`−2.75% / −3.15% / −3.57%`** and `hyb` stays **`−2.25% / −2.19% / −2.09%`**.
  * Degradation threshold `T_THRESH = 0.50 / 0.60 / 0.70` (`Combined_w0.5`): `CESM_full_monthly_add` = **`−3.08% / −3.15% / −2.89%`**; `hyb` = **`−2.14% / −2.19% / −2.02%`**.

---

## 7. Convergence Tables, Limiting Cases & Validation

| Test | Sequence (with ≥1 refinement beyond reported setting) | Result |
|---|---|---|
| **Neumann series** (`Part 1`, `β=0.5`) | `k = 0, 1, 2, 4, 8, 16, 32` | rel. `L₂` err: `1.75e−1, 4.41e−2, 1.32e−2, 1.22e−3, 7.60e−6, 2.24e−10, 5.68e−16` |
| **Neumann series** (`Part 1`, `β=1.0`) | `k = 0, 1, 2, 4, 8, 16, 32` | rel. `L₂` err: `4.16e−1, 2.35e−1, 1.45e−1, 5.18e−2, 5.01e−3, 3.83e−5, 2.80e−9` |
| **Spatial coarsening** (`Part 1`, Hog8) | `5.0° (27) → 2.5° (94) → native ~1×1.25° (416)` | basin `ΔP`: `+8.24 → +8.30 → +8.29 mm yr⁻¹` (`S→N` ANN: `5.17% → 5.50% → 5.57%`) |
| **Link cutoff `cpl_limit`** (`Part 2`, `add`) | `4.0 → 2.0 → 1.0 → 0.5 → 0.25 → 0.0 mm yr⁻¹` | `16.714% → 17.285% → 17.462% → 17.598% → 17.717% → 17.816%` |
| **ODE `t_max` vs Tarski FP** (`Part 2`, `add`) | `t_max = 50, 200, 500, 1500` vs Tarski (10 ens) | `17.158% → 17.450% → 17.450% → 17.450%` vs **`17.450%`** (res `1.42e−14`) |
| **Ensemble size `n_ens`** (`Part 2`, `add`) | `50 → 100 → 200 → 400` (`1000` local-only) | `17.37 ± 0.07% → 17.37 ± 0.04% → 17.43 ± 0.03% → 17.43 ± 0.02%` (`1000` loc: `13.927 ± 0.012%`) |
| **Time step `dt`** (`Part 3`, `hyb`, 40 CRN) | `0.40 → 0.20 → 0.10 → 0.05 yr` | `Δdeg`: `−2.513 → −2.513 → −2.501 → −2.508%` (`±0.168%`, diff `0.006 pp` at `0.05`) |
| **Recycling interval `dt_rec`** (`Part 3`) | `2.0 → 1.0 → 0.5 → 0.2 yr` | `deg`: `7.745% → 7.745% → 7.745% → 7.745%` (`dT`: `−0.043316 → −0.043320`) |
| **MC size `n_mc`** (`Part 3`, `dt = 0.2`) | `25 → 50 → 100 → 200` | `Δdeg`: `−2.63 ± 0.21% → −2.52 ± 0.16% → −2.46 ± 0.11% → −2.28 ± 0.08%` |

**Limiting cases:** `ΔΨ = 0` (`Part 1` `max|ΔP| = 0.0`, `Part 2` `0.00%` res `4.44e−16`, `Part 3` no-fire `|ΔT| < 10⁻³`); `β_E = 0` (`Part 1` exact `ΔP_ext`); uniform `+10 mm mo⁻¹` (`120 → 153.03 mm yr⁻¹` at `β_E = 0.5`); Fu–Budyko derivative FD-checked (`atol < 10⁻⁶`); zero-wind-shift identity (`max|R' − R| < 10⁻¹³`); FFT full-covariance MODIS KDE matches `scipy.stats.gaussian_kde` (`r = 0.997`).

---

## 8. Exact Scope, Limitations & `weakest_step`

**What is NOT claimed:** We do *not* claim a multi-GCM NAHosMIP/CMIP6 ensemble prediction, nor interactive CO₂ fertilization, greenhouse warming, land-use change, or full 3D Lagrangian re-tracking under AMOC-off hourly winds. Background CO₂, land use, and warming are held fixed per the problem statement.

**`weakest_step`:** Reliance on a **single coupled GCM (`CESM1.0.5`)** for spatially resolved monthly AMOC-off precipitation anomalies (monthly NAHosMIP archives on Zenodo/CEDA were inaccessible without authentication; CESM1.0.5 publishes only annual, not monthly, `EVAP`) and approximating AMOC-off wind changes via 850 hPa advection of baseline recycling matrices rather than re-running UTrack on AMOC-off 3D hourly winds. Secondary uncertainties are cross-ESM spread in dividing latitude `φ_div`, additive vs hybrid monthly bias correction over the Guiana Shield, and the fundamental ecological divergence inside `≤ 5.18°N` between local-adaptation (Part 2) and universal-threshold (Part 3) forest stability models.

---

## 9. Reproduction Command

All required compact datasets are self-contained in `data/` (`amazon_amoc_bundle.npz` 25.5 MB, `utrack_matched_416.npz` 26.0 MB) and can be rebuilt from scratch from the public repositories in Section 2 via:

```bash
AUTO_DOWNLOAD=1 python3 code/00_build_data_bundle.py && python3 code/00b_build_utrack_data.py
```

To reproduce all calculations, results JSONs, and figures directly from `data/`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/01_moisture_recycling_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/02_cusp_network_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/03_fire_treecover_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/05_wind_and_structural_sensitivity.py && \
OMP_NUM_THREADS=1 python3 code/04_make_figures.py
```

Total runtime from `data/`: ~18 minutes on 1 CPU core (`< 500 MB` RAM). Outputs: `results/part1_moisture_recycling.json`, `results/part2_cusp_network.json`, `results/part2_cell_maps.npz`, `results/part3_fire_treecover.json`, `results/part3_cell_maps.npz`, `results/part5_wind_and_structural_sensitivity.json`, and `figures/fig1`–`fig4`.
