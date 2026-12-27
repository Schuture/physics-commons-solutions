# PC-016017: Amazon Aridity, Moisture Stress, and Forest Dieback Risk Under Stratospheric Aerosol Cooling

## 1. Summary & Scope

We evaluate the combined effect of stratospheric sulfate aerosol injection (SAI) on Amazon dry-season moisture stress and persistent forest-loss risk under a **fixed greenhouse-gas and land-use scenario** (`SSP2-4.5`), comparing `ARISE-SAI-1.5` (multi-objective SO₂ injection stabilizing global mean temperature near 1.5 °C above pre-industrial starting in 2035) against matched `SSP2-4.5` reference ensembles across **two independent full-complexity Earth System Models (15 paired ensemble members, 300 model-years per scenario in the primary 2050–2069 window)**:

- **CESM2-WACCM6** (`n = 10` paired members, `001–010`, AWS S3 `ncar-cesm2-arise`): static vegetation biogeography with prognostic LAI/carbon (`TLAI`, `TOTVEGC`), root-zone transpiration stress (`BTRANMN`), and **interactive fire** (`FAREA_BURNED`, `COL_FIRE_CLOSS`).
- **UKESM1-0-LL** (`n = 5` paired members, `r1i1p1f2, r2i1p1f2, r3i1p1f2, r4i1p1f2, r8i1p1f2`, AWS S3 `met-office-ukesm1-arise`): **dynamic vegetation** (TRIFFID: `treeFrac`, `grassFrac`, `shrubFrac`, `baresoilFrac`, `cVeg`), root-zone and surface soil moisture (`mrso`, `mrsos`), but **no interactive fire**.

We then couple the 2050–2069 ESM subregional fields and anomalies (`P`, `ET`, `VPD`, `MCWD`) into a spatially resolved 2D forest–moisture-recycling–drought–fire dynamical model calibrated to the empirical savanna–forest bistability window (Staver et al. 2011; Malhi et al. 2009) to isolate **five mechanism tiers** (`M0` VPD cooling only, `M1` regional `ΔP + ΔVPD`, `M2` `+` forest ET & advective moisture recycling, `M3` `+` drought–fire feedback, `M4` full recycling `+` fire, and counterfactual `M4_noVPD`).

**Core finding (strictly scoped to `ARISE-SAI-1.5` vs `SSP2-4.5` in these two ESMs plus the calibrated 2D recycling–fire model):**

1. **Atmospheric demand relief, demand-inclusive water deficits, and vegetation carbon share the same favorable sign across both ESMs, whereas rainfall-supply and dry-season-duration indicators diverge in sign—and basin dry-season rainfall in CESM2 has no established sign.**
   - *Same-sign effects across both ESMs:* Both models cool the Amazon dry season (`DRY3`, local climatological driest 3 consecutive months) faster than the global mean (`−1.01 K` vs `−0.879 K` global, `1.14×`, in CESM2; `−2.22 K` vs `−1.637 K`, `1.36×`, in UKESM1; all members agree) and reduce `DRY3` VPD (`−0.089 kPa`, `0/10+`, in CESM2; `−0.361 kPa`, `0/5+`, in UKESM1). Exact 3-factor Shapley decomposition shows that **specific-humidity decreases (`ΔVPD_q > 0`) offset 57% of temperature-driven VPD relief (`ΔVPD_T < 0`) in CESM2 (`+0.120` vs `−0.210 kPa`, seasonal-mean net `−0.089 kPa`) and 29% in UKESM1 (`+0.144` vs `−0.502 kPa`, seasonal-mean net `−0.357 kPa`)**, peaking in the SW Amazon at **70% offset in CESM2 (`+0.131` vs `−0.187 kPa`, net `−0.055 kPa`, with `ΔRH = −0.75%`, `p = 0.047`)** and **52% in UKESM1 (`+0.195` vs `−0.373 kPa`, net `−0.177 kPa`)**. Demand-inclusive `MCWD_PET` improves in **both** models (`+15.1 mm`, `+17.2 mm K⁻¹`, `p = 0.045`, `8/10+` in CESM2; `+110.7 mm`, `+67.6 mm K⁻¹`, `p = 1.3×10⁻⁴`, `5/5+` in UKESM1), actual-ET water-balance `MCWD_ET` has the **same positive sign** in both (`+1.6 mm`, `+1.8 mm K⁻¹`, `p = 0.53`, `7/10+`, statistically neutral in CESM2; `+5.2 mm`, `+3.2 mm K⁻¹`, `p = 0.034`, `5/5+` in UKESM1), `DRY3 (P − ET)` rises in both (`+2.60` vs `+1.64 mm mo⁻¹`), and annual vegetation carbon `cVeg` rises in **both** (`+0.088 kgC m⁻²`, `+0.100 kgC m⁻² K⁻¹`, `p = 0.052`, `7/10+` in CESM2; `+0.868 kgC m⁻²`, `+0.530 kgC m⁻² K⁻¹`, `p = 7.4×10⁻⁴`, `5/5+` in UKESM1).
   - *Model-divergent supply/duration indicators, unresolved basin-mean CESM2 signals, and non-comparable diagnostics:* Even normalized per Kelvin of global cooling (`|ΔT_glob|`), **CESM2-WACCM6 and UKESM1-0-LL disagree in sign** on annual precipitation (`−68.5` [`p = 0.0065`, `1/10+`] vs `+39.7 mm yr⁻¹ K⁻¹` [`p = 0.051`, `4/5+`]), `DRY3` actual ET (`−3.19` [`0/10+`] vs `+2.45 mm mo⁻¹ K⁻¹` [`5/5+`]), rainfall-only `MCWD_100` (`−14.2` [`0/10+`, `p = 0.0040`] vs `+19.0 mm K⁻¹` [`5/5+`, `p = 3.5×10⁻⁴`]), and dry-season length `DSL_100` (`+0.12` [`8/10+`, `p = 0.020`] vs `−0.20 mo K⁻¹` [`0/5+`, `p = 0.0012`]). By contrast, CESM2 Basin `DRY3` precipitation (`−0.21 mm mo⁻¹`, `−0.23 mm mo⁻¹ K⁻¹`, `p = 0.69`, members split `4/6`) has **no established basin-wide sign** (significant drying in SW `−2.93` and SE `−0.58 mm mo⁻¹`, both `0/10+`, is offset by NW `+2.44` and NE `+0.48`), and CESM2 Basin soil moisture (`DRY3 SM_surf = −0.11 kg m⁻²`, `−0.12 kg m⁻² K⁻¹`, `p = 0.33`, `4/6`; `TWS = −15.8 mm`, `−18.0 mm K⁻¹`, `p = 0.074`, `3/7`) is likewise not statistically established at basin scale (significant drying is confined to SW/SE), whereas UKESM1 wets strongly across the basin (`P_DRY3 +5.65 mm mo⁻¹` [`+3.45/K`], `SM_surf +2.53 kg m⁻²` [`+1.54/K`], `mrso +41.8 kg m⁻²` [`+25.5/K`], all `5/5+`). Interactive fire cannot be compared across models because UKESM1 has **no interactive fire** (and dynamic PFT `treeFrac` exists only in UKESM1, not CESM2).
2. **Water-deficit metric choice flips the sign in CESM2 and scales the relief by 3.6× in UKESM1.** In CESM2, rainfall-only `ΔMCWD_100 = −12.5 mm` (`p = 0.004`, 0/10 members wetter) indicates **worse** drought, actual water-balance `ΔMCWD_ET = +1.6 mm` (`p = 0.53`, 7/10 wetter) is neutral, and Penman-Monteith `ΔMCWD_PET = +15.1 mm` (`p = 0.045`, 8/10 wetter) flips to **relief**. In UKESM1, `ΔMCWD_PET = +110.7 mm` is 3.6× larger than `ΔMCWD_100 = +31.1 mm`, while `ΔMCWD_ET` is `+5.2 mm` (`p = 0.034`, 5/5 wetter) basin-wide yet turns slightly *negative* in NE (`−5.9 mm`, `p = 0.25`) and SE (`−6.6 mm`, `p = 0.036`) because greener forests (`ANN treeFrac` `+2.38 pp` NE, `+1.46 pp` SE; `DRY3` `+2.39`, `+1.46 pp`) spend more soil moisture via dry-season transpiration (`+11.1`, `+7.3 mm mo⁻¹`).
3. **In the calibrated 2D recycling–fire model, CESM2 yields no robust basin-wide sign for intact-forest tree cover (whereas UKESM1 yields a robust gain); directly in CESM2, basin fire is neutral while SW fire carbon loss rises.**
   - *CESM2 in the 2D model (no robust sign):* With **no added deforestation (`def0`)**, the full model `M4` (`D = 0`) gives a small **gain** (`ΔT = +0.0029`, `ΔFF = +0.53%` at `1.25°`, `2` cells gained / `0` lost out of `368`), remaining positive across all three grid resolutions (`+0.0061` at `2.5°`, `+0.0029` at `1.25°`, `+0.0030` at `0.625°`) and under stochastic droughts (`+0.0020`, `P(SAI > SSP) = 0.80`), though shrinking via critical slowing down near the fold to `+0.0015` at `t = 500 yr` and `+0.0001` at `t = 1000 yr` and flipping negative if VPD fire sensitivity is removed (`γ_V = 0: −0.0038`) or direct SAI `ΔET` feeds recycling (`−0.0057`). At **20% additional arc deforestation (`def20`)**, the tiny `1.25°` `M4` change (`M0: +0.0003 → M1: −0.0005 → M3: +0.0004 → M4: −0.0018`, `ΔFF = −0.34%`) comes entirely from **a single switching grid cell out of 294 intact cells** (`−10.62°N, −69.88°E` in SW; the other 293 non-switching cells sum to `−4×10⁻⁷`), **flips sign with grid resolution** (`+0.0004` at `2.5°` [0/74 switched], `−0.0018` at `1.25°` [1/294 lost], `−0.0043` at `0.625°` [10/1180 lost]), and **flips sign across parameter choices** (`+0.0004` without recycling [`M3`], `+0.0021` at `P_crit = 600`, `+0.0084` at `D_T = 1500 km² yr⁻¹`, versus `−0.0073` at CLM5-like `γ_V = 0`, `−0.0084` with direct SAI `ΔET` in recycling, `−0.0089` at `D_T = 100`, and `−0.0366` under `4×` scaled forcing; stochastic `σ = 0.25, n = 40`: `−0.0017`, `P(SAI > SSP) = 0.20`). At `def35`, `M4` likewise flips across grids (`+0.0006` at `2.5°`, `−0.0019` [1/239 lost] at `1.25°`, `−0.0048` at `0.625°`). Because small NW/NE gains nearly cancel small SW/SE losses, the basin-wide sign in CESM2 is governed by a handful of near-fold cells and is not robustly established.
   - *CESM2 direct interactive fire:* Directly in CESM2, Basin-mean fire changes are statistically indistinguishable from zero (`DRY3` burned area `−2.0%`, `p = 0.47`; fire carbon loss `+0.6%`, `p = 0.75`), whereas SW Amazon `DRY3 COL_FIRE_CLOSS` increases **`+0.882 gC m⁻² yr⁻¹` (`+5.89%`, `p = 0.032`, `7/10` members)** (`SW` burned area `+0.91%`, `p = 0.66`). Interannual regression inside SSP2-4.5 shows CLM5's interactive fire is predominantly **soil-moisture controlled** (SE `R² = 0.77`, `r(SM_surf) = −0.877`, partial `γ_V = +0.033`; SW `R² = 0.46`, `r(SM_surf) = −0.613`, partial `γ_V = +0.352`; Basin `R² = 0.39`, partial `γ_V = −0.666`), not VPD controlled.
   - *UKESM1 in the 2D model (robust gain):* Conversely, in **UKESM1**, the favorable response **persists and strengthens** from `M0: +0.0012` → `M4: +0.0272` (`def0`, `ΔFF = +2.73%`) and `+0.0321` (`def20`, `ΔFF = +3.40%`), remaining positive across all deforestation levels (`def0–def35`), all grid resolutions (`+0.0208` at `2.5°`, `+0.0321` at `1.25°`, `+0.0285` at `0.625°` at `def20`, with `+0.0108–+0.0123` from non-switching cells alone), all parameter sensitivities, `t_end = 250–1000 yr`, and `40/40` stochastic realizations (`P(SAI > SSP) = 1.00`), with `61%` of the `def20` gain driven by `ΔP` (`M4_noVPD: +0.0196`) and `39%` by `ΔVPD`.

**What is NOT claimed (remaining open):** Results apply strictly to `ARISE-SAI-1.5` vs `SSP2-4.5` (2035–2069/2070) in CESM2-WACCM6 and UKESM1-0-LL, plus the idealized 2D recycling–fire model. No fully coupled 3D ESM with *both* dynamic PFT replacement *and* interactive VPD-sensitive wildfire was run, no multi-model GeoMIP `G6sulfur`/`G6-1.5K-SAI` archive was accessible here without ESGF/429 rate limits, and effects of diffuse-light partitioning, CO₂ physiological changes beyond SSP2-4.5 (`535 ppm`), deep-root hydraulic failure, convective organization, and anthropogenic ignition changes are not resolved.

---

## 2. Data Provenance, Forcing Verification & Upstream Archive Finding

All primary climate fields were streamed directly from public AWS S3 buckets (HTTP 200, no credentials, no access-control bypasses) using `extract_esm_data.py` (`h5py`, cropped to `22°S–12°N, 85°W–40°W`, raw NetCDFs deleted immediately after cropping):

- **CESM2-WACCM6** (`s3://ncar-cesm2-arise`): `ARISE-SAI-1.5` (`SSP245-TSMLT-GAUSS-DEFAULT.001–010`, 2035–2069) vs `CESM2-WACCM-SSP245` (`CMIP6-SSP2-4.5-WACCM.001–010`, 2015–2069). Global mean `TREFHT` verified on full global grid before cropping; `LANDFRAC` read from member `001`.
- **UKESM1-0-LL** (`s3://met-office-ukesm1-arise`): `arise-sai-1p5` (`r1, r2, r3, r4, r8i1p1f2`, 2035–2070) vs `CMIP6/ScenarioMIP/.../ssp245` (same 5 realizations, 2015–2070). `sftlf` and `areacella` read from `fx`.

**Control & closure checks (2050–2069, Basin = `15°S–5°N, 78°W–48°W`, land-fraction weighted):**

| Check | CESM2-WACCM6 (`n = 10`) | UKESM1-0-LL (`n = 5`) |
|---|---|---|
| Global mean `ΔT` (SAI − SSP2-4.5) | `−0.879 K` (`p = 3.36×10⁻¹¹`, 0/10+) | `−1.637 K` (`p = 2.16×10⁻⁶`, 0/5+) |
| Global `T` SSP2-4.5 − 2020–2034 baseline | `+0.988 K` (SAI − base: `+0.109 K`) | `+1.442 K` (SAI − base: `−0.195 K`) |
| CO₂ forcing difference | `max\|ΔCO₂\| = 0.0 ppm` (mean `535.2 ppm`) | identical SSP2-4.5 protocol |
| Land-use constancy (`cropFrac` / `pastureFrac`) | prescribed identical (CLM5) | `+0.065 pp` / `−0.019 pp` (dynamic veg competition) |
| `VPD(T,q,p_s) − VPD(T,RH)` mean diff | `+0.058 kPa` (monthly Jensen/RH note) | `+0.026 kPa` |
| `ET − (tran + evap_veg + evap_soil)` | `+0.21 mm mo⁻¹` (~0.2% of `98 mm mo⁻¹`) | `+3.23 mm mo⁻¹` (~2.9% of `113 mm mo⁻¹`) |
| Water balance `P − ET − runoff` | `+0.019 mm mo⁻¹` | `−1.28 mm mo⁻¹` |

**Two upstream metadata/archive quirks discovered and handled:**
1. **`CESM2-WACCM-SSP245` `TREFHTMX` archive defect (`001–005`):** In the NCAR S3 bucket, `SSP245` members `001–005` have `max|TREFHTMX − TREFHT| = 0.0000×10⁰ K` across all months and grid cells (monthly-mean `TREFHT` written into `TREFHTMX`), whereas `006–010` are valid (`max|TREFHTMX − TREFHT| = 24.3 K` in `006`). We therefore automatically detect and mask `001–005` for `Tmax` and `VPD_max` (reporting `n = 5` valid pairs `006–010`), and exclude `Tmax` from the `n = 200` model-year fire regression.
2. **`CESM2 RHREFHT` units attribute:** NetCDF metadata labels `RHREFHT` as `b'fraction'`, but values are percentages (e.g., sample mean `84.02`). Values are treated as `%` and cross-checked against `q, T, p_s`.

Also note `TWS` in CESM2 has a large deep-aquifer offset (~`2278 mm` Basin DRY3 baseline), so we report `ΔTWS` in absolute `mm` (never `% of TWS`).

---

## 3. Methods & Equations

### 3.1 Regions & Dry-Season Definitions
- **Basin:** `15°S–5°N, 78°W–48°W` (land-fraction × `cos φ` weighted), split into four quadrants at `5°S` and `63°W`: **NW**, **NE**, **SW**, **SE**. We also evaluate the **Parry box** (`20°S–14°N, 83°W–34°W`, clipped to our `22°S–12°N, 85°W–40°W` cache) for comparison to Parry et al. (2026).
- **`DRY3`:** For each grid cell, the 3 consecutive calendar months with lowest climatological precipitation in the **SSP2-4.5 ensemble mean** (held fixed across both scenarios so identical calendar months are compared). Fixed seasons (`ANN, DJF, MAM, JJA, JAS, ASO, SON`) are archived in `data/regional_summary.csv`.
- **Multiple testing:** Grid-cell paired two-sided *t*-tests inside the Basin box are adjusted via Benjamini–Hochberg FDR (`q < 0.05`).

### 3.2 Exact Thermodynamic VPD Decomposition (Bolton 1980)
$$e_s(T) = 0.6112 \exp\!\left(\frac{17.67\,T}{T + 243.5}\right)\text{ kPa}, \qquad e = \frac{q\,p_s}{\varepsilon + (1-\varepsilon)q}\quad(\varepsilon = 0.62198), \qquad \mathrm{VPD} = \max(0, e_s(T) - e).$$
Verified against finite differences: `e_s(0 °C) = 0.61120 kPa`, `de_s/dT(25 °C) = 0.189040 kPa K⁻¹` (`5.97% K⁻¹`, exact match to `<10⁻⁷`). On every grid cell and ensemble member we compute the **exact 3-factor Shapley decomposition** (zero residual to float precision):
$$\Delta\mathrm{VPD} = \Delta\mathrm{VPD}_T + \Delta\mathrm{VPD}_q + \Delta\mathrm{VPD}_p,$$
with weights `1/3` for `|S|∈{0,2}` and `1/6` for `|S|=1` over all 8 corner evaluations (and analogously the 2-factor `(T, RH)` decomposition `ΔVPD_{T|RH} + ΔVPD_{RH|T}`), then area-average to eliminate spatial Jensen bias. Note: because `e_s(T)` is convex, monthly-mean VPD is a lower bound on mean daytime/sub-daily VPD; we supplement it with `TREFHTMX`/`tasmax`-based `VPD_max` (holding `q` at monthly mean).

### 3.3 Three Water-Deficit Definitions & Dry-Season Length
Starting from each cell's climatological wettest month (eliminating calendar-boundary resets; January-start also reported as sensitivity), the hydrological-year Maximum Cumulative Water Deficit (`MCWD ≤ 0`, mm) is the minimum of `WD_t = min(0, WD_{t−1} + P_t − E_t)`:
1. **`MCWD_100`:** Constant `E_t = 100 mm mo⁻¹` (Aragão et al. 2007; Malhi et al. 2009). Verified on synthetic cycle `[200×3, 50, 40, 30, 80, 180×5]` → exact `−200.0 mm`.
2. **`MCWD_ET`:** Model actual evapotranspiration `E_t = ET_t` (actual soil water balance).
3. **`MCWD_PET`:** FAO-56 Penman-Monteith reference ET using GCM surface available energy (`Rn − G ≈ LH + SH`, clamped `≥ 0`), `VPD`, `T`, `p_s`, and `u_2 = 1.5 m s⁻¹` (sensitivity tested at `u_2 = 1.0` and `2.5 m s⁻¹`). Verified at `T=26 °C, VPD=1.2 kPa, Rn−G=150 W m⁻², u_2=2 m s⁻¹` → `4.929 mm day⁻¹` (`150.0 mm mo⁻¹`).

Dry-season length (`DSL`) is the annual count of months with `P < 100 mm mo⁻¹` (sensitivity checked at `80` and `120 mm mo⁻¹`).

### 3.4 Spatially Resolved 2D Forest–Moisture-Recycling–Fire Dynamical Model
On a cell-centered grid (`15°S–5°N, 78°W–48°W`; default `Δ = 1.25°`, `368–370` land cells; refined to `0.625°`, `1475–1476` cells), fractional tree cover `T_i(t) ∈ [0, T_cap]` (`T_cap = 0.85`) evolves as (extending van Nes et al. 2014 / Staal et al. 2015 / Staver et al. 2011):
$$\frac{dT_i}{dt} = r_g \frac{W_i^2}{1+W_i^2} T_i\!\left(1 - \frac{T_i}{T_{\max,i}}\right) - m_0 T_i - m_{f0}\frac{h_c^{\beta_f}}{h_c^{\beta_f}+T_i^{\beta_f}}\frac{T_i}{T_i+h_I}\frac{(V_i/V_{0,i})^{\gamma_V}}{1+(W_i/1.5)^{\gamma_w}} T_i + D_T \nabla^2 T_i,$$
$$W_i = \frac{P_i(T)/P_{\mathrm{crit}}}{1 + \alpha_V(V_i/V_{0,i}-1)}, \qquad P_i(T) = P_{\mathrm{ext},i} + \sum_j M_{ij}\big(E_j(T_j)-E_{0,j}\big), \qquad E_j(T_j) = (E_{0,j}+\delta E_j)\!\left[(1-\eta) + \eta\frac{T_j}{T_{0,j}}\right].$$
- **Parameters calibrated to empirical Amazon bistability** (`Staver et al. 2011`: 1000–2500 mm yr⁻¹): `r_g = 0.22 yr⁻¹`, `m_0 = 0.020 yr⁻¹`, `m_{f0} = 0.55 yr⁻¹`, `P_crit = 700 mm yr⁻¹`, `h_c = 0.42`, `β_f = 6.0`, `h_I = 0.12`, `γ_w = 1.0`, `γ_V = 0.85` (swept `0.0–1.5`), `α_V = 0.25` (swept `0.0–0.5`), `η = 0.40` (swept `0.25–0.55`), `D_T = 0` default (conservative local + non-local recycling; `D_T = 100, 1500 km² yr⁻¹` tested as savanna-front invasion).
- **Exact bifurcation & Maxwell points (`V/V_0 = 1.0`):** `P_fold^forest = 1025 mm yr⁻¹`, **`P_Maxwell = 1647.5 mm yr⁻¹`** (where `∫_{T_sav}^{T_for} f(T, P_M) dT = 0`, zero front speed), `P_fold^savanna = 2280 mm yr⁻¹`. At `V/V_0 = 0.85` (`−15%` VPD), these shift down to `915`, `1392.8`, and `1885 mm yr⁻¹` (`−255 mm yr⁻¹` shift in `P_Maxwell`!). At `V/V_0 = 1.15`, they shift up to `1140`, `1924.7`, and `2710 mm yr⁻¹`.
- **Moisture-recycling matrix `M`:** Directed anisotropic 2D exponential kernel (median transport distance `L = 600 km`, trade-wind angle `195°` East of `64°W` curving smoothly to `245°` SALLJ deflection near the Andes, anisotropy `2.5`), scaled so mean basin recycled fraction of `P_base` equals `f_rec = 0.33` (cf. Staal et al. 2018; swept `0.0–0.50`), row-capped at `≤ 0.80 P_base` so oceanic moisture remains `≥ 20%`. Each land cell's baseline `T_{0,i}` is set to its exact `brentq` upper-branch equilibrium under `(P_base, V_base)` so `M @ (E(T_0) − E_0) = 0` identically at baseline (no spurious relaxation drop!).
- **Deforestation stress test & stochastic shocks:** Cells in the southern/eastern "arc of deforestation" are clamped to `T_max = 0.08` up to fraction `def ∈ {0, 0.20, 0.35}` (representing *additional* deforestation relative to SSP2-4.5), reporting diagnostics strictly on **remaining intact forest** cells. Annual stochastic drought shocks (`σ = 0.25, 0.35`, `n = 40` realizations, `t_end = 120 yr, dt = 0.1 yr`) apply a **spatially uniform** (synchronous basin-wide El Niño-like) multiplicative rainfall/VPD perturbation (`p_shock = clip(1 + σz, 0.35, 1.65)`, `v_shock = clip(1 − 0.55σz, 0.65, 1.55)`).

---

## 4. Results: Direct Multi-Member ESM Diagnostics (2050–2069)

### 4.1 Basin-Wide & Subregional Dry-Season (`DRY3`) and Annual (`ANN`) Response (`SAI − SSP2-4.5`)

**CESM2-WACCM6 (`n = 10` paired members, `ΔT_glob = −0.879 K`):**

| Region | `ΔT` (K) | `ΔP_DRY3` (mm/mo) | `ΔP_ANN` (mm/yr) | `ΔET_DRY3` (mm/mo) | `ΔVPD` (kPa) | `ΔVPD_T` / `ΔVPD_q` (% off.) | `ΔRH` (%) | `ΔSM_surf` (kg/m²) | `ΔTWS` (mm) | `ΔMCWD_100` / `_ET` / `_PET` (mm) | `ΔDSL_100` (mo) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Basin** | −1.01 (`0/10`) | −0.21 (`p=.69`, `4/6`) | **−60.2** (`p=.0065`) | −2.81 (`0/10`) | **−0.089** (`0/10`) | −0.210 / +0.120 (**57%**) | +0.15 | −0.11 (`p=.33`, `4/6`) | −15.8 (`p=.074`, `3/7`) | **−12.5** / +1.6 / **+15.1** | **+0.11** (`p=.020`) |
| **NW** | −0.98 (`0/10`) | +2.44 (`6/4`) | −42.5 (`p=.14`) | −2.67 (`0/10`) | −0.083 (`0/10`) | −0.208 / +0.124 (60%) | **+0.71** (`p=.018`) | +0.17 | −2.4 | −4.7 / +2.3 / **+15.3** | +0.07 |
| **NE** | −0.96 (`0/10`) | +0.48 (`6/4`) | −14.5 (`p=.46`) | −2.36 (`0/10`) | −0.099 (`0/10`) | −0.222 / +0.122 (55%) | +0.57 (`p=.054`) | +0.03 | −4.1 | −6.3 / +1.2 / **+29.9** | +0.02 |
| **SW** | −1.00 (`0/10`) | **−2.93** (`0/10`, `p=4e-6`) | **−69.5** (`p=.0006`) | −2.96 (`0/10`) | −0.055 (`1/9`) | −0.187 / +0.131 (**70%**) | **−0.75** (`p=.047`) | **−0.35** (`p=.022`) | **−26.9** (`p=.032`) | **−21.7** / −1.7 / +2.5 (`p=.70`) | **+0.15** (`p=.0029`) |
| **SE** | −1.07 (`0/10`) | **−0.58** (`0/10`, `p=5e-5`) | **−105.8** (`p=.0023`) | −3.17 (`0/10`) | −0.118 (`0/10`) | −0.224 / +0.105 (47%) | +0.16 | −0.24 (`p=.19`) | **−27.2** (`p=.032`) | **−16.2** / +4.4 / +14.5 (`p=.12`) | **+0.17** (`p=.0005`) |

*Baseline SSP2-4.5 Basin means (2050–2069):* `T_DRY3 = 27.2 °C`, `P_DRY3 = 25.7 mm mo⁻¹`, `MAP = 1905 mm yr⁻¹`, `VPD_DRY3 = 1.50 kPa`, `SM_surf = 27.5 kg m⁻²`, `TWS = 2278 mm`, `MCWD_100 = −377.8 mm`, `MCWD_ET = −296.6 mm`, `MCWD_PET = −630.5 mm`, `DSL_100 = 5.4 mo`, `cVeg = 18.51 kgC m⁻²` (DRY3; `18.48` ANN), `NPP = 1.057 kgC m⁻² yr⁻¹` (ANN; `0.754` DRY3), `btran = 0.495`, `fire_area = 0.190 % mo⁻¹`, `fire_c = 17.27 gC m⁻² yr⁻¹` (DRY3). Valid `Tmax` (`006–010`, `n=5`): Basin `−0.953 K` (`p=1.2e-4`, 0/5+), `VPD_max = −0.188 kPa` (`p=2.6e-3`, 0/5+).

*CESM2 ecosystem & fire:* `cVeg` rises modestly (**`DRY3 +0.085 kgC m⁻²` Basin**, `p = 0.057`; **`ANN +0.088 kgC m⁻²`**, `p = 0.052`; Parry box ANN **`+0.111 kgC m⁻²`**, `p = 0.0046`, 9/10+, `+0.84%` — vastly smaller than Parry et al. 2026's `+3.84 kgC m⁻²` under high-CO₂ `G6sulfur`!). `NW` shows slight relief (`btran +0.0083, p = 1.8e-4`; `NPP +0.025, p = 0.0032`; `cVeg +0.137, p = 0.001`; `fire_area −7.1×10⁻⁶ fraction mo⁻¹`, `p = 0.0056`). In **SW**, **`DRY3 COL_FIRE_CLOSS` increases `+0.882 gC m⁻² yr⁻¹` (`+5.89%`, `p = 0.032`, 7/10+)** (`ANN SW +0.319 gC m⁻² yr⁻¹, +3.82%, p = 0.075`), while SW burned area is non-significant (`ΔFAREA_BURNED = +0.91%, p = 0.66`) and Basin fire is indistinguishable from zero (`fire_area −2.0%`, `p = 0.47`; `fire_c +0.6%`, `p = 0.75`). In `(T, RH)` decomposition, SW `ΔVPD_{T|RH} = −0.078 kPa` vs `ΔVPD_{RH|T} = +0.024 kPa`.

**UKESM1-0-LL (`n = 5` paired members, `ΔT_glob = −1.637 K`):**

| Region | `ΔT` (K) | `ΔP_DRY3` (mm/mo) | `ΔP_ANN` (mm/yr) | `ΔET_DRY3` (mm/mo) | `ΔVPD` (kPa) | `ΔVPD_T` / `ΔVPD_q` (% off.) | `ΔRH` (%) | `ΔSM_surf` (kg/m²) | `Δmrso` (kg/m²) | `ΔMCWD_100` / `_ET` / `_PET` (mm) | `ΔDSL_100` (mo) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Basin** | −2.22 (`0/5`) | **+5.65** (`p=.0035`) | +64.9 (`p=.051`) | +4.01 (`p=.0082`) | **−0.361** (`0/5`) | −0.502 / +0.144 (**29%**) | **+3.73** | **+2.53** (`5/0`) | **+41.8** (`5/0`) | **+31.1** / +5.2 / **+110.7** | **−0.32** (`0/5`) |
| **NW** | −2.13 (`0/5`) | +2.49 (`p=.33`) | −19.8 (`p=.63`) | −1.69 (`p=.14`) | −0.282 (`0/5`) | −0.501 / +0.224 (**45%**) | +2.35 | +1.10 | +40.9 | +5.0 / +9.5 / **+43.1** | −0.07 |
| **NE** | −2.37 (`0/5`) | **+8.25** (`5/0`) | **+115.1** (`5/0`) | **+12.8** (`5/0`) | −0.533 (`0/5`) | −0.620 / +0.087 (14%) | +4.92 | +4.35 | +36.2 | +65.3 / **−5.9** / **+207.0** | −0.62 |
| **SW** | −2.03 (`0/5`) | **+8.52** (`5/0`, `p=.0096`) | +54.5 (`p=.16`) | **−2.69** (`0/5`, `p=.030`) | −0.180 (`0/5`) | −0.373 / +0.195 (**52%**) | **+2.37** (`p=.0064`) | +1.30 | +44.4 | +16.9 / +24.9 / **+59.4** | −0.23 |
| **SE** | −2.34 (`0/5`) | **+3.68** (`5/0`) | **+111.0** (`5/0`, `p=.014`) | **+7.58** (`5/0`) | −0.443 (`0/5`) | −0.510 / +0.073 (14%) | +5.21 | +3.35 | +45.7 | +37.6 / **−6.6** (`p=.036`) / **+134.1** | −0.37 |

Baseline SSP2-4.5 Basin means: `T_DRY3 = 28.9 °C`, `P_DRY3 = 55.7 mm mo⁻¹`, `MAP = 2156 mm yr⁻¹`, `VPD_DRY3 = 1.69 kPa`, `SM_surf = 22.5 kg m⁻²`, `mrso = 849 kg m⁻²`, `MCWD_100 = −261.2 mm`, `MCWD_ET = −212.2 mm`, `MCWD_PET = −512.6 mm`, `DSL_100 = 4.4 mo`, `treeFrac = 74.6%`, `grassFrac = 12.6%`, `cVeg = 14.83 kgC m⁻²`. `Tmax = −2.402 K` (`0/5`, `p=4.1e-6`), `VPD_max = −0.544 kPa` (`0/5`, `p=2.9e-5`). Dynamic vegetation responds positively across **96% of Basin land (FDR `q < 0.05`)**: `ANN treeFrac = +1.41 pp` (`p = 0.001`, 5/5+; NE `+2.38 pp` [`DRY3 +2.39 pp`], SE `+1.46 pp`), `grassFrac = −1.84 pp`, `cVeg = +0.868 kgC m⁻²` ANN (`+5.86%`, `p = 0.00074`, 5/5+; DRY3 `+0.867`), `NPP = +0.203 kgC m⁻² yr⁻¹` DRY3 (`p = 0.00031`).

**Note on `MCWD_100` vs `MCWD_ET` vs `MCWD_PET` sensitivity:** Changing Penman-Monteith wind `u_2` from `1.0` to `2.5 m s⁻¹` preserves sign and scales Basin `ΔMCWD_PET` smoothly (`+13.6 → +15.1 → +18.2 mm` CESM2; `+94.2 → +110.7 → +142.4 mm` UKESM1). January-reset `MCWD_100` gives `−15.2 mm` CESM2 / `+25.4 mm` UKESM1 (same sign as wettest-month reset `−12.5` / `+31.1 mm`). `DSL` thresholds `80/100/120 mm mo⁻¹` are nearly invariant (`+0.11/+0.11/+0.11 mo` CESM2; `−0.33/−0.32/−0.31 mo` UKESM1).

**FDR (`q < 0.05`) Basin area fractions (`sig+` / `sig−`):**
- CESM2: `P_DRY3` (`17% / 72%`!), `P_ANN` (`1% / 40%`), `ET_DRY3` (`3% / 79%`), `VPD_DRY3` (`0% / 66%`), `MCWD_100` (`15% / 64%`), `MCWD_PET` (`30% / 9%`), `DSL_100` (`31% / 6%`), `fire_c_ANN` (`30% / 6%`), `sm_root` (`9% / 11%`).
- UKESM1: `T_DRY3` (`0% / 100%`), `VPD_DRY3` (`0% / 100%`), `P_DRY3` (`38% / 3%`), `sm_surf` (`91% / 1%`), `mrso` (`90% / 0%`), `MCWD_100` (`61% / 3%`), `MCWD_PET` (`90% / 1%`), `treeFrac` (`96% / 3%`).

*Note:* `ΔVPD` in the tables is the mean of monthly VPD differences (`−0.089` CESM2, `−0.361 kPa` UKESM1), while the exact Shapley decomposition is evaluated on each member's 20-year seasonal-mean `(T, q, p_s)` (`ΔVPD_tqp = −0.089` CESM2, `−0.357 kPa` UKESM1; the `0.004 kPa` offset in UKESM1 is temporal nonlinearity, plus `ΔVPD_p = +0.0004/+0.0006 kPa`).

### 4.2 Per-Kelvin Normalized Comparison (Basin `DRY3` & Annual Indices, per K Global Cooling)

| Model (`\|ΔT_glob\|`) | `ΔT/K` | `ΔVPD/K` (`T` / `q`)* | `ΔP_DRY3/K` | `ΔP_ANN/K` | `ΔET_DRY3/K` | `Δ(P−ET)_DRY3/K` | `ΔSM_surf/K` | `ΔSM_root/K` | `ΔMCWD_100/K` | `ΔMCWD_ET/K` | `ΔMCWD_PET/K` | `ΔDSL/K` | `ΔcVeg_ANN/K` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CESM2 (`0.879 K`) | −1.14 | −0.101 (−0.239 / +0.137) | −0.23† | **−68.5** | **−3.19** | **+2.96** | −0.12† | −18.0† | **−14.2** | +1.8† | **+17.2** | **+0.12** | +0.100† |
| UKESM1 (`1.637 K`) | −1.36 | −0.218 (−0.306 / +0.088) | **+3.45** | +39.7† | **+2.45** | +1.00† | **+1.54** | **+25.5** | **+19.0** | **+3.2** | **+67.6** | **−0.20** | **+0.530** |

*\*Shapley seasonal-mean `ΔVPD_tqp/K` shown alongside `ΔVPD_T/K` and `ΔVPD_q/K` (monthly-mean `ΔVPD/K` is `−0.101` in CESM2 and `−0.220 kPa K⁻¹` in UKESM1). `†` denotes paired `p > 0.05`: CESM2 `P_DRY3` (`p = 0.69`, `4/6`), `SM_surf` (`p = 0.33`, `4/6`), `TWS` (`p = 0.074`, `3/7`), `MCWD_ET` (`p = 0.53`, `7/3`), `cVeg_ANN` (`p = 0.052`, `7/3`); UKESM1 `P_ANN` (`p = 0.051`, `4/1`), `(P−ET)_DRY3` (`p = 0.19`, `4/1`).*

Normalizing per Kelvin of global cooling yields a **mixed cross-model pattern rather than a uniform sign flip**:
- **Same sign in both models:** dry-season cooling (`−1.14` vs `−1.36 K K⁻¹`), `DRY3` VPD relief (`−0.101` vs `−0.218 kPa K⁻¹`), demand-inclusive `MCWD_PET` (`+17.2` vs `+67.6 mm K⁻¹`, statistically significant in both), actual-ET water balance `MCWD_ET` (`+1.8` [neutral, `p = 0.53`] vs `+3.2 mm K⁻¹` [`p = 0.034`]), `DRY3 (P − ET)` (`+2.96` vs `+1.00 mm mo⁻¹ K⁻¹`), and annual vegetation carbon `cVeg` (`+0.100` [`p = 0.052`, `7/10+`] vs `+0.530 kgC m⁻² K⁻¹` [`p = 7.4×10⁻⁴`, `5/5+`]). Thus, **not every hydroclimate or ecosystem indicator flips sign between models**.
- **Opposite sign across models:** rainfall-supply and dry-season-duration metrics diverge sharply: `ΔP_ANN/K` (`−68.5`, `p = 0.0065` vs `+39.7 mm yr⁻¹ K⁻¹`, `p = 0.051`), `ΔET_DRY3/K` (`−3.19` vs `+2.45 mm mo⁻¹ K⁻¹`), `ΔMCWD_100/K` (`−14.2` vs `+19.0 mm K⁻¹`), and `ΔDSL_100/K` (`+0.12` vs `−0.20 mo K⁻¹`).
- **No established basin-mean sign in CESM2:** CESM2 Basin `ΔP_DRY3` (`−0.21 mm mo⁻¹`, `−0.23 mm mo⁻¹ K⁻¹`, `p = 0.69`, members split `4/6`, 95% CI `[−1.53, +1.07] mm mo⁻¹ K⁻¹`) has no established sign because ~31–37% of northern Amazon cells (`5°S–5°N`) have their climatological driest 3 months in boreal winter (`Jan–Mar`), where CESM2 exhibits a `DJF` north–south rainfall dipole (NW `+17.4`, NE `+12.1 mm mo⁻¹`, `9/1` vs SW `−7.0`, SE `−18.0 mm mo⁻¹`). Northern `DRY3` wetting (`+2.44/+0.48`) therefore cancels southern `DRY3` drying (`−2.93/−0.58`); by contrast, in all four fixed austral-winter/transition seasons (`JJA`, `JAS`, `ASO`, `SON`) CESM2 dries significantly across the basin (`JJA: −11.28 mm mo⁻¹`, `0/10`, `p = 6.3×10⁻⁵`; `JAS: −7.43`, `0/10`, `p = 4.5×10⁻⁵`; `ASO: −5.48`, `2/8`, `p = 0.0085`; `SON: −5.74`, `2/8`, `p = 0.018`, with Basin `SM_surf` and `TWS` also significantly drier in `JJA–ASO`, `p < 0.04`), while UKESM1 wets significantly in all four (`+5.74` to `+14.82 mm mo⁻¹`, `5/5+`, `p < 0.01`). This seasonal timing explains why `MCWD_100`, `DSL_100`, and `P_ANN` show robust drying in CESM2 even though local-`DRY3` Basin `ΔP` (`p = 0.69`), `ΔSM_surf` (`p = 0.33`, `4/6`), and `ΔTWS` (`p = 0.074`, `3/7`) are not statistically established at basin scale (significant `DRY3` soil-moisture drying in CESM2 is confined to SW/SE, whereas UKESM1 wets strongly basin-wide; note also that CESM2 `TWS` includes deep groundwater while UKESM1 `mrso` is total soil-column water). Cross-model Welch tests on per-K normalized responses (archived in `data/per_kelvin_cross_model.csv`, with conservative Delta-method ratio SEs propagating `|ΔT_glob|` uncertainty) confirm statistically distinct sensitivities (`p_diff ≤ 0.011`, and `< 0.001` for every hydroclimate/carbon indicator in Table 4.2) except `MCWD_ET` (`p_diff = 0.65`) and `DRY3 (P − ET)` (`p_diff = 0.057`), and Aridity Index `P / PET` likewise has a positive point estimate in both models (`DRY3 +0.0054`, `p = 0.20`, neutral in CESM2 vs `+0.0761`, `p = 5.0×10⁻⁴`, `5/5+` in UKESM1).
- **Not cross-model comparable:** Interactive wildfire is represented only in CESM2 (UKESM1 has no interactive fire), and dynamic PFT tree cover (`treeFrac`) is represented only in UKESM1 (CESM2 has fixed PFT biogeography).

### 4.3 Time-Window Sensitivity (Basin `DRY3`)
Both ensembles strengthen smoothly from ramp-up (`2035–2049`) through stabilized deployment (`2060–2069`):
- **CESM2:** `ΔT_glob`: `−0.29 → −0.79 → −0.88 → −0.94 → −0.97 K`; `ΔTWS`: `−7.8 → −12.6 → −15.8 → −16.9 → −24.6 mm`; `ΔMCWD_100`: `−0.8 → −10.0 → −12.5 → −13.9 → −17.3 mm`; `ΔMCWD_PET`: `+13.7 → +16.5 → +15.1 → +14.3 → +9.1 mm` (weakening as drying grows!).
- **UKESM1:** `ΔT_glob`: `−0.66 → −1.54 → −1.64 → −1.71 → −1.76 K`; `Δmrso`: `+12.7 → +39.1 → +41.8 → +47.6 → +45.2 kg m⁻²`; `ΔtreeFrac`: `+0.23 → +1.23 → +1.41 → +1.62 → +1.84 pp`; `ΔMCWD_PET`: `+52.0 → +101.6 → +110.7 → +118.7 → +115.1 mm`.

### 4.4 CESM2 Interactive Drought–Fire Regression (`n = 200` SSP2-4.5 model-years)
Regressing `log(1 + 10⁴ · FAREA_BURNED)` on standardized (correlated) `(VPD, P, SM_surf)` in SSP2-4.5 yields:
- **Basin (`R² = 0.388`):** `r(SM_surf) = −0.576`, `r(VPD) = +0.498`, `r(TWS) = −0.478`, `r(btran) = −0.389`, `r(P) = −0.046`; standardized `β = (VPD: +0.0003, P: +0.075, SM_surf: −0.197)`; power-law `d(ln F)/d(ln VPD) = +2.50` univariate, **collapsing to `−0.67` controlling for `SM_surf`**.
- **SW (`R² = 0.459`):** `r(SM_surf) = −0.613`, `r(P) = −0.561`, `r(VPD) = +0.553`; `β = (VPD: −0.003, P: −0.069, SM_surf: −0.093)`; `γ_V(ctrl SM_surf) = +0.352`; observed `Δfire_c = +5.89%`, `ΔFAREA = +0.91%`.
- **SE (`R² = 0.772`):** `r(SM_surf) = −0.877`, `r(TWS) = −0.835`, `r(VPD) = +0.748`; `β = (VPD: −0.002, P: −0.016, SM_surf: −0.314)`; `γ_V(ctrl SM_surf) = +0.033`.

In CLM5, VPD correlates with fire mainly as a proxy for dry soil (`SM_surf`), so the model's fire parameterization receives little direct benefit from VPD cooling where soils dry! Because real tropical wildfires also respond to sub-daily VPD fuel drying, we bracket `γ_V ∈ [0.0, 1.5]` in Section 5.

---

## 5. Results: 2D Coupled Forest–Moisture-Recycling–Fire Model

### 5.1 Factorial Ablation (`M0 → M4`, `D = 0`, 250-yr equilibrium, `Δ = 1.25°`)

| Model / Defor. | `M0` (VPD only) | `M1` (`P+VPD`) | `M2` (`+Rec`) | `M3` (`+Fire`) | `M4` (Full) | `M4` Switching (`lost / gained` of `n_intact`) | `M4_noVPD` | `M4` SW / SE / NW / NE |
|---|---|---|---|---|---|---|---|---|
| **CESM2 `def0`** | +0.0004 | −0.0007 | −0.0007 | +0.0032 | **+0.0029 (`+0.53%`)** | `0 / 2` of `368` (`ns: +0.00010`) | −0.0082 (`−0.81%`) | +0.0033 / +0.0041 / +0.0011 / +0.0030 |
| **CESM2 `def20`** | +0.0003 | −0.0005 | −0.0005 | +0.0004 | **−0.0018 (`−0.34%`)** | `1 / 0` of `294` (`ns: −0.00000`) | −0.0084 (`−1.01%`) | −0.0108 / −0.0010 / +0.0011 / +0.0030 |
| **CESM2 `def35`** | +0.0003 | −0.0003 | −0.0004 | +0.0007 | −0.0019 (`−0.41%`) | `1 / 0` of `239` (`ns: +0.00042`) | −0.0050 (`−0.41%`) | −0.0143 / +0.0001 / +0.0011 / +0.0032 |
| **UKESM1 `def0`** | +0.0012 | +0.0023 | +0.0023 | +0.0254 | **+0.0272 (`+2.73%`)** | `0 / 10` of `370` (`ns: +0.01012`) | +0.0162 (`+2.19%`) | +0.0056 / +0.0107 / +0.0041 / +0.0928 |
| **UKESM1 `def20`** | +0.0012 | +0.0024 | +0.0025 | +0.0295 | **+0.0321 (`+3.40%`)** | `0 / 10` of `296` (`ns: +0.01081`) | +0.0196 (`+2.73%`) | +0.0057 / +0.0153 / +0.0041 / +0.0932 |
| **UKESM1 `def35`** | +0.0012 | +0.0024 | +0.0025 | +0.0336 | **+0.0367 (`+4.18%`)** | `0 / 10` of `240` (`ns: +0.01054`) | +0.0236 (`+3.35%`) | +0.0051 / +0.0122 / +0.0041 / +0.1003 |

*(Reported values are intact-forest `ΔT_intact = T_SAI − T_SSP2-4.5` on `[0, 0.85]`; parenthetical values are intact forest-area fraction change `ΔFF` using `T ≥ 0.45`. `ns` is the contribution to `ΔT_intact` from non-switching intact cells; `lost` = forest in SSP2-4.5 → savanna in SAI, `gained` = savanna → forest.)*

**Why CESM2 has no robust sign in the 2D model (vs robust gain in UKESM1):** Across all `def0`, `def20`, and `def35` cases in CESM2, the non-switching intact cells sum to nearly zero (`+0.00010`, `−4×10⁻⁷`, `+0.00042` at `1.25°`) because modest gains in NW (`+0.0011`) and NE (`+0.0030`) nearly cancel modest losses in SW and SE. Consequently, the net basin sign in CESM2 is controlled by 1–2 near-fold cells at `1.25°`: at `def0`, two southern-margin cells (`−14.38°N, −62.38°E` and `−13.12°N, −67.38°E`) gain forest under SAI VPD relief (`+0.00279` of `+0.00289`), whereas at `def20` those edge cells lie inside the clamped deforestation arc and a single remaining SW cell (`−10.62°N, −69.88°E`, `T: 0.6191 → 0.0772`) flips to savanna (`−0.001822` of `−0.001822`). In UKESM1, by contrast, non-switching intact cells alone contribute `+0.0101` to `+0.0108` alongside `10` gained / `0` lost cells, producing a strongly positive gain regardless of deforestation level.

### 5.2 Key Sensitivities, Stochastic Droughts & Deforestation Thresholds (`M4`, `Δ = 1.25°`)

| Case | CESM2 `def0` `ΔT` (`ΔFF`) | CESM2 `def20` `ΔT` (`ΔFF`) [SW] | UKESM1 `def0` `ΔT` (`ΔFF`) | UKESM1 `def20` `ΔT` (`ΔFF`) [NE] |
|---|---|---|---|---|
| Baseline (`f_rec=0.33, η=0.40, γ_V=0.85, D=0`) | +0.0029 (+0.53%) | −0.0018 (−0.34%) [−0.0108] | +0.0272 (+2.73%) | +0.0321 (+3.40%) [+0.0932] |
| With direct SAI `ΔET` in recycling | −0.0057 (−0.81%) | −0.0084 (−1.34%) [−0.0338] | +0.0274 (+2.73%) | +0.0322 (+3.40%) [+0.0943] |
| With `MCWD_100` dry-season penalty (`α_M=0.25`) | +0.0012 (+0.27%) | −0.0037 (−0.67%) [−0.0173] | +0.0152 (+0.82%) | +0.0174 (+1.02%) [+0.0441] |
| High recycling (`f_rec=0.50`) | — | −0.0037 (−0.67%) [−0.0177] | — | +0.0326 (+3.40%) [+0.0944] |
| High ET drop (`η=0.55`) | — | −0.0034 (−0.67%) [−0.0166] | — | +0.0325 (+3.40%) [+0.0941] |
| CLM5-like no-VPD fire (`γ_V=0.0`) | −0.0038 (−0.27%) | −0.0073 (−1.01%) [−0.0261] | +0.0222 (+2.73%) | +0.0268 (+3.40%) [+0.0844] |
| Strong VPD fire (`γ_V=1.5`) | +0.0120 (+1.87%) | −0.0004 (−0.34%) [−0.0089] | +0.0301 (+2.73%) | +0.0351 (+3.40%) [+0.0979] |
| Slow front invasion (`D=100 km² yr⁻¹`) | +0.0041 (+0.54%) | −0.0089 (−2.02%) [SW −0.0267, SE −0.0302] | +0.0380 (+4.36%) | +0.0483 (+6.11%) [+0.1464] |
| Fast front invasion (`D=1500 km² yr⁻¹`) | +0.0083 (+1.37%) | +0.0084 (+2.05%) [SW −0.0167, SE +0.0210] | +0.1155 (+17.69%) | +0.1513 (+22.68%) [+0.3408] |
| `P_crit=600` (wet-bias) / `820` (dry-bias) | +0.0003 / −0.0002 | +0.0021 / −0.0003 | +0.0101 / +0.0550 | +0.0111 / +0.0681 |
| Scaled forcing `×2` / `×4` | +0.0098 / −0.0071 | −0.0120 / −0.0366 [SW −0.109] | +0.0347 / +0.0422 | +0.0400 / +0.0473 |
| Stochastic (`σ=0.25, n=40`) | +0.0020 (`P>0=0.80`) | −0.0017 (`P>0=0.20`) | +0.0340 (`1.00`) | +0.0406 (`1.00`) |

*(CESM2 `def20` `×3` forcing gives `−0.0216` vs UKESM1 `+0.0440`; stochastic `def20, σ=0.35` gives `−0.0015 ± 0.0036` [`P>0=0.35`] in CESM2 vs `+0.0576 ± 0.0209` [`1.00`] in UKESM1.)* Table 5.2 confirms the same contrast across the full sensitivity suite: CESM2 flips sign across both baseline deforestation (`def0` vs `def20`) and physical assumptions (`γ_V`, `ΔET`, `D_T`, `P_crit`), whereas UKESM1 remains strictly positive in every tested case.

**Critical deforestation curve (`D_c` for 25% intact collapse):** At `D = 0`, neither SSP2-4.5 nor ARISE reaches 25% collapse on `[0, 70%]` additional deforestation (`max_loss`: CESM2 `4.2%` SSP vs `4.4%` SAI, `5.3%` with `ΔET`; UKESM1 `4.5%` SSP vs `0.0%` SAI). With fast spatial front propagation (`D = 1500 km² yr⁻¹`), CESM2 `D_c,25` barely shifts (`3.4% → 3.6%`), whereas UKESM1 shifts dramatically (`1.2% → 60.0%`) because its VPD+rainfall improvement moves NE and SE across `P_Maxwell` (see `figures/fig5_maxwell_phase_diagram.png`).

---

## 6. Convergence & Limiting-Case Checks

All checks are executed and archived for **both** CESM2 and UKESM1 in `coupled_stability_model.py` → `data/coupled_stability_results.json`:

- **Exact limiting cases (identical in both models):**
  - `max|T(M2, f_rec=0) − T(M1)| = 0.0`
  - `max|T(M3, m_{f0}=0) − T(M1)| = 0.0`
  - `max|T(M4, zero forcing) − T(M4, zero forcing)| = 0.0`
  - Uniform `MAP = 1800 mm yr⁻¹, D = 0, t_end = 600 yr`: `|T_ODE − T_brentq| = 5.55×10⁻¹⁶` (exact `T_brentq = 0.7349669644`).
- **Time-step convergence (RK2 midpoint, `Δ = 1.25°`, `t_end = 250 yr`, `def20, M4`):**
  - **CESM2:** `dt = 0.2: −0.0018223737`, `dt = 0.1: −0.0018223486`, `dt = 0.05: −0.0018223423`, `dt = 0.025: −0.0018223407` (**7-digit agreement**).
  - **UKESM1:** `dt = 0.2: +0.0320884111`, `dt = 0.1: +0.0320884125`, `dt = 0.05: +0.0320884129`, `dt = 0.025: +0.0320884130` (**8-digit agreement**).
- **Integration-horizon check (`t_end = 250, 500, 1000 yr`, `Δ = 1.25°`, `dt = 0.1 yr`, `D = 0, M4`):**
  - **CESM2 `def0`:** `+0.002889` (`0` lost / `2` gained at `t = 250`) → `+0.001530` (`0 / 1` at `t = 500`) → `+0.000068` (`1 / 1` at `t = 1000`), demonstrating critical slowing down of near-fold dry-margin cells toward a near-zero steady-state difference.
  - **CESM2 `def20`:** `−0.001822` (`t = 250`) → `−0.001689` (`t = 500`) → `−0.001692` (`t = 1000`, `1` lost / `0` gained of `294`).
  - **UKESM1:** `def0`: `+0.027202` → `+0.027208` → `+0.027208`; `def20`: `+0.032088` → `+0.032092` → `+0.032092` (`0` lost / `10` gained; 5-digit steady-state convergence by `t = 250 yr`).
- **Grid-resolution convergence (`dt = 0.1 yr`, `t_end = 250 yr`, `M4`; archived in `convergence.grid_by_case`):**

| Model & Case | `Δ = 2.5°` (`dT`, `lost/gained` of `n_intact`, `ns`) | `Δ = 1.25°` (default) | `Δ = 0.625°` (refined) |
|---|---|---|---|
| **CESM2 `D=0, def0`** | `+0.00612` (`0/1` of `93`, `ns +0.00029`) | `+0.00289` (`0/2` of `368`, `ns +0.00010`) | `+0.00299` (`1/9` of `1475`, `ns +0.00022`) |
| **CESM2 `D=0, def20`** | **`+0.00043`** (`0/0` of `74`, `ns +0.00043`) | **`−0.00182`** (`1/0` of `294`, `ns −0.00000`) | **`−0.00434`** (`10/0` of `1180`, `ns +0.00020`) |
| **CESM2 `D=0, def35`** | `+0.00057` (`0/0` of `60`, `ns +0.00057`) | `−0.00194` (`1/0` of `239`, `ns +0.00042`) | `−0.00479` (`9/0` of `959`, `ns +0.00042`) |
| **CESM2 `D=1500, def20`** | `−0.00864` (`2/1` of `74`) | `+0.00838` (`1/7` of `294`) | `+0.00661` (`7/25` of `1180`) |
| **UKESM1 `D=0, def0`** | `+0.01797` (`0/1` of `93`, `ns +0.01122`) | `+0.02720` (`0/10` of `370`, `ns +0.01012`) | `+0.02382` (`0/31` of `1476`, `ns +0.01057`) |
| **UKESM1 `D=0, def20`** | `+0.02076` (`0/1` of `74`, `ns +0.01232`) | `+0.03209` (`0/10` of `296`, `ns +0.01081`) | `+0.02855` (`0/33` of `1181`, `ns +0.01116`) |
| **UKESM1 `D=0, def35`** | `+0.02312` (`0/1` of `60`, `ns +0.01274`) | `+0.03673` (`0/10` of `240`, `ns +0.01054`) | `+0.03341` (`0/34` of `959`, `ns +0.01112`) |
| **UKESM1 `D=1500, def20`** | `+0.17797` (`0/22` of `74`) | `+0.15125` (`0/67` of `296`) | `+0.14774` (`0/275` of `1181`, `2.3%` step) |

*Interpretation of discretization behavior & additional robustness audits (`convergence` and `robustness_audit` in `data/coupled_stability_results.json` and `data/robustness_audit.csv`; visualized in `figures/fig6_cesm2_robustness_audit.png`):* In CESM2, because non-switching intact cells nearly cancel (`ns ∈ [−0.00000, +0.00057]`) and `D = 0` produces sharp cell-by-cell fold transitions, the net sign depends on both deforestation level (`def0` positive across all grids vs `def20`/`def35` flipping sign between `2.5°` and `1.25°/0.625°`) and diffusion (`D = 1500` also flipping between `2.5°` and `1.25°/0.625°`). Five additional robustness audits (`M4, D = 0`) independently confirm that CESM2 has **no robust basin-wide sign** whereas UKESM1 gives a **robust gain**:
- **Native ESM grid with zero interpolation:** On CESM2's native `0.9424° × 1.25°` grid (`485` land cells), `def0` gives `+0.00238` (`0` lost / `2` gained of `485`), `def20` collapses to **zero switching cells** (`−0.00007`, `0 / 0` of `388`, `ΔFF = 0.00%`), and `def35` gives `−0.00682` (`4 / 0` of `315`). On UKESM1's native `1.25° × 1.875°` grid (`244` land cells), all three remain strongly positive (`def0: +0.03014`, `def20: +0.03616`, `def35: +0.04164`, all `0` lost / `8` gained with `+0.0100–+0.0106` from non-switching cells alone).
- **Four half-cell grid-phase shifts (`1.25°`: `(0,0)`, `(+Δ/2,0)`, `(0,+Δ/2)`, `(+Δ/2,+Δ/2)`):** CESM2 `def20` varies `34×` in amplitude and collapses to zero switching cells in two of four grid phases (`−0.00182 [1/0]`, `−0.00016 [0/0]`, `−0.00514 [3/0]`, `−0.00015 [0/0]`), while CESM2 `def0` varies `10×` (`+0.00289 [0/2]`, `+0.00104 [0/1]`, `+0.00044 [0/0]`, `+0.00454 [0/3]`). UKESM1 stays tightly positive across all four phases (`def0: +0.0238–+0.0272 [0/7–10]`; `def20: +0.0278–+0.0321 [0/7–10]`).
- **Dense arc-of-deforestation sweep (`0%–35%` in 5% steps, `1.25°`):** CESM2 oscillates across zero (`0%: +0.00289 [0/2]`, `5%: +0.00173 [0/1]`, `10%: −0.00270 [3/0]`, `15%: −0.00506 [3/0]`, `20%: −0.00182 [1/0]`, `25%: −0.00166 [1/0]`, **`30%: +0.00020 [0/0]`**, `35%: −0.00194 [1/0]`), whereas UKESM1 increases monotonically (`+0.0272` to `+0.0367`, `0/10` at every step).
- **Recycling-kernel transport length & anisotropy (`L ∈ {400, 600, 900} km`, `aniso ∈ {0.0, 2.5, 4.0}` at `1.25°`):** CESM2 remains positive at `def0` (`+0.00157` to `+0.00593`) and negative at `def20` (`−0.00182` to `−0.00521`), whereas UKESM1 is nearly invariant (`def0: +0.02710–+0.02736`; `def20: +0.03197–+0.03292`, `0/10` in all five kernels).
- **Quadrant ensemble-SE forcing-uncertainty Monte Carlo (`n = 40`, perturbing `(ΔP, ΔVPD)` by empirical SEs):** CESM2 `def0` straddles zero (`+0.00331 ± 0.00404`, 90% interval `[−0.00135, +0.01000]`, `P(>0) = 0.80`) while `def20` shifts to `−0.00308 ± 0.00236` (`P(>0) = 0.025`). UKESM1 stays strictly positive with tight intervals (`def0: +0.02702 ± 0.00053`, `[+0.02638, +0.02766]`, `P(>0) = 1.00`; `def20: +0.03177 ± 0.00078`, `[+0.03061, +0.03253]`, `P(>0) = 1.00`). Also at `0.625°`, extending `t_end = 250 → 500 → 1000 yr` trims CESM2 `def0` from `+0.00299` to `+0.00200` and `+0.00164` (`3` lost / `7` gained) and settles CESM2 `def20` at `−0.00495` (`11` lost / `0` gained, non-switching `+0.00022`), while UKESM1 strengthens (`def0: +0.02382 → +0.02532`; `def20: +0.02855 → +0.02972`).

---

## 7. Prior-Art Comparison & Weakest Step

**Opened/read sources:**
- Futerman et al. (2025), *Earth Syst. Dynam.* 16, 939–978 (`esd.copernicus.org/articles/16/939/2025/`): qualitative review; cites Touma et al. (2023), Simpson et al. (2019), Jones et al. (2018); marks Amazon SAI response deeply uncertain.
- Parry et al. (2026), *Earth Syst. Dynam.* 17, 387–414 (`esd.copernicus.org/articles/17/387/2026/`): 5-ESM GeoMIP `G6sulfur` vs SSP5-8.5/SSP2-4.5; reports `+10.8%` / `+8.6%` Amazon land carbon (`+3.84 kgC m⁻²` in CESM2-WACCM under high SSP5-8.5 CO₂) with no fixed-SSP2-4.5 paired comparison, no Shapley VPD decomposition, no 3-way MCWD, no interactive fire, and no coupled recycling–fire model.
- Xavier & Jones (2026), `EGU26-12794` (`meetingorganizer.copernicus.org/EGU26/EGU26-12794.html`): conference abstract proposing HadCM3/UKESM committed dieback speed analysis.
- **Abstract/metadata-only (via Crossref/OpenAlex, full text gated/not opened):** Zhao et al. (2025), *Earth's Future* `10.1029/2025EF006736` (CESM SAI tipping metrics incl. Amazon MCWD across strategies); Touma et al. (2023), *Earth's Future* `10.1029/2023EF003626` (ARISE-SAI-1.5 fire weather index in CESM2 only; little relief over western Amazon); `10.1029/2024EF005810` (UKESM1 `G6controller` vs SSP5-8.5 extremes/fire index); `10.5194/esd-17-1117-2026` (AMOC/long-term SAI strategies, 0 Amazon hits); Staver et al. (2011) `10.1126/science.1210465` (1000–2500 mm yr⁻¹ bimodal tree cover); Aragão et al. (2007) `10.1029/2006GL028946` (MCWD definition). Malhi et al. (2009) `PMC2791614` metadata checked. (Parameters `L = 600 km`, `f_rec = 0.33` follow the Staal et al. 2018 recycling literature noted in Futerman et al. 2025; full PDF of Staal 2018 was not opened, so `f_rec ∈ [0.0, 0.50]` is explicitly bracketed.)

**Closest prior result & what is new:** Touma et al. (2023) (CESM2 fire weather index) and Zhao et al. (2025) (CESM tipping metrics including MCWD) are the closest prior works, both single-model. What is new here is the **paired fixed-SSP2-4.5 two-ESM analysis (15 member pairs)** combining exact Shapley VPD `(T, q)` & `(T, RH)` decomposition, 3-way MCWD sign-flip diagnosis, documentation of the `CESM2 TREFHTMX 001–005` S3 archive defect, CLM5 interactive fire soil-moisture regression (`COL_FIRE_CLOSS` `+5.89%` in SW), UKESM1 dynamic `treeFrac` response (`+1.41 pp`), and explicit `M0 → M4` recycling–fire stability ablation with `P_Maxwell(V)` phase diagram.

**Weakest step:** The two-ESM structural sample (`n = 2` GCMs, one protocol `ARISE-SAI-1.5` through 2069) cannot resolve the true sign of the multi-model Amazon precipitation-supply response (where CESM2 dries annually and in SW/SE while UKESM1 wets), and the 2D stability model relies on an **idealized advective recycling kernel** (not Lagrangian ERA5/GCM-specific moisture tracking) and **phenomenological `γ_V, α_V, D_T` exponents** — leaving CESM2's small near-fold intact-forest `ΔT` with **no robust sign** (`def0: +0.0029` at `1.25°` [`+0.0061` at `2.5°`, `+0.0030` at `0.625°`], decaying to `+0.0001` at `t = 1000 yr` and flipping negative under `γ_V = 0` or direct `ΔET`; `def20: −0.0018` from 1/294 switching cell at `1.25°`, `+0.0004` at `2.5°`, `−0.0043` at `0.625°`, and ranging from `+0.0084` to `−0.0366` across `D_T`, `P_crit`, `γ_V`, `ΔET`, and scaling tests).

---

## 8. Deliverables & Reproduction

Files in this submission folder:
- Scripts: `extract_esm_data.py`, `analyze_esm_aridity.py`, `coupled_stability_model.py`, `export_tables.py`, `make_figures.py`
- Data: `data/esm_aridity_summary.json`, `data/coupled_stability_results.json`, `data/cesm2_maps_2050_2069.npz`, `data/ukesm1_maps_2050_2069.npz`, `data/regional_summary.csv`, `data/vpd_shapley_decomp.csv`, `data/coupled_ablations.csv`, `data/per_kelvin_cross_model.csv`, `data/robustness_audit.csv`
- Figures: `figures/fig1_vpd_shapley_decomp.png`, `fig2_spatial_maps.png`, `fig3_mcwd_comparison.png`, `fig4_coupled_ablation_dc.png`, `fig5_maxwell_phase_diagram.png`, `fig6_cesm2_robustness_audit.png`

**Reproduction command** (single CPU, `< 1 GB` RAM; offline stage ~13 min from cached `.npz`, or full end-to-end ~50 min from public AWS S3, run from inside the submission directory):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Optional step 1 (downloads from public S3 into ./.tmp/amazon/cache/, ~38 min):
# python3 extract_esm_data.py --model both
# python3 analyze_esm_aridity.py --models cesm2 ukesm1 --out-json data/esm_aridity_summary.json
python3 coupled_stability_model.py --ddeg 1.25 --dt 0.1 --t-end 250.0 && \
python3 export_tables.py && \
python3 make_figures.py
```
*(The offline commands `coupled_stability_model.py`, `export_tables.py`, and `make_figures.py` reproduce `data/coupled_stability_results.json`, all CSV tables, and all 6 figures directly from the committed `data/*_maps_2050_2069.npz` and `data/esm_aridity_summary.json` files.)*
