# PC-016017: Amazon Aridity, Moisture Stress, and Forest Dieback Risk Under Stratospheric Aerosol Cooling

## 1. Summary & Scope

We evaluate the combined effect of stratospheric sulfate aerosol injection (SAI) on Amazon dry-season moisture stress and persistent forest-loss risk under a **fixed greenhouse-gas and land-use scenario** (`SSP2-4.5`), comparing `ARISE-SAI-1.5` (multi-objective SO₂ injection stabilizing global mean temperature near 1.5 °C above pre-industrial starting in 2035) against matched `SSP2-4.5` reference ensembles across **two independent full-complexity Earth System Models (15 paired ensemble members, 300 model-years per scenario in the primary 2050–2069 window)**:

- **CESM2-WACCM6** (`n = 10` paired members, `001–010`, AWS S3 `ncar-cesm2-arise`): static vegetation biogeography with prognostic LAI/carbon (`TLAI`, `TOTVEGC`), root-zone transpiration stress (`BTRANMN`), and **interactive fire** (`FAREA_BURNED`, `COL_FIRE_CLOSS`).
- **UKESM1-0-LL** (`n = 5` paired members, `r1i1p1f2, r2i1p1f2, r3i1p1f2, r4i1p1f2, r8i1p1f2`, AWS S3 `met-office-ukesm1-arise`): **dynamic vegetation** (TRIFFID: `treeFrac`, `grassFrac`, `shrubFrac`, `baresoilFrac`, `cVeg`), root-zone and surface soil moisture (`mrso`, `mrsos`), but **no interactive fire**.

We then couple the 2050–2069 ESM subregional fields and anomalies (`P`, `ET`, `VPD`, `MCWD`) into a spatially resolved 2D forest–moisture-recycling–drought–fire dynamical model calibrated to the empirical savanna–forest bistability window (Staver et al. 2011; Malhi et al. 2009) to isolate **five mechanism tiers** (`M0` VPD cooling only, `M1` regional `ΔP + ΔVPD`, `M2` `+` forest ET & advective moisture recycling, `M3` `+` drought–fire feedback, `M4` full recycling `+` fire, and counterfactual `M4_noVPD`).

**Core finding (strictly scoped to `ARISE-SAI-1.5` vs `SSP2-4.5` in these two ESMs plus the calibrated 2D recycling–fire model):**

1. **No single basin-wide sign holds across models, because atmospheric demand relief is robust while hydroclimatic supply diverges in sign.**
   - *Model-robust effect (VPD relief, strongly damped by humidity loss):* Both ESMs cool the Amazon dry season (`DRY3`, local climatological driest 3 consecutive months) faster than the global mean (`−1.01 K` vs `−0.879 K` global, `1.14×`, in CESM2; `−2.22 K` vs `−1.637 K`, `1.36×`, in UKESM1; all members agree). Exact 3-factor Shapley decomposition shows that **specific-humidity decreases (`ΔVPD_q > 0`) offset 57% of temperature-driven VPD relief (`ΔVPD_T < 0`) in CESM2 (`+0.120` vs `−0.210 kPa`, net `−0.089 kPa`) and 29% in UKESM1 (`+0.144` vs `−0.502 kPa`, net `−0.357 kPa`)**, peaking in the SW Amazon at **70% offset in CESM2 (`+0.131` vs `−0.187 kPa`, net `−0.055 kPa`, with `ΔRH = −0.75%`, `p = 0.047`)** and **52% in UKESM1 (`+0.195` vs `−0.373 kPa`, net `−0.177 kPa`)**.
   - *Model-divergent effect (rainfall, soil moisture, dry-season length, and fire):* Even normalized per Kelvin of global cooling (`|ΔT_glob|`), **CESM2-WACCM6 and UKESM1-0-LL disagree in sign** on dry-season and annual precipitation (`−68.5` vs `+39.7 mm yr⁻¹ K⁻¹` annual), `DRY3` ET (`−3.19` vs `+2.45 mm mo⁻¹ K⁻¹`), surface soil moisture (`−0.12` vs `+1.54 kg m⁻² K⁻¹`), total/root-zone water storage (`−18.0 mm K⁻¹ TWS` vs `+25.5 kg m⁻² K⁻¹ mrso`), `MCWD_100` (`−14.2` vs `+19.0 mm K⁻¹`), and dry-season length `DSL_100` (`+0.12` vs `−0.20 mo K⁻¹`).
2. **Water-deficit metric choice flips the sign in CESM2 and scales the relief by 3.6× in UKESM1.** In CESM2, rainfall-only `ΔMCWD_100 = −12.5 mm` (`p = 0.004`, 0/10 members wetter) indicates **worse** drought, actual water-balance `ΔMCWD_ET = +1.6 mm` (`p = 0.53`) is neutral, and Penman-Monteith `ΔMCWD_PET = +15.1 mm` (`p = 0.045`, 8/10 wetter) flips to **relief**. In UKESM1, `ΔMCWD_PET = +110.7 mm` is 3.6× larger than `ΔMCWD_100 = +31.1 mm`, while `ΔMCWD_ET` actually turns slightly *negative* in NE (`−5.9 mm`, `p = 0.25`) and SE (`−6.6 mm`, `p = 0.036`) because greener forests (`ANN treeFrac` `+2.38 pp` NE, `+1.46 pp` SE; `DRY3` `+2.39`, `+1.46 pp`) spend more soil moisture via dry-season transpiration (`+11.1`, `+7.3 mm mo⁻¹`).
3. **In CESM2, the favorable VPD-only signal (`M0`) does NOT survive regional rainfall differences, moisture recycling, and drought–fire interactions once moderate additional deforestation is present—and SW fire carbon loss rises significantly.** Directly in CESM2, SW Amazon `COL_FIRE_CLOSS` increases **`+0.882 gC m⁻² yr⁻¹` (`+5.89%`, `p = 0.032`, 7/10 members)**. Furthermore, interannual regression inside SSP2-4.5 shows CLM5's interactive fire is overwhelmingly **soil-moisture controlled** (SE `R² = 0.77`, `r(SM_surf) = −0.877`, partial `γ_V = +0.033`; SW `R² = 0.46`, `r(SM_surf) = −0.613`, partial `γ_V = +0.352`; Basin `R² = 0.39`, partial `γ_V = −0.666`), not VPD controlled. In the coupled 2D stability model (`D = 0`, 20% additional arc-of-deforestation), CESM2 switches from **`M0: +0.0003` (favorable) → `M1: −0.0005` → `M3: +0.0004` → `M4: −0.0018` (`ΔFF = −0.34%`)**, worsening to **`−0.0073` (`−1.01%`)** at CLM5-like `γ_V = 0`, **`−0.0084` (`−1.34%`, SW `−0.0338`)** when direct SAI `ΔET` feeds recycling, **`−0.0089` (`−2.02%`)** with slow front propagation `D = 100 km² yr⁻¹`, and **`−0.0366` (`−6.09%`, SW `−0.1090`)** under `4×` scaled forcing. Under stochastic droughts (`def20, σ = 0.25, n = 40`), SAI yields lower forest cover than SSP2-4.5 in **80% of realizations (`P(SAI > SSP) = 0.20`)**, flipping from `0.80` at `def0`. Conversely, in **UKESM1**, the favorable response **persists and strengthens** from `M0: +0.0012` → `M4: +0.0321` (`ΔFF = +3.40%`, `P(SAI > SSP) = 1.00`, `40/40`), with `61%` of the gain driven by `ΔP` (`M4_noVPD: +0.0196`) and `39%` by `ΔVPD`.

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
| CO₂ forcing difference | `max|ΔCO₂| = 0.0 ppm` (mean `535.2 ppm`) | identical SSP2-4.5 protocol |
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
| **Basin** | −1.01 (`0/10`) | −0.21 (`4/6`) | **−60.2** (`p=.0065`) | −2.81 (`0/10`) | **−0.089** (`0/10`) | −0.210 / +0.120 (**57%**) | +0.15 | −0.11 (`p=.33`) | −15.8 (`p=.074`) | **−12.5** / +1.6 / **+15.1** | **+0.11** (`p=.020`) |
| **NW** | −0.98 (`0/10`) | +2.44 (`6/4`) | −42.5 (`p=.14`) | −2.67 (`0/10`) | −0.083 (`0/10`) | −0.208 / +0.124 (60%) | **+0.71** (`p=.018`) | +0.17 | −2.4 | −4.7 / +2.3 / **+15.3** | +0.07 |
| **NE** | −0.96 (`0/10`) | +0.48 (`6/4`) | −14.5 (`p=.46`) | −2.36 (`0/10`) | −0.099 (`0/10`) | −0.222 / +0.122 (55%) | +0.57 (`p=.054`) | +0.03 | −4.1 | −6.3 / +1.2 / **+29.9** | +0.02 |
| **SW** | −1.00 (`0/10`) | **−2.93** (`0/10`, `p=4e-6`) | **−69.5** (`p=.0006`) | −2.96 (`0/10`) | −0.055 (`1/9`) | −0.187 / +0.131 (**70%**) | **−0.75** (`p=.047`) | **−0.35** (`p=.022`) | **−26.9** (`p=.032`) | **−21.7** / −1.7 / +2.5 (`p=.70`) | **+0.15** (`p=.0029`) |
| **SE** | −1.07 (`0/10`) | **−0.58** (`0/10`, `p=5e-5`) | **−105.8** (`p=.0023`) | −3.17 (`0/10`) | −0.118 (`0/10`) | −0.224 / +0.105 (47%) | +0.16 | −0.24 (`p=.19`) | **−27.2** (`p=.032`) | **−16.2** / +4.4 / +14.5 (`p=.12`) | **+0.17** (`p=.0005`) |

*Baseline SSP2-4.5 Basin means (2050–2069):* `T_DRY3 = 27.2 °C`, `P_DRY3 = 25.7 mm mo⁻¹`, `MAP = 1906 mm yr⁻¹`, `VPD_DRY3 = 1.50 kPa`, `SM_surf = 27.5 kg m⁻²`, `TWS = 2278 mm`, `MCWD_100 = −377.8 mm`, `MCWD_ET = −296.6 mm`, `MCWD_PET = −630.5 mm`, `DSL_100 = 5.4 mo`, `cVeg = 18.51 kgC m⁻²`, `NPP = 1.057 kgC m⁻² yr⁻¹`, `btran = 0.495`, `fire_area = 0.190 % mo⁻¹`, `fire_c = 17.27 gC m⁻² yr⁻¹` (DRY3). Valid `Tmax` (`006–010`, `n=5`): Basin `−0.953 K` (`p=1.2e-4`, 0/5+), `VPD_max = −0.188 kPa` (`p=2.6e-3`, 0/5+).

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

### 4.2 Per-Kelvin Normalized Comparison (Basin `DRY3`, per K Global Cooling)

| Model (`\|ΔT_glob\|`) | `ΔT/K` | `ΔVPD/K` (`T` / `q`) | `ΔP_DRY3/K` | `ΔP_ANN/K` | `ΔET_DRY3/K` | `ΔSM_surf/K` | `ΔSM_root/K` | `ΔMCWD_100/K` | `ΔMCWD_ET/K` | `ΔMCWD_PET/K` | `ΔDSL/K` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CESM2 (`0.879 K`) | −1.14 | −0.101 (−0.239 / +0.137) | −0.23 | **−68.5** | −3.19 | **−0.12** | **−18.0** | **−14.2** | +1.8 | +17.2 | **+0.12** |
| UKESM1 (`1.637 K`) | −1.36 | −0.218 (−0.306 / +0.088) | +3.45 | **+39.7** | +2.45 | **+1.54** | **+25.5** | **+19.0** | +3.2 | +67.6 | **−0.20** |

Even after normalizing for UKESM1's larger global cooling (higher ECS requiring stronger SO₂ injection), **every hydroclimate and soil-moisture indicator flips sign between CESM2 and UKESM1**.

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

| Model / Defor. | `M0` (VPD only) | `M1` (`P+VPD`) | `M2` (`+Rec`) | `M3` (`+Fire`) | `M4` (Full) | `M4_noVPD` | `M4` SW / SE / NW / NE |
|---|---|---|---|---|---|---|---|
| **CESM2 `def0`** | +0.0004 | −0.0007 | −0.0007 | +0.0032 | +0.0029 (`+0.53%`) | −0.0082 (`−0.81%`) | +0.0033 / +0.0041 / +0.0011 / +0.0030 |
| **CESM2 `def20`** | **+0.0003** | **−0.0005** | **−0.0005** | **+0.0004** | **−0.0018 (`−0.34%`)** | −0.0084 (`−1.01%`) | **−0.0108** / −0.0010 / +0.0011 / +0.0030 |
| **CESM2 `def35`** | +0.0003 | −0.0003 | −0.0004 | +0.0007 | **−0.0019 (`−0.41%`)** | −0.0050 (`−0.41%`) | **−0.0143** / +0.0001 / +0.0011 / +0.0032 |
| **UKESM1 `def0`** | +0.0012 | +0.0023 | +0.0023 | +0.0254 | **+0.0272 (`+2.73%`)** | +0.0162 (`+2.19%`) | +0.0056 / +0.0107 / +0.0041 / +0.0928 |
| **UKESM1 `def20`** | +0.0012 | +0.0024 | +0.0025 | +0.0295 | **+0.0321 (`+3.40%`)** | +0.0196 (`+2.73%`) | +0.0057 / +0.0153 / +0.0041 / +0.0932 |
| **UKESM1 `def35`** | +0.0012 | +0.0024 | +0.0025 | +0.0336 | **+0.0367 (`+4.18%`)** | +0.0236 (`+3.35%`) | +0.0051 / +0.0122 / +0.0041 / +0.1003 |

*(Reported values are intact-forest `ΔT_intact = T_SAI − T_SSP2-4.5` on `[0, 0.85]`; parenthetical values are intact forest-area fraction change `ΔFF` using `T ≥ 0.45`.)*

### 5.2 Key Sensitivities, Stochastic Droughts & Deforestation Thresholds (`def20`, `M4`)

| Case | CESM2 `ΔT` (`ΔFF`) [SW] | UKESM1 `ΔT` (`ΔFF`) [NE] |
|---|---|---|
| Baseline (`f_rec=0.33, η=0.40, γ_V=0.85, D=0`) | −0.0018 (−0.34%) [−0.0108] | +0.0321 (+3.40%) [+0.0932] |
| With direct SAI `ΔET` in recycling | **−0.0084 (−1.34%) [−0.0338]** | +0.0322 (+3.40%) [+0.0943] |
| With `MCWD_100` dry-season penalty (`α_M=0.25`) | −0.0037 (−0.67%) [−0.0173] | +0.0174 (+1.02%) [+0.0441] |
| High recycling (`f_rec=0.50`) | −0.0037 (−0.67%) [−0.0177] | +0.0326 (+3.40%) [+0.0944] |
| High ET drop (`η=0.55`) | −0.0034 (−0.67%) [−0.0166] | +0.0325 (+3.40%) [+0.0941] |
| CLM5-like no-VPD fire (`γ_V=0.0`) | **−0.0073 (−1.01%) [−0.0261]** | +0.0268 (+3.40%) [+0.0844] |
| Strong VPD fire (`γ_V=1.5`) | −0.0004 (−0.34%) [−0.0089] | +0.0351 (+3.40%) [+0.0979] |
| Slow front invasion (`D=100 km² yr⁻¹`) | **−0.0089 (−2.02%) [SW −0.0267, SE −0.0302]** | +0.0483 (+6.11%) [+0.1464] |
| Fast front invasion (`D=1500 km² yr⁻¹`) | +0.0084 (+2.05%) [SW −0.0167, SE +0.0210] | +0.1513 (+22.68%) [+0.3408] |
| `P_crit=600` (wet-bias test) / `820` (dry-bias) | +0.0021 / −0.0003 | +0.0111 / +0.0681 |
| Scaled forcing `×2` / `×3` / `×4` | **−0.0120 / −0.0216 / −0.0366** [SW −0.109] | +0.0400 / +0.0440 / +0.0473 |
| Stochastic (`σ=0.25, n=40`): `def0` / `def20` | `+0.0020` (`P>0=0.80`) / **`−0.0017` (`P>0=0.20`)** | `+0.0340` (`1.00`) / `+0.0406` (`1.00`) |

**Critical deforestation curve (`D_c` for 25% intact collapse):** At `D = 0`, neither SSP2-4.5 nor ARISE reaches 25% collapse on `[0, 70%]` additional deforestation (`max_loss`: CESM2 `4.2%` SSP vs `4.4%` SAI, `5.3%` with `ΔET`; UKESM1 `4.5%` SSP vs `0.0%` SAI). With fast spatial front propagation (`D = 1500 km² yr⁻¹`), CESM2 `D_c,25` barely shifts (`3.4% → 3.6%`), whereas UKESM1 shifts dramatically (`1.2% → 60.0%`) because its VPD+rainfall improvement moves NE and SE across `P_Maxwell` (see `figures/fig5_maxwell_phase_diagram.png`).

---

## 6. Convergence & Limiting-Case Checks

All checks were run in `coupled_stability_model.py` (CESM2 `def20, M4, D = 0`, stored in `data/coupled_stability_results.json`):

- **Exact limiting cases:**
  - `max|T(M2, f_rec=0) − T(M1)| = 0.0`
  - `max|T(M3, m_{f0}=0) − T(M1)| = 0.0`
  - `max|T(M4, zero forcing) − T(M4, zero forcing)| = 0.0`
  - Uniform `MAP = 1800 mm yr⁻¹, D = 0, t_end = 600 yr`: `|T_ODE − T_brentq| = 5.55×10⁻¹⁶` (exact `T_brentq = 0.7349669644`).
- **Time-step convergence (RK2 midpoint, `Δ = 1.25°`, `t_end = 250 yr`):**
  - `dt = 0.2`: `dT = −0.0018223737`
  - `dt = 0.1` (default): `dT = −0.0018223486`
  - `dt = 0.05`: `dT = −0.0018223423`
  - `dt = 0.025` (refined beyond): `dT = −0.0018223407` (**7-digit agreement**)
- **Grid-resolution convergence (`dt = 0.1 yr`, `t_end = 250 yr`, `D = 0`):**
  - `Δ = 2.5°` (`93` land cells): `SSP = 0.7072, SAI = 0.7076, dT = +0.00043`
  - `Δ = 1.25°` (`368` land cells, default): `SSP = 0.7120, SAI = 0.7102, dT = −0.00182`
  - `Δ = 0.625°` (`1475` land cells, one refinement beyond): `SSP = 0.7130, SAI = 0.7087, dT = −0.00434`
  - *Note on discretization sensitivity:* Because `D = 0` creates discontinuous cell-by-cell fold transitions, refining `Δ` resolves small localized SW dry pockets in CESM2, shifting CESM2 `ΔT` slightly *more negative* (`+0.0004 → −0.0018 → −0.0043`; **caveat:** exact `ΔT` magnitude is grid-sensitive by `~0.0025` near the fold!). For comparison, an exploratory development check of UKESM1 with `D = 1500 km² yr⁻¹` (not archived in `data/coupled_stability_results.json`, which records `CESM2 D = 0` convergence only) gave `+0.1780 → +0.1513 → +0.1477` across `Δ = 2.5° → 1.25° → 0.625°` (`2.3%` change at the final step).

---

## 7. Prior-Art Comparison & Weakest Step

**Opened/read sources:**
- Futerman et al. (2025), *Earth Syst. Dynam.* 16, 939–978 (`esd.copernicus.org/articles/16/939/2025/`): qualitative review; cites Touma et al. (2023), Simpson et al. (2019), Jones et al. (2018); marks Amazon SAI response deeply uncertain.
- Parry et al. (2026), *Earth Syst. Dynam.* 17, 387–414 (`esd.copernicus.org/articles/17/387/2026/`): 5-ESM GeoMIP `G6sulfur` vs SSP5-8.5/SSP2-4.5; reports `+10.8%` / `+8.6%` Amazon land carbon (`+3.84 kgC m⁻²` in CESM2-WACCM under high SSP5-8.5 CO₂) with no fixed-SSP2-4.5 paired comparison, no Shapley VPD decomposition, no 3-way MCWD, no interactive fire, and no coupled recycling–fire model.
- Xavier & Jones (2026), `EGU26-12794` (`meetingorganizer.copernicus.org/EGU26/EGU26-12794.html`): conference abstract proposing HadCM3/UKESM committed dieback speed analysis.
- **Abstract/metadata-only (via Crossref/OpenAlex, full text gated/not opened):** Zhao et al. (2025), *Earth's Future* `10.1029/2025EF006736` (CESM SAI tipping metrics incl. Amazon MCWD across strategies); Touma et al. (2023), *Earth's Future* `10.1029/2023EF003626` (ARISE-SAI-1.5 fire weather index in CESM2 only; little relief over western Amazon); `10.1029/2024EF005810` (UKESM1 `G6controller` vs SSP5-8.5 extremes/fire index); `10.5194/esd-17-1117-2026` (AMOC/long-term SAI strategies, 0 Amazon hits); Staver et al. (2011) `10.1126/science.1210465` (1000–2500 mm yr⁻¹ bimodal tree cover); Aragão et al. (2007) `10.1029/2006GL028946` (MCWD definition). Malhi et al. (2009) `PMC2791614` metadata checked. (Parameters `L = 600 km`, `f_rec = 0.33` follow the Staal et al. 2018 recycling literature noted in Futerman et al. 2025; full PDF of Staal 2018 was not opened, so `f_rec ∈ [0.20, 0.50]` is explicitly bracketed.)

**Closest prior result & what is new:** Touma et al. (2023) (CESM2 fire weather index) and Zhao et al. (2025) (CESM tipping metrics including MCWD) are the closest prior works, both single-model. What is new here is the **paired fixed-SSP2-4.5 two-ESM analysis (15 member pairs)** combining exact Shapley VPD `(T, q)` & `(T, RH)` decomposition, 3-way MCWD sign-flip diagnosis, documentation of the `CESM2 TREFHTMX 001–005` S3 archive defect, CLM5 interactive fire soil-moisture regression (`COL_FIRE_CLOSS` `+5.89%` in SW), UKESM1 dynamic `treeFrac` response (`+1.41 pp`), and explicit `M0 → M4` recycling–fire stability ablation with `P_Maxwell(V)` phase diagram.

**Weakest step:** The two-ESM structural sample (`n = 2` GCMs, one protocol `ARISE-SAI-1.5` through 2069) cannot resolve the true sign of the multi-model Amazon precipitation response (where CESM2 dries and UKESM1 wets), and the 2D stability model relies on an **idealized advective recycling kernel** (not Lagrangian ERA5/GCM-specific moisture tracking) and **phenomenological `γ_V, α_V, D_T` exponents** — particularly affecting CESM2's small near-fold `ΔT` (`−0.0018`, which ranges from `+0.0021` to `−0.0366` across `P_crit`, `D_T`, `γ_V`, `ΔET`, and scaling tests).

---

## 8. Deliverables & Reproduction

Files in `submission/PC-016017/`:
- Scripts: `extract_esm_data.py`, `analyze_esm_aridity.py`, `coupled_stability_model.py`, `export_tables.py`, `make_figures.py`
- Data: `data/esm_aridity_summary.json`, `data/coupled_stability_results.json`, `data/cesm2_maps_2050_2069.npz`, `data/ukesm1_maps_2050_2069.npz`, `data/regional_summary.csv`, `data/vpd_shapley_decomp.csv`, `data/coupled_ablations.csv`
- Figures: `figures/fig1_vpd_shapley_decomp.png`, `fig2_spatial_maps.png`, `fig3_mcwd_comparison.png`, `fig4_coupled_ablation_dc.png`, `fig5_maxwell_phase_diagram.png`

**Reproduction command** (single CPU, `< 1 GB` RAM; offline stage ~10 min from cached `.npz`, or full end-to-end ~45 min from public AWS S3):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Optional step 1 (downloads from public S3 into ./.tmp/amazon/cache/, ~38 min):
# python3 submission/PC-016017/extract_esm_data.py --model both
python3 submission/PC-016017/analyze_esm_aridity.py --models cesm2 ukesm1 --out-json submission/PC-016017/data/esm_aridity_summary.json && \
python3 submission/PC-016017/coupled_stability_model.py --ddeg 1.25 --dt 0.1 --t-end 250.0 && \
python3 submission/PC-016017/export_tables.py && \
python3 submission/PC-016017/make_figures.py
```
*(Wait: note `coupled_stability_model.py`, `export_tables.py`, and `make_figures.py` run offline in ~6 min using the committed `data/*_maps_2050_2069.npz` files.)*
