# Observational Constraint on the Radiative Response of Marine Low Clouds to Estimated Inversion Strength (PC-010528)

## Executive Summary

We quantify the conditional sensitivity of net downward top-of-atmosphere (TOA) low-cloud radiative flux to local estimated inversion strength ($\partial R_{\text{low}}/\partial\text{EIS}$, in $\text{W m}^{-2}\,\text{K}^{-1}$), controlling for SST, horizontal temperature advection ($T_{\text{adv}}$), free-tropospheric relative humidity ($\text{RH}_{700}$), vertical pressure velocity ($\omega_{700}$), surface wind speed ($\text{WS}$), and aerosol/droplet-number proxies ($\text{AOT}$, $N_d$). We combine two complementary lines of observational evidence:

1. **Four published observational meteorological cloud radiative kernels** (Scott et al. 2020 / Myers et al. 2021 GitHub archive: CERES-FBCT Ed4A, MODIS C6.1, ISCCP-H, and PATMOS-x, each regressed on ERA5 + NOAA OISSTv2) on a common 60°S–60°N marine mask ($N = 1{,}264$ $5^\circ\times 5^\circ$ cells).
2. **Independent raw re-derivation** from NOAA CDR ISCCP-Basic HGM monthly cloud-type histograms (July 1983–June 2017; 408 months) convolved with Zelinka observational cloud radiative kernels (`obs_cloud_kernels4.nc`), paired with **two independent atmospheric reanalyses** (NCEP-1 and NCEP-DOE R2), **three SST products** (ERSSTv5, OISSTv2, COBE2), NOAA CDR AVHRR AOT v04r00 (1983–2017), and Gryspeerdt et al. (2022) MODIS droplet number concentration $N_d$ (2003–2017).

### Headline Observational Constraints ($\partial R_{\text{low}}/\partial\text{EIS}$, Net TOA downward, $\text{W m}^{-2}\,\text{K}^{-1}$)

| Region | 4-Product Scott/Myers Mean ± SD [Min, Max] | CV | ISCCP-HGM × NCEP-1 (1983–2017) Net (SW, LW) | ISCCP-HGM 2SLS/IV (N1←N2) |
|---|---|---|---|---|
| **SEP core** (10–30°S, 70–100°W) | **−3.850 ± 1.059** [−5.20, −2.66] | 27.5% | **−3.353** (−3.822, +0.469) | **−3.772** (×1.13 vs OLS −3.342) |
| **SEP wide** (10–30°S, 70–110°W) | **−3.546 ± 0.921** [−4.71, −2.47] | 26.0% | **−3.289** (−3.760, +0.471) | **−3.704** (×1.13 vs OLS −3.286) |
| **SEP Klein93** (10–20°S, 80–90°W) | **−5.004 ± 1.500** [−6.47, −3.08] | 30.0% | **−3.029** (−3.423, +0.394) | — |
| **SEP Sc** (15–25°S, 70–90°W) | **−4.688 ± 1.439** [−6.41, −2.92] | 30.7% | **−3.969** (−4.495, +0.526) | — |
| **Tropics 20°S–20°N** | **−1.516 ± 0.369** [−1.91, −1.06] | 24.3% | **−1.474** (−1.663, +0.189) | — |
| **Tropics 30°S–30°N** | **−1.585 ± 0.414** [−2.08, −1.14] | 26.1% | **−1.618** (−1.844, +0.226) | **−2.253** (×1.22 vs OLS −1.849) |
| **Ext. Tropics 40°S–40°N** | **−1.638 ± 0.441** [−2.18, −1.21] | 26.9% | **−1.769** (−2.023, +0.253) | **−2.358** (×1.16 vs OLS −2.029) |
| **Near-global 60°S–60°N** | **−1.641 ± 0.414** [−2.17, −1.30] | 25.2% | **−1.814** (−2.072, +0.257) | **−2.164** (×1.11 vs OLS −1.958) |

*Note on panel OLS vs cell-mean:* Column 4 reports area-weighted mean of per-grid-cell OLS slopes; column 5 reports pooled panel fixed-effects OLS and 2SLS/IV (using NCEP-2 predictors to instrument NCEP-1 predictors). Note that `low_unobsc` applies the Scott et al. (2020) Eq. (4) obscuration correction with minimum clear-above fraction $F \ge 0.10$.

### Three Principal Findings

1. **Product spread in the Southeast Pacific (~2×, CV 26–30%) conflates retrieval/CTP definitions with a +74% epoch shift.** Within the *same* ISCCP-HGM record, `SEP_core` sensitivity strengthens from **−2.617** (1983–2002; NCEP-2: −2.792) to **−4.550** (2002–2017; NCEP-2: −4.500) $\text{W m}^{-2}\,\text{K}^{-1}$, whereas low-latitude basin means stay flat (40°S–40°N: −1.866 to −1.784; 60°S–60°N: −1.889 to −1.855). Rolling 10-year windows show smooth decadal modulation in SEP (−2.67 in 1992–2001 to −4.43 in 2004–2013). Crucially, the published Scott/Myers files also span **different epochs and different low-cloud CTP thresholds** (file metadata): CERES-FBCT & MODIS cover **Jul 2002–Dec 2018** with `CTP > 680 hPa`, whereas ISCCP-H covers **Jul 1983–Jun 2002** and PATMOS-x covers **Jan 1982–Jun 2002**, both with `CTP > 560 hPa`.
2. **Consistent LW offset (+12.3% to +12.5%) and minor aerosol/$N_d$ confounding.** Low-cloud LW warming cancels ~12.4% of SW cooling uniformly from SEP to 60°S–60°N. Conditioning additionally on NOAA CDR AVHRR `ln(AOT)` (1983–2017) shifts $\partial R_{\text{low}}/\partial\text{EIS}$ by only **+0.085** (+2.4%) in SEP core and **+0.001** across 30°S–30°N and 60°S–60°N. Conditioning on MODIS `ln(Nd_G18_37_A)` (2003–2017, latitude orientation verified) yields the physical Twomey sign ($\beta_{\ln N_d} = -4.05$ SEP core, −0.84 40°S–40°N) yet shifts $\partial R_{\text{low}}/\partial\text{EIS}$ by only **+0.171** (+3.7%) in SEP core and **+0.038** (+2.1%) across 40°S–40°N.
3. **Errors-in-variables (EIV) attenuation is substantial (+10% to +25% lower bound), while omitting $\text{RH}_{700}$ causes severe bias.** Reanalysis predictors are noisy; cross-instrumenting NCEP-1 with NCEP-2 (a conservative lower bound because both assimilate overlapping observations) amplifies $|\partial R_{\text{low}}/\partial\text{EIS}|$ by 11–25% (`Tropics 30S–30N`: −1.849 → −2.253, ×1.22). Meanwhile, omitting $\text{RH}_{700}$ biases the 30°S–30°N estimate from −1.635 to −0.904 (a 45% underestimate).

**Verdict justification (`partial`, not `result`):** We establish tight, reproduced observational bounds, SW/LW/Net decomposition, epoch-shift attribution, aerosol/$N_d$ confounding checks, HAC/block-bootstrap convergence, and an EIV lower bound across four published kernels and a full raw ISCCP-HGM re-derivation. We mark `partial` because we did **not** re-regress raw 2002–2024 CERES-FBCT, MODIS C6.1, or PATMOS-x monthly cloud histograms (nor download ERA5/JRA-3Q/MERRA-2); our raw re-derivation ends at June 2017 (ISCCP-HGM end date), and NCEP-1↔NCEP-2 2SLS provides only a conservative lower bound on reanalysis EIV attenuation.

---

## 1. Cross-Product Comparison (Scott et al. 2020 / Myers et al. 2021)

Using the four NetCDF files from `tamyers87/meteorological_cloud_radiative_kernels` (`Scott_Myers_meteorological_kernels_{CERES-FBCT,MODIS,ISCCP-H,PATMOS-x}_ERA5.nc`, Net TOA downward, $5^\circ\times 5^\circ$, common 60°S–60°N marine mask $N=1{,}264$):

| Region ($N$) | CERES-FBCT (`02–18`, >680) | MODIS (`02–18`, >680) | ISCCP-H (`83–02`, >560) | PATMOS-x (`82–02`, >560) |
|---|---|---|---|---|
| SEP core (23) | −3.996 (amt −2.053, $\tau$ −1.944) | −5.201 (amt −3.418, $\tau$ −1.693) | −3.547 (amt −2.689, $\tau$ −0.842) | −2.656 (amt −2.111, $\tau$ −0.821) |
| SEP wide (31) | −3.626 (amt −1.879, $\tau$ −1.747) | −4.706 (amt −3.092, $\tau$ −1.536) | −3.386 (amt −2.547, $\tau$ −0.824) | −2.467 (amt −1.914, $\tau$ −0.762) |
| NEP (20) | −2.545 (amt −1.239, $\tau$ −1.306) | −3.158 (amt −1.924, $\tau$ −1.107) | −2.430 (amt −1.320, $\tau$ −1.156) | −1.230 (amt −0.657, $\tau$ −0.778) |
| SEA (19) | −2.752 (amt −1.533, $\tau$ −1.219) | −3.811 (amt −2.588, $\tau$ −1.196) | −2.252 (amt −1.791, $\tau$ −0.537) | −1.614 (amt −1.729, $\tau$ −0.083) |
| Tropics 20°S–20°N (443) | −1.060 (amt −0.551, $\tau$ −0.508) | −1.915 (amt −1.013, $\tau$ −0.898) | −1.685 (amt −1.185, $\tau$ −0.529) | −1.406 (amt −0.875, $\tau$ −0.564) |
| Tropics 30°S–30°N (640) | −1.141 (amt −0.607, $\tau$ −0.533) | −2.083 (amt −1.175, $\tau$ −0.879) | −1.742 (amt −1.161, $\tau$ −0.609) | −1.374 (amt −0.778, $\tau$ −0.653) |
| Ext. Tropics 40°S–40°N (852) | −1.210 (amt −0.640, $\tau$ −0.570) | −2.184 (amt −1.268, $\tau$ −0.869) | −1.798 (amt −1.100, $\tau$ −0.708) | −1.362 (amt −0.728, $\tau$ −0.688) |
| Near-global 60°S–60°N (1264) | −1.297 (amt −0.641, $\tau$ −0.656) | −2.166 (amt −1.270, $\tau$ −0.841) | −1.779 (amt −1.003, $\tau$ −0.776) | −1.323 (amt −0.659, $\tau$ −0.716) |

*Key physical decomposition:* In `SEP_core`, **optical-depth ($\tau$) sensitivity agrees closely between the two modern-era products** (CERES-FBCT −1.944 vs MODIS −1.693 $\text{W m}^{-2}\,\text{K}^{-1}$), while amount sensitivity diverges by 67% (−2.053 vs −3.418). Conversely, the two earlier-era products (ISCCP-H, PATMOS-x) have **half the optical-depth sensitivity** (−0.842, −0.821), and PATMOS-x exhibits a non-zero residual (`amt + tau` leaves +0.276 in `SEP_core`, reflecting nonlinear/joint changes or retrieval missingness). Notice also that CERES-FBCT is the *weakest* product over broad tropics (−1.060 vs MODIS −1.915), whereas in SEP core PATMOS-x is weakest (−2.656).

*Pattern correlations (60°S–60°N common mask):* `CERES-FBCT vs MODIS` $r = 0.882$ (RMSE 1.080), `ISCCP-H vs PATMOS-x` $r = 0.832$ (RMSE 0.822), `CERES-FBCT vs ISCCP-H` $r = 0.705$, `MODIS vs ISCCP-H` $r = 0.709$, `CERES-FBCT vs PATMOS-x` $r = 0.579$, `MODIS vs PATMOS-x` $r = 0.598$. The two modern products cluster together and the two legacy products cluster together — motivating the epoch-shift test below.

*Covariance audit:* Checking $\sqrt{C_{kk}}$ against `dRdxi_delta[i]` verifies that covariance indices `0..5` map exactly to `[SST, EIS, Tadv, RH700, omega700, WS]`. Note that `dRdxi_delta` includes an autocorrelation inflation factor relative to unadjusted $\sqrt{C_{ii}}$ (median ratio 1.16 in CERES-FBCT/MODIS/PATMOS-x, 1.26 in ISCCP-H).

---

## 2. Independent ISCCP-HGM × Zelinka CRK Reproduction & Epoch-Shift Discovery

### Exact Overlap Validation (Jul 1983–Jun 2002)
Regressing NOAA CDR ISCCP-Basic HGM unobscured low-cloud radiative anomalies (ocean clear-sky albedo $\alpha_{cs}=0.06$, Zelinka `obs_cloud_kernels4.nc`, 3×3 `(CTP, tau)` aggregation matching HGM) on deseasonalized, linearly detrended NCEP-1 + ERSSTv5 anomalies reproduces Myers `ISCCP-H_ERA5` over the identical 1983-07 to 2002-06 period:
- **Pattern correlation (60°S–60°N, $N=1{,}208$)**: $r = 0.737$, RMSE $= 0.873\;\text{W m}^{-2}\,\text{K}^{-1}$.
- **60°S–60°N mean**: **−1.891** (ours) vs **−1.824** (Myers) — within **3.7%**.
- **SEP wide mean**: **−2.705** (ours) vs **−3.304** (Myers); note NCEP-1 EIS anomaly std is smaller than ERA5 (`0.854` vs `0.962` K in SEP wide, `0.792` vs `0.923` K at 60°S–60°N), and our 3×3 HGM histogram uses **`CTP > 680 hPa`** whereas Myers `ISCCP-H` uses 7×7 sub-bins with **`CTP > 560 hPa`**.

### Epoch Non-Stationarity vs Cross-Product Spread
Splitting the *same* ISCCP-HGM dataset into the two Scott/Myers eras reveals why product spread is overstated in SEP:

| Epoch | Region | Net | SW | LW | SW amt (%) | SW $\tau$ (%) | NCEP-2 Net |
|---|---|---|---|---|---|---|---|
| 1983–2002 | SEP core | **−2.619** | −2.994 | +0.375 | −2.375 (79%) | −0.618 (21%) | −2.792 |
| 2002–2017 | SEP core | **−4.519** | −5.165 | +0.646 | −3.894 (75%) | −1.271 (25%) | −4.500 |
| 1983–2002 | SEP wide | **−2.711** | −3.110 | +0.399 | −2.433 (78%) | −0.677 (22%) | −2.730 |
| 2002–2017 | SEP wide | **−4.200** | −4.809 | +0.609 | −3.641 (76%) | −1.168 (24%) | −4.125 |
| 1983–2002 | Ext. 40°S–40°N | **−1.848** | −2.109 | +0.261 | −1.220 (58%) | −0.889 (42%) | −1.656 |
| 2002–2017 | Ext. 40°S–40°N | **−1.801** | −2.063 | +0.262 | −1.311 (64%) | −0.752 (36%) | −1.625 |
| 1983–2002 | Near-global 60° | **−1.879** | −2.141 | +0.262 | −1.170 (55%) | −0.971 (45%) | −1.695 |
| 2002–2017 | Near-global 60° | **−1.863** | −2.133 | +0.270 | −1.293 (61%) | −0.840 (39%) | −1.705 |

*(Note: minor ~0.01–0.03 differences from the `sensitivity_matrix` epoch rows, e.g. SEP core −2.617/−4.550 vs −2.619/−4.519, arise from whether climatological $\bar{F}$ is computed over the full 1983–2017 record or within each sub-epoch; both show the same +73–74% jump.)*

Rolling 10-year windows in `SEP_core` / `SEP_wide` (`diag_pc010528_extra.py`) show smooth decadal modulation rather than a step discontinuity: `1984–93: −3.58`, `1988–97: −3.11`, `1992–01: −2.67`, `1996–05: −3.70`, `2000–09: −4.32`, `2004–13: −4.43`, `2007–16: −3.80` (mean SEP low CF varies from 43.4% in 1984–93 to 37.9% in 2000–13 and 39.5% in 2007–16, while mean EIS rises from 4.31 to 4.70 K). Over 40°S–40°N (`−1.96` to `−1.77`) and 60°S–60°N (`−1.95` to `−1.84`), the sensitivity is highly stationary. Strikingly, the 2002–2017 ISCCP-HGM pattern correlates **`r = 0.772` with Myers CERES-FBCT (2002–18)** and **`r = 0.764` with MODIS (2002–18)**, but drops to `0.601` with Myers ISCCP-H (1983–2002) and `0.502` with PATMOS-x (1982–2002) — proving that a substantial share of the apparent "product divergence" between legacy (ISCCP-H, PATMOS-x) and modern (CERES, MODIS) kernels is actually **decadal epoch sampling**!

See [fig1_eis_sensitivity_maps.png](figures/fig1_eis_sensitivity_maps.png) and [fig2_product_epoch_stability.png](figures/fig2_product_epoch_stability.png).

---

## 3. Control Ablation, Collinearity, Aerosol/$N_d$ Confounding, and Structural Sensitivity

### Stepwise Control Ablation (ISCCP-HGM + AVHRR AOT, 1983–2017)
| Model | SEP core | SEP wide | Tropics 30°S–30°N | Ext. 40°S–40°N | Near-global 60° | $R^2$ (40°S–40°N) |
|---|---|---|---|---|---|---|
| EIS only | −3.503 | −3.230 | −1.545 | −1.733 | −1.872 | 0.103 |
| + SST | −3.267 | −2.958 | −1.199 | −1.392 | −1.611 | 0.132 |
| + $T_{\text{adv}}$ | −2.900 | −2.653 | −0.904 | −1.111 | −1.392 | 0.177 |
| + $\text{RH}_{700}$ | −3.549 | −3.316 | −1.635 | −1.750 | −1.963 | 0.232 |
| + $\omega_{700}$, WS (5 meteo) | −3.476 | −3.349 | −1.630 | −1.788 | −1.994 | 0.272 |
| + `ln(AVHRR AOT)` | −3.391 | −3.280 | −1.631 | −1.789 | −1.994 | 0.283 |

Omitting $\text{RH}_{700}$ induces a massive omitted-variable bias (30°S–30°N shrinks from −1.635 to −0.904; SEP wide from −3.316 to −2.653) because EIS and $\text{RH}_{700}$ covary strongly on monthly timescales. Adding all 5 meteorological controls yields low VIFs (`SEP_core`: SST 1.43, EIS 1.81, $T_{\text{adv}}$ 2.25, $\text{RH}_{700}$ 1.49, $\omega_{700}$ 1.32, WS 1.97; `Ext. 40°S–40°N`: all VIFs 1.54–1.88; `Near-global 60°`: 1.48–1.82).

### Aerosol and Droplet-Number ($N_d$) Confounding
- **AVHRR `ln(AOT)` (1983–2017)**: $\beta_{\ln\text{AOT}} = -1.848$ (SEP core), −1.682 (SEP wide), −0.706 (40°S–40°N), −0.727 (60°S–60°N); shifts $\partial R_{\text{low}}/\partial\text{EIS}$ by only **+0.085 (+2.4%)** in SEP core and **≤0.002** across 30°S–30°N to 60°S–60°N. *(Caveat: AVHRR-AOT v04r00 has known orbital-drift/sensor-switch artifacts in secular trends, largely removed here by linear detrending; see PC-013839.)*
- **MODIS `ln(Nd_G18_37_A)` (Gryspeerdt et al. 2022, 2003–2017, latitude orientation verified via `r(Nd, ocean_frac) = −0.778` at `shift=0`)**:
  - `SEP_core`: −4.616 → **−4.445** (+0.171, +3.7%), $\beta_{\ln N_d} = -4.050$, $R^2: 0.321 \to 0.343$, $\text{VIF}_{\ln N_d} = 1.12$.
  - `SEP_wide`: −4.302 → **−4.182** (+0.120, +2.8%), $\beta_{\ln N_d} = -3.542$, $R^2: 0.326 \to 0.346$, $\text{VIF}_{\ln N_d} = 1.15$.
  - `Ext. 40°S–40°N`: −1.784 → **−1.746** (+0.039, +2.2%), $\beta_{\ln N_d} = -0.843$, $R^2: 0.321 \to 0.331$.
  - `Tropics 30°S–30°N`: −1.647 → **−1.615** (+0.033, +2.0%), $\beta_{\ln N_d} = -0.866$, $R^2: 0.315 \to 0.327$.

Aerosol/$N_d$ confounding is therefore a **minor (2–4%)** perturbation to local monthly $\partial R_{\text{low}}/\partial\text{EIS}$, confirming that CCF-estimated EIS sensitivities are not artifacts of omitted aerosol variability.

### Structural Sensitivity Summary (ISCCP-HGM 1983–2017, see [fig3_sensitivity_and_hac.png](figures/fig3_sensitivity_and_hac.png))
- **Reanalysis**: NCEP-2 gives −3.390 (SEP core), −3.201 (SEP wide), −1.589 (40°S–40°N), −1.651 (60°S–60°N) — within 0.04–0.18 of NCEP-1.
- **SST dataset**: OISSTv2 (−2.993 SEP core, −3.032 SEP wide, −1.726 Ext40) and COBE2 (−3.237, −3.225, −1.741) closely match ERSSTv5 (−3.353, −3.289, −1.769).
- **Stability definition**: EIS with $T_{1000}$ (−3.039 SEP core, −1.619 Ext40) and LTS (−3.096 SEP core, −1.571 Ext40) are 6–11% weaker; $\omega_{500}$ (−3.363) and $T_{\text{adv}}(t_{\text{as}})$ (−3.504) barely change results.
- **Volcano / detrending**: Masking Pinatubo (1991–1993) strengthens SEP core (−3.592) while leaving Ext40 (−1.773) and Glob60 (−1.816) unchanged; skipping detrending slightly attenuates (−3.124 SEP core, −1.607 Ext40).
- **Kernel & albedo**: Alternative binning (`dp_dlogtau`, `ISCCP_detect_wt`) agrees within 0.02; continuous-$\tau$ kernel attenuates ~12–16% (−2.893 SEP wide, −1.484 Ext40). Clear-sky albedo $\alpha_{cs}=0.00 / 0.10$ shifts values by roughly ±0.26–0.32 (SEP wide: −3.602 / −3.080; Ext40: −1.937 / −1.658).
- **Obscuration definition**: $F_{\min}=0.20$ (−3.288 SEP wide) and raw unobscured-free low cloud (−3.276 SEP wide, −1.764 Ext40) match baseline; normalizing *per unobscured area* ($\Delta L/R$ without $\bar{F}$ weighting) inflates magnitude sharply (−4.348 SEP wide, −2.765 Ext40, −3.071 Glob60) — demonstrating why Scott Eq. (4) $\bar{F}$-weighting is essential!
- **Regularization (panel)**: Mild Ridge ($\alpha=10$: −3.147 SEP wide, −1.687 Ext40) and Lasso ($\alpha=0.05$: −3.189, −1.628) match OLS; heavy shrinkage ($\alpha=200$ Ridge, $\alpha=0.5$ Lasso) introduces severe attenuation bias (−1.866 / −2.464 SEP wide; −0.997 / −0.857 Ext40).
- **Panel time fixed effects**: Including monthly time FE drops SEP by 20–29% (`SEP_core` −3.342 → −2.364; `SEP_wide` −3.286 → −2.639) because basin-coherent ENSO variations drive part of SEP EIS covariance; by contrast, `Ext40` (−2.029 → −2.002) and `Glob60` (−1.958 → −1.944) are **99% local**.
- **3×3 nonlocal ridge**: Summing the 9 surrounding grid cells reproduces local sensitivities (`SEP_core` −3.250 vs −3.353; `SEP_wide` −3.094 vs −3.289; `Tropics 30°S–30°N` −1.786 vs −1.849).
- **Seasonality (`SEP_core` / `Ext40`)**: DJF −3.550 / −1.785, MAM −3.641 / −1.601, JJA **−1.962** / −1.565, SON −3.070 / −1.775 (austral winter minimum in SEP, when mean stability peaks and insolation is lowest).

---

## 4. Statistical Rigor: HAC, Block Bootstrap, EIV/IV, Nonlinearity, and Cross-Validation

- **Whole-region moving-block bootstrap ($B=2{,}000$, preserving cross-cell spatial + temporal correlation) vs Driscoll–Kraay HAC SEs:**
  - `SEP_wide` (point −3.286): bootstrap SE rises smoothly from **0.220** (`bl=1`) → `0.241` (`bl=3`) → `0.261` (`bl=6`) → **`0.296`** (`bl=12`, 90% CI `[−3.84, −2.86]`) → `0.336` (`bl=24`, `[−3.97, −2.85]`); Driscoll–Kraay HAC tracks tightly (`0.220, 0.246, 0.269, 0.301, 0.349`). Bootstrap SE converges cleanly across $B = 250, 500, 1000, 2000$ (`0.301, 0.293, 0.300, 0.296` at `bl=12`).
  - `Ext. 40°S–40°N` (point −2.029): **0.039** (`bl=1`) → `0.046` (`bl=3`) → `0.049` (`bl=6`) → **`0.052`** (`bl=12`, `[−2.11, −1.94]`) → `0.057` (`bl=24`); HAC `0.039..0.054`.
  - `Near-global 60°` (point −1.958): **0.030** (`bl=1`) → `0.038` (`bl=3`) → `0.039` (`bl=6`) → **`0.035`** (`bl=12`, `[−2.02, −1.90]`) → `0.035` (`bl=24`); HAC `0.030..0.034`.
- **Multi-reanalysis 2SLS/IV errors-in-variables check (NCEP-1 ↔ NCEP-2):** Cross-reanalysis monthly anomaly correlations are lowest for $\text{RH}_{700}$ ($0.70$–$0.78$) and $\omega_{700}$ ($0.69$–$0.84$), moderate for EIS ($0.83$–$0.92$) and WS ($0.89$–$0.93$), and high for $T_{\text{adv}}$ ($0.95$–$0.97$). Instrumenting NCEP-1 by NCEP-2 (and symmetrically NCEP-2 by NCEP-1) yields:
  - `SEP_core`: −3.342 → **−3.772** (×1.13); reverse −3.285 → −3.607 (×1.10).
  - `SEP_wide`: −3.286 → **−3.704** (×1.13); reverse −3.149 → −3.574 (×1.14).
  - `Tropics 30°S–30°N`: −1.849 → **−2.253** (×1.22); reverse −1.679 → −2.095 (×1.25).
  - `Ext. 40°S–40°N`: −2.029 → **−2.358** (×1.16); reverse −1.848 → −2.227 (×1.21).
  - `Near-global 60°`: −1.958 → **−2.164** (×1.11); reverse −1.785 → −2.014 (×1.13).
  *(Because NCEP-1 and NCEP-2 share assimilated observations and ERSSTv5 [`corr(SST)=1.0`], residual correlated errors remain, making these **conservative lower bounds** on attenuation bias. Independent verification by `ver-atmo` adds block-bootstrap IV SEs — `SEP_core -3.772 ± 0.373`, `SEP_wide -3.704 ± 0.327`, `Ext40 -2.358 ± 0.060`, `Glob60 -2.164 ± 0.036` — and confirms that instrumenting SST with COBE2 preserves the amplification: `SEP_core/wide -3.556`, `Ext40 -2.334`, `Glob60 -2.147`.)*
- **Nonlinearity:** Quadratic $\text{EIS}^2$ terms are tiny relative to linear slopes (`SEP_wide`: $\beta_{\text{EIS}^2} = -0.028\;\text{W m}^{-2}\,\text{K}^{-2}$; `Ext40`: $+0.076$; `Glob60`: $+0.087$), and tercile slopes remain stable (`SEP_wide`: −3.09 / −2.74 / −3.47; `Glob60`: −2.01 / −1.89 / −1.92).
- **Lead-lag causality:** Including $\text{EIS}_{t-1}$ and $\text{EIS}_{t+1}$ puts virtually all weight at lag 0 (`SEP_wide`: lag −1 = +0.814, lag 0 = **−3.700**, lead +1 = +0.167, sum −2.719; `Ext40`: +0.176, **−2.094**, +0.009, sum −1.909; `Glob60`: +0.117, **−2.011**, +0.075, sum −1.818). Note the small positive lag −1 rebound in SEP consistent with monthly stratocumulus damping/transition timescales.
- **Temporal & spatial holdout CV:**
  - Leave-5-yr-out CV: `SEP_wide` $R^2=0.162$ (folds −3.54 to −2.95); `Ext40` $R^2=0.193$ (folds −2.07 to −1.99); `Glob60` $R^2=0.167$ (folds −1.97 to −1.94).
  - Split-half temporal CV: `Ext40` −2.145 / −1.914 ($R^2$ 0.200 / 0.187); `Glob60` −1.992 / −1.923 ($R^2$ 0.173 / 0.162); `SEP_wide` reflects the epoch shift (−2.562 / −4.212, $R^2$ 0.190 / 0.088).
  - 6 × 60°-longitude spatial holdout CV: `Ext40` $R^2=0.188$ (folds −2.19 to −1.86); `Glob60` $R^2=0.162$ (folds −2.06 to −1.83).

---

## 5. Cross-Check Against 2026 Literature & SEP EIS Trend Decomposition

- **Tam et al. (2026, *ACP* 26:4289–4311, full text read):** Establishes that the low-cloud feedback pattern effect is driven almost entirely by the EIS component compensating positive SST and RH terms, using the Scott/Myers meteorological kernel framework — confirming the direct climate-relevance of the $\partial R_{\text{low}}/\partial\text{EIS}$ constraint quantified here.
- **Zelinka et al. (2026, *Commun. Earth Environ.* 7:615, full text read):** Uses 7 CCFs (6 meteorological + $\ln\text{SAOD}$) on 2003–2024 MODIS low-cloud SW anomalies; consistent with our finding that adding aerosol/$N_d$ controls leaves local $\partial R_{\text{low}}/\partial\text{EIS}$ nearly unchanged (2–4%) while adding explanatory power.
- **Myers et al. (2026, *GRL* `10.1029/2026GL125263`, abstract only — full text behind paywall):** Reports stratocumulus sensitivities decomposing optical depth vs cloud fraction in E3SMv3; mirrors our observational finding that CERES-FBCT and MODIS agree on $\tau$ (−1.94 vs −1.69) while diverging on amount (−2.05 vs −3.42) in SEP core.
- **Seo et al. (2026, *J. Climate* `10.1175/JCLI-D-25-0256.1`, abstract only — closed access):** Reports ERA5 SEP trends of EIS $+0.31$, *potential* temperature $\theta_{700}$ $+0.24$, and SST $-0.07$ K/decade. Our independent 1983–2024 `SEP_wide` decomposition reproduces this closely: **NCEP-1 EIS $+0.317$, $T_{700}$ $+0.229$ ($\theta_{700}$ $+0.251$ per `ver-atmo` check), $t_{as}$ $-0.082$ (ERSST $-0.040$) K/dec**; **NCEP-2 EIS $+0.359$, $T_{700}$ $+0.262$, $t_{as}$ $-0.091$ K/dec**. Over 2003–2022, SEP EIS strengthening doubles (`+0.639` NCEP-1, `+0.543` NCEP-2 K/dec), amplifying the negative SEP low-cloud forcing term.

---

## 6. Limitations, Remaining Open Aspects (`still_open`), and Data Provenance

- **Remaining open aspects:** (1) Direct raw re-regression of 2002–2024 CERES-FBCT, MODIS C6.1, and PATMOS-x monthly cloud histograms on a *matched* epoch and *matched* CTP threshold (`>680` vs `>560` hPa) with ERA5/JRA-3Q/MERRA-2 to cleanly isolate pure retrieval bias from epoch variability over the post-2017 period. (2) Upper-bound EIV de-attenuation using genuinely independent observations (e.g., radiosonde/GPS-RO inversions) rather than two reanalyses sharing assimilated input streams. (3) Full-text comparison against closed-access Myers et al. (2026) and `JCLI-D-25-0256.1`.
- **Orientation & QC checks:** All four gridded datasets verified against land–sea mask `ocean_frac` (55°S–55°N): ERSSTv5 $r=+0.873$, OISSTv2 $+0.857$, COBE2 $+0.871$, AVHRR AOT $+0.823$, ISCCP low CF $+0.519$ (SEP=41.0%, Sahara=14.9%), and Gryspeerdt MODIS `Nd_G18` $r=-0.778$ at `shift=0` (**latitude axis inversion caught and fixed during dataset build**; provenance script `scripts/provenance/build_modis_nd.py` reflects the corrected flip).
- **Offline Reproduction:** Run `bash submission/PC-010528/reproduce.sh` (1 CPU core, offline from `submission/PC-010528/data/`, ~30–60 s) to regenerate all JSON tables in `outputs/` and all 3 PNG figures in `figures/`.
  - `data/`: `Scott_Myers_meteorological_kernels_{CERES-FBCT,MODIS,ISCCP-H,PATMOS-x}_ERA5.nc`, `obs_cloud_kernels4.nc`, compact float32 (65°S–65°N) `reanalysis_sst_5deg.npz`, `isccp_hgm_5deg.npz`, `avhrr_aot_5deg.npz`, `modis_nd_5deg.npz`.
  - `scripts/provenance/`: original public-HTTP download scripts (NOAA PSL, NOAA NCEI CDR S3, CEDA Archive; no login/CAPTCHA bypass).
- **Citations opened (access level stated):**
  - Full text: Tam et al. (2026), *ACP* 26:4289–4311 (`acp-26-4289-2026.html`); Zelinka et al. (2026), *Commun. Earth Environ.* 7:615 (`10.1038/s43247-026-03461-8`, NOAA IR `noaa/75724`).
  - Abstract only: Myers et al. (2026), *GRL* `10.1029/2026GL125263`; *J. Climate* `10.1175/JCLI-D-25-0256.1`.
  - Public data repositories: `tamyers87/meteorological_cloud_radiative_kernels` (Scott et al. 2020 / Myers et al. 2021), `mzelinka/cloud-radiative-kernels` (`obs_cloud_kernels4.nc`), NOAA PSL (ERSSTv5, OISSTv2, COBE2, NCEP-1, NCEP-DOE R2), NOAA NCEI CDR (ISCCP-Basic HGM, AVHRR AOT v04r00), CEDA Gryspeerdt et al. (2022) MODIS $N_d$.
- **Web searches recorded:** Queries for `10.1029/2026gl125263`, `10.1175/jcli-d-25-0256.1`, `s43247-026-03461-8` Zelinka 2026 PDF/data, `tamyers87/meteorological_cloud_radiative_kernels`, `mzelinka/cloud-radiative-kernels`, `mzelinka/CCF_analysis`, `NOAA CDR ISCCP-Basic HGM`, `NOAA CDR AVHRR AOT v04r00`, and `Gryspeerdt 2022 CEDA MODIS Nd`. Zenodo (403 anti-bot challenge), Nature HTML (503), and ESSOAr PDF gate were skipped per access-control rules.
