# PC-003878: Change in global radiative feedback from historical to equilibrium sea-surface warming patterns

**Verdict:** `partial` (rigorous multi-GF, multi-SST, multi-CMIP6 linear Green's function quantification of $\Delta\lambda_{\mathrm{hist}\to\mathrm{eq}}$, variance decomposition, and 2100 time-of-emergence across SSP1-2.6/2-4.5/3-7.0/5-8.5; does not include official PCMDI AMIPII, coupled AGCM `amip-piForcing` simulations, off-diagonal nonlinearities, forcing-efficacy separation, or multi-millennial equilibration beyond 150 yr).

**Sign convention:** Net downward top-of-atmosphere (TOA) radiative flux anomaly satisfies $N = F + \lambda T$, with $\lambda < 0$ for a stable climate. The historical-to-equilibrium pattern effect is defined as
$$\Delta\lambda_{\mathrm{hist}\to\mathrm{eq}} = \lambda(p_{\mathrm{eq}}) - \lambda(p_{\mathrm{hist}}),$$
so $\Delta\lambda > 0$ means the global radiative feedback weakens (becomes less negative / more amplifying) as the SST warming pattern approaches equilibrium. Unless labeled `per K SST`, all values are expressed per kelvin of global-mean surface air temperature ($\mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$).

---

## 1. Summary of Main Results

Combining **5 symmetric GFMIP AGCM Green's functions** (`CAM5`, `CanESM5`, `ECHAM6`, `GFDL-AM4`, `HadCM3`; plus `CAM4` warming-only and `Zhou et al. 2020` `CAM5` component-resolved sensitivity checks), **3–5 observed SST reconstructions** extended through 2025 (`ERSSTv5` 1854–2025, `HadISST1` 1870–2025, `COBE-SST2` 1850–2025; plus `COBE-SST1` 1891–2022, a `HadISST1+OISSTv2` merged record 1870–2022, and `Kaplan` $5^\circ$ 1856–2022), and **14 CMIP6 DECK + ScenarioMIP models** (`piControl` 300 yr, `abrupt-4xCO2` 150 yr, `historical` 1850–2014, `SSP1-2.6`, `SSP2-4.5`, `SSP3-7.0`, `SSP5-8.5` 2015–2100; 4,200 model-years of `piControl` total):

1. **Historical-to-equilibrium $\Delta\lambda_{\mathrm{hist}\to\mathrm{eq}}$ is small over the full century, large in 1980–2014, and already ~41% weaker by 1980–2025** (primary OLS regression estimator, $\pm 60^\circ$ open ocean, 5 GFs $\times$ 3 core SSTs $\times$ 14 CMIP6 `abrupt-4xCO2` yrs 101–150 patterns, $n=210$ combinations; mean $\pm 1\sigma$ [5th–95th percentile]):
   - **1871–1980:** $-0.019 \pm 0.220$ $[-0.36, +0.34]\ \mathrm{W\,m^{-2}\,K^{-1}}$ (near zero, consistent with Andrews et al. 2022).
   - **1871–2010:** $+0.118 \pm 0.168$ $[-0.11, +0.43]\ \mathrm{W\,m^{-2}\,K^{-1}}$ ($\pm 90^\circ$: $+0.141$ to $+0.166$).
   - **1871–2017:** $+0.155 \pm 0.175$ $[-0.09, +0.47]\ \mathrm{W\,m^{-2}\,K^{-1}}$ (ECHAM6 alone: $+0.013$ to $+0.061$, at the low end of Modak & Mauritsen 2023's $-0.01\pm 0.09$ to $+0.42\pm 0.10$).
   - **1871–2025:** $+0.212 \pm 0.189$ $[-0.04, +0.57]\ \mathrm{W\,m^{-2}\,K^{-1}}$ (`1891–2022`, 5 SSTs: $+0.212 \pm 0.181$; 10 pure single-variant models: $+0.243$).
   - **1980–2014:** $+1.004 \pm 0.661$ $[+0.34, +2.41]\ \mathrm{W\,m^{-2}\,K^{-1}}$ (linear-trend ratio: $+1.326 \pm 0.834$). This is ~6$\times$ larger than CMIP6's own simulated 1980–2014 shift ($+0.168\ \mathrm{W\,m^{-2}\,K^{-1}}$), echoing Armour et al. (2024).
   - **1980–2025:** $+0.594 \pm 0.392$ $[+0.13, +1.36]\ \mathrm{W\,m^{-2}\,K^{-1}}$ (linear-trend ratio: $+0.759 \pm 0.460$), a **41% reduction** in just 11 years driven in `Zhou2020` (TS-kernel GMST-normalized, `ERSSTv5`) by `SWCLD` ($+0.60 \to +0.34$) and `LR` ($+0.57 \to +0.20$), partially offset by `WV` ($-0.34 \to -0.09$). This independently corroborates the post-1990s weakening reported by Van Loon et al. (2026) using linear physics rather than a CNN.

2. **Variance decomposition (3-way ANOVA, excluding internal variability):**
   - Over the century (`1871–2010/2017/2025`, OLS reg.), **GF inter-model spread (`43.2%–56.6%`) and equilibrium SST pattern (`28.1%–34.5%`) dominate** (interactions `14.4%–21.6%`), while **observed SST dataset choice contributes only `0.6%–0.9%`** across `ERSSTv5`, `HadISST1`, and `COBE-SST2` (`2.0%` across 5 datasets in `1891–2022`; `4.0%–13.0%` for the trend-ratio estimator). Note that official PCMDI AMIPII (which produces the largest estimate in Modak & Mauritsen 2023) is not included.
   - Over recent decades (`1980–2014` and `1980–2025`), **GF inter-model spread dominates completely (`87.6%–90.3%`, a 5.4$\times$ span from `ECHAM6` $+0.398$ to `CAM5` $+2.146$ in 1980–2014)**, consistent with Tam et al. (2026)'s finding that low-cloud environmental sensitivity dominates model spread.
   - Internal variability $\sigma_{\mathrm{int}}$ (from 4,200 model-yr `piControl` injected onto the forced signal) is `0.140` (`1871–2010`, 28 blocks), `0.110` (`1871–2017`, 28 blocks), `0.090` (`1871–2025`, 14 blocks), `0.202` (`1980–2014`, 112 blocks), and `0.125` (`1980–2025`, 84 blocks) $\mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$ (mean across GFs).

3. **Emergence by 2100 depends sharply on baseline, forcing scenario, and whether historical-baseline noise and the pre-existing model–observation offset are accounted for:**
   - **Pure 21st-century future drift inside CMIP6 models is small:** $\bar{\lambda}_{\mathrm{GF}}(2085) - \bar{\lambda}_{\mathrm{GF}}(2015)$ (center years of `2070–2099` minus `2000–2029`) is only `+0.068` (`SSP1-2.6`), `+0.150` (`SSP2-4.5`), `-0.012` (`SSP3-7.0`), and `+0.095` (`SSP5-8.5`) $\mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$. Thus **~83–101%** of the `obs_1980_2014` $\Delta\lambda_{2085}$ gap (and **~71–102%** of `obs_1980_2025`) reflects the **pre-existing model-vs-observation offset** (`mod_eq - obs_1980 = +1.002` vs `mod_eq - mod_1980 = +0.168`, difference `+0.834`; `obs_1980_2025` offset `+0.424`), NOT ongoing 21st-century pattern drift, and rising `SSP5-8.5` SNR largely reflects shrinking future regression noise $\sigma_{\mathrm{int,fut}}$.
   - **Relative to the century-scale `1871–2014` baseline (rolling $W=30$ yr OLS at 2070–2099, center yr 2085):** **NO** under single-trajectory monitoring once baseline noise $\sigma_h = 0.122$ (`L=144 yr`; `0.140` at `L=140 yr`) is propagated in quadrature with $\sigma_{\mathrm{int,fut}}$. Future-only SNR is `+0.43` (`SSP1-2.6`, `15.7%` $\ge 2\sigma$), `+0.78` (`SSP2-4.5`, `21.4%`), `+1.11` (`SSP3-7.0`, `32.9%`), and `+1.68` (`SSP5-8.5`, `40.0%`), dropping in quadrature to `SNR_quad = +0.41` (`15.7%`), `+0.72` (`18.6%`), `+0.75` (`15.7%`), and `+0.95` (`15.7%`). In flux space (corrected $\Delta\lambda \times \Delta T_{\mathrm{GMST}}$), $\Delta N_{\mathrm{pat},2085}$ is `+0.46` (`SSP1-2.6`), `+0.75` (`SSP2-4.5`), `+0.57` (`SSP3-7.0`), and `+0.72` (`SSP5-8.5`) $\mathrm{W\,m^{-2}}$, never crossing $2\sigma_{\mathrm{obs}} = 1.00\ \mathrm{W\,m^{-2}}$ (at tighter $\sigma_{\mathrm{obs}} = 0.35\ \mathrm{W\,m^{-2}}$: `SSP2-4.5` crosses in `2081`, `SSP5-8.5` in `2083`). Under longer windows ($W\ge 40$ yr), `SSP5-8.5` crosses future-only SNR = 2.0 (`2.02` at 40 yr, `2.89` at 60 yr), while `SSP2-4.5` stays `< 2.0` (`1.66` at 60 yr).
   - **Relative to the strongly stabilized `1980–2014` observed baseline ($\sigma_h = 0.202$):** **YES** (driven mainly by relaxation of the pre-existing `+0.834` offset) under `SSP2-4.5` (`SNR_f = +3.78`, `SNR_quad = +3.09`, `88.6%` / `84.3%` quad $\ge 2\sigma$, $\Delta N_{\mathrm{pat},2085} = +3.39\ \mathrm{W\,m^{-2}}$, flux ToE@0.50 `2015`), `SSP3-7.0` (`+8.80` / `+4.26`, `100.0%` / `94.3%`, `+4.02`, `2015`), and `SSP5-8.5` (`+12.06` / `+4.58`, `100.0%` / `98.6%`, `+4.79`, `2015`), and marginal in `SSP1-2.6` (`+2.24` / `+2.06`, `52.9%` / `50.0%`, `+2.35`, `2015`).
   - **Remaining post-2025 weakening (relative to `obs_1980_2025`, $\sigma_h = 0.125$):** **Marginal in `SSP1-2.6`** (`SNR_f = +1.37`, `SNR_quad = +1.33`, `37.1%` / `35.7%`, $\Delta N = +1.45\ \mathrm{W\,m^{-2}}$, flux ToE@0.50 `2039`), **moderate in `SSP2-4.5`** (`+2.35` / `+2.15`, `61.4%` / `60.0%`, `+2.13`, `2041`), and **robust in `SSP3-7.0` / `SSP5-8.5`** (`+5.13` / `+3.42`, `91.4%` / `80.0%`, `+2.38`, `2036`; and `+7.10` / `+3.92`, `95.7%` / `84.3%`, `+2.84`, `2034`).

---

## 2. Data, Methods, and Validation

### 2.1 Datasets (all open access)
- **Green's functions (`data/gf_native.npz`, 0.88 MB):**
  - Five symmetric ($\pm\Delta T$) AGCM spatial feedbacks from `GFMIP/preliminary_spatial_feedbacks` (protocol: Bloch-Johnson et al. 2024; GitHub README opened): `CAM5` ($\pm 2$ K), `CanESM5` ($\pm 4$ K), `ECHAM6` ($\pm 4$ K), `GFDL-AM4` ($\pm 4$ K), `HadCM3` ($\pm 2$ K). Values are intensive ($\mathrm{W\,m^{-2}\,K_{SST}^{-1}}$ per unit globe fraction). Note that `canesm5.nc`, `echam6.nc`, and `hadcm3.nc` store descending latitudes (`+90` to `-90`) with wrapped `latitude_bnds`; all arrays are standardized S$\to$N and $[0, 360)$ with exact cell-midpoint spherical area weights summing to `1.000000000000`.
  - Sensitivity checks: `CAM4` (`+1.5/+3` K warming-only) and `Zhou et al. (2020)` `CAM5` (`mzelinka/greens-function`, 40-yr patch runs, converted from extensive to intensive by dividing by cell fraction $w_{ij}$; includes `NET`, `SWCLD`, `LWCLD`, `PL`, `LR`, `WV`, `ALB`, and surface-air-temperature kernel `TS`).
- **Observed SST reconstructions (`data/obs_sst_compact.npz`, 20.2 MB):**
  - Core complete set (covering 1871–2025 at $2.5^\circ$ conservative regrid): `NOAA ERSSTv5` (1854–2025), `HadISST1` (1870–2025, sea-ice sentinel `-1000` masked), `COBE-SST2` (1850–2025).
  - Additional sensitivity sets: `COBE-SST1` (1891–2022), `HadISST1+OISSTv2` merged (1870–2022, HadISST1 anomalies rebased to 1982–2011 `NOAA OISSTv2` climatology following the merging concept in Modak & Mauritsen 2023 Table A1, but distinct from official PCMDI AMIPII), and `Kaplan` ($5^\circ$, 1856–2022, partial coverage).
  - Grid-convergence check uses `COBE-SST2` and `HadISST1` regridded to $1.25^\circ$ (`data/obs_1p25_1980_2025.npz` + `grid_conv_exact_from_1p25.json`).
- **CMIP6 models (`data/cmip6_compact.npz`, 4.2 MB, extracted via HTTPS Zarr from Pangeo GCS `pangeo-cmip6.csv`):**
  - 14 models spanning ECS `1.91–5.61 K`: `ACCESS-CM2`, `CESM2`, `CMCC-CM2-SR5`, `CNRM-CM6-1`, `CanESM5`, `EC-Earth3`, `GFDL-ESM4`, `GISS-E2-1-G`, `INM-CM5-0`, `IPSL-CM6A-LR`, `MIROC6`, `MPI-ESM1-2-LR`, `MRI-ESM2-0`, `UKESM1-0-LL`.
  - Experiments per model: `piControl` (300 yr), `abrupt-4xCO2` (150 yr), `historical` (1850–2014), `ssp126`, `ssp245`, `ssp370`, `ssp585` (2015–2100); Amon `ts` (masked by `fx/sftlf < 1%`), `tas`, `rsdt`, `rsut`, `rlut`.
  - **Data-integrity fix caught during audit:** Pangeo's `MPI-ESM1-2-LR` `r1i1p1f1` `tas` stores for `ssp126/245/585` had non-monotonic `time` chunk serialization (`hours since 2055/2095/2035` with negative tail offsets). Those three SSPs were replaced with clean monotonic members (`ssp126`: `r2i1p1f1`, `ssp245`: `r4i1p1f1`, `ssp585`: `r10i1p1f1`, all 5 vars replaced together). Four models mix variants across experiments (`CESM2`, `EC-Earth3`, `GISS-E2-1-G` [`p1`/`p3`], `MPI-ESM1-2-LR`); all headline Part A metrics are checked against the **10 pure single-variant models** (`+0.243` vs `+0.212` for 1871–2025).
- **Forcing trajectories:** AR6 WG1 Ch7 `ERF_ssp{126,245,370,585}_1750-2500.csv` from `chrisroadmap/ar6` (used for direct CMIP6 TOA effective-feedback cross-check).

### 2.2 Estimator & Normalization Formulas
For an ocean-masked ($|\phi| \le 60^\circ$) annual-mean SST anomaly field $\Delta S_i(t)$ with fractional spherical weights $w_i$ ($W = \sum_{i\in\mathcal{M}} w_i$),
$$T_{\mathrm{SST}}(t) = \frac{1}{W}\sum_{i\in\mathcal{M}} w_i\,\Delta S_i(t), \qquad N_{\mathrm{GF}}(t) = \frac{1}{W}\sum_{i\in\mathcal{M}} w_i\,G_i\,\Delta S_i(t).$$
We compare three historical estimators:
1. **`ols_reg` (primary, `amip-piForcing` analog):** $\hat{\lambda}_{\mathrm{hist}} = \mathrm{Cov}(N_{\mathrm{GF}}, T_{\mathrm{SST}})/\mathrm{Var}(T_{\mathrm{SST}})$.
2. **`trend`:** $\hat{\lambda}_{\mathrm{hist}} = \mathrm{slope}_t(N_{\mathrm{GF}}) / \mathrm{slope}_t(T_{\mathrm{SST}})$ (removes high-frequency ENSO, but amplifies noise when secular global warming trend is weak, e.g., 1871–1980).
3. **`diff15`:** $(\bar{N}_{\mathrm{last}\ 15} - \bar{N}_{\mathrm{first}\ 30})/(\bar{T}_{\mathrm{last}\ 15} - \bar{T}_{\mathrm{first}\ 30})$.

Equilibrium SST feedback for CMIP6 model $m$ uses $\bar{S}^{\mathrm{eq}}_i$ (`abrupt-4xCO2` yrs 101–150 minus 300-yr `piControl` mean): $\lambda_{\mathrm{eq},m} = \sum w_i G_i \bar{S}^{\mathrm{eq}}_i / \sum w_i \bar{S}^{\mathrm{eq}}_i$. Conversion to $\mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$ divides by each model's `abrupt-4xCO2` (yrs 101–150) land/ocean warming ratio $r_{\mathrm{LO},m} = \Delta T_{\mathrm{GMST}}/\Delta T_{\mathrm{SST},60^\circ}$ (range `1.284–1.408`, mean `1.355`).

**Limitation check — SST vs GMST normalization in `Zhou2020`:** Because warm-pool-focused warming in 1980–2014 excites larger global-mean surface-air warming per unit ocean SST (`r_TS_hist = 1.244` vs `r_TS_eq = 1.083`, `1871–2025`: `1.088` vs `1.083`), normalizing by ocean SST alone produces an apparent Planck feedback shift of `+1.01 W m^-2 K^-1` in 1980–2014. When normalized by `Zhou2020`'s exact `TS` Green's function kernel, the Planck shift collapses to `+0.044`, isolating the true pattern effect (`+0.911` in 1980–2014, `+0.388` in 1980–2025, `+0.194` in 1871–2025).

### 2.3 Validation Against Independent Benchmarks
1. **GFMIP `CAM5` vs `Zhou et al. (2020)` `CAM5` (`NET`):** Spatial Pearson correlation $r = 0.9269$ ($|\phi|\le 60^\circ$, $2.5^\circ$). On the regridded $2.5^\circ$, $|\phi|\le 60^\circ$ mask, `Zhou2020` ocean-masked integrals yield $\sum G_{\mathrm{NET}} w_i = -1.8884$, $\sum G_{\mathrm{TS}} w_i = +1.1545$, ratio $-1.6356\ \mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$ (native global grid: $-1.6645 / +1.0812 = -1.5395$).
2. **CMIP6 `abrupt-4xCO2` Gregory feedbacks vs Zelinka et al. (2020) v2.2:** Matching `abrupt-4xCO2` member IDs where present (13/14 exact; `EC-Earth3` uses `r3i1p1f1` vs Zelinka `r8i1p1f1`), all 14 models agree within $0.0013\text{–}0.0711\ \mathrm{W\,m^{-2}\,K^{-1}}$ (`CanESM5`: `-0.659` vs `-0.652`, `CESM2`: `-0.636` vs `-0.634`, `IPSL-CM6A-LR`: `-0.769` vs `-0.762`, `UKESM1-0-LL`: `-0.672` vs `-0.673`, `MPI-ESM1-2-LR`: `-1.412` vs `-1.394`, `INM-CM5-0`: `-1.547` vs `-1.523`, `GISS-E2-1-G` matched `r1i1p1f1`: `-1.445` vs `-1.456`, diff `0.011`; largest diff `GFDL-ESM4`: `-1.352` vs `-1.423`, diff `0.071`).
3. **GF-predicted vs actual Gregory time-evolution in `abrupt-4xCO2`:** GF-mean (`yrs 101–150` minus `yrs 1–20`) divided by $r_{\mathrm{LO}}$ gives `+0.150` vs actual Gregory (`yrs 21–150` minus `yrs 1–20`) `+0.328 W m^-2 K^-1` ($r = 0.352$ across 14 models) — confirming linear SST GFs capture the right sign and ~half the magnitude of abrupt-4xCO2 feedback evolution (the remainder includes sea-ice/land, state dependence, and nonlinear cloud responses).
4. **Patch warming/cooling asymmetry & limits of diagonal quadratic extrapolation:** Symmetric GFs satisfy `from_both = 0.5*(from_warming + from_cooling)`, canceling even-order local nonlinearity. Raw `from_warming` vs `from_cooling` uniform feedbacks differ sharply in every AGCM (`(w-c)/dT_patch = -1.177` [`GFDL-AM4`] to `-5.027 W m^-2 K^-2` [`CAM5`], Table 1). Applying diagonal curvature $c_{2,i}=(G_{\mathrm{warm},i}-G_{\mathrm{cool},i})/\Delta T_p$ gives $\Delta N_{\mathrm{quad}}/\Delta T = -1.179$ (`1871–2025`), $-0.762$ (`1980–2014`), $-0.929$ (`1980–2025`), and an **unphysical $-7.635\ \mathrm{W\,m^{-2}\,K_{SST}^{-1}}$ on `CanESM5 abrupt-4xCO2`** — proving that single-patch diagonal curvature cannot be extrapolated blindly to finite warming without off-diagonal cross-terms.

**Table 1. GFMIP symmetric ($\pm\Delta T$) Green's function verification ($\mathrm{W\,m^{-2}\,K_{SST}^{-1}}$, $2.5^\circ$ grid).**

| GF model | $\Delta T_p$ (K) | $\lambda_{\mathrm{unif}}$ ($\pm 60^\circ$) | $\int_{\mathrm{globe}} G\,dA$ | $\lambda_{\mathrm{warm}}$ ($\pm 60^\circ$) | $\lambda_{\mathrm{cool}}$ ($\pm 60^\circ$) | $(w-c)/\Delta T_p$ ($\mathrm{W\,m^{-2}\,K^{-2}}$) |
|---|---:|---:|---:|---:|---:|---:|
| `cam5` | $\pm 2$ | -3.434 | -2.228 | -8.461 | +1.593 | -5.027 |
| `canesm5` | $\pm 4$ | -1.368 | -1.006 | -7.863 | +5.126 | -3.247 |
| `echam6` | $\pm 4$ | -3.377 | -2.585 | -7.446 | +0.638 | -2.021 |
| `gfdlam4` | $\pm 4$ | -2.280 | -1.531 | -4.634 | +0.074 | -1.177 |
| `hadcm3` | $\pm 2$ | -1.998 | -1.383 | -4.005 | +0.009 | -2.007 |

---

## 3. Part A: Historical-to-Equilibrium Pattern Effect & Variance Decomposition

**Table 2. $\Delta\lambda_{\mathrm{hist}\to\mathrm{eq}}$ ($\mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$) across windows, estimators, and 3-way ANOVA variance shares (excl. internal variability).**

| Period | Estimator | Mean $\pm 1\sigma$ | [5th, 95th] | 10 single-var | GF % | SST % | Eq % | Inter. % |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1871–1980 | `ols_reg` | -0.019 $\pm$ 0.220 | [-0.36, +0.34] | +0.013 | 35.7 | 25.0 | 19.4 | 19.9 |
| 1871–1980 | `trend` | -0.440 $\pm$ 0.478 | [-1.59, +0.15] | -0.409 | 43.2 | 41.6 | 3.6 | 11.6 |
| 1871–1980 | `diff15` | -0.421 $\pm$ 0.483 | [-1.63, +0.14] | — | — | — | — | — |
| 1871–2010 | `ols_reg` | +0.118 $\pm$ 0.168 | [-0.11, +0.43] | +0.150 | 43.2 | 0.7 | 34.5 | 21.6 |
| 1871–2010 | `trend` | -0.004 $\pm$ 0.172 | [-0.24, +0.30] | +0.027 | 32.7 | 13.0 | 31.8 | 22.5 |
| 1871–2010 | `diff15` | +0.218 $\pm$ 0.237 | [-0.08, +0.64] | — | — | — | — | — |
| 1871–2017 | `ols_reg` | +0.155 $\pm$ 0.175 | [-0.09, +0.47] | +0.186 | 49.1 | 0.6 | 32.3 | 18.0 |
| 1871–2017 | `trend` | +0.061 $\pm$ 0.165 | [-0.15, +0.36] | +0.092 | 37.0 | 7.2 | 35.1 | 20.8 |
| 1871–2017 | `diff15` | +0.253 $\pm$ 0.241 | [-0.07, +0.71] | — | — | — | — | — |
| 1871–2025 | `ols_reg` | +0.212 $\pm$ 0.189 | [-0.04, +0.57] | +0.243 | 56.6 | 0.9 | 28.1 | 14.4 |
| 1871–2025 | `trend` | +0.134 $\pm$ 0.171 | [-0.10, +0.44] | +0.165 | 44.5 | 4.0 | 33.8 | 17.8 |
| 1871–2025 | `diff15` | +0.224 $\pm$ 0.216 | [-0.07, +0.63] | — | — | — | — | — |
| 1891–2022 (5 SSTs) | `ols_reg` | +0.212 $\pm$ 0.181 | [-0.04, +0.53] | +0.244 | 52.0 | 2.0 | 30.6 | 15.3 |
| 1980–2014 | `ols_reg` | +1.004 $\pm$ 0.661 | [+0.34, +2.41] | +1.036 | 90.3 | 2.3 | 3.0 | 4.4 |
| 1980–2014 | `trend` | +1.326 $\pm$ 0.834 | [+0.45, +3.17] | +1.358 | 88.7 | 5.2 | 2.1 | 4.0 |
| 1980–2014 | `diff15` | +1.252 $\pm$ 0.790 | [+0.37, +2.93] | — | — | — | — | — |
| 1980–2025 | `ols_reg` | +0.594 $\pm$ 0.392 | [+0.13, +1.36] | +0.625 | 87.6 | 0.7 | 7.5 | 4.2 |
| 1980–2025 | `trend` | +0.759 $\pm$ 0.460 | [+0.23, +1.71] | +0.791 | 87.2 | 3.1 | 5.7 | 3.9 |
| 1980–2025 | `diff15` | +0.762 $\pm$ 0.464 | [+0.23, +1.73] | — | — | — | — | — |

Per-GF means (`ols_reg`, GMST) span:
- `1871–2025`: `canesm5` `+0.049`, `echam6` `+0.052`, `gfdlam4` `+0.224`, `hadcm3` `+0.345`, `cam5` `+0.388` (sensitivity: `CAM4` warming-only `+0.217`, `Zhou2020` TS-GMST `+0.194`).
- `1980–2014`: `echam6` `+0.398`, `canesm5` `+0.465`, `hadcm3` `+0.987`, `gfdlam4` `+1.022`, `cam5` `+2.146` (sensitivity: `CAM4` `+1.701`, `Zhou2020` TS-GMST `+0.911`).
- `1980–2025`: `echam6` `+0.173`, `canesm5` `+0.253`, `gfdlam4` `+0.667`, `hadcm3` `+0.679`, `cam5` `+1.197` (sensitivity: `CAM4` `+0.709`, `Zhou2020` TS-GMST `+0.388`).

Per-dataset means (`1891–2022`, `ols_reg`, GMST): `cobe1` `+0.179`, `cobe2` `+0.185`, `ersst_v5` `+0.222`, `hadisst_oisstv2` `+0.237`, `hadisst` `+0.238` (total span `0.060 W m^-2 K^-1`). `Kaplan` ($5^\circ$, partial coverage) gives `+0.165` (`1871–2010`), `+0.211` (`1871–2022`), and `+0.737` (`1980–2014`). `ECHAM6` on `1871–2017` yields `+0.013` (`COBE2`), `+0.023` (`HadISST1`), `+0.030` (`HadISST1+OISSTv2`), and `+0.061` (`ERSSTv5`).

**Comparison with Andrews et al. (2022) and Modak & Mauritsen (2023):** Our `1871–2010` mean (`+0.118`, or `+0.141` to `+0.166` over $\pm 90^\circ$) is lower than Andrews et al. (2022)'s `0.48 ± 0.47` (`HadISST1`, 9 AGCMs) and `0.70 ± 0.47` (`AMIPII`, 14 AGCMs) — note we opened only the CrossRef abstract of Andrews et al. (2022) — and near the lower half of Modak & Mauritsen (2023)'s `MPI-ESM1.2-LR` `1871–2017` range (`-0.01 ± 0.09` to `+0.42 ± 0.10`, dataset mean `+0.20 [0.01, 0.39]`, combined `+0.37 [-0.14, 0.88]`). Two physical reasons account for the gap: (i) linear SST Green's functions omit sea-ice, land-surface, and nonlinear cloud-circulation coupling present in full `amip-piForcing` AGCMs (compare our `abrupt-4xCO2` GF-vs-Gregory factor `+0.150` vs `+0.328`), and (ii) our ensemble excludes official PCMDI `AMIPII`, which Modak & Mauritsen (2023) show yields an anomalously large pattern effect.

![Part A pattern effect and variance share](results/fig1_pattern_effect_partA.png)

---

## 4. Part B: Signal-to-Noise and Time of Emergence by 2100

Internal variability $\sigma_{\mathrm{int}}(t)$ for each rolling window $W$ is computed by injecting all non-overlapping `piControl` SST blocks across the 14 models (140 blocks at $W=30$ yr; 4,200 model-years total) onto the multi-model-mean forced SST trajectory on the common open-ocean mask, avoiding zero-denominator artifacts.

**Table 3. Rolling $W=30$ yr emergence summary at 2070–2099 (center yr 2085; 14 models $\times$ 5 GFs = 70 pairs; permanent emergence restricted to evaluation center years $\ge 2015$).** Reports both future-only noise ($\sigma_f$) and quadrature noise ($\sigma_q = \sqrt{\sigma_f^2 + \sigma_h^2}$, with baseline internal variability $\sigma_h = 0.122$ for `1871–2014` [`L=144 yr`], `0.202` for `1980–2014` [`L=35 yr`], `0.125` for `1980–2025` [`L=46 yr`]). Flux anomalies use $\Delta N_{\mathrm{pat}} = \Delta\lambda_{\mathrm{GMST}} \times \Delta T_{\mathrm{GMST}}$.

| SSP | Baseline | $\Delta\lambda_{2085}$ ($\pm 1\sigma$) | $\sigma_f$ / $\sigma_q$ | SNR$_f$ / SNR$_q$ | Frac $\ge 2\sigma$ (f / q) | Med. ToE$_f$ / ToE$_q$ | $\Delta N_{\mathrm{pat},2085}$ ($\mathrm{W\,m^{-2}}$) | Flux ToE ($\sigma_{\mathrm{obs}}$ 0.50 / 0.35) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| SSP1-2.6 | `model_1871_2014` | +0.162 $\pm$ 0.662 | 0.473 / 0.489 | +0.34 / +0.33 | 15.7% / 15.7% | 2071 / 2071 | +0.34 | None / None |
| SSP1-2.6 | `obs_1871_2014` | +0.202 $\pm$ 0.712 | 0.473 / 0.489 | +0.43 / +0.41 | 15.7% / 15.7% | 2070 / 2070 | +0.46 | None / None |
| SSP1-2.6 | `obs_1980_2014` | +1.060 $\pm$ 0.738 | 0.473 / 0.514 | +2.24 / +2.06 | 52.9% / 50.0% | 2015* / 2015* | +2.35 | 2015 / 2015 |
| SSP1-2.6 | `obs_1980_2025` | +0.650 $\pm$ 0.680 | 0.473 / 0.490 | +1.37 / +1.33 | 37.1% / 35.7% | 2063 / 2064 | +1.45 | 2039 / 2018 |
| SSP2-4.5 | `model_1871_2014` | +0.186 $\pm$ 0.281 | 0.287 / 0.312 | +0.65 / +0.60 | 7.1% / 5.7% | 2083 / 2077 | +0.59 | None / 2086 |
| SSP2-4.5 | `obs_1871_2014` | +0.225 $\pm$ 0.361 | 0.287 / 0.312 | +0.78 / +0.72 | 21.4% / 18.6% | 2083 / 2084 | +0.75 | None / 2081 |
| SSP2-4.5 | `obs_1980_2014` | +1.083 $\pm$ 0.633 | 0.287 / 0.351 | +3.78 / +3.09 | 88.6% / 84.3% | 2015* / 2015* | +3.39 | 2015 / 2015 |
| SSP2-4.5 | `obs_1980_2025` | +0.673 $\pm$ 0.446 | 0.287 / 0.313 | +2.35 / +2.15 | 61.4% / 60.0% | 2035 / 2042 | +2.13 | 2041 / 2022 |
| SSP3-7.0 | `model_1871_2014` | +0.085 $\pm$ 0.188 | 0.112 / 0.165 | +0.76 / +0.51 | 24.3% / 8.6% | 2083 / 2085 | +0.37 | None / None |
| SSP3-7.0 | `obs_1871_2014` | +0.124 $\pm$ 0.197 | 0.112 / 0.165 | +1.11 / +0.75 | 32.9% / 15.7% | 2078 / 2074 | +0.57 | None / None |
| SSP3-7.0 | `obs_1980_2014` | +0.983 $\pm$ 0.595 | 0.112 / 0.230 | +8.80 / +4.26 | 100.0% / 94.3% | 2015* / 2015* | +4.02 | 2015 / 2015 |
| SSP3-7.0 | `obs_1980_2025` | +0.573 $\pm$ 0.356 | 0.112 / 0.168 | +5.13 / +3.42 | 91.4% / 80.0% | 2015* / 2029 | +2.38 | 2036 / 2016 |
| SSP5-8.5 | `model_1871_2014` | +0.100 $\pm$ 0.169 | 0.083 / 0.147 | +1.21 / +0.68 | 35.7% / 11.4% | 2082 / 2085 | +0.47 | None / None |
| SSP5-8.5 | `obs_1871_2014` | +0.139 $\pm$ 0.153 | 0.083 / 0.147 | +1.68 / +0.95 | 40.0% / 15.7% | 2072 / 2082 | +0.72 | None / 2083 |
| SSP5-8.5 | `obs_1980_2014` | +0.997 $\pm$ 0.610 | 0.083 / 0.218 | +12.06 / +4.58 | 100.0% / 98.6% | 2015* / 2015* | +4.79 | 2015 / 2015 |
| SSP5-8.5 | `obs_1980_2025` | +0.587 $\pm$ 0.357 | 0.083 / 0.150 | +7.10 / +3.92 | 95.7% / 84.3% | 2015* / 2027 | +2.84 | 2034 / 2024 |

*\*Pure future 2015$\to$2085 drift inside CMIP6 models ($\bar{\lambda}_{\mathrm{GF}}(2085)-\bar{\lambda}_{\mathrm{GF}}(2015)$) is only `+0.068` (`SSP1-2.6`), `+0.150` (`SSP2-4.5`), `-0.012` (`SSP3-7.0`), and `+0.095` (`SSP5-8.5`) $\mathrm{W\,m^{-2}\,K_{GMST}^{-1}}$. Thus **~83–101%** of `obs_1980_2014` $\Delta\lambda_{2085}$ (and **~71–102%** of `obs_1980_2025`) is the pre-existing model-vs-observation offset (`+0.834` / `+0.424`), NOT ongoing 21st-century pattern drift, which is why `ToE = 2015` occurs at the start of the evaluation window and why `SSP5-8.5` SNR$_f$ rises mainly from shrinking $\sigma_f$. Note: `obs_1871_2014` `SNR_q` drops to `+0.86` in `SSP5-8.5` if `L=140 yr` $\sigma_h=0.140$ is used instead of exact `L=144 yr` `0.122`.*

**Cross-check with direct CMIP6 TOA effective feedback & cumulative-from-PI:** Direct rolling TOA shifts (`Cov(N - F_AR6, T)/Var(T)`, 2070–2099 minus 1871–2014) are `+0.313` (`SSP1-2.6`, $r=+0.424$ vs GF), `-0.065` (`SSP2-4.5`, $r=-0.393$), `+0.082` (`SSP3-7.0`, $r=+0.274$), and `+0.197` (`SSP5-8.5`, $r=-0.193$) — the same small magnitude as GF (`+0.085` to `+0.186`), with weak cross-model correlations because `F_AR6` omits model-specific ERFs, aerosol efficacies, and feedback state-dependence. Cumulative-from-PI GF feedback shifts (`N_GF(2071–2100)/T_GF(2071–2100)` minus `1871–2014` OLS) are even smaller (`+0.033` to `+0.043 W m^-2 K^-1`).

**Per-GF robustness (does emergence survive the weakest GF?):**
- Against `obs_1980_2014`, **even the weakest GFs emerge robustly**: in `SSP2-4.5`, `ECHAM6` reaches SNR `+2.73` (`78.6%` $\ge 2\sigma$, median ToE `2038`), `CanESM5` `+3.03` (`92.9%`, `2029`), `CAM5` `+3.77` (`85.7%`), `HadCM3` `+4.05` (`85.7%`), and `GFDL-AM4` `+5.02` (`100.0%`); in `SSP5-8.5`, all 5 GFs reach **100.0%** (SNR `+7.18` to `+14.30`).
- Against `obs_1980_2025` (post-2025 remaining weakening), `SSP2-4.5` drops to `35.7%` (`ECHAM6`, SNR `+1.60`, ToE `2084`), `50.0%` (`CanESM5`, `+2.02`, `2068`), `57.1%` (`CAM5`, `+1.99`, `2037`), `78.6%` (`HadCM3`, `+2.83`), and `85.7%` (`GFDL-AM4`, `+3.54`), whereas `SSP5-8.5` retains `85.7%–100.0%` across all 5 GFs (SNR `+3.36` to `+9.74`).

*Total-uncertainty SNR caveat:* Including GF+model inter-model spread alongside $\sigma_{\mathrm{int}}$ keeps `SNR_total_unc` at `0.24–0.80` (`obs_1871_2014`) and `1.21–1.62` (`obs_1980_2014`), because inter-model spread governs the **amplitude** uncertainty of the shift (whereas for the single real Earth, the same real-world GF acts at both historical and future epochs).

![Part B emergence trajectories](results/fig2_emergence_partB.png)

---

## 5. Convergence Tables

**5a. Spatial grid resolution** (5-GF mean `unif - hist`, `ols_reg`, $\mathrm{W\,m^{-2}\,K_{SST}^{-1}}$):

| Grid | COBE2 (1871–2025) | COBE2 (1980–2025) | HadISST1 (1871–2025) | HadISST1 (1980–2025) |
|---|---:|---:|---:|---:|
| $10.00^\circ$ | -0.0871 | +0.4142 | -0.0076 | +0.5509 |
| $5.00^\circ$ | -0.0444 | +0.4508 | +0.0058 | +0.5414 |
| $2.50^\circ$ (primary) | -0.0209 | +0.4660 | +0.0409 | +0.5800 |
| $1.25^\circ$ (one step beyond) | -0.0123 | +0.4733 | +0.0421 | +0.5858 |

**5b. Latitude mask** (`ERSSTv5`, `unif - hist`, $\mathrm{W\,m^{-2}\,K_{SST}^{-1}}$): `±50°`: -0.0123 / +0.4970; `±60°` (primary): +0.0156 / +0.5400; `±70°`: +0.0514 / +0.5849; `±80°`: +0.0622 / +0.5961; `±90°`: +0.0645 / +0.5975 (for `1871–2025` / `1980–2025`).

**5c. `abrupt-4xCO2` equilibrium window** (`(eq - unif)/r_LO`, 14 models $\times$ 5 GFs): `yrs 1–20`: `+0.0514 ± 0.1128`; `21–50`: `+0.1172 ± 0.1174`; `51–100`: `+0.1616 ± 0.1373`; `101–150` (primary): `+0.2011 ± 0.1455`; `121–150`: `+0.2095 ± 0.1482` (`Δ = 0.0084` at `101–150 → 121–150`; caveat: 150 yr is quasi-equilibrium, not full multi-millennial equilibrium).

**5d. Rolling window length $W$** (end of century vs `1871–2014`, computed on the `common_ocean_mask_60` multi-model-mean signal — hence `W=30` gives SNR `+1.58`/`+0.79` vs Table 3's per-model `model_1871_2014` `+1.21`/`+0.65`, future-only noise):

| $W$ (yr) | `piControl` blocks | SSP2-4.5 $\Delta\lambda$ / $\sigma_{\mathrm{int}}$ / SNR | SSP5-8.5 $\Delta\lambda$ / $\sigma_{\mathrm{int}}$ / SNR |
|---:|---:|---:|---:|
| 15 | 280 | +0.540 / 0.591 / +0.91 | +0.129 / 0.201 / +0.64 |
| 20 | 210 | +0.169 / 0.454 / +0.37 | +0.145 / 0.135 / +1.07 |
| 30 (primary) | 140 | +0.229 / 0.291 / +0.79 | +0.130 / 0.082 / +1.58 |
| 40 | 98 | +0.233 / 0.179 / +1.30 | +0.120 / 0.059 / +2.02 |
| 50 | 84 | +0.181 / 0.134 / +1.35 | +0.118 / 0.044 / +2.69 |
| 60 | 70 | +0.161 / 0.097 / +1.66 | +0.103 / 0.036 / +2.89 |

**5e. CMIP6 model count** (`1871–2025`, `ols_reg`, GMST): `N=5`: `+0.2798 ± 0.1913`; `N=8`: `+0.2342 ± 0.1961`; `N=11`: `+0.2124 ± 0.1828`; `N=14`: `+0.2116 ± 0.1893` (`Δ = 0.0008` from `11→14`).

**5f. Moving-block bootstrap SE** (`ERSSTv5`, `CAM5`, GMST-normalized; `piControl` check: `0.148` for `1871–2025`, `0.214` for `1980–2025`):
- `1871–2025`: `L=1`: `0.101 / 0.103 / 0.102`; `L=3`: `0.123 / 0.124 / 0.123`; `L=5`: `0.147 / 0.147 / 0.146`; `L=10`: `0.180 / 0.187 / 0.188` (for `B=500 / 2000 / 10000`). Note `L=5, B=10000` (`0.146`) matches `piControl` (`0.148`) closely.
- `1980–2025`: `L=1`: `0.272 / 0.282 / 0.273`; `L=3`: `0.376 / 0.391 / 0.387`; `L=5`: `0.471 / 0.531 / 0.527`; `L=10`: `0.742 / 0.731 / 0.725` (larger than `piControl` `0.214` because block resampling of a short 46-yr record also perturbs the secular warming-trend denominator $\mathrm{Var}(T)$).

---

## 6. Weakest Step & Open Limitations

1. **Linear SST-only Green's function approximation (weakest step):** GFs are derived from single-patch AGCM runs (`±2` or `±4 K`) and linearly summed over ice-free ocean ($|\phi|\le 60^\circ$). They omit off-diagonal convective/circulation interactions, sea-ice/land feedback coupling, and feedback state-dependence (evident from the GF-vs-Gregory `abrupt-4xCO2` factor `+0.150` vs `+0.328` and the failure of diagonal quadratic extrapolation `-7.64` on `CanESM5 4xCO2`).
2. **Missing official PCMDI `AMIPII`:** Modak & Mauritsen (2023) report that official `AMIPII` yields the largest `1871–2017` pattern effect (`+0.42 ± 0.10`) among 7 SST reconstructions. Our `HadISST1+OISSTv2` merged series (`+0.030` in `ECHAM6`, `+0.237` 5-GF mean over `1891–2022`) omits PCMDI's pre-1981 rebasing/daily-cycle adjustments.
3. **150-yr quasi-equilibrium vs multi-millennial equilibrium:** CMIP6 `abrupt-4xCO2` yrs 101–150 have not fully equilibrated deep-ocean Southern Ocean warming; multi-millennial runs can shift $\lambda_{\mathrm{eq}}$ slightly more positive.
4. **GF sample size ($N=5$) & single realization per SSP:** Five symmetric GFMIP AGCMs do not span all high-cloud-feedback models (and `CAM5` vs `ECHAM6` alone explains ~90% of post-1980 variance); additionally, ScenarioMIP internal-variability noise is estimated by `piControl` injection (which omits forced-change modulation of ENSO/PDO variance and relies on 14 `piControl` blocks at `L=155 yr`).
5. **Forcing-composition / aerosol-pattern confounding:** Real-world 1980–2025 warming includes time-varying aerosol forcing; separating forced vs unforced Pacific/Southern Ocean patterns requires dedicated single-forcing ensembles (addressed in PC-014661).

---

## 7. Sources Opened & Cited

- **Modak, A., & Mauritsen, T. (2023).** *Atmos. Chem. Phys.* 23, 7535–7549 (`10.5194/acp-23-7535-2023`) — full XML opened.
- **Armour, K. C., et al. (2024).** *PNAS* (`10.1073/pnas.2312093121`, `PMC10962993`) — full XML opened.
- **Tam, R. Y. S., et al. (2026).** *Atmos. Chem. Phys.* 26, 4289–4306 (`10.5194/acp-26-4289-2026`) — full XML opened.
- **Van Loon, S., Rugenstein, M., Zelinka, M. D., & Andrews, T. (2026).** `arXiv:2603.12515` (`10.1029/2026GL122980`) — full arXiv HTML opened.
- **Andrews, T., et al. (2022).** *J. Geophys. Res. Atmos.* 127, e2022JD036675 (`10.1029/2022JD036675`) — **CrossRef abstract only opened** (cited only for abstract values `0.48 ± 0.47` and `0.70 ± 0.47`).
- **GFMIP preliminary spatial feedbacks repository** (`github.com/GFMIP/preliminary_spatial_feedbacks`, README & 6 NetCDF files opened; references Bloch-Johnson et al. 2024, `10.1029/2023MS003700`).
- **Zelinka Green's function & CMIP5/6 feedback repositories** (`github.com/mzelinka/greens-function`, NetCDF headers opened; `github.com/mzelinka/cmip56_forcing_feedback_ecs` v2.2 JSON opened).
- **AR6 WG1 Ch7 forcing repo** (`github.com/chrisroadmap/ar6`, SSP ERF CSVs opened) & **IGCC forcing repo** (`github.com/ClimateIndicator/forcing-timeseries`, `ERF_best_aggregates_1750-2024.csv` opened).

---

## 8. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-003878/reproduce_pc003878.py
```
Runs offline from `submission/PC-003878/data/` (35.1 MB) in ~33 s on 1 CPU core. Upstream download/extraction scripts are archived in `submission/PC-003878/scripts/` (`extract_obs_gf.py`, `extract_cmip6_pc003878.py`, `build_submission_data.py`).
