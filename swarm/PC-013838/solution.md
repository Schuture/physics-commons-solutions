# Constraining the North Atlantic Century-Scale SST Warming Pattern ($T^*$) Under Sustained $\mathrm{CO_2}$ Forcing

**Problem ID:** `PC-013838`  
**Verdict:** `partial`  
**Scope:** 46 CMIP6 models (27 institution families, 18 shared-core lineages) from the Pangeo Google Cloud Storage archive (`abrupt-4xCO2`, `historical`, and 43 `piControl` baselines), plus observational benchmarks from WOA23, ERSSTv5, HadISST, and GPCP.

---

## 1. Executive Summary

Ma et al. (2026; ResearchSquare preprint `rs-7523727/v1`, published in *npj Clim. Atmos. Sci.* 9, 66) define the relative SST warming pattern $T^*(\lambda,\phi) = [\Delta\mathrm{SST}(\lambda,\phi) - \Delta\mathrm{SST}_{\mathrm{trop40}}] / \Delta T_{as,\mathrm{glob}}$ in `abrupt-4xCO2` (years 131–140 minus 1–10; tropical mean over $40^\circ\mathrm{S}$–$40^\circ\mathrm{N}$) and show that selecting 9 models whose cloud-fraction sensitivity $\alpha$ matches MODIS narrows tropical $T^*$ spread while leaving peak uncertainty in the North Atlantic.

Analyzing 46 CMIP6 `abrupt-4xCO2` models (including 5 of Ma et al.'s 6 CMIP6 MODIS-constrained models, denoted **Ma5**) with full nested cross-validation across all 61 observable candidates yields four main results:

1. **Ma et al.'s residual North Atlantic spread is real and statistically indistinguishable from random subsampling.** Across Ma5, tropical ($40^\circ\mathrm{S}$–$40^\circ\mathrm{N}$) gridpoint RMS SD drops by **52.6%** ($0.181 \to 0.086\ \mathrm{K\ K^{-1}}$; **77.5%** variance reduction), whereas subpolar gyre (SPG) RMS SD remains **$0.378\ \mathrm{K\ K^{-1}}$** (**4.42×** tropical SD), peaking globally at **$0.832\ \mathrm{K\ K^{-1}}$ at $(67.0^\circ\mathrm{N}, 23.0^\circ\mathrm{W})$** (Denmark Strait / GIN Sea). In 20,000 random 5-model draws, the Ma5 box-mean SD ($0.395\ \mathrm{K\ K^{-1}}$) has $p = 0.116$ (full $N=46$), $p = 0.145$ (excluding extreme low-ECS `GISS-E2-1-G` and `GISS-E2-2-G`, $N=44$), and $p = 0.121$ (within the 11 available Ma CMIP6 models).
2. **Accounting for 61-candidate predictor selection substantially reduces emergent-constraint skill on Ma et al.'s `T*_SPG_std`, whereas substantial skill survives on `T*_SPG_std_pi` and absolute `dSST_SPG_std`.** Evaluating the post-hoc winning predictor `log_sub_SPG_broad_0_500_drho` as if pre-specified yields fixed-predictor leave-one-family-out (LOFO) $R^2 = +0.370$ ($N=42$, 24 families) and unadjusted conditional variance reduction of **48.4%** (BVN: $-1.097 \pm 0.623\ \mathrm{K\ K^{-1}}$ vs. prior $-0.532 \pm 0.867$). However, repeating the `argmax(LOFO)` selection across all 61 observable candidates inside each held-out family lowers out-of-sample LOFO $R^2$ on `T*_SPG_std` to **`+0.145`** ($N=42$, RMSE $0.793\ \mathrm{K\ K^{-1}}$) and to **`+0.000`** (`RMSE = 0.672`, `-0.097` in subset-LOFO mode) when `GISS-E2-1-G` and `GISS-E2-2-G` are excluded ($N=41$), due to winner-take-all switching among collinear stratification variants. Propagating selection-aware outer-CV MSE, between-model variance, and worst-case correlated observational errors across the 48 directly observed candidates yields modest `T*_SPG_std` variance reduction:
   - **`argmax(LOFO)`-calibrated OLS:** **$-1.141 \pm 0.830\ \mathrm{K\ K^{-1}}$ (+8.4% VR**, 90% CI $[-2.506, +0.225]$; BVN $-1.097 \pm 0.807$, **+13.4% VR**); no-GISS ($N=41$): OLS **$-0.953 \pm 0.704$ (-7.0% VR**; BVN **+0.0% VR**).
   - **Parameter-free Raftery BIC-BMA (48 obs):** nested LOFO $R^2 = +0.198$ $\to$ **$-1.195 \pm 0.813\ \mathrm{K\ K^{-1}}$ (+12.1% VR**, 90% CI $[-2.533, +0.143]$); no-GISS: nested $R^2 = +0.189$ $\to$ **$-0.951 \pm 0.629$ (+14.6% VR**, 90% CI $[-1.986, +0.083]$).
   - **Parameter-free positive-LOFO model averaging (48 obs):** nested LOFO $R^2 = +0.317$ $\to$ **$-1.127 \pm 0.777\ \mathrm{K\ K^{-1}}$ (+19.7% VR**, 90% CI $[-2.406, +0.152]$); no-GISS: nested $R^2 = +0.332$ $\to$ **$-0.900 \pm 0.596$ (+23.3% VR**, 90% CI $[-1.880, +0.080]$).
   - **Pre-specified canonical target-box stratification (`sub_SPG_std_0_500_drho`, avoiding 61-candidate search):** LOFO $R^2 = +0.223$ ($N=42$) / $+0.263$ (no-GISS), giving LOFO-calibrated OLS **$-1.032 \pm 0.777$ (+19.7% VR)** / no-GISS **$-0.869 \pm 0.595$ (+23.5% VR)**.
   - Crucially, **every selection-aware 90% predictive interval on `T*_SPG_std` spans zero** (upper bound $+0.08$ to $+0.23\ \mathrm{K\ K^{-1}}$), and a 2,000-draw family-cluster bootstrap with hard re-selection yields no net variance reduction (`pred SD = 1.016`, $-37.2\%$ VR) owing to draws selecting tail-extrapolating `R_hal`.
   - **By contrast, selection-aware skill stays robust once baseline noise (`T*_SPG_std_pi`) or denominator leverage (`dSST_SPG_std`) is removed:** on `T*_SPG_std_pi` (`piControl` baseline, $N=40$ / no-GISS $N=39$), nested `argmax(LOFO)` retains $R^2 = +0.358$ / $+0.334$, and selection-aware variance reduction is **29.7%–34.7%** ($N=40$) and **26.6%–40.9%** (no-GISS), with **90% CIs strictly negative** (e.g., BIC-BMA $-0.579 \pm 0.345$, $[-1.146, -0.012]$; no-GISS $-0.533 \pm 0.270$, $[-0.976, -0.089]$). On absolute warming `dSST_SPG_std` ($N=42$ / $41$), nested `argmax(LOFO)` reaches $+0.552$ / $+0.495$, yielding **46.1%–53.2%** selection-aware variance reduction across `argmax(LOFO)`, BIC-BMA, and positive-LOFO averaging (and $+36.8\%$ to $+38.6\%$ even under hard-reselection family bootstrap), shifting the mean from $+1.19 \pm 2.29\ \mathrm{K}$ to near zero ($-0.33$ to $-0.02\ \mathrm{K}$, SD $\approx 1.46\text{–}1.66\ \mathrm{K}$).
3. **Comparison with published proxy constraints preserves the same relative hierarchy, with lower LOFO-calibrated reductions.** Using LOFO-calibrated OLS (no 61-candidate search), canonical subsurface stratification (`sub_SPG_std_0_500_drho`: **+19.7% VR** on `T*_SPG_std`, **+35.7%** on `T*_pi`, **+54.8%** on `dSST`) outperforms `SPG_std` surface density (`hist_rho_SPG_std`, proxy for Park & Yeh 2024: **+10.7%** on `T*`, **+28.1%** on `T*_pi`, **+44.0%** on `dSST`; conditional BVN +34.4% / +54.4%), HadISST March SPG sea ice (`hist_sic_SPG_mar`: **+16.6%** on `T*`, **+29.8%** on `T*_pi`, **+19.7%** on `dSST`), and GPCP Atlantic ITCZ latitude (`itcz_atl_ann`, proxy for Douville et al. 2026: **-3.0%** LOFO-calibrated VR on `T*`, conditional BVN +10.9%, OLS +1.5%, permutation $p = 0.0272$, with all 44 models southward of GPCP, $z_{\mathrm{obs}}=+1.56$).
4. **Dynamical mechanism and sign nuance.** Across the 17 models with verified Atlantic `msftmz` in `abrupt-4xCO2`, *warming-normalized* AMOC weakening $\Delta\mathrm{AMOC}_{26}/\Delta T_{as}$ explains **75.2%** of `T*_SPG_std` variance ($r=+0.867$, Spearman $\rho=+0.944$, no-GISS $R^2=0.802$, `LOFO` $+0.443$), versus only **17.8%** ($p=0.092$) for unnormalized $\Delta\mathrm{AMOC}_{26}$ (no-GISS $R^2=0.592$). Subpolar freshening per K ($\Delta\mathrm{SSS}/\Delta T_{as}$, $r=+0.798$) collapses to partial $r_p = +0.012$ ($p=0.964$) once conditioned on $\Delta\mathrm{AMOC}_{26}/\Delta T_{as}$. Local cloud-cover ($\Delta\mathrm{clt}$, $r=-0.926$) and precipitation ($\Delta\mathrm{pr}/\Delta T_{as}$, $r=+0.910$) responses track $T^*$ tightly as coupled feedbacks. However, **~77–92% of `T*_SPG_std` variance remains unconstrained** after accounting for candidate selection, observations sit toward the weakly stratified tail ($z_{\mathrm{obs}} = -0.73$ to $-1.93$), and the sign of the stratification–cooling-per-Sv relationship in our `abrupt-4xCO2` diagnostic appears opposite to the abstract wording of Ferster et al. (2026) (SSP5-8.5; PDF blocked by HTTP 403). Hence this problem is resolved only **partially**.

### Headline Summary: Selection-Aware vs. Conditional Constraints (`T*_SPG_std`, $45^\circ\text{–}62^\circ\mathrm{N}, 50^\circ\text{–}15^\circ\mathrm{W}$)

| Estimator / Baseline (Obs Source) | Sample ($N$) | Out-of-Sample LOFO $R^2$ | Prior Mean ± SD | Constrained Mean ± SD | Variance Red. | 90% Predictive CI |
|---|---:|---:|---|---|---:|---|
| **Full CMIP6 ensemble** (unconstrained) | 46 | — | $-0.636 \pm 1.132$ | — | — | $[-1.575, +0.296]^*$ |
| **No extreme GISS** (ex. E2-1-G, E2-2-G) | 44 | — | $-0.446 \pm 0.683$ | — | — | — |
| **Ma5** (MODIS-constrained CMIP6 subset) | 5 | — | $-0.383 \pm 0.395$ | — | — | — |
| **Selection-aware: `argmax(LOFO)` cal. OLS** [61→48] | 42 (noG: 41) | **+0.145** (+0.000) | $-0.532 \pm 0.867$ | **$-1.141 \pm 0.830$** ($-0.953 \pm 0.704$) | **+8.4%** (-7.0%) | $[-2.506, +0.225]$ |
| **Selection-aware: `BIC-BMA`** (parameter-free, 48 obs) | 42 (noG: 41) | **+0.198** (+0.189) | $-0.532 \pm 0.867$ | **$-1.195 \pm 0.813$** ($-0.951 \pm 0.629$) | **+12.1%** (+14.6%) | $[-2.533, +0.143]$ |
| **Selection-aware: `LOFO-pos avg`** (param.-free, 48 obs) | 42 (noG: 41) | **+0.317** (+0.332) | $-0.532 \pm 0.867$ | **$-1.127 \pm 0.777$** ($-0.900 \pm 0.596$) | **+19.7%** (+23.3%) | $[-2.406, +0.152]$ |
| **Selection-aware: `Fam-Cluster Boot`** (hard re-select) | 42 (noG: 41) | +0.032 (-0.005)$^\ddagger$ | $-0.532 \pm 0.867$ | $-1.453 \pm 1.016$ ($-1.107 \pm 0.795$) | -37.2% (-36.5%) | $[-3.200, +0.199]$ |
| **Pre-specified canonical `sub_SPG_std_0_500_drho`** (LOFO-cal OLS) | 42 (noG: 41) | +0.223 (+0.263) | $-0.532 \pm 0.867$ | **$-1.032 \pm 0.777$** ($-0.869 \pm 0.595$) | **+19.7%** (+23.5%) | $[-2.310, +0.246]$ |
| **Pre-specified `hist_rho_SPG_std`** (WOA23, LOFO-cal OLS) | 38 (noG: 37) | +0.126 (+0.159) | $-0.550 \pm 0.894$ | $-0.827 \pm 0.845$ ($-0.693 \pm 0.645$) | +10.7% (+13.8%) | $[-2.217, +0.563]$ |
| **Pre-specified `hist_sic_SPG_mar`** (HadISST, LOFO-cal OLS) | 40 | +0.170 | $-0.445 \pm 0.689$ | $-0.595 \pm 0.629$ | +16.6% | $[-1.630, +0.441]$ |
| **Pre-specified `itcz_atl_ann`** (GPCP, LOFO-cal OLS) | 41 (noG: 40) | +0.029 (+0.095) | $-0.541 \pm 0.876$ | $-1.048 \pm 0.889$ ($-0.957 \pm 0.674$) | -3.0% (+4.0%) | $[-2.510, +0.415]$ |
| *Unadjusted cond. `log_sub_SPG_broad_0_500_drho` (BVN)*$^\dagger$ | 42 | *+0.370 (fixed)* | $-0.532 \pm 0.867$ | *$-1.097 \pm 0.623$* | *+48.4% (upper bd)* | *$[-2.222, -0.068]$ (OLS $t$)* |
| *Unadjusted cond. `log_sub_SPG_broad_50_1000_drho` (BVN)*$^\dagger$ | 42 | *+0.336 (fixed)* | $-0.532 \pm 0.867$ | *$-0.940 \pm 0.647$* | *+44.3% (upper bd)* | *$[-2.088, +0.143]$ (OLS $t$)* |

$^*$Full ensemble shows q10–q90 range. $^\ddagger$Out-of-bag median $R^2$ across 2,000 family-cluster bootstrap replicates. $^\dagger$Italicized rows are **unadjusted conditional-on-predictor-choice upper bounds** (ignoring the 61-candidate search; shown for transparent comparison with the pre-revision analysis). All $T^*$ values in $\mathrm{K\ K^{-1}}$; no-GISS (`noG`) prior is $-0.447 \pm 0.681$ ($N=41$ subsurface subset).

---

## 2. Definitions, Data Provenance, and Quality Audit

### 2.1 Target Pattern and Diagnostic Boxes

Following Ma et al. (2026), for each model we compute from `abrupt-4xCO2` (`Omon tos`, `Amon tas`):

$$T^*(\lambda,\phi) = \frac{\Delta \mathrm{SST}(\lambda,\phi) - \Delta \mathrm{SST}_{\mathrm{trop40}}}{\Delta T_{as,\mathrm{glob}}},$$

where $\Delta$ denotes years 131–140 minus years 1–10 and $\Delta\mathrm{SST}_{\mathrm{trop40}}$ is the area-weighted ocean mean over $40^\circ\mathrm{S}$–$40^\circ\mathrm{N}$. We also evaluate sensitivity windows (101–120, 141–150, 121–150 minus 1–10), a `piControl` baseline (`Tstar_SPG_std_pi`, $N=43$, subtracting matching `piControl` climatology instead of years 1–10), tropical band $30^\circ\mathrm{S}$–$30^\circ\mathrm{N}$ (`t30`), global-SST normalization (`gsst`), and absolute warming `dSST_SPG_std` ($\mathrm{K}$).

Exact regional boxes (area-weighted native-grid means; `NA_full` excludes Hudson Bay `lat > 52, lon < -62` and Mediterranean `lat < 46, lon > -5`):
- `SPG_std`: $45^\circ\text{–}62^\circ\mathrm{N},\ 50^\circ\text{–}15^\circ\mathrm{W}$ (primary warming-hole/SPG box)
- `WHSST_fan`: $45^\circ\text{–}60^\circ\mathrm{N},\ 50^\circ\text{–}20^\circ\mathrm{W}$ (exact WHSST box in Fan et al. 2026, *Nat. Commun.* 17:9416)
- `NAWH_box`: $48^\circ\text{–}60^\circ\mathrm{N},\ 45^\circ\text{–}20^\circ\mathrm{W}$ (core warming hole)
- `SPG_broad`: $45^\circ\text{–}65^\circ\mathrm{N},\ 60^\circ\text{–}5^\circ\mathrm{W}$
- `SPG_west`: $48^\circ\text{–}62^\circ\mathrm{N},\ 55^\circ\text{–}30^\circ\mathrm{W}$; `SPG_east`: $50^\circ\text{–}62^\circ\mathrm{N},\ 30^\circ\text{–}10^\circ\mathrm{W}$
- `Lab_Sea`: $53^\circ\text{–}64^\circ\mathrm{N},\ 60^\circ\text{–}42^\circ\mathrm{W}$; `Irm_Sea`: $56^\circ\text{–}65^\circ\mathrm{N},\ 42^\circ\text{–}25^\circ\mathrm{W}$
- `NA_subtrop`: $20^\circ\text{–}40^\circ\mathrm{N},\ 70^\circ\text{–}15^\circ\mathrm{W}$; `NA_full`: $20^\circ\text{–}65^\circ\mathrm{N},\ 70^\circ\text{–}0^\circ\mathrm{W}$
- `GIN` (sea ice): $62^\circ\text{–}80^\circ\mathrm{N},\ 30^\circ\mathrm{W}\text{–}20^\circ\mathrm{E}$
- `Tstar_NA_dipole` = `Tstar_SPG_std` $-$ `Tstar_NA_subtrop`; `Tstar_NA_min3x3` = minimum $3\times 3$ gridpoint mean inside `NA_full` on the common $2^\circ\times 2^\circ$ grid.

Subsurface stratification metrics (`extract_cmip6_subsurface.py`) are computed from `historical` `thetao` and `so` (last 36 months, 2012–2014, for 37 models; last 12 months, `sub_nmo=12`, for 5 models: `E3SM-1-0`, `MCM-UA-1-0`, `NESM3`, `SAM0-UNICON`, `UKESM1-0-LL`) on 0–1150 m levels as depth-layer differences $\Delta\rho = \rho(z_2) - \rho(z_1) = \Delta\rho_T + \Delta\rho_S$ (EOS-80 potential density linearized around layer-mean $(T,S)$), with depth bands `0_200` (`[0, 50]` vs. `[175, 225]` m), `0_500` (`[0, 50]` vs. `[450, 550]` m), `50_1000` (`[0, 100]` vs. `[900, 1100]` m), and `0_1000` (`[0, 50]` vs. `[900, 1100]` m), falling back to the nearest vertical level when a coarse vertical grid omits a band (e.g., `FGOALS-f3-L` and `MCM-UA-1-0`). The haline fraction is $R_{\mathrm{hal}} = \Delta\rho_S / (|\Delta\rho_T| + |\Delta\rho_S|)$. Absolute-value normalization is required because 6 models exhibit temperature inversions ($\Delta\rho_T < 0$) in `SPG_std` 0–500 m (for those models, naive $\Delta\rho_S / \Delta\rho$ differs from $R_{\mathrm{hal}}$ by up to 0.903).

### 2.2 Ensemble, Extraction Pipeline, and Family/Lineage Grouping

All model tables, gridded arrays, and observational summaries in `data/` are produced by four standalone extraction scripts included in this folder:
- [`extract_cmip6_2d.py`](extract_cmip6_2d.py): streams `abrupt-4xCO2`, `historical`, and `piControl` 2D ocean/atmosphere fields from the Pangeo CMIP6 GCS Zarr catalog to build `data/cmip6_2d_summary.csv` and `data/cmip6_Tstar_2deg.npz` (common $2^\circ\times 2^\circ$ ocean grid via 3D unit-sphere nearest-neighbor interpolation with a $2.2^\circ$ chord cap).
- [`extract_cmip6_subsurface.py`](extract_cmip6_subsurface.py): computes EOS-80 subsurface density stratification, $\Delta S$, and $R_{\mathrm{hal}}$ from `historical` `thetao` and `so` (plus `mlotst` winter mixed-layer depth), writing `data/cmip6_subsurf_summary.csv` and the 12–360 mo window-convergence audit `data/subsurf_convergence.json`.
- [`extract_cmip6_amoc.py`](extract_cmip6_amoc.py): extracts verified Atlantic meridional overturning streamfunction (`msftmz`, depth $\ge 500\ \mathrm{m}$, scaled by $10^9\ \mathrm{kg\ s^{-1}\ Sv^{-1}}$, with explicit `sector`/`basin` verification and non-finite fill masking) at $26.5^\circ\mathrm{N}$ (`[24.5, 28.5]`), $40^\circ\mathrm{N}$ (`[38, 42]`), $45^\circ\mathrm{N}$ (`[43, 47]`), and `[20, 60]`°N (plus a $500\text{–}3000\ \mathrm{m}$ Southern Ocean sanity check), writing `data/cmip6_amoc_verified.csv`.
- [`extract_obs_constraints.py`](extract_obs_constraints.py): downloads and processes NOAA WOA23 (annual and Jan–Mar $T$/$S$), ERSSTv5 (1985–2014), GPCP monthly precipitation (1985–2014), and HadISST sea-ice concentration (1985–2014) to build `data/obs_constraints.json`.

From the Pangeo CMIP6 Zarr catalog (59 `abrupt-4xCO2` models, 50 with `Omon tos` + `Amon tas`), **46 models** were extracted onto native-grid diagnostics and a common $2^\circ\times 2^\circ$ grid (Appendix A). Four models were skipped for compute/length constraints: `AWI-CM-1-1-MR` (unstructured 830,305-node mesh), `HadGEM3-GC31-MM` ($1205\times 1440$ ocean grid), `MPI-ESM1-2-HR` ($404\times 802$ ocean grid, exceeding a 300k-cell cap), and `NorCPM1` (960 months $< 1680$). Subsurface `thetao`+`so` covers **42 models** (missing `CAS-ESM2-0`, `GISS-E2-2-G`, `KACE-1-0-G`, and `KIOST-ESM`); winter mixed-layer depth (`mlotst`) covers **22 models**; verified Atlantic overturning (`msftmz`) covers **17 models** in `abrupt-4xCO2` and **18 valid models** in `historical`.

From Ma et al. (2026) ResearchSquare preprint Fig. 3, 14 CMIP6 models appear in their analysis (`CanESM5`, `CESM2-FV2`, `CNRM-CM6-1`, `CNRM-ESM2-1`, `E3SM-1-0`, `E3SM-2-0`, `E3SM-2-0-NARRM`, `GFDL-CM4`, `HadGEM3-GC3.1-LL`, `MIROC6`, `MIROC-ES2L`, `MRI-ESM2-0`, `UKESM1.0-LL`, `UKESM1.1-LL`). **11 of 14** are present in our archive (`Ma11`: missing `E3SM-2-0`, `E3SM-2-0-NARRM`, `UKESM1-1-LL`). The 6 CMIP6 models circled as MODIS-consistent in Fig. 3C are `CNRM-CM6-1`, `CNRM-ESM2-1`, `GFDL-CM4`, `HadGEM3-GC3.1-LL`, `UKESM1.0-LL`, and `UKESM1.1-LL` (the remaining 3 of Ma's 9 constrained runs are CMIP5: `MPI-ESM-LR`, `CanESM2`, `HadGEM2-ES`). **5 of 6 CMIP6 constrained models** are present here (**Ma5**: `CNRM-CM6-1`, `CNRM-ESM2-1`, `GFDL-CM4`, `HadGEM3-GC31-LL`, `UKESM1-0-LL`), spanning only **3 institution families** (`CNRM`, `GFDL`, `MetOffice`).

### 2.3 Observational Data and Uncertainty Budget

- **WOA23** annual climatology (`woa23_t.nc`, `woa23_s.nc`; Jan–Mar `woa23_t01..03.nc`, `woa23_s01..03.nc` cross-check):
  - `SPG_std`: $\rho_0 = 1026.825\ \mathrm{kg\ m^{-3}}$ (JFM $1027.218$), `sss` $= 34.966$, 0–500 m $\Delta\rho = 0.542$ (JFM $0.218$), $R_{\mathrm{hal}} = 0.099$ (JFM $0.043$), $\Delta S = 0.069$.
  - `SPG_broad`: $\rho_0 = 1026.781$ (JFM $1027.187$), 0–500 m $\Delta\rho = 0.553$ (JFM $0.232$), $R_{\mathrm{hal}} = 0.394$ (JFM $0.682$), $\Delta S = 0.277$; 50–1000 m $\Delta\rho = 0.607$ (JFM $0.400$), $R_{\mathrm{hal}} = 0.197$.
  - `Irm_Sea`: $\rho_0 = 1027.293$ (JFM $1027.536$); `Lab_Sea`: $\rho_0 = 1027.038$ (JFM $1027.429$).
  - Assigned $\sigma_x$ combines spatial sampling uncertainty and the 12–360 mo internal-variability spread from our 4-model convergence test (§6): $\sigma_{\Delta\rho}=0.06\ \mathrm{kg\ m^{-3}}$ ($\sigma_{\ln\Delta\rho} = 0.06/\Delta\rho_{\mathrm{obs}}$), $\sigma_{R_{\mathrm{hal}}}=0.08$, $\sigma_{\Delta S}=0.08$, $\sigma_{\rho_0}=0.08\ \mathrm{kg\ m^{-3}}$, $\sigma_{\mathrm{SSS}}=0.08$. All conditional emergent constraints are also tested at $0.5\times$ and $2.0\times\ \sigma_x$, and multi-predictor selection-aware intervals propagate worst-case perfectly correlated observational errors within each observational dataset (`woa23`, `ersst`, `hadisst`, `gpcp`).
- **ERSSTv5** (1985–2014): `SPG_std` SST $= 10.026^\circ\mathrm{C}$ (DJFM $8.151^\circ\mathrm{C}$).
- **HadISST** (1985–2014): `SPG_broad` March sea-ice concentration $= 4.030 \pm 0.308\%$ (interannual SD $1.688\%$ over 30 years; SE $1.688/\sqrt{30}$).
- **GPCP** (1985–2014): Atlantic annual-mean ITCZ precipitation centroid $= +1.158 \pm 0.085^\circ\mathrm{N}$ (interannual SD $0.465^\circ$); precipitation asymmetry index `pai_atl_ann` $= 0.466 \pm 0.022$.
- **AMOC reference (sensitivity only):** `amoc26_hist` compared against a RAPID-style reference $16.9 \pm 1.2\ \mathrm{Sv}$ (not directly downloaded from RAPID; used solely for sensitivity comparison).

### 2.4 Data Quality Disclosures

All anomalies caught during extraction are transparently corrected and tested in [`analyze_pc013838.py`](analyze_pc013838.py):
1. **`KACE-1-0-G` corrupted `gr` salinity/historical SST:** `sos` reads 6.6–21.4 psu in `SPG_std` and historical SST reads $14.26^\circ\mathrm{C}$. All `hist_sss`, `hist_rho`, `a4_y1_rho`, `dSSS`, `drho_SPG`, and `hist_sst` fields for `KACE-1-0-G` are masked to `NaN`.
2. **`E3SM-1-0` corrupted historical `msftmz`:** `r1i1p1f1` `msftmz` is identically $\approx 0.0\ \mathrm{Sv}$ ($0.011\ \mathrm{Sv}$ at $26^\circ\mathrm{N}$). All historical AMOC fields for `E3SM-1-0` are masked to `NaN`. Both `E3SM-1-0` and `KACE-1-0-G` also zero-fill land in raw `gr` `tos`, so all $2^\circ\times 2^\circ$ spatial-spread and correlation maps apply a pure-ocean mask (`oc_mask`, finite across all 5 Ma5 models, 12,178 ocean cells). Fully excluding both models changes key correlations by $\le 0.036$ ($\le 0.012$ across stratification, AMOC, and ITCZ predictors; `hist_sic_SPG_mar` shifts $+0.497 \to +0.461$, §6).
3. **AMOC basin verification & ensemble-member mismatches:** Atlantic sector/basin indices were explicitly verified (fixing an initial `sector` vs. `basin` coordinate mismatch on `MPI-ESM1-2-LR`, `MPI-ESM-1-2-HAM`, and `E3SM-1-0`). Three models use different ensemble members between `msftmz` and `tos`: `GISS-E2-1-G` (`tos`: `r1i1p1f1`, `amoc_a4`: `r1i1p5f1`, `amoc_hist`: `r1i1p1f2`), `MIROC6` (`amoc_hist`: `r10i1p1f1`), and `INM-CM5-0` (`amoc_hist`: `r10i1p1f1`).
4. **Extreme low-warming GISS outliers:** `GISS-E2-1-G` ($T^*=-3.999$, $\Delta\mathrm{SST}=-4.968\ \mathrm{K}$, $\Delta T_{as}=1.58\ \mathrm{K}$) and `GISS-E2-2-G` ($T^*=-5.607$, $\Delta\mathrm{SST}=-5.665\ \mathrm{K}$, $\Delta T_{as}=1.20\ \mathrm{K}$) strongly amplify $T^*$ through small global warming denominators. Every major statistic — including the full 61-candidate nested cross-validation — is reported both **with all models** and in a **`noG` subset** excluding `GISS-E2-1-G` and `GISS-E2-2-G` (keeping `GISS-E2-1-H`, $T^*=-1.341$, $\Delta T_{as}=2.38\ \mathrm{K}$). Note that `hist_sic_SPG_mar` already lacks both GISS outliers ($N=42$), so `noG` equals the full sample for `hist_sic_SPG_mar`, `core_6`, and `non_strat_4` ($N=35$).
5. **Unopened literature (bot walls):** Douville et al. (2026, *GRL* `e2026GL122158`), Park & Yeh (2024, *Commun. Earth Environ.* 5, 98), and Ferster et al. (2026, ESSOAr `10.22541/essoar.15009446/v1`) returned HTTP 403/503. Only metadata, problem-statement summaries, and search snippets were visible for those three papers; no unread body text is quoted. Ma et al. (2026) was read via its open ResearchSquare preprint (`rs-7523727/v1`, without supplementary file `PCC.SM.pdf`), and Fan et al. (2026) via its open PMC full text (`Nat. Commun.` 17:9416).

---

## 3. Verification of Ma et al. (2026) North Atlantic Spread and Pattern Structure

![Spatial mean and inter-model spread of T* in Full 46 CMIP6 models vs Ma5](fig1_ma2026_spatial_spread.png)

### 3.1 Multi-Model Mean, Sign, Amplitude, and Spatial Extent

Across the North Atlantic ($20^\circ\text{–}65^\circ\mathrm{N}, 70^\circ\text{–}0^\circ\mathrm{W}$), a single leading EOF dominates inter-model $T^*$ variance (**70.8%**, followed by 11.7%, 4.3%, and 3.0%). Box statistics confirm consistent relative cooling ($T^* < 0$) across subpolar regions, with strong skewness from `GISS-E2-1-G`, `GISS-E2-2-G`, and `NorESM2-MM` ($-2.442$):

| Diagnostic Box | Full ($N=46$) Mean ± SD | Median [q10, q90] | No-GISS ($N=44$) | Ma11 ($N=11$) | Ma5 ($N=5$) |
|---|---:|---|---:|---:|---:|
| `Tstar_SPG_std` ($45\text{–}62^\circ\mathrm{N}, 50\text{–}15^\circ\mathrm{W}$) | $-0.636 \pm 1.132$ | $-0.469$ $[-1.575, +0.296]$ | $-0.446 \pm 0.683$ | $-0.392 \pm 0.547$ | $-0.383 \pm 0.395$ |
| `Tstar_WHSST_fan` ($45\text{–}60^\circ\mathrm{N}, 50\text{–}20^\circ\mathrm{W}$) | $-0.632 \pm 1.194$ | $-0.443$ $[-1.512, +0.336]$ | $-0.426 \pm 0.662$ | $-0.353 \pm 0.534$ | $-0.350 \pm 0.420$ |
| `Tstar_NAWH_box` ($48\text{–}60^\circ\mathrm{N}, 45\text{–}20^\circ\mathrm{W}$) | $-0.765 \pm 1.315$ | $-0.554$ $[-1.721, +0.325]$ | $-0.538 \pm 0.742$ | $-0.491 \pm 0.633$ | $-0.477 \pm 0.468$ |
| `Tstar_SPG_broad` ($45\text{–}65^\circ\mathrm{N}, 60\text{–}5^\circ\mathrm{W}$) | $-0.510 \pm 0.946$ | $-0.393$ $[-1.528, +0.312]$ | $-0.362 \pm 0.643$ | $-0.331 \pm 0.469$ | $-0.329 \pm 0.315$ |
| `Tstar_SPG_west` ($48\text{–}62^\circ\mathrm{N}, 55\text{–}30^\circ\mathrm{W}$) | $-0.512 \pm 1.123$ | $-0.392$ $[-1.479, +0.491]$ | $-0.330 \pm 0.716$ | $-0.255 \pm 0.523$ | $-0.265 \pm 0.365$ |
| `Tstar_SPG_east` ($50\text{–}62^\circ\mathrm{N}, 30\text{–}10^\circ\mathrm{W}$) | $-0.756 \pm 1.105$ | $-0.552$ $[-2.176, +0.279]$ | $-0.596 \pm 0.820$ | $-0.630 \pm 0.613$ | $-0.584 \pm 0.326$ |
| `Tstar_NA_subtrop` ($20\text{–}40^\circ\mathrm{N}, 70\text{–}15^\circ\mathrm{W}$) | $-0.150 \pm 0.225$ | $-0.123$ $[-0.437, +0.091]$ | $-0.126 \pm 0.196$ | $-0.152 \pm 0.158$ | $-0.172 \pm 0.079$ |
| `Tstar_NA_dipole` (`SPG_std` $-$ `subtrop`) | $-0.486 \pm 0.981$ | $-0.325$ $[-1.183, +0.359]$ | $-0.320 \pm 0.566$ | $-0.240 \pm 0.478$ | $-0.211 \pm 0.322$ |
| `Tstar_NA_full` ($20\text{–}65^\circ\mathrm{N}, 70\text{–}0^\circ\mathrm{W}$) | $-0.293 \pm 0.497$ | $-0.187$ $[-0.747, +0.162]$ | $-0.216 \pm 0.348$ | $-0.215 \pm 0.243$ | $-0.231 \pm 0.169$ |
| `Tstar_NA_min3x3` (peak hole on $2^\circ$ grid) | $-1.607 \pm 1.621$ | $-1.234$ $[-2.979, -0.227]$ | $-1.344 \pm 0.971$ | $-1.070 \pm 0.579$ | $-0.914 \pm 0.459$ |
| `NA_frac_Tstar_lt0` (fraction $T^*<0$) | $0.651 \pm 0.274$ | $0.682$ $[0.238, 0.950]$ | $0.638 \pm 0.273$ | $0.701 \pm 0.227$ | $0.787 \pm 0.165$ |
| `NA_frac_dSST_lt0` (abs. cooling in `NA_full`) | $0.146 \pm 0.179$ | $0.082$ $[0.000, 0.412]$ | $0.123 \pm 0.144$ | $0.110 \pm 0.128$ | $0.070 \pm 0.069$ |
| `SPG_frac_dSST_lt0` (abs. cooling in `SPG_broad`) | $0.297 \pm 0.305$ | $0.204$ $[0.000, 0.755]$ | $0.266 \pm 0.273$ | $0.247 \pm 0.249$ | $0.177 \pm 0.175$ |
| `Tstar_SPG_std_pi` (`piControl` baseline, $N=43$) | $-0.342 \pm 0.505$ | $-0.310$ $[-0.844, +0.190]$ | $-0.262 \pm 0.357$ | $-0.170 \pm 0.322$ | $-0.206 \pm 0.208$ |
| `dSST_SPG_std` [K] | $+1.061 \pm 2.472$ | $+0.943$ $[-1.429, +3.734]$ | $+1.351 \pm 2.101$ | $+1.827 \pm 2.557$ | $+1.564 \pm 1.790$ |

### 3.2 Gridpoint Spread Verification and Random-5 Null Test

With the pure-ocean mask (`oc_mask`), gridpoint RMS SD compares as follows:
- **Tropics ($40^\circ\mathrm{S}$–$40^\circ\mathrm{N}$):** $0.181$ (Full) $\to 0.155$ (Ma11) $\to \mathbf{0.086\ \mathrm{K\ K^{-1}}}$ (Ma5; $-52.6\%$ SD, $-77.5\%$ variance).
- **Subpolar gyre (`SPG_broad`):** $1.118$ (Full) $\to 0.812$ (No-GISS) $\to 0.544$ (Ma11) $\to \mathbf{0.378\ \mathrm{K\ K^{-1}}}$ (Ma5; still **4.42×** tropical RMS SD).
- **Full North Atlantic:** $0.749$ (Full) $\to \mathbf{0.262\ \mathrm{K\ K^{-1}}}$ (Ma5).
- **Global ($60^\circ\mathrm{S}$–$70^\circ\mathrm{N}$) maximum SD in Ma5:** **$0.832\ \mathrm{K\ K^{-1}}$ at $(67.0^\circ\mathrm{N}, 23.0^\circ\mathrm{W})$** (Denmark Strait / GIN Sea), reproducing Ma et al. (2026) Fig. 5B.

Crucially, drawing 20,000 random 5-model subsets tests whether Ma5's apparent SPG SD reduction ($0.395\ \mathrm{K\ K^{-1}}$) exceeds chance:
- Full $N=46$: random-5 median SD $= 0.703$, **$p = 0.116$**.
- No-GISS $N=44$: random-5 median SD $= 0.623$, **$p = 0.145$**.
- Ma11 $N=11$: random-5 median SD $= 0.545$, **$p = 0.121$**.

Thus the MODIS $\alpha$ filter does *not* provide a statistically significant reduction of SPG $T^*$ spread beyond random subsampling; it also excludes low-ECS outliers (`GISS`, `NorESM2`) and clusters in 3 families (`CNRM`, `GFDL`, `MetOffice`).

### 3.3 Why Ma5 Still Spans Nearly $1\ \mathrm{K\ K^{-1}}$

Inside Ma5, `T*_SPG_std` spans $-0.881$ to $+0.031\ \mathrm{K\ K^{-1}}$ (and absolute `dSST_SPG_std` spans **$-0.411$ to $+3.645\ \mathrm{K}$**, a 4.06 K range!) monotonically aligned with present-day subsurface stratification, sea ice, and ITCZ latitude:

| Ma5 Model (Family) | `T*_SPG_std` | `dSST` [K] | $\Delta T_{as}$ [K] | $R_{\mathrm{hal}}$ (0–500 m) | $\Delta\rho_{50\text{–}1000}$ | $\rho_0$ (`SPG_std`) | Mar SIC (`SPG_broad`) | Atl. ITCZ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `CNRM-ESM2-1` (CNRM) | $-0.881$ | $-0.411$ | $3.48$ | $0.359$ | $0.917$ | $1026.53$ | $2.45\%$ | $+0.20^\circ\mathrm{N}$ |
| `GFDL-CM4` (GFDL) | $-0.623$ | $+0.332$ | $2.83$ | $0.056$ | $0.586$ | $1027.07$ | $2.16\%$ | $+0.45^\circ\mathrm{N}$ |
| `CNRM-CM6-1` (CNRM) | $-0.438$ | $+1.024$ | $3.58$ | $0.494$ | $0.857$ | $1026.60$ | $3.54\%$ | $+0.32^\circ\mathrm{N}$ |
| `UKESM1-0-LL` (MetOffice) | $-0.002$ | $+3.230$ | $4.40$ | $0.759$ | $1.151$ | $1026.48$ | $8.49\%$ | $-1.19^\circ\mathrm{N}$ |
| `HadGEM3-GC31-LL` (MetOffice) | $+0.031$ | $+3.645$ | $4.75$ | $0.732$ | $1.116$ | $1026.46$ | $7.83\%$ | $-1.46^\circ\mathrm{N}$ |
| **WOA23 / HadISST / GPCP** | — | — | — | *$0.099$* | *$0.607$* | *$1026.82$* | *$4.03\%$* | *$+1.16^\circ\mathrm{N}$* |

The two MetOffice models share high haline stratification ($R_{\mathrm{hal}} \approx 0.73\text{–}0.76$), extensive March sea ice ($\sim 8\%$), and southward-biased Atlantic ITCZ ($-1.2^\circ$ to $-1.5^\circ\mathrm{N}$), producing near-zero $T^*$ and $+3.2$ to $+3.6\ \mathrm{K}$ warming, whereas `GFDL-CM4` and `CNRM-ESM2-1` are weakly/moderately stratified with less ice and produce strong relative cooling ($-0.62$ to $-0.88\ \mathrm{K\ K^{-1}}$).

---

## 4. Observable Emergent Constraints and Post-Selection Uncertainty

![Emergent constraints comparing stratification, surface density, sea ice, and ITCZ](fig2_emergent_constraints.png)

### 4.1 Fixed-Predictor Screening Hierarchy (`T*_SPG_std`)

As an initial screen across 19 process diagnostics and 61 observable candidates, we evaluate each fixed predictor via leave-one-out (`LOO`), leave-one-family-out (`LOFO`, 27 families), and leave-one-lineage-out (`Lin`, 18 lineages merging `CESM/CAM`, `UM/HadGEM`, and `ECHAM/MPI` cores), alongside family-averaged correlation (`fam`), `noG` correlation, Benjamini–Hochberg FDR $q$ (computed separately within each `(target, category)` group: 19 process and 61 observable tests per target; 560 total rows across 7 targets), and 10,000-shuffle permutation $p$-values (exact table in [`regression_table.csv`](results/regression_table.csv)). **These fixed-predictor scores do not account for choosing the top predictor out of 61 candidates; selection-aware nested CV and uncertainty are reported in §4.3.** For reference, global-560 BH-FDR $q$-values are even smaller for stratification (`log_sub_SPG_broad_0_500_drho`: $9.02\times 10^{-7}$; `log_sub_SPG_broad_50_1000_drho`: $3.48\times 10^{-6}$; `sub_SPG_std_0_500_R_hal`: $3.68\times 10^{-6}$; `itcz_atl_ann`: $4.34\times 10^{-2}$):

| Predictor | Cat. | $n$ | $r$ | $R^2$ | $\rho$ | `LOO` | `LOFO` (fixed) | `Lin` (fixed) | `noG` $r$ | `fam` $r$ | BH-FDR $q$ | 10k Perm $p$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dclt_SPG` | resp. | 42 | $-0.926$ | 0.857 | $-0.867$ | $+0.826$ | $+0.775$ | $+0.763$ | $-0.837$ | $-0.883$ | $1.69\times 10^{-17}$ | $<10^{-4}$ |
| `dpr_SPG_perK` | resp. | 46 | $+0.910$ | 0.829 | $+0.723$ | $+0.813$ | $+0.812$ | $+0.812$ | $+0.739$ | $+0.887$ | $1.69\times 10^{-17}$ | $<10^{-4}$ |
| `damoc26_perK` | resp. | 17 | $+0.867$ | 0.752 | $+0.944$ | $+0.622$ | $+0.443$ | $+0.441$ | $+0.895$ | $+0.900$ | $3.15\times 10^{-5}$ | $<10^{-4}$ |
| `dSSS_SPG_perK` | resp. | 38 | $+0.798$ | 0.636 | $+0.731$ | $+0.561$ | $+0.459$ | $+0.443$ | $+0.720$ | $+0.811$ | $1.27\times 10^{-8}$ | $<10^{-4}$ |
| `dtas_131` | denom. | 46 | $+0.552$ | 0.304 | $+0.570$ | $+0.207$ | $+0.094$ | $+0.057$ | $+0.523$ | $+0.545$ | $2.67\times 10^{-4}$ | $<10^{-4}$ |
| `damoc26` (unnorm.) | resp. | 17 | $+0.422$ | 0.178 | $+0.703$ | $+0.025$ | $-0.179$ | $-0.333$ | $+0.769$ | $+0.654$ | $1.45\times 10^{-1}$ | — |
| `lambda_net` | global | 40 | $+0.450$ | 0.203 | $+0.349$ | $+0.051$ | $-0.108$ | $-0.130$ | $+0.297$ | $+0.420$ | $6.73\times 10^{-3}$ | — |
| `log_sub_SPG_broad_0_500_drho` | obs. | 42 | $+0.722$ | 0.521 | $+0.787$ | $+0.416$ | $+0.370$ | $+0.361$ | $+0.681$ | $+0.753$ | $4.13\times 10^{-6}$ | — |
| `hist_mld_jfm_Lab_Sea` | obs.$^\dagger$ | 22 | $-0.707$ | 0.499 | $-0.729$ | $+0.354$ | $+0.293$ | $+0.323$ | $-0.707$ | $-0.807$ | $4.97\times 10^{-4}$ | $2.0\times 10^{-4}$ |
| `log_sub_SPG_broad_50_1000_drho` | obs. | 42 | $+0.690$ | 0.475 | $+0.734$ | $+0.378$ | $+0.336$ | $+0.311$ | $+0.644$ | $+0.725$ | $9.63\times 10^{-6}$ | $<10^{-4}$ |
| `sub_SPG_std_0_500_R_hal` | obs. | 42 | $+0.688$ | 0.474 | $+0.704$ | $+0.370$ | $+0.308$ | $+0.352$ | $+0.633$ | $+0.759$ | $9.63\times 10^{-6}$ | $<10^{-4}$ |
| `log_sub_SPG_std_0_500_drho` | obs. | 42 | $+0.681$ | 0.464 | $+0.785$ | $+0.355$ | $+0.294$ | $+0.263$ | $+0.651$ | $+0.713$ | $1.04\times 10^{-5}$ | $<10^{-4}$ |
| `sub_SPG_broad_0_500_dS` | obs. | 42 | $+0.637$ | 0.406 | $+0.753$ | $+0.297$ | $+0.266$ | $+0.269$ | $+0.658$ | $+0.673$ | $2.65\times 10^{-5}$ | — |
| `sub_SPG_std_0_500_dS` | obs. | 42 | $+0.632$ | 0.399 | $+0.762$ | $+0.303$ | $+0.273$ | $+0.259$ | $+0.657$ | $+0.673$ | $2.65\times 10^{-5}$ | $<10^{-4}$ |
| `sub_SPG_std_0_500_drho` (canon.) | obs. | 42 | $+0.624$ | 0.390 | $+0.785$ | $+0.253$ | $+0.223$ | $+0.205$ | $+0.639$ | $+0.634$ | $3.35\times 10^{-5}$ | $2.0\times 10^{-4}$ |
| `hist_rho_SPG_std` | obs. | 38 | $-0.597$ | 0.356 | $-0.685$ | $+0.163$ | $+0.126$ | $+0.101$ | $-0.606$ | $-0.607$ | $2.20\times 10^{-4}$ | $1.2\times 10^{-3}$ |
| `hist_sss_SPG_std` | obs. | 38 | $-0.594$ | 0.353 | $-0.700$ | $+0.200$ | $+0.159$ | $+0.171$ | $-0.609$ | $-0.637$ | $2.35\times 10^{-4}$ | — |
| `hist_rho_Lab_Sea` | obs. | 38 | $-0.584$ | 0.341 | $-0.687$ | $+0.159$ | $+0.122$ | $+0.132$ | $-0.591$ | $-0.615$ | $2.75\times 10^{-4}$ | — |
| `hist_rho_Irm_Sea` | obs. | 38 | $-0.551$ | 0.304 | $-0.629$ | $+0.146$ | $+0.111$ | $+0.155$ | $-0.530$ | $-0.573$ | $6.82\times 10^{-4}$ | $3.3\times 10^{-3}$ |
| `hist_sic_SPG_mar` | obs. | 42 | $+0.497$ | 0.247 | $+0.653$ | $+0.184$ | $+0.161$ | $+0.153$ | $+0.497$ | $+0.518$ | $1.50\times 10^{-3}$ | $1.6\times 10^{-3}$ |
| `hist_sst_SPG_std` | obs. | 42 | $-0.449$ | 0.201 | $-0.562$ | $+0.135$ | $+0.102$ | $+0.114$ | $-0.465$ | $-0.569$ | $5.03\times 10^{-3}$ | — |
| `itcz_atl_ann` | obs. | 44 | $-0.331$ | 0.109 | $-0.381$ | $+0.041$ | $+0.008$ | $-0.000$ | $-0.419$ | $-0.325$ | $4.12\times 10^{-2}$ | $2.72\times 10^{-2}$ |
| `pai_atl_ann` | obs. | 44 | $-0.227$ | 0.052 | $-0.256$ | $-0.028$ | $-0.067$ | $-0.108$ | $-0.311$ | $-0.222$ | $1.68\times 10^{-1}$ | $1.43\times 10^{-1}$ |
| `amoc26_hist` | obs. | 18 | $-0.531$ | 0.282 | $-0.391$ | $-0.002$ | $-0.035$ | $-0.026$ | $-0.411$ | $-0.565$ | $3.61\times 10^{-2}$ | $3.29\times 10^{-2}$ |

$^\dagger$No Argo/climatological `mlotst` observation file was downloaded in this study; `hist_mld_jfm_Lab_Sea` ($N=22$) is reported as a physical consistency diagnostic linking stratification directly to winter deep convection.

**Cross-target robustness:** Stratification correlates across every box/mode definition — `Tstar_WHSST_fan` (`log_sub_SPG_broad_0_500_drho`: $r=+0.737$, $R^2=0.543$), `Tstar_SPG_broad` (`R_hal`: $r=+0.711$, $R^2=0.505$), `Tstar_NA_PC1` (`R_hal`: $r=+0.719$, $R^2=0.516$), `Tstar_NA_dipole` (`log_sub_SPG_broad_0_500_drho`: $r=+0.728$, $R^2=0.530$), `Tstar_SPG_std_pi` ($r=+0.782$, $R^2=0.611$), and absolute `dSST_SPG_std` ($r=+0.818$, $R^2=0.669$).

### 4.2 Conditional-on-Fixed-Predictor Error Propagation and Extrapolation Checks

Before accounting for 61-candidate selection (§4.3), we propagate observational uncertainty $\sigma_x$ conditional on a fixed predictor using both **Bowman OLS predictive intervals** (penalizing extrapolation via $(x_{\mathrm{obs}} - \bar{x})^2 / S_{xx}$) and **bivariate normal (BVN) updating** ($k = \sigma_x^{\mathrm{mod},2} / (\sigma_x^{\mathrm{mod},2} + \sigma_x^2)$), cross-checked against 50,000 Monte Carlo draws and Student-$t_{N-2}$ tails (exact $t_{N-2}$ predictive SD `ols_t_sd` is $0.012\text{–}0.066\ \mathrm{K\ K^{-1}}$ wider than Gaussian `ols_sd`, e.g. $0.658$ vs. $0.646$ for `log_sub_SPG_broad_0_500_drho`). **For predictors selected post-hoc from the 61 candidates, the variance reductions below are conditional upper bounds; selection-aware values follow in §4.3.**

| Target & Predictor (Fixed) | $z_{\mathrm{obs}}$ (`>obs`) | Cond. BVN VR (`0.5× / 2.0× σ_x`) | Cond. OLS VR (`1×`) | Cond. No-GISS BVN (VR) | Cond. Family-Avg BVN ($N_{\mathrm{fam}}$, VR) |
|---|---:|---|---|---|---|
| **`Tstar_SPG_std`** (prior $-0.532\pm 0.867$, $N=42$) | | | | | |
| `log_sub_SPG_broad_0_500_drho` | $-0.97$ (83%) | +48.4% (+51.2% / +39.9%) | +44.6% | $-0.913\pm 0.515$ (+42.7%) | $N=24$: $-1.223\pm 0.635$ (+53.1%) |
| `log_sub_SPG_broad_50_1000_drho` | $-0.73$ (74%) | +44.3% (+46.7% / +36.8%) | +40.7% | $-0.784\pm 0.534$ (+38.4%) | $N=24$: $-1.032\pm 0.661$ (+49.2%) |
| `sub_SPG_std_0_500_drho` (canon.) | $-0.92$ (86%) | +38.0% (+38.7% / +35.3%) | +33.6% | $-0.858\pm 0.528$ (+39.7%) | $N=24$: $-1.078\pm 0.722$ (+39.4%) |
| `sub_SPG_std_0_500_R_hal` | $-1.93$ (95%) | +43.7% (+46.4% / +35.4%) | +35.7% | $-1.280\pm 0.542$ (+36.6%) | $N=24$: $-1.971\pm 0.638$ (+52.7%) |
| `sub_SPG_std_0_500_dS` | $-1.23$ (95%) | +39.3% (+39.8% / +37.5%) | +34.0% | $-1.010\pm 0.516$ (+42.4%) | $N=24$: $-1.335\pm 0.689$ (+44.8%) |
| `hist_rho_SPG_std` ($N=38$) | $+0.52$ (37%) | +34.4% (+35.3% / +31.1%) | +30.3% | $-0.685\pm 0.558$ (+35.4%) | $N=22$: $-0.911\pm 0.769$ (+35.8%) |
| `hist_sic_SPG_mar` ($N=42$) | $-0.39$ (45%) | +24.7% (+24.7% / +24.5%) | +20.6% | $-0.593\pm 0.602$ (+24.7%) | $N=25$: $-0.813\pm 0.798$ (+26.8%) |
| `itcz_atl_ann` ($N=44$) | $+1.56$ (0%) | +10.9% (+10.9% / +10.7%) | +1.5% | $-0.895\pm 0.627$ (+17.4%) | $N=26$: $-1.014\pm 0.871$ (+10.5%) |
| `amoc26_hist` ($N=18$, sens. only) | $-1.42$ (89%) | +23.6% (+26.9% / +15.7%) | +4.0% | $-0.301\pm 0.737$ (+13.9%) | $N=11$: $-0.287\pm 1.001$ (+28.2%) |
| **`Tstar_SPG_std_pi`** (prior $-0.289\pm 0.419$, $N=40$) | | | | | |
| `log_sub_SPG_broad_0_500_drho` | $-0.93$ (83%) | +56.8% (+60.0% / +47.0%) | +53.5% | $-0.499\pm 0.237$ (+52.2%) | $N=24$: $-0.616\pm 0.267$ (+63.2%) |
| `log_sub_SPG_broad_50_1000_drho` | $-0.68$ (74%) | +54.4% (+57.4% / +45.2%) | +51.4% | $-0.433\pm 0.243$ (+50.1%) | $N=24$: $-0.524\pm 0.272$ (+61.9%) |
| `sub_SPG_std_0_500_drho` (canon.) | $-0.88$ (86%) | +49.3% (+50.3% / +45.9%) | +45.7% | $-0.479\pm 0.236$ (+52.7%) | $N=24$: $-0.559\pm 0.301$ (+53.4%) |
| `sub_SPG_std_0_500_R_hal` | $-1.89$ (95%) | +48.7% (+51.6% / +39.8%) | +41.3% | $-0.692\pm 0.261$ (+42.0%) | $N=24$: $-0.956\pm 0.297$ (+54.7%) |
| `hist_rho_SPG_std` ($N=37$) | $+0.51$ (37%) | +44.0% (+45.2% / +39.9%) | +40.5% | $-0.373\pm 0.256$ (+46.2%) | $N=22$: $-0.457\pm 0.330$ (+46.6%) |
| **`dSST_SPG_std`** (prior $+1.191\pm 2.291\ \mathrm{K}$, $N=42$) | | | | | |
| `sub_SPG_broad_50_1000_drho` (lin.) | $-0.76$ (74%) | +65.7% (+67.5% / +59.5%) | +63.6% | $-0.011\pm 1.244$ (+64.9%) | $N=24$: $-0.371\pm 1.244$ (+74.3%) |
| `log_sub_SPG_broad_50_1000_drho` | $-0.73$ (74%) | +62.3% (+65.7% / +51.8%) | +59.9% | $+0.071\pm 1.368$ (+57.6%) | $N=24$: $-0.290\pm 1.329$ (+70.7%) |
| `log_sub_SPG_broad_0_500_drho` | $-0.97$ (83%) | +62.1% (+65.6% / +51.2%) | +59.3% | $-0.317\pm 1.378$ (+56.9%) | $N=24$: $-0.825\pm 1.324$ (+70.9%) |
| `hist_rho_SPG_std` ($N=38$) | $+0.52$ (37%) | +54.4% (+55.9% / +49.2%) | +51.6% | $+0.493\pm 1.447$ (+53.5%) | $N=22$: $+0.040\pm 1.461$ (+65.9%) |

**Extrapolation caution:** Only 17%–26% of CMIP6 models are as weakly stratified as WOA23 in `SPG_broad` (`z_obs = -0.97` for 0–500 m, `-0.73` for 50–1000 m), and only 5% match `R_hal` in `SPG_std` (`z_obs = -1.93`). Consequently, `R_hal` incurs an 8.0-percentage-point conditional OLS extrapolation penalty relative to BVN (+35.7% vs. +43.7%) and pulls the posterior mean sharply negative ($-1.60$ to $-1.69\ \mathrm{K\ K^{-1}}$). Notably, our conditional `hist_rho_SPG_std` variance reduction (34.4% BVN, 30.3% OLS on `T*`; 54.4% on `dSST`) aligns qualitatively with Park & Yeh (2024)'s reported ~39% surface-density reduction under SSP5-8.5.

### 4.3 Post-Selection Bias, Nested Cross-Validation, and Selection-Aware Uncertainty

![Selection-bias audit: nested 61-candidate CV, selection-aware variance reduction, and out-of-sample 90% PI empirical coverage](fig5_selection_bias_nested_cv.png)

Because `log_sub_SPG_broad_0_500_drho` was selected as the top-scoring predictor among 61 observable candidates evaluated on the same CMIP6 models, both its fixed-predictor LOFO $R^2$ (`+0.370`) and its conditional BVN/OLS variance reduction (`+48.4%` / `+44.6%`) suffer from **post-selection optimism**. To quantify true out-of-sample skill and selection-aware predictive uncertainty, [`analyze_pc013838.py`](analyze_pc013838.py) runs a strict **nested outer cross-validation** across all 61 observable candidates (imputing training-fold predictor means where a candidate has missing models so every candidate is evaluated on identical outer folds; we also check complete-case `subset` LOFO scoring). Inside each outer training fold (leaving out one institution family or one shared-core lineage), we evaluate five selection/regularization strategies using training-fold data only:

1. **`Nested argmax(LOFO)`**: chooses the single candidate maximizing inner leave-one-family-out $R^2$ (directly repeating the post-hoc selection rule).
2. **`Nested argmax(R²)`**: chooses the single candidate maximizing training-fold in-sample $R^2$.
3. **Parameter-free `Nested BIC-BMA`** (Raftery 1995): weights all 61 candidates by $w_j \propto \exp(-\tfrac{1}{2}\Delta\mathrm{BIC}_j)$ where $\mathrm{BIC}_j = n\ln(\mathrm{RSS}_j/n) + 2\ln n$.
4. **Parameter-free `Nested LOFO-pos avg`**: averages all candidates with positive inner-LOFO skill using $w_j \propto \max(0, R^2_{\mathrm{LOFO},j})$.
5. **`Nested Ridge`**: standardizes all 61 predictors inside the training fold and selects the $L_2$ penalty $\alpha \in \{1, 3, 10, 30, 100, 300, 1000\}$ by inner family-CV.

#### Table 4.3a: Out-of-Sample Nested Cross-Validation Across All 61 Observable Candidates

| Target & Regime | $N$ ($G$) | Fixed Winner LOFO $R^2$ | `argmax(LOFO)` $R^2$ (RMSE) | `argmax(R²)` $R^2$ (RMSE) | `BIC-BMA` $R^2$ (RMSE) | `LOFO-pos avg` $R^2$ (RMSE) | `Nested Ridge` $R^2$ (RMSE) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`Tstar_SPG_std`** | | | | | | | |
| `sub42` family (24 fam.) | 42 (24) | +0.370 | **+0.145** (0.793) | +0.284 (0.725) | +0.198 (0.767) | **+0.310** (0.712) | +0.149 (0.790) |
| `nogiss41` family (24 fam.) | 41 (24) | +0.327 | **+0.000** (0.672)$^*$ | +0.109 (0.635) | +0.188 (0.606) | **+0.327** (0.552) | **+0.333** (0.549) |
| `sub42` lineage (16 lin.) | 42 (16) | +0.361 | -0.083 (0.892) | +0.175 (0.778) | +0.095 (0.815) | +0.326 (0.703) | +0.149 (0.790) |
| `nogiss41` lineage (16 lin.) | 41 (16) | +0.270 | +0.051 (0.655) | +0.120 (0.631) | +0.164 (0.615) | +0.304 (0.561) | +0.351 (0.541) |
| `all46` family (27 fam.) | 46 (27) | +0.168 | -0.084 (1.166) | -0.018 (1.130) | -0.020 (1.131) | +0.136 (1.041) | +0.059 (1.086) |
| `nogiss44` family (27 fam.) | 44 (27) | +0.298 | -0.003 (0.676) | +0.097 (0.642) | +0.176 (0.613) | +0.298 (0.566) | +0.324 (0.555) |
| **`Tstar_SPG_std_pi`** | | | | | | | |
| `sub42` family (24 fam.) | 40 (24) | +0.494 | **+0.358** (0.331) | +0.362 (0.330) | +0.366 (0.329) | **+0.463** (0.303) | +0.363 (0.330) |
| `nogiss41` family (24 fam.) | 39 (24) | +0.476 | **+0.334** (0.276) | +0.308 (0.282) | +0.407 (0.261) | **+0.516** (0.236) | **+0.566** (0.223) |
| `sub42` lineage (16 lin.) | 40 (16) | +0.474 | +0.143 (0.383) | +0.143 (0.383) | +0.236 (0.361) | +0.454 (0.305) | +0.369 (0.328) |
| `nogiss41` lineage (16 lin.) | 39 (16) | +0.430 | +0.374 (0.268) | +0.285 (0.287) | +0.371 (0.269) | +0.496 (0.240) | +0.561 (0.224) |
| **`dSST_SPG_std`** [K] | | | | | | | |
| `sub42` family (24 fam.) | 42 (24) | +0.587 | **+0.552** (1.516) | +0.516 (1.575) | +0.527 (1.556) | **+0.553** (1.513) | +0.511 (1.583) |
| `nogiss41` family (24 fam.) | 41 (24) | +0.520 | **+0.495** (1.474) | +0.495 (1.474) | +0.531 (1.420) | **+0.533** (1.418) | **+0.563** (1.372) |
| `sub42` lineage (16 lin.) | 42 (16) | +0.577 | +0.540 (1.535) | +0.448 (1.682) | +0.515 (1.577) | +0.557 (1.507) | +0.511 (1.582) |
| `nogiss41` lineage (16 lin.) | 41 (16) | +0.493 | +0.437 (1.556) | +0.437 (1.556) | +0.503 (1.462) | +0.527 (1.426) | +0.531 (1.420) |

$^*$Under strict non-imputed subset-LOFO scoring inside the inner loop, `nogiss41` `argmax(LOFO)` is `-0.097` (and `all46` is `+0.179`). Fixed-winner column lists fixed-predictor LOFO $R^2$ of `log_sub_SPG_broad_0_500_drho` (`sub_SPG_broad_50_1000_drho` is `+0.590` / `+0.583` for `dSST_SPG_std`).

**Diagnosis of fold switching on `Tstar_SPG_std`:**
- In `sub42` ($N=42$), inner `argmax(LOFO)` picks `log_sub_SPG_broad_0_500_drho` in **21 of 24 folds** and switches in only **3 folds** (`GISS` $\to$ `sub_SPG_std_0_500_dS`, `INM` $\to$ `log_sub_SPG_broad_50_1000_drho`, `NCAR-CESM` $\to$ `sub_SPG_std_0_500_R_hal`). Yet those 3 switches nearly double their combined outer SSE from `7.232` to `14.202`, accounting for the entire drop from `+0.370` to `+0.145`.
- In `nogiss41` ($N=41$), removing `GISS-E2-1-G` leaves multiple collinear stratification variants nearly tied in inner-LOFO score ($\approx 0.26\text{–}0.33$), causing hard `argmax(LOFO)` to switch away in **14 of 24 folds** (10× `log_sub_SPG_broad_0_500_drho`, 6× `sub_SPG_std_0_500_dS`, 4× `sub_SPG_std_50_1000_drho`, 2× `sub_SPG_std_50_1000_R_hal`, 1× `sub_SPG_broad_0_500_dS`, 1× `sub_SPG_broad_50_1000_drho`). Notice that **all 24/24 folds still pick a subsurface stratification metric** — zero non-stratification predictors ever win — yet winner-take-all instability raises outer SSE on the 14 switched folds from `6.811` to `12.865`, driving `argmax(LOFO)` $R^2$ to `+0.000`.
- Replacing hard winner-take-all selection with parameter-free model averaging (`LOFO-pos avg` or `BIC-BMA`) or `Nested Ridge` eliminates this switching noise while retaining every step of the 61-candidate search inside the outer CV loop, recovering nested LOFO $R^2 = +0.198$ to $+0.310$ ($N=42$) and $+0.188$ to $+0.333$ (`nogiss41`).

#### Table 4.3b: Selection-Aware Observational Constraints (`obs48`: Exact 48 Directly Observed Candidates)

To propagate post-selection uncertainty to real-world observations (excluding the 13 candidates without observational benchmarks: 5 `mlotst`, 6 `amoc*`, `a4_y1_rho_SPG`, `hist_tauu_NA_west`), we calibrate predictive variance using outer nested-LOFO MSE ($\mathrm{MSE}_{\mathrm{nested}}$) rather than optimistic in-sample residual variance $s_f^2$, adding between-model predictive variance (for model averages) and observational error variance (bounding correlated observational errors via worst-case $(\sum_j w_j |b_j| \sigma_{x,j})^2$ for model averages and within-dataset $\sum_d (\sum_{j\in d} |w_j b_j| \sigma_{x,j})^2$ across WOA23, ERSSTv5, HadISST, and GPCP for Ridge). We also run a 2,000-draw **family-cluster bootstrap** re-selecting the best predictor among all 48 candidates inside every resampled ensemble, and report **pre-specified** LOFO-calibrated baselines that avoid 61-candidate tuning:

| Target & Method (`obs48`) | `sub42` Nested $R^2$ | `sub42` Mean ± SD (VR%) | `sub42` 90% CI | `nogiss41` Nested $R^2$ | `nogiss41` Mean ± SD (VR%) | `nogiss41` 90% CI |
|---|---:|---|---|---:|---|---|
| **`Tstar_SPG_std`** (prior $-0.532\pm 0.867$ / noG $-0.447\pm 0.681$) | | | | | | |
| `argmax(LOFO)`-cal. OLS | +0.145 | $-1.141 \pm 0.830$ (**+8.4%**) | $[-2.506, +0.225]$ | +0.000 | $-0.953 \pm 0.704$ (**-7.0%**) | $[-2.111, +0.205]$ |
| `argmax(LOFO)`-cal. BVN | +0.145 | $-1.097 \pm 0.807$ (**+13.4%**) | $[-2.425, +0.230]$ | +0.000 | $-0.913 \pm 0.680$ (**+0.0%**) | $[-2.032, +0.207]$ |
| `argmax(R²)`-cal. OLS | +0.284 | $-1.141 \pm 0.763$ (+22.7%) | $[-2.395, +0.114]$ | +0.109 | $-0.953 \pm 0.666$ (+4.1%) | $[-2.049, +0.143]$ |
| `BIC-BMA (48)` (param.-free) | +0.198 | **$-1.195 \pm 0.813$ (+12.1%)** | $[-2.533, +0.143]$ | +0.189 | **$-0.951 \pm 0.629$ (+14.6%)** | $[-1.986, +0.083]$ |
| `LOFO-pos avg (48)` (param.-free) | +0.317 | **$-1.127 \pm 0.777$ (+19.7%)** | $[-2.406, +0.152]$ | +0.332 | **$-0.900 \pm 0.596$ (+23.3%)** | $[-1.880, +0.080]$ |
| `Nested Ridge (48)` (corr. obs bd) | +0.321 | $-1.590 \pm 0.874$ (-1.6%)$^\dagger$ | $[-3.028, -0.152]$ | +0.370 | $-1.211 \pm 0.548$ (+35.1%)$^\dagger$ | $[-2.112, -0.309]$ |
| `Fam-Cluster Boot (B=2000)` | +0.032$^\ddagger$ | $-1.453 \pm 1.016$ (-37.2%) | $[-3.200, +0.199]$ | -0.005$^\ddagger$ | $-1.107 \pm 0.795$ (-36.5%) | $[-2.466, +0.174]$ |
| *Pre-spec. `sub_SPG_std_0_500_drho`* | +0.223 | $-1.032 \pm 0.777$ (+19.7%) | $[-2.310, +0.246]$ | +0.263 | $-0.869 \pm 0.595$ (+23.5%) | $[-1.848, +0.110]$ |
| **`Tstar_SPG_std_pi`** (prior $-0.289\pm 0.419$ / noG $-0.251\pm 0.343$) | | | | | | |
| `argmax(LOFO)`-cal. OLS | +0.358 | **$-0.593 \pm 0.351$ (+29.7%)** | $[-1.170, -0.015]$ | +0.334 | **$-0.520 \pm 0.294$ (+26.6%)** | $[-1.004, -0.037]$ |
| `BIC-BMA (48)` (param.-free) | +0.366 | **$-0.579 \pm 0.345$ (+32.2%)** | $[-1.146, -0.012]$ | +0.407 | **$-0.533 \pm 0.270$ (+38.3%)** | $[-0.976, -0.089]$ |
| `LOFO-pos avg (48)` (param.-free) | +0.471 | **$-0.564 \pm 0.338$ (+34.7%)** | $[-1.120, -0.007]$ | +0.522 | **$-0.479 \pm 0.264$ (+40.9%)** | $[-0.914, -0.045]$ |
| `Fam-Cluster Boot (B=2000)` | +0.240$^\ddagger$ | $-0.688 \pm 0.447$ (-13.9%) | $[-1.473, +0.004]$ | +0.291$^\ddagger$ | $-0.551 \pm 0.320$ (+13.0%) | $[-1.105, -0.040]$ |
| *Pre-spec. `sub_SPG_std_0_500_drho`* | +0.382 | $-0.552 \pm 0.336$ (+35.7%) | $[-1.104, +0.000]$ | +0.457 | $-0.485 \pm 0.259$ (+43.1%) | $[-0.911, -0.059]$ |
| **`dSST_SPG_std`** [K] (prior $+1.191\pm 2.291$ / noG $+1.342\pm 2.100$) | | | | | | |
| `argmax(LOFO)`-cal. OLS | +0.552 | **$-0.247 \pm 1.586$ (+52.1%)** | $[-2.856, +2.363]$ | +0.495 | **$-0.062 \pm 1.542$ (+46.1%)** | $[-2.598, +2.474]$ |
| `BIC-BMA (48)` (param.-free) | +0.527 | **$-0.331 \pm 1.619$ (+50.1%)** | $[-2.994, +2.332]$ | +0.531 | **$-0.106 \pm 1.462$ (+51.5%)** | $[-2.511, +2.299]$ |
| `LOFO-pos avg (48)` (param.-free) | +0.559 | **$-0.280 \pm 1.661$ (+47.4%)** | $[-3.012, +2.453]$ | +0.539 | **$-0.022 \pm 1.538$ (+46.4%)** | $[-2.551, +2.508]$ |
| `Fam-Cluster Boot (B=2000)` | +0.474$^\ddagger$ | $-0.532 \pm 1.795$ (+38.6%) | $[-3.539, +2.339]$ | +0.453$^\ddagger$ | $-0.333 \pm 1.669$ (+36.8%) | $[-3.149, +2.333]$ |
| *Pre-spec. `sub_SPG_std_0_500_drho`* | +0.573 | $-0.510 \pm 1.541$ (+54.8%) | $[-3.044, +2.024]$ | +0.583 | $-0.297 \pm 1.399$ (+55.6%) | $[-2.598, +2.004]$ |

$^\dagger$Under independent observational errors, `Nested Ridge (48)` gives SD $= 0.723$ (`+30.4%` VR, `sub42`) and $0.535$ (`+38.3%` VR, `nogiss41`), but its multivariate mean shifts strongly negative ($-1.59$ / $-1.21\ \mathrm{K\ K^{-1}}$) via tail extrapolation across collinear WOA23 variables. $^\ddagger$Out-of-bag median $R^2$. Note: in Table 4.3a, predictors with $n < 42$ use training-fold mean imputation so all 61 candidates are scored on identical outer folds; pre-specified baselines in Table 4.3b use complete-case LOFO (`hist_rho_SPG_std`: $N=38$, LOFO $+0.126$ vs. imputed $+0.117$).

**Three conclusions follow directly from this audit:**
1. **The previous 48.4% headline variance reduction on `T*_SPG_std` is withdrawn.** Once 61-candidate selection is accounted for, the realistic variance reduction on Ma et al.'s `T*_SPG_std` is **modest (~8–20% for $N=42$, and -7% to +23% without GISS)** depending on whether hard winner-take-all selection or parameter-free model averaging is used, and **every non-extrapolated 90% interval spans zero**.
2. **The physical stratification constraint is nevertheless genuine, not an artifact of data mining.** Removing years 1–10 baseline noise (`T*_SPG_std_pi`) restores selection-aware variance reduction to **27–41%** with strictly negative 90% CIs, and removing the global-warming denominator (`dSST_SPG_std`) yields **46–53%** selection-aware variance reduction (and **37–39%** even under 2,000-draw hard-reselection bootstrap).
3. **Model averaging outperforms winner-take-all selection among collinear stratification metrics.** Hard `argmax(LOFO)` suffers severe selection variance among nearly tied boxes/depths without `GISS-E2-1-G` (`+0.000`), whereas parameter-free `LOFO-pos avg` (`+0.327`) and `BIC-BMA` (`+0.188`) stabilize predictions without introducing tunable hyperparameters.

#### Multiplicity-Adjusted Permutation Significance, Out-of-Sample Calibration, and Cross-Box Robustness

Three additional diagnostics in `selection_aware_analysis` corroborate these conclusions without touching held-out test folds:

- **Westfall–Young 61-candidate family-exact permutation test (`B=1,000`):** Permuting the 24 independent institution-family means (`exact_24fam`, strictly exchangeable under unequal family sizes) across all 61 observable candidates confirms that the underlying stratification signal strongly exceeds chance even after accounting for full 61-candidate multiplicity:
  - `Tstar_SPG_std` (`sub42` / `nogiss41`): `max_61 R²` $= 0.609$ ($p=0.0020$; 95th-pct null $0.363$) / $0.574$ ($p=0.0040$; null $0.346$); `max_61 LOO` $= 0.498$ ($p=0.0020$) / $0.496$ ($p=0.0040$); nested `BIC-BMA` $= +0.350$ ($p=0.0040$) / $+0.383$ ($p=0.0030$); nested `LOO-pos` $= +0.422$ ($p=0.0010$) / $+0.443$ ($p=0.0020$). On full-$N$ LOFO permutations (`full_N_lofo`), hard `argmax(LOFO)` loses significance without GISS (`+0.000`, $p=0.145$), whereas `BIC-BMA` ($p=0.0040$) and `LOFO-pos` ($p=0.0010$) remain highly significant.
  - `Tstar_SPG_std_pi` and `dSST_SPG_std`: all five statistics — including hard `argmax(LOFO)` — achieve $p \le 0.0050$ (`max_61 R²` $p = 0.0010$).
- **Strictly out-of-sample 90% predictive interval calibration & proper scoring (`out_of_sample_calibration_audit`, zero test-fold leakage):** Evaluating predictive distributions strictly out-of-sample on held-out families (calibrating selection-aware MSE via inner nested CV inside each training fold only) demonstrates why naive unadjusted intervals fail and confirms that selection-aware intervals are well-calibrated:

| Target & Subset (Nominal 90% Cov.) | Unconstrained Prior (`cov90` / `CRPSS` / `NLL`) | Naive Post-Hoc BVN (`cov90` / `CRPSS` / `NLL`) | Sel-Aware `argmax(LOFO)` (`cov90` / `CRPSS` / `NLL`) | Sel-Aware `BIC-BMA` (`cov90` / `CRPSS` / `NLL`) | Sel-Aware `LOFO-pos` (`cov90` / `CRPSS` / `NLL`) |
|---|---|---|---|---|---|
| `Tstar_SPG_std` (`sub42`, $N=42$) | 95.2% / +0.000 / +1.452 | 85.7% / +0.106 / +1.418 | **90.5%** / +0.094 / +1.308 | **90.5%** / +0.113 / +1.270 | **95.2%** / **+0.203** / **+1.160** |
| `Tstar_SPG_std` (`nogiss41`, $N=41$) | 90.2% / +0.000 / +1.131 | **78.0%** / +0.014 / **+1.240**$^*$ | **90.2%** / +0.021 / +1.122 | **87.8%** / +0.133 / +1.005 | **87.8%** / **+0.212** / **+0.928** |
| `Tstar_SPG_std_pi` (`sub42`, $N=40$) | 90.0% / +0.000 / +0.693 | 85.0% / +0.249 / +0.554 | 87.5% / +0.228 / +0.458 | 87.5% / +0.230 / +0.463 | **95.0%** / **+0.301** / **+0.329** |
| `Tstar_SPG_std_pi` (`nogiss41`, $N=39$) | 87.2% / +0.000 / +0.403 | 82.1% / +0.213 / +0.295 | 84.6% / +0.216 / +0.212 | **87.2%** / +0.262 / +0.151 | **89.7%** / **+0.324** / **+0.086** |
| `dSST_SPG_std` (`sub42`, $N=42$) | 90.5% / +0.000 / +2.322 | 85.7% / +0.356 / +1.940 | **90.5%** / **+0.356** / **+1.887** | **90.5%** / +0.334 / +1.940 | **92.9%** / +0.342 / +1.903 |
| `dSST_SPG_std` (`nogiss41`, $N=41$) | 87.8% / +0.000 / +2.223 | **78.0%** / +0.322 / +1.925 | **90.2%** / +0.324 / +1.842 | **90.2%** / **+0.341** / **+1.804** | **92.7%** / +0.328 / +1.852 |

  $^*$On `nogiss41` `Tstar_SPG_std`, naive post-hoc BVN (and OLS: `78.0%`, `NLL = +1.180`) severely undercovers nominal 90% intervals (`32/41`) and scores **worse** than the unconstrained prior on Gaussian NLL (`+1.240` vs. `+1.131`), whereas selection-aware `BIC-BMA` and `LOFO-pos` restore near-nominal coverage (`87.8%–95.2%`) and cut CRPS by **13%–21%** (`T*`), **23%–32%** (`T*_pi`), and **33%–36%** (`dSST`).
- **Cross-box nested 61-candidate CV (`cross_box_nested_cv_61`):** The same hard-selection vs. model-averaging pattern holds across alternative North Atlantic pattern definitions: on Fan et al. (2026)'s exact `Tstar_WHSST_fan` box, nested `argmax(LOFO)` is `+0.241` (`sub42`) / `+0.203` (`nogiss41`), `BIC-BMA` is `+0.285` / `+0.259`, and `LOFO-pos` is `+0.309` / `+0.353`; on the leading 70.8% EOF `Tstar_NA_PC1`, nested `argmax(LOFO)` drops to `+0.154` / `+0.004` while `BIC-BMA` (`+0.170` / `+0.214`) and `LOFO-pos` (`+0.295` / `+0.310`) remain positive.

---

## 5. Process Attribution, Collinearity, and the Ferster Sign Nuance

![AMOC mediation, Ferster sensitivity test, cloud coupling, and selection-aware vs conditional intervals](fig3_amoc_and_processes.png)

### 5.1 Dynamical Pathway (`ΔAMOC₂₆/Δtas`, Salinity, Clouds, and Global-Mean Denominator)

- **AMOC normalization is decisive.** Across 17 models with verified Atlantic `msftmz`, $\Delta\mathrm{AMOC}_{26}/\Delta T_{as}$ achieves $R^2 = 0.752$ ($r=+0.867$, $\rho=+0.944$, `LOO` $+0.622$, `LOFO` $+0.443$, `noG` $R^2=0.802$, `fam` $r=+0.900$), whereas unnormalized $\Delta\mathrm{AMOC}_{26}$ yields only $R^2 = 0.178$ ($p=0.092$; rising to $R^2=0.592$ without `GISS`). This reflects the denominator effect: `dtas_131` itself correlates with `T*_SPG_std` ($r=+0.552$, $R^2=0.304$), and once `dtas_131` is controlled, global net feedback `lambda_net` vanishes ($r_p = -0.085$, $p=0.600$). Conversely, conditioning on `dtas_131` leaves `R_hal` ($r_p = +0.695$, $p=3.2\times 10^{-7}$), `log_sub_SPG_broad_50_1000_drho` ($r_p = +0.547$, $p=1.8\times 10^{-4}$), and `damoc26_perK` ($r_p = +0.797$, $p=1.3\times 10^{-4}$) strongly significant.
- **Subpolar freshening is mediated by AMOC.** While `dSSS_SPG_perK` correlates strongly with `T*_SPG_std` ($r=+0.798$, $R^2=0.636$), its partial correlation conditioned on `damoc26_perK` ($n=17$) collapses to **$r_p = +0.012$ ($p=0.964$)**.
- **Stratification retains direct explanatory power beyond AMOC.** Conditioned on `damoc26_perK` ($n=16$), `log_sub_SPG_broad_50_1000_drho` retains **$r_p = +0.627$ ($p=0.0094$)**, whereas `hist_rho_Irm_Sea` ($-0.330, p=0.213$), `hist_sic_SPG_mar` ($+0.321, p=0.243$), and `itcz_atl_ann` ($+0.131, p=0.628$) are insignificant. Conditioned on `R_hal`, `log_sub_SPG_broad_50_1000_drho` still retains $r_p = +0.474$ ($p=0.0015$), while `hist_rho_Irm_Sea` ($-0.189, p=0.256$) and `itcz_atl_ann` ($-0.160, p=0.316$) drop out.
- **Local clouds and precipitation amplify the cooling.** Both `dclt_SPG` ($r=-0.926$, $R^2=0.857$; $r_p = -0.902$ given `damoc26_perK`) and `dpr_SPG_perK` ($r=+0.910$, $R^2=0.829$; $r_p = +0.934$ given `damoc26_perK`) co-vary tightly with `T*_SPG_std` as coupled atmospheric responses (not observable pre-warming constraints). Physically, enhanced relative cooling stabilizes the atmospheric boundary layer, increases low/total cloud cover, and suppresses precipitation — feeding back on the pattern.

### 5.2 Multivariate Ridge Cross-Validation and Collinearity

Combining small predictor subsets adds only modest out-of-sample skill over univariate stratification because subsurface and surface variables are collinear (VIFs 1.8–6.7):

| Model Specification | $N$ | Features (VIF range) | In-sample OLS $R^2$ | Best Ridge $\alpha$ | `LOO` $R^2$ | `LOFO` $R^2$ | `Lin` $R^2$ |
|---|---:|---|---:|---:|---:|---:|---:|
| `strat_only_3` (all) | 42 | `R_hal`, `ln Δρ_50-1000`, `dS_0-500` (3.0–5.8) | 0.619 | 3.0 | **+0.484** | **+0.432** | **+0.447** |
| `strat_only_3` (`noG`) | 41 | same (3.1–6.7) | 0.530 | 10.0 | +0.444 | +0.396 | +0.378 |
| `non_strat_4` (all=`noG`) | 35 | `ρ₀_Irm`, `SST_djfm`, `SIC_mar`, `ITCZ` (1.05–4.4) | 0.492 | 30.0 | +0.356 | +0.313 | +0.333 |
| `core_6` (all=`noG`) | 35 | `R_hal`, `ln Δρ_50-1000`, `ρ₀_Irm`, `SIC_mar`, `ITCZ`, `τu` (1.45–2.7) | 0.612 | 30.0 | +0.466 | +0.416 | +0.420 |

Adding `ρ₀_Irm`, `SIC_mar`, `ITCZ`, and `τu` on top of subsurface stratification (`core_6` vs. `strat_only_3`) does **not** improve cross-validated skill (`LOFO` $+0.416$ vs. $+0.432$). Note that selecting `strat_only_3` features and the best Ridge $\alpha$ from CV scores carries selection optimism (compare the fully nested 61-predictor Ridge scores in Table 4.3a: `+0.149` for `sub42`, `+0.333` for `nogiss41`), and `non_strat_4` / `core_6` exclude both extreme GISS models automatically because `hist_sic_SPG_mar` is missing for them.

### 5.3 AMOC–SST Sensitivity Test (Comparison with Ferster et al. 2026 Abstract)

Across the 16 models with both subsurface stratification and verified `abrupt-4xCO2` AMOC, we compute cooling-per-Sv sensitivities (`T*_SPG_std / (ΔAMOC₂₆/Δtas)` and `dSST_SPG_std / ΔAMOC₂₆`):

- `sub_SPG_std_0_500_drho` vs. `sens_Tstar_per_SvK`: **$r = -0.844$ ($p=3.96\times 10^{-5}$)**, $\rho=-0.847$, `noG` $r=-0.828$ (log $\Delta\rho$: $r=-0.883, p=5.8\times 10^{-6}$).
- `sub_SPG_std_0_500_R_hal` vs. `sens_dSST_per_Sv`: **$r = -0.711$ ($p=0.00201$)**, $\rho=-0.650$, `noG` $r=-0.651$; vs. `sens_Tstar_per_SvK`: $r=-0.687$ ($p=0.00331$).
- `sub_SPG_std_0_500_R_hal` vs. unnormalized `damoc26`: **$r = +0.775$ ($p=4.2\times 10^{-4}$)**, `noG` $r=+0.760$ (higher $R_{\mathrm{hal}} \to$ *weaker* AMOC collapse, i.e., less negative `damoc26`, and warmer SPG).
- **Outlier check ($n=14$ and $n=13$):** The cooling-per-Sv correlation persists after dropping both `GISS-E2-1-G` and `E3SM-1-0` ($n=14$: $\Delta\rho_{0\text{–}500}$ vs. `sens_Tstar_per_SvK`, $r=-0.835, p=0.0002$; $R_{\mathrm{hal}}$ vs. `sens_dSST_per_Sv`, $r=-0.588, p=0.027$) and even restricting strictly to cooling-hole models ($T^* < 0$, $n=13$: $r=-0.788, p=0.0014$; $R_{\mathrm{hal}}$ vs. `sens_dSST_per_Sv`, $r=-0.637, p=0.019$). By contrast, $R_{\mathrm{hal}}$ vs. `damoc26_perK` weakens at $n=14$ ($r=+0.428, p=0.127$).

**Important sign-difference caveat:** In our `abrupt-4xCO2` 0–500 m box-mean diagnostic, **weakly stratified / thermally controlled (low $R_{\mathrm{hal}}$) models** exhibit *stronger* winter Labrador Sea convection (`hist_mld_jfm_Lab_Sea`: $r=-0.707$ with `T*`), *larger* AMOC weakening per K, *stronger* warming holes, and *greater* cooling sensitivity per Sv. This appears opposite in sign to the abstract wording of Ferster et al. (2026) ("only models with a salinity-dominated..." in 22 CMIP6 SSP5-8.5 western SPG runs). Because the Ferster et al. ESSOAr PDF returned HTTP 403, we cannot verify whether the difference arises from (i) transient SSP5-8.5 vs. `abrupt-4xCO2` forcing, (ii) western-SPG halocline vs. `SPG_std` 0–500 m density-compensation definitions, (iii) depth range (e.g., upper-100 m fresh cap vs. 0–500 m pycnocline), or (iv) sign convention for $\beta/\alpha$ stratification ratios. We flag this explicitly as unresolved rather than smoothing over it.

---

## 6. Convergence and Robustness Checks

1. **Target window, tropical band, and normalization (`Tstar_SPG_std`):**

| Definition | $n$ | Mean ± SD | $r$ vs. Base | `R²(R_hal)` (fixed `LOFO`) | `R²(ln Δρ_50-1000)` (fixed `LOFO`) | `R²(ΔAMOC/Δtas)` (`LOFO`) | `R²(ITCZ)` |
|---|---:|---:|---:|---|---|---|---|
| Years 101–120 minus 1–10 | 46 | $-0.722 \pm 1.178$ | 0.982 | 0.451 (+0.281) | 0.490 (+0.353) | 0.791 (+0.500) | 0.099 |
| **Years 131–140 minus 1–10 (base)** | 46 | $-0.636 \pm 1.132$ | 1.000 | 0.474 (+0.308) | 0.475 (+0.336) | 0.752 (+0.443) | 0.109 |
| Years 141–150 minus 1–10 | 46 | $-0.578 \pm 1.082$ | 0.992 | 0.444 (+0.268) | 0.503 (+0.371) | 0.731 (+0.392) | 0.098 |
| Years 121–150 minus 1–10 | 46 | $-0.621 \pm 1.113$ | 0.998 | 0.473 (+0.309) | 0.489 (+0.358) | 0.753 (+0.445) | 0.106 |
| **`piControl` baseline (`Tstar_pi`)** | 43 | $-0.342 \pm 0.505$ | 0.960 | **0.526 (+0.384)** | **0.584 (+0.470)** | **0.789 (+0.564)** | 0.091 |
| Tropical band $30^\circ\mathrm{S}$–$30^\circ\mathrm{N}$ | 46 | $-0.631 \pm 1.136$ | 1.000 | 0.475 (+0.308) | 0.476 (+0.337) | 0.754 (+0.448) | 0.108 |
| Global-SST norm (`gsst`) | 46 | $-0.799 \pm 1.484$ | 0.997 | 0.466 (+0.290) | 0.481 (+0.339) | 0.712 (+0.382) | 0.102 |

   Notice that using `piControl` removes early-decade drift/internal-variability contamination (years 1–10) and *strengthens* every dynamical/stratification constraint — including under strict 61-candidate nested CV (`argmax(LOFO)` jumps from `+0.145` to `+0.358`, and no-GISS from `+0.000` to `+0.334`, Table 4.3a).

2. **Subsurface averaging-window convergence (`SPG_std`, 0–500 m, `subsurf_convergence.json`):** Varying `historical` window length from 12 to 180 or 360 months leaves inter-model separation cleanly intact:
   - `CESM2`: $\Delta\rho = 0.696 \text{ (12 mo)} \to 0.773 \text{ (36)} \to 0.749 \text{ (60)} \to 0.723 \text{ (120)} \to 0.700 \text{ (180)}$; $R_{\mathrm{hal}} = 0.407, 0.453, 0.431, 0.367, 0.335$.
   - `MPI-ESM1-2-LR`: $\Delta\rho = 0.705 \text{ (12)} \to 0.716 \text{ (36)} \to 0.721 \text{ (60)} \to 0.722 \text{ (120)} \to 0.686 \text{ (360)}$; $R_{\mathrm{hal}} = 0.764, 0.753, 0.761, 0.770, 0.815$.
   - `GFDL-CM4`: $\Delta\rho = 0.583 \text{ (12)} \to 0.542 \text{ (36)} \to 0.524 \text{ (60)} \to 0.502 \text{ (120)} \to 0.472 \text{ (360)}$; $R_{\mathrm{hal}} = 0.099, 0.056, 0.026, 0.033, 0.026$.
   - `GISS-E2-1-G`: $\Delta\rho = 0.381 \text{ (12)} \to 0.356 \text{ (36)} \to 0.362 \text{ (60)} \to 0.351 \text{ (120)} \to 0.330 \text{ (360)}$; $R_{\mathrm{hal}} = +0.003, -0.006, -0.009, -0.039, -0.056$.
   The 36-mo spread relative to 180–360 mo ($\Delta\rho$: $0.02\text{–}0.07\ \mathrm{kg\ m^{-3}}$; $R_{\mathrm{hal}}$: $0.03\text{–}0.12$) directly calibrates our conservative $\sigma_{\Delta\rho} = 0.06$ and $\sigma_{R_{\mathrm{hal}}} = 0.08$.

3. **Full exclusion of `KACE-1-0-G` and `E3SM-1-0`:** Excluding both models changes `r` with `T*_SPG_std` by at most $0.036$ overall ($\le 0.012$ across stratification, AMOC, and ITCZ predictors: `R_hal` $+0.688 \to +0.677$; `ln Δρ_0-500` $+0.722 \to +0.725$; `ln Δρ_50-1000` $+0.690 \to +0.681$; `damoc26_perK` $+0.867 \to +0.858$; `itcz_atl_ann` $-0.331 \to -0.328$; while `hist_sic_SPG_mar` shifts $+0.497 \to +0.461$, $\Delta r = -0.036$).

4. **WOA23 annual vs. JFM check:** Seasonal mixing lowers absolute $\Delta\rho$ in JFM (e.g., `SPG_broad` 0–500 m: $0.553 \to 0.232$; 50–1000 m: $0.607 \to 0.400$), confirming that matched annual-mean comparisons are essential; 50–1000 m stays strongly stratified even in JFM.

---

## 7. Spatial Constraint Fingerprint

![Gridpoint correlation and conditional BVN posterior maps from WOA23 stratification and AMOC](fig4_spatial_constraint_map.png)

Mapping gridpoint-wise conditional BVN updating across the $2^\circ\times 2^\circ$ ocean confirms that the emergent constraint acts precisely where Ma et al. (2026) leave their maximum spread — across the subpolar North Atlantic warming hole — with minor extension into the Nordic Seas / Denmark Strait peak where sea-ice retreat and deep-water overflow biases still drive substantial residual SD. Note that Panel (d) maps the conditional single-predictor BVN variance reduction as a spatial diagnostic of where stratification acts, whereas selection-aware box-mean uncertainty is given in §4.3 and Fig. 5.

---

## 8. Scope, Limitations, and What Remains Open

This study provides a **partial** answer to `PC-013838`. Explicitly resolved here are: (i) quantifying the amplitude, sign, spatial extent, and dominant EOF (70.8%) of North Atlantic $T^*$ across 46 CMIP6 models; (ii) verifying Ma et al.'s residual peak and showing Ma5's SPG SD is indistinguishable from random 5-model draws ($p=0.116\text{–}0.145$); (iii) quantifying observable emergent-constraint skill *including* 61-candidate post-selection uncertainty via nested family/lineage CV, parameter-free model averaging, and family-cluster bootstrap — showing that selection-aware variance reduction is modest on `T*_SPG_std` (~8–20% for $N=42$, -7% to +23% without GISS, with 90% CIs spanning zero) but substantial on `T*_SPG_std_pi` (27–41%, strictly negative 90% CIs) and absolute `dSST_SPG_std` (46–53%); and (iv) isolating $\Delta\mathrm{AMOC}_{26}/\Delta T_{as}$ ($R^2=0.75\text{–}0.80$) as the core mediator absorbing freshening ($r_p=0.012$) while coupled cloud/precipitation responses amplify the hole.

What **remains open**:
1. **Large unconstrained variance (~77–92% of `T*_SPG_std` after accounting for predictor selection):** Even after model averaging over 48 observed predictors (`LOFO-pos avg` SD $= 0.777\ \mathrm{K\ K^{-1}}$; `BIC-BMA` $= 0.813$; `argmax(LOFO)` $= 0.830$; no-GISS $0.596\text{–}0.704$), most of Ma et al.'s `T*_SPG_std` spread remains unconstrained, and 90% predictive intervals still include weak positive $T^*$. High-resolution eddy/overflow representation, Greenland–Scotland Ridge exchanges, Denmark Strait sea-ice retreat, early-decade internal variability, and global-warming denominator uncertainty are not captured by coarse CMIP6 box-mean observables.
2. **Tail positioning of observations:** WOA23 lies at $z_{\mathrm{obs}} = -0.73$ (`ln Δρ_50-1000`) to $-1.93$ (`R_hal`), meaning models systematically over-stratify the SPG relative to observations; nonlinear regime behavior (e.g., AMOC bistability or threshold collapse) near the weakly stratified edge cannot be ruled out by linear BVN/OLS.
3. **Missing CMIP5 models, `UKESM1-1-LL`, and higher-res models:** Ma et al. used 7 CMIP5 + 14 CMIP6 models (9 constrained including `UKESM1-1-LL`, `MPI-ESM-LR`, `CanESM2`, `HadGEM2-ES`); extending this stratification test to CMIP5 and eddy-permitting high-res models (`HadGEM3-GC31-MM`, `MPI-ESM1-2-HR`, HighResMIP) remains open.
4. **Full-text reconciliation of unopened papers:** Reconciling exact definitions, boxes, and the apparent sign difference with Ferster et al. (2026, SSP5-8.5 western SPG), plus exact comparisons against Douville et al. (2026) and Park & Yeh (2024), requires access to those blocked papers.
5. **External observational benchmark for `mlotst` and internal variability:** Downloading Argo/de Boyer Montégut mixed-layer depth climatology would allow testing `hist_mld_jfm_Lab_Sea` ($r=-0.707$, $N=22$) as a true emergent constraint. Large-ensemble (`LE`) calculations and full 30-year `historical` `thetao`/`so` means across all 42 models would pin down the internal-variability noise floor rigorously (beyond our 4-model 12–360 mo check) and reconcile `abrupt-4xCO2` $T^*$ with transient SSP5-8.5 projections (Fan et al. 2026).

---

## 9. Reproducibility

This submission directory is self-contained for both **offline analysis/figure reproduction** (`data/` = ~6.0 MB total, including `cmip6_Tstar_2deg.npz` at 5.72 MB; zero network calls required) and **online data regeneration** from Pangeo CMIP6 GCS and public observational archives:

- **`data/`**: `cmip6_2d_summary.csv`, `cmip6_amoc_verified.csv`, `cmip6_subsurf_summary.csv`, `cmip6_Tstar_2deg.npz`, `obs_constraints.json`, `subsurf_convergence.json`
- **Extraction scripts (online regeneration of `data/`):** [`extract_cmip6_2d.py`](extract_cmip6_2d.py), [`extract_cmip6_subsurface.py`](extract_cmip6_subsurface.py), [`extract_cmip6_amoc.py`](extract_cmip6_amoc.py), [`extract_obs_constraints.py`](extract_obs_constraints.py)
- **Analysis and figure scripts (offline):** [`analyze_pc013838.py`](analyze_pc013838.py), [`make_figures.py`](make_figures.py)
- **Outputs in `results/`:** [`pc013838_results.json`](results/pc013838_results.json), [`regression_table.csv`](results/regression_table.csv), [`cmip6_merged_46.csv`](results/cmip6_merged_46.csv), `spatial_stats.npz`
- **Figures:** [`fig1_ma2026_spatial_spread.png`](fig1_ma2026_spatial_spread.png), [`fig2_emergent_constraints.png`](fig2_emergent_constraints.png), [`fig3_amoc_and_processes.png`](fig3_amoc_and_processes.png), [`fig4_spatial_constraint_map.png`](fig4_spatial_constraint_map.png), [`fig5_selection_bias_nested_cv.png`](fig5_selection_bias_nested_cv.png)

**Exact 1-CPU offline reproduction command (~4 min runtime, run from inside this folder):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u analyze_pc013838.py data results && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u make_figures.py data results .
```

**Online data regeneration commands (requires `xarray`, `zarr<3`, `gcsfs`, `netCDF4`, `cftime`, and network access to Pangeo GCS / NOAA / Hadley / GPCP):**
```bash
python3 -u extract_cmip6_2d.py --out-dir data
python3 -u extract_cmip6_subsurface.py --out-dir data
python3 -u extract_cmip6_amoc.py --out data/cmip6_amoc_verified.csv --d2-csv data/cmip6_2d_summary.csv
python3 -u extract_obs_constraints.py --out data/obs_constraints.json
```

---

## Appendix A: The 46 CMIP6 Models (27 Families)

`ACCESS-CM2` (CSIRO), `ACCESS-ESM1-5` (CSIRO), `BCC-CSM2-MR` (BCC), `BCC-ESM1` (BCC), `CAMS-CSM1-0` (CAMS), `CAS-ESM2-0` (CAS), `CESM2` (NCAR-CESM), `CESM2-FV2` (NCAR-CESM), `CESM2-WACCM` (NCAR-CESM), `CESM2-WACCM-FV2` (NCAR-CESM), `CIESM` (THU-CESM), `CMCC-CM2-SR5` (CMCC), `CMCC-ESM2` (CMCC), `CNRM-CM6-1` (CNRM), `CNRM-ESM2-1` (CNRM), `CanESM5` (CCCma), `E3SM-1-0` (DOE-E3SM), `EC-Earth3` (EC-Earth), `EC-Earth3-AerChem` (EC-Earth), `EC-Earth3-Veg` (EC-Earth), `FGOALS-f3-L` (LASG-FGOALS), `FIO-ESM-2-0` (FIO), `GFDL-CM4` (GFDL), `GFDL-ESM4` (GFDL), `GISS-E2-1-G` (GISS), `GISS-E2-1-H` (GISS), `GISS-E2-2-G` (GISS), `HadGEM3-GC31-LL` (MetOffice), `INM-CM4-8` (INM), `INM-CM5-0` (INM), `IPSL-CM5A2-INCA` (IPSL), `IPSL-CM6A-LR` (IPSL), `IPSL-CM6A-LR-INCA` (IPSL), `KACE-1-0-G` (KMA-MetOffice), `KIOST-ESM` (KIOST), `MCM-UA-1-0` (MCM-UA), `MIROC-ES2L` (MIROC), `MIROC6` (MIROC), `MPI-ESM-1-2-HAM` (MPI), `MPI-ESM1-2-LR` (MPI), `MRI-ESM2-0` (MRI), `NESM3` (NUIST-MPI), `NorESM2-LM` (NCC-CESM), `NorESM2-MM` (NCC-CESM), `SAM0-UNICON` (SNU-CESM), `UKESM1-0-LL` (MetOffice).

## References

- **Ma, J., Feng, J., Su, H., Collins, M., Kang, I.-S., Watanabe, M., Li, J., & Zhang, Y. (2025/2026).** *An analytical framework reduces cloud feedback uncertainty by linking percentage cloud change to surface ocean warming patterns.* ResearchSquare preprint `doi:10.21203/rs.3.rs-7523727/v1` (opened full PDF; published in *npj Clim. Atmos. Sci.* 9, 66, Feb 2, 2026, `doi:10.1038/s41612-026-01339-2`).
- **Fan, Y., Chan, D., Danabasoglu, G., Kim, W. M., et al. (2026).** *Regime shifts of AMOC-sea surface temperature relationship.* *Nat. Commun.* 17:9416, `doi:10.1038/s41467-026-76149-4` (opened PMC full text).
- **Bowman, K. W., Cressie, N., Qu, X., & Hall, A. (2018).** *A hierarchical statistical framework for emergent constraints: Application to snow-albedo feedback.* *Geophys. Res. Lett.* 45, 13050–13059.
- **Raftery, A. E. (1995).** *Bayesian model selection in social research.* *Sociological Methodology* 25, 111–163.
- **Douville, H., Whittle, S., & Terray, L. (2026).** *Geophys. Res. Lett.* 53, `e2026GL122158`, `doi:10.1029/2026GL122158` (*metadata/problem summary only; HTTP 403 prevented full-text read*).
- **Park, J., & Yeh, S.-W. (2024).** *Commun. Earth Environ.* 5, 98, `doi:10.1038/s43247-024-01269-y` (*metadata/problem summary only; HTTP 503 prevented full-text read*).
- **Ferster, B., Borchert, L., Msadek, R., Robson, J., & Frajka-Williams, E. (2026).** ESSOAr preprint `doi:10.22541/essoar.15009446/v1` (*metadata/abstract summary only; HTTP 403 prevented full-text read*).
- **Observational datasets (downloaded directly):** NOAA NCEI World Ocean Atlas 2023 (WOA23) annual and Jan–Mar temperature/salinity; NOAA ERSSTv5 (1985–2014); Met Office Hadley Centre HadISST sea-ice concentration (1985–2014); GPCP monthly precipitation (1985–2014). Model archive: Pangeo CMIP6 Google Cloud Storage Zarr catalog.
