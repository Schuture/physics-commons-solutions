# PC-013838: North Atlantic SST warming pattern in CMIP6: AMOC control and selection-aware stratification constraints

**Verdict:** Partial result. Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-013838

## Summary

Across 46 CMIP6 `abrupt-4xCO2` models (42 with historical subsurface fields; years 131–140 minus 1–10, relative to the 40°S–40°N mean, per K of global-mean surface warming), North Atlantic $T^*$ is dominated by a single EOF (70.8% variance), and Ma et al.'s MODIS-constrained CMIP6 subset (Ma5, $n=5$) retains peak inter-model spread in the North Atlantic ($0.832\ \mathrm{K\ K^{-1}}$ at $67^\circ\mathrm{N}, 23^\circ\mathrm{W}$) with subpolar-gyre (SPG; 45–62°N, 50–15°W) SD indistinguishable from random 5-model draws ($p = 0.116\text{–}0.145$).

Accounting for choosing the headline predictor from 61 observable candidates substantially lowers emergent-constraint skill on Ma et al.'s `T*_SPG_std` (prior $-0.532 \pm 0.867\ \mathrm{K\ K^{-1}}$; excluding low-ECS `GISS-E2-1-G`/`E2-2-G`: $-0.447 \pm 0.681$): repeating `argmax(LOFO)` inside each held-out institution family lowers leave-one-family-out $R^2$ from $+0.370$ (fixed `log` 0–500 m $\Delta\rho$) to **$+0.145$** ($N=42$, 24 families) and from $+0.327$ to **$+0.000$** without GISS ($N=41$). Propagating nested-CV error, between-model variance, and correlated WOA23/ERSSTv5/HadISST/GPCP observational uncertainty across the 48 directly observed candidates gives only modest selection-aware variance reduction on `T*_SPG_std`:

- **`argmax(LOFO)`-calibrated OLS:** $-1.141 \pm 0.830\ \mathrm{K\ K^{-1}}$ (**$+8.4\%$** variance reduction; BVN $+13.4\%$; no-GISS OLS $-7.0\%$, BVN $0.0\%$).
- **Parameter-free `BIC-BMA`:** $-1.195 \pm 0.813\ \mathrm{K\ K^{-1}}$ (**$+12.1\%$**; no-GISS $-0.951 \pm 0.629$, $+14.6\%$).
- **Parameter-free positive-LOFO averaging:** $-1.127 \pm 0.777\ \mathrm{K\ K^{-1}}$ (**$+19.7\%$**; no-GISS $-0.900 \pm 0.596$, $+23.3\%$).
- **Pre-specified canonical target-box 0–500 m $\Delta\rho$ (`sub_SPG_std_0_500_drho`):** $-1.032 \pm 0.777\ \mathrm{K\ K^{-1}}$ (**$+19.7\%$**; no-GISS $-0.869 \pm 0.595$, $+23.5\%$).

All non-extrapolated 90% predictive intervals on `T*_SPG_std` span zero; the earlier 48.4% bivariate-normal variance reduction ($-1.097 \pm 0.623\ \mathrm{K\ K^{-1}}$) is an unadjusted conditional upper bound that ignores 61-candidate selection and is withdrawn as a headline claim.

By contrast, selection-aware stratification skill remains substantial once early-decade baseline noise or global-warming denominator leverage is removed, alongside strong dynamical AMOC control:

- **`piControl`-baseline `T*_SPG_std_pi` ($N=40$ / no-GISS $39$):** nested `argmax(LOFO)` $R^2 = +0.358$ / $+0.334$, selection-aware variance reduction **29.7%–34.7%** (no-GISS **26.6%–40.9%**) with strictly negative 90% intervals (e.g., `BIC-BMA` $-0.579 \pm 0.345\ \mathrm{K\ K^{-1}}$).
- **Absolute subpolar warming `dSST_SPG_std` ($N=42$ / $41$):** nested `argmax(LOFO)` $R^2 = +0.552$ / $+0.495$, selection-aware variance reduction **46.1%–53.2%** (shifting the mean from $+1.19 \pm 2.29\ \mathrm{K}$ to near zero, $-0.33$ to $-0.02\ \mathrm{K}$).
- **AMOC control ($N=17$):** warming-normalized AMOC weakening ($\Delta\mathrm{AMOC}_{26}/\Delta T_{as}$) explains **75.2%** of `T*_SPG_std` variance ($r=+0.867$, $\rho=+0.944$, no-GISS $R^2=0.802$), absorbing subpolar freshening ($\Delta\mathrm{SSS}/\Delta T_{as}$, partial $r=+0.012$).

## Limits

Most of Ma et al.'s `T*_SPG_std` variance (~77–92% after accounting for predictor selection) remains unconstrained by coarse-resolution observables, and 90% intervals still include weak positive values. WOA23 sits toward the weakly stratified tail of CMIP6 ($z_{\mathrm{obs}} = -0.73$ for 50–1000 m $\Delta\rho$, $-0.97$ for 0–500 m $\Delta\rho$, $-1.93$ for $R_{\mathrm{hal}}$), introducing linear-extrapolation sensitivity; low-ECS `GISS-E2-1-G` and `GISS-E2-2-G` exert denominator leverage on $T^*$; and CMIP5, `UKESM1-1-LL`, high-resolution ocean models, and transient SSP5-8.5 transfer are untested. The sign of the stratification–cooling-per-Sv relation in our `abrupt-4xCO2` diagnostic appears opposite to the abstract of Ferster et al. (2026, SSP5-8.5), whose full text was not accessible (HTTP 403), leaving this difference unresolved.

## Reproducibility

Offline analysis and figure generation (requires `data/cmip6_Tstar_2deg.npz` and the other files in `data/`, all included here; zero network calls):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u analyze_pc013838.py data results && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u make_figures.py data results .
```

The files in `data/` can be regenerated from Pangeo CMIP6 GCS and public observational archives via `extract_cmip6_2d.py`, `extract_cmip6_subsurface.py`, `extract_cmip6_amoc.py`, and `extract_obs_constraints.py` (see [solution.md](solution.md) §9).
