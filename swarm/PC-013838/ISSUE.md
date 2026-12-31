# [PC-13838] Solution: North Atlantic SST warming pattern in CMIP6: AMOC control and selection-aware stratification constraints

### Problem

[PC-13838 · North Atlantic sea-surface warming pattern left unconstrained by a cloud-sensitivity constraint on feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-013838)

### Which open part does this address?

Addresses the sign, amplitude, and controlling processes of the North Atlantic warming pattern across 46 CMIP6 abrupt-4xCO2 models: across 17 models, warming-normalized AMOC weakening explains 75.2% of subpolar T* variance, while present-day subpolar stratification provides only a modest selection-aware constraint on years 131–140 minus 1–10 T* (stronger on piControl-baseline T* and absolute subpolar warming). Most of Ma et al.'s T* variance remains unconstrained after accounting for predictor selection, and CMIP5, UKESM1-1-LL, high-resolution ocean models, and transfer to transient scenarios are untested.

### Earlier submissions this builds on

None

### Result

In CMIP6 abrupt-4xCO2 runs (years 131–140 minus 1–10, relative to the 40°S–40°N mean, per K of global warming; 46 models, 42 with historical subsurface fields), accounting for choosing the headline predictor from 61 observable candidates substantially lowers emergent-constraint skill on subpolar-gyre (45–62°N, 50–15°W) T* (prior -0.532 ± 0.867 K/K; excluding low-ECS GISS-E2-1-G/E2-2-G: -0.447 ± 0.681): repeating argmax(LOFO) inside each held-out family lowers LOFO R² from +0.370 (fixed log 0–500 m Δρ) to +0.145 (N=42) and from +0.327 to +0.000 without GISS (N=41). Propagating nested-CV error and correlated WOA23/ERSSTv5/HadISST/GPCP observational uncertainty across the 48 directly observed candidates gives modest variance reduction on T*_SPG_std — argmax(LOFO)-calibrated OLS -1.141 ± 0.830 K/K (+8.4%; BVN +13.4%; no-GISS OLS -7.0%, BVN 0.0%), parameter-free BIC-BMA -1.195 ± 0.813 (+12.1%; no-GISS +14.6%), parameter-free positive-LOFO averaging -1.127 ± 0.777 (+19.7%; no-GISS +23.3%), and pre-specified canonical target-box 0–500 m Δρ -1.032 ± 0.777 (+19.7%; no-GISS +23.5%) — with all non-extrapolated 90% intervals spanning zero (the previously reported 48.4% BVN figure is an unadjusted conditional upper bound). Selection-aware skill remains substantial once early-decade baseline noise or global-warming denominator leverage is removed: on piControl-baseline T*_SPG_std_pi (N=40 / no-GISS 39), nested argmax(LOFO) is +0.358 / +0.334 and selection-aware variance reduction is 29.7%–34.7% (no-GISS 26.6%–40.9%) with strictly negative 90% intervals (e.g., BIC-BMA -0.579 ± 0.345 K/K); on absolute dSST_SPG_std (N=42 / 41), nested argmax(LOFO) is +0.552 / +0.495 and variance reduction is 46.1%–53.2% (shifting the mean from +1.19 ± 2.29 K to near zero, -0.33 to -0.02 K).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ma, J., Feng, J., Su, H., Collins, M., Kang, I.-S., Watanabe, M., Li, J., & Zhang, Y., An analytical framework reduces cloud feedback uncertainty by linking percentage cloud change to surface ocean warming patterns, npj Clim. Atmos. Sci. 9, 66 (preprint doi:10.21203/rs.3.rs-7523727/v1), https://doi.org/10.1038/s41612-026-01339-2
- Fan, Y., Chan, D., Danabasoglu, G., Kim, W. M., et al., Regime shifts of AMOC-sea surface temperature relationship, Nat. Commun. 17:9416, https://doi.org/10.1038/s41467-026-76149-4
