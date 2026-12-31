# PC-5111: Southern Ocean warming and El Niño-like emergence with meltwater: a hybrid CMIP6, CESM2-LENS and SOFIA estimate

Without meltwater, the forced CMIP6 multi-model mean 20-yr SST trend poleward of 40°S is already persistently positive at the 2015 start of the 21st-century search (2015 or earlier; persistently positive since 1977) in all four scenarios (SSP1-2.6, SSP2-4.5, SSP3-7.0, SSP5-8.5; judged through 2100 by window end year). By contrast, single-realization CMIP6 medians—which include internal variability (σ_b20 = 0.0618 K/dec) and are not forced dates—are 2098 (SSP1-2.6, 54% emerged), 2045 (SSP2-4.5, 91% emerged), and ≤2015 (SSP3-7.0, SSP5-8.5, 100%). Assuming linear Duhamel superposition of cold-piControl SOFIA 0.1 Sv true-SST step responses (ACCESS-CM2, CanESM5-1, CanESM5) onto the CMIP6 mean, the forced 20-yr Southern Ocean trend remains persistently positive from ≤2015 across all three kernels under moderate meltwater in SSP2-4.5 and SSP3-7.0 (≤0.05 Sv; 0/3 >2100) and gradual 0.25 Sv forcing in SSP5-8.5 (0/3 >2100). Under the rapid 0→0.166 Sv Swart logistic surge (F3a), per-kernel persistent-positive dates (ACCESS-CM2, CanESM5-1, CanESM5) are 2100, ≤2015, and 2094 in SSP3-7.0 (0/3 >2100; >2100, >2100, and 2100 with latent heat, 2/3 >2100) and 2093, ≤2015, and ≤2015 in SSP5-8.5 (0/3 >2100; all ≤2015 in both SSP3-7.0 and SSP5-8.5 under warm-background damping η_bg = 0.64). Under SSP1-2.6, where the late-century no-meltwater forced trend is barely positive (min +0.0035 K/dec), the 0→0.015 Sv linear ramp (F1b) leaves 0 of 3 kernels persistently positive by 2100 (3/3 >2100), while the 0.015 Sv step (F1) censors 1 of 3 kernels (≤2015, >2100, ≤2015).

Comparing 30-yr trends directly (b_SO ≥ b_glob persistently through 2100), only 3–11 of 34–36 models catch up under continuing-warming scenarios (11/35 in SSP2-4.5, all with b_SO > 0 and 10/35 with b_glob > 0.002 K/yr; 3/34 in SSP3-7.0; 3/36 in SSP5-8.5). Under strong mitigation (SSP1-2.6), a warming-rate ratio is ill-defined because late-century global ocean warming stalls or reverses (final-window b_glob ≤ 0.002 K/yr in 24/35 models and ≤ 0 in 22/35); direct trend comparison gives 22/35 models with b_SO ≥ b_glob by 2100 (median persistent date 2092), of which 15/35 have a positive Southern Ocean trend (7/35 have both trends positive; CMIP6 mean crosses persistently in 2082).

Assuming SOFIA 0.1 Sv step responses superpose linearly on the CMIP6 mean, the 0→0.166 Sv meltwater surge (F3a) shifts emergence of the basin-wide equatorial east-minus-west SST gradient (1σ of piControl; medians and ranges over SOFIA kernels emerging by 2100) by 0 yr (range 0 to +4 yr; 0 of 8 beyond 2100) in SSP3-7.0 and 0 yr (range −10 to +4 yr; 1 of 8 beyond 2100) in SSP5-8.5 for the unsmoothed annual series (no-meltwater baselines 2096 and 2093), and by +9 yr (range −7 to +16 yr; 1 of 8 beyond 2100) in SSP3-7.0 and 0 yr (range 0 to +19 yr; 1 of 8 beyond 2100) in SSP5-8.5 for the 31-yr cubic Savitzky–Golay smoothed series (no-meltwater baselines 2082 and 2067). However, the smoothed SSP3-7.0 shift depends strongly on the smoothing window (0, +10, +9, and +1 yr for 11-, 21-, 31-, and 41-yr windows; SSP5-8.5 gives +4, 0, 0, and 0 yr), so these offline hybrid estimates do not establish a robust multi-year median delay in 21st-century emergence across kernels.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5111

Limits: All with-meltwater estimates rely on linear superposition of cold-piControl step responses (only 3 direct true-SST models for the Southern Ocean, 8 near-surface air temperature models for the tropics where internal ENSO noise produces some non-physical negative shifts, and 1 model for latent heat); warm-background damping seen in a direct coupled CanESM5-1 SSP5-8.5 run (ratio 0.629 on SO≤40°S in 2081–2100) indicates the linear method can overstate late-century cooling. The Niño3−Niño4 response is near zero and sign-ambiguous (4/8 negative), and CESM2-LENS has 29–57% larger equatorial gradient variability than the CMIP6 piControl median (29% on Niño3−Niño4, 49% on EastEq−WestEq, 57% on 150°W–80°W minus 120°E–170°E), so emergence dates depend on the index and noise estimate. A multi-model ensemble of fully coupled two-way interactive ice-sheet–climate ESMs remains open.

## Offline Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_all.py \
  --cmip6-dir data/cmip6_series \
  --sofia-dir data/sofia_series \
  --lens-dir data/cesm2lens \
  --outdir . && \
python3 ebm_and_checks.py \
  --cmip6-dir data/cmip6_series \
  --sofia-dir data/sofia_series \
  --summary results_summary.json \
  --outdir .
```
