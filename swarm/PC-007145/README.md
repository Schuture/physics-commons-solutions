# PC-007145: Temporal and Spatial Scales of Magnetic Switchback Patches Near the Sun

Statistical analysis of magnetic switchback-patch modulation across all **28 Parker Solar Probe encounters (`E01`–`E28`, `2018-10` to `2026-06`, `r = 9.85–74.3 R_⊙`, `v_ss = 0.04–5.14°/hr`; `63,903` 10-min bins and `556,228` unipolar 1-min samples)** using NASA CDAWeb FIELDS 1-min magnetometry, Carrington ephemeris, and merged/SPI solar-wind plasma data.

**Verdict:** `partial` — see [`solution.md`](solution.md) for the complete analysis and tables.

## Main Findings

1. **20-hr detrended 2D ACF fits and filtered discrete-patch timing do NOT by themselves rule out static `3–10°` patterns:**
   - Under `σ_det = 20 hr` rolling detrending (`det20`), the 2D space-time autocorrelation `C(|Δθ_ss|, Δt)` of radially normalized `log_10(z_parker + 0.005)` gives `R²_temporal = 0.925 [0.857, 0.922]` (`τ_0 = 1.93 hr`), `R²_mixed = 0.928` (`τ_0 = 2.01 hr [1.56, 2.62]`, `Δθ_0 = 15.6° [5.64, 200]°`), and `R²_spatial = 0.537`.
   - However, synthetic controls on the exact PSP trajectories show that static `3–10°` spatial fields combining **both** realistic mapping error (`2–3°` longitude jitter or `50 km/s` speed error) **and** `40–50%` `0.4 hr` short-lag noise reproduce `τ_0 = 1.24–2.12 hr` and `R²_temporal = 0.822–0.886 ≈ R²_mixed >> R²_spatial` (reaching `0.930` at `τ_noise = 0.8 hr`), because `σ_det = 20 hr` removes the slow static baseline during near-corotation.
   - Likewise, bandpass-filtered discrete-patch medians (`duration = 1.33 hr, FWHM = 1.17 hr, cadence = 5.17 hr`, `N = 1,377`) are matched by noisy/jittered static `5°` controls (`1.33, 1.00–1.17, 4.67–5.00 hr`, flat across scan speed, under both `det12` and `detNone`). Neither the `det20` 2D ACF comparison nor discrete-patch timing alone distinguishes temporal evolution from static `3–10°` spatial structure.

2. **Un-detrended (`detNone`) discriminators separate PSP data from purely static `3–10°` controls with stationary mapping error `≤ 6°` or `≤ 100 km/s`:**
   - **Near-corotation persistence + mid-separation cross-check (`B = 1000` encounter-bootstrap 95% CIs):** Removing rolling detrending (radial normalization + encounter mean only) yields `C_me(|Δθ| < 1.3°, 1.25–3.1 h) = +0.213 [0.187, 0.238]`, `C_lo(|Δθ| < 1.3°, 6.7–14 h) = +0.048 [0.019, 0.074]`, persistence ratio `R_lo/me = 0.225 [0.087, 0.353]` (`r ≥ 18 R_⊙`: `0.213`; equal-encounter median `0.204`; raw 1-min un-detrended `C(12h)/C(2h) = 0.066 [-0.101, 0.246]`), same-longitude revisits `C_rev(|Δθ| < 1.5°, 14–28 h, n = 49,294) = +0.007 [-0.071, +0.062]`, and positive mid-separation `C_far(3.8–7.0°, 1.25–3.1 h) = +0.173 [+0.118, +0.222]`. Against this joint 95% CI, `0/132` combined monotonic `3–10°` controls (incl. empirical `V_R - V_bg24`, `std = 37.2 km/s`), `0/56` alternative-kernel/stronger-error controls (Gaussian, 2D isotropic, `k^{-0.9}`, `6°` jitter, `100 km/s`, `τ_n = 0.8 h`; matching the analytic 1D Bochner lower bound `R_lo/me ≥ 0.45`), `0/24` non-Gaussian/multiscale-jitter controls, and `0/24` oscillatory bandpass controls (`C_far = -0.048` to `-0.112`) pass.
   - **Optimally tuned exact analytic `Static+OU` profile fits on `detNone` 2D ACF:** Optimizing all 7 parameters of the closed-form `erfc` `Static(3–10°) + OU Jitter + AR Noise` model reaches at most `R² = 0.766` (`LOEO-CV = 0.1477`) at `σ_φ ≤ 3°` and `0.791` (`0.1462`) at `σ_φ ≤ 6°`, vs `temporal_2comp` `R² = 0.906` (`0.1420`) and `mixed_2comp` `R² = 0.909` (`0.1420`)—inverting the behavior on synthetic static controls (`Static+OU R² = 0.869` vs `temporal_2comp 0.734`).
   - **Paired opposite-leg turnaround revisits & data-space OOS prediction:** On `27,747` identical opposite-leg revisit pairs (`16–32 h, |Δθ| < 1.5°`), radially normalized solar-wind stream tracers remain correlated (`r² n_p: +0.601`, `V_R: +0.486`, `T_p: +0.381`) near `Δφ = 0°` while switchbacks decorrelate to `-0.011 [-0.115, +0.071]` across `Δφ ∈ [-6°, +6°]` (vs `+0.095–0.182` for matched static `3–5°` controls). Data-space opposite-leg static spatial-map prediction (`Δt ≥ 12 h`) gives `r_OOS = -0.024 [-0.121, +0.056]` for switchbacks (`r² n_p: +0.545`, `V_R: +0.434`, `T_p: +0.431`) vs `+0.201–0.373` (`0/32` overlap) for purely static `3–5°` controls.

3. **Model-dependent static-vs-temporal mixture sensitivity (`< 5%` rejection rule, `mixture_sensitivity_results.json`):**
   - Purely static mesoscale models (`45%` of total variance = `100%` of the non-short-lag `> 1 hr` signal `f_meso = 0.45`, with `30%` `0.4 h` AR + `25%` white noise) are rejected across all 8 tested spatial/error configurations (`0/40` or `0/24` on 2-way/3-way/OOS; `1/24 = 4.2%` on 2-way/3-way and `0/24` on OOS at `6°` jitter).
   - **Substantial subordinate static components remain compatible with the band-summary tests:** Using a `< 5%` realization pass-rate rejection rule (`≤ 1/40` at `N = 40`, `≤ 1/24` at `N = 24`), in the reference `(5°, 3° jitter, τ_tm = 2.5 hr)` mixture `f_stat = 20%` of total variance (`44%` of the non-short-lag signal) is **not** excluded (`20/40` pass 2-way, `13/40` pass 3-way adding `C_rev(14–28 h) ≤ +0.062`, `3/40` pass `r_OOS ≤ +0.056`). Rejection (`< 5%`) sets in at `≥ 35%` total (`≥ 78%` non-short-lag, `1/40`) on 2-way, `≥ 30%` (`≥ 67%`, `1/40`) on 3-way, and `≥ 25%` (`≥ 56%`, `0/40`) on `r_OOS`.
   - These thresholds depend strongly on both the assumed temporal timescale `τ_tm` (`1.5–3.5 hr`) and the assumed static scale/dimensionality/mapping error: across 8 tested models (`τ_tm = 2.5 hr`), the `< 5%` rejection threshold spans `20%` total (`44%` non-short-lag) for `5° + empirical ΔV` up to `35–45%` (`78–100%`) for `2D 5°` and `5° + 6°` jitter on 2-way/3-way (`20–35%` total / `44–78%` non-short-lag on `r_OOS`, which is nearly invariant to `τ_tm`). Stress tests (`mixture_stress_results.json`) further confirm that `20%` (`44%`) remains unexcluded under non-Gaussian `log-exp` static (`10/24` 3-way) and two-scale `1.5 + 5 h` temporal backgrounds (`6/24` 3-way, `< 5%` at `≥ 25%`), while oscillatory bandpass `λ = 10°` mixtures evade `r_OOS` (`14/24` at `45%`) but are rejected at `≥ 25%` (`56%`, `0/24`) by `C_far`. Parametric additive-mixture fitting on the full `133`-cell `detNone` 2D ACF prefers `α_s = A_s/(A_s+A_t) = 5.3%` (`95% CI [0.0%, 22.4%]` of mesoscale signal under exact exponential+OU kernel shapes).

4. **What remains open:**
   - Extreme or non-stationary mapping errors (`σ_φ ≳ 10°` at `T_err ≥ 18 hr`, or rapid discontinuous PFSS footpoint jumps).
   - Single-spacecraft degeneracy between intrinsic coronal temporal evolution and radial evolution, Alfvénic dispersion, or stream-shear mixing in transit.
   - A moderate subordinate static component or `~5–15°` spatial envelope modulated by multi-hour variability (hinted at `r = 18–35 R_⊙`, where `Δθ_0 = 5.67° [2.47, 15.93]` and `τ_0 = 3.48 hr [2.13, 5.26]`).

## Files

- `solution.md`: Complete analysis, tables, limitations, and literature context.
- `result.json`: Structured summary of claim, open parts, and verification.
- `fetch_psp_data.py`: Self-contained NASA CDAWeb HAPI downloader (`PSP_HELIO1HR_POSITION`, `PSP_COHO1HR_MERGED_MAG_PLASMA`, `PSP_FLD_L2_MAG_RTN_1MIN`, and `PSP_SWP_SPI_SF00_L3_MOM` backfill for `E10`/`E14`).
- `build_patch_series.py`: Builds uniform 1-min and 10-min switchback-patch and ballistic-mapping series and `data/encounter_summary.csv`.
- `analyze_pc007145_v2.py` → `analysis_results.json`: 2D space-time ACFs (`det20`, `det40`, `detNone`), encounter-cluster bootstraps, `LOEO-CV`, 1-min ACFs, 48-hr PSDs, sensitivity suite, discrete patches, and 54-hr revisit curves.
- `synthetic_validation.py` → `synthetic_results.json`: 36 synthetic ACF control scenarios (`N = 8–12`) and 8 discrete-patch control scenarios (`N = 12`).
- `analytic_and_turnaround_tests.py` → `extra_discriminator_results.json`: Exact analytic `Static+OU` profile fits, `detNone` `LOEO-CV`, paired turnaround revisits + shift scan, radial/weighting/constant-radius checks, raw 1-min 24-hr corotation ACF, non-Gaussian/multiscale/Poisson-jump tests, and data-space opposite-leg `r_OOS` prediction.
- `mixture_sensitivity.py` → `mixture_sensitivity_results.json`: 85-cell (`2,472`-realization) static-vs-temporal mixture sweep across `τ_tm = 1.5–3.5 hr`, 8 static spatial/error models, 3 noise splits, `T_err = 2–18 hr`, and `+2°` opposite-leg `r_OOS` shift, plus exact analytic 2D ACF additive-mixture profile and bootstrap.
- `mixture_stress_tests.py` → `mixture_stress_results.json`: 19-cell (`456`-realization) stress tests mixing two-scale broadband temporal variability, oscillatory bandpass (`λ = 10°`), and non-Gaussian `log-exp` static fields, plus closed-form analytic vs Monte Carlo checks and exact Clopper–Pearson 95% binomial CIs.
- `profile_loeo_mixture.py` → `profile_loeo_mixture_results.json`: Fully profile-optimized 28-orbit LOEO-CV Wilcoxon test (`σ_φ ≤ 3°` and `≤ 6°`, freely optimizing all 8 nuisance parameters) and `τ_tm`-free `C_rev(14–28 h)` direct ratio check across all 8 static models.
- `plot_pc007145_v2.py` → `figures/fig1`–`fig7`: Publication figures.

## Reproduction

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 fetch_psp_data.py --out-dir .tmp/pc007145 --half-days 8 --workers 2 && \
python3 build_patch_series.py --tmp-dir .tmp/pc007145 --out-data .tmp/pc007145 --summary-dir data --spi-ctx .tmp/pc007145/spi_vr_backfill.csv.gz && \
python3 analyze_pc007145_v2.py --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz --m1-npz .tmp/pc007145/psp_1min_patch_E01_E28.npz --out-json analysis_results.json --boot-B 1000 && \
python3 synthetic_validation.py --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz --analysis analysis_results.json --out-json synthetic_results.json --n-real 8 --n-real-core 12 && \
python3 analytic_and_turnaround_tests.py --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz --m1-npz .tmp/pc007145/psp_1min_patch_E01_E28.npz --out-json extra_discriminator_results.json --boot-B 1000 && \
python3 mixture_sensitivity.py --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz --analysis analysis_results.json --extra extra_discriminator_results.json --out-json mixture_sensitivity_results.json --n-primary 40 --n-secondary 24 --workers 2 && \
python3 mixture_stress_tests.py --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz --analysis analysis_results.json --extra extra_discriminator_results.json --mix mixture_sensitivity_results.json --out-json mixture_stress_results.json --n-real 24 --workers 2 && \
python3 profile_loeo_mixture.py --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz --analysis analysis_results.json --mix mixture_sensitivity_results.json --out-json profile_loeo_mixture_results.json && \
python3 plot_pc007145_v2.py --base . --data .tmp/pc007145/psp_10min_patch_E01_E28.csv.gz
```
