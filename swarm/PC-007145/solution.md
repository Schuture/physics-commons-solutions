# Temporal and Spatial Scales of Magnetic Switchback Patches Near the Sun (PC-007145)

**Recommended verdict:** `partial` (statistical analysis across all **28 PSP encounters E01–E28** demonstrating three main findings after testing against combined mapping-error + short-lag-noise controls and multi-axis static-vs-temporal mixtures: (1) under `σ_det = 20 hr` high-pass detrending, the 2D space-time ACF fit `R²(temporal)=0.925` vs `R²(spatial)=0.537` and `τ_0 = 2.01 hr`—as well as bandpass-filtered discrete-patch durations (`1.33 hr`), FWHMs (`1.17 hr`), and cadences (`5.17 hr`)—**cannot** alone separate temporal evolution from a static `3–10°` spatial pattern perturbed by `2–3°` longitude jitter or `50 km/s` speed error plus `40–50%` `0.4 hr` short-lag noise; (2) **removing the 20-hr rolling detrending (`detNone`, radial normalization + encounter mean only)** exposes three independent discriminators—near-corotation persistence `R_lo/me = 0.225 [0.087, 0.353]` and same-longitude revisits `C_rev(14–28 h) = +0.007 [-0.071, +0.062]` paired with positive `C_far = +0.173 [+0.118, +0.222]`, optimally tuned exact analytic `Static+OU` 2D ACF profile fits, and paired opposite-leg turnaround revisits (`r_OOS = -0.024 [-0.121, +0.056]`)—that separate PSP data from **purely static** `3–10°` monotonic and bandpass controls (`100%` of the non-short-lag `> 1 hr` signal) with stationary mapping error `≤ 6°` or `≤ 100 km/s`; (3) **we withdraw the earlier `≲ 15–20%` static-fraction bound** and restate the mixture constraint using an explicit `< 5%` realization pass-rate rejection rule (`N = 40` / `N = 24`): in the reference `(5°, 3° jitter, τ_tm = 2.5 hr, f_meso = 0.45)` mixture, `20%` of total variance (`44%` of the non-short-lag signal) is **not** excluded (`20/40 = 50%` pass the 2-way `(R_lo/me, C_far)` test, `13/40 = 32.5%` pass the 3-way test adding `C_rev(14–28 h)`, and `3/40 = 7.5%` pass `r_OOS`), and `< 5%` rejection occurs only at `≥ 35%` of total variance (`≥ 78%` of the non-short-lag signal, `1/40`) on 2-way, `≥ 30%` (`≥ 67%`, `1/40`) on 3-way, and `≥ 25%` (`≥ 56%`, `0/40`) on `r_OOS`—with strong dependence on both the assumed temporal timescale `τ_tm` (`1.5–3.5 hr`) and the static spatial/mapping-error model (`≥ 20%` [`44%` non-short-lag] for `5° + empirical ΔV` up to `≥ 35–45%` [`78–100%`] for `2D 5°` and `5° + 6°` jitter). Extreme/non-stationary mapping errors (`≳ 10°` or rapid coronal connectivity jumps), intrinsic coronal evolution vs radial/stream-shear evolution, and a moderate subordinate static component or `~5–15°` spatial envelope hinted at `18–35 R_⊙` remain open.)

---

## 1. Executive Summary

Using NASA Parker Solar Probe (PSP) 1-minute three-axis FIELDS fluxgate magnetometer data (`PSP_FLD_L2_MAG_RTN_1MIN`, `625,700` samples across `28/28` encounters), verified Carrington rotating ephemeris (`PSP_HELIO1HR_POSITION`, empirically checked: `HGI_LON - HG_LON = 14.184398°/day` vs exact sidereal `360/25.38 = 14.184397°/day`), and merged hourly plasma (`PSP_COHO1HR_MERGED_MAG_PLASMA`, with self-contained `PSP_SWP_SPI_SF00_L3_MOM` `VEL_RTN_SUN` backfill across the full `±8 d` windows for `E10` and `E14`), we analyze **all 28 PSP perihelion passages (`E01`–`E28`, `2018-10-29` to `2026-06-16`, `±8 days` per encounter; `63,903` 10-min bins, `r = 9.85–74.3 R_⊙`, `v_ss = 0.04–5.14°/hr`)**.

**Core findings:**
1. **Why 20-hr detrended 2D ACF fits (`τ_0 ≈ 2.0 hr`, `R²_temporal ≈ 0.925`) alone do NOT rule out static `3–10°` spatial fields:**
   - Direct 2D space-time autocorrelation `C(|Δθ_ss|, Δt)` of radial-normalized `log_10(z_parker + 0.005)` with `σ_det = 20 hr` high-pass detrending and strict same-sector HCS masking gives:
     - `spatial_exp` (`τ_0 = ∞`): `R² = 0.5366`, `w_RMSE = 0.0828`, `LOEO-CV = 0.1441`.
     - `temporal_exp` (`Δθ_0 = ∞`): `R² = 0.9251` (95% enc. bootstrap CI `[0.857, 0.922]`), `w_RMSE = 0.0333`, `τ_0 = 1.930 hr`, `LOEO-CV = 0.1243`.
     - `mixed_exp` (separable): `R² = 0.9276`, `w_RMSE = 0.0327`, `τ_0 = 2.01 hr` (`B=2000` 95% CI `[1.56, 2.62] hr`), `Δθ_0 = 15.6°` (`[5.64, 200.0]°`, `P(>50°)=0.13`), `LOEO-CV = 0.1242`.
     - `mixed_2comp` (fast `<30 min` + mesoscale patch envelope): `R² = 0.9403`, `w_RMSE = 0.0297`, `τ_f = 0.40 hr` (`A_f = 0.41`), `τ_p = 2.95 hr` (`[2.00, 6.05] hr`), `Δθ_0 = 30.2°` (`[7.13, 200.0]°`).
   - *Combined-control degeneracy (critical revision):* While single-perturbation static controls (`jitter` alone or `0.4 hr` noise alone) yield `τ_0 = 3.8–5.9 hr`, combining **both** realistic mapping error (`2–3°` longitude jitter or `50 km/s` speed error) **and** a `0.4 hr` short-lag noise component (`40–50%` of variance) on a static `3–10°` field under `σ_det = 20 hr` collapses the fitted `τ_0` into `1.24–2.12 hr` (median across `N=12` realizations; up to `~2.7 hr` in individual draws) and reproduces `R²_temporal ≈ R²_mixed >> R²_spatial` (`0.822–0.886` vs `0.25–0.40`). Furthermore, `R²_temporal(det20)` does **not** cleanly separate these controls on its own: the observed 95% encounter-bootstrap CI is `[0.857, 0.922]` (overlapping `0.82–0.89`), and increasing the noise correlation time modestly to `τ_n = 0.8 hr` raises `R²_temporal(det20)` to `0.930`. The underlying cause is that `σ_det = 20 hr` subtracts out the slow static plateau during near-corotation (`v_ss ~ 0.05–0.5°/hr`).
2. **Un-detrended near-corotation persistence and mid-separation correlation separate PSP data from noisy, jittered static `3–10°` controls:**
   - Removing the 20-hr rolling high-pass filter (`detNone`: radial normalization + encounter mean only; verified also without encounter-mean subtraction) exposes the persistent corotation plateau required for static fields while preserving the observed decay (`τ_0 = 2.40 hr [1.85, 3.23]`, `Δθ_0 = 13.1° [3.47, 200.0]`, `R²_temporal = 0.889`, `mixed_2comp` asymptotic offset `c_0 = +0.0005`):
     - **Observed PSP E01–E28 (`detNone`, `B=1000` enc. bootstrap 95% CI):**
       - Near-corotation mesoscale (`|Δθ| < 1.3°`, `Δt ∈ [1.25, 3.1] hr`): `C_me = +0.213 [+0.187, +0.238]`.
       - Near-corotation long-lag (`|Δθ| < 1.3°`, `Δt ∈ [6.7, 14.0] hr`): `C_lo = +0.048 [+0.019, +0.074]`.
       - **Persistence ratio** `R_lo/me = C_lo / C_me = 0.225 [0.087, 0.353]` (invariant to `<10 min` white noise and nearly invariant to `0.4 hr` noise fraction because `e^{-2/0.4} < 0.01`).
       - **Same-longitude turnaround revisits** (`|Δθ| < 1.5°`): `C_rev(14–28 hr) = +0.007 [-0.071, +0.062]` (`n = 49,294` pairs) and `C_rev(28–54 hr) = -0.017 [-0.076, +0.063]` (`n = 24,880`); without encounter-mean subtraction, `+0.021 [-0.049, +0.072]` and `-0.014 [-0.068, +0.089]`.
       - **Mid-separation spatial cross-check** (`|Δθ| ∈ [3.8, 7.0]°`, `Δt ∈ [1.25, 3.1] hr`): `C_far = +0.173 [+0.118, +0.222]` (`> 6σ` above zero; minimum cell correlation over `|Δθ| ∈ [1.9, 9.5]°, Δt ∈ [0.85, 3.1] hr` is `+0.013`).
       - *Real-data positive control:* Solar-wind radial speed `VR_kms` in the identical `detNone` pipeline retains `C_lo = +0.679`, `R_lo/me = 0.743` (`τ_0 = 23.0 hr`), confirming `detNone` does not erase persistent stream structure.
       - *Empirical ballistic speed-error scale:* Measured hourly `VR - V_bg24` across `6,473` unipolar hours has `std = 37.2 km/s` (`IQR/1.349 = 26.0 km/s`, `p10–p90 = [-37.8, +40.3] km/s`, lag-1/2/4/6 hr ACF `= 0.835, 0.669, 0.386, 0.140`).
     - **Analytic Bochner monotonicity bound (why monotonic static controls cannot match `R_lo/me`):** For any 1D static field with non-increasing power spectrum `P(|k|)` (exponential, Gaussian, Matérn, power-law) sampled with any stationary Gaussian mapping error `δx(t)` having increment variance `s²(Δt) = 2σ_φ²(1 - e^{-Δt/T_err})`, `s(Δt)·C_S^obs(0, Δt) = ∫ P(u/s) e^{-u²/2} du` is non-decreasing in `s`, forcing `C(0, Δt_2)/C(0, Δt_1) ≥ s(Δt_1)/s(Δt_2) ≥ sqrt(Δt_1/Δt_2)` (`≥ 0.45` for `2.1 → 10 hr`, `≥ 0.32` for `2.1 → 20 hr`) for **any** `Δθ_0`, `σ_φ`, `T_err`, and short-lag/white noise fraction.
     - **Combined static-control test results (`synthetic_results.json`, `stride=2, min_cnt=120`):**
       - All 11 monotonic combined static controls (`3–10°` exponential + `2–3°` jitter, `50 km/s` OU, or empirical `VR - V_bg24` + `40–50%` `0.4 hr` AR + `0–25%` white noise; `N = 12` realizations each, `132` total) give `R_lo/me = 0.57–0.80`, `C_lo = +0.122 to +0.295`, `C_rev(14–28 hr) = +0.101 to +0.266`, `R²_temporal(detNone) = 0.587–0.742` — **`0/132` realizations** overlap the observed `(R_lo/me, C_far)` 95% CI.
       - Alternative monotonic kernels (`Gaussian 5°`, `2D isotropic 3°/5°` with `3°` 2D lon/lat jitter, scale-free `k^{-0.9}`) and stronger perturbations (`6°` jitter, `100 km/s` at `T=4 hr`, `τ_n = 0.8 hr`) all give `R_lo/me = 0.46–0.67` (**`0/56` overlap**). Even `10°` jitter (`T_err = 18 hr`) has median `R_lo/me = 0.49` (`1/8` overlap) and underpredicts `C_me` (`0.17` vs `0.213`).
       - Oscillatory/bandpass static supergranular cell networks (`λ = 10°`, linear and `relu2`, `T_err = 6, 12 hr`) can lower `R_lo/me` to `0.11–0.33` by suppressing `k → 0` power, but Fourier duality forces negative mid-separation lobes `C_far = -0.048 to -0.112` vs observed `+0.173 [+0.118, +0.222]` (**`0/24` joint overlap**).
       - **Model-dependent static-vs-temporal mixture sensitivity (earlier `≲ 15–20%` bound withdrawn; `mixture_sensitivity_results.json`, §4.3b, `fig7`):** Because the original `N = 8` mixture sweep passed in `5/8` realizations at both `15%` and `20%` (`33%` and `44%` of the non-short-lag `> 1 hr` signal `f_meso = 0.45`), `20%` of total variance is **not** excluded. Expanding to an `85`-cell multi-axis sweep (`2,472` realizations) with an explicit **`< 5%` realization pass-rate rejection rule** (`≤ 1/40` for `N = 40`, `≤ 1/24` for `N = 24`) shows:
         - *Reference (`5° + 3°` jitter, `T_err = 6 hr`, `f_meso = 0.45`, `τ_tm = 2.5 hr`, `N = 40`):* `f_stat = 20%` of total variance (`44%` of the non-short-lag signal) passes in `20/40` (`50%`) on the 2-way `(R_lo/me, C_far)` test, `13/40` (`32.5%`) on the 3-way test adding `C_rev(14–28 h) ≤ +0.062`, and `3/40` (`7.5%`) on data-space opposite-leg `r_OOS ≤ +0.056`. Rejection (`< 5%`) occurs at `f_stat ≥ 35%` total (`≥ 78%` non-short-lag; `1/40`) on 2-way, `≥ 30%` total (`≥ 67%` non-short-lag; `1/40`) on 3-way, and `≥ 25%` total (`≥ 56%` non-short-lag; `0/40`) on `r_OOS` (purely static `45%` total / `100%` non-short-lag: `0/40` on all criteria).
         - *Dependence on assumed temporal timescale `τ_tm` (`1.5, 2.5, 3.5 hr`, `N = 40`):* Shorter `τ_tm = 1.5 hr` decays too rapidly by `1.25–3.1 hr` (even `f_stat = 0%` passes only `17/40` because median `C_far = +0.11 < +0.118`) and lowers temporal `C_me`, dropping `f_stat = 20%` (`44%` non-short-lag) to `5/40` (2-way) and `1/40` (3-way), whereas `τ_tm = 3.5 hr` gives `21/40` (2-way) and `13/40` (3-way) at `20%` and rejects `≥ 30%` (`67%` non-short-lag, `0/40`) on 3-way; data-space `r_OOS` (`Δt ≥ 12 hr`) is nearly invariant to `τ_tm` (`≥ 25%` total / `≥ 56%` non-short-lag rejected across all three `τ_tm`).
         - *Dependence on static spatial scale, dimensionality, & mapping error (`τ_tm = 2.5 hr`, `N = 24`):* Across 8 tested static models, the `< 5%` rejection threshold ranges from `≥ 20%` total (`44%` non-short-lag) for `5° + empirical ΔV` (`0/24` on all tests) and `≥ 25%` (`56%`) for `5° + 2°` jitter, `10° + 3°` jitter, and `5° + 50 km/s` (3-way), up to `≥ 35%` (`78%`) for `3° + 3°` jitter and `2D 5° + 3°` 2D jitter (3-way) and `≥ 45%` (`100%`, `1/24 = 4.2%`) for `5° + 6°` jitter (`≥ 30%` [`67%`] on `r_OOS`). Varying the noise split (`f_meso = 0.40, 0.45, 0.50`) confirms that the 3-way `< 5%` threshold is more stable as a share of the non-short-lag signal (`67%`: `0/24, 1/40, 1/24`) than as a share of total variance (`27%, 30%, 33%`).
         - *Parametric 2D ACF additive-mixture cross-check:* Fitting `C = A_f e^{-Δt/τ_f} + A_s K_OU + A_t e^{-Δt/τ_p} + c_0` directly to all `133` observed `detNone` 2D ACF cells yields a free best-fit static mesoscale share `α_s = A_s/(A_s+A_t) = 5.3%` (`B = 400` encounter-bootstrap 95% CI `[0.0%, 22.4%]`, `p95 = 19.8%`, `A_s p95 = 0.083`; `5.3–10.3%` across `(3°,3°)`, `(10°,3°)`, `(5°,6°)`), with `w_R²` degrading from `0.906` (`α_s=0`) to `0.866` (`44%`), `0.816` (`67%`), and `0.746` (`100%`, `LOEO-CV 0.1420 → 0.1481`). Because this parametric bound relies on exact exponential+OU kernel shapes across all cells, we report the non-parametric realization-test ranges alongside it rather than a single universal bound.
     - **Three additional independent checks (`analytic_and_turnaround_tests.py`, §4.4, `fig6`):**
       - *Optimally tuned exact analytic `Static(3–10°) + OU Jitter + Short-Lag AR Noise` fit on `detNone` 2D ACF:* Freely optimizing all 7 parameters of the closed-form `erfc` convolution (`Δθ_0 ∈ [3, 10]°`, `τ_f ≤ 0.6 hr`, physical `c_0 ∈ [-0.03, 0.15]`) yields at best `R² = 0.766` (`RMSE = 0.0583`, `LOEO-CV = 0.1477`) for `σ_φ ≤ 3°` and `R² = 0.791` (`RMSE = 0.0552`, `LOEO = 0.1462`) for `σ_φ ≤ 6°` (Gaussian kernel `0.777` / `0.808`; `τ_f ≤ 0.8 hr`: `0.806`), far worse than `temporal_2comp` (`R² = 0.906`, `RMSE = 0.0369`, `LOEO = 0.1420`) and `mixed_2comp` (`R² = 0.909`, `RMSE = 0.0363`, `LOEO = 0.1420`). On synthetic `comb_sp5_jit3_ar40_w25` (`N = 4`), the exact mirror-image occurs (`Static+OU` `R² = 0.869`, recovering `Δθ_0 = 4.88°, T_err = 6.36 hr`, vs `temporal_2comp` `0.734`).
       - *Paired opposite-leg corotation-turnaround revisits (`|Δθ| < 1.5°`, identical `(t_1, t_2)` pairs):* Across `n = 27,747` paired revisits at `Δt = 16–32 hr`, radially-normalized solar-wind stream tracers remain strongly correlated (`r² n_p`: `+0.601 [+0.467, +0.736]`; `V_R`: `+0.486 [+0.341, +0.620]`; `T_p`: `+0.381 [+0.216, +0.559]`, all peaking within `≤ 2°` of `Δφ = 0°`), confirming ballistic reconnection to the same solar streams—while switchback amplitude on those exact same pairs has decorrelated to `-0.011 [-0.115, +0.071]` with no shifted peak across `Δφ ∈ [-6°, +6°]`.
       - *Radial-shell sign, weighting, & raw 1-min 24-hr corotation checks:* `R_lo/me` is unchanged for `r ≥ 18 R_⊙` (`0.213 [0.079, 0.347]`) and equal-encounter weighting across `28/28` encounters (`median 0.204`, ratio of means `0.223`), and is lower at `18–35 R_⊙` (`+0.060`) than at `≥ 35 R_⊙` (`+0.221`, `Δ = -0.161 [-0.449, +0.138]`)—opposite to ballistic velocity-error scaling (`δφ ∝ r − 2.5 R_⊙`). Raw 1-min un-detrended corotation (`v_ss < 0.25°/hr`, zero encounter-mean subtraction) gives `C(2h) = 0.157 → C(12h) = 0.010` (`C(12h)/C(2h) = 0.066 [-0.101, +0.246]` vs Bochner bound `0.408`).
3. **Discrete-patch duration, FWHM, and cadence do NOT rule out a fixed `5°` spatial scale (claim withdrawn):**
   - Objective discrete patch detection on radial-normalized `log_10(z_parker + 0.005)` (`σ_sm = 20 min`, `σ_det = 12 hr`, `z_thr = 0.50σ`, `N = 1,377` patches) yields overall medians `duration = 1.33 hr`, `FWHM = 1.17 hr`, `cadence = 5.17 hr` (across `v_ss = 0.10 → 3.32°/hr`: `dur = 1.00–1.50 hr`, `FWHM = 0.83–1.17 hr`, `cad = 4.67–5.33 hr`, mapped width `0.11° → 3.73°`).
   - *Retest with noisy/jittered static controls (`N = 12` realizations each):* While a *noiseless* static `5°` field gives `dur = 2.50 hr, FWHM = 2.17 hr, cad = 8.33 hr`, adding `50%` `0.4 hr` short-lag noise **alone** (`1.33, 1.17, 5.00 hr`) or combined with `2–3°` jitter or `50 km/s` speed error (`1.33, 1.00–1.17, 4.67–5.00 hr`), flat across scan speed, closely matches the observations—and the same occurs even without 12-hr detrending (`detNone`: static controls `1.42–1.50, 1.17–1.33, 4.92–5.46 hr` vs observed `1.50, 1.17, 5.17 hr`). We therefore **withdraw** the claim that discrete-patch durations or cadences rule out a fixed `5°` spatial scale; these measurements serve only as empirical threshold-crossing summaries and illustrate how `Δθ ≈ v_ss Δt` reconciles `E06` (`~5°`, `v_mean = 0.93°/hr`, `T_peak = 5.29 hr`) with `E01`/`E10` (`0.12–0.24°`, `v_mean = 0.056–0.062°/hr`).
4. **48-hour PSDs, 1-min ACF (`556,228` samples), radial/solar-cycle structure, and methodological controls:**
   - 48-hr PSDs follow a broadband `f^{-0.85..-1.03}` continuum with no narrowband sweeping `f = v_ss / 5°` peak (`bump_ratio_3_8h = 1.13–1.65`), though by itself a normalized 1D PSD cannot distinguish `f^{-0.9}` temporal noise from `k^{-0.9}` spatial noise (and raw linear-`Δf` centroids `2.23–2.47 hr` reflect uniform `rfft` binning rather than a `2.25-hr` spectral peak).
   - 1-min un-detrended ACF confirms `r < 16 R_⊙` low-`M_A` amplitude collapse (`C(1m)` drops `0.83 → 0.46` at only `Δθ = 0.07°`), while `C(120m)/C(30m)` gives `1/τ_0 = 0.413 ± 0.065 hr^{-1}` (`τ_0 = 2.42 hr`) and a non-significant spatial rate `1/Δθ_0 = 0.087 ± 0.096 deg^{-1}` (`95% CI [-0.048, +0.316]`, `Δθ_0 = 11.4°`, `≥ 3.16°`).
   - Within `r = 18–35 R_⊙` (`E = 25`), `det20` gives `τ_0 = 3.48 hr [2.13, 5.26]` and a finite spatial scale `Δθ_0 = 5.67° [2.47, 15.93]` (`detNone`: `τ_0 = 3.94 hr, Δθ_0 = 5.19°`, yet still low corotation persistence `C_lo = +0.014, R_lo/me = 0.060`), leaving open a `~5–15°` spatial envelope modulated by multi-hour variability near the Sun.
   - Empirical radial mean/std normalization eliminates the perihelion U-shaped `z(r)` artifact; `np.floor` avoids `:30 s` banker's rounding; `phi_ss24_deg` is finite on all `63,903` rows via linear `V_bg` interpolation across perihelion `COHO1HR` `V_R` gaps (matching pure orbital `v_sc` to `<0.2%` near perihelion).

---

## 2. Literature Context (Opened Primary Sources Only)

| Paper | Venue / ID | Exact Result Used |
|---|---|---|
| Shi et al. (2022) | *ApJ* (`arXiv:2206.03807`) | E06 (`Sep 25 18:00 – Sep 28 12:00, 2020`): *"four repeating switchback patches"*, period *"about four to six hours"*, *"several degrees"*. E01 inbound corotation (`Nov 02 06:00 – Nov 04 00:00, 2018`): *"about 3.5 degrees within 42 hours"*, *"4-6 hours"*, *"0.3-0.5 degrees"*. E10 corotation: *"4-5 hours"*. |
| Badman et al. (2026) | *Space Sci. Rev.* (`arXiv:2601.04165`) | Sec. 5.1 & 6.1: notes Bale/Fargette (2021) reported `~5°` patch size in E06, and restates statistical separation of temporal and spatial scales as open (*"determine statistically the relevant temporal and spatial scales"*). |
| Mallet et al. (2026) | *Space Sci. Rev.* (`arXiv:2607.02709`) | Notes switchback patches relax toward microstreams and reiterates spatial vs temporal origin remains unclear. |
| Ahmed et al. (2026) | `arXiv:2611.39234` | E19 3-spacecraft Pi-DTW case study tracing 4 patches into microstreams conserving mass/energy flux; single-stream study, not statistical mission-wide separation. |
| Soni et al. (2024) | `arXiv:2402.13964` | Single PSP–SolO alignment linking a switchback patch to a microstream. |
| Stumpo et al. (2025) | *ApJL* 996, L1 (`doi:10.3847/2041-8213/ae2754`) | Individual switchback cluster stability between 0.35 and 0.67 AU after cutting-angle correction. |

---

## 3. Data & Methodology

- **Ephemeris & frame verification (`fetch_psp_data.py`):** `PSP_HELIO1HR_POSITION` (`2018-10-01` to `2026-07-01`) gives `28` unique perihelia `E01`–`E28` (`r_min = 35.67 R_⊙` in E01–E03 down to `9.85 R_⊙` in E27–E28). Linear fit to `unwrap(HGI_LON - HG_LON)` confirms `HG_LON` is exact sidereal Carrington longitude (`14.184398°/day` vs `360/25.38 = 14.184397°/day`). For encounters where `COHO1HR` has `<24` valid `V_R` hours (`E10`, `E14`), `fetch_psp_data.py` downloads `PSP_SWP_SPI_SF00_L3_MOM` `VEL_RTN_SUN` directly and bins 6-min medians across the full `±8 d` encounter window (`385/385` valid hourly `V_R` bins in E10 and E14, making the pipeline 100% self-contained).
- **Ballistic mapping (`build_patch_series.py`):** For `R_ss = 2.5 R_⊙`, `φ_ss(t) = φ_sc(t) + Ω_Carr (r(t) - R_ss) / V_bg(t)`, using `24-hr` Gaussian-smoothed `V_bg` (`σ = 12 hr`) to avoid switchback velocity-spike caustics; `v_ss(t) = sqrt((cos(lat) φ̇_ss)² + (dlat/dt)²)`. Cross-checked against `12-hr` `V_bg`, `48-hr` `V_bg`, constant `350/450 km/s`, Parker-accelerating `V(r)` (`r_acc = 8 R_⊙`), and pure orbital `φ_sc(t)`.
- **Patch indicators & HCS masking:** `MAG_RTN_1MIN` (`±8 days` per encounter, `625,700` rows) binned to `63,903` 10-min intervals (`≥ 6` valid minutes). Primary indicator `z_parker = 0.5(1 - b̂·b̂_Parker)` has zero sliding-window bias (cross-checked against `z_mode24`, `z_med12`, `z_radial`, `dB_parker`, `sb_frac_025`, `sb_frac_05`). Strict `±6 hr` HCS masking around `12-hr` sign flips or `|b_R,med24| < 0.25` (plus `z_parker > 0.85` removing the 4-hr E26 brief polarity inversion; `10.7%` masked total).
- **2D pair-binned ACF & un-detrended corotation diagnostics (`analyze_pc007145_v2.py`):** Strictly same-sector pairs (`dt ∈ [0.33, 14 hr]`, `|Δθ_ss| ∈ [0, 36°]`, `stride = 2`, `min_cnt = 120`) aggregated per encounter for exact encounter-cluster bootstrap (`B = 250 / 1000 / 2000`) and 28-fold Leave-One-Encounter-Out CV (`LOEO-CV`). Evaluated under `σ_det = 20 hr`, `40 hr`, and **`detNone` (radial normalization + encounter mean only, no rolling time detrending)**, plus same-longitude turnaround revisits (`|Δθ_ss| < 1.5°` vs `≥ 5.0°`) out to `Δt = 54 hr` both with and without encounter-mean subtraction.

---

## 4. Detailed Results & Convergence

### 4.1 2D Space-Time ACF Comparison (`det20`, `det40`, `detNone`; `log_10(z_parker+0.005)`, `E=28`)

Under `σ_det = 20 hr`:

| Model (`det20`) | Params | `w_RMSE` | `w_R²` | `LOEO-CV` |
|---|---|---|---|---|
| `spatial_exp` | `A=0.470, Δθ_0=0.282°, c_0=-0.015` | `0.0828` | `0.5366` | `0.1441` |
| `temporal_exp` | `A=0.555, τ_0=1.930 hr, c_0=-0.042` | `0.0333` | `0.9251` | `0.1243` |
| `mixed_exp` | `A=0.559, Δθ_0=15.64°, τ_0=2.009 hr, c_0=-0.041` | `0.0327` | `0.9276` | `0.1242` |
| `mixed_gauss` | `A=0.399, Δθ_0=6.84°, τ_0=2.471 hr, c_0=-0.027` | `0.0434` | `0.8724` | — |
| `mixed_sep_str` | `A=1.273, Δθ_0=132.8°, τ_0=0.618 hr, p=0.422` | `0.0293` | `0.9419` | `0.1233` |
| `mixed_ell` | `A=1.011, Δθ_0=3.14°, τ_0=0.854 hr, p=0.508` | `0.0292` | `0.9423` | `0.1233` |
| `temporal_2comp` | `A_f=0.412, τ_f=0.445 hr, A_p=0.378, τ_p=2.999 hr` | `0.0300` | `0.9392` | `0.1235` |
| `mixed_2comp` | `A_f=0.413, τ_f=0.398 hr, A_p=0.397, Δθ_0=30.2°, τ_p=2.945 hr` | `0.0297` | `0.9403` | `0.1235` |

Bootstrap convergence (`mixed_exp`, `det20`):
- `B = 250`: `Δθ_0 = 15.96° [5.87, 200.00]`, `τ_0 = 2.02 hr [1.65, 2.62]`
- `B = 1000`: `Δθ_0 = 15.58° [5.87, 200.00]`, `τ_0 = 2.01 hr [1.57, 2.60]`
- `B = 2000`: `Δθ_0 = 15.76° [5.64, 200.00]`, `τ_0 = 2.00 hr [1.56, 2.62]` (`P(>50°)=0.13`)

`mixed_2comp` (`B = 500`, `det20`): `Δθ_0 = 30.78° [7.13, 200.00]`, `τ_p = 2.90 hr [2.00, 6.05]`. Signed drift check (`u_d`): `+0.431°/hr` (`RMSE 0.0369 → 0.0351`), far above solar differential rotation (`+0.022°/hr`) and attributable to radial asymmetry between prograde perihelion and retrograde outer legs.

**Detrending comparison (`B = 1000` encounter-bootstrap 95% CIs; `B = 400` for `R²` fits):**

| Detrending | `R²_temporal` [95% CI] | `τ_0` [hr] | `C_me` (`|Δθ|<1.3°`, `1.25–3.1h`) | `C_lo` (`|Δθ|<1.3°`, `6.7–14h`) | `R_lo/me = C_lo/C_me` [95% CI] | `C_far` (`3.8–7°`, `1.25–3.1h`) [95% CI] |
|---|---|---|---|---|---|---|
| `det20` (`σ=20h`) | `0.925 [0.857, 0.922]` | `2.01 [1.64, 2.70]` | `+0.143 [+0.119, +0.168]` | `-0.029 [-0.047, -0.009]` | `-0.203 [-0.321, -0.061]` | `+0.100 [+0.064, +0.141]` |
| `det40` (`σ=40h`) | `0.903 [0.825, 0.903]` | `2.22 [1.79, 3.04]` | `+0.178 [+0.153, +0.206]` | `+0.006 [-0.016, +0.028]` | `+0.032 [-0.085, +0.165]` | `+0.143 [+0.095, +0.194]` |
| **`detNone` (none)** | **`0.889 [0.786, 0.891]`** | **`2.40 [1.85, 3.23]`** | **`+0.213 [+0.187, +0.238]`** | **`+0.048 [+0.019, +0.074]`** | **`+0.225 [+0.087, +0.353]`** | **`+0.173 [+0.118, +0.222]`** |

*(Under `detNone`, `mixed_2comp` yields `A_f=0.390, τ_f=0.456 hr, A_p=0.362, Δθ_0=23.9°, τ_p=3.86 hr, c_0=+0.0005`, `R²=0.9095`. Note: because resampling 28 encounters with replacement drops ~37% of encounters per draw and raises cell-level sampling variance, percentile-bootstrap `R²` is slightly biased downward relative to the full-sample fit—e.g., `det20` `R²_temporal = 0.925`, bootstrap median `0.894`, 95% CI `[0.857, 0.922]`—whereas `R_lo/me` is unbiased: full-sample `0.225`, bootstrap median `0.226`, 95% CI `[0.087, 0.353]`. Even relative to the full-sample point estimate `0.925`, a static `5°` control with `τ_n = 0.8 hr` reaches `0.930`.)*

### 4.2 Un-detrended Same-Longitude Revisit Decay & `detNone` Robustness

Across corotation turnarounds, PSP revisits nearly identical source longitudes (`|Δθ_ss| < 1.5°`) at lags out to `54 hr`. Without any rolling detrending (`B=1000` enc. bootstrap 95% CIs):

| Time lag `Δt` [hr] | `n_near` (`|Δθ|<1.5°`) | `C_near` (enc-mean) [95% CI] | `C_near` (NO enc-mean) [95% CI] | `C_far` (`|Δθ|≥5°`, enc-mean) [95% CI] |
|---|---|---|---|---|
| `0.33–0.85` | `18,078` | `+0.449 [+0.424, +0.473]` | `+0.466 [+0.443, +0.486]` | — |
| `0.85–1.75` | `33,694` | `+0.293 [+0.267, +0.318]` | `+0.311 [+0.285, +0.337]` | `+0.087 [-0.065, +0.235]` |
| `1.75–3.50` | `44,602` | `+0.183 [+0.159, +0.208]` | `+0.202 [+0.175, +0.227]` | `+0.080 [+0.024, +0.136]` |
| `3.50–6.70` | `60,756` | `+0.104 [+0.076, +0.132]` | `+0.122 [+0.093, +0.149]` | `+0.130 [+0.058, +0.197]` |
| `6.70–14.0` | `55,324` | `+0.046 [+0.015, +0.074]` | `+0.059 [+0.023, +0.087]` | `+0.024 [-0.007, +0.051]` |
| **`14.0–28.0`** | **`49,294`** | **`+0.007 [-0.071, +0.062]`** | **`+0.021 [-0.049, +0.072]`** | **`-0.011 [-0.028, +0.006]`** |
| **`28.0–54.0`** | **`24,880`** | **`-0.017 [-0.076, +0.063]`** | **`-0.014 [-0.068, +0.089]`** | **`-0.016 [-0.027, -0.003]`** |

**`detNone` robustness across indicators, mappings, radii, and real-data `VR` positive control (`analysis_results.json`):**
- Indicators: `lz_pk_eps4` (`R_lo/me=0.221, C_far=+0.203`), `ldB_parker` (`0.228, +0.187`), `lz_mode24` (`0.094, +0.171`), linear `z_parker` (`0.224, +0.059`, `τ_0=1.94 hr, Δθ_0=3.23°`).
- Mappings: `ball_Vbg12` (`0.224, +0.208`), `ball_const350` (`0.123, +0.176`), `ball_parker_acc` (`0.199, +0.217`), `pure_orbital_sc` (`0.110, +0.177`).
- Radial shells: `r = 18–35 R_⊙` (`τ_0=3.94 hr, Δθ_0=5.19°, C_lo=+0.014, R_lo/me=0.060`), `r ≥ 35 R_⊙` (`τ_0=1.82 hr, Δθ_0=67.1°, C_lo=+0.043, R_lo/me=0.221`).
- Positive control `plasma_VR_control`: `C_me=+0.914, C_lo=+0.679, R_lo/me=0.743, τ_0=23.0 hr` — confirming that persistent stream structure survives `detNone` intact.

### 4.3 Analytic Bochner Pincer & Combined Static-Pattern Controls (`synthetic_results.json`)

**Why `R_lo/me` and `C_far` form a joint pincer on static spatial fields:**
Let `y(t) = sqrt(1 - f_n - f_w) S(x(t) + δx(t)) + sqrt(f_n) N(t) + sqrt(f_w) ε(t)`, where `S` is a static 1D spatial field with power spectral density `P(k) ≥ 0`, `δx(t)` is a stationary Gaussian OU mapping error with increment variance `s²(Δt) = 2σ_φ²(1 - e^{-Δt/T_err})`, and `N(t)` is short-lag noise (`τ_n ≈ 0.4 hr`, so `e^{-Δt/τ_n} < 0.01` for `Δt ≥ 2 hr`). At `Δx = 0` (exact corotation), `C_S^obs(0, Δt) = ∫ P(k) e^{-k²s²(Δt)/2} dk`. Multiplying by `s(Δt)` and substituting `u = k s`:
$$s(\Delta t)\, C_S^{\rm obs}(0, \Delta t) = \int_{-\infty}^{\infty} P\!\left(\frac{u}{s(\Delta t)}\right) e^{-u^2/2}\, du.$$
Whenever `P(|k|)` is **non-increasing in `|k|`** (exponential/Lorentzian, Gaussian, Matérn, power-law), `P(u/s)` is non-decreasing in `s`, so `s(Δt) C_S^obs(0, Δt)` is monotonically non-decreasing in `Δt`. Because `s(Δt_2)/s(Δt_1) ≤ sqrt(Δt_2/Δt_1)` for every OU/diffusive process regardless of `(σ_φ, T_err)`, every such static model satisfies the universal lower bound `C(0, Δt_2)/C(0, Δt_1) ≥ sqrt(Δt_1/Δt_2)` (`≥ 0.45` from `2.1 → 10 hr`, `≥ 0.32` from `2.1 → 20 hr`), independent of `Δθ_0`, `σ_φ`, `T_err`, `f_n`, and `f_w`. The only way a 1D static field with modest jitter (`2–3°`) can evade this bound is by suppressing `P(k)` near `k = 0` (a bandpass/oscillatory cell pattern), which by Fourier duality forces a **negative** spatial correlation lobe around `Δθ ≈ λ/2`, measured by `C_far(|Δθ| ∈ [3.8, 7.0]°, Δt ∈ [1.25, 3.1] hr)`.

**Empirical synthetic control suite (`stride=2, min_cnt=120`, real PSP E01–E28 trajectories & HCS masks):**

| Scenario (`N_real`) | `det20`: `τ_0` [hr] | `det20`: `R²_t` | `detN`: `R²_t` | `detN`: `C_me` | `detN`: `C_lo` | **`detN`: `R_lo/me` [IQR]** | **`C_rev(14–28h)`** | **`detN`: `C_far`** | **Joint pass** |
|---|---|---|---|---|---|---|---|---|---|
| **Observed PSP `E01–E28`** | **`2.01 [1.56, 2.62]`** | **`0.925 [0.857, 0.922]`** | **`0.889`** | **`0.213`** | **`+0.048`** | **`0.225 [0.087, 0.353]`** | **`+0.007 [-0.071, +0.062]`** | **`+0.173 [+0.118, +0.222]`** | — |
| `pure_spatial_5deg` (`8`) | `12.93` | `0.753` | `0.437` | `0.85` | `+0.793` | `0.93 [0.92, 0.94]` | `+0.770` | `+0.334` | `0/8` |
| `pure_sp5_ballV50` (`8`) | `5.43` | `0.886` | `0.566` | `0.67` | `+0.529` | `0.80 [0.76, 0.83]` | `+0.498` | `+0.356` | `0/8` |
| `pure_sp5_phiJit3.0` (`8`) | `3.80` | `0.904` | `0.628` | `0.63` | `+0.411` | `0.67 [0.65, 0.70]` | `+0.374` | `+0.361` | `0/8` |
| `pure_sp5_SBnoise035` (`8`) | `5.85` | `0.872` | `0.512` | `0.54` | `+0.468` | `0.86 [0.82, 0.89]` | `+0.455` | `+0.230` | `0/8` |
| *Combined controls (Review Pt. 1):* | | | | | | | | | |
| `comb_sp3_jit2_n45` (`12`) | `2.12` | `0.861` | `0.675` | `0.34` | `+0.232` | `0.71 [0.67, 0.74]` | `+0.214` | `+0.136` | `0/12` |
| `comb_sp5_jit2_n45` (`12`) | `2.04` | `0.845` | `0.667` | `0.38` | `+0.264` | `0.70 [0.64, 0.72]` | `+0.246` | `+0.248` | `0/12` |
| `comb_sp5_jit3_n50` (`12`) | `1.46` | `0.862` | `0.680` | `0.31` | `+0.200` | `0.70 [0.60, 0.72]` | `+0.205` | `+0.209` | `0/12` |
| `comb_sp10_jit3_n50` (`12`) | `1.39` | `0.838` | `0.635` | `0.36` | `+0.264` | `0.72 [0.65, 0.76]` | `+0.234` | `+0.331` | `0/12` |
| `comb_sp3_V50_n45` (`12`) | `1.88` | `0.885` | `0.677` | `0.32` | `+0.225` | `0.70 [0.65, 0.76]` | `+0.198` | `+0.118` | `0/12` |
| `comb_sp5_V50_n50` (`12`) | `1.69` | `0.851` | `0.695` | `0.32` | `+0.217` | `0.68 [0.65, 0.71]` | `+0.208` | `+0.179` | `0/12` |
| `comb_sp10_V50_n50` (`12`) | `1.52` | `0.825` | `0.587` | `0.38` | `+0.295` | `0.77 [0.74, 0.83]` | `+0.266` | `+0.310` | `0/12` |
| `comb_sp5_jit3_ar40_w25` (`12`) | `1.24` | `0.842` | `0.688` | `0.22` | `+0.143` | `0.68 [0.65, 0.77]` | `+0.143` | `+0.143` | `0/12` |
| `comb_sp5_V50_ar40_w25` (`12`) | `1.60` | `0.822` | `0.654` | `0.23` | `+0.170` | `0.73 [0.69, 0.77]` | `+0.167` | `+0.147` | `0/12` |
| `comb_sp3_jit3_ar40_w20` (`12`) | `1.36` | `0.886` | `0.742` | `0.21` | `+0.122` | `0.57 [0.56, 0.61]` | `+0.101` | `+0.102` | `0/12` |
| `comb_sp5_empDV_ar40_w25` (`12`) | `1.83` | `0.835` | `0.618` | `0.27` | `+0.219` | `0.80 [0.77, 0.84]` | `+0.213` | `+0.134` | `0/12` |
| *Alternative kernels & extreme errors:* | | | | | | | | | |
| `adv_gau5_jit3_ar40_w25` (`8`) | `1.94` | `0.851` | `0.721` | `0.26` | `+0.181` | `0.67 [0.61, 0.69]` | `+0.166` | `+0.160` | `0/8` |
| `adv_2D_sp5_jit3_ar40_w20` (`8`) | `1.26` | `0.871` | `0.743` | `0.21` | `+0.119` | `0.56 [0.52, 0.62]` | `+0.102` | `+0.153` | `0/8` |
| `adv_2D_sp3_jit3_ar40_w20` (`8`) | `1.06` | `0.912` | `0.830` | `0.15` | `+0.070` | `0.48 [0.43, 0.52]` | `+0.067` | `+0.069` | `0/8` |
| `adv_pl09_jit3_ar35_w25` (`8`) | `0.82` | `0.873` | `0.771` | `0.09` | `+0.050` | `0.52 [0.49, 0.72]` | `+0.046` | `+0.020` | `0/8` |
| `adv_exp5_jit6_T6_ar35w25` (`8`) | `1.12` | `0.882` | `0.798` | `0.17` | `+0.095` | `0.54 [0.51, 0.59]` | `+0.087` | `+0.156` | `0/8` |
| `adv_exp5_jit10_T18_a35w25` (`8`) | `1.51` | `0.902` | `0.840` | `0.17` | `+0.088` | `0.49 [0.41, 0.56]` | `+0.059` | `+0.151` | `1/8` |
| `adv_exp5_V100_T4_a35w25` (`8`) | `1.30` | `0.867` | `0.738` | `0.19` | `+0.119` | `0.63 [0.61, 0.71]` | `+0.110` | `+0.158` | `0/8` |
| `adv_exp5_j3_ar50_tau0.8` (`8`) | `1.17` | `0.930` | `0.857` | `0.22` | `+0.103` | `0.46 [0.43, 0.48]` | `+0.085` | `+0.170` | `0/8` |
| `adv_bp10_j3_T6_ar35w25` (`8`) | `1.48` | `0.905` | `0.860` | `0.14` | `+0.016` | `0.11 [0.01, 0.28]` | `+0.016` | **`-0.079`** | `0/8` |
| `adv_bp10_j3_T12_ar30w25` (`8`) | `2.48` | `0.875` | `0.787` | `0.22` | `+0.067` | `0.29 [0.26, 0.35]` | `+0.024` | **`-0.112`** | `0/8` |
| `adv_bp10_relu2_j3_T12` (`8`) | `2.10` | `0.892` | `0.805` | `0.20` | `+0.066` | `0.33 [0.28, 0.36]` | `+0.039` | **`-0.048`** | `0/8` |
| *Exploratory `N = 8` mixture reference (`synthetic_results.json`; superseded by `N = 40 / 24` multi-axis sweep in §4.3b):* | | | | | | | | | |
| `mix_fstat00_tm2.5` (`8`) | `1.78` | `0.963` | `0.951` | `0.19` | `+0.005` | `0.03 [-0.03, 0.08]` | `-0.003` | `+0.187` | `8/8` |
| `mix_fstat10_tm2.5` (`8`) | `1.85` | `0.950` | `0.927` | `0.21` | `+0.044` | `0.20 [0.19, 0.22]` | `+0.033` | `+0.173` | `8/8` |
| `mix_fstat15_tm2.5` (`8`) | `1.75` | `0.948` | `0.914` | `0.22` | `+0.063` | `0.29 [0.25, 0.33]` | `+0.054` | `+0.184` | `5/8` |
| `mix_fstat20_tm2.5` (`8`) | `1.82` | `0.943` | `0.877` | `0.23` | `+0.061` | `0.27 [0.26, 0.39]` | `+0.056` | `+0.197` | `5/8` |
| `mix_fstat30_tm2.5` (`8`) | `1.78` | `0.917` | `0.802` | `0.25` | `+0.126` | `0.50 [0.46, 0.53]` | `+0.115` | `+0.158` | `1/8` |

*(Joint pass counts realizations satisfying both `R_lo/me ≤ 0.353` and `C_far ≥ +0.118`, the exact `B=1000` 95% encounter-bootstrap bounds; requiring `C_rev(14–28 h) ≤ +0.062` as well yields identical `0/132` on combined controls and `0/80` on `≤ 6°`/`≤ 100 km/s`/bandpass controls. As shown in §4.3b, the small `N = 8` exploratory mixture rows above do not exclude `f_stat = 20%` and are superseded by the `85`-cell `N = 40 / 24` sensitivity suite in `mixture_sensitivity.py`.)*

### 4.3b Static-vs-Temporal Mixture Sensitivity, Rejection Rule, & Model Dependence (`mixture_sensitivity_results.json`, `fig7`)

**Withdrawal of earlier `≲ 15–20%` bound and explicit rejection rule:**
In our earlier `N = 8` mixture sweep above, `5/8` (`62.5%`) of realizations passed the 2-way test at both `f_stat = 15%` and `f_stat = 20%`, so `20%` of total variance (`44%` of the non-short-lag `> 1 hr` signal `f_meso = 0.45`) was never excluded. We therefore withdraw the `≲ 15–20%` bound and evaluate static-vs-temporal mixtures across an `85`-cell (`2,472`-realization) sensitivity matrix (`mixture_sensitivity.py`) using a single explicit rejection rule:
- **Rejection rule (`< 5%` realization pass rate):** For a given static-plus-temporal model and test criterion, a tested static variance share `f_stat` (quoted both as `%` of total variance and as `f_stat / f_meso`, the `%` share of the non-short-lag `> 1 hr` signal) is classified as **rejected** only when its empirical pass rate across independent synthetic realizations is strictly `< 5%` (`≤ 1/40` for `N = 40`, `≤ 1/24` for `N = 24`) against the observed 95% encounter-bootstrap bounds:
  - **2-way ACF pincer:** `R_lo/me ≤ 0.3531` AND `C_far ≥ +0.1181`.
  - **3-way (+ revisit):** 2-way AND `C_rev(14–28 h) ≤ +0.0618`.
  - **OOS spatial map (data-space, §4.4):** `r_OOS(Δt ≥ 12 h) ≤ +0.0562`.

**1. Dependence on assumed temporal timescale `τ_tm` (reference `5°` exp + `3°` OU jitter, `T_err = 6 hr`, `f_meso = 0.45`, `30%` `0.4 h` AR + `25%` white, `N = 40` realizations per cell):**

| `f_stat` total [% of non-short-lag `f_stat/0.45`] | `τ_tm = 1.5 h`: med `R_lo/me, C_far, C_rev, r_OOS` | `τ_tm = 1.5 h`: `2w / 3w / OOS` (`/40`) | `τ_tm = 2.5 h` (ref): med `R_lo/me, C_far, C_rev, r_OOS` | `τ_tm = 2.5 h`: `2w / 3w / OOS` (`/40`) | `τ_tm = 3.5 h`: med `R_lo/me, C_far, C_rev, r_OOS` | `τ_tm = 3.5 h`: `2w / 3w / OOS` (`/40`) |
|---|---|---|---|---|---|---|
| `0% [0%]` | `-0.03, +0.11, -0.002, -0.013` | `17 / 17 / 40` | `-0.02, +0.18, -0.012, -0.027` | `38 / 38 / 40` | `+0.10, +0.22, -0.003, -0.014` | `39 / 39 / 38` |
| `10% [22%]` | `+0.23, +0.11, +0.029, +0.061` | `18 / 17 / 18` | `+0.18, +0.17, +0.027, +0.051` | `38 / 34 / 22` | `+0.20, +0.22, +0.025, +0.041` | `39 / 38 / 27` |
| `15% [33%]` | `+0.37, +0.13, +0.056, +0.106` | `12 / 11 / 3` | `+0.27, +0.20, +0.050, +0.091` | `32 / 28 / 8` | `+0.27, +0.22, +0.044, +0.101` | `33 / 25 / 11` |
| **`20% [44%]`** | `+0.43, +0.14, +0.072, +0.144` | `5 / 1* / 2` | **`+0.35, +0.18, +0.069, +0.144`** | **`20 / 13 / 3`** | `+0.34, +0.21, +0.070, +0.121` | `21 / 13 / 1*` |
| `25% [56%]` | `+0.47, +0.16, +0.089, +0.172` | `6 / 5 / 1*` | `+0.36, +0.17, +0.076, +0.148` | `19 / 8 / 0*` | `+0.46, +0.21, +0.093, +0.169` | `4 / 2 / 0*` |
| **`30% [67%]`** | `+0.52, +0.17, +0.104, +0.216` | `2 / 2 / 0*` | **`+0.48, +0.18, +0.109, +0.206`** | **`6 / 1* / 0*`** | `+0.47, +0.20, +0.102, +0.186` | `2 / 0* / 0*` |
| **`35% [78%]`** | `+0.57, +0.18, +0.117, +0.233` | `0* / 0* / 0*` | **`+0.57, +0.18, +0.121, +0.243`** | **`1* / 0* / 0*`** | `+0.52, +0.19, +0.120, +0.221` | `0* / 0* / 0*` |
| `40% [89%]` | `+0.63, +0.16, +0.148, +0.257` | `0* / 0* / 0*` | `+0.59, +0.19, +0.136, +0.257` | `0* / 0* / 0*` | `+0.62, +0.21, +0.156, +0.284` | `0* / 0* / 0*` |
| `45% [100%]` | `+0.67, +0.19, +0.170, +0.300` | `0* / 0* / 0*` | `+0.67, +0.18, +0.167, +0.297` | `0* / 0* / 0*` | `+0.67, +0.18, +0.162, +0.304` | `0* / 0* / 0*` |

*(`*` denotes pass rate `< 5%`, i.e., `≤ 1/40`. Notice why `τ_tm` strongly affects `2-way` and `3-way` pass rates: at `τ_tm = 1.5 hr`, `e^{-2.1/1.5} = 0.25` is small enough that even `f_stat = 0%` fails `C_far ≥ +0.118` in `23/40` draws [`C_far = +0.11`] and the smaller temporal `C_me` raises `R_lo/me` for any nonzero `f_stat`; note also the finite-sample fluctuation at `τ_tm = 1.5 hr` between `f_stat = 20%` [`1/40` 3-way] and `25%` [`5/40` 3-way], so monotonic `< 5%` rejection on 2-way/3-way locks in at `≥ 35%` [`78%` non-short-lag]. Conversely, at `τ_tm = 2.5 hr`, `20%` total [`44%` non-short-lag] passes `20/40` [2-way] and `13/40` [3-way], `30%` [`67%`] still passes `6/40` [2-way] while dropping to `1/40` [3-way], and `35%` [`78%`] drops to `1/40` [2-way] and `0/40` [3-way]. Because temporal correlation with `τ_tm ≤ 3.5 hr` has decayed to `≤ 3%` by `Δt ≥ 12 hr`, data-space `r_OOS` is nearly invariant to `τ_tm`, rejecting `≥ 25%` total [`≥ 56%` non-short-lag] across all three `τ_tm`—though it still depends on the spatial/jitter model below.)*

**2. Dependence on static spatial scale, dimensionality, & mapping error (`τ_tm = 2.5 hr`, `f_meso = 0.45`, `N = 24` per cell; `N = 40` for reference):**

| Static spatial & error model | `< 5%` rej. (2-way) total `[non-short-lag]` | `< 5%` rej. (3-way) total `[non-short-lag]` | `< 5%` rej. (OOS map) total `[non-short-lag]` | Pass at `20% [44%]` (`2w / 3w / OOS`) | Pass at `30% [67%]` (`2w / 3w / OOS`) | Pass at `45% [100%]` (`2w / 3w / OOS`) |
|---|---|---|---|---|---|---|
| `5°` + empirical `ΔV` (`std=37.2 km/s`) | `≥ 20% [44%]` (`0/24`) | `≥ 20% [44%]` (`0/24`) | `≥ 20% [44%]` (`0/24`) | `0/24, 0/24, 0/24` | `0/24, 0/24, 0/24` | `0/24, 0/24, 0/24` |
| `5°` + `2°` OU jitter (`T_err=6 h`) | `≥ 25% [56%]` (`1/24`) | `≥ 25% [56%]` (`0/24`) | `≥ 20% [44%]` (`1/24`) | `6/24, 3/24, 1/24` | `1/24, 0/24, 0/24` | `0/24, 0/24, 0/24` |
| `10°` + `3°` OU jitter (`T_err=6 h`) | `≥ 25% [56%]` (`1/24`) | `≥ 25% [56%]` (`0/24`) | `≥ 20% [44%]` (`0/24`) | `7/24, 2/24, 0/24` | `0/24, 0/24, 0/24` | `0/24, 0/24, 0/24` |
| `5°` + `50 km/s` OU (`T_err=6 h`) | `≥ 30% [67%]` (`0/24`) | `≥ 25% [56%]` (`0/24`) | `≥ 20% [44%]` (`0/24`) | `11/24, 2/24, 0/24` | `0/24, 0/24, 0/24` | `0/24, 0/24, 0/24` |
| **`5°` + `3°` OU jitter (ref, `N=40`)** | **`≥ 35% [78%]` (`1/40`)** | **`≥ 30% [67%]` (`1/40`)** | **`≥ 25% [56%]` (`0/40`)** | **`20/40, 13/40, 3/40`** | **`6/40, 1/40, 0/40`** | **`0/40, 0/40, 0/40`** |
| `3°` + `3°` OU jitter (`T_err=6 h`) | `≥ 35% [78%]` (`0/24`) | `≥ 35% [78%]` (`0/24`) | `≥ 25% [56%]` (`1/24`) | `15/24, 14/24, 5/24` | `2/24, 2/24, 1/24` | `0/24, 0/24, 0/24` |
| `2D 5°` + `3°` 2D lon/lat jitter | `≥ 45% [100%]` (`0/24`) | `≥ 35% [78%]` (`1/24`) | `≥ 35% [78%]` (`0/24`) | `18/24, 16/24, 10/24` | `8/24, 6/24, 2/24` | `0/24, 0/24, 0/24` |
| `5°` + `6°` OU jitter (`T_err=6 h`) | `≥ 45% [100%]` (`1/24`) | `≥ 45% [100%]` (`1/24`) | `≥ 30% [67%]` (`1/24`) | `22/24, 21/24, 7/24` | `4/24, 3/24, 1/24` | `1/24, 1/24, 0/24` |

**3. Noise-split, `T_err`, `+2°` opposite-leg shift, & parametric 2D ACF cross-checks:**
- *Noise-split invariance (`f_meso ∈ {0.40, 0.45, 0.50}`, reference `5° + 3°` jitter, `τ_tm = 2.5 hr`, `N = 24`/`40`):* When quoted as a **share of the non-short-lag signal (`f_stat / f_meso`)**, `44%` (`18%, 20%, 22%` total) passes 3-way in `9/24 (38%), 13/40 (33%), 7/24 (29%)`, while **`67%` (`27%, 30%, 33%` total) is consistently rejected at `< 5%` on 3-way (`0/24, 1/40, 1/24`) and OOS (`0/24, 0/40, 0/24`)**, and `78%` (`31%, 35%, 39%` total) is rejected on 2-way (`0/24, 1/40, 0/24`). Expressing the constraint as a share of the non-short-lag signal is therefore substantially cleaner than as a share of total variance.
- *Mapping-error timescale (`T_err = 2, 6, 18 hr`) & `+2°` systematic opposite-leg shift (`5° + 3°` jitter, `τ_tm = 2.5 hr`, `N = 24`/`40`):* Varying `T_err` across `2, 6, 18 hr` leaves the pattern unchanged: `20%` total (`44%` non-short-lag) is not excluded on 2-way/3-way (`7/24, 20/40, 7/24` 2-way; `3/24, 13/40, 5/24` 3-way), `30%` (`67%` non-short-lag) is rejected on 3-way across all three (`0/24, 1/40, 0/24`) and on `r_OOS` (`0/24, 0/40, 0/24`), and `35%` (`78%`) is rejected on 2-way (`1/24, 1/40, 0/24`). Adding a `+2°` systematic longitude offset between opposite legs (matching the `≤ 2°` plasma turnaround peak offset) shifts reference `r_OOS` medians only slightly (`+0.144 → +0.127` at `20%`, `+0.148 → +0.126` at `25%`, `+0.206 → +0.185` at `30%`), preserving `< 5%` rejection at `≥ 25%` total (`≥ 56%` non-short-lag: `1/40` at `25%`, `0/40` at `≥ 30%`; `0/24` to `1/24` at `30%` for `T_err = 2, 18 hr`).
- *Untested-assumption stress tests & Clopper–Pearson CIs (`mixture_stress_tests.py` → `mixture_stress_results.json`, `N = 24` per cell):*
  - *Two-scale broadband temporal background (`0.55 OU(1.5 h) + 0.45 OU(5.0 h)`, matching observed `detNone` `R_lo/me = +0.09`, `C_far = +0.178`, `C_rev = -0.002`, `r_OOS = -0.028`, `24/24` pass at `f_stat = 0%`) + static `5° + 3°` jitter:* `20%` total (`44%` non-short-lag) is still not excluded (`6/24` 2-way & 3-way, `2/24` `r_OOS`), while `≥ 25%` (`≥ 56%` non-short-lag) is rejected on 3-way (`0/24` at `25%`, `1/24` at `30%`, `0/24` at `≥ 35%`) and `r_OOS` (`0/24`, including with a `+2°` leg shift).
  - *Oscillatory bandpass static (`λ = 10°`, `3°` jitter) + `τ_tm = 2.5 h` temporal:* Opposite-leg `r_OOS` alone cannot exclude jittered periodic `λ = 10°` structure (`14/24` pass even at `45%` [`100%` static] because `3°` jitter washes out `λ = 10°` over `≥ 12 h`), but the 2-way Bochner pincer (`C_far ≥ +0.118`) still rejects `≥ 25%` total (`≥ 56%` non-short-lag: `0/24` pass on 2-way & 3-way; `2/24` at `20%` [`44%`], `15/24` at `10%` [`22%`]), illustrating why both arms of the discriminator are required.
  - *Non-Gaussian intermittent static (`log10(0.05 exp(1.2 S) + 0.005)`) + `τ_tm = 2.5 h` temporal:* Tracks the Gaussian reference closely (`20%` [`44%`]: `15/24` 2-way, `10/24` 3-way; `35%` [`78%`]: `1/24` 2-way & 3-way; `30%` [`67%`]: `0/24` on `r_OOS` even with a `+2°` shift; `45%` [`100%`]: `0/24` everywhere).
  - *Finite-encounter mean-subtraction conservatism & Clopper–Pearson 95% CIs:* Comparing exact infinite-domain analytic predictions against the `N = 40` reference MC medians confirms that per-encounter mean subtraction lowers `R_lo/me` by `~0.12–0.15` (`0.35` vs `0.49` at `20%`; `0.67` vs `0.82` at `45%`), making our empirical synthetic controls strictly conservative. Exact Clopper–Pearson 95% CIs on the primary `N = 40` (`τ_tm = 2.5 h`) 3-way pass rates are `[18.6%, 49.1%]` at `20%` (`13/40`), `[0.1%, 13.2%]` at `30%` (`1/40`), and `[0.0%, 8.8%]` at `35%` (`0/40`).
- *Fully profile-optimized 28-orbit LOEO-CV Wilcoxon test & `τ_tm`-free `C_rev` ratio (`profile_loeo_mixture.py` → `profile_loeo_mixture_results.json`):* To remove both the fixed `(5°, 3°, 6 h)` template assumption and any fixed `τ_tm` assumption simultaneously, we freely optimize all 8 nuisance parameters (`A_f, τ_f ≤ 0.6 h, A_m, Δθ_0 ∈ [3, 10]°, σ_φ ≤ σ_cap, T_err ∈ [0.5, 48] h, τ_p ∈ [0.8, 20] h, c_0 ∈ [-0.03, 0.15]`) on each of the 28 leave-one-encounter-out folds at every fixed `α_s` and apply a one-sided paired Wilcoxon test on held-out orbit MSE (`MSE_e(α_s) > MSE_e(0)`). At `σ_φ ≤ 3°`, `α_s = 44%` (`~20%` total) is unexcluded (`R² = 0.8816, LOEO = 0.1424, p = 0.416`) and `67%` gives `p = 0.123`, while significant out-of-sample degradation (`p < 0.05`) occurs at **`α_s ≥ 78%` (`LOEO = 0.1452, p = 0.047`; `89%`: `p = 0.021`, leave-one-orbit-out jackknife max `p = 0.037`; `100%`: `LOEO = 0.1473, p = 0.012`, jackknife max `p = 0.020` dropping most influential orbit `E05`, with `E01–E12: p = 0.102`, `E13–E28: p = 0.037`)**; at `σ_φ ≤ 6°`, `α_s = 44%` (`p = 0.677`) and `67%` (`p = 0.206`) remain unexcluded while **`α_s ≥ 89%` (`LOEO = 0.1451, p = 0.045`; `100%`: `LOEO = 0.1462, p = 0.020`, jackknife max `p = 0.035`)** is significantly degraded—closely corroborating the Monte Carlo 2-way ACF thresholds. Synthetic mirror-image calibration at `σ_φ ≤ 3°` confirms unbiased recovery: true `0%` static rejects both `44%` (`LOEO 0.1248 → 0.1275, p = 9.3 × 10^{-4}`) and `100%` (`0.1330, p = 1.1 × 10^{-6}`); true `50%` static minimizes `LOEO` at `44%` (`0.1382 → 0.1379, p = 0.732`) while rejecting `100%` (`0.1413, p = 0.024`); and true `100%` static inverts completely (`LOEO 0.1542 → 0.1514`, `19/28` orbits improved, `p = 0.955`). Independently, for any non-oscillatory temporal process (`C_rev^T(14–28 h) ≥ 0`), the `τ_tm`-free upper-CI ratio `C_rev,95hi / C_rev^{S,45%}` (using `C_rev,95hi = +0.0618` enc-sub / `+0.0724` no-sub) spans `f_stat ≤ 9.7%` (`21.5%` meso; no-sub `11.3%` [`25.0%`]) for `5° + emp ΔV`, `16.7%` (`37.1%`; no-sub `19.4%` [`43.2%`]) for reference `5° + 3°` jitter, up to `25.2–26.0%` (`56.0–57.7%`; no-sub `29.4–30.3%` [`65.3–67.3%`]) for `2D 5°` and `5° + 6°` jitter—explaining how finite-realization dispersion shifts `< 5%` pass-rate rejection above these median ratios.
- *Exact analytic 2D ACF additive-mixture profile (`detNone`, `133` cells, `fig7` d):* Fitting `C(Δθ, Δt) = A_f e^{-Δt/τ_f} + A_s K_OU(Δθ, Δt; 5°, 3°, 6 h) + A_t e^{-Δt/τ_p} + c_0` (`τ_f ≤ 0.6 hr`, `c_0 ∈ [-0.03, 0.15]`) directly to the observed `detNone` 2D ACF yields a free best-fit static mesoscale share `α_s = A_s / (A_s + A_t) = 0.053` (`A_s = 0.019, A_t = 0.341, τ_p = 3.79 hr, w_R² = 0.9068`), with `B = 400` encounter-bootstrap median `0.055`, 95% CI `[0.000, 0.224]` (`p95 = 0.198`, `A_s p95 = 0.083`; free point estimates across `(3°, 3°)`, `(10°, 3°)`, and `(5°, 6°)` are `0.070, 0.053, 0.103`). Fixing `α_s = 0.00, 0.22, 0.33, 0.44, 0.56, 0.67, 0.78, 0.89, 1.00` degrades `w_R²` monotonically (`0.9064, 0.9017, 0.8873, 0.8656, 0.8412, 0.8163, 0.7918, 0.7682, 0.7455`) and increases 28-fold `LOEO-CV` RMSE from `0.1420` (`α_s=0`) and `0.1417` (`0.22`) to `0.1430` (`0.44`), `0.1451` (`0.67`), and `0.1481` (`1.00`). Because this parametric fit assumes exact exponential+OU kernel shapes across all `133` cells, we present both the parametric 2D ACF estimate (`α_s ≲ 22%` of mesoscale) and the non-parametric realization-test rejection ranges (`≥ 20–45%` total / `≥ 44–100%` non-short-lag on 2-way/3-way, `≥ 20–35%` / `≥ 44–78%` on `r_OOS`) without claiming a single universal upper bound.

### 4.4 Optimally Tuned Analytic `Static+OU` Profile Fit, Paired Turnaround Revisits, & Invariance Checks (`extra_discriminator_results.json`)

1. **Exact analytic closed-form `Static(3–10°) + OU Jitter + Short-Lag AR Noise` fit on `detNone` 2D ACF:**
   To test *optimally tuned* static-pattern controls directly without RFF sampling variance, we fit the exact closed-form convolution `C_model(Δθ, Δt) = A_f e^{-Δt/τ_f} + A_s E[e^{-|Δθ+ξ|/Δθ_0}] + c_0` (evaluated overflow-safely via `erfcx`, verified against Monte Carlo to `<0.003`) across maximum allowed `σ_φ` (`Δθ_0 ∈ [3, 10]°`, `T_err ∈ [0.5, 48] hr`, `τ_f ≤ 0.6 hr`):

| Model on `detNone` 2D ACF (`n_cells = 133`) | `w_R²` (phys. `c_0 ≥ -0.03`) | `w_RMSE` | `28-fold LOEO-CV` | `w_R²` (free `c_0 ≥ -0.5`) |
|---|---|---|---|---|
| **`mixed_2comp`** (`τ_f=0.46 h, τ_p=3.86 h, Δθ_0=23.9°, c_0=+0.001`) | **`0.9095`** | **`0.0363`** | **`0.1420`** | — |
| **`temporal_2comp`** (`τ_f=0.53 h, τ_p=4.01 h, c_0=-0.004`) | **`0.9064`** | **`0.0369`** | **`0.1420`** | — |
| `Static+OU` (`exp`, `σ_φ ≤ 2.0°`) | `0.7603` | `0.0590` | — | `0.7603` |
| `Static+OU` (`exp`, `σ_φ ≤ 3.0°`) | `0.7659` | `0.0583` | `0.1477` | `0.7659` |
| `Static+OU` (`gauss`, `σ_φ ≤ 3.0°`) | `0.7771` | `0.0569` | — | — |
| `Static+OU` (`exp`, `σ_φ ≤ 3.0°`, `τ_f ≤ 0.8 hr`) | `0.8057` | `0.0532` | — | — |
| `Static+OU` (`exp`, `σ_φ ≤ 6.0°`) | `0.7908` | `0.0552` | `0.1462` | `0.8030` (`σ_φ=5°`: `0.789`) |
| `Static+OU` (`gauss`, `σ_φ ≤ 6.0°`) | `0.8076` | `0.0529` | — | — |
| `Static+OU` (`exp`, `σ_φ ≤ 15.0°`) | `0.8271` | `0.0501` | `0.1448` | `0.8810` (`c_0 = -0.178`) |
| `Static+OU` (`exp`, `σ_φ ≤ 50.0°`) | `0.8448` (`σ=44.5°`) | `0.0475` | — | `0.9087` (`σ=44.6°, c_0=-0.200`) |

   *Synthetic mirror-image sanity check:* On `N = 4` realizations of `comb_sp5_jit3_ar40_w25`, the exact same fitter recovers `Δθ_0 = 4.88°` (true `5.0°`) and `T_err = 6.36 hr` (true `6.0 hr`) with `Static+OU(σ_φ ≤ 3.5°)` achieving `R² = 0.8692` (`RMSE = 0.0290`) vs `temporal_2comp` `R² = 0.7340` (`RMSE = 0.0407`)—the exact opposite of the real PSP data.

2. **Paired opposite-leg corotation-turnaround revisits (`|Δθ| < 1.5°`, identical `(t_1, t_2)` pairs where `φ̇_ss` reverses sign, `B = 1000` bootstrap 95% CIs):**
   All plasma tracers are empirically radially normalized identically to `lz_pk_rn` (`vr_rn`, `r2np_rn = radial_normalize(r² n_p)`, `tp_rn`) to remove `1/r²` spherical expansion trends:

| Series (identical pairs) | `3–8 h` (`n=4,556`) | `8–16 h` (`n=14,684`) | **`16–32 h` (`n=27,747`)** | `32–60 h` (`n=9,885`) | `16–32 h` shift scan `Δφ = -2°, 0°, +2°` |
|---|---|---|---|---|---|
| **`r2np_rn` (`r² n_p`)** | `+0.862 [+0.762, +0.915]` | `+0.776 [+0.688, +0.845]` | **`+0.601 [+0.467, +0.736]`** | `+0.202 [-0.109, +0.515]` | `+0.626, +0.603, +0.470` |
| **`vr_rn` (`V_R`)** | `+0.822 [+0.720, +0.886]` | `+0.707 [+0.595, +0.786]` | **`+0.486 [+0.341, +0.620]`** | `+0.301 [-0.255, +0.553]` | `+0.499, +0.481, +0.444` |
| **`tp_rn` (`T_p`)** | `+0.648 [+0.533, +0.755]` | `+0.564 [+0.410, +0.716]` | **`+0.381 [+0.216, +0.559]`** | `+0.266 [-0.059, +0.459]` | `+0.407, +0.379, +0.326` |
| **`lz_pk_rn` (SB patches)** | `+0.071 [+0.007, +0.139]` | `+0.054 [-0.012, +0.122]` | **`-0.011 [-0.115, +0.071]`** | `+0.026 [-0.057, +0.122]` | `+0.014, -0.016, -0.100` (all `[-6°..+6°]` in `[-0.10, +0.01]`) |

   Because `r² n_p`, `V_R`, and `T_p` remain strongly correlated across the exact same `27,747` revisit pairs and peak within `≤ 2°` of `Δφ = 0°`, ballistic mapping accurately reconnects to the same coronal streams without a large systematic longitude shift—while switchback-patch modulation has already decorrelated to zero everywhere in `Δφ ∈ [-6°, +6°]`. Because macro-scale solar-wind streams have larger angular widths (`~10–20°`) than `5°` patches, we also evaluated `3–5°` static controls (with matched `C_me` via `40%` AR + `25%` white noise) on the **exact same `27,747` paired turnaround pairs** and on the radial-shell split (`N = 8` realizations each):

| Control (`N = 8`, identical pairs) | Paired turnaround `16–32 h` med [IQR] | `R_lo/me (18–35 R_⊙)` | `R_lo/me (≥ 35 R_⊙)` | `ΔR = (18–35) − (≥ 35)` |
|---|---|---|---|---|
| **Observed PSP `E01–E28`** | **`-0.011 [-0.115, +0.071]`** (95% CI) | **`+0.060 [-0.216, +0.331]`** | **`+0.221 [+0.071, +0.340]`** | **`-0.161 [-0.449, +0.138]`** |
| `comb_sp5_jit3_ar40_w25` | `+0.130 [+0.095, +0.154]` | `+0.517` | `+0.593` | `-0.116` |
| `comb_sp5_V50_ar40_w25` | `+0.129 [+0.116, +0.142]` | `+0.680` | `+0.622` | `+0.033` |
| `comb_sp5_V100_T4_a35w25` | `+0.095 [+0.062, +0.108]` | `+0.603` | `+0.549` | `+0.057` |
| `comb_sp5_empDV_ar40_w25` | `+0.182 [+0.163, +0.202]` | `+0.675` | `+0.677` | `+0.001` |
| `comb_sp3_jit3_ar40_w20` | `+0.099 [+0.077, +0.121]` | `+0.444` | `+0.548` | `-0.102` |
| `mix_sp5_tau3.5_a35w25` (mixed ref.) | `-0.021 [-0.037, +0.001]` | `+0.083` | `+0.050` | `-0.011` |

   Every static `3–5°` control retains positive turnaround correlation (`+0.095` to `+0.182`, above the observed upper 95% CI `+0.071`) and high inner-shell persistence (`R_lo/me(18–35 R_⊙) = +0.444` to `+0.680`, above the observed upper 95% CI `+0.331`), whereas the mixed `5°, τ = 3.5 hr` model (`-0.021`, `+0.083`) matches the observations. Evaluated orbit-by-orbit across the `24` individual encounters with `≥ 50` paired `16–32 hr` turnarounds, non-parametric one-sided Wilcoxon signed-rank tests confirm that the stream tracers exceed switchback persistence consistently across independent orbits (`r² n_p` orbit median `+0.650`, `19/24` higher, `p = 6.2 × 10^{-4}`; `V_R` `+0.479`, `19/24`, `p = 0.016`; `T_p` `+0.488`, `18/24`, `p = 0.0048`; vs `lz_pk_rn` `+0.014`).

3. **Radial-shell ballistic-error sign test, weighting & constant-radius invariance, non-Gaussian/multiscale stress tests, & raw 1-min 24-hr corotation ACF:**
   - *Radial sign test:* `R_lo/me(18–35 R_⊙) = +0.060 [-0.216, +0.331]` vs `R_lo/me(≥ 35 R_⊙) = +0.221 [+0.071, +0.340]`, difference `-0.161 [-0.449, +0.138]` (`P(diff > 0) = 0.169`)—opposite in sign to ballistic velocity-error controls (`50 km/s`: `+0.033`; `100 km/s`: `+0.057`; empirical `ΔV`: `+0.001`), because ballistic longitude error `δφ_ball ∝ r − 2.5 R_⊙` is `~2.3×` smaller at `25 R_⊙` than at `55 R_⊙`.
   - *Subsample, orbit-level, & constant-radius invariance:* Restricting strictly to `r ≥ 18 R_⊙` gives `R_lo/me = 0.213 [0.079, 0.347]`, and restricting strictly to nearly constant radius `|Δr| < 3 R_⊙` (`n_lo = 57,916` near-corotation pairs) gives `C_me = +0.213 → C_lo = +0.052`, `R_lo/me = 0.246` (ruling out radial-change artifacts between pair endpoints). Equal-encounter weighting across `28/28` independent orbits gives median `R_lo/me = 0.204` (`IQR [0.022, 0.551]`, ratio of means `0.223`), with `19/28` (`67.9%`) below the analytic Bochner bound `0.45` (one-sided Wilcoxon signed-rank `p = 0.0078`, sign test `p = 0.044`). Solar-cycle splits give `E01–E12`: `0.208 [0.053, 0.333]` (`C_far = +0.180`) and `E13–E28`: `0.249 [0.006, 0.509]` (`C_far = +0.169`).
   - *Non-Gaussian, multiscale-jitter, & discontinuous-jump stress tests (`N = 8` each, `detNone`):* Replacing the Gaussian static `5°` field with the nonlinear switchback proxy `log10(0.05 exp(1.2 S) + 0.005)` (`R_lo/me = 0.634 [0.62, 0.65], C_far = +0.149, C_rev = +0.144, 0/8` pass) or positive-only intermittent `max(S+0.3, 0)^2` (`0.573 [0.51, 0.63], C_far = +0.122, C_rev = +0.105, 0/8` pass), or replacing single-scale jitter with two-timescale OU jitter (`2°@1 h + 3°@12 h`: `0.793 [0.76, 0.86], C_far = +0.139, C_rev = +0.138, 0/8` pass), yields **`0/24` joint overlap**. By contrast, non-stationary discontinuous connectivity jumps (Poisson `8°` steps every `6 hr` on static `5°`) drop `R_lo/me` to `0.441 [0.37, 0.51]` (`C_far = +0.121, C_rev = +0.061`, `1/8` joint overlap), quantitatively delineating the boundary of what single-spacecraft data can exclude.
   - *Raw 1-min un-detrended corotation out to 24 hr (`v_ss < 0.25°/hr`, zero 10-min binning, zero encounter-mean subtraction):* `C(1m)=0.834`, `C(10m)=0.474`, `C(1h)=0.231`, `C(2h)=0.157 [0.132, 0.183]`, `C(6h)=0.061`, `C(10h)=0.043 [0.019, 0.067]`, `C(12h)=0.010 [-0.015, +0.040]` (`n = 154,748`), `C(24h)=+0.031 [-0.014, +0.079]` (`n = 113,837`), giving `C(12h)/C(2h) = 0.066 [-0.101, +0.246]` (well below the 1D Bochner bound `sqrt(2/12) = 0.408`).

4. **Model-free data-space out-of-sample opposite-leg static spatial-map prediction (`Δt ≥ 12 hr`, zero 2D ACF binning) & high-amplitude switchback duty cycles (`z > 0.25`, `z > 0.50`):**
   Bypassing autocorrelation binning completely, we predict each held-out sample directly in data space using an exponential spatial kernel (`ℓ = 3°`, `dθ ≤ 2°`) trained **solely** on opposite-leg turnaround samples separated by `Δt ≥ 12 hr` (`n = 5,963` held-out samples across `E = 25` encounters; `B = 1000` encounter bootstrap 95% CIs). Kernel-averaging opposite-leg samples suppresses `0.4 hr` AR and white noise on the training leg, boosting any real static `3–5°` field's out-of-sample predictive skill `r_OOS` sharply above single-pair correlations:
   - **Observed solar-wind stream tracers:** `r² n_p` `r_OOS = +0.545 [+0.330, +0.687]`, `V_R` `+0.434 [+0.225, +0.601]`, `T_p` `+0.431 [+0.253, +0.579]`.
   - **Observed switchback modulation (continuous & high-amplitude duty cycles):** `log_10(z_parker + 0.005)` `r_OOS = -0.024 [-0.121, +0.056]`, `sb_frac_025` (`z > 0.25`) `-0.010 [-0.062, +0.056]` (`detNone` `R_lo/me = 0.109`, `C_rev(14–28 h) = +0.010 [-0.016, +0.035]`), and `sb_frac_05` (`z > 0.50`) `-0.010 [-0.049, +0.036]` (`detNone` `R_lo/me = 0.242`, `C_far = +0.202`, `C_rev = +0.014 [-0.004, +0.035]`).
   - **Combined noisy/jittered static `3–5°` controls (`N = 8` each, `0/32` overlap with observed upper 95% CI `+0.056`):** `comb_sp5_jit3_ar40_w25` `med r_OOS = +0.270 [min +0.164, max +0.334]`, `comb_sp5_V50_ar40_w25` `+0.298 [+0.212, +0.377]`, `comb_sp5_empDV_ar40_w25` `+0.373 [+0.313, +0.428]`, and `comb_sp3_jit3_ar40_w20` `+0.201 [+0.129, +0.269]`, whereas mixed `5°, τ = 3.5 hr` (`mix_sp5_tau3.5_a35w25`) gives `-0.029 [-0.079, +0.027]` (`8/8` overlap).

### 4.5 High-Resolution 1-min ACF (`556,228` samples) & Ratio Test

| `v_ss` bin [°/hr] | `v_mean` | `r_mean` [R_⊙] | `n_1m` | `C(1m)` | `C(10m)` | `C(30m)` | `C(60m)` | `C(120m)` | `C(60m)/C(10m)` | `C(120m)/C(30m)` |
|---|---|---|---|---|---|---|---|---|---|---|
| `[0.00, 0.15)` | 0.08 | 39.1 | 120,752 | 0.83 | 0.46 | 0.30 | 0.22 | 0.16 | 0.469 | 0.516 |
| `[0.15, 0.30)` | 0.23 | 46.2 | 142,629 | 0.84 | 0.49 | 0.33 | 0.25 | 0.17 | 0.507 | 0.522 |
| `[0.30, 0.55)` | 0.41 | 53.3 | 183,261 | 0.82 | 0.45 | 0.30 | 0.21 | 0.14 | 0.466 | 0.476 |
| `[0.55, 1.00)` | 0.68 | 43.1 | 59,291 | 0.79 | 0.43 | 0.29 | 0.19 | 0.14 | 0.446 | 0.468 |
| `[1.00, 1.80)` | 1.32 | 18.5 | 23,770 | 0.69 | 0.36 | 0.27 | 0.21 | 0.16 | 0.577 | 0.595 |
| `[1.80, 3.00)` | 2.38 | 14.5 | 16,888 | 0.63 | 0.28 | 0.15 | 0.09 | 0.05 | 0.326 | 0.352 |
| `[3.00, 5.60)` | 4.06 | 11.3 | 9,637 | 0.46 | 0.16 | 0.09 | 0.06 | 0.03 | 0.367 | 0.314 |

Ratio regression `ln[C(t2)/C(t1)] = -(t2-t1)(τ_0^{-1} + v_ss Δθ_0^{-1})`:
- `C(120m)/C(30m)`: `τ_0^{-1} = 0.413 ± 0.065 hr^{-1}` (`τ_0 = 2.42 hr`), `Δθ_0^{-1} = 0.087 ± 0.096 deg^{-1}` (`95% CI [-0.048, +0.316]`, includes `0`; `Δθ_0 = 11.4°`, `≥ 3.16°`).
- `C(60m)/C(10m)`: `τ_0^{-1} = 0.836 ± 0.093 hr^{-1}` (`τ_0 = 1.20 hr`), `Δθ_0^{-1} = 0.106 ± 0.124 deg^{-1}` (`95% CI [-0.045, +0.461]`, `≥ 2.17°`).

### 4.6 48-hr PSD Broadband Continuum & Discrete-Patch Retest (Review Point 2)

| `v_ss` bin [°/hr] | `n_seg (E)` | `v_med` | `r_med` | `T_cent` (lin-`Δf`)* [hr] | Slope | Bump `3–8 h` |
|---|---|---|---|---|---|---|
| `[0.0, 0.2)` | 140 (27) | 0.12 | 38.2 | `2.25 [2.16, 2.35]` | `-0.88` | `1.14` |
| `[0.2, 0.4)` | 156 (28) | 0.28 | 47.5 | `2.24 [2.16, 2.33]` | `-0.88` | `1.13` |
| `[0.4, 0.7)` | 86 (26) | 0.49 | 56.7 | `2.27 [2.18, 2.34]` | `-0.90` | `1.18` |
| `[0.7, 1.4)` | 17 (13) | 1.03 | 19.0 | `2.23 [2.07, 2.41]` | `-0.85` | `1.65` |
| `[1.4, 5.5)` | 13 (7) | 2.31 | 14.9 | `2.47 [1.93, 3.42]` | `-1.03` | `1.45` |

*\*Note: Linearly spaced `rfft` bins bias `T_cent` toward `2.21–2.45 hr` for any pure scale-free `f^{-0.85..-1.03}` continuum (`d ln f` gives `4.43 hr` for `f^{-0.88}` and `4.90 hr` for `f^{-1.0}`), and a scale-free spatial `k^{-0.9}` spectrum maps to the same normalized `f P(f)`. The diagnostic finding is the scale-free slope and absence of a narrowband `f = v_ss / 5°` spectral peak (`bump_ratio_3_8h = 1.13–1.65`).*

**Discrete patch statistics & multi-realization static-pattern controls (`N_real = 12` each, `z_thr = 0.50σ`, `σ_sm = 20 min`):**

| Dataset / Control | `det12` Duration [hr] | `det12` FWHM [hr] | `det12` Cadence [hr] | `det12` Duration across `6 v_ss` bins [hr] | `detNone` (Dur / FWHM / Cad) [hr] |
|---|---|---|---|---|---|
| **Observed PSP `E01–E28`** (`N=1,377`) | **`1.33`** | **`1.17`** | **`5.17`** | `[1.50, 1.33, 1.33, 1.50, 1.00, 1.33]` | `1.50 / 1.17 / 5.17` (`slow 1.50, fast 1.17`) |
| `sp5_clean` (noiseless, `N=12`) | `2.50 [2.33, 2.67]` | `2.17` | `8.33 [8.17, 8.42]` | `[2.50, 2.67, 2.58, 2.50, 2.42, 1.75]` | `2.83 / 2.33 / 8.75` (`slow 3.50, fast 1.96`) |
| `sp5_n50_nojit` (`0°` jit, `50%` n) | `1.33 [1.33, 1.33]` | `1.17` | `5.00 [5.00, 5.17]` | `[1.33, 1.33, 1.50, 1.71, 1.62, 1.62]` | `1.50 / 1.33 / 5.46` (`slow 1.50, fast 1.50`) |
| `sp5_jit2_n45` (`2°` jit, `45%` n) | `1.33 [1.33, 1.33]` | `1.17` | `5.00 [5.00, 5.00]` | `[1.33, 1.33, 1.33, 1.58, 1.62, 1.50]` | `1.50 / 1.33 / 5.25` (`slow 1.50, fast 1.58`) |
| `sp5_jit3_n50` (`3°` jit, `50%` n) | `1.33 [1.33, 1.33]` | `1.17` | `4.83 [4.67, 4.83]` | `[1.33, 1.33, 1.33, 1.58, 1.50, 1.50]` | `1.50 / 1.17 / 5.17` (`slow 1.58, fast 1.50`) |
| `sp5_V50_n50` (`50 km/s`, `50%` n) | `1.33 [1.33, 1.33]` | `1.17` | `5.00 [4.83, 5.00]` | `[1.33, 1.33, 1.33, 1.50, 1.50, 1.50]` | `1.50 / 1.17 / 5.33` (`slow 1.50, fast 1.50`) |
| `sp3_jit2_n45` (`3°` field, `2°` jit) | `1.33 [1.33, 1.33]` | `1.17` | `5.00 [4.96, 5.00]` | `[1.33, 1.33, 1.50, 1.50, 1.54, 1.50]` | `1.50 / 1.25 / 5.17` (`slow 1.50, fast 1.50`) |
| `sp10_jit3_n50` (`10°` field, `3°` jit) | `1.33 [1.33, 1.33]` | `1.00` | `4.83 [4.83, 4.88]` | `[1.33, 1.33, 1.33, 1.42, 1.50, 1.50]` | `1.50 / 1.17 / 5.17` (`slow 1.50, fast 1.50`) |
| `sp5_jit3_ar40_w25` (amp-matched) | `1.33 [1.33, 1.33]` | `1.00` | `4.67 [4.67, 4.83]` | `[1.33, 1.33, 1.33, 1.33, 1.33, 1.50]` | `1.42 / 1.17 / 4.92` (`slow 1.33, fast 1.50`) |

Adding realistic short-lag noise (`0.4 hr`, `45–50%` variance) alone or with `2–3°` jitter / `50 km/s` speed error causes threshold crossings to be dominated by the smoothed short-lag fluctuations, matching the observed flat duration, FWHM, and cadence under both `det12` and `detNone`. Accordingly, **discrete-patch timing does not discriminate against a fixed `5°` spatial scale** (and our earlier claim to that effect is withdrawn). At `z_thr = 0.25σ` (`N=1,477`) and `0.75σ` (`N=1,128`), observed medians are `1.67 / 1.17 / 5.00 hr` and `1.17 / 1.00 / 5.83 hr`, with mapped width scaling `0.11° → 3.73°` at `0.50σ` (`E06` wavelet peak `5.29 hr × 0.93°/hr = 4.92°`, `E01` `0.12°`, `E10` `0.24°`).

### 4.7 Selected `det20` Sensitivity Highlights (`analysis_results.json`, 34 specs)
- **Ballistic & frame invariance:** `ball_Vbg12` (`τ_0=1.96, Δθ_0=200°`), `ball_const350` (`2.00, 17.7°`), `ball_parker_acc` (`1.97, 200°`), `pure_orbital_sc` (`2.00 hr [1.59, 2.67], Δθ_0=14.1° [4.34, 200]°`), `vr_near_only` (`1.97, 200°`).
- **Indicators & detrending:** `ind_lz_pk_eps4` (`τ_0=2.04, Δθ_0=34.9°`), `ind_ldB_parker` (`1.98 hr [1.56, 2.70], 23.9° [7.93, 200]°`), `ind_lz_mode24_rn` (`2.14 hr [1.73, 2.73], 13.1° [5.28, 84.7]°`), `ind_z_pk_linear` (`1.65 hr [1.25, 2.13], 3.93° [1.90, 18.69]`), `ind_sb_frac_025` (`1.66 hr [1.19, 2.07], 1.51° [0.94, 200]°`), `det_none_rad_only` (`2.40 hr [1.87, 3.37], 13.2° [3.35, 200]°`), `dt_min_2.0hr` (`2.96, 122°`).
- **Radial & solar-cycle splits:** `r_lt_18Rs` (`E=21`: `τ_0=5.02 [1.95, 200], Δθ_0=200° [3.96, 200]°`, `RMSE mix/sp/tm=0.057/0.060/0.056`), `r_18_35Rs` (`E=25`: `τ_0=3.48 [2.13, 5.26], Δθ_0=5.67° [2.47, 15.93]`, `0.043/0.094/0.047`), `r_ge_35Rs` (`E=28`: `τ_0=1.58 [1.34, 2.08], Δθ_0=200° [3.74, 200]°`, `0.029/0.078/0.029`); `E01–E12` (`τ_0=1.58 [1.25, 1.97], Δθ_0=5.47° [2.21, 200]°`), `E13–E28` (`τ_0=2.76 [1.84, 4.14], Δθ_0=18.7° [5.86, 178]°`).
- **Microstreams:** `VR_kms` (`τ_0=7.40 hr [5.96, 9.48], Δθ_0=15.3° [6.27, 200]°`, `RMSE 0.079/0.225/0.085`; `detNone`: `23.0 hr`, `R_lo/me=0.743`), `np_cm3` (`τ_0=6.45 hr, Δθ_0=10.8°`, `0.057/0.221/0.066`), `dBmag_rel` (`τ_0=1.97 hr, Δθ_0=200°`); zero-lag detrended correlations with `log_10(z_parker+0.005)`: `+0.156` (`V_R`), `+0.149` (`n_p`), `+0.165` (`T_p`), `+0.356` (`δ|B|/|B|`).

---

## 5. Figures
- `figures/fig1_trajectories_and_timeseries.png`: Non-monotonic `v_ss(r)` loops (E01–E28) and E01/E06/E22 time series.
- `figures/fig2_2d_spacetime_acf.png`: Observed `det20` 2D `C(|Δθ_ss|, Δt)` with `mixed_exp` contours, fixed-`Δt` slices (remaining positive across `|Δθ_ss|`), and fixed-`|Δθ|` slices with `mixed_2comp` fit.
- `figures/fig3_scan_speed_crossover.png`: 1-min un-detrended ACF curves (`0.08→4.06°/hr`), `C(120m)/C(30m)` & `C(60m)/C(10m)` ratio fits, 48-hr PSD scale-free `f^{-0.9}` continuum, and discrete patch statistics (`N=1,377`) explicitly overlaid with the noisy/jittered static `5°` control (`dur 1.33 h, cad 4.8 h`) showing why discrete-patch timing does not reject a fixed `5°` scale.
- `figures/fig4_sensitivity_forest.png`: Forest plot of `(Δθ_0, τ_0)` across 35 `det20` specifications.
- `figures/fig5_synthetic_calibration.png`: 4-panel synthetic calibration & review-response diagnostic: (a) `det20` `(R²_t, τ_0)` showing combined static controls overlap PSP data; (b) un-detrended Bochner pincer `(R_lo/me, C_far)` separating all purely static `≤ 6°` jitter / `≤ 100 km/s` / alternative-kernel / bandpass controls (`0%` joint overlap) with the `N = 40` mixture progression (`f_stat = 0–45%`); (c) un-detrended same-longitude revisit decay out to `54 hr` comparing PSP data against static controls and `f_stat = 10%, 20%, 30%` mixtures (`22%, 44%, 67%` of non-short-lag signal); (d) multi-realization (`N=12`) discrete-patch comparison showing noisy/jittered static `5°` matches observations.
- `figures/fig6_analytic_profile_and_turnarounds.png`: 3-panel additional discriminator figure: (a) optimally tuned exact analytic `Static(3–10°) + OU Jitter + Short-Lag AR Noise` profile `R²(σ_φ)` on `detNone` 2D ACF vs `temporal_2comp`/`mixed_2comp` (with synthetic mirror-image check); (b) paired opposite-leg corotation-turnaround revisits (`|Δθ| < 1.5°`, identical `(t_1, t_2)` pairs) contrasting radially-normalized `r² n_p`, `V_R`, and `T_p` against `log_10(z_parker + 0.005)` and matched synthetic static `5°` controls (`+0.13`, `+0.18`); (c) `16–32 hr` longitude-offset shift scan (`Δφ ∈ [-6°, +6°]`) confirming no hidden shifted switchback peak.
- `figures/fig7_mixture_sensitivity.png`: 4-panel static-vs-temporal mixture sensitivity figure (§4.3b, dual axes showing both `%` of total variance and `%` of non-short-lag `> 1 hr` signal `f_stat / 0.45`): (a) realization pass rates (`2-way`, `3-way`, `OOS`, `N = 40`) vs `f_stat` across `τ_tm = 1.5, 2.5, 3.5 hr` with the `< 5%` rejection rule marked; (b) `3-way` pass-rate model dependence across all 8 static spatial-scale & mapping-error configurations (`τ_tm = 2.5 hr`); (c) data-space opposite-leg `r_OOS` median/IQR vs `f_stat` showing near-invariance to `τ_tm` and scaling with jitter/dimensionality; (d) exact analytic 2D ACF additive-mixture profile `w_R²(α_s)` and 28-fold `LOEO-CV(α_s)` (`α_s = 5.3%`, 95% CI `[0.0%, 22.4%]`) overlaid with the fully nuisance-profiled `σ_φ ≤ 3°` and `σ_φ ≤ 6°` 28-orbit LOEO-CV curves (circled where paired Wilcoxon `p < 0.05`: `≥ 78%` and `≥ 89%`).

---

## 6. Limitations & Weakest Step
1. **Extreme / non-stationary mapping errors & coronal connectivity jumps:** Our un-detrended discriminator rules out static `3–10°` monotonic, non-Gaussian, and bandpass fields with stationary mapping error up to `σ_φ ≤ 6°` or `σ_V ≤ 100 km/s` (well above the measured `std(V_R - V_bg24) = 37.2 km/s`). However, it does **not** exclude much larger stationary jitter (`σ_φ ≳ 10°`, `T_err ≥ 18 hr`, `1/8` overlap, though underpredicting `C_me`) or non-stationary discontinuous PFSS connectivity jumps (e.g., Poisson `8°` footpoint jumps every `6 hr`: `R_lo/me = 0.441, C_rev = +0.061`, `1/8` overlap).
2. **Single-spacecraft degeneracy (`coronal time` vs `radial/propagating evolution`):** Even where static spatial fields with modest mapping error are excluded, a single spacecraft cannot distinguish intrinsic solar-source temporal evolution from radial evolution, Alfvénic dispersion, or stream-shear mixing in transit. Multi-spacecraft alignments (`PSP–SolO–Wind`) remain essential to isolate intrinsic coronal patch lifetimes.
3. **Low-`r` amplitude collapse & residual subordinate static / `5–15°` spatial envelope (`weakest step`):** Only `r < 16 R_⊙` spans `v_ss = 2–5.1°/hr` (`9,637` 1-min rows at `3–5.6°/hr`), where `C(1m)` drops `0.83 → 0.46` at `Δθ = 0.07°`. Thus `Δθ_0` is poorly constrained from above (`[5.64, 200]°`), and the `18–35 R_⊙` (`Δθ_0 = 5.67° [2.47, 15.93]`, `detNone` `5.19°`) and linear-`z` (`3.93°`) fits—together with our mixture sensitivity analysis (§4.3b, where `20%` of total variance [`44%` of the non-short-lag signal] passes readily for `5° + 3°` jitter at `τ_tm = 2.5 hr`, and up to `30–35%` [`67–78%`] passes under `2D 5°` or `6°` jitter on the 3-way ACF+revisit test)—leave open a substantial subordinate static component or `~5–15°` spatial envelope modulated by multi-hour variability.
4. **Ballistic mapping vs PFSS & `1-min` cadence:** We use ballistic constant-speed and Parker-accelerating mappings without PFSS expansion factors (cross-checked against `pure_orbital_sc`, which gives `R_lo/me = 0.110, C_far = +0.177`); `1-min` cadence characterizes patch-scale (`≥ 10–30 min` to `~24 hr`) modulation rather than sub-minute individual switchbacks.

---

## 7. Reproduction Command

Full self-contained reproduction from NASA CDAWeb HAPI (`~1.5 min` download + series build, `~14 min` analysis, `~16 min` synthetic control suite, `~3.5 min` analytic/turnaround/OOS-map/stress tests, `~21 min` 85-cell mixture-sensitivity suite, `~4 min` 19-cell mixture stress tests, and `~1 min` 28-orbit profile LOEO Wilcoxon test on 2 workers, `~12 s` figures):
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
