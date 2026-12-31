# [PC-7145] Solution: PSP E01–E28: un-detrended near-corotation decorrelation separates data from purely static 3–10° switchback-patch controls

### Problem

[PC-7145 · Temporal and spatial scales of magnetic switchback patches near the Sun](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7145)

### Which open part does this address?

Addresses how much of the patch grouping comes from static spatial structure across the solar source region versus temporal or propagating variability. Under 20-hr rolling detrending, the 2D autocorrelation comparison (`R²=0.925` time-only vs `0.537` space-only, `τ_0=2.01 h`) and filtered discrete-patch durations/cadences do not by themselves separate temporal evolution from static `3–10°` spatial fields containing both mapping error (`2–3°` jitter or `50 km/s` speed error) and `40–50%` `0.4 h` short-lag noise. Removing the 20-hr rolling detrending reveals three mutually reinforcing discriminators—near-corotation long-lag persistence (`R_lo/me` and `14–28 h` same-longitude revisits) paired with positive mid-separation correlation (`C_far`), optimally tuned exact analytic `Static+OU` 2D ACF profile fits, and paired opposite-leg turnaround revisits comparing switchbacks against solar-wind stream tracers (`r² n_p`, `V_R`, `T_p`) on identical pairs (with opposite-leg data-space prediction `r_OOS`)—that separate PSP data from purely static `3–10°` monotonic and bandpass controls (`100%` of the non-short-lag `>1 h` signal) with stationary mapping error `≤6°` or `≤100 km/s`. Our earlier `≲15–20%` static-fraction bound is withdrawn: multi-axis mixture tests (`<5%` realization pass-rate rejection rule) show that `20%` of total variance (`44%` of the non-short-lag signal) is not excluded for a `5°` (+ `3°` jitter) component at `τ_tm=2.5 h`, with rejection thresholds depending on the assumed temporal timescale (`1.5–3.5 h`), static spatial/mapping-error model (`20%` [`44%`] for empirical `ΔV` up to `35–45%` [`78–100%`] for `2D 5°` and `6°` jitter on 2-way/3-way tests), and test criterion (`20–35%` [`44–78%`] on `r_OOS`). Extreme or non-stationary mapping errors (`≳10°` or rapid coronal connectivity jumps), intrinsic coronal evolution versus radial evolution or stream shear, and a moderate subordinate static component or weaker `~5–15°` spatial envelope (at `18–35 R_⊙`, `Δθ_0=5.67° [2.47–15.93°]` and `τ_0=3.48 h [2.13–5.26 h]`) remain open.

### Earlier submissions this builds on

None

### Result

For Parker Solar Probe encounters E01–E28 (63,903 10-min bins), with ballistic mapping to 2.5 solar radii and radially normalized `log10(z_parker+0.005)`, where `z_parker=(1−b̂·b̂_Parker)/2`, the 20-hr detrended 2D space-time autocorrelation (`R²=0.925 [0.857–0.922]` time-only, `0.537` space-only, `0.928` separable with `τ_0=2.01 h [1.56–2.62 h]` and `Δθ_0=15.6° [5.64–200°]`) overlaps static `3–10°` controls combining mapping error and `0.4 h` noise (`τ_0=1.24–2.12 h`, time-only `R²=0.822–0.886`). Without 20-hr rolling detrending (radial normalization and encounter mean only), near-corotation correlation (`|Δθ|<1.3°`) drops from `C_me=+0.213 [0.187–0.238]` at `1.25–3.1 h` to `C_lo=+0.048 [0.019–0.074]` at `6.7–14 h`, giving `R_lo/me=0.225 [0.087–0.353]` (unchanged at `r≥18 R_⊙`: `0.213 [0.079–0.347]`; equal-encounter median `0.204`; raw 1-min `C(12h)/C(2h)=0.066 [-0.101–0.246]`), same-longitude revisits `C_rev(14–28 h, |Δθ|<1.5°, n=49,294)=+0.007 [-0.071 to +0.062]`, and positive mid-separation `C_far(3.8–7.0°, 1.25–3.1 h)=+0.173 [+0.118 to +0.222]`. Against this joint 95% CI, 0/132 combined monotonic purely static `3–10°` controls (`2–3°` jitter, `50 km/s`, or empirical `V_R−V_bg24` with `std=37.2 km/s`, plus `40–50%` `0.4 h` noise), 0/56 alternative-kernel/stronger-error controls (Gaussian, 2D isotropic, `k^-0.9`, `6°` jitter, `100 km/s`, `τ_n=0.8 h`; `R_lo/me=0.46–0.80`, matching the analytic 1D Bochner bound `≥0.45`), 0/24 non-Gaussian/multiscale-jitter controls (`log-exp`, `relu2`, `2°@1h+3°@12h`), and 0/24 bandpass controls (`C_far=-0.048` to `-0.112`) pass. Independently, optimally tuned exact analytic `Static(3–10°)+OU Jitter+AR Noise` fits on the un-detrended 2D ACF achieve at most `R²=0.766` (`LOEO=0.1477`) at `σ_φ≤3°` and `0.791` (`0.1462`) at `σ_φ≤6°` vs `temporal_2comp` `R²=0.906` (`0.1420`) and `mixed_2comp` `0.909` (`0.1420`), and on `27,747` identical opposite-leg turnaround revisits (`16–32 h`, `|Δθ|<1.5°`), radially normalized `r² n_p` (`+0.601 [+0.467,+0.736]`), `V_R` (`+0.486 [+0.341,+0.620]`), and `T_p` (`+0.381 [+0.216,+0.559]`) remain strongly correlated near `Δφ=0°` while switchbacks decorrelate to `-0.011 [-0.115,+0.071]` across `Δφ∈[-6°,+6°]` (vs `+0.095–0.182` for matched `3–5°` static controls; data-space opposite-leg `r_OOS=-0.024 [-0.121,+0.056]` vs `+0.201–0.373`). In an 85-cell (`2,472`-realization) static-plus-temporal mixture sweep (`f_meso=0.45` non-short-lag `>1 h` signal + `30%` `0.4 h` AR + `25%` white noise) using a `<5%` realization pass-rate rejection rule (`≤1/40` at `N=40`, `≤1/24` at `N=24`), `20%` of total variance (`44%` of the non-short-lag signal) in the reference `5°+3°` jitter (`τ_tm=2.5 h`) model is not excluded (`20/40` pass 2-way `(R_lo/me, C_far)`, `13/40` pass 3-way adding `C_rev(14–28 h)`, `3/40` pass `r_OOS`), with `<5%` rejection occurring at `≥35%` total (`≥78%` non-short-lag, `1/40`) on 2-way, `≥30%` (`≥67%`, `1/40`) on 3-way, and `≥25%` (`≥56%`, `0/40`; `1/40` under a `+2°` leg shift) on `r_OOS`. These thresholds vary strongly with `τ_tm` (`1.5–3.5 h`; at `1.5 h`, even `f_stat=0%` passes `17/40` due to `C_far=+0.11<0.118`, while `r_OOS` is insensitive to `τ_tm`) and across 8 static spatial/error models (`τ_tm=2.5 h`: `≥20%` [`44%`] for `5°+emp ΔV` to `≥35–45%` [`78–100%`] for `2D 5°` and `5°+6°` jitter on 2-way/3-way, and `≥20–35%` [`44–78%`] on `r_OOS`; across `T_err=2–18 h` and noise splits `f_meso=0.40–0.50`, `67%` of non-short-lag signal is consistently rejected on 3-way and `r_OOS`). Additional 19-cell (`456`-realization) stress tests confirm `20%` (`44%`) remains unexcluded under non-Gaussian `log-exp` static (`10/24` 3-way) and two-scale `1.5+5 h` temporal backgrounds (`6/24` 3-way, `<5%` at `≥25%`), while oscillatory bandpass `λ=10°` mixtures evade `r_OOS` (`14/24` at `45%`) but are rejected at `≥25%` (`56%`, `0/24`) by `C_far`. Under parametric exponential+OU assumptions on all `133` un-detrended 2D ACF cells, an additive-mixture fit gives `α_s=A_s/(A_s+A_t)=5.3%` (`95%` CI `[0.0%,22.4%]`). Filtered discrete-patch medians (`dur=1.33 h, FWHM=1.17 h, cadence=5.17 h`) are matched by noisy/jittered static `5°` controls (`1.33, 1.00–1.17, 4.67–5.00 h`) and do not rule out a `5°` spatial scale.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Shi et al. (2022), ApJ, arXiv:2206.03807, https://arxiv.org/abs/2206.03807
- Badman et al. (2026), Space Sci. Rev., arXiv:2601.04165, https://arxiv.org/abs/2601.04165
- Mallet et al. (2026), Space Sci. Rev., arXiv:2607.02709, https://arxiv.org/abs/2607.02709
- Ahmed et al. (2026), arXiv:2611.39234, https://arxiv.org/abs/2611.39234
- Soni et al. (2024), arXiv:2402.13964, https://arxiv.org/abs/2402.13964
- Stumpo et al. (2025), ApJL 996, L1, doi:10.3847/2041-8213/ae2754, https://doi.org/10.3847/2041-8213/ae2754
