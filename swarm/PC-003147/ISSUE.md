# [PC-3147] Solution: Two-channel flux fits for JET #75225 high-beta KBM data, and zonal and shear tests in a reduced fluid microtearing model

### Problem

[PC-3147 · Nonlinear saturation mechanisms and quasilinear saturation rules for kinetic ballooning and micro-tearing turbulence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3147)

### Which open part does this address?

It gives partial, reduced-model evidence on which zonal processes limit microtearing fluxes (qualitatively reproducing prior gyrokinetic zonal-Te flattening results in a 2D fluid model) and on the limited out-of-sample performance of small-sample two-channel flutter fits relative to parsimonious baselines. Validation against independent nonlinear gyrokinetic benchmarks (especially pedestal and spherical-tokamak microtearing), saturation in stationary KBM turbulence, and kinetic, trapped-particle, delta B_parallel, 3D toroidal, and rho*-dependent rational-surface-density effects remain open.

### Earlier submissions this builds on

None

### Result

On 13 nonlinear GKW points for JET #75225 extracted from Najlaoui et al. (2025), a three-parameter shear-dependent flutter closure driven by TGLF's electrostatic flux (`M4`) lowers multi-start leave-one-out RMS error against total electron heat flux from 64.74% (baseline TGLF SAT2) to 27.57% (flutter channel: 100.39% to 39.31%). However, Case 12 alone accounts for 48.35% of sum(Q_e^2) (58.26% of sum(Q_e(A_||)^2)), and on the 12 points without Case 12 `M4` has leave-one-out errors of 44.93% total and 73.88% flutter against the TGLF baseline of 55.72% and 100.23% (47.67% / 79.26% without the alpha <= 5 bound hit on one fold), offering only a modest improvement that barely beats the one-parameter linear closure `M1` (47.85% total, 70.59% flutter). The two-parameter power-law fit driven by nonlinear GKW electrostatic flux, `c0[Qe(phi)]^2.19` (not a standalone quasilinear prediction), fits in-sample (14.01% total, 25.04% flutter) but fails leave-one-out validation on the 13 points with 86.25% total and 154.14% flutter error—worse than baseline TGLF—because omitting Case 12 shifts the optimum to `c0 = 0.00210, alpha = 4.22` and overpredicts Case 12 by +121.7%; among non-standalone GKW-phi fits, the linear shear-dependent closure `M2-hybrid` is much more stable (22.56% total, 40.32% flutter on N=13; 28.40% / 56.46% on N=12). In a 2D sheared-slab five-field fluid model of microtearing turbulence, removing zonal electron temperature raises the flutter electron heat flux from 3.78±0.64 to 7.01±1.12 (+85%, 1.85x, +2.50 sigma) in the baseline run, 1.53x pooled over two extended t=70..140 seeds (3.32±0.78 to 5.09±0.64, +1.75 sigma), 1.41x at 96x48 t=50..100 (4.46±1.23 to 6.30±0.83), and 1.39x at 128x64 t=50..100 (4.83±0.57 to 6.72±0.46, +2.61 sigma), while removing zonal flow or zonal magnetic field gives smaller, statistically insignificant changes (+15% to +23%, <=0.82 sigma over t=70..140). This ordering qualitatively reproduces in a reduced fluid model the gyrokinetic result of Ajay, McMillan and Pueschel (2023, arXiv:2207.09211, Section 5; 3.56x surge from 7.9 to 28.1, with <=12% change from zonal phi or A_||), though radial-profile diagnostics up to 128x64 show broad, fluctuating corrugations (bx_rms ~ 1.17 > s0 = 0.5) rather than static rational-surface-pinned flattening. On 18 DNS runs, a three-parameter KBM-gated flutter closure (`QL4`) gives 33.00% leave-one-out error against 114.48% for a single-dominant-mode rule (`QL1`, worse than predicting zero flux at 100.00%), but a one-parameter regime-switched constant (training mean for gamma_KBM/gamma_MTM < 1.2, else zero; identical for < 1.0) already gives 42.49% on the same 18 runs (+9.50 percentage-point gain). That margin depends strongly on the unsaturated `C_MTM_nu1.5` point (t=35..70, Q_e^em = 0.54): replacing it by the t=70..140 value (2.56, which includes an initial overshoot) narrows the comparison to 34.61% (`QL4`) vs 35.27% (constant; +0.66 pp, and 31.41% vs 28.71% without `C_MTM_hb0.5`), while rerunning `C_MTM_nu1.5` across two 64x32 seeds to t=280 (and checking 96x48 to t=240) reaches an energy-balanced, grid-converged stationary plateau (64x32 seed 1 t=140..280: 1.72±0.32, pb=-3.7%; seed 2: 1.93±0.24, pb=+2.4%; pooled 1.83±0.20; 96x48 t=140..240: 1.73±0.22, pb=+7.9%) giving 32.95% / 33.08% (`QL4`; 96x48: 32.96%) vs 37.89% / 37.53% (constant; 96x48: 37.85%; +4.5–4.9 pp; step-gated 2-parameter power law / MTM-only `QL5`: 29.11–29.12% Q_e^em, with `QL5` Q_e^es LOO-CV 77.83% original / 78.37% 2-seed saturated). Extending all 12 active MTM runs to energy-balanced late-time stationary windows (|pb| <= 9.1%: t=80..180; `C_MTM_hb0.5` t=100..220; `A_MTM_full`/`C_MTM_nu12.0`/`C_MTM_nu1.5` t=140..280) sharpens rank correlation with the MTM metric (Spearman rho = 0.790, p = 0.002) and lowers errors to 26.30% (`QL4`) vs 32.65% (constant; +6.36 pp; `QL5` 24.13% Q_e^em, 51.88% Q_e^es), yet paired bootstrap 95% CIs on the constant-minus-`QL4` LOO difference span zero across all treatments (permutation p >= 0.158). Thus most of the DNS flutter error reduction comes from binary MTM-vs-KBM regime switching rather than continuous mixing-length scaling.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Najlaoui, Camenen, Bourdelle, Loarte (2025), Verifying turbulence model reduction in high β tokamak plasmas, PPCF 67, 045016, doi:10.1088/1361-6587/adbc1d, https://hal.science/hal-05226098v1
- Ajay C. J., McMillan, Pueschel (2023), On the impact of temperature gradient flattening and system size on heat transport in microtearing turbulence, Nucl. Fusion 63, 066024, doi:10.1088/1741-4326/acca94, https://arxiv.org/abs/2207.09211
- Giacomin et al. (2025), A quasi-linear model of electromagnetic turbulent transport and its application to flux-driven transport predictions for STEP, JPP 91, E16, arXiv:2404.17453v2, https://arxiv.org/abs/2404.17453
- Zhang, Adkins, Barnes, Dudkovskaia, Hardman, Ivanov, Kennedy, Schekochihin (2026), Zonal-flow generation and saturation of electromagnetic ion-scale turbulence in tokamaks, arXiv:2607.11789v2, https://arxiv.org/abs/2607.11789
- Sar, De Pascuale, Dudding, Staebler (2026), A machine learning framework for developing quasilinear saturation rules for tokamak turbulent transport, arXiv:2604.00462v2, https://arxiv.org/abs/2604.00462
- Sun, Ivanov, Ball, Brunner, Patel (2026), Destabilization of temperature-gradient-driven plasma turbulence by equilibrium E×B flow shear, arXiv:2607.11784v2, https://arxiv.org/abs/2607.11784
