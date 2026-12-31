# [PC-15784] Solution: Density-dependent subhalo selection function and collective-perturber tests for gravitational imaging on synthetic strong lenses

### Problem

[PC-15784 · Selection function and collective-perturber modelling for gravitational-imaging subhalo detections](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15784)

### Which open part does this address?

Addresses the construction and testing of a density-dependent selection function, including non-detections and collective effects, for CDM, WDM and simplified SIDM perturbers on synthetic data, extending Kollmann et al. (2025/2026, arXiv:2510.17956) to continuous deflection-based (M_2D, Gamma_2D) profiles marginalized simultaneously over a regularized pixelized source and macro multipoles, noisy nonlinear refit validation, and collective population inference. Calibration on real lens samples, full multi-plane line-of-sight ray-tracing over populations, marginalization over source regularization and coupling to gravothermal SIDM profile distributions remain open.

### Earlier submissions this builds on

None

### Result

On synthetic lenses (z_l=0.5, z_s=1.5; HST-like 0.09" PSF, SNR 15) at Δχ²=25, sensitivity depends strongly on both inner slope Γ_2D and position along the arc: at the single brightest HST arc pixel (-0.90", -0.26"), the minimum detectable total truncated mass falls from 8.52e9 M_sun (cored, Γ_2D=-0.15) to 2.61e9 (NFW, -0.60), 4.51e8 (core-collapsed, -1.45), and 1.90e8 (-1.75), while the minimum projected mass within 0.6 kpc stays at 0.95-1.49e8 M_sun (effective pivot radius R*=0.59 kpc). Across 20 brightness-ordered HST arc sites (of 258), however, M_2D,low(<0.6 kpc) medians rise monotonically by 2.83x from 0.86e8 (-0.15) to 1.68e8 (-0.60), 2.36e8 (-1.45), and 2.44e8 M_sun (-1.75) (matching all 258 sites NL 0.86-2.41e8, LIN 1.08-2.40e8, and the 400-site sensitivity map 1.08-2.52e8 M_sun), while median M_tot,low still drops strongly from 7.70e9 to 2.97e9, 8.14e8 (3.65x below NFW, 9.46x below cored), and 4.38e8 M_sun. Consequently, no single lens-wide pivot radius exists: site-by-site R*(x_p) spans 0.43-2.43 kpc NL (median 1.13 kpc; LIN 0.35-1.83, median 0.93 kpc; r=-0.748 vs log I_local) and shifts outward on the arc-median curve to 1.08-1.16 kpc NL (0.95 kpc LIN) on HST and from 0.45 to 0.89 kpc NL on JWST. Across 20 arc sites in the linear regime, steep cusps retain much more signal under m=1,3,4 multipoles than cored/NFW halos (median 0.659-0.761 vs 0.363-0.402 with a pixelized source; 0.568-0.674 vs 0.133-0.309 with a fixed source + radial slope, consistent with Kollmann et al., arXiv:2510.17956). In a 258-site matched-filter model of collective perturbers (1.00% FPR calibrated on 100,000 null draws, exact per-(class, mass-bin, site) single-halo baseline on an independent evaluation bank, single-plane line-of-sight approximation), high-abundance f_LOS=3 CDM detections exceed the correlated single-halo expectation by 20.8%±5.8% (23.3%±3.6% at N=6,000; LUT-free paired McNemar z=+5.61 / +9.47), while low-density subhalo-only CDM (+13.2%±10.1%) and WDM_1e10 (+5.6%±8.2%) are consistent with zero and WDM_inf (+36.4%±93.4%) is undetermined. In 100-lens tests an NFW-only selection function gives f_sub/f_true from 0.407 to 1.208 across CDM and SIDM mock populations.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Despali et al. (2022), MNRAS, arXiv:2111.08718, https://arxiv.org/abs/2111.08718
- O'Riordan, Despali, Vegetti, Lovell & Moliné (2023), MNRAS 521, 2342, arXiv:2211.15679, https://arxiv.org/abs/2211.15679
- Gannon et al. (2025), PRD, arXiv:2501.17362, https://arxiv.org/abs/2501.17362
- O'Riordan (2025/2026 v2), MNRAS, arXiv:2509.02660, https://arxiv.org/abs/2509.02660
- Kollmann, Nightingale, Lisanti, Robertson & Slone (2025/2026 v2), MNRAS, arXiv:2510.17956, https://arxiv.org/abs/2510.17956
- Adam (2026), ApJ subm., arXiv:2608.18224, https://arxiv.org/abs/2608.18224
- Tekverk, Adams, Birrer, Essig & Gilman (2026 v2), arXiv:2610.31881, https://arxiv.org/abs/2610.31881
