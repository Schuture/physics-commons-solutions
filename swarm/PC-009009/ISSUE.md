# [PC-9009] Solution: Numerical merger rates R(z) for clustered primordial black holes with early and late binary channels and halo processing

### Problem

[PC-9009 · Redshift-dependent merger rate of clustered primordial black holes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9009)

### Which open part does this address?

Addresses R(z) in the controlled uncrowded regime — both unclustered Poisson PBHs (xi_c = 0) and weak power-law clustering (xi_c = 10^-6, 10^-5, alpha = 1.5, where xi(y_dec) = 0.025-0.27 <= 1 and Gamma(y_dec) < 1 for f_PBH <= 0.1) — combining early two- and three-body channels with self-contained Newtonian three-body kernels, time-step-converged halo/cluster Monte Carlo processing, and late dynamical capture, plus the early two-body R_E2(z) and late capture channels at stronger clustering. It remains open for crowded and strongly clustered early multi-body regimes (f_crowd = 1 or xi(y_dec) >> 1, including xi_c >= 0.01 at f_PBH >= 10^-3 and xi_c <= 10^-5 at f_PBH = 1) needing specified three-point correlations and N-body cluster dynamics, and for halo processing of unequal-mass binaries.

### Earlier submissions this builds on

None

### Result

Numerically, for 30 M_sun monochromatic PBHs with Planck 2018 cosmology in the controlled uncrowded regime (f_crowd = 0, xi(y_dec) <= 1): at xi_c = 0, the unified modelled R(z = 0, 2, 10) is 3.88, 21.9, 80.4 Gpc^-3 yr^-1 at f_PBH = 10^-3 (static-S_L z=0: 3.41), 23.6, 1.14×10^3, 4.50×10^3 at f_PBH = 10^-2 (14.5 static-S_L), and 196, 667, 4.38×10^3 at f_PBH = 0.1 (187 static-S_L, where calibrated early three-body mergers R_E3(0) = 179 overtake R_E2,unif(0) = 16.4, or 7.76 static-S_L); at strictly perturbative weak clustering xi_c = 10^-6 (xi(y_dec) = 0.025-0.027, <8% Kirkwood sensitivity), R(z = 0, 2, 10) is 4.13, 23.3, 86.1 (f = 10^-3), 25.8, 1.23×10^3, 4.88×10^3 (10^-2), and 243, 830, 5.50×10^3 (0.1; Kirkwood 260, 886, 5.78×10^3); at upper-edge weak clustering xi_c = 10^-5 (alpha = 1.5, xi(y_dec) = 0.25-0.27, Gamma(y_dec) <= 0.977), full multi-channel R(z = 0, 2, 10) is 6.32, 36.3, 137 at f_PBH = 10^-3 (5.55 static-S_L), 44.7, 2.01×10^3, 8.18×10^3 at f_PBH = 10^-2 (27.6 static-S_L; 28.9 Kirkwood), and 785, 2.70×10^3, 1.71×10^4 at f_PBH = 0.1 (1.78×10^3, 6.14×10^3, 3.55×10^4 under Kirkwood R_E3; static-S_L 732 factorized to 1.72×10^3 Kirkwood, with R_E2,stat(0) = 46.8, R_E3(0) = 686-1,678, and R_L2+R_L3(0) = 3.90×10^-2). On a fine f_PBH grid (120 points + Brent root-finding), static-S_L,2604 R_total(0) at xi_c = 0 peaks at 120.1 near N_cc = 2 (f = 7.31×10^-3) and dips to a trough minimum of 5.23 at f = 1.75×10^-2, crossing the GWTC-3 band (17.9-44 Gpc^-3 yr^-1) on three disjoint intervals: f_PBH in [2.43×10^-3, 4.02×10^-3], [8.11×10^-3, 9.52×10^-3], and [3.94×10^-2, 5.67×10^-2] (whereas smooth Hutsi+21 S_L gives a single monotonic crossing [2.43×10^-3, 4.64×10^-3]); at xi_c = 10^-5, static-S_L,2604 crosses on [1.85×10^-3, 3.03×10^-3], [8.76×10^-3, 1.24×10^-2], and [1.90×10^-2, 3.20×10^-2] (factorized; trough minimum 16.0), or [1.85×10^-3, 3.02×10^-3] and [8.80×10^-3, 2.48×10^-2] under Kirkwood R_E3 (trough minimum 19.6). For stronger clustering xi_c = 0.01, f_PBH = 10^-3, the early two-body channel gives R_E2(z = 0, 2, 10) = 46.0, 183, 1.18×10^3 Gpc^-3 yr^-1, while total rates and LVK comparisons are not claimed for xi_c >= 0.01 (or f_PBH = 1 at xi_c = 0, 10^-5) because Gamma(y_dec) > 1 (f_crowd = 1) and three-point correlation sensitivity already exceeds 3,144× at xi_c = 0.01, f_PBH = 10^-3. In the top-hat cluster benchmark (10 M_sun, f_PBH = 0.01, overdensity delta = 1, velocity dispersion 10 km/s), replacing a sharp angular-momentum cut with a time-step-converged continuous-time adaptive Monte Carlo (N = 800,000 binaries, self-contained LogH+BS Suite-2 scattering kernels) changes the present-day rate from 4.71×10^-3 to 46.8 ± 5.5 Gpc^-3 yr^-1 (44.6 ± 4.5 on step refinement), the 5-200 Myr time slope from -3.02 to -0.89 (-0.87 refined), the post-ejection merger fraction to 0.0096 (0.0094 refined), and the 5-50 Hz SGWB slope from -2.22 to +0.46.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Kasai, Kawasaki, Murai & Neda (2026), arXiv:2604.19316, https://arxiv.org/abs/2604.19316
- Stasenko (2025), arXiv:2506.11290, https://arxiv.org/abs/2506.11290
- Aljaf & Cholis (2026), arXiv:2512.12227, https://arxiv.org/abs/2512.12227
- Raidal, Vaskonen & Veermäe (2024), arXiv:2404.08416, https://arxiv.org/abs/2404.08416
- Andrés-Carcasona et al. (2026), arXiv:2605.15749, https://arxiv.org/abs/2605.15749
- Abbott et al. (2021), arXiv:2101.12130, https://arxiv.org/abs/2101.12130
- Mikkola & Tanikawa (1999), MNRAS 310, 745 (Logarithmic Hamiltonian regularization)
- Heggie & Rasio (1996), MNRAS 282, 1064 (secular tidal eccentricity perturbations)
- Ogata (2005), Publ. RIMS 41, 949 (double-exponential Hankel quadrature)
