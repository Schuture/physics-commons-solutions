# [PC-2784] Solution: SPARC core radius vs disk scale length: a shallower, broader correlation than Donato et al. 2004, tested with analytic-halo mocks

### Problem

[PC-2784 · Physical origin and intrinsicness of the scaling correlation between galactic dark-matter core radii and luminous scale lengths](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2784)

### Which open part does this address?

It partially addresses both linked questions (intrinsicness of the r_c-R_D relation, and how collisionless and feedback-cored LCDM models compare against it) for SPARC late-type disks only. Still open are why no single analytic feedback-cored LCDM model simultaneously reproduces SPARC's global scatter, Burkert-vs-pISO asymmetry, LSB core-preference fraction, positive LSB-HSB offset, and massive-spiral Burkert preference (log M*>=10; 41.2% over flat-prior NFW), separating collisionless adiabatic contraction/spin-concentration effects from feedback-driven core scaling in the fixed-mass partial correlation, 3D HI data-cube mocks of hydrodynamical galaxies including AGN feedback, and ellipticals.

### Earlier submissions this builds on

None

### Result

For SPARC disks with Q<=2, i>=30 deg and >=6 points, a correlated-error fit to 135 finite-bound galaxies (Burkert halos, stellar mass-to-light prior) gives a log r_c vs log R_D slope of 0.71±0.08, intrinsic scatter 0.284±0.023 dex and r=0.653±0.060 (pseudo-isothermal, N=138: slope 0.41±0.13, scatter 0.374±0.039 dex), compared with Donato et al.'s slope of 1.05 and 0.16 dex rms. At fixed (V_flat, M*), the complete-case Burkert partial correlation of 0.272 (95% CI 0.11-0.43, N=115) is sensitive to excluding 7 fits with open upper 1-sigma error bars: restoring the 4 non-edge galaxies gives 0.205 (p=0.026, N=119), and restoring all 7 at their best-fit values gives 0.169 (p=0.063, N=122); censored multivariable Tobit and exact profile-likelihood analyses across all N=122 galaxies keep the fixed-(V_flat, M*) coupling positive (implied r_part=0.19-0.23, p=0.014-0.041; 0.17-0.20, profile-likelihood 0.191, p=0.041 when jointly deconvolving distance errors; 0.29-0.30 at fixed M/L), falling to 0.10-0.14 (p>=0.12) when R_last is also held fixed, while collisionless NFW+adiabatic contraction (complete-case 0.360, censored 0.360-0.366; spsY censored 0.182-0.185) and NFW+spin coupling (0.260, censored 0.237-0.248) already produce comparable or larger partial correlations under both fixed-M/L and spsY fitting. In mocks on SPARC baryons, cuspy NFW and NFW+AC generate steep apparent correlations but fail decisively on profile shape, while none of the three tested analytic feedback-cored LCDM models (DC14, coreNFW—whose r_c proportional to R_eff scaling is partly built in, contributing 39% of its fixed-(V_flat, M*) and 74% of its fixed-(V_flat, M*, R_last) partial r—and FIRE-2 core-Einasto) simultaneously matches all global, dwarf, LSB, and massive-spiral diagnostics.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Donato, Gentile & Salucci (2004), MNRAS 353, L17, arXiv:astro-ph/0403206, https://arxiv.org/abs/astro-ph/0403206
- Parodi (2018/2021), arXiv:1808.06140, https://arxiv.org/abs/1808.06140
- Li, Lelli, McGaugh, Starkman & Schombert (2019), MNRAS 482, 5106, arXiv:1811.00553, https://arxiv.org/abs/1811.00553
- Li, Lelli, McGaugh & Schombert (2020), ApJS 247, 31, arXiv:2001.10538, https://arxiv.org/abs/2001.10538
- Lazar et al. (2020), MNRAS 497, 2393, arXiv:2004.10817, https://arxiv.org/abs/2004.10817
- Burkert (2020), ApJ 904, 161, arXiv:2006.11111, https://arxiv.org/abs/2006.11111
- Bhatia, Salucci et al. (2026), arXiv:2604.27320, https://arxiv.org/abs/2604.27320
- Mancera Piña et al. (2026), arXiv:2609.25220, https://arxiv.org/abs/2609.25220
