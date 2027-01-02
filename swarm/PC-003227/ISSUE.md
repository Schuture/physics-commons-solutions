# [PC-3227] Solution: Galactic cosmic-ray sources: multi-reservoir fit finds wind-termination-shock gas with unenriched dust underpredicts 58Fe/56Fe

### Problem

[PC-3227 · Origin of metal and isotope enhancements in Galactic cosmic-ray sources](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3227)

### Which open part does this address?

Addresses which mix of hot superbubble gas, warm ISM, massive-star WTS winds and dust reproduces the source abundances, including isotope and transport uncertainties. It does not account for ACE-CRIS 58Fe/56Fe: whether the true value is near ACE-CRIS or the lower Ulysses-HET value (1.144 ± 0.38), or needs an extra neutron-rich Fe-rich dust source, stays open.

### Earlier submissions this builds on

None

### Result

For wind-termination-shock (WTS) gas fixed to the source 22Ne/20Ne on any feasible neon mixture (0 <= x_w < 1) with positive unenriched ISM dust contribution (ε = 20.2, f_d(Fe) = 0.97) and Limongi & Chieffi (2018) yields, source 58Fe/56Fe satisfies exact signed algebraic bounds valid for both signs of net gas-phase iron shift and equality (strict upper bound when net iron enhancement is positive), giving at most 1.063 times solar (algebraic upper bound 1.078) across the LC18 rotation and WC-phase cases tested, against an ACE-CRIS inversion of 1.831 ± 0.235. A prior-free joint fit of 27 elemental abundances and 9 isotopic ratios (N_obs = 36) under an exact marginal Gaussian likelihood—accounting consistently for linear depletion errors and the elemental systematic floor in both variance and log-determinant, minimizing the full objective over gas normalization ε_gas in profile scans, and sampling ε_gas jointly in MCMC (9-parameter model M6, poor absolute fit χ²_fit/dof = 67.80/27 = 2.51, p = 2.3 × 10⁻⁵, −2 ln L = 84.08, driven by ACE-CRIS 58Fe/56Fe, 57Fe/56Fe, Ulysses 26Mg/24Mg, Na, and unmodeled Z > 30 weak s-process elements)—gives superbubble share of the non-wind gas 0.911 (+0.060/−0.088; 95% interval 0.709–0.996; 0.820 [0.277–0.990] power-tempered; 0.727 [0.138–0.976] with free σ_sys; 0.859 [0.511–0.992] on the well-fit subset), WTS gas fraction 7.84 (+1.23/−0.97)% (95% interval 6.05–10.62%), and predicted 58Fe/56Fe = 1.089 (95% interval 0.947–1.245; 0.861–1.354 under power-likelihood tempering by s² = 2.51; 0.940–1.291 with a free elemental systematic floor σ_sys; 0.891–1.206 on the well-fit subset) times solar. For a cluster cavity with R_s = 24.3 pc, R_b = 139 pc and Kraichnan D0 = 3e26 cm^2/s, the prior-free profile likelihood bounds the cavity density to n_cav ≤ 1.44 cm^-3 (nominal 95% one-sided CL, Δ(−2 ln L) = 2.71; ≤ 2.23 cm^-3 at 95% two-sided CL, Δ(−2 ln L) = 3.84) in the full M6+n_cav fit, relaxing to ≤ 3.23 cm^-3 (95% one-sided; ≤ 5.20 cm^-3 two-sided) with a consistent free elemental systematic floor (σ_sys = 16.6%, χ²_el = 26.2 on 27 elements, total χ²_fit/dof = 49.55/26 = 1.91) and ≤ 5.17 cm^-3 (95% one-sided F-test; ≤ 8.21 cm^-3 two-sided) under uniform overdispersion scaling (and ≤ 0.72 cm^-3 nominal / ≤ 2.23 cm^-3 F-test at 95% one-sided CL in the restricted unsputtered M4+n_cav fit).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Tatischeff, V., Raymond, J. C., Duprat, J., Gabici, S., & Recchia, S., MNRAS 508, 1321 (2021), arXiv:2106.15581, https://arxiv.org/abs/2106.15581
- Blasi, P., & Morlino, G., MNRAS 527, 8118 (2024), arXiv:2307.11663, https://arxiv.org/abs/2307.11663
- Limongi, M., & Chieffi, A., ApJS 237, 13 (2018), arXiv:1805.09640, https://arxiv.org/abs/1805.09640
- Prantzos, N., et al., MNRAS 476, 3432 (2018), arXiv:1802.02824, https://arxiv.org/abs/1802.02824
- Peron, G., et al., Nature Astronomy (2024), arXiv:2407.07509, https://arxiv.org/abs/2407.07509
- Binns, W. R., et al., ApJ 634, 351 (2005), arXiv:astro-ph/0508398, https://arxiv.org/abs/astro-ph/0508398
- Binns, W. R., et al., SSRv 130, 439 (2007/2008), arXiv:0707.4645, https://arxiv.org/abs/0707.4645
- Binns, W. R., et al., Science 352, 677 (2016)
- Boschini, M. J., et al., ApJS 250, 27 (2020), arXiv:2006.01337, https://arxiv.org/abs/2006.01337
