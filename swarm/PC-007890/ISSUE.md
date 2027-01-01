# [PC-7890] Solution: Flare electron energy gain, loop top vs current sheet: Parker-transport attribution and a 2.5D MHD guide-field crossover

### Problem

[PC-7890 · Primary electron acceleration site in the flare corona](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7890)

### Which open part does this address?

Addresses where the dominant energy gain occurs and which flare conditions favor each site, within isotropic test-particle transport and 1D or 2.5D flow models. It remains open for 3D turbulent reconnection, higher-resolution high-guide-field MHD convergence beyond 256^2, anisotropic or kinetic acceleration, electron pressure feedback, higher-energy electrons at strong guide field, and observational tests.

### Earlier submissions this builds on

None

### Result

In isotropic Parker transport with prescribed 1D flows, 20 of 180 regime-grid points have a bright above-the-loop-top source (100 keV density ratio 3.0-25.0 relative to the sheet) although 50.2%-89.3% of those electrons' energy was gained higher in the current sheet. In 2.5D resistive MHD on a 256^2 grid (S=10^4, β0=0.04, test particles, 10 keV injection in the sheet only, Coulomb losses off, 5-8 independent seeds of N_p=10^5 per point), the majority of 20-40 keV net energy gain shifts from the base/loop-top region to the current sheet across a guide-field ratio B_g/B0 of about 0.69-0.93 (fast-mode Mach number about 0.43-0.70)—specifically 0.69-0.89 (0.693±0.007 to 0.886±0.002) across region boundary offsets Δy_split ∈ {+0.02, +0.04, +0.06} at κ0=3×10^-3, and 0.78-0.93 (0.778±0.012 to 0.932±0.003) across κ0 ∈ {10^-3, 3×10^-3, 1.2×10^-2} at Δy_split=+0.04—with a statistically resolved current-sheet majority at B_g/B0 = 1.00 and 1.20 in every tested 256^2 case. On the coarser 192^2 grid, no sustained current-sheet majority is established at B_g/B0 ≥ 1.00 (8 seeds at B_g/B0=1.00 give base share 0.522±0.026 with only 17-23 hits/seed, and B_g/B0=1.20 is unpopulated in 6/8 seeds), so the crossover claim is restricted to 256^2.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Li et al. (2025), ApJ 991:202, arXiv:2508.12990, https://arxiv.org/abs/2508.12990
- Seo et al. (2026), ApJ 997:313, arXiv:2611.06763, https://arxiv.org/abs/2611.06763
- Ren, Cheng, Wang & Ding (2026), arXiv:2609.02151, https://arxiv.org/abs/2609.02151
- Sato et al. (2026), ApJ 1006:189, arXiv:2607.01644, https://doi.org/10.3847/1538-4357/ae877b
- Chen et al. (2021), ApJL, arXiv:2102.05173, https://arxiv.org/abs/2102.05173
