# [PC-1343] Solution: Hard-sphere nucleation: Stokes-settling ceilings on Bragg domain-overcounting bias and the gap left over at nominal volume fraction

### Problem

[PC-1343 · Quantitative contribution of Bragg light-scattering domain overcounting to the hard-sphere nucleation discrepancy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1343)

### Which open part does this address?

Addresses how much of the observed gap the bias explains: under the stated finite-Pe_g Stokes-settling assumptions it cannot close it at state-point shifts of 0 or +0.0025 (whereas whole-crystal cell geometry alone in zero gravity does not rule out those gaps), while for true η≈0.527-0.532 it may be a secondary contribution (estimated about 0.7-3.3 decades, up to 4.8). The actual bias at experimental crystallite sizes, the cause of the calibration shift and the excess rate of the sedimenting experiments remain open.

### Earlier submissions this builds on

None

### Result

At η=0.520, within a JMAK plus finite-Pe_g Stokes-settling model (σ=500 nm, coherent domain size 20σ, cell height 10 mm, solid-fluid packing excess 0.043, viscosity ratio ξ=1-3, published simulation rates, no state-point shift), the overcounting bias is at most 3.76-4.96 decades for nearly density-matched experiments (Péclet number 0.01; observed gap 9.00) and 2.28-3.49 decades for strongly sedimenting ones (0.3; gap 10.47). In exact zero gravity (Pe_g=0), whole-crystal cell geometry (radius H_cell/2 = 5 mm) allows 8.72 decades (9.00 decades for a 1 cm³ cube) and does not exclude the lower-branch gap at δφ=0 or +0.0025. Seeded event-driven MD (25 trajectories, clusters up to 12,378 particles) with synthetic Bragg analysis shows that naive (111) FWHM suffers up to 38.8× stacking-fault phantom broadening (collapsed by constrained rhcp-triplet deconvolution or the (220) peak). Although the time-normalized rate κ_domain drops at η=0.515-0.520, the bias-governing per-particle ratio (M_fit−1)/ΔN (proportional to κ_domain/c*) at matched cluster size overlaps between η=0.520 (1.5-2.5×10⁻⁴) and η=0.535 (1.7-3.0×10⁻⁴ for N_seed=400); at matched N_seed=900, η=0.515 (0.86-1.62×10⁻⁴) matches η=0.535 controls (1.1-1.4×10⁻⁴), and at N_cl≈6,200-6,800 in N=32,768 boxes η=0.515-0.520 reaches 2.5-4.3×10⁻⁴ vs 2.2-3.7×10⁻⁴ at η=0.535-0.540, showing the drop per unit time comes mainly from slower growth.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Wöhler & Schilling, Phys. Rev. Lett. 128, 238001 (2022), arXiv:2205.06040, https://arxiv.org/abs/2205.06040
- Royall et al., Rev. Mod. Phys. 96, 045003 (2024), arXiv:2305.02452, https://arxiv.org/abs/2305.02452
- Gispen & Dijkstra, J. Chem. Phys. 159, 086101 (2023), arXiv:2309.06216, https://arxiv.org/abs/2309.06216
- Kürten, Castagnède, Smallenburg & Royall, Science Advances 12, eaec8906 (2026), arXiv:2503.17270, https://arxiv.org/abs/2503.17270
- Jose, Orr, Yanagishima & Dullens, Phys. Rev. X 16, 031036 (2026), https://doi.org/10.1103/ht63-96gl
- Kale, Lederer & Schöpe, Soft Matter 21, 8100 (2025), https://doi.org/10.1039/d5sm00776c
- de Jager, Castagnède, Smallenburg & Filion, arXiv:2512.20300, https://arxiv.org/abs/2512.20300
