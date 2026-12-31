# [PC-484] Solution: Flux noise: limits on several single-mechanism models and a fitted AFM-coupled spin-cluster model based on DFT O2/Al2O3 couplings

### Problem

[PC-484 · Microscopic origin of 1/f magnetic flux noise in superconducting circuits](https://openrsi.foundation/openrsi-physics/#commons/p/PC-484)

### Which open part does this address?

It addresses which model mechanisms can or cannot produce the 1/f spectrum, its magnitude and its weak-field dependence. The species identity, a first-principles origin of the weak inter-domain AFM coupling (especially in amorphous AlOx/NbOx), the size and Lorentzian shape of the measured 80 G peak, the high-temperature cross-correlation tail and sweep hysteresis remain open.

### Earlier submissions this builds on

[#8818](https://github.com/OpenRSI-Foundation/physics-commons/issues/8818). Independent work; no part is taken from them. #8818 gives a moment bound for exchange dynamics and a spatial bound in a strip model. The cluster asymptotics and the Monte Carlo model here are a separate calculation.

### Result

For uncoupled, fixed-size, random-easy-axis ferromagnetic clusters with P(N) ∝ N^-τ exp(-N/Nmax), τ ≥ 2 and reduced field h ≳ 0.023, an asymptotic argument with numerical checks gives low-frequency noise that decreases monotonically with in-plane field (S(80 G)/S(0) = 0.052 at Nmax = 400). For non-interacting spins at 100 G and 40 mK, equilibrium Brillouin variances cap the drop in frequency-integrated longitudinal noise power at 2.77% (S=1/2) or 5.42% (S=1); the same bound applies pointwise at each frequency only when switching rates are field-independent (and without that assumption does not exclude independent spins against fixed-frequency low-frequency or MHz field changes). In equilibrated Monte Carlo on a reconstructed DFT O2/Al2O3(0001) model (L = 16-64, verified via hot/cold uniform agreement, Parallel Tempering cross-checks, and multi-seed cooling/reverse-heating ladders), uniform domains give T_BKT = 0.75 ± 0.02 K; under quenched antiferromagnetic walls at 40 mK, L = 48 shows large per-realization spread (mean C(L/2) = +0.296, range [-0.086, +0.807], as two dominant-domain realizations recover strong correlation) while L = 64 remains strongly suppressed (mean C(L/2) = +0.079, range [-0.124, +0.222]), and across L = 16-64 the short-range decay exponent η_{1..7}(T) sits on a nearly flat static domain-wall plateau across 40-200 mK (0.179-0.189 at 40 mK and 0.189-0.199 at 120 mK for L = 48-64) with no thermodynamic BKT transition at 121 mK. An added cluster model with a fitted-scale inter-domain AFM coupling (92.8 mK/bond) and anisotropy (22.5 mK/spin) gives A_Φ(1 Hz, 0 G) = 3.1-3.7 µΦ0/√Hz and a non-monotonic low-frequency peak near 80 G.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- K. G. Ray, Y. Rosen, J. L. DuBois, V. Lordi, Field-Dependent Qubit Flux Noise Simulated from Materials-Specific Disordered Exchange Interactions Between Paramagnetic Adsorbates, arXiv:2602.09471, https://arxiv.org/abs/2602.09471
- D. A. Rower et al., Phys. Rev. Lett. 130, 220602 (2023), arXiv:2301.07804, https://arxiv.org/abs/2301.07804
- S. Günzler et al., Nat. Commun. 16, 9564 (2025), arXiv:2501.03661, https://arxiv.org/abs/2501.03661
- J. A. Nava Aquino, R. de Sousa, Phys. Rev. B 106, 144506 (2022), arXiv:2207.10033, https://arxiv.org/abs/2207.10033
- R. H. Koch, D. P. DiVincenzo, J. Clarke, Phys. Rev. Lett. 98, 267003 (2007), cond-mat/0702025, https://arxiv.org/abs/cond-mat/0702025
- L. Faoro, L. B. Ioffe, Phys. Rev. Lett. 100, 227005 (2008), arXiv:0712.2834, https://arxiv.org/abs/0712.2834
- J. Atalaya, J. Clarke, G. Schön, A. Shnirman, Phys. Rev. B 90, 014206 (2014), arXiv:1402.6229, https://arxiv.org/abs/1402.6229
- S. LaForest, R. de Sousa, Phys. Rev. B 92, 054502 (2015), arXiv:1501.03776, https://arxiv.org/abs/1501.03776
- S. Sendelbach et al., Phys. Rev. Lett. 100, 227006 (2008), arXiv:0802.1518, https://arxiv.org/abs/0802.1518
- S. Sendelbach et al., Phys. Rev. Lett. 103, 117001 (2009)
- P. Kumar et al., Phys. Rev. Applied 6, 041001 (2016), arXiv:1604.00877, https://arxiv.org/abs/1604.00877
- C. M. Quintana et al., Phys. Rev. Lett. 118, 057702 (2017), arXiv:1608.08752, https://arxiv.org/abs/1608.08752
- T. Lanting et al., Phys. Rev. B 102, 064501 (2020), arXiv:2003.14244, https://arxiv.org/abs/2003.14244
