# [PC-3731] Solution: Proton drip in neutron-star inner-crust pasta for seven Skyrme functionals: ETF geometries with Floquet-Bloch proton spectra

### Problem

[PC-3731 · Existence of proton drip in the inner crust of neutron stars](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3731)

### Which open part does this address?

Addresses whether a finite proton-drip interval exists, where it lies, and how it depends on pasta geometry, drip criterion, and the choice among seven Skyrme interactions, using 2nd-order ETF geometries (`cosws`, `strd`, `SoftD`) and Floquet-Bloch proton spectra (self-consistent with spin-orbit in 1D slabs, self-consistent without spin-orbit and with ETF spin-orbit mean-field rearrangement in 2D hexagonal tubes and rods, and frozen ETF potentials in rods, spheres, and bubbles). Still open are full 2D/3D self-consistent HFB+Bloch calculations with explicit single-particle spin-orbit and state-dependent pairing, 4th-order ETF combined with proton shell corrections near drip, and other interaction classes (chiral EFT, Gogny, covariant RMF).

### Earlier submissions this builds on

None

### Result

Numerically, for cold beta-equilibrated matter across seven Skyrme functionals with 2nd-order ETF geometries and Floquet-Bloch proton spectra, narrow above-barrier proton-drip intervals survive across both cosws and SoftD profiles (with no competing sub-barrier pasta phase) in the three non-slab / stiffer-L functionals: SkMs (rod ~0.067-0.074 cosws, 0.070-0.074 SoftD, confirmed in 2D SC-HF ETF-SO rods at de_u = -4.85 to -0.64 keV/nucleon; sphere fallback drips even more strongly), NRAPR (sphere/rod ~0.064-0.070 cosws, 0.066-0.070 SoftD, confirmed in 2D SC-HF ETF-SO rods at -7.06 to -1.34 keV/nucleon), and SV-sym34 (sphere ~0.062-0.064 cosws, 0.063-0.065 SoftD, 0.062-0.065 StrD), with n_p^above ~ 1e-5 to 7.9e-4 fm^-3. For all four low-L pasta-forming functionals—RATP, BSk26, SLy4, and BSk24—whether a narrow above-barrier proton-drip window survives near the crust-core boundary is undetermined at the present accuracy. In BSk24, BSk26, and SLy4, inverted tube/bubble phases suppress above-barrier cavity protons in the cosws ETF+Bloch baseline (leaving only a SLy4 0.078 SO=True slab sliver 1e-5 fm^-3) and stay sub-barrier in 2D SC-HF tubes with ETF spin-orbit mean-field rearrangement for BSk24 (0.079-0.081) and BSk26 (0.083-0.085), yet beat dripping slabs by only 0.02-0.48 keV/nucleon (cosws ETF), 0.08-0.51 keV/nucleon (SO=False SC-HF), 0.03-0.28 keV/nucleon (ETF-SO 2D SC-HF vs SO=True slab, with BSk26 0.083 and SLy4 0.080 reversing to dripping slabs), or 0.18-0.70 keV/nucleon (SoftD ETF), while SoftD or 2D SC-HF moves BSk26 and SLy4 cavity potentials near or above zero. Applying the same cross-checks to RATP likewise leaves its apparent cosws window (0.083-0.086 fm^-3) undetermined: cosws slab beats sub-barrier tube by only 1.03, 0.31, and 0.02 keV/nucleon at 0.083-0.085 (with 0.083 frozen-ETF slab sub-barrier at -0.215 MeV) and 0.086 tube beats sub-barrier bubble (-0.170/-0.202 MeV) by 0.16 keV/nucleon; SoftD makes 0.083 sub-barrier in both slab and tube, flips 0.084-0.085 to weakly dripping tube beating sub-barrier bubble by 0.13-0.15 keV/nucleon, and flips 0.086 to strictly sub-barrier bubble (-0.124 MeV at N_k=5) beating sub-barrier tube by 0.14 keV/nucleon; and SC-HF shrinks slab-vs-tube margins to 0.01-0.06 keV/nucleon (SO=False, 0.083-0.084) and 0.02-0.74 keV/nucleon (ETF-SO vs SO=True slab after cell-size relaxation and 2.0/36/5 cutoff refinement at 0.084-0.085)—all below 1-3 keV/nucleon uncertainties from profile shape, 4th-order ETF, explicit 2D/3D spin-orbit, non-SC 3D bubbles, and omitted proton shell corrections (direct slab Strutinsky e_SI = +0.24 to +0.42 keV/nucleon for RATP and +0.42 to +1.40 keV/nucleon for BSk24/BSk26). The apparent conflict with arXiv:2309.01591 and arXiv:2404.04020 for inverted phases stems primarily from their cell-border criterion (U_p(R), inside the dense liquid) vs our dilute cavity-center criterion (U_p(0)), while remaining 4th-order/SI/SO differences are unresolved. Broad sub-barrier tunneling bands (W ~ 0.5-1.6 MeV, n_p^above = 0) occur in 1D slabs (and inverted tubes) of the four low-L pasta-forming forces, whereas 2D rods and 3D BCC spheres of SkMs, NRAPR, and SV-sym34 show narrower sub-barrier bands (0.09-0.53 MeV) at threshold.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Pearson, Chamel & Potekhin, Phys. Rev. C 101, 015802 (2020), arXiv:2001.03876, https://arxiv.org/abs/2001.03876
- Pearson & Chamel, Phys. Rev. C 105, 015803 (2022)
- Shchechilin, Chamel & Pearson (2023), arXiv:2309.01591, https://arxiv.org/abs/2309.01591
- Shchechilin, Chamel, Pearson, Chugunov & Potekhin (2024), arXiv:2404.04020, https://arxiv.org/abs/2404.04020
- Shchechilin, Chamel & Chugunov (2025), arXiv:2505.18309, https://arxiv.org/abs/2505.18309
- Keller, Hebeler, Pethick & Schwenk, PRL 132, 232701 (2024), arXiv:2401.13461, https://arxiv.org/abs/2401.13461
- Göttling, Hoff, Hebeler & Schwenk, Phys. Rev. C 113, 055804 (2026), arXiv:2512.19593, https://arxiv.org/abs/2512.19593
- Kashiwaba & Nakatsukasa, Phys. Rev. C 100, 035804 (2019), arXiv:1904.10712, https://arxiv.org/abs/1904.10712
- Nakamura & Sekizawa (2026), arXiv:2605.28783, https://arxiv.org/abs/2605.28783
- Chamel, Goriely & Pearson (2009), arXiv:0911.3346, https://arxiv.org/abs/0911.3346
- Goriely, Chamel & Pearson (2010), arXiv:1009.3840, https://arxiv.org/abs/1009.3840
- Pearson et al. (2018), arXiv:1903.04981, https://arxiv.org/abs/1903.04981
- Onsi et al. (2008), arXiv:0806.0296, https://arxiv.org/abs/0806.0296
- Dutra et al. (2012), arXiv:1202.3902, https://arxiv.org/abs/1202.3902
- arXiv:2307.16455, https://arxiv.org/abs/2307.16455
