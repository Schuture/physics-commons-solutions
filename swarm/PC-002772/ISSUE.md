# [PC-2772] Solution: Low-ℓ CMB TT odd-parity preference: look-elsewhere p-values, S_1/2 covariance, and foreground and dipole tests on Planck maps

### Problem

[PC-2772 · Odd point-parity preference in low-multipole CMB temperature anisotropies](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2772)

### Which open part does this address?

Addresses consistency with chance given cutoff and mask, covariance with the large-angle correlation statistic S_1/2, and foreground, noise and dipole-related contamination in temperature data. It does not exclude a primordial parity-breaking effect of comparable amplitude; the text identifies large-scale E-mode polarization (TE, EE) as the needed further test.

### Earlier submissions this builds on

None

### Result

Against isotropic Gaussian Planck 2018 ΛCDM simulations, cut-sky common-mask significance depends materially on the power-spectrum estimator and mask-downgrade prescription, yet stays mild after look-elsewhere correction across all setups: across four cut-sky QML configurations (N_side=16 and 32, FWHM=320'–640', pixel-space ud_grade vs Planck harmonic-smoothed masks) and seven Planck PR3/PR4 component-separated maps, local p_27 spans 0.85–3.68% and 1D look-elsewhere p_LEE(ℓmax∈[3,30]) spans 3.02–9.14% (3.02–4.30% at N_side=32 ud_grade f_sky=0.737; 4.53–5.31% at N_side=16 Planck 640' mask f_sky=0.645; 7.13–8.70% at N_side=32 Planck 320' mask f_sky=0.688; and 7.71–9.14% in our 6-mask N_side=16 ud_grade 360' QML suite with R^TT(27)=0.7726–0.7850 and 2D joint p_LEE=6.35–7.16% over five cut masks; Planck 2018 VII's published SMICA common-mask values evaluated on our N_side=32 Planck-mask ensemble give p_22=1.01%, p_24=1.42%, p_27=1.60%, corresponding to p_LEE≈4.8% at N_eff=4.79). Padded N_side=64 MASTER gives p_27=5.63–6.06% (p_LEE[3,30]=10.43–11.14%) on Planck's harmonic-smoothed mask (f_sky=0.712, matching Herold et al.'s 5.68–6.01% on the four PR3 maps) and p_27=6.02–6.59% (p_LEE[3,30]=10.66–11.42%) on the ud_grade mask (f_sky=0.752); the official Planck low-ℓ spectrum compared with 2×10⁶ full-sky simulations gives p_LEE=2.24% ([3,30]), 2.83% ([3,60]), and 2.90% ([3,64], cf. Planck 2018 VII's ~1.6% for Lkl-Commander over [3,64]). Extending Muir et al. (2018), full-sky Cov(C_ℓ,S_1/2) is derived in closed form; bulk Corr(R^TT(27),S_1/2)=+0.369 (Corr with log S_1/2=+0.327 full-sky, +0.305 QML, +0.296 mixed-mask vs Muir et al.'s +0.307) is positive, while in the exact two-mode (C_2,C_3) sub-model we prove lim_{p→0+} τ(p)=0.651<1 (vs 1.775>1 when M_23=0) and numerically across 2×10⁶ full-spectrum ΛCDM draws τ(p)=P(both below their p-quantiles)/p² falls from 1.288 at p=0.20 to 0.500 at p=0.01, driven numerically by the [120°,180°] even–odd cross term (negative in 100% of ΛCDM draws, though not negative for arbitrary spectra since I_{2,7}([-1,-1/2])=+0.0087>0). Tested relativistic boost, kinematic quadrupole and ≤1 μK dipole leakage shift R^TT(27) by at most about 1.4×10⁻³, against a deficit of about 0.22.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Herold, Addison, Bennett, Nofi & Weiland, ApJ 1005, 146, arXiv:2509.03720, https://arxiv.org/abs/2509.03720
- Planck 2018 VII, A&A 641, A7, arXiv:1906.02552, https://arxiv.org/abs/1906.02552
- Muir, Adhikari & Huterer, Phys. Rev. D 98, 023521, arXiv:1806.02354, https://arxiv.org/abs/1806.02354
- Jones, Copi, Starkman & Akrami, arXiv:2310.12859, https://arxiv.org/abs/2310.12859
- Molinari et al., MNRAS 440, 957, arXiv:1403.1089, https://arxiv.org/abs/1403.1089
- Kim & Naselsky, arXiv:1001.4613, https://arxiv.org/abs/1001.4613
- Kim & Naselsky, ApJ 739, 79, arXiv:1011.0377, https://arxiv.org/abs/1011.0377
- Zhao, arXiv:1306.0955, https://arxiv.org/abs/1306.0955
- Banday et al., arXiv:2508.16451, https://arxiv.org/abs/2508.16451
