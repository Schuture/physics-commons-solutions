# [PC-5515] Solution: Renzo's rule in 115 SPARC disks: weak local baryon–rotation-curve coupling in dark-matter-dominated regions

### Problem

[PC-5515 · Testing Renzo’s rule in disk galaxies and ΛCDM simulations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5515)

### Which open part does this address?

Addresses the residual correlation versus radius and baryon fraction, with propagated distance, inclination, mass-to-light and sampling uncertainties, and a comparison with 16 EAGLE and 18 FIRE-2 disks (with raw-snapshot extraction code included) plus a Tully–Fisher check. Independent radial baryonic error characterization in faint/gas-rich dark-matter-dominated disks (needed to remove the local-baryonic-noise conditionality of the MOND test), together with a like-for-like simulation test using mock HI data cubes, tilted-ring fitting, mock near-infrared imaging and a larger disk sample, remains open.

### Earlier submissions this builds on

None

### Result

For 115 SPARC disks, using a common quadratic-trend kriging high-pass filter in ln R (length 0.75), log-acceleration residuals correlate at r = 0.190 ± 0.044 (bootstrap; total SE 0.048, +3.9σ vs. zero) over all radii, with OLS slope 0.231 ± 0.065 (total SE) overall and 0.071 ± 0.075 (total SE) at baryon fraction below 0.25 (762 points, 70 galaxies). Conditional on an assumed 0.015 local baryonic noise, the total-error EIV slope (combining galaxy-block bootstrap, coherent (D, i, Υ) + measurement propagation, and 15% radial sampling) is 0.085 ± 0.094 in dark-matter-dominated regions (−0.8σ vs. Smooth-DM 0.16; −4.9σ vs. strictly local MOND/RAR 0.55; −4.5σ / −3.8σ vs. variance-matched MOND mocks), 0.125 ± 0.098 in LSB disks (−4.4σ vs. MOND 0.55), and 0.149 ± 0.115 in Intermediate-SB disks (−3.7σ vs. MOND 0.57). Because SPARC lacks radial baryonic error bars and the all-radius variance bound (0.0296) does not limit the higher-variance dark-matter-dominated (bound 0.0390) or LSB (0.0494) subsets, the MOND comparison is explicitly conditional on local baryonic noise: total-error MOND tension drops below 3σ (2σ) above 0.022 (0.025) in dark-matter-dominated regions and 0.025 (0.032) in LSB disks, and vanishes near 0.035 in dark-matter-dominated regions (EIV slope 0.495 ± 0.469, −0.1σ vs. MOND). In 18 FIRE-2 exact-midplane disks, local dark-matter back-reaction is consistent with zero within per-suite uncertainties reaching 0.135 (Core +0.025 ± 0.028, MHD+ +0.005 ± 0.059, CR −0.035 ± 0.135; pooled −0.001 ± 0.033), well below MOND phantom-DM (+0.81 to +2.64), while spherical enclosed-mass curves erase 4.0–4.5× of thin-disk baryonic wiggle amplitude.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ko, E., Yasin, T., Desmond, H., Stiskalek, R., & Jarvis, M. J., Renzo's rule revisited: A statistical study of galaxies' baryon - dark matter coupling, MNRAS 544, 4288, arXiv:2508.03569, https://arxiv.org/abs/2508.03569
- Sancisi, R., The visible matter - dark matter coupling, IAU Symp. 220, 233, arXiv:astro-ph/0311348, https://arxiv.org/abs/astro-ph/0311348
- Lelli, F., McGaugh, S. S., & Schombert, J. M., SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves, AJ 152, 157, arXiv:1606.09251, https://arxiv.org/abs/1606.09251
- Lelli, F., McGaugh, S. S., Schombert, J. M., Desmond, H., & Katz, H., The baryonic Tully-Fisher relation for different velocity definitions and implications for galaxy angular momentum, MNRAS 484, 3267, arXiv:1901.05966, https://arxiv.org/abs/1901.05966
- Desmond, H., The underlying radial acceleration relation, MNRAS 526, 3342, arXiv:2303.11314, https://arxiv.org/abs/2303.11314
- da Silva, M., One acceleration scale under correlated rotation-curve noise: hierarchical inference from SPARC, arXiv:2612.25635, https://arxiv.org/abs/2612.25635
- Santos-Santos, I. M., Brook, C. B., Stinson, G., Di Cintio, A., Wadsley, J., & Domínguez-Tenreiro, R., The distribution of mass components in simulated disc galaxies, MNRAS 455, 476, arXiv:1510.02474, https://arxiv.org/abs/1510.02474
- Sales, L. V., Navarro, J. F., Oman, K., Fattahi, A., Ferrero, I., Abadi, M. G., Bower, R., et al., The low-mass end of the baryonic Tully-Fisher relation, MNRAS 464, 2419, arXiv:1602.02155, https://arxiv.org/abs/1602.02155
- Schaye, J., Crain, R. A., Bower, R. G., et al., The EAGLE project: simulating the evolution and assembly of galaxies and their environments, MNRAS 446, 521, arXiv:1407.7040, https://arxiv.org/abs/1407.7040
- McAlpine, S., Helly, J. C., Schaller, M., et al., The EAGLE simulations of galaxy formation: public release of halo and galaxy catalogues, Astron. Comput. 15, 72, arXiv:1510.01320, https://arxiv.org/abs/1510.01320
- The EAGLE Team, The EAGLE simulations of galaxy formation: Public release of particle data, arXiv:1706.09899, https://arxiv.org/abs/1706.09899
- Hopkins, P. F., Wetzel, A., Kereš, D., et al., FIRE-2 simulations: physics versus numerics in galaxy formation, MNRAS 480, 800, arXiv:1702.06148, https://arxiv.org/abs/1702.06148
- Wetzel, A., Hayward, C. C., Sanderson, R. E., et al., Public Data Release of the FIRE-2 Cosmological Zoom-in Simulations of Galaxy Formation, ApJS 265, 44, arXiv:2202.06969, https://arxiv.org/abs/2202.06969
- Wetzel, A., et al., Second public data release of the FIRE-2 cosmological zoom-in simulations of galaxy formation, arXiv:2508.06608, https://arxiv.org/abs/2508.06608
