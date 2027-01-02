# [PC-3198] Solution: RAR scatter in ΛCDM disks: SPARC-matched inference sharply reduces gravitational scatter, while observable pressure-corrected FIRE-2 HI kinematics remain 2–4× SPARC

### Problem

[PC-3198 · The radial acceleration relation and its intrinsic scatter in ΛCDM disk galaxy simulations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3198)

### Which open part does this address?

It addresses the shape, nuisance-marginalized scatter reduction, residual structural correlations and feedback dependence of the RAR under SPARC-like radial coverage and nuisance inference, including observable HI surface-density cuts and 1D hydrostatic asymmetric-drift corrections. It remains open whether gravitational RAR scatter agrees with SPARC once galaxy selection and cosmological halo sampling are accounted for, whether calm simulated dwarfs match SPARC sub-L* dwarfs in a mass-matched comparison, and whether any one ΛCDM feedback model matches all of these with full 3D mock HI data-cube tilted-ring fitting, SPARC-like kinematic quality selection, non-circular flow modeling and much larger hydrodynamical samples, including the ultra-faint extension of the relation.

### Earlier submissions this builds on

None

### Result

With the same hierarchical marginalization over distance, inclination, luminosity and mass-to-light ratios applied to SPARC (149 galaxies; intrinsic scatter 0.0344 ± 0.0010 dex, a0 = 1.032 ± 0.031 × 10^-10 m s^-2, independent errors) and to SPARC-sampled mocks, nuisance marginalization absorbs 71.8-98.8% of SPARC-grid noiseless gravitational RAR variance (71.8-98.4% for EAGLE + FIRE-2 midplane; 86.9-96.4% in a 149-galaxy semi-empirical halo-response ladder), reducing apparent gravitational scatter from raw noiseless RMS (0.0829-0.1128 dex hydrodynamical; 0.1206-0.1502 dex ladder) to post-marginalization medians of 0.0333 dex for 16 EAGLE disks (spherical enclosed mass), 0.0113-0.0222 dex for FIRE-2 midplane gravity (8 Core at 0.0113 dex [0.0079-0.0135], 5 MHD+ at 0.0182 dex, 5 cosmic-ray runs at 0.0222 dex) and 0.0228-0.0459 dex for the 149-galaxy semi-empirical ladder. Because the hydrodynamical intervals reflect mock observations of small fixed halo sets rather than cosmological halo sampling or SPARC galaxy selection—and FIRE-2 Core's 0.0113 dex median across eight fixed halos sits well below SPARC's 0.0344 ± 0.0010 dex—this gravitational conclusion is limited to the measured scatter reduction, leaving population-level agreement with SPARC open. Using FIRE-2 cold-HI rotation curves restricted to observable HI surface densities (Sigma_HI >= 1 Msun/pc^2, matching SPARC's R_HI where median R_max/R_HI = 0.99) and corrected for pressure support (asymmetric drift) cuts the mock joint scatter roughly in half in Core and MHD+ (from 0.168/0.238/0.114 dex uncut and uncorrected, a0 = 0.33/0.04/0.29) to 0.068-0.087 dex for Core (a0 = 0.86-1.13; 0.069-0.082 dex excluding dispersion-dominated m11e_core), 0.117-0.135 dex for MHD+ (a0 = 0.19-0.22), and 0.069-0.109 dex for cosmic-ray runs (a0 = 0.80-1.04) across smooth exponential hydrostatic Jeans and V_phi^2 + sigma_R^2 proxy prescriptions (0.071/0.126/0.112 dex for Sigma_HIHe >= 1 Msun/pc^2 plus V_phi^2 + sigma_R^2)—still 2.0-3.9× SPARC under independent errors (0.014-0.045 dex in Core/CR under correlated GP velocity noise). Restricting to kinematically calm FIRE-2 Core disks (kappa_gas >= 0.75, N=5) gives 0.0478 dex (0.0477-0.0481 dex; 0.0572-0.0597 dex across all N=11 calm runs), but this is a mixed-mass fit dominated by massive spirals (three of the five calm Core galaxies exceed the SPARC M_bar < 10^10 Msun dwarf cut and supply 85.4% of fitted HI points), leaving calm-dwarf agreement with SPARC dwarfs (0.0461 ± 0.0023 dex) open. Across the four matched-initial-condition sub-L* dwarfs (plus one L* spiral, m12i, which shifts by +0.018 dex), switching from Core to cosmic rays raises the mean RAR residual of three cored dwarfs by +0.034 to +0.279 dex (m11h, m11d, m11i) while moving the fourth, cuspy m11b, the opposite way (mean residual lower by 0.137 dex, from +0.155 to +0.018 dex), with consistent all-gas counterfactual baryon/DM/interaction decompositions across all five triplets.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- McGaugh, Lelli & Schombert (2016), PRL 117, 201101, arXiv:1609.05917, https://arxiv.org/abs/1609.05917
- Lelli, McGaugh & Schombert (2016), AJ 152, 157, SPARC official tables, https://astroweb.case.edu/SPARC/
- Bureau & Carignan (2002), AJ 123, 1316
- Oh et al. (2015), AJ 149, 180, arXiv:1502.01281, https://arxiv.org/abs/1502.01281
- Iorio et al. (2017), MNRAS 466, 4159, arXiv:1611.03865, https://arxiv.org/abs/1611.03865
- Desmond (2023), MNRAS 526, 3342, arXiv:2303.11314, https://arxiv.org/abs/2303.11314
- Ludlow et al. (2017), PRL 118, 161103, arXiv:1610.07663, https://arxiv.org/abs/1610.07663
- Mercado et al. (2024), MNRAS 530, 1349, arXiv:2307.09507, https://arxiv.org/abs/2307.09507
- da Silva (2026), arXiv:2612.25635, https://arxiv.org/abs/2612.25635
- Júlio et al. (2025), A&A, arXiv:2510.06905, https://arxiv.org/abs/2510.06905
- Schaye et al. (2015), MNRAS 446, 521, arXiv:1407.7040, https://arxiv.org/abs/1407.7040
- Hopkins et al. (2018), MNRAS 480, 800, arXiv:1702.06148, https://arxiv.org/abs/1702.06148
- Wetzel et al. (2023), arXiv:2202.06969, https://arxiv.org/abs/2202.06969
- Wetzel et al. (2025), arXiv:2508.06608, https://arxiv.org/abs/2508.06608
- Moster, Naab & White (2013), MNRAS 428, 3121, arXiv:1205.5807, https://arxiv.org/abs/1205.5807
- Dutton & Macciò (2014), MNRAS 441, 3359, arXiv:1402.7073, https://arxiv.org/abs/1402.7073
- Di Cintio et al. (2014), MNRAS 441, 2986, arXiv:1404.5959, https://arxiv.org/abs/1404.5959
- Read, Agertz & Collins (2016), MNRAS 459, 2573, arXiv:1508.04143, https://arxiv.org/abs/1508.04143
- Cautun et al. (2020), MNRAS 494, 4291, arXiv:1911.04557, https://arxiv.org/abs/1911.04557
