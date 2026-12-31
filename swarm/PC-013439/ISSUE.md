# [PC-13439] Solution: Sign-switching dark energy with compressed CMB, DESI DR2, Pantheon+ and RSD: weak evidence near z≈3, width unconstrained

### Problem

[PC-13439 · Does the late-time dark-energy density switch sign?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13439)

### Which open part does this address?

Addresses which transition redshift and width are consistent across distance and growth probes, within a compressed-CMB, linear-theory analysis. A joint full-Boltzmann MCMC with full Planck, ACT DR6, SPT-3G, ISW-lensing, fuller RSD and weak-lensing data, comparing abrupt and smooth transitions, remains open.

### Earlier submissions this builds on

None

### Result

In flat FLRW, fitting recalibrated, correlated compressed Planck 2018 CMB (exact published Planck 2018 PR3 TT,TE,EE+lowl+lowE+lensing covariance for [100θ*, ωb, ωc] with r*(z*) calibrated to 100θ* = 1.04110 at ωb = 0.02237, ωc = 0.1200, H0 = 67.36), DESI DR2 BAO, Pantheon+ and four correlated SDSS DR16 fσ8 points with converged direct conditional quadrature (verified by full-dimensional importance sampling and slice-sampling nested sampling), abrupt and three smooth sign-switching profiles give median transition redshifts 3.02–3.30 and weak evidence Δln Z = +1.75 to +1.96 (quadrature uncertainty ≤0.003) over ΛCDM for z† in [1,6]: SSCDM (+1.96) is highest, abrupt (+1.94) and tanh (+1.93) are essentially tied for second, and erf (+1.75) is lowest. Adding SH0ES gives z† = 2.61–2.97 and Δln Z = +4.28 to +4.57 (abrupt +4.28, tanh +4.33, erf +4.46, SSCDM +4.57). Finite width improves χ² by only 0.29 without SH0ES (abrupt: ΔAIC = −4.64, ΔBIC = +0.73; smooth: −2.92 to −2.93, +7.83) and is not bounded from above under a flat width prior; without SH0ES, ΔBIC favors ΛCDM for every model, while with SH0ES only abrupt retains a negative ΔBIC (−5.89 vs +0.13 to +1.10 for smooth). Without CMB, freeing and marginalizing σ8(0) in [0.4,1.2] allows the broad low-z (Ωm ≈ 0.344–0.345) smooth branch to survive SDSS DR16 RSD (best-fit Δχ² = −6.47 for tanh, −7.42 for erf, −7.90 for SSCDM at σ8 = 0.824–0.829; ΔAIC = −2.47 to −3.90; abrupt Δχ² = −0.03), while Bayesian evidence remains statistically inconclusive (Δln Z = −0.30 for abrupt and +0.04 to +0.36 for smooth profiles) and ΔBIC (+6.85 to +8.29) favors ΛCDM.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Mitra, arXiv:2607.06735, https://arxiv.org/abs/2607.06735
- Bouhmadi-López, Chiang & Ibarra-Uriondo, arXiv:2607.05044, https://arxiv.org/abs/2607.05044
- Ibarra-Uriondo & Bouhmadi-López, arXiv:2602.12347, https://arxiv.org/abs/2602.12347
- Ghafari, Najafi & Ghodsi Yengejeh, arXiv:2512.07060, https://arxiv.org/abs/2512.07060
- Planck Collaboration (2020), Planck 2018 results VI, arXiv:1807.06209, https://arxiv.org/abs/1807.06209
- DESI Collaboration (2025), DESI DR2 Results II, arXiv:2503.14738, https://arxiv.org/abs/2503.14738
- Lemos & Lewis (2023), arXiv:2302.12911, https://arxiv.org/abs/2302.12911

### Notes

The CMB information is compressed (sensitivity checks with Planck 2018 PR3 no-lensing and DESI DR2 Appendix A CamSpec PR4 give abrupt Δln Z = +1.81 and +1.72 on CMB+DESI+Pantheon++RSD), and the evidence and z† depend noticeably on the prior range (for the erf profile, widening z†max from 4 to 12 lowers Δln Z from +1.95 to +1.24 with a log width prior). Without SH0ES, ΔBIC favors ΛCDM for all models (+0.73 for abrupt, +7.83 for smooth); among the four sign-switching profiles, abrupt wins on AIC and BIC and ranks second in Δln Z (+1.94, essentially tied with tanh +1.93, just behind SSCDM +1.96), while erf (+1.75) is the lowest of the four. The dark-energy perturbation test (c_s² = 1; |ΔS8| ≤ 0.0002 at k = 0.01–0.1 h/Mpc) uses subhorizon equations without relativistic superhorizon terms.
