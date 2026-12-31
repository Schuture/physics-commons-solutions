# [PC-13790] Solution: Canonical axion EDE: reconverged baselines, model-uncertainty H0 and S8 tensions, Q_DMAP, and DES Y6 vs eRASS1 analysis on CMB, DESI DR2 and Pantheon+

### Problem

[PC-13790 · Joint expansion and growth constraints on canonical axion early dark energy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13790)

### Which open part does this address?

Addresses the H0 versus S8 tension requirement (with compressed S8 constraints, model uncertainties in quadrature, reconverged multi-start baselines, central-difference Fisher covariance, and direct Q_DMAP checks) and the Delta AIC requirement at the reconverged global best fits and sampled f_EDE profile points; it does not exclude the whole parameter region. Still open: Bayesian evidence for the growth-inclusive uncalibrated fit, galaxy full-shape, eRASS1 forward-model and tomographic cosmic-shear likelihoods, and a global exhaustive scan over f_EDE, z_c and theta_i.

### Earlier submissions this builds on

None

### Result

For canonical n=3 axion EDE (AxiCLASS v3.3, sum m_nu=0.06 eV) fit to CMB-SPA, ACT/Planck PR4 lensing, DESI DR2 and uncalibrated Pantheon+, reconverging the baselines from multiple starting points lowers both LCDM (2360.07 to 2359.39; H0=67.96, S8=0.8203) and EDE (2352.35 and 2351.79 to 2351.09; f_EDE=0.1011, log10_ac=-3.5452, theta_i=2.8213, H0=71.13, S8=0.8354, Delta chi2=-8.31, Delta AIC=-2.31), while CMB_SPA_DESI without Pantheon+ drops from 947.89 (and 947.08) to 945.02 vs reconverged LCDM 954.35 (Delta chi2=-9.33, Delta AIC=-3.33) and P_ACT_L_DESI_PP drops from 2189.88 to 2187.96 vs LCDM 2198.32 (Delta chi2=-10.37, Delta AIC=-4.37). Central-difference Schur-complement Fisher covariances at the reconverged CMB_SPA_DESI_PP minima give sigma(H0)=1.006 km/s/Mpc, sigma(S8)=0.00907, corr(H0,S8)=+0.477 for 9-parameter EDE (LCDM: 0.244, 0.00687, -0.714; conditional fixed-f_EDE: 0.258, 0.00696, -0.724). Including model uncertainties in quadrature with published benchmarks sigma(H0)=1.1 (arXiv:2505.08051) and sigma(S8)=0.008-0.010 (arXiv:2609.07834 Table 2, arXiv:2607.13283 Table 12), the reconverged uncalibrated EDE best fit has tensions of -1.26 sigma with SH0ES 73.04+/-1.04 (-1.32 sigma Fisher; direct Q_DMAP=1.73 sigma), -1.14 to -1.03 sigma with eRASS1 0.85+/-0.01 (-1.08 sigma Fisher; direct Q_DMAP=1.13 sigma), +1.14 to +1.08 sigma with KiDS-Legacy (+1.11 sigma Fisher), and +3.22 to +2.97 sigma with DES Y6 0.789+/-0.012 (+3.09 sigma Fisher; direct Q_DMAP=3.30 sigma). Thus the reconverged uncalibrated best fit is comfortably below 2 sigma simultaneously with SH0ES, KiDS-Legacy and eRASS1, while its DES Y6 tension strengthens and remains above 2 sigma at every tested f_EDE>0 point (reaching <2 sigma at S8=0.8354 requires sigma_model(S8)>0.0199; joint 2-probe Fisher SH0ES+DES Y6 gives Delta chi2=13.46, 3.24 sigma for 2 dof; direct AxiCLASS gives Delta chi2=15.16, 3.48 sigma; matched EDE+DES Y6 vs reconverged LCDM+DES Y6 gives Delta chi2=-2.52, Delta AIC=+3.48). All prior-included runs satisfy chi2_base > chi2_min_base, and Q_DMAP values are reported as local-minimization estimates rather than strict upper bounds. Comparing eRASS1 and DES Y6 as independent Gaussian constraints on one scalar S8 (direct split 3.91 sigma), the minimax floor falls from 2.773 sigma (at sigma_model(S8)=0) to 2.240-2.050 sigma for sigma_model(S8)=0.008-0.010 (2.137 sigma at reconverged EDE Fisher 0.00907) and below 2 sigma for sigma_model(S8)>0.01054 (exact closed-form threshold at S8*=0.8209); no unconditional single-S8 obstruction is claimed.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- H_0 World Cup II, arXiv:2607.13283, https://arxiv.org/html/2607.13283
- Poulin et al. (2025), Impact of ACT DR6 and DESI DR2 for EDE, arXiv:2505.08051, https://arxiv.org/html/2505.08051
- Chaubal et al. (2025), SPT-3G D1: Axion EDE with CMB and DESI, arXiv:2507.23355, https://arxiv.org/html/2507.23355
- SRG/eROSITA eRASS1 cluster mass function and EDE, arXiv:2609.07834, https://arxiv.org/html/2609.07834
- Du et al. (2026), EDE with JWST UVLF, arXiv:2606.19090, https://arxiv.org/abs/2606.19090
- Gao, Xue, Zhang (2026), KiDS-Legacy xi_pm EDE test, arXiv:2611.11835, https://arxiv.org/html/2611.11835
- Cooray & Melchiorri (2026), arXiv:2611.38373, https://arxiv.org/html/2611.38373
- Raveri & Hu (2019), Concordance and discordance in cosmology (Q_DMAP), arXiv:1806.04649, https://arxiv.org/abs/1806.04649
