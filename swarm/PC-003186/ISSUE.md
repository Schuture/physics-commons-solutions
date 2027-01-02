# [PC-3186] Solution: Model-dependent progenitor-age bias in SN Ia distances and its effect on w0-wa using DES-Dovekie and Pantheon+

### Problem

[PC-3186 · Redshift-dependent Type Ia supernova distance bias from progenitor-age evolution](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3186)

### Which open part does this address?

It addresses the size of the residual delay-time dependence after mass, dust and selection corrections, the host-age versus progenitor-age distinction, and the propagation of Δμ_age(z) to dark-energy parameters for two specified samples. A direct measurement of progenitor or local explosion-site ages across complete high-redshift samples, separating progenitor age from residual host-sSFR-dependent extinction, propagating selected-sample delay-time and host-age-gap uncertainties, and an end-to-end BBC re-simulation with a progenitor-age luminosity term remain open.

### Earlier submissions this builds on

None

### Result

On DES-Dovekie (STAT+SYS, P_Ia>0.99, N=1,619), a global star-forming minus quiescent Hubble-residual step of +0.0293±0.0091 mag (+0.0307±0.0089 mag all N=1,820) remains after the published mass-based BBC standardization, host-mass control, and blue color cuts (+0.0258±0.0107 mag at c<0; +0.0227±0.0124 at high-mass c<-0.03; without ruling out residual host-sSFR-dependent extinction, since intrinsic blue color plus positive host reddening can yield c<0 per Brout & Scolnic 2021 Eq. 9), without robust localization to fast-declining quiescent SNe (at x1=-1.0, SF-Q is +0.0287±0.0162 below and +0.0295±0.0105 above the cut; 6-bin x1 heterogeneity p=0.10; continuous SF×x1 interaction -1.16σ), while the Pantheon+ host-age slope (N=200, +0.0069±0.0109 mag/Gyr) is consistent with zero. Fitting a residual SF-Q or low-x1 quiescent (x1<-0.5) step directly per supernova inside the DES-Dovekie + DESI DR2 BAO + Planck 2018 flat w0waCDM likelihood improves χ² by 12.5–15.9 yet shifts dark-energy parameters by only Δw0 = +0.005 (+0.0050 to +0.0055 MAP; +0.004 to +0.005 in matched 16,000-step MCMC) and Δwa = -0.015 to -0.018 MAP (-0.011 to -0.019 MCMC), compatible with a near-negligible cosmological shift. Conditional on instead adding a CSFH×DTD model-derived Δμ_age(z) curve (baseline MD14+M26) on top of the published BBC distances, empirically based scenarios yield Δμ_age(z=1) from +0.0090±0.0051 mag (S3_emp_step at x1=-1.0; +0.0140±0.0040 at x1=-0.5; +0.0227±0.0072 cut-free deconvolved high-mass step) up to +0.0326±0.0111 mag, shifting DES-Dovekie by Δw0 = +0.016 to +0.078 (+0.027 to +0.078 from x1=-0.5) and Δwa = -0.038 to -0.197 (-0.061 to -0.197 from x1=-0.5); Pantheon+ shifts by Δw0 = +0.016 to +0.072 (+0.022 to +0.072 from x1=-0.5) and Δwa = -0.038 to -0.187 (-0.053 to -0.187 from x1=-0.5), with q0 remaining negative in all empirical scenarios (P(q0>0)=0.000) and at the conditional S4 linear variance benchmark (derived from the Pantheon+ blue across-redshift 95% scatter limit, 0.0885 mag, and the unselected z=0 MD14+M26 cosmic SPAD dispersion, 4.06 Gyr, without propagating DTD/SFH or selection uncertainties: P(q0>0)=0.018 DES / 0.002 Pantheon+, rising to 0.172 DES / 0.038 Pantheon+ when matching the Pantheon+ blue redshift distribution).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Popovic, B., Shah, P., Kenworthy, W. D., Kessler, R. et al., DES-Dovekie: Recalibrated DES-SN5YR Cosmology, arXiv:2511.07517, https://arxiv.org/abs/2511.07517
- Brout, D. et al., The Pantheon+ Analysis: Cosmological Constraints, ApJ 938, 110, arXiv:2202.04077, https://arxiv.org/abs/2202.04077
- Brout, D. & Scolnic, D., It's Dust: Solving the Mysteries of the Intrinsic Scatter and Host-Galaxy Dependence of Standardized Type Ia Supernova Brightnesses, ApJ 909, 26, arXiv:2004.10206, https://arxiv.org/abs/2004.10206
- Gupta, R. R. et al., Improved Constraints on Type Ia Supernova Host Galaxy Properties Using Multi-Wavelength Photometry and Their Correlations with Supernova Properties, ApJ 740, 92, arXiv:1107.6003, https://arxiv.org/abs/1107.6003
- Rose, B. M., Garnavich, P. M., & Berg, M. A., Think Global, Act Local: The Influence of Environment Age and Host Mass on Type Ia Supernova Light Curves, ApJ 874, 32, arXiv:1902.01433, https://arxiv.org/abs/1902.01433
- Rigault, M. et al., Strong dependence of Type Ia supernova standardization on the local specific star formation rate, A&A 644, A176, arXiv:1806.03849, https://arxiv.org/abs/1806.03849
- DESI Collaboration / Abdul Karim, M. et al., DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints, PRD 112, 083515, arXiv:2503.14738, https://arxiv.org/abs/2503.14738
- Chen, L., Huang, Q.-G., & Wang, K., Distance Priors from Planck Final Release, JCAP 02, 028, arXiv:1808.05724, https://arxiv.org/abs/1808.05724
- Son, J., Lee, Y.-W., Chung, C., Park, S., & Cho, H., Strong Progenitor Age-bias in Supernova Cosmology. II. Alignment with DESI BAO and Signs of a Non-Accelerating Universe, MNRAS, arXiv:2510.13121, https://arxiv.org/abs/2510.13121
- Wiseman, P., Popovic, B., Sullivan, M., Riess, A. G., Scolnic, D. et al., Still Accelerating: Type Ia supernova cosmology is robust to host galaxy age evolution, MNRAS, arXiv:2601.13785, https://arxiv.org/abs/2601.13785
- Murakami, Y. S., Tweddle, J., Wiseman, P., Jha, S. W., Riess, A. G. et al., Old Universe, Young SNe Ia: A Statistical Analysis of Type Ia Supernova Progenitor Age from 6,983 TITAN Host Galaxies, and Implications for Cosmology, arXiv:2604.16597, https://arxiv.org/abs/2604.16597
- Chung, C., Son, J., Park, S., Yoon, S.-J., Cho, H., Lim, D., & Lee, Y.-W., Still non-accelerating: age-bias correction in supernova cosmology is robust to host-progenitor age mapping, MNRAS, arXiv:2605.21586, https://arxiv.org/abs/2605.21586
- Sah, A., Rameez, M., & Sarkar, S., Pantheon+ supernovae corrected for progenitor age indicate the universe is decelerating, MNRAS, arXiv:2606.09650, https://arxiv.org/abs/2606.09650
