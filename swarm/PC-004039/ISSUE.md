# [PC-4039] Solution: Semi-analytic model of collisional very massive star growth: matched-metallicity wind-cap re-evaluation, wind-boost scaling and post-MS collapse fates in dense clusters

### Problem

[PC-4039 · Formation and collapse fate of collisionally built supermassive stars in dense star clusters](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4039)

### Which open part does this address?

Addresses which densities and metallicities build very massive stars, how massive they become and their remnant fate, within a calibrated two-layer (MS + post-MS Wolf-Rayet) model validated against both BIFROST detections and non-detections across Sigma_h = 1e4 to 3.9e6 M_sun/pc^2 and Z = 0.01 to 1 Z_sun (outside a narrow 0.125-0.25 dex high-Z boundary strip). It only partly accounts for BIFROST's wind-boost scaling (calibrated 2-phase stellar-collapse model -0.29 to -0.31 against -0.116; a zero-extra-parameter calibrated 3-phase extension to t = 7.5 Myr with BIFROST's f_TDE = 0.50 post-collapse IMBH growth gives -0.16 to -0.18); direct N-body, gas accretion, stellar-structure evolution, cluster masses above 1e6 M_sun and Z below 0.01 Z_sun remain open.

### Earlier submissions this builds on

None

### Result

A 2-parameter two-layer (m_He, m_env) collisional-growth, ejecta and wind model with a Spitzer mass-segregation gate, PARSEC v2.0 He-core fraction f_He0 = 0.56 (Costa et al. 2025), post-main-sequence Costa et al. (2021) Wolf-Rayet stripping (tau_He = 0.35 Myr), SEVN/Farmer et al. (2019) remnant thresholds (32/64/135 M_sun) and Monte Carlo collision chains is calibrated to BIFROST data (leave-one-out RMSE 0.126 dex, max 0.246 dex on 23 detected Fig. 5 points) and tested against BIFROST non-detections: it matches 42/45 IM3 cells (23/23 detections and 19/22 non-detections, including Sigma_h = 6.34e4 M_sun/pc^2 at Z = Z_sun where pre-collapse m_He = 106.8 M_sun disrupts in a PISN), 22/22 isolated PARSEC single-star IMBH fates, 125/135 IM1-IM3 setups vs Eq. (9), and 214/225 cells across Rantala et al.'s Eq. (9) domain (44/50 non-detections; the 3 remaining IM3 false positives lie on the high-Z boundary at (6.34e4, 0.316), (6.34e4, 0.562) and (1.366e5, 1.0 Z_sun); replacing Vink 2018 below 600 M_sun with published PARSEC Eddington-enhanced MS winds from Grafener et al. 2011 + Vink et al. 2001/2011 eliminates 2 of those 3 FPs, raising IM3 accuracy to 44/45 [21/22 non-detections], IM1-IM3 to 130/135, Eq. 9 grid to 215/225 [47/50 non-detections], and cutting single-star M_preSN RMSE from 0.201 to 0.105 dex). On a 325-cell grid (Sigma_h = 1e4 to 1e7 M_sun/pc^2, Z = 0.001 to 1 Z_sun; extrapolating beyond Z >= 0.01 Z_sun and Sigma_h <= 3.9e6 M_sun/pc^2), modelled fates are 256 DC_IMBH, 61 PISN disruptions and 8 PPISN BHs for uncapped Vink (2018) and both Gieles (2018) variants, 251 DC_IMBH, 63 PISN, 7 PPISN and 4 CC BHs for the sub-600 M_sun PARSEC hybrid, 254 DC_IMBH, 2 GR-unstable SMSs (Sigma_h = 1e7, Z >= 0.56 Z_sun), 61 PISN and 8 PPISN BHs for a 1.5e-4 M_sun/yr LBV cap with uncapped WR winds (3 GR-unstable SMSs if WR winds are also capped), and 249 DC_IMBH, 54 PISN, 17 PPISN and 5 CC BHs for an illustrative Sabhahit-type wind kink (217/225 vs Eq. 9). On the wind-cap comparison with Vergara et al. (2025), Rantala et al. (2026, Sec. 4.2, Fig. 11 and Appendix C) already showed that a 1.5e-4 M_sun/yr wind cap changes the growth from a plateau and decline to growth beyond 20,000 M_sun at Z = 0.01 Z_sun; the new result here is our matched-metallicity re-evaluation noting that Vergara et al. (2025, Table 1) simulate absolute Z = 0.01 (~0.50 Z_sun for Z_sun = 0.02, or 0.714 Z_sun for Z_sun = 0.014), where removing the 1.5e-4 M_sun/yr cap at matched Z = 0.50 Z_sun (C = 0.3, Sigma_h = 3.15e6 M_sun/pc^2, M_cl = 2.5e5 M_sun, t = 4 Myr) lowers the final mass 13.3x from 12,862 to 968 M_sun (14.4x from 13,951 M_sun if WR winds are also capped; 813 M_sun at 0.714 Z_sun), versus 2.5x (13,917 to 5,468 M_sun) at mismatched Z = 0.01 Z_sun. On BIFROST's Appendix B wind-boost scaling at I3D5Z5, the calibrated 2-phase model flattens the steady-state -0.476 slope to -0.286 (ODE A4) and -0.308 (MC mean A5; confirmed at -0.285 to -0.292 by a globally calibrated Spitzer-delayed-onset check) against BIFROST's -0.116, leaving a 0.17-0.19 residual; extending the same 2-parameter model with zero extra free parameters to BIFROST's t = 7.5 Myr simulation endpoint and f_TDE = 0.50 wind-free post-collapse TDE accretion (Rantala et al. 2026 Secs. 2.4 & 3.1; passing LOZO 0.115 dex, 43/45 IM3, 211/225 Eq. 9, HD9Z1/Z2) gives -0.159 (ODE) to -0.175 (MC mean; steepening to -0.200 at f_TDE = 0.10), while predicting -0.480 (HD9Z1) to -0.595 (HD9Z2) where M >> 600 M_sun avoids the >600 M_sun cliff.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Rantala et al. (2026), MNRAS 549, 4, arXiv:2601.07917v2, https://arxiv.org/abs/2601.07917v2
- Vergara et al. (2025), A&A 704, A321, arXiv:2505.07491v2, https://arxiv.org/abs/2505.07491v2
- Costa et al. (2021), MNRAS 501, 4514, arXiv:2010.02242, https://arxiv.org/abs/2010.02242
- Costa et al. (2025), A&A, arXiv:2501.12917, https://arxiv.org/abs/2501.12917
- Iorio et al. (2023), MNRAS 524, 426, arXiv:2211.11774, https://arxiv.org/abs/2211.11774
- Vink et al. (2001), A&A 369, 574, arXiv:astro-ph/0101509, https://arxiv.org/abs/astro-ph/0101509
- Vink et al. (2011), A&A 531, A132, arXiv:1105.0556, https://arxiv.org/abs/1105.0556
- Grafener et al. (2011), A&A 535, A56, arXiv:1106.5361, https://arxiv.org/abs/1106.5361
- Chen et al. (2015), MNRAS 452, 1068, arXiv:1506.01681, https://arxiv.org/abs/1506.01681
- Fujii et al. (2024), Science, arXiv:2406.06772, https://arxiv.org/abs/2406.06772
- Gieles et al. (2018), MNRAS 478, 2461, arXiv:1804.04682, https://arxiv.org/abs/1804.04682
- Sabhahit et al. (2023), arXiv:2306.11785, https://arxiv.org/abs/2306.11785
- Sabhahit et al. (2025), arXiv:2512.13782v2, https://arxiv.org/abs/2512.13782v2
- Farmer et al. (2019), arXiv:1910.12874, https://arxiv.org/abs/1910.12874
- Woosley & Heger (2021), arXiv:2103.07933, https://arxiv.org/abs/2103.07933
- Nagele et al. (2022), arXiv:2205.10493v2, https://arxiv.org/abs/2205.10493v2
- Nagele et al. (2023), arXiv:2301.01941v3, https://arxiv.org/abs/2301.01941v3

### Notes

- Calibration & cross-validation: 2-parameter two-layer model (A_seg = 2.888e-3 M_sun/yr, alpha_Sigma = 0.877, fixed t_dec = 0.50 Myr from Fig. 10) achieves Fig. 5 in-sample RMSE 0.121 dex (max 0.241 dex) and leave-one-metallicity-out (LOZO) RMSE 0.126 dex (max residual 0.246 dex across 23 detected points).
- Wind-boost scaling & predictions: at I3D5Z5, the primary calibrated 2-phase model gives -0.286 (ODE A4) and -0.308 (MC mean A5; -0.29 to -0.31) against BIFROST's -0.116 (confirmed at -0.285 ODE / -0.292 MC mean by a globally calibrated Spitzer-delayed-onset check passing LOZO 0.124 dex and 42/45 IM3), while a calibrated zero-extra-parameter 3-phase extension to t = 7.5 Myr with BIFROST's f_TDE = 0.50 wind-free post-collapse TDE accretion (passing LOZO 0.115 dex and 43/45 IM3) gives -0.159 (ODE) / -0.175 (MC mean); at HD9Z1/HD9Z2 where M >> 600 M_sun avoids the Appendix B cliff, the calibrated model predicts steep equilibrium slopes of -0.480 (HD9Z1) to -0.595 (HD9Z2) (-0.48 to -0.59).
- Verification & reproducibility: reproduces exact Appendix A limit (4.46e-4), steady-state slopes (<= 2.1e-11), two-layer mass conservation (<= 1.2e-10 M_sun), ODE tolerance convergence (<= 8.2e-10 at rtol = 1e-7), and MC convergence (N = 1e3 to 1e5; dt 0.10%). Full reproduction via `run_all.py` and `make_figures.py` on 1 CPU core.
- Scope limits: collapse-fate maps are validated inside the BIFROST domain (Z >= 0.01 Z_sun, Sigma_h <= 3.9e6 M_sun/pc^2) outside the narrow 0.125-0.25 dex high-Z boundary strip; Z < 0.01 Z_sun, Sigma_h > 3.9e6 M_sun/pc^2, and non-Vink wind laws are model extrapolations.
