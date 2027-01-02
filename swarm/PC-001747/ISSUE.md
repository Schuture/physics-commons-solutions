# [PC-1747] Solution: Test-ion kinetic models of O5+ heating in polar coronal holes: proton-cyclotron waves and stochastic heating compared with SOHO/UVCS line-of-sight data

### Problem

[PC-1747 · Kinetic heating and acceleration of minor ions in solar coronal holes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1747)

### Which open part does this address?

Addresses which collisionless mechanism and wave/turbulence spectrum can reproduce the SOHO/UVCS O VI line widths (V_1/e) and doublet ratios (R = I_1032/I_1037) with height under line-of-sight forward modelling, with model predictions for Mg9+ and He2+. It does not uniquely determine either the mechanism or the wave spectrum (O VI widths and doublet ratios leave oblique, parallel and hybrid cyclotron cascades nearly degenerate, and do not rule out non-resonant stochastic heating under Chandran 2010's L_perp,b = 5e3 km and exponent 1/4 closure), the prescribed undamped WKB radial wave profile leaves PCW V_1/e residuals ~1.6-2.6x above the empirical scatter floor due to excess outer-coronal broadening, and self-consistent wave generation, damping/depletion and ion back-reaction remain open.

### Earlier submissions this builds on

None

### Result

In 1D expanding gyrotropic test-ion Fokker-Planck (r = 1.6-10.0 R_sun) and Monte Carlo models with prescribed Cranmer et al. (2008) backgrounds and full Cranmer et al. (2008) collisional + Doppler-dimmed radiative line-of-sight forward modelling of O VI 1032/1037 A (Gaussian refit including projected bulk outflow), oblique, parallel and hybrid proton-cyclotron-wave spectra with a prescribed single-amplitude WKB radial power profile require ~2.2-2.4x lower amplitudes than single-radius plane-of-sky fits (P_ref = 3.60-4.00e8 m^2 s^-3 linearized; 2.80-3.20e8 nonlinear Coulomb) and fit the 14 UVCS O VI widths (2.07-3.63 R_sun) with chi2_V/13 = 11.33-13.32 (radial/flux/simple emissivity range 11.17-18.45; nonlinear Coulomb 9.15-10.25; Model R background 17.92; polynomial scatter floor 5.14-5.75), while simultaneously matching all 14 independent O VI doublet ratios R with chi2_R/14 = 0.44-0.70 (0.41-0.60 nonlinear Coulomb). These LOS fits give O5+ T_perp = 87-243 MK across 2.10-3.07 R_sun (169-180 MK at 2.56 R_sun, 214-243 MK at 3.07 R_sun; 163-177 and 199-223 MK nonlinear Coulomb), R_T = 3.5-10.3, and u_O5+/u_p = 1.20-1.25 (2.10 R_sun), 1.61-1.70 (2.56 R_sun), and 2.02-2.21 (3.07 R_sun, u = 418-458 km/s). For non-resonant stochastic heating alone (Model D; Chandran 2010; Johnston, Squire & Meyrand 2025), we withdraw the earlier unconditional falsification: the failure on V_1/e and R (chi2_V/13 = 330.6, chi2_R/14 = 211.8 nominal; 290.2 and 190.1 at 2x amplitude) is strictly conditional on the supergranular/Goldreich-Sridhar closure (L_perp,b = 30 Mm, exponent a = 1/3). Switching to Chandran (2010)'s L_perp,b = 5e3 km and a = 1/4 on the same Model C undamped WKB wave profile lowers chi2_V/13 to 37.3 (chi2_R/14 = 9.4) at nominal amplitude and to 17.5 (chi2_R/14 = 1.9; minimum 17.2/2.2 at 1.18x; 15.3/1.6 at 1.15x and 16.9/0.93 at 1.20x with nonlinear Coulomb; 11.7/2.0 with outward-wave differential-drift factor 1 - Delta u_i/v_A) at stoch_du_scale = 1.20, reaching chi2_R/14 = 0.57 (chi2_V/13 = 36.9) at 1.35x; across four literature (c1, c2) sets, optimizing stoch_du_scale (1.18-1.60) yields chi2_V/13 = 17.1-19.4 and chi2_R/14 = 1.7-2.6 (with higher T_perp = 258-295 MK than PCWs at similar u because a_QL,par = 0), while replacing undamped WKB with Chandran (2010) Eq. (5)'s reflection-damped delta_v0(r) reaches the scatter floor (chi2_V/13 = 5.6 [5.8 consistent LOS v_wave, 6.0 with 1 - Delta u_i/v_A], chi2_R/14 = 0.83 at 1.10x). In the corrected CGL momentum balance (including the outward parallel pressure gradient), isotropic ions can satisfy local balance (47.0 MK at 2.5 R_sun in Model C for constant T_par; R_T = 5 gives 66.2 MK), withdrawing the earlier mirror-only strict lower bounds.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Boldyrev, S. (2006), PRL 96, 115002
- Chandran, B. D. G. (2010), ApJ 720, 548, arXiv:1006.3473, https://arxiv.org/abs/1006.3473
- Chandran, B. D. G., Li, B., Rogers, B. N., Quataert, E., & Germaschewski, K. (2010), ApJ 720, 503, arXiv:1001.2069, https://arxiv.org/abs/1001.2069
- Cranmer, S. R., Panasyuk, A. V., & Kohl, J. L. (2008), ApJ 678, 1480, arXiv:0802.0144, https://arxiv.org/abs/0802.0144
- Cranmer, S. R. (2009), Living Reviews in Solar Physics 6, 3, arXiv:0909.2847, https://arxiv.org/abs/0909.2847
- Erdélyi, R., Damé, L., Fludra, A., Mathioudakis, M., et al. (2022), Experimental Astronomy, doi:10.1007/s10686-022-09831-2, https://doi.org/10.1007/s10686-022-09831-2
- Gabriel, A. H., Bely-Dubau, F., & Lemaire, P. (2003), ApJ 589, 623
- Johnston, Z., Squire, J., & Meyrand, R. (2025), arXiv:2409.07015, https://arxiv.org/abs/2409.07015
- Klein, K. G., & Chandran, B. D. G. (2016), ApJ 820, 47
- Noci, G., Kohl, J. L., & Withbroe, G. L. (1987), ApJ 315, 706
- Yerger, E. L., Chandran, B. D. G., David, V., Bowen, T. A., & Bale, S. D. (2026), arXiv:2605.25117, https://arxiv.org/abs/2605.25117
- Zhang, M. F., Yerger, E. L., Kunz, M. W., & Squire, J. (2026), arXiv:2606.06340, https://arxiv.org/abs/2606.06340
