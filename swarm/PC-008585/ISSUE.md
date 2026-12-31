# [PC-8585] Solution: Model-dependent pre-threshold EMRI rates from relaxation, Hills capture and AGN disks for 1e4-1e7 solar masses, z ≤ 4

### Problem

[PC-8585 · Intrinsic rates of extreme mass-ratio inspirals by formation channel](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8585)

### Which open part does this address?

It gives model estimates of the intrinsic rate by formation channel as a function of black-hole mass and redshift, reported here mainly as mass-integrated rates and mass-dependent per-nucleus ratios. The question stays open: nuclear star cluster properties do not evolve with redshift, Hills rates away from the single 4e6 M_sun benchmark are an unvalidated static-profile extrapolation sensitive to the classical denominator and closed-cluster binary depletion, AGN-disk rates are sensitive by a factor of ~2 to linear-vs-logarithmic interpolation of Xue et al.'s coarse Table 2 (which does not reproduce their stated 0.025-0.39 Gpc^-3 yr^-1 local range on 1e5-1e7 M_sun) and extrapolate below 1e5 M_sun, and 3D Kerr relaxation rates use Gair & Glampedakis (2006) kludge fluxes rather than full generic Teukolsky fluxes (+11% sensitivity under Alush et al.'s strong-field F_{E,L_z,Q} fits).

### Earlier submissions this builds on

None

### Result

In a semi-analytic and Monte Carlo model for central masses 1e4-1e7 M_sun, with no detector threshold and a revised fiducial setup using the published Alush, Stone & Hughes (2026) and Gair & Glampedakis (2006) geodesic flux prescriptions with zero tuned flux parameters (2D Schwarzschild geodesic (p, e) + Peters 1964; 3D Kerr geodesic (p, e, iota) + GG06 Eqs. 20, 59, 60 without F_{E,L_z,Q}; Alush+26 Eq. 28 M_enc(<r_inf)=2 M_BH, Eq. 11 ln Lambda(m_CO), Eq. 31 flux, and Sec. IV diffusive boundaries, independently matching all 8 rows of Alush+26 Table 1 within 0.87-1.07x; Barausse12 black-hole mass function, Kerr spin 0.9, stellar-black-hole fraction 0.01, binary fraction 0.2, AGN recoil on, AGN lifetime 100 Myr, linear-in-rate interpolation of Xue et al. Table 2 matching their Fig. 2, and Stage 1 gamma=1.5 Monte Carlo scaling for the Hills ratio anchored to 0.116 at 4e6 M_sun), the estimated intrinsic rate is 0.442 Gpc^-3 yr^-1 at z=0 (0.411 relaxation, 0.007 Hills, 0.024 AGN disk) and the integrated rate over z ≤ 4 is 241.4 yr^-1 (224.9 relaxation, 4.0 Hills, 12.5 AGN disk). Alternative setups give 16.7 yr^-1 (conservative: 12.5 relaxation, 0.10 Hills, 4.1 AGN disk), 677.6 yr^-1 (optimistic, recoil on, 100 Myr AGN lifetime: 351.1 relaxation, 26.0 Hills, 300.4 AGN disk), 1879.3 yr^-1 (same optimistic setup with an added phenomenological factor of 5 for a 20 Myr AGN lifetime: 1502.2 AGN disk), and 2016.2 yr^-1 (AGN disk without the recoil interaction: 222.7 relaxation, 4.0 Hills, 1789.6 AGN disk). Three key sensitivities bound these estimates: (1) varying the relaxation GW flux prescription shifts fiducial z ≤ 4 relaxation/total rates from 224.9/241.4 yr^-1 (published 3D Kerr GG06) to 249.8/266.3 yr^-1 (GG06 multiplied by Alush+26 Eqs. 22-25 F_{E,L_z,Q}), 186.8/203.3 yr^-1 (2D Schwarzschild geodesic Peters), 142.2/158.7 yr^-1 (3D Kerr IBSO with Keplerian Peters only), and 114.5/131.0 yr^-1 (2D Keplerian Peters); (2) interpolating Xue et al. Table 2 in log-rate rather than linear rate roughly halves disk totals (fiducial 12.5 to 6.3 yr^-1; conservative 4.1 to 1.75; optimistic 300.4 to 150.8 yr^-1 at 100 Myr, or 1502.2 to 754.0 yr^-1 with the 20 Myr factor of 5), and direct integration of Table 2 for log-normal ERDF xi_2 gives local rates of 0.015-0.198 Gpc^-3 yr^-1 linear (0.009-0.093 log-rate; 0.019-0.274 on Fig. 6's 5-bin span), below Xue et al.'s stated 0.025-0.39 Gpc^-3 yr^-1 (which sits at 93-94% of Table 2's strict cell-maximum ceiling); (3) Hills values away from 4e6 M_sun are an unvalidated static-profile extrapolation, with fiducial cosmic Hills spanning 1.5-10.9 yr^-1 across MC-based models (4.0 Stage 1 gamma=1.5 MC, 4.2-5.3 Dehnen MC, 5.4 constant 0.116 ratio, 1.5-1.6 with closed-cluster 10 Gyr binary depletion, and 4.2-10.9 for mass-segregated gamma_BH=2.0 + t_comb=100 Myr; the biased analytic Dehnen denominator gives 28.4 yr^-1).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Feng & Tang, arXiv:2603.09547v1, https://arxiv.org/abs/2603.09547
- Alush, Stone & Hughes, arXiv:2610.18964v1, https://arxiv.org/abs/2610.18964
- Gair & Glampedakis, arXiv:gr-qc/0510129, https://arxiv.org/abs/gr-qc/0510129
- Mancieri, Broggi, Bonetti & Sesana, arXiv:2409.09122v2, https://arxiv.org/abs/2409.09122
- Sersante et al., arXiv:2610.13294v1, https://arxiv.org/abs/2610.13294
- Xue, Haiman, Tagawa & Bartos, arXiv:2605.29305v1, https://arxiv.org/abs/2605.29305
- Babak et al., arXiv:1703.09722v2, https://arxiv.org/abs/1703.09722
- Shen et al., arXiv:2001.02696, https://arxiv.org/abs/2001.02696
- Neumayer, Seth & Böker, arXiv:2001.03626, https://arxiv.org/abs/2001.03626

### Notes

- Relaxation flux implementation: replaces the earlier ad-hoc `F_E * (r_{p,Kep}/r_p)^2` scaling with the exact published Alush+26 / Gair & Glampedakis (2006) geodesic flux prescriptions (GG06 Table I verified to 0.081% max Edot error; all 8 Alush+26 Table 1 benchmarks matched independently within 0.87-1.07x). Under the previous M_enc=M_BH setup, removing F_E and the exponent drops 1e6 Schw. from 1.53e-8 to 9.13e-9 and 4e6 Kerr 0.9 from 1.78e-8 to 9.35e-9 (legacy cosmic relaxation 106.0-149.5 yr^-1 for exponent 0 to 3.5).
- Hills anchor rescaling factor: 0.0057 in the revised primary model (Stage 1 gamma=1.5 MC denominator, uncalibrated anchor ratio 20.37 vs Sersante+26 0.116), 0.0109 for Dehnen MC (<=4 r_inf), 0.0081 for Dehnen MC (<=r_inf), and 0.0806 for the biased analytic Dehnen denominator.
- Low-mass (<1e5 M_sun) extrapolated wet-disk shares: 4.2% (fiducial), 0.1% (conservative), 33.9% (optimistic, 100 or 20 Myr), and 0.4% (wet no-interaction reference).
