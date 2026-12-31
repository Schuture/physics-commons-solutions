# [PC-7886] Solution: Model forecast: dilepton yield plus polarization test for a broad rho/omega-like excitation above the chiral crossover

### Problem

[PC-7886 · Dilepton test for a broad rho-like excitation above the chiral crossover](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7886)

### Which open part does this address?

It addresses which feature of low-mass dilepton emission could separate such a contribution: the joint (M, pT) yield and polarization pattern, within this model and under a count- and correlated-systematics ALICE 3 covariance forecast. Identification in measured data stays open, as do full detector-simulation unfolding of correlated systematics and polarization acceptance, full 3+1D viscous hydrodynamics with an afterburner and pre-equilibrium emission, separate transverse and longitudinal NLO+LPM rates, and finite-momentum physical-mass lattice constraints.

### Earlier submissions this builds on

None

### Result

In a calibrated 2+1D isentropic fireball for central 5.02 TeV Pb-Pb, with an added rho/omega-like excitation (width 0.35 GeV, mass 0.775 GeV, strength 0.5 of the baseline spectral density at that mass, present for 155 < T < 465 MeV) constrained by positivity, the subtracted vector sum rule, unchanged conductivity and Euclidean correlator preservation, current ALICE data do not distinguish it from partonic plus hadronic radiation (chi2 1.280 vs 1.305, 7 bins). Using a unified 144x144 count- and correlated-systematics covariance model calibrated to the ALICE 3 Letter of Intent (arXiv:2211.02491, Tables 2-4 & Sec. 3.3.3; reproducing 6.0-8.0% propagated 1D dN/dM errors across 0.4-1.3 GeV outside omega/phi peaks) and ALICE Run 2 (arXiv:2308.16704, Fig. 5), propagated consistently to every 1D and 2D observable after marginalizing switching temperature (150-175 MeV), QGP and hadronic normalizations, hadronic width and freeze-out rho yield, 3 sigma distinguishability is NOT robustly reached for conservative isotropic spin-1 rho/omega emission: (1) ALICE Run 4 ITS3 (10 nb^-1, |eta_e|<0.8; profile delta chi2 = 2.68 [1.64 sigma]) and the published 1-year central (0-10%) ALICE 3 midrapidity benchmark (5.6 nb^-1, |eta_e|<0.8, LoI Sec. 3.3.3.1 Figs. 53-57; polarization statistics-limited at median sigma(lambda_theta) = 0.112; profile delta chi2 = 7.44 [2.73 sigma] for combined d2N/dMdpT + lambda_theta^HX, vs 6.57 for 2D yield and 4.76 for 1D dN/dM) stay well below 3 sigma; (2) keeping the published LoI Sec. 3.3.3.1 central acceptance (|eta_e|<0.8) and simulated S/B(M) scaled to the 6-year Run 5+6 Pb-Pb luminosity (35 nb^-1 as quoted in LoI Sec. 3.3.3.2; exact Table 2 value 33.6 nb^-1 gives 8.64; median sigma(lambda_theta) = 0.067 with a 0.03 acceptance systematic derived from single-electron efficiency tilts), conservative isotropic rho/omega reaches profile delta chi2 = 8.66 (2.94 sigma; 400-toy paired MC median 8.71 [2.95 sigma], P(>=3 sigma) = 46.5% vs 19.2% for 1D dN/dM; spanning 7.01-13.10 across correlation-kernel, background-bias and polarization-systematic variations, 23.11 in a zero-kernel low-rank physical factor model, and 7.28-9.04 across NLO polarization ansatz c_L in [0,2]), compared with 7.02 (2.65 sigma) for 2D d2N/dMdpT, 5.21 (2.28 sigma) for 1D dN/dM and 0.12 for T_eff(M) under the same covariance model (rising to 10.95 [3.31 sigma] for P-wave pi-pi and 14.46 [3.80 sigma] for in-medium L-split polarization; 3 coarse pT bins recover 91% of the 72-bin information at 7.85, masking omega/phi peaks retains 89% at 7.87, and HX delivers 3.6x larger polarization gain than CS); (3) an author extrapolation extending the full ALICE 3 barrel outer TOF+RICH acceptance (|eta_e|<1.75, Table 4 & Sec. 3.3.3.3; simulated in LoI Sec. 3.3.3.2 Figs. 58-59 only for semi-central 30-50% v2) to central 0-10% at 35 nb^-1 reaches only a marginal 9.07 (3.01 sigma) if LoI S/B(M) is optimistically held fixed, 8.69 (2.95 sigma) under a matched pair rapidity-gap cut |Delta eta_ee|<1.6 (MC S/B), and 7.90 (2.81 sigma) once uncut MC wide-eta combinatorial S/B degradation (0.73x at 0.70 GeV, 0.45x at 1.20 GeV) is included, while evaluating the published LoI Sec. 3.3.3.2 semi-central 30-50% configuration directly yields only 4.57 (2.14 sigma). On a common 1D-equivalent precision scale (sigma_1D at M = 0.70 GeV via Sigma_2D -> kappa^2 Sigma_2D for 6-year |eta_e|<0.8), 3 sigma (5 sigma) requires kappa = 0.99 / 5.95% (0.55 / 3.29%) for combined yield + HX polarization versus 0.87 / 5.22% for 2D yield and 0.71 / 4.27% for 1D dN/dM, while a 30% systematic reduction lifts isotropic 6-year |eta_e|<0.8 combined to 15.01 (3.87 sigma).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- L. Ya. Glozman, Prog. Part. Nucl. Phys. 131, 104049 (2023), arXiv:2209.10235, https://arxiv.org/abs/2209.10235
- F. Seck et al., PLB 850, 138477 (2024), arXiv:2309.03189, https://arxiv.org/abs/2309.03189
- Ghisoiu and Laine, arXiv:1407.7955, https://arxiv.org/abs/1407.7955
- Jackson and Laine, arXiv:1910.09567, https://arxiv.org/abs/1910.09567
- Ding et al., arXiv:1012.4963, https://arxiv.org/abs/1012.4963
- Ding, Kaczmarek, Meyer, PRD 94, 034504, arXiv:1604.06712, https://arxiv.org/abs/1604.06712
- Brandt et al., JHEP 03 (2016) 158, arXiv:1512.07249, https://arxiv.org/abs/1512.07249
- Speranza, Jaiswal, Friman, arXiv:1802.02479, https://arxiv.org/abs/1802.02479
- ALICE, arXiv:2308.16704, https://arxiv.org/abs/2308.16704
- ALICE, Letter of Intent for ALICE 3, CERN-LHCC-2022-009, arXiv:2211.02491, https://arxiv.org/abs/2211.02491
- R. Bailhache and H. Appelshäuser, ARNPS 75, 463 (2025), arXiv:2512.10597, https://arxiv.org/abs/2512.10597
- H. Gao, X.-Y. Wu, C. Gale, G. Jackson, S. Jeon, arXiv:2605.30180, https://arxiv.org/abs/2605.30180
- X.-Y. Wu et al., arXiv:2611.23506, https://arxiv.org/abs/2611.23506
