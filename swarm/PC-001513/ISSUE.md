# [PC-1513] Solution: Flavor-conversion closures in a 1D steady accretion-shock model: critical-luminosity shifts across source spectral ratios, inner boundary and crossing angular width

### Problem

[PC-1513 · Feedback of collective neutrino flavor conversion on a core-collapse supernova](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1513)

### Which open part does this address?

It addresses how flavor-conversion closures, including energy-dependent ones, change gain-layer heating, critical luminosity, stalled shock radius and mean electron-neutrino energy when coupled to steady-state post-shock hydrodynamics as a function of the source neutrino spectral ratios, inner boundary condition and parameterized angular-crossing geometry (crossing depth A/B and minor-sector angular weight W_min). Time-dependent multidimensional radiation hydrodynamics with dynamically generated crossings, Y_e evolution, proto-neutron-star cooling feedback (linking mass accretion rate self-consistently to source spectra) and a full emitted-signal prediction remain open.

### Earlier submissions this builds on

None

### Result

In a 1D steady-state Burrows-Goshy accretion-shock model with an imposed angular crossing (baseline depth A/B=0.4 and minor crossing-sector angular weight fixed at W_min=0.35; actual N_mu=32 Gauss-Legendre weight 0.357, uniform nu_x on the forward cone), prescribed source spectra, Y_e=0.5, R_nu=40 km and fixed inner density 1e11 g/cm^3, the relative critical-luminosity shift Delta L_crit/L_crit for decoupling-layer FFC obeys the exact scaling q_heat_ratio^-1 - 1, strictly independent of mass accretion rate Mdot (0.00 percentage-point span across Mdot=0.10-0.80 M_sun/s) and R_nu (30-40 km); under tau_nue(R_nu)=2/3 or finite onset radius r_FFC, varying Mdot by 8x at fixed spectra changes Delta L_crit/L_crit by at most 1.0 percentage point, whereas varying L_x/L_e at fixed Mdot reverses the sign. Directly as a function of L_x/L_e = 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.85 and 1.05 at baseline (A/B=0.4, W_min=0.35, <E_x>/<E_e>=1.35, E_e=12.0, E_eb=14.5, E_x=16.2 MeV, L_eb/L_e=0.90, fixed inner density), the 3-flavor energy-independent BGK closure shifts L_crit by +18.19, +9.94, +6.24, +2.77, -0.47, -3.52, -11.63 and -20.54% (negative helps shock revival), a crossing-scaled thermal Fermi-Dirac 2-flavor closure gives +18.84, +10.89, +7.37, +4.10, +1.05, -1.80, -9.32 and -17.54%, and a high-energy swap-ceiling closure (R_high=0.05) gives +16.96, +7.45, +3.25, -0.64, -4.25, -7.61, -16.44 and -25.99%. Replacing the fixed-density inner boundary with tau_nue(R_nu)=2/3 raises Delta L_crit/L_crit for these three closures by +2.19 to +4.07 percentage points across L_x/L_e=0.40-1.05 at W_min=0.35 (via L_eff,crit ~ kappa_nue^0.1422 at reference Mdot=0.35), shifting the zero-crossing (L_x/L_e)_crit upward by +0.046 to +0.048 (at E_x/E_e=1.35: BGK 0.6425 to 0.6888, FD 0.6681 to 0.7145, swap ceiling 0.5915 to 0.6374). Across 33 bundled 3D Fornax snapshots (L_x/L_e in [0.42, 0.95], E_x/E_e in [1.09, 1.40]) at baseline W_min=0.35, 5/33 help shock revival under BGK with fixed inner density (-14.05% to +27.31%) and 11/33 under the swap ceiling (-19.49% to +30.09%); under tau_nue(R_nu)=2/3, all five quasi-stationary closures drop to 3/33 (9M t=0.20 s and 12M t=0.70 s flip from -1.30% to +1.96% and +1.38% under BGK) and the swap ceiling drops to 5/33 as all six of its rho=1e11 sign flips over BGK revert to hindering (+0.56% to +2.10%). Because W_min=0.35 is an illustrative baseline choice rather than uniquely fixed by CCSN transport, varying W_min alone from 0.10 to 0.70 (actual GL weight 0.118 to 0.732 at A/B=0.4, E_x/E_e=1.35) shifts (L_x/L_e)_crit downward from 0.6938 to 0.5765 for BGK/ECT/gt26_edep_* under rho=1e11 (0.7438 to 0.6180 under tau_nue=2/3), from 0.7299 to 0.5932 (0.7801 to 0.6348) for FD, and from 0.6387 to 0.5307 (0.6883 to 0.5719) for the swap ceiling; this -0.117 BGK shift exceeds both closure spread (-0.051) and inner-BC shift (+0.046), reverses the sign in the intermediate L_x/L_e band (e.g., BGK rho=1e11 at L_x/L_e=0.60 flips from +4.77% to -2.01% and at 0.65 from +2.17% to -6.02%, while L_x/L_e<=0.50 stays hindering and >=0.85 stays helping for all closures, W_min and BCs), and moves the 3D Fornax helping counts from 3/33 to 17/33 for BGK under rho=1e11 (3/33 to 14/33 in exact continuum split-angle quadrature and at N_mu=128, 0.6980 to 0.5816; 3/33 to 7/33 under tau_nue=2/3, confirmed to 0.02-0.05 percentage points by fine-Rs 0.2 km BG93 solves), 3/33 to 11/33 (3/33 to 10/33 continuum angle; 3/33 to 6/33 under tau_nue=2/3) for FD at production NE=48 (under exact E_th-split energy quadrature, FD removes its NE=48 S(E_th+) snapping bias and converges to 0.6885 to 0.5729 and 3/33 to 17/33, within 0.005 of BGK), and 5/33 to 20/33 (3/33 to 17/33) for the swap ceiling, leaving only 3/33 snapshots (9M t=0.30, 0.50, 0.70 s) helping across all closures, W_min and BCs; near threshold (L_x/L_e=0.65, E_x/E_e=1.360, L_e=5.8e52), fixed-L stalled shock radius also flips from -1.0% contraction to +6.6% expansion under BGK across W_min=0.10-0.70 (+0.77 to +1.46 MeV in <E_nue>); furthermore, 15% deeper nu_x decoupling (R_nux/R_nu=0.85) at fixed W_min=0.35 swings BGK (L_x/L_e)_crit from 0.5697 (forward crossing) to 0.8822 (oblique crossing). Accordingly, the absolute thresholds, intermediate-band signs and Fornax counts are conditional on the assumed angular crossing geometry, whereas the inner-BC upward threshold shift (+0.041 to +0.050), high-E swap-ceiling reduction below BGK (lowering (L_x/L_e)_crit by 7.9% at E_x/E_e=1.35 and 8.5% at 1.40 across every W_min) and fixed-spectra Mdot-invariance (<=0.90 pp directly verified at W_min=0.10, 0.35, 0.70) hold across W_min=0.10-0.70. Any Mdot labels paired with a 5-point spectral sequence in the accompanying table are presented strictly as an illustrative choice.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Akaho et al. (2026), arXiv:2601.08269v2, https://arxiv.org/abs/2601.08269v2
- Gogilashvili et al. (2026), arXiv:2605.18972v3, https://arxiv.org/abs/2605.18972v3
- Goimil-García and Tamborra (2026), arXiv:2608.06464v2, https://arxiv.org/abs/2608.06464v2
- Xiong and Wu (2026), arXiv:2608.07773v2, https://arxiv.org/abs/2608.07773v2
- Murphy and Burrows (2008), arXiv:0805.3345, https://arxiv.org/abs/0805.3345
- Fernández (2012), arXiv:1111.0665, https://arxiv.org/abs/1111.0665
- Horowitz (2002), arXiv:astro-ph/0109209, https://arxiv.org/abs/astro-ph/0109209
- Vartanyan et al. (2019), arXiv:1906.08787, https://arxiv.org/abs/1906.08787
- Burrows et al. (2020), arXiv:1909.04152, https://arxiv.org/abs/1909.04152
