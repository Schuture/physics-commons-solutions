# [PC-3710] Solution: Gauge-covariant SL(3,C) complex Langevin kernels for finite-density lattice QCD: construction and finite-time small-lattice tests

### Problem

[PC-3710 · Gauge-covariant complex Langevin kernels for cold finite-density lattice QCD](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3710)

### Which open part does this address?

Addresses the analytic construction of two nonconstant holomorphic gauge-covariant kernel families on SL(3,C) link variables, their transformation law, Itô divergence, and gauge covariance of the modified holomorphic generator away from det M = 0, together with finite-time small-lattice tests and boundary-term / Schwinger–Dyson diagnostics targeting a low-temperature regime (without independently locating the thermal crossover). Still open: establishing equilibration, long-time stability, and correct stationary averages at real chemical potential (including μa = 0.30, where none of the tested evolutions reaches a verified stationary window), control of autocorrelation, discretization, phase-reweighting uncertainties and drift poles near det M = 0, demonstrated improvement over unkernelled complex Langevin, continuum and thermodynamic limits, physical quark content, and a sufficiency test against unwanted Schwinger–Dyson solutions.

### Earlier submissions this builds on

None

### Result

Two families of nonconstant holomorphic noise factors, polynomial in the links and their inverses (a scalar h_X·I_8 and a non-scalar adjoint d^{abc}/f^{abc} 8x8 family), are given for SU(3) with the law H_X[U^g] = Ad(g_x) H_X[U] Ad(g_x)^T and K_X = H_X H_X^T, with a covariant Itô divergence and a proof that the holomorphic generator maps gauge-invariant holomorphic observables to gauge-invariant quantities away from det M = 0.

In N_f=4 unimproved staggered QCD on 4^4 at beta=4.8, m_q a=0.1, μa=0.30 (10 cooling sweeps, RK2 step ε=0.002), equilibration, long-time stability, and correct stationary averages are not established for any of the tested evolutions. In the archived two-seed runs (production times T=2.0-2.4, unitarity norms rising across all six windows with last-to-first-sixth ratios 9.47-24.47), the archived `sc_codd` and `sc_poly` runs came from the old scalar RK2 update with fixed +1 auxiliary signs (`rk2-legacy`): `none` gives P=0.4035±0.0015, condensate 1.2424±0.0041, n_q=0.0099±0.0025; `adj` gives P=0.4041±0.0002, 1.2256±0.0103, 0.0168±0.0089; legacy `sc_codd` gives P=0.4033±0.0077, 1.2581±0.0192, 0.0104±0.0033; legacy `sc_poly` gives P=0.4018±0.0141 (incompatible runs 0.3877 and 0.4160), 1.2417±0.0362, 0.0161±0.0013; and unkernelled ε=5e-4 (T=0.4) gives P=0.4007±0.0014, 1.2699±0.0073, 0.0091±0.0050. Against the originally tabulated 84-row real-component phase-reweighting reference (P=0.4082±0.0017, condensate 1.2032±0.0083, n_q=0.0092±0.0041), the condensate excesses for `none`, legacy `sc_codd`, and ε=5e-4 are +4.2, +2.6, and +6.0 combined quoted scales (descriptive ratios without calibrated significance). Restoring omitted imaginary parts on the same 84 HMC rows shifts the full-complex reference to P=0.4089±0.0018, condensate 1.2192±0.0109, n_q=0.0092±0.0041 (ratios +1.99, +1.76, +3.86); all 90 rows give P=0.4087±0.0019, 1.2200±0.0113, 0.0102±0.0042.

With the scalar RK2 auxiliary-sign error corrected (matching the equivalent diagonal adjoint step to 3.68e-16), longer T=4.8 post-cut trajectories from distinct SU(3) starts A (P_0=0.4108) and B (P_0=0.3801) give (six-block scales): corrected `sc_poly` P=0.4096±0.0025, condensate 1.1925±0.0194, n_q=0.0178±0.0032 (A) and P=0.3984±0.0034, 1.2655±0.0225, 0.0136±0.0045 (B), with condensates falling across 2.4-unit halves (1.2207→1.1644 in A; 1.3007→1.2302 in B) and rising unitarity norms (0.0010→0.0682 in A; 0.0013→0.0663 in B); corrected `sc_codd` P=0.4093±0.0020, condensate 1.2206±0.0056, n_q=0.0173±0.0058 (A) and P=0.3977±0.0028, 1.2304±0.0196, 0.0197±0.0112 (B), with persistent plaquette separation, rising unitarity norms (0.0018→0.0709 in A; 0.0017→0.1784, max 0.2695 in B), and growing late-time fermion generator residuals (L_K pbp = +2.20±1.22 in A, +5.11±2.38 in B). Neither corrected scalar kernel establishes stationarity.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Mandl, Seiler and Sexty (2025), arXiv:2512.14153v1, https://arxiv.org/abs/2512.14153v1
- Mandl, Sexty and Unterhuber (2026), Phys. Rev. D 114, L091501, arXiv:2604.19649v2, https://arxiv.org/abs/2604.19649v2
- Aarts and Sexty (2026), arXiv:2604.24290v2, https://arxiv.org/abs/2604.24290v2
- Boguslavski, Hotzy and Müller (2026), arXiv:2610.37800v1, https://arxiv.org/abs/2610.37800v1
