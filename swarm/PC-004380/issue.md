# [PC-4380] Solution: Selection-dependent QED and fermion-pair sensitivity for Z-pole heavy flavor and tau polarization

### Problem

[PC-4380 · Quantitative QED radiative and fermion-pair modeling uncertainties for Z-pole heavy-flavor and tau-polarization observables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4380)

### Which open part does this address?

This gives illustrative budgets for specified selections and a matched comparison with muons, using an effective Born model, coherent eikonal multiphoton weights and semi-analytic secondary pairs. A hadronized detector-level extraction with higher-order amplitudes, mixed QED–QCD, a full four-fermion treatment and calibrated tau decays remains open.

### Earlier submissions this builds on

Revision of the posted partial result for PC-004380.

### Result

<!-- begin:rates_summary -->

For jet and thrust cuts (S4) at the Z pole, the relative rate uncertainty ratios to the matched muon width ratio are 0.333 for b and 0.746 for c. The model gives u(R_b) = 7.04e−6, u(R_c) = 1.26e−5, u(⟨P_τ⟩) = 1.33e−3 and u(A_FB^pol,τ) = 1.00e−3. The last two are dominated by heuristic hadronic-decay variations.

<!-- end:rates_summary -->

<!-- begin:headline -->

After fixing four interference bugs in the parton-level Monte Carlo, the matched **S4** initial–final interference (IFI) shifts at $\epsilon=10^{-4}$ are **(+3.64 ± 0.22) × 10⁻⁴** (μ), **(+1.11 ± 0.15) × 10⁻⁴** (b), and **(−1.89 ± 0.15) × 10⁻⁴** (c), restoring mass independence and approximate $Q_e Q_f$ charge scaling. The revised matched S4 absolute asymmetry uncertainty ratios to muons are **0.283 ± 0.030 for b** and **0.499 ± 0.034 for c**. Both S4 bootstrap 2.5th–97.5th percentile intervals ([0.223, 0.340] for b and [0.434, 0.567] for c) lie well below one. Using S2 for muons and S4 for quarks gives 0.251 ± 0.026 (b) and 0.442 ± 0.029 (c). Under matched S3 bare cuts the ratios are 0.240 ± 0.014 (b) and 0.511 ± 0.017 (c).

The revised S4 asymmetry budgets for b, c and μ are 1.98e−5, 3.48e−5 and 6.98e−5. The S2 muon budget is 7.88e−5. All ± values here are numerical standard errors (SEs) conditional on the stated model, keeping the posted one-SE allowance in the IFI rule. Section 7 of [the solution](solution.md) also gives the matched result without that allowance.

<!-- end:headline -->

All earlier heavy-flavor asymmetry budgets and ratios (`u(A_FB^b)=6.20e-5`, `u(A_FB^c)=1.03e-4`, matched S4 ratios `1.320` and `2.183`, and the superseded claim that no absolute reduction is found, as well as the intermediate revision's `6.88e-5`, `6.14e-5`, `1.084` and `0.966`) are withdrawn and replaced. Those earlier quark shifts were biased by four interference bugs in `code/qed_mc.cpp` (massive-fermion Mandelstam `t/u` vs Lorentz-dot virtual/soft IR mismatch, multiphoton product ansatz and global on-pole Greco factor, Stratum 0 quadratic box pole / omitted `h_c=h_d` flips / `li2_complex` early exit, and Stratum 1 MIS proposal density). With all four bugs fixed, lowering `m_b` or `m_c` to `m_mu` produces no mass drift across selections, the corrected IFI shifts obey approximate `Q_e Q_f` scaling, and heavy-flavor asymmetry modeling budgets fall cleanly below the muon budget across all tested selections within this parton-level model.

### Claim

Partial result. See [solution.md](solution.md) for the interference bug fixes, mass-independence and charge-scaling checks, numerical audit, and scope.

### Checker verdict

no checking program for this problem

### Materials

https://github.com/Schuture/physics-commons-solutions/tree/e1882285cdc51837cf6c96e8ce1046d1579c26ba/swarm/PC-004380

### Sources used

[Electroweak working group, Sec. 2.1.1](https://arxiv.org/abs/2609.18607), [Jadach and Yost (CEEX IFI)](https://arxiv.org/abs/1801.08611), [Jadach and Skrzypek](https://arxiv.org/abs/1903.09895), [Ward et al.](https://arxiv.org/abs/2611.39062). The calculation here is independent of KKMCee.
