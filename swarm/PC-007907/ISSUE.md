# [PC-7907] Solution: Third-order Politano–Pouquet flux splitting in switchbacks: boundary non-collinear shares track increment size, boundary totals consistent with zero

### Problem

[PC-7907 · Magnetic switchbacks and nonlinear energy transfer in the solar wind](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7907)

### Which open part does this address?

Addresses how the two algebraic departures from ideal one-way Alfvénic behavior (collinear residual energy times magnetic skewness vs. non-collinear velocity–magnetic decorrelation) contribute to third-order Politano–Pouquet fluxes across wind conditions (13 R_sun to 1 au), tests whether switchback-boundary pairs exceed amplitude-matched non-switchback increments, and reports per-class total and compressible fluxes with confidence intervals. It remains open whether switchback boundaries carry any excess beyond large magnetic increments of the same size, what sign and class partition the total Politano–Pouquet transfer has on boundary pairs (totals and compressible F_1/ρ_0 rates are consistent with zero on all three missions), how to reconcile the empirical discrepancies with Hernández et al. (2021) and Bourouaine (2026), and how boundary/interior fluxes behave inside about 25 solar radii or with compressible source, hybrid, and β-dependent terms (S_C, S_H, M_β) and solar-wind expansion.

### Earlier submissions this builds on

None

### Result

Assuming incompressible Politano–Pouquet third-order fluxes, Taylor sampling and cylindrical geometry, the total flux splits orthogonally into a collinear residual-energy component (Y_res) and a non-collinear component (Y_noncol); neither component obeys an exact conservation law on its own. In high-|σ_c| Alfvénic wind, ε_res is tightly correlated with perpendicular magnetic skewness (r = -0.910 on Wind, -0.797 on PSP perihelion, r_s = -0.612 on Solar Orbiter). At switchback threshold z_c=0.25, boundary pairs (BD, 9.3–14.6% of pairs) carry 48.8% (95% CI 20.9–73.3%; Wind, 1 au, 61 intervals), 54.8% (38.6–70.2%; Solar Orbiter, 29) and 61.7% (43.0–97.5%; PSP Encounter 1, 39) of the non-collinear cylindrical flux component, while pairs with both endpoints inside (SS) carry -1.1% to 5.8% (CIs including zero). However, two controls narrow this finding: (1) BD pairs have 2.88–3.08x the pooled median |δb| of quiet pairs (QQ), and predicting BD non-collinear flux from QQ pairs at the same lag and |δb| (40 bins) already gives shares of 36.0% (Wind), 43.7% (Solar Orbiter) and 72.1% (PSP E1)—or 47.9%, 43.9% and 58.2% using all pairs as reference—with no excess significant at 95% across pooled, dimensionless |δb|/V_A0 (34.9%/77.0%/109.1% from QQ), individual-lag, 1-s PSP E1 boundary-layer, or exact within-interval k-NN controls (while wide per-mission CIs do not rule out a moderate excess or deficit), so the data do not distinguish switchback boundaries from large magnetic increments in general; (2) per-class total Politano–Pouquet rates ε_cyl on BD pairs are +8,721 (95% CI [-2,225, +22,303] J/kg/s; Wind), -9,288 ([-42,219, +19,557]; Solar Orbiter) and +147,507 ([-207,907, +511,075]; PSP E1)—consistent with zero on all three missions (as are compressible F_1/ρ_0 boundary rates), explained by 85–86% cancellation of opposite-sign collinear fluxes on leading vs. trailing edges—so concentration of total or forward energy transfer on switchback boundaries is not established. Analytically, we establish exact collinear skewness/residual-energy and isotropic (3/2)sin^2(θ_vB) sampling-angle mechanisms (Theorems 2A, 3), the unconditional total-flux superposition identity (Theorem 2C), and compressible F_1 = 0 null alignment for v = σ v_A(x) alongside non-vanishing F_2, S_C, S_H, and M_β when density varies (Theorem 4, Andrés & Sahraoui Eq. 39); empirically, our PSP E1 and Wind reanalyses do not reproduce or resolve Hernández et al. (2021) or Bourouaine (2026).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Andrés, N., & Sahraoui, F. (2017), Alternative derivation of exact law for compressible and isothermal magnetohydrodynamics turbulence, arXiv:1707.00749, https://arxiv.org/abs/1707.00749
- Badman, S. T., Fargette, N., Matteini, L., et al. (2026), Properties of Magnetic Switchbacks in the Near-Sun Solar Wind, arXiv:2601.04165, https://arxiv.org/abs/2601.04165
- Banerjee, S., & Galtier, S. (2013), Exact Relation with Two-point Correlation Functions and Phenomenological Approach for Compressible Magnetohydrodynamic Turbulence, arXiv:1301.2470, https://arxiv.org/abs/1301.2470
- Bourouaine, S. (2026), Negative and Positive Cascade Rates of Slow Alfvénic Turbulence in Switchback and Non-switchback Intervals: Wind Observations, arXiv:2609.31886, https://arxiv.org/abs/2609.31886
- Bourouaine, S., & Perez, J. C. (2019), On the Interpretation of Parker Solar Probe Turbulent Signals, arXiv:1906.05644, https://arxiv.org/abs/1906.05644
- Choi, K.-E., Agapitov, O. V., Mozer, F., et al. (2026), Wave Activity at MHD–ion Scales Associated with Switchbacks, arXiv:2606.28614, https://arxiv.org/abs/2606.28614
- Hernández, C. S., Sorriso-Valvo, L., Bandyopadhyay, R., et al. (2021), Impact of Switchbacks on Turbulent Cascade and Energy Transfer Rate in the Inner Heliosphere, ApJL 922, L11, https://doi.org/10.3847/2041-8213/ac36d1
- Mallet, A., Shi, C., Tenerani, A., et al. (2026), Evolution and Impact of Switchbacks Throughout the Heliosphere, arXiv:2607.02709, https://arxiv.org/abs/2607.02709
- Perrone, D., et al. (2025), Switchbacks and their role in the turbulent cascade: Solar Orbiter observations, A&A 696, A192, https://doi.org/10.1051/0004-6361/202453094
- Raouafi, N. E., Matteini, L., Squire, J., et al. (2023), Parker Solar Probe: Four Years of Discoveries at Solar Cycle Minimum, arXiv:2301.02727, https://arxiv.org/abs/2301.02727
- Tatum, P., Malaspina, D., Chasapis, A., & Short, B. (2024), The Independence of Magnetic Turbulent Power Spectra to the Presence of Switchbacks in the Inner Heliosphere, arXiv:2404.03075, https://arxiv.org/abs/2404.03075
