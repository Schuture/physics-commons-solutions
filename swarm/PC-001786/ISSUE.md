# [PC-1786] Solution: Vacuum and instant dependence in effective kinetic-dominated LQC, with a bounce non-existence result for the ANA vacuum

### Problem

[PC-1786 · Physical selection of a vacuum for perturbations in bouncing loop quantum cosmology](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1786)

### Which open part does this address?

Addresses whether existing effective-LQC proposals (4th-order adiabatic, Agullo-Nelson-Ashtekar, Ashtekar-Gupt, NO-AHD) fix the perturbation state and instant, by quantifying their remaining non-existence or ambiguity. It does not derive a unique state from LQC or show that no selection principle exists; that question stays open.

### Earlier submissions this builds on

None

### Result

For a massless, minimally coupled mode (dressed-metric tensor) on the flat kinetic-dominated effective LQC bounce (a_B=1, k_B=sqrt(8πρ_c/3), ρ_c=0.41), in the IR-regulator limit μ→0, no isotropic quasi-free state, pure or mixed, has vanishing renormalized mode energy density and pressure at the bounce for any k=Kk_B>0: the required Ω_k=8K^5 k_B/(8K^4+12K^2+135) gives a radicand -27K^2(112K^2+585)k_B^2/(8K^4+12K^2+135)^2<0 (extended symbolically to all finite μ≥0 in verify_certificates.py). Numerically, on the same background for the linear-truncation 4th-order adiabatic vacuum over its natural continuous admissible set A_4(k) = {t_0 ∈ [-t(10^-3), t(10^-3)] : ω_k^2>0, (W_k^(2))^2>0, W_k^(4)>0} (without the extra W_{4,sq}>0 cut that does not enter the initial data), the phase-averaged power P_avg=1+2|β_k|^2 is unbounded (sup P_avg = +∞) in both approaches across all tabulated infrared modes — hybrid k/k_B ≤ 1.0 (below k_crit = 1.0288 k_B) and dressed k/k_B ≤ 3.0 (below the exact algebraic bounce root k_crit = 3.4926 k_B, with (W_k^(2))^2 > 0 intervening only in the narrow off-grid dressed band k/k_B ∈ (2.1770, 2.6250)) — because W_k^(4) crosses zero transversely while ω_k^2>0 and (W_k^(2))^2>0 (at k=0.2k_B: |t_0| = 0.156417 and 1.668355 in hybrid, and |t_0| = 2.131021 in dressed, with P_avg ∝ |t_0-t_edge|^-3 → +∞; dropping (W_k^(2))^2>0 leaves all 18 tabulated infima and suprema unchanged, and the square-root convention sqrt(W_{4,sq}) is likewise unbounded for k < 1.2945 k_B hybrid and k < 3.8100 k_B dressed). Only on the restricted set A_4^rest(k) = A_4(k) ∩ {W_{4,sq}>0} does the extra cut W_{4,sq}>0 stop the domain short of W_k^(4)=0 whenever |ε_2|<2 (since W_{4,sq}=0 ⇒ W_k^(4)/ω_k = (4-ε_2^2)/8), yielding finite restricted-set sup/inf ratios at k=0.2k_B of 7223.7 (hybrid, t_0→+0.148610^-) and 409.9 (dressed, t_0→-2.494984^-), while still remaining unbounded (+∞) at k=2k_B in the dressed metric (|t_0|=0.106353, ε_2>2). For the original Ashtekar-Gupt uncertainty ball (ρ/ρ_c≥10^-4) at k=0.2k_B, the phase-independent range is P_avg∈[1.00, 6.94] (hybrid) and [1.00, 16.55] (dressed); across all late-time evaluation phases (half a mode period), coherent-power max/min spans [16.38, 34.49] (hybrid) and [58.40, 223.72] (dressed), and carrying both tensor and scalar Mukhanov-Sasaki modes past horizon exit (k/(aH)=10^-2) on N_tot=75 inflationary backgrounds gives frozen max/min ratios of 17.74 tensor / 17.68 scalar (hybrid) and 83.82 tensor / 83.38 scalar (dressed) for quadratic inflation, and 20.84 tensor / 20.59 scalar (hybrid) and 106.99 tensor / 104.59 scalar (dressed) for Starobinsky inflation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- I. Agullo, W. Nelson, and A. Ashtekar, Preferred instantaneous vacuum for linear scalar fields in cosmological space-times, PRD 91, 064051 (2015), arXiv:1412.3524, https://arxiv.org/abs/1412.3524
- A. Ashtekar and B. Gupt, Initial conditions for cosmological perturbations, CQG 34, 035004 (2017), arXiv:1610.09424, https://arxiv.org/abs/1610.09424
- B. Elizaga Navascués, G. A. Mena Marugán, and S. Prado, Non-oscillating power spectra in Loop Quantum Cosmology, CQG 38, 035001 (2021), arXiv:2005.10194, https://arxiv.org/abs/2005.10194
- B. Elizaga Navascués, G. A. Mena Marugán, and S. Prado, Non-oscillating vacuum states and the quantum homogeneity and isotropy hypothesis in Loop Quantum Cosmology (2021), arXiv:2107.11054, https://arxiv.org/abs/2107.11054
- A. Alonso-Serrano, G. A. Mena Marugán, and A. Vicente-Becerril, Analytic Primordial Power Spectrum in the Dressed Metric Approach to Loop Quantum Cosmology and Thermodynamics of Spacetime, arXiv:2307.06813, https://arxiv.org/abs/2307.06813
- A. Guillén et al., Parametrization of the primordial power spectrum in loop quantum cosmology, PRD 113, 126026 (2026), arXiv:2605.14657, https://arxiv.org/abs/2605.14657
- A. Guillén, G. A. Mena Marugán, and A. Vicente-Becerril, Robustness of the primordial power spectrum in hybrid loop quantum cosmology to approximations near the bounce (2026), arXiv:2608.12181, https://arxiv.org/abs/2608.12181
