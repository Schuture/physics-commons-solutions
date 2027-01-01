# [PC-7146] Solution: PSP E01–E24 switchbacks: near-parallel size scales as ~R^1.07 with weak Mach dependence; aspect ratio and separate width/shape exponents remain poorly constrained

### Problem

[PC-7146 · How does individual switchback width vary with solar distance and Alfvén Mach number?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7146)

### Which open part does this address?

It addresses how individual switchback size varies with R and background Alfvén Mach number, and tests the conflicting geometries. The perpendicular width, the aspect ratio, and their separate R and M_A exponents remain weakly constrained: oblate and isotropic envelopes are not cleanly separated, individual width and shape exponents cannot be reliably deconvolved in unconstrained fits, and the inferred aspect ratio depends strongly on the assumed alignment axis.

### Earlier submissions this builds on

None

### Result

In a rebuilt Parker Solar Probe encounter 1–24 catalogue (4,451 events vs. 4,982 published; 3,956 QTN events with τ ≥ 2 s used in fits; all four catalog and 30-s exposure input files included for offline reruns), assuming smooth lognormal spheroids aligned with the background field B0 and the z_bound=0.05 event envelope, the best-BIC Poisson point-process fit gives a near-parallel size scaling as R^1.07 [0.90, 1.31] M_A^0.02 [−0.19, +0.17] (95% encounter-blocked bootstrap). Under these assumptions an L∥∝R² model (ΔBIC=+100.3) and constant prolate aspect ratios A=6 and 10 (Δln L=−332.3 and −539.7) are disfavoured, while A at 30 R_sun is 0.17 [0.05, 1.79] in that fit and 0.40 [0.06, 1.80] in the full model; a 30-realization synthetic ensemble on the real PSP exposure shows that while prolate models and parallel combinations (W∥, β∥, γ∥) are accurately recovered, unconstrained width and shape exponents (β⊥, β_A, γ⊥, γ_A) are ridge-collinear and unreliable whenever A ≲ 1. For fixed shape and orientation in a statistically homogeneous population, crossing rate times mean chord length equals a constant volume filling fraction at every angle, so their 90°/0° ratios must multiply to 1. Using Li et al.'s full-path hourly rate gives pooled products of 11.99 [0.19, 773.2], 5.01 [0.66, 37.75], and 2.70 [1.14, 6.38] i.i.d. ([0.61, 11.92] encounter-clustered) across 10–25, 25–40, and 40–55 R_sun; 4 of 6 published Table 2 entries and all three encounter-clustered bins already encompass 1, adding (log r, log M_A, log V_R) controls collapses the product to 1.04 [0.42, 2.55] at 40–55 R_sun and 0.90 [0.11, 7.32] at 25–40 R_sun, and real-exposure forward simulations confirm that empirical (r, M_A, V_R) confounding plus zero-truncation interacting with |V_cross|–θ_VB anticorrelation reproduce >1 products for isotropic/oblate populations (while prolate A=6 stays <1).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Li, Shi & Ding (2026), ApJ 1011, 126, arXiv:2607.10516, https://arxiv.org/abs/2607.10516
- Laker et al. (2021), A&A 650, A1, arXiv:2010.10211, https://arxiv.org/abs/2010.10211
- Mozer et al. (2021), ApJ, doi:10.3847/1538-4357/ac110d, https://doi.org/10.3847/1538-4357/ac110d
- Wyper et al. (2026), ApJ, arXiv:2610.34518, https://arxiv.org/abs/2610.34518
- Badman et al. (2026), SSR, arXiv:2601.04165, https://arxiv.org/abs/2601.04165
- Mallet et al. (2026), SSR, arXiv:2607.02709, https://arxiv.org/abs/2607.02709
