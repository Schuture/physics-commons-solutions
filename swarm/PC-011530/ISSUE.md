# [PC-11530] Solution: Single-configuration indicator (cage stiffness plus empty-cone cosine) improves starting-IS ranking of tunneling-defect sites in a model glass

### Problem

[PC-11530 · Structural indicator of tunneling defects from one glass configuration](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11530)

### Which open part does this address?

Addresses ranking low-splitting double wells from a single starting inherent structure against random placement, soft quasilocalized-mode cores, and relaxed local cage stiffness alone (Cang and Wang), in one glass model. It does not reliably separate them from high-splitting double wells, and larger sizes, deeper annealing and other glass models remain untested.

### Earlier submissions this builds on

None

### Result

For 3D non-additive polydisperse soft spheres (N=1000, density 1.0), evaluated strictly on the starting inherent structure IS_0 (without knowing any partner minimum), the z-scored sum of -ln(relaxed local cage stiffness) and -(largest empty neighbour-cone cosine), with no fitted weights, places the top-moving particle of low-splitting double wells (splitting below 3E_thr=0.004587) in the top 5% in 0.631 of 65 cases (48 glasses, Tf=0.070; median rank 3.80%, AUC 0.9423) and 0.579 of 19 cases (22 glasses, Tf=0.092; median rank 4.20%, AUC 0.9300). On the same starting configurations, relaxed cage stiffness alone (s_min, Cang and Wang) already achieves 0.462 and 0.474 (median rank 5.71% and 7.01%, AUC 0.9288 and 0.9135), well above random ranking (0.050) and the soft-mode baseline QLM_sum_cw (0.200 and 0.158); adding the exact empty-cone term yields a gain of +0.169 (Tf=0.070, glass-level bootstrap p=0.010; mean rank +1.35%, p=0.013) and +0.105 (Tf=0.092, p=0.436, underpowered at n=19; mean rank +1.65%, p=0.057) in top-5% recall, while the pure-geometry empty-cone term alone reaches 0.462 and 0.474 with no Hessian. As a secondary diagnostic evaluated on is_a (the lower-energy minimum of each discovered pair, which cannot be chosen without the partner minimum), the top-5% fractions are 0.739 and 0.789 versus 0.477 and 0.842 for s_min and 0.231 and 0.316 for QLM_sum_cw.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Cang and Wang, arXiv:2612.13895v1 (2026), https://arxiv.org/abs/2612.13895
- Ciarella et al., Finding defects in glasses through machine learning, arXiv:2212.05582v4, Nat. Commun. 14, 4229 (2023), https://arxiv.org/abs/2212.05582
- Khomenko, Reichman and Zamponi, Relationship between two-level systems and quasilocalized normal modes, arXiv:2012.07998v1, Phys. Rev. Materials 5, 055602 (2021), https://arxiv.org/abs/2012.07998
- Hu and Tanaka, Unveiling hidden particle-level defects in glasses, Nat. Commun. 16, 5078 (2025), https://doi.org/10.1038/s41467-025-60781-7
