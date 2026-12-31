# [PC-1369] Solution: Single-minimum predictors of double wells and site-conditioned hop direction in a polydisperse soft-sphere glass, with a limit on predicting splittings

### Problem

[PC-1369 · Microscopic and anharmonic relationship between soft quasi-localized vibrational modes and tunneling two-level systems in glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1369)

### Which open part does this address?

Addresses numerically, in one model glass, the localization of double-well regions from one minimum and the estimation of the direction and size of the displacement conditioned on the main-mover atom $a_1$ (the largest-moving atom between the two minima), tested against independently found double wells and their splittings. Still open: predicting the splittings, fully blind single-vector direction and magnitude prediction without being given the largest-mover atom $a_1$, and tests in other glass models.

### Earlier submissions this builds on

None

### Result

In the 3D non-additive polydisperse soft-sphere glass (69 glasses, 53,000 atoms, N=500-1500, three preparation temperatures, 300 unique double wells, 17 near-threshold S1 TLS; complete atoms, dws, neb_conv, and N=1000 first_min_sel tables bundled under data/), relaxed local cage stiffness at one minimum ranks double-well sites with ROC-AUC 0.934 [0.923, 0.947] at N=1000. Conditioned on the largest-moving atom between the two minima, a_1 = argmax_i |r_{B,i} - r_{A,i}| (zero directional/energy/barrier information from r_B and zero r_AB vector selection), a static Schur dipole response at a_1 has median 3N overlap 0.809 [0.776, 0.835] with the displacement to the second minimum, rising to 0.838 [0.776, 0.870] under a zero-parameter first-minimum anchor rule (0.834 [0.777, 0.871] under a 5-fold LGO CV stiffness-ratio rule). Without knowing a_1, all nine tested unconditioned single-vector first-minimum selection rules stay at median overlap <= 0.096 (0.037-0.096), whereas blind-seeded K=45 libraries provide candidate coverage (maximum overlap with r_AB, not prediction) of 0.510 (cubic) and 0.762 (hybrid), and site-conditioned best-of-three coverage at a_1 is 0.853. At N=1000, cross-validated ridge regression conditioned on a_1 predicts the displacement magnitude with median relative error 29.9% (log-R² 0.358; gradient boosting 28.1%, log-R² 0.378) but the Ar tunneling splitting only with log-R² 0.025.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Khomenko, Reichman, Zamponi, Phys. Rev. Mater. 5, 055602 (2021), arXiv:2012.07998, https://arxiv.org/abs/2012.07998
- Mocanu et al., J. Chem. Phys. (2023), arXiv:2209.09579, https://arxiv.org/abs/2209.09579
- Ciarella et al., Nat. Commun. 14, 4229 (2023), arXiv:2212.05582, https://arxiv.org/abs/2212.05582
- Leoni et al., J. Chem. Phys. (2026), arXiv:2605.02679, https://arxiv.org/abs/2605.02679
- Cang & Wang (2026), arXiv:2612.13895, https://arxiv.org/abs/2612.13895

### Notes

- Bundled 69-glass dataset under `data/` (24 `.csv.gz` files, 2.78 MB): 53,000 atoms across $N \in \{500, 1000, 1500\}$ and $T_f \in \{0.092, 0.070, 0.062\}$, 300 strictly unique single-barrier double wells, 17 near-threshold $S_1$ TLS (chord; 20 harmonic; 3 strict Ar TLS, 2 strict NiP TLS); site-conditioned $N=1000$ 5-fold LGO CV magnitude MRE `29.9%` Ridge / `28.1%` HistGB ($\log$-$R^2 = 0.358 / 0.378$) and Ar splitting $\log$-$R^2 = 0.025$.
- Coverage vs prediction: `K=45` blind-seeded library overlaps at $N=1000$ (`0.762` hybrid, `0.720` Schur, `0.551` quartic, `0.510` cubic; `0.706` all-$N$ $S_1$ TLS hybrid) and site-conditioned best-of-three (`0.853`, `0.761` $S_1$ TLS) are post-hoc coverage (maximum overlap with $\mathbf{r}_{AB}$), not blind prediction. Unconditioned single-vector first-minimum selection rules all give median overlap $\le 0.096$, while site-conditioned single-vector predictors at the largest mover $a_1 = \arg\max_i |\mathbf{r}_{B,i} - \mathbf{r}_{A,i}|$ give `0.809` (Schur $\mathbf{u}_{a_1}^{\rm loc}$), `0.768` (cubic $\hat{\boldsymbol{\pi}}_{a_1}^{(3)}$), `0.838` (zero-parameter first-minimum anchor rule), and `0.834` (5-fold LGO CV stiffness-ratio rule).
- Single-core reproduction: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_pc001369.py`.
