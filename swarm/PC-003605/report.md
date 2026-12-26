# PC-003605 revision report

## Result

The submission gives a partial answer for fixed-source absorption, dipoles and angular splitting. A sign test on a nonradiating space, with orthogonality and sufficient real-power slack, permits a global current to satisfy reactive balance at no objective cost. The sign alone does not determine tightness. A strict positivity condition below the crossing bounds the low-loss ratio at fixed size and discretization. For one fixed-loss slab, the reported stack absorbs 0.975403 in less than eight wavelengths, so vacuum padding gives $B_g/P<1.026$ at every allowed length of at least eight wavelengths.

* For a disk with radius $0.25\lambda$ and $\chi'=11$ the geometric reference order is one. The shell/global squared-error ratios at loss $10^{-3}$ are 1.012, 1.102 and 481.58 for target orders 2, 3 and 4 respectively. The large ratio belongs to the last example. The loss and cutoff sweeps do not establish a general local floor.
* For $\chi'=2,4,9$ and $\chi''=10^{-4}$ at 0.96 of the slab reference crossing, the matched pixel and global solutions give ratios of 27.59, 26.74 and 161.44. At 1.04 they give 768.76, 1,642.73 and 3,986.35. The TM square at side 0.6 wavelengths gives 17.59 after refinement, compared with 16.41 in the original table.
* The broadside strip of thickness $0.08\lambda$ with $\chi=4+10^{-4}i$ reaches a global value of 0.54006 at six wavelengths. The filtered reactive diagnostic changes sign between six and seven wavelengths or between eight and nine with a stricter filter. No long-strip local ratio is deduced.
* The two-sector spectral model exhibits inverse-square growth in the ratio. The real-space near-field scaling and persistence at large size are conjectural. For the total Purcell factor at fixed size the vacuum term and global real power rule out inverse-square divergence, as shown in Theorem 3. The earlier TE search depended on its starting point. For the $0.8\lambda$ square the three losses are $10^{-2},10^{-3},10^{-4}$. Correcting the mixed term in the negative log-determinant Hessian and matching lifted primal to dual values gives 26.71, 211.28 and 1,741.27 on the original 6 by 6 grid. At 12 by 12 the ratios are 33.15, 289.01 and 2,619.35. These are finite-matrix results.

## Reproduction

From the submission directory, `python3 verify_revision.py` checks stored numerical witnesses without running the optimizers. It uses independent Bessel or Hankel matrices, two plane waves for the slab, an exponential kernel for the spectral calculation and layer transfer matrices for the stack. It checks feasibility and objective consistency in floating point. The separate format checker, `python3 check.py submission` from the parent directory, tests the presence and format of the deliverables.

The tested Python version is 3.10.19. Package versions appear in `requirements.txt`. From the directory containing `solution.md`, retain the supplied original comparison data under `data/` and run the following commands to regenerate the review results.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 review_checks.py
python3 slab_duals.py
python3 absorption_lifts.py
python3 te_checks.py
python3 verify_revision.py
python3 make_figures.py
```

The three older benchmark drivers described in §6 of `solution.md` reproduce the earlier searches separately. Their iteration is retained for comparison in `solve_posted_dual`. The numerical revision concentrates on the requested cases. Solver starts, precision and the grid affect the estimated bounds. The replay checks a specified finite problem, without controlling its continuum error.

## Checks performed

Regenerating the eight `review_*.json` files and both figures from the supplied base data in a separate copy produced byte-identical files. The independent replay passed. The maximum relative primal–dual discrepancies were below $4\times10^{-11}$ for the disk errors, $2\times10^{-8}$ for the slab and TM square pixel lifts, $1.1\times10^{-7}$ for the TE pairs and $10^{-4}$ for the strip. The format checker reported `format ok`. These comparisons use the same discretizations as the calculations. They do not quantify mesh error.

The short proofs in Theorems 3 and 4 give the fixed-size vacuum-floor argument and the exclusion of zero error for a nontrivial unit-norm target at positive loss. Both use real-power balance. The numerical verifier separately checks the power envelope and the disk projection.

## Sources and tools

The sources for the numerical settings and earlier claims were the supplied problem, issue, review and original code and data. For the context in §2, I consulted [Chao et al. on inverse design](https://arxiv.org/abs/2504.10469), [Miller and Monticone's tutorial](https://arxiv.org/abs/2605.24738), [Molesky et al. on angle-integrated absorption](https://arxiv.org/abs/1907.04418), [Kuang and Miller on local conservation](https://arxiv.org/abs/2008.13325), [Molesky et al. on electromagnetic response bounds](https://arxiv.org/abs/2008.08168) and [Gustafsson on synthesis with optimized excitation](https://arxiv.org/abs/2405.11499). The computations use Python, NumPy and SciPy, with CVXPY and CLARABEL for independent slab duals and Matplotlib for the figures.

## Open questions

The result leaves unresolved general tightness for growing shapes, spatially coupled near fields, the 3D near-field local bound, angularly resolved splitter constraints and realizable splitter designs. A lifted current or a small gap between relaxations does not supply a material design.
