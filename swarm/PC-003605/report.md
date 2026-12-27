# PC-003605 revision report

## Result

The submission gives a partial answer for fixed-source absorption, dipoles and angular splitting. For a passive isotropic material at a single frequency and $f(p)=c_0+\operatorname{Re}(o^\dagger p)-p^\dagger O p$ with $O\succeq0$, the exact reactive-cancellation construction in Theorem 1(b) of `solution.md` uses the reduced subspace $\mathcal V=\ker W\cap\ker O\cap\operatorname{span}\{s,o,p_0\}^\perp$ (specifically inside $\ker W$ and $\ker O$, not merely a weakly radiating subspace), where $p_0$ attains the real-power inequality envelope $B_{\rm rp}$. If the compression of $H=\operatorname{Re}(\chi^{-1})I-\operatorname{Sym}G_0$ to $\mathcal V$ has both signs $\nu_+>0$ and $-\nu_-<0$, then: (i) under the real-power-slack condition $-\nu_- S\le\Delta\le\nu_+ S$, global reactive balance drops out and $B_g=B_{\rm rp}$ exactly; (ii) in the zero-slack case ($S=0$, $\Delta\ne0$, $P_0>0$, $\nu P_0/b-\sigma H_0>|\Delta|$), concavity gives $B_g\ge\eta B_{\rm rp}+(1-\eta)c_0$ with $1-\eta=|\Delta|/(\nu P_0/b-\sigma H_0)$, so Theorem 1(b) guarantees that $B_g$ approaches $B_{\rm rp}$ relative to $B_{\rm rp}-c_0$ when $|\Delta|/(\nu P_0/b-\sigma H_0)\to0$, not merely under vanishing loss ($b\downarrow0$). For example, $W=0$, $H=\operatorname{diag}(1,-1,1)$, $s=e_1$, $o=ie_1$, $O=0$, $c_0=0$ gives $|\Delta|/(\nu P_0/b-\sigma H_0)=1/2$ and exact $B_g/B_{\rm rp}=(1+\sqrt{1+b^2})/4$ for $0<b\le\sqrt{3}$, tending to $1/2$ as $b\downarrow0$ (similarly $B_g/B_{\rm rp}\to0.2228$ in the $W=0$ decoupled spectral model of §4.3A), whereas $W=\operatorname{diag}(1,0,0)$ is radiation-limited with $1-\eta=b/(1+2b)\to0$ and exact $B_g/B_{\rm rp}=(1+b)(1+\sqrt{1+b^2})/(2(1+2b))$ for $0<b\le1$, tending to $1$ as $b\downarrow0$. The sign alone does not determine tightness. A strict positivity condition below the crossing bounds the low-loss ratio at fixed size and discretization (Theorem 1(c)). For one fixed-loss slab, the reported stack absorbs 0.975403 in less than eight wavelengths, so vacuum padding gives $B_g/P<1.026$ at every allowed length of at least eight wavelengths (Theorem 2).

* For a disk with radius $0.25\lambda$ and $\chi'=11$ the geometric reference order is one. The shell/global squared-error ratios at loss $10^{-3}$ are 1.012, 1.102 and 481.58 for target orders 2, 3 and 4 respectively. The large ratio belongs to the last example. The loss and cutoff sweeps do not establish a general local floor.
* For $\chi'=2,4,9$ and $\chi''=10^{-4}$ at 0.96 of the slab reference crossing, the matched pixel and global solutions give ratios of 27.59, 26.74 and 161.44. At 1.04 they give 768.76, 1,642.73 and 3,986.35 (compared with the earlier posted dual estimates 765.6, 1,639.9 and 3,976.8). The TM square at side 0.6 wavelengths gives 17.59 after refinement, compared with 16.41 in the original table.
* The broadside strip of thickness $0.08\lambda$ with $\chi=4+10^{-4}i$ reaches a global value of 0.54006 at six wavelengths. The filtered reactive diagnostic changes sign between six and seven wavelengths or between eight and nine with a stricter filter. No long-strip local ratio is deduced.
* The two-sector spectral model exhibits inverse-square growth in the ratio. The real-space near-field scaling and persistence at large size are conjectural. For the total Purcell factor at fixed size the vacuum term and global real power rule out inverse-square divergence, as shown in Theorem 3. For the $0.8\lambda$ square at losses $10^{-2},10^{-3},10^{-4}$, correcting the mixed term in the negative log-determinant Hessian and matching lifted primal to dual values gives 26.71, 211.28 and 1,741.27 on the original 6 by 6 grid, and 33.15, 289.01 and 2,619.35 at 12 by 12. These are finite-matrix results.

## Reproduction

From the submission directory, `python3 verify_revision.py` checks the Theorem 1(b) with-slack and zero-slack primal–dual examples and all stored numerical witnesses without running the optimizers. It uses independent Bessel or Hankel matrices, two plane waves for the slab, an exponential kernel for the spectral calculation and layer transfer matrices for the stack. It checks feasibility and objective consistency in floating point. The separate format checker, `python3 check.py submission` from the parent directory, tests the presence and format of the deliverables.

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

The three older benchmark drivers described in §6 of `solution.md` reproduce the earlier searches separately. Their iteration is retained for comparison in `solve_posted_dual`. Solver starts, precision and the grid affect the estimated bounds. The replay checks a specified finite problem, without controlling its continuum error.

## Checks performed

Regenerating all eight `review_*.json` files and both figures from the supplied base data in a separate copy produced byte-identical files. The independent replay (`verify_revision.py`) passed, including `check_theorem_1b_zero_slack()` for $W=0$ ($B_g/B_{\rm rp}\to 1/2$) and $W=\operatorname{diag}(1,0,0)$ ($B_g/B_{\rm rp}\to 1$) across $b=10^{-1}$ to $10^{-5}$, direct Theorem 1(b) with-slack verification on all three above-threshold slabs in `check_slabs()`, and the $W=0$ spectral-model check ($B_g/B_{\rm rp}=0.222848$ at $\chi''=10^{-4}$, matching the $b\downarrow 0$ limit). The maximum relative primal–dual discrepancies were below $4\times10^{-11}$ for the disk errors, $2\times10^{-8}$ for the slab and TM square pixel lifts, $1.1\times10^{-7}$ for the TE pairs and $10^{-4}$ for the strip. `ISSUE.md`, `README.md`, `result.json`, `solution.md` and `RESPONSE.md` were aligned with Theorem 1(b), the obsolete `result.draft.json` was removed, and `check.py` reported `format ok`.

## Sources and tools

The sources for the numerical settings and earlier claims were the supplied problem, issue, review and original code and data. For the context in §2, the references are [Chao et al. on inverse design](https://arxiv.org/abs/2504.10469), [Miller and Monticone's tutorial](https://arxiv.org/abs/2605.24738), [Molesky et al. on angle-integrated absorption](https://arxiv.org/abs/1907.04418), [Kuang and Miller on local conservation](https://arxiv.org/abs/2008.13325), [Molesky et al. on electromagnetic response bounds](https://arxiv.org/abs/2008.08168) and [Gustafsson on synthesis with optimized excitation](https://doi.org/10.1088/1367-2630/ad73fb). The computations use Python, NumPy and SciPy, with CVXPY and CLARABEL for independent slab duals and Matplotlib for the figures.

## Open questions

The result leaves unresolved general tightness for growing shapes, spatially coupled near fields, the 3D near-field local bound, angularly resolved splitter constraints and realizable splitter designs. A lifted current or a small gap between relaxations does not supply a material design.
