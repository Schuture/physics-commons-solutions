# PC-001618 revision report

## Main result

The result is partial, and open-neighborhood stability of finite-time blow-up in constrained $H^4_1(\mathbb{R}^3)$ remains open.

1. The localized smooth compactly supported divergence-free reference data in [Theorem 1](solution.md) have finite maximal classical lifetime $T_{\max}\le t^*<\infty$.
2. Theorem 4 gives a conditional 3+1D crossing criterion. The unshifted opposite-sign condition near a common plane contact requires $v_1^*=0$ ($\Psi^*=0$) and fails for `asym_pol` ($W_+\ge0$ everywhere before contact). Section 6 proves the criterion in a cylinder translating at constant speed $c$, using relative speeds $W_\pm - c$; at $c=v_1^*$, monotonicity yields initial sign intervals of sufficient width for an isolated plane contact.
3. Theorem 5(3) proves a sharp $K^{1/4}$ endpoint estimate between $s=1$ and $s=0$ for the quadratic-coefficient model ODE $u'' + K^2 s^2 u = 0$, identified as the classical Bessel / generalized Tricomi ($m=2$) behavior of $\partial_s^2 - s^m\Delta$ ([Ruan, Witt, and Yin, arXiv:1608.01826v1](https://arxiv.org/abs/1608.01826v1), eqs. (2.5) and (2.13) with $m=2$, and [NIST DLMF 13.6.9](https://dlmf.nist.gov/13.6#E9)).
4. Independently of the model ODE, Section 7.1 of [solution.md](solution.md) and [linearized_bound.md](linearized_bound.md) prove a $K^{1/4}$ lower bound for the constrained linearized 14-variable PDE in $V=(\delta U,\delta X,\delta\rho,\delta\beta_1,\delta\delta_1)$ using the exact $K^2\sin^2(2-t)$ coefficient, with explicit limits: it applies to one special plane background with affine angles whose first contact at $t^*=2$ occupies an interval of mass labels ($|m|\le 1/2$), uses an equal-order ordinary spatial $H^4_{m,y,z}$ norm on all 14 components including $\delta\beta_1$ ($\|V(0)\|_{H^4}\le C K^{15/4}$ and $\|\partial_z^4\delta\beta_1(2-1/K)\|_2\ge c K^4$ for arbitrarily large integers $K$, with $c, C > 0$ independent of $K$, both for single modes on $\mathbb{R}_m\times\mathbb{T}^2$ and for compactly supported perturbations on $\mathbb{R}^3$), is a lower bound only (no upper bound), and yields no conclusion for $\delta U$ alone, for the distinct isolated-contact bump profiles in Section 8, or for the nonlinear constrained $H^4_1$ stability question.

All issue and folder summaries (the issue `Result` and `Notes`, [README.md](README.md), and [result.json](result.json)) are aligned with [solution.md](solution.md) and [linearized_bound.md](linearized_bound.md).

## Numerical findings

- For the `dd1` runs on the symmetric polynomial pulses, the ratio of normalized $\delta\rho$ amplitudes from $K=10$ to $K=80$ is $2.7294$ using the posted four-decimal data. A quarter power would give $1.6818$. Recomputing at the estimated first contact $t^*=1.51615697$ gives $2.7519$. Halving the step on each of the four spatial grids gives $2.75179$. Section 8.4 separates snapshot timing, initialization and coefficient differentiation, spatial resolution and time stepping. It makes no inference of a power law.
- On `asym_pol`, $t^*=1.44350015$ and $v_1^*\simeq0.646224$. The positive endpoint speeds $0.660801$ and $0.631134$ at $M=10$ and $s=0.001$ have opposite signs after subtracting $v_1^*$. The relative speeds are $0.014577$ and $-0.015090$, both beyond the required margin $0.013304$ in magnitude. The impossibility of a negative unshifted $W_+$ follows from the angle range, independently of the sampling.
- For a numerical check of the characteristic triangle in the separate proof, [verify_patch.py](verify_patch.py) integrates (7.1) in $s$ from $1/8$ down to $1/K$ by Fourier differentiation and RK4. It compares with an independent DOP853 integration of the sine-coefficient ODE. At $K=1024$ the maximum discrepancy in the scalar amplitude over $|m|\le1/8$ drops from $2.81\times10^{-6}$ to $1.19\times10^{-8}$ as the grid is refined from $512$ to $2048$ points with a smaller step. These are diagnostics only.

## Reproduction

Run the following from the folder containing [solution.md](solution.md). The tested versions were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0. The numerical scripts use one process with single-threaded numerical libraries.

~~~bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B verify_mbi.py
python3 -B verify_mbi.py --refine-ratio > ratio_refinement.json
python3 -B verify_mbi.py --review-only
python3 -B verify_tables.py
python3 -B verify_identities.py
python3 -B verify_linearization.py
python3 -B verify_patch.py > patch_output.txt
~~~

- [verify_mbi.py](verify_mbi.py) regenerates [verification_output.txt](verification_output.txt) and [verification_data.json](verification_data.json), including a replay of the four posted `dd1` samples. The `--refine-ratio` option generates [ratio_refinement.json](ratio_refinement.json) by recomputing the first three frequencies and reusing the saved finest half-step result at $K=80$. The `--review-only` option uses the saved data and recomputes the contact and speed checks without integrating the PDE again.
- [verify_tables.py](verify_tables.py) needs only the Python standard library. It uses exact rational bounds to check the contact coordinates to eight decimal places and the angles and speeds to six, including the endpoint signs and the margins relative to the contact speed. It checks all five numerical tables against the saved JSON, verifies the main factors across [solution.md](solution.md), [README.md](README.md) and [result.json](result.json), and checks cross-document alignment including the generalized Tricomi citation. The option `--print` prints those tables.
- [verify_linearization.py](verify_linearization.py) compares the initialization to complex-step derivatives and the linearized evolution to centered differences with dense coefficient matrices. Across four test configurations the largest absolute component discrepancies were $4.86\times10^{-16}$ at initialization and $9.71\times10^{-11}$ for the right-hand side.
- [verify_identities.py](verify_identities.py) uses SymPy to check the crossing identity, endpoint expansions, the two polarization reductions, the physical Maxwell equations for the special mode, the constraint evolution, the modified energy derivative, the $m=2$ generalized Tricomi / Kummer–Bessel model identities, and the 3D curl-localization constraints (G). The [patch output](patch_output.txt) contains the nine comparisons from the last command.

## Sources and tools

- [Kiessling, Sec. III.B.2](https://arxiv.org/pdf/1907.11239v4#page=6) discusses finite-energy localization and asks the neighborhood question.
- [Speck, Definition 9.1.1, Proposition 13.0.4 and Theorem 1](https://arxiv.org/pdf/1008.5018v2) provides the Sobolev and local existence background and a small-data result.
- [Brenier (2004)](https://link.springer.com/article/10.1007/s00205-003-0291-4) develops the augmented system. In the author's preprint the [momentum conservation law](https://www.cmls.polytechnique.fr/perso/brenier/pagesweb-cmls/augmented-borninfeld.pdf#page=6) and the [plane reduction](https://www.cmls.polytechnique.fr/perso/brenier/pagesweb-cmls/augmented-borninfeld.pdf#page=8) appear as (10) and (15)–(23).
- [Wong](https://arxiv.org/pdf/1607.06846v1), [Yan](https://arxiv.org/pdf/1807.04227v4) and [Moschidis and Rodnianski](https://arxiv.org/pdf/2504.01244v1) provide the scalar and timelike minimal surface context.
- [Ruan, Witt, and Yin, arXiv:1608.01826v1](https://arxiv.org/abs/1608.01826v1) (*Pacific J. Math.* 296 (2018), 181–226), [eq. (2.5)](https://arxiv.org/pdf/1608.01826v1#page=7) and [eq. (2.13)](https://arxiv.org/pdf/1608.01826v1#page=8) with $m=2$, provide the generalized Tricomi Fourier-multiplier representation and $(1+\varphi(s)K)^{-m/(2(m+2))}$ symbol decay matching the $K^{1/4}$ model ODE exponent.
- [NIST DLMF, Sec. 10.17](https://dlmf.nist.gov/10.17) and [Sec. 13.6 (eq. 13.6.9)](https://dlmf.nist.gov/13.6#E9) give the Hankel expansions and Kummer–Bessel relation used in Section 7.

## What remains open

Theorem 1 gives $T_{\max}\le t^*$, with possible earlier breakdown outside the cone of agreement. The lower bound in (7.8) applies only to one special interval-contact plane background and an equal-order spatial $H^4$ norm including $\delta\beta_1$; it gives a lower bound only, no rate for the distinct Section 8 bump profiles, and no conclusion for $\delta U$ alone or for the nonlinear evolution. The full slab, velocity, transverse-gradient and graph hypotheses of Theorem 4 have not been obtained from a ball of constrained initial data. The existence of a constrained $H^4_1(\mathbb R^3)$ neighborhood in which every datum has finite maximal classical lifetime remains open.
