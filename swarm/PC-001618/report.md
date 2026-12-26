# PC-001618 revision report

## Main result

The result is partial. The localized smooth divergence-free reference data in [Theorem 1](solution.md) have finite maximal classical lifetime. Theorem 4 still needs estimates on the evolving solution. The unshifted signs near a common contact require $v_1^*=0$. Section 6 proves the corresponding statement in a cylinder translating at constant speed, with both speeds measured relative to that translation. For an isolated plane contact, the monotonicity of both speeds gives initial sign intervals of sufficient width when the initial slice is close enough to contact.

Theorem 5(3) proves a sharp $K^{1/4}$ endpoint estimate for the quadratic-coefficient ODE. A [separate proof](linearized_bound.md) rules out a uniform, equal-order $H^4$ estimate for all 14 linearized variables on **one specified plane wave**. Its first contact at $t^*=2$ occupies an interval of mass labels. The proof uses the exact $K^2\sin^2(2-t)$ coefficient there. It bounds the initial norm by $CK^{15/4}$ and the fourth $z$ derivative of the perturbed magnetic flux from below by $cK^4$ at $2-1/K$. The background is planar. The perturbations can be localized in three spatial dimensions.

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
- [verify_tables.py](verify_tables.py) needs only the Python standard library. It uses exact rational bounds to check the contact coordinates to eight decimal places and the angles and speeds to six, including the endpoint signs and the margins relative to the contact speed. It checks all five numerical tables against the saved JSON and the main factors in the solution, reply and claim file against the raw snapshots. The option `--print` prints those tables.
- [verify_linearization.py](verify_linearization.py) compares the initialization to complex-step derivatives and the linearized evolution to centered differences with dense coefficient matrices. Across four test configurations the largest absolute component discrepancies were $4.86\times10^{-16}$ at initialization and $9.71\times10^{-11}$ for the right-hand side.
- [verify_identities.py](verify_identities.py) uses SymPy to check the crossing identity, endpoint expansions, the two polarization reductions, the physical Maxwell equations for the special mode, the constraint evolution and the modified energy derivative. The [patch output](patch_output.txt) contains the nine comparisons from the last command.

A clean rerun regenerated the main JSON, the text log, the four-frequency refinement and the independent triangle comparison byte for byte with the versions above. The rational checks bound rounding errors in the contact calculation. The grid and time-step comparisons give no rigorous error bound on the PDE solution.

From the parent directory, `python3 check.py submission` checks the required file structure and JSON format only.

## Sources and tools

I used the supplied problem, issue, review and original submission as the platform record. I checked the references below with web search, the original PDFs and the DLMF. I used Poppler to inspect Brenier's equations, Ruff for Python checks, and Markdown-it with the dollar-math plugin and KaTeX 0.16.22 in QuickJS to check the text and formulas. Only Python and the libraries listed above are needed for the submitted checks.

- [Kiessling, Sec. III.B.2](https://arxiv.org/pdf/1907.11239v4#page=6) discusses finite-energy localization and asks the neighborhood question.
- [Speck, Definition 9.1.1, Proposition 13.0.4 and Theorem 1](https://arxiv.org/pdf/1008.5018v2) provides the Sobolev and local existence background and a small-data result.
- [Brenier (2004)](https://link.springer.com/article/10.1007/s00205-003-0291-4) develops the augmented system. In the author's preprint the [momentum conservation law](https://www.cmls.polytechnique.fr/perso/brenier/pagesweb-cmls/augmented-borninfeld.pdf#page=6) and the [plane reduction](https://www.cmls.polytechnique.fr/perso/brenier/pagesweb-cmls/augmented-borninfeld.pdf#page=8) appear as (10) and (15)–(23).
- [Wong](https://arxiv.org/pdf/1607.06846v1), [Yan](https://arxiv.org/pdf/1807.04227v4) and [Moschidis and Rodnianski](https://arxiv.org/pdf/2504.01244v1) provide the scalar and timelike minimal surface context.
- [NIST DLMF, Sec. 10.17](https://dlmf.nist.gov/10.17) gives the large-argument expansions of the Bessel function and its derivative used in (7.5).

## What remains open

Theorem 1 gives $T_{\max}\le t^*$, with possible earlier breakdown outside the cone of agreement. The lower bound in (7.8) concerns the flux component $\delta\beta_1$. It gives no rate for the distinct numerical profiles and no conclusion about an estimate for $\delta U$ alone. The full slab, velocity, transverse-gradient and graph hypotheses of Theorem 4 have not been obtained from a ball of constrained initial data. The existence of a constrained $H^4_1(\mathbb R^3)$ neighborhood in which every datum has finite maximal classical lifetime remains open.
