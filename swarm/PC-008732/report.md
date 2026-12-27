# PC-008732 revision report

## Main result

Theorem 1 in `solution.md` §2.2 now starts with the field algebra of the **full right exterior** of a static eternal black hole. The clock is internal to the wedge. The model assumes a Hartle–Hawking reference and a single residual time translation after treating the local constraints. At fixed mean total right energy, with linearized spherical backreaction, Eq. (2.3) gives the change in horizon area in entropy units plus the change in joint field entropy, the change in clock differential entropy and a finite-width correction. The clock correction tends to zero for the specified broad profiles at fixed field state in the ideal clock model. The weak-gravity limit and the clock limit are distinguished in the solution.

The earlier entropy and area prescription for a spatial cut outside the clock is withdrawn throughout. `issue.md` contains the replacement issue text. `RESPONSE.md` answers the requests in order. `CERTIFICATE.md` gives short analytic checks, each under explicit model assumptions.

| Review point | Calculation | Result |
|---|---|---|
| 1. Modular flow for a spatial cut | Integrate the thermal 2D half-line kernel for unit dimensionless excess energy | The first box has modular energy 0.367879. A compact scalar displacement strictly outside the cut has a deficit of 0.568367 nat. |
| 2. Annular matter | Solve three nonlinear junctions at fixed outer mass and take the small-mass limit | The horizon entropy and inverse-temperature-weighted interior Brown–York slopes are −1 and 0 with the annular shell alone, then −1.75 and −0.75 with all three. |
| 2. Joint entropy | Hold both marginal states fixed in a two-register example | The entropy of the pair changes by −0.123969 nat. |

The independent clock check in Appendix A uses the eigenvalues of the matrix density. It separates quadrature, cutoff and finite-width effects. The original expectation-value comparison did not measure entropy error. The radius calculations in §4 distinguish a double stationary point from a local minimum. Numerical precision tests concern the assumed functionals. In the separate evaporation noise estimate, the 3D ratio of second to first energy moments in thermal units is 3.832229. The corrected 1D example at 43 percent of the evaporation time gives a Schwarzschild radius spread of 0.254742 Planck lengths.

## Reproduction

From the revised folder containing `solution.md`, run the following sequentially. Tested versions are listed in `README.md`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 wedge_checks.py
python3 dilaton_reduction_check.py
python3 algebra_and_weyl_check.py
python3 finite_radius_qes.py
python3 verify_revision.py
```

The three generated datasets are `wedge_results.json`, `algebra_weyl_results.json` and `qes_results.json`. The reduction script prints the symbolic checks, including `wedge_first_variation`. The final program independently integrates the thermal interval weight by a primitive, solves the shell equations outwards, verifies the register calculation and solves two double-root problems directly. It can also run on the supplied data alone. A clean run starting with no generated data reproduced all three JSON datasets byte for byte and repeated the symbolic output. The original format checker, run as `python3 check.py submission` from the task directory, returned `format ok`. It assesses no physics.

## Sources and tools

The problem, platform issue, two review requests and original solution, data and scripts were the starting materials. The following sources informed the checks.

* [Almheiri et al., §11.2](https://arxiv.org/abs/2006.06872) motivates the finite-distance question. [Antonini et al., §§3.3–3.4 and 4](https://arxiv.org/abs/2506.04311) give the boundary reconstruction and dressing results listed on the platform. [Geng et al., §4.4.3](https://arxiv.org/abs/2602.06543) discuss closure in an AdS boundary example.
* [Cardy and Tonni, Eq. (32)](https://arxiv.org/abs/1608.01283) give the finite-temperature interval generator. The half-line calculation converts it to the negative log density convention.
* [Chandrasekaran, Penington and Witten, §3](https://arxiv.org/abs/2209.10454) and [Jensen, Sorce and Speranza, §§3.1 and 5](https://arxiv.org/abs/2306.01837) inform the crossed product, trace and generator signs. [Faulkner and Speranza, Eqs. (5.21)–(5.24)](https://arxiv.org/abs/2405.00847) and [Kudler-Flam et al., Lemma II.2](https://arxiv.org/abs/2312.07646) give clock entropy bounds. [Audenaert](https://arxiv.org/abs/quant-ph/0610146) gives the register entropy continuity bound.
* [Hashimoto, Iizuka and Matsuo, §§2–3](https://arxiv.org/abs/2004.05863v2) supply the Schwarzschild matter approximations. [Matsuo, §4 and Appendix B](https://arxiv.org/abs/2011.08814v3) discusses critical radii and the evaporating branch. The short-distance coefficient in §4.2 follows by maximizing the polynomial in Eq. (3.4) of the first paper.
* Computations use Python, SymPy, NumPy, SciPy and mpmath. Web and arXiv lookups, curl and pdftotext were used to check sources. Local presentation checks used Mistune and [KaTeX](https://katex.org/). These tools and internet access are unnecessary for rerunning the numerical scripts.

## Remaining open

The equilibrium construction does not identify the algebra of the radiation collected at a finite radius during evaporation. A solution of that problem would need a collection protocol compatible with the gravitational constraints, control of its state and dressing, and an entropy derivation including competing saddles, nonspherical modes and gravitational fluctuations. The model radii give no sufficient distance for the finite-cutoff central dogma.
