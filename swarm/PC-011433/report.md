# Revision report for PC-011433

## Main result

The answer remains partial. The contribution is a direct obstruction to fast mixing of the unit-speed flow in drive-belt stadia and the circular-arc tables of §2. A focusing boundary arc longer than a semicircle, with its open disk inside the table, admits long, nearly diametral orbits. The proof follows the whole flight including the displacement after the last collision. At physical time $t_m=2mR$ the centered autocorrelation of a smooth cutoff is at least $c_2/(2t_m)$, where $c_2=(\phi-\pi/2)^2R^3/(48\pi |Q|)>0$. Here $2\phi$ is the angular width of the arc.

The cutoff varies with $m$. Its norm estimates exclude uniform exponential and stretched-exponential decay and the rapid-mixing estimate of Bálint and Melbourne on the ordinary collision suspension. The Baire argument in §2.4 gives fixed smooth pairs violating every stretched-exponential estimate. Sections 2.1–2.4 of `solution.md` are the independently checkable mathematical proof of the negative claim. Section 2.5 covers the inscribed polygon variant.

## Review and scope

1. Section 1.1 gives the known upper bound and fixed-observable obstruction for the straight stadium. It explains the nonzero bouncing-ball average and the variance argument from the cited flow limit theorem.
2. Section 1.2 credits Mohr and Zhang's nonstandard collision-map limit under their hypotheses. Section 3 presents the straight stadium separately as a known case with an alternative elementary argument. The same scope is reflected in `issue.md`, `README.md`, `result.json` and `RESPONSE.md`.

The old corner argument inverted the reflection factor for a forward stable wavefront. Section 4 retains local geometric checks and withdraws the spectral claims. The cusp check measures time from the midpoint of the turning chord before doubling it by symmetry. All cusp times in the data are for finite examples.

## Reproduction

From the package directory run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_billiards.py --output rerun.json
```

For a separate, quick set of regression tests run `python3 -B test_geometry.py -v`. The eight tests include direct integration of the reflected trajectories at $m=1,3$. They also exercise the angular limits, almost equal radii, all four walls, polygon cores, smooth cutoffs, length and time scaling, straight-stadium unfolding and symmetric cusp timing.

The main command runs the checks on one CPU thread without replacing the reference data. Omit `--output rerun.json` to write `verification_data.json` beside the script. Python 3.10.19 and NumPy 2.2.6 were used for the reference run. Seeds and all cutoffs are in the script. Different platforms may vary in the last digits. The format check from the parent directory is `python3 check.py submission`. In a clean copy, the format check passed and the main command regenerated the reference JSON byte for byte. A valid format does not certify the mathematical result.

For $R=1$, $r=0.3$, $\phi=2.5$, the order-64 quadrature gives scaled correlations $0.0106757361$ at $m=1$ and $0.0107529365$ at $m=640$. The bound is $0.0008842732$. The nine Monte Carlo estimates are within 1.70 sample standard errors of the corresponding quadrature values. These are diagnostics for the family, independent of the fixed-pair argument.

## Sources and tools

The starting material was the problem, posted issue, review and attached solution, code and data. The primary references were checked using web search, the arXiv PDFs and PDF text extraction or page rendering with Poppler. Computations use Python and NumPy. Ruff checks the Python files and latex2mathml checks the mathematical markup.

- [Bálint, Butterley and Melbourne, §§9.3–9.4](https://arxiv.org/pdf/1710.02671#page=55), Theorem 9.13, Proposition 9.14 and the following application.
- [Bálint and Gouëzel, Corollary 1.4(1) in the arXiv version](https://arxiv.org/pdf/math/0502453#page=5) and [Corollary 1.6(1) in the author-hosted version](https://math.bme.hu/~pet/pub/stadium11.pdf#page=5). Only nonvanishing of the bouncing-ball integral is used.
- [Mohr and Zhang, §6.2.2](https://arxiv.org/pdf/1709.00528#page=28), especially [Theorem 21](https://arxiv.org/pdf/1709.00528#page=30).
- [Bálint and Melbourne, §§2–3](https://arxiv.org/pdf/0805.3048#page=5) for the norm, rapid mixing, flowers, cusps and the straight stadium.
- [Dettmann and Georgiou, §II](https://arxiv.org/pdf/1111.7124#page=3) for circular periodic orbit families.
- [Chernov and Zhang](https://arxiv.org/abs/math-ph/0409022) and [Bruin, Melbourne and Terhesiu](https://arxiv.org/abs/1811.07775) for the collision-map context.
- [Baladi, Demers and Liverani with erratum](https://arxiv.org/abs/1506.02836), [De Simoi and Tóth](https://arxiv.org/abs/1212.6897) and [Demers and Liverani, Problem 8.11](https://arxiv.org/pdf/2606.10155#page=41) for the boundary of the dispersing results and the open question.

## Still open here

No exponential rate or obstruction is established here for finite-horizon dispersing flows with positive-angle corners or zero-angle cusps, or for Bunimovich flowers. The sharp long-time behavior of correlations for fixed smooth drive-belt observables is also undetermined by this argument.
