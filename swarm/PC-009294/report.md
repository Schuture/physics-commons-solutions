# PC-009294 revision report

## Main result

The revision drops the full unrestricted $\phi=0.638$ group from the submitted summaries. The remaining 78 groups contain 200 trajectories. At $\log_{10}\tau_\alpha^*=5.5$ in sweeps, the quadratic packing slopes for 0%, 50% and 80% planar confinement are 19.02 ± 0.41, 21.01 ± 0.81 and 21.63 ± 0.40. The contact-pressure slopes are 3.51 ± 0.10, 4.44 ± 0.21 (+26.5%) and 5.08 ± 0.12 (+44.6%). Changes use unrounded values. The errors propagate the archived log-time errors with fixed pressure coordinates.

The five-point fits give higher slopes for the restricted rules. The adjacent packing secants are 19.24, 18.91 and 27.57, so even the sign at 50% confinement depends on the fitted data window. The highest unrestricted log-time in the retained table is 5.734. There is no unrestricted comparison at the clock-normalized target 2.1. On the reduced range the unrestricted VFT fit has a slightly smaller log-time RMSE than the mode-coupling power law (0.0101 versus 0.0125). The fits do not establish activated relaxation.

## Check of the retained bracket

I generated additional unrestricted Monte Carlo data at the bracketing densities, kept separate from the 200 historical trajectories. At $\phi=0.615$ the preparation lasted 1 million sweeps. Seeds 1002 and 1004 had half-run time ratios of 1.002 and 1.536. At $\phi=0.628$ the preparation lasted 2.4 million sweeps. Seed 1001 had a ratio of 1.496, and replacing only that point gives an unrestricted $m_\phi=19.73$ and $m_Z=4.58$. The latter exceeds the archived estimate of 4.44 for 50% confinement. With this run's new log-time alone the pressure slope is 3.69, and with its pressure alone it is 4.40. Seed 1003 at the same density and duration gives a half-run ratio of 0.967 and a pressure slope of 3.68.

Pooling the two new runs at each density and replacing both bracket points yields $m_\phi=19.41$ and $m_Z=4.11$. Across the four possible single-run pairings the packing slopes span 18.98–19.74 and pressure slopes span 3.62–4.58. The pressure ordering is sensitive to the input at the upper bracket. The new pooled second-to-first half ratios at the two densities are 1.224 and 1.186 from fitted times and 1.196 and 1.060 from direct 1/e crossings. The different durations and seeds leave stochastic variation confounded with preparation.

## Reproduction and checks

Run in the revised folder.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze.py
python3 compare_rules.py
python3 plot_results.py
python3 verify.py --write-errors
python3 verify.py
python3 endpoint_check.py
python3 endpoint_check.py --check
```

The archived group means and estimated standard errors in `data/summary_points.csv` are the historical inputs. The initial release included no per-run decay files for those groups. The original table can optionally be supplied to `verify.py --original PATH_TO_TABLE`. The check confirms that exactly one row and seven runs were removed, independently evaluates the fitted roots and derivatives, and checks the pressure model, residuals and reported numbers. The independent 20,000-draw error calculation and first-order propagation are compared with the 400-draw results in `data/summary_errors.csv`. A separate calculation in `data/summary_pressure_errors.csv` uses the linear contact estimator, the one with archived pressure standard errors.

The endpoint check uses the raw lag and structure summaries in `data/endpoint/`. The README gives the simulation commands. The independent polynomial check covers all 72 endpoint rows, including one pressure-only substitution at 5.7 where the quadratic has no in-range crossing. A separate replay starting with the unfiltered archive and the four new run outputs reproduced all ten analysis CSVs and five figures byte for byte.

The platform's `python3 check.py submission` reports `format ok`. The numerical checks are separate.

## Sources and tools

- The supplied PC-009294 problem statement, submitted issue, numbered review, simulation and analysis source, and group summaries.
- [Gavazzoni, Brito & Wyart, Testing theories of the glass transition with the same liquid, but many kinetic rules](https://arxiv.org/pdf/2308.00196), especially Fig. 2 and Appendices A and B, for the kinetic rules, finite-range curves and operational reference time.
- [Bouchaud, Why is the Dynamics of Glasses Super-Arrhenius?](https://arxiv.org/html/2402.01883v1), §§3.2 and 5, for the proposed asymptotic change in fragility.
- Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, pandas 2.3.3, Matplotlib 3.10.8 and GNU C++ 11.4.0. The statistical computations are single-threaded.

## What remains open

The problem asks for the sign of the packing-slope change at a common long time **after both rules reach the activated regime**. The present evidence is restricted to finite times, sparse densities and a particular acceptance-tuned clock. Preparation bias, the choice of local fit, and pressure uncertainty can exceed the conditional errors. Evidence for equilibration and activation for both rules at the same deeper reference is still needed.
