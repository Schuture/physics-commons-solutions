# PC-011566 revision report

## Main result

The 30 reference glasses yielded 56 starts and 47 distinct nonlinear directions. Of the 36 directions in the specified frequency interval, zero lie in the band between √(8/3) and √3. All seven ensembles therefore have a sample band estimate of n₀ = 0. No gap from the 122 accepted paths falls in the common [0.5, 1) E_thr bin at Λ = 0.0156, even before other cuts. The ratio is undefined. Those two zeros leave the physical TLS density unresolved.

The density ratios in the posted issue are withdrawn. They came from Gaussian smoothing of a sparse set of cubic modes and used inconsistent energies. With the originally submitted medians, the largest value of W/E_thr at Λ = 0.060 is 2.643, and the largest anywhere in the sweep is 6.488. The historical 3 E_thr windows at that Λ and every 10 E_thr window therefore extend outside the domain of the proposed prediction. No cross-model agreement or refutation follows.

## Reproduction

Use the directory containing `solution.md` as the working directory. The deposited run used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8 and g++ 11.4.0 on Linux. The scripts use one computational thread. The numerical tests below check the analysis. The separate platform format checker checks only file presence, minimum text sizes and JSON structure.

```bash
python3 test_methods.py
python3 verify.py
python3 summarize_and_plot.py --out rebuilt
python3 verify.py --root rebuilt
```

To repeat the simulation as well as the analysis, use fresh directories.

```bash
bash explore.sh replay
python3 summarize_and_plot.py --from-explorer replay --out from_seeds
python3 verify.py --root from_seeds
```

The script `explore.sh` runs the force and swap checks and specifies each seed, temperature, trajectory length and number of configurations. The replay preserves the simulation protocol. The C++ code caches a neighbor list per NEB image and batches pair distances for the N = 500 Monte Carlo calculation when the cell traversal visits every particle. Compiler, library and arithmetic differences can affect the stochastic trajectories or the optimization from near-degenerate harmonic modes. The archive supplies fixed inputs for the numerical analysis. The code uses extended precision in the step-size check, which can differ across platforms.

* `data/raw.zip` contains the 30 reference configurations and the original-format candidate path tables from the replay. Configuration and path indices start at zero. The path index is the data row within the ensemble including rejected paths.
* `analyze_tls.py` builds the Hessian and computes directional derivatives. `analyze_tls_v2.py` counts distinct directions, evaluates the band density and integrates over the common splitting bin. `data/modes.csv` and `data/directions.npz` have corresponding rows for every start, including repeats. `data/posted_reference.csv` contains selected fields from the submitted ensemble summaries for regression checks only. The historical wide-band count is the posted fraction times the number of harmonic starts, rounded to the nearest integer.
* `audit_steps.py` recomputes differences with entering and exiting contacts at four step sizes. `data/steps.csv` contains all 188 direction and step combinations. The analytic derivatives use the reference contacts only.
* `dw_micro_analysis.py` calculates path levels, cuts and candidate ranks. `data/splittings.csv` gives levels and weights, `data/windows.csv` gives energy scales and broad label counts, and `data/boundary.csv` varies grid and domain size for paths with asymmetry below W.
* `summarize_and_plot.py` writes per-configuration statistics in `ens_<label>.json`, ensemble results and matched bins in `ens_v2_<label>.json`, and totals in `summary_v2.json`. It calls `plot_v2_and_micro.py` for the two figures.
* `verify.py` checks the finite sample directly from the archive, directions and tables without importing the analysis modules. It expands the potentials in squared separation, checks mode overlaps and both band limits, reconstructs the Hermite polynomials for the one-dimensional spectra, and checks energy domains, counts and rankings. `test_methods.py` also exercises nonzero predictions and rejected bins. These checks concern the implementation and finite records only.

## Verification results

All six regression tests passed. The independent checks covered 56 harmonic starts, 28 energy-domain records, 488 combinations of path and quantum parameter, and the ranks of the broad candidate screens. The regenerated configurations and path tables match all 37 entries of the archive. A fresh analysis of the archive reproduced every deposited data file and both figures byte for byte in the stated environment.

At Λ = 0.060 the action proxy ranks the broad 3 E_thr screen with a pooled AUC of 0.960. Among the 15 candidates that satisfy the endpoint-asymmetry cut, the AUC is 0.625. These rankings describe a selected path library. They leave open which property, if any, explains variation in the density across glasses.

## Sources and limits

The problem, issue, review and submitted files supply the platform record, original model, seeds, algorithm and baselines. The following papers were consulted with a web browser and PDF reader for the estimator and for comparison with the prior work listed in that record.

* [Ji, Eqs. (1)–(10), Fig. 2 and supplementary material](https://arxiv.org/pdf/2112.10105) gives the frequency and energy scales and the band-density prescription.
* [Mocanu et al., Fig. 10](https://arxiv.org/html/2209.09579v3) compares trends in the harmonic density and TLS counts.
* [Ciarella et al.](https://arxiv.org/pdf/2212.05582) studies candidate-transition predictors.
* [Cang and Wang, Fig. 3](https://arxiv.org/pdf/2612.13895) compares counts of soft modes and near-threshold states.

The finite preparation and search do not establish an equilibrated stability sequence or comparable coverage of defects. The nominal tunneling cutoff lacks an observation-time calibration. A test of the relation with populated, matched windows and an explanation of any density residual across glasses remain open. The pilot contains no specific-heat measurements.
