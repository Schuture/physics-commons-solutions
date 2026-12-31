# Reproducing PC-011568

Read `solution.md` for the definitions and scope. Run commands here from the directory containing this README. The measurements in `data/` are new. Only `audit/posted_summary.tsv` supplies observations from the old submission.

## From archived measurements

Tested with Python 3.10.19, NumPy 2.2.6, pandas 2.3.3 and SciPy 1.15.3. No network access is needed. Use Python with assertions enabled.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 audit/check_deposit.py
python3 analyze_11568.py
python3 sensitivity.py
python3 audit/check_fits.py
python3 verify.py
```

* `audit/check_deposit.py` verifies the Git tree encoding and original aggregate against the recorded object IDs. It prints a URL to check the tree at the referenced repository. The missing original engine and raw files are the reason for a replacement calculation.
* `analyze_11568.py` reads `states.tsv` and the five TSVs in `data/`. It validates the sample inventory and overwrites the derived summary, fit tables and historical comparisons. Use `--out other` for a separate directory or `--posted-only` to reproduce only the old aggregate fits. The latter needs no simulation output.
* `sensitivity.py` reads the new summary and the small auxiliary runs in `controls/`. Run it after the main analysis.
* `audit/check_fits.py` needs only the standard library and the distributed tables. It independently counts modes, computes the two inputs and response, solves the weighted and ordinary normal equations, and checks each held-out fit, log error and local slope against the calculated tables. It also checks the paired cut at 2, the old aggregate fits, the individual upper-tail frequencies at both scales and the likelihood score of the fitted spectral exponents.
* `verify.py` reads the archived minima and checks selected spectra, elastic constants, projections and mode searches by separate numerical methods. It writes `tables/verification.tsv`. Its tolerances allow for changes in linear algebra libraries. This is a spot check, independent of the aggregate regression check.

To verify the record headers and particle row counts of all 490 archived minima, run `python3 audit/replay_ka.py --inventory`. Without the option, the same script uses a fresh build to replay all 30 small KA boxes from those minima and compares every line of all five raw tables. Use `--prepare` to repeat the cooling and minimization too. The byte-level comparison is stricter than a physical tolerance test. If numerical libraries differ, check signs of eigenvectors and rounding first.

## Regeneration and single-sample replay

The scripted build uses a C++17 compiler (tested with g++ 11.4), LAPACK and OpenBLAS. The script runs serially and writes to a separate directory. A one-seed run only writes the raw data subset. Omit `--seed` for the full manifest and analysis. The full run includes thermal preparation unless `--from-minima` is given.

```bash
bash run_batch1.sh --seed 80000 --dest one
bash run_batch1.sh --from-minima --seed 80000 --dest replay
bash run_batch1.sh --from-minima --seed 80000 --limit 2 --dest censored
bash run_batch1.sh --from-minima --dest from_minima
bash run_batch1.sh --dest regenerated
```

`build_tables.py` supplies the exact options for each invocation of `sim_glass2d.cpp`. The seed is also the configuration ID. `seed1` and `seed4` in `states.tsv` are the first integers in consecutive blocks of length `n1` and `n4` for 1024 and 4096 particles. `eq_sweeps` sets the last hold. `omega_max` filters output after the global search and overlap test. `wlo` and `whi` define the inclusive rate window. The option `--late_newton 1` delays the first Newton attempt and spaces retries farther apart for the 4096-particle KA runs. The engine is in `glass2d_engine.hpp` and `preparation.hpp`. Optionally, `prepare.cpp` splits off exactly the same Monte Carlo step. Its input rows are `model N Tp eq_sweeps seed rho output_file`. Use the resulting file as `--parent` for the simulator. Last-bit changes across compilers or libraries can alter a Monte Carlo history or a minimization basin. The archived double-precision coordinates give a common starting point for checking the measurements.

Regenerate all auxiliary runs into a new directory with the following commands on x86-64. Omit `-msse4.2` on other architectures.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -std=c++17 -O3 -ffp-contract=off -msse4.2 sim_glass2d.cpp -o sim -llapack -lopenblas -lm
python3 sensitivity.py --run ./sim --checks rerun/controls --out rerun/tables
```

The KA tests reuse minima 80000, 81000, 82000 with a ceiling of 2 or 4. The 17 by 17 grid test reuses all 30 small KA minima. The `tables/grid_*.tsv` files give the paired counts, exponents, alternative fits, folds and slopes. For IPL12 at 0.03, seeds 16000–16003 are prepared anew with density 1.01 or with 6000 final sweeps. These independent changes each use the same initial random seeds. There is no PHM search in these last two tests. None of the auxiliary rows enter the regressions.

## Raw tables

Each TSV has a header. Join on `seed` within a dataset. Only accepted configurations have spectral rows.

| File in data/ | Contents |
|---|---|
| configs.tsv | One row per attempted quench. Includes final MC energy per particle, energy accounting error, displacement and swap acceptance, inherent energy, maximum force component, stability flags, smallest shear curvature and factor pivot, bond count, pressure, elastic constants, solve residual, speeds, frequency scale, bond angle statistics, Debye estimates and run parameters. `nsolve` counts global solves, `nearly` early repeats, `nconv` converged starts, `nfail` failed starts, `nunique` after overlap pruning, `n_phm` after the ceiling. For rejected samples ignore the zero placeholders for skipped calculations. |
| gamma.tsv | Transverse energy linewidth vs angular frequency. `eta02/04/06` use widths 0.02, 0.04, 0.06. `xy` and `pu` select one shear. `half` and `quarter` truncate the Lanczos chain. |
| modes.tsv | Saved PHMs before analysis cuts. `start` is the zero-based row-major grid index and `iter` the global iteration. Columns give the frequency, effective particle number, bond participation fraction, objective, two force projections and relative stationarity residual. |
| harm.tsv | Positive low-frequency harmonic eigenpairs in ascending order. The two gamma columns are signed force projections. `res` is the eigenpair residual divided by the eigenvalue. |
| pw.tsv | Integer half-plane wavevectors, magnitude and four squared force projections divided by wavevector magnitude squared. `sT` and `sL` indicate transverse and longitudinal polarizations. The Debye proxy uses squared integer length at most 16. Higher shells allow rank matching. |
| minima.txt.gz | Each record starts with a line containing seed and byte length, followed by that many bytes. The block begins with N, IPL exponent (0 for KA), density, two acceptances, MC error and MC energy per particle, then one line per particle with x, y and diameter or species. See `build_tables.snapshots`. |

## Derived tables

* `summary_PC011568.tsv` has one row per state. `n4` and `n1k` count accepted samples. `n_cum` and `n_modes` are cumulative and band counts. `_dl` denotes the dimensionless form. The density errors condition on the measured scale. The resampling calculation redraws the scale and reuses the small-box draw for both counts and the modulus IQR. `beta_se` uses a delete-one-configuration jackknife. Missing or undefined entries are `NA`.
* `tables/counts.tsv` includes zero-count accepted seeds. `cutoff.tsv` compares full and clipped counts, densities and truncated-power slopes. `KALJ_tail.tsv` lists the above-2 part of the new bands. `audit/posted_edges.tsv` and `posted_edge_tail.tsv` instead use the old band edges on the new lists.
* `tables/damping.tsv` and `plane_waves.tsv` give individual measurements. `stable.tsv` and `stable_means.tsv` compare the IPL12 0.03 estimators in Section 6. `main` and `fine` use 0–1.4 at widths 0.10 and 0.05. `window` uses 0.4–1.2 at width 0.10. `denom_linear` keeps Hessian bin assignments with a linear denominator. `cutoff_check.tsv` and `preparation_check.tsv` with `preparation_means.tsv` report the auxiliary runs.
* `tables/fits.tsv`, `folds.tsv`, `predictions.tsv` and `slopes.tsv` come from `regression.py`. For a single predictor the coefficient is in column b. `fixed_one` fits an absolute residual with a fixed at one. `geometric` is a log-space fit with unit slope. `no_fit` uses the unscaled Debye prediction. `macro_dex` gives equal weight to each interaction. Slope fits use only positive pairs and report their sample size. `bootstrap.tsv` comes from `resampling.py` with seed 11568.
* `tables/diagnostics.tsv` gives window, chain-length, size and mode-search statistics. `variants.tsv` gives state inputs for all matched sensitivity fits. `clip2` changes only the KA lists. `window35`, `window40` and `window45` use bands 0.15–0.35, 0.15–0.40 and 0.20–0.45 respectively, changing only the upper edge for cumulative counts. `PR10/20` also require a displacement participation fraction at most 0.10 or 0.20. `common` uses 0.12–0.20 times each configuration's frequency scale for the rate. `N1024` recalculates both scale and response on small boxes. `omit_T030` drops the lowest IPL12 temperature.
* `PW24` and `both24` are diagnostics that use the first 24 positive frequencies for the plane-wave term or for both terms of the damping comparison. They multiply the mean squared projection divided by actual frequency squared by the continuum factor $(v_T^{-2}+v_L^{-2})/(4\rho v_T^2)$. They differ from the frequency-bin estimator in Section 6. See `plane_wave.py` for shell averaging and rank assignment.
