# W7 numerical experiment

This directory contains two runnable projected samplers, an integer fallback, independent reference calculations, and the scripts for the numerical appendix. All computations are local. The samplers, reference calculations and analysis scripts do not read the paper or the repair archive. The separate, optional manuscript integration check reads a local copy of the paper. Run from this directory. The label W7 in the directory name is a workstream name. The paper's Lemma W7 is a different statement.

## Quick start

Use a 64-bit Linux system, GNU make, g++ with C++17, 128-bit integer arithmetic and overflow builtins, and Python 3.12. The tested Python versions are in `requirements.txt`. The wrapper selects `../../files/python` in the supplied workspace. Elsewhere set `PYTHON` to the absolute path of your interpreter or use `python3` on PATH. The BLAS libraries use one thread per worker. The C++ build omits fast math. The reference diagnostics were measured with 64-bit significands in `numpy.longdouble`. Use that format for numerical comparisons with the archive.

~~~bash
./run.sh checks.py --fast
./run.sh examples.py
./run.sh sample.py --method reject --m 12 --alpha 1 --nu 2 --degree 3 --count 4
./run.sh sample.py --method path --m 6 --alpha 1/2 --nu 2
./run.sh sample.py --method fresh --m 6 --alpha 1/2 --nu 1/2
./run.sh sample.py --method warm --m 8 --alpha 3/8 --nu 1 --count 3
./run.sh sample.py --method integer --m 8 --alpha 1/2 --nu 4 --count 3
~~~

`run.sh` compiles four small shared libraries on first use. A full installation outside the supplied workspace can use `python3 -m pip install -r requirements.txt` in a local virtual environment. No Python package installation is required on the supplied machine. When moving machines run `make clean` first, since the build targets the local CPU. The wrapper changes to this directory. Use absolute paths for external arguments.

In `examples.py` the input is replication zero of the primary grids, supplied as a temporary file. The sampler stream is seeded separately at 8101. It stores all outcomes in `../data/examples.json`, including the genuine fresh-path attempt and timeout information.

The 46 distinct grid unitaries are also supplied as binary64 arrays in `../data/frames.npz`. To replay the informative example with the exact archived input, run the following from this directory.

~~~bash
./run.sh frames.py --m 6 --rep 0 --out "$PWD/six.npy"
./run.sh sample.py --method auto --unitary "$PWD/six.npy" --seed 8101 --alpha 1/2 --nu 1/2 --count 3
~~~

With the original numerical libraries this gives (total, mask) pairs (0, 0), (2, 8), (12, 57). The default sweep scripts regenerate inputs from the seeds. To use saved inputs on the grids instead, set `export W7_FRAMES="$PWD/../data/frames.npz"` before running the experiments. Larger online sizes absent from the archive still use seeded QR. Keep the archive for `audit.py`, which checks the integer Gram and rounding budgets against it. Run `./run.sh frames.py --generate` only to regenerate the archive when rebuilding from the seeds.

Every `sample.py` output is a JSON record with the photon total `n`, integer mask and its clicked zero-based row numbers. Bit `1 << i` is row `i`, including when the mask has leading dark modes. The unitary comes from complex Gaussian QR with real positive pivots. Supply `--unitary /absolute/path/U.npy` for a local NumPy square complex matrix instead. `--seed` selects the random stream. The first `ceil(alpha*m)` inputs are squeezed with `nu = sinh(r)^2`. The decimal and fraction inputs on the command line are parsed as rationals before converting the floating point settings. Full matrices are required only for constructing the bridge or verifying a reading.

| Method | What it does |
|---|---|
| `auto` | Selects `reject` on or above the phase line, otherwise `fresh`. This is a demonstration switch. It intentionally bypasses the Appendix D accuracy tests and the existential size switch. |
| `reject` | C1 proposal with the proper tail reject atom and C10 vacuum timeout, degree 0, 2 or 3. Default degree 3. Capped at m, with at most ceil(2m log(10^6)) trials. |
| `path` | S4 path with m² stages and m² horizontal steps per stage, starting with the small demonstration rejection cap. Default photon cutoff m² rounded down to even. |
| `fresh` | P3 with a fresh independent auxiliary path on each attempt, layer floor, horizontal and vertical steps, attempt and step caps, final m² steps, then the total. Deterministic weights permit reuse. |
| `fixed` | Same transitions with one fixed auxiliary path, used to compare with exact finite propagation given that path. |
| `warm` | C1 start, fitted top weights, m² local steps, then the posterior. Cheaper diagnostic without the excursions. |
| `integer` | Separate exact-integer sampler for a dyadic frame at small sizes. One 64-bit word per sample, with the finite budget given by the bound labeled `eq:w7bits` of the appendix. |

Informative methods support four weight evaluators. When the rank is at most two, all active directions are already matched. The unwindowed harmonic evaluation is then exact at the retained totals up to arithmetic. These cases provide little evidence for harmonic decay.

| Option | Implementation | Default pair cutoff |
|---|---|---|
| `--backend subset` | Default. `rect.cpp` uses exponential work in the number of clicks. The even degree rule in `informative.logdegree` saturates at four. | 8 |
| `--backend sites` | `site_product.py` multiplies the site factors with at most six matched variables. Polynomial operation count for **fixed** degree, with large constants. | 2 |
| `--backend corrected` | `corrected.py` integrates a background quadratic and keeps up to four corrected sites. The degree is twice the ceiling of log base four of the layer size, including beyond four. This is a finite adaptation of the correction method, with an uncentered quadratic. Beyond degree four it can discard terms. | 2 |
| `--backend gates` | `gates.py` applies the two smooth count gates to matched amplitudes before measurement and projects by dense QR. Used on masks passing explicit finite regularity tests. Other masks retain open windows. | 2, also the maximum |

The tilt selection defaults to `--fit-rule trials`. Use `--fit-rule mesh` to search the interval of radius min(0.06, a/2) around the nominal tilt a at spacing at most m⁻². Use `--fit-rule aligned` for the same grid followed by a 1/m mismatch screen on masks requiring the fit. This optional screen does not implement all of T8.

These examples run genuine fresh-path attempts, including the vertical acceptance steps.

~~~bash
./run.sh sample.py --method fresh --backend sites --m 6 --alpha 1/2 --nu 1/2
./run.sh sample.py --method fresh --backend corrected --m 6 --alpha 1/2 --nu 1/2
./run.sh sample.py --method fresh --backend gates --m 6 --alpha 1/2 --nu 1/2
./run.sh sample.py --method fresh --fit-rule aligned --m 6 --alpha 1/2 --nu 1/2
~~~

The scripts are designed for the stated physical grid. For arbitrary parameters the scalar bracket or numerical guards can fail and report an error. The local methods cap demonstrated sizes at 32 modes and the subset kernel accepts up to 30 clicks and 128 pairs. The series reference has its own small-size guards. These are implementation limits, not statements about the model. A 24-mode exhaustive table is not required by any script.

## Redraw the figures and tables

The archived circuit records in `../data` are the inputs to these commands. No sampler is rerun. Each command takes seconds. PNG and vector PDF are written to `../figures`.

~~~bash
./run.sh figures.py closed
./run.sh figures.py informative
./run.sh figures.py excursion
./run.sh figures.py controls
./run.sh figures.py timing
./run.sh tables.py
~~~

Use `./run.sh figures.py all` for all five figures. The timing command also writes `../data/forecast.csv`. The last command builds six tables in `../tables/*.tex` and `../data/summary.csv`. Use `./run.sh audit.py` for numerical consistency checks on the archive. Use `./build.sh` for the standalone PDF, with Tectonic and cached local packages or a local pdfLaTeX distribution. See `../writeup.tex` for definitions and `../verdicts.md` for the differences from the asymptotic constructions.

For an optional integration check on the supplied manuscript revision, run `./build.sh && python3 check_integration.py`. This uses Tectonic with cached packages only. It applies the seven proposed edits to a disposable local copy in the scratch directory, checks that Appendices R and S and all new labels resolve, then removes the copy. It takes about ten seconds. It is independent of data regeneration.

## Regenerate the data

These commands each run a separate experiment. Run the commands sequentially. Limit the total across simultaneous processes to the available CPU and memory. No GPU is used. `--jobs 16` is appropriate for the specified machine. Timings, LAPACK choices in degenerate subspaces and the last digits of floating-point outputs can vary. Input generation and computations have fixed seeds, except when the CLI is called with a different seed. `--one` on `bench.py` prints a single smoke test without writing the main CSV. Default regeneration replaces the corresponding CSV and writes per-circuit checkpoints below `$TMPDIR/w7-checkpoints`. Use `--resume` only for an interrupted run with the same code and settings.

~~~bash
./run.sh checks.py --write
./run.sh examples.py
./run.sh extra.py
./run.sh corrected_check.py
./run.sh calibrate.py
./run.sh windows.py
./run.sh gated_p3.py
./run.sh mesh.py --jobs 10
./run.sh bench.py closed --jobs 16
./run.sh bench.py reference18 --jobs 12
./run.sh integer_audit.py --jobs 12
./run.sh joint_audit.py --smoke
./run.sh joint_audit.py --jobs 12
./run.sh bench.py path --jobs 16
./run.sh path_cost.py --jobs 3
./run.sh bench.py info --jobs 16
./run.sh bench.py fixed --jobs 16
./run.sh bench.py excursion --jobs 16
./run.sh fresh.py --jobs 16
./run.sh top_audit.py --jobs 12
./run.sh timing.py --jobs 6
./run.sh figures.py all
./run.sh tables.py
./run.sh audit.py
./build.sh
~~~

| Program | Output in `../data` | Interpretation |
|---|---|---|
| `checks.py` | `checks.json` | Tiny independent Fock and 75-decimal checks, rank-one integrals, operator projection by QR, analytic Jacobian, local kernels, path and word boundaries. `--fast` skips integer table and histogram checks. |
| `extra.py` | `extra.json` | Large-sector 70-decimal scores, extended contraction, complete six-mode site table and one fresh excursion with both backends. |
| `corrected_check.py` | `corrected.json` | Whole six-mode table, coupled fresh draw, degree-six checks and a deliberate omission at five sites. |
| `calibrate.py` | `calibrate.csv` | Six finite sectors, 32768 circuits each. Exact spin prediction, Monte Carlo mean and standard error. |
| `windows.py` | `w1.csv` and `windows.csv` | Displaced-thermal W1 control with cutoff, dense premeasurement count gates at four photons. |
| `gated_p3.py` | `gated_p3.csv` | Paired fixed-path propagation with open windows and both gates, plus one genuine fresh-path gated draw per circuit. |
| `mesh.py` | `mesh.csv` | Compare a fine tilt mesh and the 1/m alignment screen, and exercise seven fresh draws. |
| `bench.py closed` | `closed.csv` | Four parameter points, seven sizes through 16, six circuits each, degrees 0, 2, 3. Finite-attempt output distribution. |
| `bench.py reference18` | `reference18.csv` | Full click law on 262144 masks and joint columns through 24 pairs for three settings, four circuits each. |
| `integer_audit.py` | `integer_audit.csv` | Rigorous integer cross-check of the full marginal and first three joint columns across the primary and 18-mode reference grids, with per-array ℓ¹ upper bounds. Use `--smoke` on tiny cases. |
| `joint_audit.py` | `joint_audit.csv` | Integer bound on the entire joint reference at all retained totals. Checks the same 270 cases, 48 additional path settings and 9 count-window settings. The smoke command compares the complete fixed-point output with the exact integer determinant recurrence on five tiny cases. |
| `bench.py path` | `path.csv` | Capped direct calculation and path-of-means calculation at the same m² photon cutoff. |
| `path_cost.py` | `path_cost.csv` | Timings of entire S4 paths and direct rejection at a common m² photon cutoff through m=16. |
| `bench.py info` | `info.csv` | C1 start at three informative points through m=14. All masks, three degrees, mixing and fit diagnostics. |
| `bench.py fixed` | `fixed.csv` | Uniform direction on the support instead of the fitted direction. This control has no relation to fixing an excursion path. |
| `bench.py excursion` | `excursion.csv` | Sparse conditional propagation on a single auxiliary path per circuit through m=10. |
| `fresh.py` | `fresh.csv` | Independent attempts stopped at 32 hits, exact integer one-sided binomial test and all-state top mixing radius. |
| `top_audit.py` | `top.npz` and `top_audit.csv` | Integer verification of 84 fresh-path TV intervals given the stored top rows and stopping counts. Use `--smoke` for exact rational checks on the update. To replay without refitting run `./run.sh top_audit.py --saved --jobs 12`. |
| `timing.py` | `timing.csv` | Real online draws through m=192 for rejection and beyond the reference sizes for the local diagnostic. No reference computations. |

The scripts `bench.py` and `timing.py` share the same assignment of circuits to `(m,rep)`. The base seed is 20270101. In `bench.random` the stream id is 0 for the unitary, 1 for the single conditional path, 2 for independent fresh trials, 7 for spin calibration, 10 through 12 for the online benchmarks, 13 and 14 for direct and path timings at the same cutoff, 15 for gated fresh draws and 16 for screened fresh draws. Use one paired comparison per circuit. Different parameters at the same m and replication share the unitary. No outcome histogram is used to estimate TV in the tables. The primary results sum the law over outcomes and charge its omitted photon tail. The fresh-path intervals use independent simulated trials for the scalar success probability only. They are not confidence intervals on the population of Haar circuits.

In the CSVs `N` counts pairs. `negative` is removed estimator mass and `ref_negative` is reference mass found below zero before cleaning. `ref_l1` is the numerical reference allowance. `eligible`, `fitted`, `nominal`, `aligned`, `flat` and `dim_exception` are **absolute reference click probabilities**, never counts or conditional percentages. `pre_l1` includes clipping and the target tail before global normalization. `mixing` is TV from normalized floored top weights. `arrival_tv` and `final_tv` are distances to the latter distribution before and after final mixing. `trials` and `attempts` in the analytically propagated outputs are means. `seconds` in `timing.csv` measures wall time per actual draw, including setup of numerical weights and excluding input generation and imports. In `top_audit.csv` the `radius_units` and `slack_units` columns have unit 2⁻⁶². For the reference replays `B` gives the number of binary fractional bits in a discrepancy unit. The bound columns are decimal upper endpoints. A reported reference or whole-table time is shared across degrees and must only be counted once per circuit and setting.

## Generation times

For scale, the following numbers are rounded sums of elapsed times of individual tasks on the test node. They include the cost of numerical verification in that task. Parallel batches overlap, so these sums can be much larger than elapsed wall time. Several sweeps shared the same allocation. No more than 16 logical CPUs were used. See the CSVs for the individual timings. Compilation and imports are excluded from the circuit measurements.

| Experiment | Approximate cost |
|---|---|
| `checks.py --write`, `extra.py`, `windows.py` | 71 seconds combined on the rerun |
| `calibrate.py`, `examples.py` | Tens of seconds each including startup |
| `corrected_check.py` | About 6 minutes at low scheduling priority. Most time is the five-site comparison. |
| `gated_p3.py` | 138 seconds |
| `mesh.py` | 554 worker-seconds |
| Closed grid, 18-mode reference grid, closed path propagation | 620, 353 and 75 worker-seconds respectively |
| `path_cost.py` | 254 worker-seconds |
| Informative grid through m=14 | 56,818 worker-seconds, about 90 minutes elapsed on 14 workers |
| Integer replay of 270 settings | 8847 worker-seconds plus 682 worker-seconds for the floating reference in the same replay |
| Integer replay of 327 joint tables | 2329 worker-seconds plus 581 worker-seconds for the floating reference |
| Integer replay of the 42 top chains | 417 worker-seconds, of which 342 were spent on top weights |
| Fixed direction, single auxiliary path, fresh-path intervals | 4010, 4398 and 6873 worker-seconds |
| Online timings, 99 batches and 639 outputs | 12,598 worker-seconds, maximum 5281 seconds for a 24-mode C1-start draw |
| Redrawing all figures or regenerating TeX tables | A few seconds |

The timing measurements used the same per-case function on a single worker and on a second group of six, then on two workers for the final repeats. Two interrupted measurements were rerun from their original seeds. For the C1-start 24-mode replications zero and two the recorded times also include a progress snapshot of the state, weight cache and random stream after step one and every ten steps. The standalone timing command skips this additional disk work. Results from interrupted calls never enter the timings. A repeated run on a different processor can change all measured times and forecasts.

The expensive runs are resumable via `--resume` on `bench.py`, `timing.py`, `fresh.py`, `integer_audit.py` and `joint_audit.py`. For a quick reproduction use the archived data, `audit.py` and the short checks. For the full run, reserve enough time for the slowest individual case. Runtime and exact outputs can depend on numerical-library versions, clock rate, simultaneous work and the sampled masks.

## Code map

* `common.py` has mask indices, Haar QR, the Möbius transform, C1 tables and joint error accounting. `reference.py` supplies the independent reference and marginal baseline. `finite.py` uses integer matrices and the exact dyadic word map.
* `integer_audit.py` evaluates integer determinants of Gray-code-updated Gram matrices. `joint_audit.py` and `joint.cpp` use fixed-point integer arithmetic on the series through the actual maximum number of pairs in each case. Rerun those two programs to regenerate the discrepancy columns against your numerical library. `audit.py` checks the analytic charges and reported endpoints given the recorded discrepancies.
* `spin.py` covers the rational occupation and spin systems. `series.cpp` with `native.py` computes the positive series and marker derivatives. `closed.py` contains the proposal and path samplers.
* `field.py` implements the scalar curve, real spectral initialization, nonlinear pilot, Newton steps and tilt trials. `rect.py`, `rect.cpp`, `site_product.py`, `corrected.py`, `gates.py` and `dense.py` implement the matched split, contractions and independent Fock projection. `informative.py` supplies deterministic joint vectors, clipping, floors and the C1-start diagnostic.
* `chain.py` contains horizontal draws and a matrix-free propagator. `excursion.py` contains the S2 bridge, actual P3 moves and an independent sparse killed-chain propagation. `fresh.py` estimates the remaining timeout contribution for genuine fresh paths. `top_audit.py` and `top.cpp` replay the endpoints by integer lower bounds on the transition probabilities.
* `sample.py` generates samples without the reference oracle. No sampler reads archived output data. No online call uses the target law to select a direction or tune its degree.

