# PC-009644 · Spike and field measurements of neural criticality

[Solution](solution.md) · [Revised issue](issue.md) · [Reply to review](RESPONSE.md) · [Result](result.json) · [All fitted records](results/crackling.csv) · [Report](report.md)

This is a partial result from paired simulations. The principal avalanche comparison uses 4 ms bins. The field detector selects one peak per positive excursion above 3 SD after 0.1–200 Hz zero-phase filtering. DCC is the absolute mismatch between predicted and measured log mean-size versus log duration slopes.

| Readout | $m=0.85$ | 0.90 | 0.95 | 0.98 | 0.99 | 0.995 |
|---|---:|---:|---:|---:|---:|---:|
| 64 grid spikes | 0.215 | 0.136 | 0.086 | 0.058 | 0.040 | 0.033 |
| Disjoint tiles | — | 0.886 | 0.196 | 0.053 | 0.062 | 0.056 |
| Overlapping $1/r$ field | 0.878 | 0.825 | 0.842 | 0.915 | 1.100 | 0.914 |

Grid spikes and disjoint tiles have small discrepancies at the top of this sweep. The overlapping field retains a large discrepancy. Agreement within a readout need not mean the same fitted slopes across readouts or identify a critical state.

For the saved field-leading cross-correlations with a 40 ms low-pass or causal 4–40 Hz bandpass, the largest observed absolute errors over five settings of $m$ were about 0.01199 for population spikes, 0.02336 for 64 grid neurons and 0.02720 for 640 random neurons. The last readout gives 0.82280 at $m=0.85$ under bandpass filtering. The analytical identity applies to individual modes with geometric cross-covariance. See §4.4 for initialization, weak-signal and delayed-feedback checks.

## Reproduce from the compact results

Use Python 3 with NumPy, SciPy and Matplotlib. Tested versions are Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. Run the following from this folder.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export PC_WORK="$PWD/.tmp/PC-009644"
export MPLCONFIGDIR="$PC_WORK/mpl"
mkdir -p "$PC_WORK"
python3 recompute_dcc.py
python3 test_revision.py
python3 verify_tables.py
python3 verify_claims.py
python3 make_figures.py
```

* `recompute_dcc.py` checks the saved values by default. Add `--write` to update the predictions and mismatches from the stored fits and refresh Part F and the CSV. Use `--export` to regenerate just the CSV after checking all stored JSON values. No simulation is needed with the supplied files.
* `test_revision.py` tests the direction of the scaling relation, exclusions, all stored fits, the article's main comparisons and the negative-lag maxima. `verify_tables.py` checks the displayed precision and missing entries of the manuscript and README tables against the compact results. `verify_claims.py` prints the underlying numbers. `make_figures.py` regenerates all five PNGs.
* To obtain the estimates use `gamma_pred = (tau - 1)/(alpha - 1)` with `alpha` the **size** exponent and `tau` the **duration** exponent. Use `dcc = abs(gamma_pred - gamma_fit)`. Average the resulting values across seeds within a condition. `gamma_col` is a separate shape-collapse fit.
* Only finite exponents with `alpha > 1.05` and `tau > 1` enter the prediction. A fitted slope requires at least three duration groups with 20 observations each. A missing statistic stays missing. The tile at 0.85 has mean size exponent 0.976. The dash is intentional. The compact Part A–F files retain Python's `NaN` convention for unavailable numeric estimates. Load with Python's `json.load`. A record with fewer than 100 avalanches has `valid: false` and no fitted statistics. A valid record can still lack individual estimates.

## What is in the data

| File in `results/` | Contents |
|---|---|
| [crackling.csv](results/crackling.csv) | 1,189 records with marginal fits attempted, including repeated summaries of the same events. Use `file`, `path` (zero-based JSON indices) and `prefix` to find each record. Missing values are blank. The last two columns give the formal ratio and its absolute difference from the fitted slope wherever calculable, even outside the analysis domain. Filter by `status = used` for the 1,035 available DCCs. |
| `partA_msweep.json` | 17 lattice runs. Grid avalanches are at `spikes → raster64_grid → aval_4ms`. The field comparison is `lfp_thr → unscreened_1r` or `no_overlap → bp_0.1_200__peak_exc__3.0__4ms`. Seed 41 contains the sensitivity sweep at 0.95. |
| `partB_controls.json` | Array coverage, spacing, low rate, random positions and pole swap. |
| `partC_convergence.json` | `L_conv` contains the full size checks. `T_conv` stores five prefixes of each of two 800 s simulations with `lfp_aval_` and `spk_aval_` fields. `dt_conv` uses a fixed physical lag window. |
| `partD_lif2d.json` | Seven LIF settings. `lfp_thr → proxy → kernel → bp01_200_3SD` selects the main field fits. The 2 SD and spike fits are also included. |
| `partE_followup.json` | `high_snr_perturb` contains the held-out step test. For the negative-lag table use `thm2b_xcorr → row → syn_40` or `bp_causal_4_40 → readout → mr_neg`. The original E2 series used zero filter states. `thm2b_xcorr_steady` repeats those filters on the same traces with steady prehistory. |
| `partF_thm2b_limits.json` | Gain, leakage and delayed LIF checks, and 42 DCC copies from Part D. |
| `traces_m*.npz` | Selected Part A perturbation traces. Figure 3A uses the 0.95 example. The quantitative test uses the separate E1 ensemble. |

### Filter startup

The default causal filter uses a constant prehistory at the first sample. To reproduce the archives, the primary E2 runs and the C2 and C3 continuous 20 ms smoothing checks start from zero. The causal filters on the **padded step traces** in D and E1 also start from zero. These step calculations first prepend 2,000 baseline samples. The slow 0.1 Hz edge leaves a startup transient even after that padding. Treat the D and E1 causal `bp01` step outputs as diagnostics only. The held-out targets are the unfiltered population responses. The 0.1–200 Hz **avalanche** analysis uses forward–backward filtering on spontaneous data.

## Raw simulation options

The C++17 programs use one thread. With the environment above, compile with

```bash
g++ -O3 -std=c++17 -march=native sim_branching.cpp -o "$PC_WORK/sim_branching"
g++ -O3 -std=c++17 -march=native sim_lif2d.cpp -o "$PC_WORK/sim_lif2d"
```

Run any subset of the following checks. They compare fresh runs with the compact results without replacing them.

```bash
python3 replay_review.py E2
python3 replay_review.py C2
python3 replay_review.py A
python3 replay_review.py B C1
python3 replay_review.py D
```

E2 compares both initializations across the two filters and three spike samples. C2 reruns the two recording-length simulations. A replays the four Figure 2B series and the seed 41 field settings. B and C1 check the 4 ms grid, random 64 and overlapping field fits for the control and size series. D checks the grid and field avalanche fits in all seven LIF runs. For an older `T_conv` without the slope inputs, `python3 run_experiments.py --part C2` replaces only that length series before recomputation. The rerun reproduces all previously saved C2 inputs and continuous estimates. Its field avalanches use the same zero-phase filter as before.

To regenerate all experiments, including the controls and perturbation ensembles, run the following in a working copy. This compiles the programs and **replaces** the summaries and figures. Intermediate binaries go into the directory specified on the command line. Raw dumps are deleted after each run.

```bash
bash run_all.sh "$PC_WORK"
```

The complete simulation suite takes substantially longer than the compact checks. Seeds are fixed in the runners and the output directory is relative to the scripts. Minor numerical differences across compilers and library versions are possible. `result_draft.json` mirrors the revised `result.json` for compatibility.
