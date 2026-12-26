# Data and conventions

Run the commands below from the directory containing `solution.md`. All files here use the benchmark or simulation units in Sections 3 and 5. There is no present-day spectrum in this archive.

## Preserved simulation and flat-wave data

The four original JSON files below are retained unchanged. Their legacy field names are useful for comparing old and new computations.

| File | Content | Regeneration after `make` |
|---|---|---|
| `conv2d_results.json` | Four gauges and five spatial grids with one translational symmetry | `python3 code/run_convergence_suite.py conv2d` |
| `full3d_results.json` | Four gauges at $24^3$ and $32^3$ | `python3 code/run_3d_check.py` |
| `ko_quad_checks.json` | Separate dissipation and quadrature checks at $N=64$ | `python3 code/run_convergence_suite.py checks` |
| `opt_dist_S2.json` | Benchmark A, including a spatial relabeling of the initial surface | `python3 code/test_exact_benchmarks.py` then `python3 code/test_opt_dist_S2.py` |

The two evolution surveys use grid size as the first key. The order within `runs` is synchronous, 1+log, radiation and 1+log with Gamma driver. `shell_m2` is $P_j$ and `shell_gw_obs` is $T_j$, the result of applying a free-wave template to the filtered redshift. `shell_fit_res` is a mean over active mode–polarization pairs. `york_and_std.Om_At` is a **total**. The second entry in `york_and_std.bins[j]` is the corresponding shell contribution. The first entry is the metric diagnostic and the third is a count of grid wavevectors. Runtime fields are machine dependent.

The revision retains these quantities in the replay drivers and adds pooled residuals where computed. `summary_metrics.json` summarizes the preserved simulation archives. Use `python3 code/review_metrics.py --json` to print it.

## Radiation-era and ray checks

* `b1_response.json` comes from `python3 code/b1_response.py`. It contains references, forward tests on the two excited modes, and changes under numerical refinement. The three model fits to a common signal and the calculation with the endpoint shift removed from the signal are distinct experiments.
* `snapshot_B1_*.json` comes from `python3 code/benchB_dpw.py 0.05 --snapshots-only` and the same command at 0.01. The finite-difference metric **total** is `Om_met`. The entry `metric_bins["1"]` is its first bin. The independent driven-tensor target is `omega_reference` in `b1_response.json`.
* `B2_shooting.txt` records the original chart S failure and the changed finite-difference test. The suffix `_matched` means the displaced and undisplaced calls in the shooting Jacobian use the same step size.
* `skies/*.npz` stores losslessly compressed arrays. Load with `numpy.load(path, allow_pickle=False)`. The axes of `z` are tag $x,y,z$ followed by sky $\mu_z,\varphi_z$. `mus`, `wmu` and `phis` give the Gauss–Legendre nodes, their weights and the uniform azimuths. The angular weights are `wmu` times $2\pi/n_\varphi$. Also stored are box side `L`, affine length `R`, receiver proper time `tau_r` and integration diagnostics. B1 includes emitter proper times `tau_e` and coordinate reception events `tr_x`. Each coordinate time in chart N is $\eta-1$. A stored minimum shooting Jacobian is a numerical diagnostic, with the initial value 1 when no Newton correction is needed.
* The filenames `2d128_sync` and `3d32_sync` denote the baseline synchronous replays at angular orders 12 and 8. Suffixes `_q16` and `_q20` specify finer angular orders, as does `_q12` in 3D. For these replays the baseline length and step limits are fixed. The `quad64_q12fine` control halves the two integration steps at the same angular order as `quad64_q12`.
* `sky_audit.json` comes from `python3 code/sky_audit.py --json` and uses the case name as its first key. `mean_relative_residual` and `active_count` correspond to the archived cut. If every pair is below the cut, the mean is undefined and is omitted for that shell. `pooled_relative_residual` uses every pair in the shell. `max_condition_2` is the maximum matrix condition number in that shell. B1 `endpoint_probe` uses the emitter's proper time in the radiation background. It leaves the original design matrix unchanged.

`python3 code/direct_fit_check.py` checks all the saved fits by direct sums. Its last three rows give the original and the two modified template values for the finer B1 chart N rays in Section 5.2.

`make verify` checks the tables and re-fits the posted skies without simulation snapshots. For fresh traces use the commands in Section 6 and `python3 code/sky_audit.py --work`. Fresh outputs go under `PC_WORK`, by default `.tmp/PC-003788`. One can inspect either set of skies without overwriting the other. An interrupted evolution must be regenerated. The `--reuse` option of `replay_sky.py` requires a finished evolution saved with `--keep-evolution`.
