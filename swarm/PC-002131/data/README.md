# Data and reproduction guide

All paths in this guide are relative to the solution folder. Start with [the solution](../solution.md), [derivations](../DERIVATIONS.md) and [separate replication design](../VALIDATION.md).

## Reproduction options

Run one of the following commands there. The modes are alternatives. Simulations and analyses run serially, with numerical libraries limited to one thread.

| Command | Work done |
|---|---|
| `bash run_all.sh --audit` | Read-only Python standard-library checks of the individual fits, calibration, counts and width intersections. |
| `bash run_all.sh --replay` | Compile the original recording procedure with the eight replay configurations and compare the resulting 120 rows with `data/replay.csv`. |
| `bash run_all.sh --analysis` | Recompute all derived tables and plots from the supplied primary files, including independent likelihood fits to all scan and replication histograms. End with the audit. |
| `bash run_all.sh --review` | As above, also regenerate the controls, replays, neighborhood scans, length and rounding checks and separate replication. Reuse the original grid and PMFs. |
| `bash run_all.sh --all` | Also regenerate the 214 original summary rows and 37 original PMF files. This is the default. |

An additional check, `python3 verify_tables.py`, compares 507 numerical entries in the quantitative tables in §§3–5 of the supplied manuscript with the CSVs and result records. It uses Python 3.10 or newer and assumes the supplied table layout.

The analysis uses Python 3.10.19 and the versions in [requirements.txt](../requirements.txt). The C++ drivers use only standard headers and POSIX file routines. The build uses g++ 11.4, C++17 and `-O3` without fast math. Bash, gzip and ordinary Unix file utilities are used by the wrapper. The simulations are much slower than the audit and the analysis. Use the supplied counts for comparisons across systems. The generator is deterministic but different floating-point libraries or compiler options may affect exact trajectory replay. The analysis writes CSV, JSON and PNG files in place.

## Original data and calibration

* `summary.csv` and `pmf/*.csv` preserve the original results. The core is obtained by selecting the exact observation mode at zero phase, at least 200 avalanches and the nearest integer width to one mean IEI, then dropping the length and repeated-seed groups. The old filter on absolute deviation of `dt_mult` from one below 0.15 gives exactly these rows. The summary reports the **realized** width ratio, and the units of `mean_iei` are physical time for the continuous-time check. PMFs give counts by integer value. Entries ending in `_ov` record totals outside histogram support.
* `analysis_results.json` and figures 1–4 are from [analyze.py](../analyze.py). Historical likelihood comparisons on saved PMFs omit overflow and use approximate alternative normalizations. The lognormal score cited in §3 is under `pmf_csn_llr → true_lin_poisson_m0.9990 → D → xmin_fix → llr → vs_lognormal → z`. Reference p-values in that file have no role in the screens.
* [sim_avalanche.cpp](../sim_avalanche.cpp) also exports `control_hist.csv.gz` for the six single-immigrant and five raw-spike controls. Group by label and value and add counts. A size above 100,000 has a separate entry per occurrence. For each duration the file includes the total size of all avalanches of that duration. The analysis checks marginal totals and maxima against the original output.
* [calibrate.py](../calibrate.py) writes `control_fits.csv` (common supports plus capped and historical estimates), `core_flags.csv`, `sensitivity.csv`, `lineage_reference.csv` and `renewal_reference.csv`. In the sensitivity table, half widths are deviations from 1.5, 2 and 2. A KS limit applies strictly to **each** marginal. The entry `off` omits the respective condition. The two control bases are published and common. No renewed choice of limits is made in the local scans. The two numerical bracket widths for the population duration fits reflect tail truncation, excluding roundoff. The size projection uses the Borel generating function, with an estimated quadrature error. The upper index checked for size KS does not truncate that likelihood. A printed zero can mean agreement to machine precision.
* The legacy control columns use different intervals. In `summary.csv` the window fits for true lineages use sizes 10–5,000 and durations 10–300, for raw spikes 5–2,000 and 5–200, and for Poisson zero-level excursions at 0.9995 they use 15–30,000 and 20–400. The legacy `gam_2_30` uses 5–100 for true lineages and raw spikes, 10–400 for those zero-level excursions, and 2–30 for the peak measurements. In `control_fits.csv` and all new peak results the common supports below apply.

## Replays, local scan and separate replication

* [replay.cpp](../replay.cpp) runs the original `run_obs` procedure, with 12 widths and three extra origins at one IEI. The A records have 60 million samples and the old B–D rows have 30 million. See §4 for seeds. This file retains the old output precision.
* [scan.cpp](../scan.cpp) runs a separate multi-threshold detector using the same simulator, random stream and C++ fit routines. `scan.csv` has 12,210 rows. The first five paths are reviewer seeds 777000–777004. For fresh paths the seed is 810000 + 100 times the zero-based job index in the source + the zero-based replicate index. There are 97 paths in total, with two noise amplitudes applied to some paths. For each path and noise ratio there are 9 cutoffs × 12 widths at phase zero, plus 3 extra phases at the central width and cutoff. The column `mult` is the **requested** multiplier, `dt_bins` is the integer width and `phase` the bin shift in samples. Each cutoff has its own interval computed from the first and last peaks. Repeated widths and cutoffs share the same seed.
* [confirm.cpp](../confirm.cpp) writes `validation.csv` with the same layout and 1,665 rows. The 15 additional paths use disjoint seeds. Only 525 rows enter the specified five-width, seven-cutoff test. The other cutoffs, widths and phases remain available.
* `scan_hist.csv.gz` and `validation_hist.csv.gz` are lossless histograms for those two files. Match `id` **within** each file pair. Columns `S`, `D`, `sumS` are space-separated integer arrays, starting at index 1, with internal zeros retained. The first two store marginal counts. The third gives total size at each duration. Divide by the duration count for a conditional mean. These summaries suffice for the reported fits and survival plots. Regenerate times from the seeded simulation to change the detector or rebin.
* [length.cpp](../length.cpp) computes `length.csv` for nested prefixes and literal rational versus rounded widths at multipliers 0.9, 1 and 1.1. Each prefix recomputes the mean IEI. An uncompleted excursion is excluded at a prefix boundary and retained in memory for continuation. The same seed across lengths, bin conventions or drivers identifies the same path.

## Fit columns and derived files

The primary exponents `tau_3` and `alp_2` condition on sizes at least 3 and durations at least 2. The matching KS columns are `ks_s3` and `ks_d2`. The short-window estimates `tau_w` and `alp_w` condition on 3–50 and 2–30 inclusive, and have their own KS values `ks_sw` and `ks_dw`. Counts on the four supports are `n_s3,n_d2,n_sw,n_dw`. Marginal fits require at least 50 observations. `gam_2_30` uses equal-weight log–log regression on duration levels 2–30 with at least 25 examples each. `gamma_n` and `gamma_top` are the number of eligible levels and their maximum. Fewer than three levels give an undefined slope, counted as a failure in any rule requiring that slope. Missing fits are marked by NaN in the original C++ outputs, blanks in derived CSVs or null in JSON.

[revision.py](../revision.py) independently fits the saved histograms using SciPy's Hurwitz zeta and scalar likelihood solves. It checks peak totals, marginal counts, conditional capacity bounds and agreement with the original replays. All means give equal weight to the individual path estimates unless explicitly labeled pooled. SD means sample standard deviation across seeds. The script produces the following files.

| Files in `data/` | Contents |
|---|---|
| `cells.csv`, `centers.csv`, `widths.csv` | Zero-phase cell means, individual central fits and central means by width. The support and seed counts distinguish individual estimates from an average. |
| `paired_changes.csv`, `phases.csv` | Mean and SD of high-minus-low width changes within seed, and mean fits by quarter-bin origin. |
| `stability.csv` | Per-setting numbers of records passing at **every** width in a set. Mean uses 1 alone, near uses 0.90 to 1.10 in steps of 0.05, wide adds 0.8 and 1.2, all uses all twelve. |
| `window_fits.csv`, `windows.csv`, `window_stability.csv` | Individual refits on seven bounded supports, summary statistics and joint width counts. |
| `pooled_fits.csv`, `profiles.csv` | Fits to pooled peak counts and conditional survival curves. A profile at integer x uses probability of at least x, conditional on reaching the lower cutoff. |
| `length_summary.csv`, `rounding_changes.csv` | Means by prefix and bin convention, and exact-minus-rounded changes at 60 million samples. |
| `validation_seeds.csv`, `validation_summary.csv`, `validation_joint.csv` | Per-seed and cutoff decisions over all five widths, counts per cutoff with mean fits at one IEI, and agreement across all seven cutoffs for each record. The file `validation_misses.csv` gives the individual rows that fail the joint criterion. |
| `slopes.csv`, `revision_results.json` | Original level-crossing regressions, denominators, screen counts and maximum discrepancies of the independent refits. |

The flags `pair` and `win_pair` refer only to the original marginal intervals. `strict` and `cal` include both KS values and the conditional slope. For replication, `joint` requires both kinds of marginal pair. [plot_scan.py](../plot_scan.py) produces figures 5–7. [audit.py](../audit.py) recounts from individual records without importing the analysis modules. It also checks that the maximum discrepancy for each refitted quantity used in screening is smaller than its closest finite distance to a screening boundary.
