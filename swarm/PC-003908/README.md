# PC-003908 · Reproducing the revised 2D mode analysis

[Solution](solution.md) · [Revised issue](issue.md) · [Review response](RESPONSE.md) · [Historical inputs](posted/README.md)

The original frequency averages and synthetic trials are preserved for the historical comparisons. **The real-mode rows supplied here are from a new simulation.** The archived run lacked mode rows and a generator dependency. The replacement includes the new generator, coordinates and per-mode output. All commands below run from the directory containing this README. Tested with Python 3.10.19, the packages in `requirements.txt` and g++ 11.4 on little-endian Linux. The Python checks using saved tables require no compiler.

## Quick check from the supplied tables

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 summarize_and_plot.py --outdir results
python3 verify.py --tables results
```

Expected totals are **125 configurations, 11,829 mode-window rows, 10,422 distinct modes and 1,395 peak records**. With no arguments `summarize_and_plot.py` reads all eight sets of rows beside the script and rewrites the summaries there. The following two commands independently select the historical analysis or a single rerun ensemble.

```sh
python3 audit_posted.py --outdir history
python3 summarize_and_plot.py --prefixes pipl_lo_1024:pipl_lo_1024 --outdir single
```

`--prefixes` takes one or more `label:path/to/prefix` arguments with the final `_modes.csv` omitted. The prefix also selects the accompanying sensitivity, elastic, spectrum, refitted-window and synthetic files when present. Four low-temperature sizes are needed for the slope tables. Use distinct output directories for subset runs.

## Optional compatibility check with the posted script

The original `posted/summarize_and_plot.py` is preserved for this test and checked against its Git blob ID by `audit_posted.py`. Run the following from the directory containing the new mode tables. Use a fresh output folder because the historical script also writes its own copies of the synthetic trials.

```sh
python3 posted/summarize_and_plot.py --outdir compatibility --prefixes \
    pipl_lo_512:pipl_lo_512 pipl_lo_1024:pipl_lo_1024 \
    pipl_lo_2048:pipl_lo_2048 pipl_lo_4096:pipl_lo_4096 \
    pipl_hi_512:pipl_hi_512 pipl_hi_1024:pipl_hi_1024 \
    pipl_hi_2048:pipl_hi_2048 ka_1024:ka_1024
python3 - <<'PYTHON'
import pandas as pd
def read(path):
    return pd.read_csv(path).set_index(["label", "bin_fb"]).sort_index()
old = read("compatibility/freq_summary.csv")
new = read("freq_summary.csv")
point = [k for k in old if not k.endswith(("_lo", "_hi"))]
pd.testing.assert_frame_equal(old[point], new[point], check_dtype=False,
                              check_exact=False, atol=1e-12, rtol=1e-12)
print(len(old), "frequency windows matched")
PYTHON
```

The two scripts give the same point estimates in all 75 frequency windows on the **new** modes. Interval columns are excluded because the original used 1,000 resamples and the revision uses 4,000. The primary comparison with the historical experiment uses `posted/freq_summary.csv`.

## Inspect a single peak mode

```sh
python3 inspect_mode.py --label pipl_lo_1024 --cfg_id 0 --mode_idx 17 \
    --figure mode.png --fields fields.npz
```

Choose any `bin_fb == 1` row from a `<label>_modes.csv` file. Omitting `--mode_idx` selects the mode closest to the reference among those rows in that configuration. The Python code reconstructs the Hessian from `configurations.zip`, locates the eigenpair near the stored frequency, decomposes it with direct QR and OMP, and checks the selected columns, coefficients and explicit leave-one-out weights. The NPZ contains positions, the box length, `psi`, `projected`, `residual`, `fit`, `unexplained`, and the fitted contribution of each selected atom in the columns of `atom_fields`. Displacement coordinates are interleaved x, y by particle. Atom fields sum to the fit. Their individual squared norms need not sum to its squared norm.

## Run the simulation and analysis

Use new work directories. The driver compiles `gen_configs.cpp` with the local `glass2d.hpp` and sets numerical libraries to one thread. It runs ensembles in the order of `ensembles.csv`. The default source is the archived **replacement** coordinates.

```sh
python3 reproduce.py --work smoke --labels pipl_lo_512 --max_cfgs 1
python3 reproduce.py --work replay --run_synth
python3 verify.py --modes replay/analysis --tables replay/summary --compare_release
```

The second command rebuilds all eight ensembles. The last command also compares each sampled and reselected mode with the supplied tables, requiring equal raw counts and peak atom identities. The floating-point tolerance is $10^{-7}$ absolute plus $10^{-8}$ relative for that comparison. For a smaller seed-based run and, separately, a full regeneration including the coordinate package, use

```sh
python3 reproduce.py --work seed_test --source fresh --labels pipl_lo_1024 --max_cfgs 1
python3 reproduce.py --work fresh --source fresh --run_synth
python3 pack_coordinates.py --data fresh/data --outdir repacked
```

The seed formula, sweeps and swap settings are documented in the generator and `ensembles.csv`. Random draws and path-dependent minimization can be sensitive to changes in compiler or math libraries. The archived positions avoid these differences. On replay the preparation step count is marked −1 in the work directory. `preparation.csv` in this release comes from the fresh minimizations. For existing complete `data/<label>/c*.{cfg,hess,bulk}` inputs, `--source existing` reruns only analysis and summaries. `--analysis_only` skips aggregation. `--run_synth` produces the separate new controls at 1024. A smaller smoke test does not reproduce an ensemble average.

For a standalone build and checks of trial energy changes, mechanical derivatives and mode extraction, run

```sh
g++ -O3 -std=c++17 -ffp-contract=off gen_configs.cpp -o gen_configs
g++ -O3 -std=c++17 -ffp-contract=off test_engine.cpp -o test_engine
./test_engine > engine_test.csv
python3 verify_physics.py --outdir physics
```

`verify_physics.py --first` restricts the mechanical checks to configuration 0 of each ensemble. `--labels` can further restrict the selection. The full check reconstructs every Hessian and relaxed modulus in Python and performs extra finite differences and a direct peak-mode check for configuration 0 in each ensemble.

## Repeat the sampling check

For low-temperature PIPL the following commands check the stored uncapped rows and recompute those rows from particle positions, respectively.

```sh
python3 verify_windows.py --tables_only
python3 verify_windows.py --outdir all_windows
```

The second command is slower. It uses a single shift-invert interval extending beyond the peak window, direct QR of the explicit waves and dense OMP. It keeps every mode in the primary half and peak windows. It checks the subsampled indices, frequencies, squared norms and counts against the main CSVs. It also compares the selected atom indices and weights and the spatial centers of the sampled peak modes against the exported records. Use `--labels pipl_lo_512` for a smaller calculation. The first command reads the supplied `*_uncapped.csv` and rewrites only the uncapped summaries.

## Reading the data

| Files | Contents |
|---|---|
| `posted/freq_summary.csv`, `posted/*_vdos.csv`, `posted/*_elastic.csv` | Archived averages and the five full-spectrum reference inputs. `posted/README.md` gives the provenance and the limit of the historical audit. |
| `posted_comparison.csv`, `posted_scaling.csv`, `posted_references.csv` | Selected historical means, integer count totals derived from those means, fits and recovered window centers. |
| `synth_<label>.csv`, `synth_summary.csv`, `eshelby_by_count.csv` | Original trials, summary by background and test family, and Eshelby means by planted number and mixing parameter. `center_recall` and `center_prec` use WS for Eshelby and OMP for in-dictionary trials. |
| `<label>_synth.csv`, `new_synth_summary.csv` | Synthetic controls on the new backgrounds. The file-name order distinguishes the two sets. |
| `configurations.zip`, `preparation.csv`, `ensembles.csv` | Each `<label>/c<cfg_id>.cfg` holds int32 particle count and model ID, float64 side length and strain, then three float64 arrays for x, y and diameter and an int32 species array. The CSVs give seeds, preparation results and parameters. |
| `<label>_elastic.csv`, `<label>_vdos.csv`, `sample_summary.csv` | Per-sample mechanical properties and numerical checks, full-diagonalization spectra where available, sample totals and reference frequencies. `w_max` and direct peak estimates are blank when the full spectrum was not computed. |
| `<label>_modes.csv`, `<label>_components.jsonl.gz` | Primary per-mode rows and detailed peak selections. See keys below. |
| `freq_summary.csv`, `peak_summary.csv`, `freq_summary_noL.csv`, `tail_summary.csv` | Per-window and peak statistics, a cut at $f_L<0.05$ with at least ten modes, and the lowest eight positive modes per configuration. |
| `scaling.csv`, `scaling_bootstrap.csv` | Log–log fits on four size means and paired resampling of configurations within size. The column `slope_1024_up` omits 512 to use a common reference. |
| `<label>_refit.csv`, `reference_check.csv`, `reference_scaling.csv` | Half and peak windows reselected using the new full spectra, with the same decomposition for a given mode. |
| `<label>_uncapped.csv`, `uncapped_summary.csv`, `uncapped_scaling.csv` | All half and peak modes from the direct low-temperature check. The flag `in_main_sample` marks modes in the primary tables. |
| `<label>_sens.csv`, `sens_summary.csv` | Sensitivity of spatial counts to the projection multiplier and threshold on the first four configurations at sizes up to 1024. |

For each label the main CSV key is `(cfg_id, mode_idx, bin_fb)`. IDs start at zero, after dropping translations for the mode index. `bin_fb` gives the nominal ratio to `w_ref`, with −1 for the tail. `om_over_wBP` is the actual ratio to that reference. Count distinct modes by `(cfg_id, mode_idx)`. Neighboring windows and tail samples may share modes. Empty windows are omitted.

* `f_pw`, `f_res`, `f_qlv_omp` and `f_unexpl_omp` are fractions of the entire squared mode norm. `f_qlv_omp` is the reduction in squared residual from a fit. `mean_explained` averages `f_qlv_omp/f_res`, while `ratio_of_means` divides their sums. `M_pw` and `M_dict` are the plane-wave dimension and number of dictionary atoms. `f_pw_null=M_pw/(2N)`, `f_pw_exc=(f_pw-f_pw_null)/(1-f_pw_null)`.
* `PR` is the particle participation ratio, `N_PR` its product with $N$ and `pr_res` the particle participation ratio of the normalized residual. `K_*` counts and their effective, absolute and 1% variants are defined in Section 3 of the solution.
* Each line of the gzip file is a peak record keyed by `(cfg_id, mode_idx)`. `cc_centers` and `ws_centers` are **particle indices**. Their weights are the assigned fractions of the residual. `atom_centers` are **disk coordinates**. `atom_ids` index the deduplicated dictionary in increasing local frequency. `coefficients` and `loo_weights` follow selection order. The largest absolute coordinate fixes each sign.
* `_lo` and `_hi` on means denote the central 95% of 4,000 resamples of contributing configurations, blank for a single configuration. The draws use NumPy seed 0 within each group. The paired slope calculation uses seed 3908. `_q25`, `_median` and `_q75` describe the empirical distribution over sampled modes, distinct from uncertainty on an average.
