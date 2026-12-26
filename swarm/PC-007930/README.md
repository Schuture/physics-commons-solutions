# PC-007930 · Thermal and rate rounding at shear startup

[Solution](solution.md) · [Revised issue text](issue.md) · [Claim](result.json) · [Reviewer reply](RESPONSE.md)

This is a **partial result at finite size** for a 2D thermal Eshelby elastoplastic model (EPM) at fixed preparation. At T = 0 and strain rate 0.03 over L = 64–512, the 10–90% strain width and plastic participation ratio vary little, while the mean drop decreases from 0.40041 to 0.37634. At rate 0.003 and T = 0, L = 128, 256 and 512 give chord spacings 22.2, 31.8 and 51.6 and participation ratios 0.142, 0.124 and 0.109. These sizes are kept separate. At T = 0.01 and L = 128, decreasing the rate from 0.003 to 0.0001 lowers the mean drop from 0.29614 to 0.24502 and the width from 0.03771 to 0.00411. Participation falls from 0.13589 to 0.07605. The particle-glass checks are limited.

## What the replay measures

Each T = 0 propagation-time run starts from **its own sample's athermal quasistatic (AQS) peak**, defined by the state just before its largest avalanche. The external drive then stops and the stress relaxes. The mean starting stress falls from 0.79400 at L = 16 to 0.67074 at L = 384. The effective fit τ_SB ≈ (2.085 ± 0.114) L^(0.3947 ± 0.0118) includes this change in starting stress. It does not give a size exponent at a common imposed stress.

The first ten rows of `epm_data/02_tau_sb.txt` give the size series (seed 201). It uses 60 runs at L = 64. The final seven rows give a separate temperature control at L = 64 (seed 202). Only in this latter comparison are the same 40 individual starting states reused as T changes. The common ensemble mean is 0.72995. Both series are available at run level in `epm_data/replay_samples.csv`. See Section 5.1 for the trigger and retry rules.

## Rebuild the analysis

Use Python 3.9 or newer with NumPy and SciPy. Run these commands from the folder containing this README.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_epm.py
python3 analyze_glass.py
python3 tables.py --check
python3 replay_check.py
python3 verify_revision.py
```

The analyses write to `analysis_out/`. Running `python3 tables.py` prints all ten numerical tables. With `--check` it compares the recalculated tables with the ones in the solution. The replay check recomputes means and standard errors from the individual runs to the precision of the archived summaries. The independent check profiles the replay power fit over its exponent and compares the driven results with the source rows. Run `python3 plot_sizes.py` with Matplotlib to redraw both figures.

## Data guide

| File or field | Interpretation |
| --- | --- |
| `epm_data/01_convergence.txt` | Time-step tests, AQS and slow-rate reference at L = 64 |
| `epm_data/02_tau_sb.txt` | Sample-specific zero-drive replays, with initial stress in `spk` |
| `epm_data/03_main_grid.txt`, `03b_main_tail.txt` | Driven size and temperature grid plus AQS reference, with the tail taking priority for repeated keys |
| `epm_data/04_highT_steady.txt` | Additional 25-run temperature sweep at L = 64 and separate L = 32 tests |
| `epm_data/05_robustness.txt` | Barrier, annealing and delay controls |
| `epm_data/06_window_check.txt` | Eleven same-seed extensions, compared with their original records in Section 5.4 and `window_checks` in the EPM summary |
| `analysis_out/epm_main_grid.csv` | One row per mode, L, T and rate. Select `mode=dyn` for driven startup |
| `analysis_out/epm_summary.json` | `finite_size` contains measured rows and percent changes between measured endpoints. `replay_size_scan`, `tau_sb_fit` and `replay_temperature_control` distinguish the two replay protocols |
| `glass_data/`, `analysis_out/glass_summary.json` | Particle protocols, stress curves, snapshots and summaries |

In the driven grid, `dsig`, `dgam1090`, `tau` and `med_tau` give mean drop, mean strain width, mean duration and median duration. `pr_p`, `xi` and `nb` denote participation, chord spacing and mean band count. Parenthetical uncertainties in raw EPM summaries are standard errors except for `gpk`, which reports the sample standard deviation. `gdot` in AQS and replay rows is an unused default. The replay field `dgam1090` duplicates the time, with no added strain during the replay.

## Reproduction options

| Command | Work performed |
| --- | --- |
| `bash reproduce.sh --analysis` | Rebuild both analyses and check the grid, the replay data, the fit and the tables |
| `bash reproduce.sh` | Also compile the C programs, compare the kernels, print the particle stress-gradient check and compare five EPM summaries with the originals |
| `bash reproduce.sh --review` | Repeat all 17 replay ensembles, 32 selected driven grid points, the 11-temperature sweep and 11 extended records. Compare with the packaged data, ignoring only elapsed run times |
| `bash reproduce.sh --all` | Rebuild the production EPM and glass datasets used here, including parent configurations, and analyze the fresh files in the scratch directory |

The last two options are longer single-core runs. The default build directory is `.tmp/reproduce` in this folder. Set `PC007930_TMP` to use another scratch directory. The full rebuild uses its `raw/` subdirectory and preserves the distributed input files. The historical auxiliary curves in `glass_data/probe/` are unused and outside the rebuild.

## Rerun compiled checks

Bash and GCC with the math library are needed for `bash reproduce.sh`. To rerun the ten sizes and the temperature control directly, build `epm2d.c` and point the replay check at the executable. This compares the fresh summaries with the archived ones, ignoring elapsed time, and writes a new CSV to scratch space.

```bash
mkdir -p .tmp
gcc -O3 -march=native epm2d.c -lm -o .tmp/epm2d
python3 replay_check.py --binary .tmp/epm2d --samples .tmp/replay_samples.csv
cmp epm_data/replay_samples.csv .tmp/replay_samples.csv
```

Numerical trajectories can vary with floating-point code generation. A strict comparison of fresh summaries is a reproducibility check for compatible builds. The table and fit calculations from the archived inputs do not require rerunning the simulations.

To repeat just the driven comparisons or just the changes in final strain, use the same executable.

```bash
python3 rerun_startup.py .tmp/epm2d --review
bash run_window_check.sh .tmp/epm2d .tmp/windows.txt
```

The window checks keep all seeds and run counts fixed. At rate 0.03, extending the L = 512 record at T = 0 leaves participation unchanged at 0.30194. At T = 0.01 it changes from 0.27915 to 0.30926. At rate 0.003 and T = 0 the L = 128, 256 and 512 drift remains when all records extend to strain 1.20.
