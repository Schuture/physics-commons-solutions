# Reproducing PC-011573

[The revised solution](solution.md) reports **all-mode, finite-window** slopes in unpinned 3D bidisperse harmonic spheres. The direction of the observed change is expected from the known crossover. A participation ratio (PR) cut is a diagnostic of the sampled modes. No separate weakly hybridized localized-mode exponent or common curve in $\omega/\Delta Z$ is inferred.

[issue.md](issue.md) contains the revised issue summary. All commands below run from this folder.

## 1. Verify the reported comparisons

```sh
python3 audit.py
```

This uses the Python standard library. It checks all 15 runs against both posted aggregate files, reconstructs the two elastic frequency scales, checks coverage of the fitted windows, recomputes the pressure regressions and compares regenerated tables with [review_tables.md](review_tables.md). Use `python3 audit.py --write` to rewrite the tables.

* [summary.json](summary.json) and [summary_table.csv](summary_table.csv) are unchanged records of the earlier calculation. The CSV is a subset of the JSON. Recomputing from them checks extraction and arithmetic. Independent refits require individual modes, as in step 2.
* For each run, `fits["0.05_0.12wD"]` gives the headline fit. Its `n_npr_le_50` and `n` supply the numerator and denominator of the headline share. `med_npr_02_06` and `fits["0.02_0.06wD"]["n"]` describe the **lower** window only. `wstar_fits` uses the mean excess coordination in reduced units, without an independently measured crossover frequency. A missing fit or a null in the archive is not a zero.
* The archival field `F_loc10_05_over_u5` is the cumulative fraction of modes with PR ≤ 0.10 through 0.05 times the Debye frequency, divided by 0.05⁵. That name does not establish localization. The earlier bond-operator and ordinary-glass summaries are retained for provenance. Neither enters the sphere fits. The ordinary-glass simulations and the archived bond fits were not reanalyzed.
* [plot.py](plot.py) draws [windows.png](windows.png) from the archive with configuration-bootstrap errors for the participation shares from [participation.csv](participation.csv). Run `python3 plot.py` with Matplotlib to regenerate it.

## 2. Refit individual modes

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_jam.py
```

The refit requires NumPy. All 15 runs enter the aggregate tables. We reran the five high-pressure ensembles, the four $N=256$ ensembles in the review's two pressure pairs and the $N=512$ ensemble at $10^{-5}$ using the replay grid in §3. Replays are never added to the original sample.

* [runs/](runs/) contains the eight reruns that match the archived summaries. The matching high-pressure runs cover 739 retained packings.
* [replay_difference/](replay_difference/) contains the data and tables for $N=256$, $p=10^{-4}$, base seed 602. The posted recipe yielded 172 retained packings out of 196 tested, versus 175 out of 198 in the archive. The archived aggregates do not specify which configurations were retained. Each refit uses the mean coordination from its own sample. See §3 below for a direct check.
* The same subfolder holds the $N=512$, $p=10^{-5}$ rerun. Base seed 701 and 120 attempts led to 102/117 retained/tested versus 104/120 archived. This size has only ranges of attempt counts and seeds in the original directions. The exact run parameters for that point in the archive are uncertain.

Each replay consists of a pair of gzipped CSVs. The configuration file contains all recorded stability tests. Attempts failing before that test have no row. Only retained configuration IDs have a mode file entry. Each mode row gives the configuration ID, zero-based rank, frequency and PR on non-rattlers.

[analyze_jam.py](analyze_jam.py) checks configuration IDs, stability cuts, contact counts, eigenfrequency order, frequency coverage and consistency of the lowest eigenvalue. It computes each run’s scales and reselects the modes. For `runs/` it compares counts, means, lower-window medians and all-mode fits with the archived values. It checks the CSV tables in both groups against their own regenerated output. To write both sets of tables to a fresh folder, run `python3 analyze_jam.py --out recomputed`.

* [refits.csv](refits.csv) records the mode count, number of contributing packings, density fit, bootstrap SE, number of usable resamples and PR summaries for each replayed window. It covers all four archived Debye intervals and the reported $\omega/\Delta Z$ intervals for each replay, plus the narrower $[0.05,0.10]\omega_D$ interval from the original ordinary-glass comparison. The auxiliary $[0.08,0.16]\omega_D$ interval reaches above the nominal first sound frequency for $N=1024$ and is included only to check the archive.
* [participation.csv](participation.csv) reports the median and counts for $N\,\mathrm{PR}\leq40,50,60$ in $[0.05,0.12]\omega_D$. The two subdivisions are $[0.05,0.08)$ and $[0.08,0.12]$ in $\omega/\omega_D$. The SEs for the median and for the fraction at 50 are sample standard deviations after resampling whole packings. Each replicate pools all contributing modes. The last three columns give the number of modes through $0.03\Delta Z$, the largest $\omega/\Delta Z$ at or below the cutoff and the first above, pooling all retained configurations. They can be compared with the upper bounds in table E. A blank indicates an empty set or insufficient coverage.

For $a\le x\le b$ the refit takes the mean of $y=\log(x/a)/\log(b/a)$ and solves $\bar y=(1-e^{-z})^{-1}-1/z$ for $z=(s+1)\log(b/a)$ by bisection. We retain the posted fitting convention of at least 15 modes with a solution in $[-0.98,25]$. These are numerical reporting limits. Each bootstrap draw samples as many configurations as were retained, with replacement, including packings contributing no modes. Scales and cuts stay fixed. Replicates missing a valid fit are dropped when estimating an SE, which makes the uncertainty of sparse fits especially tentative. The replay uses NumPy's `default_rng`, restarted for each window, with 400 draws and seed 11 for Debye windows and 300 draws and seed 19 for coordination windows. The settings reproduce the corresponding reported SEs for the runs in `runs/` to within $10^{-6}$.

The auxiliary matched-window sphere SEs use the same 400-draw convention. This is a fresh estimate of sampling error for that narrower interval, which was absent from the archived sphere tables. All five high-pressure point estimates round to the originally reported values. In the order of the rows in §5 of the solution ($p=0.1$ first), the new SEs are 0.38, 0.27, 0.29, 0.61 and 0.38. The earlier text quoted 0.38, 0.25, 0.28, 0.65 and 0.39. We use the reproducible 400-draw estimates throughout §6.

## 3. Generate spectra from seeds

[run_grid.csv](run_grid.csv) lists the design used here. For $N=256$ the original commands specify the attempt count, mode count and seed of each run. For the larger systems the post gives ranges. We pair consecutive seeds with increasing pressures, take 60 attempts for each $N=1024$ run, and take 120 attempts at the two lowest pressures and 140 elsewhere for $N=512$, consistent with the reported run totals. The resulting 2,140 planned attempts describe this reconstruction. The archive directly records 2,133 tests and 2,031 retained packings. With a C++17 compiler, OpenMP, LAPACK and BLAS, a single-run example is

```sh
python3 simulate.py N256_p1e-1 --out replay
python3 analyze_jam.py --input replay --compare --out recalculated
```

Use `python3 simulate.py --all --out full_replay` followed by `python3 analyze_jam.py --input full_replay --out full_tables` to request the entire sphere grid. This option is considerably slower than the checks above. Use `--compare` only to demand strict agreement with the archive. Among the ten bundled replays, two differ from the archive; on the full reconstructed grid, the additional $N=512$ runs at $p\le10^{-2}$ (where only seed and attempt ranges were posted) also yield independent realizations, whereas `N1024_p1e-2` and `N1024_p1e-3` match. The simulator uses one thread. Its compile command is

```sh
g++ -O3 -march=native -fopenmp -std=c++17 jam3d.cpp -o jam3d -llapack -lblas
```

The driver calls `jam3d run N p_target attempts k_modes 0 seed prefix`. The 0 skips the optional bond calculation performed after normal-mode analysis. Running in batches does not change the random seeds. For a batch starting at offset $j$, the base seed is increased by $1000003j$ and $j$ is added back to the local IDs when merging. Completed batches of an interrupted single run are reused when repeating that command. For a multi-run replay, specify just the unfinished labels when resuming.

The frequency files retain 10 significant digits and PR retains 7. The simulator uses a dense eigensolver up to 520 non-rattlers and a restarted Lanczos solver above that. For the latter, the code can return the available Ritz pairs at its 160-restart limit. The recorded frequencies and PRs omit residuals, so agreement with an archived fit checks reproducibility without independently bounding the eigensolver error. The replay environment used GCC 11.4, LAPACK/OpenBLAS, NumPy 2.2.6 and Matplotlib 3.10.8. Floating-point contraction, random-number library implementations and eigensolvers can differ across builds. Small changes during minimization may even select another local minimum. Omit `--compare` when analyzing a different realization. The archived inputs and bundled replay data can be checked without recompiling.

### Control for the differing run

For $N=256$ at $10^{-4}$ we also compiled the original simulator and repeated its unbatched command with the bond calculation enabled. It gave 172 retained, 24 unstable and 4 failed before testing. Its configuration and mode files were byte-identical to the two batched rerun files after decompression. The difference from the archived 175 retained therefore persists with the original command. We do not know the reason. The source in this folder differs from the original only in comments. To repeat the control, compile as above, then run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p direct
./jam3d run 256 1e-4 200 60 1 602 direct/N256_p1e-4
gzip -cd replay_difference/N256_p1e-4_cfg.csv.gz | cmp - direct/N256_p1e-4_cfg.csv
gzip -cd replay_difference/N256_p1e-4_modes.csv.gz | cmp - direct/N256_p1e-4_modes.csv
python3 analyze_jam.py --input direct --out direct
```

The first two comparisons test byte agreement on a matching build. The final command estimates the fits on the actual generated data, including on systems that give a different realization.

## 4. Optional check of the exponent solver

Run `python3 verify_fits.py` with NumPy and SciPy. This tests the score inversion against numerical integration of known conditional densities, then maximizes the original likelihood directly on each replayed sample with a reported fit. It checks the point estimates independently of the bisection solver. It does not classify modes or validate an asymptotic power law.

## 5. Resample the frequency scales

Run `python3 scale_check.py` with NumPy to check [scale_check.csv](scale_check.csv), or add `--write` to regenerate it. This tests the two selections raised in the review on the available replays. It prints the differences between the rerun slopes, with combined SEs for independent pressure runs. The `archive_match` column identifies whether a row comes from the group checked against the archive. The second contrast uses the differing rerun and is distinct from the archived contrast in table B. For the high-pressure headline fits, every bootstrap sample gives new means of $\phi$, $K$ and $G$ and thus a new $\omega_D$. For the like-window comparisons, each sample gives a new mean $\Delta Z$. The script reselects the modes at the new endpoints and refits. It repeats the calculation on exactly the same samples with fixed endpoints as a check against `refits.csv` and `participation.csv`. The two columns for each statistic give alternative estimates of its SE. They should not be added in quadrature. Share errors in the CSV are fractions, so multiply by 100 for percentage points.

## 6. Check whether appending attempts would reconcile the totals

Run `python3 verify_replays.py` (standard library). The check assumes that the archived means are arithmetic means of retained rows, with the same field definitions as in `jam3d.cpp`. It tests only the hypothesis that all the recorded rerun rows are unchanged and extra attempts account for the remaining difference. For a field $X$ multiply the archive mean by its retained count and subtract the sum over the retained rerun rows.

* For $N=256$ at $10^{-4}$, the three additional retained rows would need a total $G$ of $-0.024764692$. Each retained row requires a positive $G$.
* For $N=512$ at $10^{-5}$ the two additional retained rows would have to contribute a total of 0.0234210130 to `dZ` minus `dZ_raw`. These fields differ by $6/N_{\rm nr}$ per row. The lower bound is $12/512=0.0234375$. The gap exceeds the allowance of $4.1\times10^{-7}$ for summation and the ten-significant-digit output of the four added field values.

This rules out a change in the number of attempts alone under those assumptions. It does not distinguish changes in the configuration stream, numerical trajectory or original aggregation.
