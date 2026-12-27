# PC-011574 · Cutoff smoothness and fitted glass exponents

**Partial result.** The fitted slopes change with the frequency window even after a participation cut. A test on 0.02–0.06 cannot be extended to all frequencies below the first acoustic scale. See [the analysis](solution.md) for the two size strata, the original and corrected frequency conventions, and the limits of the compression comparison.

## Reproduce the fits

Use Python 3 with NumPy (tested with Python 3.10 and NumPy 2.2). Run the following from this folder. The first command reads individual modes, fits all seven windows and writes the tables. The second independently checks the results. To locate the headline directly, take the three rows of `pooled_fits.csv` with `scale=corrected`, `lo=0.02` and `hi=0.06`. In `summary.json` these are `pooled_N256_N1024` → `m2`, `m3` or `minf` → `0.020_0.060wD`. Use `original_scale_pooled` for the historical calibration.

```sh
python3 analyze.py
python3 verify.py
python3 archive.py
python3 replay.py
python3 tables.py --check
```

* `summary.json` and `summary_table.csv` give the run means and per-size fits. The corrected bulk modulus is the one used in the primary analysis. Each pressure ratio is the ratio of means. For example, at N = 256, Tₚ = 0.10 and ρ = 1, corrected p/K is 0.11455, 0.09281 and 0.07887 for m = 2, 3 and ∞, respectively. At N = 1024 the respective values are 0.11480, 0.09297 and 0.07894 with K = 19.733, 22.070 and 21.630. The compressed m = ∞ control at N = 256 and ρ = 1.3 has K = 104.873 and p/K = 0.15253.
* `pooled_fits.csv` gives one row per window, taper and frequency convention. Select `scale=corrected` for the revision and `scale=original` for the audit. Counts refer to modes. Uncertainties use independent parent chains as resampling units. The two size strata are resampled separately. The p-values use a nominal one-degree-of-freedom likelihood-ratio reference. `normalization_check.csv` compares the new run means with the archived statistics.
* `original_fits.json` contains a small extract of the summary from the [posted materials](https://github.com/Schuture/physics-commons-solutions/tree/a3e81b094060d5a987bc3dee45688d1546e426a2/swarm/PC-011574) for comparison, including the historical frequency scales. The corrected fits use the new structure and mode tables. `archive.py` separately recombines the original per-size sufficient statistics in `archive_pool.csv`. To audit the extraction against a separate copy of the original summary, run `python3 archive.py --extract /path/to/old/summary.json --input comparison.json --output comparison.csv`. Use the **pre-revision** summary for that optional command.
* `replay.py` uses the individual mode rows on the old scale. It writes `replayed_fits.csv` and checks all 12 posted pooled estimates, unfiltered slopes, counts, KS distances, likelihood ratios, standard errors and confidence intervals. The inferred bootstrap sorts (size, pid) as pairs of unpadded strings and draws from all 48 parents with replacement, allowing the relative sample sizes to fluctuate. It resets NumPy default_rng to seed 9 for 500 draws per window. This is a reconstruction for comparison with the old output. The main script uses the stratified procedure for **both** scales.
* `python3 plot_windows.py` redraws `windows.png` with Matplotlib. `python3 tables.py` prints the article tables. Use `--update` to refresh their marked blocks.
* To work in a separate directory, use `python3 analyze.py --out rerun/summary.json` followed by `python3 verify.py --summary rerun/summary.json`. The CSVs are written beside the JSON. No network, compiler or unlisted input is needed for refitting.

The six-file pre-revision inventory in `posted_inventory.sha256` identifies the exact input record. The supplement contained aggregate fit outputs and the per-size analysis. The mode files and pooled analysis in this revision were reconstructed. To check the inventory against a separate copy, run the following in the original folder and compare the output with `posted_inventory.sha256`.

```sh
find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum
```

## Fit conventions

* `WINDOWS` lists all intervals. `window_fit` concatenates the dimensionless observations for both sizes. `n_eps1` and `s_eps1` count and fit modes with N × PR > 2. The corresponding unfiltered fields use every nontranslational mode in the interval. The estimates maximize the doubly truncated density likelihood including both endpoints. The `ks` field is a descriptive two-sided distance from the fitted cumulative law.
* The parent bootstrap uses NumPy SeedSequence with entropy [11574, run seed]. It draws multinomial multiplicities with equal parent probabilities. The resampling unit is the whole Markov chain. `se_eps1` uses the sample standard deviation and `ci95` uses the 2.5th and 97.5th percentiles. The recalibrated bootstrap recomputes the retained-structure means of K and G within each size and reselects frequencies. Point fits and bootstrap fits with fewer than 20 modes are omitted. `n_boot` counts usable draws.
* `membership_change` counts filtered modes entering and leaving each interval under the normalization correction. `window_change` gives the difference between 0.03–0.08 and 0.02–0.06 for paired parent draws. `filter_sensitivity` includes alternative participation and top-weight filters. A zero lower endpoint in this diagnostic denotes the single upper truncation on positive frequencies.
* `LR_vs_ghet` is twice the log-likelihood difference against 3 + 2/m in the low-temperature comparison. For high-temperature controls the comparator 2 applies conditionally on marginal stability. `p_vs_3`, `p_vs_4` and `p_vs_ghet` are nominal probabilities, separate from the parent bootstrap.

## Observations and identifiers

The data are **seeded regenerations**. Each prefix in `manifest.json` specifies a potential, system size, density and preparation. The unfiltered low modes, including the modes cut from the primary fits, are in gzip-compressed CSV files. Frequencies are in simulation units. Use the following keys across files.

| File in `data/` | Rows and fields |
|---|---|
| `*_is.csv.gz` | One attempted quench per `(prefix,pid,qid)`. The independent parent chain is `(prefix,pid)`. Keep `conv=1` and `saddle=0`. The fields include force norm, energy per particle, p, corrected K, G, both Born terms, coordination and lowest eigenvalue. Failed quenches can have undefined elastic estimates. |
| `*_modes.csv.gz` | One retained structure and nontranslational mode index `k` per row. `omega` is the raw frequency and `pr` the participation ratio. `w1,w2` are the two largest particle displacement weights. `z_top,kmax_top` give the coordination and maximum radial pair stiffness (floored at zero) of the largest-weight particle. |
| `*_stress.csv.gz` | The retained first quench of each parent. Absolute pair or absolute summed particle shear stress in box-volume units before division by G. |
| `pilot_*.csv.gz` | Two m = 3 comparisons at pid = 0. Columns marked ref use the original neighbor search and dense (256) or Lanczos (1024) solver. Test columns use the accelerated search and projected inverse solver. |
| `rejected_dense.csv` | Dense first six eigenvalues, in ascending order including translations, for the three failed low-temperature N = 256, m = ∞ quenches. |

`analyze.py` checks the parent inventory, quench selection, sequential mode indices and coverage. Use `N*pr > 2` and divide by the run-specific Debye frequency **before pooling**. Parents without any selected modes remain in the bootstrap. The stored low spectra are intended for windows ending at 0.10 or below.

## Optional regeneration from seeds

The numerical work is already supplied. To repeat it, use a C++17 compiler, BLAS/LAPACK, SuiteSparse CHOLMOD and ARPACK-NG with its C interface. The following is an example for Linux with the development packages installed. The accelerated build uses AVX2. The reference build has no SuiteSparse or ARPACK dependency.

```sh
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -fopenmp -std=c++17 glass3d.cpp -o reference -llapack -lblas
g++ -O3 -march=native -fopenmp -std=c++17 -DFAST_MC -DUSE_INVERSE \
    -I/usr/include/suitesparse glass3d.cpp -o glass3d -lcholmod -larpack -llapack -lblas
python3 regenerate.py --engine ./glass3d --reference ./reference --pilots-only
python3 regenerate.py --engine ./glass3d
python3 analyze.py --data rerun/data --out rerun/summary.json
python3 verify.py --data rerun/data --summary rerun/summary.json
```

The simulation driver runs one parent at a time. It reads the model settings from the manifest and drops the iteration counter when packing the structure CSVs. The minimizer can exit early if no coordinate changes in a refinement step. This can change the iteration count on a rejected trial even when the final coordinates and all reported observables agree. For a single ensemble, add `--only N256_m3_T01`, for example. For a single diagnostic use `./glass3d probe 14 16` or substitute the other pid and qid pairs in `rejected_dense.csv`. The reference executable also supports `probe`. The command prints pid, qid, force norm and the six lowest dense eigenvalues. `regenerate.py` maps the one-parent engine output back to its global parent index and retains a common number of lowest modes within each ensemble.

Each parent uses the manifest base seed plus 1,000,003 times (pid + 1). For the three ensembles with a `first_parents` block in the manifest, the listed initial parents used the indicated dense or Lanczos method. The others used the projected inverse method. For the supplementary controls that did not specify the quench spacing separately, we used the same 25 sweeps as for the primary low-temperature runs. The high-temperature controls use the stated 15 sweeps. All 12 runs match the archived retained counts, first-quench pair counts, p, G and Z at the printed precision.

The production environment used GCC 11.4, OpenBLAS, CHOLMOD 3 and ARPACK-NG on x86-64. The fast search screens candidates conservatively and evaluates energies and cutoffs in double precision. The larger box uses periodic bit masks (`slab_list.h`). The optional solver (`low_modes.h`) projects out translations, applies the inverse of H + 10⁻⁵ I by sparse Cholesky, then checks residuals against H. Reordered sums, random-number library details and floating-point behavior can change trajectories across builds. Use the supplied observations for a direct numerical comparison.

### Bulk modulus cross-check

To reproduce `bulk_check.csv`, use the same thread settings as above. The program starts from the first quench of the first parent of each of four ensembles. For each fractional volume step it relaxes two independent affine perturbations and prints both final pressures, both force norms, the centered pressure derivative, and the two Hessian predictions.

```sh
g++ -O3 -march=native -fopenmp -std=c++17 -DFAST_MC bulk_check.cpp -o bulk_check -llapack -lblas
./bulk_check > check_pressure.csv
```

The verification script recomputes these derivatives from `bulk_check.csv` and compares with the corresponding structure records. Its other numerical checks use the supplied observations, including the two pilot tables and the three rejected quenches. A new simulation on a platform that gives different trajectories can fail those historical comparisons.
