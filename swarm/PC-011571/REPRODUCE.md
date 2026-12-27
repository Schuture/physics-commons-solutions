# Reproducing the revision

Work in the directory containing `solution.md`. Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8 and g++ 11.4.0 were used. Compiling C++ is necessary only for new quenches. The distributed inputs and programs require no network access.

## 1. Tables and figures from the supplied data

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
export MPLCONFIGDIR="$PWD/work/matplotlib"
python3 review_analysis.py --out work/review_checks.json
python3 make_tables.py
python3 make_figures.py --from-summary --fig-dir work/figures
python3 verify.py
```

`review_analysis.py` defaults to writing `review_checks.json` beside the script if `--out` is omitted. `make_tables.py` prints the two seeded-check sections from the distributed checks. `--update` replaces just those marked blocks in `solution.md`. `verify.py` recomputes the numerical checks from the distributed inputs and compares them to the distributed JSON. It also verifies the two generated tables, the printed intervals and references, the integer counts on the cumulative grid and the dispersion inversions. A direct likelihood maximization checks the subset fits independently of the moment solvers. The coordinate checks recompute energies and forces for all saved minima and test Hessian actions against central differences on the first seed at each temperature.

### Original estimates and new calculations

* `summary_results.json` is the posted aggregate dataset. In `ensembles.N4000_Tp0.50` (and analogously for the other temperatures), `weighted_fits.<weight>.mixed_band` holds `beta`, `ci95`, `se_boot`, the number of contributing modes `n` and their total weight `wsum`. The keys `w_CR_exc`, `w_nonPW_band` and `w_Aproj_d` identify CR, PW and D. `upper` has no lower acoustic boundary. `w_Aproj` uses displacement responses. `blam_fit` and `bond_tail_sweep` refer to the eigenvalue density. `subtraction` contains the grid, total and weighted cumulatives and the acoustic fits.
* The archived marginal fits and bootstrap errors are inputs. The original unaggregated production spectra and bootstrap draws were not distributed. The original mixed-band bootstrap used seed 22 and 300 draws from contributing configuration IDs. The pointwise contrast estimates use the two stored standard errors. No pairwise independence of weights on the same modes is assumed.
* The summary preserves the posted mixed estimates, linear subtraction and eigenvalue indices. Missing values are standard JSON `null`. The derived bond-frequency conversions have been removed. Original upper-rank diagnostics unavailable in the archive are `null`. At $T_p=0.08$ the original $N=4000$ sub-acoustic grid had its lower endpoint above its upper endpoint. The invalid grid is omitted, its endpoints are in `wsf_collapse.0.08.excluded` and the corresponding cross-size spreads are set to `null`. The nonlinear continuum has been recomputed from the archived grid and constrained dispersion fits. `review_analysis.py --summary COPY.json --refresh-summary` migrates a **copy** of the original summary. Its pre-revision SHA-256 was `55305678e4902cd5da12e4967bb7634bf86fb9251726f8ef43e603ad94e7ba81`.
* In `review_checks.json` the full-ensemble contrast and subtraction calculations are under `differences` and `subtraction`. `kept_indices` are zero-based indices on the original 35-point grid. `filtered_on_linear_points` uses the identical selected abscissae for three cumulative regressions. `superseded_nl_cont` reproduces the old zeroing of negative coefficients and the old 400-point sum for comparison only.
* The checks under `rerun` all use the balanced, regenerated subset. `fits` gives the three windows and both adjacent contrasts. The archived CR calibration and band edges are fixed. The sample speeds enter the PW mask. The PW basis contains both polarizations with $0<|\mathbf n|\le6$. The CR calibration in `fit_and_plot.py` uses transverse waves with $k<1.2$ and mean squared CR norm below $0.8$, and clips the fitted quadratic coefficient from below at zero. The subset uses double-precision weights. The `nested_samples` records report medians, fitted slopes and mean total weight per sample for the initial groups of seeds in increments of four and for the entire subset. They all use the original cutoffs and fit boundaries.
* The subset bootstrap uses `numpy.random.default_rng(11571)` to draw 5,000 multinomial configuration multiplicities independently for each preparation in order 0.50, 0.14, 0.08. All modes of each drawn configuration travel together. Within a preparation the same draws are used for all weights, windows and pooled frequency medians. Percentile limits are pointwise and condition on the fixed calibration. Small ensembles limit their precision.

## 2. Recompute frequencies and weights from the included minima

```bash
python3 bond_frequencies.py --states data/states.npz --out work/replay
python3 verify.py --replay work/replay
python3 review_analysis.py --data work/replay --out work/replayed_checks.json
```

An independent check of the eigenvalue–frequency relation is available with
```bash
python3 verify.py --particle-basis
```
This solves $S^TSu=\lambda(H+\delta I)u$ with a generalized symmetric eigensolver on the saved coordinates, without using the bond eigenvectors. For each configuration it requests three more eigenvalues than the number above the original cut, checks the count, projects out translations and normalizes each displacement to unit Euclidean norm. It compares the selected $\lambda$ and $\sqrt{u^THu}$ by rank with the bond-space calculation. The test requires each absolute difference to be below $10^{-6}$.

For a quicker numerical test of the bond-space replay, use `--count 1 --skip-repeat` on the `bond_frequencies.py` command and then run `verify.py --replay work/replay`. `--replay` compares all included sample IDs with the original tables. The `review_analysis.py --data` step needs multiple configurations and the solver repeats.

The archive `data/states.npz` contains one float64 array per preparation, with axes (sample, field, particle) and fields $x,y,\sigma$. For every saved square-box configuration `bond_frequencies.py` rebuilds periodic neighbors with a KD-tree and recomputes pair derivatives. `analyze2d.py` assembles the Hessian and compatibility matrix. ARPACK uses a projected, regularized sparse inverse, 54 low harmonic modes after removal of translations, and initially 30 upper bond eigenpairs. The bond solver tolerance is $10^{-8}$. The retained counts are increased if the measured spectrum fails to bracket a requested boundary. No fitted median is used to choose the cutoffs.

| File in `data/` | Fields and use |
|---|---|
| `minima.csv` | Preparation, sample, seed, target sweeps, energy, force rms, speeds, shift, spectral endpoints, ranks, low zero count and maximum harmonic residual norm. |
| `harmonic_modes.csv` | Retained harmonic frequencies, CR, PW and raw dipole weights. The dipole QR space always uses the leading 30 directions. |
| `bond_modes.csv` | Descending rank, eigenvalue `lam`, Rayleigh frequency `omega_R`, squared strain norm `Su2` and relative residual of $S^TSu=\lambda(H+\delta I)u$. The `u_` and `lambda_` columns give squared displacement and fractional compliance below and inside the band. The remainder is above the band. |
| `solver_check.csv` | Sample 0 at each preparation. Counts at the original cuts and maximum absolute changes by rank when reducing the shift to $10^{-10}$ and increasing ranks to 160 and 45. |

In `rerun.frequency`, `omega_R_counts`, `u_mean_shares` and `lambda_mean_shares` are ordered below, inside, above. `base` uses the original unrounded cut. `rounded`, `cutoff_sweep`, `at_common_cut` and `bins_by_lam_over_cut` are separate diagnostics. The bracketed middle 50% in the paper is an interquartile range of directions. It is distinct from uncertainty in the median.

## 3. Recreate the seeded subset from scratch

```bash
m=$(python3 -c 'import json; print(json.load(open("review_checks.json"))["rerun"]["frequency"]["0.50"]["n_cfg"])')
python3 bond_frequencies.py --generate --bins work/bins --count "$m" --out work/new
python3 review_analysis.py --data work/new --out work/new_checks.json
python3 verify.py --bins work/bins
```

For each sample index $s=0,\ldots,m-1$ the seed is `base + 7919*s + 13`. The seed bases are 300000, 310000 and 320000 with target sweeps 900, 3000 and 5500. The driver uses `glass2d batch` with $N=4000$, $\rho=1$, target force tolerance $10^{-12}$, fixed box, diameter block size 1000 and no optional wave propagation. At $0.14$ it first runs 375 sweeps at $0.50$. At $0.08$ it runs 550 sweeps at $0.40$ and 1100 at $0.16$ before the target. `pilot` uses another schedule. Batch generation one seed at a time is equivalent with the base advanced by `7919*s`. Use `--bins work/bins` without `--generate` to reuse existing files. Optional `--cache work/cache` saves per-sample results.

The optional `--bins` check rebuilds each generated minimum from the same coordinates and compares its energy, stresses, force norm, Born terms, neighbor count, $H$, $S^TS$ and affine force derivatives with the values obtained using the exported pair list. This compares the two data paths even if a fresh simulation reaches a different basin.

Floating-point differences and standard-library randomization can change the Monte Carlo path or basin after compilation on different hardware. The saved coordinates are the reference for replay of the frequency check. They give an independent way to inspect the new results without relying on identical trajectories.

## 4. Earlier ensemble design

The following commands are optional. The first exercises a small two-sample pipeline. The second is a separate expensive calculation that generates all earlier **multi-sample** size and preparation combinations and their shear subsets. Use separate fresh output directories.

```bash
python3 regenerate_ensembles.py --smoke work/smoke
python3 regenerate_ensembles.py --full work/ensembles
```

The design table in `regenerate_ensembles.py` lists all batch seeds, sweeps and rosters. The program retains the posted exclusions and calls `run_analysis.py`, `fit_and_plot.py`, `extra_checks.py` and `make_figures.py`. It uses 80, 120 and 160 low modes at 500, 1000 and 4000 particles, with 30 bond directions. It specifies the reconstructed pseudoharmonic subsets and strides explicitly. The archived PHM search is ancillary. `--wave-packets` adds the original optional time propagation for eight samples per temperature at 4000. It does not enter the selected slope comparisons. The three single-configuration solver checks above 4000 in the historical summary are excluded from the ensemble analysis. Their preparation seeds were not specified in the posted commands. This reconstruction is a recipe for comparison, without a claim of bitwise reproduction of the historical data.

