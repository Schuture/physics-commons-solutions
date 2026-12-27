# PC-011682 · Heavy-neutrino oscillations and the baryon asymmetry

## Result

In the minimal two-singlet seesaw, decay-time oscillations can resolve a splitting ΔM even when the two heavy-neutrino mass peaks overlap. The CP asymmetries studied in oscillations and meson or W decays give estimated signal-to-noise ratios below one for Re ω on the Im ω ≥ 1 benchmark scans. We find two sets of benchmarks with projected relative BAU error ≤ 0.5 without fitting the observed BAU. They assume zero-background detector models, independent laboratory inputs and momentum-averaged kinetics, and exclude kinetic-theory uncertainty.

**Phase coverage.** The Majorana phase η multiplies the second PMNS column through exp(iη). The quoted phases are central values in radians. Neither window claims a continuous interval or coverage near a zero of the BAU.

**(a) SHiP oscillations without a Re ω measurement.** The BAU claim covers only passing points at **η = 1.35 for inverted ordering (IH)** and **η = 1.00 for normal ordering (NH)**. We impose U² ≤ 10⁻⁷ and, for the primary IC19 IH inputs at 1.5 GeV, U² ≤ 3 × 10⁻⁸.

Under the common mass and mixing cuts, the **archived SHiP detector map** at η = 0.50 gives **5.6 × 10⁻⁹ to 1.8 × 10⁻⁵ eV** (IH, 0.5–1.5 GeV) and **1.0 × 10⁻⁸ to 1.8 × 10⁻⁵ eV** (NH, 0.75–1.5 GeV). No NH cell passes at 0.5 GeV. The extra IC19 IH cap raises the archived IH lower edge to 1.8 × 10⁻⁸ eV. **Both unrestricted SHiP edges, 1.0 × 10⁻⁹ and 1.0 × 10⁻⁴ eV, require larger U² and lie outside (a).**

The detector cuts require ≤ 20% relative error and ≥ 3σ against both limiting hypotheses. Recomputing at the BAU phases and including a 15° Dirac-phase uncertainty gives the following joint ΔM projections. The forecast uses 12 samples of Re ω and a reference prediction at Re ω = 0.70 rad. Counts show how many detector-selected points also pass the BAU test.

| Oscillation inputs | IH at η = 1.35 | NH at η = 1.00 |
|---|---|---|
| IC19 | 1.8 × 10⁻⁸ to 1.8 × 10⁻⁵ eV (118/118) | 1.8 × 10⁻⁸ to 1.0 × 10⁻⁵ eV (77/104) |
| IC24 | 5.6 × 10⁻⁹ to 3.2 × 10⁻⁵ eV (161/161) | 1.0 × 10⁻⁸ to 1.8 × 10⁻⁵ eV (94/94) |

The 27 IC19 NH failures are all at 1.5 GeV. The upper IC24 IH edge comes from one cell at 1.5 GeV and U² = 10⁻⁷. Its Majorana comparison is close to threshold (3.12). These are envelopes over discrete cells. All passing NH cells predict a negative central BAU, illustrating that precision alone does not ensure agreement with observations. The separate FCC-ee detector scan spans 5.6 × 10⁻⁷ to 0.10 eV.

**(b) Double-beta decay.** For **IH at η = 1.35 only**, U² = 10⁻⁷ and masses 0.75 and 1.00 GeV, a hypothetical ¹³⁶Xe limit T₁/₂ > 3.8 × 10²⁸ years constrains ΔM and the phase combination 2 Re ω + φ near destructive interference. At fixed mass, mixing and η the relative BAU errors at the cancellation centers are 0.16–0.44 across the two error budgets and input sets.

## Reading the data

* Use the [table by mass and mixing](reach_by_mixing.md) to look up the discrete splitting reach. A range is a projection over accepted grid cells. For a particular mass, mixing and splitting, apply the cuts at **that same cell**. The [archived SHiP projection](data/ship_reach.json) retains η = 0.50 for both orderings. The [new detector calculation](data/matched_reach.json) uses the same light-neutrino inputs and phase as the BAU calculation. IC19 and IC24 denote the oscillation inputs specified near the beginning of [the solution](solution.md).
* In each of [IC19 IH](data/cells_IC19_IH.json), [IC19 NH](data/cells_IC19_NH.json), [IC24 IH](data/cells_IC24_IH.json) and [IC24 NH](data/cells_IC24_NH.json), `rows` contains every selected detector cell. `pass_real` requires the extended BAU error `real` to be at most 0.5 with no sampled sign change. The field `best` omits the Dirac-phase contribution. A small error can accompany a wrong sign or magnitude of the predicted asymmetry.
* [The phase diagnostic](data/phase_checks.json) checks the spread under varying Re ω alone at ΔM = 10⁻⁴ eV, outside the restricted reach. [The direct examples](data/matched_examples.json) include the laboratory error budget. Section 3.2 distinguishes the two normalizations of the spread.
* [The xenon check](data/xenon_check.json) gives the individual shifts at the four cancellation centers and the η = 0.50 control. For (b) we hold mass, mixing and Majorana phase fixed. The errors are finite-displacement estimates without a likelihood fit to the half-life limit.

## Reproduction

Use Python 3.10 with [these package versions](requirements.txt). Run the commands from this directory. The fast check requires only NumPy and evaluates the cuts and the saved error budgets independently of the generator scripts.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 verify_revision.py
```

To regenerate only the reviewers’ map projections run `python3 window_reach.py --archived-only`. To recompute all the revised numerical results, run the following in order.

```bash
python3 window_reach.py
python3 ship_quadrature.py
python3 phase_checks.py
python3 precision_checks.py
python3 xenon_check.py
python3 -u matched_bau.py
python3 bau_stability.py
python3 build_result.py
python3 verify_revision.py
```

The longest step, `matched_bau.py`, includes the examples and four grids. It can also be run in parts with `--part examples`, `--part IC19_IH`, `--part IC19_NH`, `--part IC24_IH` and `--part IC24_NH`. Use `--checkpoint-dir` with a fresh directory to allow resuming an interrupted grid with the same code and inputs. Optionally redraw [the figure](data/window_checks.png) with `python3 plot_windows.py` (Matplotlib 3.10.8). Section 5 of the solution describes the earlier supporting calculations.

The core revision runs offline. Numeric inputs from [ULYSSES 3.0.2](https://pypi.org/project/ulysses/3.0.2/) accompany their [MIT license](data/ULYSSES-LICENSE.txt). `pack_rates.py` can rebuild them from a downloaded wheel. The solver fails visibly if they are missing.
