# PC-002639 · Reproducing the revised partial result

Read [the solution](solution.md) for the physical assumptions and [the issue text](issue.md) for the short claim. The calculation estimates half reversal on the rising branch of a triangular field. It takes a fresh-domain birth model and transfers an energy fit to the velocities of mobile 180° walls.

## What changed

The penalized half-cell barrier now uses both coefficients fitted to the red points of Fig. 6e of [Yang et al.](https://arxiv.org/pdf/2403.09426v3). At 300 K the half-cell slope is 0.094879 eV MV/cm and the constant is 0.035596 eV. The conversion factors are 0.5 for the entire half-cell barrier and 1 for a proposed coupled event that already advances a full cell. The faster route sets the wall speed at each field. The isolated half-cell threshold is distinct from the rate crossing.

The predicted speeds are low at all 51 Fig. 5c dots. At 300 K, the nearest dot to 0.45 MV/cm has 388.16 m/s compared with 135.54 m/s calculated at its actual field. The direct comparison has RMS log error 0.830.

With 300 K, 50 nm grains, a 5 MV/cm [001] amplitude and the stated fresh-rate scenario, the revised outputs are as follows.

| Quantity | 0.14 meV/Å² | 0.26 meV/Å² |
|---|---:|---:|
| Lower equal-rate field (MV/cm) | 0.12764 | 0.23743 |
| 60 nm, 10⁸ m⁻¹, 1 Hz, combined field (MV/cm) | 0.14085 | 0.18366 |
| Same film, 1 kHz | **0.16111** | **0.25041** |
| Same film, 10 MHz | 0.27450 | 0.36422 |
| 10 nm, 1 kHz, equal-contribution density (m⁻¹) | 11.47 | 13.31 |
| 60 nm, 1 kHz, equal-contribution density (m⁻¹) | 90.50 | 166.64 |

For the 0.14 meV/Å² case at 60 nm and 1 kHz, the integrated field falls from 0.25266 to 0.21356 MV/cm with the fitted pair and to 0.16111 MV/cm after the half-cell conversion. Changing only the slope reduces the field by 15.7%. The previous 1.7% comparison varied only the constant. Section 3.2 of the solution also gives the results on the submitted 500-node mesh.

At 10 nm and 0.14 meV/Å² the equal-contribution density reaches 1.050 × 10⁷ m⁻¹ at 1 GHz and 8.807 × 10⁷ m⁻¹ at 10 GHz. These are continuum estimates. Film-wide switching by a sparse population of walls confined to separate grains requires a separate occupancy model.

At 60 nm, 10⁸ m⁻¹ and 1 kHz the 400 broader input draws give a combined [001] median of 0.30185 MV/cm and a 5th–95th percentile interval of 0.17506–0.58218 MV/cm. The wall-only 95th percentile is 0.62217 MV/cm. These ranges describe only the sampled assumptions. The MD discrepancy and competing choices of the fresh barrier remain unresolved.

## Run

Use Python 3.10 with the packages listed in [requirements.txt](requirements.txt). No network access or additional data is needed after the dependencies are installed. Paths are relative to the scripts. From this folder run

```bash
python3 reproduce.py
```

This uses one CPU thread, rebuilds the fitted, velocity, nucleation, film and spatial tables and both figures, and checks the outputs independently. It overwrites generated results. To check the shipped numerical outputs only, run

```bash
python3 verify.py
```

To include all three slower, dimensionless solid-on-solid simulations, run

```bash
python3 reproduce.py --with-sos
```

The lattice checks can also be run separately with `python3 run_sos.py`. The wrapper supplies the historical working directory expected by the unchanged `check_kmc_ratio.py`. These reduced simulations use Monte Carlo sweeps and do not feed into the velocity or film calculation.

## Files and data conventions

| File | Role |
|---|---|
| [prx15_digitized.json](prx15_digitized.json) | Original digitization. Fig. 6e uses the blue and red **dots** with abscissa 1/E. Fig. 5c has (1/E², v in m/s) per temperature. The curve traces are unused. |
| [params_hafnia.json](params_hafnia.json) | Parameter provenance and units. The scripts define their own calculation parameters. |
| [wall_kinetics.py](wall_kinetics.py), [two_hop_dw.py](two_hop_dw.py) | Barrier fits, branch choice, analytic field integral, diagnostic refits and crossings in [results_two_hop.json](results_two_hop.json). The velocity fit is separate. |
| [velocity_audit.py](velocity_audit.py) | [All 51 comparisons](velocity_comparison.csv) and [error, prefactor and before/after controls](results_velocity.json). Speeds are in m/s. The last columns give the active branch, field coverage and the modeled and speed-implied half-cell barriers in eV. |
| [nucleation_pathways.py](nucleation_pathways.py) | [Auxiliary geometric and target-barrier calculations](results_nucleation.json). The 30 kBT target is separate from ramp rates. |
| [ramp_solver.py](ramp_solver.py), [crossover_phase_diagram.py](crossover_phase_diagram.py) | [Film tables and convergence](results_crossover.json), [paired draws](uncertainty_samples.csv). The default solver splits the birth integral at grain saturation. An explicit `n_grid` uses the old uniform trapezoid rule for comparison. The last three CSV columns keep that same grid for the revised law, the submitted law and the scaled-constant control. |
| [spatial_checks.py](spatial_checks.py) | [Recalculated strip and population checks](results_spatial.json) at 1 kHz. The two procedures measure different observables. |
| [verify.py](verify.py) | [Numerical checks](verification.json) using an independent profile fit and SI quadrature, including all three roots for each draw and the grid replays. |
| [make_figures.py](make_figures.py) | [Summary](fig_pc002639_summary.png) and [additional comparisons](fig_pc002639_checks.png) drawn from the saved results. |
| [run_sos.py](run_sos.py) | [Penalty comparison](results_sos_kmc_ds1p6.json), [smooth](results_sos_kmc_smooth.json) and [rough](results_sos_kmc_rough.json) lattice runs. |

The callable `dw_velocity` remains available from `crossover_phase_diagram`. Its implementation and all velocity defaults live in `wall_kinetics.py`. Inputs `ds_eVA2` and `gamma300_eVA` are in **eV** per Å² and eV per Å. Reported offsets and tensions use meV. The separate legacy argument for an independently chosen constant has been removed. This example evaluates a speed, both rate crossings and the 0.26 meV/Å² ramp.

```python
from crossover_phase_diagram import dw_velocity, solve_ramp_switching
from wall_kinetics import wall_law

print(dw_velocity(0.45, 300.0))
print(wall_law().crossings())
print(solve_ramp_switching(60, 50, 1e8, 300, 1e3,
                           dw_kwargs={"ds_eVA2": 0.00026}))
```

The same API can be used from the parent folder with `from submission import dw_velocity, wall_law, solve_ramp_switching`.

The ramp defaults to the stated amplitude as cutoff. The fresh barrier and rate helpers default to the same compensated endpoint as the ramp. In the ramp output `Ec_001` is the combined field, `Ec_G_001` the growth-only field and `Ec_N_001` the fresh-only field. The `111` values divide by the adopted (111) plane-normal projection of 0.583. Fields are in MV/cm, rates in m⁻² s⁻¹, thickness and grain size in nm, and line densities in m⁻¹. In JSON, null denotes an inactive branch, a root beyond the specified interval or an unbounded ratio. The regime and the individual contributions distinguish these cases.
