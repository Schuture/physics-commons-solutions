# PC-008365 · Pressure and film doping in bilayer nickelates

[Solution](solution.md) · [Issue text](issue.md) · [Response](RESPONSE.md) · [Result](result.json)

**Partial result.** None of the 24 core curves resolves an 18 GPa global maximum of $T_{\rm pair}$ or $T_{\rm BKT}$ on the sampled bulk grid. The disputed $V=2t_{xz}$, Zh8, static-DMFT-shifted curve has its largest sampled $T_{\rm BKT}$ at **0 GPa**. At 0 and 18 GPa respectively, the refined values are 114.50 and 113.85 K for $n_k=24$, and 112.63 and 109.14 K for $n_k=40$ at fixed $\mu/t$. A sizeable zero-pressure response is itself a problem for the model. At ambient pressure the one-orbital Hund pairing scale increases with compression on the original grid, reaching 1.33 K at −2% and 40.98 K at −4.1%. On doubling the grid, the −1.2% and −2% values exchange order and the −4.1% value is 40.09 K. The small scales are mesh sensitive.

These comparisons use literature inputs and explicitly identified assumptions, without fitting to experimental $T_c$. The film pressure and lanthanide inputs are scenarios. Predicted pairing, the heuristic 0.3 factor, estimated phase coherence and different resistance criteria are reported separately.

## Use the saved results

The programs use Python 3.10+ with NumPy, SciPy and Matplotlib. The saved run used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. The numerical checks use NumPy and SciPy. Run the commands in this directory. The verifier is quick and does not rerun the long trajectory calculation.

```sh
python3 verify_revision.py
```

The saved [revision_checks.json](revision_checks.json) records all 24 core maxima and the differences from the 18 GPa values. The verifier checks the interpolation with a separate two-point formula and tests strain and doping controls. It recalculates the core ranges, peak pressures and RMSEs, verifies temperature brackets and recomputes the Shapley values by explicit permutations.

## Reproduce the calculations

```sh
bash reproduce_all.sh
```

This sequential run uses one numerical thread, overwrites generated numerical tables and figures, and needs no network access. It takes substantially longer than the verifier. To run just the two review checks at TB occupations and the disputed bulk curve, use

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 run_supplement.py
python3 run_hund_check.py
python3 run_peak_checks.py
```

The full Hund calculation and the other orbital partitions are in `run_trajectories.py`. The full run calls the following entry points.

| Program | Outputs and purpose |
|---|---|
| [run_benchmarks_and_convergence.py](run_benchmarks_and_convergence.py) | [benchmarks_convergence.json](benchmarks_convergence.json) with algebra, grids, cutoffs and literature comparisons |
| [run_trajectories.py](run_trajectories.py) | [trajectories_results.json](trajectories_results.json), sections A–F below |
| [run_supplement.py](run_supplement.py) | [supplement_checks.json](supplement_checks.json) for TB strain, the lanthanide hypothesis and two film doping curves |
| [run_peak_checks.py](run_peak_checks.py) | [bulk_peak_checks.json](bulk_peak_checks.json) for the disputed curve and the other change in sampled peak pressure, generated directly from the parameter tables |
| [run_hund_check.py](run_hund_check.py) | [hund_grid_check.json](hund_grid_check.json) for pure Hund pairing at two momentum resolutions, using the same strain exchange and TB fillings |
| [make_figures.py](make_figures.py) | [Bulk](fig1_bulk_pressure_and_shapley.png) and [film and Hund](fig2_films_doping_and_hund.png) figures |
| [verify_revision.py](verify_revision.py) | Recompute and compare the numerical checks. Use `--write` to regenerate the certificate. |

[Input tables](datasets.py) specify pressure in GPa, signed strain in percent and energies in eV. [DSB solver](dsb_solver.py) and [Hund solver](hund_sbmf.py) work in hopping units. The trajectory programs convert to kelvin with $t/k_B$. The strain exchange function orders each digitized pair together. The [Yi pressure and strain panels](https://arxiv.org/pdf/2505.12733) are distinct inputs.

## Reading the trajectory data

- **A** contains bulk points, criteria, measured arrays and metrics. `core_keys` identifies the 24 primary combinations. All 39 bulk curves, the longer-range hopping check and B use a relative pairing width of 0.0001 without an absolute floor. The 15 auxiliary bulk curves are excluded from the main counts. For the all-zero infinite-$U$ sensitivity the peak pressure and high-pressure ratio are undefined (`null`). The films use the original survey tolerance of 5% with an absolute floor of 0.0002 hopping units. For the refined pressure points, `T_pair_bracket_K` holds the final BS bracket, or `null` for no detected crossing. `BKT_method_8` distinguishes a bracketed root from a low-temperature estimate, cap or absence of a detected pairing transition.
- **B** uses two pressure intervals per input set. The legacy keys `rise_15_to_30` and `fall_30_to_80` identify the two intervals irrespective of the sign of the computed change. Each bit in `T_by_bitmask_K` switches one input to its final value, starting with the least significant bit in `players_lsb_first`.
- **C** holds AP strain with fixed filling choices and the lanthanide series. For strain with the TB occupations instead, use `strain_dz_tb` in the supplement.
- **D** holds film hydrostatic pressure scenarios and measurements. Missing lower transitions in the Sm and Nd data are `null`.
- **E** uses the −2% film and six nominal dopings. **F** contains the one-orbital comparison, including the updated `J_yi` strain and doping runs.
- The DSB scan reports zero when it detects no pairing crossing above its temperature floor. A numerical zero is not evidence of a strictly vanishing transition. Numerical precision is distinct from grid, input and model uncertainties.
