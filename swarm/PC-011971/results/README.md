# Reading the results

Simulation identifiers are four-character strings, including leading zeros. Times are offsets from the peak of the spherical 22 strain magnitude in remnant mass units. SNR refers to peak to end. Reference fits and target fits have different start times.

## Find the two endpoints of a reported range

Run this example from the directory containing `solution.md`. The selection uses the two highest levels. Changing the reference order or start does not change the target model.

```python
import csv
with open("results/reference_curves.csv") as f:
    rows = list(csv.DictReader(f))
for sid, family in [("1155","R2"), ("2477","R2"), ("0178","R45")]:
    subset = [r for r in rows if r["sid"] == sid and r["family"] == family
              and int(r["resolution_rank"]) <= 2]
    for target in ("N2","N2_mix"):
        col = "X_" + target + "_100"
        assert all(r[col] for r in subset)
        for extreme in (min, max):
            r = extreme(subset, key=lambda p: float(p[col]))
            print(sid, target, r["lev"], r["N_ref"], r["s"], r["A222"], r[col])
```

For example, the two SXS 0178 N2 endpoints are on Lev4, with order 4 and reference starts 8 and 13.5. The largest magnitude across both levels instead comes from Lev5. Extrema of times are taken after applying the persistence test separately to every candidate.

## Files

| Product | Contents |
| --- | --- |
| `reference_curves.csv` | One row per reference. A point fit has order `N_ref`, start `s`, and weighted design condition number `cond`. The legacy estimator combines seven starts and leaves `s` and `cond` blank. The label `diagnostic` marks points outside both reported families. Columns starting with `X_` give times in each target. |
| `target_curves.csv` | For each level, model and trial start `t0`, the fixed-Kerr peak coefficient, its magnitude, the waveform norm from the peak, the unit-noise error and the residual norm divided by the peak norm. |
| `reference_ranges.json` | Indexed by ID. `levels` has separate results, including the old windows. `joint` pools matched pairs from ranks 1 and 2. `X` and `X_complex` are keyed by target then SNR. Their values are minimum and maximum starts. A null upper endpoint indicates a failed crossing for at least one candidate. `resolution_check` matches order and start between levels. Frequencies are stored as pairs of real and imaginary parts. |
| `reference_projection.csv` | Separate extrema of the projected, total and residual discrepancies of Section 4.4, their ratios, and the magnitude error per unit SNR. |
| `reference_convergence.csv` | Reruns on the highest level. The columns ending in `lo` and `hi` give interval endpoints. Here `end` is the actual last sample. |
| `sxs_validity_map.json` | Highest-level fits. `curves` contains per-start coefficients, noise scales and normalized offsets. `X_table` holds their persistent starts. The fitted reference for 222 is varied separately, so its starts are in `reference_ranges.json`. |
| `convergence_and_dw.json` and `validation_mcmc_lsa_colored.json` | Ancillary convergence, direct-wave, remnant posterior and colored-noise checks. |
| `audit.json` and `spectrum_check.json` | Numerical checks, including finite drift tests, the matched mass-ratio comparison and changes of only the reference or only the target resolution. The spectrum check repeats the continuation of 220 through 225 and tests the standalone frequency helper. |

To reconstruct a magnitude crossing, join a reference row to the target rows on `sid` and `lev`, select one target and order by `t0`. At each trial start, take the absolute difference between the two `A222` values and divide by `norm0 * sigma_A_unit` from the target. Apply the persistence rule in Section 2 at threshold 1/SNR. The scalar implementation is `crossing` in `verify_revision.py`. For the complex test use the distance between the two complex coefficients instead.
