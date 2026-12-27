# PC-009294 · Planar constraints in a hard-sphere glass former

**Partial result.** At log₁₀ τ* = 5.5 in MC sweeps, the original five-point quadratic estimator now gives higher packing slopes for both planar fractions. The two-point estimate reverses the small difference at 50% confinement. The sign when both rules are in the activated regime remains open.

The primary comparison uses N = 512, p(σ) ∝ σ⁻³, relative width 0.23, unrestricted swap eligibility, swap probability 0.20 and a 75% translation acceptance target. All seven trajectories at φ = 0.638 were removed, including both short pilots. The retained pool contains 78 groups and 200 trajectories. Of these, 73 groups representing 189 trajectories have a fitted primary relaxation time.

| Planar fraction | φg (PCHIP) | mφ | Change | mZ | Change | mZ using BMCSL | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.6206 | 19.02 ± 0.41 | — | 3.51 ± 0.10 | — | 3.78 | — |
| 0.5 | 0.5859 | 21.01 ± 0.81 | +10.5% | 4.44 ± 0.21 | +26.5% | 4.69 | +24.1% |
| 0.8 | 0.5668 | 21.63 ± 0.40 | +13.7% | 5.08 ± 0.12 | +44.6% | 5.38 | +42.5% |

Each percentage compares with the unrestricted value before rounding. The errors are one conditional standard error from 400 parametric bootstrap draws, with fixed packing fractions and pressures. The listed φg values come from PCHIP. The slopes use the quadratic's own crossing for normalization and differentiation. The pressure column uses the contact extrapolation. BMCSL is an approximate equation of state. See [solution.md](solution.md) for method, scope, and sensitivity, [issue.md](issue.md) for the revised post and [RESPONSE.md](RESPONSE.md) for the reply.

At log₁₀ τ* = 5.7, the highest shared target on the grid, mφ is 20.22 ± 0.49, 22.39 ± 0.92 (+10.7%) and 23.06 ± 0.45 (+14.0%). The corresponding mZ values are 3.71 ± 0.13, 4.72 ± 0.26 (+27.1%) and 5.40 ± 0.14 (+45.6%). This target lies close to the upper endpoint.

The pressure-slope increases describe the archived fit. A separate check used four longer-prepared runs at the two unrestricted bracketing densities. Substituting both new points gives mφ = 19.41 and mZ = 4.11 at 5.5. Substituting each of the two φ = 0.628 trajectories alone gives mZ = 4.58 or 3.68. These straddle the 50% result of 4.44. See the separate check below.

## Reproduce from the included state points

Run in the directory containing this README. The tested versions are Python 3.10.19, NumPy 2.2.6, pandas 2.3.3, SciPy 1.15.3 and Matplotlib 3.10.8. No simulation is needed to refit the archived points.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze.py
python3 compare_rules.py
python3 plot_results.py
python3 verify.py --write-errors
```

The input is `data/summary_points.csv`. It preserves the submitted group means and point-level errors verbatim except for the excluded row. To start from the legacy table that still includes that row, use `python3 analyze.py --points PATH_TO_TABLE --out data/summary` for the first command. The density exclusion also applies before pooling raw runs.

To check the delivered results without rewriting them, run `python3 verify.py`. The optional `--original PATH_TO_TABLE` verifies the source file and compares all retained fields with the original. When the source table is inside the original release, this option also checks the [source inventory](data/source_files.sha256). Those hashes describe the **pre-revision** files. The numerical checks independently recompute fitted crossings and slopes, replay the bootstrap at 5.5 and 5.7, verify the pressure model and confirm the reported values.

## Output guide

All summary tables are under `data/`.

| File | Contents |
|---|---|
| `summary_fragility.csv` | Absolute targets, brackets, fit densities, crossings, slopes, errors and draw counts |
| `summary_fragility_rel.csv` | Corresponding results with the one-sweep displacement clock |
| `summary_models.csv` | Fitted ranges and descriptive global models |
| `summary_comparisons.csv` | Restricted minus unrestricted differences and percent changes, using unrounded slopes |
| `summary_sensitivity.csv` | Window size, secant, PCHIP, wavevector, half-run, contact and extra density-cut checks |
| `summary_errors.csv` | Original 400-draw procedure after exclusion, independent 20,000-draw check and linear error propagation |
| `summary_pressure_errors.csv` | Separate propagation of time and pressure errors for the linear contact estimate only |

The `phi_g` and `Z_g` fields are PCHIP crossings. The fields ending in `_g_quad` give the fitted roots used for the quadratic slopes. `m_Z_lin` is a two-point slope on `Z_exp`, distinct from the quadratic slope on the alternative `Z_lin` coordinate. Blank slopes indicate unavailable crossings. The unrestricted relative target 2.1 and absolute target 6.0 are outside the retained range. Secondary time definitions use the primary log-time errors as a proxy.

For first-order propagation, `verify.py` varies each input by a symmetric finite difference. For the `Z_lin` check, let $a_i,b_i$ be the absolute partial derivatives of the fitted slope with respect to log-time and pressure at point $i$, each multiplied by the corresponding standard error. The error assuming independence is $\sqrt{\sum_i(a_i^2+b_i^2)}$. Varying the within-point correlations over $[-1,1]$ gives limits $\sqrt{\sum_i(a_i-b_i)^2}$ and $\sqrt{\sum_i(a_i+b_i)^2}$. These limits apply to the linearized error model with independent groups.

The historical data release provides group summaries. It omits the original individual time series and the pilot schedule. The legacy production stages in `run_sweep.py` cover only part of that pool. Exact reproduction of the historical refit starts from the supplied point table.

## Longer preparation at the unrestricted crossing

This check leaves the historical pool unchanged. Use `python3 endpoint_check.py --check` to refit the supplied decays and verify the two check tables and the reported values in `result.json`. Omit `--check` to regenerate the tables and the [half-run decay figure](figures/fig5_endpoint_decays.png).

The inputs in `data/endpoint/` include lag averages, structure histograms and metadata. The filename suffix after `_s` identifies the seed. [endpoint_points.csv](data/endpoint_points.csv) gives the preparation and production lengths, decay fits and contact estimates. It includes half-run ratios from fitted times and, for the new runs, direct 1/e crossings.

[endpoint_slopes.csv](data/endpoint_slopes.csv) gives the unrestricted refits. The time-only and pressure-only columns vary one input while holding the other at its archived value.

| Profile | Measurements substituted into the archived curve |
|---|---|
| `archive` | None |
| `seed_*` | One new run at its own density |
| `replace_0.615` | Pooled decays of seeds 1002 and 1004, and their mean pressure |
| `replace_0.628` | Pooled decays of seeds 1001 and 1003, and their mean pressure |
| `replace_both` | Both pooled replacements |
| `pair_*` | One lower and one upper run, for all four pairings |

The `bracketed` flag refers to the measured times. For `pair_1004_1001` at 5.7 with the fitted relaxation times, the pressure-only quadratic has no root in its local pressure range. That slope is blank. The command `python3 verify.py` independently checks the 72 rows, including the missing root.

To repeat the simulation from the unchanged C++ source, use an empty output directory. The validation stage in `run_sweep.py` specifies the seeds and lengths. It tunes the step for 5,000 sweeps after unrestricted preparation. The following commands keep the new output separate from the released data.

```bash
mkdir -p .tmp/glass-frag
g++ -O3 -march=native -std=c++17 -Wall -Wextra hs_swap.cpp -o .tmp/glass-frag/hs_swap
python3 run_sweep.py --stage validation --workers 1 --out-dir .tmp/validation
python3 endpoint_check.py --raw .tmp/validation --out .tmp/validation-refit
```

Different floating-point implementations can change individual Monte Carlo paths. The included run outputs provide fixed inputs for checking the refit.
