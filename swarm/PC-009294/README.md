# PC-009294 · Planar constraints in a hard-sphere glass former

**Partial result.** At $\log_{10}\tau_\alpha^* = 5.5$ in MC sweeps, the five-point quadratic estimator on the retained archive (`mmsd = 0`, equal proposal boxes $\ell_p = \ell_f$) gives higher packing and pressure slopes for both planar fractions ($f_P = 0.5, 0.8$). By contrast, the archived two-run matched-displacement planar-step control (`mmsd = 1`, $\ell_p = \sqrt{3/2}\,\ell_f$, $f_P = 0.5$, stopping at $\phi = 0.585$) gives lower quadratic $m_\phi$ than unrestricted motion at $5.0$ and $5.3$ (and on the relative clock at $1.9$) while keeping $m_Z$ higher. A separate five-seed paired follow-up extending `mmsd = 1` through $\phi = 0.595$ resolves that reduction as upper-window truncation plus two-run scatter: on the shared six-point grid, both step rules agree within uncertainty and exceed unrestricted motion through $5.7$. Finite-time slopes remain sensitive to density range, estimator choice, and endpoint preparation/pressure; the activated-regime sign remains open.

The primary archived comparison uses $N = 512$, $p(\sigma) \propto \sigma^{-3}$, relative width $0.23$, unrestricted swap eligibility, swap probability $0.20$ and a $75\%$ translation acceptance target. All seven trajectories at $\phi = 0.638$ were removed, including both short pilots. The retained historical pool contains 78 groups and 200 trajectories. Of these, 73 groups representing 189 trajectories have a fitted primary relaxation time.

| Planar fraction (`mmsd = 0`, $t^* = 5.5$) | $\phi_g$ (PCHIP) | $m_\phi$ | Change | $m_Z$ | Change | $m_Z$ using BMCSL | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.6206 | 19.02 ± 0.41 | — | 3.51 ± 0.10 | — | 3.78 | — |
| 0.5 | 0.5859 | 21.01 ± 0.81 | +10.5% | 4.44 ± 0.21 | +26.5% | 4.69 | +24.1% |
| 0.8 | 0.5668 | 21.63 ± 0.40 | +13.7% | 5.08 ± 0.12 | +44.6% | 5.38 | +42.5% |

Each percentage compares with the unrestricted value before rounding. The errors are one conditional standard error from 400 parametric bootstrap draws, with fixed packing fractions and pressures. The listed $\phi_g$ values come from PCHIP. The slopes use the quadratic's own crossing for normalization and differentiation. The pressure column uses the contact extrapolation. BMCSL is an approximate equation of state. See [solution.md](solution.md) for method, scope, and sensitivity, [ISSUE.md](ISSUE.md) for the revised platform issue post, and [RESPONSE.md](RESPONSE.md) for the review reply.

At $\log_{10}\tau_\alpha^* = 5.7$, the highest shared archived target on the grid, $m_\phi$ is 20.22 ± 0.49, 22.39 ± 0.92 (+10.7%) and 23.06 ± 0.45 (+14.0%). The corresponding $m_Z$ values are 3.71 ± 0.13, 4.72 ± 0.26 (+27.1%) and 5.40 ± 0.14 (+45.6%). This target lies close to the unrestricted upper endpoint (5.734).

**Archived matched-displacement planar step (`mmsd = 1`, $f_P = 0.5$).** Ending at $\phi = 0.585$ ($\log_{10}\tau_\alpha = 5.355$), this two-run control gives $m_\phi$ = 15.02 ± 0.22 vs 15.80 ± 0.28 (−4.9%) at 5.0 and 16.62 ± 0.28 vs 17.77 ± 0.39 (−6.5%) at 5.3, with $m_Z$ = 3.52 ± 0.05 vs 3.02 ± 0.04 (+16.8%) and 3.93 ± 0.08 vs 3.31 ± 0.08 (+18.6%). On the relative clock at 1.9, $m_\phi^{\rm rel}$ = 12.28 ± 0.26 vs 14.02 ± 0.45 (−12.4%).

**Separate paired step-rule check (`mmsd_check.py`).** Sixty paired trajectories (`seeds 2001–2005`, `mmsd = 0` and `mmsd = 1` at $f_P = 0.5$, $\phi = 0.500\text{–}0.595$, kept separate from the 200-trajectory archive) give $m_\phi$ = 17.73 ± 0.42 vs 17.62 ± 0.29 at 5.0, 20.38 ± 0.51 vs 20.29 ± 0.39 at 5.3, 22.02 ± 0.64 vs 21.94 ± 0.48 at 5.5 ($m_Z$ = 5.12 ± 0.17 vs 5.22 ± 0.13), and 23.59 ± 0.68 vs 23.52 ± 0.51 at 5.7. Truncating these curves to $\phi \le 0.585$ lowers quadratic $m_\phi$ to 15.82/17.59 (`mmsd = 0`) and 15.71/17.46 (`mmsd = 1`) at 5.0/5.3.

**Separate unrestricted bracket check (`endpoint_check.py`).** Four longer-prepared runs at $\phi = 0.615$ and $0.628$ leave the historical pool unchanged. Substituting both new pooled points gives $m_\phi = 19.41$ and $m_Z = 4.11$ at $5.5$. Substituting each of the two $\phi = 0.628$ trajectories alone gives $m_Z = 4.58$ or $3.68$, straddling the archived $50\%$ result of $4.44$.

## Reproduce from the included state points and check runs

Run in the directory containing this README. The tested versions are Python 3.10.19, NumPy 2.2.6, pandas 2.3.3, SciPy 1.15.3 and Matplotlib 3.10.8. No simulation is needed to refit the archived points or the released check trajectories.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze.py
python3 compare_rules.py
python3 plot_results.py
python3 endpoint_check.py
python3 mmsd_check.py
python3 verify.py --write-errors
python3 verify.py
python3 endpoint_check.py --check
python3 mmsd_check.py --check
```

The historical input is `data/summary_points.csv`. It preserves the submitted group means and point-level errors verbatim except for the excluded $\phi = 0.638$ row. To start from the legacy table that still includes that row, use `python3 analyze.py --points PATH_TO_TABLE --out data/summary` for the first command. The density exclusion also applies before pooling raw runs.

To check the delivered results without rewriting them, run `python3 verify.py`, `python3 endpoint_check.py --check`, and `python3 mmsd_check.py --check`. The optional `--original PATH_TO_TABLE` verifies the source file and compares all retained fields with the original (including `data/source_files.sha256` when pointed at the pre-revision release).

## Output guide

All summary tables are under `data/`.

| File | Contents |
|---|---|
| `summary_fragility.csv` | Archived absolute targets, brackets, fit densities, crossings, slopes, errors and draw counts |
| `summary_fragility_rel.csv` | Corresponding archived results with the one-sweep displacement clock |
| `summary_models.csv` | Fitted ranges and descriptive global models |
| `summary_comparisons.csv` | Restricted minus unrestricted differences and percent changes, including archived `mmsd = 1` |
| `summary_sensitivity.csv` | Window size, secant, PCHIP, wavevector, half-run, contact, extra density-cut, and `mmsd = 1` checks |
| `summary_errors.csv` | Original 400-draw procedure after exclusion, independent 20,000-draw check and linear error propagation |
| `summary_pressure_errors.csv` | Separate propagation of time and pressure errors for the linear contact estimate only |
| `endpoint_points.csv`, `endpoint_slopes.csv` | Separate longer-preparation unrestricted bracket check (`data/endpoint/`) |
| `mmsd_points.csv`, `mmsd_paired.csv`, `mmsd_slopes.csv` | Separate five-seed paired `mmsd = 0` vs `mmsd = 1` check (`data/mmsd_check/`) |

The `phi_g` and `Z_g` fields are PCHIP crossings. The fields ending in `_g_quad` give the fitted roots used for the quadratic slopes. `m_Z_lin` is a two-point slope on `Z_exp`, distinct from the quadratic slope on the alternative `Z_lin` coordinate. Blank slopes indicate unavailable crossings. The unrestricted relative target 2.1 and absolute target 6.0 are outside the retained range. Secondary time definitions use the primary log-time errors as a proxy.

For first-order propagation, `verify.py` varies each input by a symmetric finite difference. For the `Z_lin` check, let $a_i,b_i$ be the absolute partial derivatives of the fitted slope with respect to log-time and pressure at point $i$, each multiplied by the corresponding standard error. The error assuming independence is $\sqrt{\sum_i(a_i^2+b_i^2)}$. Varying the within-point correlations over $[-1,1]$ gives limits $\sqrt{\sum_i(a_i-b_i)^2}$ and $\sqrt{\sum_i(a_i+b_i)^2}$.

## Separate Monte Carlo checks (`endpoint_check.py` and `mmsd_check.py`)

Both checks leave the 200-trajectory historical pool unchanged.

- **Unrestricted bracket check (`data/endpoint/`):** Four trajectories (`seeds 1001–1004`) at $\phi = 0.615$ and $0.628$ with $1.0\times10^6$ and $2.4\times10^6$ preparation sweeps. Run `python3 endpoint_check.py --check` to verify `endpoint_points.csv`, `endpoint_slopes.csv`, `figures/fig5_endpoint_decays.png`, and `result.json`.
- **Paired planar step-rule check (`data/mmsd_check/`):** Sixty trajectories (`seeds 2001–2005`, `mmsd = 0` and `mmsd = 1` at $f_P = 0.5$) across $\phi \in \{0.500, 0.530, 0.550, 0.570, 0.585, 0.595\}$ with $3\times10^4\text{–}3.5\times10^5$ unrestricted preparation sweeps and $10^5\text{–}1.8\times10^6$ production sweeps. Run `python3 mmsd_check.py --check` to verify `mmsd_points.csv`, `mmsd_paired.csv`, `mmsd_slopes.csv`, and `figures/fig6_step_rule_check.png`.

To repeat either simulation batch from the unchanged C++ source into a separate output directory:

```bash
mkdir -p .tmp/glass-frag
g++ -O3 -march=native -std=c++17 -Wall -Wextra hs_swap.cpp -o .tmp/glass-frag/hs_swap
python3 run_sweep.py --stage validation --workers 1 --out-dir .tmp/validation
python3 endpoint_check.py --raw .tmp/validation --out .tmp/validation-refit
python3 run_sweep.py --stage mmsd_check --workers 2 --out-dir .tmp/mmsd_check
python3 mmsd_check.py --raw .tmp/mmsd_check --out .tmp/mmsd_check-refit
```

Different floating-point implementations can change individual Monte Carlo paths. The included run outputs in `data/endpoint/` and `data/mmsd_check/` provide fixed inputs for exact refit verification.
