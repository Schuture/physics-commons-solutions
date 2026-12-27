# PC-012748 · Fe–9Cr model at 573 K, 1 μs pulses at 1 Hz for 200 s — end-of-cycle clustered-vacancy inventory (including small complexes) with 2.30 eV He₁V₁ binding

[Issue text](ISSUE.md) · [Solution](solution.md) · [Review response](RESPONSE.md) · [Result](result.json) · [Data guide](data/README.md)

The pulsed/continuous **end-of-cycle** ratio of the inclusive clustered-vacancy inventory ($m_{\min}=1$: bare $V_m$ with $m\ge 2$ and $\mathrm{He}_pV_m$ with $p,m\ge 1$, plus tails; scaled by $\Omega_a$ in the code's `swelling` column) in this model at 200 s is **8.171 × 10⁻⁶ without He, 7.684 with 2.30 eV He₁V₁ binding and 0.769 with 0.873 eV**. This low-dose comparison uses 1 μs pulses with 0.999999 s gaps at 4.2 × 10⁻⁸ dpa/s on average (8.4 × 10⁻⁶ dpa), a dislocation density of 1.5 × 10¹⁵ m⁻² and either 0 or 8.8 appm He/dpa.

This inclusive inventory counts very small sub-nanometer complexes ($\mathrm{He}_1V_1$, $V_2$, $V_3$, diameters 0.28–0.41 nm) and is **not** macroscopic void swelling. The 200 s sign change from $<1$ without He to $>1$ with 2.30 eV He disappears when requiring at least $m_{\min}=3$ vacancies (**0.918** at 2.30 eV; 0.429 at 0.873 eV; 8.338 × 10⁻⁶ without He), and requiring $m_{\min}=4$ removes source-injected mobile $V_3$ from the steady reference and raises the He-free ratio to **1.505** (no suppression to reverse; 647.1 at 2.30 eV, 9904 at 0.873 eV). Adding He raises the absolute pulsed and steady clustered-vacancy inventories at every resolved threshold $m_{\min}=1$–$12$, and raises the pulsed/continuous ratio for $m_{\min}=1$–$6$; for $m_{\min}\ge 7$ (2.30 eV) and $m_{\min}\ge 8$ (both bindings), the He-free ratio exceeds the He-bearing ratio because continuous bare clusters collapse above $V_6$. See [§3.2](solution.md) and [thresholds.csv](data/thresholds.csv).

Resolving each cycle with the submitted time-step rule gives 7.943 × 10⁻⁶ without He (8.174 × 10⁻⁶ with tighter tolerances). At 1 and 10 ms after pulse 200, the original settings give 3.10 and 1.87, respectively, against the same full-dose steady reference. The revised LSODA values are 2.94 and 1.77. He-free recombination accounts for 0.628% of pulsed and 0.432% of steady vacancy losses. Sinks dominate and bare small clusters dissociate during the gap.

At 573 K and 1000 s, resolving every cycle at the original tolerances gives **bare vacancy cluster number ratios of 2.903 × 10⁻⁶ and 2.946 × 10⁻⁶**, respectively, at 2.30 and 0.873 eV. LSODA gives 2.989 × 10⁻⁶ for No He, 2.30 eV and 0.873 eV to the displayed precision, with inclusive inventory ratios of 8.090 × 10⁻⁶ (No He), 26.73 (2.30 eV) and 1.508 (0.873 eV).

[He et al. (2024), Sec. 3.1.1](https://www.osti.gov/servlets/purl/2901375) report the opposite He–V outcome at 573 and 773 K, with no net V–He accumulation under any pulsing frequency studied and accumulation under steady irradiation. The disagreement is unresolved. See [§4](solution.md) for comparisons of source terms, kinetic scales, counting and volume.

## Reproduction

Run from this directory. The saved-data check uses only the Python standard library. The numerical rerun used Python 3.10, NumPy 2.2.6, SciPy 1.15.3 and g++ on Linux. The driver sets single-threaded library options. A fresh rerun replaces the numerical outputs. Adaptive steps and trace densities may vary across platforms.

```sh
python3 run_suite.py check
python3 analyze_results.py
```

The check recomputes all 23 derived tables (including `thresholds.csv`, `threshold_sensitivity.csv`, `threshold_variants.csv`, `threshold_ablations.csv`, `threshold_history.csv` and `binding_scan.csv`) from raw states and replays the arithmetic on the controller outputs. It also checks source doses, timing, direct sums over bins, balances, the stored BDF comparisons (`bdf_check.csv`, `bdf_thresholds.csv`, `bdf_full200.csv` and `cycle_avg.csv`) and the numerical claims in `result.json`. To repeat the integrations and checks, use

```sh
python3 run_suite.py all
```

The optional figures use Matplotlib (tested with 3.10.8). Recreate them with `python3 plot_phase.py` and `python3 plot_thresholds.py` after regenerating the tables.

| Command | Scope |
|---|---|
| `python3 run_suite.py core` | Compile and regenerate the three main 573 K, 1 Hz state files (to 1000 s). |
| `python3 run_suite.py diagnostics` | Compile and repeat only the TR-BDF2 replays, including the rejected controls. |
| `python3 run_suite.py bdf` | Independent Python BDF checks (`bdf_check.csv`, `bdf_thresholds.csv` and `cycle_avg.csv`) using saved states. |
| `python3 run_suite.py bdf-full` | Above plus full 200-cycle end-to-end BDF integration from zero (`bdf_full200.csv`). |
| `python3 run_suite.py tables` | Regenerate summaries and threshold tables from all saved states and check them. |
| `python3 run_suite.py all --reuse` | Resume unchanged work, skipping existing case files and diagnostic tags. A fresh rerun should omit `--reuse`. |

For a single case, first run `python3 run_suite.py build`. For example, `python3 resolve.py noHe_T573_f1` recomputes the He-free trajectory. `python3 run_review.py noHe` regenerates the legacy He-free tests. See [resolve.py](resolve.py) for case definitions and [run_review.py](run_review.py) for all replay options. The submitted step-size rule is available as `legacy_estimator=1`. With `force_exact=1` the program integrates each pulse numerically. Only diagnostic and historical jobs enable the cycle shortcut with `force_exact=0`.

## Optional historical replays

The earlier exploratory data are archival only. After building, `python3 run_fast_remaining.py exp1 exp3 exp4 exp5 exp7 --list` shows the saved cases' recipes. Select individual groups without `--list` to replay them serially under `replayed_screening/`. Execution times are machine-dependent. To repeat the separate reduced stochastic smoke tests use

```sh
g++ -O3 -std=c++17 -ffp-contract=off scd_verify.cpp -o scd_verify
python3 run_fast_remaining.py scd
```
