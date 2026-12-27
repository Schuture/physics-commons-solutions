# PC-012748 · Fe–9Cr model at 573 K, 1 μs pulses at 1 Hz for 200 s — end-of-cycle swelling reversal with 2.30 eV He₁V₁ binding

[Issue text](issue.md) · [Solution](solution.md) · [Review response](RESPONSE.md) · [Result](result.json) · [Data guide](data/README.md)

The pulsed/continuous **end-of-cycle** ratio of clustered-vacancy volume in this model is **8.171 × 10⁻⁶ without He, 7.684 with 2.30 eV He₁V₁ binding and 0.769 with 0.873 eV**. Only the 2.30 eV case reverses suppression at 200 s. This low-dose comparison uses 1 μs pulses with 0.999999 s gaps at 4.2 × 10⁻⁸ dpa/s on average (8.4 × 10⁻⁶ dpa), a dislocation density of 1.5 × 10¹⁵ m⁻² and either 0 or 8.8 appm He/dpa. The proxy includes He₁V₁ and does not measure macroscopic strain.

Resolving each cycle with the submitted time-step rule gives 7.943 × 10⁻⁶ without He (8.174 × 10⁻⁶ with tighter tolerances). At 1 and 10 ms after pulse 200, the original settings give 3.10 and 1.87, respectively, against the same full-dose steady reference. The revised LSODA values are 2.94 and 1.77. He-free recombination accounts for 0.628% of pulsed and 0.432% of steady vacancy losses. Sinks dominate and bare clusters can dissociate during the gap.

At 573 K and 1000 s, resolving every cycle at the original tolerances gives **bare vacancy cluster number ratios of 2.903 × 10⁻⁶ and 2.946 × 10⁻⁶**, respectively, at 2.30 and 0.873 eV. These are also measured at the end of the gap. The submitted weak-binding **swelling** ratio of 0.761 at 200 s belongs alongside the 1.492 at 1000 s. LSODA gives 2.989 × 10⁻⁶ for both bare count ratios at 1000 s to the displayed precision. Its 1000 s swelling ratios are 26.73 (2.30 eV) and 1.508 (0.873 eV).

[He et al. (2024), Sec. 3.1.1](https://www.osti.gov/servlets/purl/2901375) report the opposite He–V outcome at 573 and 773 K, with no net V–He accumulation under any pulsing frequency studied and accumulation under steady irradiation. The disagreement is unresolved. See [§4](solution.md) for comparisons of source terms, kinetic scales, counting and volume.

## Reproduction

Run from this directory. The saved-data check uses only the Python standard library. The numerical rerun used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and g++ 11.4.0 on Linux. The driver sets single-threaded library options. A fresh rerun replaces the numerical outputs. Adaptive steps and trace densities may vary across platforms.

```sh
python3 run_suite.py check
python3 analyze_results.py
```

The check recomputes the derived tables from raw states and replays the arithmetic on the controller outputs. It also checks source doses, timing, direct sums over bins, balances, the stored BDF comparisons and the numerical claim in result.json. To repeat the integrations and checks, use

```sh
python3 run_suite.py all
```

The optional figure uses Matplotlib (tested with 3.10.8). Recreate it with `python3 plot_phase.py` after regenerating the tables.

| Command | Scope |
|---|---|
| `python3 run_suite.py core` | Compile and regenerate the three main 573 K, 1 Hz state files. |
| `python3 run_suite.py diagnostics` | Compile and repeat only the TR-BDF2 replays, including the rejected controls. |
| `python3 run_suite.py bdf` | Independent Python BDF checks using the saved states. |
| `python3 run_suite.py tables` | Regenerate summaries from all saved states and check them. |
| `python3 run_suite.py all --reuse` | Resume unchanged work, skipping existing case files and diagnostic tags. A fresh rerun should omit `--reuse`. |

For a single case, first run `python3 run_suite.py build`. For example, `python3 resolve.py noHe_T573_f1` recomputes the He-free trajectory. `python3 run_review.py noHe` regenerates the legacy He-free tests. See [resolve.py](resolve.py) for case definitions and [run_review.py](run_review.py) for all replay options. The submitted step-size rule is available as `legacy_estimator=1`. With `force_exact=1` the program integrates each pulse numerically. Only diagnostic and historical jobs enable the cycle shortcut with `force_exact=0`.

## Optional historical replays

The earlier exploratory data are archival only. After building, `python3 run_fast_remaining.py exp1 exp3 exp4 exp5 exp7 --list` shows the saved cases' recipes. Select individual groups without `--list` to replay them serially under `replayed_screening/`. Execution times are machine-dependent. To repeat the separate reduced stochastic smoke tests use

```sh
g++ -O3 -std=c++17 -ffp-contract=off scd_verify.cpp -o scd_verify
python3 run_fast_remaining.py scd
```
