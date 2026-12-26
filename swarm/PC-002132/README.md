# PC-002132 · Finite avalanche windows in Brunel networks

[Solution](solution.md) · [Windows by seed](WINDOWS.md) · [Reply to review](RESPONSE.md) · [Result record](result.json)

## Result

The proposed necessary thresholds on Fano factor, synchrony and silent fraction are withdrawn. The survey mixes finite networks on both sides of the diffusion-model instability. Its one-decade power-law screen depends on the lower endpoint and uses a bounded lognormal competitor.

<!-- begin headline -->
At lower endpoints **2, 3 and 5**, the 130 active runs across 5 seeds give **55/57/32** size hits, **17/7/0** duration hits and **17/7/0** joint hits, respectively. The original 11 size and 5 joint hits among 26 active runs refer only to seed 1 at endpoint 2. Three of those 11 size hits have gains below one (0.983, 0.844, 0.932).
<!-- end headline -->

Row 19 alone gives five joint hits in five seeds at 3 and zero at 2 or 5. Its gain is 0.964 and its 1 ms silent fraction ranges from 0.0063 to 0.0102.

The principal size series at fixed sampling fraction 0.02 has diffusion loop gain **1.037**, close to one. The 99.9th percentiles rise from 35.44 to 584.18 spikes and from 7.95 to 116.71 mean-ISI bins over 2,000 to 128,000 neurons under the original sample-size protocol. Physical-time quantiles fall. The conditional slope 1.342 at the largest size uses ten durations within bins 2–12. The marginal ratio varies with support. These finite records leave asymptotic divergence and the crackling relation in a verified non-critical SI regime open.

The new comparison at $g=5$, $\eta=0.75$, $J=0.4$ mV has diffusion gain **1.110**. Of three seeds at each of 4k, 8k, 16k and 32k, two at 32k pass jointly at lower endpoint 2. No runs in this series pass jointly at 3 or 5. This larger gain still gives no independent phase certification. All eight unperturbed trials in the separate silence check also reach an empty bin.

## Reproduce

Use a terminal in this folder. The tested environment is Python 3.10, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. Simulations also use GNU C++17 (g++ 11.4 with native optimization). There is no network dependency. The shell script uses one thread. Numerical libraries and CPU floating-point instructions may affect final digits and individual long trajectories.

```bash
python3 verify.py
bash run_all.sh
```

The first command checks the saved files and the tables in the text. It uses score equations and direct finite sums to audit the fitted intervals, verifies the search decisions recorded for longer candidates and independently optimizes the bounded lognormal where that could change a one-decade decision. The second reruns the gain calculation, all revised window fits and controls, finite-size audit, plots and verification **from the included data**, without simulating networks. It refreshes the derived numerical files and figures. `python3 render_tables.py --write` updates the numerical tables and `WINDOWS.md` after an intentional change to the inputs. For the two independent simulation options use

```bash
bash run_all.sh --simulate
bash run_all.sh --everything
```

Choose **one**. The first repeats all new survey and control simulations before reanalysis. The second also regenerates the historical seed-1 survey, historical stability grids, size series, Poisson illustrations and auxiliary runs. Both take substantially longer and overwrite their outputs. Temporary checkpoints and the compiled simulator live in the sibling directory `../.tmp/PC-002132`. The individual `review_runs.py map`, `control_runs.py higher` and `control_runs.py silence` stages reuse matching checkpoints unless passed `--fresh`. Use the flag after changing the simulator.

The revised C++ sampler uses the leading 12 random bits to start the search in the same integer Poisson CDF. It preserves neuron order and draws, and adds optional per-cell ISI moment output. On the tested build all 28 seed-1 runs reproduce the archived metadata except for timing. For every eligible run, the original strict upper endpoints at lower cutoffs 2 and 3 are checked at the KS limit of 0.03.

**Which quantities require a simulation?** The new survey and higher-gain archives contain chronological avalanche pairs. The higher-gain archive also contains the pooled spike times needed to repeat binning. The historical size series has seed-1 marginal histograms and summary records, including the published bootstrap intervals. The default reanalysis refits those marginals. Reconstructing the historical time ordering, bootstraps, split records and random 3,000-event subsamples from scratch requires the simulations in `run_experiments.py` and `run_deep_dive.py` (the `--everything` option).

## How to read the data

All files below are in `data/`. Survey row numbers are **one-based** in the order of `phase_map.json` and `run_experiments.map_configs()`.

| File | Contents |
|---|---|
| `map_pairs.npz` | Paired $(S,T)$ in time order for every survey record, including the skipped rows. Entries such as `m14_s1` identify row and seed. `manifest` is JSON with parameters, rates, sampling and counts. |
| `map_windows.csv` | Fits by row, seed, variable and lower endpoint. `hit` uses the full discrete KS. `legacy_*` repeats the observed-value calculation. `ks_only_*` omits the likelihood filters. |
| `map_states.csv`, `map_summary.json` | Counts by setting, seed and subset. `both` requires S and T in the same record. `all` intersects the three cutoffs. Combined counts count records, with no pooling of avalanche samples. |
| `map_search.csv`, `higher_gain_search.csv`, `fss_search.csv` | Descending candidates of at least a decade, through the first pass. The first failing check is sample size, KS or likelihood. A blank competitor fit means it was unnecessary. No rows are needed if the maximum is below ten times the lower endpoint. |
| `loop_gains.csv` | All 28 actual settings, including both inactive ones, plus two comparison families. `gain_refined` halves the voltage and frequency steps. |
| `higher_gain.npz`, `higher_gain_*.csv`, `higher_gain_summary.json` | Spike times, population traces, cell ISI moments, avalanche pairs, metadata, diagnostics and windows at $g=5,\eta=0.75$. |
| `silence.npz`, `silence.csv`, `silence_summary.json` | Eight paired population traces, first empty-bin times and summaries at $g=5,\eta=0.80$. |
| `fss_audit.csv`, `fss_windows.csv`, `fit_supports.json` | Historical finite-size estimates, equal-sample-size checks, cutoff scans on two fixed-indegree series and the alternative 128k fits. |
| `phase_map.json`, `theory_hopf.json`, `fss_results.json`, `fss_histograms/`, `deep_dive.json`, `burst_theory.json` | Earlier simulation and theory records. The historical identifiers retain their original names. Unavailable and nonfinite JSON entries are written as null. |
| `summary_stats.json` | Log-log slopes from the historical series and clearly identified survey summaries. |

A window has at least 200 observations, a KS distance at most 0.03, and normalized log-likelihood ratios strictly above 2 against both the exponential and the **restricted** lognormal on the same integers. Widths shorter than one decade are shown for auditing but excluded from hit counts. For an active run, width zero means no interval passed those fit filters. A skipped run has `active=0` and empty fit fields. Missing upper endpoints for unsuccessful fits are blank. See Section 1 of the solution for the parameter bounds and the limitation of this comparison. Times in metadata are in ms. Rates are per cell in Hz. Variables S and T use spikes and bins. The key in the higher-gain `relation` object gives the lower size and duration endpoints, in that order.

To inspect a run without loading Python objects from the archive,

```python
import json
import numpy as np
with np.load("data/map_pairs.npz", allow_pickle=False) as f:
    key = "m14_s1"
    meta = json.loads(f["manifest"].item())[key]
    S, T = f[key].T
    print(meta["dt_bin"], len(T), S.sum())
```
