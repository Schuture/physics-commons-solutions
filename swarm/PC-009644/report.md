# Revision report for PC-009644

## Findings

This is a partial result in two simulated networks. In the spatial branching sweep, the mean crackling mismatch for 64 grid neurons falls from 0.2147 at a branching ratio of 0.85 to 0.0327 at 0.995. For the overlapping field proxy with 0.1–200 Hz filtering and 3 SD peak detection, mean mismatch spans 0.8254–1.1003 over the six positive settings. For disjoint tiles it is 0.0531, 0.0623 and 0.0562 at 0.98, 0.99 and 0.995. The estimates depend on sampling geometry, binning and event detection. In the separate paired negative-lag test, the largest errors were approximately 0.01199 (population), 0.02336 (64 grid neurons) and 0.02720 (640 random neurons). The last estimate was 0.82280 at 0.85 with causal 4–40 Hz filtering.

## Reproduction and checks

From the revised folder run the following with a single thread.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export PC_WORK="$PWD/.tmp/PC-009644" MPLCONFIGDIR="$PWD/.tmp/mpl"
mkdir -p "$PC_WORK" "$MPLCONFIGDIR"
python3 recompute_dcc.py
python3 test_revision.py
python3 verify_tables.py
python3 verify_claims.py
python3 make_figures.py
```

The default recomputation checks the compact results and `results/crackling.csv`. Its `--write` option regenerates derived values. The slope prediction is the duration exponent minus one divided by the size exponent minus one. The absolute discrepancy is computed for each fit before taking seed means. The table gives inputs and exclusions for 1,189 records. There are 1,053 admissible predictions and 1,035 DCCs, plus 42 copied diagnostic fields in Part F. These counts include summaries of shared observations. The 0.05 denominator margin applies to the size exponent. The CSV includes unguarded ratios for inspection.

I used the saved inputs for the nested fits and reran both 400,000-step recording-length simulations because the previous summaries omitted two inputs. With zero initial states for continuous smoothing, every earlier non-DCC value matches at all ten prefixes. Reconstructing the earlier discrepancy from the new exponent and slope inputs also agrees at all ten prefixes. The zero-phase avalanche detector is independent of that smoothing choice.

Raw replays reproduced the four Figure 2B series across all 17 runs and the seed 41 field sensitivity results. The paired grid, random 64 and overlapping-field fits also agreed across 18 control settings in Part B and eight combinations of size and branching ratio in C1. The seven spontaneous LIF replays reproduced the Part D avalanche fits for the grid and the field proxies, including both field thresholds. The pole-swap and time-step checks agree with the archived values when the respective filter initializations are used.

Both filters and all three spike readouts were replayed on all five E2 traces. Zero initial filter states reproduced the saved negative-lag table. Repeating the two filters with steady initial states changes the worst 640-neuron estimate to 0.82317. I also checked the step-filter startup on the 0.85 branching example and the balanced LIF perturbation and compared the 60 s LIF example against direct lagged products from the same seed.

The held-out error calculation compares predictions from the spontaneous seed means with separate population step responses. For unfiltered fields the measured relaxation and normalized gain errors are 14.2% and 6.7% respectively. See Section 4.3 for the distinction from nominal model targets.

Comparing the original and revised results found no changes to previously recorded values outside the predictions and mismatches. The added entries supply the missing prefix statistics, seed and alternative E2 initialization. The full pipeline is provided for replication. I did not rerun every perturbation ensemble.

The format checker returned `format ok`. Fifteen separate tests check the estimator and data. The table audit makes 622 comparisons against displayed numbers and missing entries. I also tested that the updater caught and repaired a changed prediction, prefix mismatch and copied LIF value in a separate copy. See README.md for the compiler commands, selective replays and full simulation pipeline.

## Sources and tools

* The supplied Physics Commons statement, issue, numbered review, simulator and analysis source, and archived simulation results.
* [Pinheiro Neto, Spitzner and Priesemann (2022)](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1010678), on overlap, binning and the scaling discussion in the supplementary text.
* [Srinivasan et al. (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11335857/), equations 1–3 for the exponent convention and the scaling discrepancy.
* [Wilting and Priesemann (2018)](https://www.nature.com/articles/s41467-018-04725-4), on multistep regression.
* [Munn et al. (2023)](https://doi.org/10.1038/s41467-023-42465-2) and the [calcium-event study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13742520/) as contextual comparisons from the problem record.
* Web search and article pages for the prior-work check. Python, NumPy, SciPy, Matplotlib and the supplied C++17 simulators compiled with g++ for the numerical checks. Version details are in README.md.

## What remains open

Consistency of fitted exponents alone does not establish criticality. The paired biological experiment with a withheld perturbation, realistic laminar geometry, and behavior in oscillatory or supercritical regimes remain open. The negative-lag identity is conditional on the covariance mode. It supplies no general error bound for multimode fitted estimates. The measured held-out response errors apply to predictions from spontaneous multistep regression.
