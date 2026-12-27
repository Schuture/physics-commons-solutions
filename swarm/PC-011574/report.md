# PC-011574 revision report

## Main result

The original pooled likelihoods confirm the reviewers' concern about window dependence. For the exponential taper the filtered density slope changes from 3.6995 over 0.02–0.06 to 3.2957 over 0.02–0.07 and 3.1226 over 0.03–0.08 in the original frequency units. The last fit gives a nominal p-value of 0.224 for s = 3. The decline also occurs at m = 2 and 3. The earlier statement about the whole sub-acoustic tail has been withdrawn.

Using corrected frequencies, the slopes for m = 2, 3, ∞ are (3.697, 3.946, 3.702), (3.368, 3.553, 3.290) and (3.293, 3.405, 3.103) on those three windows. At N = 1024 the corrected pressure ratios are 0.11480, 0.09297 and 0.07894. At N = 256 for the exponential taper, compression changes the ratio from 0.07887 to 0.15253.

The revised analysis uses a bulk relaxation term divided by 9V, recalculates the Debye scales and reselects the modes. A centered pressure derivative on four separately minimized structures agrees with the corrected Hessian response to within 8.3 × 10⁻⁹ in relative terms at the smallest volume step. The frequencies, participation ratios and labels were regenerated from the seed specifications. The input rows, both frequency conventions and numerical checks are distributed with the analysis.

## Reproduction

In the directory containing solution.md, run the commands below. Recomputing the tables requires Python 3 and NumPy. The optional plot uses Matplotlib.

```sh
python3 archive.py
python3 replay.py
python3 analyze.py
python3 verify.py
python3 tables.py --check
python3 plot_windows.py
```

The archive calculation repools stored individual fits using their sufficient statistics. The replay uses archived Debye scales, raw regenerated modes and a bootstrap convention inferred from the archived output. Sorting size and parent identifiers as strings, drawing 48 parents together and using 500 replicates with seed 9 reproduces all 12 posted pooled standard errors and interval endpoints to within 2 × 10⁻⁸. The revision uses 4,096 resamples within size. The six primary ensembles contain 70,620 modes. At the old scale all 36 available per-size counts match, and the maximum discrepancy in slope is less than 2 × 10⁻¹¹.

All 12 inventories pass numerical verification. The data include 141,276 low modes from 11,261 retained structures. The maximum difference between the corrected mean modulus and the correction using the archived bulk modulus with the regenerated Born term is 1.46 × 10⁻⁹. The 24 stress fits and both solver comparisons were also checked. A fresh build reproduced all 48 packaged structure rows and 564 mode rows for parent 14 of the low-temperature exponential taper at N = 256. The unarchived iteration count on the failed quench changed when a redundant refinement was skipped. The packaged data and pair records agree.

Rerunning the scripts in a fresh directory containing just the code, observation files, manifest, archive extract, volume-perturbation data and article reproduced the JSON, all five analysis CSVs, verification output and figure byte for byte.

Repacking the per-parent outputs also reproduced all 36 ensemble observation files byte for byte.

The README describes the data format and optional simulation commands. The supplied platform checker checks file format only. The separate verification script reads individual rows, recalculates the likelihood in a second parametrization and independently checks the main bootstrap errors, normalization and coverage.

## Sources and tools

* PC-011574 problem and platform record, the three numbered review requests, posted issue, original solution, simulation code, analysis script, JSON and CSV tables. These supplied the model, historical estimates, run settings and seed values.
* [Schirmacher et al., Further testing the validity of generalized heterogeneous-elasticity theory for low-frequency excitations in structural glasses](https://doi.org/10.1103/96wr-b4l1) and [arXiv version](https://arxiv.org/abs/2509.04988v3) for the earlier finite-window result.
* [Mocanu et al., On non-phononic modes and glassy dynamics](https://arxiv.org/html/2609.12665v2), especially the model and participation-resolved spectra.
* Local numerical and analysis tools included GCC, BLAS/LAPACK, CHOLMOD, ARPACK-NG, Python, NumPy and Matplotlib. All mode data in the revised analysis are from the specified simulations.

## Remaining uncertainty

The frequency windows overlap and were explored retrospectively. The likelihood-ratio probabilities are nominal. The parent bootstrap estimates sampling uncertainty conditional on this preparation. The limits of low frequency and large size, equilibration of the parent liquids, comparability of glass stability across tapers and the interpretation of very localized modes remain unresolved. The data do not settle either proposed limiting law.
