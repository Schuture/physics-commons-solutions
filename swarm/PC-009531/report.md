# PC-009531 revision report

## Main result

A pre-formed straight band can arrest when both tip margins exceed the available load. That stopping rule is too restrictive when a more distant weak site on the same row can yield. In the fixed-stress cohesive Weibull test, the largest reduction in the 50% runaway stress is associated with removing the adjacency restriction. Allowing off-band yielding then produces a smaller, size-dependent change. The experiment uses independent margins with mean 1 and shape 1.5, a width-one seed of length 16 and a periodic Picard kernel at unit compressibility factor.

| $L$ | Straight $D_{50}$ (DP, SE 0) | Row-only $D_{50}$ | Full $D_{50}$ | In-line reduction | Off-band reduction |
|---:|---:|---:|---:|---:|---:|
| 128 | 0.8063 | 0.5342 ± 0.0045 | 0.4326 ± 0.0048 | 0.2722 ± 0.0045 | 0.1016 ± 0.0065 |
| 256 | 0.8271 | 0.5654 ± 0.0088 | 0.5222 ± 0.0043 | 0.2617 ± 0.0088 | 0.0432 ± 0.0096 |
| 512 | 0.8328 | 0.5720 ± 0.0104 | 0.5647 ± 0.0146 | 0.2608 ± 0.0104 | 0.0073 ± 0.0126 |

The straight values are roots of the two-tip probability law, with no sampling error. The row and full estimates are linearly interpolated crossings of monotone probability curves. Errors are bootstrap standard deviations from 20,000 paired resamples stratified by size and stress. The in-line reduction is straight minus row and the off-band reduction is row minus full. The original probability comparison at excess 0.55 is separate from these finer-grid estimates. On those original fields the row and full counts are 127 and 175 of 200, 68 and 88 of 150, and 25 and 26 of 60 in order of increasing size.

The finer grid uses 400, 300 and 160 pairs per stress in order of increasing size. All three paired 95% intervals for the difference between the reductions favor the in-line contribution. The additional off-band reduction at $L=512$ has a 95% interval $[-0.0265,0.0267]$, so its sign is unresolved. Treating all event-limit cases as hits moves the full crossings by at most 0.00141. A seven-point local logistic fit also gives a larger in-line reduction at every size. These sampling intervals are conditional on the chosen estimator.

## Reproduction and validation

From the revised folder, `bash reproduce.sh` rebuilds the summaries and figures using the saved observations. `python3 weibull_analysis.py` isolates the new results and the interpolation and event-cap sensitivity checks. `python3 verify_estimates.py` checks the simulation counts, paired probability changes and stress estimates with an independent reader and SciPy fits. `bash reproduce.sh --controls` replays just the original-grid masks. `bash reproduce.sh --weibull` regenerates the data underlying the new comparison. `bash reproduce.sh --all` also runs the previous simulation suites. The other lattice and atomistic trials are supplied observations reanalyzed in this revision.

`bash reproduce.sh --verify` checks simulated spans against direct row matrix solves and the adjacent-tip rule, and replays the original full runs. The 1,230 matched fields gave no discrepancy in either set of truncated spans. The three original full CSVs reproduced byte for byte. An extra check compared the two restricted rules and the full solver with literal full-grid updates on six fresh fields per size. `weibull_checks.json` records the results. The straight rule also gave 4,132, 4,086 and 4,115 hits out of 8,192 at its three computed half-probability stresses. An independent reanalysis with SciPy reproduced all six fitted row and full crossings. A clean replay of the six original-grid mask files and the analyses regenerated the same data, summaries and figures byte for byte. The platform checker validates file format only.

## Sources and tools

The primary inputs were the supplied problem and earlier platform record, the posted issue, review point 1, and the submitted simulator, analysis programs and per-trial data. The numerical revisions use those programs and new runs of the controlled seed experiment. The following sources were consulted for the scope of the comparison in Section 7.

- Critical weak-region size and preparation dependence are discussed by [Popović, de Geus & Wyart](https://arxiv.org/abs/1803.11504) and [Ozawa et al.](https://arxiv.org/abs/2102.05846).
- The background on cooperative spreading follows [Pollard & Fielding](https://arxiv.org/abs/2103.06782).
- The film and double-notch comparisons refer to [Glushko et al.](https://doi.org/10.1038/s41467-024-49829-2) and [Sun et al.](https://arxiv.org/abs/2512.20121).
- The instability and transverse-width studies are [Kumar & Procaccia](https://arxiv.org/abs/2602.10677) and [Fu et al.](https://arxiv.org/abs/2606.08540).

Local calculation tools were Bash, GCC 11.4.0, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. The source checks used arXiv abstracts and the journal's indexed text.

## What remains open

A half-system span can contain gaps. It does not by itself identify a connected front or a full-system fracture. The comparison is made at fixed stress and for a particular order of relaxing path restrictions. Coherent front advancement at fixed strain with spatially correlated thresholds, branching, evolving residual stresses and sample-size dependence still needs a predictive treatment. The small atomistic ensembles only probe local stress and yield margins. They do not test the entire stopping distribution.

