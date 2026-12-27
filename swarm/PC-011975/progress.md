## 2026-12-26 18:31 UTC

Copied the original submission, checked the review against all 22 C configurations and the original 40 paired noise seeds, and reproduced the known-PSD linear calculation (25.47% and 83.41% in the population, 8 and 33 crossings on the original draws). Added a full-frequency signal Jacobian, a profiled Whittle noise fit with the original priors, multi-start comparisons and per-fit output. The first pass on the 8σ ensemble is nearly finished. The first two-day −1PN trial gives z near 21 when the GR noise fit is also redone.

Best format check from python3 check.py submission is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. This checks structure only.

The original few-step damped fits and a trial with simple line searches were unreliable for curved parameter directions. One exploratory fit hit a distance bound. The revised method handles active bounds and checks one-sided slopes at the ringdown amplitude taper. Next are the full C grid, a controlled replay at the old PSDs, extra checks of the neighbour's secondary sky solution and final tables, figures and cross-checks.

## 2026-12-26 19:58 EST, resumed work

Recovered the three completed −1PN runs and the first pass on all 40 neighbour tests. Resumed experiment C from its checkpoints, including the two-day 50σ ringdown run (z 49.34 to 37.06, e −0.143). The short optimizer can end well below the best likelihood, particularly in the A,E-only controls. The new procedure saves the lower endpoints and repeats the best fit from additional perturbed starts where necessary. Next are the remaining C cases, the extra sky starts for the neighbour tests and a controlled replay of the old PSD estimates. The most recent checker result remains format ok, score 0 (format only).

## 2026-12-26 20:15 EST

All 120 selected fits in the paired 8σ experiment met the gradient tolerance (maximum 0.000486). Independent sky starts discovered a higher likelihood that changed the flag on seed 9818. Results are 13/40 and 35/40, including 22 joint-only flags. The first 15 C cases have three or more agreeing trials. Added explicit independent catalog offsets where the three initial trials disagreed, plus direct full-grid re-evaluation and finite-difference checks. The two-day 15σ GR step could overshoot near the maximum, so I added fractional backtracking, reran it and found a change in fixed-PSD z of about 0.000001. The two- and five-day old-PSD controls reproduce the original short-step issue. In the five-day case continuing from the reviewer's five-step check raises log likelihood by another 0.478.

Best format checker output is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. Remaining work includes finishing the long-duration GR and signal fits, independently cross-checking the final widths, completing the old-PSD controls and refreshing Figure 3 and tables.

## 2026-12-26 20:54 EST

Completed the 22-case C grid and four controlled old-PSD replays. The three starting catalogs could agree on a lower sky solution. Transferring starting sky coordinates across durations and strengths and refitting all parameters raised the two-day 50σ ringdown GR log posterior by 21.779 over the primary starts, replacing the provisional z of 37.06 with 37.32. The 30σ −1PN values with the re-estimated GR spectra are 21.04, 25.31 and 26.13. The 110 fits have three or more matching objectives each. Additional displaced catalog tests reproduce the 48 cases with primary-start disagreement. A K=40 line search ended at score 0.0004415. Two further trials match its objective to 0.00000005 at the target tolerance.

Regenerated Figure 3 over the full band, replaced the issue text and narrowed the claims. Direct likelihood and 168 finite-difference width checks passed. All 80 neighbour classifications were preserved. The best format checker output is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. The numerical tables also pass their own consistency check. Next are a clean replay of the neighbour tests and verification of the expanded per-trial diagnostics.

## 2026-12-26 20:56 EST

The independent copy reproduced all 40 paired 8σ draws, and all four principal experiment C cases, byte for byte in the JSON files. The expanded verification confirms all 88 free-deviation injection starts reached their respective highest groups. The two verification modes agree on the likelihoods and classifications. Running bash reproduce.sh verify, python3 verify.py --full-fd, python3 tables.py and python3 check.py submission passed. The checker output remains {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. The original short optimizer discrepancy is explained by the controlled comparison in section 5. The remaining scientific limitation is coverage and attribution under realistic catalog and noise uncertainty, which is outside the measured scope.

All four original-PSD replays also reproduced byte for byte in the separate copy. The replay resumed from its checkpoint after a timeout. Final format and table checks passed.
