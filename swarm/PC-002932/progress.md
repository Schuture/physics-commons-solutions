# PC-002932 revision log

## 2026-12-26 18:03 UTC

* Copied the submission, read the three requests, checked the stored BP last changes and reviewed the prior paper and Commons #7493. Separated finite-iteration benchmarks, exact circuit comparisons and the local-tree statement.
* The unchanged format checker currently gives `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This checks file presence and JSON shape only. The response and results are still being updated.
* The earlier mixed bond caps were unsuitable for a graph comparison. The 45-update loop readouts failed their tolerance. The 600-step damped diagnostic reproduced the expected two means but left one residual near 0.000058. A larger readout cap and a separate undamped residual test are in progress.
* Repaired the archived P2A entry point and matched the 32 printed rows to the saved table. Tested a batched message update against the original contraction. Next are matched bond-cap sweeps, statistical and residual checks, and synchronized issue, README, solution and response text.

## 2026-12-26 22:54 UTC

* Recovered the saved results after the job interruption and resumed the unfinished sensitivity tests on one CPU. The K55, matched C1, short-time loop and regular-graph C1 blocks now pass the data audit for 92 measurements and 1,364 conditioned solves. The original format checker gives `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
* Corrected the issue, README, result and solution. On the original four K55 draws at time 5, order 0 gives 0.6297 ± 0.3113 and order 4 gives 0.6566 ± 0.3045 (SEM), with maximum undamped residual 2.33e-9. The paired change is +0.02695 ± 0.04835. On K66 the short-time bimodal mean change switches sign between caps 3 and 4. The full-state check for all 32 short-time girth reference vectors passed.
* An undamped test at cap 3 failed its tighter evolution criterion in 600 updates. Damping and a longer budget allowed the first case to meet the residual test, changing its C1 from 1.1164 to 0.6899. The extended test now covers the remaining seeds. Separate checks tighten the K55 readout and evolution settings. Next steps are to audit the additional blocks, finish the response and run the verification suite on a fresh copy.
## 2026-12-26 23:20 UTC

* Completed the matched controls, the tighter K55 runs and all 30 damped layer checks. The archive audit now covers 116 measurements and 1756 conditioned solves. The 56 independent full-state inputs matched. The additional short-time girth check passed on 32 inputs. The two evolution settings are now shown on the same axes in Figure 1.
* A hundredfold tighter K55 readout target shifted each mean by less than 4e-10. For K66 at cap 3, a tighter evolution changes mean C1 from 1.1274 to 0.6275. At cap 4 both compared means retain all four displayed decimal places. The original BP update reproduced the first K66 C1 and loop vectors at caps 3 and 4 to within 2.1e-13 per entry.
* The default NumPy contraction path for the full K33 expansion was slow. Allowing a larger intermediate reduced the summation cost. The new unit results changed only two order-9 entries by less than 9e-18. A clean copy passed the numerical verification, table transcription (376 entries), full-state audits, figure regeneration and reproduction of the unit data and the parsed girth table. The unchanged format checker returned `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
* Next are the final independent check of the sensitive K66 evolution without batching, a comparison with the original contraction ordering, and a final check of the posted files.
## 2026-12-26 23:22 UTC

* The first K66 case at cap 3 and time 3.5 with tighter layers reproduced C1 = 0.6899335712 with batching disabled for the entire calculation. The largest difference across 66 entries was below 4.5e-14. The original contraction ordering independently reproduced the submitted unit data. No discrepancy affects any displayed result.
* Final deliverables include the issue, solution, 477-word numbered response, data, figure, scripts and report. The revised claim remains a finite-size partial result. The full-state and data checks passed, and the checker result is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
* All three requests have been addressed. Further accuracy claims at larger sizes or extrapolations to a classical complexity boundary would require different evidence and are left open.
