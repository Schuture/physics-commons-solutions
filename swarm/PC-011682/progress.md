## 2026-12-26 18:14 UTC

Copied the submission and checked the two review points. The common SHiP cuts select 152 IH and 108 NH cells. The stronger IC19 IH cap leaves 110. The original detector grid was at eta = 0.50, so reusing it for the BAU phases would mix two different flavor compositions. Recomputed the grid at the target phases, linked the original ULYSSES 3.0.2 rate data for offline use and reproduced the IH phase failures with 6 and 24 Re omega samples. The initial environment lacked ULYSSES and would have silently used constant rates. The new loader requires the included tables. Direct matched examples are done. The full selected-cell calculation is running.

Best format check so far from python3 check.py submission
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}

Next steps are to revise all solution sections consistently, check the numerical stability of the small splitting and recheck projected detector boundaries and the BAU error budgets. The format check alone is insufficient for these.

## 2026-12-27 00:55 UTC

Both review points now have explicit numerical checks. The 17 IH phases sampled over 1.45–1.60 at the review point all give a spread above 0.5 with both six and 24 Re omega samples. Recomputed the xenon centers and the failure at eta = 0.50. The first matched IC19 IH grid passes at all 118 selected cells. An interruption prevented the first monolithic run from finishing. The restarted calculation resumes from per-cell checkpoints. The old zero-smearing 10 meV check had used a splitting in GeV with a mismatched label. Replaced it with an analytic integral and confirmed 0.500118 for the LNV probability by independent quadrature.

Best checker result from python3 check.py submission
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}

Next I will finish the other matched grids, verify every projection against the saved samples, and update the texts and report with the tested scope.

## 2026-12-27 01:16 UTC

Finished the IC19 pair and IC24 IH grid. Of 104 IC19 NH detector cells, 77 pass the extended BAU test. For the other 27 the Dirac-phase uncertainty alone is too large. IC24 IH has 161 passing cells, including one at 1.5 GeV, U² = 10⁻⁷ and ΔM = 3.16 × 10⁻⁵ eV, conditional on η = 1.35. Treating detector reach as a joint BAU region would have missed both effects. IC24 NH is running.

The independent calculation in ship_quadrature.py agrees on all six low-mixing masks at 32 × 400, 64 × 800 and 128 × 1600. A fresh run of the original map generator reproduced all 30 input arrays, as well as the Poisson runs and convergence checks. A second calculation reproduced all 23 arrays of the new restricted map. The earlier 10 meV diagnostic correction has no effect on the map.

Best format result from python3 check.py submission
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}

Next I will finish the last grid and run the tighter solver and 24-point checks at marginal cells, check the separate rerun against the published samples and finish the machine-readable claim and mass-by-mixing table.

## 2026-12-27 01:38 UTC

All 477 detector-selected cells at the BAU phases have been propagated. The passing counts are 118/118, 77/104, 161/161 and 94/94 for IC19 IH, IC19 NH, IC24 IH and IC24 NH. The lookup table, Result and numerical metadata have been updated. A transcription check caught and corrected the IC24 NH upper ΔM/M̄ ratio to 1.19 × 10⁻¹⁴. A missing import in the new stability check was fixed. The rerun and an additional standalone copy now reproduce the six classifications including the closest IC19 NH pass and failure. The tighter settings change the spread by less than 0.00052 at all six IH stress-test controls. The two checks at the published NH solar mixing give 0.4961 and 0.6064. The clean replay of the examples, xenon, phase and precision files agreed exactly.

Final numerical check from python3 submission/verify_revision.py
PASS (all grids)

Best format check from python3 check.py submission
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}

Both requests are addressed and the reply ends in /recheck. No review work remains. Further work on realistic backgrounds, continuous phase coverage and momentum-dependent kinetics goes beyond this conditional revision.
