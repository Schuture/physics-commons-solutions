# PC-008094 revision log

## 2026-12-26, 18:08 UTC

- Read the platform record, requests and original files. Reproduced the original numerical JSON byte for byte. Both the mixing code and the shell calculation had held the residual field at fixed unevolved charges.
- Added shared running, a separate gluon coefficient, the benchmark-specific Higgs angles, and both medium prescriptions. The B3 vacuum, peak with fixed ALP, peak with both in medium, and conservative ratios are 1.063, 1.079, 0.749 and 1.256. Added the published shift-breaking luminosity rescaling and drafted the issue text and reply.
- Best format check so far was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. It checks only file structure.
- The earlier inference from derivative emission alone fails once the residual coupling and the additional channel are accounted for. The two luminosity normalizations differ, so adding their numerical ratios would be unjustified.
- Next steps are to finish the revised solution and claim, compare the full rerun with the baseline, and check the numerical results with an independent implementation.

## 2026-12-26, 18:55 EST

- Revised the solution, replacement issue, reply, numerical data and claim. The rerun and the independent calculation agree on both ALP prescriptions, the shell sums and the separately normalized shift-breaking estimate. Only B2, B3 and B6 are below the default peak threshold. No benchmark establishes an acceptable total cooling rate.
- Found that the previous toric computation counted roundoff as negative intersections and missed an LP optimum. Restoring integral relations and verifying a primal and dual certificate for trial 232 corrected the counts. The sampled maximum remains one.
- The format checker returned `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The independent verifier and nine numerical table checks also passed.
- Next steps are to check the remaining summary and issue numbers automatically, clean up the output labels, repeat the calculation from the packaged inputs and document the reproduction steps and limitations.

## 2026-12-26, 19:07 EST

- Finalized the revised solution and issue, numbered reply with `/recheck`, claim, scripts, input sequences, data and reproduction report. A clean full run with `--verify-paths` regenerated all 400 histories and reproduced the submitted numerical JSON byte for byte. The matching-only run agreed exactly on parts 2 and 3.
- All 80 QCD-only quantities compared across the eight original rows agreed at their original precision. The independent calculation also checked the alternative peak and shell treatments, the shift-breaking thresholds and endpoint estimates, and the toric LP certificate. Changing from the original angle grid to the continuous isovector zero changes the peak ratios by at most 0.0001671 at the shown precision. The benchmark set is unchanged.
- A first table check encountered the old quarter-shift column name while regeneration was still in progress. All 16 solution tables, the issue summary and reply table now agree with the regenerated data. Tests against deliberately stale ALP coefficients, a swapped peak treatment, an omitted shift-breaking term and a wrong LP minimum all failed as expected. The Markdown structure and all 725 math expressions passed rendering checks.
- The original checker returned `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. Both review requests are addressed. Further physical conclusions require compactification and stellar inputs outside this revision. No further submission changes are planned.
