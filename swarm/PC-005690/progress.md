# PC-005690 revision log

## 2026-12-26 17:59 UTC

- Copied the submitted folder and read the problem, post, review, solution and code. Checked both the HTML and PDF of arXiv:1903.01421v3, and checked the conventions and Table I in arXiv:2504.06849v2.
- Revised the main derivations, summary, result record and reply. The exact step failed the initial-response identity at the proposed onset. A bounded localized change of density only controls the order from above. Added a non-cancellation condition for a lower bound, and retained the necessary memory term.
- Best format check so far from `python3 check.py submission` was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. It does not assess the physics.
- The original grid maximum for the sharp step missed an endpoint, and two reported runs had only profile files. Started sequential reruns. Next steps are to check the moment algebra, bound the step directly, and compare matched-time profiles and energies with the output logs.

## 2026-12-26 23:55 UTC

- Verified the two overlap relations and their distinct status against FFRT. Added the exact-step proof, ten rational interval enclosures, fifteen exact-arithmetic moment tests, a run manifest, data notes and a reproduction script. The direct fraction and integer step calculations agreed. The archive audit and the two-solver short-time test passed. The three uniform energies had a difference ratio of 3.923.
- New matched traces and profiles resolved the original quadrature mismatch. The response below the proposed cutoff in the 2+5 test is 0.006683, 0.006685 and 0.006686 at 128, 192 and 256 points. The 160-point long 2+3 run had a small final energy rise. A separate optional 192-point extension to 10^6 advanced too slowly and was stopped after 606 CPU seconds. No result is inferred from its incomplete trace.
- The best output of `python3 check.py submission` remains `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. A first LaTeX installation lacked its format file. All 626 math expressions in the draft rendered with KaTeX.
- Two additional time comparisons were interrupted. Restarted them and will use only finished traces with verified profiles. Next are the fixed-window comparison, final consistency checks on the text, and a fresh archive audit.

## 2026-12-27 00:10 UTC (December 26, 19:10 EST)

- Completed the interrupted 3+4 comparison. The additional 2+3 trial targeting 10^5 on the default 160-point grid was slow and stopped at 180 CPU seconds. The default 128-point result remains in the data. Repeated 10^4 and 10^5 on the grid for 10^6 instead. The 160 nodes matched exactly and all intermediate records shared with the longest run agreed. The response on the fixed unit interval fell from 0.0008857 to 0.0006946 to 0.0006036. These are finite-time observations.
- A freshly compiled smoke test passed. A clean-copy audit checked 26 manuscript rows, 10 scalar enclosures, 15 constructed response tests, 34 traces and 23 profiles, including 13 with corresponding traces. The saved-data tests for the main examples and resolution study passed. The audit does not reintegrate every auxiliary sweep. The report describes the exclusions and the scope of the computational checks.
- Best output of `python3 check.py submission` was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. Both requests are addressed in the solution, result record and numbered reply. Further finite-time sweeps would not establish the missing limiting response hypotheses. The final clean-copy release check passed, including the numerical audit and a separate rendering check of 719 math expressions. No further computation is planned for this revision.
