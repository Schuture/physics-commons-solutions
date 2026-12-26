# Revision log

## 2026-12-26 18:11 UTC

Copied the submitted folder. Read the issue, problem, review and original analysis and code. Checked Shastri et al. against both versions of the article and removed the cosine in all three calculation paths. Regenerated the comparison plot and pure-spaceplate roots. Wrote the revised full-mode argument and a separate analytic and numerical lens test. Counted the 12 thresholds in the former example. The one-core solver rerun is in progress.

Best format check so far with `python3 check.py submission`

`{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`

The original singular-value proof used the weak inequalities and the finite-lens columns used bands outside the hypothesis of Theorem 2. Direct evaluation of a very small singular value was sensitive to roundoff, so the check now uses two test inputs plus a Parseval bound. The optional one-dimensional Clarabel run returned a solver error. The SDP driver also reports some inaccurate SCS statuses, which will be kept separate from the main result.

Next steps are to finish the Theorem 2 scope statement, update the numerical sections and metadata, check the phase count against finer sampling and recheck the saved data and solver results.
