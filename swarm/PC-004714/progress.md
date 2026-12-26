# Revision log

## 2026-12-26 18:11 UTC

Copied the submitted folder. Read the issue, problem, review and original analysis and code. Checked Shastri et al. against both versions of the article and removed the cosine in all three calculation paths. Regenerated the comparison plot and pure-spaceplate roots. Wrote the revised full-mode argument and a separate analytic and numerical lens test. Counted the 12 thresholds in the former example. The one-core solver rerun is in progress.

Best format check so far with `python3 check.py submission`

`{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`

The original singular-value proof used the weak inequalities and the finite-lens columns used bands outside the hypothesis of Theorem 2. Direct evaluation of a very small singular value was sensitive to roundoff, so the check now uses two test inputs plus a Parseval bound. The optional one-dimensional Clarabel run returned a solver error. The SDP driver also reports some inaccurate SCS statuses, which will be kept separate from the main result.

Next steps are to finish the Theorem 2 scope statement, update the numerical sections and metadata, check the phase count against finer sampling and recheck the saved data and solver results.

## 2026-12-26 22:56 UTC

Theorem 1, the abstract and the metadata now cover the full angular spectrum of a pure spaceplate with one amplitude across all Bloch sectors. Theorem 2 is restricted to a closed interval without a Wood anomaly. The former combined bandwidth columns have been removed from the manuscript, scripts, graph and data. The independent integer Fourier enclosure for the finite-lens example gives $s_{\min}/s_{\max}<0.0056$. The midpoint estimate of the packet-to-normal ratio is $0.00530273$. The phase test stabilized at 46.728448 turns over four intervals, with a separate endpoint check near 46.728484.

Best format check with `python3 check.py submission`

`{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`

The first sweep was interrupted after its first two 2D convergence grids. The saved log agrees with the retained results for the rows that completed. The standard-library comparison audit caught one transcription error in the scattering table, corrected to 0.157. The stored status labels are interpreted only as numerical solver output. Next I will compare the regenerated data with the tables, finish the remaining grid checks and run the tighter solver checks.

## Final verification · 2026-12-26 23:40 UTC

I regenerated the pure-spaceplate tables and plot and independently checked the source formula. The four-grid coarse sweep was completed in stages. In the optional sweeps I removed bisection on nonnested frequency pairs and stopped treating inaccurate solver flags as feasibility. Both optional Clarabel probes returned solver errors. The manuscript now discloses this limitation.

The seven forward grids agree with the stored values. I reran all 12 tighter SCS cases. All statuses and reported residuals matched the original data. These discrete tests are separate from the continuum result.

A clean copy passed the original format checker, the independent data checks in `verify_revision.py` and the integer Fourier enclosure in `lens_certificate.py`. The comparison plot has the same digest on regeneration. The finite-$F$ bandwidth problem remains open. No other changes are planned for this review.

Final output of `python3 check.py submission`

`{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`
