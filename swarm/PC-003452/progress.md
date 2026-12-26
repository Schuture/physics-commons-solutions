# PC-003452 revision log

## 2026-12-26 17:57 UTC

Copied the original submission, read both requests, and checked Díaz et al. Part II §4.2.3 against its primary text. Corrected the issue draft, response, result metadata and first sections of the solution. Added a direct evaluation and numerical check of Eq. (49), obtaining 34.6631 and 37.3466 kJ/mol at 300 K. Started rerunning the transport verification and prepared matched charging and release controls.

Best output from `python3 check.py submission` so far is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This only validates the format.

The PDF endpoint was unavailable through the browser. The full HTML text of arXiv:2503.01765v1 provided the equation, figures' descriptions and initial concentrations. The submitted universal onset and exact reversal claims exceeded the numerical evidence. Next steps are to test the finite-time comparisons on refined meshes, preserve reproducibility of the supporting sweeps and finish the scope and methods sections.
