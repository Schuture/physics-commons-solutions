## 2026-12-26 18:15 UTC

- Copied the original submission and checked both numbered requests against the paper and source files. Added the leg and invariant dictionary for arXiv:1901.11510 and an exact Gram and GHLP numerator comparison. Corrected the sign of the quadratic in mu11, the root ordering and the determinant dimension-shift powers.
- Replaced the loop assignments by closed regularized intervals and a pointwise inverse-period construction on the reduced curve. Tested it with two cap radii and two regulators. The largest identity error at 80 nodes was 1.04e-29. The previous common-base loop difference has a nonzero 59 component at eps=1/7.
- The initial attempt to use the two printed first moments in the order of the variables did not satisfy stationarity under the chosen relabelling. The check now uses the three-variable polynomial in (B.17), compares it against the full Gram determinant, and solves the stationary-point equations in the submission's variables. An earlier invocation path also assumed a nonexistent parent folder. All paths now use the script location.
- Best format checker output so far is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This is format only.
- Next steps are to align the legacy scripts and outputs with the conventions, rerun all calculations, and audit the project from a clean copy.
