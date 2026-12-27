## 2026-12-26 18:15 UTC

- Copied the original submission and checked both numbered requests against the paper and source files. Added the leg and invariant dictionary for arXiv:1901.11510 and an exact Gram and GHLP numerator comparison. Corrected the sign of the quadratic in mu11, the root ordering and the determinant dimension-shift powers.
- Replaced the loop assignments by closed regularized intervals and a pointwise inverse-period construction on the reduced curve. Tested it with two cap radii and two regulators. The largest identity error at 80 nodes was 1.04e-29. The previous common-base loop difference has a nonzero 59 component at eps=1/7.
- The initial attempt to use the two printed first moments in the order of the variables did not satisfy stationarity under the chosen relabelling. The check now uses the three-variable polynomial in (B.17), compares it against the full Gram determinant, and solves the stationary-point equations in the submission's variables. An earlier invocation path also assumed a nonexistent parent folder. All paths now use the script location.
- Best format checker output so far is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This is format only.
- Next steps are to align the legacy scripts and outputs with the conventions, rerun all calculations, and audit the project from a clean copy.

## 2026-12-26 23:56 UTC

- The first serial run passed all scripts. The new symbolic check reproduced all nine entries of the reduced pentabox connection in the GHLP alphabet. The three rational examples separately gave 135 zero differences. The optional comparison against the original ancillary basis reproduced all 16 retained coefficients in ten masters.
- Checked the first-order failure of the common-base loop difference analytically. A direct integral of its stems, upper detour and circles agreed with the corresponding regularized path combination to within 1.20e-31. Corrected a sign transcription at the right endpoint of the subtraction formula. The previously attempted isolated circles fail the twisted boundary test.
- Best checker output remains `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
- Started a second serial run in a fresh copy without prior output files. Next compare the regenerated data, finish the source notes and report, and check consistency across the written claims.

## 2026-12-27 00:10 UTC

- Finished the clean serial rebuild without any pre-existing output JSON files. The intersection self-tests and scripts 01–09 passed. The final nine output files agree byte for byte with that rebuild. Repeated scripts 08 and 09 independently, verified the two original ancillary files and compared all 16 cut coefficients with the original master definitions.
- The direct common-base test gives imaginary part on master 59 divided by epsilon of 0.39341175 and 0.39270621 at epsilon 0.001 and 0.00001. These approach pi/8, confirming that keeping just the leading residue failed at finite regulator. The largest error on the three extra-dimensional projection tests at order 80 was 1.88e-29.
- Checked the numerical quotations, root conventions, source links, revised issue, partial claim and two-item response against the outputs and review. Wrote the reproduction report and kept the unreduced contour and four-dimensional identification open.
- Final format output is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This checks format only. Both review items have independent mathematical and computational checks. Further work on the unreduced amplitude would go beyond this revision.
