# PC-008732 revision progress

## 2026-12-26 18:11 UTC

* Copied the submitted folder and ran the three original programs with single-threaded numerical libraries. Both original JSON outputs matched byte for byte.
* Revised Theorem 1 and Eq. (2.3) for the entire static right wedge. Added the thermal CFT, mass-shell and correlation checks, replacement issue text, README, result metadata and numbered reply.
* The original constant thermal weight fails near the cut. It gives 1 for a profile whose modular energy is 0.367879. The vacuum Brown–York first law also fails for a nonempty annulus. With only an annular perturbation, the horizon entropy slope is −1 and the interior Brown–York slope in local inverse-temperature units is zero. The matrix trace check alone cannot address either effect.
* Best format check so far was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This assesses the deliverable format only.
* Next steps are to check clock corrections independently, harmonize the remaining sections and code with the narrower claim, and reproduce the revised outputs in a clean folder.

## 2026-12-26 23:56 UTC

* The solution now separates the spatial cut and the full wedge, both from the assumed island functionals. Updated issue text and metadata record the withdrawal. Added references to previous treatments of the Schwarzschild thresholds.
* Tested the clock entropy directly with matrix eigenvalues. The earlier expectation-value test was insufficient for this purpose. In the noncommuting example the entropy correction falls from 0.0374696 to 0.0000643804 nat as the dimensionless width increases from 1 to 30. Separated tail and quadrature errors for a commuting state.
* The new radius calculations check analytic merger conditions, root precision and the distinction between stationarity and dominance. Corrected a photon energy moment ratio and the normalization of the horizon-radius fluctuation.
* Replayed all four programs from a clean copy of their sources. The three JSON datasets matched byte for byte. The current format result is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
* Next steps are independent checks of the two review diagnostics, a final consistency pass across the posted texts and the reproduction report.

## 2026-12-27 00:07 UTC

* Finalized the conditional full-wedge statement and stated that equality of the outer charge concerns its mean. The symbolic balance gives the signed error of the earlier substitution as the modular defect plus the annular energy in inverse-temperature units.
* The analytic examples are in `CERTIFICATE.md`. The independent verifier integrated the finite interval by a primitive, solved the junctions outwards, checked the fixed marginals and recovered both selected radial mergers. Whole-line Gauss–Hermite integration reproduced the direct finite-clock entropy corrections within 1e-11 nat.
* A fresh run with the output datasets removed reproduced all three JSON files byte for byte and matched the symbolic output. All 116 entries in the seven numerical tables agree with the stored data at the displayed precision. A local TeX installation lacked its format file, so the math was checked with KaTeX instead. All 716 expressions parsed, and the Markdown, links, result metadata, response order and length were checked.
* Final checker output was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The result remains partial. The replacement folder, reply and reproduction report are ready. The remaining scientific question is how to construct and analyze the collected-radiation algebra in a dynamical evaporating spacetime.
