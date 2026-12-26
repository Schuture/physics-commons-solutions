## 2026-12-26 09:10 UTC

Copied the posted submission, read the problem, issue and both review points, and revised the scope, the sign argument, the endpoint comparison, the claim file and the numbered reply. The baseline rerun has reached the last dd1 row and agrees with the posted endpoint values. The old Taylor comparison gives no uniform PDE estimate, and using the original frame for asym_pol fails because W_+ is nonnegative. The original output also samples a nearby step rather than the exact contact time.

Best format result so far from `python3 check.py submission` is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This is a format test only.

Next I will check the actual contact times, separate snapshot errors from the grid comparison, and test whether the exact sine coefficient on a specified affine patch permits a rigorous restricted PDE argument. The nonlinear neighborhood question stays open.

## 2026-12-26 10:04 UTC

The baseline replay and the first full revised run finished. The posted four-decimal dd1 factor was 2.7294. Sampling at the refined contact time gives 2.7519, versus the model factor 1.6818. The fixed-time-step spatial difference at K = 80 is below 1e-10, and halving the time step changes the amplitude by 7.54e-5. Both contact enclosures and all five tables pass the independent checks. A second run from a clean copy has reproduced all dd1 rows so far.

The proof for an affine-angle plane wave now uses the exact sine coefficient and has an explicit constrained lift, backward derivative estimate and compactly supported perturbations. All 22 symbolic checks pass, including substitution into both physical Maxwell curl equations. The crossing argument uses relative speeds in a translating cylinder. Monotonicity gives sufficient initial sign widths for an isolated plane contact. The perturbed cylinder hypotheses remain unproved.

The best result from `python3 check.py submission` is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. There is no mathematical grading in this checker.

A first symbolic test used the unsymmetrized matrix and failed. Multiplication by the stated symmetrizer fixed the test. The initial Markdown rendering also treated display math as inline text. Spacing the displays separately fixed it. Next I will compare the fresh numerical outputs byte for byte, rerun the table, symbolic and formatting checks on the final documents, and audit the remaining claims against both review points.

## 2026-12-26 10:32 UTC

A clean numerical replay reproduced the main JSON and log, the four half-step comparisons and the independent characteristic triangle output byte for byte. The endpoint factor is 2.75190 on the main grids and 2.75179 at half the time step. For asym_pol the rational check gives relative speeds 0.014577 and -0.015090, exceeding the required margin 0.013304 in magnitude. The reply and claim distinguish the special plane-wave lower bound from the quadratic model and from the finite-frequency observations.

The 22 symbolic checks, the independent differentiation tests and all 42 numerical rows passed. A first additional table comparison counted absolute-value formulas as table rows. Parsing the Markdown tables corrected that comparison. Deliberately changing the speeds, margins, contact coordinates, refinement records or reported factors made the corresponding numerical checks fail as intended. All numbered equations and local links passed the document checks.

The best result from `python3 check.py submission` is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The checker only checks format.

Next I will compare the final files with the clean copy and rerun the format and saved-data checks. The open mathematical step is control of the evolution and graph bounds for an entire constrained neighborhood. The single-background lower bound does not decide that question.

## 2026-12-26 10:33 UTC — Release check

The final copy passed the saved-data checks with the Python standard library alone. The symbolic identities, linearization checks and numerical triangle comparison ran again from that copy and matched the earlier outputs. Direct decimal arithmetic using the posted JSON and the revised snapshots reproduced 2.7294, 1.6818, 2.7519 and 2.75179. The checked folder contains the proofs, a reply with two numbered items, raw data, verification code and reproduction report. The unchanged format checker returned `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The mathematical limitation remains the missing nonlinear neighborhood estimate described in Section 9.
