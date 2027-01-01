# Progress in Eastern time

## Dec 27, 23:51 (started 23:41)

Located candidate 1 and opened the BMN drift formula, the Rudolph paper, the pinned Lean theorem, definitions and proof entry points, the Parra and Plunk discussions, Landreman and the December Li and Zhang preprints. Checked the Chiba abstracts through DataCite after direct full-text access failed. Wrote the initial plan in submission/NOTES.md and expanded it to a full candidate proof. The central step is to integrate the sum of all ordinary bounce drifts inside a fixed line segment. This avoids the unresolved issue with continuing individual wells. Detection of critical values by local mass, a return map on the maximum set and an argument comparing the first affected fractional power appear to handle the remaining degeneracies. Included local trajectory analyticity and a proof of opposite signs for ordinary bounces.

Trying to track an analytic branch in the transverse label has no justification at this regularity. I dropped that approach. No large Lean rebuild has been attempted. The final implication cites Rudolph's Theorem 1.

Best output from python3 check.py submission (format only) was
```
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}
```
Next I will stress-test the mathematical argument, audit the external theorem and its dependencies within the resource cap, and prepare a readable reproduction package.

## Dec 28, 00:40

The written result now includes a sharp all-orbit criterion, a direct exact axisymmetric example and opposite signs of trapped drift on a common open rectangle of parameters in the absence of rotation symmetry. The proof got shorter. Comparing the sublevel distributions between adjacent maxima also fixes the return time. After two cycles every inverse coefficient returns, so a period on a single dense line restricts the Fourier support. This avoids having to classify the topology of a subgroup of the angular torus.

Rebuilt the selected upstream Lean dependencies at the pinned December 25 revision. All 1,174 selected QS modules have compiled files. The new Reduction.lean checked the regular-primitive or circular-axis dichotomy and propagation from a circular axis. The full Rudolph replay includes individual algebraic jobs reported to need well over the 32 GB limit. I used a second geometric proof via Zhang's Theorem A in the positive-rank case. Replayed all 38 of Zhang's ancillary algebra programs successfully. That checks the computations only. It does not verify the entire preprint.

New Lean proofs check Abel inversion and sublevel recovery, splitting into ordinary bounces, the critical-value test, a continuous graph of maxima in a rectangle, the moving endpoints in the gap lemma, generalized power-series comparison, contact orders and the return of the two inverse germs. Completed the combined return lemma with only standard Lean axioms. SymPy checked the Cartesian identities of the exact example. Direct access to the Chiba manuscripts remained unavailable and no deduction uses them.

Best output from python3 check.py submission is unchanged
```
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}
```

Next I will connect more of the local checks to the global surface argument, run the reproduction script on clean local outputs, and audit the exposition, references and final artifacts.

## Dec 28, 01:40

The central implication now checks in Lean from the spatial formulation. Drift.filling uses the pressure law, smooth nested equilibrium, and normalized simple bounce time averages on dense nonclosed surfaces. It concludes the exact QS filling of the external theorem. A standalone Mathlib proof checks Angles.one_phase and Angles.family. I also checked the positive finite duration at simple turns, the projection of the drift and the mapping to the required angular tests. A clean rerun is in progress and has passed 30 of 45 local files so far. The final geometric step has its cited result as an explicit hypothesis. The report and verification guide will distinguish this from the unconditional new deduction.

Added a quantitative lower bound from two field-line segments. A direct attempt to make a statement about distance from spatial symmetry would need quantitative control on continuation, which is absent from the proof. Instead, a logarithmic difference of measured sublevel integrals gives a certified lower bound on at least one ordinary bounce drift. Working through Landreman's sheared example, I obtained a near-axis drift law, an exact argument for nonconstant transform using Appendix C and a preliminary interval check of opposite signs on a finite range of levels and energies. The published transform examples alone are numerical and I did not rely on them for density.

Best output from python3 check.py submission remains
```
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}
```

Next I will verify the interval bounds independently, finish the application and check the final transcripts, manuscript and report.

## Dec 28, 01:50

Completed the clean replay of 45 original Lean modules, 4,928 lines. All 81 reported axiom lists contain only standard Lean axioms. The 45 source digests and the pinned upstream tree matched the record. The written proof covers the physical identification of the normalized averages, including the action within each connected simple bounce family. The trusted external conclusion, the two positive-rank cases left as hypotheses in the reduced replay and the alternative through Zhang are specified separately.

The two-segment bound and the opposite-sign corollary are in §7. Appendix II proves a local law using the curvature and Hessian at a minimum of the on-axis strength and verifies a continuum of ordinary bounces in the sheared Landreman equilibrium. Direct subdivision originally bounded radii away from zero due to a division by k. Cancelling the factor first extended the certificate down to arbitrary positive k through 1/50. Both Cartesian and surface-coordinate calculations certified every one of 6,400 interval boxes. A fresh Python environment reproduced both submitted example outputs exactly. The example does not use either rigidity preprint.

The final 19-page manuscript, Markdown sources, report, transcripts, interval scripts and reproduction instructions are in submission. The format-only checker still returns
```
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}
```

The requested endpoint is reached by theorem. The most valuable next verification is the full external geometric build, whose reported individual jobs exceed this run's memory. The smooth shell and quantitative spatial stability questions are beyond the endpoint.
