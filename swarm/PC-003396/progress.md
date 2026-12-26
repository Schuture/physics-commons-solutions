## 2026-12-26 18:03 UTC

Copied the submitted files and examined both requests. The original 0.034 came from a named example outside the 120-point grid. Rechecking the first six survivors with the original code reproduced the −0.256741, −0.166046, −0.116069 counterexample. A rerun with the revised script has reproduced the 120 input rows and 23 cut passes and is evaluating every survivor. Exact caching of repeated coefficient and gradient evaluations is being checked against the original numbers. The published random quartic screen misses a negative direction in its own polynomial, so it is insufficient as a stability test. The leading-order mixing calculation gives +8.6782% and +8.4096% for the two charged-Higgs masses, versus +2.7454% at the cited reference point. An independent integral representation agrees with the logarithmic formulas.

Best format check so far from `python3 check.py submission`

```json
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}
```

Next, finish the signed scan table and update the issue text, README, result and response. Check the extrema, stability caveat and mixing inputs independently. Keep the thermal histories only as excluded examples.

## 2026-12-26 22:54 UTC

The 23 selected inputs each have three successful signed transport solutions. Their largest magnitudes at 0.10, 0.30 and 0.55 are 0.256741, 0.166046 and 0.116069. All occur at grid 14 with negative signs. Grid 37 gives −0.118161 at 0.10. Restricting to the degenerate rows gives a maximum of 0.006099, so the earlier 0.0033 claim for that subset also failed. The final archive agrees with all 23 saved rows and exactly reproduces the old fields for the nine separate named comparisons. Recomputing all 120 cut decisions passed. The solution, README, issue text, machine claim and response now distinguish the finite grid estimates from the two excluded thermal histories.

The first strategy of reading the named illustrations as a grid bound failed because the presumed maximizer is outside the grid. The original stability test also misses a negative direction. Both limitations are documented, and no additional cut was applied to the requested 23 inputs. The two excluded points give leading-order mass ratios 1.086782 and 1.084096. The reference ratio is 1.027454.

Best format result from `python3 check.py submission`

```json
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}
```

Next, finish the numerical resolution checks at the largest scan estimate, rerun the extended histories, and check figures, links and tables against the regenerated outputs.

## 2026-12-26 23:35 UTC

Section 3.4 now separates eight choices of transport tolerance, mesh, endpoints and radial sampling at the grid maximum, 24 solves including the reference. Tightening the tolerance did not address the large interval effect. At fixed spacing 0.125 the low-speed signed ratio changed from −0.255225 on [−30,50] to −0.098313 on [−50,80] and +0.018326 on [−50,240]. The tabulated maxima apply only to the original settings. Both the sign caveat and the negative quartic direction are documented alongside the results.

Both extended histories and the BM-A sensitivity suite reproduced the original physics values. The new output separates the two action-table temperature estimates. A quadrature warning during cooling prompted a second calculation using transformed variables. The largest absolute changes in the direct bosonic integrals were 4.38e−12 and 3.66e−11. The stored washout exponents and survival factors did not change. The LO box calculation gives illustrative mass differences of 19.81 and 19.76 inverse ps with the stated SM normalization. The exclusion uses the relative comparison with the Fig. 5 boundary.

The updated figures, source links, numerical tables and response have been checked. Injected errors confirmed that the saved-data verifier rejects an omitted survivor, stale maximum, sign error, missing mixed box and incorrect flavor decision. The best platform result remains

```json
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}
```

Next, finish comparing all 23 cases against the original point evaluator without the caching changes. Repeat the clean-directory checks and finalize the report.

## 2026-12-26 23:37 UTC · Final checks

The original point evaluator with transport enabled matched every common output field at all 23 selected inputs, including the 69 signed ratios. All nine named comparisons matched the posted archive. The report gives the cross-version procedure and the standalone reproduction commands.

Recomputing the 120 cut decisions passed. In a clean copy the saved-data verifier passed and the mixing calculation, result summary and CSV regenerated identically. The Markdown tables agree with the archived results, all local links resolve and the 403-word response ends in `/recheck`. The unchanged format checker returned

```json
{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}
```

Both review requests are addressed. The remaining physical question calls for a viable history or a class-wide exclusion. The reported estimates establish neither. No further changes to the reviewed grid or benchmarks are planned.
