# PC-011433 revision log

## 18:10 UTC

- Copied the posted folder before editing. Read the problem, issue, two review items, solution, metadata, code and data. Reproduced the baseline JSON byte for byte using Python 3.10.19 and NumPy 2.2.6 on one thread.
- Checked BBM §§9.3–9.4, BG Corollary 1.4 in the preprint, Mohr–Zhang §6.2.2 Theorem 21, and the original sources. Drafted the replacement issue, README, response, metadata, prior-work section and the diameter proof through the centered bound.
- Best format check to date from `python3 check.py submission` was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This does not assess the mathematics.
- The previous account of the straight-stadium literature was too narrow. Also, bounding angular drift through m bounces did not establish the bounce count on the support, and the stated space of smooth compactly supported functions was not the fixed-support Fréchet space needed by the category argument. Counted the bounces in the full disk first. The old corner calculations have incompatible stable and unstable Jacobian conventions, so they cannot certify a flow spectral statement.
- Next steps are to finish the norm and fixed-pair arguments, check the polygon and straight-stadium comparisons, separate the unresolved cases, and validate the computations and references.

## 00:32 UTC, 27 December

- Finished the two review corrections across the replacement issue, guide, solution and structured claim. The published straight-stadium obstruction and the drive-belt collision-map limit are credited separately. The proof of the flow result now includes the count on the whole support, norm estimates and the fixed-support category argument.
- Replaced the unsupported corner spectral conclusions with local checks. A diverging wavefront test could not validate a stable Jacobian. Reversing the trajectory and radius now checks contraction explicitly. The previous cusp timing counted the central chord twice. Starting at its midpoint fixes the timing.
- Regenerated the data and reproduced the new file byte for byte. The five geometry tests passed and the displayed numerical results agree with the JSON. The nine Monte Carlo estimates are within 1.70 standard errors of quadrature. Best output from the original format checker was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
- Next, recheck the literature qualifications and the statement of the revised claim, then run an end-to-end check on a clean copy of the package.

## 00:40 UTC, 27 December — final

- Both review requests are addressed in the replacement issue, README, solution, result and numbered reply. Verified the cited BBM, BG and Mohr–Zhang pages and the distinction between fixed observables in the straight stadium, map sums in the skewed stadium and the physical-time flow argument. The draft reply ends with `/recheck`.
- The first trajectory checks tested individual paths. To check the integral reduction separately, added direct integration with Cartesian reflections at one and three hits. It agrees with the reduced quadrature to within 3e-9. Tests also check straight-stadium unfolding and the effect of rescaling length and time. All eight tests passed in a clean copy.
- Reproduced the reference JSON byte for byte in a clean copy, verified the displayed values against it and checked local links and mathematical markup. The original checker returned `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
- The unsupported spectral argument has been withdrawn. The remaining questions on corners, cusps, flowers and sharp fixed-pair rates are outside the retained claim. No further work is pending on the two requested revisions.
