Verdict: sound

# Review of the claim W_2^TE, W_2^TM, W_2^c all of order delta^(4/3)

**Summary.** I read the main chain (NOTES.md sections 2-5, strip.md, lower.md, angles.md, chords.md, product.md) step by step, recomputed the inequalities it rests on, reran all finite certificates, and tried to break the key steps numerically. I found no wrong or unjustified step. The upper bound for TE uses the correct operator div(eps^-1 grad), written as the vector pencil pp^T - rho, and reduces to a scalar strip count whose proof I followed. The lower bound uses one real square-periodic dielectric for both polarizations. Its corrected weights satisfy the two-sided gap estimate for TM and TE at once, and its finite chord certificate reproduces exactly and passes an independent recheck. The issues found are cosmetic. This is a line-by-line reading done in about 20 minutes, not a formal verification; what was not checked is listed at the end.

## First wrong or unjustified step

None found.

The step I trust least is the same one the author names: the comparison for nonshared chords (inequality (13) of angles.md = (C1) of chords.md), in particular how the large-energy tail feeds the finite bins. It is the only step resting on a large computation, and its accepted margin is thin by design (factor at most 0.9999, largest value 0.999877503 in the recheck). My own test on exact discrete orbits, which does not use the author's code or vectors, gives Perron radii of at most 0.953 at the cutoffs tried, so the thin margin comes from the stopping rule of the search and not from a near-critical inequality.

## Issues found

| Severity | Issue |
|---|---|
| fatal | none |
| fixable | none |
| cosmetic | The row u=.1812 on [.4969,.50001] in the table of angles.md section 3 is certified by primary.py and allowed by `gap_ok`, but no entry of `cases` in chords.cpp uses it. Harmless. |
| cosmetic | reproduce.sh expects the material under `submission/` and does not run from the layout supplied here. I ran the programs directly. |
| cosmetic | Several constants are much larger than needed (for example 128 in (14), where the supremum found is 11.6). Harmless. |

## What I rechecked, by reading and recomputation

**Upper bound (NOTES.md sections 2, 4, 5).**
- Normalization eps/a = 1 + epsilon V with epsilon = delta/(2+delta); TE reversal T*T to TT* = rho^(-1/2) D D* rho^(-1/2); equation (3), including that the added zero of the reversed product is harmless because d_1 < 1.
- (6), (9), (10): the identity E = 2dA + A^2, K S* = P, and the three error costs (total at most 50t).
- (12): the TE discrepancy is F^(1/2)(R*VR - PV)J, and the perpendicular part costs at most 2 epsilon^2.
- (14): both cases (exit from the strip, both points inside), including nearly opposite points, where the orientation sgn(z) xi/|xi| is what makes the factor close to 1.
- (15): the Jacobian of (E,E') is 4|det(xi,eta)| with multiplicity 2, so the determinant weight cancels the singularity.
- (16), (13) and the conclusion g <= 2^8 t, w <= 2^170 delta^(4/3).

**Scalar strip count (strip.md, Lemma U).**
- (U2) from the translation H(p,z) = H(p,0) + z; the deduction of (U4) and (U5) from (U3), with constants.
- (U9)-(U11): group norms, the shift estimate, and the kernel 2^(-|i+j-log2 S|/2), which gives S^(3/2).
- (U12) by halving; (U13)-(U14) with amplitude, window and exit errors.
- (U16)-(U18): generator (U17), sign of the commutator i[cp,M], |c| >= phi/4, and the correction 2^18 h^2 <= phi h/64 at h = 2^-24 phi.
- (U19) and the dyadic sums giving T^(3/2). This estimate does not need epsilon T to be small, which is the point where a perturbative argument would fail.

**Lower bound (lower.md, angles.md, chords.md, product.md, NOTES.md section 3).**
- The energy relation d(p)+d(p') = 2 kappa + 2(a-i)(a-l) by direct expansion; claim (9) on nonshared pairs; self-adjointness of B on the lift; the cutoff patching; the embedding error (15); the passage from low momenta to all momenta.
- The majorant (11) by carrying out the minimization over q; the preservation of positive dimension; the two-sided dimension count of section 6.
- For the origin box, that -M(v) >= -M(v0) entrywise for both corrected lists, and that the shifted norms .45 and .375 in (12) are right.
- chords.cpp against chords.md: enumeration of pairs and branches, interior extremum at x = 1/2, rounding directions, the histogram bound, tail remainder, feedback, row test, coverage and absence of triple overlaps.
- (C3), (C4) and the resulting row bounds 1.12/1.20 and .46/.48 for y >= D.
- product.md: the triple count (6) with all exponents, the partition formula (12), factorization (13), gains (14)-(15) and the final power N^(-eta/4).
- TE elimination of the perpendicular block (cost O(1/N) after scaling), 1 <= eps <= 1+delta, and the arithmetic giving exp(-3e8) delta^(4/3).

## Computations

The author's certificates were run in `.tmp/cert`. My own tests are in `submission/checks/` and import nothing from the material; their combined log is `submission/checks/log.txt`. Run them from the workspace root, for example `python3 submission/checks/ang.py 301`. `chord_orbit.py` is a library for `orb2.py` and `cut.py`; run on its own it is slow, and I stopped it at a time cap after its first three cases (all below 1).

| Check | Result |
|---|---|
| primary.py, junction_certificate.py | pass, output identical to the record |
| chords.cpp (g++ -O3, PRINT_VECTOR), 2m51s | pass: 35 minus boxes, 45 plus boxes, 2 origin checks; log and all witness vectors identical to the record |
| recheck.py (author's separate Python implementation), 9m43s | pass, identical to the record; 536801 bins, peak 0.999877503 |
| chords.cpp built with -fsanitize=undefined -fno-sanitize-recover=all | pass, exit 0, no diagnostics, log identical to the record |
| Coefficients (1), (4) of angles.md and the TE identity, N=41,81,201 | agree to 1e-16; N max\|gt-g\| = 0.6 as claimed |
| Reference gaps, inertia, majorants (11) and the section 5 table, N=301, random directions | no failure in any table row |
| Corrected junctions, N=601, hopping b from 0 to 12 | lowest positive eigenvalue .2352 (TM, need .23) and .2267 (TE, need .22); negatives at most -.0410 |
| Uncorrected TE average, same test | gap collapses (.0614 / -.0025), which confirms that the correction is needed |
| Inequality (C1) on exact orbits at rational x, own code | all radii below 1; worst case, TM at the origin: .928, .945, .953 at cutoffs 300, 1000, 3000 |
| Tail mass at rows y near 2k(k+1), the worst energies | 0.600 for plus (claimed < 1.12), 0.016 for minus (claimed < .46), summed over t <= 4000 |
| (C3), Z = 2^16, truncated at 2^20 | 0.85 (claimed 2) and 0.16 (claimed 1/4) |
| Trial-space matrices of angles.md section 5: entries of W and positivity of diag(a) - W on the stated vectors | hold in exact integer arithmetic |
| Trace formula (10) of angles.md | relative error 1e-14 |
| (14) of NOTES.md, 1.2 million random pairs, with near-forward and near-opposite cases | supremum 11.6 for TE and TM (claimed 128) |
| (15) of NOTES.md by quadrature, l = .05 and .02, eight transfers | at most 0.46 of the claimed bound |
| Lifted operator with every nonshared chord up to index 7 and exact TE factors, N=101, 8 offsets, x near 0, .02, .25, .48 | TM and TE keep a gap at zero with the predicted inertia; uncorrected TE at x=0 has inertia off by 2 |
| Same lifted test with other random signs (seed 11 in place of 3 in lift.py), N=101 (12 offsets, x near .001, .1) and N=141 (7 offsets, x near 0, .4) | same result: gap and inertia hold for corrected TM and TE; uncorrected TE has inertia off by 2 near x=0 |
| Energy relation of lower.md 3.2, exact vertices, N=200001 | maximum error 4.6e-6 |
| Claim (9) of lower.md, N=401 and 1001 | maximum of \|cos(beta) i l\|/R is 2.7 (claimed 200) |
| Row count (4) of lower.md, N=41,101,201 | maximum ratio 5.1 (claimed 1000) |
| strip.md: constants (U7), arctan inequality, kernel sums, dyadic sum after (U19) | 6.6, 25, 9.5, 80 (claimed 32, 128, 128, 16384); ratio .25; sums 19.9 and 5.8 (claimed 32 and 8); 32.6 (claimed 512) |
| Polynomial identities (9) of product.md and the formula for H'' | verified symbolically and numerically |
| Triple count (6), N = 17, 33, 65, 97 | maximum over sampled z, divided by N^2: 3.1, 2.2, 1.3, 0.97 (consistent with a power saving, not a proof) |

These numerical tests are attempts at falsification at small sizes. They do not replace the proof, whose size thresholds (log N >= 1e8) are out of reach of computation.

## Cited sources and prior claims

- I opened Pankrashkin's *Spectral theory of differential operators* (2022 lecture notes). Theorem 1.37, Proposition 1.39, Corollary 1.41, Definition 1.59, Theorem 1.61, Proposition 2.7, Theorem 3.8, Theorem 3.11, Corollary 3.17 and Theorem 4.13(i) exist with those numbers and say what the material uses.
- Four web searches (arXiv, Zenodo and GitHub terms) found no earlier proof of this claim. The closest is Maiwald et al., [arXiv:1909.09521](https://arxiv.org/abs/1909.09521), which the problem statement cites for a heuristic (Delta n/n)^(4/3) width in 2D. This was a brief search and does not establish novelty.

## Not checked

- The optional theorems (W, R, V, V', H, S, J, I, M, F, Z, D' and the other appendices). The claim under review does not depend on them.
- Gaps.pdf against the Markdown sources.
- The author's floating-point diagnostics, which the proof does not use.
- Routine measurability and domain statements were read but not worked out in detail.
- Neither implementation of (C1) has been formally verified.
