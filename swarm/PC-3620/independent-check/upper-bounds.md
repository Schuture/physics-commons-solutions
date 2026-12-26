Verdict: sound

**Summary.** The claim is that W_3, W_M <= C delta^{5/3} and W_2 <= C delta^{4/3}, uniformly over lattices and media. The proof is `files/material/uniform.md` §§1–11, plus the reduction (1), the Fourier conventions and the measurability remark in `files/material/NOTES.md` §§1–3. I read it line by line, 3D/Maxwell case first, and rederived each inequality that the exponent depends on. I found no wrong step and no unjustified step that needs a new idea. The proof is analytic: no script or certificate is used as an ingredient. A separate, much shorter proof in the material's NOTES.md §§1–5 gives delta^{3/2} in 3D and also holds up, so the improvement over 4/3 does not depend on the long argument. The obstruction (`obstruction.md`) is also correct, but only for the statement it makes: the *full* weighted singular count at weight scale t = delta^q. This was a 30-minute review by an AI agent, using hand derivations and small numerical tests. It is not a formal verification or a referee report.

**First wrong or unjustified step:** none found.

**Step I trust least:** `uniform.md` §7.1, (R20)–(R21) (averaging over the second translation), together with its use in (R15)–(R18) and (S15). It is the least standard part. I found it correct.

## Why the argument works (as I reconstructed it)

e is the normalized contrast, n = d-1, r = e^{2/3}, zeta = e^{(n+3)/3}, t = 2^400 zeta.

1. **Reduction.** H = A - 1 - eV and g = dist(0, spec H) satisfy (1-e)w/2 <= g <= e. It is enough to find spectrum of H within O(t) of 0. Compressing to the annulus costs 512 e^2 (S3).
2. **Exact density.** On a cylinder, the one-sheet operator L_i = sigma z - d(p) - e M_i^* V M_i is a z-shift family, so its integrated count in any interval is exactly 2tk|I_i| (P5).
3. **Counting.** (P17) says that adding a perturbation loses at most the number of singular values above 1/8 of the weighted perturbation. The cross-sector terms therefore need an integrated rank below about t.
4. **Cross terms (R2).** Averaging over a time T turns a weighted window block into Y(T). With Y = Y_2 + Y_1 the costs are e^2/(lambda T^2) ||Y_2||_2^2 and (e/T)||Y_1||_1 (R4).
5. **Error in trace norm.** ||U - exp(ieB)||_1 <= C e^2 S^{3/2}, from the commutator bound (R5)–(R7). At S = e^{-4/3} this is order one, which fixes the exponents.
6. **Main part.** On clipped whole-space extensions the velocities stay separated, so spectral averaging gives E||Y_2||_2^2 <= C T phi^{n-2} (opposite signs) or C T (equal signs).
7. **Transfer to the physical sectors** costs only e^2 times powers of log(1/e) (S18), (R25), (R26), (S21).

## What I rederived by hand

| Step | What I checked | Result |
|---|---|---|
| (1), (S3) | both inequalities, Maxwell e = delta/(2+delta), Feshbach correction | correct |
| (P4)–(P7) | trace ideal inequalities, z-shift trace formula, window bounds, kernel generator | correct |
| (P17) | full argument; total 0.604 < 1 | correct |
| (R3), (R4) | telescoping cutoffs, window inverse, both costs | correct |
| (S8), (R5), (R6) | slope >= \|u\|, complex shift, Taylor products, edge terms, dyadic row sums | correct |
| (R7), (R8) | recursions; ratios 2^{-1/2}, 2^{-1/4} | correct |
| (R9)–(R14) | slope under the theta-average with w, eta fixed; two-derivative Fourier expansion; case R >= h | correct |
| (R15)–(R18) | window restriction applied to the whole difference; telescoping; choice of N | correct |
| (R19)–(R21) | frozen affine part, Re D' >= phi/8, contour integral (constant 536 <= 2^11), moving source | correct |
| (R20), equal signs | both masks; e^2 T <= phi^2; edge probability of order phi | correct |
| (R22)–(R24) | level sums; exponents 5/3 (n=2) and 4/3 (n=1) recomputed with exact fractions | correct |
| (S17)–(S19), (R25), (R26) | intertwining identities, smooth and edge errors, rank costs | correct |
| §11 | one-sector count, weight change T_i, 2^{54}·2^{338} = 2^{392} against t/8 = 2^{397} zeta | correct |
| 3/2 proof | identity (7), (9)–(12), constants 670.3 < 671, 30.8 < 31, 123.7 <= 125 | correct |

Points I tried to break and could not:
- **Large phases.** eT is about e^{-1/3}, so the evolution is far from free. Only commutators are treated as small, never eB itself.
- **Per-period against full trace.** The first norm is only used per period. (R16) then passes to the full transverse norm in the second norm only, which is legitimate.
- **Order of randomness.** Entries never depend on the random partition, and candidate pairs are fixed before eta, so the crossing probabilities may be multiplied in.
- **Arbitrary lattices.** Dense projections and many labels with the same transverse part are harmless, because all square sums are over the full label set.
- **Dominant sup-norm examples.** Single gratings, gratings plus slow wells, and the many-direction example of `obstruction.md` give counts of at most about e^{5/3}, consistent with (R26).

## Obstruction

It does refute what §1 states. For 5/3 < q <= 2, t = delta^q and the two-cap weighted cross term, the integrated number of singular values above 2 is not O(delta^q). I rechecked the packet algebra (O3)–(O4), the recursion (O8)–(O10), the curvature estimate (O14), the interference sum (O15), and the count N^{-5/2-76mu} against e of order N^{-3/2-36mu} (critical q tends to 5/3). Since (P17) would need that count to be below about t, the direct route stops at 5/3.

It does **not** rule out finer versions, such as counts restricted to an axial window of size O(t) or to the trial subspace, and it gives no gap. The material says this itself in §6.

## Issues found

No fatal and no fixable issues. All of these are cosmetic:

1. §4 assumes ||B|| <= 1, while §4.1 uses the potential on |p| <= .90, where 1/(2d) reaches 1.147. This is harmless: the recursion uses only the compression to |p| <= .82, where 1/(2d) <= .874, and the larger disk enters only through (S8), which allows norm 2.
2. The headline W_2 <= 2^78 delta^{4/3} comes from `planar_sharp.md`, not from `uniform.md`, which gives 2^410. I checked only the latter. The exponent is the same.
3. Several steps are very compressed: (R13) with its Fejér limit, the masked version of (R21), and the list of terms in (S18). I could fill them in without extra hypotheses, but a journal version should expand them.
4. The proof works for e < 2^{-600} (3D) or e < 2^{-1200} (2D); above that the claim is the trivial bound w <= 4e with a huge constant. The numerical scripts cannot reach that range. They are sanity checks, not certificates.
5. "Rules out the route" should always be read with the scope given above.

## What I ran

**Their scripts.** I copied the material to `.tmp/copy/submission` and ran all 52 scripts with one BLAS thread each, two at a time. All exited 0 and all 52 outputs are byte-identical to the recorded files (`output/rerun_status.txt`). `check_unified.py` ends in PASS.

**My own tests** (`scripts/`, outputs in `output/`; written independently of theirs):

| Script | Tests | Outcome |
|---|---|---|
| `consts.py`, `consts2.py` | exponents as exact fractions, constants, frame identities | all as claimed |
| `t_p17.py` | (P17) on 20000 random matrices, 8452 nontrivial; weight change T_i | 0 violations; max norm 1.97 (claimed <= 1024) |
| `commtest.py`, `t_edgecomm.py` | (R5), (R7) for S = 4..64, random sharp edges | ratios to S^{3/2} rise with S and reach about .25 and .19 at S = 32–64 |
| `t_comm2d.py` | (R5), (R7) with two transverse variables (the 3D case), S = 4..64, random edge | commutator ratio .08, .18, .30, .38, .39: levels off |
| `t_worst.py` | hill climbing for the worst structured potential in (R5), one transverse variable | worst ratio .52, .54, .56 at S = 8, 32, 128 |
| `t_r5c.py` | third bound of (R5), S^{5/4}, and the crossing bound E\|\|F^o\|\|_2^2 <= C S, S = 4..1024, random edge | ratios at most .32 and .81; no power growth |
| `t_count.py` | (R26) directly in 2D: opposite sectors, t = e^{4/3}, e = .1 .. 1e-4, singular values above 1/2 | count/e^{4/3} levels off at .52 to .59 |
| `t_break.py` | attempt to break (R26) in 2D: hill climbing over slow and fast gratings (sup norm <= 1) to maximise the count, t = e^{4/3} | worst count/e^{4/3} .77, .64, .64 at e = 1e-2, 1e-3, 1e-4: no growth. Only 177 to 2005 evaluations over 16 gratings (7 slow, 9 fast) per run, so a weak search |
| `t_maxwell.py` | (R5), (R7) with the Maxwell polarization frames, two transverse variables, S = 4..32, random edge | commutator ratio per polarization .07, .18, .29, .37, the same as the scalar case at these S |
| `t_equal2.py` | (R20) for equal signs on the clipped extensions, signal crossing a random edge, phi = 2 S^{-1/4} | mean of norm^2/S: .18 +- .01, .21 +- .02, .25 +- .03, .23 +- .04 at S = 64, 256, 1024, 4096: levels off |
| `t_window.py` | (P6) and (R4): window bounds integrated over the axial shift, 1221 random finite models | (P6) second norm reaches 1.003 of the bound (grid error: the exact value is a sum of window overlaps, each at most 2 min(a,b)), first norm .96; (R4) at most .04 and .15 |
| `spectral_avg.py` | fixed-vector average behind (R21) | max 6.6 (claimed <= 2048) |
| `t_ext.py` | (R15), true against clipped evolution, S = 4..256 | ratio .46 to .98, no growth |
| `t_y.py` | size of Y(T) in (R20)/(R22), T up to 1024 | second-norm ratio <= .32; excess trace part <= .04 |
| `t_edge.py` | edge part of (S18), e = 3e-2 .. 1e-5 | cost/e^2 stays between 0 and 1.3 |
| `t_chart.py` | full chart change (S18), e = .08 .. .01 | cost/e^2 levels off at about 3.5 to 5.3 |
| `t_flat.py` | packets (O4)–(O5) | energy flat in beta to 1e-8; reflection overlap >= .99 |

Limits of these tests:
- They use mostly random potentials in small models, with one transverse variable except in `t_comm2d.py`, `t_maxwell.py` and `t_flat.py`, at contrasts far above the range of the theorem. They could have exposed a wrong power, but they prove nothing.
- In `t_chart.py` the raw count divided by e^2 rises from about 9 to about 30 before levelling, because the smooth error e/sqrt(t) is not yet small there. I wrote `t_edge.py` to isolate the edge terms for that reason.
- One entry of `t_ext1.txt` is `nan`. That is my test's fault: it uses h = phi/8 instead of 2^{-24} phi, so a clipped point left the unit disk at phi = 1.2. The other seed gives .97 there.
- `t_equal2.py` replaces a first version, `t_equal.py`, that had only 10 samples per point. The quantity is heavy-tailed near resonance, and there a single sample of 7.7 gave a misleading mean of .87. The error bars above pool 374 to 852 samples and are standard errors.
- I have no direct count test in 3D. The critical scale there needs of order e^{-4/3} transverse labels, too many for a small matrix.
- `t_y.py` checks only sizes compatible with (R22), not the specific splitting used in the proof.

## Sources

- **Cited theorem source.** I opened K. Pankrashkin's Oldenburg 2022 lecture notes. Theorem 1.37, Proposition 1.39, Definition 1.59, Theorem 1.61, Theorems 3.8 and 3.11, Propositions 3.16 and 3.21 and Theorem 4.13(i) exist under those numbers and say what is claimed. They supply only standard operator facts.
- **Prior claims.** Three web searches (one limited to arXiv, GitHub and Zenodo) found no earlier delta^{5/3} or other uniform upper bound of this type. The nearest items, seen as search results only, were arXiv:1909.09521 (heuristic widths), arXiv:2611.32789, arXiv:2611.20188 and arXiv:0910.2742. This was a quick search and does not establish novelty.

## What I did not check

- Every other result listed in the material's `result.json`: the lower bounds, period and band-index bounds, separable and grating results, localization, sum rules, and the constants 64, 23, 26, 10 and 2^78.
- The value of every power-of-two constant in `uniform.md`. I checked that they are finite and that the final comparison closes.
- The seed attempts, which the proof does not use.
- Nothing was formalized in a proof assistant.
