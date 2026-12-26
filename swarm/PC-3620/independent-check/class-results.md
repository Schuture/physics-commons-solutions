Verdict: sound

## Summary

I found no wrong or unjustified step in the part of the material the claim rests on. (1) The bounded-sum square law, `w <= 256 (delta A)^2` scalar and `w <= 128 (delta A)^2` Maxwell (NOTES.md section 3, Theorem 1), is a short complete proof. I recomputed every constant by hand and tested its inequalities with my own code. (2) The Maxwell bound `w <= C(N) delta^4` for permittivities with at most N pairs of nonconstant Fourier modes (FLUX.md, Theorem 18) is also correct as far as I can determine. The spectral-flux inequality (H2), the gapped finite pencil and the reduction to (H7) were checked line by line. The delicate step, bounded correction terms although the generators blow up like 1/|q|, was reimplemented independently and stress-tested. (3) The scalar upper bounds for separable media (NOTES.md section 5, Theorem 3) and planar-plus-line media (EVOLUTION.md, Theorem 22) were recomputed line by line. The matching lower bound `c delta^2/log(2/delta)` (LADDER.md, Theorem 6) was recomputed by hand, by a second reader, and numerically. (4) The two-material reductions (LAMELLA.md Theorem 54 scalar, CUBIC.md Theorem 55 Maxwell) are correct. "Square law" must be read as "exponent 2, with one logarithm between the bounds", and the Maxwell `delta^4` is an upper bound only. The unrestricted square laws remain open, as the author says.

## First wrong or unjustified step

None found.

The step I trust least is FLUX.md H.5-H.6: the uniform bound on X_1, X_2, X_3 in (H7). The argument is right on my reading and in every test. I also recomputed the powers of K in H.6: X_3 needs at most K^1000301, far below G = K^(10^8) (`gaps_closed.py`). The individual derivative bounds there were checked for their order in K only.

## The claim as I would state it

For 0 < delta <= 1/2, w the relative gap width in lambda:
- scalar 3D, V = planar periodic + perpendicular periodic profile: w <= 2e5 delta^2. Orthogonally separable V: w <= 15 pi delta^2. The supremum over separable V is at least 1e-7 delta^2/log(2/delta), so the exponent is 2 on both classes, up to one logarithm;
- any lattice in 3D, A = sum of |Fourier coefficients| of V off the mean: w <= 256 (delta A)^2 scalar, 128 (delta A)^2 Maxwell;
- Maxwell, at most N pairs of nonconstant Fourier modes of eps: w <= C(N) delta^4, C(N) finite and independent of lattice and frequencies;
- restricting to the two endpoint materials does not change W_2, W_3 or W_M.

## Issues found

No fatal and no fixable (proof-repair) issue.

| # | Severity | Place | Issue |
|---|---|---|---|
| 1 | cosmetic (scope) | NOTES section 1, claim wording | "Square laws" holds up to one logarithm: upper C delta^2, lower c delta^2/log(2/delta). The author says so. |
| 2 | cosmetic (scope) | FLUX Theorem 18 | Upper bound only; no matching lower bound on this class. With G = K^(10^8), K = 1e20 (2N+1)^100, the bound is weaker than the trivial w <= 2 delta unless delta < G^(-3). It is a statement about the exponent, with no content at any physical contrast. |
| 3 | cosmetic (scope) | claim wording | The log-free planar+line law is scalar only. The Maxwell version (SLABS Theorem 23) has two logarithms and was not checked here. |
| 4 | cosmetic (scope) | CUBIC Theorem 55, LAMELLA Theorem 54 | Equality of suprema at fixed delta. No bound on the fineness of the microstructure in terms of delta; the author states this. For measurable eps the Maxwell two-material set is only measurable. |
| 5 | cosmetic | WIENER (W43) | LaTeX typo `qquad`. This file is not needed for the claim. |
| 6 | cosmetic | scripts/seed_averaging.py | Reads seed `.npz` files that are not in the package. Without them it runs no case and still prints PASS. No proof uses it. |

## What I rechecked and how

Scripts and logs are in `checks/`.

**Theorem 1 (NOTES section 2-3), by hand, all steps.** Test inequality (4) and electric lift (5); density 1/(4r) of d_q; E R, E P <= 1/(r B0); integral = 8s, so E Z <= 2/(rb); total (2 sqrt(e)+2)/(r B0) = 0.9365 < 1 for B0 = 8, r >= 1/sqrt2 and for B0 = sqrt(32), r >= 1; paired real part, |Re F| <= 1/2; Hausdorff-Young constant 1; residual <= t^2 = 64 x^2, hence 256 x^2; Maxwell 23.4 x <= 24 x, then 2*56*(32/31) x^2 = 115.6 x^2 <= 128 x^2. `ineq.py` tests this with my own code (generic, tiny and coalescing, and equal-length frequencies): mean of R+P+Z at most 0.72 (bound 0.937), residual at most 0.40 of the bound. The average also splits into one term per frequency, so `scan6.py` scans it on a grid over |q|, the weight a_q/A, x and r: largest value 0.827 scalar and 0.832 Maxwell, against the proved 0.937.

**Theorem 18 (FLUX), by hand H.1-H.5, powers of K in H.6.**
- (H2): kernel identity, rank 2n, norm 16, (H3), Schur multiplier 4/a^2, dyadic sum to 512 n/t. Random gapped quadratic pencils: ratios about 1e-6 to 3e-5 (`ineq.py`). Hill climbing to violate it (n = 2 and 4) reached 0.74 against the allowed 512 (`optimise.py`). A two-level crossing has t * flux constant as t -> 0, so the factor 1/t is needed and has the right order.
- Truncated pencil has no spectrum in (-t,t): the four-shell estimate gives w/2 <= w/8 + 16 delta^5, a contradiction.
- (H7) implies the theorem: endpoint occupations, volume 1e-3 a^3 >= 1e-4 a^3, error 4 K G delta.
- Ordering by |q|/4^(j-1): brackets land at most at half the current value, and |r| <= 16|q| forward, 48|q| backward. So one factor of each bracket is scalar up to O(|q|), and 1/|q| is absorbed.
- `mxobs.py`: independent implementation of H.4-H.5. The identities [A,X_j] = [V,X_{j-1}], j = 1,2,3, hold to rounding. `flux_end.py` assembles full matrices: ||[H,X]||/delta^4 = 0.3154 for delta = 0.2, 0.1, 0.05, 0.025.
- Attempts to break uniformity: two or three pairs with nearly equal, nearly harmonic, hierarchically small, and nearly closed-triangle frequencies (`mxobs.py`, `n3.py`), then random configurations whose small scales are shrunk (`shrink.py`, `shrink2.py`). |X_3| levels off (worst case 1.85e4, at a small resonance margin) while the generators grow like 1/s up to 1e8.
- `shrink_dx.py`: the x-derivatives needed in (H7) also level off in the same way (N = 2 and 3). A small rise at the smallest scale is finite-difference rounding: it disappears with a ten times larger step (`shrink_dx_h.log`).
- Two caveats on these tests. In extended precision one entry read |X_3| = 846; in 60-digit arithmetic (`mxmp_run.py`) it is 10.5, so it was rounding. My first version of `shrink.py` had a variable-capture bug that gave meaningless numbers; the logs are from the corrected version.

**Theorem 3 (NOTES section 5), by hand.** Riccati and Herglotz moment identity, (12), distance estimate, (10), weighted energy split, constant 15 pi.

**Theorem 22 (EVOLUTION), by hand, all steps.** Minor as a vacuum amplitude, (U3), Jensen (U4), (U2), time average (U5), (U7) (0.5236 - 600 delta >= 0.4), (U6) with 2136 <= 3000, excluded length 0.3 < 0.5. (U2) tested on random matrices: ratios 0.09 to 0.80. Hill climbing (n = 2 and 3) pushes the ratio up to 1.0000 and not beyond, to four decimals; the limit is approached for weak H_0, so the constant 2 pi T is sharp (`optimise.py`). (U6) and the moment estimate (10) of NOTES section 5.1 were also tested on computed 1D band edges, with potentials optimised to violate them (`bands1d.py`): at most 0.10 against the allowed 3000 for (U6), and 0.13 against the allowed 1 for (10). This covers d = 1 only, at contrasts 0.05 to 0.4; (U6) is stated for delta <= 1e-4.

**Theorem 6 (LADDER), by hand, plus own numerics.** (L2), (L4), (L7)-(L9) with row sum 0.918, the matrix and weighted-norm bounds behind (L17), grid union bound, (L18), spectral inclusion, scalar pencil. (L10)-(L14), (L16) and the variation bounds behind (L15) (ratios 14.43 < 15, 12.64 < 13, 1/29.79 > 1/30) were re-derived in a second pass. Direct tests in `gaps_closed.py`: (L16) to 1e-13 for M = 6, 24, 80; (L11) to 8 digits for M = 3.
- `ladder_ind.py`: derivative formula (L14) against finite differences, relative error 4e-10 to 7e-8 for M = 4 to 256; norm of the right inverse 8.3 falling to 6.8, so bounded in M (claimed bound 3.1e10); (L15) holds.
- `flow.py`: potentials built by integrating the flow at M = 16 and 48. max|Q| = 1.33 and 1.09 times sqrt(log M/M) (bound 22). Solutions grow exponentially at every gap centre tested and stay bounded at band centres.
- BANDLIMIT.md (same lower bound with trigonometric polynomials), by hand: identity (F60), interpolation bound (F61), Lipschitz constant 43.9 <= 100, strip, Fourier tail, final width. The constants were checked over the whole range of delta (`band.py`).
- A second reader (a separate AI agent, own code, scripts in `checks/second_reader_ladder/`) read L.1-L.7 in full and found no error. It got the same norm for the right inverse (8.3 to 6.8 for M = 4 to 300). It closed the flow for M = 4 and 7 and matched the prescribed band edges to 1e-7 g. In a weighted 2D example (M = 80, delta = 0.486) it found a gap of relative width at least 1.8e-3. It did not simulate the proof's regime M >= 5e5, which rests on the analytic argument.

**Two-material reductions, by hand.** Theorem 55: elimination of longitudinal fields (C55), stability (C57), cubic cell with effective tensor alpha(s) I and alpha running continuously from 1 to 1+delta, evaluation on the graph (C58), word limit for (C56), gap ends. The usual danger, an anisotropic effective tensor from layering, is avoided by the cubic cell. Theorem 54: (L54) and section 4. The exact layer construction (L57)-(L60) in section 3 was re-derived too, and reproduces the low coefficients to 1e-16 (`gaps_closed.py`). The reduction alone does not need it, by a separate argument (two-valued profiles are weak-* dense and the fibre operators (1-Laplacian)^(-1/2) rho (1-Laplacian)^(-1/2) are compact). A second reader (a separate AI agent, scripts in `checks/second_reader_binary/`) read LAMELLA, CUBIC and LATTICE in full: no error found. In its 3D Maxwell test with cube microstructure at one Bloch momentum, the low eigenvalues approach the homogenized ones, with error 1.4e-2 falling to 4.2e-5 as the refinement goes from 4 to 64. In its 2D analogue of (C56) the error falls from 1.2e-2 (n = 4) to 3.5e-4 (n = 16). At n = 32 it rises to 1.75e-3 on the same grid and 8.3e-4 on a grid twice as fine, which the reader attributes to grid error. A one-direction laminate with the right volume fraction stays at 4e-2.

**Author's scripts.** `rerun.sh` replays the 18 scripts belonging to these proofs (wave_test, wiener_test, order_test, transfer_test, cayley_flux, flux_patch, polarization_series, evolution, evolution_energy, energy_average, six ladder scripts, lamella, cubic_binary). All exit 0 with output identical to the transcripts (`checks/rerun.log`). I also replayed the other 85 (`checks/rest.log`): 83 match their transcripts on the first pass; `mixed_pilot` hit my 100 s limit and matches when given more time; `seed_averaging` differs because its input files are missing (issue 6). They are consistency tests; no proof depends on them.

**Cited theorems.** Teschl, *Mathematical Methods in Quantum Mechanics*, 2nd ed., author's PDF opened: Theorems 3.6, 3.7, 3.20, 4.10, 4.17, 6.4, 7.5, 7.17 carry the stated numbers and say what is used.

**Prior literature (freeze 2026-12-24).** Six web searches (arXiv, GitHub and Zenodo terms) found no earlier statement of these results. Closest: Maiwald et al., arXiv:1909.09521 (heuristic widths); Itin, arXiv:2611.32789; Rechtsman and Torquato, Phys. Rev. B 80, 155126 (2009), bounds for two-component crystals that are sharp at low contrast; I read only its abstract. This search was shallow and does not establish novelty.

## What I did not check

- Results outside the claim: MAXWELL, MIXED (Theorem 19), SLABS (23), GROWING, TILTED, OUTPUT, SPHERES, PERMUTATIONS, BINARY, ESCAPE, PRODUCT, REVERSAL, TRAP, WIENER (30), SKEW, and the unrestricted delta^(5/3) bound. `result.json` of the attempt also asserts several of these.
- The numerical prefactors of the single derivative bounds in FLUX H.6 (only their order in K).
- The content of the author's scripts: I replayed them but did not review their code.
- No complete 3D gap was computed numerically at weak contrast.
