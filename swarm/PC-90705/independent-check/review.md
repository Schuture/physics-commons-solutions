Verdict: sound

# Review of the claimed uniform entropy law for the spin-1/2 Heisenberg chain

Claim reviewed: S_N(n) = (1/3) log[(N/π) sin(πn/N)] + s\* + O(1/log(2+n)), uniformly over even N ≥ 2n.
File names below are relative to `files/material/`; equation labels are the material's own.

## 1. Summary

I found no wrong or unjustified step in the chain that proves the claim, so my verdict is "sound". My confidence is about 85%, not certainty: this is a 30-minute review of a very long argument, and no human referee has checked it. The claim is the first line of (Q2) in `SCALES.md`. It follows from the one-step estimate (Q1), S_{N+2}(n) − S_N(n) = (2/(3N))(1 − θ cot θ) + O((n/N)^ν / (N log²(2+n))) with θ = πn/N. The factor (n/N)^ν makes the sum over all larger rings converge, which is where uniformity in N comes from. The coefficient 1/3 is obtained in two different ways that agree: from the two-interval information of two chiral fermions (`NOTES.md` §§7–9), and from the sum rule a\* = −v²/3 with v = π/2 (`SUM_RULE.md`), which uses the Casimir energy. The first two of the three routes to the low-energy spectrum rest on unrefereed preprints, but the third (`WAVES.md` with `CURRENTS.md` F.1–F.11 and `BETHE.md`) uses only the published theorem of Duminil-Copin, Sidoravicius and Tassion. I read that route in full, and its key sections twice, and found no error, so the claim does not depend on the preprints.

## 2. First wrong or unjustified step

None found.

The step I would send a specialist to first is (I1) in `FIELDS.md`, for X = t − t_∞ − v²(h − e_∞): the operator-norm bound C l^-2 (log l)^-2 on the energy window v/l. The result needs that exact power of the logarithm. With only (log l)^-1, the bound on the midpoint increment error would be 1/(n log n), whose sum diverges like log log n, and the argument would give neither s\* nor the 1/log rate. The proof of (I1) is by contradiction. It needs the complete list of low-energy scalar fields of dimension at most 2 ({1, T₊, T₋, M}, §I.4) and the two diagonal tests (H3) at k = 0 and k = 1. I went through it twice and one sub-review covered it separately; none of us found an error.

## 3. The logic of the final step, re-derived

1. d/dN of (1/3) log[(N/π) sin(πn/N)] is (1/(3N))(1 − θ cot θ), so a step of 2 in N gives the main term of (Q1).
2. Midpoint, N = 2m. Purity gives S_N(m+1) = S_N(m−1), and concavity gives S_N(m−1) ≤ S_N(m).
   - Upper bound: (Q1) at width m+1 gives S_{N+2}(m+1) ≤ S_N(m) + 2/(3N) + error.
   - Lower bound: (Q1) at width m, with S_{N+2}(m) ≤ S_{N+2}(m+1), gives the same quantity from below.
   - So the midpoint increment is 1/(3m) + O(1/(m log² m)). The errors are summable, their tail is O(1/log m), and s\* exists.
3. For N > 2n, sum (Q1) from 2n to N. The error is at most C log^-2(2+n) · Σ (n/M)^ν / M = O(log^-2(2+n)), uniformly in N.
4. For the finitely many small n not covered by "n → ∞", the claim is trivial: S_N(n) ≤ n log 2, and (N/π) sin(πn/N) lies between 2n/π and n.

The stronger o(1/log) rate (`MODULAR.md`, Appendix R) is not needed for the claim.

## 4. Issues found

No fatal issue.

**Fixable (disclosure or precision; none breaks the proof)**

1. *Unrefereed inputs in routes 1 and 2.*
   - Route 1 uses Theorem 7(a),(b) of Pei's preprint of 2026-12-24. Its §1.5 lists further dependencies: two earlier preprints by the same author, [DKLM], arXiv:2610.07454 and one theorem from an OpenAI manuscript. It also says that no human referee has checked any of them.
   - Route 2 uses [DKLM], arXiv:2603.06268v1. Its Theorem 4.1 (rotation invariance) is called a key external input and is cited to a manuscript in preparation. The material does not mention this.
   - The material does say that these are preprints. Read alone, routes 1 and 2 are conditional; route 3 is what makes the claim unconditional.
2. *Precision needed in `WIDTH.md` P.3.* It needs the logarithm of the largest row eigenvalue, log λ_N, to within O(1/(N log N)), because the error is multiplied by a height M of order N log N. (E1) of `BETHE.md` gives this. The o(1/N) from Pei's theorem would not be enough. The text does cite (E1), but the reading guide could say that Appendix E is needed on every route.
3. *One input is dated after the freeze.* [T] was committed on 2026-12-25 at 04:47 UTC, after the 2026-12-24 freeze used here. The parts used are proved again in Appendix A, so nothing depends on it.

**Cosmetic**

4. `RESPONSES.md` J.5 states the "sufficiently large" condition only in a parenthesis.
5. `DILATION.md` K.1 says that 5 "just covers" a case where 3 already suffices.
6. Some constants (for example γ₀) are redefined in passing, and (K7), (K9) and (K11) are reused under changed hypotheses that are explained only in prose.
7. In `output/local_fields.txt` the rescaled norm of X grows for N = 6–12, which looks like a counterexample to (I1). It is a small-ring effect: the norm times N² log² N falls from 243 to 64 between N = 10 and N = 18.
8. `run_tests.sh` omits `tests/sources.py`, a network check, although its output is shipped.

## 5. What I rechecked, and how

I read these files in full: `NOTES.md` (all sections and Appendices A–D and G), `BETHE.md`, `STRESS.md`, `FIELDS.md`, `RESPONSES.md`, `DILATION.md`, `SUM_RULE.md`, `WIDTH.md`, `SCALES.md`, `MODULAR.md`, `WAVES.md`, `CURRENTS.md`, `DUALITY.md` and `SEAM.md`. I read `SEAM.md` once, quickly; it is an alternative route and the claim does not need it.

I also ran four parallel sub-reviews with separate AI agents: sources; H and I; G, J and K; P, Q and R. None found a wrong or unjustified step. They are not human referees and share my blind spots.

**Re-derived by hand**
- Main text: (2)/(A4), (4), (7), (10)–(13), (15)–(18), (20)–(23) with the exponent 1/18, (27), (34)–(37), (39), (43)–(52) with the telescoping sum, §§10.4–10.6, (64)–(68), and both boundary lines of (G2).
- Appendices: all of (E7)–(E17), giving N(E_k − N e_∞)/v = πk²(1 − 1/(2 log N)) − π/6 up to smaller terms, with the 13/15 contraction that fixes the Casimir constant of the row; the record argument and field classification for (I1), the comparison αvπ/6 against αvπ/24 that forces α = 0, (J1), (J3), (J13), (K2), (K3), (K7), (K9), (K11), a\* = −π²/12, (P5), (P11), (P12), and the sums in Q.
- Second readings of the parts the final estimate depends on most: `NOTES.md` §§2–4, §§7.2–9 (the first derivation of 1/3), §§10.2–10.4 and §10.8, `STRESS.md` H.4–H.5, `FIELDS.md` I.4–I.6, `DILATION.md` K.3–K.5, `WIDTH.md` P.2–P.6 and `SCALES.md` Q.2–Q.4. In particular, (P10)–(P12) with a\* = −π²/12 give exactly (2/(3N))(1 − θ cot θ), and the sums over scales behind (Q6) and (Q9) converge as stated, which gives the rate O(1/log(2+n)) in place of the weaker (log log n)²/log n from Appendix P alone.
- Route 3, second reading (no sub-review covered it): in `WAVES.md`, the double commutator (N2), the kernel (N7), the symmetry-and-monotonicity argument for the limit H\*, (N9), (N10), the step from (N14) to R_B Ω = 0, the commutators and (N19), the winding relations (N22)–(N23), and the argument that forces κ = 1 (level one). In `CURRENTS.md`, the sheet-exchange bound behind (F1) and (F3), the heat trace (F5) and its modular identity (F6), the two-rotation factorization in F.4, the comparison of nearby circumferences in F.6, the oscillator argument in F.8, (F18), the exclusion of extra oscillator towers by the heat trace, and the intermediate-circumference argument of F.11.

**The material's own tests.** `bash run_tests.sh`, run on a copy in `.tmp`, took 1 min 38 s. All 50 listed scripts passed, and all 50 regenerated outputs are identical to the shipped files.

**My own computations** (scripts and two logs in `submission/checks/`)

| Check | Result |
|---|---|
| Exact diagonalization, N = 4–24 (`main/ed.py`, `main/big.py`) | Energies match `files/problem.md` (N = 16: E/N = −0.446394) |
| Entropy minus the claimed main term, half ring, N = 8 to 24 | .739595, .738151, .737498, .737183, .737030, .736961, .736938, .736941, .736959 |
| Same difference, N = 24, n = 1, 2, 3, 4, 6, 8, 11 | .694100, .723685, .731646, .734227, .735947, .736590, .736939 |
| **Uniformity in N, tested directly** for all even N ≤ 22 and all n ≤ N/2 (`main/uniform.py`) | The remainder lies between .694 and .757 over all pairs. Its spread over the available N at fixed n falls from .034 (n = 1) to .0052 (n = 4) and .0014 (n = 6); for n ≥ 9 only one to three ring sizes are available. The error in (Q1) times N² is at most 2.00. At fixed n it decreases as N grows; along the half ring it rises slowly, from 1.56 (N = 4) to 2.00 (N = 20), well within the N/log² N growth that (Q1) allows |
| Bethe roots, N = 16–3072 (`main/bethe_check.py`) | Casimir coefficient .529071 → .523804 (π/6 = .523599); (H3) times N² log² N stays bounded, −.546 → −.017 for k = 0 and −3.52 → −4.37 for k = 1 |
| Transfer matrix (`main/tests.py`) | Perron vector equals the ground state for N = 4–10; the largest ratio of the two sides of (18) over random tests is 0.9877 (must be ≤ 1) |
| Response chain (`main/chain.py`) | (H2) holds to 1e-16; (G1) holds; the (P10) error times N² is bounded, near −2.4 |
| Information bounds (`main/mi_bound.py`) | (19) agrees to 8 digits on 3 random pairs; the difference between circumferences times (m/n)² is ≤ 0.51 |
| Free fermions against the chiral formula | .88293/.88290, .88270/.88269, 1.63494/1.63486 |
| (H3) to N = 4096 (`HI/`) | N² log² N times the test value is −.016 for k = 0 and −4.40 for k = 1, still drifting toward the predicted −π⁴/16 = −6.09 |
| (G2) minimized over arbitrary states, 9 shapes (`GJK/`) | Smallest margin +0.0028, no violation |
| (P3), N = 8–18 (`PQR/`) | Trace error times N² is about 1.8–2.3, no growth |

To rerun a script, `cd` into its folder first, for example `cd submission/checks/main && python3 ed.py`.

These checks agree with the claim and turned up no counterexample. They cannot confirm the 1/log rate: with N ≤ 24 for entropies and N ≤ 4096 for energies, a logarithm barely changes.

**Cited theorems, opened at the source**
- Pei [P], Theorem 7(a),(b): covers a = b = 1, c = 2 with both sides even, and has the normalization the material uses.
- [DKLM], Theorems 2.2 and 2.8.
- [DST], arXiv:1505.04159, Theorems 3 and 4 and Proposition 2: they include q = 4, the case needed.
- Frenkel, arXiv:2208.12194v4, Theorem 6: the integral formula (19).
- Longo–Xu, arXiv:1712.07283v1, Definition 3.17 and Theorem 3.18 at r = 1: this is (42).
- Bischoff–Tanimoto, arXiv:1111.1671v3, Proposition 3.8.

All of them say what the material uses.

**Prior literature.** Searches of arXiv, GitHub, the Physics Commons page and the web found no proof of this law dated before 2026-12-24. The nearest item is https://github.com/OpenRSI-Foundation/physics-commons/issues/8928 (2026-12-26), which has only a logarithmic lower bound without the sharp constant. Zenodo returned error 403, so I could not search it.

## 6. What I did not check

- The proofs inside [P], [DKLM] and [DST], and the works they depend on.
- Appendices L, S, T and V–AB. The proof of the claim does not use them. Appendix L is mentioned in the headers of `SUM_RULE.md` and `DILATION.md`, so I checked this in the text: M identifies the constant a\* without L, and P replaces the translation argument of L.
- The cited sources [B], [FPS] and [K] against their use in the material.
- Numerically: the bounds (I12) and (I13), the exponents in (J4) and (J10), the decay in (K11), and the uniformity of constants in N. For these I relied on reading the proofs.
- `NOTES.md` §§5–7.1 and §§10.5–10.7 a second time. I read them once and re-derived the equations listed above, and no sub-review covered them.
- Whether the constants are effective. The compactness arguments give finite constants without values, which is enough for the claim.
