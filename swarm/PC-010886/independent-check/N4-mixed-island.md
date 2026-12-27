Verdict: sound

**Summary.** I read the main argument (NOTES.md §§1–6, 9, 12, 13) and the checker code that the claim depends on (files listed in item 4 below) line by line and found no wrong or unjustified step. The physical part is correct: the unequal-operator crossing equations, the state-by-state sign under pair reversal, the treatment of shortening, and the tail argument that covers all spins and dimensions. The interval checker does what the text says it does. The proof that both multiplicities are one is complete and its constants check out. My reruns of the checker all passed and agree with the saved logs, and several attempts to break the result with known theories failed. **Limit of this review:** the complete check took the author 2,797 s on 8 workers (about 21,000 core-seconds for the large orders), more than 4 cores deliver in 45 minutes. I reran all 405 rows of order L ≤ 27 in full. For the 167 rows with L = 33–49 I reran the spin-0 batches in full (identity, light fields, OPE shifts, all infinite tails, scalars), but not most of their regular spinning sectors 1 ≤ ℓ ≤ K-2. For those sectors I rely on the author's log plus my own independent point tests, which found no failure. The theorem holds only inside the initial box [0.5, 0.5896875] × [0.5, 3]. The one-line form of the claim omits this box, and without it the statement is false.

## Statement after review

Let a unitary local 3D CFT have a Z2 symmetry, a unique vacuum, and exactly one nonidentity scalar primary **dimension** below 3 in each charge sector (s odd, e even), each with any positive multiplicity. No gap is assumed for spin 2 or any other spin, and the stress tensor is not needed. **If (s,e) lies in [0.5, 0.5896875] × [0.5, 3]**, then both multiplicities are 1 and (s,e) ∈ (0.51814722, 0.518151105) × (1.41260558, 1.41264568). With a = λ_σσε > 0 and b = λ_εεε: 1.456836 < b/a < 1.456933, 1.05184295 < a < 1.05186281, 1.53239 < b < 1.53247783. This is an outer bound. It does not show that a CFT exists there.

## First wrong or unjustified step

None found.

## Issues found

| # | Severity | Where | Issue |
| --- | --- | --- | --- |
| 1 | cosmetic for the material, essential for quoting the claim | headline claim | The one-line claim omits the initial box. The material states it everywhere (NOTES.md line 1, §1, `result.json`). Without the box the statement is false: §12 gives a counterexample at (2,2), two copies of the even sector of a free Majorana fermion with Z2 exchanging them. I checked its count by hand: one scalar of dimension 2 per copy, nothing else below 3, so exactly one relevant scalar per charge. |
| 2 | cosmetic | `SHA256SUMS` | Three saved logs do not match their checksums: `logs/everything.log`, `logs/export.log`, `logs/history/everything.log`. All code and certificate files match. The proof uses no log. |
| 3 | cosmetic | §§5, 9 | The full proof is expensive: 2,797 s on 8 workers in the author's log, several GB per worker for L ≥ 43. It is inside the 2 h on 8 cores allowed by the task, but one spin-0 batch for L = 43 and 49 together ran out of memory here under a 12 GB limit. |
| 4 | cosmetic | §13 | The margin in the step excluding a degenerate ε is small: it needs 1 + 0.149 < 2(0.587), i.e. 1.149 < 1.174. It is correct, and maps of Hopf type attain exactly this margin, so the constants cannot be loosened much. |

No fatal or fixable mathematical issue was found.

## Why I accept the argument (step by step)

1. **Unequal external operators, Eqs. (2)–(4).** With H = v^{-(Δ12-Δ34)/4} G at points (-ρ, ρ, 1, -1), all three orderings carry the same prefactor v^{(s+e)/2}. I rederived this. The ordering εσσε is reflection positive. In σεσε one pair is reversed, which multiplies a state of spin j by (-1)^j, with j the spin of the **state** and not of the primary. Under 1↔3 the odd Taylor orders give C(f+g) and the even orders F(f-g). This gives U = [[A, (C+F)/2], [·, B]] and W = C + (-1)^j D - F, which agrees with KPS (3.10)–(3.13) and KPSV (2.1)–(2.5).
2. **All spins and dimensions, Eq. (5).** For every state j ≤ E - 1/2, so J = j(j+1) < E². U ⪰ 0 and W ≥ 0 for both signs are proved on all of E ≥ K, 0 ≤ J ≤ E². Everything omitted has E ≥ K: levels above the cut and all spins ℓ ≥ K-1. So no bound on omitted coefficients is needed. I checked the cut for all K ≤ 75.
3. **Recurrence and shortening, §4.** The only vanishing divisors are (n=1, j=ℓ-1, Δ=ℓ+1) and (n=2, j=0, Δ=1/2). I rechecked both inequalities. At the spinning bound the source is proportional to q. At s = 1/2 the residue is proportional to (q-1/4)², so the coupling vanishes unless e = 1, where the null state drops out and the limit at fixed q is the short block. The code splits off the residue and tests it separately.
4. **Checker.** I read `radial.py`, `basis.py`, `tiles.py`, `positive.py`, `certify.py`, `sharing.py`, `verify.py`, `multiplicity.py`, `extras.py`, and `halfspaces.py`, `enclose.py`, `hull.py`, `corollaries.py` in `projection/`. Remainders are added as symmetric balls. Half-line subdivision covers [0,1] and [1,∞]. A failed or undecided sign raises an exception. Strict ball comparisons are used throughout. The spin partition and the number of sign groups are checked by the parent process.
5. **Order of deductions, §6.** Rows that assume an interval for a (`ends`) are admitted only after that interval is proved with rows that do not need it. The two stages are not circular. `ends` always comes with a `wedge`, so no such row enters the unscanned cover used in §13.
6. **OPE bounds, Eqs. (8)–(9) and §9.** The identity shift gives v_i > c for I > 0 and v_i < c for I < 0. The joint cuts need no sign of I and use I u + x + y r + z r² ≤ 0. The final a and b intervals follow from the nine cuts by rational arithmetic, which I reran.
7. **Multiplicity one, §13.** Taking insertions that approach sup λ_xxv makes the light odd term cancel against diag(w_s,0), so the unscanned exclusion applies to any multiplicity. The two order-7 functionals give ‖g_x‖ > 1 and ‖A_v x‖ ≥ c > 0. If dim Y > 1, the descent argument forces g_x and g_y to become antiparallel, and the parallelogram identity contradicts the order-zero crossing equation. If dim X > 1 with dim Y = 1, orthogonal x, y with g(x,y) = 0 contradict the first-order equation because every state in x×y then has E ≥ 2. I checked each inequality, including the infinite-dimensional case.

## What I rechecked and how

All commands ran in a copy, `.tmp/work`, with python-flint 0.9.0. My own scripts are in `.tmp/mine`, and copies are in `submission/review_scripts/`. Outputs are in `submission/review_logs/`.

**Reruns of the author's checker**

| What | Result |
| --- | --- |
| `verify.py --core --direct --workers 4` (complete short proof: (0.518, 0.51845) × (1.4105, 1.4152), 1.437 < b/a < 1.477, from [0.5, 0.57] × [0.5, 3]) | `VERIFIED 168 functionals; 18 projective wedges`, 160 s. All 168 result lines are identical to the saved `logs/final-core.log`, apart from the timing field |
| `multiplicity.py` (complete) | `MULTIPLICITY VERIFIED`, 13 s. Same group and split counts as the saved log |
| `subset.py`: the 237 rows with 11 ≤ L ≤ 27 that are not in the short proof, all spins, identity, light terms, tails | all 237 rows PASS, 13702 sign groups; 0 of 237 result lines differ from the author's `logs/full.log` |
| `high.py` base:mid: L = 33, 37 (130 rows and cut 1), spin-0 batch (identity, light bracket, OPE shifts, **all infinite tails**, even and odd scalars Δ ≥ 3) | all 131 PASS |
| `high.py` base:k49: L = 49 (5 rows and 6 cuts), spin-0 batch (identity, light bracket, OPE shifts, **all infinite tails**, even and odd scalars Δ ≥ 3) | all 11 PASS |
| `high.py` base:k43: L = 43 (32 rows and 2 cuts), spin-0 batch (identity, light bracket, OPE shifts, **all infinite tails**, even and odd scalars Δ ≥ 3) | all 34 PASS |
| `high.py` regular spins ℓ ≥ 1 for the high orders, full half-line Δ ≥ ℓ+1 | L = 33, 37: even sector ℓ = 2, 4, 6, 8. L = 43, 49: even sector ℓ = 2, 4. L = 49: odd sector ℓ = 1, 3. No failure. **Other regular spins of these orders were not rerun** |
| `projection/corollaries.py`, `projection/audit_polygon.py` (rational step from the nine cuts to the final a, b intervals) | passed; prints `1.05184295 < a < 1.05186281 and 1.53239 < b < 1.53247783` |
| Affine planes recomputed for cuts 1, 2, 3, 4, 5, 6, 7, 8, 9 | 9 of 9 identical to `projection/polygon.json` |

**What the fully rerun rows prove by themselves.** The 405 rows with L ≤ 27 were rerun for all spins. From [0.5, 0.57] × [0.5, 3] they already give (0.518136, 0.518175) × (1.4124675, 1.41282) and 1.4558 < b/a < 1.4577 (`partial2.py`). So a certified island of width 3.9e-5 in Δσ, for nondegenerate σ and ε, does not depend on any run I did not complete. The step from there to width 3.9e-6, the wider window up to 0.5896875, the multiplicity statement and the final OPE intervals also use L ≥ 33 rows.

**Independent tests (my code)**

| Test | Result |
| --- | --- |
| `t_casimir.py`: the level data satisfy the Dolan–Osborn Casimir equation in (z, z̄) with unequal external dimensions, in both orderings, for 8 choices of (ℓ, Δ, q) including a point 10^-45 above the unitarity bound | relative residual ≤ 4.1e-38, all coefficients nonnegative |
| `t_gff.py`: exact mixed solution σ = φ, ε = φ²/√2 of a generalized free field at s = 0.518, e = 1.036 | φ-exchange coefficients agree exactly with the code in 169 rational comparisons, both orderings. The full crossing sum with random weights vanishes to 1.3e-18. Flipping the sign of F in the odd channel gives 0.17, so the test is sensitive |
| `t_kernel.py`: Taylor kernels at L = 11, 17, 27, 49 against a direct series | agree to 1e-108 |
| `t_chain.py`: the checker's Taylor-model polynomials at random interior points against my state-by-state sums (identity, light bracket, even, odd, tails, both Taylor maps) | 82 of 82 enclosures contain my value |
| `cover_only.py`: own cover test on a global grid with my own arc algorithm | 0 gaps in 10,188 (unscanned), 20,207 (first stage), 22,733 (second stage) and 23,296 (final) cells; all 8 magnitude covers hold |
| `probe.py`: own evaluator on the rows that define the final rectangle, ratio and OPE bounds (all five L = 49 rows, all four `ope`, both `preliminary`): light bracket at centre and corners, 18 regular multiplets each | 468 of 468 tests pass |
| `probe.py` on further L ≥ 33 rows | 110 of 151 rows, 3772 tests, failures: none |
| `dense.py`: own evaluator at (s,e) = (0.51814916, 1.41262563), for the 20 rows and 9 cuts of order L ≥ 33 that contain this point; **every** regular spin (odd sector ℓ ≥ 0, even sector even ℓ) at 4 dimensions each | 408 of 408 (spin, dimension) cases, 10272 tests, failures: none |
| `dense.py` at the midpoints of the four edges of the final rectangle, random sample over all spins | 4 of 4 points finished, 203 random (spin, dimension) cases, 5557 tests, failures: none |
| `dense.py` at two opposite corners of the final rectangle (lower left, upper right), random sample over all spins | 2 of 2 points finished, 95 random (spin, dimension) cases, 2690 tests, failures: none |
| `cuts.py`: identity-plus-light expression on each of the nine cut planes at 4 random points | strictly positive at all 36 points, as required |
| `t_bounds.py`, `t_mult.py`: constants of §13; random search for degenerate spectra obeying (10)–(12) | constants confirmed (1 + p - 2f = -0.0278, second margin 1.638); every admissible sample violates (12) by at least 0.0249 |

**Attempts to break the result**

* *Super-Ising.* The N = 1 super-Ising CFT lies inside the initial box at (0.58444, 1.58444) (2201.02206: Δσ = 0.5844435(83), Δε = Δσ + 1, Δσ′ = 2.8869(25)). It violates the hypotheses only through a second odd scalar at Δ ≈ 2.887. A row covering that point must therefore be negative on that operator, or it would exclude a real theory. The only such row, `far#31`, gives W/I = -13.30 at 2.8869, +0.376 at 3 and +116.5 at 3.5. Two different codes agree.
* *Known Ising data.* No row excludes the reference point of arXiv:2411.15300 in its own OPE direction (23 rows contain the point; all their arcs miss b/a = 1.456897). All six magnitude rows and all nine joint cuts are consistent with it.
* *Degenerate operators.* A first version of my random search seemed to give counterexamples to §13. They had some singular A_v, which (10) forbids. With that condition enforced exactly, none remain.
* *No box.* The statement without the initial box is false (issue 1). State counting for the free Majorana fermion confirms it.

**Sources opened.** Rychkov 1601.05000v2 Eq. (3.59) (unitarity bounds), KPS 1406.4858v1 Eqs. (3.2)–(3.16), KPSV 1603.04436v1 Eqs. (2.1)–(2.5), Reehorst 2610.20701v1 Theorem 2 and Lemma 14, Hogervorst–Osborn–Rychkov 1305.1321v3 Eqs. (2.3)–(2.7) and Hogervorst–Rychkov 1303.1111v2 Eqs. (3.6)–(3.7) (Casimir operator). Each says what the notes claim. For my own tests: Chang et al. 2411.15300v2 Table 1 and Atanasov et al. 2201.02206 Eqs. (2)–(3). The proof uses only the unitarity bounds and the standard crossing equations from the literature; it derives the rest.

## What I did not check

* **Part of the positivity run for the 167 rows with L = 33, 37, 43, 49.** Their spin-0 batches were rerun completely. That covers the identity, the light bracket, the OPE shifts, all infinite tails (every spin ℓ ≥ K-1 and every high descendant) and all scalars Δ ≥ 3. Not rerun: the regular spinning sectors 1 ≤ ℓ ≤ K-2 of these rows, except the spins listed in the table. For those I rely on the author's log `logs/full.log`, which reports all 572 rows as passed. Reasons to trust it: the checker code is sound as read, every row I reran in full reproduces the log exactly, the recomputed cut planes agree integer for integer, and my own evaluator finds no failure on these rows. This is still weaker than a full rerun. For independent confirmation run `python3 verify.py --workers 8` on 8 cores (47 minutes in the author's log).
* The correctness of FLINT/Arb and python-flint themselves.
* Source code of the side modules `ward.py`, `windows.py`, `quick.py`, `projection/eliminate.py` and `projection/volume.py`. The claim reviewed here does not need them.
* The author's second implementation in `alternate/`, the other audit scripts, and the side results outside the claim: §11 (stress tensor), §14 (extra relevant scalars), §15 (spectral weights), §16 (stability), and the area and volume percentages in §9 beyond rerunning their rational scripts.
* `NOTES.pdf` and `coverage.html`.

## Prior literature

* Before the freeze date (2026-12-24) I found no certified mixed-correlator island. The strongest certified result on arXiv is Reehorst, arXiv:2610.20701, Theorem 2: (0.5055, 0.540) × (1.23, 1.55) for Δσ ∈ [0.505, 0.5405], from one correlator and with a spin-2 gap. Physics Commons #6652 (2026-12-24) claims a tighter enclosure from a wider window, also with the gap according to the notes under review.
* Dated 2026-12-26, after the freeze: Physics Commons #8667, #8738, #9156 and #9800 claim certified mixed islands without a spin-2 gap. The narrowest is #9800, (0.51811, 0.51820) × (1.41205, 1.41315). The enclosure reviewed here lies inside it and is about 23 times narrower in Δσ. None of their titles mentions degenerate relevant operators. I read only the titles, not the proofs.
* Numerical islands (KPSV 1603.04436; Chang et al. 2411.15300) are consistent with the enclosure. They are not certified.
