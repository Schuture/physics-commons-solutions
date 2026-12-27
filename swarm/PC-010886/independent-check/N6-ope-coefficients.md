Verdict: sound

## Summary

The claim holds up. Under the stated spectrum assumptions the material proves, by a computer-assisted argument with exact integer certificates, 1.05182199 < lambda_sse < 1.051875 and 1.53228886 < lambda_eee < 1.5326117 (stress tensor present, every other even spin-2 primary at dimension 11/2 or more, 1/2 <= Delta_sigma <= 1.1). It also proves the weaker enclosure 1.0517952 < lambda_sse < 1.05189903 and 1.5321969 < lambda_eee < 1.53267021 with no stress-tensor or spin-2 assumption (1/2 <= Delta_sigma <= 0.58). I read the argument and every Python file the checker imports, re-derived the analytic inputs, and tested the decisive functionals with block code I wrote independently. I found no wrong or unjustified step. The main limit of this review is compute: I could not replay the full checker in the time and memory given, so for the high-order rows I rely on partial replays, my own sampling (which is numerical, not a proof) and the author's log. The replay table below says exactly which rows are in which category.

**First wrong or unjustified step:** none found.

## The proof in brief, and what I checked at each step

Write x = Delta_sigma, y = Delta_epsilon, t = lambda_sse > 0, u = lambda_eee.

1. **Crossing prefactors (NOTES.md, "Crossing and the radial frame"). Correct.** I re-derived H = V^((D_kl - D_ij)/4) G in the frame (-rho, rho, 1, -1) and the exponent h = (D_i + D_j + D_k + D_l)/4 on both sides of (4V)^h H_ijkl(U,V) = (4U)^h H_kjil(V,U). The generalized free fields check it: H for eps-sigma-sigma-eps is (U/V)^h, H for sigma-eps-sigma-eps is U^h, and both satisfy the equation.
2. **Alternating signs. Correct.** The outer pair of eps-sigma-sigma-eps is the reflection of the inner pair, so state weights are squared norms. Reversing one pair gives (-1)^J, with J the spin of the individual descendant state, not of the primary. The code applies the sign per state (`radial.direct_jets`, `separable.both`, `positive.make_legs`), including in the isolated sigma block.
3. **Functional on the two sectors. Correct.** p^2 A W_x + p q C W_h + q^2 B W_y for the even sector (C is twice the off-diagonal entry) and C' + (-1)^J F with C'_mn = (-1)^(m+n+1) C_mn for the odd sector. The sigma exchange enters the t^2 coefficient with a positive sign because lambda_(sigma eps sigma) = t.
4. **Control of all spins and dimensions. Correct.** Every state with energy E >= H and E >= J + 1/2 is tested for all J (fixed spins below J*, then a two-variable ray covering all real J >= J*). Primaries below H are tested through whole finite radial sums, and the code enforces that the first omitted level already lies above H (`ke >= He-1`, `ko >= Ho-1`, `a+k+1 >= Ho`). So the omitted tail is nonnegative term by term and needs no size estimate. This also covers the omitted levels of sigma, epsilon and T.
5. **Low terms. Correct.** I checked each branch of `targets.low_signs`, `affine.support`, `stress.test` and `envelope.prove` against the inequality it is supposed to prove, including the use of lower controls for the cross term (allowed because t u > 0), convexity in u, and the inversion of the c_T interval.
6. **Interval arithmetic. Correct.** sqrt(2) is bracketed at 320 bits; Bernstein controls, the exponential (4r*)^D on [0,3], the packed integer products, the degree reductions and the Taylor shortening in `focus.py` all round outward. The certificate files contain integers and rational strings only (0 floats).
7. **Logical order. Correct.** Each test uses only bounds proved earlier; the t bounds within one stage do not use the u bounds of the same stage.
8. **Conserved-current and unitarity endpoints. Correct.** A saturated spinning primary cannot couple to two scalars of different dimension, and a scalar at 1/2 cannot appear in sigma x sigma.

## Replays of the submitted checker

The author's log reports 861 obligations, 16,714 CPU seconds, 49 minutes on 8 cores and one process of 17.2 GB. I had 4 slower cores, 11.4 GB and 45 minutes.

All rectangle coverings, the existence argument for epsilon and the order of the steps were rebuilt and checked for all 861 obligations. The sign tests were replayed as far as time allowed:

| Order | Sign tests (distinct) | Replayed with the submitted checker | Sampled with my code |
|---|---:|---|---|
| up to 23 | 645 (601) | all pass | no |
| 25 | 58 (58) | all pass | no |
| 27 | 25 (25) | all pass | no |
| 29 | 24 (24) | low-term part and tail only, all pass | yes, no violation |
| 31 | 14 (14) | low-term part and tail only, all pass | yes, no violation |
| 33 | 8 (8) | low-term part and tail only, all pass | yes, no violation |
| 35 | 18 (18) | low-term part and tail only, all pass | yes, no violation |
| 37 to 43 | 63 (63) | not replayed | yes, no violation |
| 47 | 6 (6) | tail part only: all spins, both sectors, all energies from 50 up, all pass | yes, no violation |

The parts of a sign test are: all states above the threshold ("tail"), primaries below the threshold ("primary range"), and the identity, sigma, epsilon and T terms ("low-term part").

The final combination step (`chart12.json`, `ngchart12.json`) was not replayed with the submitted code. I tried: the block tables for orders 43 and 47 passed 4 GB and 7 GB after three to four minutes and were not finished, so I stopped them to stay inside the memory limit. I tested this step with my own code instead, see below. It only sharpens the last digits. The rows before it already claim 1.05182199 < lambda_sse < 1.05187502 and 1.53228886 < lambda_eee < 1.532613, and in the second branch 1.051795 < lambda_sse < 1.05189904 and 1.53219689 < lambda_eee < 1.53267021.

Other runs of submitted code:

- `python3 -B -S verify.py --part short --workers 3`: PASS, 64 obligations, counts identical to the author's `short.log`.
- `python3 -B -S fourier.py`: PASS in 43 s. This is a separate short proof of 0.963 < lambda_sse < 1.197 and 0.395 < lambda_eee < 2.82.
- `coarse()` (four functionals): PASS.

## Independent checks (my own code, in `.tmp/mine`)

`indep.py` solves the Casimir equation directly as a double power series in rho and rhobar with ball arithmetic (python-flint, 700 bits). It shares no code with the material.

- **Blocks.** They agree with the Dolan-Osborn double series for unequal external dimensions in both orderings (more than 30 digits), and they satisfy the Casimir equation for spins 0, 1, 2 and 5 in both orderings. The reflected coefficients are positive, as reflection positivity requires.
- **The checker's exact jets.** Six block tables (orders 9 to 21, equal and mixed, both orderings) and two state tables (orders 13 and 29) match mine to a relative 1e-176. This covers both level recurrences and both transforms.
- **Shortened tables used from order 31 up.** For (order, levels, spin) = (31,25,14), (35,21,22), (47,19,36), all 166 values I computed lie inside the checker's enclosures.
- **Even sector.** All 133 rows of order 29 and above: 313,215 samples over spin, dimension and box corners. A denser scan in dimension on the 22 rows of order 43 and 47 adds 72,292 samples. No violation.
- **Odd sector, stress tensor and low terms.** Every row of order 29 and above was tested at one or more points of its box. 43 rows also had their low-term claim tested at all four corners (10,108 tests). No violation. The upper c_T row has a negative stress term, which that test allows.
- **Final combination.** At 44 dimension pairs (stress-tensor branch) and 48 pairs (other branch) I computed which (t, u, c_T) survive all the rows used. The surviving set stays inside the claimed limits everywhere: t in [1.05182243, 1.05187148], u in [1.53229426, 1.53260760] for the first branch, and t in [1.05179587, 1.05189817], u in [1.53220478, 1.53266232] for the second.
- **Row placement.** All 120 rows that prove bounds cover the dimension box on which they are used, and the nine and five top-edge tiles cover the full starting windows, so epsilon must occur.

These sampling results are numerical evidence at finitely many points. They are not a proof on the boxes. Sampled dimensions are shifted by 1/1000003 because my solver hits an accidental zero divisor at some round values; an early run that returned `nan` for that reason was repeated.

## Attempts to break the argument

- **Numerical Ising data.** No valid functional may exclude the actual theory. At (x, y, t, u, c_T/c_B) = (0.518148806, 1.41262528, 1.05185373, 1.53244304, 0.946538675) all 76 mixed rows of order >= 33 containing this point give a negative low sum, as they must. The closest gap-branch value is -4.1e-6 in units of the largest coefficient.
- **False statements.** With the rows of `base_e.json` the checker rejected all ten false variants I tried: OPE limits that exclude the Ising value, no spin-2 gap, flipped sign of the alternating functional, flipped sign of the mixed functional, and a lowered energy threshold (`neg.py`).
- **Coverings.** I re-verified all 22 rectangle coverings with separate code that tests every cell of the full grid. All pass, and every mixed tile has y0 > x1.

## Issues found

| Severity | Issue |
|---|---|
| fatal | none |
| fixable | none |
| cosmetic | The full replay needs about 17.2 GB in a single process (`timing.log`). `NOTES.md` and `report.md` state the run time but not this memory requirement. |
| cosmetic | `NOTES.md` is over 110 KB and mixes the main proof with many side results, which makes the dependency chain hard to follow. `CHAIN.md` is the usable map. |
| cosmetic | Related work not cited: arXiv:2611.07004, section 4.3, gives floating-point bounds on lambda_sse^2 at one fixed pair of dimensions. It does not affect novelty. |

## Sources and prior literature

- arXiv:2610.20701 (Reehorst), opened: assumptions (a)-(d) of section 2, Theorem 2 with (8.3), and Lemma 14 of Appendix F say what the material claims.
- Physics Commons #4312 (2026-12-20), proof opened: Theorem 3 is the earlier lambda_sse interval. #6652 (2026-12-24), proof opened: Theorem 1 is the localization whose geometry is reused. The new proof does not depend on either.
- I found no certified bound on lambda_eee dated on or before the freeze date 2026-12-24. I searched the web, the arXiv and the titles of all 15 PC-10886 submissions in the Physics Commons repository. My Zenodo query failed and one arXiv API query returned nothing, so this search is not exhaustive.
- Two later submissions, #8478 and #9156 (both 2026-12-26), certify weaker intervals. #9156 has lambda_sse in (1.05123, 1.05314) and lambda_eee in (1.52429, 1.53789) without a spin-2 gap. Both contain the intervals reviewed here, so they are consistent with the claim.

## Not checked

- A complete rigorous replay of the 133 sign tests of order 29 and above. For the 64 rows of orders 29 to 35 only the primary-range part is missing. For the 63 rows of orders 37 to 43 nothing was replayed. For the 6 rows of order 47 the primary range and the low-term part are missing. The final combination step was not replayed either. For everything not replayed the evidence is the author's log plus my sampling.
- The side results (`ALL_ODD.md`, `POLAR.md`, `LEVEL2.md`, `ELEMENTARY.md`, `five*.py`, `relaxed*.py`, `FULL_TAIL.md`), the central-charge interval as a claim of its own, and the search archive.
- The Zenodo deposit of arXiv:2610.20701, the Lean formalization of #6652, and the remaining citations (Kos et al., Chang et al., Hogervorst et al.), whose formulas I re-derived or tested numerically instead of looking up.
- The standard axioms (operator product expansion, reflection positivity) are assumed, as the claim states. Nothing here identifies the lattice Ising model with such a theory.
