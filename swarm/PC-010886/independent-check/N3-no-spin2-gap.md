Verdict: sound

**Summary.** I found no wrong or unjustified step in the argument for the claimed island and OPE bounds, *for the statement that `files/material/NOTES.md` §1 and `result.json` actually make*. That statement includes the hypothesis Δσ ∈ [0.5, 0.588]. The short form of the claim in the review request leaves this window out, and without it the claim is false (issue 1). The proof is a finite set of mixed-correlator functionals, 1298 dimension tiles and 29 OPE records. No spin or level is truncated: every radial state with energy E ≥ H is tested individually, as a polynomial on the compact square (H/E, J/E²) ∈ [0,1]², and only finitely many low levels of finitely many spins are grouped. All sign checks are integer arithmetic with outward rounding. I read the checker line by line, re-derived the crossing signs, normalizations and rounding bounds, tested them with independent code, and re-swept the tile cover. I replayed 1265 of the 1327 records completely with no failure. **The replay is not complete:** The other 62 records (orders 37, 39, 41, 43) were not fully replayed, because of the time and memory limits. Those records rest on the author's own log plus my sampling, so "sound" is a judgement about the argument and the checker, not a report of a full rerun.

## First wrong or unjustified step

None found in the material. The one incorrect statement is the abbreviated wording of the claim in the review request, which drops the initial window (issue 1).

## Statement after review

Take a unitary 3D CFT with an internal Z2, exactly one relevant (Δ < 3) odd scalar σ with Δσ ∈ [0.5, 0.588], at most one relevant non-identity even scalar, and only unitarity bounds otherwise. The spin-2 sector may reach Δ = 3 with any multiplicity. Then a relevant even ε exists with λσσε ≠ 0, and (Δσ, Δε) ∈ (0.51814575, 0.518154) × (1.412576, 1.412675). With λσσε > 0: 1.051817 < λσσε < 1.051884 and 1.45656 < λεεε/λσσε < 1.45718, sharpened in §17 to 1.051825245 < λσσε < 1.0518791807 and 1.5320858082 < λεεε < 1.5327412435. The stress tensor is allowed but never used. Nothing is asserted about existence or uniqueness of a CFT in the box, or about the lattice Ising model.

## Issues found

| # | Severity | Where | Issue |
|---|---|---|---|
| 1 | fixable (wording) | claim text in the review request; the material itself is correct | The window Δσ ∈ [0.5, 0.588] is missing from the short form. It is necessary. Two copies of the bosonic subalgebra of a free 3D Majorana fermion, with Z2 exchanging the copies, have σ = (m₁−m₂)/√2 and ε = (m₁+m₂)/√2 at (2, 2), a stress tensor, and no other relevant scalar (material §12; I re-derived the relevant scalar content). |
| 2 | cosmetic | `NOTES.md` §§1, 19 | The memory need is not mentioned in the reproduction section. The author's log shows a peak of about 25 GB in one process, so the documented command does not fit in 11.4 GB. |

I found no fatal issue and no gap in the proof.

## What I rechecked, and how

The scripts and logs named below are in `submission/scripts/` (run from `.tmp/`, with the material copied to `.tmp/m/`). The SHA-256 sums of the certificate and checker files match `output/checker.sha256`.

**1. Control of all spins and dimensions (§5, `verify.check_tile`, `domains.tail`, `domains.prep`).** Checked by hand.
- States have E ≥ j + 1/2, so J = j(j+1) ≤ E². Hence u = H/E ∈ [0,1] and v = J/E² ∈ [0,1] cover every state with E ≥ H, including E → ∞ and large spin at fixed twist.
- `tail` multiplies by u^N and gives u^{N−a−2b} v^b H^{a+2b}. That is exact. Both parities (−1)^j are tested in the odd sector and the 2×2 matrix in the even sector.
- For spin ℓ with a = ℓ+1 (a = 3 for scalars), levels n ≤ H−a−1 are grouped. All later levels have E ≥ H. If ℓ ≥ H−1, every state is already high. The loops cover ℓ = 0..H−2, all ℓ for odd exchange and even ℓ for even exchange.
- For σ and ε the grouping is n ≤ H−1. This needs b_{n,j} ≥ 0, which is reflection positivity of ⟨σσ|σσ⟩ and ⟨εσ|σε⟩.

**2. Crossing normalization and signs (§§2, 4).** Re-derived from KPS (3.2)–(3.4): H = v^{(Δkl−Δij)/4} G, the common power p = (s+e)/2, R^× = (−1)^{m+1} R, the sign (−1)^j on Q, the factor 1/2 off the diagonal, and (4r*)^{s−e} for the shared λσσε. Independent test (`gff.py`): the generalized free field and its Wick square solve crossing exactly, with λσσε² = 2 and λσσε λεεε = 4. Three certificate functionals applied state by state, with my own code for the response, give a total of 1.6e-15, −3.0e-16 and 9.4e-16 relative to the identity, while individual sectors are as large as 140. The test has power: with a wrong sign of R^×, no (−1)^j on Q, or a wrong off-diagonal factor (`gff3.py`), the total becomes −43, 32 and −3.5 instead of zero. A fourth functional (order 11, Δσ = 0.57) gives −2.7e-15.

**3. Block recursion (§3, `radial.py`).** `pde.py` puts the computed coefficients into the Dolan–Osborn Casimir equation in (z, z̄), which is a different form from the one used in the derivation. Relative residuals are 1e-23 to 1e-25 for ℓ = 0, 1, 2, 3, 5 with equal and unequal legs (finite-difference accuracy), and all sampled b_{n,j} are positive. At the unitarity bound, for all ℓ, n ≤ 80, no pivot c_{n,j} and no denominator factor is negative. The only zeros are D = 1/2 for scalars at level two and D = ℓ+1 at level one with unequal legs. Both are decoupled states, as the material argues.

**4. Polynomials actually tested.** `tilecmp.py` compares the checker's projected polynomials, through the compiled GMP path, with my own mpmath sums on tiles 3, 40 and 60: relative differences of 5e-63 or smaller. For orders 41 and 43, `hi.py` confirms the Taylor map to better than 1e-120.

**5. Interval and sign-test code (`domains.py`, `light.py`, `accelerate.py`, `intops.cpp`).** Read line by line: √2 enclosure, 144/224-bit truncation with its error budget, affine and quadratic external bounds, Bernstein subdivision, the exp enclosure (recomputed: error 5.3e7 against a budget of 1e11), the identity slack, and the `p`, `c`, `v` reductions. `rig.py`: no false accepts among 500 accepted random scalar and matrix polynomials. `shortcut.py`: on tile 200 all rounded lower and upper bounds lie on the correct side of the exact values at every sampled point.

**6. Coverage and dependencies.** `cover.py` is my own closed-rectangle sweep. The Δε = 3 edge is covered by single-correlator tiles, the four exterior rectangles are covered, and all 279 conditioned tiles (228 `c`, 51 `v`) have OPE support on their whole box. Up to order 39, that support comes from OPE records of the same or a lower order, so a replay that is complete up to some order is self-contained. The island itself is not covered. The OPE records are unconditional, so there is no circularity.

**7. Certificate replay.** The documented command needs about 25 GB and could not be run here. I replayed it in batches. Orders 9–25 went through the author's `check_tile` unchanged (`replay.py`). Above that, my driver (`lmajor.py`, `multi.py`, `even.py`) follows the loop of `check_tile` step by step, but one spin at a time to save memory, and calls the author's table and sign-test functions unchanged.

| Order N | Records | Identity, tail and light matrix | Spin tables (all records of that order) | Status |
|---:|---:|---:|---:|---|
| 9 | 33 | 33 | all | complete |
| 11 | 33 | 33 | all | complete |
| 13 | 47 | 47 | all | complete |
| 15 | 201 | 201 | all | complete |
| 17 | 261 | 261 | all | complete |
| 19 | 289 | 289 | all | complete |
| 21 | 80 | 80 | all | complete |
| 23 | 99 | 99 | all | complete |
| 25 | 39 | 39 | all | complete |
| 27 | 52 | 52 | 62 of 62 | complete |
| 29 | 45 | 45 | 66 of 66 | complete |
| 31 | 41 | 41 | 71 of 71 | complete |
| 33 | 17 | 17 | 75 of 75 | complete |
| 35 | 28 | 28 | 80 of 80 | complete |
| 37 | 5 | 0 | 0 of 84 | not replayed |
| 39 | 23 | 0 | 0 of 89 | not replayed |
| 41 | 23 | 0 | 0 of 93 | not replayed |
| 43 | 11 | 0 | 0 of 98 | not replayed |

The completely replayed orders 9–35 alone already certify that (Δσ, Δε) lies in (0.51814, 0.51817) × (1.4125, 1.41308), plus leftover pieces inside [0.5871, 0.588] × [1.6125, 1.627]. The final rectangle and the removal of the leftover pieces near Δσ ≈ 0.588 need the higher orders.

**8. Attempts to break it.**
- *Ising point.* A sound checker must reject every exclusion functional whose box is moved onto the numerically known 3D Ising point. `negctl.py` did this for 88 functionals of orders 9–13 and all were rejected.
- *Another CFT inside the window.* The N=1 super-Ising model has (Δσ, Δε) ≈ (0.58444, 1.58444), inside the allowed window. It escapes the theorem only because its second odd scalar, at about 2.887, is relevant. The functional excluding that point (tile 852) must therefore go negative below dimension 3. `susy.py`: W⁻ at odd scalar dimension 2.8869, 2.95, 3 and 3.05 is −2.7e23, −1.2e23, +5.3e21 and +1.5e23. The sign change is where consistency requires it.
- *Highest orders.* `hi.py` evaluates the required conditions with full state sums at one random point of the box, without the lifted tables, the GMP kernel or the polynomial tests. I ran it on 9 records of the highest orders: order 39: tile 1267; order 41: OPE 23, OPE 29, OPE 27, supplement 1, supplement 2; order 43: OPE 28, tile 1293, tile 1289. The identity and light-matrix condition and four random ordinary exchanges held for each. Where I also sampled high states (20 per record, 5 records), none was negative. 6 of these records have a box that contains the numerically known Ising point. There, crossing plus positivity of the other sectors forces the identity plus light contribution to be negative or zero. With the published Ising data inserted it is negative for all 6, by 2.4e-05 to 2.1e-04 of its largest term.

**9. Endpoint Δσ = 1/2 (§7).** Checked by hand. σ is then a free field, ⟨σσσσ⟩ is Gaussian, and the constant term (1+λ²) of ⟨σεσε⟩ forces an odd scalar of dimension 3/2, which contradicts the hypothesis.

**10. OPE bounds (§§9, 17).** The offset reductions and the `polish.py` argument were checked by hand: lower Bernstein controls with nonnegative multipliers, and only necessary inequalities used. I reran the refinement from the light matrices (`polish_part.py`, `polish_combine.py`, which call the functions of `polish.py`): 18 of the 18 affine bounds hold on all 6 cells, and tiles plus cells cover the rectangle. The ordinary and high-state signs of the supporting order-41 and order-43 records were only sampled (item 8), not fully replayed.

**11. Cited sources, opened.** KPS 1406.4858 (3.2)–(3.16); Hogervorst–Rychkov 1303.1111 (2.13)–(2.16), (3.6)–(3.12); Hogervorst–Osborn–Rychkov 1305.1321 (2.3)–(2.7); Kos et al. 1603.04436 (2.3); Reehorst 2610.20701 Theorem 2 and Lemma 14; Chang et al. 2411.15300 Table 1. Each says what the material claims. The numerical values 0.518148806, 1.41262528, 1.05185373 and 1.53244304 lie inside the certified ranges.

## Prior and parallel work

- Before the 2026-12-24 freeze I found no certified two-sided (Δσ, Δε) enclosure without a spin-2 gap. Reehorst (2610.20701) assumes Δ_T' ≥ 11/2, and so does Physics Commons #6652. The 2014 and 2016 numerical islands are not certificates. The material also cites one-sided certificates without the gap by H. Wang and Y. Shmalo; I did not open those.
- After the freeze, all dated 2026-12-26 on Physics Commons: #8667 gives (0.517, 0.522) × (1.395, 1.435), #8738 gives (0.5179, 0.5186) × (1.409, 1.4155), #9800 gives (0.51811, 0.51820) × (1.41205, 1.41315), and #9156 gives OPE bounds. All are stated without a spin-2 gap on the window [1/2, 0.5405]. The present box lies inside all three islands. I read only their titles and opening text.

## What I did not check

- Full replay of the 62 records of orders 37, 39, 41, 43. For these I rely on the author's log (`output/verify.txt`, PASS for all 1327), on the identity of the checker code used at every order, and on the samples in item 8. Anyone who needs certainty about the last digits should run `python3 verify.py --main-only` on a machine with enough memory (the author's run peaked at about 25 GB in one process).
- The two supplementary order-41 records behind the sharpened OPE bounds, beyond sampling and the light-matrix step.
- The supplementary results: §§8, 11, 13–16, 18 and the linked files (LIMIT, SPIN, STABILITY and others). The claim does not depend on them. In §12 I checked only the relevant scalar content.
- The search programs and the solver output, which the proof does not use.
- The unmodified `verify.py` as a single command, for lack of memory.
- The general CFT axioms (convergent OPE, reflection positivity), which are assumed.
