Verdict: sound

## Summary

The claim is W_2(δ) ≍ δ^{4/3} as δ → 0 for −Δu = λ(1+δV)u in the plane, with V real, measurable, |V| ≤ 1 and periodic for any lattice. In a 30-minute session of reading and recomputation I found no wrong or unjustified step in either direction. **Lower bound:** a rounded regular 2N-gon of momenta (N ≍ δ^{-2/3}) gives a medium whose fibre operators have a gap of order h² = (π/N)² around energy 1 for every choice of vertex phases. The bounded product then supplies phases with sup norm O(√N), which gives δ^{4/3} with no logarithm. Both integer certificates were rerun, pass, and reproduce the shipped output exactly. **Upper bound:** `universal.md` gives O(δ^{4/3} log²(2/δ)) by a short argument. `sharp.md`, `gauge.md` and `interaction.md` remove the logarithms. This is a careful reading with hand re-derivation, not a formal verification. The parts I did not read are listed at the end.

## First wrong or unjustified step

None found.

## Issues found

| # | Where | Issue | Severity |
|---|---|---|---|
| 1 | `chord_certificate.md`, (C1) | The certified factor is .99988 against the threshold .9999. This is mostly the stopping rule and box width, not a near failure: my pointwise factor is at most .954 at 38 sampled (sign, offset) points. | cosmetic |
| 2 | `gauge.md` §5.1, near-diagonal term after (G15) | The bound obtained is Cε²W³/L², which is at most ε²R/L because W³ ≤ R² ≤ RL. The text only says "sufficient too as W³ ≤ R²". | cosmetic |
| 3 | `interaction.md` §3.3, use of pQ ≲ P_0' | True for all three lines of (I7), but the commutator line needs W² ≤ R, which is not repeated there. | cosmetic |
| 4 | `sharp.md` | The upper constant is absolute but not given. This is stated openly and does not affect the law. | cosmetic |
| 5 | shipped sampling outputs | `sharp`, `projection` and `pair_bounds` differ from my rerun in late digits only. They are not part of the proof. | cosmetic |

No fatal or fixable issue was found.

## What I rechecked and how

Everything ran in `.tmp/work` on a copy of the material. My scripts are in `submission/checks/`, their outputs in `submission/checks/out/`.

### Certificates

- `python3 -I scripts/primary.py`: "All integer polynomial bounds passed.", identical to the shipped file.
- `g++ -std=c++17 -O3 scripts/chords.cpp && ./chords`: 35 boxes for the minus sign, 45 for the plus sign, "Integer checks passed.", 2m25s, identical to the shipped file.
- `python3 -I scripts/recheck.py` (the material's second implementation): 519312 core bins, peak .999877503, same as shipped.
- I read `chords.cpp` against the text: enumeration of pairs and the interior extremum at x = 1/2, rounding of (A2) and (A3p), layers, histogram, remainder terms, feedback, acceptance test, coverage and overlaps. It certifies what `chord_certificate.md` says. In particular, pairs whose enclosure crosses 2D are still covered by the remainder term, because that term sums over all true centres above 2D.
- An overflow-checked build (`-O2 -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all`) also passes with exit code 0 and the same output, in 3m35s.

### Lower bound, re-derived by hand

- `angle.md`: (A2) and (A3) from the identity for L^{-1}; the trial space, levels and the matrix W behind (A3p); the inertia argument for (A6).
- `polygon.md`: the amplitude estimate (P3a)–(P4), including the trace bound, both meshes and all constants at log N = 53.4 (`p4_constants.py`); the exact action of shared-vertex pairs, (P10), (P11), the energy relation (A4), the two alternatives in §3, (P15), the comparison (P14), the Schur complement (2.65e-5 − 1.01·.004² = 1.03e-5 > 0) and the passage to the weighted problem.
- `bounded_product.md`: the bound (B7), independence of the block signs, (B8), the partition identity (B10), (B11)–(B14) and the degree sum. The log bounds at the four table rows recompute to −23.95, −36.7, −269.6 and −2.6e6.
- `triples.md`: the curvature identity (T5), the sublevel bounds (T3a), (T6), the triangle-area step and the final count. The polynomials P and Q were confirmed symbolically.
  I also sampled the sublevel bounds (`checks/sublevel_T3a.py`, 93 values of a, 400000 angles): the measured lengths are at most .017 (|P| ≤ p) and .043 (|Q| ≤ q) of the claimed bounds, and |Q|/(5e5 |X|³) is at most .002 where P > 0. For (T6) the total length divided by 8 is below .0025 of the bound for one piece, so the total, and hence every single piece, is below .02 of it at the sampled values.

### Lower bound, independent numerics

- The shipped sampling scripts `polygon_algebra`, `polygon_geometry`, `sector_upper`, `triple_count`, `bounded_product`, `parity`, `power`, `third`, `refinement` and `range76` rerun with identical output.
- (A5): my own floating-point Perron factor is at most .954 for the minus sign and .894 for the plus sign.
- Table in `angle.md`: dense eigenvalues at N = 401 satisfy every row at 16 offsets, and the positive dimension is N+1 each time.
- (P5) and (P7a) at N = 401 and 1601: at most .19 and .55 of the claimed bounds. (C3): partial sums from Z to 16Z are .85 (bound 2) and .159 (bound .25). Rows y ≥ D: .60 (bound 1.12) and .02 (bound .46). (T1): triple sum over N^{5/3} falls from 5.95 to 3.38 for N = 41 to 161.
- (P10), (P11) and (A4) hold at 80 digits on 4000 random samples with rounded vertices, N = 4·10^20+1: (P11) reaches .33 of its bound and the (A4) error is at most 2.5e-6 against the allowed 1e-5.
- The matrix moment inequality (B4) for two groups of signs, enumerated exactly over all signs for 12 random rectangular arrays and p = 1, 2, 3: the left side is at most .063 of the right (`moment_B4.py`).
- **Attempt to break the mechanism.** I wrote the h → 0 limit of the physical fibre operator directly, with no lift and no majorant, on a torus in the vertex index, truncated in energy, and searched over phases and offsets to push spectrum into [−.003, .017].
  - The first search reported a violation at x = 0, period 8. I traced it to my torus: periods divisible by 4 sample the jump of the symbol A·sgn(cos φ), so G² = A²I fails and the shared block has a false eigenvalue .259. The real polygon (N ≡ 1 mod 4) satisfies G² = A²I exactly.
  - With the jump avoided, sixteen searches (x = 0, 1/50, 1/20, 1/10, 1/4, 3/10, 9/20, 12/25, 1/2; periods 6 to 50; energy cutoffs 8 to 40) found nothing between −.042 and .0915.
  - Controls, also with the jump avoided: the unchanged model keeps its gap, while κ = 0, κ = .40 and all-positive coefficients each put spectrum in the window. So the test can detect a failure. It samples a truncated limit model and is evidence, not proof.

### Upper bound, re-derived by hand

- `universal.md`: (U4)–(U9), the error criterion (U10), the block reduction, (U12), (U14)–(U20) and all summations. This alone gives the exponent 4/3 up to log².
- `sharp.md`: the exceptional-subspace rule (4), the weight comparison (8), identity (9) and the final contradiction.
- `gauge.md`: (G1)–(G16), including the change of mesh (5) and the energy change (G13).
- `interaction.md`: the expansion (I2) by direct computation, (I4), (I5), the trace estimate for products of derivatives, (I7)–(I14), the improved bound (I11), (I17), the common transport operator (I19) and the overlap count behind (I18).

I tracked exponents and dependence on every dyadic index, not numerical constants.

Numerical test of two identities (my own code): (I2) holds to relative error 1.9e-13 in 5 random cases (`identity_I2.py`), and the transport formula (I19), with the squared common phase, to 1.8e-12 in 4 random cases (`transport_I19.py`). In both, a control with one ingredient changed fails clearly.

Numerical test of the counting lemmas (`upper_counts.py`, my own code): the direction count of `universal.md` §5.2 is at most 4.8 H/(σQ) for σ = 1e-3, 1e-4 and 1e-5. For the near-antipodal pairs of `interaction.md` §4.2 the pair count is at most 17 P, and the number of pairs per spectral window of length sP^{3/2} is at most 18.4 √P, for P = 16 to 4096 and σ = 1e-4 and 1e-5. All three stay bounded as the proof requires. The trace-norm estimates themselves were checked by hand only.

### Reduction used by both bounds

Inequality (2) of `NOTES.md` §1.1, from the weighted problem to −Δ − δV, was re-derived by hand. It also holds on all of 300 random periodic fibres (`reduction.py`): (dist_H/dist_T − 1)/δ stays in [−.10, .10], where [−1, 1] is allowed.

### Citations

The main argument cites only K. Pankrashkin's lecture notes. I opened the PDF: Theorems 1.37, 3.8 and 4.13, Propositions 1.39 and 2.7 and Corollary 3.17 carry those numbers and concern the facts used. I read all six statements; they say what the notes use them for.

### Prior literature

Five web searches and one direct query each to arXiv, Zenodo and GitHub found no earlier proof of W_2 ≍ δ^{4/3}, nor of any lower bound of that order. This was a quick search, not an exhaustive one. The exponent itself is not new: Maiwald et al., [arXiv:1909.09521](https://arxiv.org/abs/1909.09521), equation (3), estimates an optimal 2D width ≈ .67 (Δn/n)^{4/3} with about 2.36 (Δn/n)^{-2/3} gratings. That is a model estimate checked by simulation, not a theorem. Itin, [arXiv:2611.32789](https://arxiv.org/abs/2611.32789), is mainly numerical and about three-dimensional gaps, with some 2D designs; its band-index scaling is stated there as a conjecture. I opened both PDFs and read only the passages on scaling.

## What I did not check

- `annulus.md`, `range17.md` and §6 of `polygon.md` in detail (larger contrast ranges and constants), and `disks.md`, `multiple.md`, `density.md`, `complexity.md`, `sparse.md`, `shell.md`, `share.md`, `warp.md`, `warp_angular.md`, `comb.md`. The asymptotic law does not use them.
- The separable results in `NOTES.md` from §2 on, and the Binder–Damanik–Goldstein–Lukic citation used only there.
- Numerical constants in the upper bound.
