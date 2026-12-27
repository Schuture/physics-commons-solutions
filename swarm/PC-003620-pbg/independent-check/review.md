Verdict: sound

## Summary

The claim is proved. `files/material/voxel/NOTES.md` gives a correct argument that three explicit 256^3-voxel fcc dielectrics (values 1 and n^2) have complete Maxwell gaps above band 2 at n = 1.88, 1.89 and 2. I read sections 1-7 line by line, re-derived every formula the proof uses, and compared them with the code. I found no wrong or unjustified mathematical step. **One thing is missing from the material: the covering trees (`voxel/b188|b189|b2/tree.bin`), so the shipped `voxel/verify.sh` aborts.** I rebuilt the trees from the supplied trial fields with the supplied search program (about a second per case once the matrices exist). The supplied exact verifier accepts them, with the same leaf counts and depths as `expected.txt`. A separate checker of mine, with explicit rounding-error bounds, also accepts every leaf. The trees are in `submission/trees/`, so the certificate is now complete. Independent band calculations (MPB and my own solver) agree with the claimed gaps.

| case | n | certified gap (a, b) in omega^2, cube side 2 pi, c = 1 | relative frequency width |
|---|---|---|---|
| b188 | 1.88 | (8928163, 8947289)/2^24 = (0.532160, 0.533300) | > 0.1069% |
| b189 | 1.89 | (8957523, 8960543)/2^24 = (0.533910, 0.534090) | > 0.0168% |
| b2 | 2 | (8177215, 8576513)/2^24 = (0.487400, 0.511200) | > 2.3836% |

The band number is 2 per primitive cell. At k = 0 the usual static modes sit at zero and there is no positive eigenvalue up to b.

## First wrong or unjustified step

None in the mathematics. The first step that cannot be replayed from the files as delivered is voxel/NOTES.md section 7 ("`zone.cpp` reads `tree.bin`"), because those files are absent. Rebuilding them closes this.

## Issues found

| # | Severity | Issue |
|---|---|---|
| 1 | fixable (fixed here) | `tree.bin` is missing for all three voxel cases. `./verify.sh b2` stops with `zone: ../zone.cpp:240 ... Assertion 'input' failed`. The notes and README say the verifier works from supplied witnesses, which is not true of this copy. All `*.bin` files are absent from the material directory, so this looks like a packaging loss. The included `maxwell.tar.gz` leaves out the voxel trees and trial fields too. |
| 2 | cosmetic | Section 9 (literature) does not mention the earlier 3D computer-assisted programme: Behnke-Hoang-Plum, SCAN 2008 slides, and Bulovyatov, thesis, Karlsruhe 2010, section 6.6. Neither proves a 3D gap (see "Prior literature"), so the claim is unaffected. |
| 3 | cosmetic | A comment in `voxel/field.cpp` refers to `poly.cpp`, which does not exist (the program is `proof.cpp`). `verify.sh` fixes 8 threads whatever the machine. |

## The three points I was asked to focus on

**(i) The lower bound holds for the full curl-curl operator.**
- *Null space.* The first-order block matrix is eliminated in two orders. Comparing inertias gives the number of positive magnetic eigenvalues below lambda as n_-(S_N) - 7 - 2*[k=0]. The K_N + 2*[k=0] longitudinal zero modes are counted exactly, not projected out approximately.
- *High modes.* For k in the wedge every label outside the seven low ones has |g+k|^2 >= 8/3. Comparison with the constant media 1 and n^2 gives the exact inertia of the high block and the bound inverse <= c. This needs only 1 <= eps <= n^2 and eq. (4).
- *Discontinuous permittivity.* eps is compressed first and inverted afterwards. The identities eps^2 = (1+y)eps - y and 1/eps = (1+y-eps)/y (y = n^2, two-valued eps) sum the infinite Fourier tail exactly, so no decay rate across the jump is assumed.
- *Truncation.* Both matrix bounds hold for every outer cutoff N >= H with the same constants. The passage N -> infinity (compactness plus the dual formula for the form) is correct, so there is no plane-wave truncation gap.

**(ii) The certificate covers the whole zone.** Three closed tetrahedra with exact volumes 1/48 + 1/32 + 1/32 = 1/12 lie in the wedge without overlapping (they are cones from the origin over a triangulation of its two outer faces), and 48 * 1/12 = 4 is the volume of the reciprocal cell. On each leaf all 35 Bernstein coefficients of the quartic matrix are positive on one common subspace, which gives positivity at every k of that closed leaf. No sampling or interpolation of bands is used.

**(iii) Assembly and residual tail.** `proof.cpp` implements (9) and (11) term by term, including the moment-error terms delta and eta, the factor 33/32 and the tail weight 1/256.

## What I rechecked and how

Scripts are in `submission/checks/`, outputs in `submission/checks/logs/`. My checks share no code with the material. The drivers (`drive.sh`, `tamper.sh`, `corrupt.py`, `../rerun.sh`) run the supplied programs, and items 4, 5 and 7 read the matrix file those programs write.

1. **Shipped verifier.** Without trees it aborts (issue 1). With the regenerated trees: all three cases finish as CERTIFIED and the combined output is identical to `expected.txt` (I ran the cases separately, with 1-2 threads instead of 8; that thread setting was the only change to the script).
2. **Geometry and scalar conditions** (`geom_check.py`, `wedge_cover.py`, exact fractions). The tetrahedra cover the wedge: none of 20000 rational test points is missed or lies inside two of them. The minimum of |g+k|^2 outside the low set is exactly 8/3, at g = (1,-1,-1), k = (1/3,1/3,1/3). Eq. (4) holds: 2.5228, 2.5517, 2.5764 < 2.6667 for n = 1.88, 1.89, 2. The tail condition b(y+256) < H^2 and the printed widths hold.
3. **Moments** (`forms_check.py`). My own mask and FFT agree with the integer table to 0.5002 * 2^-31 or better in every entry (claimed error < 2^-31). The smallest distance of any voxel centre from the threshold is 3.4e-5, far above rounding error.
4. **Matrix polynomials** (`forms_check.py`). I evaluated (9) and (11) directly from the raw trial files with my own convolution, at 5 points for b2, 4 for b189 and 2 for b188, always including the critical corners W and L. The largest difference from the program's exact matrices is 2.1e-14; the smallest certified margin in item 5 is 7.5e-7.
5. **Covers** (`cover_rigorous.py`). Own tree reader, exact leaf volumes, and Bernstein coefficients obtained by interpolation instead of subdivision. All 1119 + 1184 + 920 = 3223 leaves are positive beyond an explicit rounding bound: smallest eigenvalues 7.5e-7 (b188), 2.2e-6 (b189), 3.8e-6 (b2), error bounds below 9e-10.
6. **Attempts to break the analysis** (`small_dense.py`). 237 dense random trials with asymmetric two-valued media, random k including the corners, arbitrary complex trial fields, perturbed moment matrices, and N > H. The counting formula, the inertia of the high block, (9) and (11) held every time.
7. **Direct Schur complements** (`schur_check.py`), computed without any trial field and compared with the certified bounds. For b2 at W and b189 at W, L and one random k, with N = 31, both inequalities hold and the counts are exactly 9 and 12. The tightest slack is 3.7e-5 (b189 at L). For b189 at L I repeated this at N = 44, above the certificate cutoff H = 31, which exercises the infinite-tail term: the counts are again 9 and 12 and the slack is 8.5e-5. For b188 at L with its full cutoff N = 63 the counts are 9 and 12 and the slack is 1.5e-4.
8. **Independent band structures.** MPB on 88 wave vectors per case at resolution 24, with refinement to 32 or 64 at critical points:

   | case | largest omega^2 of band 2 | a | smallest omega^2 of band 3 (at L) | b |
   |---|---|---|---|---|
   | b188 | 0.5289 (res 32) | 0.532160 | 0.533614 / 0.533950 / 0.534287 (res 24/32/64) | 0.533300 |
   | b189 | 0.5293 (res 32) | 0.533910 | 0.534471 / 0.535371 / 0.535568 (res 24/32/64) | 0.534090 |
   | b2 | 0.4821 (res 32) | 0.487400 | 0.512507 / 0.513460 (res 24/32) | 0.511200 |

   My own plane-wave solver (`bands.py`) gives Galerkin upper bounds for band 2 near its maximum that lie below a in every case: 0.48715 for b2 at (1, 0.4, 0.1), N = 23; 0.53281 for b189 at (1, 0.42, 0.08), N = 31; 0.53138 for b188 at the same k, N = 47. (For b188 the bound at N = 31 is 0.53250, still above a. These bounds fall slowly as N grows, and that certificate uses H = 63.) Band 2 peaks near W but off it, and band 3 is lowest at L, as the notes say. 20000 random k all reduce to the wedge, and MPB gives matching eigenvalues for three random k and their wedge images.
9. **False claims are rejected.** For b2, lowering a to 0.478 or raising b to 0.515 makes the search fail at U and at L respectively. Seven damaged inputs (truncated or extended tree, zeroed basis or column, repeated column, removed split, swapped centres) are all rejected.
10. **Integer safety.** `zone.cpp` ran clean on b2 under address and undefined-behaviour sanitizers. `proof.cpp` ran clean on b2 with overflow, shift and bounds checks, and wrote an identical matrix file.

## Prior literature (freeze date 2026-12-24)

I searched the web, arXiv, GitHub and Zenodo briefly and found no earlier rigorous proof of a complete 3D gap at low band index. Sources opened:
- Hoang-Plum-Wieners (ZAMP 60, 2009): verified gap (18.2, 18.25) for a 2D polarized problem, by their Theorem 7. Cited correctly.
- Behnke-Hoang-Plum (SCAN 2008 slides): a method for 3D, but only numerical Ritz values are shown for the 3D example. I found no published version of the announced 3D paper.
- Bulovyatov (thesis 2010, section 6.6): a 3D covering computation that states "the computations described above is not the proof".
- Itin, arXiv:2611.32789v2 (14 Dec 2026): floating-point covering certificates for a plane-wave model, described there as "not proofs for Maxwell's equations".
- Men et al., arXiv:1405.4350, section 3.3 (smallest contrast 1.9 for Diamond2) and Park, arXiv:2612.41370 (3.1% at n = 2 with two bands; 1.80 for fcc with twelve bands): cited correctly. Both are numerical.
- The GitHub manuscript on infinitely many Maxwell gaps exists and states the theorem as cited (an existence result at unbounded frequencies). I did not check its proof.

The voxel proof depends on none of these.

## What I did not check

- The other results in the material (n = 1.861, the 1.794296 twelve-band family, interpolation in n, the robust and analytic variants). They are outside the claim and the voxel proof does not use them.
- The numerical generation of the trial fields (`mag.cpp`, `field.cpp`, `generate.sh`). It is not part of the proof.
- The programs are not formally verified. The proof relies on compiled integer code, which items 3-5 cross-check by a separate route.
- The original `tree.bin` files, which I have never seen. Mine are regenerated.

## Reproduce

From the project root: `submission/rerun.sh` checks the tree hashes, adds the trees to a scratch copy of the material and runs the shipped `verify.sh` unchanged. Compare with `files/material/voxel/expected.txt`.
