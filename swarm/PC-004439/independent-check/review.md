Verdict: sound

# Review of the claim "Floquet MBL with heavy-tailed weak bonds" (PC-4439 material)

## Summary

I read the main chain line by line: INPUTS §§1-4, MASS §§1-7.2 (A30-A50), and the uniform-kick slice of UNIFORM §§2-5 (Z22-Z29). I re-derived the inequalities it uses and found no wrong or unjustified step. For iid fields uniform on [-pi,pi] and iid bonds J = lambda u e^{-Y} with Pr(Y>=y) = exp(-[log(1+y)]^delta), 0<delta,lambda<1, the material does prove the claim: for each fixed small uniform kick g, almost surely, there is a quasi-local automorphism W such that the Q_j = W(Z_j) are commuting conserved spins, and M_j > 0 at every site. It also proves the version that is simultaneous in g outside a set of Hausdorff dimension 0. The spacing estimate it needs is derived from the disorder law, not assumed. **The result should be read with one large caveat.** The bond law does most of the localizing. For every p, every long run of R bonds near the origin contains one weaker than e^{-R^p}, so the chain is a hierarchy of effectively decoupled finite blocks. Strict positivity of the memory alone holds for every fixed 0<g<pi/2, including kicks where the blocks look chaotic. The claim as worded is proved. It does not settle PC-4439 for ordinary (bounded-density) bonds, and the material says so itself.

**First wrong or unjustified step:** none found in the chain listed above.

**Most delicate steps (all checked, all hold):** MASS §4.2, (A44) => (A43); MASS §4.3-§5, (A45) => (A46); UNIFORM §3, reduction of all histories to (Z27).

## 1. How much do the heavy-tailed bonds trivialize the problem?

A lot. This does not break the proof, but it determines what the proof means.

**Decoupling lemma (my own short check).** Fix p >= 1. Under (A30), almost surely for all large R, every run of R consecutive bonds in [-R^5,R^5] contains a bond with |J| <= 2 e^{-R^p}.
*Proof.* Pr(Y >= R^p) = exp(-[log(1+R^p)]^delta) >= exp(-(2p log R)^delta) = R^{-o(1)}, because delta<1. A given run misses with probability at most exp(-R^{1-o(1)}). There are at most 2R^5+1 runs, and the bounds are summable in R. QED

* So at each scale R the chain is a product of blocks of length <= R, up to couplings below e^{-R^p} for every p. In particular every positive power moment of Y is infinite. An ordinary bounded-density law gives a weakest bond of order 1/R in a run of length R, which is a completely different regime. The usual resonance/avalanche competition (e^{-R/xi} against a spacing like 4^{-R}) never arises.
* Concrete numbers (`checks/t7.out`): at delta=0.5, bonds with J <= 2 lambda e^{-10} occur every 4.7 sites on average, and bonds with J <= 2 lambda e^{-10^6} every 41 sites.
* Direct test (`checks/t10_*.out`, open chains of 8 sites, 12 samples each): deleting all bonds with Y>=10 (mean block length 4.7 at delta=0.5) changes the exact infinite-time memory of any site by at most 4.9e-9 at g=0.1 and 3.4e-5 at g=pi/4.
* **Strict memory is not a signature of localization here.** INPUTS §4 (and NOTES §1.1) prove M_j>0 for every fixed 0<g<pi/2. In `checks/t8.out`, strongly coupled blocks at g=pi/4 have mean spacing ratio 0.52-0.56 (random-matrix-like; Poisson is 0.386). Their site memory falls roughly like 2^{-n}: 0.068, 0.025, 0.0074 for n=4, 6, 8. It is still strictly positive, and a weak link of 1e-7 changes it by at most 4.3e-10. The memory survives because finite blocks are cut off from each other.
* What remains genuinely nontrivial is the rare-event control: showing that a block of length n has spacing above exp(-2 exp(10 (log n)^k)) with failure probability summable over scales. The elementary polynomial bound (W11) only gives a threshold doubly exponential in n, which would need the heavier tail (W1). MASS §§3-5 closes this gap, and I regard it as a real argument.
* The parameter set is open in (g, lambda, delta), not in the space of disorder laws. Adding any positive floor to |J| destroys (A31) and (A39). The material states this in NOTES (opening remarks) and in report.md.

## 2. What I verified, step by step

Notation as in MASS: F_n = 10 h_n^k, tau_n = exp(-exp F_n), y = exp(b F_n), D = 2^n.

| Step | What I checked | Result |
|---|---|---|
| (W10), (W11) | LDU pivots of the kick, leading monomial of the discriminant, one-variable interpolation bound, release of variables one at a time | holds; T1 |
| (A33)-(A35) | a(z_p) = i z_p b(z_p) xi.d(p); weight count 2D^2(D-1); leading coefficient is (det * disc)^{2(D-1)} times fixed directional differences, hence a single monomial, at least exp(-C n D^3); (W11) then gives exp(-e^{u/2}) for u >= Cn | holds; T1, T18 |
| (A39) | cut probability is n^{-o(1)} because k delta<1; pieces have length in [m/2,2m]; the partition depends on Y only | holds; T13 |
| (A40) | (A51)-(A52): root count C D^3 for Tr(B P_p), so E sum\|\|P_p'\|\| <= C D^5; with N_0 = e^{y/2} and y >> n the failure probability is e^{-cy} | holds; T19 |
| (A41) | an eigenvector of the joined mean loses at most (e^{-y/10}/e^{-y/20})^2 per coordinate; the product projections commute; rank >= trace > \|S\|-1; the range of the projection is a product of cliques, one per piece | holds, with constant exactly 1; T2 |
| (A42) | the ratio z_p/z_q has angular speed d_x(p)-d_x(q); integrable weight \|1-u\|^{-1/2}; at most C D^4 hits | holds; T4 |
| Clusters, §3.3 | cluster diameter <= D e^{-y/2} gives velocity diameter <= e^{n^2} D^{1/2} e^{-y/4} < tau_{m_i}, so cardinality <= e^{K_*} | holds; T13 |
| (A43)-(A44) | contours stay at distance >= r/4 with perturbation C n e^{-y} << r; P_C has holomorphic coefficients; H(s) is symmetric within each cluster, so it is holomorphic through collisions; log\|H\| <= C q^3 L_* and log\|H(0)\| >= -C q^3 L_*; every pair of levels at real s lies in a union of at most two clusters; (C2) gives exceptional length C A e^{-cL/A} with L/A >= c n^{10}, which pays for D^2 cluster choices and the C^n Jacobian. The conditioning is legitimate: everything fixed here depends only on the fields, the Y_e and the unselected u_e | holds; T3b, T9, T12 |
| (A45) | L_* <= 3 exp(bF_n + max A_i), so D_B>0 forces sum D_i >= (1-b')F_n, and D_B <= (1+6/C_*) sum D_i | holds; T13 |
| (A46) | union over **deterministic** disjoint intervals, so independence is exact and nothing is conditioned on the random partition; the gain comes from h_{m_i}^{-B_0} >= (a')^{-B_0} h_n^{-B_0}; subadditivity of s^theta; chi>1 pays for the (C n^3)^j lists; n^{a_0} beats (C_2 n)^theta since a_0>theta | holds; T9, T13 |
| Induction start | order of constants is (k,...,B_0), C_*, c_0, C_2, n_0, then g_*; all large-n thresholds are uniform for \|g\|<=1/2; at g->0, V>=1 except with probability C^n g^{1/2} | holds, no circularity |
| (R7) => (A32) | Pr{G<=tau_n^2, V>tau_n} <= C^n tau_n | holds; T16 |
| §6, (A47) | gap test for short components uses s ~ F_R-F_n in (A38); restored bonds <= e^{-y_R} with exp(10 h_R^k) = o(y_R); only the parent gap is needed; grouped-basis comparison; l=1 difference equation gives norm convergence of time averages | holds |
| §7.1-7.2, (A48), (A50) | top Fourier coefficient of det F at least 2^n c^{nl}; F = BM; alternating sum equals (-2)^n det; nested-or-disjoint cover by maximal successful components; later matching errors are far below e^{-2R^6} | holds; T5 |
| UNIFORM (Z25)-(Z27) | the one-step implication fails with probability e^{-cn^2} on partition success; the recursive statements Q(B,s) obey (Z26) with no extra error term; the three discarded events cover n>=R^{1/2}, M<n<R^{1/2} and n<=M; after that only comparisons on intervals of length <= M = (log R)^ell remain | holds |
| UNIFORM (Z28)-(Z29), g-slice | with v = tan(g/2) the period is exactly rational; the comparison polynomials are nonzero at v=0; at most e^{CH} roots against length e^{-cL/2}, with (H,L) = (n,n^2), (M,h_R^chi), (R,R^2), (R,R^3); H=o(L) in each case, using ell<chi | holds, dimension 0; T11, T14 |
| INPUTS §4 | independent proof of M_j>0 at every site: norm-convergent means with error e^{-(2R)^b/10}, against a trace lower bound e^{-R^b/10} from an inverse fourth-root moment | holds, for all fixed 0<g<pi/2 |

The memory part of the claim therefore has a second, independent proof that uses neither the cluster argument nor the induction. I also re-derived a third one, NOTES §1.1: the curvature identity and integrated bound (P7)-(P8), the resulting (P9) and (ED2), the length estimate (ED3), and the trace bound (ED4). It holds as well; T15 checks (P8) numerically.

## 3. Attempts to break it

* **Exact velocity collisions exist.** For two sites with equal kicks 0.35, h_1=h_2=pi/2 and J=0.0314, all four velocity vectors vanish although the spectrum is simple (gap 0.0074; `checks/t2.out`). So V(B)>0 is not deterministic. This is a codimension-two point in the fields, hence consistent with (A33) and (A38), which are probabilistic.
* **Restoring a weak bond can shrink V(B).** With a child tuned near that point and a bond of about 1e-6, V(B) fell below a tenth of the product value for 71% of u in [1,2], and below a hundredth for 8.7% (`checks/t12.out`). A bound without loss would be false, so the loss in (A43) is needed. The observed loss is far inside what (A43) allows.
* **Saturating the counting lemma.** Two copies of the degenerate block give a joined group of 16 = 4 x 4, exactly the bound (A41), with no violation in the trials (`checks/t2.out`).
* **Hidden conditioning.** I looked for places where interior events are conditioned on the random partition or on success of an earlier scale. There are none: (A46), (Z26) and the scale-R gap tests all use unions over deterministic intervals.
* **Consistency of exponents.** (A37) and (Z22) with all "large n" inequalities can be met together for delta = 0.1, 0.3, 0.5, 0.7, 0.9 (`t13_asymptotics.py`; saved outputs for 0.1, 0.5, 0.9).

## 4. Issues found

**Fatal:** none. **Fixable (affecting the claim):** none.

**Cosmetic / interpretation:**

1. *Meaning of "Floquet MBL".* See §1. "Hierarchically cut chain" describes the mechanism better. This limits the significance of the result, not its correctness.
2. *g_* is purely existential.* The induction starts by taking g so small that C^{n_0} g^{1/2} is negligible. In my random search over the exponents, the first length n_0 at which all inequalities hold has log n_0 of about 10^{12.5} at delta=0.5 (10^{2.5} at delta=0.1, 10^{130} at delta=0.9). The kick range covered by the complete-diagonalization theorem is therefore absurdly small. By the review rules this does not count against it.
3. *No uniform lower bound* on tau(Z_j Q_j) or M_j over sites. The proof gives overlaps of at least e^{-2R^6} at a random scale R. The material says this.
4. *The scripts are identity checks, not evidence for the asymptotics.* They use couplings and sizes far from the regime of (A38)-(A46). The material says this too.
5. *Presentation.* MASS (A40) cites (P9), while the recommended reading path uses (A52); both suffice. The exponent 6K_* in (A43) could be 3K_* plus a margin. The letters a, b, chi, R_0 are reused with different meanings.

## 5. What I ran

* All 59 `verify_*.py` scripts in a scratch copy, one thread each: 59 identical outputs, 0 failures (`checks/rerun_material_scripts.log`).
* My own scripts, which import nothing from the material: `bash submission/checks/run_all.sh` (T1-T19; there is no T3 or T6, both were dropped). Main outputs:
  * T1: (A35) to 1e-13 for n<=3; for n<=2 the leading coefficients of the discriminant and of (A34) are independent of the phases and respect the stated bounds (equality at n=1).
  * T3b: H(s) satisfies the mean-value property to 1e-10 on |s|=9, and equals the velocity product to 2e-8.
  * T4: with (A30) at delta=0.5, lambda=0.8, g=0.1, Pr(V<=0.01) is 0.0008, 0.0011, 0.0020, 0.0040 for n=2, 3, 4, 5. The mean (A42) sum is 16, 101, 557, 2821 against D^4 = 256, 4.1e3, 6.6e4, 1.0e6. The (R7) bounds exceed 1 at these sizes, so this run does not test (R7).
  * T16 tests the change of variables behind (R7) and (A42) directly along one field: the arc count that (R7) needs to be bounded as v -> 0 stays below the number of level pairs for v from 0.3 down to 0.01 (n=2, 3, 4).
  * T5: F=BM to 5e-15 and the alternating-sum identity to 12 digits, for n<=3.
  * T9: (C2) with explicit constants, and (A46) on 20000 random lists: no violation.
  * T11: degree of the cleared chord polynomial is at most the claimed 48 at n=2 (higher modes 3e-16).
  * T14: on fixed 4-site samples, the exceptional kick set has 0-9 pieces at the grid resolution, and its length shrinks with the threshold.
  * T15: the integrated curvature sum in (P8) is 31-33 against a bound of 89 (n=2), 81-126 against 306 (n=3), and 266-436 against 1125 (n=4).
  * T17 (side check, not part of the claim): the mean loss 1-M_j divided by sin g is 1.21, 1.15, 1.11 (+-0.05) at g = 0.1, 0.05, 0.02. This is compatible with the material's leading law sin g, with a slowly vanishing correction.
  * T18: the leading coefficient of (A34) equals the predicted value (prefix minors to the power 4(D-1), times the squared directional differences) for n=1, 2, 3, at 400 digits.
  * T19 tests (A51)-(A52), the input to (A40): one weak bond J is restored and the infinite-time means of Z_x at one end of that bond are compared, averaged over h_x (n=3, 4; g=0.3, pi/4). The bound predicts mean difference <= C J^{1/2} and Pr(difference > J^{0.1}) <= C J^{0.4}. Mean difference / J^{1/2} falls from about 1 at J=0.1 to 0.015-0.07 at J=1e-6, and the probability stays below J^{0.4} throughout. At J<=1e-5 that probability is a single sample out of 20000-40000.
* A 60-digit version of T3b hit its time limit without output. I rely on the double-precision version.
* At the end I reran `run_all.sh` from a clean copy: 37 of 37 output files identical, in 97 s on 4 cores.
* These numerics support the identities and finite inequalities. The verdict rests on the reading in §2.

**Second readings.** Two separate AI agents each read part of the proof, looking for the first broken step. I gave them the claim and a list of steps to attack, but not my conclusion. Neither found an error.

* The first read MASS §§1-5, re-derived (A33)-(A46) by hand and wrote T18.
* The second read the kick slice of UNIFORM §§2-5, MASS §§6-7.2 and INPUTS §3. It re-derived the (Z25)-(Z27) recursion, the three discarded events, the covering argument and the passage to the line. It took the fixed-kick estimates as given, and it describes its own work as a pass of about four minutes, not a line-by-line referee check.

I also re-read MASS §§3-7.2, UNIFORM §§2-5 (kick slice) and INPUTS §§1-4 a second time at the end, with the same result.

## 6. Sources and prior work

* The main chain uses **no** external theorem. I opened the closest cited ones and they say what `sources/COMPARISON.md` reports: De Roeck-Hannani-Huveneers [arXiv:2612.37679v1](https://arxiv.org/abs/2612.37679) (Assumption 1, Eq. (1.4), and Theorem 1; static, conditional on limited level attraction); Imbrie [arXiv:1403.7837v4](https://arxiv.org/abs/1403.7837) (Eq. (1.3), Theorem 1.1; static, conditional); Abanin-De Roeck-Huveneers [arXiv:1412.4752v3](https://arxiv.org/abs/1412.4752) (Eqs. (9)-(15); Floquet, a non-rigorous scheme).
* I searched arXiv, Zenodo and the physics-commons GitHub issues and found no earlier statement of this claim up to the freeze date 2026-12-24. A Zenodo record of that date ([25610129](https://zenodo.org/records/25610129), Lean files for "Many-Body Localization in One-Dimensional Spin Chains") concerns static chains, its README calls its infinite-volume results conditional, and it never mentions Floquet or kicked systems. The search was short, so this is not proof of novelty.

## 7. Not checked

* Everything outside the main chain: LOGARITHM, PATHS, JETS, MOTION, PROFILES, OPTIMAL, PEAKS, RESONANCE, SPECTRUM, LABELS apart from (J26), BOOTSTRAP, INDEPENDENT, SMOOTH, ENSEMBLES, CORRIDORS, LONG_TIME, INTERVALS, LANDSCAPES, LOOPS, PULSES, STATIC and the finite-time theorem in NOTES §2.
* MASS §7.3 (A49) and §§8-10 (finite kick, extra pulses, lighter tail), which I read at most quickly.
* UNIFORM §4.1, §§6-7 and the several-parameter version. Only the uniform-kick slice named in result.json was verified.
* NOTES §1.2, (ED5)-(ED6), which I only read.
* The quantitative labeling paragraph of MASS §6 (Q_i within C g^{5/8} of Z_i except with probability C(1+log(1/g)) g^{1/8}). It relies on NOTES §2 and is not part of the claim.
* The remaining entries of `sources/COMPARISON.md`.
