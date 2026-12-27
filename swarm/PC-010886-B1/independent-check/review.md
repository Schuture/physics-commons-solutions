Verdict: sound

# Independent review: critical exponents of the 3D nearest-neighbour Ising model as limits

## Summary

I found no wrong or unjustified step. The material proves the claim: regular variation of the critical pair, of xi_exp, xi_2, m_+ and chi, with indices tied by p and Y, and a finite positive limit of chi/(xi^3 m_+^2). Regular variation is derived, not assumed. Write g_r for the critical two-point function along an axis at distance r, and d_r for the change in the mean of a central bond when a surrounding cube of radius r is pinned to plus. For g_r regular variation comes from certified limits (g_{2r}/g_r and pairs along a diagonal) plus a rotation argument. For d_r it comes from simplicity of the lowest even mode and the annular squeeze (V5). For m_+ it comes from the localized expansion (J8), a surface cost, and the integrated ordered-side estimate (L1). The four places named in the task, (L5), (J4), moving.md and (C10)-(C14), were each read line by line, and they hold. The result rests on a large Lean-certified input (NERV-WMY beta-v1) and on a hand translation of its statements into (A1)-(A7) and (B1). That is the weakest point, although I found no mismatch in it. "Exponents exist" means regular variation only: slowly varying corrections are not excluded, and no pure power law and no value of an exponent or of the limiting ratio is proved.

**First wrong or unjustified step:** none found.

**Weakest step:** the external critical-point input. Everything downstream uses it, it comes from December 2026 preprints with no peer review that I could find, and what protects it is the Lean kernel plus a manual reading of the certified statements.

## Issues

| # | Severity | Where | Issue |
|---|---|---|---|
| 1 | cosmetic | scaling/gains.md, L4 | "Here E>p" is given without a reason. It follows from (D1) and p<3/2. Only E>=p is needed. |
| 2 | cosmetic | scaling/gains.md | Y and a are each used for two different things. (L2) cites a statement on tori, but the argument needed is written out. |
| 3 | cosmetic | scaling/grid.md | Cites Goel "4.3-4.9"; the section ends at 4.8. The displayed (J1) omits the condition R>=R_0(K,S). (J8) also uses (V6) and should say so. |
| 4 | cosmetic | exponents.md, NOTES.md | The explicit range (A1+) looks essential but is not, for existence. Certified 1/2<Delta<3/4 (cert/four, item 2) with (V1) already gives p in (1,3/2) and Potter bounds with p_->1, p_+<3/2. |
| 5 | cosmetic | tests/ | The finite tests check algebra on small graphs. They do not test uniformity in scale or the marked-cell induction of (J4). The text says so in places, not everywhere. |
| 6 | cosmetic | bootstrap/check_positive.py | The script itself asserts a cover only up to 1.02865. The final 1.029 is enforced by comparing its output with the stored file. |
| 7 | cosmetic | thermal.md, scaling/README.md | Cites work dated after the freeze date (Wang 2612.07776v1 and Goel's ordered zero-field v3, both 25 December 2026). Neither is used as a black box; the inequality (D2) is proved in the text. |

Fatal: none. Fixable: none.

## What was rechecked by hand

* **(C10)-(C14), cooling.md.** Both cases of (C10), the summed cut (C11), the near/far split, the exchange of exposure order (C13), the near cost r^3 b in (C14), and the integration (C15) giving X <= C U. Also (K1)-(K6) in fk.md.
* **(L1)-(L8), gains.md.** Signs and scales in the second-derivative bound (L5); the sum over scales needs 2l+k>3, which holds; the end of the proof with a=2Y+k-p>2 and zeta=(1-2/a)/3>0. No step assumes convergence of a critical ratio beyond (X1).
* **(J1)-(J8), grid.md.** The collision gain delta^{-3} delta^6 = delta^3 <= delta^tau; the order of constants; no circular use of bond.md, germ.md or gains.md.
* **(M1)-(M10), moving.md.** Both bounds in (M4), rederived from the field derivative of the bond identity; (M5); the averaged costs (M6); the order of choices kappa, T, rho, zeta, h, then L_1, D_1, tube width, theta, theta'; and (M10), which makes the loss relative to G_H(v,b), so losses in separate annuli multiply.
* **What moving.md uses.** (PZ1)-(PZ8) in perforated.md, including the exponent theta and P=2(1-theta)/theta in (PZ4); (G1)-(G13) in ghost.md; (S1)-(S6) in strict.md; (F1)-(F4) in finite.md.
* **thermal.md.** The sign induction and (D2)-(D4), giving d_R <= C g_R^{1/3}/R and so Y <= 2-p/3.
* **Assembly.** (W1)-(W4) in layers.md; (I1), (I2), (I5) in field.md; (V4)-(V6) in bond.md; the simplicity argument (O8)-(O10) in germ.md; (M1)-(M7) in pressure.md; (Q1)-(Q3) in scaling/README.md.

Separate audits by sub-agents of the same model covered gains.md; grid.md; variation, screen, germ, bond and pressure; strict, perforated, ghost, moving and thermal; and bootstrap/ with mirror.md. Each reported no gap. They are not independent of me in the way a second expert would be.

**Attempts to break it.**
* Is the certified input vacuous? No. Every item is quantified over a type CriticalState. Item 13 certifies that this type is nonempty, and items 186-199 define it as the free-boundary state at the usual beta_c. (The archive has parallel copies of the model; I compared the definitions and they agree.)
* Do unexpanded definitions hide an assumption? No. The 15 project-specific constants left unexpanded in the four-spin check are only passed from one item to the next with the same arguments. The conclusion (item 6) is an explicit limit along the full mesh sequence 1/(n+1), not a subsequence.
* Is the certified Hamiltonian the standard one? Yes. I counted bonds exactly for boxes of radius 0 to 4: each bond appears once, free and plus.
* Do the claimed bounds conflict with accepted numerical values (p about 1.036, Y about 1.587)? No: 1.029<p, p<Y, and Y<=2-p/3 (about 1.655).

## What was rechecked by computer

All runs were made from copies or in ./.tmp; nothing in files/ was changed. My scripts are in submission/checks and the logs of the long runs in submission/logs.

| Check | Command | Outcome |
|---|---|---|
| Main Lean certificate, empty-environment replay | `bash files/material/cert/replay.sh native` | Complete, exit code 0: "Checked 200255 kernel submissions, 0 recursors differ", "Empty-environment replay complete". Only axioms: propext, Classical.choice, Quot.sound. raw, readable, deps, inductives, interface and standard .txt byte-identical to the shipped files |
| Four-spin certificate | `bash files/material/cert/four/replay.sh` | Complete, exit code 0: "Checked 200256 kernel submissions, 0 recursors differ", "Accepted CubicInput.exposeFixed". Same three axioms. All eight comparable output files byte-identical |
| Statement constants against pinned Mathlib | `bash files/material/cert/compare.sh` | "Native matches 3904, Ising declarations 201, differences 0, other 0" |
| Same for the four-spin statements | `bash files/material/cert/four/compare.sh` | "Native matches 5384, additional unexpanded constants 15, errors 0" |
| Kernel-accelerated and foundational constants against the Lean 4.37.0-rc1 core library | own `CoreCmp`, `CoreCmp2` | All 31 inspected constants identical. 517 other shared names differ (see below). |
| Finite tests shipped with the material | each `tests/*.py` run from a copy, output compared with the shipped .txt | 64 of 64 byte-identical |
| Exclusion of 1<=p<=1.029 | `python3 -B bootstrap/check_positive.py` | All 13 rows pass, covering 1<=p<=1.029. Rows 11 to 35: shipped script, output lines identical. Rows 37, 41 and 43: own parallel driver (submission/checks/rows), complete, with leaf counts 595, 701, 624 and depths 16, 15, 18 equal to the shipped ones |
| p<1.4999979 | `python3 -B tests/order_bound.py` | Identical to the shipped output: 0.049740385 > 0.049468258, a contradiction as claimed |
| (K1)-(K3), (K5) on random graphs | own `fkcheck.py`, seeds 1-3, 60 graphs each | Violations at most 4.4e-16; (K3) ratio at most 1.0231 (2 allowed) |
| (F4), (D2), U_3<=0, covariance ordering | own `ineq2.py`, seeds 11-13, 6000 graphs each | (F4) excess at most 5.7e-12, U_3 at most 3.6e-15, ordering at most 2.8e-15, all rounding size; (D2) ratio at most 1+4.4e-15 |
| Exposure-order identity (C13) and (K4) | own `cooling_toy.py`, seeds 5-6, 12 graphs each | Identity to 5.6e-16; (K4) ratio at most 0.41 (1 allowed) |
| Bond count of the certified Hamiltonian | own `weights.py` | Exact match, radius 0 to 4, free and plus |

The 517 differing names (out of 8,885 shared with Init/Std) are auxiliary; none is kernel-accelerated, and I did not find out why they differ. They cannot affect the meaning of the certified statements, because every standard constant those statements depend on matched pinned Mathlib. They also cannot affect validity, because the replay type-checks them from an empty environment.

**The window 1.029 < p < 1.4999979.** Both ends use the four-point covariance from the Lean archive, so neither is a standalone hand proof. The lower end excludes 1<=p<=1.029 by thirteen exact positivity certificates on contiguous closed intervals. The logic of (B12)-(B13) is right: heights omitted from (B13) contribute individually positive terms, so there is no truncation error to bound. The lattice bound E>=1+p/3 is essential here, because the functional turns negative just below that floor. Independent checks: the block coefficients satisfy the Dolan-Osborn Casimir equation (relative residual at most 5e-19), the crossing polynomials of rows 11 and 15 match a separate series evaluation at 12 random points, and a generalized free field decomposes with nonnegative weights. The driver for the last three rows runs the same checks one polynomial at a time with FLINT integers. Its faster block expansion was compared with the shipped function on six polynomials from rows 11 and 17 and was exactly equal. That the thirteen intervals join without gaps is checked by tests/cover.py. For the upper end, my own quadrature of (Y4) with (Y6) gives 0.049756 > 0.049436 at p=3/2-2.1e-6, the same contradiction as the certified 0.049740 > 0.049468.

## Cited theorems opened at the source

Each says what the material uses it for. "Hexagon" means hexagonmath.org/pdf/ followed by the number. Ding-Song-Sun (arXiv 2107.09243, Theorem 1.1, Corollary 1.3); Duminil-Copin-Tassion (1502.03050, Theorem 2.1); Aizenman-Duminil-Copin-Sidoravicius (1311.1937, Corollary 1.5, Proposition B.1); Duminil-Copin-Panis (2404.05700, (1.6), (1.7), Theorems 1.3 and 1.5); Li-Mei-Xia (2612.27027v2, Theorem 1.4); Huang (hexagon 2612.02399v2, Theorems 1.1, 3.1, 7.1, 10.1, 12.3, 15.1, Lemmas 12.1, 14.5); Chang-Liu-Ma-Xu (hexagon 2612.03251v1, Theorem 2.1); Goel (hexagon 2612.07009v1, 2612.03280v1, 2612.04100v2 Remark 1.4); Wang (hexagon 2612.07776v1, Theorem 9.1).

The claim is consistent with the established rigorous results. Those give bounds only (for example, Duminil-Copin-Panis: eta<=1/2 in dimension three if eta exists), not existence of the exponents.

## Does the claim already exist?

In large part, yes, in unrefereed preprints dated before the freeze date of 24 December 2026; the material itself disclaims priority.
* Goel, hexagon 2612.03280v1 (17 December): nu and gamma exist.
* Goel, hexagon 2612.04098v2 (17-18 December): beta_mag=Delta/(3-E) and 2 beta+gamma=3 nu.
* Goel, hexagon 2612.07009v1 (20 December): a unique massive limit on the disordered side, with convergence of xi_2/xi_exp.
* Huang, hexagon 2612.02399v2, and Chang-Liu-Ma-Xu, hexagon 2612.03251v1: the critical scaling limit.
* NERV-WMY, GitHub ising-cubic-critical-lean (19 December): existence of beta_mag in Lean.

I found no independent verification or refutation of any of these. Other recent papers still describe the 3D scaling limit as open (arXiv 2610.21326, 2208.00864).

## What was not checked

* Some limit exchanges were read for logic but not rederived: (N4)-(N6) in screen.md, (V6) in bond.md, B2 and the measurability argument B5 in bootstrap/, and Y2 in mirror.md.
* The mathematics inside the Lean input. I relied on the kernel and read the certified statements, not the roughly 200,000 proofs.
* The Lean kernel itself, and the replay under the second Lean version (4.33.1).
* bootstrap/audit.py on the nine larger rows; its checks were run on rows 11, 15, 17 and 19 only.
* The numerical constants in (A1+) from sharper.md, faster.md and onesided.md. Existence and the final window do not need them (issue 4).
* scaling/edge.md, scaling/temperature.md and powers/, and scaling/energy.md beyond a read-through. The stated claim does not use them.
* Exploratory files, and files in the material that the claim does not cite (for example currents.md, diffusion.md, renewal.md).
