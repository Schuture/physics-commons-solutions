Verdict: sound

**Summary.** The material claims |e_c(r_s) − A log r_s − C − λ₁ r_s log r_s| ≤ K r_s for the neutral Dirichlet Coulomb gas, thermodynamic limit first. I found no wrong or unjustified step in the chain that proves it. The upper bound (UPPER.md, U46) and the lower bound (LOWER.md L13, through THERMAL T1–T6, LOOPS D1–D6, PRESSURE P1–P8) are both compared with the same explicit functional 𝓔₁ = e_ring + X + 𝓘_g(P), each with error O(g), g = αr_s. The expansion of 𝓔₁ (NOTES (R), (P), (I1)) gives A, C and λ₁ = (α/4π³)(7π²/6 − 12 log 2 − 1). Milestones 1–3 follow from this written proof. Two limits on this verdict. First, the sharp bound is a paper proof: I re-derived its main estimates and attacked them numerically, but it is not machine checked, and I did not check every line. Second, the separate Lean certificate for milestone 1 (exponent 1/6653) could **not** be rebuilt here, because the seed files it compiles against are not in the review package. The main claim does not depend on it.

**First wrong or unjustified step.** None found. The step I trust least is PRESSURE (P3)–(P4): the determinant comparison on typical events after the triangular transformations, combined with the fixed-order Taylor truncation. I checked its algebra and its powers of g by hand; the probabilistic bounds behind it are standard but not machine checked.

# 1. Issues found

| # | Severity | Where | Issue |
|---|---|---|---|
| 1 | fixable (evidence missing, not a mathematical gap) | NOTES §6, `lean/check_all.sh` | "Milestone 1 also with a Lean certificate" cannot be confirmed from the package. `files/gmb/{Solution,challenge/*}.lean` are absent. The public copy is a gated Hugging Face dataset (HTTP 401 without login), and I did not use anyone's credentials. The shipped logs report a successful build with the three standard axioms, but that is the author's log and not my check. Milestone 1 itself follows from the sharp bound. |
| 2 | cosmetic | `lean/prepare.sh`, `run.sh` | The scripts do not parse as shipped (`bash -n`: "unexpected EOF"). The default of `MATH_PACKAGES` was replaced by `<path>` and a closing brace was lost. I used my own build script. |
| 3 | cosmetic | NOTES §6.1–6.3 | The Lean results at sharp order are conditional on `PhysicalComparison`, i.e. on the whole many-body part. The notes say so correctly. They must not be read as a certificate of the r_s log r_s term. |
| 4 | cosmetic | PRESSURE P7.2 with LOWER L4.1 | The fixed Taylor order M is about (polynomial exponent)/10⁻⁴ with a time mesh g^(10⁶), so K and r₀ are finite but absurdly large. This is allowed, because every D1–D6 bound is used at one fixed M chosen before g → 0. |
| 5 | cosmetic | THERMAL T1–T3 | The formulas use that χ is real, which needs E(p) = E(−p). This is true here but stated only as "the symmetries imply". On a non-symmetric test lattice the formula with Re χ fails, as it should (`checks/second_order_asymmetric.py`: ring part 0.5293 exact against 0.6125); on a symmetric one it is exact. |

# 2. What I checked by hand, following the proof

**Lower bound**
* **L2, short-range estimate (L4).** Re-derived (L5)–(L9) and the band sums. The worst term is g²z/(λB³) = g^3.03 z, below g³.
* **L3, localisation.** The cell count, the cancellation of μ_* (size g^−9 against an error g^80), the image charge argument and the background terms are consistent, and L13 follows from L3.
* **L4, removal of the phase.** Tr B₊ⁿ = E[det²] ≤ E|det|² = Tr B₋ⁿ. The shift f enters B₋(f) with B₋(f)* = B₋(−f), so the linear coefficient is skew-adjoint and the cost is quadratic in Δ. This gives (L16). Physically, the lower bound replaces ½v|ρ↑+ρ↓|² by ½v|ρ↑−ρ↓|². What is lost first is the two-triangle diagram, which is g³ without a logarithm, so the step does not affect λ₁.
* **T2–T5.** Rechecked (T12), (T13), (T15), (T16), the sign and prefactor of (T17), and V₁ = −gP_v/(2π³). Vertex and self-energy insertions enter with the same factor (g/2π³)∫vW, giving the prefactor 12g/π⁴ of (I). The term 𝓛₄(u,u) scales as g³ with convergent dyadic sums on both sides of √g.
* **D2–D6.** Rechecked the edge-rank rule (D4), the exponents (D5)–(D6), and that beyond the retained terms only three contributions sit exactly at order g³: the pure d-circles, the part 𝓛₄(u,u) of the crossed trace, and the unmarked primitive circle with three pairs. Each is free of a logarithm. The other contributions gain a strict power of g.
* **P1–P2.** The coupling (P2) by successive monotone transport is correct. Cov(η) ≤ 2v and ‖ψ‖₂ ≤ Cg^−0.01‖ψ‖_{w_h⁻¹} follow. (P10) was re-derived for n = 2, 3, including every row of the table of omitted rows.
* **P3–P7.** Re-expanded (P14). Checked the cancellation of the counterterm with the contracted LU and high-Schur terms, all of (P15)–(P17), the exact identities (P18), (P24), (P25), and the powers in (P21), (P27)–(P30), (P34). The smallest margins are τ/√ϑ = g^0.005, g^(1+b)/ϑ = g^0.01, τ⁴ = g^3.02 and g^1.505 in the linear form. They are strict powers and absorb any fixed power of log g.

**Upper bound**
* **U2–U5.** Rechecked (U4)–(U9), the integration-by-parts identity (U19) with B = A − N, and the cancellation of the Hessians against the kinetic energy that leaves the ring scalar (U21).
* **U6–U7.** Each discarded term is O(Vg³) after summing v_U. The one place where separate bounds would leave g³|log g| is (U32), and it is repaired by the shift cancellation (U35).
* **U8.** (U38): half of Z_h comes from Q₁ and half from the quartic term Q₃, so the vertex insertion has coefficient one. Verified by exchanging the holes.
* **U9–U10.** Checked the powers of the tails, floors and warp errors, not each quadrature constant.

# 3. What I recomputed

My scripts and outputs are in `checks/`. Run with `python3 -I <script>`; each takes about a minute or less.

| Target | Test | Result |
|---|---|---|
| λ₁, (I1) | `coef.py`: S(u) from the double integral, ∫fS, final sum | S agrees to 15 digits; λ₁ᵃ = 0.00270954, λ₁ᵇ = 0.00651968, sum 0.009229212 = target |
| (R), A, C | `ring.py`: ring integral at g = 10⁻²…10⁻⁶, three-point fits | g log g coefficient 0.00518, 0.00520, 0.00521 against 0.00520; same on two grids. The fitted constant gives C = −0.046920, as required |
| L4 | `signs.py`: exact diagonalisation, Z₊ ≤ Z₋ | 0 violations in 36 cases |
| (T2), (D3), (T22) coefficients | `second_order.py`: exact second-order log Z against ring, −½𝓛₄ and adjacent terms | ring 1.2859245 both; spin-linear part 1.017290 against 1.017295 (frequency cutoff) |
| (T12), (T15) | `selfen.py`: ∫∣UG∣²/g³ for g = 10⁻²…10⁻⁶ | 0.045, 0.069, 0.078, 0.081, 0.083: levels off, no logarithm visible; sup∣U∣/g^1.5 ≈ 0.075 |
| T5.1, 𝓛₄(u,u) | `loop_shells_*.py`: Monte Carlo of the absolute-value majorant per dyadic shell, in units of √g | shells fall by about 4 per doubling above √g and by about 3 per halving below it; unequal shells also decay. So this borderline term is O(g³) without a logarithm |
| D2–D6 | `primitive.py`: all primitive pairings with 2–4 pairs, and two circles with 4 links | every cut ≥ 4, lower exponents ≥ min(s,2), upper exponents as claimed |
| (U22) | `pointwise.py`: exact overlap derivatives, 20 random cases | relative defect 1.4·10⁻¹⁵ |
| (U6), (U39)–(U41) | `insertion_trial.py`: finite lattice, four transfers | both sides agree to 10 decimals |
| (U33)–(U35) | `shift.py`: lune integral with and without the shift | separate terms ~0.032 r, difference ~0.016 r²: the cancellation is real |

**Shipped scripts.** I reran 30 of the audit scripts, those bearing on the claim. All exited 0 and reproduced the shipped `.out` files exactly (`checks/audit_reruns.out`).

**Lean.** Lean 4.35.0 with mathlib 56a00585. I compiled the 34 modules that need only mathlib (`checks/build_standalone.sh`, `.out`): all pass, no `sorry`, and all 67 axiom reports list only `propext`, `Classical.choice`, `Quot.sound`. I replayed ten of them with `leanchecker` (`checks/leanchecker.out`). They cover (P31), the trace and shift inequalities behind (L16), the entropy step, the block identities, (T3)–(T4), the path sums of (P10), the flow ranks, the trial algebra, (U12) and the ray cancellation. These are finite or abstract lemmas; their application to the gas is by hand.

# 4. Sources opened

* Chen, Ma, Zhao, arXiv:2612.34140, Theorem 1.1: existence of the limit for neutral Dirichlet cubes and the o(1) formula, as used. The paper says a quantitative remainder is open.
* Song, Talagrand, arXiv:2610.07876, Theorem 0.1: convex domination of subgaussian vectors, as used after rescaling by (2v)^(−1/2). P2.0 also gives an elementary substitute.
* Loos, Gill, arXiv:1601.03544, (29), (33a): λ₁(0) = 0.009229…, matches.
* Lauritsen, hexagonmath.org 2612.03995, Lemmas 5.3, 5.4 and (6.3): these exist and are only adapted; L2 proves what it needs.

**Prior literature.** Two web searches, plus these papers, showed no earlier proof of the r_s log r_s term in the thermodynamic limit. This was a short search, not an exhaustive one.

# 5. Not checked

* The Lean certificate for exponent 1/6653, and every module importing the seed (including the Lean versions of (R), (IP), (I1) and the momentum reduction).
* The exponent tables of NOTES §4–5 (the independent written proof of milestone 1) beyond a reading; their seed line references cannot be opened. They are not needed for the sharp bound.
* The mesh and quadrature allowances in L4.1, T2 and U9.1, the marked-circle cases in D4–D5, and U10.2: read and power-counted, not recomputed line by line.
* Fixed and uniform polarization, spin sectors, finite boxes, structure factor (SPIN, POLARIZED, UNIFORM, SECTORS, BOXES, SCREENING, DIRECTIONAL). They are outside the claim under review.
