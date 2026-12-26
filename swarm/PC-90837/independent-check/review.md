Verdict: sound

## Summary

I found no wrong step and no unjustified step that the claim depends on. The material proves: there are constants 0 < c ≤ C < ∞ and an integer S_0 such that c S² e^{-πS} ≤ Δ(S) ≤ C S² e^{-πS} for every **integer** S ≥ S_0, where Δ(S) is the liminf over even rings of the gap of H_L = Σ S_j·S_{j+1}. The onset S_0 and the constants are not explicit, so nothing follows for a named spin such as S = 3. The lower bound needs `proof/01`–`12` (with `04a`) and `proof/reference/A`–`G`; the upper bound needs `proof/17a` in addition. The two places I was asked to look at first both hold: the multiscale estimates are uniform in the number of steps (differences between the quantum and classical densities contract geometrically, and the only two non-contracting directions are removed by a fixed-point choice of two parameters), and the initial complex action enters the first step within the required bounds. This verdict comes from about one hour of reading, hand recomputation and numerical attacks. It is not a formal verification. The parts I only followed, rather than rederived, are listed under "What was not checked".

## First wrong or unjustified step

None found.

Weakest step (the place where an undetected error is most likely): `proof/09-integration.md`, IX.2–IX.3, the uniform bounds on joint, differentiated and marked products of factors, including those with discontinuous reads. They feed (X.4) and (X.7) in `proof/10-extraction.md`, which feed the contraction (XI.7) in `proof/11-comparison.md`. The text is condensed there. The statements agree with the longer versions in the O(4) source (Lemma 5.5, Lemma D.1, Corollary D.2), and I could follow each step, but I did not rewrite the bookkeeping in full.

## Issues

**Fatal:** none.

**Fixable (none affects the claim):**

1. `reference/A-step.md`, A.2 and A.4. The bounds with the extra slots bP₆, I₄, b⁻¹J₂ and four origins are asserted ("the same connected expansions converge with these changes"). The O(3) source states the same step with the same five slots and residual O(H_j^{-1.05}) (its Theorem 5.1). That residual is summable, which is all that C and E use.
2. `proof/09-integration.md`, IX.2–IX.3. The Hölder and score bookkeeping for marked derivatives of long products should be written out for complex weights. I found no obstruction: only moduli are used, and no positivity of the activities.
3. `proof/05-input.md`, V.1. The prism construction uses a lexicographic order, which is not reflection covariant. The text offers averaging over reflections "if needed". It is needed, for spatial and time reflection. It works, because averaging preserves (V.4).

**Cosmetic:**

4. V, opening: the "real scalar lift" is scalar in the spin components only. For an anisotropic K it must be a matrix in the two edge directions, as constructed in VI.
5. V.3: it should say explicitly that the radius C₁ exceeds 2C₂ plus the enlargement of U in (III.2).
6. (X.4): the vanishing affine Hessian holds for a whole reflection-orbit packet on a common mask, not for each single label.
7. (VII.2): the history term carries a factor poly(R,p) that grows with the layer. It is harmless only because XI.3 uses the weight g^{-14/5}. The lemma should say so.
8. A.3 cites §5.6 of the O(3) source for the improvement on quadratic slots. That is its Lemma 5.6 in §5.5; §5.6 (Lemma 5.7) is the regular error.
9. The letters T, C, D, P, U, K and H are reused with different meanings.
10. L must exceed a large constant (roughly the exponential of a multiple of the support price A = 64). This is legitimate, but it makes any explicit S_0 hopeless by this route.

**Dependency to keep in mind:** the classical input is a non-perturbative fact about the 2D O(3) model, namely the preliminary doubling bound (E.1). It appears as Proposition 2.1(ii) of an unrefereed 2026 AI-generated preprint. The material does not rely on that citation alone: F and G reprove (E.1). The same preprint family does **not** supply the power S²: its second drift constant is left unevaluated, and `reference/B` computes it.

## What I rechecked and how

Everything in the dependency chain above was read in full. I also ran three separate adversarial read-throughs with sub-agents (quantum input I–V; block step IV, IVa, VI–X against the O(3)/O(4) sources; classical reference A–G and the citations). Each was asked to break its part, and none reported a fatal or load-bearing gap. Items marked [R] below were checked by those readers and not repeated by me.

### Scripts and certificates of the material

In a copy under `./.tmp/run/material`: `python3 -B reproduce.py` gave `Completed 84 failed 0` in 3m41s, with every output equal to the saved one. This includes the four exact certificates `helix_certificate`, `helix_exact`, `helix_exponential`, `pinned_exact`. The scripts are diagnostics; only `pinned_exact` touches the chain (it confirms (B.3) in rational arithmetic at sides 4, 5, 6, 8).

### Interface of the complex action with the first step (I–V)

| Step | Check | Result |
|---|---|---|
| (I.3) parity identity | random spinors on a 6×5 torus | error ≤ 1.6e-14 for S = 1, 2, 3; error 2.0 for S = 1/2, 3/2, as required |
| I.1 contour change with Jacobian | exact two-sphere integration [R] | S=1: 6.23502339 against the trace 6.23502352; without the Jacobian it is visibly wrong |
| (II.1) 1/n structure | one bond, n = 1..14, orders 1–5 [R] | polynomial in 1/n of degree ≤ r+1, error ≤ 4e-12 |
| (II.4)–(II.7) Hessian | Riccati equations, identity for W, ‖WP‖, jets | residual ≤ 5.5e-10 and 4.4e-16; ‖WP‖ < 1 at every τ tried; K = 2τk² + ω²/(2τ) + … confirmed |
| (III.2)–(III.3), λ = 1 | L-BFGS search for spin fields minimising (change of real part)/(Dirichlet sum), 12×24 torus | worst violation 3.3e-3, 3.8e-4, 1.2e-5 at cutoff slope η = 0.6, 0.3, 0.15, so it vanishes with η as claimed |
| (III.2) with weights, quadratic part | smallest generalised eigenvalue of the weighted form, ramp length R up to 32 | violation ≈ −0.105/R (τ = 0.1) and ≈ −1.4/R (τ = 0.03) for weights varying in time; far smaller in space. It tends to 0 as claimed |
| (III.2) with weights, nonlinear | L-BFGS search on 4×8R tori, 38–53 starts for each of R = 2, 4, 8, 16 | worst violation −0.075, −0.049, −0.023, −0.0073, that is between −0.12/R and −0.19/R |
| (V.1) | by hand | derivative (2, −2M²) in units (M, 1/M) is (2M, −2M); the shift b_*−b enters as (1,1); mixed terms vanish by site reflection |
| (V.4) prism identity | by hand; 1200 random simplices [R] | exact, and each tetrahedron starts at order four |
| sizes in V.2 | by hand | b t⁶, t⁴, t²/b are all g⁴ times powers of log, hence o(g³) |
| (V.5) large-gradient cost | by hand | large edges gain b·u_*² = b^{1/3} against losses p²R²; the Taylor part costs b·u_*⁴ = b^{-1/3}; order-one terms cost a power of R against p² |

A dimerised chain (θ ≠ 0 mod 2π) is correctly **not** covered: (V.4) needs the area coefficients to change sign under a one-site translation. Half-odd-integer S fails exactly at (I.3). So the argument does not prove too much.

### Uniformity of the iteration (IV, VI–XI)

- **Free recursion:** after the first L×ML block the quantum symbol has the same jet |p|² as the square one. The next step contracts the difference by 12/L² to 19/L² at L = 8, 16 (`free.py`); [R] found a bounded L²-multiple up to L = 64.
- **(VII.4)–(VII.7):** the identity and the sign of every term were rederived by hand. Every core has an energy reserve c p² per primary, including cores with only outgoing bad edges.
- **(VIII.2), (VIII.4):** exact on a domain with adjacent holes to 1e-12 [R].
- **(IX.3):** the conditional Gaussian formula preserves the original law. Derivatives fall on a normalised density, so there is no factor C^{|I|}. The reassembly and its signs match (5.30) of the O(4) source.
- **Order counting in X.1–X.2:** orders one and three vanish by the π-rotation of the stabiliser, which is a proper rotation. Order four and higher cost g^{3.6}, below the cap g³.
- **(X.4):** gain L⁻³ per label at every output order 0–8, times L² anchors, gives C/L. No derivative is lost from step to step: differences stay at order seven, and only the change of the map on a fixed function uses the eighth derivative.
- **(XI.3):** the reference affine vector is zero because it is read off from the density itself.
- **(XI.7)–(XI.8):** I rederived the recursion with the weights g^{-14/5} and w^{-1}. The diagonal constants are below one uniformly in the layer, and the affine error is O(H^{-3/10}) times geometrically decaying quantities. The map (XI.8) sends the box to itself, is continuous, and its fixed point satisfies every step exactly. The order of choices (M, L, P₀, caps, H, m, then S) is not circular.
- **(XI.9)–(XI.10):** the terminal comparison uses a positive lower bound only on the classical integral. The margin is 2^{-10} against 1/200.

### From the rectangle to the gap (XII, XVIIa)

- (XII.2)–(XII.4) and the interpolation to all even lengths rederived. They use the full trace, so no symmetry sector is singled out.
- The two decompositions of D in (XII.2), q ≥ 0 and the interpolation inequality hold on exact spectra for S = 1/2 (rings up to 12) and S = 1 (rings up to 8) at 120 temperatures (`transfer.py`). These rings are too short to satisfy D ≤ 1/200, so (XII.4) itself was checked by hand only.
- N log L = πS − log S + O(1), hence log 2/β_0 ≍ S² e^{-πS}: rederived.
- (XVIIa.1)–(XVIIa.3) and the forward comparison rederived, including all numerical constants. The bound is on the liminf, which is the Δ(S) of the problem.

### Classical reference (A–G)

- **B, two-loop coefficient:** (B.5) and (B.6) rederived by hand from (B.3)–(B.4). FFT up to side 1024 gives slopes −0.477467 (target −3/(2π) = −0.477465) and −0.075996 (target −3/(4π²) = −0.075991), so α = −γ and κ = −γ/(2π). Integrating the recursion gives a length scale e^{2πb}/b at b = S/2, which is where the factor S² comes from.
- **C, D, E:** the bracketing, the replacement argument (D.4)–(D.7) and the choice m_K = L^{(1−z₀)K} were rederived. The error is m_K² ε_K = L^{(υ−2z₀)K} → 0. (D.6) was brute-forced on 300 random toy gases [R].
- **F.1:** E z² ≥ 1/(κ+3) tested on 3000 random zonal densities: smallest ratio 1.000005, so it holds and is sharp. 1/147 > 1/192. The final exponent is 3.99478π, below 4π − πu/2 = 3.99653π.
- **F.2–F.5, G:** compared line by line with the community note `o3decay.tex` [R]; (F.6), (F.9), (G.1)–(G.4) rederived; (F.1), (F.4), (F.7), (F.8) power-counted only.

### End-to-end consistency

- **Matching offset, derived independently** (rotor stiffness of the spin-wave ring against the one-loop classical cylinder): 0.55515889999889 at length 10⁵. The material's LVII states 1/2 + (log 2)/(4π) = 0.55515890003816.
- **Published gaps for S = 1–6** (`law.py`): Δ e^{πS}/S² is 9.50, 11.94, 13.80, 14.32, 13.3 ± 1.3, 12.8 ± 2.1, so it levels off. With S¹ in place of S² the same quantity keeps growing (9.5 to 77), and with S³ it keeps falling (9.5 to 2.1). For S = 1–4 the gaps are 0.618, 0.776, 0.897, 0.931 of the value predicted by the material's constant. This supports the law numerically; it is not part of the proof.

### Citations (sources opened; hashes match the material's `source_versions.txt`)

| Source | Used for | Says what is claimed? |
|---|---|---|
| O(3) continuum-limit preprint, Prop. 2.1(ii) | (E.1) | yes, same coupling normalisation, X(b) = C exp((4π−η)b) |
| same, Thm 5.1, Lemmas 5.6, 5.7 | step with signed activities | yes |
| same, Prop. 12.3, Lemmas 12.4, 13.4 | uniform admission, fixed square | yes |
| O(4) mass-bounds preprint, Lemma 5.5, (5.30), §6.1 | (X.4), IX.4, B | yes; §6.1 is for general dimension |
| community note `o3decay.tex` (repository bauerscr/nlsm), Prop. 3, Lemmas 7–13 | F, G.1 | yes; it gives two-point decay only, and the material does not claim more |
| Tasaki's expository note | XII | yes |

All four are unrefereed. An independent audit (Ursachi, Research Square rs-11440706, October 2026, Section 13) read parts of the O(3), O(4) and O(n) preprints and located no failure. It lists the pinned-square error terms as unverified there, which is the part F reproves. The community project that is rewriting the O(3) construction (bauerscr/nlsm) records no error in it either.

### Prior literature (freeze date 2026-12-24)

I found no earlier proof or claim of this law. Searched: arXiv API, web, GitHub (including the CertifiedGaps pull requests), the current index of the openai/math release, and the Physics Commons entry PC-90837. Zenodo's API refused access (HTTP 403), so Zenodo was only searched through a web search engine. The closest relative is a classical result: an unrefereed manuscript (SRestia/o3-lattice-mass, 20–21 December 2026) claims the sharp mass asymptotics of the square-lattice O(3) model, starting from the same preprints. It does not treat the spin chain.

## What was not checked

- `proof/12a`, `13`–`16`, `17`, `18`–`57`, apart from the constant in LVII. The claim does not need them. In particular I did not check the stronger statements in the material's NOTES: the bound for the infimum over all even rings (XIII), the existence of the limit constant (XXXI), and the results at all spins.
- The complete uniform summability of all marked and differentiated joint products in IX.2, and continuity in the highest smooth norm at the end of X.5: followed, not rewritten.
- The bookkeeping for winding records (IVa, X.5): read through only.
- (F.1), (F.4), (F.7), (F.8): compared with the source and power-counted, not reproved.
- The numerical tests of (III.2) use the action to first order in τ, or its exact quadratic part, on tori of at most a few hundred sites. They support the bound; they do not prove its uniformity.
- The cited preprints' own proofs, beyond the statements and lemmas used.
- Nothing was formalised. No numerical value of S_0, c or C was obtained.

## Reproducing my checks

Scripts and outputs are in `checks/`. `checks/mine` holds my own (`hess.py`, `parity.py`, `twoloop.py`, `free.py`, `offset.py`, `phys.py`, `initial.py`, `law.py`, `transfer.py`, `weighted.py`, `worst.py`, `worst2.py`, `worst3.py`); `checks/readers` holds those of the three readers. Each runs in about a minute with `python3 <name>.py`. Arguments: `weighted.py 0.1 t` (τ, axis), `worst2.py 0.5 1 50 u` (ρ, seed, seconds, unweighted or weighted) and `worst3.py 8 0.15 0.3 50 3` (R, η, threshold, seconds, seed). The `worst*.py` scripts need PyTorch, the others NumPy and SciPy.
