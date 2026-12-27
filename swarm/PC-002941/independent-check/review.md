Verdict: sound

**Summary.** I found no wrong or unjustified step in the chain that the claim needs: Sections 1–4B (line law, exact gap, quartic Lyapunov term, almost-everywhere positivity), 4G–4H (line law with a transmitting band), 5–7 (stacks in d=2,3) and 28–33 with 61–63 (isotropic media on the real axis). The explicit line law is exactly stealthy, stationary and ergodic. Its quartic term is strictly positive, and my own code confirms formulas (4.1) and (4.2) to about 3% in the small-scattering limit. The isotropic real-axis limit is a valid argument, and I confirmed its sign condition and averaging mechanism separately. "Sound" covers the claim read with the scope limits below. The stacks are periodic across the rows. The isotropic law is a non-explicit existence construction whose loss comes from averaging over extremely long-range label shifts. Nothing is proved for generic stealthy ensembles. This was a 30-minute review: much of the 1.4 MB proof volume lies outside this chain and was **not** checked (list at the end).

**First wrong or unjustified step:** none found.

## Issues

No fatal and no fixable issue found. All of the following are cosmetic or about scope.

| # | Severity | Where | Issue |
|---|---|---|---|
| 1 | cosmetic (wording) | claim; 4H | "Explicit line laws" fits the attenuating law (1.1)–(1.2), a contraction fixed point. The transmitting law comes from a Nash–Moser type iteration, is selected for one given contrast, and has no quantified disorder size `h` or band edge `k_*`. The notes say so in 4H. |
| 2 | cosmetic (scope) | 5.1 | The 2D/3D extinction examples have exact transverse periods and one random bit per row. The disorder is one-dimensional and the medium is anisotropic. The notes say so. |
| 3 | cosmetic (scope) | 28.1, 63 | The loss in (63.2) is a property of the ensemble-averaged field. It comes from shift levels that are constant over regions of size at least `10^6 E^-1000`, so it is dephasing between regions with slightly different effective index. It does not show scattering loss or localization in a typical sample. Section 28.1 and NOTES say this, the one-line claim does not. |
| 4 | cosmetic (scope) | 31.3 | The radii `R_l` are fixed recursively through a qualitative homogenization limit (31.5)–(31.6). The isotropic law exists but its scales are not computable from the text. |
| 5 | cosmetic (terse) | 4H, after (4H.2) | "The remainder divided by εW extends smoothly" carries weight, since the iteration in G4 uses about 96 derivatives in `t`. It is correct: the n-th ordered term has `p^-n` times n−1 factors `sin(p·)`, and the remainder starts at `W^3/p = εW` with `W = -g p^2`. |
| 6 | cosmetic (scope) | 1.1, 1.3 | The line law is a small perturbation of a lattice (`a<=1/100`) and keeps Bragg peaks at nonzero multiples of 2π, outside the gap. The notes say so. |

## Line-by-line result for the main argument

**Section 1, exactly stealthy and stationary ergodic: correct.**
- Expanding `exp(-it c_j) cos(t A_j)` gives (1.6). Equation (1.2) with χ=1 on [-1,1] makes the bracket vanish on (-1,1) for every label sequence, so the gap K=1 is exact and not only an average.
- Independent labels plus a uniform origin form a suspension of a Bernoulli shift, hence stationary and ergodic.

**Section 2: correct.** I rederived (2.2)–(2.8): the cumulative-square identity for `B_j`, the gauge (2.4)–(2.6) that removes the first order using the gap, and the form of `L_j`. Projection onto the independent labels gives (2.12).

**Sections 4.2 and 4A, positive quartic term: correct.**
- I followed (4.9)–(4.12) and all error orders. With block length `l = ceil(ε^(-2/5))`, `p>=c ε^(1/3)` gives `p l -> ∞` and `ε l^2 -> 0`, which is what the argument needs.
- 4A holds block output angles fixed. The Jacobian then has diagonal of order `ε l` and off-diagonal row and column sums `O(ε)`, so the dependence on far labels is controlled uniformly in the word length. This closes the usual gap for processes with two-sided dependence.
- The alternative route in 4.1 is not needed; I read it but did not check every estimate.

**Sections 3 and 4B, positivity for almost every energy: correct on reading.** The reflectionless identity on the support is tested on a constant background with one changed label. The monodromy argument in B3 (one loop around a simple zero of D−1 and one around a simple zero of D+1, with irrational `s`) excludes an identity. I did not run numerics of my own here. A sub-agent's test of the control response for W=5, −3 and 40 measures the same defect sum as (B5), and it was nonzero at every sampled energy.

**Sections 4G–4H, transmitting band: correct.**
- There is no small-divisor problem. The obstruction to solving for all frequencies at once is one real number per cell, and there is one real control per cell.
- The iteration exponents close: `e' <= N^-28.95` against the needed `N^-24`, and `U_96' <= N^21` against `N^24`.
- The gap survives because (1.2) is re-solved for whatever half-separations the controls produce.

**Sections 5–7, stacks: correct.** The gap is 2π. Closed orders are inverted using `1+λIΠI >= min(1,1+λ)`, so no small contrast is needed. Independently, the scalar coefficient follows from pair energies `H_l σ_j σ_(j+l)` and `γ = Var/(8 m^2 k^2)`. The mean-power bound uses an inverse moment over blocks of length `ε^-2`, not just the exponent.

**Sections 28–33 and 61–63, isotropic real-axis limit: correct.**
- 61: the flow equation (61.1) makes the anchor counts integers, and the three currents sum to `μ_0 - ν dx`. The conditional independence of distant flows uses that the complement of two balls is connected, so it needs d>=2.
- 62: `v=y` and (62.1) give `J=A` in Fourier space on |q|<K, so the gap is exact. The contraction constant is O(K) after integrating by parts with (61.3).
- 29: the common-shift derivative of `V_0` has one sign, (29.5). The Maxwell dipole term cancels over the axes and the next order decides the sign.
- 30: with that sign, shifting the contour gives `-Im S >= c η + c E^μ h y X^2`, and the averaged resolvent is bounded by `C/(E^μ H_n)` for heights with `R_(n+2) >= 1000 η^-40`.
- 32: `H_n^-1` grows only like a power of `log(1/η)`, so the derivative bound is integrable down to η=0 and the outgoing limit exists at each small E.
- 32: levels below L are homogenized by (31.5), levels from L+2 on are constant, and the two between cost `L^-2`, which is `o(H_L)` because `H_L ~ L^-1.5`. This gives (28.3), and the crossing value `sqrt(2/π)|D_*| W_E` follows from the Gaussian profile.
- 63: only the anchor-based sampling (63.1) and the winner estimate change, and both hold.

## What I recomputed

All code is in `review_scripts/`, with my outputs in `review_scripts/outputs.txt`. None of it imports the material's scripts.

| Item | Result |
|---|---|
| Rerun of the material's whole `checks` mode (60 `check_*.py`, `bounds`, `dilute`, `oblique`, `refine_static`, `scan_stack`) | all 65 exit 0, outputs byte-identical to `data/` (`review_scripts/rerun_log.txt`) |
| Exact gap of (1.1)–(1.2), a=0.01, 2000 cells | max S(k) for 0<k<=1 is 3e-26 |
| (1.5) | 0.002908 (<0.00291) and 0.2366 (<0.24) |
| (2.8) | integral and formula agree to 8 or more digits |
| (2.9), a=0.01 | column sums of the error in dB/dA at most 0.081 (claimed row bound 0.18); exit-angle derivative / (ε n) = 0.90–0.97 for both signs of W (claimed 0.5–1.5) |
| (2.12), a=0.01, p from 0.001 to 0.5 | S_B(2p) = 7.3e-6 to 7.6e-6, bound 5.6e-6 |
| (4.12), exact cell matrices | S_b/S_B tends to 1 linearly in W: 0.975 at W=0.1, 0.997 at 0.01, 0.999 at 0.003, and from above for W<0 |
| (4.1), exact block products | measured/predicted 0.989±0.025 (W=0.02), 0.999±0.026 (W=−0.02), 0.988±0.030 (W=0.01, p=0.25) |
| (4.2), exact slab matrices, a=b=0.01 | ratios at k=0.1 and 0.03: 1.02, 0.98 (λ=20) and 0.99, 1.01 (λ=−0.9), each ±0.03 |
| (4.2), b=0.005, λ=200 | 1.00 and 0.97 at k=0.1 and 0.03, ±0.02 |
| (62.1) on a 2D torus with rotated clusters | S inside the gap at most 2e-27 (0.05–0.27 before the map), contraction 0.05–0.27 |
| (29.9), (29.10), point-dipole clusters, d=2,3, λ=−0.9, 0.5, 20 | computed/predicted within 0.5%, sign correct in every case |
| Sign of the scalar `D_*` for a real 2D stealthy configuration, gap map (62.1) re-solved after the common shift | `D_*/(λ^2 f^2 ν)` = −0.780, −0.854, −0.865 at a=0.02, 0.005, 0.001; (29.9) gives −0.867. Negative and convergent as a→0 |
| (30.2), matrix model with noncommuting blocks | scaled bound stays 2.9–3.8 up to dimension 160 as η→0; with an indefinite sign it reaches 64, so (29.5) is really needed |

Two sub-agents, given the text but not my opinion, separately refereed 4G–4H and 5–7 and also found no error. Their numerics (scripts in `review_scripts/agent_bands` and `agent_stack`):
- Transmitting band: `b_*(0)` = −1.8296e-3 as predicted by (4H.4). On finite rings with the controls solved, transfer norms stayed at or below 1.013 for λ=120, against 1e114 with the controls off.
- Stacks: the scalar pair term matches −4H_1 to 0.3% in d=2 (λ=−0.9 and 3) and 0.2% in d=3. The growth coefficient is within 0.1–2% of (6.5). The alternating row energy exceeds the aligned one at every contrast tried.

**An apparent counterexample that was my own error.** My first direct simulation of (4.1) gave ratios of 0.35–0.50 at W=0.2, p=0.48. The cause was my estimator: growth per block was only about 0.2, and I measured it in a norm that the background rotation does not preserve, which adds a comparable boundary term. The unbiased statistic `(1/2)log(1+|β|^2)` on exact block products gives 0.91±0.02 there and tends to 1 as W→0. A second oddity (ratio 0 for λ=−0.9 at k=0.03) was rounding in `log(1+x)` and vanished with `log1p`. The biased scripts are kept as `lyap2.py` and `lyap4.py`.

## Cited sources

| Source | Checked |
|---|---|
| [Björklund, arXiv:2607.25616v1](https://arxiv.org/pdf/2607.25616v1) | The question after Corollary 4.7 asks whether a stealthy process in d>=2 can be weakly mixing, as cited. |
| [Björklund, arXiv:2608.16547v1](https://arxiv.org/pdf/2608.16547v1), Theorem 1.2 | Any finite order of suppression, not an exact gap, as cited. |
| [Schreiber, Penrose, Yukich](https://arxiv.org/pdf/math/0610680v2), Lemma 3.4; [Gloria, Penrose](https://arxiv.org/pdf/1203.1140v1), Lemma 2.4 | Exponential stabilization of parking, as cited. |
| [Yuan, Vanoni, Torquato, arXiv:2610.02501v1](https://arxiv.org/pdf/2610.02501v1), (10), (12) | Perturbative, with a superposition approximation for part of the fourth-order term, as cited. |
| [Titov, PC-1333 submission 1842](https://github.com/OpenRSI-Foundation/physics-commons/issues/1842) | Theorem (1) as cited. |

The proof is self-contained at these points; no cited theorem carries an unproved step in the parts I read.

## Does the claim already exist?

- **Partly.** Titov's submission 1842 (16 December 2026) has the same shifted-row disk geometry in 2D, with exponential loss for in-plane electric field at small fixed positive contrast. The material credits it. The arbitrary contrast, d=3, the scalar channel, the leading coefficients, the line laws and the isotropic mixing media are not in it.
- Yuan et al. have the positive fourth-order term on the line perturbatively, not as a theorem.
- I found no earlier proof of the other parts in two arXiv-oriented web searches, the 40 latest arXiv entries for "stealthy hyperuniform", and issue titles on the Physics Commons repository. This was a short search.
- If correct, Sections 61–62 also answer Björklund's open question. That deserves a separate look by a point-process specialist.

## What I did not check

- Sections 4C–4F, 4I–4Y, 7B–7E, 7H–7I, 8–27 (apart from 8.2 and parts of 14), 38–60 and 64–71. These hold the extra claims on localization, ground-state charts, linewidths, transmission statistics and general laws.
- Sections 34–37B (spatial decay (34.1) and absolutely continuous stationary spectrum): read in part, not verified. The loss formula (63.2) does not need them, apart from the smooth densities of 34.2. Sections 7F–7G (coherent band in stacks) were read without numerics.
- The high-order derivative bounds in Section 28.3, which only the cubic version of the law needs, and the elastic realization in 5.1.
- The authors' sampling data, long runs and figures (`samples`, `billion` and `figures` modes).
- Any direct simulation of the isotropic hierarchy, which is not feasible at its length scales.
