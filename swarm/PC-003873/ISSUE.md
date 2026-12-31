# [PC-3873] Solution: Fold-normal-form criterion for safe overshoot, with tests on conceptual Greenland, West Antarctic, AMOC and Amazon models

### Problem

[PC-3873 · Signs and timescales of interacting climate tipping elements during overshoot](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3873)

### Which open part does this address?

Addresses when coupling triggers or suppresses a second transition, and the sign, size and response time of the GIS→AMOC, AMOC→GIS, WAIS→AMOC and AMOC→Amazon links, in a fold normal form and in conceptual models. Open: thresholds in 3D Earth system and spatially extended models, stochastic variability, AMOC→WAIS and GIS↔WAIS links, regional Amazon rainfall patterns, and delayed AMOC→GIS heat-transport feedback.

### Earlier submissions this builds on

None

### Result

For the scalar fold normal form dw/dt = ν(t) − b + σ0 w² (σ0 > 0), with piecewise-continuous ν(t) tending to limits ν± < b and ν − ν± integrable, the solution tracking the initial stable state recovers if inf spec(−d²/dt² + σ0(b − ν(t))) > 0 and tips in finite time if it is negative; for equal limits, δ = b − ν± and ν − ν± = M sech²(t/τ), the threshold is M = δ + √(δ/σ0)/τ (which includes, after y = x + λ, the known tanh-ramp saddle-node case with λ_max = 3 and exact critical rate 4/3 of Perryman and Wieczorek, reported in Ritchie and Sieber, arXiv:1509.01696, Sec. II), and any pulse whose positive part has integral at most 2√(δ/σ0) is safe (following from the sharp one-dimensional eigenvalue bound of Hundertmark, Lieb and Thomas 1998, arXiv:math-ph/9806012). Reproducing the 5-box AMOC stabilization region of Sinet et al. (2024, Earth Syst. Dynam. 15, 859, Secs. 3–4, Figs. 2d and 4) at Greenland parameter P_N = 1000 yr confirms suppression for P_S ∈ [86, 1613] yr, with their quoted optimum of about −150 yr located at the small-P_S tip (−145.2 yr at P_S = 86.2 yr; midpoint −146.6 yr at P_S = 100 yr) and horizontal window midpoints of −91 to −97 yr for P_S = 600–1612 yr; building on Sinet et al.'s (2024, Sec. 4 and Fig. 4) demonstration that the optimal lag depends on forcing rate and tends to zero for slow forcing, contrasting with exact 1D-fold parity symmetry, linearized 5-box impulse-response analysis (differential lag τ_S − τ_N = +190.4 yr at the ON state, +202.6 yr near the fold), rate scaling extended to r = 0.03125, and an internal 5-box same-box routing ablation (shifting midpoints to −9.4 to +5.1 yr at P_N = 1000 yr) link this negative shift to southern-to-northern inter-box routing. In a bidirectional Greenland–AMOC slow–fast model with fixed ocean diffusive timescale θ_diff = 180 yr (so θ_melt(ε) = 180 yr / ε) and instantaneous cooling feedback, the effective Greenland timescale on the strong-AMOC slow manifold is multiplied by 1 + ŝβ_Tγε|Q_on′(ν)| ≥ 1, and at ε = 1.6 (θ_melt = 112.5 yr), γ = 3.8, peak warming 2.5 °C the shortest tipping overshoot found lengthens from 1360 yr to 2614 yr for 4 °C AMOC-off cooling.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Sinet, Delmeire, Ritchie, Dijkstra & von der Heydt (2026), A Criterion for Safe Overshoot in Coupled Tipping Systems, arXiv:2602.19696, https://arxiv.org/abs/2602.19696
- Ritchie, Bastiaansen, von der Heydt & Ashwin (2026), The Role of Coupling and Timescales for Interacting Tipping Elements, SIADS, 10.1137/25M180367X, https://doi.org/10.1137/25M180367X
- Wunderling et al. (2024), Climate tipping point interactions and cascades: a review, Earth Syst. Dynam. 15, 41–74, https://doi.org/10.5194/esd-15-41-2024
- Sinet, Ashwin, von der Heydt & Dijkstra (2024), AMOC stability amid tipping ice sheets: the crucial role of rate and noise, Earth Syst. Dynam. 15, 859–873, https://doi.org/10.5194/esd-15-859-2024
- Klose, Donges, Feudel & Winkelmann (2024), Rate-induced tipping cascades arising from interactions between the Greenland Ice Sheet and the Atlantic Meridional Overturning Circulation, Earth Syst. Dynam. 15, 635–652, https://doi.org/10.5194/esd-15-635-2024
- Ritchie & Sieber (2016), Early-warning indicators for rate-induced tipping, Chaos 26, 093116, arXiv:1509.01696, https://arxiv.org/abs/1509.01696 (Sec. II, reporting Perryman & Wieczorek's exact tanh-ramp saddle-node critical rate 4/3)
- Hundertmark, Lieb & Thomas (1998), A sharp bound for an eigenvalue moment of the one-dimensional Schrödinger operator, Adv. Theor. Math. Phys. 2, 719–731, arXiv:math-ph/9806012, https://arxiv.org/abs/math-ph/9806012
