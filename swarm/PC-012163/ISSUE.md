# [PC-12163] Solution: Numerical fluid-shell stress decay and thin-shell GW spectra for strong transitions with relativistic bubble walls

### Problem

[PC-12163 · Gravitational waves from fluid shells around relativistic terminal bubble walls](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12163)

### Which open part does this address?

Addresses how post-collision fluid-shell evolution in depleted partner wakes and direct head-on collisions—contrasted with isolated shells in undisturbed ambient plasma—affects the fluid gravitational-wave spectrum and efficiency in a radial-superposition model, alongside 2D two-bubble checks. Full 3D multi-bubble hydrodynamics at α ≫ 1 and γ_w ≫ 10, coupled scalar walls, phase-dependent equation of state, cosmic expansion and turbulence remain open.

### Earlier submissions this builds on

None

### Result

For an ideal plasma with p = c_s²e in flat space (α = 1–100, γ_w up to 50, c_s² ∈ {1/3, 1/4}), 1D simulations separate post-collision partner-crossing histories from isolated shells in undisturbed plasma via the local column-stress decay exponent ξ(R) = 2 − d ln I_rr / d ln r_peak (I_rr = ∫r²T_rr dr) across common windows [1.05, 1.5], [1.5, 2.0], [2.0, 2.5], [2.5, 3.5] R_c. In depleted partner wakes (w_0 < w_+, c_s² = 1/3), free expansion re-accelerates shells and yields much gentler decay: at α = 20, γ_w = 50, ξ(R) rises as 1.945 → 2.094 → 2.191 → 2.352, and at α = 100 it stays near the bulk-flow value ξ = 2 (1.979 → 2.007 → 2.028 → 2.063). In direct head-on spherical collisions entering the partner wake (α = 3, 10, 20; clean outgoing-only separation v > 0, r ≥ max(0.4, t − 1)), I_out/I_1sh dips to 0.185–0.208 during initial stagnation, thermally re-expands to 1.042–1.084, and then decays at late-time ξ(R) closely matching the partner-wake runs (2.117 → 2.406 at α = 20). By contrast, an isolated shell in undisturbed ambient plasma (no collision partner) decays more steeply (2.227 → 2.790 at α = 20) and across α = 1–100 is monotonic only in [1.05, 1.5] (2.842 to 2.067) and non-monotonic in [2.5, 3.5] (2.569, 2.774, 2.838, 2.859, 2.790, 2.716, 2.418), collapsing onto a trans-relativistic dissipation peak around γ_peak ≈ 1.15–1.30. Feeding the post-collision histories into a paired high-resolution multi-bubble thin-shell Monte Carlo (Lβ = 16, n_Ω = 6000, 6 cube-face k directions, n_real = 45, fit ω = 2πf/β ∈ [0.03, 8.0]), the headline α = 20, γ_w = 50 partner-wake benchmark gives 100A = 6.97 ± 0.47 (stat) ± 0.70 (conv), a = 1.64 ± 0.10 ± 0.16, b = 2.44 ± 0.15 ± 0.37, c = 3.55 ± 0.53 ± 0.99, 2πf_p/β = 0.515 ± 0.024 ± 0.029, and integrated spectrum I[0.03, 8.0] = 0.1751 ± 0.0113 ± 0.0174. On identical bubble realizations, replacing isolated ambient α = 20 (I = 0.1493 ± 0.0182) by the partner wake raises I by +17.2% (+13.5σ, 3× larger than the +5.6% shift between ambient α = 20 and prescribed R^-3, v = 1). Against published bulk-flow R^-2, v = 1 (100A = 7.01 ± 0.84, I = 0.1856 ± 0.0218), wake α = 20 matches 100A within −0.6% (−1.6σ, not significant) and lowers I by −5.7% (−11.8σ) while shifting every shape parameter significantly (Δa = +0.535 ± 0.053, Δb = +0.323 ± 0.061, Δc = +1.40 ± 0.29, Δω_p = −0.046 ± 0.005); against R^-3, v = 1 (I = 0.1414), it raises I by +23.8% (+11.2σ) while Δc = +0.02 ± 0.16 is not significant. Ultra-strong wake α = 100 (100A = 6.98 ± 0.46 ± 0.69, a = 1.21 ± 0.06 ± 0.11, b = 2.18 ± 0.11 ± 0.31, c = 2.40 ± 0.30 ± 0.67, ω_p = 0.549 ± 0.027 ± 0.034, I = 0.1823 ± 0.0116 ± 0.0179) nearly reproduces R^-2, v = 1 (100A −0.5%, peak S_max −0.4% not significant, I −1.8%, small shape shifts Δa = +0.104, Δb = +0.065, Δc = +0.25, Δω_p = −0.011). Including the 1D head-on stagnation dip (separated outgoing collision + wake at α = 20) lowers I[0.03, 8.0] to 0.1245 ± 0.0085 ± 0.0108 (−28.9% vs. wake α = 20, −32.9% vs. R^-2, v = 1, −12.0% vs. R^-3, v = 1) and creates a non-BPL UV shoulder at ω ≳ 3 (χ²/dof = 6.05 vs. 0.74). High-resolution prescribed-law checks resolve earlier UV-shape discrepancies against arXiv:2208.11697 Table 1 while leaving an unresolved +16%–27% arithmetic-mean (+5.5%–11.5% geometric-mean) amplitude offset and mild shape offsets in ξ = 2, v = 1 (c) and ξ = 3, v = c_s (a). Separate 2D axisymmetric two-bubble runs (α = 1, 3, 5; γ_w = 3–8) peak at kR_c ≈ 4.8–5.7, against about 1.9 for a 1D radial envelope model.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, Numerical simulations of acoustically generated gravitational waves at a first order phase transition, arXiv:1704.05871, https://arxiv.org/abs/1704.05871
- R. Jinno, H. Seong, M. Takimoto, C. M. Um, Gravitational waves from first-order phase transitions: Ultra-supercooled transitions and the fate of relativistic shocks, arXiv:1905.00899, https://arxiv.org/abs/1905.00899
- D. Cutting, M. Hindmarsh, D. J. Weir, Vorticity, kinetic energy, and suppressed gravitational wave production in strong first order phase transitions, arXiv:1906.00480, https://arxiv.org/abs/1906.00480
- J. Ellis, M. Lewicki, J. M. No, V. Vaskonen, Gravitational wave energy budget in strongly supercooled phase transitions, arXiv:1910.13125, https://arxiv.org/abs/1910.13125
- M. Lewicki, V. Vaskonen, Gravitational waves from colliding vacuum bubbles in gauge theories, arXiv:2012.07826, https://arxiv.org/abs/2012.07826
- M. Lewicki, V. Vaskonen, Gravitational waves from bubble collisions and fluid motion in strongly supercooled phase transitions, arXiv:2208.11697, https://arxiv.org/abs/2208.11697
- C. Caprini et al. (LISA Cosmology Working Group), Gravitational waves from first-order phase transitions in LISA: reconstruction pipeline and physics interpretation, arXiv:2403.03723, https://arxiv.org/abs/2403.03723
- R. Jinno, T. Konstandin, H. Rubira, I. Stomberg, Higgsless simulations of cosmological phase transitions and gravitational waves, arXiv:2409.03651, https://arxiv.org/abs/2409.03651
- M. Hindmarsh et al., Gravitational waves from strong first order phase transitions, arXiv:2505.17824, https://arxiv.org/abs/2505.17824
