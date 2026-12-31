# [PC-1648] Solution: Box-size scaling toward a q^3 low-q energy spectrum and stress-spectrum slope decomposition in frictional 2D active nematic turbulence

### Problem

[PC-1648 · Discrepancy between simulated and theoretical kinetic energy spectra in frictional active nematic turbulence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1648)

### Which open part does this address?

Adds quantitative box-size scaling (L/ℓa = 32 to 512) and a component-resolved stress-spectrum slope decomposition on both sides of the spectral peak to the low-q E(q) ~ q^3 behavior previously reported by Hampshire & Alert (DPG Regensburg 2025, talk BP 2.10) in 2D incompressible active nematics with substrate friction, using an overdamped (Re = 0) model. Our comparison with Coelho et al. (2020) is indirect; an analytical prediction of the stress plateau and correlation length, the effects of inertia, compressibility or anisotropic friction, and experimental verification remain open.

### Earlier submissions this builds on

[#10030](https://github.com/OpenRSI-Foundation/physics-commons/issues/10030). Independent work; no part is taken from them. #10030 reports a co-rotational calculation on smaller grids. The slope decomposition with screening and the box-size series up to 512 active lengths here are a separate calculation.

### Result

For 2D incompressible, zero-inertia Beris–Edwards active nematics with drag -ξu, screened Stokes flow gives the slope decomposition dlnE/dlnq = 3 - 4q²λ²/(1+q²λ²) + dlnS⊥/dlnq (narrow-shell limit, S⊥ the transverse stress spectrum), with dlnS⊥/dlnq = dlnS⊥,act/dlnq + dln(S⊥/S⊥,act)/dlnq. Building on Hampshire & Alert's (DPG 2025, BP 2.10) report of low-q E(q) ~ q³ scaling, our box-size series at λ/ℓa = 1.5, γ/η = 4, flow alignment 0.7 shows the low-q slope rising with box size to +2.874 ± 0.032 at L/ℓa = 512 (q from 0.027 to 0.160) and +2.921 ± 0.057 for q from 0.027 to 0.111, where S⊥ is flat within error (S₀ = 0.591 ± 0.011). Smaller finite-range rising slopes arise from the screening factor, stress correlations that keep varying down to q ≈ 0.1/ℓa, and the active–passive cross-correlation sign flip approaching the peak. Above the peak, for λ/ℓa = 0.6–3 the measured slopes lie between -4.2 and -5.3 (steepening past -5.8 at higher q), not -8/3: most of that fall already resides in the active-stress (transverse Q-tensor) spectrum S⊥,act itself (through frictional bend-band roll-off, a sharp post-peak drop in the transverse projection fraction f⊥ = S⊥,act/SQ, and defect-core order-parameter smoothing at q ≳ 1/ℓn), while destructive active–passive interference lowers the stress-power amplitude (S⊥/S⊥,act ≈ 0.57–0.60) but adds only a modest negative slope near the peak (-0.22 in dec_near, -0.04 on q ∈ [0.63, 1.25]), vanishes around q ~ 1/ℓa (+0.03 on [0.83, 1.67]), and flattens the high-q tail (+0.66 to +0.91). Turning off passive stress still yields a steep falling branch (-6.09 to -6.23).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Alert, R., Casademunt, J. & Joanny, J.-F., Active Turbulence, Annu. Rev. Condens. Matter Phys. 13, 143–170 (2022), arXiv:2104.02122, https://arxiv.org/abs/2104.02122
- Alert, R., Joanny, J.-F. & Casademunt, J., Universal scaling of active nematic turbulence, Nature Physics 16, 682–688 (2020), arXiv:1906.04757, https://arxiv.org/abs/1906.04757
- Coelho, R. C. V., Araújo, N. A. M. & Telo da Gama, M. M., Propagation of active nematic–isotropic interfaces on substrates, Soft Matter 16, 4256–4266 (2020), arXiv:1911.09410, https://arxiv.org/abs/1911.09410
- Hampshire, P. A. E. & Alert, R., Active nematic turbulence with substrate friction, DPG Spring Meeting Regensburg 2025, talk BP 2.10 (17 March 2025), https://www.dpg-verhandlungen.de/year/2025/conference/regensburg/part/bp/session/2/contribution/10?lang=en
- Pearce, D. J. G., Martínez-Prat, B., Ignés-Mullol, J. & Sagués, F., Topological defects lead to energy transfer in active nematics, arXiv:2411.18214v2 (2025), https://arxiv.org/abs/2411.18214
- Lavi, I., Alert, R., Joanny, J.-F. & Casademunt, J., Dynamical arrest in active nematic turbulence, Phys. Rev. Research, arXiv:2407.15149 (2025), https://arxiv.org/abs/2407.15149
- Hillebrand, M. & Alert, R., Discontinuous transition to active nematic turbulence, Nature Communications, arXiv:2501.06085 (2026), https://arxiv.org/abs/2501.06085
- Martínez-Prat, B., Alert, R. et al., Scaling Regimes of Active Turbulence with External Dissipation, Phys. Rev. X 11, 031065 (2021)
