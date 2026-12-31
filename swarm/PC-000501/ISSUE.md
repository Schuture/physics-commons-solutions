# [PC-501] Solution: Lumped contact-patch model of ice friction with premelting, pressure melting, shear amorphization and frictional heating

### Problem

[PC-501 · Mechanisms and regime dependence of low sliding friction on ice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-501)

### Which open part does this address?

Addresses how premelting, pressure effects, shear amorphization, and sliding-generated heat set the lubricating layer and friction as temperature, load, speed and slider material vary, within one approximate, First-Law energy-conserving model. Still open are macroscale validation of shear-amorphization kinetics and enthalpy beyond nanoscale MD sliding distances, first-principles pressure- and temperature-dependent wall slip, spatially resolved film flow, ice-debris/slush rheology, capillary-bridge drag, multi-scale roughness, and porous snow, rubber or saline layers.

### Earlier submissions this builds on

None

### Result

For rigid sliders on ice Ih (p ≤ 210 MPa), assuming a uniform film over the contact patch and several imported or phenomenological closure parameters, a coupled First-Law energy-conserving film-mass, thermal and rheology model—including the phase-change enthalpy L_am = L_f of the amorphized material swept out of the contact and a First-Law energetic ceiling on mechanical amorphization—yields finite high-speed friction minima for glass on ice pebbles (R_p = 0.5 mm, Geometry B): exact minima at −10 °C (v_min = 22.97 m/s, μ = 0.00591 in the Stefan regime past v_onset = 16.24 m/s; 23.53 m/s on a 200-point grid), −4 °C (v_min = 6.82 m/s, μ = 0.00397 in the sub-melting regime below v_onset = 8.39 m/s; 6.78 m/s on a 200-point grid), and −2 °C (v_min = 1.39 m/s, μ = 0.00187 in the sub-melting regime below v_onset = 4.41 m/s). Including L_am = L_f removes the unbudgeted-power violation (19.3%, 50.6%, and 166.6% of friction power at the unbudgeted −10, −4, and −2 °C minima) and eliminates onset locking: instead, a smooth crossover temperature T_c* (−5.13 °C where the right-hand onset film slope y_on = dln h/dln v = 1 / −5.40 °C where left slope = 0 in Geometry B; −5.99 °C / −6.26 °C in Geometry A) separates a colder Stefan-regime minimum (v_min > v_onset) from a warmer sub-melting minimum (v_min < v_onset) set by falling conductive loss against rising swept-out amorphization enthalpy. Onset locking reappears only when Stefan melting is disabled (include_latent=False, locking v_min = v_onset below T_c*, e.g. 16.24 m/s at −10 °C, while leaving the −4 and −2 °C sub-melting minima unchanged) or for reduced L_am < L_f (locking on [−6.95, −3.12] °C at L_am/L_f = 0.5 and [−7.93, −2.22] °C at 0.25). Because L_am = L_f cancels amorphization identically in the Stefan regime, full UKTH, nanoscale thickness-saturated (w_sat ∈ [4, 30] nm) or stress-gated (τ_am ∈ [1, 5] MPa) closures preserving Atila's nanoscale MD, and include_amorph=False all yield identical minima at −10 °C (22.97 m/s, μ = 0.00591) and agree within 3.4% in v_min (≤ 0.7% in μ_min) at −4 °C (6.82–7.05 m/s) and −2 °C (1.39–1.40 m/s)—leaving macroscale minima insensitive to extrapolating Atila et al.'s square-root law from nanoscale MD distances (d ≤ 200–230 nm) to a 1 mm contact (qualitatively confirmed in a coupled 1D spatial ODE, while nanoscale cutoffs lower v_onset and move the −4 and −2 °C minima back into Stefan melting; adding Kirchhoff + incoming sensible enthalpy shifts minima by ≤ 1.3% over −10 to −2 °C). Without amorphization (include_amorph=False), the minimum is detached past melting onset in the Stefan regime at every tested temperature from −30 °C to −2 °C in both geometries (e.g. Geometry B: v_onset = 0.84 m/s vs. v_min = 7.05 m/s at −4 °C; 1.83 vs. 22.97 m/s at −10 °C; 0.28 vs. 1.40 m/s at −2 °C). Stefan latent-heat melting restores energy balance above onset and softens the high-speed rise from linear fixed-film shear (μ ∝ v) to the classical Oksanen–Keinonen (1982) v^(1/2) meltwater upturn, while adding continuous sub-melting entry (removing the low-speed μ → ∞ divergence), downward v_min shifts from Clausius–Clapeyron depression and Reynolds squeeze-out, and pressure-dependent squeeze-out (σ_f ∝ p^(1/4) v^(1/2) for squeeze-to-advection ratio S ≫ 1). In the sub-melting regime with wetted area equal to real contact area and fixed slider volumetric heat capacity, ∂ln μ/∂ln κ_s = [χ_T/(1+χ_T,net)] ∂ln α_tot/∂ln κ_s (reducing to χ_T/(1+χ_T) when swept phase enthalpy Q_phase ≪ conductive loss Q_cond), with χ_T = −((T−T0)/σ_f) ∂σ_f/∂T, χ_T,net = −((T−T0)/q_net) ∂q_net/∂T, κ_s the slider conductivity and α_tot the total heat-loss conductance. In literature-parameterized consistency checks (not out-of-sample tests), reusing Baran and MacDowell's (2024) fitted confinement/Eyring parameters (f = 2.10, τ0/T = 9.13×10^4 Pa/K) with wall-slip coefficients anchored on 4 states gives R²_log = 0.8837 (simulated film thickness) and 0.8486 (model equilibrium thickness) on the remaining 16 molecular-dynamics states (vs. 0.0352 and −0.4481 for a bulk Newtonian baseline without their 2024 fit), and reusing Bore et al.'s (2026) 59 MPa, exponent 0.61 low-speed law and heat balance gives sub-melting R²_log = 0.9084 without Clausius–Clapeyron (0.7892 with it).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- D. C. B. Evans, J. F. Nye, and K. J. Cheeseman, The kinetic friction of ice, Proc. R. Soc. A 347, 493–512 (1976), https://doi.org/10.1098/rspa.1976.0013
- P. Oksanen and J. Keinonen, The mechanism of friction of ice, Wear 78(3), 315–324 (1982), https://doi.org/10.1016/0043-1648(82)90242-3
- Y. P. Handa, O. Mishima, and E. Whalley, High-density amorphous ice. III. Thermal properties, J. Chem. Phys. 84, 2766–2770 (1986), https://doi.org/10.1063/1.450301
- N. Maeno and M. Arakawa, Adhesion shear theory of ice friction at low sliding velocities, combined with ice sintering, J. Appl. Phys. 95(1), 134–139 (2004), https://doi.org/10.1063/1.1633654
- A.-M. Kietzig, S. G. Hatzikiriakos, and P. Englezos, Physics of ice friction, J. Appl. Phys. 107(8), 081101 (2010), https://doi.org/10.1063/1.3340792
- A.-M. Kietzig, S. G. Hatzikiriakos, and P. Englezos, Ice friction: the effect of thermal conductivity, J. Glaciol. 56(197), 473–479 (2010), https://doi.org/10.3189/002214310792447752
- L. Makkonen and M. Tikanmäki, Modeling the friction of ice, Cold Reg. Sci. Technol. 102, 84–93 (2014), https://doi.org/10.1016/j.coldregions.2014.03.002
- L. Canale et al., Nanorheology of interfacial water during ice gliding, Phys. Rev. X 9, 041025 (2019), arXiv:1907.01316, https://arxiv.org/abs/1907.01316
- R. W. Liefferink, F.-C. Hsia, B. Weber, and D. Bonn, Friction on ice: How temperature, pressure, and speed control the slipperiness of ice, Phys. Rev. X 11, 011025 (2021), https://doi.org/10.1103/PhysRevX.11.011025
- Ł. Baran, P. Llombart, W. Rżysko, and L. G. MacDowell, Ice friction at the nanoscale, PNAS 119(49), e2209545119 (2022), arXiv:2206.01313, https://arxiv.org/abs/2206.01313
- Ł. Baran and L. G. MacDowell, Confinement-enhanced viscosity vs. shear thinning in lubricated ice friction, J. Chem. Phys. 160, 056101 (2024), arXiv:2402.04700, https://arxiv.org/abs/2402.04700
- A. Atila, S. V. Sukhomlinov, and M. H. Müser, Cold self-lubrication of sliding ice, Phys. Rev. Lett. 135, 066204 (2025), arXiv:2402.10843, https://arxiv.org/abs/2402.10843
- Ł. Baran, P. Llombart, and L. G. MacDowell, Understanding interfacial ice premelting: Structure, adhesion, and nucleation, J. Phys. Chem. C (2025), arXiv:2410.21893, https://arxiv.org/abs/2410.21893
- L. G. MacDowell, The key physics of ice premelting, J. Chem. Phys. Perspective (2026), arXiv:2509.13221, https://arxiv.org/abs/2509.13221
- S. L. Bore, B. N. J. Persson, and H. A. Sveinsson, Why ice is so slippery, Phys. Rev. Lett. (Nov 2026), doi:10.1103/9wv5-ypdm, arXiv:2603.11539, https://arxiv.org/abs/2603.11539
