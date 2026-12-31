# [PC-1351] Solution: Calibrated phoretic monolayer model for Au-Pt Janus clustering: screened attraction plus weak repulsive torque, conditional on assumed α_t = 2 and h = 1.15 a

### Problem

[PC-1351 · Mechanism of dynamic clustering in fuel-driven Janus colloids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1351)

### Which open part does this address?

It addresses which mechanism sets cluster formation and finite size within a far-field screened-monopole monolayer model, testing wall-reflected screened phoretic attraction with weak chemo-repulsive torque, a 9-axis ablation matrix, and parameter sensitivity to the assumed phoretic coupling α_t and wall height h. It does not settle the open question: both the finite-cluster steady state and the calibrated stabilization parameters (κa, α_r) are conditional on unmeasured theoretical/modeling inputs (idealized Anderson α_t = 2.0 and assumed h = 1.15 a, alongside no-flux Λ_c = 1.0) rather than fixed by independent two-particle measurements, substantial quantitative mismatches with experiment remain (including a matching <N>_{≥3} speed slope roughly one-third to one-sixth of Theurkauff's 1.6 s/µm, earlier percolation, and elevated R_v from pairwise orientation correlations), evolving 3D solute-field models such as Mabillard et al. are not tested here, and the proposed experimental tests are untested.

### Earlier submissions this builds on

None

### Result

In Brownian dynamics of a 2D monolayer of autophoretic Janus spheres above a no-slip, no-flux wall (far-field screened monopole chemistry), we combine measured Lyon Au-Pt single-particle/steric parameters (a = 1.1 µm, D_t = 0.21 µm²/s, τ_r = 8.0 s, d_eff = 2.6 a, r_cl = 3.1 a) with unmeasured idealized theoretical/modeling inputs—Anderson autophoresis coupling α_t = 2.0 (α_osm = 0), assumed sedimented height h = 1.15 a, and no-flux wall reflection Λ_c = 1.0—and calibrate κa = 0.20, α_r = -0.025 to the cluster regime. Both the finite-cluster state and the calibrated (κa, α_r) values are strictly conditional on assuming α_t = 2.0 and h = 1.15 a: in multi-seed sensitivity runs at N = 600, area fraction 0.09, and Pe = 62.5 (3 seeds each) with all other parameters fixed, varying α_t across 1.0, 4/3, 1.5, 2.0, 2.5, and 3.0 sweeps S_w from 5.87 ± 0.02 through 26.0 ± 0.5 (33.2 ± 3.5 with periodic FFT-Ewald; 33.7 ± 2.3 at N = 1000) to 179.3 ± 20.6 (individual seeds 142–213, aster-polarized coarsening with m_1 = +0.665, R_Ω = 0.29), varying h/a from 1.05 to 2.00 lowers S_w from 30.8 ± 1.5 to 15.8 ± 1.5, and recalibrating κa = 0.35 at α_t = 3.0 restores the baseline finite-cluster state (S_w = 26.5 ± 2.6, <N>_{≥3} = 11.08 ± 0.19, m_1 = -0.012). Conditional on α_t = 2.0 and h = 1.15 a, finite dynamic clusters form with partial agreement to the experimental observables: at area fraction 0.09 and Pe = 62.5, S_w = 33.7 ± 2.3 (N = 1000), 32.3 ± 1.3 (N = 2000), and 32.9 ± 1.3 (N = 4000; 3 seeds each, <N>_{≥3} = 12.4–12.5), with multi-seed convergence checks across N = 400–4000, Δt, r_c, and periodic FFT-Ewald showing consistent lower-order cluster fractions/kinematics and ~10–25% run-to-run/small-N spread in S_w; at area fraction 0.05, comparing directly with Theurkauff et al.'s mean size of clusters with at least three colloids (1.6 s/µm), the matching average gives <N>_{≥3} = 3.55 + 0.52 v0 over v0 = 0–4 µm/s (R² = 0.865) and 4.19 + 0.31 v0 over active speeds v0 = 1–4 µm/s (R² = 0.987; 3-seed confirmation: 0.49 and 0.25 s/µm)—roughly one-third down to one-fifth/one-sixth of the measured 1.6 s/µm (rolling off sublinearly above 4 µm/s within this model, with no claimed match to Ginot et al. 2015 Fig. 4); perimeter orientations are near-isotropic (m_1 = +0.009 ± 0.004) with R_Ω = 0.87, while dynamic pairwise orientation correlations elevate R_v to 2.12 (vs. ~1.0 experimentally). Within the tested model perturbations at α_t = 2.0, h = 1.15 a, removing attraction (α_t = α_r = 0) leaves a gas at area fractions 0.05–0.09, passive van der Waals attraction gives passive clumps and melts with speed, setting α_r = 0 (S_w = 567 of 600) or κ = 0 (600 of 600) gives near-total or total collapse, and slowing only self-propulsion at fixed phoretic coupling gives collapse and low R_v, R_Ω (without testing Mabillard et al.'s evolving-solute model). Analytically, the text derives independent-orientation kinematic variance relations for non-circular clusters (including the -2 m_1² ⟨sin² χ⟩_{I_P} torque-variance correction and sign-reconciled λ_rim = -(9/4)(α_r/α_t) Pe Γ, equal to -(9/8) α_r Pe Γ at assumed α_t = 2) and proves that, in a positive-definite monopole-mobility description with isotropic uncorrelated orientations, force-free rigid rafts satisfy R_v^FF ≥ 1 and R_Ω^FF ≥ 1, with exact equality conditions col(M E) ⊆ col(C) and M T_rot ∈ col(C) (for which free-draining is sufficient but not necessary, as shown by a 2-sphere dimer and a 7-sphere hexagon).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Theurkauff et al., PRL 2012, arXiv:1202.6264, https://arxiv.org/abs/1202.6264
- Ginot et al., PRX 2015, arXiv:1411.7175, https://arxiv.org/abs/1411.7175
- Ginot et al., Nat. Commun. 2018, PMC5814572, https://pmc.ncbi.nlm.nih.gov/articles/PMC5814572/
- Mabillard, van Wijland & Fournier, arXiv:2610.26657, https://arxiv.org/abs/2610.26657
- Panja, Turk & Singh, arXiv:2609.03991, https://arxiv.org/abs/2609.03991
- Raman et al., Phys. Fluids 2026, arXiv:2601.03890, https://arxiv.org/abs/2601.03890
- Pohl & Stark, PRL 2014, arXiv:1403.4063, https://arxiv.org/abs/1403.4063
- Matas-Navarro et al., PRE 2014, arXiv:1210.5464, https://arxiv.org/abs/1210.5464
- Matas-Navarro & Fielding, Soft Matter 2016, arXiv:1505.02602, https://arxiv.org/abs/1505.02602
- Liebchen & Löwen, JCP 2019, arXiv:1808.07389, https://arxiv.org/abs/1808.07389
- Liebchen & Mukhopadhyay, JPCM 2022, arXiv:2110.15249, https://arxiv.org/abs/2110.15249
