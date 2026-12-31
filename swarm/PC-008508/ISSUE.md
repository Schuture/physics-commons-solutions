# [PC-8508] Solution: Linearized Hydro+/Model H critical and non-critical baryon correlations through freeze-out for three benchmark critical points

### Problem

[PC-8508 · Real-time evolution of the critical baryon correlation through freeze-out](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8508)

### Which open part does this address?

It addresses the real-time equal- and unequal-time critical baryon correlator (separated from the non-critical baseline) through freeze-out and its comparison with equilibrium, within a linearized model with assumed critical points, initial conditions, mapping, and transport coefficients. Nonlinear mode coupling, non-Gaussian cumulants, a 3+1D event-by-event viscous background, hadronic-stage effects, and QCD-calibrated transport and mapping parameters remain open.

### Earlier submissions this builds on

None

### Result

Numerically, for linearized fluctuating 4x4 Hydro+/Model H on Bjorken 0+1D flow with a lattice-QCD plus mapped 3D Ising equation of state, initialized in local equilibrium at tau_i = 1.0 fm with T_i = 110, 120, and 160 MeV (along s/n = 6.95, 7.70, and 11.15) for assumed critical points (T, μB) = (89.93, 600), (107.00, 635), and (115.98, 500) MeV (D0 = 0.5 fm, freeze-out Delta T_f = 6 MeV below crossover, rapidity acceptance y_max = 1), the acceptance-integrated total baryon variance ratios to equilibrium are 0.342, 0.490, and 0.230, closely tracking the non-critical baseline ratios (0.322, 0.490, and 0.202). Coupled non-conserved Model A on the same trajectories already gives higher non-critical baselines (0.753, 0.627, and 0.786 for Γ0 = 1 fm^-1; 0.820, 0.890, and 0.809 for Γ0 = 8 fm^-1) than full ratios (0.582, 0.509, and 0.631; 0.804, 0.651, and 0.802). Thus total suppression below equilibrium, the total Model H versus Model A gap, and strong initial-temperature dependence (lowering T_i to 100, 114, and 130 MeV moves Model H total ratios to 0.622, 0.884, and 0.473 alongside non-critical 0.575, 0.871, and 0.416) are primarily non-critical baryon-conservation and Bjorken-expansion effects rather than critical slowing down alone. Separating the coupled critical contribution I_crit = I_full - I_nc and comparing with a constant-D0 no-slowing-down control (replacing the Kawasaki diffusivity factor multiplying the singular susceptibility in lambda_crit by D0 while keeping the static singular susceptibility): at crossover (Delta T_f = 0, where equilibrium critical shifts are +130.0%, +7.99%, and +196.9%), Model H gives I_crit / I_eq,crit = 0.0028, 0.0103, and 0.0047, whereas the constant-D0 control already gives 0.0039, 0.0128, and 0.0060 (unchanged to <0.1% with zeta_crit = 0). Thus crossover values <= 1% are primarily due to conserved diffusion (D0 Q^2), static Ornstein-Zernike narrowing (Q <= 1/xi), and short transit time rather than strong critical slowing down by itself; critical slowing down adds a further -28.9%, -19.7%, and -22.2% reduction at crossover (I_crit^H / I_crit^ctrl = 0.711, 0.803, and 0.778) and -37.5%, -22.2%, and -32.0% at Delta T_f = 2 MeV (0.229, 0.551, and 0.337 vs control 0.366, 0.708, and 0.496). At Delta T_f = 6 MeV, the equilibrium singular shift is small (-4.24%, +0.33%, and -6.73% of non-critical equilibrium), while Model H retains positive critical memory I_crit / I_nc = +1.79%, +0.45%, and +6.23% (vs control +2.89%, +0.58%, and +9.17%; I_crit^H / I_crit^ctrl = 0.621, 0.775, and 0.679; +0.58%, +0.22%, and +1.26% of non-critical equilibrium; on CEP-B I_crit / I_eq,crit = 0.655 vs control 0.846, while on CEP-A and CEP-C positive memory is opposite in sign to negative c_p^sing at freeze-out) and negative real-space conservation dips inside the 16 fm spatial window (Q_max = 16 fm^-1). Along the CEP-B freeze-out curve with a consistent initial offset T_i - T_co(μ_i) = 20 MeV at tau_i = 1 fm, Model H total ratios remain smooth (0.528 to 0.491, tracking non-critical 0.525 to 0.490) while I_crit / I_eq,crit drops toward the critical point from 0.840 (m = 10.5; peak 0.863 at m = 9.5) to 0.525 near it (m = 7.3); without critical slowing down, the constant-D0 control still falls from 0.909 (m = 10.5; 0.959 at m = 9.5, peak 0.987 at m = 8.6, 0.960 at m = 8.2) to 0.761 (m = 7.3), so critical slowing down accounts for part of the drop (isolated slowing-down ratio I_crit^H / I_crit^ctrl decreases monotonically from 0.924 to 0.690; similarly 1.047/1.060 to 0.675 vs control 1.104/1.163 to 0.874, H/ctrl = 0.948 to 0.772 at 15 MeV offset; and 1.524 to 0.741 vs control 1.565 to 0.929, H/ctrl = 0.974 to 0.797 at fixed tau_f/tau_i = 2.00). For the coupled unequal-time critical correlator W_nn^crit(tau, tau'; Q) = sqrt(tau*tau') C_nn^crit(tau, tau'; Q) = W_nn^full - W_nn^nc, the peak-to-freeze-out ratio W_nn^crit(tau_f, tau_peak; Q) / W_nn^crit(tau_peak, tau_peak; Q) (including the Bjorken factor sqrt(tau_f / tau_peak) = 1.497, 1.166, and 1.433, and equal to sqrt(tau_peak / tau_f) at Q = 0) at Q = 0.25 fm^-1 is 0.679, 0.855, and 0.635 for the three points vs 0.645, 0.845, and 0.529 in the constant-D0 control (0.453, 0.733, and 0.443 in unscaled density covariance C_nn^crit vs control 0.431, 0.725, and 0.369).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Pradeep, Rajagopal, Stephanov and Yin, Phys. Rev. D 106, 036017 (2022), arXiv:2204.00639, https://arxiv.org/abs/2204.00639
- Sogabe and Yin, arXiv:2111.14667, https://arxiv.org/abs/2111.14667
- An, Basar, Stephanov and Yee, Phys. Rev. C 102, 034901 (2020), arXiv:1912.13456, https://arxiv.org/abs/1912.13456
- Borsanyi et al., arXiv:1309.5258, https://arxiv.org/abs/1309.5258
- Kahangirwe et al., Phys. Rev. D 109, 094046 (2024), arXiv:2402.08636v3, https://arxiv.org/abs/2402.08636v3
- Karthein et al., Phys. Rev. D 113, 074010 (2026), arXiv:2508.19237v2, https://arxiv.org/abs/2508.19237v2
- Tan et al., Phys. Rev. D 114, L011501 (2026), arXiv:2512.03614, https://arxiv.org/abs/2512.03614
- arXiv:2205.12834, https://arxiv.org/abs/2205.12834
- arXiv:2502.11202, https://arxiv.org/abs/2502.11202
- arXiv:2606.03703, https://arxiv.org/abs/2606.03703
- arXiv:2608.01957, https://arxiv.org/abs/2608.01957
