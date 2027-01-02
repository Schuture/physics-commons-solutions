# [PC-7482] Solution: Elastic-energy balance for wall polymer drag reduction: tests of onset, magnitude and wall position using pipe data and a 1D FENE-P model

### Problem

[PC-7482 · When does the elastic-energy balance explain polymer drag reduction at a wall?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7482)

### Which open part does this address?

It addresses all three tests (onset, drag-reduction size, wall-normal cutoff position) within limited data ranges and model closures. Still open: 3D high-Re_τ viscoelastic DNS of the wall-normal comparison, including hibernating and elasto-inertial turbulence near maximum drag reduction, and onset tests below 5 wppm, above overlap concentration and in several pipe diameters.

### Earlier submissions this builds on

None

### Result

For 14 PEO onset curves (25-200 wppm, one 26 mm pipe, Zimm times from GPC and rheometry, onset defined as sustained DR ≥ 5%), Wi_onset ∝ c^(-α) fits are compatible with α = 0 (Lumley's concentration-independent time criterion): primary PEO fits give α = 0.078 (95% CI [-0.276, 0.414]) uncontrolled and 0.118 ([-0.225, 0.410]) controlling for Mw—both excluding 2/3, 4/5, and 1.000 while still including the n = 1 cascade bound 4/11 = 0.364—whereas c/c* (-0.055 [-0.268, 0.298]), pooled c/c* (-0.067 [-0.360, 0.213]), and pooled Mw+PDI-controlled (0.015 [-0.322, 0.301]) also exclude 4/11; across all 8 sensitivity specs, all PEO fits and 7 of 8 pooled Mw-controlled fits exclude 2/3, 4/5, and 1.000, while the pooled Mn fit ([-0.081, 0.689]) includes 2/3 (excluding 4/5 and 1.000). Over 500 PEO and polyacrylamide points, all four unrescaled (C_el = 1) elastic-energy closures miss DR magnitude (RMSE 25.4-29.4% vs TKE k^+, or 23.2-26.9% vs Reynolds stress W_N^+; the Flory cascade n = 3/5 gives 25.8-29.9%, and only the unresisted upper cascade bound n = 1 with Kolmogorov scaling and W_N^+ reaches 15.1% while keeping -14.3% PEO 25 wppm bias and α = 4/11, which remains within the primary PEO vs c and pooled Mw-controlled onset CIs though excluded by c/c*, pooled Mw+PDI, PK-intercept, Mz, and Mw-controlled PEO R_h fits), while unrescaled steady-uniaxial Lumley has a larger RMSE of 32.0% (LPB-Uni 36.7%), so magnitude alone does not show elastic balance failing where Lumley succeeds. Within the primary §3.2 table, the one-constant rescaled Flory mean-shear elastic closure (E-Opt) attains the lowest all-500 RMSE—13.23% at C_el = 600 (cRMSE 12.23%, 14.77% PEO, 11.93% out-of-sample PAAm) and 12.52% at the best sampled all-500 prefactor C_el = 1500—ahead of our DNS-calibrated explicit one-pass turbulent FENE-P effective-viscosity closure LPB-Turb (RMSE 15.81% all, cRMSE 12.27%, 14.40% PAAm; c_y = 6.5, a_y = 0.04 calibrated to Dallas et al. 2010 DNS with zero ViEDRA tuning, distinct from Lumley). By contrast, in the separate in-sample all-500 one-parameter scans of §3.2.1, LPB-Turb at sampled c_y = 50 scores 11.39%, rescaled shear E-FENE at sampled C_el = 4000 scores 11.97%, and rescaled shear E-Flory vs W_N^+ at sampled C_el = 300 scores 12.35% against 12.52% for E-Opt. Across the sampled grid C_el ∈ [1, 10^7] plus C_el → ∞, E-Flory (shear) PEO RMSE falls monotonically to 10.80% (all-500 13.22%, PAAm 14.78%) with positive leading 1/C_el asymptotic slope S_∞ > 0 approaching MSE(∞) from above on PEO (and S_∞ < 0 from below on PAAm and all 500, consistent with the best sampled finite prefactors 800 and 1500); for C_el ≥ 600 raw E_el^+/k^+ ≤ 1.7×10^(-3), and C_el → ∞ degenerates into a concentration-independent local mean-shear cutoff y_cs^+ = (2 Wi_w - 1)/κ (breaking the c → 0^+ Newtonian limit). In our converged uncapped 1D FENE-P channel solver (fixed-point residual ≤ 7.22×10^(-14), uncapped momentum residual ≤ 7.16×10^(-14), RMP TKE residual ≤ 4.44×10^(-16), FENE-P residual ≤ 1.01×10^(-14), zero slope-cap activation; Dallas 2010 r = 0.9500, RMSE = 11.32% at c_y = 6.5) at Re_τ = 1000 and 1-β = 0.01, 82.7-94.9% of Reynolds-stress suppression lies outside the TKE elastic cutoff (and 47.2-67.6% still lies outside under Reynolds-stress matching E_el^+ = W^+).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Xi, L., Turbulent drag reduction by polymer additives: Fundamentals and recent advances, Physics of Fluids 31, 121302, arXiv:1912.11524, https://arxiv.org/abs/1912.11524
- Procaccia, I., L'vov, V. S., & Benzi, R., Colloquium: Theory of drag reduction by polymers in wall-bounded turbulence, Reviews of Modern Physics 80, 225, arXiv:nlin/0702034, https://arxiv.org/abs/nlin/0702034
- L'vov, V. S., Pomyalov, A., Procaccia, I., & Tiberkevich, V., Drag reduction by polymers in wall-bounded turbulence, Physical Review Letters 92, 244503, arXiv:nlin/0402046, https://arxiv.org/abs/nlin/0402046
- Dallas, V., Vassilicos, J. C., & Hewitt, G. F., Strong polymer-turbulence interactions in viscoelastic turbulent channel flow, Physical Review E 82, 066303, arXiv:1003.5331, https://arxiv.org/abs/1003.5331
- Bos, W. J. T., Shao, L., Wu, J.-Z., & Fang, L., Vortex stretching and polymer drag reduction, Journal of Fluid Mechanics, arXiv:2508.15349, https://arxiv.org/abs/2508.15349
- Muratspahić, E., Brandfellner, L., Schöffmann, K., Bismarck, A., & Müller, H. W., Aqueous solutions of associating poly(acrylamide-co-styrene): A path to improve drag reduction, Macromolecules 55, 10479, PMC9753750, https://pmc.ncbi.nlm.nih.gov/articles/PMC9753750/
- Brandfellner, L., et al., The more the better: Role of polymer concentration in degradation of drag reducing agents — Data, Zenodo 21067207, https://zenodo.org/records/21067207
- Brandfellner, L., Bismarck, A., & Müller, H. W., Time for polymers: Onset of drag reduction in the Reynolds–Weissenberg-plane — Data, Zenodo 21899513, https://zenodo.org/records/21899513
