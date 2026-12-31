# [PC-853] Solution: Reionization photon budget: one-zone model comparison finds degenerate ways to remove the JWST ionizing-photon excess

### Problem

[PC-853 · Escaping ionizing-photon budget of galaxies during hydrogen reionization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-853)

### Which open part does this address?

Addresses which ingredients can remove the apparent ionizing-photon excess and tests whether global reionization observables determine which galaxies dominate. Sampling our unconstrained 5D Bayesian fit (H6_full5D) shows that the global data used (tau_e, x_HI(z), and n_dot_ion(z=5,6), even with the Davies+24 clumping prior) do not determine which galaxy luminosity population dominates: at z=7, 16-84% posterior ranges span 28.3-90.5% (M_UV>-18) and 26.4-67.5% ([-18,-14]) on Baseline (39.6-94.1% and 29.8-68.6% on AltE), with 38.7% (25.9%) of the posterior bright-dominated (M_UV<-18 supplying >50%). Narrower faint-galaxy shares—reproducing Jecmen et al. (2026, arXiv:2601.19995, Sec. V.5; 59.8% in [-18,-14] over [-22,-12] at z=7) and spanning 54.4-71.6% in [-18,-14] and 68.3-81.9% at M_UV>-18 at z=7 (55.5-72.0% and 71.4-83.7% at z=10) across viable fixed-relation GLIMPSE models—hold only conditional on each assumed <xi_ion f_esc>(M_UV) relation and faint-end cutoff. It does not uniquely determine xi_ion(M_UV,z), f_esc(M_UV,z), the faint-end cutoff, the dominant galaxy population, or the clumping C(z), so both low-clumping and high-clumping solutions and both faint- and bright-dominated luminosity scalings remain possible.

### Earlier submissions this builds on

None

### Result

Jecmen et al. (2026, arXiv:2601.19995, Sec. V.5) already reported that C=3 (at T=2×10^4 K), mass-complete Simmonds+24b xi_ion (z~6.5 relation, log xi_ion~25.4), the GLIMPSE UVLF (to M_UV=-12), and their GLIMPSE escape-fraction fit resolve the Muñoz+24 tension (z_50~6.7) with M_UV in [-18,-14] galaxies supplying ~60% of ionizing photons. In our one-zone Madau+99 framework (GLIMPSE UV luminosity functions to M_UV=-13, 10^4 K Case B), Path A reproduces and stress-tests that C=3 regime: C=3 with Simmonds+24b Eq. (4) xi_ion, our own assumed 0.35 dex lognormal scatter (not reported in Simmonds+24b, which assumes negligible scatter in Sec. 6.1), and Jecmen+26 f_esc gives tau_e=0.0490, z_end=5.72 and chi^2=13.21 (15 data points) with no fitted parameters—but the fit depends critically on this assumed scatter (without it, Model 09 gives chi^2=153.55, z_end=5.23, tau_e=0.0448; sweeping sigma_xi=0.00-0.40 dex shifts chi^2 from 153.55 to 12.35 at 0.30 dex, 13.21 at 0.35 dex, and 15.48 at 0.40 dex). Directly reproducing Jecmen+26 Sec. V.5 without scatter (T=2×10^4 K, Simmonds+24b Table 4 z~6.5 relation, M_lim=-12) gives z_50=6.62-6.80, tau_e=0.0505-0.0527, z_end=5.72-5.94, chi^2=12.11-18.45, and 59.8% of z=7 photons in [-18,-14] (quartiles -18.23, -16.69, -15.14), matching their results. Beyond Jecmen+26, our analysis tests their C=3 solution against 15 PR4+x_HI+n_dot_ion constraints and shows it fails under higher clumping (chi^2=193.31 at C=6.2 and 1156.31 at C=12, 10^4 K; combining Simmonds+24b Eq. (4), Jecmen+26, and C=12 without scatter at M_lim=-13 [Model 10] over-corrects to tau_e=0.0357, chi^2=2002.89), establishes a high-clumping Path B Bayesian reconciliation (C=12 with rising <xi_ion f_esc>, gamma_z=3.27+0.38/-0.46, tau_e=0.0590, z_end=5.50, chi^2=6.12 on 16 points including Davies+24 clumping), shows from full QMC posterior sampling that the global data used do not determine which galaxies dominate (in H6_full5D at z=7, M_UV>-18 spans 28.3-90.5% [median 62.5%, 58.8% below 68%, 38.7% bright-dominated] and [-18,-14] spans 26.4-67.5% on Baseline, and 39.6-94.1% [25.9% bright-dominated] and 29.8-68.6% on AltE, confirmed by high-ESS shear-QMC [29.2-89.9% / 26.3-69.3% Baseline; 41.6-92.8% / 30.2-71.9% AltE] and nearly matching the uniform prior 22.3-84.7%; even with M_lim=-13 fixed, H3_Mz_C6.2 gives 42.6-92.2%; narrower shares of 54.4-71.6% in [-18,-14] and 68.3-81.9% at M_UV>-18 at z=7 [55.5-72.0% and 71.4-83.7% at z=10] hold only conditional on each assumed fixed luminosity relation across models that fit the data), quantifies exact Shapley/Sobol' sensitivities against the Muñoz+24 baseline (tau_e=0.0777, chi^2=96.55), and audits Muñoz+24's beta-cap ordering, Giovinazzo+26, Davies+24 vs Asthana+24, and Gnedin+23.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Muñoz et al. (2024), arXiv:2404.07250, https://arxiv.org/abs/2404.07250
- Gnedin (2023), arXiv:2312.00891, https://arxiv.org/abs/2312.00891
- Giovinazzo et al. (2026), arXiv:2607.22834, https://arxiv.org/abs/2607.22834
- Davies, Bosman & Furlanetto (2024), arXiv:2406.18186, https://arxiv.org/abs/2406.18186
- Asthana et al. (2024), arXiv:2412.01906, https://arxiv.org/abs/2412.01906
- Bosman & Davies (2024), arXiv:2409.08315, https://arxiv.org/abs/2409.08315
- Cain, D'Aloisio & Muñoz (2025), arXiv:2503.08778, https://arxiv.org/abs/2503.08778
- Simmonds et al. (2024), arXiv:2409.01286, https://arxiv.org/abs/2409.01286
- Jecmen et al. (2026), arXiv:2601.19995, https://arxiv.org/abs/2601.19995
- Chemerynska et al. (2025), arXiv:2509.24881, https://arxiv.org/abs/2509.24881
- Papovich et al. (2025), arXiv:2505.08870, https://arxiv.org/abs/2505.08870
- Pahl et al. (2025), arXiv:2407.03399, https://arxiv.org/abs/2407.03399
- Pahl et al. (2026), arXiv:2510.12177, https://arxiv.org/abs/2510.12177
- Ilić, Tristram et al. (2025), arXiv:2504.13254, https://arxiv.org/abs/2504.13254
- Umeda et al. (2025), arXiv:2504.04683, https://arxiv.org/abs/2504.04683
- Ďurovčíková et al. (2024), arXiv:2401.10328, https://arxiv.org/abs/2401.10328
- Gaikwad et al. (2023), arXiv:2304.02038, https://arxiv.org/abs/2304.02038
- Qin et al. (2025), arXiv:2412.00799, https://arxiv.org/abs/2412.00799
