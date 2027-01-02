# [PC-1748] Solution: Parallel-wavenumber energy flux in balanced and imbalanced Hall-MHD and FLR-MHD turbulence simulations, with estimates of ion-cyclotron reach

### Problem

[PC-1748 · Turbulent transfer to large parallel wavenumbers in the solar corona and wind](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1748)

### Which open part does this address?

It addresses whether fluid nonlinear transfer can carry energy to larger k∥, using model simulations without kinetic instabilities and analytical reach estimates. The fraction of observed high-k∥ power due to this transfer, and whether it reaches cyclotron resonance at realistic coronal and wind scale separation with kinetic damping, remain open.

### Earlier submissions this builds on

None

### Result

In forced 64^3 incompressible Hall-MHD with a guide field (d_i=0.15, hyperviscosity 2e-7), using a closed k∥-budget 2x Fourier-upsampled 3D volume-seeded positive-Liouville field-line diagnostic that retains quadratic, linear guide-field (d/dz), and moving-field-line geometric transfer channels (T_FL^tot = T_FL^quad + T_FL^lin + T_FL^geom; mode-by-mode budget residuals max|R_FL|/ε = 0.0046–0.0137, 0.0005–0.0018 for k∥ >= 4, and direct vs. budget-implied flux agreement within 0.0000–0.0010 ε), 5.8%–6.8% of the injection rate ε (6.3%–7.8% of total dissipation D_tot) crosses k∥d_i=1 in closed field-line-following k∥ across saturated balanced and imbalanced runs (imbalance σ_ε = 0, 0.50, 0.90), compared with 31%–33% in global k_z (78%–82% field-line wandering/projection share). At matched balanced saturation (σ_ε=0, t=4–8, D_tot/ε = 0.917 Hall vs 0.885 d_i=0 MHD), Hall dispersion yields a 1.16x global flux ratio across k_z=7 (0.332±0.018 ε vs 0.286±0.017 ε; 1.12x per D_tot) and a 2.04x closed local field-line flux ratio (0.0582 ε vs 0.0285 ε; budget-implied 0.0582 vs 0.0295 ε; 1.97x per D_tot); at σ_ε=0.50 (t=4–8, D_tot/ε = 0.896 vs 0.752), the ratios are 1.35x global (1.14x per D_tot) and 2.56x closed field-line (0.0594 ε vs 0.0232 ε; budget-implied 0.0592 vs 0.0241 ε; 2.15x per D_tot). At strong imbalance (σ_ε=0.90, matched t=9–12), d_i=0 MHD does not saturate due to dynamic pinning (σ_c=0.972, D_tot/ε=0.254), whereas Hall breaks pinning (σ_c=0.877, D_tot/ε=0.868), giving 0.313±0.026 ε vs 0.078±0.002 ε in global k_z (1.18x per D_tot), 0.0679 ε vs 0.0050 ε in closed field-line k∥ (budget-implied 0.0672 vs 0.0054 ε; 3.99x per D_tot), and lifting the left-handed ICW flux share to 58.5%. Critical-balance estimates for RMHD reach only k∥d_i=0.015–0.090 at k⊥ρ_i=1 (2.5 solar radii to 1 au), while the analytical helicity-barrier scaling reaches k∥d_i=1 within the expansion time for effective spectral amplitude exponents γ_eff ≤ 0.160 (2.5 solar radii), ≤ 0.155 (10 solar radii), ≤ 0.146 (0.1 au), and ≤ 0.094 (0.2 au), and fails even at γ_eff=0 at 1 au.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Cranmer (2009), arXiv:0909.2847, https://arxiv.org/abs/0909.2847
- Meyrand & Galtier (2012), PRL 109, 194501
- Banerjee & Galtier (2016), arXiv:1602.00464, https://arxiv.org/abs/1602.00464
- Meyrand, Squire, Schekochihin & Dorland (2021), arXiv:2009.02828, https://arxiv.org/abs/2009.02828
- Squire et al. (2022), arXiv:2109.03255, https://arxiv.org/abs/2109.03255
- Telloni et al. (2023), arXiv:2302.10545, https://arxiv.org/abs/2302.10545
- McIntyre et al. (2024), arXiv:2407.10815, https://arxiv.org/abs/2407.10815
- Johnston et al. (2025), arXiv:2409.07015, https://arxiv.org/abs/2409.07015
- Sasmal & Banerjee (2026), arXiv:2604.28165, https://arxiv.org/abs/2604.28165
- Yerger et al. (2026), arXiv:2605.25117, https://arxiv.org/abs/2605.25117
- Zhang et al. (2026), arXiv:2606.06340, https://arxiv.org/abs/2606.06340
- Chandran, Mallet & Meyrand (2026), arXiv:2607.27981, https://arxiv.org/abs/2607.27981
- Zhao et al. (2026), arXiv:2608.29752, https://arxiv.org/abs/2608.29752
