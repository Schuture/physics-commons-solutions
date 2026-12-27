# PC-1748: Parallel-wavenumber energy flux in imbalanced Hall-MHD and FLR-MHD turbulence simulations, with estimates of ion-cyclotron reach

In forced 64^3 incompressible Hall-MHD with a guide field (d_i=0.15, imbalance 0.90, hyperviscosity 2e-7, t=9-12), the flux across k_z d_i=1 is 0.313±0.026 of the injection rate ε in global k_z but 0.053 ε in field-line-following k∥, compared with 0.111 ε and 0.0097 ε in a d_i=0 MHD control averaged over t=2.5-5. Critical-balance estimates for RMHD reach only k∥d_i=0.015-0.090 at k⊥ρ_i=1 (2.5 solar radii to 1 au), while an analytical helicity-barrier scaling reaches k∥d_i=1 within the expansion time at 2.5 solar radii to 0.1 au only if the effective spectral amplitude exponent is at most about 1/8, and not at 1 au.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1748

Limits: Fluid models only, with moderate scale separation, no hyperviscosity-to-zero or long-time resolution convergence, large Hall-run amplitudes (δb_rms/B0 = 1.31-1.43), and imbalanced FLR-MHD runs still accumulating energy. The Hall and MHD control averages use different time windows and states of saturation, and field-line fluxes depend on interpolation, weighting and trace length. The reach estimates rest on an assumed spectral exponent and are not measured by self-consistent kinetic simulations.
