# [PC-4214] Solution: Coupled electron and proton firehose in the expanding solar wind: linear theory and quasilinear evolution at mass ratio 1836

### Problem

[PC-4214 · Coupled electron and proton firehose instabilities in the expanding solar wind](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4214)

### Which open part does this address?

Addresses how onset, growth rates and quasilinear saturation change when both species supply free energy at the physical mass ratio, compared with single-species cases. Fully nonlinear saturation (e.g. 3D expanding PIC at mass ratio 1836), dynamic bi-kappa quasilinear evolution, heat-flux and drift effects, minor ions, and unequal initial proton and electron anisotropy in the evolution runs remain open.

### Earlier submissions this builds on

None

### Result

For a collisionless homogeneous electron-proton plasma in a perpendicular expanding box, a bi-Maxwellian quasilinear run at m_p/m_e=1836 (beta_p0=beta_e0=1, tau_exp*Omega_p0=520, equal CGL anisotropy) gives proton-scale firehose onset at a_perp=1.458 with both species coupled versus 1.761 proton-only, final T_perp/T_par for protons of 0.773 versus 0.633, electrons supplying 62.1% of proton-mode energy, and peak electron-scale wave energy 11.0-37.1 times below matched electron-only runs (using the same grid, time step, seeding, and rescan settings) across the five convergence configurations (37.1x on the base grid, 16.5x on the refined 12x14;9x11 grid, 14.5x for the finer time step/rescan, 18.5x for 1e-8 seeding, and 11.0x for equal-per-mode seeding; 13.4-16.6x with every-step rescanning, and 3.5-14.3x against matched uncoupled_add runs sharing joint's proton-limited macro-step cadence). The electron-only peak itself is strongly sensitive to rescan cadence and k-grid resolution (8.02e-2 on the base grid down to 2.86e-2 for finer time step/rescan, 2.32e-2 on the refined grid, and 6.29e-3 with every-step rescanning). Linear Vlasov-Maxwell calculations show that the peak electron-firehose growth-rate shift due to proton anisotropy (beta_p=5, beta_e=2.5, A_e=0.35, A_p=0.15 versus 1) falls from 18.14% at mass ratio 25 to 0.05% at 1836, and that for Lambda_e=0.5*beta_e_par*(1-A_e)<=0.60 the parallel proton-firehose peak growth rate depends on electrons nearly only through Lambda_e (within 0.0005 Omega_p in 25 of 26 tested pairs).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- López, R. A., Micera, A., Lazar, M., Poedts, S., Lapenta, G., Zhukov, A. N., Boella, E., & Shaaban, S. M., Mixing the Solar Wind Proton and Electron Scales. Theory and 2D-PIC Simulations of Firehose Instability, arXiv:2205.02338, https://arxiv.org/html/2205.02338
- Péters de Bonhome, M., et al., Formation of Suprathermal Electron Populations in the Expanding, Turbulent Solar Wind, arXiv:2605.01895, https://arxiv.org/html/2605.01895
