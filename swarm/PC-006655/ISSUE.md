# [PC-6655] Solution: Cutoff-dependent X-point track first-activation rates and Aluie cascade feedback in 2D strongly magnetized collisionless turbulence simulations

### Problem

[PC-6655 · Formation rate of turbulence-generated current sheets and feedback of transient reconnection on turbulent cascades](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6655)

### Which open part does this address?

Addresses, for 2D strongly magnetized fluid/gyrofluid turbulence, uniform-cadence, cutoff-qualified first-activation rates of qualifying topological X-point tracks (with active time and full-|E_z| flux-proxy integration accumulated across gaps and direct magnetic forcing included in E_z), their dependence on correlation length, amplitude, anisotropy, scale separation and plasma beta, and the cross-scale transfer and magnetic-hyperdissipation shares carried by an expanded active-X-point mask. It remains open for validated distinct sheet births and forcing-free reconnected flux, and for 3D, weak-guide-field and fully kinetic turbulence (including Landau damping and bow-shock or foreshock conditions), and so for rates per unit volume.

### Earlier submissions this builds on

None

### Result

In a fully reproducible campaign of 27 forced 2D collisionless KREHM and 4-field finite-beta Hall-inertial RMHD simulations (strong guide field, electron inertia d_e, hyper- and hypodissipation; exact parameters and seeds in data/run_parameters.csv, uniform clock-independent snapshot interval dt_snap = 0.0025–0.005), continuous topological X-point tracking avoids the monotonic active-only threshold-chattering divergence (legacy 2-frame rates grew 5.1–8.5x on seed 101 over 0.040 -> 0.0025 and 3.7–4.8x on seed 202 over 0.040 -> 0.005). Measured rates n_dot are first activations of qualifying topological X-point tracks (at most one event per track at its first active frame), with active time tau_act and flux proxy dpsi = sum_act |E_z| dt accumulated across any inactive gaps and the full electric field E_z = -d_t psi including direct magnetic forcing F_Psi (and dissipation) used for selection and integration. In the two-seed N=256 cadence audit, only seed 101 reaches dt_snap = 0.0025 (across the six cutoffs in Tables 1a–1b—eta = 0.05, 0.10 and T_min = 0.02, 0.04, 0.06, 0.09—coarsening 0.0025 -> 0.005 shifts rates by -5.0% to +6.4%, and 0.0025 -> 0.010 by -12.5% to +11.6%), while seed 202 reaches dt_snap = 0.005, where coarsening 0.005 -> 0.010 raises electron-only rates by +9.9% at eta = 0.05 (and 0.10), +22.8% at T_min = 0.02, +18.4% at T_min = 0.04, and +9.8% at T_min = 0.06 (-10.8% at T_min = 0.09) and shifts ion-coupled rates by -11.7% to +1.5% (-2.9% at eta = 0.05, -11.7% at T_min = 0.04). Fitting n_dot = C0 (b_rms/lambda_c^3) sqrt(1+(c_rho rho_*/lambda_c)^2) (lambda_c/d_e)^alpha_d across 19 independent isotropic runs (rho_* = rho_i in KREHM, sqrt(beta/(2+beta)) d_i in Hall RMHD) shows cutoff-dependent scaling parameters: for clock-free full-|E_z| flux-proxy cutoffs dpsi >= eta b_rms lambda_c, alpha_d decreases monotonically from +1.37 (95% CI 0.96–1.70, C0 = 0.00190, c_rho = 1.30, R^2_log = 0.917, 2x coarsening +1.28, debouncing +1.26) at eta = 0.05 (accounting for 75.5–97.5% of active-X-point sum|E_z| across the 19 isotropic runs, 85.3–97.5% on B1 and C) and +0.96 (0.58–1.25) at eta = 0.10 to +0.44 at eta = 0.15 and +0.11 (-0.36 to +0.59, consistent with 0) at eta = 0.20, while the electron-only/ion-coupled track first-activation ratio remains 1.58–2.77x across eta in [0.05, 0.20] (2.19x and 1.58x at eta = 0.05 and 0.10 on the two-seed N=256 mean at dt_snap = 0.005; 2.62x across beta = 0.05 to 5.0 in Hall RMHD at eta = 0.05). Under fixed physical cumulative active times T_min (accumulated across gaps) on the 14 constant-(b_rms, lambda_c) runs, alpha_d = +1.53, +1.26, +0.97, +0.59 and the electron-only/ion-coupled ratio is 2.66x, 2.07x, 1.54x, 1.02x at T_min = 0.02, 0.04, 0.06, 0.09 (2.09x, 1.58x, 1.26x, 0.87x on two-seed N=256 runs at dt_snap = 0.005), dropping near or below 1 at T_min >= 0.09 because electron-only cumulative track active times drop 4.2x (0.392 to 0.093) while the expanded-mask area fraction drops from 4.8% to 1.7%. Independent of temporal tracking, exact Aluie Gaussian-filtered transfer (conservation error 3.6e-13 to 2.8e-10) shows that the expanded active-X-point mask (union of neighboring |J_z| >= 1.5 J_rms connected components touching the 3x3 neighborhood of active X-points and X-point disks of radius max(round(1.5 delta_cs/dx), 2) cells, plus one 1-cell dilation) occupies 4.8% (ion-coupled, lambda_c/rho_i = 13.8) and 1.7% (electron-only, lambda_c/rho_i = 0.48) of the domain and carries 55.7% and 13.5% of total forward transfer at filter wavenumber about 1.7/d_e (11.7x and 8.1x spatial concentration), as well as 52.1% and 5.7% of magnetic hyperdissipation (proportional to (nabla^2 J_z)^2, excluding other energy channels and hypodissipation), alongside a 2.57x electron-only surge in upscale inverse magnetic transfer.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Nakamura, R., Burch, J. L., Birn, J., et al., Outstanding questions and future research of magnetic reconnection, arXiv:2407.09670, https://arxiv.org/abs/2407.09670
- Russell, A. J. B., et al., UK White Paper on Magnetic Reconnection, arXiv:2512.11631, https://arxiv.org/abs/2512.11631
- Liu, Z., Silva, L. M., Milanese, L. M., Zhou, M., Mandell, N. R., & Loureiro, N. F., Electron-Only Magnetic Reconnection and Inverse Magnetic-Energy Transfer at Subion Scales, Phys. Rev. Lett. 134, 155201, arXiv:2407.06020, https://arxiv.org/abs/2407.06020
- Khan, M. B., Shay, M. A., Oughton, S., Matthaeus, W. H., Haggerty, C. C., Adhikari, S., Cassak, P. A., Fordin, S., O'Donnell, D., Yang, Y., Bandyopadhyay, R., & Roy, S., Factors Controlling the Statistics of Magnetic Reconnection in MHD Turbulence, arXiv:2510.07502, https://arxiv.org/abs/2510.07502
- Khan, M. B., Shay, M. A., Bandyopadhyay, R., Adhikari, S., Matthaeus, W. H., Cassak, P. A., Stawarz, J. E., Roy, S., Oughton, S., Haggerty, C. C., Yang, Y., Pecora, F., & TenBarge, J. M., Turbulence at the Correlation Scale as the Driver of Magnetic Reconnection: In Situ Observations and Kinetic Simulations, arXiv:2611.17450, https://arxiv.org/abs/2611.17450
- Stawarz, J. E., Muñoz, P. A., Bessho, N., Bandyopadhyay, R., Nakamura, T. K. M., et al., The Interplay Between Collisionless Magnetic Reconnection and Turbulence, arXiv:2407.20787, https://arxiv.org/abs/2407.20787
- Foldes, R., Cerri, S. S., Marino, R., & Camporeale, E., Evidence of Dual Energy Transfer Driven by Magnetic Reconnection at Sub-Ion Scales, arXiv:2408.02505, https://arxiv.org/abs/2408.02505
- Shi, C., Velli, M., Sioulas, N., & Zhang, Z., Properties of Current Sheets in Two-Dimensional Tearing-Mediated Incompressible Magnetohydrodynamic Turbulence, arXiv:2510.16707, https://arxiv.org/abs/2510.16707
- Albert, I. F., Toledo-Redondo, S., Montagud-Camps, V., Castilla, A., Fargette, N., Lavraud, B., Louarn, P., Owen, C. J., & Zouganelis, I., Current Sheets and Magnetic Reconnection Statistics by Solar Orbiter at Few to Tens of Ion Inertial Lengths II: Conditions for Reconnection, and Current Sheet Planarity, arXiv:2611.02199, https://arxiv.org/abs/2611.02199
- Wang, Y., Swisdak, M., Drake, J. F., Shay, M. A., Chasapis, A., & Cozzani, G., Magnetic Energy Conversion during Turbulent Reconnection in the Earth's Magnetotail, arXiv:2612.23531, https://arxiv.org/abs/2612.23531
