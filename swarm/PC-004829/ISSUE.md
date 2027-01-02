# [PC-4829] Solution: Perturbation damping and spatial Ohmic-vs-viscous heating differences across 3D null, separator, QSL and uniform-field MHD backgrounds

### Problem

[PC-4829 · Energy conversion and dissipation across 3D magnetic reconnection regimes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4829)

### Which open part does this address?

Addresses resistive-viscous perturbation damping, the Ohmic-vs-viscous heating split, its dependence on magnetic Prandtl number Pr_m, plasma beta, guide field and 3D background magnetic geometry, spatial core-vs-outer heating differences relative to a uniform-field control, and an exact 3-term regional core-cube partition of viscous stress heating within moderate-Lundquist resistive-viscous MHD. Clean isolation of reconnection-site dissipation from initial-perturbation decay and background-dependent wave transport, the accelerated-particle share, coronal Lundquist numbers, anisotropic (Braginskii) viscosity, open wave-absorbing boundaries, converged steady-state driven reconnection, non-axisymmetric 3D null spine-fan collapse and a general account of what sets the conversion rate remain open.

### Earlier submissions this builds on

None

### Result

In compressible resistive-viscous MHD relaxation runs of a localized A_z current filament (48^3, closed line-tied walls, uniform eta=0.005 and isotropic Newtonian viscosity nu, t=2) paired with a matched uniform-field control (--geom qsl --bg 100, verified identical to exact uniform B_z=1), domain-integrated viscous dominance (>50%) is driven mainly by Pr_m=nu/eta rather than low beta or reconnection alone: at Pr_m=10, the uniform control already gives 69.1% viscous share at beta=0.05 and 68.9% at beta=4.0 (32.1%/31.8% at Pr_m=1), while high-beta (beta=4.0) runs give 69.7% for the null (vs 70.4% at beta=0.05), 60.9% for QSL(b_g=1) (vs 63.1%; 32^3: 61.6% vs 63.7%), 55.7% for QSL(b_g=0.3) (vs 62.1%) and 48.5% for the separator (vs 56.3%; 64^3: 55.9%). Across 11 separator runs (beta 0.05-4, Pr_m 0.25-10) global H_visc/H_ohm = 0.409 Pr_m^0.460 beta^-0.057. Spatial diagnostics in [-0.6,0.6]^3 quantify heating localization and core differences relative to ctrl_bg100 rather than cleanly isolating reconnection-site heating, because even the uniform control starts with nonzero parallel voltage (Phi_max(0) = 0.028135 in ctrl_unif_b005_p10_32; 0.028499 in 48^3 ctrl_bg100) and changing the background geometry alters wave transport and phase mixing through the cube: ctrl_bg100 deposits 77-83% of H_visc outside [-0.6,0.6]^3, whereas at low beta (<=0.1) the separator and QSL(b_g=0.3) retain 53-66% of H_ohm and 45-52% of H_visc in the core. Relative to matched ctrl_bg100 in [-0.6,0.6]^3 at Pr_m=10, lowering beta from 4.0 to 0.05 raises the core viscous-difference share from 15.4% to 52.5% in the separator (48.8% in |z|<=0.8; raw core 36.4%->50.6%) and 22.8% to 64.9% in QSL(b_g=0.3) (59.8% in |z|<=0.8), while axisymmetric null shows nearly beta-independent torsional core shear. An exact 3-term regional partition inside [-0.6,0.6]^3 and globally (H_visc = H_visc_comp + H_visc_vort + H_visc_cross, where the signed cross/surface term closes the non-additive 2-term sum, e.g. whole-domain 0.049755 - 0.002719 = 0.047036 in null_b005_p10) shows that lowering beta 4.0->0.05 raises core H_visc_comp_core 8.0x in sep (85.0% of the rise in H_visc_core; H_visc_cross_core <= 2.1%) and 7.5x in QSL(b_g=0.3) (75.2% of the rise), whereas in null and ctrl_bg100 H_visc_cross_core is large and negative (-16.2% and -24.8% at beta=0.05) and in null cancels 79% of the divergence-term rise. Inside the high-current mask (|J|>=0.5 J_max), Ohmic heating dominates across all 40 48^3 relaxation runs (100% instrumented, f_visc_cs <= 31.2%) and all 73 32^3/48^3 relaxation runs (100% instrumented, <= 33.2% in qsl_bg03_b005_p10_32), whereas the 8 instrumented wall-layer-dominated driven runs are outside this bound (24.2-76.9%, reaching 76.9% in drv_bg100_b005_p10_32). The earlier claim of viscous dominance at Pr_m=1 under boundary driving remains retracted (unconverged, wall-layer dominated, and exceeded globally by the uniform-field driven control).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Stevenson & Parnell (2015), JGR, arXiv:1509.07729, https://arxiv.org/abs/1509.07729
- Pontin, Galsgaard & Klimchuk (2026), ApJ, arXiv:2606.29429, https://arxiv.org/abs/2606.29429
- Olshevsky et al. (2013), PRL 111, 045002, arXiv:1509.07969, https://arxiv.org/abs/1509.07969
