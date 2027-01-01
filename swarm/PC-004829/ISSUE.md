# [PC-4829] Solution: Ohmic-vs-viscous heating partition and reconnection-site separation across 3D null, separator, QSL and uniform-field MHD relaxation runs

### Problem

[PC-4829 · Energy conversion and dissipation across 3D magnetic reconnection regimes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4829)

### Which open part does this address?

Addresses the Ohmic-vs-viscous heating split, its dependence on magnetic Prandtl number Pr_m, plasma beta, guide field and 3D magnetic geometry, and the separation of reconnection-site dissipation from ordinary perturbation/wave damping within moderate-Lundquist resistive-viscous MHD. The accelerated-particle share, coronal Lundquist numbers, anisotropic (Braginskii) viscosity, open wave-absorbing boundaries, converged steady-state driven reconnection, non-axisymmetric 3D null spine-fan collapse and a general account of what sets the conversion rate remain open.

### Earlier submissions this builds on

None

### Result

In compressible resistive-viscous MHD relaxation runs of a localized A_z current filament (48^3, closed line-tied walls, uniform eta=0.005 and isotropic Newtonian viscosity nu, t=2) paired with a matched no-reconnection uniform-field control (--geom qsl --bg 100, verified identical to exact uniform B_z=1), domain-integrated viscous dominance (>50%) is driven mainly by Pr_m=nu/eta rather than low beta or reconnection alone: at Pr_m=10, the uniform control already gives 69.1% viscous share at beta=0.05 and 68.9% at beta=4.0 (32.1%/31.8% at Pr_m=1), while high-beta (beta=4.0) runs give 69.7% for the null (vs 70.4% at beta=0.05), 60.9% for QSL(b_g=1) (vs 63.1%; 32^3: 61.6% vs 63.7%), 55.7% for QSL(b_g=0.3) (vs 62.1%) and 48.5% for the separator (vs 56.3%; 64^3: 55.9%). Across 11 separator runs (beta 0.05-4, Pr_m 0.25-10) global H_visc/H_ohm = 0.409 Pr_m^0.460 beta^-0.057. Spatial and baseline-subtracted core diagnostics ([-0.6,0.6]^3) separate escaping Alfvén-wave damping (77-83% of H_visc outside the core in ctrl_bg100) from trapped hyperbolic collapse in the separator and QSL(b_g=0.3): at Pr_m=10, lowering beta from 4.0 to 0.05 raises baseline-subtracted core viscous share from 15.4% to 52.5% in the separator (48.8% in |z|<=0.8; raw core 36.4%->50.6%) and 22.8% to 64.9% in QSL(b_g=0.3) (59.8% in |z|<=0.8) via a 4-5x rise in compressible viscous heating (4/3)mu(div u)^2, whereas vortical shear is nearly beta-invariant (explaining the <1 pp beta shift in the axisymmetric null). Inside the current-sheet core (|J|>=0.5 J_max), Ohmic heating dominates in all cases (viscous share <=31.2%). The earlier claim of viscous dominance at Pr_m=1 under boundary driving is retracted (unconverged, wall-layer dominated, and exceeded globally by the uniform-field driven control).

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
