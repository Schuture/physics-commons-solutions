# [PC-7082] Solution: Escape versus fallback in 1D/2.5D models of dust- and atomic-opacity-driven sub-Eddington AGN disk winds

### Problem

[PC-7082 · Atomic and dust opacity in sub-Eddington active galactic nucleus disk winds](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7082)

### Which open part does this address?

Addresses the conditions under which lifted gas escapes or returns, within simplified trajectory models. It remains open with 3D radiation-MHD (convection, porosity, radial advection), non-LTE photoionization, UV/X-ray line driving and relativistic radiation drag.

### Earlier submissions this builds on

None

### Result

In 2.5D dust-cloud trajectories with gray opacity, shield = 0.05 and z0/R0 = 0.015 at M_BH = 1e8 M_sun using a two-domain BH-plus-cloud disk quadrature (verified to <= 0.13% against dblquad and +0.039% at z = 10 R_c), none of 70 (R0, Gamma) cells escapes at Z = Z_sun with fixed-1500 K FRADO, reversible Owen & Lin, or irreversible Owen & Lin sublimation (vs 15/70 escaping at Z = Z_sun when equatorial shielding is removed), while 7/70 (FRADO), 4/70 (irreversible Owen & Lin), and 8/70 (reversible Owen & Lin, adding a high-Gamma re-condensation island at 12000 r_g while losing FRADO's 0.25-0.35 tongue) escape at 3 Z_sun. In 1D hydrostatic-launch trajectories with LANL TOPS/OPLIB Rosseland opacities using converged midplane equilibria and a launch-consistent local flux F_0 min(1, z/H) blended to the spherical global flux (cooling case, M_BH = 1e8 M_sun, R0 = 15-500 r_g, Gamma = 0.03-0.80), a matched electron-scattering-only control under the same force law gives 30 no-launch, 18 failed and 0 escaping cells at beta_mag = 0 (0/48 with Gamma_eff0 > 1.05) and 48/0/0 for beta_mag >= 1. Relative to this control at beta_mag = 0, Z = 1, 3 and 5 Z_sun each yield 24 no-launch, 23 failed and 1 escaping cell (Z = 0 gives 14/34/0 via LTE H/He opacity), with 13/48 individual cells differing from kappa_es: 9 low-Gamma cells at R0 = 15-60 r_g at Z = 3 (or 8 inner Fe-bump cells plus 1 outer H/He cell at Z = 1, 5) switch from no-launch to bound failed fountains (Gamma_eff0 = 1.05-1.91 on the inner Fe-bump flips; 1.085-1.324 along R0 = 60 r_g at Z = 3), 3 cells at R0 = 120 r_g switch from failed to no-launch via midplane H inflation, 16-17/48 cells reach strongly super-Eddington Fe-bump launches Gamma_eff0 > 1.05 (all bound, vs 0/48 in kappa_es and Z = 0), and 1 cell (R0 = 15 r_g, Gamma = 0.80) escapes at Newtonian v_inf = 0.246-0.290 c after cooling into the ~105 kK metal-opacity wing (0/48 escape under adiabatic cooling or beta_mag >= 1). Most of the beta_mag = 0 to 1 drop in failed cells is shared with the kappa_es control; beyond kappa_es, magnetic support removes all strongly super-Eddington Fe-bump launches and the (15 r_g, 0.80) escape at beta_mag = 1 and all Fe-bump-layer fountains by beta_mag = 5 (leaving 4 failed cells at beta_mag = 1 [1 Fe+H/He, 3 outer H/He], 1 outer H/He cell at beta_mag = 5, and 0 at beta_mag = 10). An optically thin Rosseland-to-Planck blend (with the kappa_es floor) gives 16/48 escaping cells at Z = 0 (LTE H/He alone) and 29/48 (Z = 1) or 27/48 (Z = 3) against 0/48 in kappa_es.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Owen & Lin (2025), arXiv:2511.02920v1, https://arxiv.org/abs/2511.02920v1
- Naddaf, Czerny & Szczerba (2021), arXiv:2102.00336, https://arxiv.org/abs/2102.00336
- Jiang & Blaes (2020), arXiv:2006.08657, https://arxiv.org/abs/2006.08657
- Jiang, Davis & Stone (2016), arXiv:1601.06836, https://arxiv.org/abs/1601.06836
- Scepi et al. (2026), arXiv:2603.23642v1, https://arxiv.org/abs/2603.23642v1
- Dyda et al. (2025), arXiv:2504.00117v1, https://arxiv.org/abs/2504.00117v1
- Dyda, Davis & Proga (2023), arXiv:2310.18557v1, https://arxiv.org/abs/2310.18557v1
- Nomura, Omukai & Ohsuga (2021), arXiv:2107.14256v1, https://arxiv.org/abs/2107.14256v1
- Davis & Tchekhovskoy (2021), arXiv:2101.08839v1, https://arxiv.org/abs/2101.08839v1
- Los Alamos National Laboratory TOPS/OPLIB web service, https://aphysics2.lanl.gov/apps/
