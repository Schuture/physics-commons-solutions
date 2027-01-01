# [PC-3162] Solution: Coulomb vs whistler regulation of solar-wind electron heat flux: a steady Fokker-Planck model with a parameterized scattering closure

### Problem

[PC-3162 · Relative roles of Coulomb collisions and heat-flux microinstabilities in regulating solar-wind electron heat flux](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3162)

### Which open part does this address?

Addresses how Coulomb collisions, the ambipolar potential, and whistler scattering jointly set linear whistler onset, q_∥e, core drift, and strahl width as functions of Knudsen number, β_e∥, and distance within this steady 2D model, and tests the Cattell et al. (2022) ~28 solar radii onset transition. Still open are warm-plasma dispersion and self-consistent 2D wave kinetics / nonlinear cascades needed to bridge the observed intermediate-β (β_e∥ ≈ 0.6–4.5) heat-flux regulation gap, electrostatic-wave physics, radially coupled transport, and the observed low heat flux and broad strahl inside 25 solar radii.

### Earlier submissions this builds on

None

### Result

In a steady 2D expanding-flux-tube electron Fokker-Planck model (linearized Coulomb collisions, zero parallel current, prescribed coronal strahl inflow with T_cor/T_e=5, cold-plasma whistler growth, marginal threshold 1e-4|Ω_e|) at Kn_T=2 and eΦ/T_e=5, diffusion confined to the oblique fan resonance lowers q_∥e by only 0.04–8.2% for β_e∥=1.6–8 (0.9–8.2% for β_e∥=2–8). Under a parameterized cross-90° closure evaluated at the first marginally stable state reached as diffusion grows from zero (Root 1, confirmed by coupled time-dependent 2D Fokker-Planck + quasilinear evolution), a linearly stable interval separates primary oblique-fan stabilization from a secondary parallel m=+1 WHFI island up to the band-merger threshold β_merge=4.500 (including D∈[5.25, 6.25] at β_e∥=4; with β_merge(Kn_T) reaching a minimum of 3.932 at Kn_T=1): Root 1 lowers q_∥e by only 0.04–16.0% for β_e∥=1.6–4.5 (q_∥e/q_0=0.4002 to 0.3363, vs 0.4003 Coulomb-only), before jumping discontinuously across β_merge to 82.0–87.5% reduction for β_e∥=5–8 (q_∥e/q_0=0.0723 to 0.0502, fitting q_∥e/q_0=0.2535 β_e∥^-0.779 over β_e∥=5–8). Consequently, on Root 1 the model matches the Wind 1 AU high-Kn_T 90th-percentile ceiling only at β_e∥=7.37 (0.0524 vs 0.0531) while overshooting at β_e∥=2.34 and 4.31 (log-space R^2=-0.078 vs -1.584 Coulomb-only). Applying the model's D_w=0 linear whistler-onset threshold to PSP data, with a prescribed radial profile of eΦ/T_e, yields an unchanged unstable-sample fraction of 1.0% at 21.3, 9.6% at 26.4, and 14.0% at 30.5 solar radii (~90% from low β_e∥, 24.3% relative suppression from higher eΦ/T_e), with 90th-percentile Root-1 heat-flux suppression of 0.6–1.9% at 30.5–47.0 solar radii.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Verscharen, Klein & Maruca (2019), Living Rev. Sol. Phys. 16:5, arXiv:1902.03448, https://arxiv.org/abs/1902.03448
- Halekas et al. (2021), ApJ 916:16, arXiv:2010.10302, https://arxiv.org/abs/2010.10302
- Cattell et al. (2022), ApJL 924:L33, arXiv:2111.03619, https://arxiv.org/abs/2111.03619
- Verscharen et al. (2022), Front. Astron. Space Sci., arXiv:2206.10403, https://arxiv.org/abs/2206.10403
- Raouafi et al. (2023), Space Sci. Rev., arXiv:2301.02727, https://arxiv.org/abs/2301.02727
- Colomban et al. (2024), A&A 684:A143, arXiv:2402.06016, https://arxiv.org/abs/2402.06016
- Tang, Adhikari, Zank & Shen (2026), Front. Astron. Space Sci. 13:1810495, https://doi.org/10.3389/fspas.2026.1810495
