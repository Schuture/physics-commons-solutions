# [PC-10516] Solution: Settling droplets: Eulerian UV saturation, finite-Fr vs. Fr → 0 linearized particle-flow L_c, and the open high-Re_λ RDF limit

### Problem

[PC-10516 · Do settling-droplet clusters lose their vertical alignment at cloud Reynolds numbers?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10516)

### Which open part does this address?

It addresses the second half of the question, whether isotropization occurs through the crossover L_c ~ gτ², by separating finite-Re_λ IR growth from the UV-dominated large-Re_λ pure-K41 estimate of the Eulerian scale L_c^{Eul} (while noting that Fouxon, Lee & Lee take the crossover length to be that of the particle-flow gradients, so the Eulerian estimate alone does not decide the crossover) and by evaluating the linearized droplet-flow scale L_c^{drop,int} in both the Fr → 0 limit and at finite Fr, together with a spherical-harmonic comparison of low-Re_λ DNS against Ireland, Bragg & Collins (2016, R_λ = 90–398). Whether the nonlinear ratio g(r,0)/g(r,π/2) for r ≪ L_c approaches 1 as Re_λ → 10⁴ at fixed Fr ≪ 1 and St ≈ 1 remains open.

### Earlier submissions this builds on

None

### Result

Across R_λ = 140–1300, the Eulerian correlation length L_c^{Eul}/η rises in finite-R_λ flows due to the receding low-wavenumber cutoff — raw Buaria & Sreenivasan (2020) spectra rise from 11.34 to 13.20 (slope +0.074 ± 0.009), finite-R_λ Pope-f_L-completed B&S20 spectra rise from 11.81 to 14.18 (slope +0.079 ± 0.010), and Pope's (2000) K41 model rises from 10.25 to 12.72 (effective slope +0.096 ≈ 0.1, saturating at 13.55 at 10⁴ and 14.00 as R_λ → ∞) — while a pure K41 low-wavenumber completion with C_K = 1.58 of the B&S20 spectra gives a flat large-R_λ estimate of L_c^{K41}/η = 15.30–15.59 (slope -0.0012 ± 0.0048; 0.7% NDR tail sensitivity), with sensitivity runs reaching 15.89 (C_K = 1.70) and 16.24 (tilted low-wavenumber slope μ_E = 0.036; 16.55 on analytical k → 0 continuation), staying below gτ² = η/Fr for St = 1 and Fr ≲ 0.062 (0.064 under pure K41 with C_K = 1.58; 0.060 for analytical k → 0 continuation of the tilted slope) within the tested spectra; however, because Fouxon, Lee & Lee take the crossover length to be that of the particle-flow velocity gradients, this Eulerian estimate alone does not decide the crossover. In FLL22's linearized droplet-flow correlation Eq. (real), the sub-linear asymptote L_c^{drop,int}/η → C_int (ℓ_g/η)^(2/3) ≪ ℓ_g/η holds only in the Fr → 0 limit (η ≪ ℓ_g ≪ L_int); at finite Fr = 0.05 (St = 1, ℓ_g/η = 20), the exact integral gives L_c^{drop,int}/gτ² = 0.849 on Pope at Re_λ = 10⁴ (0.894 as Re_λ → ∞) and rises from 0.555 (R_λ = 140) to 0.808 (R_λ = 1300) on f_L-completed B&S20 spectra (0.912 with K41 IR), reaching 1 at Fr = 0.0654 on Pope 10⁴ (1.012 at Fr = 0.0667; 0.0691 on B&S20 R_λ = 1300 with f_L; 0.0580 with K41 IR; 1.140 already at Fr = 0.05 for the full 3D gradient trace), where C_int η(ℓ_g/η)^(2/3) is 1.77–1.83× smaller than the computed integral, so an O(1) crossover L_c ~ gτ² is not excluded near Fr ≈ 0.05–0.07. Slanted-gravity DNS (St = 1, Fr = 0.05, L_int/η = 20.5–29.1) gives flat-to-increasing alignment in 1 ≤ r/η ≤ 3 from Re_λ = 33.8–35.3 (g_ver/g_hor = 1.379–1.437, C_2^0/C_0^0 = 0.127–0.142) to 48.8–53.3 (1.433–1.505, C_2^0/C_0^0 = 0.151–0.162), whereas in Ireland, Bragg & Collins (2016, Sec. 4.2, Fig. 25, Fr = 0.052) gravity runs start at R_λ = 90 and show decreasing clustering anisotropy above R_λ = 90 (R_λ = 90–398) for St = 1 (C_2^0/C_0^0 at r/η = 1.25 dropping from 0.173 to 0.112 with decelerating local log-log slopes -0.457 to -0.151) and St = 3 (0.243–0.249 to 0.211), with no peak observed at R_λ = 90. Paired slant/no-slant controls on identical fluid realizations shift g_ver/g_hor and C_2^0/C_0^0 by +0.124 (+9.0%) and +0.035 (+27.5%) at Re_λ = 35.3 and by -0.087 (-5.8%) and -0.023 (-14.4%) at Re_λ = 53.3 — comparable to or larger than our low-Re_λ change and reversing the apparent Re_λ = 35.3 → 53.3 trend (slanted: C_2^0/C_0^0 rises 0.127 → 0.162; unslanted: drops 0.162 → 0.138) — so the link between the two data sets is unresolved (any low-Re_λ buildup before the R_λ ≥ 90 decrease is only an untested hypothesis), leaving the Re_λ → 10⁴ limit open.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- I. Fouxon, S. Lee, and C. Lee, Intermittency and collisions of fast sedimenting droplets in turbulence, Phys. Rev. Fluids 7, 124303 (2022), arXiv:2205.06972, https://arxiv.org/abs/2205.06972
- D. Buaria and K. R. Sreenivasan, Dissipation range of the energy spectrum in high Reynolds number turbulence, Phys. Rev. Fluids 5, 092601(R) (2020), arXiv:2004.06274, https://arxiv.org/abs/2004.06274
- P. J. Ireland, A. D. Bragg, and L. R. Collins, The effect of Reynolds number on inertial particle dynamics in isotropic turbulence. Part 2. Simulations with gravitational effects, J. Fluid Mech. 796, 659–711 (2016), arXiv:1507.07022, https://arxiv.org/abs/1507.07022
- P. Gualtieri, F. Picano, and C. M. Casciola, Anisotropic clustering of inertial particles in homogeneous shear flow, J. Fluid Mech. 629, 25–39 (2009), arXiv:0902.0893, https://arxiv.org/abs/0902.0893
- I. Fouxon and C. Lee, Extension of the Oseledets theorem and preferential concentration of particles that sediment in turbulence, Phys. Scr. 100, 095309 (2025), doi:10.1088/1402-4896/ae078e, https://doi.org/10.1088/1402-4896/ae078e
- S. B. Pope, Turbulent Flows, Cambridge University Press (2000)
