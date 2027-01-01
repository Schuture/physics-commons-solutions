# [PC-4207] Solution: Proton parallel mean free paths in 9 Wind and PSP intervals: GS95 gyroresonance, slab power, magnetic mirroring and sharp bends

### Problem

[PC-4207 · Parallel scattering of energetic protons in critically balanced solar-wind turbulence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4207)

### Which open part does this address?

Addresses whether measured near-parallel fluctuations can explain the parallel mean free path and how much mirroring and sharp-bend scattering contribute, for these intervals and models. It does not settle which mechanism acts: 3D curvature at proton gyroradius scales is not directly measured, sharp-bend scattering rates remain strongly sensitive to the non-adiabatic scattering prescription (smooth Birmingham kernel vs. sharp step threshold), radially coupled transport inversions over 0.05-1 AU are not done, and SEP self-generated waves (possibly needed for GLE 71) are not modelled.

### Earlier submissions this builds on

None

### Result

For 9 Wind and Parker Solar Probe intervals (0.062-1 AU), quasilinear model calculations give pure sharp-resonance GS95 mean free paths (|mu|>0.05) 3.1e3-5.6e10 times the empirical or fitted values at 10 keV-300 MeV (broadened or exponential-envelope variants tested on one interval at 10 MeV: 3.1-14.5 times), and GS95 plus mirroring from measured B(s) remains 2.9-3.1e6 times too long at 10 keV-10 MeV. Evaluating slab gyroresonance plus mirroring with the finite-collisionality VFP solver (`solve_coupled_vfp_or_asymp`) reaches the target with a slab power fraction of 0.4-10.4% at 100 keV-100 MeV only in the 3 non-GLE Wind 1 AU intervals (and 16.9-54.0% in the 17 May 2012 GLE 71 interval, exceeding 100% at 10-100 MeV under direct VFP), whereas in the 5 PSP intervals (where the target mean free path is shorter than the track) it requires 39.7-115.0% (>100%) slab power at 100 keV (at 100 keV on `psp_E05_013au`, even 100% slab gives 6.38e-3 AU vs. the 5.70e-3 AU target), 13.0-78.6% at 10 MeV, and 4.1-35.0% at 100 MeV—exceeding measured multi-angle slab upper bounds on `psp_E05_013au` (<=16.0%) across 10 keV-300 MeV and on `psp_E05_045au` (<=40.0%) at <=300 keV. Adding de-biased sharp-bend curvature scattering (bias calibrated on synthetic fields) to GS95 plus mirroring is strongly prescription-dependent across the three non-adiabatic rules tested (and beta_B=1 is not bracketed by beta_B=0.5 and the sharp step): over 10 keV-300 MeV, on 2022-04-02 (target 0.48-0.60 AU) beta_B=1 gives 0.24-0.69 AU, beta_B=0.5 gives 0.079-0.160 AU (well below target), and the sharp step gives 0.108-93.4 AU (reverting to GS95 plus mirroring at 300 keV-10 MeV where de-biased P(kappa_hat*l/C > 1) = 0); on 2011-08-09 (target ~0.50 AU) beta_B=1 gives 0.153-0.218 AU, beta_B=0.5 gives 0.049-0.110 AU, and the sharp step gives 0.056-0.220 AU; on 2022-01-20 beta_B=1 gives 14.2-66.6 AU (beta_B=0.5: 0.48-3.74 AU; step: 17.2-4.34e4 AU); and on GLE 71 all three rules give at least 267 AU.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Chandran, B. D. G., Scattering of energetic particles by anisotropic magnetohydrodynamic turbulence with a Goldreich-Sridhar power spectrum, Phys. Rev. Lett. 85, 4656, https://arxiv.org/abs/astro-ph/0008498
- Oughton, S., & Matthaeus, W. H., Critical Balance and the Physics of MHD Turbulence, ApJ 897, 37, https://arxiv.org/abs/2006.04677
- Lemoine, M., Particle transport through localized interactions with sharp magnetic field bends in magnetohydrodynamic turbulence, J. Plasma Phys. 89, 175890501, https://arxiv.org/abs/2304.03023
- Chen, X., Giacalone, J., Guo, F., & Klein, K. G., Parallel Diffusion Coefficient of Energetic Charged Particles in the Inner Heliosphere from the Turbulent Magnetic Fields Measured by Parker Solar Probe, ApJ, https://arxiv.org/abs/2403.08141
- Lang, J. T., Strauss, R. D., Engelbrecht, N. E., van den Berg, J. P., Dresing, N., Ruffolo, D., & Bandyopadhyay, R., A Detailed Survey of the Parallel Mean Free Path of Solar Energetic Particle Protons and Electrons, ApJ, https://arxiv.org/abs/2406.05765
- Bell, A. R., Matthews, J. H., Taylor, A. M., & Giacinti, G., Cosmic ray transport and acceleration with magnetic mirroring, MNRAS 539, 1236, https://arxiv.org/abs/2504.06140
- Kempski, P., Fielding, D. B., Quataert, E., Ewart, R. J., Grete, P., Kunz, M. W., Philippov, A. A., & Stone, J., Self-Similar Cosmic-Ray Transport in High-Resolution Magnetohydrodynamic Turbulence, arXiv:2507.10651, https://arxiv.org/abs/2507.10651
- Lübke, J., Effenberger, F., Wilbert, M., Fichtner, H., & Grauer, R., Anisotropic Cosmic Ray Transport in Strong MHD Turbulence due to Magnetic Mirroring and Resonant Curvature Scattering, Open J. Astrophys., https://arxiv.org/abs/2509.15320
