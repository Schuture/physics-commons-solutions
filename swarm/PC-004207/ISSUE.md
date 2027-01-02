# [PC-4207] Solution: Proton parallel mean free paths in 9 Wind and PSP intervals: GS95 gyroresonance, slab power, magnetic mirroring and sharp bends

### Problem

[PC-4207 · Parallel scattering of energetic protons in critically balanced solar-wind turbulence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4207)

### Which open part does this address?

Addresses whether measured near-parallel fluctuations can explain observationally fitted proton parallel mean free paths and how much mirroring and sharp-bend scattering contribute on 4 Wind 1 AU SEP events (Lang et al. 2024), and compares these same transport models against Chen et al. (2024, Eq. 4)'s 1D slab-QLT radial fit on 5 Parker Solar Probe inner-heliosphere intervals (0.062-0.419 AU). It does not settle which mechanism acts or whether slab power explains observed PSP proton transport: no independent observational SEP mean free path constraint is tested on the 5 PSP intervals, 3D curvature at proton gyroradius scales is not directly measured, sharp-bend scattering rates remain strongly sensitive to the non-adiabatic scattering prescription (smooth Birmingham kernel vs. sharp step threshold), radially coupled transport inversions over 0.05-1 AU are not done, and SEP self-generated waves (possibly needed for GLE 71) are not modelled.

### Earlier submissions this builds on

None

### Result

For 4 Wind 1 AU SEP intervals (compared against Lang et al. 2024 observationally fitted proton parallel mean free paths) and 5 Parker Solar Probe intervals at 0.062-0.419 AU (compared strictly as model-to-model comparisons against Chen et al. 2024 Eq. 4, a fit to 1D slab-QLT calculations from PSP magnetic spectra rather than an observational SEP transport constraint), quasilinear model calculations give pure sharp-resonance GS95 mean free paths (|mu|>0.05, whole-interval variance dB_tot2) 3.1e3-7.5e8 times the Lang et al. observed values at 10 keV-300 MeV (broadened or exponential-envelope variants tested on one Wind interval at 10 MeV: 3.1-14.5 times) and 3.2e4-5.6e10 times Chen et al.'s 1D slab-QLT fit on PSP. GS95 plus mirroring from measured B(s) remains 2.9-3.1e6 times above the observed Wind SEP targets (and 55-1.5e6 times above Chen et al.'s PSP 1D slab-QLT fit) at 10 keV-10 MeV. Putting required slab fractions (`f_crit`) and measured multi-angle 95% upper bounds (`f_u95`) in the same normalisation—fractions of each interval's multi-angle fitted inertial-range amplitude `dB2_fit` (where `dB2_fit/dB_tot2 = 0.64-2.83` across the 8 multi-angle intervals; single-bin `wind_20120517` retains `dB2_fit = dB_tot2`)—and solving consistently with the finite-collisionality VFP solver (`solve_coupled_vfp_or_asymp`) gives: on the 3 non-GLE Wind 1 AU observed SEP intervals, slab gyroresonance plus mirroring matches the observed targets with `0.3-3.7%` of `dB2_fit` (`0.4-10.4%` of `dB_tot2`) at 100 keV-100 MeV (all within their measured multi-angle upper bounds `<=5.0%`, `<=55.0%`, `<=65.5%`); on quiet GLE 71 (`wind_20120517`), it requires `16.9-54.0%` at 100 keV-100 MeV (exceeding the 1 AU hierarchical multi-angle 95% upper bound `32.0%` at 10-100 MeV, exceeding 100% at 10-100 MeV under direct VFP, and rising to `36.7-152.8%` if normalised to its single-bin `perp_70_90` inertial-range amplitude `0.35-0.46 dB_tot2`); and in model-to-model comparisons on the 5 PSP intervals (withdrawing conclusions about whether slab power explains observed PSP transport), reproducing Chen et al.'s Eq. 4 1D slab-QLT fit with finite-collisionality wave-dispersive slab plus mirroring requires `17.7-86.3%` of `dB2_fit` at 100 keV, `14.0-33.7%` at 10 MeV, and `3.8-19.9%` at 100 MeV, exceeding the interval's own multi-angle 95% upper bound on `psp_E05_013au` (`<=16.0%`, `dB2_fit = 2.34 dB_tot2`) over 10 keV-30 MeV (not at 100-300 MeV, where `f_crit = 15.0%` and `7.8%` and the 16% composite gives `0.0255` and `0.0274 AU` [pure slab `0.0256` and `0.0277 AU`] vs. Chen et al.'s `0.0262` and `0.0375 AU`) and on `psp_E05_045au` (`<=40.0%`, `dB2_fit = 0.64 dB_tot2`) at `<=1 MeV` (`<=300 keV` using profiled `A(f_u95)`). At 100 keV on `psp_E05_013au`, 100% of `dB2_fit` as slab gives `3.16e-3 AU` (below Chen et al.'s `5.70e-3 AU`), whereas 100% of whole-interval `dB_tot2` (`6.38e-3 AU`) and the model-independent near-radial spectral bound `par_UB` (`6.37e-3 AU`) exceed `5.70e-3 AU`. Adding de-biased sharp-bend curvature scattering (bias calibrated on synthetic fields) to GS95 plus mirroring is strongly prescription-dependent across the three non-adiabatic rules tested (and `beta_B=1` is not bracketed by `beta_B=0.5` and the sharp step): over 10 keV-300 MeV, on 2022-04-02 (observed 0.48-0.60 AU) `beta_B=1` gives 0.24-0.69 AU, `beta_B=0.5` gives 0.079-0.160 AU (well below target), and the sharp step gives 0.108-93.4 AU (reverting to GS95 plus mirroring at 300 keV-10 MeV where de-biased `P(kappa_hat*l/C > 1) = 0`); on 2011-08-09 (observed ~0.50 AU) `beta_B=1` gives 0.153-0.218 AU, `beta_B=0.5` gives 0.049-0.110 AU, and the sharp step gives 0.056-0.220 AU; on 2022-01-20 `beta_B=1` gives 14.2-66.6 AU (`beta_B=0.5`: 0.48-3.74 AU; step: 17.2-4.34e4 AU); and on GLE 71 all three rules give at least 267 AU.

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
