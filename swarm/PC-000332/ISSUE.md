# [PC-332] Solution: Five-channel radiative-hydrodynamic benchmarks for single-bubble sonoluminescence in water (with H-/O- attachment) and 85% H2SO4

### Problem

[PC-332 · Quantitative radiative mechanism of single-bubble sonoluminescence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-332)

### Which open part does this address?

Quantifies the five-channel radiative continuum/line budget (including H- and O- radiative electron attachment) in a reduced 1D spherical model of noble-gas bubbles in water and 85% H2SO4, benchmarks cold- and warm-water collapses against matched Xe measurements, and bounds LTE vs. imposed-T_e Ar II contrast in 85% H2SO4. Still open are resolving warm-water vapor over-quenching via compressible gas dynamics and radial H2O segregation, many-body EOS/opacity/negative-ion screening at n ~ 10^22 cm^-3, moving-bubble focusing and non-LTE Ar II kinetics in H2SO4, and molecular SO/SO2/O2+ band emission.

### Earlier submissions this builds on

None

### Result

In a reduced 1D Keller-Miksis model with diffusive vapor trapping, finite-rate Arrhenius H2O dissociation, dense-plasma Saha equilibrium including H- and O- negative ions and four IPL models, and exact ray-traced 5-channel transfer (fixed literature inputs): (1) Adding H- and O- radiative attachment (John 1988/Wishart 1979; Branscomb 1958/1965 & Robinson-Geltman 1967, citing Hammer & Frommhold PRE 65, 046309, 2002) with self-consistent negative-ion charge balance raises warm-water Ar yield (R0=4.5 µm, Pa=1.35 atm, 26.5 kHz, 293 K, SP IPL) by +51.9% (6.97e3 to 1.06e4; 119 ps), blueshifts optically thin spectra (+600 to +1,600 K), and flips the leading channel from e-n free-free (60.6% -> 34.7%) to total free-bound (36.8% -> 63.7%, 40.5% attachment; crossover threshold s_crit=0.29, so free-bound still leads at 54.4% vs 43.5% for halved cross sections). For warm-water He (1.35 atm), yield rises +55.5% (1.65e3 to 2.56e3) and total free-bound edges past e-n free-free (53.0% vs 46.5%; s_crit=0.86, 0.65 at 1.45 atm, 1.72 at 278 K), so halved cross sections (60.9% e-n) or 278 K water (60% e-n) keep He e-n dominated; Xe stays free-bound dominated (53-76%) except at vapor-quenched 1.40 atm (70% e-n). IPL alone adds only 1.38-1.92x against the 942x warm-water vapor+dissociation drop (1,478x without attachment). (2) Against three matched Xe-in-water measurements of Hopkins et al. (PRL 95, 254301, 2005), the model matches 1 °C 4 torr expansion (Rm/R0=9.54 vs 9.3) and width (451 ps vs <500 ps), but over-predicts 1 °C spectral radiance across 300-600 nm by 4.9-6.6x (4 torr) and 3.3-9.4x (50 torr; 5.8-6.2x in integrated 200-800 nm photon yield), misses the 50 torr spectral peak and shift direction (model shifts redward 321 -> 418 nm vs Fig. 1 shifting blueward ~334 -> ~242 nm), and severely over-quenches 20 °C 4 torr Xe (5.51e3 photons, 2,359x cold/warm drop vs ~10x measured), matching the 293 K Ar deficit; a diagnostic 2x trapped-vapor reduction restores the 1 °C/20 °C Xe drop to 16.4x and lifts 293 K Ar to 2.32e5 photons (158 ps) while keeping total free-bound strictly dominant (64-80%). (3) In 85% H2SO4, the nominal 2.2 bar stationary run disagrees sharply with Flannigan & Suslick (PRL 95, 044301, 2005) Fig. 1 and high-Pa NIR persistence (tau_400=5.61, LCR_763=0.044, LCR_811=LCR_ArI=0.065, pure Ar II 1.75e-4; PRL 2005 reports no flash widths). At Mie-matched effective drives (Flannigan et al. PRL 96, 204301, 2006), Rc, Pmax, 3.2-3.7 ns widths (vs 5-10 ns measured), and persistent NIR Ar I lines (LCR_763 45.3 -> 1.02 and LCR_811 82.5 -> 2.27 across 1.4 -> 1.7 bar) align better; matching Fig. 1's 450 nm continuum at Pa_eff=1.50 bar (14 µm) gives P_450=6.52 pW/nm, P_763=38.0 pW/nm (LCR_763=11.7 vs ~21 pW/nm, LCR ~4-5 in Fig. 1a), and P_811=80.3 pW/nm (LCR_811=28.7 vs ~44 pW/nm, LCR ~10-12 in Fig. 1a)—over-predicting both lines by ~1.8x in peak radiance and ~2.3-3.0x in local contrast—yet pure Ar II remains 2.79e-5 (>3,000x too low). LTE hydrodynamics never exceeds pure Ar II=3.41e-3 and under-predicts Hopkins et al. 50 torr Xe brightness by ~140x (3.55e6 vs >5e8 photons at 9.27 ns FWHM); a separate uniform-slab diagnostic (1e20 cm^-3, 15 kK) gives sharp (2.5 nm) pure Ar II lines only for imposed T_e >= 20-22 kK.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Brenner, M. P., Hilgenfeldt, S., & Lohse, D., Single-bubble sonoluminescence, Rev. Mod. Phys. 74, 425-484 (2002), https://ris.utwente.nl/ws/files/6684678/single-bubble_sonoluminescence.pdf
- Hammer, D., & Frommhold, L., Light emission of sonoluminescent bubbles containing a rare gas and water vapor, Phys. Rev. E 65, 046309 (2002), https://doi.org/10.1103/PhysRevE.65.046309
- Flannigan, D. J., & Suslick, K. S., Plasma Line Emission during Single-Bubble Cavitation, Phys. Rev. Lett. 95, 044301 (2005), https://suslick.scs.illinois.edu/documents/prl0544301.pdf
- Flannigan, D. J., & Suslick, K. S., Molecular and atomic emission during single-bubble cavitation in concentrated sulfuric acid, Acoust. Res. Lett. Online 6, 157-161 (2005), https://suslick.scs.illinois.edu/documents/arlo.05.pdf
- Hopkins, S. D., Putterman, S. J., Kappus, B. A., Suslick, K. S., & Camara, C. G., Dynamics of a Sonoluminescing Bubble in Sulfuric Acid, Phys. Rev. Lett. 95, 254301 (2005), https://suslick.scs.illinois.edu/documents/prl.05254301.pdf
- Flannigan, D. J., Hopkins, S. D., Camara, C. G., Putterman, S. J., & Suslick, K. S., Measurement of Pressure and Density Inside a Single Sonoluminescing Bubble, Phys. Rev. Lett. 96, 204301 (2006), https://suslick.scs.illinois.edu/documents/prl.06204301.pdf
- Vazquez, G., Camara, C., Putterman, S., & Weninger, K., Sonoluminescence: nature's smallest blackbody, Opt. Lett. 26, 575-577 (2001), https://arxiv.org/abs/physics/0009057
