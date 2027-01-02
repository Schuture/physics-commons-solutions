# [PC-2662] Solution: Direction-separated energy partition from 13 MMS/THEMIS crossings with matched suprathermal limits and a model of turbulent radiation-belt seeding

### Problem

[PC-2662 · Spatiotemporal energy repartitioning, wave radiation, and radiation-belt seeding in turbulent reconnection outflows](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2662)

### Which open part does this address?

Addresses direction-separated energy-flux partitioning across 13 original MMS/THEMIS crossings (with a separate same-mission THEMIS conjunction check and matched-energy suprathermal budgets), a frequency-filtered fluctuation Poynting estimate tested against surrogate nulls and multi-diagnostic wave-mode checks without claiming wave-mode identification, and a parameterized model estimate of turbulent seeding of 30-300 keV radiation-belt electrons. Open: a same-mission multi-year statistical survey of strictly Earthward outflows from mid-tail to flow braking, multi-spacecraft wave-mode (e.g., KAW) identification and attribution of outward Poynting flux to specific confined turbulent sources, and self-consistent 3D global kinetic or hybrid simulations with wave-particle scattering, precipitation losses, and field back-reaction.

### Earlier submissions this builds on

None

### Result

Separating flow directions with signed X fluxes across the 13 original MMS and THEMIS crossings (X_GSM = -24.15 to -8.62 R_E) shows that 4/5 mid-tail MMS events and MMS_20190831 have net tailward ion fluxes—with MMS_20170706 (median vx = -670.5 km/s) and MMS_20170801 (-558.1 km/s) 100% tailward—while the other three mid-tail MMS crossings average 1.02% bulk-flow share (0.69% on Earthward vx > 0 samples) vs. 0.50% (0.51% for vx > 0) in braking, and all mid-tail events are MMS while all braking events are THEMIS; accordingly, the cross-mission mid-tail-to-braking bulk-flow trend is withdrawn. Within the single-mission Earthward-dominated THEMIS subset alone (7 original crossings, 3 dates), bulk kinetic share declines from 3.09% (4.13% for vx > 0) at THC_20090227 (-16.69 R_E) to 0.75% at -11 R_E (N=4) and 0.01% at -9.58 to -8.62 R_E (N=2), while ion enthalpy share falls from 58.60% to 36.12% to 4.13%; adding same-mission mid-tail/transition probes THB_20090227 (-20.06 R_E, 96.5% Earthward, bulk kinetic share 4.93%) and THC_20090317 (-15.48 R_E, 76.2% Earthward, 3.59%) on the same conjunction windows shows that only the bulk kinetic energy share decreases monotonically inward along the 5-SC 2009-02-27 ordering (THB 4.93% -> THC 3.09% -> THE 1.46% -> THD 0.63% -> THA 0.44%), alongside an inward drop across the 2-SC 2009-03-17 pair (THC 3.59% -> THE 0.47%), while on 2009-02-27 THE, THD, and THA are within 0.12 R_E of each other in X (-11.08 to -10.96 R_E) and v_x itself is not monotonic (median v_x runs 101.8, 14.4, 13.7, 22.7, 69.1 km/s from THB inward to THA, and the 95th percentile rises from 202.8 km/s at THD to 247.8 km/s at THA). Using strictly matched cross-mission suprathermal limits (77-300 keV ions, 60-300 keV electrons) with unbiased piecewise power-law quadrature (eliminating a +21%-26% coarse-SST linear-trapezoidal bin bias), the braking-zone suprathermal flux share is 0.75% (0.70% for vx > 0; linear trapezoid 0.91%; vs. 0.19% mid-tail MMS and 0.33% at THC_20090227), braking ion energy density is 0.0118 nPa (5.35x all mid-tail MMS, 3.35x MMS vx > 0, 8.83x vs. THC_20090227; linear trapezoid 0.0144 nPa; discrete >=70 / >=75 keV SST cutoffs 0.0157 / 0.0117 nPa), and braking electron energy density is 0.00215 nPa (10.97x all mid-tail MMS, 6.70x MMS vx > 0). At a 0.05 Hz cutoff, high-pass fluctuation Poynting flux is 20.1% of S_tot in mid-tail MMS and 3.2% in braking THEMIS (dropping 25%-36% in fast flows in the plasma rest frame), but <|S_par|/|S|> (0.51-0.69) matches circular-shift uncorrelated surrogate nulls (0.50-0.68) within 0.021 on all 13 events, 20 s coherent wave-packet fraction is 0.0% on all 7 THEMIS events, plasma-frame dE_perp-dB_perp coherence is weak (0.01-0.05 MMS, 0.11-0.28 THEMIS), and magnetic compressibility exceeds KAW predictions by 1.2x-4.0x on all 7 THEMIS events, and 4-spacecraft MMS k(f) phase-differencing confirms 49%-77% Doppler convection in fast jets and non-KAW dispersion across all 6 MMS events, so the claim of field-aligned kinetic Alfven wave radiation is withdrawn. In an equatorial guiding-center model with three dipolarization pulses and an assumed, parameterized braking-zone μ-diffusion (ν0 = 0.005 s^-1), 30-300 keV electron seed energy trapped in L = 4.5-6.5 is 17.882 TJ, against 11.386 TJ for adiabatic transport (1.57x), and 0.179 TJ for a single turbulent pulse.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Nakamura et al., Multi-Scale Energy Conversion in Magnetotail Reconnection, arXiv:2407.09670, https://arxiv.org/abs/2407.09670
- Stawarz et al., Turbulence in Magnetic Reconnection, arXiv:2407.20787, https://arxiv.org/abs/2407.20787
- Rajhans et al., Energy partitioning between thermal and non-thermal electrons and ions in magnetotail reconnection, arXiv:2504.17928v2, https://arxiv.org/abs/2504.17928v2
- Waters, Eastwood et al., Structure of energy flux densities in Earth's magnetotail reconnection regions: Bridging simulation and observation, arXiv:2611.02870v1, https://arxiv.org/abs/2611.02870v1
