# PC-15783: Spherical fluid and kinetic SIDM core-collapse calculations and lensing-bias audit for subhalo/host mass ratios 1e-8 to 1e-7

For spherical subhalos (10^5-10^6 M_sun in a 10^13 M_sun host at z=0.5) under two velocity-dependent SIDM models, with gravothermal-fluid runs cross-checked by kinetic DSMC, harmonic conductivity interpolation (alpha=1, beta=0.75) differs in the time to central density 10^3 rho_s from the (0.5, 0.90) calibration of van den Bosch & Tokayer by +19.6% to +12.5% for sigma_tilde=0.01-0.2 and by -7.7% to -31.2% for sigma_tilde=1-10. Spherical tidal truncation at r_t/r_s=1-5 shortens the fluid-model collapse time by 2.8-8.4x for sigma_tilde=0.05-5, and for a compact static Hernquist baryon model (BM10_c shape, sigma_tilde=0.5) the kinetic collapse time is 19.4% longer than the matched fluid result.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-15783

Limits: One host mass and redshift, spherical symmetry, static baryons and constant effective cross-section in the kinetic runs; kinetic seed scatter is about 1.7% at 1e5 particles, the collapse time shifts by 2.7% from 1e5 to 3e5 particles, and radii below about 0.013 r_s are not kinetically resolved. The Slone+2026 comparison uses an analytic approximation of the published description, not its numerical tables.
