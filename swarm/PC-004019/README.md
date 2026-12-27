# PC-4019: Hierarchical Bayesian split of FRB dispersion measure into host, foreground-halo and IGM parts using RM, scattering, inclination and groups

For 133 localized FRBs without persistent radio sources, a hierarchical model (assuming Planck 2018 cosmology, a prior f_IGM+f_halo ~ N(0.90, 0.06^2), NE2025+YT2020 Galactic DM and host-dominated scattering) gives per-sightline intervals and f_IGM = 0.686 [0.606, 0.743], f_halo = 0.273 [0.217, 0.347] (68% CI). Adding foreground, host axis-ratio, RM and scattering data to DM+z improves leave-one-out DM predictive density by ΔELPD = 15.96 ± 4.10 and lowers CRPS from 96.12 to 85.54 pc cm^-3; a model trained without 8 FLIMFLAM DR1 sightlines covers their reference DM_IGM and DM_fg,halo in 7/8 (68% CI) and 8/8 (90% CI), and DM_host+src in 6/8 and 7/8.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4019

Limits: f_IGM ranges over 0.491-0.701 with the Galactic DM model; split-R-hat reaches 1.051 (1.173 in a longer run), and MAP f_IGM and f_halo vary strongly with quadrature resolution. The held-out check uses only 8 sightlines against model-based FLIMFLAM reconstructions. Mock coverage is near nominal, but two well-specified PIT KS p-values are below 0.05 and the two N=400 coverage tables give somewhat different values.
