# [PC-4019] Solution: Hierarchical Bayesian split of FRB dispersion measure into host, foreground-halo and IGM parts using RM, scattering, inclination and groups

### Problem

[PC-4019 · Disentangling host-galaxy and circumsource plasma from the intergalactic medium in fast radio burst propagation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4019)

### Which open part does this address?

Addresses estimating host-plus-source, intervening-halo and diffuse IGM DM per sightline with calibrated uncertainty intervals (conditioned on the cosmic baryon prior), multi-observable host/foreground couplings, and conditional DM-predictive gains over a matched two-component DM+z baseline across 133 localized FRBs, tested on held-out spectroscopic foregrounds and realistic mock sightlines (including full hyperparameter refitting). Still open: prior-independent measurement of total cosmic baryon fraction f_d = f_IGM + f_halo (which shifts from fiducial 0.953 to unphysical 1.085 [1.013, 1.158] under a flat prior on [0.45, 1.30], signaling model misspecification in the stationary host-DM, survey-selection, or cosmic-PDF assumptions), unbiased population separation of diffuse f_IGM from intervening-halo f_halo without dense spectroscopic foreground mapping (the converged split abuts f_halo <= 0.50 and shifts to 0.267 / 0.681 under f_halo <= 0.80), breaking the high-z host-foreground degeneracy (rho = -0.52 for FRB 20220610A), separating Galactic-halo DM uncertainty from mean host DM, and separating host ISM from circumburst plasma.

### Earlier submissions this builds on

None

### Result

For 133 localized FRBs without persistent radio sources, a converged hierarchical multi-observable model (Planck 2018 cosmology, fiducial f_d = f_IGM + f_halo ~ N(0.90, 0.06^2) truncated to [0.45, 0.98], f_halo <= 0.50, NE2025+YT2020 Galactic DM, exact anti-aliased signed-RM quadrature, and host-dominated censored scattering; 4 dispersed Adaptive Block-Metropolis chains, max split-Rhat = 1.030, agreeing across all starts and coarse-to-fine quadrature grids) yields four positive host/foreground coupling slopes that are insensitive to the cosmic baryon prior (k_gf = 37.5 [16.5, 65.7] pc cm^-3, beta_q = +2.10 [1.45, 2.71], gamma_RM = +1.59 [1.20, 1.99], gamma_tau = +1.06 [0.49, 1.66]), calibrated per-sightline intervals under the assumed prior, and conditional DM-predictive gains driven primarily by Faraday RM and host inclination. Conditioned on the fiducial prior, the posterior gives f_d = 0.953 [0.923, 0.972] (68% CI), f_IGM = 0.499 [0.458, 0.560], f_halo = 0.453 [0.388, 0.488] (0.500 and 0.449 on the fine grid), F_IGM = 0.249 [0.149, 0.416], and host DM location mu_h = 4.716 [4.567, 4.837] (median 111.7 pc cm^-3). However, both f_d and the diffuse-vs.-halo split—and all quantities conditioned on them—are prior-dependent: replacing the N(0.90, 0.06^2) prior and 0.98 cap with a flat prior on [0.45, 1.30] (f_IGM <= 1.30, max Rhat = 1.025) shifts f_d into the unphysical region 1.085 [1.013, 1.158] (90% CI [0.966, 1.214]) and shifts f_IGM -> 0.649, F_IGM -> 0.444, mu_h -> 4.502 (median host DM 90.2 pc cm^-3), 133-FRB median sightline DM_host+src (116.7 -> 94.7 pc cm^-3) and DM_IGM (105.3 -> 133.9 pc cm^-3), and FRB 20220610A Stage 4 DM_host+src (325 -> 263 pc cm^-3) and DM_IGM (527 -> 612 pc cm^-3). Because well-specified mocks with true f_d = 0.900 show no upward bias under the same flat prior (0.809 and 0.929), f_d > 1 implies model misspecification—primarily a stationary pure log-normal host-DM model and unmodeled redshift-dependent selection/excess-DM sightlines (adding host evolution alpha_z ln(1+z) gives alpha_z = +1.11 [+0.22, +1.89] and pulls f_d down to 1.029 [0.935, 1.111]), alongside cosmic-PDF shape mismatch and modest Galactic-DM uncertainty. Independently, relaxing f_halo <= 0.80 shifts the split to 0.267 / 0.681 (or 0.404 / 0.667 with f_d = 1.064 under flat f_d), and refitting all 14 hyperparameters on 8 catalog-matched N=133 mocks yields f_IGM / f_halo RMSE = 0.103 / 0.111 (shrinking to 0.031 / 0.032 with 40 spectroscopic foreground sightlines). Evaluated against a matched DM+z baseline (T0) that already uses the same two-component cosmic model and identical priors (separating the +13.48 ± 4.81 ELPD / 96.20 -> 91.12 CRPS shift of switching 1-comp to 2-comp cosmic PDFs with no auxiliary data), adding all four auxiliary layers (T0 -> T4) improves leave-one-out conditional DM predictive density by ΔELPD = +7.27 ± 3.20 (+8.76 ± 2.72 on 64 multi-observable sightlines), lowers CRPS from 91.12 to 85.30 pc cm^-3 (79.81 to 67.92 on multi-obs 64) and RMSE from 168.0 to 157.0 pc cm^-3, and contracts multi-observable host 68% widths by 24.0% (163.2 to 124.1 pc cm^-3). Marginal ranking over matched T0 is Faraday RM (+6.67 ± 3.11 ELPD, CRPS -4.34) > host b/a (+2.75 ± 1.52, CRPS -1.69) > censored tau (+1.04 ± 1.78, CRPS -1.01) > wide-field Gfinder X (-0.68 ± 1.05 all, -0.58 ± 0.89 on the 20 Gfinder sightlines, CRPS -0.06), showing no net out-of-sample predictive gain from Gfinder X alone. Trained strictly on 125 non-FLIMFLAM FRBs against the same matched two-component T0 baseline, blind T4 predictions lower held-out FLIMFLAM DR1 CRPS from 51.74 to 48.14 pc cm^-3 (-7.0%) and improve ELPD from -48.68 to -48.11 (held-out LPPD -48.63 to -47.49), covering reference DM_IGM and DM_fg,halo in 7/8 (68% CI) and 8/8 (90% CI; vs. 6/8 and 6/8 FG for T0) and DM_host+src in 6/8 and 7/8; end-to-end refit sightline coverage across 1,064 mock sightlines is 69.7%/90.1% (host), 68.5%/85.2% (fg), and 78.1%/94.4% (IGM).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Connor, L., Ravi, V., Sharma, K., et al., A gas-rich cosmic web revealed by the partitioning of the missing baryons, Nature Astronomy 9, 1226, arXiv:2409.16952, https://arxiv.org/abs/2409.16952
- Khrykin, I. S., Ata, M., Lee, K.-G., et al., FLIMFLAM DR1: The First Constraints on the Cosmic Baryon Distribution from 8 FRB sightlines, arXiv:2402.00505, https://arxiv.org/abs/2402.00505
- Khrykin, I. S., Tejos, N., Prochaska, J. X., et al., Magnetic fields in galactic environments probed by fast radio bursts, arXiv:2509.08896, https://arxiv.org/abs/2509.08896
- Gordon, A. C., Fong, W., Simha, S., et al., A Fast Radio Burst in a Compact Galaxy Group at $z \sim 1$, arXiv:2311.10815, https://arxiv.org/abs/2311.10815
- Macquart, J.-P., Prochaska, J. X., McQuinn, M., et al., A census of baryons in the Universe from localized fast radio bursts, Nature 581, 391, arXiv:2005.13161, https://arxiv.org/abs/2005.13161
- Mas-Ribas, L., & James, C. W., A $\tau$–$\mathrm{DM}$ relation for FRB hosts?, arXiv:2508.13317, https://arxiv.org/abs/2508.13317
- Verdi, F. M., Ravi, V., Sherman, M. B., et al., Tracing the Host-Galaxy Environments of FRBs with a New Sample of Localized Sources Detected with the DSA-110, arXiv:2609.30616, https://arxiv.org/abs/2609.30616
- Marnoch, L., Ryder, S. D., Simha, S., et al., An Empirical Relationship Between Fast Radio Burst Dispersion Measure and Host Galaxy Inclination, arXiv:2610.13062, https://arxiv.org/abs/2610.13062
- Wang, J., & Fang, T., Foreground Groups and Host-Galaxy Geometry in the Dispersion-Measure Scatter of Fast Radio Bursts, arXiv:2610.23333, https://arxiv.org/abs/2610.23333
- Zhou, Q., Gao, R., Li, Z., & Zhu, Z.-H., Probabilistic foreground diagnostics from dispersion measure excess in individual fast radio bursts, arXiv:2611.28068, https://arxiv.org/abs/2611.28068
- Haario, H., Saksman, E., & Tamminen, J., An adaptive Metropolis algorithm, Bernoulli 7(2), 223–242, doi:10.2307/3318737, https://doi.org/10.2307/3318737
- Goodman, J., & Weare, J., Ensemble samplers with affine invariance, Commun. Appl. Math. Comput. Sci. 5(1), 65–80, doi:10.2140/camcos.2010.5.65, https://doi.org/10.2140/camcos.2010.5.65
