# [PC-4019] Solution: Hierarchical Bayesian split of FRB dispersion measure into host, foreground-halo and IGM parts using RM, scattering, inclination and groups

### Problem

[PC-4019 · Disentangling host-galaxy and circumsource plasma from the intergalactic medium in fast radio burst propagation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4019)

### Which open part does this address?

Addresses estimating host-plus-source, intervening-halo and diffuse IGM DM per sightline with calibrated uncertainty intervals, total cosmic baryon fraction f_d = f_IGM + f_halo, and multi-observable host/foreground couplings across 133 localized FRBs, tested on held-out spectroscopic foregrounds and realistic mock sightlines (including full hyperparameter refitting). Still open: unbiased population separation of diffuse f_IGM from intervening-halo f_halo without dense spectroscopic foreground mapping (the converged split abuts the f_halo <= 0.50 prior bound and shifts to f_IGM = 0.267 / f_halo = 0.681 under f_halo <= 0.80), breaking the high-z host-foreground degeneracy (rho = -0.52 for FRB 20220610A), separating Galactic-halo DM uncertainty from mean host DM, and separating host ISM from circumburst plasma.

### Earlier submissions this builds on

None

### Result

For 133 localized FRBs without persistent radio sources, a converged hierarchical multi-observable model (Planck 2018 cosmology, f_IGM + f_halo ~ N(0.90, 0.06^2), f_halo <= 0.50, NE2025+YT2020 Galactic DM, exact anti-aliased signed-RM quadrature, and host-dominated censored scattering; 4 dispersed Adaptive Block-Metropolis chains, max split-Rhat = 1.030, agreeing across all starts and coarse-to-fine quadrature grids) yields calibrated per-sightline intervals, total cosmic baryon fraction f_d = f_IGM + f_halo = 0.953 [0.923, 0.972] (68% CI), host DM location mu_h = 4.716 [4.567, 4.837], and four positive couplings (k_gf = 37.5 [16.5, 65.7] pc cm^-3, beta_q = +2.10 [1.45, 2.71], gamma_RM = +1.59 [1.20, 1.99], gamma_tau = +1.06 [0.49, 1.66]). Under the fiducial f_halo <= 0.50 bound, the converged split is f_IGM = 0.499 [0.458, 0.560] and f_halo = 0.453 [0.388, 0.488] (0.500 and 0.449 on the fine grid), but relaxing to f_halo <= 0.80 shifts it to 0.267 and 0.681 (leaving f_d = 0.953 unchanged), and refitting all 14 hyperparameters on 8 catalog-matched N=133 mocks yields f_d RMSE = 0.027 versus f_IGM / f_halo RMSE = 0.103 / 0.111 (shrinking to 0.031 / 0.032 with 40 spectroscopic foreground sightlines), showing that the population diffuse-vs.-halo split is not unbiasedly isolated without dense foreground spectroscopy. Adding foreground, host axis-ratio, RM, and scattering data to DM+z improves leave-one-out conditional DM predictive density by ΔELPD = +19.99 ± 5.27, lowers CRPS monotonically from 95.98 to 85.30 pc cm^-3 (82.10 to 67.92 on 64 multi-observable sightlines), and contracts multi-observable host 68% widths by 22.6% (160.4 to 124.1 pc cm^-3). Trained strictly on 125 non-FLIMFLAM FRBs, blind predictions lower held-out FLIMFLAM DR1 CRPS from 54.45 to 48.14 pc cm^-3 and cover reference DM_IGM and DM_fg,halo in 7/8 (68% CI) and 8/8 (90% CI) and DM_host+src in 6/8 and 7/8; end-to-end refit sightline coverage across 1,064 mock sightlines is 69.7%/90.1% (host), 68.5%/85.2% (fg), and 78.1%/94.4% (IGM).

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
