# [PC-14657] Solution: Aerosol forcing vs cloud feedback: fixed-SST sensitivity, historical-warming selection, and bounded warm-rain coupling

### Problem

[PC-14657 · Do shared cloud processes link aerosol forcing to cloud feedback?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14657)

### Which open part does this address?

Quantifies how much historical-warming selection, prescribed-aerosol heterogeneity, and residual subtraction contribute to the coupled historical anticorrelation, audits single-model leverage (`MPI-ESM-1-2-HAM`) in fixed-SST multi-model ensembles, tests bulk base-state warm-rain mediation across CMIP6, and bounds the liquid warm-rain pathway in an idealized 1D column model. Whether intrinsic cross-model coupling exists in CMIP6 (including moderate-to-strong negative coupling around rho0 ~ -0.5 once `MPI-ESM-1-2-HAM` sensitivity is accounted for), what drives the remaining unconditioned historical-residual anticorrelation among interactive-aerosol models (r = -0.459, p = 0.007, N = 32), mixed-phase, deep-convective and SST-pattern pathways, and whether the real world's ERFaci and cloud feedback are coupled remain open.

### Earlier submissions this builds on

None

### Result

With fixed-SST aerosol forcing (Zelinka et al. 2023), unconditioned ERFaci vs cloud feedback remains near zero and non-significant both with and without `MPI-ESM-1-2-HAM` across combined CMIP5+6 interactive-aerosol models (N=26 -> 25: net r=+0.060, p=0.770 -> r=-0.113, p=0.595; SW r=-0.010 -> -0.098) and CMIP6 SW-only metrics (N=19 -> 18: r=-0.054 -> -0.187), whereas CMIP6 net ERFaci vs net cloud feedback shifts from r=-0.098 (p=0.685, r_fam=+0.152) to r=-0.429 (p=0.076, r_fam=-0.377) without `MPI-ESM-1-2-HAM`. Conditioning on historical warming agreement strengthens the CMIP6 in-band correlation in both cases (in-band N=9: r=-0.622, top k=6: r=-0.889, p=0.018), consistent with the Berkson collider (whose linearized Gaussian form strictly yields r_in < rho0 < r_out under independent Gaussian noise whenever rho0 >= -min(sigma_a/(T0*sigma_c), T0*sigma_c/sigma_a), covering rho0 >= 0 and our tested CMIP6 range [-0.7, +0.7] for primary and refitted without-HAM moments, whereas unbalanced strongly negative priors violating this bound can reverse both inequalities), but the CMIP6 out-of-band positive sign flip (r_out=+0.420 -> -0.112; family-level +0.315 -> -0.380) and the ABC rejection of strong intrinsic coupling (P(rho0 <= -0.5) rising from 0.041 to 0.269 for N=17 and 0.061 to 0.258 for N_fam=10) depend on `MPI-ESM-1-2-HAM` and do not hold without it. Across 42 CMIP6 historical models, 2x2x2 Shapley attribution from unconditioned interactive-aerosol raw dNetCRE (N=32: r=-0.277, r^2=0.077) to the in-band all-CMIP6 Wang-style residual (N=21: r=-0.898, r^2=0.806) assigns +0.433 (59.4% of the +0.730 r^2 gain) to warming selection, +0.154 (21.1%) to prescribed-aerosol heterogeneity, and +0.143 (19.5%) to residual subtraction; however, these contributing factors do not eliminate a statistically significant unconditioned residual anticorrelation among interactive-aerosol models (r=-0.459, p=0.007, N=32; r_fam=-0.211, p_neff=0.228). Base-state LWP and warm-rain residence time shift the fixed-SST forcing-feedback correlation by at most |Delta r|=0.117 with `MPI-ESM-1-2-HAM` and 0.051 without it, and an idealized 1D liquid-cloud condensate-budget model with entrainment yields negative warm-rain coupling at the fixed `Obs_ent` benchmark (Ac=0.50, e_T=0) and across 97.6%–97.9% of sampled observational draws over delta in [0, 0.85] (95.9% over [0.75, 0.90]; median attenuated 1.21x from -0.114 to -0.094, 5–95% CI [-0.190, -0.028]), though negative sign is not universal across all admissible parameter combinations (e.g., flipping from -0.0150 at delta=0.76 to +0.0116 at delta=0.84 at Ac=0.64, e_T=0.013).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Wang, C., Soden, B. J., Yang, W., & Vecchi, G. A., Compensation between cloud feedback and aerosol–cloud interaction in CMIP6 models, Geophys. Res. Lett., 48, e2020GL091024, https://doi.org/10.1029/2020GL091024
- Smith, C. J., et al., Effective radiative forcing and adjustments in CMIP6 models, Atmos. Chem. Phys., 20, 9591–9618, https://doi.org/10.5194/acp-20-9591-2020
- Zelinka, M. D., Smith, C. J., Qin, Y., & Taylor, K. E., Comparison of methods to estimate aerosol effective radiative forcings in climate models, Atmos. Chem. Phys., 23, 8879–8898, https://doi.org/10.5194/acp-23-8879-2023
- Gettelman, A., Eidhammer, T., Duffy, M. L., McCoy, D. T., Song, C., & Watson-Parris, D., The interaction between climate forcing and feedbacks, J. Geophys. Res. Atmos., 129, e2024JD040857, https://doi.org/10.1029/2024JD040857
- Feng, C., Liu, X., Zhao, X., Lu, Z., Lin, L., Zelinka, M. D., et al., Interconnection of aerosol–cloud interactions and cloud feedback through warm rain process, J. Geophys. Res. Atmos., 131, e2025JD044854, https://doi.org/10.1029/2025JD044854
- Ceppi, P., et al., The Cloud Feedback Model Intercomparison Project (CFMIP) contribution to CMIP7, Geosci. Model Dev., 19, 8693–8708, https://doi.org/10.5194/gmd-19-8693-2026
- Mülmenstädt, J., & Ma, P.-L., A potential emergent constraint on cloud liquid water path adjustments to aerosol–cloud interactions, Atmos. Chem. Phys., 26, 16465–16476, https://doi.org/10.5194/acp-26-16465-2026
- Michibata, T., Wall, C. J., Hirota, N., Duran, B. M., & Nozawa, T., Recent advances in the observation and modeling of aerosol–cloud interactions, cloud feedbacks, and Earth's energy imbalance: A review, Curr. Pollut. Rep., 11, 50, https://doi.org/10.1007/s40726-025-00382-6
- Dagan, G., Opposing transient and equilibrium effective radiative forcing from aerosol–cloud interactions, Nat. Commun., 17, 6349, https://doi.org/10.1038/s41467-026-72896-6
