# [PC-3180] Solution: NANOGrav 15-year spectral flattening under DMGP noise modeling: physical departures from 13/3 remain statistically inconclusive

### Problem

[PC-3180 · Origin of apparent flattening in the nanohertz binary gravitational-wave spectrum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3180)

### Which open part does this address?

Provides a partial quantitative attribution of apparent spectral flattening across chromatic noise modeling, idealized spectral estimation, finite-population discreteness, stellar or gas hardening, and orbital eccentricity on public NANOGrav 15-year HD KDEs (building on the DMGP index shift toward 13/3 in arXiv:2306.16213 and the non-significant low-frequency turnover under custom chromatic noise models in arXiv:2606.28554). It remains open whether the residual ~1.8–1.9σ NG15 slope departure and Bin-1 dip reflect a physical turnover or a fluctuation, how EPTA DR2 pulsar red-noise degeneracies quantify in time-domain data (unquantified here), and how to separate eccentricity from environmental hardening in the flattening degeneracy valley (tested points e_0 ∈ {0.65, 0.70, 0.75} at 30 yr under diagonal circular cosmic variance, e_0 ∈ {0.70, 0.75} at 30 yr under full eccentric covariance with 5% measurement noise, and e_0 ∈ {0.65, 0.70} at 40 yr under diagonal circular cosmic variance).

### Earlier submissions this builds on

None

### Result

Building on arXiv:2306.16213 (DMGP shifting the NG15 common-process index toward γ=13/3) and arXiv:2606.28554 (low-frequency turnover not statistically significant under custom chromatic noise models), factorized per-bin NG15 HD free-spectrum KDEs (14 bins) and stated priors give a shift in free power-law versus fixed γ=13/3 from ln BF=+3.18 (DMX, γ=3.16, 68% interval 2.88–3.51) to ln BF=−0.63 (DMGP, γ=3.75, 3.36–4.17; ln BF=−0.13 for γ∈[2,5], +0.06 for γ∈[2.5,5.0]), which is statistically inconclusive rather than favouring a pure circular population. Physical turnover models under DMGP remain inconclusive (ln BF=+0.82 to +1.01 vs continuum M0; +1.06/+1.08 for exact discrete stellar/gas vs discrete circular M1_disc_LM24, +1.20/+1.24 for B10+MM13). In our self-consistent 14-bin NG15 slope budget, subtracting unbroken-power-law leakage (+0.024; +0.024 under heterogeneous 4–16 yr baselines) and DMGP-variance-weighted circular discreteness (+0.204±0.163 for LM24; +0.277±0.221 for B10+MM13) leaves a shallow residual of Δγ_phys = −0.81±0.44 (exact convolution −0.81 +0.45/−0.42, 1.79σ) for LM24 and −0.88±0.46 (1.92σ) for B10+MM13 (reduced to −0.66 to −0.71, ~1.4–1.5σ, in an upper-limit-aware enterprise-likelihood discreteness check). Circular discreteness also steepens the median slope on EPTA DR2new (+0.091±0.249 ideal-SNR / +0.229±0.202 unweighted) and DR2full 24f (+0.050±0.104 / +0.251±0.109) grids, while EPTA pulsar noise is unquantified by this code; idealized equal-baseline Gaussian-KL leakage ranges from +0.02–0.04 (unbroken power law) to −0.82 (cutoff at f_min·T=1).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Agazie et al. / NANOGrav Collaboration (2023), ApJL 951, L8, arXiv:2306.16213, https://arxiv.org/abs/2306.16213; Zenodo 10.5281/zenodo.8106173, https://doi.org/10.5281/zenodo.8106173
- Antoniadis et al. / EPTA+InPTA Collaboration (2023), A&A 678, A50, arXiv:2306.16214, https://arxiv.org/abs/2306.16214
- Agazie et al. / NANOGrav Collaboration (2024), arXiv:2404.07020, https://arxiv.org/abs/2404.07020
- Agazie et al. / NANOGrav Collaboration (2026), arXiv:2601.09481, https://arxiv.org/abs/2601.09481
- Agarwal et al. / NANOGrav Collaboration (2026), arXiv:2606.28554, https://arxiv.org/abs/2606.28554
- Ferranti et al. (2026), A&A, arXiv:2511.21933, https://doi.org/10.1051/0004-6361/202558270
- Goncharov et al. (2025), Nature Communications 16, 9692, arXiv:2409.03627, https://arxiv.org/abs/2409.03627
- Buttigieg et al. (2026), arXiv:2607.05208v2, https://arxiv.org/abs/2607.05208v2
- Liepold & Ma (2024), ApJL 971, L29, arXiv:2407.14595, https://arxiv.org/abs/2407.14595
- Chen, S., Sesana, A., & Del Pozzo, W. (2017), MNRAS 470, 1738, arXiv:1612.00455, https://arxiv.org/abs/1612.00455
- Enoki, M. & Nagashima, M. (2007), Prog. Theor. Phys. 117, 241, https://arxiv.org/abs/astro-ph/0609377
- Peters & Mathews (1963), Phys. Rev. 131, 435
- Peters (1964), Phys. Rev. 136, B1224
