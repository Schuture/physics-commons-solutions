# [PC-11568] Solution: Empirical 2D glass comparison of transverse Rayleigh damping with quasi-localized mode density and a Debye plane-wave proxy, four models

### Problem

[PC-11568 · Quantitative relation between quasi-localized vibrations and sound attenuation in two-dimensional glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11568)

### Which open part does this address?

Addresses the quantitative relation between local-mode weight separated from the acoustic spectrum (via a radial-bond pseudoharmonic catalogue) and finite-window transverse harmonic damping Γ_T under changes of glass stability and particle interaction, via an empirical comparison across four 2D glass models. A first-principles relation for the asymptotic (infinite-volume, zero-width) Rayleigh coefficient, the role of mode-strain couplings beyond mode counts, systematic residuals across interactions (up to 1.67× excess in the least stable IPL12 glasses and 1.27–1.42× overprediction on held-out Kob-Andersen glasses), transfer to new glass families, finite-temperature and equilibration effects, and the remaining discrepancy with the frequency-preserving plane-wave estimate of Flenner & Szamel (arXiv:2406.18667) at high stability remain open.

### Earlier submissions this builds on

None

### Result

Numerically, for T=0 harmonic inherent structures across 16 newly simulated states of four 2D glass models (polydisperse inverse-power-law IPL12, IPL8, IPL6 and attractive 65:35 Kob-Andersen LJ; 417/420 accepted N=1024 and 69/70 accepted N=4096 configurations), write y = B3 ω0² for the finite-window transverse damping coefficient (window average of Γ_T(ω)/ω³ at broadening η=0.04, with ω0 = √ρ ⟨v_T⟩_{4096}), p = B3^D ω0² for a Debye continuum plane-wave proxy, n for the cumulative per-particle density of radial-bond pseudoharmonic modes up to 0.50 ω0 (N_eff ≥ 3, with KA searched to ω_max = 3.2 covering the full band 0.50 ω0 ≈ 2.25–2.30; KA band counts 91, 96, 103 vs. 70, 76, 83 clipped at 2.0), and A4 = 5 n_band / (0.50⁵ − 0.15⁵) for the quartic-normalized band density over 0.15–0.50 ω0.

Unconstrained relative least squares (no intercept, weights 1/y_i²) gives y ≈ 2.0167 p + 314.96 n (R²_log = 0.9134, RMS = 0.1235 dex, pooled leave-one-model-out MAE = 0.1177 dex, equal-fold mean 0.1165 dex) and y ≈ 2.0445 p + 1.967 A4 (R²_log = 0.9098, RMS = 0.1260 dex, pooled LOMO MAE = 0.1197 dex, equal-fold mean 0.1182 dex); ordinary least squares gives 0.1584 p + 549.48 n (LOMO 0.2174 dex). Under the same relative loss, single-predictor LOMO errors are 0.1444 dex for n alone (0.1346 dex geometric), 0.1473 dex for A4 alone (0.1371 dex geometric), 0.2819 dex for p alone (0.2153 dex geometric), and 0.0855 dex (0.0833 dex geometric) for a shear-modulus interquartile-range (IQR) baseline. Under 2,000 configuration bootstrap resamples, the LOMO improvement from adding p to n is uncertain (95% interval [−0.077, +0.019] dex), while the IQR baseline is noisy under resampling (bootstrap median 0.224 dex; two-term minus IQR 95% interval [−0.454, +0.021] dex), so the earlier claim that the two-term fit transfers best is withdrawn. Free log-log slopes of y on n and A4 are 0.840 ± 0.090 (R²_log = 0.862) and 0.843 ± 0.092 (R²_log = 0.858), and on y − p are 0.875 ± 0.087 and 0.878 ± 0.089 (omitting sparse IPL12 at T_p=0.03 shifts total slopes to 1.238 ± 0.118 and 1.246 ± 0.123), which does not establish proportionality. At stable IPL12 (T_p=0.03), B3 = 0.02627 ± 0.00134, B3^D = 0.00841 ± 0.00047, and a rank-paired frequency-preserving proxy gives 0.00983 ± 0.00026 (vs 0.02565 ± 0.00099 for full binned modes); because B3^D uses linear dispersion and a continuum count rather than the frequency-preserving substitution of Flenner & Szamel (arXiv:2406.18667, reporting 0.018 ± 0.002), the earlier claim that the published plane-wave approximation fails at high stability is withdrawn.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Flenner & Szamel, Science Advances 11, eadu6097 (2025), arXiv:2406.18667, https://arxiv.org/abs/2406.18667
- Flenner & Szamel, J. Phys. Chem. B 129, 1855 (2025), arXiv:2504.15878, https://arxiv.org/abs/2504.15878
- Szamel & Flenner, J. Chem. Phys. 163, 050903 (2025), arXiv:2505.04026, https://arxiv.org/abs/2505.04026
- Kapteijns, Richard, Bouchbinder & Lerner, J. Chem. Phys. 154, 081101 (2021), arXiv:2008.08337, https://arxiv.org/abs/2008.08337
- Mahajan & Pica Ciamarra, SciPost Phys. 15, 069 (2023), arXiv:2211.01137, https://arxiv.org/abs/2211.01137
- Wang, Szamel & Flenner, Phys. Rev. Lett. 127, 248001 (2021), arXiv:2107.01505, https://arxiv.org/abs/2107.01505
- Wang, Szamel & Flenner, J. Chem. Phys. 158, 126101 (2023), arXiv:2211.07543, https://arxiv.org/abs/2211.07543
- Kapteijns, Bouchbinder & Lerner, Phys. Rev. Lett. 121, 055501 (2018), arXiv:1803.11383, https://arxiv.org/abs/1803.11383
- Chakraborty, Maharana, Karmakar & Ramola, arXiv:2412.06475 (2024), https://arxiv.org/abs/2412.06475
