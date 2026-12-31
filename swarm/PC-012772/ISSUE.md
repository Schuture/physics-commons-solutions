# [PC-12772] Solution: Three-body-calibrated merger rates of perturbed early primordial black hole binaries for broad mass spectra

### Problem

[PC-12772 · Merger rate of perturbed early primordial binaries across an extended mass spectrum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12772)

### Which open part does this address?

Addresses the perturbed-binary rate for extended mass spectra, including much lighter or heavier interlopers, and where it rivals isolated early binaries, integrating directly with measured per-channel empirical angular-momentum distributions. It remains open to quantify late-halo and subhalo binary disruption (S_L) across broad mass spectra (including weakly perturbed light-interloper triplets), to include post-Newtonian/GW emission, fourth-body torques and cumulative halo encounters, to resolve long-lived triples, to model full joint (E, j) distributions down to arbitrarily small j, and to extend the kernels beyond q=100 and μ3 in [0.001, 100].

### Earlier submissions this builds on

None

### Result

Using Newtonian three-body simulations (54,000 isolated early-universe triplets and 60,000 binary-single scatterings) to calibrate an extended-mass rate model integrated with the measured per-channel empirical angular-momentum CDF P(j | q, μ3, ch) and solved by direct root-finding (brentq), at z=0 with a lognormal spectrum (m_c=10 Msun) the perturbed-binary rate R_E3 equals the isolated early-binary rate R_E2 = S_E × S_L × R_E2^(0) (arXiv:2404.08416, Eqs. 13 and 60) at f_PBH = 0.112 (0.102–0.121), 0.080 (0.077–0.082), 0.043 (0.042–0.045), 0.020 (0.0196–0.0213), and 0.0124 (0.0119–0.0137) for widths σ = 0.05, 0.6, 1.0, 1.5, and 2.0 (legacy power-law P(j) exact-root values: 0.135, 0.076, 0.039, 0.016, and 0.0083). Here the late-halo suppression factor S_L (0.048, 0.063, 0.104, 0.201, and 0.311 at these z=0 roots) is applied to R_E2 but not to R_E3, following the standard hard-binary angular-momentum replenishment argument for comparable-mass perturbed binaries (a justification that weakens at σ ≥ 1.0 where weakly perturbed μ3 < 0.1 triplets supply 55–90% of R_E3). The quoted ranges combine 1σ 50-replicate Suite-1 bootstrap uncertainty with small-j tail β_low ∈ [1, 2], splice-anchor, and energy-quantile systematics at fixed S_L, and do not include the systematic uncertainty in S_L: switching S_L off for R_E2 (S_L = 1, or equivalently applying the same S_L to both channels) removes the z=0 total-rate crossover up to f_PBH = 1 for σ = 0.05, 0.6, 1.0, and 1.5 (R_E3/R_E2^(no SL) = 0.105–0.903 at f_PBH = 1) and shifts the σ = 2.0 crossover from 0.0124 to 0.198 (39.1% boundary-clamped); keeping isolated-halo disruption while neglecting subhalos inside S_L (arXiv:2404.08416 Eqs. 52, 55–59) moves the z=0 crossovers to 0.297, 0.163, 0.068, 0.027, and 0.0159; applying S_L selectively to weakly perturbed μ3 < 0.1 triplets in R_E3 moves them to 0.112, 0.086, 0.074, 0.052, and 0.039; and maximal strong-encounter core-collapse thermalization of the (1 − S_L) halo-processed R_E3 fraction to F(j) = j^2 (directly tested with 42,000 additional binary-single halo scatterings, 0% ionization) moves them to 0.497, 0.437, 0.379, 0.247, and 0.120. Even with S_L = 1, R_E3 still exceeds R_E2 in the high-mass tail of the differential (m1, m2) plane due to S_E. The baseline σ = 2.0 crossover relies substantially on kernel values clamped at the edge of the simulated mass range (41.9% of R_E3 at f_PBH = 0.0123). In the single-encounter runs (j0 = 0.01 and 0.1), the cross section for a tenfold coalescence-time change vanishes at μ3/j0 = 0.01 and turns on around μ3/j0 = 0.03–0.1, where μ3 = m3/(m1+m2) and j0 is the binary's initial dimensionless angular momentum.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Vaskonen, V. & Veermäe, H. (2020), Phys. Rev. D 101, 043015, https://arxiv.org/html/1908.09752
- Hütsi, G., Raidal, M., Vaskonen, V. & Veermäe, H. (2021), JCAP 03 (2021) 068, https://arxiv.org/html/2012.02786
- Raidal, M., Vaskonen, V. & Veermäe, H. (2024 v2; Springer 2025), arXiv:2404.08416, https://arxiv.org/html/2404.08416
- Bagui, E. et al. / LISA Cosmology WG (2025), Living Rev. Rel. 28, 1, arXiv:2310.19857, https://arxiv.org/html/2310.19857
- Dizon, P. (2025 v4), Phys. Rev. D, arXiv:2506.06648, https://arxiv.org/html/2506.06648
- Stasenko, V. (2025 v3), Phys. Dark Univ. 50, 102138, arXiv:2506.11290, https://arxiv.org/html/2506.11290
- Aljaf, M. & Cholis, I. (2026), Phys. Rev. D 113, 123001, arXiv:2512.12227, https://arxiv.org/html/2512.12227
- Kasai, K., Kawasaki, M., Murai, K. & Neda, H. (2026), arXiv:2604.19316, https://arxiv.org/html/2604.19316
- Andrés-Carcasona, M., Iovino, A. J., Vallejo-Pagès, V., Vaskonen, V., Veermäe, H. et al. (2026 v2), arXiv:2605.15749, https://arxiv.org/html/2605.15749
- Aljaf, M. & Cholis, I. (2026), arXiv:2607.23892, https://arxiv.org/html/2607.23892
- Barceló-Sastre, D. & García-Bellido, J. (2026 v2), arXiv:2609.01331, https://arxiv.org/html/2609.01331
- Carr, B., Clesse, S., García-Bellido, J., Hawkins, M. & Kühnel, F. (2026), arXiv:2610.28723, https://arxiv.org/html/2610.28723
