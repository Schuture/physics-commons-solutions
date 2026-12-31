# PC-12772: Three-body-calibrated merger rates of perturbed early primordial black hole binaries for broad mass spectra

Using Newtonian three-body simulations (54,000 isolated early-universe triplets and 60,000 binary-single scatterings) to calibrate an extended-mass rate model integrated with the measured per-channel empirical angular-momentum CDF P(j | q, μ3, ch) and solved by direct root-finding (brentq), at z = 0 with a lognormal spectrum (m_c = 10 Msun) the perturbed-binary rate R_E3 equals the isolated early-binary rate R_E2 = S_E × S_L × R_E2^(0) (arXiv:2404.08416, Eqs. 13 and 60) at:

- f_PBH = 0.112 (0.102–0.121) for σ = 0.05 (S_L = 0.048),
- f_PBH = 0.080 (0.077–0.082) for σ = 0.6 (S_L = 0.063),
- f_PBH = 0.043 (0.042–0.045) for σ = 1.0 (S_L = 0.104),
- f_PBH = 0.020 (0.0196–0.0213) for σ = 1.5 (S_L = 0.201),
- f_PBH = 0.0124 (0.0119–0.0137) for σ = 2.0 (S_L = 0.311; relies substantially on kernel values clamped at the edge of the simulated mass range: 41.9% of R_E3 at f_PBH = 0.0123).

*(Also f_PBH = 0.103 (0.096–0.107) at σ = 0.3, S_L = 0.051. With the legacy power-law P(j) fit and direct root-finding, the corresponding σ = 0.05, 0.6, 1.0, 1.5, and 2.0 values are 0.135, 0.076, 0.039, 0.016, and 0.0083.)*

Here the late-halo suppression factor S_L (arXiv:2404.08416, Eq. 60; 0.048 to 0.311 at these z = 0 roots) is applied to R_E2 but not to R_E3. The quoted ranges combine 1σ 50-replicate Suite-1 bootstrap uncertainty with small-j tail (β_low ∈ [1, 2]), splice-anchor, and energy-quantile systematics at fixed S_L, and **do not include the systematic uncertainty in S_L**: switching S_L off for R_E2 (S_L = 1, or equivalently applying the same S_L to both channels) removes the z = 0 total-rate crossover up to f_PBH = 1 for σ = 0.05, 0.3, 0.6, 1.0, and 1.5 (R_E3/R_E2^(no SL) = 0.105–0.903 at f_PBH = 1) and shifts the σ = 2.0 crossover from 0.0124 to 0.198 (39.1% clamped); keeping isolated-halo disruption while neglecting subhalos inside S_L (arXiv:2404.08416, Eqs. 52, 55–59) moves the z = 0 crossovers to 0.297, 0.163, 0.068, 0.027, and 0.0159 for σ = 0.05, 0.6, 1.0, 1.5, and 2.0 (0.112, 0.086, 0.074, 0.052, and 0.039 if S_L is also applied to weakly perturbed μ3 < 0.1 triplets in R_E3; and 0.497, 0.437, 0.379, 0.247, and 0.120 under maximal strong-encounter core-collapse thermalization of the (1 − S_L) halo-processed R_E3 fraction to F(j) = j^2, directly tested with 42,000 additional binary-single halo scatterings). Even with S_L = 1, R_E3 still exceeds R_E2 in the high-mass tail of the differential (m1, m2) plane due to S_E.

In the single-encounter runs (j0 = 0.01 and 0.1), the cross section for a tenfold coalescence-time change vanishes at μ3/j0 = 0.01 and turns on around μ3/j0 = 0.03–0.1, where μ3 = m3/(m1+m2) and j0 is the binary's initial dimensionless angular momentum.

Full text: [solution.md](solution.md). Data schema: [data/README.md](data/README.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-12772

**Reproduction (from stored kernels):**
```bash
python3 src/merger_rate.py --data-dir data
python3 src/make_plots.py --data-dir data --fig-dir figures
```

**Limits:** Newtonian, mainly isolated-triplet numerics with no GW radiation reaction; strong dependence of R_E3 = R_E2 total-rate crossovers on the unmodeled late-halo/subhalo suppression factor S_L (excluded from the quoted ranges) and on whether weakly perturbed μ3 < 0.1 triplets in broad spectra undergo late-halo reshuffling; unresolved triples reach 47–58% at μ3 = 100; some low-j0 (j0 = 0.001) and extreme-mass (q = 100, μ3 = 100) scattering runs fail energy accuracy and are excluded from the threshold statement. Clamped triplets supply 10.4% of the empirical-P(j) three-body rate at σ = 1.5 and 39.9% at σ = 2.0 (f_PBH = 0.1, z = 0; 41.9% at f_PBH = 0.0123; 39.1% at f_PBH = 0.198).
