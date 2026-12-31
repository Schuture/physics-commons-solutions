# [PC-2889] Solution: Prompt r-process source vs neutron-star-merger delays: model-dependent limits from pulsars, disk and metal-poor halo Eu/Fe

### Problem

[PC-2889 · Do early Milky Way r-process abundances require an additional prompt source?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2889)

### Which open part does this address?

It addresses whether neutron-star mergers alone can explain early Milky Way Eu/Fe and how large an additional prompt contribution must be under the stated models. It remains open whether ultra-fast Case-BB mergers with post-DNS-formation coalescence delays t_i <= 1-4 Myr (depending on halo mixing mass, BNS rate, and star-formation timescale) or metallicity-dependent merger rates or yields could replace that source, and which massive-star site supplies it.

### Earlier submissions this builds on

None

### Result

In a 7-parameter MCMC combining 18 Galactic double neutron stars, 362 disk stars, and metal-poor halo statistics—using a cross-validated 64-cell proto-halo/metallicity mixture halo likelihood matched to a causal multi-halo simulator (post-DNS-formation merger delay t_i = tau_gw,min in 5-50 Myr after an 8 Myr massive-star lifetime, total delay 13-58 Myr, natal-kick dispersion 50 km/s, metallicity-independent yields)—the solar-epoch prompt fraction shifts from a flat prior of 0.493 (95%: 0.024-0.974) to posterior f_prompt(z=0) = 0.924 (95%: 0.596-0.997). Because the production priors induce a high prior on the derived early fraction of 0.980 (95%: 0.269-1.000), the data mainly raise its 95% lower bound to posterior f_prompt([Fe/H] < -2.5) = 0.995 (95%: 0.821-1.000); placing a flat Uniform(0,1) prior directly on f_prompt([Fe/H] < -2.5) (prior 0.496, 95%: 0.024-0.974) yields posterior 0.963 (95%: 0.740-0.999) and f_prompt(z=0) = 0.858 (95%: 0.490-0.994). Allowing post-SN delays down to t_i = 1 Myr leaves a BNS-dominated tail open (f_prompt_early: prior 0.896 [0.082-1.000] to posterior 0.937 [0.126-1.000]). In 3-seed causal multi-halo simulations (N_halo = 1600, explicit 95% pass criterion chi2_halo,3 <= 7.815 on evaluated grids), the 2-PL merger-only delay boundary varies across halo parameters: t_i <= 1.0 Myr at fiducial parameters (M_mix = 4e7 Msun, eta_BNS = 3e-3, tau_SF = 8 Gyr; both 50 km/s and zero kicks), ranging from none passing (<0.5 Myr) at M_mix = 2e7 Msun or eta_BNS = 1e-3, up to <= 2.0 Myr at M_mix = 7e7 Msun, <= 3.0 Myr at eta_BNS = 1e-2, and <= 4.0 Myr (50 km/s) or <= 5.0 Myr (no kicks) when M_mix = 7e7 Msun, eta_BNS = 1e-2, and tau_SF = 16 Gyr are combined, while t_i = 10 Myr fails across all tested combinations.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Maoz, D. & Nakar, E. (2024), arXiv:2406.08630, https://arxiv.org/abs/2406.08630
- Battistini, C. & Bensby, T. (2016), A&A 586, A49, arXiv:1511.00966, https://arxiv.org/abs/1511.00966
- Holmbeck, E. M., et al. (2020), ApJS 249, 30, arXiv:2007.00749, https://arxiv.org/abs/2007.00749
- Brauer, K., Ji, A. P., Drout, M. R. & Frebel, A. (2021), ApJ 915, 81, arXiv:2010.15837, https://arxiv.org/abs/2010.15837
- Cavallo, L., Cescutti, G. & Matteucci, F. (2023), A&A 675, A149, arXiv:2304.12913, https://arxiv.org/abs/2304.12913
- Chen, H.-Y., Landry, P., Read, J. S. & Siegel, D. M. (2024/2025), ApJ, arXiv:2402.03696, https://arxiv.org/abs/2402.03696
- Côté, B., et al. (2019), ApJ 875, 106, arXiv:1809.03525, https://arxiv.org/abs/1809.03525
- Molero, M., Arcones, A., Montes, F. & Hansen, C. J. (2025), arXiv:2511.13372, https://arxiv.org/abs/2511.13372
- Lee, J. Y., Chen, H.-Y., Saleem, M. & Siegel, D. M. (2026), arXiv:2605.20596, https://arxiv.org/abs/2605.20596
- An, H., Kuske, N. & Arcones, A. (2026), arXiv:2610.23395, https://arxiv.org/abs/2610.23395
- Argast, D., Samland, M., Thielemann, F.-K. & Qian, Y.-Z. (2004), A&A 416, 997, arXiv:astro-ph/0309237, https://arxiv.org/abs/astro-ph/0309237
- Bandyopadhyay, A. & Beers, T. C. (2025), arXiv:2507.08760, https://arxiv.org/abs/2507.08760
- Zhuo, J., et al. (2026), ApJ 1011, 180, arXiv:2610.09556, https://arxiv.org/abs/2610.09556
