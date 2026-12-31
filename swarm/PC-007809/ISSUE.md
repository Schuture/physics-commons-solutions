# [PC-7809] Solution: Urban gravity exponents: conditional incompatibility of expansion and output kernels, with finite-size, threshold, and contact-data analyses

### Problem

[PC-7809 · Deriving and relating the distance exponents of urban gravity models](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7809)

### Which open part does this address?

Addresses whether one power-law kernel can govern urban expansion and economic output simultaneously (Theorem 1, scoped to settings (ii) and (iii) without constraining setting (i) mobility), reconciles continuous preferential-attachment urban growth (Theorem 2) with the discrete population-count model of Li, Rybski & Kropp (2021) via finite-size crossover while quantifying density-threshold sensitivity and binary-model scope limits, and tests conditional choice-rule models for economic interaction (2D co-visitation, fractal-street flux-conservation visitation extending Ribeiro & Rybski 2023 Eq. 72 and Molinero & Thurner 2021 Eq. 5 with η = D_infra, and maximum-entropy travel budgets) against empirical contact data and independently measured commuting distances. An exogenous first-principles derivation of γ_ii for the binary Paris growth model remains open, as do direct tests on non-binary population-density rasters, city-by-city tests of η = D_infra, measurements of how interaction distance scales with city radius (contrasted with scale-invariant commuting), and the extension to piecewise multiscale kernels.

### Earlier submissions this builds on

None

### Result

For a normalized, size-independent expansion kernel on a 2D lattice (γ_ii > 2) and distance-independent output per interaction on a population of fractal dimension D_p ≤ 2, settings (ii) and (iii) cannot share a single power-law exponent—since asymptotic superlinear output requires γ_iii = (2−β)D_p < D_p—which also precludes one common exponent across all three settings while leaving setting (i) mobility unconstrained by Theorem 1. In the 3D mismatch window (2 < D_p ≤ 3), at D_p = 2.14 (β < 1.0654, 2 < γ < 2.14), all six European GDP point estimates and the 95% CIs of France ([1.15, 1.26]) and pooled Europe ([1.11, 1.22]) exclude the window, whereas the 95% CIs of the UK ([1.00, 1.25]), Spain ([0.97, 1.30]), Italy ([0.82, 1.35]), and marginally Germany ([1.06, 1.28], upper γ bound 2.012) do not exclude it. For continuous, unbounded-density preferential-attachment growth with γ in (2,4), the exact far-field radial density slope is −γ; comparing directly with Li, Rybski & Kropp (2021, "Singularity cities"), whose discrete model has the same linear conditional expectation and far-field tail ∝ r^(−γ), shows that their reported gradient α = 2γ−3 is a finite-size Lévy-core crossover inside the major cluster (L_lat ∝ τ_eff^(1/(γ−2)) explodes as γ → 2+, so r in [30, 300] tracks 2γ−3 while r in [200, 800] on M = 2048 crosses strictly above 2γ−3 toward γ, and open-boundary N = 513 vs. periodic M = 512, 2048 vs. infinite 2D stable agree to ≤ 0.032 for γ ≥ 2.50). Inverting the far-field density tail yields an outcome-based relation γ_ii^PA = (2/β_A^eff)(1 + 1/ln(M/M0)) (giving 2.35 [2.11, 2.67] asymptotically and 2.50–2.59, CI [2.23, 2.85], with the log factor from France's observed β_A = 0.85), but this comparison with Paris's binary-model fit (≈ 2.5) is strictly qualified as an asymptotic-tail consistency check: at city-relevant populations and thresholds (ρ_* a^2 in [0.03, 93.75]), the threshold does not lie in the asymptotic tail for total-mass A(M) (β_A^total rises to 0.89–1.50+; independently of a and M0, 5% tail accuracy requires peak-to-boundary contrast ρ(0)/ρ_* ≥ 7,593–9,017, whereas realistic contrasts [20, 150] lock x_* in [0.53, 1.52] and β_A^total in [0.98, 1.11]), enclosed-mass A(M_in) near-cancellation at γ = 2.5 relies on 26%–88% unenclosed infinite-plane mass, and β_A = 2/γ fails for the binary saturated model (β_A^core in [1.03, 1.17]). For setting (iii), empirical contact data span γ ≈ 1.5–2.0 (Lambiotte et al. 2008; Krings et al. 2009; Goldenberg & Levy 2009; Onnela et al. 2011) with superlinear contact degree β = 1.08–1.15 (Schläpfer et al. 2014): 2D co-visitation matches d^(−2) ties only logarithmically; building on Ribeiro & Rybski (2023, Sec. 2.4.6 Eq. 72; Sec. 2.5 Eq. 92), who already interpret γ = D_infra, and Molinero & Thurner (2021, arXiv:1908.07470, Eq. 5), who already derive β_super = 2 − d_i/d_p (UK d_i/d_p = 0.86 → β = 1.140), our fractal-street flux-conservation generalization of Schläpfer et al. (2021, Eq. 2) adds a visitation-dynamics route to γ = D_infra preserving Q_tot(R) ∝ ln(R/r_ε), predicts the untested spectral exponent η = D_infra per accessible street site (vs. r^(−2) f^(−D_infra) per Euclidean ring area, facing empirical tension with coarse 1–2 km Euclidean-ring fits η = 1.94–2.11 in Dong et al. 2020), and shows that mobile budget-normalized stacked-venue co-visitation recovers Molinero & Thurner's 2 − d_i/d_p independently of η; and MaxEnt with ⟨ln r⟩ is equivalent to MLE if measured on interaction data, while independently measured scale-invariant commuting distances (⟨C_d⟩ = 7.84 km, Dong et al. 2022) yield γ = 1.54–1.70 at Shanghai/Beijing radii (26–29 km, D_p = 2) only as a size-dependent unnormalized propensity that loses superlinearity above R_crit = 49–69 km (sustaining constant γ = 1.76 over R = 5–100 km requires ⟨r⟩ to grow 16×).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ribeiro, F. L., & Rybski, D., Mathematical models to explain the origin of urban scaling laws, Physics Reports 1012, 1–39 (2023), https://publications.pik-potsdam.de/rest/items/item_28210_3/component/file_28255/content
- Rybski, D., García Cantú Ros, A., & Kropp, J. P., Distance weighted city growth, Phys. Rev. E 87, 042114 (2013), https://arxiv.org/abs/1209.3699
- Li, Y., Rybski, D., & Kropp, J. P., Singularity cities, Environ. Plan. B 48(1), 43–59 (2021), https://publications.pik-potsdam.de/rest/items/item_23139_10/component/file_25365/content
- Lambiotte, R., Blondel, V. D., de Kerchove, C., Huens, E., Prieur, C., Smoreda, Z., & Van Dooren, P., Geographical dispersal of mobile communication networks, Physica A 387, 5317–5325 (2008), arXiv:0802.2178, https://arxiv.org/abs/0802.2178
- Krings, G., Calabrese, F., Ratti, C., & Blondel, V. D., Urban gravity: a model for intercity telecommunication flows, J. Stat. Mech. L07003 (2009), arXiv:0905.0692, https://arxiv.org/abs/0905.0692
- Goldenberg, J., & Levy, M., Distance is not dead: social interaction and geographical distance in the internet era, arXiv:0906.3202 (2009), https://arxiv.org/abs/0906.3202
- Onnela, J.-P., Arbesman, S., González, M. C., Barabási, A.-L., & Christakis, N. A., Geographic constraints on social network groups, PLOS ONE 6(4), e16939 (2011), arXiv:1011.4859, https://arxiv.org/abs/1011.4859
- Schläpfer, M., Bettencourt, L. M. A., Grauwin, S., Raschke, M., Claxton, R., Smoreda, Z., West, G. B., & Ratti, C., The scaling of human interactions with city size, J. R. Soc. Interface 11, 20130789 (2014), arXiv:1210.5215, https://arxiv.org/abs/1210.5215
- Louf, R., & Barthelemy, M., How congestion shapes cities: from mobility patterns to scaling, Sci. Rep. 4, 5561 (2014), arXiv:1401.8200, https://arxiv.org/abs/1401.8200
- Fluschnik, T., Kriewald, S., García Cantú Ros, A., Zhou, B., Reusser, D. E., Kropp, J. P., & Rybski, D., The size distribution, scaling properties and spatial organization of urban clusters: a global and regional perspective, arXiv:1404.0353, https://arxiv.org/abs/1404.0353
- Bettencourt, L. M. A., & Lobo, J., Urban Scaling in Europe, arXiv:1510.00902, https://arxiv.org/abs/1510.00902
- Hong, I., Jung, W.-S., & Jo, H.-H., Gravity model explained by the radiation model on a population landscape, PLOS ONE 14(6), e0218028 (2019), https://pmc.ncbi.nlm.nih.gov/articles/PMC6553773/
- Dong, L., O'Keeffe, K., Santi, P., Vazifeh, M., Anklesaria, S., Schläpfer, M., West, G., & Ratti, C., The spectral dimension of human mobility, arXiv:2002.06740, https://arxiv.org/abs/2002.06740
- Schläpfer, M., Dong, L., O'Keeffe, K., Santi, P., Szell, M., Salat, H., Anklesaria, S., Vazifeh, M., Ratti, C., & West, G. B., The universal visitation law of human mobility, Nature 593, 522–527 (2021), arXiv:2002.06070, https://www.nature.com/articles/s41586-021-03480-9
- Molinero, C., & Thurner, S., How the geometry of cities determines urban scaling laws, J. R. Soc. Interface 18, 20200705 (2021), arXiv:1908.07470, https://arxiv.org/abs/1908.07470
- Dong, L., Santi, P., Liu, Y., Zheng, S., & Ratti, C., The universality in urban commuting across and within cities, arXiv:2204.12865 (2022), https://arxiv.org/abs/2204.12865
- Ribeiro, F. L., Li, Y., Born, S., & Rybski, D., Analytical solution for the long- and short-range every-pair-interactions model, arXiv:2307.07783, https://arxiv.org/abs/2307.07783
- Kwon, O.-H., Hong, I., Jung, W.-S., & Jo, H.-H., Multiple gravity laws for human mobility within cities, EPJ Data Science (2023), arXiv:2305.15665, https://arxiv.org/abs/2305.15665
- Boucherie, L., Maier, B. F., & Lehmann, S., Decoupling geographical constraints from human mobility, Nature Human Behaviour 9, 2564–2575 (2025), arXiv:2405.08746, https://arxiv.org/abs/2405.08746
