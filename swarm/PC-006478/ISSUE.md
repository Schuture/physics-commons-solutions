# [PC-6478] Solution: SPARC slowly rising dwarf rotation curves: uncertainty ablation, population mocks and halo fits for 19 low-dark-matter outliers

### Problem

[PC-6478 · Origin of slowly rising dwarf-galaxy rotation curves with a large central baryonic contribution](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6478)

### Which open part does this address?

Addresses whether the high-eta_bar, low-eta_rot population persists under modeled observational uncertainties and which halo and kinematic conditions can reproduce it. Still open: 3D re-extraction of the H I data cubes with measured H I surface-density profiles, forward population models capturing SPARC's kinematic quality-flag (Q) selection and galaxy-dependent core-size scaling (to match Q=1 vs Q>=2 and eta_bar > 1 simultaneously), hydrodynamical mock suites that also match SPARC's baryonic size-mass scatter, and resolved star-formation histories to separate baryonic feedback from SIDM.

### Earlier submissions this builds on

None

### Result

For 94 SPARC dwarfs (V_max < 150 km/s; 19 outliers with eta_rot*sqrt(1-eta_bar) < 0.38 and eta_rot < 0.65: 5/54 Q=1 vs 14/40 Q>=2, Fisher p = 0.0036; 8 in Regime II eta_rot < 0.45, eta_bar > 0.40; 2 with eta_bar > 1), correlated Monte Carlo over distance, inclination, disk mass-to-light ratio and velocity errors leaves 0/54 Q=1 and 2/88 Q<=2 galaxies (CamB, IC2574) more than 2 sigma below 0.38, and none of the 88 after adding 5 km/s m=2 streaming. In 500-catalog forward mocks across all 16 uniform-Q scenarios, cuspy NFW halos are strongly disfavored under standard or moderate systematics (3.2±1.6 outliers with measurement errors only; 11.6±3.1 with thick H I, omitted asymmetric drift and 15 km/s streaming; observed 19), whereas for cored halos placed around SPARC's baryons the need for kinematic systematics to populate the aggregate count and Regime II tail depends on the assumed core-strength prior: a mixed coreNFW population (n in [0,1]) gives 13.6±3.1 total and 4.0±1.8 in Regime II with measurement errors only and reaches 19.7±4.0 (Regime II 9.0±2.7) with thick H I, omitted asymmetric drift and 10 km/s streaming, whereas stronger/universal core priors already match aggregate total and Regime II counts with random measurement errors alone (coreNFW175_sym_only, n in [0.5,1]: 19.4±3.5 total, 6.1±2.2 Regime II, P(>=8) = 0.230; DC14_sym_only: 17.5±3.2 total, 5.3±2.0 Regime II, P(>=8) = 0.162). No uniform-Q cored mock reproduces all sub-population diagnostics simultaneously: every cored scenario reaching the observed total overpredicts Q=1 outliers (10.3-14.0 vs 5 observed; P(<=5) <= 0.036) and underpredicts Q>=2 (6.4-11.9 vs 14; SPARC Q>=2 odds ratio remains 4.23, LR p = 0.0368, after controlling for log V_max, log SB_eff, log R_eff), and adding fixed 10 km/s streaming or blue-dwarf Y_d=0.35 overpredicts eta_bar > 1 (4.8-6.5 vs 2 observed). Full 94-dwarf bulk eta_DM KS tests show that coreNFW175_sym_only over-cores the bulk (median 0.501 vs 0.535, p_KS = 0.042; Q=1 0.499 vs 0.598, p_KS = 0.000) and DC14_sym_only fails both Q=1 and Q>=2 (p_KS = 0.000), while coreNFW_mix_thAD_nc10 best fits All-94 (0.536, p_KS = 0.718) yet still fails Q=1 (0.537, p_KS = 0.020). Exploratory Q-stratified mock tests show that making Q=1 dynamically quieter lowers Q=1 only to 7.9-8.3 (bulk Q=1 p_KS = 0.032-0.034), while V_max-scaled streaming on Q>=2 lowers eta_bar > 1 to 3.4±1.7. Equilibrium coreNFW fits under cosmological concentration and stellar-to-halo-mass priors reach reduced chi-square <= 1.40 for 15/19 outliers (5/5 Q=1).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Santos-Santos, I. M. E., Navarro, J. F., Robertson, A., et al. (2020), MNRAS 495, 58, arXiv:1911.09116, https://arxiv.org/abs/1911.09116
- Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), AJ 152, 157, arXiv:1606.09251, https://arxiv.org/abs/1606.09251
- Cruz, A., Brooks, A., Lisanti, M., et al. (2025), ApJ, arXiv:2510.11800, https://arxiv.org/abs/2510.11800
- Mancera Piña, P. E., Read, J. I., Kim, S., et al. (2025), A&A 699, A311, arXiv:2505.22727, https://arxiv.org/abs/2505.22727
- Mancera Piña, P. E., Read, J. I., Sarrato-Alós, J., & Muni, C. (2026), arXiv:2609.25220, https://arxiv.org/abs/2609.25220
- Roper, F. A., Oman, K. A., Frenk, C. S., et al. (2023), MNRAS 521, 1316, arXiv:2203.16652, https://arxiv.org/abs/2203.16652
- Sands, I. S., Hopkins, P. F., Shen, X., et al. (2024/2026), arXiv:2404.16247, https://arxiv.org/abs/2404.16247
- Chase, H., Dado, D., Harborne, K. E., & Oman, K. A. (2026), MNRAS 549, stag981, arXiv:2511.23106, https://arxiv.org/abs/2511.23106
- Dado, D., Oman, K. A., Harborne, K. E., et al. (2026), MNRAS, arXiv:2512.11033, https://arxiv.org/abs/2512.11033
- Trachternach, C., de Blok, W. J. G., McGaugh, S. S., et al. (2009), A&A 505, 577, arXiv:0907.5533, https://arxiv.org/abs/0907.5533
