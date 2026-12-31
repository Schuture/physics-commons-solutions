# [PC-2786] Solution: Conditional dark-matter core thresholds in dwarf halos from energetics, SPARC calibration and idealized N-body tests

### Problem

[PC-2786 · Minimum galaxy and halo mass threshold for baryon-induced dark-matter core formation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2786)

### Which open part does this address?

Addresses how the apparent core-formation mass threshold depends on profile and core-size definition, formation epoch, SN gas-lifting and dark-matter energy-transfer efficiency, displaced gas mass, minor mergers and force softening; no model-independent cutoff was found in the tested models down to M200=1e7 Msun. It remains open whether a physical threshold exists and what its value is, since gas-lifting efficiency, dark-matter energy transfer, gas-recycling geometry and burst history must still be predicted by 3D cosmological radiation-hydrodynamics.

### Earlier submissions this builds on

None

### Result

In collisionless N-body tests with prescribed spherical gas blowouts (z=0, 10 cycles; each blowout removes the displaced gas potential completely to M_gas=0, with the 5-gas-scale-radius value used only in the SN lift-work budget to set its mass m_g), setting the gas-lifting efficiency to eps_gas=0.78% delivered only eps_DM,net=0.011–0.037% of the SN energy to dark matter across the original 12 grid points (up to 0.065% across all 15 points; giving no cores, n≤0.073), and eps_gas=5% delivered eps_DM,net=0.21–0.53% (forming cores n≥0.30 at M200=1e7 Msun for M*≥3e3, 1e8 Msun for M*≥1e5, and 1e9 Msun at M*=1e7). Recalibrating directly on the SPARC-median dark-matter energy gain eps_DM=0.78% (from coreNFW fits to 56 cored SPARC dwarfs; converged N=100,000, dt=1 Myr grid at eps_gas=7.4–12.1%, achieving eps_DM,net=0.70–0.87%, median 0.78%) forms cores across all four halo masses M200=1e7–1e10 Msun once m_g/M200≳0.02–0.03: at M200=1e7 Msun for M*≥1e3 Msun (n_fix=0.32 at 1e3, 0.60 [rho(0.015 R200)/rho_NFW=0.46] at 3e3, and deep expansion rho015/NFW=0.16, n_free=0.78 at 1e4), 1e8 Msun for M*≥1e5 Msun (n_fix=0.66 [rho015/NFW=0.43] at 1e5; rho015/NFW=0.19, n_free=0.50 at 3e5), 1e9 Msun for M*≥3e6 Msun (n_fix=0.27 at 1e6; 0.59 [rho015/NFW=0.52] at 3e6; 0.64 [rho015/NFW=0.30] at 1e7), and 1e10 Msun for M*≥1e8 Msun (n_fix=0.51 [rho015/NFW=0.60] at 1e8; 0.53 [rho015/NFW=0.47] at 3e8). In static energetics (eps_DM=1%, z=0) using the same concentration–mass relation on both sides, comparing a partial localized coreNFW core (n=0.5, r_c=1.8 r_{1/2}) with a full global NFW-to-Burkert transformation lowers M*_crit 31.2-fold at M200=1e8 Msun (5.41e4 to 1.73e3 Msun) and 44.6-fold at M200=1e11 Msun (3.96e9 to 8.87e7 Msun) under Shinozaki et al. c(M), or 62.3-fold (5.00e4 to 803 Msun) and 171.2-fold (3.47e9 to 2.03e7 Msun) under Dutton & Macciò (2014) c(M) (for full n=1.0 coreNFW cores: 10.5–12.2× with Shinozaki et al., 18.8–39.5× with Dutton & Macciò). The baryon–dark-matter coupling term Delta W_{bar-DM} does not cause this reduction; it slightly raises M*_crit by +0.12–0.16% at 1e8 Msun and +6.4–10.7% at 1e11 Msun.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Shinozaki, Mori, Kaneda & Hayashi (2026), arXiv:2601.13868v3, https://arxiv.org/abs/2601.13868
- Mancera Piña, Read, Sarrato-Alós & Muni (2026), arXiv:2609.25220v3, https://arxiv.org/abs/2609.25220
- Muni, Pontzen et al. (2024/2025), arXiv:2407.14579v2, https://arxiv.org/abs/2407.14579
- Orkney, Read, Rey et al. (2021), arXiv:2101.02688v1, https://arxiv.org/abs/2101.02688
- Sales, Wetzel & Fattahi (2022), arXiv:2206.05295, https://arxiv.org/abs/2206.05295
- Dutton & Macciò (2014), MNRAS 441, 3359, https://arxiv.org/abs/1402.7073
- Lelli, McGaugh & Schombert (2016), AJ 152, 157 (SPARC), https://astroweb.cwru.edu/SPARC/
