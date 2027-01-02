# [PC-1794] Solution: Numerical exclusion of 3+1 sterile neutrinos with vector or pseudoscalar secret interactions for LSND/MiniBooNE

### Problem

[PC-1794 · Reconciling MiniBooNE and LSND short-baseline neutrino anomalies with cosmological bounds on sterile neutrinos](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1794)

### Which open part does this address?

It addresses whether secret sterile self-interactions (massive vector with M_X > 2 m_4, or light pseudoscalar with m_phi << m_4) can reconcile the LSND/MiniBooNE appearance excesses (sin^2 2theta_mue >= 0.003, Delta m^2_41 in [0.043, 10.0] eV^2 for full 2D vector and 1D pseudoscalar scans, extending to 33.64 eV^2 for pseudoscalar and for vector with M_X > 2 m_4) with cosmological bounds and terrestrial oscillation limits, separating free-streaming mass-sum bounds from collisional active-free-streaming and decay-reheating bounds and inheriting the terrestrial exclusion from two-beam MicroBooNE. Other extensions, including large lepton asymmetries with non-standard terrestrial matter effects, non-minimal multi-species dark sectors, and non-oscillatory explanations such as heavy neutral lepton decays, stay open.

### Earlier submissions this builds on

None

### Result

Assuming zero lepton asymmetry and standard radiation-era cosmology above T_BBN, momentum-resolved 3+1(+phi) kinetic equations with a diagonal conversion rate evaluated on six cited LSND/MiniBooNE appearance fits spanning Delta m^2_41 in [0.043, 10.0] eV^2 (MiniBooNE 2020 best-fit 0.043 eV^2, sin^2 2theta_mue = 0.807, 2006.16883; MiniBooNE+MicroBooNE CCQE 3+1 best-fit 0.209 eV^2, 0.0320, 2201.01724; Woodward+ 2026 MiniBooNE+MicroBooNE SBI best-fit 0.30 eV^2, 0.0113, 2609.26965; Dentler+ 2018 combined appearance best-fit 0.559 eV^2, 6.31e-3, 1803.10661; LSND best-fit 1.20 eV^2, 0.0030, hep-ex/0104049; LSND upper edge 10.0 eV^2, 5.28e-3, hep-ex/0104049), plus Sharma+ 2026's 5.8 eV mass (33.64 eV^2) with LSND averaged mixing (5.28e-3), give no viable points for either secret-interaction family:

- Massive U(1)_s vector (M_X in [10 eV, 1 GeV], g_X in [1e-6, 1.0]; 0/99 per benchmark across four mutually exclusive regimes, applying free-streaming sum m_nu limits only where nu_4 free-streams, with point-by-point rescaled 3+1 active NO floor (~0.75 * 0.059 = 0.0443 eV)): Regime I (39–59/99) fails ACT DR6+BBN (Delta N_eff^BBN > 0.1374); Regime II (5–26/99, strictly free-streaming across z_eq=3400, z_NR, and z_rec=1100, G_X <= 1.2e9 G_F) fails DESI DR2 sum m_nu < 0.064 eV (LCDM) and < 0.160 eV (w0waCDM) with 3+1 floors m_s^eff / sum m_nu^tot >= 0.157/0.201, 0.348/0.393, 0.417/0.462, 0.570/0.615, 0.836/0.881, and 2.459/2.505 eV (analytically covering Delta m^2_41 > 0.023 eV^2 with rescaled active floor, or > 0.044 eV^2 ignoring active masses); Regime IIIa (7–14/99, collisional massive nu_4 with G_X in [9.56e8, 1.52e12] G_F, free-streaming mass limits not used) violates Song+ (1805.08218) collisional-Boltzmann Planck TT+BAO bound G_X < 2.0e8 G_F, interacting fraction f_c = 0.25 > 0.12 (2605.18716), active-sterile free-streaming at l ~ 1000 (Gamma_a4/H >= 3.3–100), and a direct Ma-Bertschinger linearized conformal-Newtonian Boltzmann perturbation hierarchy (l = 0..22) across all six LSND_bf transition-band points giving acoustic phase shifts equivalent to N_idr^eff(l ~ 1666) = 1.66–3.02 (QKE) and 0.64–2.93 (even under Forastieri/Song's 87.6x smaller contact norm; >= 1.52 QKE / >= 0.51 FS norm across the weakest transition point of all four smaller-mixing benchmarks) >> ACT DR6 N_idr < 0.134 (plus dynamical X-bath Delta N_eff^CMB = +0.571 for M_X <= 2.5 keV), while noting no full parameter-marginalized ACT DR6 + DESI DR2 modified-CLASS/CAMB MCMC was run for the 6–7/99 transition-band points; Regime IIIb (20–28/99, including M_X = 10 eV, g_X >= 0.03) depletes nu_4 via 3-body decay nu_4 -> 3 nu_a (Gamma_dec3/H(z_rec) >= 1.12) and 2<->2 annihilation before recombination, and does not apply ACT DR6's 3-family MI_nu bound (G_eff < 7.9e-3 MeV^-2) inside ACT DR6's 1-family SI_nu posterior window (log10(G_eff MeV^2) = -1.33^{+0.21}_{-0.14}, +3sigma edge 0.200 MeV^-2): (a) all 20–21/21 points on the first five benchmarks plus 21/28 points on LSND_upper_10eV2 have ultra-strong pure active-active coupling G_eff^(aa) >= 0.300–102 MeV^-2 (3.00e4 MeV^-2 at M_X = 10 eV, g_X = 0.0316 on LSND_bf), >3.8sigma above ACT DR6's 1-family SI_nu peak with Gamma_aa(z=15k)/H >= 1.01e3 and Gamma_aa(z_eq)/H >= 9.17; (b) the 7 LSND_upper_10eV2 points inside the 1-family SI_nu window (G_eff^(aa) = 0.0133–0.0528 MeV^-2) are quantitatively excluded by exact coupled non-equilibrium Boltzmann 4->3 annihilation/decay reheating against ACT DR6's BBN-independent CMB limit (P-ACT-LB-He, 2503.14454 Eq. 47: N_eff^CMB = 2.86 +/- 0.14 => truncated-Gaussian 95% CL Delta N_eff^CMB < 0.1794, corroborated by Cvetko+ 2512.19633 WZDR N_IR < 0.246 and generalized N_fs+N_idr = 2.87 +/- 0.13 => Delta N_tot < 0.165), giving Delta N_eff(z_eq) = +0.290 to +0.304, Delta N_eff(z_rec) = +0.311 to +0.344, Delta r_s/r_s = -0.690% to -0.734%, and sound-horizon-matched equivalent constant Delta N_eff^eq(r_s) = +0.205 to +0.218 > 0.1794 even conservatively omitting dynamical X-bosons and using the fastest QKE 2<->2 rate (verified to <=1.66% by a 3-variable chemical-potential-tracking ODE, and rising to +0.323–+0.771 / +0.218–+0.314 under Forastieri/Song's 1/87.6x norm and +0.709–+2.600 without 2<->2), while tracking the dynamical spin-1 X boson post-weak-decoupling (T_nu <= 0.50 MeV) boosts all 7/7 points to Delta N_eff(z_rec) = +0.492–+0.745 (lower bound +0.456–+0.581) and z_eq-preserved Silk damping Delta N_eff^eq(theta_d/theta_s | z_eq) = +0.305–+0.534 (lower bound +0.270–+0.389, vs +0.133–+0.149 without X-bosons) >> 0.1794, and pre-decay 2-of-3 active-sterile scattering at l ~ 1666–2498 (G_X/G_F >= 3.81e10 > Forastieri+ 2.0e10) yields worst-CP-phase phase shifts 2.8–4.0x ACT DR6's 1-family SI_nu peak even on the stepped-N_tot(z), z_eq-preserved background (noting no joint stepped-Delta N_eff + 1–2 family G_eff modified-CLASS/CAMB MCMC was run).
- Light pseudoscalar (g_phi in [1e-7, 1e-1]; 0/29 per benchmark across all seven benchmarks): in the flavor-potential model without tree-level decay (Subcase IIa), BBN-allowed points have N_{nu_s,phi}^post >= 1.466–1.531 (f_int = 0.423) against ACT DR6 N_idr < 0.134 and Planck+SPT f_c < 0.12; a mass-basis coupling to nu_4 (Subcase IIa') gives Delta N_eff^BBN = 1.000–1.571 against 0.1374; and a gauge-invariant flavor-basis coupling to nu_s (Subcase IIb) at the minimum BBN-suppressing coupling g_crit gives Gamma_dec/Gamma_ann >= 2.70e7 and nu_a + phi -> nu_4 inverse-decay rate at least 7.03e8 H at T_gam = 10 eV and 6.25e5 H at recombination (0.26 eV).
- Terrestrial matter potentials stay below 8.11e-9 of the vacuum oscillation frequency for Delta m^2_41 >= 0.20 eV^2 (<= 8.11e-8 at 0.043 eV^2), so both families inherit the 2025 two-beam MicroBooNE 95% CL_s exclusion (2512.07159).

### Claim

negative result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ma & Bertschinger, Astrophys. J. 455, 7 (1995), arXiv:astro-ph/9506072, https://arxiv.org/abs/astro-ph/9506072
- Bashinsky & Seljak, Phys. Rev. D 69, 083002 (2004), arXiv:astro-ph/0309498, https://arxiv.org/abs/astro-ph/0309498
- Aguilar et al. (LSND), Phys. Rev. D 64, 112007 (2001), arXiv:hep-ex/0104049, https://arxiv.org/abs/hep-ex/0104049
- Dentler et al., JHEP 08 (2018) 010, arXiv:1803.10661, https://arxiv.org/abs/1803.10661
- Aguilar-Arevalo et al. (MiniBooNE), Phys. Rev. D 103, 052002 (2021), arXiv:2006.16883, https://arxiv.org/abs/2006.16883
- Aguilar-Arevalo et al. (MiniBooNE + MicroBooNE), Phys. Rev. Lett. 129, 201801 (2022), arXiv:2201.01724, https://arxiv.org/abs/2201.01724
- ACT Collaboration, arXiv:2503.14454, https://arxiv.org/abs/2503.14454
- Cvetko, Joseph & Marques-Tavares, arXiv:2512.19633, https://arxiv.org/abs/2512.19633
- DESI Collaboration, arXiv:2503.14738, https://arxiv.org/abs/2503.14738
- Sharma, Archidiacono & Lesgourgues, arXiv:2605.18716, https://arxiv.org/abs/2605.18716
- MicroBooNE, Nature 648, 64 (2025), arXiv:2512.07159, https://arxiv.org/abs/2512.07159
- Woodward et al., arXiv:2609.26965, https://arxiv.org/abs/2609.26965
- Forastieri et al., JCAP 07 (2017) 038, arXiv:1704.00626, https://arxiv.org/abs/1704.00626
- Song, Gonzalez-Garcia & Salvado, JCAP 10 (2018) 055, arXiv:1805.08218, https://arxiv.org/abs/1805.08218
- Chu, Dasgupta, Dentler, Kopp & Saviano, JCAP 11 (2018) 049, arXiv:1806.10629, https://arxiv.org/abs/1806.10629
- Kreisch, Cyr-Racine & Doré, Phys. Rev. D 101, 123505 (2020), arXiv:1902.00534, https://arxiv.org/abs/1902.00534
- Archidiacono et al., JCAP 06 (2015) 022, arXiv:1404.5915, https://arxiv.org/abs/1404.5915
- Atzori Corona et al., JCAP 05 (2022) 031, arXiv:2112.00037, https://arxiv.org/abs/2112.00037
- Barbieri et al., arXiv:2612.37631, https://arxiv.org/abs/2612.37631
- Abdallah, Gandhi & Roy, arXiv:2610.17207, https://arxiv.org/abs/2610.17207
