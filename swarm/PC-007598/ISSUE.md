# [PC-7598] Solution: PBH limits with CMB-cooled Park–Ricotti feedback: calibrated 1D estimates of the dark-matter fraction, stellar mass and above

### Problem

[PC-7598 · CMB limits on stellar-mass primordial black holes with radiative accretion feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7598)

### Which open part does this address?

Addresses the CMB upper limit on the PBH dark-matter fraction when the ionized-gas sound speed is solved from radiative heating and cooling instead of fixed at 23 km/s, bringing the CMB-Compton-cooled H II temperature of Ricotti, Ostriker & Mack (2008, Sec. IV.2.1) into the coupled Park–Ricotti jump, mini-halo, Compton-drag and disk-transition framework to give conditional 1D estimates. A limit with multidimensional radiation-hydrodynamics, mechanical/outflow feedback, self-consistent disk spectra and a direct CLASS/MCMC likelihood remains open, as does a reliable treatment near 10 solar masses.

### Earlier submissions this builds on

None

### Result

In a 1D steady-state H+He photoionization–thermal model with Park–Ricotti accretion, dark-matter mini-halos, PR-internal Compton drag, an Eddington cap, photons above 13.6 eV (spectral index 0.9) and a Poulin et al. disk/spherical switch (d = 0.05 pc), solved on a matched, converged grid over z = 15–1200 (48 redshift nodes, 128 velocity points, threshold-aligned Gauss–Legendre photon-energy quadrature), CMB inverse-Compton cooling yields an ionized-gas temperature of 2579–3609 K (sound speed 5.98–7.10 km/s) at z = 300–1100 for 10–10^4 solar masses (2582–2796 K at z = 500, recovering Ricotti, Ostriker & Mack 2008's ~2,100 K pure-H plateau within ~9% before adding He I/II photoionization, BH Compton heating and PR jump density; rising to 5878–7125 K / 8.91–9.93 km/s at z = 300–600 if the SED starts at 100 eV). With one CMB threshold calibrated to Agius et al. (2024) over the same z = 15–1200 range rather than a new likelihood analysis (matching PR/PR+halo to 0.74x–1.11x and conservative spherical to 1.06x–1.25x, while low-z-dominated BHL and BHL+halo are 2.15x–2.33x and 1.80x–7.18x weaker, a low-z deposition/PCA bias that acts conservatively by 1.5x–3.7x on our mini-halo limits relative to flat-f_eff on-the-spot deposition), the estimated 95% CL coupled disk/spherical upper limits on the PBH dark-matter fraction are 4.91e-5, 2.45e-6, 1.78e-7, 2.93e-8 and 1.01e-8 at 100, 300, 10^3, 3×10^3 and 10^4 solar masses, with 5.73e-4 at 30 solar masses where the steady-state assumption is only marginal (pure ADAF disk + drag: 1.11e-4, 8.19e-6, 9.18e-7, 1.25e-7, 2.66e-8 and 9.85e-9 at 30–10^4 solar masses; removing DM mini-halos relaxes disk+drag by 1.37x–15.3x to 1.88e-4, 3.13e-5, 5.08e-6, 1.07e-6, 3.63e-7 and 1.51e-7 and coupled by 1.56x–23.5x to 1.15e-3, 1.80e-4, 2.76e-5, 3.15e-6, 6.87e-7 and 2.01e-7 at 30–10^4 solar masses; converged spherical bremsstrahlung fallback: 4.09e-1, 3.32e-2, 3.51e-3 and 3.43e-4 at 300–10^4 solar masses).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ricotti, Ostriker & Mack (2008), ApJ 680, 829, arXiv:0709.0524, https://arxiv.org/abs/0709.0524
- Agius, Essig, Gaggero, Scarcella, Suczewski & Valli (2024), JCAP 07, 003, arXiv:2403.18895, https://arxiv.org/abs/2403.18895
- Facchinetti, Lucca & Clesse, PRD 107, 043537, arXiv:2212.07969, https://arxiv.org/abs/2212.07969
- Poulin et al. (2017), arXiv:1707.04206, https://arxiv.org/abs/1707.04206
- Ali-Haïmoud & Kamionkowski (2017), arXiv:1612.05644, https://arxiv.org/abs/1612.05644

### Notes

All values below reflect the matched, converged z = 15–1200 run (N_z = 48, N_v = 128, N_r = 40, threshold-aligned GL N_w = 80, n_sub = 8; replacing all earlier pre-convergence figures):

- **Ionized-gas temperatures & sound speeds:** 2579–3609 K (5.98–7.10 km/s) across z = 300–1100 and 10–10^4 solar masses for E_min = 13.6 eV, alpha = 0.9 (2582–2796 K at z = 500); rising to **5878–7125 K (8.91–9.93 km/s)** at z = 300–600 for the E_min = 100 eV SED floor. Steady-state equilibrium (t_th/t_flow <= 1) holds at z = 300–1100 for M >= 100 Msun, is marginal at 30 Msun (0.59–1.23), and fails at 10 Msun (4.06 at z = 300) and z <= 100.
- **Converged pure spherical bremsstrahlung (`SC_PR_sph_brem`, trapping its H II bubble and recovering `AK17_coll`):** 1.00 (<= 100 Msun), **4.09e-1 (300 Msun)**, **3.32e-2 (10^3 Msun)**, **3.51e-3 (3×10^3 Msun)**, and **3.43e-4 (10^4 Msun)** (<0.03% change at N_v = 256).
- **Headline disk + drag (Eddington-capped) and coupled (d = 0.05 / 0.0914 pc) bounds:**
  - Pure ADAF disk + drag (with halos): 5.67e-4, 1.11e-4, 8.19e-6, 9.18e-7, 1.25e-7, 2.66e-8, 9.85e-9 at 10–10^4 Msun (E_min = 100 eV, no drag: 1.39e-3, 2.83e-4, 3.89e-5, 3.67e-6, 3.83e-7, 5.67e-8, 9.89e-9).
  - Coupled disk/spherical (PR-heated r_B + drag, d = 0.05 pc): 4.38e-3, 5.73e-4, 4.91e-5, 2.45e-6, 1.78e-7, 2.93e-8, 1.01e-8 (d = 0.0914 pc: 9.76e-3, 1.17e-3, 9.47e-5, 4.33e-6, 2.36e-7, 3.24e-8, 1.04e-8).
- **Validation & mini-halo caveats (`solution.md` Sec. 2.1, `results/bhl_halo_diagnostic.json`):** Single-parameter AK17+PCA validation matches PR/PR+halo (0.74x–1.11x) and conservative spherical (1.06x–1.25x), whereas low-z-dominated BHL (2.15x–2.33x) and BHL+halo (1.80x–7.18x) are weaker due to AK17 Eq. (44)'s injection-history-dependent low-z f_eff drop, w_pca downweighting z < 200, and static IGM T_b. For our mini-halo limits, global IGM back-reaction is <0.6%, r_S/r_{B,eff} = 12.9–211, freezing halo growth below z = 100 shifts bounds by <0.12%, and the AK17+PCA offset acts conservatively (flat-f_eff OTS tightens disk+drag by 1.5x–3.7x and coupled by 1.9x–3.7x). Conversely, inner-profile/mass variations (alpha = 2.0/1.5, 0.5 M_h) relax disk+drag by 1.06x–3.24x, and omitting DM mini-halos entirely relaxes disk+drag by 1.37x–15.3x (7.77e-4 to 1.51e-7) and coupled (d = 0.05 pc) by 1.56x–23.5x (6.81e-3 to 2.01e-7).
