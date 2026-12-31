# [PC-4941] Solution: Semi-analytic estimate of how far PBH clustering can weaken microlensing bounds, 1e-10 to 100 solar masses

### Problem

[PC-4941 · Effect of subhalo clustering on primordial black hole lensing bounds](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4941)

### Which open part does this address?

Addresses the non-Poissonian case of the largest microlensing-bound weakening per PBH mass under continuous evaporation, Ly-α, validated dynamical limits on massive compact objects (ultra-faint dwarf heating bracketed between the single-galaxy Eridanus II high-mass incredulity branch and first-principles Segue 1 direct+tidal heating, plus halo wide binaries and globular cluster disruption), explicit single-IMBH CMB-accretion brackets, and—for the inflationary branch—Planck 2018 isocurvature and COBE/FIRAS spectral-distortion limits. It remains open for radiative-hydrodynamic collective CMB accretion onto compact planetary-PBH clusters, N-body verification of UFD halo masses and dynamical-friction migration at 10^4–10^5 M_⊙, ray-traced lensing near the Einstein radius, N-body evolution of compact clusters, non-perturbative cluster mass functions, joint survey likelihoods, and extended mass functions.

### Earlier submissions this builds on

None

### Result

For monochromatic PBHs, a sightline-resolved semi-analytic model with scanned (not formation-derived) cluster mass and radius, continuous linear evaporation (`spitzer_linear`), a fiducial Ly-α limit f_PBH M_cl ≤ 860 M_⊙, halo wide binaries (R_cl < 0.3 pc), globular cluster disruption (arXiv:2002.12778 Eq. 76, R_cl < 10 pc), and validated ultra-faint dwarf (UFD) dynamical heating—with **no collective CMB accretion limit applied**—yields a high-mass (M_cl > 10^4 M_⊙) dynamical bracket depending on the UFD halo mass and encounter sampling: (a) using Brandt (2016, arXiv:1605.03665) Fig. 3's single fiducial compact UFD (`UFdwarfs.txt`) for M ≤ 10^4 M_⊙ joined to the published single-galaxy Eridanus II incredulity branch f < M/10^6 M_⊙ above 10^4 M_⊙ (Carr et al. 2021, arXiv:2002.12778 Eq. 77), W_max peaks at 19.41 at 3.16e-7 M_⊙, with 4.18 (1e-10), 8.99 (3.16e-10), 11.37 (1e-9), 9.87 (3.16e-9), 5.78 (1e-8), 8.01 (3.16e-8), 14.54 (1e-7), 15.65 (1e-6), 12.03 (2e-6; 12.89–13.56 on finer grids), 7.38 (1e-5), 2.96 (1e-4), 1.99 (1e-3), 1.15 (5e-3), 1.02 (1), 1.01 (30), and 1.00 (100 M_⊙) (literal Eq. 77 everywhere lowers 1e-10–1e-8 to 3.22–7.99 and leaves ≥3.16e-8 identical; tightening Ly-α to 60 M_⊙ reduces 1e-7–1e-5 back to 6.43, 5.39, 4.12, 2.38); (b) using first-principles Segue 1 direct+tidal heating with ≥3-pass encounter sampling and ≥3-cluster halo occupancy for M_UFD = 10^9 M_⊙ (Graham & Ramani 2024, arXiv:2311.07654 Eqs. 14–39, with host-tidal survival ρ̄ ≥ 25 M_⊙/pc^3 per arXiv:2404.01378), W_max peaks at 11.44 at 1e-9 M_⊙, with 4.22 (1e-10), 9.01 (3.16e-10), 9.87 (3.16e-9), 5.81 (1e-8), 5.98 (3.16e-8), 6.67 (1e-7), 5.50 (3.16e-7), 4.47 (1e-6), 3.96 (2e-6), 2.86 (1e-5), 2.42 (1e-4), 1.91 (1e-3), 1.14 (5e-3), and 1.03 (1 M_⊙) (dynamical-friction migration lowers 1e-7–2e-6 to 6.35, 5.22, 3.88, 3.27; M_UFD = 10^8 M_⊙ gives ≤4.83 at 1e-7–1e-5, while minimal M_UFD = 10^7 M_⊙ gives 8.10–11.95). Exponential and isolated constant-energy evaporation agree within 0–11% across both UFD models; this branch does not impose spectral-distortion limits. Applying published single-object Planck CMB accretion limits whenever R_cl < R_Bondi(M_cl, z=600) eliminates the high-mass UFD dependence completely, giving identical results under both UFD models: 2.09 (1e-10), peak 3.57 at 3.16e-10 (3.83 for Serpico et al. 2020), 2.64 (1e-9), 1.20 (1e-8), 1.59 (3.16e-8), 1.82 (1e-7), 1.95 (3.16e-7), 2.02 (1e-6), 2.03 (2e-6), 1.99 (1e-5), 1.83 (1e-4), 1.61 (1e-3), 1.10 (5e-3), and 1.02 (1 M_⊙) under Agius et al. (2024) at c_s = 4.4 km/s (streaming v_eff = 9.1 km/s gives 2.48 at 1e-7 and 3.02 at 2e-6; bare collisional AHK17 gives 11.37 at 1e-9, 4.08 at 1e-7, 2.71 at 3.16e-7, and 2.03 at 2e-6). For single-field local non-Gaussian inflation under COBE/FIRAS (μ ≤ 4.7e-5) and the exact Planck 2018 isocurvature bound (−0.0327 < b f_PBH < 0.0308) for scale-independent f_NL, all three models give 1.00 at all masses regardless of UFD model. Only if f_NL is scale-dependent and vanishes on CMB scales (f_NL(k_CMB) = 0) does a heuristic rare-patch ceiling open under FIRAS, spanning 4.04–4.09 (1e-10), 10.80–10.93 (1e-9), 5.42 (1e-8), 5.65–13.63 (1e-7), 5.53–18.52 (3.16e-7), 3.66–11.37 (2e-6), 2.85–7.05 (1e-5), 2.46–2.86 (1e-4), and 1.00 (≥5e-3 M_⊙) across GR24_nomig to EriII_eq77 with no CMB accretion limit applied (≤2.20 with Agius et al. 2024 CMB accretion), while PIXIE and Voyage2050 give 1.00 everywhere.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md (adds arXiv:2311.07654 and arXiv:2404.01378 for first-principles UFD direct/tidal heating, migration, and clump survival; arXiv:2001.08790 and arXiv:1611.05052 for Eridanus II kinematics/mass; corrects Segue 1 to arXiv:1704.01668, Carr et al. 2021 Eridanus II incredulity branch to arXiv:2002.12778 Eq. 77, Bartolo et al. 2020 bias to arXiv:1909.12619 Eq. 4.4, Petač et al. 2022 to arXiv:2201.02521, and Cai et al. 2018 sharp-transition USR to arXiv:1712.09998)
