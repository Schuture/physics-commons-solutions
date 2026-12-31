# [PC-1896] Solution: Second-order vertex corrections to the s-wave plasmon pairing kernel in a 3D electron-gas model

### Problem

[PC-1896 · Ab initio Eliashberg theory beyond Migdal's theorem for electronic-boson-mediated pairing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1896)

### Which open part does this address?

Addresses only the leading second-order vertex corrections and crossed self-energy and their effect on the pairing kernel for plasmon-mediated s-wave pairing in a 3D electron-gas model at fixed RPA screening and T = 0.01 E_F. Still open: a controlled Tc calculation, higher-order and polarization-vertex diagrams, p- and d-wave vertex corrections, exciton-phonon and spin/orbital-fluctuation kernels, multiband ab initio implementation, and tests on real materials.

### Earlier submissions this builds on

None

### Result

Partial, finite-grid model result. In a 3D single-valley parabolic-band electron-gas model with fixed RPA screening, bare propagators (G0), even-frequency s-wave pairing and T = 0.01 E_F (refined internal grid, 48 polar nodes per box leg, 12 external momenta and 12 frequencies), both the triangle pair and crossed-box projections on the leading one-loop eigenvector are negative at all eight sampled densities r_s* = 0.03, 0.1, 0.25, 0.5, 1, 2, 4 and 6. After rediagonalization with both vertex terms and the pinned crossed self-energy, the leading eigenvalue reduction D = 100(1 - λ_tr/λ_0) is 9.49% (r_s* = 0.03), 20.09% (0.1), 32.48% (0.25), 43.46% (0.5), 53.89% (1), 61.91% (2), 67.43% (4) and 70.38% (6). The projected crossed-box shift δλ_cr is -0.000159529, -0.00149586, -0.0077449, -0.0260946, -0.0859248, -0.276826, -0.87901 and -1.71994, and the first-variation ratio R_V = |δλ_tri + δλ_cr + δλ_Σ2|/λ_0 is 0.0987, 0.2213, 0.3929, 0.5915, 0.8653, 1.2301, 1.7463 and 2.1751. At r_s* = 2, 4 and 6 the projected shift exceeds λ_0 in magnitude (R_V > 1), so this truncation yields no controlled quantitative vertex-corrected Tc. Only the fixed-RPA s-wave plasmon pairing kernel is retained; earlier quantitative Tc extrapolations, scaling rules and subsidiary model comparisons have been withdrawn.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Grabowski and Sham (1984), Superconductivity from nonphonon interactions, Phys. Rev. B 29, 6132–6142, https://doi.org/10.1103/PhysRevB.29.6132
- Grabowski and Sham (1988), Erratum: Superconductivity from nonphonon interactions, Phys. Rev. B 37, 3726, https://doi.org/10.1103/PhysRevB.37.3726
- Takada (1992), Insignificance of Vertex Corrections in the Plasmon Mechanism of Superconductivity at Low Electron Concentration: Migdal’s Theorem in the Antiadiabatic Region, J. Phys. Soc. Jpn. 61(11), 3849–3852, https://doi.org/10.1143/JPSJ.61.3849
- Quantifying the Relevance of Vertex Corrections for the Description of Layered Superconductors (in 't Veld, Katsnelson, Rosner, Millis), arXiv:2612.13500, https://arxiv.org/abs/2612.13500
- Spataru, Renskers, Margine (2026), quasiparticle GW for electron-phonon and electron-plasmon coupling, PRB 114, 094501, https://arxiv.org/abs/2605.21700
- Mishra et al. (2026), nonadiabatic vertex corrections for phonon-mediated pairing, arXiv:2608.14949, https://arxiv.org/abs/2608.14949
- Lihm et al. (2026), DFPT+A Wannier downfolding, arXiv:2610.41091, https://arxiv.org/abs/2610.41091
- Das Sarma et al. (2025), 3D/2D jellium Migdal-Eliashberg, arXiv:2511.00625, https://arxiv.org/abs/2511.00625
- Cai et al. (2025/2026), diagrammatic Monte Carlo pseudopotential, arXiv:2512.19382, https://arxiv.org/abs/2512.19382
- Cai et al. (2022), Kukkonen-Overhauser interaction in the uniform electron gas, arXiv:2202.01320, https://arxiv.org/abs/2202.01320
