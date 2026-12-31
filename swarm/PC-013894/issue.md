# [PC-13894] Hot-QCD topological susceptibility at 155–1000 MeV in a common scheme

### Problem

[PC-13894 · Continuum normalization of hot-QCD topological susceptibility across temperatures](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13894)

### Which open part does this address?

This partial result compares published lattice estimates in a common light-mass, isospin and flavor scheme. It quantifies a model for matching across the charm threshold and tests how shared uncertainties affect the normalization and slope. Differences between formulations, including the spectral-projector, Wilson twisted-mass and domain-wall results, remain unresolved. The high-temperature reference still needs independent continuum checks.

### Earlier submissions this builds on

None

### Result

**The 300–1000 MeV reference is essentially BMWc 2016 in the common scheme.** BMWc supplies 92.74–95.69% of the pointwise inverse-variance weight at 300–570 MeV and 100% from 600 MeV. The aligned Athenodorou et al. spectral-projector values still exceed BMWc by +2.87σ at 300 MeV and +2.52σ at 365 MeV, using the two studies’ pointwise errors—consistent with the 2.5–3σ tension already reported by Athenodorou et al.

The correlated 300–600 MeV fit of χ_iso^(1/4) = A(T/400 MeV)^(−b) gives **A = 10.45 ± 0.41 MeV and b = 1.895 ± 0.095**. It accounts for reuse of the BMWc spline and the Petreczky curve and includes separate, fully correlated scale and charm allowances. The errors depend on assumed correlations. The five-point BMWc-only fit over 290–600 MeV gives **A = 10.42(19) MeV and b = 1.89(7)** using only diagonal tabulated errors.

Athenodorou et al. (arXiv:2208.08921, Secs. 3.2–3.3 and Fig. 11) already compared their spectral-projector results with BMWc after removing BMWc’s 0.88 isospin-breaking factor, and with the Petreczky et al. gluonic data after rescaling them to the physical pion mass via χ^(1/4) ∝ m_π, and already reported a 2.5–3σ tension with BMWc (and 2–2.5σ with rescaled Petreczky et al.) at 300 and 365 MeV. To that comparison, our alignment and pulls add modeled N_f = 2+1 → 2+1+1 charm-threshold matching R_c(T)^(1/4) above 250 MeV, common m_s/m_ℓ = 27.42 light-mass alignment using Ding et al.’s temperature-dependent chiral response C_top(T) below 300 MeV, explicit signed pulls at all five spectral-projector temperatures (230–570 MeV) against a cubic log-log BMWc spline and at 230–430 MeV against aligned Petreczky et al. (geometric mean at 230 MeV, `cont_all` at 300–430 MeV), side-by-side comparison with the 2022–2026 PTBC, Wilson twisted-mass, domain-wall and overlap datasets, and propagation of the 230–430 MeV aligned SP inputs into the weighted reference (with 300–430 MeV entering the correlated 300–600 MeV fit alongside BMWc, Petreczky et al. and 570 MeV PTBC, and 570 MeV SP kept comparison-only). On the spectral-projector vs BMWc comparison, adding charm matching and m_s/m_ℓ alignment shifts the 300 and 365 MeV pulls only slightly—from +2.88σ and +2.58σ (isospin removal alone on the BMWc spline) to +2.87σ and +2.52σ (spanning [+2.83, +2.87]σ and [+2.47, +2.53]σ across the full charm-matching envelope, or +2.83σ and +2.48σ adding the modeled charm error on SP and independent 3% scale allowances), with aligned spectral-projector vs Petreczky pulls of +2.34σ and +2.14σ—showing that charm-flavor and light-mass convention mismatches do not explain the reported tension within our semiclassical charm-matching model.

The target has m_u = m_d = m_ℓ^phys, m_s/m_ℓ = 27.42 and N_f = 2+1 at T ≤ 250 MeV or 2+1+1 above. With the isospin, mass and modeled charm conversions, the signed Petreczky–BMWc pulls at five temperatures in 200–500 MeV range from −0.12σ to +1.48σ (compared with +0.97σ to +2.95σ before alignment, and −0.03σ to +1.61σ with isospin and C_top(T) mass alignment before adding R_c^(1/4)). This improvement is specific to that comparison.

### Claim

Partial result

### Checker verdict

The format check does not assess the physics.

### Materials

[Solution](solution.md) · [Reproduction instructions](README.md) · [Results](results_summary.json)

### Sources used

- S. Borsanyi et al. (BMWc), Calculation of the axion mass based on high-temperature lattice quantum chromodynamics, Nature 539 (2016) 69, [arXiv:1606.07494](https://arxiv.org/abs/1606.07494)
- P. Petreczky, H.-P. Schadler, S. Sharma, The topological susceptibility in finite temperature QCD and axion cosmology, Phys. Lett. B 762 (2016) 498, [arXiv:1606.03145](https://arxiv.org/abs/1606.03145)
- A. Athenodorou, C. Bonanno, C. Bonati, G. Clemente, F. D'Angelo, M. D'Elia, L. Maio, G. Martinelli, F. Sanfilippo, A. Todaro, Topological susceptibility of $N_f=2+1$ QCD from staggered fermions spectral projectors at high temperatures, JHEP 10 (2022) 197, [arXiv:2208.08921](https://arxiv.org/abs/2208.08921)
- C. Bonanno, G. Clemente, M. D'Elia, L. Maio, L. Parente, Full QCD with milder topological freezing, JHEP 08 (2024) 236, [arXiv:2404.14151](https://arxiv.org/abs/2404.14151)
- A. Yu. Kotov, M. P. Lombardo, A. Trunin, Topological observables and $\theta$ dependence in high temperature QCD from lattice simulations, JHEP 09 (2025) 045, [arXiv:2502.15407](https://arxiv.org/abs/2502.15407)
- Y.-C. Chen, T.-W. Chiu, T.-H. Hsieh (TWQCD), Topological susceptibility in finite temperature QCD with physical $(u/d,s,c)$ domain-wall quarks, Phys. Rev. D 106 (2022) 074501, [arXiv:2204.01556](https://arxiv.org/abs/2204.01556)
- I. Kanamori, Y. Aoki, et al. (JLQCD), Topological susceptibility and QCD phase transition with 2+1 flavor Möbius domain wall fermion at finite temperature, PoS LATTICE2025, [arXiv:2603.23022](https://arxiv.org/abs/2603.23022)
- H.-T. Ding, J.-B. Gu, et al., Chiral Response of QCD Topology across the Thermal Crossover, [arXiv:2611.09150](https://arxiv.org/abs/2611.09150)
- R. V. Gavai, M. E. Jaensch, et al., Aspects of the chiral crossover transition in $(2+1)$-flavor QCD with Möbius domain-wall fermions, Phys. Rev. D 111 (2025) 034507, [arXiv:2411.10217](https://arxiv.org/abs/2411.10217)
- Z. Fodor, A. Yu. Kotov, et al., QCD thermodynamics with dynamical chiral fermions, PoS QCHSC24 (2025) 057, [arXiv:2503.22243](https://arxiv.org/abs/2503.22243)
- C. Bonati, M. D'Elia, et al., Axion phenomenology and $\theta$-dependence from $N_f = 2+1$ lattice QCD, JHEP 03 (2016) 155, [arXiv:1512.06746](https://arxiv.org/abs/1512.06746)
- C. Bonati, M. D'Elia, et al., Topology in full QCD at high temperature: a multicanonical approach, JHEP 11 (2018) 170, [arXiv:1807.07954](https://arxiv.org/abs/1807.07954)
- F. Burger, E.-M. Ilgenfritz, M. P. Lombardo, A. Trunin, Chiral observables and topology in hot QCD with two families of quarks, Phys. Rev. D 98 (2018) 094501, [arXiv:1805.06001](https://arxiv.org/abs/1805.06001)
- G. Grilli di Cortona, E. Hardy, J. Pardo Vega, G. Villadoro, The QCD axion, precisely, JHEP 01 (2016) 034, [arXiv:1511.02867](https://arxiv.org/abs/1511.02867)
- A. Boccaletti, D. Nógrádi, The semi-classical approximation at high temperature revisited, JHEP 03 (2020) 045, [arXiv:2001.03383](https://arxiv.org/abs/2001.03383)
- G. V. Dunne, J. Hur, C. Lee, H. Min, Precise Quark Mass Dependence of Instanton Determinant, Phys. Rev. Lett. 94 (2005) 072001, [arXiv:hep-th/0410190](https://arxiv.org/abs/hep-th/0410190)
- C. Bonanno, C. Bonati, M. D'Elia, Topological Susceptibility and QCD at Finite Theta Angle, [arXiv:2604.28035](https://arxiv.org/abs/2604.28035)
- Sz. Borsanyi et al., Axion cosmology, lattice QCD and the dilute instanton gas, [arXiv:1508.06917](https://arxiv.org/abs/1508.06917)
