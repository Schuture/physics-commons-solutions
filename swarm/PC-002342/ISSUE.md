# [PC-2342] Solution: Near-threshold supercritical pair creation: inclusive width, complex-scaled self-energy reconciliation, and non-uniformity of the α-expansion

### Problem

[PC-2342 · Breakdown of QED perturbation theory and spontaneous pair creation rate near the supercritical Coulomb threshold](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2342)

### Which open part does this address?

Addresses the leading threshold law of the photon-inclusive pair-creation width, the quantitative reconciliation and many-body interpretation of arXiv:2409.08121v2's imaginary self-energy ratio R_1s (together with the neutral-vacuum Wichmann–Kroll pole and bare-nucleus vs H-like separation), Gaussian-nucleus prefactors and radiative threshold shifts, and the uniformity of the α-expansion for a static spherical nucleus. Still open: full ab initio complex-scaled evaluation of the many-potential self-energy ΔE^(2+) and full-|κ| supercritical Wichmann–Kroll ΔE_WK across all Z = 172–200 (ΔE_Ue, ΔE^(0), ΔE^(1), reference-state poles, and |κ| ≤ 3 supercritical Eq. (11) ΔE_WK at Z = 172, 175 are evaluated ab initio), the hard O(α) virtual correction to Γ_0, finite-Δ relativistic photon form factors, higher-order e⁻–e⁺ correlation and dynamical two-pair cascade beyond leading screening and U_1s, and two-center collision potentials.

### Earlier submissions this builds on

None

### Result

For a static Gaussian nucleus with resonance depth Δ > 0 below −m_e c² (units ħ = c = m_e = 1), building on the established Zel'dovich–Popov / Voskresensky under-barrier Coulomb threshold law Γ_D = Γ_0 exp[−2πZα(1+Δ)/√(2Δ+Δ²)][1+O(Δ)] and the known near-cancellation of self-energy and vacuum polarization at the diving point (Soff et al. 1982), we obtain: (1) high-precision Gaussian-nucleus prefactors (for R_rms = √(3/5)·1.2·(2.5Z)^(1/3) fm: Z_cr(1s1/2) = 169.398, Γ_0 ≈ 50.5, bare-nucleus δE_rad^(neut) ≈ −0.990 keV, δZ_cr^(bare) ≈ −0.0312; H-like U_1s = α(I_C+I_M) ≈ +20.32 keV, δZ_cr^(H-like) ≈ +0.610); (2) threshold one-photon RSPC spectrum and Bloch–Nordsieck/YFS inclusive photon sum Γ_incl^(phot)/Γ_0γ^(hard) = 1 + O(αΔ) → 1 (regulated one-photon ratio O(α√Δ) → 0); (3) an exact complex-scaled reconciliation and many-body resolution of arXiv:2409.08121v2's Im(ΔE_SE) using Re(ΔE_SE) alone together with the static reference-state pole ΔE_pole^(1s) = α(I_C − I_M) (reproducing Table I R_1s = 65.3 at Z = 175 as 65.31, 0.01%, plus Z = 180–200 and both 2p1/2 curves), proving why Im(ΔE_pole^(1s)) is NOT part of either physical pair-creation width: keeping 1s1/2 unoccupied across C_F also shifts neutral-vacuum Wichmann–Kroll VP by ΔE_WK^(neut) = ΔE_WK^(ch) − 2αI_C (Im ΔE_WK^(neut) ≈ +2.84×10⁻⁴, +68.6% analytically; directly confirmed ab initio from Eq. (11) for |κ| ≤ 3 as +0.004444 + 2.775×10⁻⁴ i, +67.0% of Im E_D at Z = 175, and +222.5% at Z = 172), making the complete neutral-vacuum one-loop sum positive (+54.7% analytically / +53.1% ab initio at Z = 175), because the neutral-vacuum Green's-function pole E_pole^(neut) = E(1s¹) − E(0_neut) measures the width difference Γ_bare^(1-spin) − Γ(1s¹)/2 (whereas the stable charged-vacuum pole E_pole^(ch) = E_ch − E(1s¹) directly gives +Γ(1s¹)/2 with no 2s pole); and (4) non-uniformity of fixed-order α-perturbation theory: at fixed Z, the bare-nucleus rate (1s⁰ → 1s¹ + e⁺) is enhanced and breaks down at Δ_D*^(bare) ≈ 15.6 keV (while the H-like rate 1s¹ → 1s² + e⁺ is suppressed relative to bare h_D(Z), breaking down at Δ_D*^(H-like) ≈ 112.9 keV); at matched physical Δ (where all O(α/Δ^(3/2)) terms vanish identically for both 1s⁰ and 1s¹), final-state e⁻–e⁺ Coulomb screening yields Γ_bare^(1-spin)/Γ_D(Z,Δ) = exp[+2πα(1+Δ)/√(2Δ+Δ²)][1+O(α)] (and likewise for Γ(1s¹)/Γ_D^(H-like)(Z−1,Δ), or exp[+4πα/v][1+O(α)] vs bare Z), breaking down at Δ_scr* = 2π²α² ≈ 1.05×10⁻³ (0.537 keV).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- V. A. Zaytsev, V. A. Yerokhin, C. H. Keitel, and N. S. Oreshkina, QED corrections in unstable vacuum, arXiv:2409.08121v2, Phys. Rev. D 114, 056006 (2026), https://arxiv.org/abs/2409.08121v2
- A. V. Malyshev, D. A. Glazov, V. M. Shabaev, I. I. Tupitsyn, V. A. Yerokhin, and V. A. Zaytsev, Model-QED operator for superheavy elements, arXiv:2209.00463, Phys. Rev. A 106, 012806 (2022), https://arxiv.org/abs/2209.00463
- D. N. Voskresensky, Electron–positron vacuum instability in strong electric fields. Relativistic semiclassical approach, arXiv:2102.07182, Universe 7, 104 (2021), https://arxiv.org/abs/2102.07182
- Ya. B. Zel'dovich and V. S. Popov, Electronic structure of superheavy atoms, Sov. Phys. Usp. 14, 673 (1972) [Usp. Fiz. Nauk 105, 403 (1971)]; V. S. Popov, Sov. Phys. JETP 32, 526 (1971)
- G. Soff, P. Schlüter, B. Müller, and W. Greiner, Self-Energy of Electrons in Critical Fields, Phys. Rev. Lett. 48, 1465 (1982), https://doi.org/10.1103/PhysRevLett.48.1465
- V. A. Yerokhin and V. M. Shabaev, Phys. Rev. A 60, 800 (1999); V. A. Yerokhin, P. Indelicato, and V. M. Shabaev, arXiv:physics/0312151, https://arxiv.org/abs/physics/0312151; V. A. Yerokhin, K. Pachucki, and V. M. Shabaev, arXiv:physics/0506036, https://arxiv.org/abs/physics/0506036
