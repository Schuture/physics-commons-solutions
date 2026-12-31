# [PC-1477] Solution: Model study of EtMe3Sb[Pd(dmit)2]2: Local Korringa NMR-calibrated spinon κ0/T depends sharply on level width γ and whether γ is static or dephasing; micron-scale walls fail

### Problem

[PC-1477 · Role of sub-kelvin inhomogeneity in heat transport of EtMe₃Sb[Pd(dmit)₂]₂](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1477)

### Which open part does this address?

Addresses whether microscopic sub-kelvin inhomogeneity (NMR β ≈ 0.6) or micron-scale cooling walls can remove spinon κ0/T in non-interacting models, and tests candidate causes of the phonon suppression. It remains open what sets the physical single-particle level width γ and dephasing length ℓ_φ (and how gauge-field fluctuations, non-Korringa susceptibility fluctuations, and spin interactions alter spinon localization), how much of the phonon suppression is intrinsic magnetic scattering rather than cooling or mounting disorder, and what causes the cooling-rate and sample dependence (including the large κ0/T in the 2010 Kyoto samples).

### Earlier submissions this builds on

None

### Result

In non-interacting spinon models on the t'/t = 0.907 triangular lattice calibrated to NMR β = 0.60 using the exact local Korringa rate 1/(T_{1,i} T) ∝ ∫(−∂f/∂E) ρ_i(E; γ)² dE with single-particle Lorentzian level width γ (evaluated with zero Lorentzian-tail truncation via open-x interior-slice RGF at L = 64–80, converged up to L = 96, cross-checked with periodic dense eigh at L = 48 to |Δβ| ≤ 0.006 and tail-corrected sparse eigsh at L = 96–128 for γ = 0.001–0.002 t_s), the calibrated disorder increases monotonically with γ and saturates below 1 K at fixed γ rather than collapsing as k_B T → 0. At k_B T = 0.008 t_s (1.0–3.5 K for t_s = 125–441 K), spinon-Fermi-surface (SFS) onsite disorder calibrates to W_site/t_s = 3.85 (γ = 0.004), 3.92 (γ = 0.008; periodic L = 48: 4.00), 4.28 (γ = 0.015), and 4.57 (γ = 0.027; periodic L = 48: 4.61, strictly above our n_s = 40 Fudan-0.004 threshold W_site* = 4.39); SFS bond disorder calibrates to W_bond = 0.708, 0.719, 0.762, and 0.829 (near W_bond* = 0.838); and C6 staggered (0,π)-flux Dirac spinons calibrate to W_site/t_s = 3.77, 4.25, 4.64, 5.05 and W_bond = 0.687, 0.685, 0.788, 0.891. Lowering k_B T from 0.008 to 0.002 and 0 t_s at fixed γ ≥ 0.004 t_s keeps SFS disorder near 3.55–3.84 (γ = 0.004–0.008; bond 0.666–0.696) and 4.54 (γ = 0.027), removing our earlier claim of a rise of SFS κ0/T above 0.02 mW K⁻² cm⁻¹ below 1 K. Resulting spinon κ0/T depends sharply on both γ and whether γ is static or dephasing: (a) For static non-dephasing γ with 2D weak localization retained up to ℓ_φ = 0.5 µm, SFS at γ = 0.004–0.008 t_s gives κ0(0.5 µm)/T = 0.0108–0.0165 (onsite) and 0.0119–0.0171 mW K⁻² cm⁻¹ (bond) across k_B T = 0.008–0.002 t_s (below Sherbrooke's 0.02, above Fudan's 0.004; verified at L = 80 and disorder-shifted E_F(W)), whereas larger static γ = 0.015–0.027 t_s lowers SFS onsite below 0.004 (3.55–4.03×10⁻³ at 0.015; 7.45×10⁻⁴–1.92×10⁻³ at 0.027; bond 4.27–6.25×10⁻³ at 0.027), and C6 Dirac stays strictly below 0.004 across all γ = 0.004–0.027 t_s (3.25×10⁻¹³–2.05×10⁻³ conservative φ_y = 0; ≤ 7.5×10⁻⁷ under 4-twist doped leads); however, if static γ originates from coherent 3D interlayer hopping γ_⊥, the 2D-to-3D crossover length L_⊥ = √(Dℏ/(2γ_⊥)) = 3.2–12.4 nm (SFS) cuts off 2D weak localization. (b) For dephasing γ = γ_φ (τ_φ⁻¹ = 2γ/ℏ standard; γ/ℏ conservative), the 2D Einstein relation collapses ℓ_φ(γ) to 3.2–12.4 nm (4.5–17.5 nm conservative) in SFS and 5.0–38.0 nm (7.1–53.8 nm) in C6 Dirac across γ = 0.004–0.027 t_s (preserving ℓ_φ = 0.5 µm in SFS requires γ_φ ≤ 1.1–2.4×10⁻⁶ t_s); cutting off 2D weak localization at ℓ_φ(γ) keeps SFS at κ0(ℓ_φ)/T = 0.0125–0.0258 mW K⁻² cm⁻¹ (0.0127–0.0132 even at γ = 0.027, W_site = 4.57, corroborated contact-free by exact bulk Kubo–Greenwood conductivity from the same G^R(E+iγ) at L = 48: 0.0159–0.0261, including 0.0159 ± 0.0008 at γ = 0.027) and leaves 4-twist C6 Dirac at 0.0040–0.0060 mW K⁻² cm⁻¹ (bulk Kubo at γ = 0.027: 0.0039–0.0067; near/slightly above 0.004, below 0.02). In the multi-realization (n_s = 4, 4×4 twist) 10 T DOS audit, SFS passes <5% at both t_s = 125 and 441 K (−0.47% to +0.83%), while C6 Dirac onsite passes at 441 K (+0.18%–+1.89%), fails at 125 K for γ ≤ 0.015 (+16.9%–+21.8%), and is borderline only at γ = 0.027 (+3.05%–+9.36%; bond fails at 125 K). Planar domain walls (|δt/t| ≤ 30%, V ≤ 0.5 t_s, width ≤ 4 lattice spacings) spaced 5 µm apart still reduce a putative clean SFS value of 1.93 by less than 0.4%, and Klemens scattering from dislocations at densities allowed by the 0.05° XRD rocking curve suppresses phonon conductivity at 0.3 K by at most about 0.15%.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Bourgeois-Hope et al., Phys. Rev. X 9, 041051 (2019), arXiv:1904.10402, https://arxiv.org/abs/1904.10402
- Ni et al., Phys. Rev. Lett. 123, 247204 (2019), arXiv:1904.10395, https://arxiv.org/abs/1904.10395
- Yamashita et al., Phys. Rev. B 101, 140407 (2020), arXiv:2002.11838, https://arxiv.org/abs/2002.11838
- Yamashita et al., arXiv:2205.10039 (2022), https://arxiv.org/abs/2205.10039
- Kato, Uebe, Fujiyama, and Cui, Crystals 12, 102 (2022), arXiv:2201.07073, https://arxiv.org/abs/2201.07073
- Fujiyama, Ueda, and Otsuka, arXiv:2512.16137 (2025), https://arxiv.org/abs/2512.16137
- Serbyn and Lee, Phys. Rev. B 87, 174424 (2013), arXiv:1303.0772, https://arxiv.org/abs/1303.0772
- Kimchi, Nahum, and Senthil, Phys. Rev. X 8, 031028 (2018), arXiv:1710.06860, https://arxiv.org/abs/1710.06860
