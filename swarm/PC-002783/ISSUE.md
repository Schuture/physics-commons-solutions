# [PC-2783] Solution: High-z quasar Hubble diagram tension: X-ray selection and photon-index systematics (and Gamma_ref–evolution degeneracy) in a Chandra sample

### Problem

[PC-2783 · Origin of the high-redshift UV-X-ray quasar Hubble diagram deviation from flat LambdaCDM](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2783)

### Which open part does this address?

Addresses whether the UV–X-ray quasar deviation from flat ΛCDM can be attributed to L_X–L_UV standardization systematics. Unconditionally (independent of any photon-index reference Γ_ref), archival broadband catalogs show strong X-ray depth/selection biases and S/N-dependent steepening of broadband Γ_X. In a Chandra hierarchical likelihood (Model 4), adding probit soft-selection and a redshift-dependent Γ_X term can reduce the tension to ~1σ conditional on Γ_ref ≈ 1.90–1.95 and zero intrinsic redshift evolution (β_1 = 0). However, Γ_ref is algebraically degenerate with β_1, independent Chandra Γ_ref estimates span ~1.90–1.98, and adding free β_1 leaves −2 ln L changing by only 2.47 across Ω_m ∈ [0.1, 2.5]. It therefore remains open whether intrinsic redshift evolution is absent, whether the deviation is purely instrumental, and whether quasars can separate ΛCDM from dynamical dark energy without homogeneous low- and high-z X-ray/UV spectroscopy and X-ray non-detections.

### Earlier submissions this builds on

None

### Result

Unconditionally (independent of Γ_ref), archival catalogs show strong X-ray depth/selection bias—Lusso+2020 4XMM vs. Chandra differs by 3.06σ on matched 0.7≤z≤3.4, Bisogni+2021 flux-space regression detects c_lim=+0.249±0.012 (+20.7σ, N=3,410), and disjoint Chandra exposure splits (<40 ks vs. ≥40 ks: 3.32σ) reduce tension with Ω_m=0.30 to 0.61σ at ExpTime≥60 ks (N=234, though Δχ²=0.92 at Ω_m=2.5)—plus S/N-dependent steepening of broadband Γ_X (+6.32σ in ExpTime-ordered multi-epoch pairs of the same quasar, T_deep≥60 ks vs. <20 ks, N=54; +7.29σ across all 635 pairs; +7.38σ in 4XMM vs. Sacchi+2022, N=42; +2.50σ–+3.63σ in clean Bisogni vs. Sacchi+2022, N=31 unique quasars / 51 obs). On all 2,220 clean Bisogni+2021 Chandra observations (1,585 unique quasars, z≥0.7, 1.7≤Γ_X≤2.8), Model 4 (probit soft-selection + (c_0+c_1 log10(1+z))(Γ_X−Γ_ref), ΔBIC=−325.7) lowers tension with Ω_m=0.30 from 7.24σ to 0.93σ (Ω_m=0.53 [0.29, 1.07]; joint Pantheon+ diagonal-error Q_DM=0.68σ; added β_1, γ_1 test p=0.296) **conditional on fixing Γ_ref=1.90 and β_1=0**. Across Γ_ref = 1.90, 1.95, 2.00, 2.06, 2.112, standalone tension rises monotonically to 0.93σ, 1.85σ, 2.81σ, 3.82σ, 4.41σ (joint Pantheon+ Q_DM: 0.68σ to 4.12σ; Ω_m=0.30 evolution test p=0.296 to 2.9×10⁻⁷). Independent Hubble-diagram-free Chandra Γ_ref estimates span ~1.90–1.98 (e_Γ<0.10: 1.914±0.011; deconvolved: 1.922±0.009; same-quasar T_deep≥60 ks: 1.901±0.019; ExpTime≥60 ks: 1.964±0.013; full Bisogni–Sacchi N=31: 1.984±0.051); propagating composite prior Γ_ref~N(1.95, 0.05²) yields Ω_m=0.77 [0.34, 2.22] (1.14σ vs. 0.30; joint Pantheon+ 0.94σ; 9-parameter log-uniform MCMC Ω_m=0.75 +0.54/−0.33). Because shifting Γ_ref by d is algebraically equivalent to subtracting c_1 d log10(1+z) from β, adding free β_1 cancels Γ_ref identically and leaves −2 ln L changing by only 2.47 over Ω_m∈[0.10, 2.50]; moreover, direct Chandra count-rate regressions give a pure K-correction c_1≈+0.94 (vs. free c_1=+1.85; fixing to pure K-correction leaves 2.22σ–3.36σ over Γ_ref∈[1.90, 2.00]). Unconditional claims of zero evolution and purely instrumental origin are therefore withdrawn and restated as conditional.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Risaliti & Lusso (2019), arXiv:1811.02590, https://arxiv.org/abs/1811.02590
- Lusso et al. (2020), arXiv:2008.08586, https://arxiv.org/abs/2008.08586
- Bisogni et al. (2021), arXiv:2109.03252, https://arxiv.org/abs/2109.03252
- Sacchi et al. (2022), arXiv:2205.07981, https://arxiv.org/abs/2205.07981
- Zajaček et al. (2024), arXiv:2305.08179, https://arxiv.org/abs/2305.08179
- Signorini et al. (2024), arXiv:2401.07909, https://arxiv.org/abs/2401.07909
- Lusso, Risaliti & Nardini, arXiv:2504.02040, https://arxiv.org/abs/2504.02040
- Benetti et al. (2025), arXiv:2506.21477, https://arxiv.org/abs/2506.21477
- Montiel et al. (2026), arXiv:2509.08983, https://arxiv.org/abs/2509.08983
- Chira et al., arXiv:2512.09767, https://arxiv.org/abs/2512.09767
- Risaliti et al. (2026), arXiv:2606.07730, https://arxiv.org/abs/2606.07730
- Pedrotti, Laguna-Miralles & Hogg (2026), arXiv:2611.15728, https://arxiv.org/abs/2611.15728
- Favale, Dainotti, Gómez-Valent & Migliaccio (2026), arXiv:2612.07714, https://arxiv.org/abs/2612.07714
