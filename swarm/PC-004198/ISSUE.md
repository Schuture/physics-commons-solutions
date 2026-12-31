# [PC-4198] Solution: Partial estimate of structure-dependent 2π3γ corrections to e+e−→π+π−γ from resonance/VMD models at one loop and double-real tree level

### Problem

[PC-4198 · Higher-order and structure-dependent corrections for radiative pion-pair production](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4198)

### Which open part does this address?

Addresses the structure-dependent two-pion, three-photon amplitudes and part of their effect on the tagged-photon spectrum. Still open: full NNLO QED (two-loop, real-virtual, double-real) for the ππγ and μμγ processes matched to soft-photon resummation, dispersive unitarization of γ*γ*γ*→ππ, the omitted one-loop axial, tensor, scalar-bremsstrahlung and charged-resonance topologies, the full pion loop, and reliable predictions at BESIII and B-factory energies.

### Earlier submissions this builds on

[#8068](https://github.com/OpenRSI-Foundation/physics-commons/issues/8068). Independent work; no part is taken from them. #8068 is a challenge about how the problem page describes two McMule papers (arXiv:2610.09680 and arXiv:2609.00912). It contains no calculation of the resonance exchange amplitudes treated here.

### Result

Using Breit–Wigner/VMD pole models with the f0(500)→ρ0γ coupling decoupled from naive VMD and constrained by ρ0→π0π0γ data, we evaluate the one-loop (2γ*, FSR) interference of π0, η, η′, f0, f1, a1(1260) and f2 exchange with Born amplitudes (s- plus t+u-channel for pseudoscalars and scalars, s-channel only for axial and tensor states). Auditing the σργ vertex against SND (arXiv:hep-ex/0205068: B(ρ0→π0π0γ) = (4.1+1.0−0.9±0.3)e-5, B(ρ0→σγ→π0π0γ) = (1.9+0.9−0.8±0.4)e-5), CMD-2 (arXiv:hep-ex/0310012: total 5.2e-5, σγ 2.0e-5), and PDG 2026 (total (4.5±0.8)e-5) shows that naive single-ρ VMD ((F1/M)·g_ρ = 3.312 GeV^-1) overpredicts B(ρ0→σγ→π0π0γ) = 3.368e-4 at baseline (and ≥ 9.91e-5 across all PDG (M_σ, Γ_σ) corners), reflecting the pion-loop/chiral-rescattering origin of f0(500). Matching SND's 1.9e-5 yields |g_{ρσγ}| = 0.7867 (+0.183/−0.214) GeV^-1 (0.2375× naive VMD). With g_{ρσγ} = +0.7867 GeV^-1 at √s=1.02 GeV (N_acc=4000), the KLOE large-angle resonance sum shifts the theoretical cross-section prediction by δ_th = −1.137e-4 (weighted theory shift Δa_μ^{ππ,th} = −0.5470e-11 in 0.316–0.922 GeV), corresponding to an extracted shift from fixed data of Δa_μ^{ππ,ext} = +0.5470e-11 (with f0(500) at −1.106e-4, now comparable to cancelling s-channel a1^0(1260) at −5.592e-5 and f2(1270) at +5.849e-5). At N_acc=4000, SND ±1σ spans δ_th ∈ [−1.394, −0.836]e-4 (Δa_μ^{ππ,ext} ∈ [+0.377, +0.692]e-11) for g_{ρσγ}>0, saturating the PDG total reaches −1.733e-4 (+0.883e-11), SND-matched PDG (M_σ, Γ_σ) corners span [−1.369, −0.822]e-4 ([+0.376, +0.675]e-11), and strictly real-at-spacelike analytic propagators consistently re-matched to SND give smaller |f0(500)| (0.794× for NWA, SUM −9.09e-5; 0.728× to 0.577× for Källén–Lehmann S-wave / chiral Adler-zero spectral propagators, SUM down to −6.80e-5 at N=600). Because B(ρ0→σγ→π0π0γ) constrains only |g_{ρσγ}| (allowing opposite sign: δ_th ∈ [−1.394, +1.331]e-4, Δa_μ^{ππ,ext} ∈ [−0.844, +0.692]e-11 at SND ±1σ, or [−1.733, +1.670]e-4 and [−1.035, +0.883]e-11 at the PDG total bound; an exact complex-phase scan over φ∈[0,2π) enlarges the const-W BW envelope by at most 1.1% in δ_th and 2.1% in Δa_μ^{ππ,ext}, while NWA peaks at 1.017e-4), because even for g_{ρσγ}>0 VMD-scale (+29%, SUM −2.62e-5; −9.47e-6 at SND −1σ), axial-coupling (f1_HKZ_phig, SUM −6.71e-5), and spectral-propagator variations cancel or flip the sign (f1_HKZ_phig + KL_Ad_unn + SND −1σ + f2_BR+1σ gives +7.24e-6 and Δa_μ^{ππ,ext} = −0.186e-11), and because omitted one-loop axial/tensor t+u boxes and S_brem/a1± pentagons are of comparable scale, these pole models do not establish the sign or a precision prediction; they establish only a scale envelope of |δ_th| ≲ few×10^-4 (|Δa_μ^{ππ,ext}| ≲ 1e-11) on KLOE large-angle. For KLOE small-angle, δ_th = −5.966e-7 (Δa_μ^{ππ,ext} = +0.0028e-11), also sign-uncertain under VMD-scale or sign variations. The gauge-invariant amplitudes are checked numerically against Ward identities and Bose symmetry, and are also evaluated in tree-level e+e−→π+π−γγ.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Fang, Kollatzsch, Signer, Zoller, arXiv:2609.00912, https://arxiv.org/abs/2609.00912
- Fang, Gündogdu, Kollatzsch, et al., arXiv:2610.09680, https://arxiv.org/abs/2610.09680
- Carloni Calame, Ghilardi, et al., Phys. Rev. D 114 (2026) 076022, arXiv:2607.24642, https://arxiv.org/abs/2607.24642
- Carloni Calame, Ghilardi, et al., arXiv:2603.28621, https://arxiv.org/abs/2603.28621
- Hoferichter, Kubis, Zanke, JHEP 08 (2023) 209, arXiv:2307.14413, https://arxiv.org/abs/2307.14413
- Danilkin, Hoferichter, Stoffer, Phys. Lett. B 820 (2021) 136502, arXiv:2105.01666, https://arxiv.org/abs/2105.01666
- Delorme et al., arXiv:2611.07067, https://arxiv.org/abs/2611.07067
- Achasov et al. (SND), Phys. Lett. B 537 (2002) 201, arXiv:hep-ex/0205068, https://arxiv.org/abs/hep-ex/0205068
- Akhmetshin et al. (CMD-2), Phys. Lett. B 580 (2004) 119, arXiv:hep-ex/0310012, https://arxiv.org/abs/hep-ex/0310012
- Bramon, Escribano, Lucio M., Napsuciale, Phys. Lett. B 517 (2001) 345, arXiv:hep-ph/0105179, https://arxiv.org/abs/hep-ph/0105179
