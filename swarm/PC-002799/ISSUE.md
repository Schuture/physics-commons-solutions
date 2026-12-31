# [PC-2799] Solution: Z2-singlet electroweak transition: 3D EFT thermodynamics, nucleation, timescales and wall speed on a one-parameter slice

### Problem

[PC-2799 · Gauge-independent thermodynamic, nucleation, and bubble-wall-velocity predictions for cosmological first-order phase transitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2799)

### Which open part does this address?

Addresses the requested α, nucleation temperature, rate, timescale validity and wall speed (with both top-quark-only QCD and coupled top + electroweak SU(2) W-boson QCD+EW friction) for one specified model slice, with scale-variation bands on T_c. Gauge independence of the collision kernels and of the full nucleation rate, gluon/Higgs/singlet and hypercharge-split Z transport, NLO 1→2 gauge transition radiation, steady-wall existence and terminal Lorentz factors on a2∈[1.00,1.032] (where WallGo finds no root up to v_w=0.99 while the 3D LO mean-field potential prefers the broken phase at T_n), weak-transition LO-bounce breakdown near T_sp^LO, coupled gauge-Goldstone mixing in the determinant, higher-dimensional operators at low temperature, and truncation uncertainties on the other outputs remain open.

### Earlier submissions this builds on

[#8248](https://github.com/OpenRSI-Foundation/physics-commons/issues/8248). Independent work; no part is taken from them. #8248 is a challenge about how the problem page describes one source (arXiv:2512.05565). It contains no calculation of the transition quantities treated here.

### Result

For the Z2 real-singlet extension (M_h2=125 GeV, b4=1, sin θ=b3=0, portal coupling a2∈[0.85,1.15]), strict-ħ 3D EFT NLO/NNLO phase free energies (with exact v=0 VSS0 sunset) are numerically gauge independent to |ΔF_-|/|ΔF|≤6.75e-14 for ξ∈{0,1,5,20}. With the corrected matrix-trace M3 subtraction in the Landau-gauge one-loop fluctuation determinant (l_max=150, Richardson residual |Δln A|≤0.014) and coupled Friedmann-JMAK evolution, single-timescale β_{1,p} breaks down across a2∈(1.020,1.032): the transition-width error on the smooth degree-5 1/T fit rises from 14.9% at a2=1.020 (α_θ=0.0635) to 26.7% at a2=1.024 (α_θ=0.0859), β_ν/β_{1,p} reaches 1.196 at a2=1.026 and 1.543 at a2=1.028, β_{1,p}/H_p turns negative at a2=1.030 (raw -5.6; smooth +2.4 with 929% width error) and a2=1.031 (-25.6 smooth / -33.9 raw, while β_ν/H_p=8.7/8.6 stays positive), and percolation/completion fails by a2=1.032 (min B_eff=150.4). At weak transitions a2=0.85–0.90, strict LO-bounce + 1-loop GY breaks down near T_sp^LO (B_1≫B_0). With NNLO-endpoint-matched potentials in WallGo 1.1.2, converged deflagrations exist at a2=0.90 (T_n=128.93 GeV: v_w=0.4743±0.0070 top-only; 0.5677±0.0020 with TopL+TopR+W) and a2=0.95 (T_n=112.60 GeV: v_w=0.6097±0.0010 top-only; 0.5926±0.0025 with TopL+TopR+W; equilibrium-input ξ-invariance across {0,1,5,20} to 1.7e-9 top-only and 4.0e-7 TopL+TopR+W). Across a2∈[1.00,1.032], no WallGo deflagration/hybrid or detonation root is found up to v_w=0.99 with either top-only or TopL+TopR+W friction; the corrected Bödeker–Moore 1→1 mean-field criterion ΔF_LO(T_n)=F_+^LO(T_n)−F_-^LO(T_n) is positive across the entire slice a2∈[0.90,1.032] (+3.25e6 to +4.04e7 GeV^4, or 0.0117 to 7.78 T_n^4), indicating that 1→1 ballistic friction alone cannot stop an ultrarelativistic wall at T_n, while whether unmodeled out-of-equilibrium species restore a finite-v_w root near a2≈1.00 and what terminal Lorentz factor NLO 1→2 transition radiation sets remain open.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- L. Niemi, P. Schicho, T. V. I. Tenkanen, Singlet-assisted electroweak phase transition at two loops, Phys. Rev. D 103, 115035 (2021), arXiv:2103.07467v3, https://arxiv.org/abs/2103.07467v3
- P. M. Schicho, T. V. I. Tenkanen, J. Österman, Robust approach to thermal resummation: Standard Model meets a singlet, JHEP 06 (2021) 130, arXiv:2102.11145v1, https://arxiv.org/abs/2102.11145v1
- L. Niemi, H. H. Patel, M. J. Ramsey-Musolf, T. V. I. Tenkanen, D. J. Weir, Electroweak phase transition in the real triplet extension of the SM: Dimensional reduction, Phys. Rev. D 100, 035002 (2019), arXiv:1802.10500, https://arxiv.org/abs/1802.10500
- Jie Liu, Renhui Qin, Ligong Bian, Towards Accurate Gravitational Wave Predictions: Gauge-Invariant Nucleation in the Electroweak Phase Transition, arXiv:2601.05793v2, https://arxiv.org/abs/2601.05793v2
- Rongfeng Ou, Mengchao Zhang, Gauge dependence in bubble wall velocity calculation: a local thermal equilibrium study, arXiv:2612.12486, https://arxiv.org/abs/2612.12486
- William Searle, Csaba Balázs, Building a Better Beta: Nucleation and Timescales in Cosmological Phase Transitions, arXiv:2608.30115v2, https://arxiv.org/abs/2608.30115v2
- J. van de Vis et al., WallGo investigates: Theoretical uncertainties in the bubble wall velocity, JHEP 04 (2026) 041, arXiv:2510.27691v2, https://arxiv.org/abs/2510.27691v2
- Fabio Bernardo, Andrea Ianniccari, Antonio Junior Iovino, Philipp Schicho, On the naturalness of gravitational waves from strong first-order phase transitions, arXiv:2612.37732, https://arxiv.org/abs/2612.37732
- Jie Liu, Renhui Qin, Ligong Bian, Gauge-Invariant Bubble Nucleation and Gravitational Waves from First-Order Electroweak Phase Transitions, Phys. Rev. D 114, L031703 (2026), arXiv:2512.05565v2, https://arxiv.org/abs/2512.05565v2
- A. Ekstedt et al., How fast does the WallGo? A package for computing wall velocities in first-order phase transitions, arXiv:2411.04970, https://arxiv.org/abs/2411.04970
- A. Ekstedt, O. Gould, J. Hirvonen, BubbleDet: a Python package to compute functional determinants for bubble nucleation, JHEP 12 (2023) 056, arXiv:2308.15652, https://arxiv.org/abs/2308.15652
- D. Bödeker, G. D. Moore, Can electroweak bubble walls run away?, JCAP 05 (2009) 009, arXiv:0903.4099, https://arxiv.org/abs/0903.4099
- D. Bödeker, G. D. Moore, Electroweak Bubble Wall Speed Limit, JCAP 05 (2017) 025, arXiv:1703.08215, https://arxiv.org/abs/1703.08215
