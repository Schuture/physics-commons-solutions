# [PC-7188] Solution: Thermal-quantum crossover of neutron-star vortex creep in a single-filament model: crossover temperatures and glitch relaxation

### Problem

[PC-7188 · Thermal-to-quantum crossover of neutron-star vortex creep in old neutron stars](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7188)

### Which open part does this address?

Addresses the crossover temperature versus line tension, pinning geometry and lag, and its effect on post-glitch relaxation time, within a model filament and model lattices. Microscopic 3D vortex-nucleus dynamics, disorder and collective effects, strong drag, thermal feedback, the full bounce prefactor well below T0, some incomplete first-order upper branches, and exhaustive mapping of low-lag parity-broken multi-branch competition beyond the explicit DFT-0.02 (η=0.30) analysis remain open.

### Earlier submissions this builds on

None

### Result

In a (1+1)D single-vortex filament model with Magnus dynamics, zero drag and core mass, Λ=3 and periodic model nuclear potentials, the numerical bifurcation temperature T0 = ħω_b/(2πk_B) at lag ω/ω_c=0.5 ranges from 6.14×10^4 K to 7.60×10^8 K over Negele-Vautherin zones Z1-Z5 (excluding Z5-b3) and two TDDFT-based benchmarks. The crossover is first-order in parts of parameter space (e.g. NV-Z3-b1: T0=6.13×10^6 K, T_c=1.02×10^7 K) and second-order elsewhere; at low lag in strong discrete pinning (DFT-0.02, η=0.30), releasing the even-z constraint yields a parity-broken 1.5-site index-1 sphaleron (ΔE=4.76 MeV) with a second-order crossover at T_0=T_c=8.22×10^7 K followed by first-order quantum-to-quantum switches among 2-, 3-, and 4-site index-1 bounces at 7.17×10^7, 5.15×10^7, and 3.93×10^7 K. Solving directly at the self-consistent steady-state equilibrium lags (C_ss=30, verifying |S_eff/ħ−30|≤1.4×10^-3 at every interior lag without high-lag extrapolation) gives equilibrium crossover temperatures T_c^eq = 3.44×10^5 K (NV-Z2-b3), 1.12×10^6 K (NV-Z3-b3), 8.84×10^6 K (NV-Z3-b1, thermal at 10^7 K), 2.93×10^7 K (DFT-0.04), and 6.52×10^7 K (DFT-0.02). At 10^6 K, thermal-only creep gives τ_th/τ_ex = 0.88 (NV-Z3-b3, η_ex=0.9989) and 0.16 (NV-Z3-b1, η_ex=0.9961), while the coth prescription with T_q from Fujiwara et al. gives τ_F23/τ_ex = 377 and 56.3 (414 and 46.8 against the original coarse-chord τ_F23) for the same zones.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Link & Sedrakian (2026), arXiv:2609.01022, https://arxiv.org/abs/2609.01022
- Fujiwara, Hamaguchi, Nagata & Ramirez-Quezada, arXiv:2308.16066, https://arxiv.org/abs/2308.16066
- Nam & Sekizawa (2025), arXiv:2511.13263, https://arxiv.org/abs/2511.13263
- Larson & Link (1999), arXiv:astro-ph/9810441, https://arxiv.org/abs/astro-ph/9810441
- Seveso, Pizzochero, Grill & Haskell (2016), arXiv:1408.4298, https://arxiv.org/abs/1408.4298
- Link & Levin (2022), arXiv:2208.11494, https://arxiv.org/abs/2208.11494
- Kim & Shin (1998), arXiv:cond-mat/9809284, https://arxiv.org/abs/cond-mat/9809284
