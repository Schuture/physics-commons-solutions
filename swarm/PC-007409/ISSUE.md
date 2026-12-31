# [PC-7409] Solution: Semi-analytical kinetic model and initial-condition dependence for traveling droplets in the 2D nonreciprocal Cahn–Hilliard model

### Problem

[PC-7409 · Size selection of traveling droplets in the two-dimensional nonreciprocal Cahn–Hilliard model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7409)

### Which open part does this address?

It addresses the kinetic theory of droplet size selection and the question of initial-condition independence, using sharp-interface relations for circular droplets derived from the Gomez–Mori–Strikwerda system. A closed-form prediction of the distribution and mean from the control parameters remains open, since breakup rate, coalescence scale, fragmentation shape, evaporation rate and polar order are measured from the PDE rather than derived a priori; truly stationary distributions at weaker couplings (D12=-0.18, -0.20) in larger boxes and whether the low-N ordered traveling crystals (e.g. D12=-0.22 seed 0 and the spontaneously re-ordered 9-droplet state at D12=-0.25) have strictly infinite lifetimes or persist at L>>288 also remain open.

### Earlier submissions this builds on

None

### Result

For the noiseless 2D minimal Brauns–Marchetti model (D11=-1, κ=1, unit cubic coefficient, D12=-D21<0, D22=0.10, φ̄=-0.50, L=288), a mass-conserving population balance equation (PBE) with coalescence, breakup, U-shaped satellite-shedding and sub-critical Ostwald evaporation rates measured from simulations reproduces the single-seed t∈[15k,45k] window averages of √(droplet area) for D12=-0.18 to -0.25 with W1=0.97–2.50 (2.6–7.7% of ⟨d⟩) and KS=0.050–0.131; however, split-half tests (KS_half=0.208, 0.191, 0.288 for D12=-0.18, -0.20, -0.22) and extended multi-seed runs through t=135,000 show those [15k,45k] windows were still evolving. In extended late windows (t∈[60k,135k] or [75k,135k], 2–3 spinodal seeds): D12=-0.25 (KS_half=0.027–0.059, inter-seed KS=0.077, W1=2.26; 0.055/1.59 on [90k,135k]) and the chaotic branch of D12=-0.22 (seed 1 KS_half=0.038, W1_half=0.97; seeds 1 vs 2 on [60k,105k] KS=0.034, W1=1.08) reach genuine stationarity, where the constant-kernel PBE with evaporation (Const-K+disG) achieves W1=3.60 (11.4% of ⟨d⟩; per-seed 3.21–4.03), KS=0.114 (0.096–0.134) at D12=-0.25 and W1=2.50 (7.0%), KS=0.091 at D12=-0.22 (seed 1; 2.85/0.113 pooled seeds 1–2 on [60k,105k]), outperforming both the Rayleigh baseline and circular sharp-interface ballistic kernel once broad deformed-droplet tails develop. At D12=-0.20 relaxation is slow through t≈75k–90k (KS_half=0.064–0.165, inter-seed KS=0.138, W1=4.33; Const-K+disG W1=3.43, KS=0.106), and at D12=-0.18 coarsening continues through t=135,000 (KS_half=0.137–0.215, W1_half=4.65–6.18; Const-K+disG W1=2.14, KS=0.065 on the still-evolving window). Initial-condition dependence is regime-dependent and universal IC-independence fails in 2D: at D12=-0.25 disordered starts tend toward a chaotic polar-flocked droplet gas, whereas aligned lattices (6×6, 5×5) form long-lived metastable crystal transients rather than permanent attractors. Specifically, the 6×6 lattice reorganizes into a drifting ~20→18-droplet ordered state (lattice_aligned_c2, t∈[45k,65k]: α=30.6, 6.5× fewer mergers/time than spinodal [15k,45k], KS_half=0.199), and perturbing the saved 36-droplet state (not lattice_aligned_c2) with 10% uniform noise (lat6_kick10, t∈[45k,60k]) likewise reorganizes into a drifting ~20→18-droplet state (α=32.9, 9.0× fewer mergers/time, KS_half=0.197); directly kicking lattice_aligned_c2 at t=65k (with 10% uniform noise or RMS-matched droplet-scale smooth noise, two seeds each) and continuing lattice_aligned_c2, lat6_kick10, and lat5_aligned (5×5) unperturbed show that all of these high-N crystals melt into the chaotic droplet gas (lat5_cont by [60k,90k] with KS=0.057, W1=1.96 vs late spinodal; c2_cont and all kicked c2 runs over [75k,95k], with c2_kick10_s77 reaching KS=0.036, W1=1.30 on [125k,155k]), while lat6_kick10_cont later spontaneously re-orders past t≈110k into a stationary 9-droplet satellite-shedding traveling crystal (t∈[120k,180k]: N=10.76, core d=44.0–47.6, KS_half=0.070, KS=0.561 vs spinodal). At D12=-0.22 random spinodal starts themselves bifurcate spontaneously into a stationary ordered 8-droplet crystal (seed 0: α=20.2, KS_half=0.028 over [60k,135k], where well-mixed PBE fails with KS=0.725 and which survives both 10% uniform and smooth kicks over [75k,105k] with α=20.9 and 17.1) versus the stationary chaotic gas (seeds 1–2: α≈3.9, inter-seed KS=0.593 vs seed 0); at D12=-0.16 (L=192) five ICs give distinct droplet counts (N=2.1–10.6).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Brauns and Marchetti (2024), Phys. Rev. X 14, 021014, arXiv:2306.08868v4, https://arxiv.org/abs/2306.08868
- Gomez, Mori and Strikwerda (2025), arXiv:2509.21706v1, https://arxiv.org/abs/2509.21706
- Fruchart and Vitelli (2026), Nonreciprocal many-body physics, arXiv:2602.11111v1, https://arxiv.org/abs/2602.11111
