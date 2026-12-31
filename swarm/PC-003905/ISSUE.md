# [PC-3905] Solution: Equilibrated 2D r^-12 and harmonic fixed-zero-strain Weibull fits sit below 2/3 overall, with equilibrated r^-12 near 1/2 and small-x/large-N limits open

### Problem

[PC-3905 · Is the initial plastic strain-threshold exponent 2/3 in isotropic structural glasses?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3905)

### Which open part does this address?

It measures finite-size AQS first-event strain distributions across interactions, dimensions and annealing histories at fixed γ=0—with thermally equilibrated 2D r^-12 liquids at Tp=0.50 and deeply annealed Tp=0.08, equilibrated 2D harmonic spheres at Tp=0.05, and explicitly labeled fixed-length 3D r^-12 and 2D KA-LJ preparations—showing how whole-distribution fitted Weibull exponents compare with θ=2/3 and θ=1/2 and how they depend on equilibration, small-x right-censored cuts, and system size N. Because equilibrated 2D r^-12 at N≥512 (full and lower-tail cuts), equilibrated deeply annealed 2D r^-12 (Tp=0.08) across all small-x cutoffs, fixed-length 3D r^-12, and N=512 alone in fixed-length 2D KA-LJ remain compatible with 2/3 (whereas equilibrated 2D harmonic spheres stay below 2/3 at N≥512 down to the lowest 25%), the data do not establish that the asymptotic small-x, large-N limit has been reached; that limit remains open, as do equilibrated 3D/KA-LJ sweeps, larger deeply annealed systems, full shear-stabilized (σ_xy=0) FSS, and direct measurement of the nonphononic density of states.

### Earlier submissions this builds on

None

### Result

In athermal quasistatic shear simulations of constant-volume glasses quenched at fixed γ=0, both 2D r^-12 suites (Tp=0.50 and deeply annealed Tp=0.08) were thermally equilibrated via Verlet-list Swap+Displacement MC (unrestricted swaps, exact detailed balance after warmup; verified by stationary e_liq/e_IS plateaus, Fs(2π,t) decay, hot-vs-cold start crossing at Tp=0.08, and paired same-seed 4×/2× longer-MC AQS checks showing zero significant drift: Δe_IS=-0.00233±0.00157, p=0.156 at Tp=0.50 and +0.00196±0.00116, p=0.120 at Tp=0.08) and rerun. Equilibrating 2D r^-12 (Tp=0.50, mc=3000 after 300 sweeps at T=2.0, N=64–4096, M=705; main N=128–2048, M=565) removes earlier overdispersion (Burr-XII 2Δℓ=0.00, p=1.00) and shifts θ upward toward 1/2: whole-distribution joint EVT gives θ=0.4865±0.0405 (p=1.3×10^-5 vs 2/3, p=0.739 vs 1/2), shape-only gives 0.4424±0.0479 (σ_0-adjusted 0.4937, p=6.6×10^-6 vs 2/3, p=0.234 vs 1/2), WLS mean gives α=-0.6132±0.0340 (z=-0.39 vs 2/3), and held-out N=4096 gives z=-3.35 vs 2/3 (-1.77 vs 1/2); however, restricting to N≥512 (512–4096, M=265, free scale per N) gives θ=0.541±0.075 whole distribution (p=0.100 vs 2/3), 0.487±0.120 on the lowest 50% (p=0.150), and 0.454±0.172 on the lowest 25% (95% PL-CI [0.142, 0.818], p=0.238 vs 2/3, p=0.792 vs 1/2; N=512–2048 lowest 25%: 0.582±0.195, p=0.668), compatible with both 1/2 and 2/3. For equilibrated deeply annealed 2D r^-12 (Tp=0.08, mc=20000 after staged pre-equilibration, N=128–1024, M=245), a single Weibull fails (two-term crossover ΔBIC=-29.34 to -34.83, fixed 1/3, 1/2, 2/3 BICs indistinguishable), soft-spot hazard depletion strengthens to F_Tp050/F_Tp008=14.79±0.76, and right-censored small-x EVT fits are inconclusive across all cutoffs x≤0.020–0.050 (n=20–85/245, θ=0.320±0.292 to 0.729±0.175, p=0.272–0.752 vs 2/3). Equilibrated 2D harmonic spheres (Tp=0.05, mc=200 verified stationary through 5000 sweeps, N=128–4096, M=1285) give whole-distribution joint EVT θ=0.3282±0.0234 (shape-only 0.2230±0.0266, though mean FSS alone gives z=-0.83 vs 2/3) and stay below 2/3 at N≥512 (512–8192, free scale): 0.291±0.072 (lowest 50%), 0.340±0.110 (lowest 25%, p=0.0057 vs 2/3). The secondary comparison suites are fixed-length preparations: 3D r^-12 (mc=200 at T_bath=0.50, ~0.009 above its mc≥500 e_IS plateau, N=256–1024) gives joint θ=0.560±0.061 (p=0.084 vs 2/3; N≥512 lowest 25%: 0.586±0.215), and unequilibrated 2D KA-LJ (fixed MD=1500 at T_bath=1.00, N=128–512) gives pooled 0.376±0.059 drifting to 0.557±0.175 at N=512 alone (p=0.538).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Suda, Lerner & Bouchbinder, arXiv:2610.09619v1, https://arxiv.org/abs/2610.09619v1
- Kapteijns, Richard & Lerner, arXiv:1912.10930v2, PRE 101, 032130, https://arxiv.org/abs/1912.10930v2
- Lerner, Procaccia, Rainone & Singh, arXiv:1806.09134v2, PRE 98, 063001, https://arxiv.org/abs/1806.09134v2
- Shang, Guan & Barrat, arXiv:1908.08820v3, PNAS 117, 86, https://arxiv.org/abs/1908.08820v3
- Krishnan, Ramola & Karmakar, arXiv:2104.09181v2, Soft Matter 18, 3395, https://arxiv.org/abs/2104.09181v2
- Ruscher & Rottler, arXiv:1908.01081v4, Soft Matter 16, 8940, https://arxiv.org/abs/1908.01081v4
- Richard, Kapteijns & Lerner, arXiv:2303.12887v1, PRE 108, 044124, https://arxiv.org/abs/2303.12887v1
- Sreekumari et al., arXiv:2306.04917v2, https://arxiv.org/abs/2306.04917v2
