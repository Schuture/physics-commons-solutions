# [PC-5286] Solution: Finite-size scaling of the shear-modulus jump in the 2D Voronoi model at zero area stiffness (N = 64 to 1600)

### Problem

[PC-5286 · Shared critical scaling of strain stiffening in confluent tissue and biopolymer networks](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5286)

### Which open part does this address?

Provides finite-size scaling evidence in the 2D Voronoi model at zero area stiffness (N = 64 to 1600) that the differential shear-modulus jump K_c at onset γ_c has no resolvable size dependence, together with a matched-criterion comparison against a converged 2D diluted triangular fibre-network control in |γ − γ_c| W^(1/ν) > 1. Because Delaunay edge flips and plastic re-fluidization obstruct the finite-size scaling regime at large N and the correlation-length exponent ν is undetermined, whether the asymptotic critical exponents equal those of 2D fibre networks remains open; fixed-topology vertex models, 3D models, and plastic strain before tearing also remain open.

### Earlier submissions this builds on

None

### Result

In athermal quasistatic simple-shear simulations of the periodic 2D Voronoi model at K_A = 0 (p0 = 3.84, Poisson initial points, N = 64 to 1600, 111 floppy-to-rigid realizations), the shear-modulus jump at γ_c has no resolvable system-size dependence (K_c ~ W^(−0.021 ± 0.043), W = √N; 1/W extrapolation K_c^∞ = 0.1363 ± 0.0061), with decreasing relative variance RV(K_c) ~ W^(−1.34 ± 0.39) (0.162 to 0.0176), space-filling tension at onset (ψ(10^−4) = 0.972 to 0.980), small flat non-affinity (δΓ(8×10^−4) = 0.233 to 0.408), and a W-independent pre-flip initial stiffening slope (c_1 ~ W^(−0.012 ± 0.034)). On the small-strain window [2×10^−4, 1.5×10^−2], single-branch analyticity yields apparent f ≈ 1 in both Voronoi (1.010 to 1.014) and small-W 2D fibre networks (0.95 to 1.02 at W = 14, 20), so near-onset slopes do not establish asymptotic f. Extending both models to Δγ ≤ 0.41 and strictly excluding unconverged points, a converged Arzash-protocol 2D fibre control (z = 3.3, W = 14 to 40, n = 58; 13/464 Kc-window and 24/1450 total unconverged points excluded) shows downward finite-size drift in |Δγ| W^(1/1.4) > 1 (f_ind = 1.043 to 0.866 ± 0.032, f_ens = 0.890 ± 0.009 at W = 40; δΓ(8×10^−4) = 7.7 to 45.9), though the direct (K − K_c) W^(f/ν) collapse over W = 14 to 40 does not uniquely select the literature fibre exponents (0.79, 1.40) (for X ≥ 0.3, (0.43, 1.215) gives 3.12×10^−3, best hyperscaling (0.55, 1.275) gives 1.33×10^−3, and the unconstrained best fit hits the scan boundary at (0.44, 2.00) with 7.15×10^−4 vs. 7.12×10^−3 for (0.79, 1.40)). In 2D Voronoi, the pre-flip branch is cut off by edge flips (Δγ_1st_flip ~ N^(−0.440 ± 0.058), 0% unflipped survival at W ≥ 25) and post-flip rigid trajectories under strict steps (2×10^−3) suffer plastic re-fluidization at W = 32, 40 and O(1) finite-strain stiffening, leaving asymptotic f unestablished and ν undetermined (flat collapse across ν ∈ [0.5, 2.0]; std(γ_c) ~ W^(−0.914 ± 0.171)).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Huang, Cochran, Fielding, Marchetti, and Bi, PRL 128, 178001 (2022), arXiv:2109.10374, https://arxiv.org/abs/2109.10374
- Merkel, Baumgarten, Tighe, and Manning, PNAS 116, 6560 (2019), arXiv:1809.01586, https://arxiv.org/abs/1809.01586
- Arzash, Shivers, and MacKintosh, Soft Matter 16, 6784 (2020), arXiv:2004.09582, https://arxiv.org/abs/2004.09582
- Arzash, Shivers, and MacKintosh, PRE 104, L022402 (2021), arXiv:2104.10778, https://arxiv.org/abs/2104.10778
- Chen, Markovich, and MacKintosh, PRL 133, 028201 (2024), arXiv:2310.12383, https://arxiv.org/abs/2310.12383
- Zhang, Bouchbinder, and Lerner, J. Chem. Phys. 163 (2025), arXiv:2504.03200, https://arxiv.org/abs/2504.03200
- Pandit, MacKintosh, and Sharma, PRE 114, 025413 (2026), arXiv:2603.28397, https://arxiv.org/abs/2603.28397
- Ansell and Sussman, arXiv:2606.15100 (2026), https://arxiv.org/abs/2606.15100
- Berthier, Biroli, Manning, and Zamponi, Nat. Rev. Phys. 7, 313-330 (2025), https://ludovicberthier.github.io/divers/natrevphys-yielding2025.pdf
