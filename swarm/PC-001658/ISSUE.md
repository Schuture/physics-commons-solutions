# [PC-1658] Solution: Approximate Liu admissibility by a Riemann-barrier condition: closure under limits and partial checks for approximation methods

### Problem

[PC-1658 · An approximate Liu shock admissibility condition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1658)

### Which open part does this address?

Addresses Open Problem #4 of Bressan (arXiv:2310.16707): the definition and exact limit closure (b) for general C² fluxes, full Definition 1 property (a) — initial-data approximation, (AL_ε), (P_ε) on all continuous-time strips, and (RL_ε) with a single compatible tolerance ε(ν) — directly for all nine scalar methods (general C² flux, explicit rates), localized contracting-cone uniqueness, and full Definition 1 property (a) for five n×n methods under the exact checked smoothness (C³/smooth) and method-specific data/sampling hypotheses of their published convergence theorems (without genuine nonlinearity, linear degeneracy, finite-inflection-point, or convex-entropy hypotheses). In n×n systems, (AL_ε) and (P_ε) also follow under uniform small TV for upwind Godunov, backward Euler, periodic mollification, and W^{1,1}_loc-in-x state-dependent diffusion, while the barrier condition (RL_ε) and a priori BV bounds for general small-TV solutions stay open for those four methods (only traveling-wave results for backward Euler and diffusion), as do lowering n×n regularity to merely C² and obtaining explicit rates ε(ν) for (RL_ε) in systems.

### Earlier submissions this builds on

[#7608](https://github.com/OpenRSI-Foundation/physics-commons/issues/7608). Independent work; no part is taken from them. #7608 is an upheld challenge to the problem text: with an unrestricted diffusion matrix B(u) the two requirements conflict, and a stability condition on B(u) will be added. It contains no solution.

### Result

For strictly hyperbolic n×n systems with f in C² on an ambient ball B_{R₀} (background radius M₀ < R₀/2) and small total variation M ≤ M₀, ε-approximate Liu solutions (Definition 1) are defined by ||u(0)−ū||_{L¹} ≤ ε, approximate L¹ time-Lipschitz continuity (AL_ε) on [0,T], approximate conservation (P_ε) on every continuous-time strip [τ,τ']×ℝ and every φ in C¹_c(ℝ²), and r⁻²∫_{-r}^{r}∫_{-5r}^{5r}|u(τ+t,ξ+x)−U_{u⁻,u⁺}(t,x)|dxdt ≥ c₀Ψ−ε for every local i-shock jump U with u± ∈ B̄_M, |u⁺−u⁻| ≤ M, and r in [ρ(ε), min(τ,T−τ,1)], where Ψ=max_{s∈I(0,σ)}|s|(λ_i(σ)−λ_i(s))₊; L¹_loc limits with ε_k→0 satisfy the exact Liu condition (Theorem 2, for M ≤ min(M₀, s₀/(2L_l)) with local shock-branch uniqueness). For arbitrary non-convex scalar laws (f in C²), all nine methods are proved directly to satisfy full Definition 1 with a single compatible explicit tolerance ε(ν) (including default ρ(ε)=ε): eight at rate O(√ν) on r ≥ √ν via pure C¹_c approximate Kruzhkov inequalities (C₁=8K/3), continuous-time strip extensions of Bressan–Chiri–Shen (arXiv:2010.00428, §6, with Backward Euler's O(ν) non-mesh endpoint residual absorbed into ε(ν)²=O(ν)), Lemma 2 (even-mollifier C¹-pairing bound removing the earlier C²_c test-function requirement for periodic mollification), and Lemma 3 (uniform time-continuity for possibly degenerate diffusion b≥0, with Carrillo/regularized entropy solution when b degenerates), under explicit data hypotheses ū−ū(±∞) ∈ L¹(ℝ_±) for front tracking and ||v^ν(0)−f(ū)||_{L¹} ≤ C₀^{JX}Mν for well-prepared Jin–Xin (or O(ν^{1/3}) for general ||v^ν(0)−f(ū)||_{L¹} ≤ C_{JX}) (Theorem 5(a)); and deterministic base-b van der Corput Glimm via Lemma 1 and Bianchini–Modena (2014, Thm 1) at rate ε_Gl(ν)=max(C_Gl,1)ν^{1/3}(log_b(1/ν)+2) on r ≥ ν^{1/3} (and O(ν^{1/4}log(1/ν)) on r ≥ √ν) (Theorem 5(b)). For smooth strictly hyperbolic n×n systems, Proposition 1 proves a self-contained localized contracting-cone uniqueness theorem on Bianchini–Bressan's L¹_loc-domain (no L¹(ℝ) decay needed, M < min(M₀, s₀/(2L_l), δ₀/(3C_S+5))). Combining Proposition 1, Theorem 4(2), explicit L¹_loc-localization proofs of (L), and direct proofs of (I), (AL_{ε₁(ν)}), and (P_{ε₂(ν)}) on all continuous-time strips, Theorem 6 establishes full Definition 1 with a single compatible tolerance ε_tot(ν)→0 for five n×n methods under their exact checked convergence-theorem hypotheses (no genuine nonlinearity, linear degeneracy, finite-inflection-point, or convex-entropy hypotheses): deterministic low-discrepancy Glimm (f in C³, smooth for S, λ_k ∈ (0,1/2], eq. (1.9) of Modena–Bianchini 2016 via Lemma 1, with (P_{O(ν^{1/3}log(1/ν))}) proved directly on all strips via Bianchini–Modena 2015), front tracking (f smooth, ν-approximate fronts with Υ ≤ δ_H, ū−ū(±∞) ∈ L¹(ℝ_±), Ancona–Marson 2007), artificial viscosity (f smooth, Bianchini–Bressan 2005), Jin–Xin relaxation (f smooth, strict subcharacteristic condition, scale-invariant derivative bounds eq. (8.2), and ||v^ν(0)−f(ū)||_{L¹} ≤ C_{JX}, Bianchini 2006), and semidiscrete upwind MOL (f smooth, λ₁ > 0, Bianchini 2003). For backward Euler and strictly dissipative state-dependent diffusion (f in C³), small traveling waves obey Liu's condition (Theorems 7–8), while Theorem 9 gives certified symmetric potential-flux counterexamples proving the small-TV threshold must depend on B.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- A. Bressan, One Dimensional Hyperbolic Conservation Laws: Past and Future, arXiv:2310.16707, https://arxiv.org/abs/2310.16707
- A. Bressan, M. T. Chiri, and W. Shen, A posteriori error estimates for numerical solutions to hyperbolic conservation laws, Arch. Ration. Mech. Anal. 241 (2021), 357–402, https://arxiv.org/abs/2010.00428
- A. Bressan and C. De Lellis, A remark on the uniqueness of solutions to hyperbolic conservation laws, arXiv:2305.17203, https://arxiv.org/abs/2305.17203
- A. Bressan and G. Guerra, Unique solutions to hyperbolic conservation laws with a strictly convex entropy, arXiv:2305.10737, https://arxiv.org/abs/2305.10737
- S. Bianchini and A. Bressan, Vanishing viscosity solutions of nonlinear hyperbolic systems, Ann. of Math. 161 (2005), 223–342, https://arxiv.org/abs/math/0111321
- S. Bianchini, On the Riemann problem for non-conservative hyperbolic systems, Arch. Ration. Mech. Anal. 166 (2003), 1–26
- S. Bianchini, BV solutions of the semidiscrete upwind scheme, Arch. Ration. Mech. Anal. 167 (2003), 1–81
- S. Bianchini, Interaction estimates and Glimm functional for general hyperbolic systems, Discrete Contin. Dyn. Syst. 9 (2003), 133–166
- S. Bianchini, Hyperbolic limit of the Jin–Xin relaxation model, Comm. Pure Appl. Math. 59 (2006), 688–753
- F. Ancona and A. Marson, Existence theory by front tracking for general nonlinear hyperbolic systems, Arch. Ration. Mech. Anal. 185 (2007), 287–340 (verified via F. Ancona, L. Caravenna, and A. Marson, arXiv:1803.01889, https://arxiv.org/abs/1803.01889)
- S. Bianchini and S. Modena, On a quadratic functional for scalar conservation laws, J. Hyperbolic Differ. Equ. 11 (2014), 355–435, https://arxiv.org/abs/1311.2929
- S. Bianchini and S. Modena, Quadratic interaction functional for general systems of conservation laws, Comm. Math. Phys. 338 (2015), 1075–1152, https://arxiv.org/abs/1412.6408
- S. Modena and S. Bianchini, Convergence rate of the Glimm scheme for general systems of conservation laws, Bull. Inst. Math. Acad. Sin. (N.S.) 11 (2016), 235–300
- M. T. Chiri and M. Zhang, Backward Euler approximations for systems of conservation laws, NoDEA 31 (2024)
