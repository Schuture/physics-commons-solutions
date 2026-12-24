# Structure of the proofs

## 1. Statement and idea

`linear`: there are T₀, c > 0 such that for 0 < T ≤ T₀ and δ = 0 all correlation functions have infinite-volume limits analytic in |g| < cT.

The proof uses one energy scale only. No tree expansion and no multiscale analysis is needed. Ingredients:

1. A *heat-bath representation*: integrating out one spin species given the density of the other one gives a Markov chain of Gaussian
   Grassmann measures. Correlation functions become vacuum expectations of polynomials in fields Y_J which solve a linear equation driven by *fresh*
   independent copies of the free field.
2. Operator norms in a CAR algebra. The fields are bounded operators, ‖ψ(z)‖ ≤ const uniformly in T, and the propagator is a bounded operator on L²(box) with norm ≤ 1/(πT).
   So one step of the chain costs |g|/T.
3. A *gradient inequality* for odd elements of a Grassmann algebra inside the CAR algebra, with a loss 2^N in the degree N. The loss is harmless up to order
   d ~ const·log(1/T), because ‖C‖₂ ≤ const·T^{-1/4} is much smaller than T^{-1/2}. At order d the remainder is smaller than every fixed power of T.
4. A contraction in L² with the weight 1/(1+T²|x-x₀|²) for the remainder. It is uniform in the volume and in the length of the chain.

## 2. Finite model and heat-bath representation

X finite set of points, weights ε_z ≥ 0 (external points have ε = 0), vectors u_x, v_x in a Hilbert space, C(x,y) = ⟨v_y,u_x⟩, couplings q_z, s_z = ε_z q_z.
Fock space with levels ℓ = 0,1 (the two spins) and 2,3,... (fresh copies): ψ_ℓ(x) = Σ_i u_x^i (a_{ℓi} + b*_{ℓi}), ψ̄_ℓ(y) = Σ_i v_y^i (a*_{ℓi} - b_{ℓi}).
These operators anticommute pairwise, b_ℓ(x,y) := ψ_ℓ(x)ψ̄_ℓ(y) commute, and ⟨Ω, Π b_ℓ(x_i,y_i) Ω⟩ = det C(x_i,y_j) for each level.
U(P) := ⟨Ω, exp(Σ_z s_z b_0(z,z) b_1(z,z)) P Ω⟩ gives the finite-dimensional version of the functions `unnormalized`.

*Integration by parts*: U(b_ℓ(x,y)P) = C(x,y)U(P) - Σ C(x,y')U(b_ℓ(x',y) ∂P/∂b_ℓ(x',y')) - Σ_z s_z C(x,z) U(b_ℓ(z,y) b_{ℓ'}(z,z) P), ℓ' the other spin.
*Heat bath*: U(P) = U(θP), where θ replaces b_1(x,y) by Σ_z R(x,z) b_f(z,y), R = (1 + C s b_0)^{-1}, f a fresh level. (Induction on the degree in b_1: both sides satisfy the same recursion.
R is a finite Neumann series because b_0(z,z)² = 0.) The same holds with the spins exchanged.
Iterating J times: U(Π b_1(x_i,y_i) Π b_0(x'_j,y'_j)) = U(Π Y_J(x_i)ψ̄_J(y_i) Π Y_{J-1}(x'_j)ψ̄_{J-1}(y'_j)), where Y_0 = ψ_base and

    Y_{j+1}(x) = ψ_{j+1}(x) - Σ_z s_z C(x,z) Y_j(z) ψ̄_j(z) Y_{j+1}(z)        (levels renumbered: ψ_{j+1} is the fresh species j+2).      (CH)


## 3. Gradient inequality

Let c_k (k in a finite set) be annihilation operators of a CAR family and F = F[c] an odd noncommutative polynomial in the c_k, homogeneous of degree N; D_k = {c_k*, F}.
If Σ_k ‖D_k*[c] ξ‖² ≤ K²‖ξ‖² for every CAR family c and every vector ξ, then ‖F‖² ≤ 2^{N-1} K².

Proof. Double the system: independent c_k, e_k, e_k ι = 0 on ι(H) = H ⊗ vac, parity Γ of the e's. c̃ = (c+e)/√2, c̃' = (c-e)/√2 are independent, so F[c̃]F[c̃']* + F[c̃']*F[c̃] = 0.
With v = F[c̃]*ιξ: 2^{-N}‖F[c]ξ‖² = ⟨F[c̃']ιξ, F[c̃]ιξ⟩ = -⟨v, Γv⟩ ≤ ‖v_odd‖² ≤ Σ_k ‖e_k v‖² = ½ Σ_k ‖{c̃_k*,F[c̃]}*ιξ‖² ≤ ½K²‖ξ‖². ∎

## 4. Uniform bound on the chain

Hypotheses (B, m fixed): ‖ψ‖, ‖ψ̄‖ ≤ √B; the coefficient matrices of the fields have norm² ≤ B/T as operators ℓ²(modes) → L²(ε); ‖C‖ ≤ B/T on L²(ε), also with the weights
w_{x₀}; Σ_z ε_z|C(x,z)|² ≤ B T^{-1/2}; Σ_z ε_z |C(x₀,z)|²/w_{x₀}(z)² ≤ B T^{-m}; Σ_z ε_z w_{x₀}(z)² ≤ B T^{-m}; |q_z| ≤ ϑT.
**Claim**: for ϑ, T small (depending on B, m) ‖Y_j(x)‖ ≤ 2√B for all j and x.

(a) *Orders e ≤ d*, where 2^d T^{1/4} ≤ 1. Let Y_{j,e} be the part of order e in q, a polynomial of degree 2e+1. With cat_0 = 1, cat_{e+1} = θ Σ cat_{e1} cat_{e2}, θ = 3B²ϑ, by induction, for
every CAR family: ‖Y_{j,e}(x)‖ ≤ √B cat_e, and the matrix (D_k Y_{j,e}(z))_{z,k} has norm ≤ (B/T)^{1/2} cat_e. In the step the matrix norm gets the factor (B/T)(ϑT)(3B). For the sup norm
‖(D_kY_{j,e+1}(x))_k‖ ≤ ϑT (B T^{-1/2})^{1/2} 3B (B/T)^{1/2} Σcat cat = T^{1/4} cat_{e+1}, and the gradient inequality gives ‖Y_{j,e+1}(x)‖ ≤ 2^{e+1}T^{1/4}cat_{e+1} ≤ cat_{e+1}.
Moreover Σ_e cat_e ρ^e ≤ 2 if 4θρ ≤ 1.
(b) *Remainder*. The truncated sum Y^{[d]} solves (CH) up to an error P with ‖P‖ ≤ const T^{1-m}(4θ)^d, which is smaller than any given power of T if θ is small. D = Y - Y^{[d]} satisfies
D_{j+1} = -C s [Y_jψ̄_j D_{j+1} + ψ̄_jY^{[d]}_{j+1} D_j] - P. In the weighted column norm N(D)² = sup_ξ Σ_z ε_z w_{x₀}(z)²‖D(z)ξ‖² one gets N(D_{j+1}) ≤ (1/3)N(D_j) + (4/3)N(P), uniformly in j and in the volume, and
then a pointwise bound from Σ ε|C|²/w² ≤ B T^{-m}. ∎

(c) Two chains with couplings q, q' and different starts satisfy ‖Y_j(x₀) - Y'_j(x₀)‖ ≤ K_T (3^{-j} + (Σ_z ε_z w_{x₀}(z)²|q_z - q'_z|²)^{1/2}), K_T independent of the volume. A direct contraction for Y - Y' would need that
the start of one chain anticommutes with the other chain, which is not among the hypotheses. The formal proof therefore compares both chains with an auxiliary chain Z that starts at the free field and is built only from the fields c_k,
so that it anticommutes with everything that anticommutes with the c_k (`ch_exists_inner`, `ch_diff_inner`).
In Lean the constants are ϑ = 1/(12 B² 16^{m+1}), T₀ = 1.

## 5. Consequences for the finite model

J → ∞ gives |U(P)| ≤ M^{deg P}|U(1)|. Since 1 = ⟨Ω, e^{A}e^{-A}Ω⟩ = Σ_n (-1)^n/n! Σ_z Π s_{z_i} U(Π b_0b_1(z_i,z_i)), |U(1)| ≥ exp(-M'Σ|s_z|) > 0.
By (c) normalized correlation functions for the interaction in box L and in box L' ≥ L differ by at most K_T Σ_{ext} (∫_{Λ_{L'}\Λ_L} w_{x_i}²)^{1/2}.

## 6. Propagator, discretisation, limit

* Momentum space: k0² + e² ≥ |k0|^{a}|e|^{2-a} factorizes the uniform bounds ∫|Ĉ| ≤ const and ∫|Ĉ|² ≤ const T^{-1/2} into one-dimensional sums and integrals. sup|Ĉ| ≤ 1/(πT), |∂Ĉ| ≤ const T^{-2}, |ΔĈ| ≤ const T^{-3}.
  Plancherel gives all operator norms; for the weight use |z-x₀|² = |x-x₀|² - 2(x-x₀)(x-z) + |x-z|².
* The box is divided into cells, the field of a cell is the average over the cell. By Jensen all hypotheses of section 4 hold with constants independent of the partition and of the volume.
  The mesh goes to zero by dominated convergence (Gram bound for the determinants).
* The bounds of section 5 pass to the limit: Z_L ≠ 0 for |g| < cT and all L, and the correlation functions are uniformly Cauchy in L on this disc. So the limits are analytic. ∎

## 7. Expected obstruction for sharp boxes and larger domains [conj]

`HasAnalyticLimit` requires Z_L(δ(g),g) ≠ 0 for all large L on compact subsets of the disc. The interaction is cut off sharply at the box, while the covariance is that of infinite space.
At first order the tadpole -gC(0) is cancelled by δ exactly inside the box. At second order the sunset kernel is cut off at the faces, and the renormalized quadratic form keeps a surface potential
v_b = g²c_b, c_b = (1/π)∫_0^∞ [Σ₂(|k|²=1+q²) - Σ₂(|k|²=1)] q^{-2} dq. For grazing momenta this is a weak one-dimensional potential, which has a bound state with energy -(v_b/2)² if Re v_b < 0. The quadratic part then
has a zero mode when ik0 = k_∥² - 1 - c_b²g⁴/4, so zeros of Z_L are expected at |g| ≈ (4πT/c_b²)^{1/4}. This is inside |g| < cT^ε for ε < 1/4 and inside |g| < K/|log T| when T is small.
Evidence: numerics only. For the actual model c_b = 1.21, 1.36, 1.41, 1.43 (times 10⁻⁶) at T = 0.05, 0.025, 0.0125, 0.00625, so it converges to a nonzero limit (`num/surface.py`). In a slab with the actual propagator and the actual second-order self-energy profile, grazing momentum |k_∥| = 1, the smallest zeros of the determinant of the quadratic part are at |g| = 1628·T^{1/4}, constant within 0.2 % for
T = 10⁻⁵, 10⁻⁶, 10⁻⁷, 10⁻⁸ (`num/slab_low.py`; the formula gives the same phase and |g| about 3 % smaller, the grid spacing was 0.9). At T ≥ 0.006 these zeros are hidden by strong-coupling zeros at |g| ≈ 94 (`num/slab_real.py`). In a slab with a toy self-energy the determinant has zeros in g² at 0.158-0.161i for T = 0.00125, against
0.159-0.159i from the formula, and |g|T^{-1/4} is constant within 2 % between T = 0.02 and T = 0.00125 (`num/slab.py`). This is not a proof that the statements are false: the quartic part of the effective action was not controlled.

## 8. The second-order self-energy

Notation: ω_n = πT(2n+1), g(t,e) = T Σ_n e^{-iω_n t} e^{-ω_n²-e²}/(iω_n - e), f_t(p) = p g(t,p²-1), ρ(t) = min(t, 1/T - t), κ = |k|. T₀ = 1. C is an absolute constant that changes from line to line.

1. *Reduction to one dimension.* The propagator is radial in x, so C(t,x) = (1/(4π²r)) ∫ sin(pr) f_t(p) dp with r = |x|. Doing the angular integral in the sunset and using
   ∫_0^∞ sin(κr) sin(sr) r^{-2} dr = (π/2) min(κ,s) gives
2. *Time-energy propagator.* 1/(iω_n - e) = -∫_0^{1/T} e^{iω_n s} h_e(s) ds with h_e(s) = e^{-es}/(1+e^{-e/T}). By Poisson summation g(t,e) = -e^{-e²} ∫_0^{1/T} h_e(s) θ(t-s) ds with θ an alternating sum of Gaussians.
   This gives |g| ≤ 2e^{-|e|ρ(t)}, |g| ≤ e^{-e²}, a bound for ∂_e g for |e| ≥ 1/8, and ∫ g(t,e) de = -πT/sin(πTt) + O(ρ^{-2}) for ρ ≥ 1 (beta integral).
3. *Bounds for G.* ‖f_{±t}‖₁ ≤ C/(1+ρ), so sup|G_n| ≤ C ∫ (1+ρ)^{-2} dt ≤ C and ‖G_n‖₁ ≤ C, also with an additional factor ρ(t) in the t-integral. For |s| ≤ 1/2 the three momenta p+q+r = s cannot all be close to the
   Fermi momenta ±1, one factor is Lipschitz and exponentially small in ρ, and G_n(0) = 0 because f_t is odd. So |G_n(s)| ≤ C|s|.
4. *Derivatives in k.* With Φ(κ) = (2/κ)∫ min(κ,s)G(s)ds: Φ' = -(2/κ²)∫_0^κ sG, Φ'' = -2G(κ)/κ + (4/κ³)∫_0^κ sG. By 3 the Hessian of k ↦ Φ(|k|) is bounded. The first frequency difference replaces e^{iω_n t} by a function
   bounded by ρ(t), and the same formulas bound the mixed derivative.
5. *Second frequency difference.* Here the kernel is bounded by ρ(t)² only, and the integral ∫ρ²(1+ρ)^{-3} diverges logarithmically. The leading term is computed: A_κ(t) = ∫∫∫ f_t f_t f_{-t} M_κ(p+q+r) = m_κ (πT/sin πTt)³ + O(ρ^{-4}),
   M_κ(s) = max(-1,min(1,s/κ)), |m_κ| ≤ 1. The error term converges absolutely. In the leading term only ∫ sin(ωt)/t dt survives, by the symmetry t → 1/T - t, and this is bounded uniformly. For κ < 1/2 one compares with κ = 1/2. ∎

## 9. The renormalized theory for |g| < cT

Statement: for every ε ≥ 1 there are T₀, c > 0 such that for 0 < T ≤ T₀ there are δ, Γ with `Renormalized T (c T^ε) δ Γ`. Write δ = ν (a free parameter first), n(z) = ψψ̄(z), ⟨·⟩_Λ for normalized correlation functions with the
interaction in a bounded measurable region Λ of the strip.

1. *Finite model with quadratic vertices.* The quadratic vertices are absorbed by a Fredholm identity: Σ over quadratic vertices = det(1-A)·(determinants of (1-A)⁻¹C), A = C diag(εt) (`udet3_eq`). For |t| ≤ ϑT the covariance (1-A)⁻¹C
   satisfies the hypotheses of section 4 with 4B instead of B (`pert_hyp`), so the chain bounds apply for all |g|, |ν| ≤ ϑT.
2. *Smeared fields.* For polynomials P that are odd in the generators c_k, the doubling argument of section 3 gives ‖P[c/√2]‖² ≤ K²/2 when Σ_k‖(D_kP[c])*ξ‖² ≤ K²‖ξ‖², without a loss in the degree. A chain with generators λc is λ times the chain
   with coupling λ²s. So the gradient bound at coupling 2s gives, at coupling s, ‖Σ_z ε_z a(z)(ν - g n(z))Y(z)‖ ≤ K(|ν|+|g|)T^{-1/2}‖a‖₂ (`smear_bound`).
3. *Schwinger-Dyson.* ⟨ψ(x)ψ̄(y)⟩_Λ = C(x-y) + ∫_Λ C(x-z) m₁(z) C(z-y) + ∫_Λ∫_Λ C(x-z) m₂(z,w) C(w-y), m₁(z) = ⟨ν - g n(z)⟩, m₂(z,w) = ⟨ψ(z)ψ̄(w)(ν - g n(z))(ν - g n(w))⟩ (`sd_eq`).
4. *Bounds uniform in Λ.* Z_Λ ≠ 0; the correlation functions are bounded and Cauchy in Λ; by 2 the kernel m₂ defines an operator on L² of norm ≤ K₀(|ν|+|g|)²/T; with the inverse weight 1+T²|x-x₀|² it decays, so ∫_{|z-w|≥R}|m₂| → 0 (`rhyp_linear`).
5. *Infinite volume.* The limits are invariant under translations and rotations (`sym_shift`, `sym_rot`), so the amputated two-point function is a multiplier M(ν,g;n,k) = ν + μ(ν,g;n,k), continuous in k, radial, analytic along curves, and
   |μ| ≤ ρ₀T/32 for |ν| ≤ ρ₀T, |g| ≤ cT (`vtx_of_rhyp`).
6. *Vertex function and counterterm.* Γ = M/(1 + ĈM), because |ĈM| < 1/2. The condition Γ(0,k)+Γ(-1,k) = 0 on |k| = 1 is a fixed-point equation ν = F(ν,g) with F a contraction of the disc |ν| ≤ ρ₀T (Cauchy estimate in ν). The solution ν(g) is analytic,
   δ(g) = ν(g), δ(0) = 0, and all items of `Renormalized` follow (`renormalized_of_rhyp`). ∎

## 10. The renormalized theory for |g| < T^p, p > 3/4

For |g| above order T the chain of section 2 no longer contracts, because one step costs |g|·‖C‖ ~ |g|/T. Two changes give a larger domain: the tadpole is subtracted by the counterterm, δ = g C(0) + ν with |ν| ≤ ρ, and the propagator is split at an energy
scale E (√T ≤ E ≤ 1): Ĉ = lo + hi, lo = Ĉ e^{-(k0²+e²)/E²}. The high part has L¹ norm ≤ B/E² [`hi_l1`: the scale integral of Gaussians, each with a kernel that is a product of a function of time and a function of space, each shell bounded in L¹]; the low part has
operator norm ≤ B/T but the small diagonal |C_lo(z,z)| ≤ B E. Notation: r bounds |g|, ρ bounds |δ - gC(0)|.

1. *Low modes as external field.* For fixed low field φ the high modes are integrated by the heat-bath chain Y = φ + h - K_h W Y, W = g n - δ. In the sup norm this converges if r B/E² ≪ 1 (`inner_sup`, `inner_var`).
2. *Force.* The average over the high modes gives an effective force on φ, an odd polynomial. If ‖φ‖ ≤ a, a² ~ E, its norm is at most a multiple of (ρ + r a² + r²/E²)·a, because after the subtraction of g C(0) the first-order term is the low density, of size a²; the second order costs L₁ = B/E².
   It is Lipschitz in φ in weighted L² norms with the constant Γ = C(ρ + rE + r²/E²) (`force_bounds`).
3. *Low modes.* The functional of the low modes is written with a Langevin chain in Fock space, Y_{j+1} = (1-h)Y_j + b ξ_{j+1} + h K_l G(Y_j), b² = 2h - h², with fresh noise ξ_j (`lang_exists`; h → 0 and time averages along an ultrafilter). The drift is contracting in L² if BΓ/T ≤ 1/2,
   that is Γ ≤ T^{1+η}. This needs rE ≪ T and r²/E² ≪ T. With E = T^a the conditions are r < T^{1-a} and r < T^{1/2+a}; the best choice is a = 1/4 and gives r < T^{3/4}. The formal proof uses E = T^{1/4}, r = 2T^{3/4+η}, ρ = 2T^{1+η/2} (`fb_box`).
   The sup bound ‖Y‖ ≤ K√E again follows from the gradient inequality, now with finitely many Picard iterates and no loss in the degree (doubling argument of section 9), and a weighted contraction for the rest (`outer_bound`).
4. *Exactness.* The chains represent the true finite functional up to every order in the coupling (`subst`: Schwinger-Dyson equations and heat-bath steps in an algebra enlarged by fresh fields). Since both sides are analytic in the coupling with uniform bounds, they agree (`repr_bound`).
5. *Bounds for the finite system* (`fin_two`, constants uniform in the volume and in the partition). Z ≠ 0; all correlation functions are bounded; the second-order part m₂ of the amputated two-point function has L² operator norm ≤ K₀r²/T; multiplied by the low propagator, the amputated function
   (without the constant ν) has operator norm ≤ κ₁ = K₀(Γ/T + (Γ/T)²), which is a small power of T. The first bound is larger than T for r > T. The second one is what makes |Ĉ(ν+μ)| ≤ 1/4 possible: |lo·μ| ≤ κ₁, and the high part of Ĉ is ≤ 1/E.
6. *Continuum.* As in section 6; in addition the bounds on the disc |g| ≤ r and the convergence for |g| ≤ cT (section 9) give convergence on the whole disc by Vitali's theorem (`vit_ext`, `vit_loc`, `lim_of_box`). The amputated function μ is obtained as a limit of averages over cylinders of the smeared two-point
   function, analytic along lines through 0, and its symmetries follow from those at small coupling by the identity theorem (`vtx_of_box`).
7. *Counterterm.* As in section 9, with the bound for lo·μ at the Fermi surface: |μ| ≤ 8Tκ₁ ≤ ρ/32 for |k| = 1, n ∈ {0,-1} (`renormalized_of_vtx`). ∎

The names in brackets are theorems of the Lean file (namespace `FLB`).

## 11. The renormalized theory for |g| < T^p, p > 1/2

Same strategy with many slices. T = s^{4J}, energies E_j = s^{2j}, j = 0..J, Ĉ = Σ_j C_j, slice j < J has L¹ norm and operator norm ≤ Λ_j = B/s^{4(j+1)}, the last slice has operator norm ≤ B/T, and the diagonal of C_j is ≤ B s^{2j}
(`split_multi`). Couplings |g| ≤ r = s^{2J+10}, |δ - gC(0)| ≤ ρ = s^{4J+8}. Given p > 1/2, J is chosen with 2J + 11 ≤ 4Jp.
1. The slices are integrated one after the other, starting with j = 0, each by a Langevin chain with the sum of the lower slices as external field. G_j is the force on φ_j = Σ_{i≥j} ζ_i, an odd polynomial.
2. *Flow* (`rg_flow`). For |g| ≤ θ s^{2j+6}, |δ - gC(0)| ≤ θ s^{4j+6}: the sup and Lipschitz constants of G_j on ‖φ_j‖ ≤ K s^j are ≤ C θ s^{4j+6}, and after subtraction of (δ - gC(0))φ_j they are ≤ C(|g| s^{2j} + θ² s^{4j+6}). The induction loses
   constants, but not powers: the bound is improved at each step by a second-order Cauchy estimate in the coupling. The first-order term is explicit (Wick-ordered cubic term, size |g| s^{2j}); the rest is of second order in
   the coupling, and the previous bound on a disc of couplings larger by 1/(θ s²) makes it small.
3. For j < J the chain contracts in the sup norm, Λ_jΓ_j ≤ C s² (rows in L¹, `lch_sup`, `lch_var`, `av_drift`); for j = J one uses `outer_bound` as in section 10, Γ_J ≤ T^{1+η}. Result: `tower_bounds`.
4. *Exactness without power series* (`level_exact`, `tower_exact`). The Langevin step leaves the true functional invariant up to O(h^{3/2}) per step, if the force is the true one; the chain forgets its start exponentially fast. With step h = m^{-4} and
   n = m^5 steps the averages over the chain approach the true averages as m → ∞. No ultrafilter is needed.
5. The two-point function is estimated slice by slice, |μ·C_j| ≤ K s^9, |μ·C_J| ≤ K s^{10} (`fin_multi`, `box_multi`, `vtx_multi`), and Σ_j |μ C_j| ≤ 1/4 replaces the splitting into low and high part in step 7 of section 10 (`renormalized_of_vtxD`). ∎

The names in brackets are theorems of the Lean file (namespace `FLD`).
p = 1/2 is the limit of this method: at |g| ~ √T the sunset, estimated by L¹ norms, is as large as T. A smaller exponent needs cancellations on the Fermi surface.

## 12. The bounds of the criterion for |g| < K T^(4/3)

Statement (`power_criterion`): there are T₀ < 1 and K, K₀, K₁, K₂ > 0 such that for 0 < T ≤ T₀ there are δ, Γ with `Renormalized T (K T^(4/3)) δ Γ`, |Γ(n,k) - δ| ≤ K₀, first derivatives at |k| = 1, k₀ = πT at most K₁, and `SecondDerivativesBounded T K₂ (Γ g)`.
`reg_bounds` gives the same bounds together with the existence of the renormalized theory on the larger disc |g| < cT of section 9.
1. *Complex momenta.* e^{l·x} C(z) is the kernel of Ĉ(k₀, k + il) and satisfies the same operator bounds as C for |l| ≤ c₁T (`shift_mul`, `contHypK_of_mul`). In a determinant the exponentials factor out, so the second-order kernel m₂ of the theory with this covariance is e^{l·(z-w)} m₂(z,w).
   The bounds of section 9 apply to it (`rexp_linear`). So the Fourier transform of m₂ extends analytically to |Im k| < c₁T and is bounded there by κT, uniformly for |g| ≤ cT (`ext_hat`, `ext_curve`).
2. *Taylor expansion in g.* The first order of Γ vanishes by the renormalization condition up to the constant δ. The second order is the function `sunset`, up to a constant (`hat_second`); its second derivatives are bounded by section 8. The orders ≥ 3 are bounded by a two-variable Cauchy
   estimate (`two_var`, `landau`): a function bounded by κT for |g| < cT, |Im k| < c₁T has a third-order remainder ≤ C T (|g|/T)³, and its second momentum derivatives are ≤ C T⁻² T (|g|/T)³ = C |g|³/T⁴. This is bounded for |g| ≤ T^(4/3).
3. *Frequency differences* divide by at most (2πT)², which gives the same power of T. ∎

The names in brackets are theorems of the Lean file (namespace `FLE`).

## 13. The renormalized series for |g| < c T^ε, every ε > 0

Statement (`every_power_series`): for every ε > 0 there are T₀, c > 0 such that for 0 < T ≤ T₀ there are r > 0, δ, Γ with `Renormalized T r δ Γ` (the statement of `FermiLiquid.lean` with a small radius r), δ and Γ are analytic for |g| < cT^ε, there
Γ(g) is continuous, |Γ| ≤ 1, 1 - ĈΓ ≠ 0, Γ(0,k) + Γ(-1,k) = 0 for |k| = 1, and every correlation function, that is the limit of the sharp-box finite-box correlation functions for |g| < r, continues analytically to |g| < cT^ε and is bounded there by
T^(-ε(a+b)) (a + b pairs of external points); the continued two-point function is the Fourier transform of `dressed T (Γ g)`.
So the renormalized perturbation series in g of every correlation function converges at least for |g| < cT^ε.

Scales T = s^(2J+2), E_j = s^(2j), slices j = 0..J, |g| ≤ s^44; for given ε the number J is chosen with 44/(2J+2) ≤ ε, and then s small. Constants that depend on J only are absorbed by powers of s. G_j is the force on the fields of the scales ≥ j as in section 11,
m_j its linear part, N_j the rest.
1. *Approximation by finite tori.* The infinite system is approximated by N⁴ points with exact translation invariance (period P in space, P = m+1, N = (m+1)⁴). Then m_j is a multiplier with a symbol σ_j(k) (`Gj_equiv`, `mm_equiv`, `mm_mulT`).
2. *Non-linear part* (`flow`, parts V, A, F). N_j is Lipschitz with the constant s^31 (10 s²)^j on all fields that stay bounded by s⁻⁶ under the chains of the lower scales, also after multiplication by numbers |t| ≤ 1/s. The gain s² per scale comes from the
   maximum principle for the odd polynomial t ↦ N(tφ): after its linear term is removed it is O(t³). The linear term itself goes into m_(j+1). So the power counting of the quartic interaction is exact, and only constants depending on J are lost.
   Boundedness of the fields follows by Picard iteration and the gradient inequality of section 9 with a loss that depends on J only.
3. *Linear part* (`torus_flow`; parts Mul, Comm, Slice, Count, Tor). Weighted operator bounds for m_(j+1) - m_j, with products of Poisson kernels as weights, are equivalent to bounds for finite differences of the symbol (`sy_of_op`). So σ_j varies by at most s^16·(distance) near the Fermi surface.
   If in addition |σ_j| ≤ s^(2j+20) at the Fermi surface, then |σ_j(k)| ≤ C s^20 (E_j + |k₀| + |e(k)|), and the multiplier σ_j·(slice j) is small in all weighted norms. This is the cancellation on the Fermi surface that section 11 does not use.
4. *Exactness and uniqueness* (`uni_exact`, `crude_all`, `cmp_states`). For tiny couplings the towers of chains represent the states of the finite systems, with one universal sequence of chain parameters. Two families of states that satisfy the Schwinger-Dyson equations with kernels that approach each other have the same limit.
5. *Limit of large tori at tiny couplings* (`tiny_lim`; parts Ker, Rie, Cel, Cho, Lim). The torus states converge to the same limit as the states of the sharp boxes, all symbols σ_j converge along momenta k_m → (n,κ), and the limits are rotation invariant, because a rotated torus is also an admissible finite system.
6. *Counterterm scale by scale* (`tune`). δ_(j+1)(g) is chosen such that the mean of σ_(j+1) over the two lowest frequencies at the Fermi surface vanishes in the limit; this is a contraction on a disc of radius s^(2j+20)/2 around δ_j(g). Limits at tiny couplings extend to the whole disc by Vitali's theorem, since all bounds of step 3 are uniform in the torus.
7. *Assembly* (part Fin). Γ = Y/(1 + ĈY), with Y the limit of σ_(J+1); |ĈY| ≤ 1/2 by the Lipschitz bound of Y and the condition at the Fermi surface. The correlation functions are limits of the tower functionals, bounded by s⁻⁶ per field. ∎

What the theorem does not say: that the partition functions of the finite boxes have no zeros for |g| < cT^ε, and that the finite-box correlation functions converge there. By section 7 this is expected to be false for the sharp boxes of `FermiLiquid.lean` when ε < 1/4 **[conj]**.
The names in brackets are theorems of the Lean file (namespace `FLT`).

## 14. Every power of T with periodic boxes

*Definitions* (`latt`, `propagatorP`, ..., `RenormalizedP`, `EveryPowerDomainP`). They are copies of the definitions of `FermiLiquid.lean`. The only change is the propagator used for a finite box: the momentum integral ∫ d³k/(2π)³ is replaced by the sum (2L)⁻³ Σ over the momenta k ∈ (π/L)ℤ³ of the torus with
the side 2L. The box [0,1/T) × [-L,L]³, the vertices, the counterterm, the normalization and the limit L → ∞ are unchanged, and the limit is the propagator of the infinite system. `per_free` proves the conventions of `FreeConvention` for this propagator (antiperiodic in time, period 2L in space, Z = 1 without interaction).

*Theorem* (`every_power_periodic`). For every ε > 0 there are T₀, c > 0 such that for all 0 < T ≤ T₀ there are δ, Γ with `RenormalizedP T (c T^ε) δ Γ`, and `Renormalized T r δ Γ` holds with the sharp boxes for some r > 0.

*Proof.* The library of section 13 was generalised from one sequence of tori to all sequences with period P_m ≥ m+1 and N_m ≥ P_m⁴ sites per direction, with constants that do not depend on the sequence, and for all chain parameters above a threshold.
1. *The counterterm does not depend on the sequence* (`unq`). For small g the two-point function of the infinite system determines the vertex function by Fourier uniqueness, and the condition at the Fermi surface is a fixed-point equation of a contraction, so δ is unique near 0, and on the disc by the identity theorem.
2. *All large tori* (`good_all`). If the bounds of the tower failed for arbitrarily large P and, for these P, for arbitrarily large N, the failures would form a sequence as above, a contradiction. In the same way the correlation functions have the same limit along all sequences.
3. *Exactness on the whole disc* (`tow_exact`). For one finite system the functionals of the tower converge to the exact normalized correlation functions, first for tiny couplings, then on the disc |g| < s⁴⁴ by Vitali's theorem. Bounds A^|W| of the tower give |U(X,Y)| ≤ A^(2(a+b))|Z| and the lower bound |Z| ≥ exp(-2A⁴ Σε (|g|+|δ|)).
4. *Continuum limit in a fixed periodic box* (`per_lim`). For fixed period 2L the finite systems with N = 2M+2 sites per direction converge to `unnormalizedP` as M → ∞ (dominated convergence, Gram bounds uniform in N). Σε = (2L)³/T does not depend on N, so the bounds of step 3 hold for the periodic box:
   Z_L ≠ 0 for |g| < r', L ≥ L₀(r'), for every r' < s⁴⁴, and all correlation functions are bounded uniformly in L.
5. *L → ∞ on the disc* (`every_power_periodic`). Pointwise convergence follows by contradiction from step 2 with a sequence of tori that approximates the bad boxes; locally uniform convergence follows from the uniform bounds and analyticity in g (`per_an`). Points outside the strip are reduced to the strip by antiperiodicity (`per_shift`). ∎

So the conjectured failure of the sharp-box statement (section 7) is due to the sharp edge of the box and not to the physics of the model: with periodic boxes the statement is a theorem.

*Bounds of the criterion except the second derivatives* (`every_power_periodic_first`, separate file `EveryPowerPeriodicFirst.lean`). The function Y with (two-point function) = Ĉ + ĈYĈ is Lipschitz with a constant (J+1)s²⁷, and Γ = Y/(1+ĈY). Then
Γ - Γ' = (Y - Y')/((1+ĈY)(1+Ĉ'Y')) - (Ĉ - Ĉ')YY'/((1+ĈY)(1+Ĉ'Y')), |Ĉ|·|Y| ≤ 1/2 because Y is small at the Fermi surface, and |Ĉ - Ĉ'| is estimated by |Ĉ||Ĉ'| times the distance of the momenta. This gives the Lipschitz constant 1 for all T ≤ T₀ (`fir_G_lip`).
The counterterm is bounded by s²⁰ (`fir_tune`). The second derivatives are not claimed: the bounds of the tower lose a factor 1/T for them. ∎

## 15. All bounds of the criterion for |g| < T^p, p > 1/2 (sharp boxes) and p > 1/3 (periodic boxes)

1. *Second differences* (`sea_tune`). The flow on the tori bounds the increments of the linear part of the force from scale to scale together with their second differences in frequency and momentum. The sum over the scales gives, for the function Y with
   (two-point function) = Ĉ + ĈYĈ and for |g| < s⁴⁴ (T = s^(2J+2)), second differences ≤ C(J+1)s²⁷/T times the product of the two displacements. The same follows for Γ = Y/(1 + ĈY), with C/T (`sec_secD`).
2. *From differences to derivatives* (`c2_propagation`). A function F(g,k), analytic and bounded in g on a disc, with second differences in k bounded by B on the whole disc and C² in k for small g, is C² in k on the whole disc with second derivative ≤ B, and the derivatives are analytic in g.
   So the second derivatives of Γ are analytic in g and ≤ C/T for |g| < s⁴⁴, although the C² property is only known for small g to begin with (section 12).
3. *Schwarz lemma.* For small g, Γ = δ₂g² + g²·sunset + O(g³) (section 12), and the second derivatives of `sunset` are bounded uniformly in T (section 8). So ∂²Γ - g²∂²sunset has a zero of order 3 at g = 0 and is ≤ C/T for |g| < s⁴⁴; for |g| < T^p it is ≤ C (T^p s^(-44))³/T. For p > 1/3 and J large this is ≤ 1.
4. *Uniqueness* (`renormalized_unique`). Two solutions of `Renormalized` for the same T (with radii r ≤ r') have the same δ and Γ on |g| < r. So the Γ of the periodic construction is the Γ of `renormalized_half` (sharp boxes, p > 1/2), and the bounds carry over.

## 16. A polylogarithmic domain with periodic boxes

*Theorem* (`polylog_periodic`). The proof repeats section 14 (scales E_j = s^(2j), T = s^(2J+2), |g| ≤ s^44), but now the number of scales J+1 may grow while s goes to zero like a power of 1/J: every threshold has the form s ≤ c/(J+1)^a with a and c independent of J.
Then |g| ≤ s^44 is a power of 1/|log T|. Two steps of section 13 and 14 lose too much in J and are replaced.

1. *Good fields* (`KB`, `Rep`, `Fm`, `Cl`). In section 13 the good fields of the scale j are polynomials whose amplitudes shrink from scale to scale, because the gradient inequality loses a factor 2 per degree and is used once per scale. Now a field is represented by a polynomial whose letters live in independent slots
   (independent copies of the fermionic modes, one factor per slot). The anticommutator Y_l Y_l'* + Y_l'* Y_l of such a family is a sum Σ ± U_(l,i) U_(l',i)* of families of lower degree, so its size is controlled by row bounds, not by a new gradient inequality (`KB.norm`). The three operations of the flow keep the form: a linear map
   (`KB.app`), the product of three fields (`KB.mul3`, constant ≤ 4), and the average over fresh modes (`Rep.avN`). Only once, at the end, all slots are identified, at the price n^(n/2) for the degree n. Families are graded by the degree, with amplitudes A_n = 3ϱ(J+1-n)/s² at the scale n, ϱ = 10(J+1)⌈1/s⌉ (`flowU`).
2. *Weights* (`half_sy`, `half_op`, `half_mul`, `half_gain`). The weights of section 13 are powers of distances up to 2^(J+3). Now a weight is a product of at most three half powers w = p^(1/2) per direction, p a Poisson type kernel, for all scales. If the symbol σ of a convolution operator is bounded by A together with E^m times its differences of order m ≤ 2, then
   its conjugation w C_σ w⁻¹ is bounded by a constant times A; the class of such symbols contains the products that occur, without loss of differences from scale to scale.
3. *One step of the flow without loss* (`V_sharp`). The nonlinear part of the force is extracted from the odd function t ↦ G(t f) with the weights of a circle average, Σ_m w_m G(t_m f) with |t_m| = R = 1/s and Σ|w_m| ≤ 1/(R²(R-1)). One step multiplies the Lipschitz constant of the nonlinear part by 1 + O(s) only, so J+1 ≤ 1/s steps cost a bounded factor.
4. The rest (torus estimates, exactness, choice of the counterterm scale by scale, uniqueness, limits) is as in section 14 with the thresholds made explicit (`torus_flowU`, `tiny_limU`, parts Tor, La1, La2). ∎

*What is open.* The numerical value of a (a power of the thresholds of several parts) was not computed. The second derivatives are not claimed. For |g| < c/|log T| all losses per scale would have to be 1 + O(|g|); the slot representation costs √n^n for the degree n and does not reach this.

## 17. The sharp boxes for |g| < T^p, p > 3/8, p > 1/3 and p > 1/4

*Theorems.* `renormalized_quarter` and `power_criterion_third`. (`renormalized_three_eighths`, `renormalized_third` are the intermediate steps.) Scales E_j = s^(2j), T = s^(2J+2), s small and J large but fixed; the constants may depend on J.

1. *Comparison of box and torus.* The finite system in the sharp box of side 2L, with the covariance of the infinite space, is approximated by the restriction of the interaction of a much larger discrete torus to the sites Λ inside the box. The flow theorem of section 13 (one Langevin chain per scale) applies to every such subsystem
   once the linear part m_j of the force at the scale j has the size E_j in the weighted norms. For the torus m_j is the convolution operator σ_j controlled in section 14. For the box write m_j = χ σ_j χ + X_j, χ = characteristic function of Λ. So two things have to be small compared with E_j: the difference X_j and the commutator of σ_j with χ.
2. *The difference X_j: Schwarz lemma.* X_j is analytic in g on |g| < ρ_j = E_j^(p₀) with values of size E_j. If its Taylor coefficients of order < n vanish, or have been subtracted, then for |g| < ρ_i with i > j it is at most a constant times (ρ_i/ρ_j)^n E_j ≤ E_i, provided n p₀ ≥ 1. The first orders of box and torus agree,
   because the tadpole is local and δ is the same. The second order (`so_box`, `so_tor`) is the local term -(δ'(0) - C(x,x)) Σ_(z outside) C(x,z)C(z,x), C the covariance of the slices below j; it is ≤ s^(-30) E_j (`torus_V`), because δ'(0) cancels the tadpole up to O(E_j). With n = 3 this gives p₀ ≥ 1/3.
   For p > 1/4 also the third order is computed explicitly (`so_third`, `so_tor_two`) and estimated, a kernel part (`third_nonlocal`) and a local part (`third_local`), and the lemma is used with n = 4 (`sz_two`).
3. *The commutator: two norms near the faces.* σ_j is, up to a constant and a part of size s^27 E_j, bounded by A ≈ |g|² together with its scaled differences (`torus_flatp`), so (1-χ) σ_j χ is of order |g|², much larger than E_j, unless something is gained near the faces. Let b_j(x)² = 1 + Σ_a 1/(s^j (1 + dist(x_a, faces))) ≥ 1. The fields are measured in
   L²(w² b_j²) and the forces in L²(w²/b_j²), w a weight as before. The covariance K_j of the slice maps forces to fields, and b_j K_j b_j costs only a logarithm: the energy shell of width E_j has width at most √E_j = s^j in the momentum component orthogonal to a face (`th_rho`), so a field of this slice is spread over the distance 1/s^j (`tw_glob`, `tw_free`).
   The commutator gains: ‖b_j⁻¹ (1-χ) σ_j χ b_j⁻¹‖ ≤ C A (s^j)^θ for every θ < 1 (`tw_comm`, `bx_slb`). With the same norm for fields and forces (plan RW, `arc_cub`, `tr_box`) the gain is only (s^j)^(1/2).
4. *Where the exponent comes from.* One needs |g|² (s^j)^θ ≤ E_j for |g| < E_j^(p₀), s^j = √E_j: 2p₀ + θ/2 ≥ 1. The gain θ = 1/2 gives p₀ ≥ 3/8 (plan RW), θ → 1 gives p₀ > 1/4 (plans RX and RY; plan RX stops at 1/3 because of item 2). The condition |g|² √E_j ≤ E_j at the last scale E_j ≈ T is the same as for the zeros expected in section 7, |g| ~ T^(1/4).
5. *Two-norm versions of the flow* (`V2_step`, `A2_step`, `flow2`): the arguments of section 13 with different weights for the arguments and the values of the force. The limits (box and torus to infinity) and the choice of δ (from the torus) are as in sections 13 and 14 (`box_renormalized`).
6. *All clauses of the criterion for p > 1/3*: by uniqueness (section 15, item 4) the Γ of the sharp boxes is the Γ of the periodic construction, whose second derivatives are bounded for |g| < T^p, p > 1/3 (section 15, items 1-3). For 1/4 < p ≤ 1/3 the bounds of δ, of Γ and of its first derivatives follow in the same way from section 14 **[paper]** (this corollary was not written in Lean separately); the bound of the second derivatives is open there. ∎

