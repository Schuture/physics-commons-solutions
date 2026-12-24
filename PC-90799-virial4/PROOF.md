# How the Endo–Castin formulas are proved

Guide to the proof in `Solution.lean`. Names in brackets are Lean names. For the quadratic form in `Virial4.lean`,

- B_{3,1}(ω) = I_{3,1}(ω) for every ω > 0 and 0 < α ≤ 9/2 [`fourthCluster31_general`],
- B_{2,2}(ω) = I_{2,2}(ω) + 1/(32 cosh ω cosh³(ω/2)) for every ω > 0 and 5/68 < α < 68/5 [`fourthCluster22_general`]; both together: `virial4_full`,
- B_{2,1}(ω) = I_{2,1}(ω) for every ω > 0 and 0 < α ≤ 9/2 [`thirdCluster_general`],

including the finiteness of all partition functions and the convergence of the truncated determinants, of the S-integrals and of the sums over the channels. Also in the file:

- the form is not negative on its domain, with or without trap, up to 2+2 particles for 5/68 < α < 68/5 and for 3+1 particles for 0 < α ≤ 9/2 [`stability_22`, `stability_31`],
- the trace formulas for all these mass ratios [`traceFormula22_general`, `traceFormula31_general`].

Every step below is proved in Lean. Part of the names are those of the equal-mass modules; the versions for general mass ratio have the same or similar names. The positivity on the full 2+2 interval is explained in `POSITIVITY.md`.

## 1. Contact systems and Krein's formula

A contact system [`Geo`] consists of a state space L²(V), a charge space L²(C), and for each contact pair s an isometry V ≅ C × R³, q ↦ (π_s q, κ_s), and a sign ε_s. The momenta are scaled with the masses, so that the kinetic energy is |q|². For E > 0

  G_E ξ(q) = Σ_s ε_s ξ(π_s q)/(|q|²+E),   T_E = |S|·W_E − Σ_{s≠t} ε_s ε_t X_{st}(E),   W_E = multiplication by const·√(|r|²+E).

`Geo.Pos c`: ⟨ξ, T_E ξ⟩ ≥ c √E ∫ γ²|ξ|² with a fixed weight γ. This is all that is needed for the operator; for 2+2 the stronger bound T_E ≥ c W_E is false, because the
contact form of two separate pairs has the symbol 1 − 1/cosh(πk/2), which vanishes at k = 0.

K_E = R₀(E) + G_E T_E⁻¹ G_E* is the resolvent of a nonnegative self-adjoint operator, the contact Hamiltonian. For systems without T_E ≥ c W_E one adds an auxiliary copy of the free system with a single contact pair and a small coupling, which makes T_E
coercive, and lets the coupling tend to 0 at the end.

## 2. The trapped system

With g_c = exp(−c X²) (Gaussian in the positions), S_b = e^(−bH), V_ρ = dilation, scale invariance of the contact condition gives the lens relation S_b g_c = g_{c/ρ} S_{bρ} V_ρ, ρ = 1+4bc. Hence

  P_β = g_a S_b g_a,  a = (ω/4) tanh(ωβ/2),  b = sinh(ωβ)/ω

is a semigroup [`LensSys.Pu_add`, `Pu_sa`]; its generator is H + (ω²/4)X². It is trace class [`lens_isTr`]. The min-max values of the quadratic form in the statement are the eigenvalues of this operator on the antisymmetric functions [`link_spec`, `level_eq'`], so the
partition functions of the statement are traces [`part_eq'`, `prt31_eq`] and are finite.

## 3. Cluster algebra for 2+2

Let W_J be the trace of the difference between the trapped semigroup with the contact pairs J and the free one, for four particles; J = all pairs, J = 0 or 1 (pairs with one common spectator: 1+2 and 2+1 subsystems), J = 2 (two separate pairs), J = ∅ (one pair). With z = Zone(ω) and
W₁₁ = z/(2cosh(ω/2)) one has W_0 = z W₁₂, W_1 = z W₂₁, W_∅ = z² W₁₁ and, because two identical pairs are bosons,

  W_2 = z² W₁₁ + W₁₁²/2 + W₁₁(2ω)/2.

So z·B_{2,2} = 𝒲 + W₁₁(2ω)/2, 𝒲 = W_all − W_0 − W_1 − W_2 + 2W_∅ [`state_B22'`, `alg_state`]. The last term divided by z is 1/(32 cosh ω cosh³(ω/2)): the extra term of the 2+2 formula is the exchange term of two decoupled pairs. It remains to show 𝒲 = z I_{2,2}.
In 𝒲 the coefficients c_J = (1, −1, −1, −1, 2) add up to 0, so all free parts and all diagonal parts cancel.

## 4. From states to charges

By Laplace transform in b and Krein's formula the trace 𝒲 becomes a combination of traces on the charges at one energy, regularised by Gaussians; scaling moves E to 1 [`cth_theta`, `csz_limit`, `alg_limit`]. In units of the diagonal part T_J ∝ 1 + θ Σ_{i∈J} t_i, where t₀, t₁, t₂ are the three
types of exchange operators (common up spectator, common down spectator, opposite pair) and θ < 1 comes from the auxiliary channel. With R_J = (1+θΣ_{i∈J} t_i)⁻¹ the result is

  Σ_J c_J Tr[R_J(Y₀ + θΣ_{i∈J} y_i)] = θ² Σ_{i≠j} Tr[ R_i t_j R (Y₀ t_i − y_i) ].

Every term contains two different exchange operators. The t_i have positive definite Gaussian features, t_i = F_i* σ_i F_i, and F_i F_j* is Hilbert-Schmidt with small weights for i ≠ j (modules `Fea`, `Feb`, `Fop`, `Gab`). So the traces are products of two Hilbert-Schmidt chains, and all
limits can be taken in this norm [`Chn`, `Chx`, `lma_abs`].

## 5. The trace is a flux at energy zero

Without regularisation Y₀ t_i − y_i is a commutator of t_i with a multiple of the dilated operator. A trace of commutators would vanish by cyclicity, but the operators are not trace class at infinity. With a cutoff χ in the scale coordinate λ = ln|r| the cyclic identity [`chx_cyc`] leaves only [t_i, χ], supported at the cutoff;
letting the cutoff go to infinity and rescaling, the energy goes to 0 and the operators become scale invariant [`flx_main`]:

  𝒲 = (1/(2 sinh ω)) lim θ² Σ_{i≠j} Tr[ R_i t_j R V_ρ (t_i χ − χ t_i) ]  at E = 0, ρ = e^ω.

## 6. Partial waves and the trace formula

At E = 0 the exchange operators commute with dilations and rotations. Frames adapted to the momenta of the spectator particles [`Frm`, `Ang`] split L²(C) into the channels (ℓ, ε); the Fourier transform in λ turns t_i into the operators t_i(S) in the variables (x, u) of the statement [`Pwa`, `Pwb`], and t_i conserves the length of
its spectator momentum, i.e. has the phase e^(iS(ω_i(z)−ω_i(z'))) in the gauge of the statement. So the flux in one channel is

  (1/2π) ∫ dS sin(ωS) Σ_{i≠j} pair terms = (1/2π) ∫ dS sin(ωS) (d/dS) ln det M^(ℓ,ε)(iS)

[`ftr_main`, `fin_main`, `fal_main`, `sli_main`], first with a cutoff X, then X → ∞ and θ → 1 with the bounds of the next section. Together with section 3 this is `fas_main` (2+2).

## 7. The trace integrals are well defined

2+2 [`V22`]: the truncated kernels satisfy 1 + t₀ + t₁ + t₂ ≥ w/10 with an explicit weight w > 0 [`coer_sum`]; the Fredholm determinant is positive and its logarithmic derivative is a sum of three pair terms Tr[t_i(1+t)⁻¹t_j(ω_i−ω_j)] [`fredK_main`, `pair_formula`]. Each pair term is bounded by Hilbert-Schmidt norms of overlaps of two different
frames, which are matrix elements of rotations; Bessel's inequality in ℓ and Plancherel's theorem in S give a bound of the sum over ℓ and the integral over S that is uniform in the cutoff [`PB`, `features`, `limit_thm`].

3+1 [`T31`]: the exchange of the two identical charges appears as a twist, a reflection of x. The untwisted terms are as for 2+2. The twisted first-order term is a single trace of an exchange operator times a reflection; its kernel is holomorphic in a strip of the dilation
parameter, and a contour shift gives exponential decay in ℓ and S [`red_det`, `hol_main`, `con_main`, `chr_main`, `twi_main`].

## 8. The 3+1 formula

There are three contact pairs with a common down particle, and the charge is antisymmetric under the exchange of the two remaining up particles, so the trace contains the swap operator [`prt31_eq`]. The 3+1 form is coercive (1+t₀+t₁ ≥ 1/10 at α = 1), so no auxiliary channel is needed. After sections 3 to 6 two terms remain: products of
two Hilbert-Schmidt operators, treated as above, and one term of first order, Tr[S R₀ w₀ R₀] with the swap S. It is computed from the explicit kernels: the constraint of the swap and the dilation fixes the momenta, a Frullani integral gives the value (2πt/sinh t)·k(e^t e, e^(−t) e) at t = ω, where k is the dressed 2+1 kernel
[`rsa_main`, `klm_main`], and the same value comes out of the twisted trace of section 7 [`tws_main`]. Assembly: `casm_main`.

## 9. Third order

For 2+1 particles the exchange operator at energy zero is, in the partial wave ℓ and after the Fourier transform in the scale coordinate, multiplication by an explicit function of S (`efimov21` minus 1). So the resolvent
equation has an explicit solution, a sum over the partial waves, and the flux of this solution at infinity is the trace integral of the statement [`uzn_main`]. The trace on the charges equals this flux [`ufl_main`]. Assembly: `uas_main`.

At general mass ratio the only new estimate is a lower bound of this function of S by a number larger than −1. With a = α/(1+α) the Legendre coefficient is ∫ P_ℓ(u)/(z+au) du = m/z + r(z) with m ≥ 0 and |r(z)| ≤ a(1 + a²/(2(1−a²)))/z² for z ≥ 1 [`zon_al`]. The Fourier transform of 1/cosh
is positive and ∫ 1/cosh² = 2, so the function is at least −a(1 + a²/(2(1−a²)))/(π√(1−a²)) ≥ −23/25 for a ≤ 9/11 [`zon_pos`]. (Numerically the minimum at α = 9/2 is −0.442.)

## 10. Lower bounds of the contact forms

- Equal masses [`pos_q0`, `rel_low`, `pob_rel_pos`]: t₀, t₁ ≥ −9/20 after a parity decomposition and a Schur test, and an exact Schur bound for the opposite pair.
- 3+1, 0 < α ≤ 9/2 [`MB.posi_main`]: with a = α/(1+α) ≤ 9/11, for E > 0,
  Re ∬ conj G(p) G(p')/(|p|²+|p'|²+E+2a p·p') dp dp' ≥ −(9/10) π² √(1−a²) ∫ |p||G(p)|² dp. The right side is −9/20 of the diagonal part. Two exchange terms act on each charge, so 1/10 of the diagonal part remains.
- 2+2, 5/68 < α < 68/5 [`NC.stab_full`]: see `POSITIVITY.md`. This is the only part of the proof that uses a numerical certificate (6547 boxes, checked by the kernel).
- Positivity of the contact form for all E > 0 makes the contact Hamiltonian nonnegative. In terms of `Virial4.lean` this says that the form is not negative on its domain for every ω, also for ω = 0 [`MB.stb_form`, `stability_22`, `stability_31`].
  For 2+2 particles this excludes a four-body Efimov effect on the whole interval 5/68 < α < 68/5.

## 11. Size

The single file has 768 modules, 166 000 lines, 8.3 MB. It imports only `Virial4` and Mathlib.
