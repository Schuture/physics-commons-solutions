# Uniform dimer covers of (Z/L)^3: fluctuations of order one

Status labels: **[Lean]** proved in `Solution.lean` (axioms: propext, Classical.choice, Quot.sound); **[paper]** proved on paper, not
formalised; **[conjecture]** not proved. "Sketch" means that an argument exists but was not checked line by line; such statements count as
[conjecture]. "Tested" means checked numerically on small graphs, which is evidence and not a proof.

## Main result [Lean]
`dimer3d_order_one : Dimer3D.OrderOne Dimer3D.Ensemble.uniform`, that is `UpperBound uniform ∧ LowerBound uniform`:
there are constants 0 < c ≤ C such that for every smooth periodic divergence-free mean-zero g and all even L ≥ L₀(g)
`c ‖g‖² ≤ Var X_L(g) ≤ C ‖g‖²`. The proof gives C = 25 (not optimised); c is explicit but tiny.

## Common set-up [Lean] (parts Defs, MO, SY, SP, TH)
* Layer transfer matrix `W` on `{0,1}^((Z/L)^2)`: `W S S'` = number of in-plane dimer covers of the layer minus `S ∪ S'`. `Zc L = tr W^L`,
  `W` is real symmetric. `b_x` (monomer insertion) satisfies `b_x W = W b_xᵀ`, `b_x b_y = b_y b_x`, `b_x² = 0`, `b_x b_xᵀ + b_xᵀ b_x = 1`.
* Two-point functions of vertical and in-plane dimers and monomer 2- and 4-point functions as traces of words in `W`, `b_x`, `b_xᵀ`.
* Lattice symmetries, each edge has probability 1/6, momenta are orthogonal, Gauss law in Fourier space.
* `mono_abs`: the structure factor S_i(k) is increasing in the momentum along any direction j ≠ i (reflection positivity).
* `trace_holder_max`: |tr ∏ A_t| ≤ max_t tr(A_t A_tᴴ)^(L/2).

## Upper bound [Lean] (parts US, UF)
Let S_i(k) = L⁻³ E|B̂_i(k)|². Transfer direction 0, component 1 (the other cases by symmetry), θ = k_0, j = Σ_e a_e b_x b_y over the edges e = (x,y)
of the layer in direction 1 with a_e = ± e^{ip·x}. Then j W = W jᵀ, and with the eigenvalues w_a of W and X_ab = |⟨a|j|b⟩|²
(so X_ab w_b² = X_ba w_a²) the pair (a,b),(b,a) contributes to L² S_1 − ⟨number of dimers⟩ the amount
  D X_ab (w_b² − w_a²)/w_a² · w_a w_b/(w_a² + w_b² + 2 w_a w_b cos θ),   D = w_b^L − w_a^L,
while tr([j, jᴴ] W^L) has the nonnegative pair terms D X_ab (w_b² − w_a²)/w_a². So L² S_1(θ,p) ≤ L²/6 + ⟨[j, jᴴ]⟩/(2 + 2cos θ), and the
commutator is local, hence O(L²). This is an f-sum-rule bound; the general matrix inequality is `pair_pos`, the result `spec_upper`.
Smoothness of g and lattice Parseval finish (`upper_uniform`).

## Lower bound [Lean] (parts GD, FP, NU, LR, QB, VE, SL, FO, FI)
1. `gauss_dom`: Gaussian domination for the monomer-dimer partition function with complex monomer weights f = Δu + s; Cauchy estimates give
   `fourpt_pw` for monomer 2- and 4-point functions in Fourier space.
2. `lro`: monomer long-range order. The plain infrared constant is not enough in d = 3 (Watson-type integral 1.26 > 1); the
   factor 2/3 of Taggi's argument (arXiv:1909.06558) gives a lattice sum `num_sum` < 1.
3. `bogoliubov` with the pair operator Y = Σ (ū_x − ū_y) b_x b_y: |⟨[J,Y]⟩|² ≤ S_0(θ;p) · Q(Y); ⟨[J,Y]⟩ is bounded below by `lro`,
   Q(Y) above by `Q_bound`. This gives `vert_lower`, then `spec_lower` for all transverse amplitudes (Gauss law, monotonicity).
4. `four_red` + `lower_uniform`: finitely many Fourier modes carry half of ‖g‖².

