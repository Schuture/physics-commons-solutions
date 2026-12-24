# Notes: Poisson statistics of the Quantum Sun model for every α < 1/√2

Status tags: **[LEAN]** proved in Lean, **[PAPER]** written argument only, **[CONJ]** conjectured.

## Result

**[LEAN]** `quantum_sun_target : QuantumSun.Target`: (P) holds for every α in (0, 1/√2), every bath size and every
admissible bath. No `sorry`; the axioms used are `propext`, `Quot.sound` and `Classical.choice`.

**[LEAN]** Slightly more general form, `QS.poisson_of_lt`: (P) holds for every real α ≥ 0 with 2α² < 1 and every admissible
bath. This includes α = 0 (`free_poisson`, saved as the first milestone; `work/cand/free`).

The argument below was found and formalised in this run. The prose has not been refereed. Every step tagged [LEAN] is in
`Solution.lean` under the name given in backticks (namespace `QS`). Where the prose and the Lean file differ, the Lean
statement is the claim.

### Remarks on the definitions

- I found no definition that makes `Target` trivially true or false.
- **[LEAN]** The class of baths is not empty: `QS.exists_admissible` in `work/Sanity.lean` gives an admissible bath for every
  bath size (a diagonal matrix with distinct positive entries). This file is not part of the submission.
- **[LEAN]** The integrand in (P) is measurable (`measurable_Fc`), so the Bochner integral in the definition is the
  intended mean and not the default value 0.

## Notation

n = b+1+m. The chain is cut into m = r + K with K = ⌊m/q⌋ for a fixed q depending on α. H_r is the system with the bath and
the first r chain spins, E_a (a ∈ ι, |ι| = 2^(b+1+r)) its levels, h the last K fields, S_σ(h) = Σ ±h_s with signs σ.
The *decoupled* levels are E_a + S_σ(h): the couplings of the last K spins are set to zero. w_n is the mean level spacing.

## Part I. At a fixed energy the last K spins decouple [LEAN]

1. `card_eigenvalues_lt_eq`. Let D be real diagonal and D + M Hermitian. If Σ_ij |M_ij|² / (|D_i−e| |D_j−e|) < 1, then D + M and
   D have the same number of eigenvalues below e. (Compare the quadratic forms on the spectral subspaces of D.)
2. `two_var`, `lintegral_gk_le`. Means of 1/max(|y|,η) over one or two uniform variables are at most L(η) and 2L(η)²,
   L(η) = 3 + 2 log(1/η).
3. `decouple`. For fixed inner levels, fixed couplings |v_s| ≤ δ and a fixed energy e, the counting functions of the coupled and
   decoupled systems at e differ with probability at most |ι| 2^K (2η + 2 K δ² L(η)²).

The coupling enters through the sum of squares of its entries and not through its norm. With δ = α^r and η = 4^(−n) the bound is of order
2^n α^(2r) n³, which tends to 0 for small K/n when 2α² < 1 (`bad_small`). A norm comparison stops at α = 1/2.

## Part II. Close levels are rare [LEAN]

Put elog(x) = max(log(1/x), 0) and d_κ(x) = √(x²+κ²). The *deficit* of a Hermitian matrix with levels E_j is
D_κ = Σ_{j≠k} elog(|E_j−E_k| / d_κ(E_j−E_k)). It is infinite when a level is degenerate.

1. `Dd_diagonal`, `Dd_hermitian`. ∏_{j≠k}(E_j−E_k) is a coefficient of the characteristic polynomial of the commutator with the
   matrix, so it is a polynomial in the coupling.
2. `norm_det_diagonal_add_le`. |det(D+M)| ≤ ∏ d_i · exp(½Σ(|D_i|²/d_i² − 1) + ½Σ|M_ij|²/(d_i d_j)) for M with zero diagonal and d_i > 0.
3. `coeff_growth`. With 2. and Cauchy's estimate on |w| = κ, that coefficient q(z) at complex coupling z obeys
   |q(z)| ≤ ∏_{j≠k} d_κ(E_j−E_k) · exp(|z|² S/2), with E_j the uncoupled levels and S the second-order sum. The first sum in 2.
   cancels because the differences come in pairs of opposite sign.
4. `lemmaJ`. If a polynomial has |q(z)| ≤ e^Γ |q(0)| for |z| ≤ ρ, ρ ≥ 16, then
   K∫_1^{1+1/K} elog(|q(s)|/|q(0)|) ds ≤ 32 (1+log K) Γ / log ρ. (Factor out the near zeros; the far part is bounded below.)
5. `cube_avg`. Averaging over the ray s·g, s ∈ [1, 1+1/K], costs at most a factor e for nonnegative functions of g ∈ [−½,½]^K.
6. `lintegral_Sbar`, `sum_Gs_le`. The mean of S over the new fields is controlled by the deficits of the inner system at larger scales.
7. `chain_step`, `Pcl_step`. Let N_r = c₀ 2^r with c₀ the dimension of the bath space, and let P(r,Q) say: E D_{2^−i}(H_r) ≤ N_r (Q + 4 N_r 2^−i)
   for all i. Then P(r,Q) implies P(r+K, (1+Q)(1+θ) − 1) with θ = 32e(1+log K)/(K log 2) + 980 c₀ K (1+r+2K)² (2α²)^r 16^K + 4 c₀ 2^−K,
   provided K ≥ 4 and the first term of θ is at most ½.
8. `theta_small`, `deficit_bound`. Going from R−K to R with K = ⌊R/(q+1)⌋ and (2α²)^q < 1/32 gives θ ≤ 1/√R. The product of the
   factors 1+θ converges, so **one Q works for all r and all scales**. This is where all α < 1/√2 are reached.
9. `chainH_dbl`, `near_chain`, `near_small`. H_r ⊕ (−H_r) is again a chain of the same type (flip all chain spins in the second copy)
   over the bath H_B ⊕ (−H_B). That bath has simple spectrum exactly when H_B is admissible. A pair ±E_a, ±E_b at distance ≤ 2^−(i+j)
   adds at least j/2 to the deficit at scale 2^−i. So the mean number of pairs with |E_a ± E_b| ≤ ρ w_n is at most ε 2^(b+1+r)
   once n is large and K ≥ cn.

## Part III. Density of states and pair counts [LEAN]

1. `chE_chain`. |2^−(b+1+r) Σ_a e^{itE_a} − ∏_{s≤r} cos(t h_s)| ≤ C₀|t|, C₀ = Σ|(H_B)_ij| + 1/(1−α).
2. `mean_dens`, `tendsto_dos`. For a fixed Gaussian width δ, the smoothed density of the decoupled levels, divided by its predicted value,
   tends to 1 in mean, uniformly for bounded energies (Fourier integral, dominated convergence after t = τ/√n). In the Lean file
   this is stated for the levels without the last j+1 fields, which is what Part IV uses.
3. `single_anti`, `pair_anti`. P(|x+S_σ| ≤ d) ≤ C d/√K, and a product bound for two sign vectors that are neither equal nor opposite.
4. `pair_total`, `pl_pair`. Mean number of pairs of decoupled levels in a window of size w_n, from 3., a binomial sum and II.9.

## Part IV. Poisson limit of the decoupled levels [LEAN]

Keep the last j+1 fields free; j is fixed while n → ∞. Group the levels by the 2^j pairs {σ, −σ} of their signs. Let f = 1 − e^{−φ},
λ = ∫f, and let B(S_σ) be 1 minus the product of 1 − f over the levels of one group. The Laplace functional is E ∏_σ (1 − B(S_σ)).

1. `bonferroni`, `bonf_int`. Alternating bounds by the correlation sums Σ_{|T|=k} E ∏_{σ∈T} B(S_σ).
2. `exists_dual`, `cube_shift`, `smooth_compare`. If the sign vectors in T are linearly independent, B may be replaced by its Gaussian
   smoothing at a cost D_T·(width): shift h along dual vectors.
3. The smoothed B is within a small error of λ/2^j by III.2 (upper bound) and III.4 (lower bound, error C/4^j) (`pdata`).
4. `exists_core`, `card_Fn`, `card_nongen`. A set T that misses some sign pattern contains an independent subset R that also misses one,
   with T ⊆ Fn(R) and |Fn(R)| ≤ 2^(2^|R|). There are at most 2^r (2^r−1)^(j+1) such R of size r, so these T contribute O((1−2^−r)^j).
5. `poisson_abs`, `PL`. Hence the limit is Σ(−λ)^k/k! = e^{−λ}. `PL` holds for any random inner levels that satisfy III.1 and II.9.

## Part V. Assembly [LEAN]

1. `eig_transfer`. The levels of H_n are those of the coupled block matrix in the eigenbasis of H_r.
2. `exists_grid`, `grid_sum`, `compare_fixed`. If the counting functions agree at finitely many energies x_i w_n, the sums Σφ(E/w_n)
   agree up to ε times the number of levels in the window, which has bounded mean (`window_numbers`).
3. `compare_laplace`. By Part I the Laplace functionals of the coupled and decoupled levels differ by o(1).
4. `poisson_of_lt`, `target`. Combine with Part IV.

## Open gaps

None for `Target`. Not treated here, and not claimed:

- (L) for α ≥ 1/2, `Breakdown`, and any statement about α ≥ 1/√2.
- Energies other than zero, and rates of convergence.

## Approaches that failed or were replaced

- **One spin at a time in Part II.** Each spin costs a factor 1 + C/r, and the product grows like a power of r. Blocks of length
  proportional to r have summable errors.
- **Remez or Cartan bounds for the full discriminant.** The degree is of order 4^n, which is too large to be useful.
- **Norm (Weyl) comparison for the outer spins.** Works only for α < 1/2.
- **A separate argument for E_a + E_b.** Replaced by the doubled chain in II.9.
- **Removing levels with a close partner before Part IV.** Replaced by the pair count III.4.
- **Change of variables with integer determinants in Part IV.** Replaced by Gaussian smoothing and dual vectors.

## Numerical checks (evidence only; the proof does not use them)

`numerics/` tested the inequalities before they were formalised.

- `t1.py`: bound II.3, 720 checks, no violation.
- `t2.py`: the mean deficit per level stays between 0.87 and 2.03 for r ≤ 9 at α = 0.6 and 0.69 (300 samples for r ≤ 6, falling to
  58 at r = 9).
- `t3.py`, `t3b.py`: Lemma I.1. No violation in 407 trials at α = 0.55, nor in 13,660 energies at α = 0.65 and 0.69. Two runs were
  incomplete: `t3.py` produced no trials at α = 0.65, and `t3b.py` reached 83 of 200 samples at r = 8.
