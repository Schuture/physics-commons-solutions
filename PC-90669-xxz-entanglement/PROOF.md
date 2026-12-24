# Proof of the strong-coupling growth law

This is a readable account of the Lean proof of

```
theorem xxz_strong_coupling_sharp_long : XXZ.StrongCouplingSharpLong
```

The Lean file `Solution.lean` is the authoritative version. Every step below is **proved in Lean**. Lemma names refer to that file.

## Statement

For `0 < κ < 2` and `ε > 0` there are `T₀ > 0` and `Δ₀ > 1` such that for all `Δ ≥ Δ₀`, `T₀ ≤ t ≤ Δ^κ` and all large `N`,

`|S(t) - (16/3π) · t ln Δ / Δ²| ≤ ε · t ln Δ / Δ²`,

where `S(t) = halfEntropy Δ N t` is the entropy of the left half of `e^{-itH}|Néel⟩` on the open chain with `2N` sites.

## Notation

- `u = 1/Δ`. A *wall* of a configuration is a bond with two equal spins; Néel (`Ω`) has none. `n̂` is half the number of walls.
- `F` is the sum of the exchange terms `½(S⁺S⁻ + S⁻S⁺)` (the flips `fl b`). Up to an additive constant, `H = Δ (n̂ + u F)`.
- A flip toggles the two walls next to its bond, so `F = F₊ + F₀ + F₋`, where `F_d` changes the number of walls by `2d`
  (`Fg N k d`). `F₋ Ω = F₀ Ω = 0` when the chain is not too short (`Fz_Om` needs `2k+2 ≤ N`; it is false for `N = 1`).
- Window: `k = ⌈t ln Δ⌉`. `Htr N Δ k` keeps the complete Ising part but only the flips on the `4k+1` bonds nearest to the cut.
  `pr = F₊ Ω` (with the truncated `F`) is the sum, with amplitude `½`, of the `4k+1` states in which one antiparallel pair near the cut is exchanged.
  Each has two walls at distance 2, and `‖pr‖² = (4k+1)/4`.

## Step 1. Light cone with the Ising part kept exactly (parts `Dyn`, `Chain`, `MainA`–`MainE`, `Main2C`)

The exact state differs from `e^{-it Htr}Ω` by a telescoping sum over windows of increasing size. The term of a window `j > k` has
norm at most `2Δ · 4^j t^{j+1}/(j+1)!`. The Ising part is diagonal and kept exactly, so it does not enter
the "velocity": `k ≥ t ln Δ` is enough to make the sum negligible (`mn_far_wn`, `gg_far`). In the entropy bounds these far contributions
are weighted by the square root of a cost function (`Jn`) and summed to a quantity `R`, which tends to zero.

The entropy does not change under unitaries acting on one side of the cut (`entM_unitary`). So flips far from the cut can be dropped
on either side.

## Step 2. Energy conservation bounds the number of walls (part `Mom`, `mom_main`)

`G = n̂ + uF` commutes with `e^{-it Htr}`, so `‖G ψ(t)‖ = ‖G Ω‖ = u‖pr‖ ≤ 2u√k`. Schur tests give, for every vector χ, with `W(σ)` the number of
walls of the configuration σ: `‖F₊χ‖² ≤ Ck Σ_σ (W(σ)+1)|χ_σ|²`, `‖F₋χ‖² ≤ Ck Σ_σ W(σ)|χ_σ|²` and `‖F₀χ‖² ≤ C Σ_σ W(σ)²|χ_σ|²`. Together they give

`‖walls · ψ(t)‖ ≤ C √k / Δ` for all `t ≥ 0`, as soon as `C k ≤ Δ²`.

## Step 3. Uniformly local sums (part `Loc`)

Families `Σ_b o_b`, with `o_b` supported in a ball of radius `r` around the bond `b`, a definite degree `d` (it changes `n̂` by `d`), and norm `≤ g`.
`r`, `d` and `g` do not depend on `N` or `k`. They are closed under sums, scalar multiples, adjoints and commutators, and have norm `≤ C k`.
They can be split as `D + [n̂, s]` with `[n̂, D] = 0`. The key fact `UG_diag`: a degree-zero family acts on Ω as a scalar, and on vectors
supported on two-wall states as the same scalar up to an error `≤ C‖χ‖` with `C` independent of the size. The proof compares configurations
bond by bond in a neighbourhood of the walls.

## Step 4. Four-step Schrieffer–Wolff transformation (part `SW`, `sw_main`)

With `s₁ = F₊ - F₋` (so `[n̂, s₁] = F₊ + F₋`) and three further generators `s₂, s₃, s₄` built from commutators of local sums, put
`Z = e^{u⁴s₄} e^{u³s₃} e^{u²s₂} e^{u s₁}`. Then `Z (n̂ + uF) Z* = Ad + Rem`, where `Ad = n̂ + uF₀ + u²K₂ + u³D₃ + u⁴D₄` commutes with `n̂`,
`K₂ = [F₊, F₋]`, and `‖Rem‖ ≤ C k u⁵`. Each conjugation is expanded with
`‖e^S Y e^{-S} - Σ_{l<p} ad_S^l Y / l!‖ ≤ ‖ad_S^p Y‖ / p!`. Then, with real phases θ and θ',

`‖ψ(t) - (e^{iθ}(Ω - u·pr) + u e^{iθ'} e^{-it h₂} pr)‖ ≤ C (k/Δ² + t k/Δ⁴ + t √k/Δ³)`,

where `h₂ = F₀ + u([F₊,F₋] + (4k+1)/4 - 5/2)` acts on two-wall states. The second-order term of `h₂` is needed. Without it the error at
`t ~ Δ^κ` with κ close to 2 would be as large as the signal.

## Step 5. Two-wall dynamics (part `Two2`, `tw2_main`)

`h₂` keeps the two-wall sector. In it, the amplitude of `e^{-it h₂} pr` at the configuration with walls at `N-2-i` and `N+j` equals
`½ fr((i+j)/2, t)` for `i + j` even and `0` for `i + j` odd, up to an error `≤ C k (Ct)^m/m!` (any `m` with `16(m+2) ≤ k`).
Here `fr n t` is the amplitude of a walk on a path with Hamiltonian `hrel = K - (u/2)K² + (u/2)|0⟩⟨0|`, started at 0, where `K` is the
adjacency matrix. The proof compares the two evolutions in sup norm: exactly in the interior of the window, and by a light-cone bound near its edges.
The odd sector vanishes by parity.

## Step 6. Relative motion (part `Rel`)

With the shift `T`, `V = i(T - T*)` and `X = diag(2n+1)`:

- `i[K, X] = 2V` and `i[K, V] = 2(E₀ - E_last)`.
- A light-cone bound for `fr` gives `∫₀ᵗ |fr(last)|² → 0`.
- Smoothing: `∫₀ᵗ |fr 0|² ≤ 5` when `u√t ≤ 1`.
- `V ≤ A` with `A = √(4 - K²)` (from `V² + K² ≤ 4`). Its expectation at the origin is computed in the sine basis and tends to `16/(3π)`.
- The lower bound uses `∫₀^∞ |cw 1|² = 8/(3π)` for the free walk (part `Walk`).

Together: `rel_growth`, `Σ_n (2n+1)|fr n t|² = (32/(3π) + o(1)) t`, uniformly for `u√t → 0`. Also `rel_hankel`: the Hankel form
`Σ_{i,j} x_i fr(i+j+s, t) y_j` is bounded by `12‖x‖‖y‖`. This comes from Parseval in the sine basis and a perturbation argument for the `u`-terms.

## Step 7. Entropy bounds (parts `Ent`, `Ent2`, `Main2B`–`Main2D`)

Write the state as a matrix Ψ (left configurations × right configurations).

- **Upper bound** (`ent_upper_x`, `mt_upper`): for every unit left vector `x` and every cost function `J` on the left configurations,
  `S ≤ Σ_a J(a) Σ_b |Ψ_ab - x_a ⟨x, Ψ_{·b}⟩|² + Σ_a e^{-J(a)}`. This follows from the tangent-line bound `-λ ln λ ≤ λJ + e^{-J} - λ` (`ent_tangent`).
  The cost `Jv` charges `μ = 2 ln Δ + ln ln Δ` for each wall on the left (at least one wall unless `a` is the Néel half), so
  `Σ_a e^{-Jv(a)} ≤ (4k+8)e^{-μ} + 3e^{-10k}` (`jv_sum`). The first sum is `≈ μ · (straddling weight)`. The remaining terms are bounded by Steps 1–4.
- **Lower bound** (`entM_lower2`): if `Ψ = r ⊗ c + B + E`, where `‖B‖_op ≤ f`, `‖E‖_HS ≤ ε`, and the part of Ψ off the row `a₀` and the column `b₀`
  (the Néel halves) has weight `≥ q` and operator norm `≤ g`, then `S ≥ (q - g² - 4ε²) · 2 ln(1/(2f))`. In the application `f = (½ + H)/Δ`,
  with `H` the Hankel bound of Step 6, and `E` is the (Hilbert–Schmidt small) error of Step 4. This separates the error of Step 4, which is small only in Hilbert–Schmidt norm,
  from the logarithm.

In both bounds the main term is the *straddling weight*, the probability that the two walls are on opposite sides of the cut:

`q = (u²/4) Σ_n (2n+1)|fr n t|² ≈ (8/(3π)) t/Δ²`.

Each straddling pair contributes `2 ln Δ`: its left wall costs `μ ≈ 2 ln Δ` in the upper bound, and the lower bound has the factor
`2 ln(1/(2f)) = 2 ln Δ - O(1)`. This gives `(16/(3π)) t ln Δ / Δ²` from both sides.

## Step 8. Asymptotics (parts `Main2E`–`Main2H`)

The two finite bounds are evaluated along the filter `Δ → ∞`, `t → ∞`, `t ≤ Δ^κ` (`hh_sharp`). All relative errors tend to zero. The slowest are
of the order of `ln ln Δ / ln Δ` (the choice of μ, and `ln(1/(2f)) = ln Δ - O(1)`), `1/√t` (the `½` next to `V`) and `√t (ln Δ)²/Δ`
(Steps 2 and 4). The last one tends to zero because `κ < 2`.

## Where the restriction κ < 2 enters

The Schrieffer–Wolff error `t k/Δ⁴` and the bound on the wall number need `√t ln Δ / Δ → 0`. At `t ~ Δ²` different pairs of walls start to
collide (their density is `~1/Δ²` per site and their speed is of order one), and the two-wall description fails.
