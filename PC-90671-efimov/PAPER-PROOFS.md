# Paper proofs of the analytic modules (one section per module)

Notation. `ρ = ‖z‖`, `t = log ρ`, `Ψ = g.Ψ`, `C` a constant that may change from line to line and depends only on `V, s, g, k, M`.
`A(K) := ∫ Ψ² |∇K|²`. `N(χ)² := en6 V χ χ + (M+1) ip6 χ χ`. Since `-M ≤ 3 V x` we have `pot6 V ≥ -M`, so `N(χ)² ≥ ∫|∇χ|² + ∫χ²`; since `V ≤ 0`
also `N(χ)² ≤ ∫|∇χ|² + (M+1)∫χ²`. `Dκ (z) := fderiv ℝ κ z z` (Euler derivative, `|Dκ| ≤ ρ|∇κ|`).
Ground-state representation (`GroundState.lean`, `en6_ground`): `en6 V (Θκ)(Θκ) = ∫ Θ²‖∇κ‖² + Hop V Θ·Θ·κ²` for smooth `Θ` and `κ` of compact support.
For a function of `t` : `rad h z = h (log ‖z‖)`, `|∇ rad h|² = h'²/ρ²`. Everything radial vanishes for `t ≤ log R₀` (and `log R₀ ≥ 0`), so `z = 0` is harmless.
`IsCritical V` gives: `V` smooth, compact support, `V ≤ 0`.

## TrialNeg
`h(t) = χ((t-T)/L)`, `χ ∈ C_c^∞((0,1))` nonzero (e.g. a `ContDiffBump`, or a product of `Real.smoothTransition`s). By `en6_ground`, `hopΨ`, `norm_grad_rad`:
`en6(Ψ rad h, Ψ rad h) = ∫Ψ²(h'²/ρ² + (HΨ/Ψ)h²) ≤ ∫ Ψ² ρ^{-2}(h'² - s² h²) + C∫_tube Ψ² ρ^{-2} h² ≤ v∫(h'²-s²h²)dt + C∫ e^{-t}(h'²+(1+s²)h²)dt`
(`radial_log` with `G = e^{-2t}(h'² - s²h²)`, `tube_log` with `G = e^{-2t}h²`). `∫h'² = L^{-1}∫χ'²`, `∫h² = L∫χ²`. First choose `L` with `∫χ'²/L² ≤ (s²/2)∫χ²`, then `T` large
⇒ the form is `< 0`. Take `T_j = T + jL`, `j = 0..n`: the supports are disjoint, so on the span `en6` and `ip6` are diagonal and `en6 ≤ -c·ip6` with some `c>0`; the span has dimension `n+1`
⇒ `lev6 V n ≤ -c` (use `lev6_eq_absLevel` + `MinMax.absLevel_le`, or `csInf_le` directly with the lower bound `-M`).

## Effect
(a) Exterior bound: for `χ ∈ D6`, `J = rad`-type cutoff: `κ = Jχ/Ψ` is supported in `ρ ≥ R ≥ R₀` ⇒ `en6(Jχ,Jχ) ≥ ∫ HΨ/Ψ (Jχ)² ≥ -(s²+C)R^{-2}∫χ²` (from `hopΨ`: `|HΨ| ≤ (s²+C)ρ^{-2}Ψ` for `ρ ≥ R₀`).
(b) `J = 0` for `ρ ≤ R`, `J = 1` for `ρ ≥ 2R`, `0≤J≤1`, `|∇J| ≤ C/R`. `en6(χ,χ) - en6(Jχ,Jχ) = ∫ (1-J²)(|∇χ|² + pot6 χ²) - 2Jχ∇J·∇χ - χ²|∇J|²
 ≥ -M∫_{ρ≤2R}χ² - √ε∫|∇χ|² - C(1+1/√ε)R^{-2}∫_{ρ≤2R}χ²`.
(c) Let `η>0`. Choose `R` large, then `ε` small, then `N, A_i` from `finite_rank_approx (2R)` with this `ε`. If `S ≤ D6`, `finrank S = n+1 > N` and `en6 ≤ E ip6` on `S` with `E < 0`, there is `0≠χ∈S` with `∫_{A_i}χ = 0` for all `i`;
 then `∫_{ρ≤2R}χ² ≤ ε∫|∇χ|² ≤ εM∫χ²` (as `∫|∇χ|² ≤ en6 + M ip6 ≤ M ip6`). So `en6(χ,χ) ≥ -η∫χ²` and `E ≥ -η`. Hence `lev6 V n ≥ -η` for `n ≥ N` (`le_csInf`; the set is nonempty because `sInf ∅ = 0` and `hneg`).
`vanish`: by `finite_rank_approx R (ε = η/(2(M+1)))` and `∫|∇ψ|² ≤ en6 + M = M - lam ≤ M` it suffices: for every bounded measurable `A` and `η'>0` there is `Λ` with `(∫_A ψ)² ≤ η'` for every ApproxEig with `lam<Λ`.
Suppose not: pick successively `ψ_1,…,ψ_K` with `(∫_Aψ_j)² > η'`, `lam_{j+1} ≤ lam_j/2`, `lam_1 < Λ₁`. From the residual bounds of `ψ_j` (tested with `ψ_k`) and `ψ_k` (tested with `ψ_j`), symmetry of `en6`, `N(ψ)² = -lam+M+1 ≤ M+1`:
`(lam_j - lam_k)|⟨ψ_j,ψ_k⟩| ≤ 2 lam_j^{10}√(M+1)` ⇒ `|⟨ψ_j,ψ_k⟩| ≤ 4√(M+1) lam_1^9 =: ω`. With `α_j = ∫_Aψ_j`, `u = Σα_jψ_j`: `Σα_j² = ⟨1_A,u⟩ ≤ |A|^{1/2}‖u‖`, `‖u‖² ≤ (1+Kω)Σα_j²` ⇒ `Kη' ≤ Σα_j² ≤ (1+Kω)|A|`, contradiction for
`K > 2|A|/η'` and `Λ₁` so small that `Kω ≤ 1`.

## TubePoinc
`g̃(r) := ⨍_{|x|<a} K(x, r e) dx` with `e` a fixed unit vector of `Space` (smooth in `r`, parametric integral of a smooth compactly supported function). By rotation invariance of `K` : `g̃(|Y|) = ⨍_{|x|<a} K(x,Y)dx` for every `Y`.
`g̃(r) = 0` for `|r| ≤ R - a` because `|(x,re)| ≤ a + |r| ≤ R`; note `a ≤ R₀/4 ≤ R/16`. `q(t) := g̃(e^t)`; it vanishes for `e^t ≤ R/2` and for `t` large.
(T2) `∫ q'(t)² e^{-t}dt = ∫_0^∞ g̃'(r)²dr`; `|g̃'(r)|² ≤ ⨍_x |∇K(x,re)|²dx`; integrate over `r>0`, average over the sphere of directions (rotation invariance of `|∇K|`, or: the function `Y ↦ ⨍_x|∇K(x,Y)|²dx` is radial and use `integral_fun_norm_addHaar`):
 `∫ g̃'² dr = (1/4π)·⨍_x ∫_Y |∇K(x,Y)|²|Y|^{-2}dY ≤ C∫_{|x|<a}Ψ²|∇K|²dz`, since by `tubeΨ` `Ψ² ≥ (Cρ)^{-2}` and `ρ² ≤ a²+|Y|² ≤ 2|Y|²` where `∇K ≠ 0`.
(T1) By invariance of `K, Ψ, ρ` under `ex6, flip6` the integral over `tube a` is ≤ 3 × the integral over `{|x|<a}`. There `K - g̃(ρ) = [K(x,Y) - g̃(|Y|)] + [g̃(|Y|) - g̃(ρ)]`.
 First bracket: for fixed `Y`, `poincare_convex` on the ball `|x|<a` of `Space`; weights: `Ψ²/ρ ≤ C²ρ^{-3} ≤ C²|Y|^{-3}` and `Ψ² ≥ C^{-2}ρ^{-2} ≥ C^{-2}|Y|^{-2}/2`; only `|Y| ≥ R-a ≥ R/2` contributes ⇒ ≤ (C/R)A(K).
 Second bracket: `0 ≤ ρ-|Y| = |x|²/(ρ+|Y|) ≤ a²/(2|Y|)` ⇒ `(g̃(|Y|)-g̃(ρ))² ≤ (a²/(2|Y|)) ∫g̃'²dr` (crude, whole integral), and `∫_{tube, ρ≥R/2} Ψ² ρ^{-1}|Y|^{-1} ≤ 2∫_{tube,ρ≥R/2}Ψ²ρ^{-2} ≤ C∫_{R/4}^∞ r^{-2}dr ≤ C/R` (`radial_tube`/`tube_log` with a continuous
 cutoff version of `r^{-2}`). Then use (T2). Fubini on `E6 = WithLp 2 (Space×Space)`: `WithLp.volume_preserving_symm_measurableEquiv_toLp_prod` (see `Transfer.lean` for examples).

## Gap
Take `q` from `tube_poincare`, `κ := K - rad q` (smooth, compact support, zero for `ρ ≤ R/2`), `κ₁ := Ψκ/Φ`. `Ψκ = Φκ₁`, so by `en6_ground` for `Ψ` and for `Φ`:
`∫Ψ²|∇κ|² = ∫Φ²|∇κ₁|² + ∫(HΦ/Φ - HΨ/Ψ)Ψ²κ²`.
`|∇κ₁|² ≥ (Dκ₁)²/ρ²`, `Φ Dκ₁ = Ψ(Dκ + κ j)`, `j := DΨ/Ψ - DΦ/Φ`, `|j| ≤ 2C·1_tube` (Euler fields). `∇κ - ∇K` is parallel to `z`, hence `|∇κ|² - (Dκ)²/ρ² = |∇K|² - (DK)²/ρ² ≤ |∇K|²`. So
`A(K) ≥ ∫Ψ²|∇κ|² - ∫Ψ²(Dκ)²ρ^{-2} ≥ ∫Ψ²ρ^{-2}[(Dκ+κj)² - (Dκ)²] + ∫(HΦ/Φ-HΨ/Ψ)Ψ²κ² ≥ (3+s²)∫Ψ²κ²ρ^{-2} - ∫_tubeΨ²(4C|κ||Dκ|ρ^{-2} + 2Cρ^{-1}κ²)`,
where `|HΦ/Φ - 3/ρ²| ≤ 1_tube C/ρ`, `|HΨ/Ψ + s²/ρ²| ≤ 1_tube C/ρ²`. `|Dκ| ≤ ρ|∇K| + |q'(t)|`, and for `ρ ≥ R/2 ≥ 1`: `|κ||Dκ|ρ^{-2} ≤ (1/R)(|∇K|² + q'(t)²ρ^{-2}) + κ²ρ^{-1}`.
`∫_tube Ψ² q'(t)² e^{-2t} ≤ C∫q'² e^{-t}dt ≤ C·C₁A(K)` (`tube_log`), `∫_tubeΨ²κ²ρ^{-1} ≤ (C₁/R)A(K)`. This is the first claim. Second claim: `K² ≤ 2κ² + 2(rad q)²`, `∫_tubeΨ²(rad q)²ρ^{-2} ≤ C∫q²e^{-t}dt ≤ (2C/R)∫q²dt`.
`coercive`: by `hopΨ` `∫HΨΨK² ≥ -s²∫Ψ²K²ρ^{-2} - C∫_tubeΨ²K²ρ^{-2}`; the second part of `gap` bounds the tube term by `(CC₂/R)(A(K)+∫q²)`. With `β := (3+s²)(1-CC₂/R)/(1+C₂/R) ∈ [5/2+s²,3+s²]` for `R` large:
`A(K)+∫HΨΨK² ≥ β∫Ψ²(K-q)²ρ^{-2} - s²∫Ψ²K²ρ^{-2} - (CC₂/R)∫q² = (β-s²)∫Ψ²K²ρ^{-2} - 2β∫Ψ²Kqρ^{-2} + β∫Ψ²q²ρ^{-2} - (CC₂/R)∫q²`, and `∫Ψ²(rad q)²ρ^{-2} ≥ (v - 2C/R)∫q²dt` by `radial_log`.

## Duality
`k_λ(t) := k(t - tl lam)`, `e^{2 tl lam} = 1/lam`. For `h ∈ C_c^∞`, `h = 0` for `t ≤ T`, put `χ = Ψ rad h ∈ D6`. `weak_rad` with `μ = lam` (and symmetry of `en6`, `ip6`) + the residual bound of `ψ` give
`|∫ψΨ rad(e^{-2t}(-h''-s²h+lam e^{2t}h))| ≤ lam^{10}N(χ) + C∫_tubeΨ|ψ| rad(e^{-2t}(|h|+2|h'|))`, and by `tube_cs` with `q(t) = e^t`, `H = e^{-2t}(|h|+2|h'|)`: the last term is `≤ C ε_T (∫e^{-2t}(h²+h'²)dt)^{1/2}`, `ε_T² = ∫_{ρ≥e^T}ψ²/ρ`.
Step 1. `G ∈ C_c^∞`, `G=0` for `t≤T`, `∫e^{2t}G k_λ = 0`. Put `F(τ) = e^{2t}G(t)`, `t = τ + tl lam`; `green` gives `h̃(τ)` and `h(t) := h̃(t - tl lam)` solves `-h''-s²h+lam e^{2t}h = e^{2t}G`, `h = 0` for `t≤T`, and
 `∫e^{-2t}(h²+h'²)dt ≤ C∫e^{-2t}F² = C∫e^{2t}G²`, `∫(e^{2t}h² + h'²)dt ≤ C lam^{-2}∫e^{2t}G²`. `h` has no compact support, but `ψ` and `G` have: replace `h` by `h·ω(t-X)` with a cutoff at `X` beyond both supports (the equation is unchanged on the support of `ψ`; norms change by constants).
 `form_rad_le` ⇒ `N(χ) ≤ C lam^{-1}(∫e^{2t}G²)^{1/2}`. Hence `|∫ψΨ rad G| ≤ C(ε_T + lam)(∫e^{2t}G²)^{1/2}`.
Step 2. General `G`: fix `b ∈ C_c^∞(ℝ)`, `b≥0`, with `m₀ := ∫e^{2τ}k²b dτ > 0`; `G_*(t) := k_λ(t) b(t - tl lam)`, supported in `t > T` for `lam` small. `∫e^{2t}G_*k_λ = m₀/lam`, `∫e^{2t}G_*² ≤ C/lam`. `α := lam m₀^{-1}∫e^{2t}Gk_λ`, `|α| ≤ C√lam (∫e^{2t}G²)^{1/2}`; apply Step 1 to `G - αG_*`.
 `c·v := lam m₀^{-1}∫ψΨ rad G_*`; `|c| ≤ C lam (∫e^{2t}G_*²)^{1/2} ≤ C√lam` (`rad_cs`).

## ModelFun
`h = prof k T lam`. On `[T+1, 3tl+1]` it equals `k_λ`, `-k_λ''-s²k_λ+lam e^{2t}k_λ = 0`. For `t ≥ 3 tl lam` : `|k_λ|+|k_λ'| ≤ 2C exp(-e^{2 tl lam}/2) = 2C exp(-1/(2 lam))`, smaller than any power of `lam`. Everywhere `|k|,|k'| ≤ C` (field `decay`).
`model_overlap`: `ip6 = ∫Ψ² rad(prof_λ prof_λ') = v∫e^{2t}prof_λ prof_λ' dt + O(∫e^t|k_λ|dt)`, `∫e^t|k_λ|dt = lam^{-1/2}∫e^τ|k|dτ`; the region `t ≤ T+1` contributes `O(e^{2T+2})`, the region `t ≥ 3tl` is tiny; substitute `t = τ + tl lam`, `tl lam' = tl lam + log(lam/lam')/2`.
`model_eq`: `weak_rad` with `μ=lam`; the only defect of the equation on `t≥T+1` is on the cutoff interval `[3tl+1,3tl+2]`, tiny; estimate it with `rad_cs`.
`model_quasi`: `h = prof_λ + prof_λ'`, `lam' = lam e^{-2π/s}`, `tl lam' = tl lam + π/s`; `weak_rad` with `μ = lam'`. For `t ≤ tl lam`: `|k_λ+k_λ'| + |k_λ'+...| ≤ C e^{2(t-tl lam)} = C lam e^{2t}` by `IsRadialSol.shift`, else bounded.
 `-h''-s²h+lam'e^{2t}h = (lam'-lam)e^{2t}prof_λ + (terms with derivatives of the cutoffs)`: on `[T,T+1]` they are `O(lam)`, at the far cutoffs tiny. Tube term: `tube_cs` with `q=1`: `(∫e^{-3t}(|h|+2|h'|)²dt)^{1/2} ≤ C lam^{3/4}` (split at `tl lam`).

## ThmC
Fix `T` with `e^{T+1} ≥ R₃` (`coercive`), `T ≥ log R₀`, and put `R = e^{T+1}`. All `o(1)` below are for `lam → 0` with `T` fixed. `ε_T(ψ)² := ∫_{ρ≥e^T}ψ²/ρ → 0` uniformly by `vanish` (split at a large radius `R'`: `≤ ∫_{ρ<R'}ψ² + 1/R'`).
`c` from `duality`(T). `D := model g k T lam`, `χ₂ := ψ - cD ∈ D6`, `φ₂ := χ₂/Ψ`. Weight `w(t) := ζ̃(t)·(e^{-2t}+lam)^{-1/2}`, `ζ̃(t) = smoothTransition(t-T-1)`. `K := rad w · φ₂ ∈ D6`, zero for `ρ ≤ e^{T+1}`.
(1) `en6_mul_mul`-type identity: `en6(χ₂,w²χ₂) = ∫Ψ²(|∇K|² - φ₂²|∇w|²) + HΨΨK²`.
(2) `|∇w|² = w'²ρ^{-2} ≤ w²ρ^{-2} + C·1_{T+1≤t≤T+2}` [for `t≥T+2`: `w' = w e^{-2t}/(e^{-2t}+lam) ≤ w`; `w ≤ ρ`, `w² ≤ 1/lam`, `w²(ρ^{-2}+lam) = ζ̃²`].
(3) `en6(χ₂,w²χ₂)+lam ip6(χ₂,w²χ₂) = [ψ-part] - c[D-part]`; `ψ`-part `≤ lam^{10}N(w²χ₂) ≤ C lam` (with `N(w²χ₂)² ≤ C lam^{-2}N(χ₂)²`, `N(χ₂) ≤ N(ψ)+|c|N(D) ≤ C` by `model_form`); `D`-part by `model_eq`:
 `|c|C∫_tubeΨ²ρ^{-2}w|K| ≤ |c|C(∫Ψ²K²ρ^{-2})^{1/2}(∫_tubeΨ²ρ^{-2}w²)^{1/2}`, `∫_tubeΨ²ρ^{-2}w² ≤ C∫e^{-2t}w²e^tdt ≤ C∫_0^∞dr/(1+lam r²) ≤ C lam^{-1/2}`, so it is `≤ C lam^{1/4}(∫Ψ²K²ρ^{-2})^{1/2}`; plus `|c| lam⁴‖w²χ₂‖ ≤ C lam`.
(4) `coercive`: `(5/2)∫Ψ²K²ρ^{-2} + v∫q² ≤ ∫(Ψ²|∇K|²+HΨΨK²) + 2(3+s²)|∫Ψ²K rad q ρ^{-2}|`.
(5) `Ψ²K rad q ρ^{-2} = Ψχ₂ rad G`, `G = e^{-2t}w q ∈ C_c^∞`, zero for `t ≤ T+1`. `∫Ψψ rad G = c v∫e^{2t}Gk_λ + O((ε_T+lam)(∫e^{2t}G²)^{1/2})` by `duality`; `c∫ΨD rad G = c∫Ψ²rad(prof·G) = c v∫e^{2t}prof G + O(|c|∫e^t|k_λ||G|dt)` by `radial_log`; the difference `prof-k_λ` on `t≥T+1` is tiny.
 `|c|∫e^t|k_λ||G| ≤ |c|(∫_{T}^∞k_λ²dt)^{1/2}(∫e^{2t}G²)^{1/2}`, `∫_T^∞k_λ² ≤ C(1+tl lam)`, `lam(1+tl lam)→0`. `∫e^{2t}G² = ∫e^{-2t}w²q² ≤ ∫q²`. So `|∫Ψ²K rad q ρ^{-2}| ≤ o(1)(∫q²)^{1/2} ≤ o(1) + small·∫q²`, absorbed by `v∫q²`.
Sum: `(3/2)∫Ψ²K²ρ^{-2} + lam∫Ψ²K² ≤ o(1) + C∫_{T+1≤t≤T+2}Ψ²φ₂² + ...`, and `∫_{ρ≤e^{T+2}}χ₂² ≤ 2∫_{ρ≤e^{T+2}}ψ² + 2c²∫_{ρ≤e^{T+2}}D² = o(1)` (`vanish`, `|c|² ≤ C lam`). For `t≥T+2`: `Ψ²K²(ρ^{-2}+lam) = χ₂²`. Hence `∫χ₂² = o(1)`.

## RadConst
Polar coordinates on `E6` (dimension 6): `∫ F(z)dz = ∫_0^∞ r^5 ∫_{S} F(rω)dσ(ω)dr` (`Measure.measurePreserving_homeomorphUnitSphereProd`, `Measure.toSphere`, `Measure.volumeIoiPow`).
Cap estimate: `σ{ω : |ω_x| < δ} ≤ C δ³` : `σ(A)·∫_1^2 r^5dr = vol{z : 1<|z|<2, z/|z| ∈ A} ≤ vol{|x|<2δ, |Y|<2} = C δ³`; the same for the three tubes by invariance (`ex6`, `flip6` preserve volume and norm); so for `r ≥ R₀`:
`σ{ω : rω ∈ tube a} ≤ C r^{-3}`.
`J(r) := ∫_S (r²Ψ(rω))² dσ`. `d/dr (r²Ψ(rω)) = r(2Ψ + DΨ)(rω)` (`DΨ(z) = fderiv Ψ z z`), so for `r ≥ R₀`: `|d/dr (r²Ψ(rω))²| ≤ 2 r³ C Ψ(rω)² 1_{rω∈tube}`; in the tubes `Ψ ≤ C/r` (by `htube` and invariance of `Ψ`),
hence `|J(r₂) - J(r₁)| ≤ C∫_{r₁}^{r₂} r³ r^{-2} r^{-3} dr ≤ C/r₁`. So `J(r) → v` and `|J(r) - v| ≤ C/r` for `r ≥ R₀`.
(Alternatively avoid differentiating under the integral: for fixed `ω` integrate the pointwise derivative bound in `r`, then use Tonelli for the tube indicator.)
`v > 0`: for `ω` with `|ω_{x_i}| ≥ 1/4` for `i=1,2,3` (all three pair separations), `rω` is outside the tubes for every `r ≥ R₀ ≥ 4a`, so `r²Ψ(rω)` is constant in `r ≥ R₀`; therefore `J(r) ≥ ∫_{such ω}(R₀²Ψ(R₀ω))²dσ > 0`, a constant independent of `r`;
the set of these `ω` contains a neighbourhood of `(e,0)` in the sphere (pair separations `e, e/2, -e/2`), hence has positive measure.
`radial`: `∫G(|z|)Ψ²dz = ∫_{R₀}^∞ G(r) r J(r) dr`. `radial_tube`: `∫_tube GΨ² ≤ ∫ G(r) r^5 (C/r)² C r^{-3} dr = C∫G`.

## Final
Setup. `k` from `exists_isRadialSol hs`; `M ≥ 0` with `-M ≤ 3 V x` (V continuous, compact support). `b = bF`, `σ = sF`; `lev n := lev6 V n = absLevel b σ n < 0` (`lev6_neg`), nondecreasing (`absLevel_mono`), `→ 0` (`lev6_tendsto`). `L_n := -lev n > 0`, nonincreasing, `→ 0`.
`T, C₅` from `eig_close`; `D_λ := model g k T λ`; `J(u) := ∫k(τ)k(τ-u)e^{2τ}dτ`, `J(0) > 0`; `B > 0` from `IsRadialSol.wronskian`: `(1-e^{-2u})J(u) = B sin(su)`, so for `u>0` `e^{-u}J(u) = B sin(su)/(2 sinh u)`.
By `exists_approx_eigen` (index `N = n` or `n+1`, `δ` tiny depending on `n`): families `ψ_i, e_i`, `i ≤ N`; `λ_i := -e_i ∈ [L_i-δ, L_i]`; if `√δ ≤ λ_i^{10}` then `ApproxEig V M λ_i ψ_i`. (δ is free: e.g. `δ ≤ (L_{n+1}/2)^{20}/(n+2)²`, `δ ≤ L_{n+1}/(n+2)`, all needed smallness relative to `L_{n+1}`.)
A. Lemma: for every `0<θ<π/s` there is `Λ>0` such that for ApproxEig `(λ,ψ)`, `(λ',ψ')` with `λ' ≤ λ < Λ` and `ip6 ψ ψ' = 0` one has `log(λ/λ')/2 ≥ π/s - θ`.
 Proof: `ψ = cD+r`, `ψ' = c'D'+r'`, `‖r‖²,‖r'‖² ≤ η ≤ 1/16`. `|cc'⟨D,D'⟩| = |⟨ψ-r,ψ'-r'⟩| ≤ 3√η`; `‖cD‖, ‖c'D'‖ ≥ 1-√η ≥ 1/2`; by `model_overlap` (with `λ=λ'`) `λ‖D‖²`, `λ'‖D'‖² ≤ 2vJ(0)`, so `c² ≥ λ/(8vJ(0))`, `c'² ≥ λ'/(8vJ(0))`;
 hence `λ|⟨D,D'⟩| ≤ 24√η vJ(0) e^{u}`, `u = log(λ/λ')/2 ≥ 0`. By `model_overlap` `vJ(u) ≤ λ⟨D,D'⟩ + η'`, so `e^{-u}J(u) ≤ 24√ηJ(0) + η'/v`. But `e^{-u}J(u) ≥ c_θ > 0` for `0 ≤ u ≤ π/s-θ` (`u=0`: `J(0)`; `u>0`: `sin(su)/sinh u` is bounded below on `(0,π/s-θ]`). Contradiction if `η, η'` are small.
 Apply to `ψ_n, ψ_{n+1}` (in the order of their `λ`; the wrong order is impossible for small `δ` since then the ratio would be ≥ e^{2(π/s-θ)}): `limsup L_{n+1}/L_n ≤ e^{-2π/s}`.
B. `N = n`. `c` from `eig_close` for `ψ_n` (accuracy `η`), `λ := λ_n`, `λ' := λe^{-2π/s}`, `φ := -ψ_n + c(D_λ + D_λ') ∈ D6`, `r := ψ_n - cD_λ`, so `φ = cD_λ' - r`. For `χ ∈ D6`:
 `en6 φ χ + λ' ip6 φ χ = -[en6 ψ_n χ + λ ip6 ψ_n χ] + (λ-λ') ip6 r χ + c·{expression of model_quasi}`, so it is bounded by `ε‖χ‖ + ε'N(χ)` with `ε = λ√η + C₅C₄λ^{1/2}λ^{3/4}`, `ε' = λ^{10}`.
 `‖φ‖² `: `c²‖D_λ‖² ∈ [(1-√η)²,(1+√η)²]`, `‖D_λ'‖²/‖D_λ‖² → e^{2π/s} ≥ 1`, so `1/4 ≤ ‖φ‖² ≤ 8e^{2π/s}` for small `η, λ`. `N(φ) ≤ N(ψ_n)+|c|(N(D_λ)+N(D_λ')) ≤ C` by `model_form` (N is the seminorm of the nonnegative form b+(M+1)σ).
 `absLevel_le_of_quasimode` with `lam := L_n - δ` (`e_i ≤ lev i + δ ≤ -(L_n-δ)`), `lam' := λ'`, `lam - lam' ≥ g₀L_n`: `K := ε+ε'√(M+1)+√((n+1)δN(φ)²) ≤ C(√η+L_n^{1/4})L_n`, so
 `-L_{n+1} ≤ -λ' + C(√η + L_n^{1/4})L_n`, i.e. `liminf L_{n+1}/L_n ≥ e^{-2π/s}`.
