import WickDiagonal

/- Local signed log-series identity for labelled reduced circles in D1.
   O are ordinary tokens, M are collapsed marks, s are marks expanded
   into adjacent contracted pairs. The root can even be inside a pair. -/
open Finset
open scoped BigOperators
noncomputable section
namespace Pressure.Wick
set_option maxHeartbeats 1200000
variable (O M : Type*) [Fintype O] [Fintype M] [DecidableEq M]

abbrev Roots (s : Finset M) := (O ⊕ M) ⊕ ↥s

def number (s : Finset M) := Fintype.card O + Fintype.card M + s.card

theorem root_count (s : Finset M) :
    Fintype.card (Roots O M s) = number O M s := by
  simp [number,Roots]

def logWeight (n : ℕ) : ℂ := (-1 : ℂ)^(n+1)/(n : ℂ)

lemma single_sign (n k : ℕ) (hn : 0<n) :
    ((n+k : ℕ) : ℂ) * logWeight (n+k) * (-1)^k = (-1)^(n+1) := by
  have h : ((n+k : ℕ) : ℂ) ≠ 0 := by exact_mod_cast (show n+k ≠ 0 by omega)
  have hp : (-1 : ℂ) ^ (k+k) = 1 := by
    rw [← two_mul,pow_mul]
    norm_num
  unfold logWeight
  rw [mul_div_cancel₀ _ h,← pow_add,show n+k+1+k=n+1+(k+k) by omega,pow_add,hp,mul_one]

def loop (c h : M → ℂ) : ℂ :=
  ∑ s : Finset M, ∑ _ : Roots O M s,
       logWeight (number O M s) *
       (∏ i ∈ s, -h i) * ∏ i ∈ sᶜ, c i

theorem collapse (c h : M → ℂ) (hn : 0 < Fintype.card O + Fintype.card M) :
    loop O M c h =
      (-1 : ℂ)^(Fintype.card O + Fintype.card M + 1) * ∏ i, (h i + c i) := by
  rw [loop,Fintype.prod_add,Finset.mul_sum]
  apply sum_congr rfl
  intro s _
  rw [sum_const,card_univ,root_count,nsmul_eq_mul,Finset.prod_neg]
  have hp := single_sign _ s.card hn
  unfold number
  calc
    _ = (((Fintype.card O + Fintype.card M + s.card : ℕ) : ℂ) *
          logWeight (Fintype.card O + Fintype.card M + s.card) * (-1)^s.card) *
           ((∏ i ∈ s, h i) * ∏ i ∈ sᶜ, c i) := by ring
    _ = _ := by rw [hp]

/- The same charged transfer can be used on different circles.
   At fixed remaining labels the mark slots are independent. -/
theorem product_collapse {P N : Type*} [Fintype P] [Fintype N] [DecidableEq N]
    (c h : M → ℂ) (a b : N → ℂ)
    (h₁ : 0 < Fintype.card O + Fintype.card M)
    (h₂ : 0 < Fintype.card P + Fintype.card N) :
    loop O M c h * loop P N a b =
    (-1 : ℂ)^(Fintype.card O + Fintype.card M + Fintype.card P + Fintype.card N) *
        (∏ i, (h i + c i)) * ∏ j, (b j + a j) := by
  rw [collapse _ _ _ _ h₁,collapse _ _ _ _ h₂]
  simp only [pow_add,pow_one]
  ring

#print axioms Pressure.Wick.collapse
#print axioms Pressure.Wick.product_collapse
end Pressure.Wick
end
