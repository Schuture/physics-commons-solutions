import FlowPower

/- Lower thresholds for the polarized proof W5. The exponent changes at A².
   Thin bands use low in FlowPower, broad bands use twiceBroad below. -/
open Finset LinearMap Module Matrix
open scoped BigOperators Matrix
namespace Pressure.Flow.Graph
noncomputable section
set_option maxHeartbeats 1200000
variable {V E : Type*} [Fintype V] [Fintype E] [DecidableEq V] [DecidableEq E]

variable (X : Graph V E)

/-- Twice L in (W18), with b selected bases. -/
def twiceBroad (T : Finset E) (b : ℕ) : ℤ :=
  3 * (X.rankAt T : ℤ) - 2 * T.card + 2 * b

lemma broad_bound {δ : ℕ} (h : X.Bounds δ) (T : Finset E) (b : ℕ) :
    T.card + 2 * (b : ℤ) ≤ X.twiceBroad T b ∨
    3 + 2 * (b : ℤ) - δ - (X.subgraph Tᶜ).cnt ≤ X.twiceBroad T b := by
  have h₁ := X.edge_rank T
  have h₂ := X.connected h
  unfold twiceBroad
  rcases X.deletion_bound h T with hc | hc <;> omega

theorem broad_open (h : X.Bounds 1) (T : Finset E) :
    2 - (Fintype.card V : ℤ) ≤ X.twiceBroad T 0 := by
  have hv := h.size
  have h₁ := (X.subgraph Tᶜ).grad_rank
  rcases X.broad_bound h T 0 with h|h <;> omega

theorem broad_closed (h : X.Bounds 0) (T : Finset E) (ht : T.Nonempty) :
    min 3 (5 - (Fintype.card V : ℤ)) ≤ X.twiceBroad T 1 ∧
    (Fintype.card V = 3 → 2 ≤ X.twiceBroad T 1 ∧ 1 ≤ X.low T) ∧
    min 0 (3 - (Fintype.card V : ℤ)) ≤ X.twiceBroad T 1 - 2 ∧
    min 0 (4 - (Fintype.card V : ℤ)) ≤ X.twiceBroad T 1 - 1 := by
  have h₁ := (X.subgraph Tᶜ).grad_rank
  have h₂ := card_pos.mpr ht
  have h₃ := X.lower_bound h T
  rcases X.broad_bound h T 1 with hh|hh <;> omega

theorem broad_prescribed (h : X.Bounds 2) (T : Finset E) :
    3 - (Fintype.card V : ℤ) ≤ X.twiceBroad T 1 := by
  have h₁ := (X.subgraph Tᶜ).grad_rank
  have hv := h.size
  rcases X.broad_bound h T 1 with hh|hh <;> omega

/-- The complement of the low set contains four different vertices
    in one component, as when a whole second circle is present. -/
def fourTogether (T : Finset E) : Prop :=
  ∃ S : Finset V, 4 ≤ S.card ∧ ∃ k : (X.subgraph Tᶜ).Component,
    ∀ v ∈ S, (X.subgraph Tᶜ).label v = k

lemma four_count (T : Finset E) (h : X.fourTogether T) :
    (X.subgraph Tᶜ).cnt + 3 ≤ Fintype.card V := by
  classical
  obtain ⟨S,hS,k,hk⟩ := h
  let Y := X.subgraph Tᶜ
  have hs : 4 ≤ (fiber Y.label k).card := hS.trans (card_le_card (by
    intro v hv
    exact mem_filter.mpr ⟨mem_univ _,hk v hv⟩))
  have hpos (i : Y.Component) : 1 ≤ (fiber Y.label i).card := by
    obtain ⟨v,hv⟩ := Y.label_surjective i
    exact card_pos.mpr ⟨v,mem_filter.mpr ⟨mem_univ _,hv⟩⟩
  have le (i : Y.Component) :
      1 + (if i = k then 3 else 0) ≤ (fiber Y.label i).card := by
    by_cases hi : i = k
    · subst i
      simpa using hs
    · simpa [hi] using hpos i
  have hh := sum_le_sum (s := univ) (fun i _ => le i)
  have hs' := sum_deficits Y.label (fun _ => 1)
  simp only [sum_const, smul_eq_mul, mul_one, card_univ] at hs'
  rw [hs'] at hh
  simpa [cnt, sum_add_distrib, Y] using hh

theorem broad_pair (h : X.Bounds 0) (T : Finset E) (ht : T.Nonempty)
    (b : ℕ) (hb : b = 2 ∨ b = 1 ∧ X.fourTogether T) :
    0 ≤ X.low T - (if 2 ≤ T.card then 2 else 0) ∧
    min 1 (5 - (Fintype.card V : ℤ)) ≤
      X.twiceBroad T b - (if 2 ≤ T.card then 2 else 0) := by
  have h₁ := (X.subgraph Tᶜ).grad_rank
  have h₂ := card_pos.mpr ht
  have h₃ := X.lower_bound h T
  have h₄ := X.broad_bound h T b
  rcases hb with rfl | ⟨rfl,hh⟩
  · omega
  · have h₅ := X.four_count T hh
    omega

#print axioms Pressure.Flow.Graph.broad_open
#print axioms Pressure.Flow.Graph.broad_closed
#print axioms Pressure.Flow.Graph.broad_prescribed
#print axioms Pressure.Flow.Graph.broad_pair

end
end Pressure.Flow.Graph
