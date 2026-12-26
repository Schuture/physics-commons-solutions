import FlowRank
open Finset LinearMap Module Matrix
open scoped BigOperators Matrix
namespace Pressure.Flow
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {V E : Type*} [Fintype V] [Fintype E] [DecidableEq V] [DecidableEq E]

/- Sum vertex boundary estimates over all components after deleting A.
   Missing half-edges are allowed via a nonnegative deficit at each vertex. -/
namespace Graph
variable (X : Graph V E)

def cutPart (S : Finset V) (e : E) : ℕ :=
  if (X.src e ∈ S ↔ X.dst e ∈ S) then 0 else 1

def cut (S : Finset V) : ℕ := ∑ e, X.cutPart S e

structure Bounds (δ : ℕ) : Prop where
  size : 2 ≤ Fintype.card V
  deficit : δ ≤ 2
  degree : Fintype.card E + δ = 2 * Fintype.card V
  cuts : ∃ d : V → ℕ, (∑ v, d v) = 2 * δ ∧
    ∀ S : Finset V, S.Nonempty → Sᶜ.Nonempty → 4 ≤ X.cut S + ∑ v ∈ S, d v

def fiber {K : Type*} [DecidableEq K] (x : V → K) (k : K) : Finset V :=
  univ.filter (fun v => x v = k)

lemma sum_cuts {K : Type*} [Fintype K] [DecidableEq K] (x : V → K) (A : Finset E)
    (hp : ∀ e ∉ A, x (X.src e) = x (X.dst e)) :
    (∑ k, X.cut (fiber x k)) ≤ 2*A.card := by
  unfold cut
  rw [sum_comm]
  have hx (e : E) :
      (∑ k, X.cutPart (fiber x k) e) ≤ if e ∈ A then 2 else 0 := by
    by_cases he : e ∈ A
    · rw [if_pos he]
      have hbound (k : K) : X.cutPart (fiber x k) e ≤
          (if x (X.src e) = k then 1 else 0) + (if x (X.dst e) = k then 1 else 0) := by
        simp only [cutPart, fiber, mem_filter, mem_univ, true_and]
        split_ifs <;> simp_all
      apply (sum_le_sum (fun k _ => hbound k)).trans
      rw [sum_add_distrib]
      simp
    · rw [if_neg he]
      simp [cutPart, fiber, hp e he]
  apply (sum_le_sum (fun e _ => hx e)).trans
  simp [← sum_filter, mul_comm]

lemma sum_deficits {K : Type*} [Fintype K] [DecidableEq K]
    (x : V → K) (d : V → ℕ) :
    (∑ k, ∑ v ∈ fiber x k, d v) = ∑ v, d v :=
  sum_fiberwise_of_maps_to (s := univ) (t := univ) (g := x) (fun v _ => mem_univ _) d

lemma color_bound {K : Type*} [Fintype K] {δ : ℕ} (h : X.Bounds δ)
    (x : V → K) (hs : Function.Surjective x) (hK : 1 < Fintype.card K) (A : Finset E)
    (hp : ∀ e ∉ A, x (X.src e) = x (X.dst e)) :
    2*Fintype.card K ≤ A.card + δ := by
  classical
  obtain ⟨d,hd,hcut⟩ := h.cuts
  have h1 (k : K) : 4 ≤ X.cut (fiber x k) + ∑ v ∈ fiber x k, d v := by
    apply hcut
    · obtain ⟨v,hv⟩ := hs k
      exact ⟨v,by simp [fiber,hv]⟩
    · haveI : Nontrivial K := Fintype.one_lt_card_iff_nontrivial.mp hK
      obtain ⟨l,hl⟩ := exists_ne k
      obtain ⟨v,hv⟩ := hs l
      exact ⟨v,by simp [fiber,hv,hl]⟩
  have h2 := sum_le_sum (s := univ) (fun k _ => h1 k)
  rw [sum_add_distrib, sum_deficits, hd, sum_const, card_univ, smul_eq_mul] at h2
  have h3 := X.sum_cuts x A hp
  omega

theorem connected {δ : ℕ} (h : X.Bounds δ) : X.cnt = 1 := by
  have hp : 0 < X.cnt := by
    obtain ⟨v⟩ := Fintype.card_pos_iff.mp (show 0 < Fintype.card V from
        lt_of_lt_of_le (by decide) h.size)
    exact Fintype.card_pos_iff.mpr ⟨X.label v⟩
  by_contra hh
  have hg := X.color_bound h X.label X.label_surjective (show 1 < X.cnt by omega)
    ∅ (fun e _ => X.edge_same e)
  rw [card_empty] at hg
  have ht := h.deficit
  unfold cnt at *
  omega

theorem deletion_bound {δ : ℕ} (h : X.Bounds δ) (A : Finset E) :
    (X.subgraph Aᶜ).cnt = 1 ∨ 2*(X.subgraph Aᶜ).cnt ≤ A.card + δ := by
  by_cases h1 : 1 < (X.subgraph Aᶜ).cnt
  · right
    exact X.color_bound h _ (X.subgraph Aᶜ).label_surjective h1 A (fun e he =>
      (X.subgraph Aᶜ).edge_same ⟨e, mem_compl.mpr he⟩)
  have hp : 0 < (X.subgraph Aᶜ).cnt := by
    obtain ⟨v⟩ := Fintype.card_pos_iff.mp (show 0 < Fintype.card V from
        lt_of_lt_of_le (by decide) h.size)
    exact Fintype.card_pos_iff.mpr ⟨(X.subgraph Aᶜ).label v⟩
  exact Or.inl (by omega)

#print axioms Pressure.Flow.Graph.deletion_bound
end Graph
end
end Pressure.Flow

