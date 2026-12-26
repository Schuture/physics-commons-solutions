import FlowCut
open Finset LinearMap Module Matrix
open scoped BigOperators Matrix
namespace Pressure.Flow
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {V E : Type*} [Fintype V] [Fintype E] [DecidableEq V] [DecidableEq E]

/- Scale exponents from (D5), (D6), before base or mark adjustments. -/
namespace Graph
variable (X : Graph V E) {δ : ℕ}

def low (A : Finset E) : ℤ := 2 * (X.rankAt A : ℤ) - A.card

/-- Twice the upper exponent, with A the low set and Aᶜ the high set. -/
def up (A : Finset E) : ℤ :=
  3 * ((finrank ℝ X.cycle : ℤ) - X.rankAt A) - 2 * (Aᶜ.card : ℤ)

/-- Rank of the high edge variables still free after observing A. -/
theorem high_rank (A : Finset E) :
    X.up A = (Aᶜ.card : ℤ) - 3 * ((Fintype.card V : ℤ) - (X.subgraph Aᶜ).cnt) := by
  have h1 := X.edge_rank A
  have h2 := X.cycle_dimension
  have h3 := Finset.card_compl A
  have h4 := card_le_univ A
  unfold up
  omega

theorem lower_bound (h : X.Bounds δ) (A : Finset E) :
    min (A.card : ℤ) (2-δ) ≤ X.low A := by
  have h1 := X.edge_rank A
  have h2 := X.connected h
  unfold low
  rcases X.deletion_bound h A with he|he <;> omega

theorem proper_upper (h : X.Bounds δ) (A : Finset E) (hA : A.Nonempty) :
    X.up A ≤ 2-δ-(Fintype.card V : ℤ) ∨
    2 * X.up A ≤ -(Aᶜ.card : ℤ) := by
  have h1 := h.degree
  have h2 := Finset.card_pos.mpr hA
  have h3 := Finset.card_compl A
  have h4 := card_le_univ A
  rw [X.high_rank]
  rcases X.deletion_bound h A with he|he <;> omega

theorem all_high (h : X.Bounds δ) :
    X.up ∅ = 3-δ-(Fintype.card V : ℤ) := by
  have h1 := h.degree
  have h2 := X.connected h
  have h3 := X.edge_rank ∅
  have h4 : 0 < (X.subgraph ∅ᶜ).cnt := by
    obtain ⟨v⟩ := Fintype.card_pos_iff.mp (show 0 < Fintype.card V from
        lt_of_lt_of_le (by decide) h.size)
    exact Fintype.card_pos_iff.mpr ⟨(X.subgraph ∅ᶜ).label v⟩
  rw [X.high_rank]
  rw [card_empty] at h3
  rw [compl_empty, card_univ]
  rw [compl_empty] at h3 h4
  omega

theorem open_word (h : X.Bounds 1) (A : Finset E) :
    (A.Nonempty → 1 ≤ X.low A) ∧ X.up A ≤ 0 := by
  constructor
  · intro ha
    have ha' := Finset.card_pos.mpr ha
    have hl := X.lower_bound h A
    omega
  · have hs := h.size
    rcases A.eq_empty_or_nonempty with rfl|ha
    · have hg := X.all_high h
      omega
    · rcases X.proper_upper h A ha with he|he <;> omega

theorem closed_word (h : X.Bounds 0) (A : Finset E) :
    min (A.card : ℤ) 2 ≤ X.low A ∧
    (A.Nonempty → X.up A ≤ 0) ∧
    (A.Nonempty → Aᶜ.Nonempty → 3 ≤ Fintype.card V → X.up A < 0) ∧
    X.up ∅ = 3-(Fintype.card V : ℤ) := by
  have hs := h.size
  refine ⟨by simpa using X.lower_bound h A,?_,?_,by simpa using X.all_high h⟩
  · intro ha
    rcases X.proper_upper h A ha with he|he <;> omega
  · intro ha hh hv
    have hh' := Finset.card_pos.mpr hh
    rcases X.proper_upper h A ha with he|he <;> omega

theorem split_word (h : X.Bounds 2) (hv : 3 ≤ Fintype.card V) (A : Finset E) :
    0 ≤ X.low A ∧ X.up A ≤ 0 ∧ X.up ∅ + 2 ≤ 0 := by
  have hg := X.all_high h
  have hl := X.lower_bound h A
  refine ⟨by omega,?_,by omega⟩
  rcases A.eq_empty_or_nonempty with rfl|ha
  · omega
  · rcases X.proper_upper h A ha with he|he <;> omega

theorem two_circles (h : X.Bounds 0) (hv : 4 ≤ Fintype.card V) (A : Finset E) :
    min (A.card : ℤ) 2 ≤ X.low A ∧
    (A.Nonempty → 4 ≤ Aᶜ.card → X.up A + 2 ≤ 0) ∧
    X.up ∅ + 4 ≤ 3 := by
  obtain ⟨hl, _, _, hg⟩ := X.closed_word h A
  refine ⟨hl,?_,by omega⟩
  intro ha hh
  rcases X.proper_upper h A ha with he|he <;> omega

#print axioms Pressure.Flow.Graph.open_word
#print axioms Pressure.Flow.Graph.closed_word
#print axioms Pressure.Flow.Graph.split_word
#print axioms Pressure.Flow.Graph.two_circles
end Graph
end
end Pressure.Flow

