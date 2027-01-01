import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Order.Compact
import Mathlib.Logic.Function.Iterate
import Mathlib.Tactic.Linarith

/-!
A formal check of the coefficient propagation in §5 of NOTES.md.
Z is one component of the section. Fix one rational exponent q.
The function v i is the coefficient A_q after i successive maxima.
The relation Step expresses equation (9) with either sign. The return
T after k hits takes Z into itself.
-/

open Function Set

namespace Cycle

variable {Z : Type*}

/-- One step has a constant difference or a constant sum. -/
def Step (a b : Z → ℝ) : Prop :=
  ∃ c : ℝ, (∀ x, a x - b x = c) ∨ (∀ x, a x + b x = c)

lemma Step.trans {a b d : Z → ℝ} (u : Step a b) (v : Step b d) : Step a d := by
  obtain ⟨s, hs | hs⟩ := u <;> obtain ⟨r, hr | hr⟩ := v
  · exact ⟨s + r, Or.inl fun x => by linarith [hs x, hr x]⟩
  · exact ⟨s + r, Or.inr fun x => by linarith [hs x, hr x]⟩
  · exact ⟨s - r, Or.inr fun x => by linarith [hs x, hr x]⟩
  · exact ⟨s - r, Or.inl fun x => by linarith [hs x, hr x]⟩

theorem after_k (v : ℕ → Z → ℝ) (k : ℕ)
    (h : ∀ i < k, Step (v i) (v (i + 1))) : Step (v 0) (v k) := by
  induction k with
  | zero => exact ⟨0, Or.inl (fun x => sub_self _)⟩
  | succ n ih =>
    exact (ih (fun i hi => h i (Nat.lt_succ_of_lt hi))).trans (h n n.lt_succ_self)

variable [TopologicalSpace Z] [CompactSpace Z]

/-- The coefficient is fixed after two circuits. -/
theorem twice (a : Z → ℝ) (T : Z → Z) (ha : Continuous a)
    (step : Step a (a ∘ T)) (x : Z) : a (T (T x)) = a x := by
  obtain ⟨s, h | h⟩ := step
  · have hne : (Set.univ : Set Z).Nonempty := ⟨x, mem_univ _⟩
    obtain ⟨lo, _, hlo⟩ := isCompact_univ.exists_isMinOn hne ha.continuousOn
    obtain ⟨hi, _, hhi⟩ := isCompact_univ.exists_isMaxOn hne ha.continuousOn
    have low : a lo ≤ a (T lo) := hlo (mem_univ _)
    have high : a (T hi) ≤ a hi := hhi (mem_univ _)
    simp only [Function.comp_apply] at h
    linarith [h lo, h hi, h x, h (T x)]
  · simp only [Function.comp_apply] at h
    linarith [h x, h (T x)]

/-- No density assumption on the maximum section is needed. -/
theorem twoTurns (k : ℕ) (v : ℕ → Z → ℝ) (T : Z → Z)
    (steps : ∀ i < k, Step (v i) (v (i + 1)))
    (cycle : ∀ x, v k x = v 0 (T x))
    (cont : Continuous (v 0)) :
    ∀ x, v 0 (T (T x)) = v 0 x := by
  have shift := after_k v k steps
  rw [show v k = v 0 ∘ T from funext cycle] at shift
  exact twice _ T cont shift

#print axioms Cycle.twoTurns
#check Cycle.twoTurns

end Cycle
