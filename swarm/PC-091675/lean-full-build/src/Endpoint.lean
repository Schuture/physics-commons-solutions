import Means
import Reduction

/-!
End of the local proof. The geometric theorem used as a citation in
NOTES.md appears as a hypothesis here. In the second proof only the
two expensive axis results of that external proof are hypotheses.
-/
open QS Set
noncomputable section
namespace Drift

variable {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}

def Rotation (U Γ : Set E3) (B : E3 → E3) (s : E3 → ℝ) :=
  ∃ o e : E3, ∃ r : ℝ,
    IsAxisCircle Γ o e r ∧ IsRotationSymmetry U Γ B s (s '' (U \ Γ)) o e

theorem axisymmetry (rigidity : QS.Rigidity)
    (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s)
    (av : DenseMeans (U \ Γ) B s) : Rotation U Γ B s := by
  obtain ⟨o,e,r,circle,rot,_⟩ := rigidity U Γ B p s (filling h law av)
  exact ⟨o,e,r,circle,rot⟩

theorem by_rank_cases (rankOne : QS.RankOneCircle) (definite : QS.DefiniteCircle)
    (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s)
    (av : DenseMeans (U \ Γ) B s) : Rotation U Γ B s :=
  axisymmetry (Replay.rigidityReduction rankOne definite) h law av

/-- Contrapositive in terms of a specific simple bounce. -/
theorem witness (rigidity : QS.Rigidity) (h : IsNestedEquilibrium U Γ B p s)
    (law : PressureOn (U \ Γ) p s)
    (many : s '' (U \ Γ) ⊆ closure {t ∈ s '' (U \ Γ) | NoReturn (leaf (U \ Γ) s t) B})
    (none : ¬ Rotation U Γ B s) :
    ∃ t ∈ s '' (U \ Γ), NoReturn (leaf (U \ Γ) s t) B ∧
    ∃ x : ℝ → E3, (∀ u, x u ∈ leaf (U \ Γ) s t) ∧ Follows B x ∧
    ∃ h₀ > 0, ∃ l r : ℝ, l < r ∧ ‖B (x l)‖ = h₀ ∧ ‖B (x r)‖ = h₀ ∧
      deriv (fun u => ‖B (x u)‖) l ≠ 0 ∧ deriv (fun u => ‖B (x u)‖) r ≠ 0 ∧
      (∀ u ∈ Ioo l r, ‖B (x u)‖ < h₀) ∧ mean B s x h₀ l r ≠ 0 := by
  by_contra missing
  apply none
  apply axisymmetry rigidity h law
  exact many.trans (closure_mono fun t ht =>
    ⟨ht.1,ht.2,fun x mem vel k pos l r lr low high dl dr inside => by
      by_contra ne
      exact missing ⟨t,ht.1,ht.2,x,mem,vel,k,pos,l,r,lr,low,high,dl,dr,inside,ne⟩⟩)

#print Drift.Rotation
#print axioms Drift.filling
#print axioms Drift.axisymmetry
#print axioms Drift.by_rank_cases
#print axioms Drift.witness
#check Drift.filling
#check Drift.axisymmetry
#check Drift.by_rank_cases
#check Drift.witness
end Drift
end
