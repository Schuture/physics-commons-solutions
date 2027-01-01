import Means
import Pressure
import QS.Statements.Rigidity

/-! The orbit hypothesis is the necessary ordinary-bounce part of exact
omnigenity. Keep the geometric input explicit here. Closed.lean supplies it. -/
open QS Set
namespace Verification
variable {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}

/-- Finite Euclidean rotations of the whole configuration, including pressure. -/
def Conclusion (U Γ : Set E3) (B : E3 → E3) (p s : E3 → ℝ) : Prop :=
  ∃ o e : E3, ∃ r : ℝ, IsAxisCircle Γ o e r ∧
    IsRotationSymmetry U Γ B s (s '' (U \ Γ)) o e ∧
    ∀ v : ℝ, ∀ x ∈ U, p (rotatePoint o e v x) = p x

theorem apply_rigidity (geometry : QS.Rigidity)
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    (av : Drift.DenseMeans (U \ Γ) B s) : Conclusion U Γ B p s := by
  have input : IsQuasisymmetricFilling U Γ B p s := Drift.filling h law av
  obtain ⟨o, e, r, circle, rot, _⟩ := geometry U Γ B p s input
  exact ⟨o, e, r, circle, rot, pressure h.equilibrium.isOpen
    h.equilibrium.pressure_smooth.continuousOn law circle rot⟩

theorem dense_of_all {V : Set E3}
    (many : s '' V ⊆ closure {t ∈ s '' V | Drift.NoReturn (leaf V s t) B})
    (all : ∀ t ∈ s '' V, Drift.ZeroMeans (leaf V s t) B s) :
    Drift.DenseMeans V B s :=
  many.trans (closure_mono fun t ht => ⟨ht.1, ht.2, all t ht.1⟩)

#print Drift.Follows
#print Drift.NoReturn
#print Drift.PressureOn
#print Drift.unitB
#print Drift.perpCurl
#print Drift.radial
#print Drift.mean
#print Drift.ZeroMeans
#print Drift.DenseMeans
#print Verification.Conclusion
#check Drift.filling
#check Verification.apply_rigidity
#print axioms Angles.one_phase
#print axioms Angles.family
#print axioms QS.MagneticTimeAnalytic.proof
#print axioms Drift.radial_formula
#print axioms Drift.well_defined
#print axioms Drift.filling
#print axioms Verification.pressure
#print axioms Verification.dense_of_all
#print axioms Verification.apply_rigidity
end Verification
