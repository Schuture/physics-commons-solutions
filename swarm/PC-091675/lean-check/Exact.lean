import TimeFresh
import AllOrbits

/-! Complete time trajectories and dense irrational winding in Boozer turns. -/
open QS QS.JointBoozer Directions Drift Set
namespace Verification

def DenseIrrational (V : Set E3) (B : E3 → E3) (s : E3 → ℝ) : Prop :=
  s '' V ⊆ closure {t ∈ s '' V |
    ∃ A, IsJointChart (leaf V s t) B s A ∧ IrrationalWinding (wind B s A e₁)}

variable {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}

theorem dense_winding (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s) :
    DenseIrrational (U \ Γ) B s ↔
      s '' (U \ Γ) ⊆ closure {t ∈ s '' (U \ Γ) | NoReturn (leaf (U \ Γ) s t) B} := by
  have band := regular h law
  have frame := frameHyp_of_band band
  constructor
  · intro many
    apply many.trans
    apply closure_mono
    rintro t ⟨ht, X, chart, irr⟩
    exact ⟨ht, (noReturn_iff frame chart).mpr irr⟩
  · intro many
    apply many.trans
    apply closure_mono
    rintro t ⟨ht, nr⟩
    obtain ⟨X, chart⟩ := charts band t ht
    exact ⟨ht, X, chart, (noReturn_iff frame chart).mp nr⟩

theorem test_reduction (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    DenseMeans (U \ Γ) B s :=
  dense_orbits h law mass moment charge ((dense_winding h law).mp many) omni

theorem exact_input (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    IsQuasisymmetricFilling U Γ B p s :=
  filling h law (test_reduction h law mass moment charge many omni)

theorem cite (geometry : QS.Rigidity)
    (h : IsNestedEquilibrium U Γ B p s) (law : PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  apply_rigidity geometry h law (test_reduction h law mass moment charge many omni)

#print DenseIrrational
#print exact_input
#print cite
#print axioms dense_winding
#print axioms test_reduction
#print axioms exact_input
#print axioms cite
end Verification
