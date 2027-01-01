import Joined
import PressurePart
import QS.Proofs.IndependentClockExclusion

/-! Reuse the second Boolean in the pressure case. -/
open QS
namespace Verification.Combined

theorem independent (h : Diagnostic.transverseTests = true) : IndependentClockExclusion := by
  letI : IndependentClock.Shell.CutTest.ShellTest := ⟨(Diagnostic.transverse h).2⟩
  exact IndependentClockExclusion.with_test

theorem geometry (finite : Diagnostic.transverseTests = true)
    (conics : ParticularConics) (pair : EarlyPairConic) (cubic : CubicFirstConic) : QS.Rigidity :=
  Joined.geometry finite (PressurePart.pressure conics pair cubic (independent finite))

theorem application (finite : Diagnostic.transverseTests = true)
    (conics : ParticularConics) (pair : EarlyPairConic) (cubic : CubicFirstConic)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry finite conics pair cubic) h law mass moment charge many omni

#print independent
#print geometry
#print application
#print axioms independent
#print axioms geometry
#print axioms application
end Verification.Combined
