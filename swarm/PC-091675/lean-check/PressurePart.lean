import Moving
import QS.Proofs.PressureP5Assembly
import QS.Proofs.ConicFifthSlots
import QS.Proofs.FullSpeedTest
import QS.Proofs.HalfSpeedTest
import QS.Proofs.ActiveClockField
import QS.Proofs.ConicCubicFrequency

/-! The pressure cases remaining after supplying the fifth-order slots,
both speed tests, active clock and cubic frequency. -/
open QS
namespace Verification.PressurePart

theorem pressure (conics : ParticularConics) (pair : EarlyPairConic)
    (cubic : CubicFirstConic) (indep : IndependentClockExclusion) : PressureP5Rigidity :=
  PressureP5Rigidity.of_companions ConicFifthSlots.proof conics FullSpeedTest.proof
    HalfSpeedTest.proof ActiveClockField.proof pair ConicCubicFrequency.proof cubic indep

theorem geometry (moving : RankTransverse.V.FormalMoving)
    (conics : ParticularConics) (pair : EarlyPairConic)
    (cubic : CubicFirstConic) (indep : IndependentClockExclusion) : QS.Rigidity :=
  Moving.geometry moving (pressure conics pair cubic indep)

theorem application (moving : RankTransverse.V.FormalMoving)
    (conics : ParticularConics) (pair : EarlyPairConic)
    (cubic : CubicFirstConic) (indep : IndependentClockExclusion)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry moving conics pair cubic indep) h law mass moment charge many omni

#print pressure
#print application
#print axioms QS.ConicFifthSlots.proof
#print axioms QS.FullSpeedTest.proof
#print axioms QS.HalfSpeedTest.proof
#print axioms pressure
#print axioms geometry
#print axioms application
end Verification.PressurePart
