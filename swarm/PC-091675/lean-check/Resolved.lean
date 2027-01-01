import Parts
import QS.Proofs.BinormalMixedRigidity
import QS.Proofs.ActiveClockField

/-! Discharge the binormal mixed and active clock cases in Parts. -/
open QS
namespace Verification.Resolved

theorem geometry (moving : RankTransverse.MovingInvariants)
    (fixed : RankTransverse.ConstantInvariants)
    (slots : ConicFifthSlots) (conics : ParticularConics)
    (full : FullSpeedTest) (half : HalfSpeedTest)
    (pair : EarlyPairConic) (cubic : CubicFirstConic)
    (indep : IndependentClockExclusion) : QS.Rigidity :=
  Parts.geometry BinormalMixedRigidity.proof moving fixed slots conics full half
    ActiveClockField.proof pair cubic indep

theorem application (moving : RankTransverse.MovingInvariants)
    (fixed : RankTransverse.ConstantInvariants)
    (slots : ConicFifthSlots) (conics : ParticularConics)
    (full : FullSpeedTest) (half : HalfSpeedTest)
    (pair : EarlyPairConic) (cubic : CubicFirstConic) (indep : IndependentClockExclusion)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry moving fixed slots conics full half pair cubic indep)
    h law mass moment charge many omni

#print geometry
#print application
#print axioms BinormalMixedRigidity.proof
#print axioms ActiveClockField.proof
#print axioms geometry
#print axioms application
end Verification.Resolved
