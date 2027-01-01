import Exact
import Endpoint
import QS.Proofs.DefiniteCircleAssembly
import QS.Proofs.ClosedFrenetCircle
import QS.Proofs.DefiniteBoozerDisk
import QS.Proofs.RadialTransport
import QS.Proofs.PressureRows
import QS.Proofs.OneCircleMain
import QS.Proofs.RankOneDisk
import QS.Proofs.BinormalSliceRigidity
import QS.Proofs.RankTransverseMain
import QS.Proofs.PressureP5Assembly
import QS.Proofs.ConicCubicFrequency

/-! An explicit cut through the local data proofs. Each remaining
obligation is a separate proposition in the pinned source. -/
open QS
namespace Verification.Parts

theorem rank (mixed : BinormalMixedRigidity)
    (moving : RankTransverse.MovingInvariants)
    (fixed : RankTransverse.ConstantInvariants) : RankOneCircle :=
  OneCircle.rankOneCircle_of RankOneDisk.proof
    (RankTransverse.rigidity_of_invariants moving fixed)
    mixed BinormalSliceRigidity.proof

theorem definite (slots : ConicFifthSlots) (conics : ParticularConics)
    (full : FullSpeedTest) (half : HalfSpeedTest) (clock : ActiveClockField)
    (pair : EarlyPairConic) (cubic : CubicFirstConic)
    (indep : IndependentClockExclusion) : DefiniteCircle :=
  DefiniteCircle.of_companions ClosedFrenetCircle.proof DefiniteBoozerDisk.proof
    RadialTransport.proof PressureRows.proof
    (PressureP5Rigidity.of_companions slots conics full half clock pair
      ConicCubicFrequency.proof cubic indep)

theorem geometry (mixed : BinormalMixedRigidity)
    (moving : RankTransverse.MovingInvariants) (fixed : RankTransverse.ConstantInvariants)
    (slots : ConicFifthSlots) (conics : ParticularConics)
    (full : FullSpeedTest) (half : HalfSpeedTest) (clock : ActiveClockField)
    (pair : EarlyPairConic) (cubic : CubicFirstConic)
    (indep : IndependentClockExclusion) : QS.Rigidity :=
  Replay.rigidityReduction (rank mixed moving fixed)
    (definite slots conics full half clock pair cubic indep)

theorem application (mixed : BinormalMixedRigidity)
    (moving : RankTransverse.MovingInvariants) (fixed : RankTransverse.ConstantInvariants)
    (slots : ConicFifthSlots) (conics : ParticularConics)
    (full : FullSpeedTest) (half : HalfSpeedTest) (clock : ActiveClockField)
    (pair : EarlyPairConic) (cubic : CubicFirstConic) (indep : IndependentClockExclusion)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry mixed moving fixed slots conics full half clock pair cubic indep)
    h law mass moment charge many omni

#print geometry
#check application
#print axioms PressureP5Rigidity.of_companions
#print axioms RankTransverse.rigidity_of_invariants
#print axioms ConicCubicFrequency.proof
#print axioms rank
#print axioms definite
#print axioms geometry
#print axioms application
end Verification.Parts
