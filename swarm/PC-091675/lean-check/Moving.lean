import RowReduction
import QS.Proofs.RankTransverseMain
import QS.Proofs.TransverseInvAssemble
import QS.Proofs.TransverseInvConstant

/-! The fixed case is supplied by the pinned proof. In the moving case
the open condition is an identity of formal power series at a center. -/
open QS RankTransverse
namespace Verification.Moving

theorem fixed : ConstantInvariants :=
  V.constant_of_formal V.formalConstant

theorem rank (moving : V.FormalMoving) : TransverseKernelRigidity :=
  rigidity_of_invariants (V.moving_of_formal moving) fixed

theorem geometry (moving : V.FormalMoving) (fifth : PressureP5Rigidity) : QS.Rigidity :=
  from_rows (rank moving) fifth

theorem application (moving : V.FormalMoving) (fifth : PressureP5Rigidity)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (geometry moving fifth) h law mass moment charge many omni

#print V.FormalMoving
#print V.FormalConstant
#print fixed
#print rank
#print application
#print axioms V.formalConstant
#print axioms fixed
#print axioms rank
#print axioms geometry
#print axioms application
end Verification.Moving
