import Exact
import Endpoint
import QS.Proofs.DefiniteCircleAssembly
import QS.Proofs.ClosedFrenetCircle
import QS.Proofs.DefiniteBoozerDisk
import QS.Proofs.RadialTransport
import QS.Proofs.PressureRows
import QS.Proofs.OneCircleMain
import QS.Proofs.RankOneDisk
import QS.Proofs.BinormalMixedRigidity
import QS.Proofs.BinormalSliceRigidity

/-! Under the two specific data rigidity propositions below, the pinned
assemblies derive both remaining circle results and all of QS.Rigidity. -/
open QS
namespace Verification

theorem from_rows (transverse : TransverseKernelRigidity)
    (fifth : PressureP5Rigidity) : Rigidity :=
  Replay.rigidityReduction
    (OneCircle.rankOneCircle_of RankOneDisk.proof transverse
      BinormalMixedRigidity.proof BinormalSliceRigidity.proof)
    (DefiniteCircle.of_companions ClosedFrenetCircle.proof DefiniteBoozerDisk.proof
      RadialTransport.proof PressureRows.proof fifth)

theorem row_reduction (transverse : TransverseKernelRigidity) (fifth : PressureP5Rigidity)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s)
    (law : Drift.PressureOn (U \ Γ) p s)
    (av : Drift.DenseMeans (U \ Γ) B s) : Conclusion U Γ B p s :=
  apply_rigidity (from_rows transverse fifth) h law av

theorem time_row_reduction (transverse : TransverseKernelRigidity) (fifth : PressureP5Rigidity)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (av : TimeHypotheses (U \ Γ) B s m μ e) : Conclusion U Γ B p s :=
  row_reduction transverse fifth h law (dense_time h law mass moment charge av)

theorem all_row_reduction (transverse : TransverseKernelRigidity) (fifth : PressureP5Rigidity)
    {U Γ : Set E3} {B : E3 → E3} {p s : E3 → ℝ}
    (h : IsNestedEquilibrium U Γ B p s) (law : Drift.PressureOn (U \ Γ) p s)
    {m μ e : ℝ} (mass : 0 < m) (moment : 0 < μ) (charge : e ≠ 0)
    (many : DenseIrrational (U \ Γ) B s) (omni : Omnigenous (U \ Γ) B s m μ e) :
    Conclusion U Γ B p s :=
  cite (from_rows transverse fifth) h law mass moment charge many omni

#check Verification.all_row_reduction
#print axioms Verification.all_row_reduction
#check Verification.time_row_reduction
#print axioms Verification.time_row_reduction
#print TransverseKernelRigidity
#print PressureP5Rigidity
#print Verification.from_rows
#check Verification.row_reduction
#print axioms QS.RankOneDisk.proof
#print axioms QS.BinormalMixedRigidity.proof
#print axioms QS.BinormalSliceRigidity.proof
#print axioms QS.DefiniteBoozerDisk.proof
#print axioms QS.ClosedFrenetCircle.proof
#print axioms QS.PressureRows.proof
#print axioms QS.RadialTransport.proof
#print axioms Verification.from_rows
#print axioms Verification.row_reduction
end Verification
