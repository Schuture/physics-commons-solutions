import QS.Proofs.PlaceZeroSignedQuarticCheck

/-! Supply the explicit PlaceTest assumption using the direct computation
from QS.Proofs.PlaceZeroSignedQuarticCheck, under a different name. -/
namespace QS.PressurePlace.SignedZero.Quartic

set_option maxRecDepth 1000000 in
set_option maxHeartbeats 8000000 in
theorem tested : checkE QS.PressurePlace.Quartic.row42 = true := by decide +kernel

theorem testProof : PlaceTest := ⟨tested⟩

#print axioms tested
#print axioms testProof
end QS.PressurePlace.SignedZero.Quartic
