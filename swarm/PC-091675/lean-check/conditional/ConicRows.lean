import ClockCases
import LocalParticularConics
import LocalCubicFirstConic
import LocalEarlyPairConic
import LocalCubicPairConic
import QS.Proofs.ActiveClockField
import QS.Proofs.PressureRows

open QS
namespace Verification.ConicRows

theorem assemble (alg : ParticularAlgebraicity) (places : ParticularPlaces)
    (clock : ClockCases) (third : ThirdSpeedExclusion) :
    ParticularConics ∧ EarlyPairConic ∧ CubicFirstConic :=
  ⟨ParticularConics.of_dependencies PressureRows.proof alg places, EarlyPairConic.with_clock clock,
    CubicFirstConic.of_companions alg ActiveClockField.proof
      (CubicPairConic.with_clock clock) third PressureRows.proof.2⟩

#print assemble
#print axioms ParticularConics.of_dependencies
#print axioms EarlyPairConic.with_clock
#print axioms CubicPairConic.with_clock
#print axioms CubicFirstConic.of_companions
#print axioms assemble
end Verification.ConicRows
