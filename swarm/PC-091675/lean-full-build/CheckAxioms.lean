import Closed
import Endpoint
import Reduction
import Paper

/-! Axiom report for the unconditional composition and the main local theorems.
Expected output for every line: `[propext, Classical.choice, Quot.sound]` (or a subset). -/

-- Unconditional end-to-end statements (Rudolph's Theorem 1 is proved, not assumed).
#print axioms Verification.complete
#print axioms Verification.angular
#print axioms Verification.all_bounces
#print axioms Verification.physical
#print axioms Verification.axisymmetry
-- The upstream geometric theorem itself.
#print axioms QS.Rigidity.proof
-- The new reduction: bounce means to a quasisymmetric filling.
#print axioms Drift.radial_formula
#print axioms Drift.well_defined
#print axioms Drift.from_means
#print axioms Drift.filling
#print axioms Verification.test_reduction
#print axioms Verification.exact_input
#print axioms Verification.dense_winding
-- The standalone surface theorem (Mathlib only).
#print axioms Angles.one_phase
#print axioms Angles.family
-- Conditional interfaces kept for comparison.
#print axioms Drift.axisymmetry
#print axioms Drift.witness
#print axioms Drift.by_rank_cases
#print axioms Replay.rigidityReduction

-- Statements of the headline theorems.
#check @Verification.complete
#check @Verification.axisymmetry
#check @Verification.physical
#check @Verification.all_bounces
#check @Verification.angular
#check @Drift.filling
#check @QS.Rigidity
