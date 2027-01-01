import QS.Data.QuarticRigidityBoundQ4
import QS.Data.AlgStarMixed
import QS.Proofs.AngularHOneCheck
import QS.Proofs.LargeTiltEndpointCheck
import QS.Proofs.TransverseCenterRightDirect
import QS.Data.LargeTiltSeries
import QS.Proofs.PressureP5Assembly

/-! Stock Lean inspecting results in the supplementary output tree. -/
open QS
#print axioms Quartic.Tables.bq4_check
#print axioms ParticularAlg.Fast.Branch.Signed.StarSeries.Mixed.zeroV_check
#print axioms ParticularAlg.Fast.Branch.Signed.StarSeries.Mixed.withPole_check
#print axioms AngularHOne.System.direct
#print axioms LargeTilt.Endpoint.Rows.first_checked
#print axioms LargeTilt.Endpoint.Rows.last_checked
#print axioms RankTransverse.V.Fast.Angle.Right.Compute.direct
#print axioms LargeTilt.Series.Data.tests
#print axioms LargeTilt.Series.Data.flow
#print axioms LargeTilt.Series.Data.pressure
#print axioms LargeTilt.Series.Data.verified
#print axioms PressureP5Rigidity.of_companions
