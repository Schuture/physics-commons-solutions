import TimeDomain
/-! The radial integrand is continuous on every actual orbit. -/
open QS QS.JointBoozer Set Drift
noncomputable section
namespace Verification

theorem rate_continuous {V : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I : Set ℝ}
    (band : IsRegularBand V B p s I) (a q : ℝ) {x : ℝ → E3} {w : ℝ → ℝ}
    (mem : ∀ u, x u ∈ V) (cx : Continuous x) (cw : Continuous w) :
    Continuous (fun u => driftRate B s a q (x u) (w u)) := by
  have frame := frameHyp_of_band band
  have nz (u) := frame.nonzero (x u) (mem u)
  have d (u) := (frame.contDiffAt_field (mem u)).differentiableAt (by simp)
  have cf : Continuous (fun u => ‖B (x u)‖) := continuous_iff_continuousAt.mpr fun u =>
    ((d u).continuousAt.comp (f := x) cx.continuousAt).norm
  have cd : Continuous (fun u => fderiv ℝ (fun z => ‖B z‖) (x u)) := by
    apply continuous_iff_continuousAt.mpr
    intro u
    exact (((frame.contDiffAt_field (mem u)).norm ℝ (nz u)).continuousAt_fderiv
      (by simp)).comp (f := x) cx.continuousAt
  have cy : Continuous (fun u => frameField B s 0 1 (x u)) :=
    continuous_iff_continuousAt.mpr fun u =>
      (frame.contDiffAt_frameField (mem u) 0 1).continuousAt.comp (f := x) cx.continuousAt
  have ct : Continuous (fun u => transverse B s (x u)) := by
    simpa only [frameField,zero_smul,one_smul,zero_add,transverse] using! cd.clm_apply cy
  have ec (u) := curl_term (nz u) (d u) (frame.tangent _ (mem u)) (current band _ (mem u))
  have eg (u) := grad_term (nz u) s
  have nf (u) : ‖B (x u)‖ ≠ 0 := norm_ne_zero_iff.mpr (nz u)
  simp only [driftRate,inner_add_left,real_inner_smul_left,ec,eg]
  exact ((((continuous_const.mul (cw.pow 2)).div cf nf).mul ct).add
    ((continuous_const.div cf nf).mul (cf.mul ct)))

#print axioms rate_continuous
end Verification
