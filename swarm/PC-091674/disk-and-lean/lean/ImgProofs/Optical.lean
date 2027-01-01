import ImgDefs.Optical
import ImgProofs.Joint
import ImgProofs.LinePower
import ImgProofs.Line

/-! The short proof for arbitrary source measures, finite joint readouts,
and ideal continuum positions. No external analytic hypotheses. -/
noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ τ : ℝ}

theorem camera_explicit (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    dLower δ m < lineCount m δ τ ∧ lineCount m δ τ ≤ dUpper δ τ m := by
  exact line_explicit hm hd ht (line_transfer δ) (line_power hm hd)

theorem optical_errors (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    (0 < slitQ τ m δ ∧ |log (slitQ τ m δ) - growth m δ| ≤ logConstant τ*(m+logScale m δ)) ∧
    (0 < slitD τ m δ ∧ |log (slitD τ m δ) - 2*growth m δ| ≤ logConstant τ*(m+logScale m δ)) := by
  exact explicit_errors hm hd ht (joint_explicit hm hd ht) (camera_explicit hm hd ht)

theorem optical_log_laws (ht : Tolerance τ) :
    LogLaw (slitQ τ) 1 ∧ LogLaw (slitD τ) 2 ∧ LogLaw (slitRatio τ) 1 := by
  have hK : 1 ≤ logConstant τ := by
    linarith [log_const τ, abs_nonneg (log τ), abs_nonneg (log (25*log 2/576))]
  have hq : CoarseLog (slitQ τ) 1 := by
    refine ⟨logConstant τ,hK,1,fun m hm δ hd => ?_⟩
    rw [one_mul]
    exact (optical_errors hm hd ht).1
  have hc : CoarseLog (slitD τ) 2 := by
    exact ⟨logConstant τ,hK,1,fun _ hm _ hd => (optical_errors hm hd ht).2⟩
  exact ⟨coarse_limit le_rfl hq,coarse_limit (by norm_num) hc,
    coarse_limit le_rfl (coarse_ratio hq hc)⟩

end Img.Proofs
