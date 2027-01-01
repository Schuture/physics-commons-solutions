import ImgProofs.SlitFactors
import ImgProofs.PupilCounts

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ τ : ℝ}

theorem sharp_quantum_lower (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    1/(4*purCost 64)*qRate δ m < slitQ τ m δ := by
  exact lu_necessary hm hd ht (by norm_num) (pupil_lu hd)

end Img.Proofs
