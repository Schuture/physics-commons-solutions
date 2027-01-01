import ImgProofs.LineUpper
import ImgProofs.LineLower
import ImgProofs.Short

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ τ : ℝ}

theorem line_explicit (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : LineTransfer δ) (P : LinePower m δ) :
    dLower δ m < lineCount m δ τ ∧ lineCount m δ τ ≤ dUpper δ τ m := by
  have h := line_sufficient hm hd ht H
  have hmin := density_minimum ⟨_,h⟩
  exact ⟨line_necessary hm hd ht H P hmin.1,hmin.2 h⟩

end Img.Proofs
