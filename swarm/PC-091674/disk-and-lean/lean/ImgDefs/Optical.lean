import ImgDefs.Joint
import ImgDefs.Logs

noncomputable section
namespace Img

def slitQ (τ : ℝ) : Cost := fun m δ => jointCount m δ τ
def slitD (τ : ℝ) : Cost := fun m δ => lineCount m δ τ
def slitRatio (τ : ℝ) : Cost := fun m δ => slitD τ m δ / slitQ τ m δ

end Img
