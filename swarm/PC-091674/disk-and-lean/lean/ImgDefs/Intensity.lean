import ImgDefs.Angles

noncomputable section
namespace Img
open Real

def slitPSF (δ x u : ℝ) := sinc (x-δ*u)^2 / π

def slitImage (m : ℕ) (b : Bool) (δ x : ℝ) := arc m b (slitPSF δ x)

end Img
