import ImgDefs.Observable

noncomputable section
namespace Img

/-- A finite common source and a contrast dual to the normalized last moment.
The inequality tests the signed covariance directly on all parity-matched
Hermitian observables. The common source need not itself be a density. -/
structure DualContrast (m : ℕ) (δ z : ℝ) where
  h : Vec m
  last : ∀ i, degree i = m → h i = 1
  parity : ∀ i, degree i % 2 ≠ m % 2 → h i = 0
  I : Type
  [fin : Fintype I]
  w : I → ℝ
  law : IsLaw w
  p : I → Point
  domination : ∀ K : ModeOp (6*m), K.IsSymmetric → modeParity K m →
    (optimum (slitProgram m δ) z * ∑ i, h i * noiseMoment K δ (degree i))^2 ≤
    4 * ((∑ j, w j * ‖K (projected (6*m) δ (p j).val)‖^2) + z * opNorm K^2)

attribute [instance] DualContrast.fin

end Img
