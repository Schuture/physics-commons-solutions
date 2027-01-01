import ImgDefs.Weighted
import ImgDefs.Optical

/-! The radius and preconditioning hypotheses for the actual camera.
Real coefficients include the signs (-1)^⌊j/2⌋ from the powers of i.
The odd part has a common phase i and is orthogonal to the even part. -/
noncomputable section
namespace Img
open MeasureTheory Real
variable {m : ℕ}

def centeredC (j : ℕ) (z : ℝ) := chebC j z - chebC j 0

def bandDeriv (j : ℕ) := deriv (fun z => (1-|z|) * centeredC j z)

def folded (j : ℕ) (z : ℝ) := bandDeriv j z + bandDeriv j (z-1)

def aGram (m : ℕ) (δ : ℝ) : Square m := fun i j =>
  (∫ z in (-1:ℝ)..1, bandDeriv (degree i) z * bandDeriv (degree j) z) +
  (1/δ)*(∫ z in (0:ℝ)..1, folded (degree i) z * folded (degree j) z)

def aNorm (δ : ℝ) (x : Vec m) := sqrt (quad (aGram m δ) x)

def slitRadius (m : ℕ) (δ : ℝ) :=
  if hm : 0 < m then radius (aGram m δ) ⟨m-1, Nat.sub_lt hm (by decide)⟩ else 0

def dFrac (δ : ℝ) (i : Fin m) := sqrt (bigS δ m / bigS δ (degree i))

/-- Finite preconditioning of the actual signed image columns. H can be
taken to be B_II⁻¹ after absorbing the alternating row signs of B_II. -/
structure CameraSection (m : ℕ) (δ C : ℝ) where
  t : Fin m
  top : degree t = m
  H : Square m
  entry : ∀ i j, bigS δ m * |H i j| ≤ C * dFrac δ i * dFrac δ j
  pivot : 1 ≤ C * (bigS δ m * |H t t|)
  lower : ∀ x, quad (aGram m δ) x ≤ C * wEnergy δ (synthesis δ (act H x))
  upper : ∀ x, wEnergy δ (synthesis δ (act H x)) ≤ C * quad (aGram m δ) x
  width : Width δ
  size : 24 ≤ C

def CameraRemainder (m : ℕ) (δ C : ℝ) := ∀ a : Source, ∃ v : Vec m,
  (∀ i, |v i| ≤ C * sqrt (δ/m) * dFrac δ i) ∧
  wEnergy δ (remainder δ a v) ≤ C * m^2 * bigS δ (m+1)^2 / δ

def SharpCameraInputs :=
  ∃ C : ℝ, 1 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Nonempty (CameraSection m δ C) ∧ CameraRemainder m δ C

def SlitCounts (τ : ℝ) :=
  UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧
  UniformOrder (slitD τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧
  RadiusRange slitRadius

end Img
