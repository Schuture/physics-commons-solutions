import ImgDefs.Factor
import ImgDefs.Rotation

/-! Pupil-side Fourier matrix, with the phases in the Legendre modes.
Only finite sections are needed, with the same constants for all sizes. -/
noncomputable section
namespace Img
open Real Matrix MeasureTheory
open scoped InnerProductSpace Topology
variable {n : ℕ}

def pupilBasis (i : ℕ) : Beam Point :=
  ⟨phasedLeg i, by
    unfold phasedLeg legCoord
    have hc : ∀ j, Continuous (legendre j) := by
      intro j
      induction j using Nat.twoStepInduction with
      | zero => exact continuous_const
      | one => exact continuous_id'
      | more j h h' => simp only [legendre]; fun_prop
    fun_prop⟩

def pupilB (n : ℕ) (δ : ℝ) : Mat n := Matrix.of fun i j =>
  ∫ u, chebC j u.val *
    (∫ t, ⟪phasedLeg i t,plane δ u.val t⟫_ℂ ∂uniformSlit).re ∂arcsine

def pupilCut (n : ℕ) (δ : ℝ) (u : Point) : Beam Point :=
  ∑ i : Fin n, ((pupilB n δ *ᵥ fun j => chebC j u.val) i) • pupilBasis i

def UniformPupil (δ : ℝ) :=
  ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ n ≥ N, ∀ u : Point, ‖pupilCut n δ u - plane δ u.val‖ ≤ ε

def shiftedD (δ : ℝ) (i j : ℕ) := √(scale δ j / scale δ i)

structure FastUpper (δ C : ℝ) (U : Mat n) : Prop where
  upper : U.IsUpperTriangular
  parity : ∀ i j : Fin n, i.val%2 ≠ j.val%2 → U i j = 0
  bound : ∀ i j : Fin n, i ≤ j →
    |U i j| ≤ C*shiftedD δ i j * (2/3:ℝ)^(j.val-i.val)

structure PupilLU (n : ℕ) (δ C : ℝ) where
  L : Mat n
  U : Mat n
  ω : Vec n
  factor : pupilB n δ = L * diagonal (fun i : Fin n => scale δ i * ω i) * U
  pivots : ∀ i, ω i ^ 2 ≤ C
  left : sqOpBound L C
  right : sqOpBound U C
  floor : sqOpFloor U C
  decay : FastUpper δ C U

def PupilInputs :=
  ∃ C : ℝ, 1 ≤ C ∧ ∀ δ, Width δ → ∀ n, Nonempty (PupilLU n δ C)

def tiltGram (n m : ℕ) (b : Bool) : Mat n := Matrix.of fun i j =>
  ∫ u, chebC i u.val * chebC j u.val ∂arcMeasure m b

def contrastH (n m : ℕ) : Mat n := Matrix.of fun i j =>
  arcMean (fun z => chebC i z * chebC j z * chebT m z)

def supportH (m : ℕ) (H : Mat n) :=
  (∀ i j, |H i j| ≤ 3) ∧
  (∀ i j : Fin n, H i j ≠ 0 → m ≤ i.val+j.val ∧ (i.val+j.val)%2=m%2)

def compressScale (m h : ℕ) (δ : ℝ) :=
  qScale δ m / scale δ h * √(((halfUp m-h:ℕ):ℝ)+1)

end Img
