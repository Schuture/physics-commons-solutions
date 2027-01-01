import ImgDefs.Harmonics
import ImgDefs.Weighted
import Mathlib.Analysis.InnerProductSpace.GramSchmidtOrtho

noncomputable section
namespace Img
open MeasureTheory Real
open scoped InnerProductSpace

abbrev ModeSpace (k : ℕ) := EuclideanSpace ℂ (Fin (k+1))
abbrev ModeBasis (k : ℕ) := OrthonormalBasis (Fin (k+1)) ℂ (ModeSpace k)

def phasedLeg (j : ℕ) (t : Point) := (legCoord j t.val:ℂ) * (-Complex.I)^j

def legProject (k : ℕ) (v : Beam Point) : ModeSpace k :=
  WithLp.toLp 2 (fun j => ∫ t, ⟪phasedLeg j t,v t⟫_ℂ ∂uniformSlit)

def slitColumn (k : ℕ) (δ : ℝ) (j : Fin (k+1)) : ModeSpace k :=
  ∫ u, chebC j u.val • legProject k (plane δ u.val) ∂arcsine

def rotatedBasis (k : ℕ) (δ : ℝ) : ModeBasis k :=
  InnerProductSpace.gramSchmidtOrthonormalBasis finrank_euclideanSpace (slitColumn k δ)

def rotatedAmp (k : ℕ) (δ : ℝ) (j : ℕ) (v : Beam Point) :=
  if hj : j < k+1 then ⟪rotatedBasis k δ ⟨j,hj⟩, legProject k v⟫_ℂ else 0

/-- (S:N1) on the prescribed Gram–Schmidt basis. The finite sums bound the
mass and the first moment of the normalized absolute corrections. -/
structure ModeSeries (m : ℕ) (δ C : ℝ) where
  ell : ℕ → ℝ
  norm : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j
  lower : ∀ j ≤ halfUp m, 1 ≤ C * scale δ j * ell j
  e : ℕ → ℕ → ℝ
  coeff : ∀ j ≤ halfUp m, Corrections j (e j)
  expansion : ∀ j ≤ halfUp m, ∀ u : Point,
    HasSum (fun r => (waveTerm δ j (e j) r u.val : ℂ))
      ((ell j:ℂ) * rotatedAmp (halfUp m) δ j (plane δ u.val))

def ModeInputs :=
  ∃ C : ℝ, 30 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Nonempty (ModeSeries m δ C) ∧ Nonempty (CholeskyControl m δ C)

def rotatedResponse (m : ℕ) (δ : ℝ) (u : Point) (j : ℕ) :=
  (rotatedAmp (halfUp m) δ j (plane δ u.val)).re

def rotatedChannel (m : ℕ) (δ : ℝ) :=
  portChannel m allObjects.μ (rotatedResponse m δ)

def SpecifiedReceiver (τ : ℝ) :=
  ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      jointCount m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * slitQ τ m δ

end Img
