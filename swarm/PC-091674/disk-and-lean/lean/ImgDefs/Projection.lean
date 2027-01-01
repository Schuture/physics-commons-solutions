import ImgDefs.Joint

noncomputable section
namespace Img
open MeasureTheory Real
open scoped InnerProductSpace
variable {m : ℕ}

/-- Left endpoint of grid interval number j. -/
def edge (m : ℕ) (h : ℝ) (j : ℕ) := ((j:ℝ) - halfUp m - 1/2)*h

def cellIntegral (m : ℕ) (h : ℝ) (j : ℕ) (v : Beam Point) :=
  ∫ t in edge m h j..edge m h (j+1), v (clipPoint t)

def projectGrid (m : ℕ) (h : ℝ) (v : Beam Point) : Pupil m :=
  WithLp.toLp 2 (fun j => ↑(sqrt (h/2) / h) * cellIntegral m h j v)

def beamPair (v w : Beam Point) :=
  ∫ t, ⟪v t,w t⟫_ℝ ∂uniformSlit

def gridEffect (h : ℝ) (B : GridBasis m) : Effects Point (Option (Cell m))
  | none, v, w => beamPair v w - ⟪projectGrid m h v,projectGrid m h w⟫_ℝ
  | some j, v, w => ⟪⟪B j, projectGrid m h v⟫_ℂ, ⟪B j, projectGrid m h w⟫_ℂ⟫_ℝ

def gridPOVM (h : ℝ) (B : Fin (m+1) → GridBasis m) :
    Effects Point (Fin (m+1) × Option (Cell m)) :=
  fun z v w => (m+1:ℝ)⁻¹ * gridEffect h (B z.1) z.2 v w

end Img
