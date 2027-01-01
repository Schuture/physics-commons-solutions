import ImgDefs.Explicit
import Mathlib.Analysis.InnerProductSpace.Spectrum

noncomputable section
namespace Img
open MeasureTheory
open scoped InnerProductSpace ComplexConjugate
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {d m : ℕ} {Θ : Type}

/-- The Hermitian observable in (S:O). -/
def pairOperator (v w : E) : E →ₗ[ℂ] E :=
  (1/2:ℂ) • (((innerₛₗ ℂ w).smulRight v) + ((innerₛₗ ℂ v).smulRight w))

def born (B : OrthonormalBasis (Fin d) ℂ E) (e : E) : Option (Fin d) → ℝ
  | none => 1 - ‖e‖^2
  | some j => ‖⟪B j,e⟫_ℂ‖^2

def scoreZero (Y : Fin d → ℝ) : Option (Fin d) → ℝ
  | none => 0
  | some j => Y j

def gridSize (m : ℕ) := 2*halfUp m+1
abbrev Cell (m : ℕ) := Fin (gridSize m)
abbrev Pupil (m : ℕ) := EuclideanSpace ℂ (Cell m)
abbrev GridBasis (m : ℕ) := OrthonormalBasis (Cell m) ℂ (Pupil m)

def gridIndex (m a r : ℕ) : Cell m :=
  ⟨min (halfUp m - a + 2*r) (2*halfUp m), by unfold gridSize; omega⟩

def gridPhase (j : Cell m) (x : ℝ) :=
  Complex.exp (↑(-((j.val:ℝ)-halfUp m) * x) * Complex.I)

/-- Coefficients of the plane wave on the normalized constant functions
of the equal-width intervals centered at integer multiples of h. -/
def gridState (m : ℕ) (h q u : ℝ) : Pupil m :=
  WithLp.toLp 2 (fun j => ↑(Real.sqrt (h/2) * Real.sinc (q*u/2)) * gridPhase j (q*u))

def gridMode (m : ℕ) (h q : ℝ) (a : ℕ) : Pupil m :=
  ∑ r ∈ Finset.range (a+1),
    EuclideanSpace.single (gridIndex m a r) (↑(Real.sqrt (2/h)) * conj (coeff q a r))

def gridExperiment (L : Mixtures Θ) (h q : ℝ) (B : Fin (m+1) → GridBasis m)
    (a : Θ) (i : Fin (m+1)) (x : Option (Cell m)) :=
  L.integral a (fun u => born (B i) (gridState m h q u) x)

def GridAccess (M : Model Θ) (L : Mixtures Θ) (m : ℕ) (h q : ℝ) :=
  ∀ B : Fin (m+1) → GridBasis m, Accessible M (randomized (gridExperiment L h q B))

structure ExplicitInputs (D : Slit m) (δ τ : ℝ) where
  pair : HardPair D δ
  obj : Mixtures D.Obj
  target : ∀ a j, D.beta a j = obj.integral a (legCoord (j.val+1))
  access : GridAccess D.joint obj m (stepH τ m) (angle δ τ m)
  loc : D.camera.X → ℝ
  optical : FourierData D.camera obj (stepH τ m) (angle δ τ m) m loc

end Img
