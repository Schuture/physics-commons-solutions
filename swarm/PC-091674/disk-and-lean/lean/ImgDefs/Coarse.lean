import ImgDefs.Logs
import ImgDefs.Pupil

noncomputable section
namespace Img

/-- Error allowed by the separate logarithmic proof. -/
def CoarseLog (N : Cost) (a : ℝ) :=
  ∃ K : ℝ, 1 ≤ K ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ δ, Width δ →
    0 < N m δ ∧ |Real.log (N m δ) - a * growth m δ| ≤ K * (m + logScale m δ)

def ExplicitHyp (F : Family) (τ : ℝ) :=
  ∀ m : ℕ, 0 < m → ∀ δ, Width δ → Nonempty (ExplicitInputs (F m δ) δ τ)

def logConstant (τ : ℝ) :=
  1000 + 10 * |Real.log τ| + |Real.log (25*Real.log 2/576)|

end Img
