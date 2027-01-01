import ImgDefs.Stray

noncomputable section
namespace Img
variable {k m : ℕ} {I : Type} [Fintype I]

/-- Realizations act on the first k+1 pupil modes and leave the complement
fixed. The explicit action on continuous fields is specified pointwise. -/
structure Spin (k : ℕ) where
  U : ModeSpace k ≃ₗᵢ[ℂ] ModeSpace k
  W : Beam Point →ₗ[ℂ] Beam Point
  action : ∀ v t, W v t = v t + ∑ j : Fin (k+1),
    (U (legProject k v) - legProject k v) j * phasedLeg j t

def spinSize (A : Spin k) :=
  opNorm (A.U.toLinearEquiv.toLinearMap - LinearMap.id)

def spinInput (δ η : ℝ) (w : I → ℝ) (U : I → Spin k) (a : Source) : Incident :=
  (1-η) • vacuum + η • ∑ i, w i • (fun B (_ : ℝ) =>
    scene δ a (fun v u => B ((U i).W v) ((U i).W u)) 0 : Incident)

/-- The two classes of random rotations in the Supplement. -/
def spinOK (sure : Bool) (z : ℝ) (w : I → ℝ) (U : I → Spin k) :=
  IsLaw w ∧ (if sure then ∀ i, spinSize (U i)^2 ≤ z else ev w (fun i => spinSize (U i)^2) ≤ z)

def spinSuccess (m : ℕ) (δ η z τ : ℝ) (sure : Bool) (n : ℕ) :=
  ∀ {J : Type} [Fintype J] (w : J → ℝ) (U : J → Spin (6*m)), spinOK sure z w U →
    succeeds (slitBeta m) (incidentModel (spinInput δ η w U)) τ n

def spinCount (m : ℕ) (δ η z τ : ℝ) (sure : Bool) :=
  sInf {n | spinSuccess m δ η z τ sure n}

end Img
