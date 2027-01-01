import ImgDefs.Projection
import ImgDefs.Chebyshev
import ImgDefs.Receiver

noncomputable section
namespace Img
open MeasureTheory Real
open scoped InnerProductSpace
variable {m : ℕ}

/-- Chebyshev moments with the two normalizations in the Supplement. -/
def tMoment (m : ℕ) (a : Source) : Vec m :=
  fun i => allObjects.integral a (chebT (degree i))

def cMoment (m : ℕ) (a : Source) : Vec m :=
  fun i => allObjects.integral a (chebC (degree i))

abbrev Tap := Beam Point →L[ℂ] ℂ

def Passive (m : ℕ) (A : ℕ → Tap) :=
  ∀ v, ∑ i ∈ Finset.range (halfUp m+1), ‖A i v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit

def tapMix (m : ℕ) (A : ℕ → Tap) (i : ℕ) (b : Bool) (v : Beam Point) :=
  ↑(sqrt (up m i)) * A i v +
    ↑((if b then (1:ℝ) else -1) * sqrt (down m (i+1))) * A (i+1) v

def tapWasted (m : ℕ) (A : ℕ → Tap) (v w : Beam Point) :=
  beamPair v w - ∑ i ∈ Finset.range (halfUp m+1), ⟪A i v,A i w⟫_ℝ

def portEffects (m : ℕ) (A : ℕ → Tap) : Effects Point (Port m)
  | .inl (i,b), v, w =>
    (⟪tapMix m A i b v,tapMix m A i b w⟫_ℝ + if i.val=0 then tapWasted m A v w else 0) / 2
  | .inr _, v, w => up m (halfUp m) * ⟪A (halfUp m) v,A (halfUp m) w⟫_ℝ

structure SlitNetwork (m : ℕ) (δ C : ℝ) where
  A : ℕ → Tap
  pass : Passive m A
  h : Point → ℕ → ℝ
  realResponse : ∀ u j, A j (plane δ u.val) = ↑(h u j)
  amplitude : ∀ u j, j ≤ halfUp m → h u j ^ 2 ≤ C^2 * scale δ j ^ 2
  ell : ℕ → ℝ
  normalizer : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j
  net : Electronics m
  truncation : ∀ u i,
    |(idealPort (m := m) δ ell (h u) - net.baseline) i -
      act net.G (scaled δ (fun j => chebT (degree j) u.val)) i| ≤ C * omitted δ i

def SlitNetwork.channel {δ C : ℝ} (H : SlitNetwork m δ C) :=
  portChannel m allObjects.μ H.h

/-- A convenience view of the quantum experiment as a Slit. The camera
slot holds the fixed channel itself. Only its quantum count will be used. -/
def SlitNetwork.system {δ C : ℝ} (H : SlitNetwork m δ C) : Slit m :=
  ⟨Source,slitBeta m,slitJoint δ,H.channel⟩

end Img
