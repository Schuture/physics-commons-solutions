import ImgDefs.Objects
import ImgDefs.Calibration
import ImgDefs.Labels

/-! A fixed receiver in the slit model. Objects may be arbitrary probability
measures on the interval. -/
noncomputable section
namespace Img
open MeasureTheory
variable {m : ℕ} {Θ : Type}

abbrev portChannel (m : ℕ) (μ : Θ → Measure Point) (h : Point → ℕ → ℝ) :
    Experiment Θ where
  X := Port m
  p a z := ∫ u, port m (h u) z ∂μ a

def intVec (μ : Measure Point) (t : Point → Vec m) : Vec m :=
  fun j => ∫ u, t u j ∂μ

structure Receiver (D : Slit m) (δ C : ℝ) where
  μ : D.Obj → Measure Point
  prob : ∀ a, IsProbabilityMeasure (μ a)
  h : Point → ℕ → ℝ
  meas : ∀ j, Measurable (fun u => h u j)
  bessel : ∀ u, power m (h u) ≤ 1
  amplitude : ∀ u j, j ≤ halfUp m → h u j ^ 2 ≤ C^2 * scale δ j ^ 2
  ell : ℕ → ℝ
  normalizer : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j
  conv : Conversion m C
  net : Electronics m
  T : Point → Vec m
  Tmeas : ∀ j, Measurable (fun u => T u j)
  Tmax : ∀ u j, |T u j| ≤ 1
  target : ∀ a, D.beta a = combine conv.T conv.b (intVec (μ a) T)
  truncation : ∀ u i,
    |(idealPort (m := m) δ ell (h u) - net.baseline) i - act net.G (scaled δ (T u)) i| ≤
      C * omitted δ i
  available : Accessible D.joint (portChannel m μ h)

def Receiver.fixed {D : Slit m} {δ C : ℝ} (H : Receiver D δ C) :=
  repeated (portChannel m H.μ H.h)

def ReceiverHyp (D : (m : ℕ) → ℝ → Slit m) :=
  ∃ C : ℝ, 1 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Nonempty (Receiver (D m δ) δ C) ∧
    Nonempty (PurifiedPair (D m δ).beta (D m δ).joint (C * qScale δ m ^ 2))

/-- There is a single repeated channel, of the specified port form,
with a finite feasible threshold within a uniform factor of nQ. -/
def ReceiverLaw (D : (m : ℕ) → ℝ → Slit m) (τ : ℝ) :=
  ∃ C K : ℝ, 1 ≤ C ∧ 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    ∃ H : Receiver (D m δ) δ C, Fintype.card (Port m) = m+1 ∧
      (∃ n, succeeds (D m δ).beta H.fixed τ n) ∧
      nQ (D m δ) τ ≤ photons (D m δ).beta H.fixed τ ∧
      (photons (D m δ).beta H.fixed τ:ℝ) ≤ K * nQ (D m δ) τ

end Img
