import ImgDefs.Purification

/-! Receiver calibration from the rotated-mode series (S:N1). -/
noncomputable section
namespace Img
open Real
variable {m : ℕ}

def dJump (δ : ℝ) (j r : ℕ) := sqrt (scale δ (j+2*r) / scale δ j)

def corrSize (j : ℕ) (e : ℕ → ℝ) (r : ℕ) :=
  if j = 0 ∧ 0 < r then |e r| / 2 else |e r|

structure Corrections (j : ℕ) (e : ℕ → ℝ) : Prop where
  main : e 0 = 1
  mass : ∀ N, ∑ r ∈ Finset.range (N+1), corrSize j e r ≤ 11/10
  first : ∀ N, ∑ r ∈ Finset.range (N+1), r * corrSize j e r ≤ 112/1000

def waveTerm (δ : ℝ) (j : ℕ) (e : ℕ → ℝ) (r : ℕ) (u : ℝ) :=
  (e r * dJump δ j r) * chebT (j+2*r) u

def cutWave (N : ℕ) (δ : ℝ) (j : ℕ) (e : ℕ → ℝ) (u : ℝ) :=
  ∑ r ∈ Finset.range (N+1), waveTerm δ j e r u

structure RotatedModes (m : ℕ) (δ C : ℝ) where
  A : ℕ → Tap
  pass : Passive m A
  h : Point → ℕ → ℝ
  realResponse : ∀ u j, A j (plane δ u.val) = ↑(h u j)
  amplitude : ∀ u j, j ≤ halfUp m → h u j ^ 2 ≤ C^2 * scale δ j ^ 2
  ell : ℕ → ℝ
  normalizer : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j
  e : ℕ → ℕ → ℝ
  coeff : ∀ j ≤ halfUp m, Corrections j (e j)
  expansion : ∀ j ≤ halfUp m, ∀ u : Point,
    HasSum (fun r => waveTerm δ j (e j) r u.val) (ell j * h u j)

def HarmonicInputs :=
  ∃ C : ℝ, 30 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    Nonempty (RotatedModes m δ C) ∧ Nonempty (CholeskyControl m δ C)

def slotWeight (δ : ℝ) (n : ℕ) := scale δ (halfUp n)

def combo (N : ℕ) := Finset.range (N+1) ×ˢ Finset.range (N+1)

def freqSum (i : Fin m) (p : ℕ × ℕ) := (degree i/2 + 2*p.1) + (mode i + 2*p.2)

def freqDiff (i : Fin m) (p : ℕ × ℕ) :=
  let a := degree i/2 + 2*p.1
  let b := mode i + 2*p.2
  if a ≤ b then b-a else a-b

def mixFactor (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) (p : ℕ × ℕ) :=
  scale δ (mode i) * (gamma i/2) *
    (e p.1 * dJump δ (degree i/2) p.1) * (f p.2 * dJump δ (mode i) p.2)

def mixBound (i : Fin m) (e f : ℕ → ℝ) (p : ℕ × ℕ) :=
  (1+((p.1:ℝ)+p.2)/2) * corrSize (degree i/2) e p.1 * corrSize (mode i) f p.2

def mixEval (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) (p : ℕ × ℕ) (T : ℕ → ℝ) :=
  mixFactor δ i e f p * (T (freqSum i p) + T (freqDiff i p))

def rowEval (N : ℕ) (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) (T : ℕ → ℝ) :=
  ∑ p ∈ combo N, mixEval δ i e f p T

def atomAt (δ : ℝ) (j n : ℕ) := if n=j then 1 / slotWeight δ n else 0

def rowMatrix (N : ℕ) (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) : Vec m :=
  fun j => rowEval N δ i e f (atomAt δ (degree j))

def rowOffset (N : ℕ) (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) :=
  rowEval N δ i e f (atomAt δ 0)

end Img
