import ImgDefs.Sharp

/-! S3. The port type has no direct-beam label at odd order. The
complement is assigned incoherently to the two labels at index zero. -/
noncomputable section
namespace Img

def stars (m : ℕ) := if m%2 = 0 then 1 else 0
abbrev Port (m : ℕ) := (Fin (halfUp m) × Bool) ⊕ Fin (stars m)

def down (m j : ℕ) : ℝ :=
  if j=0 then 0 else if j = halfUp m ∧ m%2 = 1 then 1 else 1/2

def up (m j : ℕ) : ℝ := 1 - down m j

def power (m : ℕ) (h : ℕ → ℝ) := ∑ j ∈ Finset.range (halfUp m+1), h j ^ 2

def pairProb (m : ℕ) (h : ℕ → ℝ) (i : ℕ) (b : Bool) : ℝ :=
  ((Real.sqrt (up m i) * h i +
    (if b then 1 else -1) * (Real.sqrt (down m (i+1)) * h (i+1)))^2 +
    (if i=0 then 1 - power m h else 0)) / 2

def port (m : ℕ) (h : ℕ → ℝ) : Port m → ℝ
  | .inl (i,b) => pairProb m h i b
  | .inr _ => up m (halfUp m) * h (halfUp m)^2

variable {m : ℕ}

def pairInd (j : ℕ) : Port m → ℝ
  | .inl (i,_) => if j = i.val+1 then 1 else 0
  | .inr _ => 0

def diffInd (j : ℕ) : Port m → ℝ
  | .inl (i,b) => if j = i.val+1 then (if b then 1 else -1) else 0
  | .inr _ => 0

def starInd : Port m → ℝ
  | .inl _ => 0
  | .inr _ => 1

def diffStat (m j : ℕ) (x : Port m) :=
  diffInd j x / (2 * Real.sqrt (up m (j-1) * down m j))

/-- Work backwards, starting at mode k. Only the values j ≥ 1 are used. -/
def backward (m : ℕ) : ℕ → Port m → ℝ
  | 0 => fun x => 2 * starInd x
  | r+1 => fun x =>
    2 * (pairInd (halfUp m-r) x - down m (halfUp m-r) * backward m r x)

def sqStat (m j : ℕ) := backward m (halfUp m - j)

def gamma (i : Fin m) : ℝ := if degree i = 1 then 1 else 2

def gain (δ : ℝ) (ell : ℕ → ℝ) (i : Fin m) :=
  scale δ (mode i) * gamma i * ell (degree i / 2) * ell (mode i)

def yPort (δ : ℝ) (ell : ℕ → ℝ) (x : Port m) : Vec m := fun i =>
  gain δ ell i * (if degree i % 2 = 1 then diffStat m (mode i) x else sqStat m (mode i) x)

/-- Mean product before the missing top square correction. -/
def idealPort (δ : ℝ) (ell h : ℕ → ℝ) : Vec m :=
  fun i => gain δ ell i * (h (degree i/2) * h (mode i))

/-- Index of the largest scale exponent in the parity block of i. -/
def blockTop (i : Fin m) := mode i + gap i/2

def omitted (δ : ℝ) (i : Fin m) := scale δ (blockTop i+1)

end Img
