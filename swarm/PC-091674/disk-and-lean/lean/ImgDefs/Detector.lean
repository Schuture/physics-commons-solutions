import ImgDefs.Basic

noncomputable section
namespace Img
variable {X Y : Type}

/-- A recorded erasure, with known contamination on non-erased trials. -/
def stray (p q : X → ℝ) (η z : ℝ) : Option X → ℝ
  | none => 1 - η
  | some x => η * ((1-z)*p x + z*q x)

def corrected (f : X → ℝ) (η z : ℝ) : Option X → ℝ
  | none => 0
  | some x => f x / (η*(1-z))

def route [Fintype X] (p : X → ℝ) (K : X → Y → ℝ) (y : Y) :=
  ev p (fun x => K x y)

abbrev Levels (n : ℕ) := Option (Fin n × Bool)

def level {n : ℕ} (M : ℝ) : Levels n → ℝ
  | none => 0
  | some (j,b) => (if b then 1 else -1) * (M * (1/2:ℝ)^j.val)

/-- Weight of the contribution to the variance times detected exposure.
Dark mean z per port per detected unit. -/
def detectorPower [Fintype Y] (p f : Y → ℝ) (z : ℝ) :=
  ∑ y, (p y + z) * f y ^ 2

def darkDistance [Fintype X] (p q : X → ℝ) (z : ℝ) :=
  ∑ x, (Real.sqrt (p x + z) - Real.sqrt (q x + z))^2

end Img
