import ImgDefs.Sharp

/-! Two-object consistency test of all sharp-law interfaces, at every
positive order and every admissible width. This is a statistical toy. -/
noncomputable section
namespace Img.Toy

def sign (a : Bool) : ℝ := if a then 1 else -1

def coin (s : ℝ) (a x : Bool) : ℝ := (1 + s * sign a * sign x) / 2

def last (m : ℕ) : Vec m := fun j => if degree j = m then 1 else 0

def w (m : ℕ) (i : Fin m) : Vec m := fun j => if i = j then 1 else 0

def beta (m : ℕ) (a : Bool) : Vec m := fun j => last m j * (sign a / 2)

def camAmp (m : ℕ) (δ : ℝ) := m * bigS δ m

abbrev camera (m : ℕ) (δ : ℝ) : Experiment Bool where
  X := Bool
  p := coin (camAmp m δ)

def setting (m : ℕ) (δ : ℝ) (a : Bool) (_ : Fin m) := coin (qScale δ m) a

abbrev quantum (m : ℕ) (δ : ℝ) :=
  mixture (setting m δ) (allocation (w m) (scaleRatio δ))

abbrev slit (m : ℕ) (δ : ℝ) : Slit m where
  Obj := Bool
  beta := beta m
  joint := repeated (quantum m δ)
  camera := camera m δ

def G (m : ℕ) : Square m := fun i j => if i = j then (m:ℝ)^2 else 0

def obs (m : ℕ) (δ : ℝ) (i : Fin m) (x : Bool) :=
  last m i * (sign x / (2 * qScale δ m))

def feature (m : ℕ) (x : Bool) : Vec m := fun i => last m i * sign x
def reconstruct (m : ℕ) (δ : ℝ) : Square m := fun i j =>
  (last m i / (2 * camAmp m δ)) * last m j

end Img.Toy
