import ImgDefs.Scales

/-! The inputs to the constant-factor argument of Supplement S2. -/
noncomputable section
namespace Img
variable {m : ℕ} {Θ X : Type} {δ C : ℝ}

def dot (x y : Vec m) : ℝ := ∑ j, x j * y j
def lenSq (x : Vec m) := ∑ j, x j ^ 2
def len (x : Vec m) := Real.sqrt (lenSq x)

/-- A per-photon certificate. The bounds contain no sample size or tolerance. -/
structure Readout (β : Θ → Vec m) (M : Model Θ) (B V : ℝ) where
  E : Experiment Θ
  valid : E.Valid
  access : Accessible M E
  f : E.X → Vec m
  bias : ∀ a, sqDist (mean (E.p a) f) (β a) ≤ B
  noise : ∀ a, variance (E.p a) f ≤ V

/-- Weighted random choice of setting, with the setting recorded. -/
abbrev mixture [Fintype X] (p : Θ → Fin m → X → ℝ) (π : Vec m) : Experiment Θ where
  X := Fin m × X
  p a z := π z.1 * p a z.1 z.2

def allocated (w : Fin m → Vec m) (offset : Vec m) (π : Vec m)
    (Y : Fin m → X → ℝ) (z : Fin m × X) : Vec m :=
  fun j => offset j + (w z.1 j * Y z.1 z.2) / π z.1

def allocation (w : Fin m → Vec m) (d : Vec m) : Vec m :=
  fun i => len (w i) * d i / (∑ j, len (w j) * d j)

def scaleRatio (δ : ℝ) (i : Fin m) := Real.sqrt (qScale δ m / scale δ (mode i))

/-- Step 2 after converting Chebyshev products to Legendre targets. -/
structure QuantumBank (D : Slit m) (δ C : ℝ) where
  X : Type
  [fin : Fintype X]
  p : D.Obj → Fin m → X → ℝ
  valid : ∀ a i, IsLaw (p a i)
  Y : Fin m → X → ℝ
  w : Fin m → Vec m
  offset : Vec m
  z : D.Obj → Vec m
  identity : ∀ a j, D.beta a j = offset j + ∑ i, w i j * z a i
  leading : ∀ i, 0 < len (w i)
  column : ∀ i, len (w i) ≤ C * ((gap i:ℝ)+1)^2
  access : Accessible D.joint (mixture p (allocation w (scaleRatio δ)))
  response : ∀ a i, |ev (p a i) (Y i) - z a i| ≤
    C * (δ / halfUp m) * (1/2:ℝ)^(halfUp m - mode i)
  moment : ∀ a i, ev (p a i) (fun x => Y i x ^ 2) ≤
    C / (qScale δ m * scale δ (mode i))

attribute [instance] QuantumBank.fin

/-- S:camest in an orthonormal basis of the weighted contrast space.
Z gives the one-photon features, shift includes the reference subtraction.
The remainder e is in target coordinates and u is in projection coordinates. -/
structure CameraFit (D : Slit m) (g : GramData m δ C) where
  valid : D.camera.Valid
  Z : D.camera.X → Vec m
  R : Square m
  shift : Vec m
  directional : ∀ a v, ev (D.camera.p a) (fun x => dot v (Z x) ^ 2) ≤ C * lenSq v
  hs : ∑ j, lenSq (R j) ≤ C * dRate δ g.r m
  tail : ∀ a, ∃ e u : Vec m,
    (∀ j, shift j + dot (R j) (mean (D.camera.p a) Z) - D.beta a j = e j + dot (R j) u) ∧
    lenSq e ≤ C * δ / m ∧ lenSq u ≤ C * m^2 * bigS δ (m+1)^2 / δ

def linearReadout (Z : X → Vec m) (R : Square m) (b : Vec m) (x : X) : Vec m :=
  fun j => b j + dot (R j) (Z x)

/-- Squared purification overlap and the restriction on any measurement. -/
structure PurifiedPair (β : Θ → Vec m) (M : Model Θ) (e : ℝ) where
  plus : Θ
  minus : Θ
  separation : (7/10:ℝ)^2 ≤ sqDist (β plus) (β minus)
  F : ℝ
  unit : 0 ≤ F ∧ F ≤ 1
  distance : 1-F ≤ e
  contraction : ∀ n E, E ∈ M n → E.Valid → tv (E.p plus) (E.p minus)^2 ≤ 1 - F^n

/-- S2 Step 7. v is the last inverse coordinate and J is the weighted
squared norm of the image before division by v. -/
structure CameraPair (D : Slit m) (g : GramData m δ C) where
  plus : D.Obj
  minus : D.Obj
  separation : (9/10:ℝ)^2 ≤ sqDist (D.beta plus) (D.beta minus)
  ac : Dominated (D.camera.p plus) (D.camera.p minus)
  v : ℝ
  pivot : 1 ≤ C * bigS δ m * |v|
  J : ℝ
  approx : J ≤ C * g.r^2
  floor : chiSq (D.camera.p plus) (D.camera.p minus) * v^2 ≤ C * J

structure SharpInputs (D : Slit m) (δ r C : ℝ) where
  gram : GramData m δ C
  radius_eq : gram.r = r
  bank : QuantumBank D δ C
  purif : PurifiedPair D.beta D.joint (C * qScale δ m ^ 2)
  fit : CameraFit D gram
  cameraPair : CameraPair D gram

/-- One family of constants works at every sufficiently large order and
every admissible width, including widths depending on the order. -/
def SlitHyp (D : (m : ℕ) → ℝ → Slit m) (r : ℕ → ℝ → ℝ) :=
  ∃ C : ℝ, 1 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ → Nonempty (SharpInputs (D m δ) δ (r m δ) C)

def RadiusRange (r : ℕ → ℝ → ℝ) :=
  ∃ C : ℝ, 1 ≤ C ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
    m / C ≤ r m δ ∧ r m δ ≤ C * m / Real.sqrt δ

def SharpLaw (D : (m : ℕ) → ℝ → Slit m) (r : ℕ → ℝ → ℝ) (τ : ℝ) :=
  UniformOrder (fun m δ => nQ (D m δ) τ) (fun m δ => qRate δ m) ∧
  UniformOrder (fun m δ => nD (D m δ) τ) (fun m δ => dRate δ (r m δ) m) ∧
  RadiusRange r

end Img
