import ImgDefs.Inverse
import ImgDefs.Ports

noncomputable section
namespace Img
variable {m : ℕ} {Θ X : Type}

def scaled (δ : ℝ) (t : Vec m) : Vec m := fun i => scale δ (mode i) * t i

def combine (T : Fin m → Vec m) (b z : Vec m) : Vec m :=
  fun j => b j + ∑ i, T i j * z i

/-- T stores columns of the conversion, indexed first by Chebyshev degree. -/
structure Conversion (m : ℕ) (C : ℝ) where
  T : Fin m → Vec m
  b : Vec m
  columns : ∀ i, len (T i) ≤ C * ((gap i:ℝ) + 1)^2

structure Electronics (m : ℕ) where
  G : Square m
  baseline : Vec m
  rows : ∀ i, ∑ j, |G i j - (if i=j then 1 else 0)| < 71/100
  parity : IsParity G

def decode (δ : ℝ) {C : ℝ} (T : Conversion m C) (A : Square m) (z : Vec m) :=
  combine T.T T.b (fun i => act A z i / scale δ (mode i))

def portEstimate (δ : ℝ) {C : ℝ} (T : Conversion m C) (G : Electronics m)
    (A : Square m) (Y : X → Vec m) (x : X) :=
  decode δ T A (Y x - G.baseline)

/-- Scalar calibration inequalities after averaging over the object. -/
structure Calibrated (β : Θ → Vec m) (E : Experiment Θ) (Y : E.X → Vec m)
    (δ C B V : ℝ) where
  conv : Conversion m C
  net : Electronics m
  t : Θ → Vec m
  target : ∀ a, β a = combine conv.T conv.b (t a)
  residual : ∀ a i, |(mean (E.p a) Y - net.baseline) i - act net.G (scaled δ (t a)) i| ≤
    B * omitted δ i
  raw : ∀ a i, ev (E.p a) (fun x => Y x i ^ 2) ≤ V

end Img
