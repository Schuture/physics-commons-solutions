import ImgDefs.Noise
import ImgDefs.Power

noncomputable section
namespace Img

/-- Optical witnesses for (S:program). Separate shot-noise and band
lower bounds and one feasible construction for the upper bound. -/
structure ProgramBounds (P : Program) (m : ℕ) (δ z C : ℝ) : Prop where
  shot : ∀ a, 1 ≤ C*qScale δ m * P.shot a
  band : ∀ a, Real.sqrt (m*z) ≤
    C*((1+(depth δ z m:ℝ))*bigS δ m) * objective P z a
  design : ∃ a, P.shot a ≤ C*programScale δ z m ∧
    Real.sqrt z * P.op a ≤ C*programScale δ z m

def noisyUpper (C τ : ℝ) := 8*C^2/τ^2 + C^2
def noisyLower (C : ℝ) := 1/(16*C^2)

def NoisyLaw (N : ℕ) (P : Program) (m : ℕ) (δ z η C τ : ℝ) :=
  Between (noisyLower C) (noisyUpper C τ) (η*N) (optimum P z ^ 2) ∧
  Between (1/(2*C)) C (optimum P z) (programScale δ z m) ∧
  Between (noisyLower C/(16*C^2)) (noisyUpper C τ*(2*C^2)) (η*N) (noiseRate δ z m)

variable {m : ℕ} {Θ Λ : Type}

/-- Common part of the three upper constructions. The known offset
includes subtraction of the mean of the stray light when appropriate. -/
structure NoiseBank (β : Θ → Vec m) (C T : ℝ) where
  X : Type
  [fin : Fintype X]
  p : Θ → Fin m → X → ℝ
  valid : ∀ a i, IsLaw (p a i)
  Y : Fin m → X → ℝ
  w : Fin m → Vec m
  offset : Vec m
  d : Vec m
  pw : ∀ i, 0 < len (w i)
  pd : ∀ i, 0 < d i
  cost : ∑ i, len (w i) * d i ≤ C*T
  bias : ∀ a, sqDist (fun j => offset j + ∑ i, w i j * ev (p a i) (Y i)) (β a) ≤ C/m

attribute [instance] NoiseBank.fin

def robust (β : Θ → Vec m) (M : Λ → Model Θ) (τ : ℝ) (n : ℕ) :=
  ∀ l, succeeds β (M l) τ n

def knownCount (β : Θ → Vec m) (M : Λ → Model Θ) (τ : ℝ) :=
  sInf {n | robust β M τ n}

/-- Known optical law l, adversarial within the specified class. -/
structure KnownInputs (β : Θ → Vec m) (M : Λ → Model Θ) (C T η : ℝ) where
  bank : Λ → NoiseBank β C T
  moment : ∀ l a i, ev ((bank l).p a i) (fun x => (bank l).Y i x^2) ≤
    (4/η)*(bank l).d i^2
  access : ∀ l, Accessible (M l)
    (mixture (bank l).p (allocation (bank l).w (bank l).d))
  worstLaw : Λ
  plus : Θ
  minus : Θ
  gap : (7/10:ℝ)^2 ≤ sqDist (β plus) (β minus)
  distance : ∀ n E, E ∈ M worstLaw n → E.Valid →
    tv (E.p plus) (E.p minus) ≤ C * (η*n/T^2 + Real.sqrt (η*n/T^2))

/-- Full count records, allowing an infinite set of records. -/
structure CountExp (Θ : Type) where
  X : Type
  p : Θ → X → ℝ

def CountExp.Valid (E : CountExp Θ) := ∀ a, DiscreteLaw (E.p a)

abbrev CountModel (Θ : Type) := ℕ → Set (CountExp Θ)

def countSuccess (β : Θ → Vec m) (M : CountModel Θ) (τ : ℝ) (n : ℕ) :=
  ∃ E ∈ M n, E.Valid ∧ ∃ g : E.X → Vec m, ∀ a, uniformRisk (E.p a) g (β a) (τ^2)

def darkCount (β : Θ → Vec m) (M : CountModel Θ) (τ : ℝ) :=
  sInf {n | countSuccess β M τ n}

/-- Independent counts in each active setting and port. N is detected
exposure and π splits the exposure before the dark processes. -/
abbrev Arrays {I : Type} (Y : I → Type) := (Σ i, Y i) → ℕ

abbrev countArray {Y : Fin m → Type} [∀ i, Fintype (Y i)]
    (p : Θ → (i : Fin m) → Y i → ℝ) (π : Vec m) (N z : ℝ) : CountExp Θ where
  X := Arrays Y
  p a k := ∏ y : Σ i, Y i, poisson (N*π y.1*(p a y.1 y.2+z)) (k y)

def countDecode {Y : Fin m → Type} [∀ i, Fintype (Y i)]
    (f : (i : Fin m) → Y i → ℝ) (w : Fin m → Vec m) (b π : Vec m)
    (N z : ℝ) (k : Arrays Y) : Vec m :=
  fun j => b j + ∑ y : Σ i, Y i, (w y.1 j * f y.1 y.2 / (N*π y.1)) *
    (k y - N*π y.1*z)

/-- The optimality statement is for physical protocols with full history.
Against the two specified inputs their probabilities are represented by
a tree, allowing the protocol to react to previously observed counts. -/
structure DarkInputs (β : Θ → Vec m) (M : CountModel Θ) (C T z η : ℝ) where
  bank : NoiseBank β C T
  bound : Vec m
  pos : ∀ i, 0 < bound i
  peak : ∀ i x, |bank.Y i x| ≤ bound i
  moment : ∀ a i, ev (bank.p a i) (fun x => bank.Y i x^2) + z*bound i^2 ≤ bank.d i^2
  access : ∀ n (k : Fin m → ℕ) (K : (i : Fin m) → bank.X → Levels (k i) → ℝ),
    (∀ i x, IsLaw (K i x)) →
    countArray (fun a i => route (bank.p a i) (K i)) (allocation bank.w bank.d) (η*n) z ∈ M n
  plus : Θ
  minus : Θ
  gap : (7/10:ℝ)^2 ≤ sqDist (β plus) (β minus)
  budget : ∀ n E, E ∈ M n → E.Valid → ∃ U : CounterTree, U.Budget (C*η*n/T^2) ∧
    ∃ e : E.X ≃ U.Hist, E.p plus = U.left ∘ e ∧ E.p minus = U.right ∘ e

end Img
