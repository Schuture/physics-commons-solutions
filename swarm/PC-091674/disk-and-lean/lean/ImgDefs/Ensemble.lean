import ImgDefs.Purification

/-! Finite quantum states given by columns of a purification. A readout
resolves some output indices and sums over the remaining indices. -/
noncomputable section
namespace Img
open scoped ComplexConjugate
variable {I J K L R X U : Type}

abbrev Columns (I J : Type) := I → J → ℂ
abbrev Device (I X U : Type) := X → U → I → ℂ

def densityMatrix [Fintype J] (V : Columns I J) (i k : I) :=
  ∑ j, V i j * conj (V k j)

def energy [Fintype I] [Fintype J] (V : Columns I J) : ℝ :=
  ∑ i, ∑ j, ‖V i j‖ ^ 2

def joinColumns (A : Columns I J) (B : Columns I K) : Columns I (J ⊕ K) :=
  fun i => Sum.elim (A i) (B i)

def tensorColumns (n : ℕ) (A : Columns I J) : Columns (Fin n → I) (Fin n → J) :=
  fun i j => ∏ k, A (i k) (j k)

/-- Kraus operators of the effects, stacked into one isometry. -/
def IsDevice [Fintype X] [Fintype U] [DecidableEq I] (D : Device I X U) :=
  ∀ i k, ∑ x, ∑ u, D x u i * conj (D x u k) = if i=k then 1 else 0

def acted [Fintype I] (D : Device I X U) (V : Columns I J) (x : X) : Columns U J :=
  fun u j => ∑ i, D x u i * V i j

def output [Fintype I] [Fintype J] [Fintype U] (D : Device I X U)
    (V : Columns I J) (x : X) := energy (acted D V x)

/-- A residual version of THEORY (8). Expanding and cancelling gives
AA* − VV* = VY* + YV* + RR* − LL*. -/
def OneSided [Fintype J] [Fintype K] [Fintype L] [Fintype R] (A : Columns I J)
    (V Y : Columns I K) (P : Columns I L) (Q : Columns I R) :=
  densityMatrix (joinColumns (joinColumns A Y) P) =
    densityMatrix (joinColumns (V+Y) Q)

/-- A finite optical witness for two readout laws. The cost concerns
one copy, before the arbitrary joint measurement. -/
def FactorTest {X : Type} [Fintype X] (p q : X → ℝ) (n : ℕ) (e : ℝ) :=
  ∃ (i j k l r u : ℕ) (A : Columns (Fin i) (Fin j)) (V Y : Columns (Fin i) (Fin k))
    (P : Columns (Fin i) (Fin l)) (Q : Columns (Fin i) (Fin r))
    (D : Device (Fin n → Fin i) X (Fin u)),
    energy A = 1 ∧ energy V = 1 ∧ OneSided A V Y P Q ∧
    energy Y + energy P + energy Q ≤ e ∧ IsDevice D ∧
    p = output D (tensorColumns n A) ∧ q = output D (tensorColumns n V)

end Img
