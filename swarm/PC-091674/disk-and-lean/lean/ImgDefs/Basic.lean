import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Basic.ENNReal.Real
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Finite readouts. An object type need not be finite. In particular it can
index an entire class of probability densities. Indices of target vectors
are zero based: slot j has polynomial degree j+1. -/
noncomputable section
namespace Img

abbrev Vec (m : ℕ) := Fin m → ℝ

def sqDist {m : ℕ} (a b : Vec m) : ℝ := ∑ j, (a j - b j) ^ 2

variable {X Θ : Type} {m : ℕ}

/-- Product density relative to counting measure, including the empty sample. -/
def tensor (p : X → ℝ) (n : ℕ) (x : Fin n → X) : ℝ := ∏ i, p (x i)

def average (f : X → Vec m) (n : ℕ) (x : Fin n → X) : Vec m :=
  fun j => (∑ i, f (x i) j) / n

variable [Fintype X]

structure IsLaw (p : X → ℝ) : Prop where
  nonneg : ∀ x, 0 ≤ p x
  mass : ∑ x, p x = 1

def ev (p f : X → ℝ) : ℝ := ∑ x, p x * f x

def mean (p : X → ℝ) (f : X → Vec m) : Vec m := fun j => ev p (fun x => f x j)

def risk (p : X → ℝ) (f : X → Vec m) (b : Vec m) : ℝ :=
  ev p (fun x => sqDist (f x) b)

/-- Trace of the covariance. -/
def variance (p : X → ℝ) (f : X → Vec m) : ℝ := risk p f (mean p f)

def tv (p q : X → ℝ) : ℝ := (∑ x, |p x - q x|) / 2

/-- Used with p absolutely continuous with respect to q. -/
def chiSq (p q : X → ℝ) : ℝ := ∑ x, (p x - q x) ^ 2 / q x

/-- Absolute continuity on a finite set. -/
def Dominated (p q : X → ℝ) : Prop := ∀ x, q x = 0 → p x = 0

/-- A data channel. Normalization is required by the success predicate. -/
structure Experiment (Θ : Type) where
  X : Type
  [fin : Fintype X]
  p : Θ → X → ℝ

attribute [instance] Experiment.fin

def Experiment.Valid (E : Experiment Θ) := ∀ a, IsLaw (E.p a)

def repeatExp (E : Experiment Θ) (n : ℕ) : Experiment Θ where
  X := Fin n → E.X
  p a := tensor (E.p a) n

/-- All available experiments at each budget. No independence restriction
on a joint measurement's output. -/
abbrev Model (Θ : Type) := ℕ → Set (Experiment Θ)

def repeated (E : Experiment Θ) : Model Θ := fun n => {repeatExp E n}

def Accessible (M : Model Θ) (E : Experiment Θ) : Prop :=
  ∀ n, repeatExp E n ∈ M n

def worst (β : Θ → Vec m) (E : Experiment Θ) (g : E.X → Vec m) : ENNReal :=
  ⨆ a, ENNReal.ofReal (risk (E.p a) g (β a))

def succeeds (β : Θ → Vec m) (M : Model Θ) (τ : ℝ) (n : ℕ) : Prop :=
  ∃ E ∈ M n, E.Valid ∧ ∃ g : E.X → Vec m, worst β E g ≤ ENNReal.ofReal (τ ^ 2)

/-- Least feasible natural budget. Used with a proof of attainability.
As with Nat.sInf the value on the empty feasible set is a sentinel 0. -/
def photons (β : Θ → Vec m) (M : Model Θ) (τ : ℝ) : ℕ :=
  sInf {n | succeeds β M τ n}

/-- A slit instance, at one order and width. -/
structure Slit (m : ℕ) where
  Obj : Type
  beta : Obj → Vec m
  joint : Model Obj
  camera : Experiment Obj

def nQ (I : Slit m) (τ : ℝ) := photons I.beta I.joint τ
def nD (I : Slit m) (τ : ℝ) := photons I.beta (repeated I.camera) τ

def halfUp (m : ℕ) := (m+1)/2

def scale (c : ℝ) (j : ℕ) : ℝ := (c / 4) ^ j / (Nat.factorial j : ℝ)

def Width (δ : ℝ) := 0 < δ ∧ δ ≤ 1/4
def Tolerance (τ : ℝ) := 0 < τ ∧ τ ≤ 1/10

end Img
