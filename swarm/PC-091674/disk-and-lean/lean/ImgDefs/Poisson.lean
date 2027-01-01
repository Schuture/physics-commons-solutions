import ImgDefs.Detector
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Topology.Algebra.InfiniteSum.Real

noncomputable section
namespace Img

def poisson (r : ℝ) (n : ℕ) := Real.exp (-r) * (r^n / n.factorial)

/-- Countably supported readouts. The sum predicate includes convergence. -/
structure DiscreteLaw {X : Type} (p : X → ℝ) : Prop where
  nonneg : ∀ x, 0 ≤ p x
  mass : HasSum p 1

def totalVar {X : Type} (p q : X → ℝ) := (∑' x, |p x - q x|) / 2
def affinity {X : Type} (p q : X → ℝ) := ∑' x, Real.sqrt (p x) * Real.sqrt (q x)

def uniformRisk {X : Type} {m : ℕ} (p : X → ℝ) (g : X → Vec m) (a : Vec m) (R : ℝ) :=
  ∃ r ≤ R, HasSum (fun x => p x * sqDist (g x) a) r

/-- Each internal node records the two possible means of the next Poisson
count. The common history determines the next measurement. Each path
terminates. Depth may vary with observation. -/
inductive CounterTree where
  | stop
  | fire (u v : ℝ) (go : ℕ → CounterTree)

namespace CounterTree

def Hist : CounterTree → Type
  | stop => Unit
  | fire _ _ go => Σ i, Hist (go i)

def path : (T : CounterTree) → (ℝ → ℝ → ℝ) → T.Hist → ℝ
  | stop, _, _ => 1
  | fire u v go, r, ⟨i,h⟩ => poisson (r u v) i * path (go i) r h

/-- Pathwise budget for the sum of squared differences of root means. -/
def Budget : CounterTree → ℝ → Prop
  | stop, B => 0 ≤ B
  | fire u v go, B => 0 ≤ u ∧ 0 ≤ v ∧ ∀ i,
    Budget (go i) (B - (Real.sqrt u - Real.sqrt v)^2)

def left (T : CounterTree) := T.path (fun u _ => u)
def right (T : CounterTree) := T.path (fun _ v => v)
def tiltPath (T : CounterTree) := T.path (fun u v => Real.sqrt u * Real.sqrt v)

end CounterTree
end Img
