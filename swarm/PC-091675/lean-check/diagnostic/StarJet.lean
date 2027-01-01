import StarPoly

/-! Evaluate finite prefixes eagerly. Each cache is proved to be the identity,
including on all arguments outside the prefix. -/
open QS QS.Cert QS.PressurePlace QS.PressurePlace.SeriesJet
open QS.ParticularAlg.Fast.Branch.Signed.StarSeries
namespace Diagnostic.Star
open Poly

structure Table (α : Type) where
  entries : List α
  fallback : ℕ → α

def tab {α : Type} (n : ℕ) (f : ℕ → α) : Table α :=
  ⟨(List.range n).map f, f⟩

def Table.read {α : Type} (t : Table α) (i : ℕ) : α :=
  if h : i < t.entries.length then t.entries[i] else t.fallback i

theorem tab_eq {α : Type} (n : ℕ) (f : ℕ → α) : (tab n f).read = f := by
  funext i
  unfold Table.read
  split
  · simp only [tab,List.getElem_map,List.getElem_range]
  · rfl

def constant (z : ℤ) : Jet :=
  fun n => bif Nat.beq n 0 then vconst z else Value.raw []
def sum (f : Jet) : ℕ → Value
  | 0 => Value.raw []
  | n+1 => vadd (sum f n) (f n)
def add (a b : Jet) : Jet := fun n => vadd (a n) (b n)
def neg (a : Jet) : Jet := fun n => vneg (a n)
def mul (a b : Jet) : Jet := fun n => sum (fun i => vmul (a i) (b (Nat.sub n i))) (Nat.succ n)
def scale (z : ℤ) (a : Jet) : Jet := fun n => vmul (vconst z) (a n)
def euler (a : Jet) : Jet := fun n => vmul (vconst (Int.ofNat n)) (a n)

theorem constant_eq : constant = SeriesJet.const := by unfold constant; rw [vconst_eq]; rfl
theorem sum_eq : sum = SeriesJet.sum := by
  funext f n
  induction n with
  | zero => rfl
  | succ n ih => rw [sum, vadd_eq, ih]; rfl
theorem add_eq : add = SeriesJet.add := by unfold add; rw [vadd_eq]; rfl
theorem neg_eq : neg = SeriesJet.neg := by unfold neg; rw [vneg_eq]; rfl
theorem mul_eq : mul = SeriesJet.mul := by unfold mul; rw [vmul_eq,sum_eq]; rfl
theorem scale_eq : scale = SeriesJet.scale := by unfold scale; rw [vmul_eq,vconst_eq]; rfl
theorem euler_eq : euler = SeriesJet.euler := by unfold euler; rw [vmul_eq,vconst_eq]; rfl

def subst (n : ℕ) (u : ℕ → Jet) : Formula → Table Value
  | .c z => tab n (constant z)
  | .x i => tab n (u i)
  | .add a b => tab n (add (subst n u a).read (subst n u b).read)
  | .mul a b => tab n (mul (subst n u a).read (subst n u b).read)

theorem subst_eq (n : ℕ) (u : ℕ → Jet) (f : Formula) :
    (subst n u f).read = SeriesJet.subst u f := by
  induction f <;> simp only [subst, tab_eq, add_eq, mul_eq, constant_eq, SeriesJet.subst, *]

def all (p : ℕ → Bool) : ℕ → Bool
  | 0 => true
  | n+1 => all p n && p n

theorem all_eq : all = Compute.all := by
  funext p n
  induction n with
  | zero => rfl
  | succ n ih => rw [all, ih]; rfl

end Diagnostic.Star
