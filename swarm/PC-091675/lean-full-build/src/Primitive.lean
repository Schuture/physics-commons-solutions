import Mathlib.Topology.Algebra.Order.ArchimedeanDiscrete
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.Algebra.Ring.Periodic
import Mathlib.RingTheory.Coprime.Basic
import Mathlib.Tactic.Ring

/-!
If a continuous nonconstant function on the real line has two periods,
their integer span is cyclic. Choosing a generator of the span, not
necessarily the least period of the function, gives a primitive pair.
-/
open Function Set
noncomputable section
namespace Directions

def span (a b : ℝ) : AddSubgroup ℝ where
  carrier := {x | ∃ i j : ℤ, (i:ℝ)*a + (j:ℝ)*b = x}
  zero_mem' := ⟨0,0,by simp⟩
  add_mem' := by
    rintro x y ⟨i,j,rfl⟩ ⟨k,l,rfl⟩
    exact ⟨i+k,j+l,by push_cast; ring⟩
  neg_mem' := by
    rintro x ⟨i,j,rfl⟩
    exact ⟨-i,-j,by push_cast; ring⟩

theorem integer_pair {g : ℝ → ℝ} {a b : ℝ}
    (ct : Continuous g) (ne : ∃ x y, g x ≠ g y)
    (ha : Periodic g a) (hb : Periodic g b) (nz : a ≠ 0 ∨ b ≠ 0) :
    ∃ (m n : ℤ) (c : ℝ), IsCoprime m n ∧ Periodic g c ∧
      (m:ℝ)*c = a ∧ (n:ℝ)*c = b := by
  have per (u : ℝ) (hu : u ∈ span a b) : Periodic g u := by
    obtain ⟨i,j,rfl⟩ := hu
    simpa only [zsmul_eq_mul] using (ha.zsmul i).add_period (hb.zsmul j)
  have nd : ¬ Dense (span a b : Set ℝ) := by
    intro dense
    have sub : (span a b : Set ℝ) ⊆ {u | g u = g 0} := by
      intro t ht
      simpa only [mem_ofPred_eq, zero_add] using per t ht 0
    have eq (x : ℝ) : g x = g 0 :=
      closure_minimal sub (isClosed_eq ct continuous_const) (dense x)
    obtain ⟨x,y,h⟩ := ne
    exact h ((eq x).trans (eq y).symm)
  obtain ⟨c,hc⟩ := (AddSubgroup.isAddCyclic_iff_exists_zmultiples_eq (span a b)).mp
    ((span a b).dense_or_isCyclic.resolve_left nd)
  have ca (u : ℝ) (hu : u ∈ span a b) : ∃ i : ℤ, (i:ℝ)*c = u := by
    rw [← hc] at hu
    obtain ⟨i,hi⟩ := AddSubgroup.mem_zmultiples_iff.mp hu
    exact ⟨i,by simpa only [zsmul_eq_mul] using hi⟩
  obtain ⟨m,hm⟩ := ca a ⟨1,0,by simp⟩
  obtain ⟨n,hn⟩ := ca b ⟨0,1,by simp⟩
  have cn : c ≠ 0 := by
    intro eq
    rw [eq, mul_zero] at hm hn
    exact nz.elim (fun h => h hm.symm) (fun h => h hn.symm)
  have mem : c ∈ span a b := by rw [← hc]; exact AddSubgroup.mem_zmultiples c
  refine ⟨m,n,c,?_,per c mem,hm,hn⟩
  obtain ⟨i,j,e⟩ := mem
  refine ⟨i,j,?_⟩
  have eq : (i:ℝ)*m + (j:ℝ)*n = 1 := by
    apply mul_right_cancel₀ cn
    rw [add_mul, mul_assoc, mul_assoc (j:ℝ), hm, hn, one_mul]
    exact e
  exact_mod_cast eq

#print axioms Directions.integer_pair
#check Directions.integer_pair
end Directions
end
