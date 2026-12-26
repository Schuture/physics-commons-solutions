import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic
import Mathlib.Basic.Real.Basic
open Finset LinearMap Module Matrix
open scoped BigOperators Matrix
namespace Pressure.Flow
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {V E : Type*} [Fintype V] [Fintype E] [DecidableEq V] [DecidableEq E]

/- Incidence of an arbitrary finite directed multigraph, including loops.
   A quotient by the edge pairs labels its unoriented connected components. -/
structure Graph (V E : Type*) where
  src : E → V
  dst : E → V

namespace Graph
variable (X : Graph V E)
def Adj (a b : V) : Prop := ∃ e, X.src e = a ∧ X.dst e = b
abbrev Component := Quot X.Adj

instance compFinite : Fintype X.Component := by
  classical
  exact Fintype.ofSurjective (Quot.mk X.Adj) Quot.mk_surjective

def label : V → X.Component := Quot.mk X.Adj

theorem label_surjective : Function.Surjective X.label := Quot.mk_surjective

theorem edge_same (e : E) : X.label (X.src e) = X.label (X.dst e) :=
  Quot.sound (r := X.Adj) ⟨e,rfl,rfl⟩

def cnt := Fintype.card X.Component

def grad : Matrix E V ℝ := fun e a =>
  (if X.src e = a then 1 else 0) - (if X.dst e = a then 1 else 0)

theorem pot (f : V → ℝ) (e : E) :
    X.grad.mulVecLin f e = f (X.src e) - f (X.dst e) := by
  simp [grad, mulVecLin_apply, mulVec, dotProduct, sub_mul, sum_sub_distrib, ite_mul]

theorem grad_eq_zero (f : V → ℝ) :
    f ∈ LinearMap.ker X.grad.mulVecLin ↔ ∀ e, f (X.src e) = f (X.dst e) := by
  rw [mem_ker, funext_iff]
  simp [pot,sub_eq_zero]

def potentials : (X.Component → ℝ) ≃ₗ[ℝ] LinearMap.ker X.grad.mulVecLin where
  toFun f := ⟨fun v => f (X.label v), (X.grad_eq_zero _).mpr fun e =>
      congrArg f (X.edge_same e)⟩
  invFun f := Quot.lift f.val (by
    rintro _ _ ⟨e,rfl,rfl⟩
    exact (X.grad_eq_zero _).mp f.property e)
  left_inv f := by
    funext c
    obtain ⟨v,rfl⟩ := X.label_surjective c
    rfl
  right_inv f := by rfl
  map_add' f g := rfl
  map_smul' c f := rfl

theorem grad_rank :
    X.grad.rank + X.cnt = Fintype.card V := by
  have h := X.grad.mulVecLin.finrank_range_add_finrank_ker
  rw [← X.potentials.finrank_eq, Module.finrank_pi, Module.finrank_pi] at h
  exact h

def cycle : Submodule ℝ (E → ℝ) := LinearMap.ker X.gradᵀ.mulVecLin

theorem cycle_dimension :
    finrank ℝ X.cycle + Fintype.card V = Fintype.card E + X.cnt := by
  have h := X.gradᵀ.mulVecLin.finrank_range_add_finrank_ker
  rw [Module.finrank_pi] at h
  change X.gradᵀ.rank + finrank ℝ X.cycle = _ at h
  rw [rank_transpose] at h
  have h' := X.grad_rank
  omega

def subgraph (H : Finset E) : Graph V H :=
  ⟨fun e => X.src e, fun e => X.dst e⟩

def observe (A : Finset E) : X.cycle →ₗ[ℝ] (↥A → ℝ) where
  toFun x := fun e => x.val e
  map_add' x y := rfl
  map_smul' c x := rfl

def rankAt (A : Finset E) := finrank ℝ (LinearMap.range (X.observe A))
def nullAt (A : Finset E) := LinearMap.ker (X.observe A)

lemma null_iff (A : Finset E) (f : X.cycle) :
    f ∈ X.nullAt A ↔ ∀ e ∈ A, f.val e = 0 := by
  rw [nullAt, mem_ker, funext_iff]
  simp [observe]

def extend (H : Finset E) (f : H → ℝ) (e : E) :=
  if h : e ∈ H then f ⟨e,h⟩ else 0

theorem div_extend (H : Finset E) (f : H → ℝ) :
    X.gradᵀ.mulVecLin (extend H f) = (X.subgraph H).gradᵀ.mulVecLin f := by
  funext v
  simp only [Matrix.mulVecLin_apply, Matrix.mulVec, dotProduct, Matrix.transpose_apply]
  rw [← Finset.sum_subset (subset_univ H)
    (fun e _ h => show X.grad e v * extend H f e = 0 by simp [extend, h])]
  rw [sum_subtype H (p := fun e => e ∈ H) (fun _ => Iff.rfl)]
  apply sum_congr rfl
  intro e _
  rw [extend, dif_pos e.property]
  rfl



def putBack (A : Finset E) (f : (X.subgraph Aᶜ).cycle) : X.nullAt A := by
  refine ⟨⟨extend Aᶜ f.val, ?_⟩, ?_⟩
  · rw [cycle, mem_ker, div_extend]
    exact f.property
  · rw [null_iff]
    intro e he
    exact dif_neg (show e ∉ Aᶜ by simp [he])

def readOff (A : Finset E) (f : X.nullAt A) : (X.subgraph Aᶜ).cycle := by
  refine ⟨fun e => f.val.val e, ?_⟩
  rw [cycle, mem_ker, ← div_extend]
  have he : extend Aᶜ (fun e => f.val.val e) = f.val.val := by
    funext e
    rw [extend]
    split
    · rfl
    · rename_i h
      exact ((X.null_iff A f.val).mp f.property e (by simpa using h)).symm
  rw [he]
  exact f.val.property

def deletion (A : Finset E) : (X.subgraph Aᶜ).cycle ≃ₗ[ℝ] X.nullAt A where
  toFun := X.putBack A
  invFun := X.readOff A
  left_inv f := by
    apply Subtype.ext
    funext e
    change extend Aᶜ f.val e = f.val e
    rw [extend, dif_pos e.property]
  right_inv f := by
    apply Subtype.ext
    apply Subtype.ext
    funext e
    change extend Aᶜ (fun e => f.val.val e) e = f.val.val e
    rw [extend]
    split
    · rfl
    · rename_i h
      exact ((X.null_iff A f.val).mp f.property e (by simpa using h)).symm
  map_add' f g := by
    apply Subtype.ext
    apply Subtype.ext
    funext e
    change extend Aᶜ (f.val+g.val) e = extend Aᶜ f.val e + extend Aᶜ g.val e
    by_cases h : e ∈ Aᶜ <;> simp [extend,h]
  map_smul' c f := by
    apply Subtype.ext
    apply Subtype.ext
    funext e
    change extend Aᶜ (c • f.val) e = c • extend Aᶜ f.val e
    by_cases h : e ∈ Aᶜ <;> simp [extend,h]

/-- Formula (D4), allowing disconnected graphs. -/
theorem edge_rank (A : Finset E) :
    X.rankAt A + (X.subgraph Aᶜ).cnt = A.card + X.cnt := by
  have h := (X.observe A).finrank_range_add_finrank_ker
  change X.rankAt A + finrank ℝ (X.nullAt A) = finrank ℝ X.cycle at h
  rw [← (X.deletion A).finrank_eq] at h
  have h₁ := X.cycle_dimension
  have h₂ := (X.subgraph Aᶜ).cycle_dimension
  rw [Fintype.card_coe, card_compl] at h₂
  have h₃ := card_le_univ A
  omega

#print axioms Pressure.Flow.Graph.edge_rank
end Graph
end
end Pressure.Flow

