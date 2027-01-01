import Physical
import QS.Proofs.JointBoozerAtlas
import QS.Defs.QuasisymmetricFilling
import Mathlib.RingTheory.Int.Basic

/-!
From normalized spatial BMN bounce tests on a dense set of surfaces
with no closed field line, to Rudolph's exact IsQuasisymmetricOn on
every level. HasJointCharts concerns just the two forms. It has no
single-phase or strength condition.
-/
open QS QS.JointBoozer Directions Set Function Topology
open scoped ContDiff
noncomputable section
namespace Drift

def DenseTests (V : Set E3) (B : E3 → E3) (s : E3 → ℝ) (I : Set ℝ) :=
  I ⊆ closure {t ∈ I | NoReturn (leaf V s t) B ∧ Ordinary (leaf V s t) B s}

variable {V : Set E3} {B : E3 → E3} {p s : E3 → ℝ} {I D : Set ℝ} {t : ℝ}

theorem radians {A : Plane → E3} (chart : IsJointChart (leaf V s t) B s A)
    {m n : ℤ} {b : ℝ → ℝ} (prim : IsCoprime m n) (sm : ContDiff ℝ ∞ b)
    (rep : Periodic b 1) (eq : ∀ x : Plane, strength B A x = b (m*x.1 + n*x.2)) :
    IsQuasisymmetricOn (leaf V s t) B s := by
  refine ⟨A,m,-n,fun u => b (turn⁻¹ * u),chart,?_,?_,?_,?_⟩
  · simpa only [Int.natAbs_neg] using Int.isCoprime_iff_nat_coprime.mp prim
  · exact sm.comp (show ContDiff ℝ ∞ (fun u : ℝ => turn⁻¹ * u) by fun_prop)
  · intro u
    change b (turn⁻¹ * (u+turn)) = b (turn⁻¹*u)
    rw [mul_add,inv_mul_cancel₀ turn_ne,rep]
  · intro u
    have iden := eq (turn⁻¹ • u)
    rw [strength,point,smul_inv_smul₀ turn_ne] at iden
    rw [iden]
    congr 1
    simp only [Int.cast_neg,Prod.smul_fst,Prod.smul_snd,smul_eq_mul]
    ring

theorem dense_local (tests : DenseTests V B s I) (sub : D ⊆ I) (op : IsOpen D) :
    Dense {y : D | NoReturn (leaf V s y.val) B ∧ Ordinary (leaf V s y.val) B s} := by
  intro y
  rw [mem_closure_iff_nhds]
  intro T nt
  have h := op.isOpenMap_subtype_val.image_mem_nhds nt
  obtain ⟨_,⟨z,hz,rfl⟩,_,both⟩ := mem_closure_iff_nhds.mp (tests (sub y.property)) _ h
  exact ⟨z,hz,both⟩

theorem varies_continuously {A : ℝ → Plane → E3} (fam : IsJointFamily V B s D A)
    (frame : FrameHyp V B s) :
    Continuous (uncurry (fun y : D => strength B (A y.val))) := by
  have c : Continuous (fun z : D × Plane => (z.1.val, turn • z.2)) := by fun_prop
  have m (z : D × Plane) : (z.1.val, turn • z.2) ∈ D ×ˢ (univ : Set Plane) :=
    ⟨z.1.property,mem_univ _⟩
  have u := fam.smooth.continuousOn.comp_continuous c m
  have v (z : D × Plane) : A z.1.val (turn • z.2) ∈ V :=
    (chart_mem (fam.chart _ z.1.property) _).1
  exact (frame.field.continuousOn.comp_continuous u v).norm

theorem band (h : IsRegularBand V B p s I) (charts : HasJointCharts V B s I)
    (tests : DenseTests V B s I) :
    ∀ t ∈ I, IsQuasisymmetricOn (leaf V s t) B s := by
  intro t ht
  obtain ⟨D,dom,td,A,fam⟩ := local_family V B p s I h charts t ht
  let G := fun y : D => strength B (A y.val)
  have chart (y : D) := fam.chart _ y.property
  have frame := frameHyp_of_band h
  have sm (y : D) : ContDiff ℝ ∞ (G y) := strength_smooth frame (chart y)
  have rep (y : D) : Angles.Repeats (G y) := periods (chart y)
  have all := Angles.family (dense_local tests dom.1 dom.2.1) (varies_continuously fam frame)
    sm (fun y => (rep y).p) (fun y => (rep y).r)
    (fun y hy => ⟨_,_,conditions frame (chart y) h.equilibrium hy.1 hy.2⟩)
  obtain ⟨_,_,_,prim,smooth,per,eq⟩ := all ⟨t,td⟩
  exact radians (fam.chart _ td) prim smooth per eq

#print Drift.DenseTests
#print axioms Drift.radians
#print axioms Drift.band
#check Drift.band
end Drift
end
