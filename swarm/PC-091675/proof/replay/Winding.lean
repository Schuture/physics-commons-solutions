import Torus
import Mathlib.Topology.Instances.AddCircle.Real
import Mathlib.Topology.Algebra.Group.SubmonoidClosure

/-! A nonresonant winding comes arbitrarily late to any neighborhood.
Use the first angular coordinate as a return section. -/
open Set Topology Function Directions
noncomputable section
namespace Angles
def step (X : Plane) (t : ℝ) := q (t • X)

theorem shift (X : Plane) (a T : ℝ) (n : ℕ) :
    step X (a + n • T) = step X a + n • step X T := by
  unfold step
  rw [add_smul,smul_assoc,q_add,q_nsmul]

variable {X : Plane} (hx : IrrationalWinding X)
include hx

theorem no_period {t : ℝ} (ht : t ≠ 0) : step X t ≠ 0 := by
  have pos (u : ℝ) (hu : 0 < u) (h : step X u = 0) : False := by
    obtain ⟨a,b,e⟩ := lattice h
    exact hx u hu a b e
  intro e
  rcases lt_or_gt_of_ne ht with h|h
  · apply pos (-t) (neg_pos.mpr h)
    rw [step,neg_smul,q_neg,←step,e,neg_zero]
  exact pos t h e

theorem nonzero : X.1 ≠ 0 := by
  intro zero
  by_cases h : X.2 = 0
  · exact hx 1 one_pos 0 0 (by ext <;> simp [h,zero])
  have e : X.2⁻¹ • X = e₂ := by
    ext <;> simp [e₂,zero,inv_mul_cancel₀ h]
  apply no_period hx (inv_ne_zero h)
  rw [step,e]
  exact Prod.ext rfl (AddCircle.coe_period _)

theorem forward : ∃ T : ℝ, 0 < T ∧ (step X T).1 = 0 := by
  have h : X.1⁻¹ ≠ 0 := inv_ne_zero (nonzero hx)
  have e : (step X (X.1⁻¹)).1 = 0 := by
    change ((X.1⁻¹ * X.1 : ℝ) : Circle) = 0
    rw [inv_mul_cancel₀ (nonzero hx)]
    exact AddCircle.coe_period _
  rcases lt_or_gt_of_ne h with p|p
  · refine ⟨-X.1⁻¹, neg_pos.mpr p, ?_⟩
    change (q ((-X.1⁻¹) • X)).1 = 0
    rw [neg_smul,q_neg,Prod.fst_neg,←step,e,neg_zero]
  exact ⟨_,p,e⟩

theorem dense_steps {T : ℝ} (pos : 0 < T) (eq : (step X T).1 = 0) :
    DenseRange (fun n : ℕ => n • (step X T).2) := by
  apply denseRange_zsmul_iff_nsmul.mp
  apply AddCircle.denseRange_zsmul_iff.mpr
  by_contra ne
  let n := addOrderOf (step X T).2
  have hp : 0 < n • T := nsmul_pos pos ne
  apply no_period hx hp.ne'
  have two : n • (step X T).2 = 0 := addOrderOf_nsmul_eq_zero _
  have vanish : n • step X T = 0 := Prod.ext (by simp [eq]) two
  have s := shift X 0 T n
  rw [zero_add,vanish,add_zero] at s
  simpa [step] using s

theorem reach (z w : Torus) (U : Set Torus) (hu : U ∈ 𝓝 w) (r : ℝ) :
    ∃ t > r, z + q (t • X) ∈ U := by
  obtain ⟨T, hp, h0⟩ := forward hx
  obtain ⟨v,hv⟩ := QuotientAddGroup.mk_surjective (w.1-z.1)
  let a := v / X.1
  have first : (step X a).1 = w.1-z.1 := by
    change ((v/X.1 * X.1 : ℝ) : Circle) = _
    rw [div_mul_cancel₀ _ (nonzero hx)]
    exact hv
  obtain ⟨k,hk⟩ := exists_lt_nsmul hp (r-a)
  let b := a + k • T
  have after : r < b := by unfold b; linarith
  let u := z + step X b
  have uf : u.1 = w.1 := by
    simp only [u,b,shift,Prod.fst_add,Prod.smul_fst,first,h0,smul_zero,add_zero,
      add_sub_cancel]
  let H (s : Circle) : Torus := (w.1, u.2 + s)
  have c : Continuous H := by unfold H; fun_prop
  have e : H (w.2 - u.2) = w := by simp [H]
  have h : H ⁻¹' U ∈ 𝓝 (w.2-u.2) := c.continuousAt (by rw [e]; exact hu)
  obtain ⟨s,mem,n,rfl⟩ := mem_closure_iff_nhds.mp (dense_steps hx hp h0 (w.2-u.2)) _ h
  refine ⟨b + n • T, after.trans_le (le_add_of_nonneg_right (nsmul_nonneg hp.le n)), ?_⟩
  change z + step X (b + n • T) ∈ U
  rw [shift,←add_assoc]
  change u + n • step X T ∈ U
  have iden : u + n • step X T = H (n • (step X T).2) := by
    ext <;> simp [uf,h0,H]
  rw [iden]
  exact mem

theorem reverse : IrrationalWinding (-X) := by
  intro t ht a b eq
  apply hx t ht (-a) (-b)
  have h := congrArg Neg.neg eq
  simp only [smul_neg,neg_neg] at h
  simp only [Int.cast_neg]
  exact h

theorem before (z w : Torus) (U : Set Torus) (hu : U ∈ 𝓝 w) :
    ∃ t < (0:ℝ), z + q (t • X) ∈ U := by
  obtain ⟨t,p,h⟩ := reach (reverse hx) z w U hu 0
  exact ⟨-t,neg_lt_zero.mpr p,by simpa only [smul_neg,neg_smul] using h⟩

#print axioms Angles.reach
#print axioms Angles.before
#check Angles.reach
end Angles
end
