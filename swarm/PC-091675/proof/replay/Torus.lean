import Angular
import Mathlib.Topology.Instances.AddCircle.DenseSubgroup
import Mathlib.Topology.Algebra.Group.Quotient

/-!
A concrete torus of two angles measured in turns. Descend functions
on the plane by periodicity and pull back neighborhoods of a point
by inverting the 2 by 2 matrix of the two vector fields.
-/
open Set Topology Function Directions
noncomputable section
namespace Angles
abbrev Circle := AddCircle (1:ℝ)
abbrev Torus := Circle × Circle

def q (x : Plane) : Torus := (x.1,x.2)
theorem q_surj : Surjective q := by
  rintro ⟨a,b⟩
  obtain ⟨u,rfl⟩ := QuotientAddGroup.mk_surjective a
  obtain ⟨v,rfl⟩ := QuotientAddGroup.mk_surjective b
  exact ⟨(u,v), rfl⟩

theorem cq : Continuous q :=
  ((AddCircle.continuous_mk' (1:ℝ)).comp continuous_fst).prodMk
    ((AddCircle.continuous_mk' (1:ℝ)).comp continuous_snd)
theorem oq : IsOpenMap q := by
  have h : IsOpenMap (fun x : ℝ => (x : Circle)) := QuotientAddGroup.isOpenMap_coe
  exact h.prodMap h
@[simp] theorem q_add (x y : Plane) : q (x+y) = q x + q y := rfl
@[simp] theorem q_sub (x y : Plane) : q (x-y) = q x - q y := rfl
@[simp] theorem q_neg (x : Plane) : q (-x) = -q x := rfl
@[simp] theorem q_zero : q 0 = 0 := rfl
theorem q_nsmul (n : ℕ) (x : Plane) : q (n • x) = n • q x := rfl
theorem q1 : Periodic q e₁ := by
  intro x
  have h : q e₁ = 0 := Prod.ext (AddCircle.coe_period _) rfl
  rw [q_add,h,add_zero]
theorem q2 : Periodic q e₂ := by
  intro x
  have h : q e₂ = 0 := Prod.ext rfl (AddCircle.coe_period _)
  rw [q_add,h,add_zero]

theorem lattice {x : Plane} (h : q x = 0) : ∃ m n : ℤ, x = ((m:ℝ),(n:ℝ)) := by
  obtain ⟨m,e⟩ := (AddCircle.coe_eq_zero_iff (1:ℝ) (x := x.1)).mp (congrArg Prod.fst h)
  obtain ⟨n,d⟩ := (AddCircle.coe_eq_zero_iff (1:ℝ) (x := x.2)).mp (congrArg Prod.snd h)
  simp only [zsmul_eq_mul,mul_one] at e d
  exact ⟨m,n,Prod.ext e.symm d.symm⟩

def down (f : Plane → ℝ) : Torus → ℝ := f ∘ surjInv q_surj
structure Repeats (f : Plane → ℝ) : Prop where
  p : Periodic f e₁
  r : Periodic f e₂
variable {f : Plane → ℝ}
theorem Repeats.same (h : Repeats f) {x y : Plane} (eq : q x = q y) : f x = f y := by
  obtain ⟨m,n,e⟩ := lattice (x := x - y) (by rw [q_sub,eq,sub_self])
  have decomp : x-y = m • e₁ + n • e₂ := by
    rw [e]
    ext <;> simp [e₁,e₂,zsmul_eq_mul]
  have per : Periodic f (x-y) := decomp.symm ▸ (h.p.zsmul m).add_period (h.r.zsmul n)
  simpa only [add_sub_cancel] using per y

theorem Repeats.at_q (h : Repeats f) (x : Plane) : down f (q x) = f x :=
  h.same (surjInv_eq q_surj (q x))

theorem Repeats.cont (h : Repeats f) (ct : Continuous f) : Continuous (down f) := by
  rw [(oq.isQuotientMap cq q_surj).continuous_iff]
  simpa only [comp_def,h.at_q] using ct

/-- Independence with no orientation convention. -/
def Independent (X Y : Plane) := X.1*Y.2 - X.2*Y.1 ≠ 0

theorem box {X Y : Plane} (ind : Independent X Y) (z : Torus) (I J : Set ℝ)
    (u : I ∈ 𝓝 0) (v : J ∈ 𝓝 0) :
    {w | ∃ y ∈ J, ∃ t ∈ I, w = z + q (y • Y) + q (t • X)} ∈ 𝓝 z := by
  let d := X.1*Y.2-X.2*Y.1
  let a (x : Plane) := (x.1*Y.2 - x.2*Y.1)/d
  let b (x : Plane) := (X.1*x.2 - X.2*x.1)/d
  have nz : d ≠ 0 := ind
  have decomp (x : Plane) : b x • Y + a x • X = x := by
    ext <;> simp only [a,b,Prod.fst_add,Prod.snd_add,Prod.smul_fst,Prod.smul_snd,smul_eq_mul]
      <;> field_simp <;> unfold d <;> ring
  have ca : Continuous a := by unfold a; fun_prop
  have cb : Continuous b := by unfold b; fun_prop
  have na : I ∈ 𝓝 (a 0) := by simpa [a]
  have nb : J ∈ 𝓝 (b 0) := by simpa [b]
  have h := oq.image_mem_nhds (Filter.inter_mem (ca.continuousAt na) (cb.continuousAt nb))
  rw [q_zero] at h
  have t := (isOpenMap_add_left z).image_mem_nhds h
  rw [add_zero] at t
  refine Filter.mem_of_superset t ?_
  rintro _ ⟨_, ⟨x,hx,rfl⟩, rfl⟩
  exact ⟨b x,hx.2,a x,hx.1,by rw [add_assoc,←q_add,decomp]⟩

#print axioms Angles.box
#print axioms Angles.Repeats.cont
#check Angles.box
end Angles
end
