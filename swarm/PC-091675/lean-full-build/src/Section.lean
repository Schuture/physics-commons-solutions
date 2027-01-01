import Surface
import Maxima
import Mathlib.Analysis.Calculus.LocalExtr.Rolle

/-!
Obtain the central crossing count without a nondegenerate critical point
assumption. Use global regular levels to get a section around any maximum.
-/

open Filter Topology Set
noncomputable section
namespace Orbit

variable {f : ℝ → ℝ} {a b t h : ℝ}

theorem unique_on (ct : Continuous f) (der : ∀ u ∈ Ioo a b, deriv f u ≠ 0) :
    InjOn f (Icc a b) := by
  have no (x y : ℝ) (hx : x ∈ Icc a b) (hy : y ∈ Icc a b)
      (eq : f x = f y) (lt : x < y) : False := by
    obtain ⟨z, hz, zero⟩ := exists_deriv_eq_zero lt ct.continuousOn eq
    exact der z ⟨hx.1.trans_lt hz.1, hz.2.trans_le hy.2⟩ zero
  intro x hx y hy eq
  rcases lt_trichotomy x y with l | e | g
  · exact (no _ _ hx hy eq l).elim
  · exact e
  · exact (no _ _ hy hx eq.symm g).elim

theorem isolate (hf : Bounce.Profile f) (inside : t ∈ Ioo a b) :
    ∃ l ∈ Ioo a t, ∃ r ∈ Ioo t b, InjOn f (Icc l t) ∧ InjOn f (Icc t r) := by
  let s := {u ∈ Icc a b | deriv f u = 0} \ {t}
  have fin : s.Finite := hf.critical.sdiff
  have ok : sᶜ ∈ 𝓝 t :=
    fin.isClosed.isOpen_compl.mem_nhds (fun ht => ht.2 rfl)
  obtain ⟨l, r, lr, sub⟩ := mem_nhds_iff_exists_Ioo_subset.mp
    (inter_mem (isOpen_Ioo.mem_nhds inside) ok)
  obtain ⟨u, lu, ut⟩ := exists_between lr.1
  obtain ⟨v, tv, vr⟩ := exists_between lr.2
  have um := (sub (show u ∈ Ioo l r from ⟨lu, ut.trans lr.2⟩)).1
  have vm := (sub (show v ∈ Ioo l r from ⟨lr.1.trans tv, vr⟩)).1
  refine ⟨u, ⟨um.1,ut⟩, v, ⟨tv, vm.2⟩, unique_on hf.diff.continuous ?_,
    unique_on hf.diff.continuous ?_⟩
  · intro x hx hx'
    have hm := sub (show x ∈ Ioo l r from ⟨lu.trans hx.1, hx.2.trans lr.2⟩)
    exact hm.2 ⟨⟨Ioo_subset_Icc_self hm.1, hx'⟩, hx.2.ne⟩
  · intro x hx hx'
    have hm := sub (show x ∈ Ioo l r from ⟨lr.1.trans hx.1, hx.2.trans vr⟩)
    exact hm.2 ⟨⟨Ioo_subset_Icc_self hm.1, hx'⟩, hx.1.ne'⟩

theorem two (ct : Continuous f) (inside : t ∈ Ioo a b)
    (ab : f a < h) (bb : f b < h) (hi : h < f t)
    (left : InjOn f (Icc a t)) (right : InjOn f (Icc t b)) : Maxima.two f a b h := by
  obtain ⟨u, hu, eu⟩ := intermediate_value_Ioo inside.1.le ct.continuousOn
    (show h ∈ Ioo (f a) (f t) from ⟨ab, hi⟩)
  obtain ⟨v, hv, ev⟩ := intermediate_value_Ioo' inside.2.le ct.continuousOn
    (show h ∈ Ioo (f b) (f t) from ⟨bb, hi⟩)
  let D := {x : ℝ // x ∈ Icc a b ∧ f x = h}
  let L : D := ⟨u, ⟨hu.1.le,(hu.2.trans inside.2).le⟩, eu⟩
  let R : D := ⟨v, ⟨(inside.1.trans hv.1).le, hv.2.le⟩, ev⟩
  apply Nat.card_eq_two_iff.mpr
  refine ⟨L, R, fun he => (hu.2.trans hv.1).ne (congrArg Subtype.val he), eq_univ_of_forall ?_⟩
  intro z
  rcases le_total z.val t with le | ge
  · left
    exact Subtype.ext (left ⟨z.property.1.1, le⟩ (Ioo_subset_Icc_self hu)
      (z.property.2.trans eu.symm))
  · right
    exact Subtype.ext (right ⟨ge, z.property.1.2⟩ (Ioo_subset_Icc_self hv)
      (z.property.2.trans ev.symm))

namespace Surface
variable {Z : Type*} [TopologicalSpace Z] [CompactSpace Z] (S : Surface Z)

def GraphAt (z : Z) (l r : ℝ) (p : ℝ → ℝ) (y : ℝ) : Prop :=
  ContinuousAt p y ∧ p y ∈ Ioo l r ∧ S.sheet z y (p y) = S.F ∧
  ∀ x ∈ Icc l r, S.sheet z y x = S.F → x = p y

theorem section_at (z : Z) (he : S.line z t = S.F) (inside : t ∈ Ioo a b) :
    ∃ l ∈ Ioo a t, ∃ r ∈ Ioo t b, ∃ p : ℝ → ℝ, p 0 = t ∧
      ∀ᶠ y in 𝓝 0, S.GraphAt z l r p y := by
  have prof : Bounce.Profile (S.line z) := S.along z
  obtain ⟨l, hl, r, hr, before, after⟩ := isolate prof inside
  have lo : S.sheet z 0 l < S.F := by
    rw [base]
    apply (S.upper _).lt_of_ne
    exact fun eq => hl.2.ne (before ⟨le_rfl,hl.2.le⟩ ⟨hl.2.le,le_rfl⟩ (eq.trans he.symm))
  have ro : S.sheet z 0 r < S.F := by
    rw [base]
    apply (S.upper _).lt_of_ne
    exact fun eq => hr.1.ne (after ⟨le_rfl,hr.1.le⟩ ⟨hr.1.le,le_rfl⟩ (he.trans eq.symm))
  obtain ⟨u, inc, lim, hu, simple⟩ := S.heights (max_lt lo ro)
  have first := max_lt_iff.mp (hu 0).1
  obtain ⟨c, d, cd, ends⟩ := mem_nhds_iff_exists_Ioo_subset.mp
    (((S.vertical z l).continuousAt.eventually (gt_mem_nhds first.1)).and
      ((S.vertical z r).continuousAt.eventually (gt_mem_nhds first.2)))
  let Y := Ioo c d
  let o : Y := ⟨0,cd⟩
  let _ : PreconnectedSpace Y := isPreconnected_iff_preconnectedSpace.mp isPreconnected_Ioo
  let G : Y → ℝ → ℝ := fun y => S.sheet z y.val
  have C : Continuous (fun v : Y × ℝ => (v.1.val, v.2)) :=
    (continuous_subtype_val.comp continuous_fst).prodMk continuous_snd
  have bound (i : ℕ) (y : Y) : G y l < u i ∧ G y r < u i := by
    have step := inc.monotone (Nat.zero_le i)
    exact ⟨(ends y.property).1.trans_le step, (ends y.property).2.trans_le step⟩
  have roots (i : ℕ) : Maxima.two (G o) l r (u i) := by
    have eq : G o = S.line z := funext fun _ => S.base _ _
    rw [eq]
    apply two prof.diff.continuous (show t ∈ Ioo l r from ⟨hl.2,hr.1⟩)
    · rw [← eq]; exact (bound i o).1
    · rw [← eq]; exact (bound i o).2
    · exact (hu i).2.trans_eq he.symm
    · exact before
    · exact after
  have regular (i : ℕ) (y : Y) (x : ℝ) (_ : x ∈ Icc l r)
      (eq : G y x = u i) : deriv (G y) x ≠ 0 := by
    change deriv (S.sheet z y.val) x ≠ 0
    rw [sheet_deriv]
    exact simple i _ eq
  obtain ⟨g, cont, hit, uniq⟩ := Maxima.graph (G := G)
    ((S.sheet_cont z).comp C) ((S.dc z).comp C)
    (fun y => S.along (S.C z y.val)) (fun _ _ _ => S.upper _) lim
    (fun i => (hu i).2) bound regular o roots
  let p (y : ℝ) := if h : y ∈ Y then g ⟨y,h⟩ else 0
  have same (y : Y) : p y.val = g y := by simp [p, y.property]
  have cp : ContinuousOn p Y := by
    rw [continuousOn_iff_continuous_domRestrict]
    rw [show Y.domRestrict p = g from funext same]
    exact cont
  refine ⟨l, hl, r, hr, p, ?_, ?_⟩
  · change p o.val = t
    rw [same]
    exact (uniq o t ⟨hl.2.le, hr.1.le⟩ ((S.base _ _).trans he)).symm
  · filter_upwards [isOpen_Ioo.mem_nhds cd] with y hy
    refine ⟨(cp y hy).continuousAt (isOpen_Ioo.mem_nhds hy), ?_⟩
    rw [show p y = g ⟨y,hy⟩ from same ⟨y,hy⟩]
    exact ⟨(hit ⟨y,hy⟩).1, (hit ⟨y,hy⟩).2, uniq ⟨y,hy⟩⟩

#print axioms Orbit.Surface.section_at
#check Orbit.Surface.section_at

end Surface
end Orbit
end
