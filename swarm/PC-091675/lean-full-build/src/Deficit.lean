import Lap

/-!
Prove the deficit law (8) from two inverse roots at each maximum. There are
no hypotheses about the interior wells of the gap. Compactness and ordinary
one-variable analyticity take care of them.
-/
open Filter Topology Set MeasureTheory Powers
noncomputable section
namespace Orbit

variable {f : ℝ → ℝ} {a b l r T h : ℝ}

theorem falling (hc : Continuous f) (inj : InjOn f (Icc l r))
    (hi : h < f l) (lo : f r < h) (ha : a ∈ Icc l r) (ea : f a = h)
    {x : ℝ} (hx : x ∈ Icc l r) : f x < h ↔ a < x := by
  constructor
  · intro low
    obtain ⟨u, hu, eu⟩ := intermediate_value_Ioo' hx.1 hc.continuousOn
      (show h ∈ Ioo (f x) (f l) from ⟨low, hi⟩)
    exact (inj ha ⟨hu.1.le, hu.2.le.trans hx.2⟩ (ea.trans eu.symm)).trans_lt hu.2
  · intro gt
    by_contra! ge
    obtain ⟨u, hu, eu⟩ := intermediate_value_Icc' hx.2 hc.continuousOn
      (show h ∈ Icc (f r) (f x) from ⟨lo.le,ge⟩)
    exact (gt.trans_le hu.1).ne (inj ha ⟨hx.1.trans hu.1, hu.2⟩ (ea.trans eu.symm))

theorem rising (hc : Continuous f) (inj : InjOn f (Icc l r))
    (lo : f l < h) (hi : h < f r) (ha : a ∈ Icc l r) (ea : f a = h)
    {x : ℝ} (hx : x ∈ Icc l r) : f x < h ↔ x < a := by
  constructor
  · intro low
    obtain ⟨u, hu, eu⟩ := intermediate_value_Ioo hx.2 hc.continuousOn
      (show h ∈ Ioo (f x) (f r) from ⟨low, hi⟩)
    exact hu.1.trans_eq (inj ⟨hx.1.trans hu.1.le,hu.2.le⟩ ha (eu.trans ea.symm))
  · intro lt
    by_contra! ge
    obtain ⟨u, hu, eu⟩ := intermediate_value_Icc hx.1 hc.continuousOn
      (show h ∈ Icc (f l) (f x) from ⟨lo.le,ge⟩)
    exact (hu.2.trans_lt lt).ne (inj ⟨hu.1, hu.2.trans hx.2⟩ ha (eu.trans ea.symm))

theorem gap_shape (hc : Continuous f) (ia : InjOn f (Icc 0 l)) (ib : InjOn f (Icc r T))
    (ha : a ∈ Ioo 0 l) (hb : b ∈ Ioo r T) (lr : l < r) (ea : f a = h) (eb : f b = h)
    (hi : h < f 0) (hi' : h < f T) (mid : ∀ x ∈ Icc l r, f x < h) :
    {x | f x < h} ∩ Icc 0 T = Ioo a b := by
  have L (x) (hx : x ∈ Icc 0 l) := falling hc ia hi (mid l ⟨le_rfl,lr.le⟩)
    (Ioo_subset_Icc_self ha) ea hx
  have R (x) (hx : x ∈ Icc r T) := rising hc ib (mid r ⟨lr.le,le_rfl⟩) hi'
    (Ioo_subset_Icc_self hb) eb hx
  ext x
  constructor
  · rintro ⟨low, lx, xr⟩
    constructor
    · rcases le_total x l with left | right
      · exact (L x ⟨lx,left⟩).mp low
      exact ha.2.trans_le right
    · rcases le_total r x with left | right
      · exact (R x ⟨left,xr⟩).mp low
      exact right.trans_lt hb.1
  · intro hx
    have xl := (ha.1.trans hx.1).le
    have xr := (hx.2.trans hb.2).le
    refine ⟨?_, xl, xr⟩
    rcases le_total x l with le | ge
    · exact (L x ⟨xl,le⟩).mpr hx.1
    rcases le_total x r with le | ge'
    · exact mid x ⟨ge, le⟩
    · exact (R x ⟨ge',xr⟩).mpr hx.2

namespace Surface
variable {Z : Type*} [TopologicalSpace Z] (S : Orbit.Surface Z)
    (I : GapReturn.Inverse S.Peak) (M : ℕ)

/-- This records the inverse-root identities with their signs. -/
def Roots : Prop :=
  ∀ P : S.Peak, ∀ᶠ t in 𝓝[>] (0 : ℝ),
    0 < I.g P (t^(I.m P)) ∧ I.g P (-(t^(I.m P))) < 0 ∧
    S.line P.val (I.g P (t^(I.m P))) = S.F - t^M ∧
    S.line P.val (I.g P (-(t^(I.m P)))) = S.F - t^M

theorem g_zero (P : S.Peak) : I.g P 0 = 0 := by
  have s := (I.series P).self_of_nhds
  have eq : HasSum (fun i => (0 : ℝ)^i * I.c P i) 0 := by
    convert (hasSum_zero : HasSum (fun _ : ℕ => (0 : ℝ)) 0) using 1
    funext i
    cases i <;> simp [I.zero]
  exact s.unique eq

theorem p_tend {m : ℕ} (h : 0 < m) :
    Tendsto (fun t : ℝ => t^m) (𝓝[>] 0) (𝓝 0) := by
  have c : Continuous (fun t : ℝ => t^m) := continuous_id.pow m
  simpa only [zero_pow h.ne'] using (c.tendsto 0).mono_left nhdsWithin_le_nhds
theorem g_tend (P : S.Peak) : Tendsto (I.g P) (𝓝 0) (𝓝 0) := by
  have c := (I.series P).series.analyticAt.continuousAt.tendsto
  rwa [S.g_zero I P] at c

variable [CompactSpace Z]

theorem law (hm : 0 < M) (roots : S.Roots I M) : S.Law I M := by
  intro P
  let T := S.time P
  let Q := S.R P
  have ht : 0 < T := (S.next P).1
  have prof : Bounce.Profile (S.line P.val) := S.along P.val
  obtain ⟨_,_,l,hl,_,ia⟩ := isolate prof
    (show (0 : ℝ) ∈ Ioo (-1) (T/2) from ⟨by norm_num,half_pos ht⟩)
  obtain ⟨r,hr,_,_,ib,_⟩ := isolate prof
    (show T ∈ Ioo (T/2) (T+1) from ⟨half_lt_self ht, by linarith⟩)
  have lr := hl.2.trans hr.1
  obtain ⟨x, hx, highest⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr lr.le)
    prof.diff.continuous.continuousOn
  have below := (S.next P).2.2 x ⟨hl.1.trans_le hx.1, hx.2.trans_lt hr.2⟩
  have tendL := (S.g_tend I P).comp (p_tend (I.pos P))
  have neg : Tendsto (fun t : ℝ => -(t^(I.m Q))) (𝓝[>] 0) (𝓝 0) := by
    simpa only [neg_zero] using (p_tend (I.pos Q)).neg
  have tendR := (S.g_tend I Q).comp neg
  filter_upwards [roots P, roots Q, tendL.eventually (gt_mem_nhds hl.1),
    tendR.eventually (lt_mem_nhds (sub_neg.mpr hr.2)), S.low hm,
    (p_tend hm).eventually (gt_mem_nhds (sub_pos.mpr below))] with t rp rq left right height mid
  let a := I.g P (t^(I.m P))
  let b := I.g Q (-(t^(I.m Q))) + T
  have ha : a ∈ Ioo 0 l := ⟨rp.1,left⟩
  have hb : b ∈ Ioo r T := ⟨(sub_lt_iff_lt_add).mp right, add_lt_of_neg_left T rq.2.1⟩
  have hi : S.F - t^M < S.line P.val 0 :=
    height.2.trans_eq ((S.initial P.val).trans P.property).symm
  have eb : S.line P.val b = S.F-t^M := by
    unfold b line
    rw [← S.add]
    exact rq.2.2.2
  have middle (u : ℝ) (hu : u ∈ Icc l r) : S.line P.val u < S.F-t^M := by
    exact lt_of_le_of_lt (highest hu) (lt_sub_comm.mp mid)
  have shape := gap_shape prof.diff.continuous ia ib ha hb lr rp.2.2.1 eb
    hi (height.2.trans_eq (S.next P).2.1.symm) middle
  change T - volume.real ({u | S.line P.val u < S.F-t^M} ∩ Icc 0 T) =
    a - I.g Q (-(t^(I.m Q)))
  rw [shape, Real.volume_real_Ioo_of_le (ha.2.trans (lr.trans hb.1)).le]
  unfold b
  ring

#print axioms Orbit.Surface.law
#check Orbit.Surface.law

end Surface
end Orbit
end
