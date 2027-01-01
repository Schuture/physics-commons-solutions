import Peaks
import Gap
import Mathlib.MeasureTheory.Group.Measure

/-!
Apply the moving-endpoint lemma locally in the surface. Use translation
invariance of Lebesgue measure to measure each gap starting at time zero.
-/
open Filter Set Topology MeasureTheory
noncomputable section
namespace Orbit.Surface
variable {Z : Type*} [TopologicalSpace Z] [CompactSpace Z] (S : Orbit.Surface Z)

def mass (h : ℝ) (P : S.Peak) :=
  volume.real ({u | S.line P.val u < h} ∩ Icc 0 (S.time P))

theorem recenter {z : Z} {p q : ℝ → ℝ} {Y : Set ℝ}
    (pair : Gap.Pair (S.sheet z) (S.G z) Y p q S.F)
    {y : ℝ} (hy : y ∈ Y) (P : S.Peak) (eq : P.val = S.point z y (p y)) :
    S.time P = q y - p y ∧
      ∀ h, S.mass h P = Gap.width (S.sheet z) p q h y := by
  have along (u : ℝ) : S.line P.val u = S.sheet z y (u + p y) := by
    unfold line
    rw [eq, point, S.add]
    rfl
  have hit : S.Next P (q y - p y) := by
    refine ⟨sub_pos.mpr (pair.ordered y hy), ?_, ?_⟩
    · rw [along, sub_add_cancel]
      exact (pair.ends y hy).2
    · intro u hu
      rw [along]
      exact pair.middle y hy _ ⟨by linarith [hu.1], by linarith [hu.2]⟩
  have time := S.next_unique P (S.next P) hit
  refine ⟨time, fun h => ?_⟩
  have whole : {u | S.line P.val u < h} ∩ Icc 0 (S.time P) =
      (fun u => u + p y) ⁻¹' ({x | S.sheet z y x < h} ∩ Icc (p y) (q y)) := by
    ext u
    simp only [mem_inter_iff, mem_ofPred_eq, mem_Icc, mem_preimage, time, along]
    exact and_congr_right fun _ => ⟨fun a => ⟨by linarith [a.1], by linarith [a.2]⟩,
      fun a => ⟨by linarith [a.1], by linarith [a.2]⟩⟩
  unfold mass Gap.width Measure.real
  rw [whole, measure_preimage_add_right]

theorem small_pair (P : S.Peak) :
    ∃ (l r : ℝ) (p q : ℝ → ℝ) (Y : Set ℝ),
      l < 0 ∧ 0 < r ∧ p 0 = 0 ∧ Y ∈ 𝓝 0 ∧
      Gap.Pair (S.sheet P.val) (S.G P.val) Y p q S.F ∧
      ∀ y ∈ Y, S.GraphAt P.val l r p y := by
  let a := S.time P
  have pos : 0 < a := (S.next P).1
  obtain ⟨l, hl, r, hr, p, p0, hp⟩ := S.through P
    (show (0 : ℝ) ∈ Ioo (-1) (a/2) from ⟨by norm_num, half_pos pos⟩)
  obtain ⟨c, hc, d, hd, q, _, hq⟩ := S.section_at P.val (S.next P).2.1
    (show a ∈ Ioo (a/2) (a+1) from ⟨half_lt_self pos, by linarith⟩)
  have rc := hr.2.trans hc.1
  have mid : ∀ᶠ y in 𝓝 (0 : ℝ), ∀ x ∈ Icc r c, S.sheet P.val y x < S.F := by
    apply Crossings.uniform isCompact_Icc (fun y x => S.sheet P.val y x < S.F)
    intro x hx
    have lt : S.sheet P.val 0 x < S.F := by
      rw [base]
      exact (S.next P).2.2 x ⟨hr.1.trans_le hx.1, hx.2.trans_lt hc.2⟩
    exact (S.sheet_cont P.val).continuousAt.eventually (gt_mem_nhds lt)
  obtain ⟨i,j,ij,all⟩ := mem_nhds_iff_exists_Ioo_subset.mp (hp.and (hq.and mid))
  have first (y) (hy : y ∈ Ioo i j) : S.GraphAt P.val l r p y := (all hy).1
  have last (y) (hy : y ∈ Ioo i j) : S.GraphAt P.val c d q y := (all hy).2.1
  refine ⟨l, r, p, q, Ioo i j, hl.2, hr.1, p0, isOpen_Ioo.mem_nhds ij, ?_, first⟩
  refine ⟨S.reg P.val, isOpen_Ioo, isPreconnected_Ioo, fun y _ => S.along (S.C P.val y),
    fun y _ => S.tests P.val y, S.sheet_cont P.val,
    fun y hy => (first y hy).1.continuousWithinAt,
    fun y hy => (last y hy).1.continuousWithinAt, ?_, ?_, ?_⟩
  · exact fun y hy => (first y hy).2.1.2.trans (rc.trans (last y hy).2.1.1)
  · exact fun y hy => ⟨(first y hy).2.2.1, (last y hy).2.2.1⟩
  · intro y hy u hu
    rcases le_total u r with le | ge
    · apply (S.upper _).lt_of_ne
      exact fun e => hu.1.ne' ((first y hy).2.2.2 u
        ⟨((first y hy).2.1.1.trans hu.1).le, le⟩ e)
    rcases le_total u c with le | ge'
    · exact (all hy).2.2 u ⟨ge,le⟩
    · apply (S.upper _).lt_of_ne
      exact fun e => hu.2.ne ((last y hy).2.2.2 u
        ⟨ge', (hu.2.trans (last y hy).2.1.2).le⟩ e)

theorem nearby (P : S.Peak) : ∀ᶠ Q in 𝓝 P,
    S.time Q = S.time P ∧ ∀ h ∈ Ioo 0 S.F, S.mass h Q = S.mass h P := by
  obtain ⟨l, r, p, q, Y, hl, hr, zero, y0, pair, first⟩ := S.small_pair P
  have h0 := mem_of_mem_nhds y0
  have cen := S.recenter pair h0 P (by simp [point, zero, S.origin, S.zero])
  apply S.graph_neighborhood P hl hr (p := p)
  filter_upwards [y0] with y hy
  refine ⟨first _ hy, ?_⟩
  intro Q eq
  have other := S.recenter pair hy Q eq
  refine ⟨other.1.trans ((pair.time hy h0).trans cen.1.symm), fun h hh => ?_⟩
  rw [other.2, cen.2, pair.distribution hh hy h0]

theorem time_local : IsLocallyConstant S.time :=
  (IsLocallyConstant.iff_eventually_eq _).mpr fun P => (S.nearby P).mono fun _ h => h.1

theorem mass_local {h : ℝ} (hh : h ∈ Ioo 0 S.F) : IsLocallyConstant (S.mass h) :=
  (IsLocallyConstant.iff_eventually_eq _).mpr fun P => (S.nearby P).mono fun _ g => g.2 _ hh

theorem R_cont : Continuous S.R :=
  (S.flow.comp (S.time_local.continuous.prodMk continuous_subtype_val)).subtype_mk _

#print axioms Orbit.Surface.nearby
#check Orbit.Surface.nearby
end Orbit.Surface
end
