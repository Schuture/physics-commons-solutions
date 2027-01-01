import Bounce
import Mathlib.Topology.LocallyConstant.Basic
import Mathlib.MeasureTheory.Measure.Continuity

/-!
Move the endpoints to adjacent maxima. Below each cutoff the small intervals
between moving and fixed endpoints contribute no mass. Thus no regularity
of the maximizing parameter beyond continuity is needed.
-/

open Filter Set Topology MeasureTheory
noncomputable section

namespace Gap
variable {F G : ℝ → ℝ → ℝ} {p q : ℝ → ℝ} {Y : Set ℝ} {y H h : ℝ}

theorem near_end (hc : Continuous (Function.uncurry F))
    (cp : ContinuousAt p y) (he : H < F y (p y)) :
    ∀ᶠ t in 𝓝 y, H < F t (p y) ∧ ∀ x, F t x < H →
      ((p y ≤ x ↔ p t ≤ x) ∧ (x ≤ p y ↔ x ≤ p t)) := by
  have ev : ∀ᶠ z in 𝓝 (y, p y), H < F z.1 z.2 := hc.continuousAt.eventually (lt_mem_nhds he)
  rw [nhds_prod_eq] at ev
  obtain ⟨A, ha, B, hb, sub⟩ := mem_prod_iff.mp ev
  obtain ⟨l, r, lr, bb⟩ := mem_nhds_iff_exists_Ioo_subset.mp hb
  filter_upwards [ha, cp.eventually (isOpen_Ioo.mem_nhds lr)] with t ht hp
  refine ⟨sub (show (t,p y) ∈ A ×ˢ B from ⟨ht, bb lr⟩), ?_⟩
  intro x hx
  have out : x ∉ Ioo l r := fun h' => hx.not_ge
    (show H < F t x from sub (show (t,x) ∈ A ×ˢ B from ⟨ht, bb h'⟩)).le
  change l < p t ∧ p t < r at hp
  rcases le_or_gt x l with lo | nlo
  · simp only [not_le.mpr (lo.trans_lt lr.1), not_le.mpr (lo.trans_lt hp.1),
      lo.trans lr.1.le, lo.trans hp.1.le, and_self]
  · have hi := le_of_not_gt fun hh => out ⟨nlo, hh⟩
    simp only [not_le.mpr (lr.2.trans_le hi), not_le.mpr (hp.2.trans_le hi),
      lr.2.le.trans hi, hp.2.le.trans hi, and_self]

def width (F : ℝ → ℝ → ℝ) (p q : ℝ → ℝ) (h t : ℝ) : ℝ :=
  volume.real ({x | F t x < h} ∩ Icc (p t) (q t))

structure Pair (F G : ℝ → ℝ → ℝ) (Y : Set ℝ) (p q : ℝ → ℝ) (H : ℝ) : Prop where
  data : Segment.Data F G
  yo : IsOpen Y
  yc : IsPreconnected Y
  prof : ∀ y ∈ Y, Bounce.Profile (F y)
  tests : ∀ y ∈ Y, Bounce.Tests (F y) (G y)
  hc : Continuous (Function.uncurry F)
  cp : ContinuousOn p Y
  cq : ContinuousOn q Y
  ordered : ∀ t ∈ Y, p t < q t
  ends : ∀ t ∈ Y, F t (p t) = H ∧ F t (q t) = H
  middle : ∀ t ∈ Y, ∀ x ∈ Ioo (p t) (q t), F t x < H

theorem Pair.local_width (s : Pair F G Y p q H) (hy : y ∈ Y) (hh : h ∈ Ioo 0 H) :
    ∀ᶠ t in 𝓝 y, width F p q h t = width F p q h y := by
  obtain ⟨r, hr, rH⟩ := exists_between hh.2
  have cy := s.yo.mem_nhds hy
  have p' := near_end s.hc ((s.cp y hy).continuousAt cy) (rH.trans_eq (s.ends y hy).1.symm)
  have q' := near_end s.hc ((s.cq y hy).continuousAt cy) (rH.trans_eq (s.ends y hy).2.symm)
  obtain ⟨l, b, ly, sub⟩ := mem_nhds_iff_exists_Ioo_subset.mp (inter_mem cy (p'.and q'))
  have fixed : Bounce.Strip F G (Ioo l b) (p y) (q y) r :=
    ⟨s.data, isOpen_Ioo, isPreconnected_Ioo, fun t ht => s.prof t (sub ht).1,
      fun _ ht => ⟨(sub ht).2.1.1, (sub ht).2.2.1⟩, fun t ht => s.tests t (sub ht).1⟩
  filter_upwards [isOpen_Ioo.mem_nhds ly] with t ht
  have m := fixed.lengths ht ly (show h ∈ Ioo 0 r from ⟨hh.1, hr⟩)
  simp only [measureReal_restrict_apply' measurableSet_Icc] at m
  have same : {x | F t x < h} ∩ Icc (p t) (q t) = {x | F t x < h} ∩ Icc (p y) (q y) := by
    ext x
    by_cases lt : F t x < h
    · simp only [mem_inter_iff, mem_ofPred_eq, lt, true_and, mem_Icc]
      rw [((sub ht).2.1.2 x (lt.trans hr)).1, ((sub ht).2.2.2 x (lt.trans hr)).2]
    · simp [lt]
  unfold width
  rw [same]
  exact m

theorem Pair.distribution (s : Pair F G Y p q H) (hh : h ∈ Ioo 0 H)
    {y z : ℝ} (hy : y ∈ Y) (hz : z ∈ Y) : width F p q h y = width F p q h z := by
  let _ : PreconnectedSpace Y := isPreconnected_iff_preconnectedSpace.mp s.yc
  have loc : IsLocallyConstant (fun a : Y => width F p q h a.val) := by
    apply (IsLocallyConstant.iff_eventually_eq _).mpr
    intro a
    exact continuous_subtype_val.continuousAt.eventually (s.local_width a.property hh)
  exact loc.apply_eq_of_preconnectedSpace ⟨y, hy⟩ ⟨z, hz⟩

theorem Pair.limit (s : Pair F G Y p q H) (hy : y ∈ Y)
    {u : ℕ → ℝ} (inc : StrictMono u) (inside : ∀ i, u i ∈ Ioo 0 H)
    (tend : Tendsto u atTop (𝓝 H)) :
    Tendsto (fun n => width F p q (u n) y) atTop (𝓝 (q y - p y)) := by
  let S (n : ℕ) := {x | F y x < u n} ∩ Icc (p y) (q y)
  have mono : Monotone S := by
    intro n m le x hx
    exact ⟨lt_of_lt_of_le hx.1 (inc.monotone le), hx.2⟩
  have un : (⋃ n, S n) = Ioo (p y) (q y) := by
    ext x
    rw [mem_iUnion]
    constructor
    · rintro ⟨n, hx, hp, hq⟩
      have lt : F y x < H := lt_trans hx (inside n).2
      exact ⟨hp.lt_of_ne (fun e => lt.ne (e ▸ (s.ends y hy).1)),
        hq.lt_of_ne (fun e => lt.ne (e.symm ▸ (s.ends y hy).2))⟩
    · intro hx
      obtain ⟨n, hn⟩ := (tend.eventually (lt_mem_nhds (s.middle y hy x hx))).exists
      exact ⟨n, hn, Ioo_subset_Icc_self hx⟩
  have lim := tendsto_measure_iUnion_atTop (μ := volume) mono
  rw [un] at lim
  have fin : volume (Ioo (p y) (q y)) ≠ ⊤ :=
    measure_ne_top_of_subset Ioo_subset_Icc_self isCompact_Icc.measure_lt_top.ne
  rw [← Real.volume_real_Ioo_of_le (s.ordered y hy).le]
  exact (ENNReal.tendsto_toReal fin).comp lim

theorem Pair.time (s : Pair F G Y p q H) {z : ℝ} (hy : y ∈ Y) (hz : z ∈ Y) :
    q y - p y = q z - p z := by
  have pos : 0 < H := (s.data.pos y (p y)).trans_eq (s.ends y hy).1
  obtain ⟨u, inc, hi, tend⟩ := exists_seq_strictMono_tendsto' pos
  have equal : (fun n => width F p q (u n) y) = (fun n => width F p q (u n) z) :=
    funext fun n => s.distribution (hi n) hy hz
  have l := s.limit hy inc hi tend
  rw [equal] at l
  exact tendsto_nhds_unique l (s.limit hz inc hi tend)

#print axioms Gap.Pair.distribution
#print axioms Gap.Pair.time
#check Gap.Pair.distribution
#check Gap.Pair.time
end Gap
end
