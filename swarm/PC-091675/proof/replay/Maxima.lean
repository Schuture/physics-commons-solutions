import Crossings
import Mathlib.Order.Interval.Set.Infinite

/-!
An analytic line profile has no constant interval. When a sequence of
global simple levels reaches its supremum, two crossings on one line
suffice to obtain a continuous graph of maximizers in the rectangle.
-/

open Filter Set Topology
namespace Maxima
variable {Y : Type*} [TopologicalSpace Y] {a b F h p q : ℝ}

/-- Two distinct roots leave no room for a third. -/
theorem no_third {S : Set ℝ} (n : Nat.card S = 2)
    {u v w : ℝ} (hu : u ∈ S) (hv : v ∈ S) (hw : w ∈ S) (uv : u < v) (vw : v < w) :
    False := by
  let x : S := ⟨u, hu⟩
  let y : S := ⟨v, hv⟩
  let z : S := ⟨w, hw⟩
  have unique := (Nat.card_eq_two_iff' x).mp n
  have eq : y = z := unique.unique
    (fun e => uv.ne' (congrArg Subtype.val e))
    (fun e => (uv.trans vw).ne' (congrArg Subtype.val e))
  exact vw.ne (congrArg Subtype.val eq)

def two (f : ℝ → ℝ) (a b h : ℝ) :=
  Nat.card {x : ℝ // x ∈ Icc a b ∧ f x = h} = 2

theorem no_dip {f : ℝ → ℝ} (hc : Continuous f) (ct : two f a b h)
    (hp : p ∈ Icc a b) (hq : q ∈ Icc a b)
    (left : f a < h) (high : h < f p) (high' : h < f q)
    {r : ℝ} (hr : r ∈ Ioo p q) (low : f r < h) : False := by
  obtain ⟨u, hu, eu⟩ := intermediate_value_Ioo hp.1 hc.continuousOn
    (show h ∈ Ioo (f a) (f p) from ⟨left, high⟩)
  obtain ⟨v, hv, ev⟩ := intermediate_value_Ioo' hr.1.le hc.continuousOn
    (show h ∈ Ioo (f r) (f p) from ⟨low, high⟩)
  obtain ⟨w, hw, ew⟩ := intermediate_value_Ioo hr.2.le hc.continuousOn
    (show h ∈ Ioo (f r) (f q) from ⟨low, high'⟩)
  let S := {x ∈ Icc a b | f x = h}
  have um : u ∈ S := ⟨⟨hu.1.le, hu.2.le.trans hp.2⟩, eu⟩
  have vm : v ∈ S := ⟨⟨hp.1.trans hv.1.le, (hv.2.trans hr.2).le.trans hq.2⟩, ev⟩
  have wm : w ∈ S := ⟨⟨hp.1.trans (hr.1.trans hw.1).le, hw.2.le.trans hq.2⟩, ew⟩
  exact no_third (S := S) ct um vm wm (hu.2.trans hv.1) (hv.2.trans hw.1)

variable {u : ℕ → ℝ} {f : ℝ → ℝ}

theorem no_pair (hf : Bounce.Profile f) (bound : ∀ x ∈ Icc a b, f x ≤ F)
    (tend : Tendsto u atTop (𝓝 F)) (under : ∀ i, u i < F)
    (left : ∀ i, f a < u i) (ct : ∀ i, two f a b (u i))
    (hp : p ∈ Icc a b) (hq : q ∈ Icc a b)
    (ep : f p = F) (eq : f q = F) (lt : p < q) : False := by
  have ex : ∃ r ∈ Ioo p q, f r < F := by
    by_contra! ge
    apply (Ioo_infinite lt)
    apply (hf.level (a := p) (b := q) F).subset
    intro r hr
    have hm : r ∈ Icc a b := ⟨hp.1.trans hr.1.le, hr.2.le.trans hq.2⟩
    exact ⟨Ioo_subset_Icc_self hr, le_antisymm (bound r hm) (ge r hr)⟩
  obtain ⟨r, hr, hl⟩ := ex
  obtain ⟨i, hi⟩ := (tend.eventually (lt_mem_nhds hl)).exists
  exact no_dip hf.diff.continuous (ct i) hp hq (left i)
    ((under i).trans_eq ep.symm) ((under i).trans_eq eq.symm) hr hi

theorem single (hf : Bounce.Profile f) (bound : ∀ x ∈ Icc a b, f x ≤ F)
    (tend : Tendsto u atTop (𝓝 F)) (under : ∀ i, u i < F)
    (left : ∀ i, f a < u i) (ct : ∀ i, two f a b (u i)) :
    ∃! x ∈ Icc a b, f x = F := by
  have roots (i : ℕ) : ∃ x ∈ Icc a b, f x = u i := by
    obtain ⟨x, y, _, _⟩ := Nat.card_eq_two_iff.mp (ct i)
    exact ⟨x.val, x.property⟩
  obtain ⟨z, hz, _⟩ := roots 0
  obtain ⟨x, hx, largest⟩ := isCompact_Icc.exists_isMaxOn ⟨z, hz⟩ hf.diff.continuous.continuousOn
  have ex : f x = F := by
    apply le_antisymm (bound x hx)
    apply le_of_tendsto tend
    apply Eventually.of_forall
    intro i
    obtain ⟨r, hr, eq⟩ := roots i
    exact eq.symm.trans_le (largest hr)
  refine ⟨x, ⟨hx, ex⟩, ?_⟩
  rintro y ⟨hy, ey⟩
  rcases lt_trichotomy y x with lt | eq | gt
  · exact (no_pair hf bound tend under left ct hy hx ey ex lt).elim
  · exact eq
  · exact (no_pair hf bound tend under left ct hx hy ex ey gt).elim

variable {G : Y → ℝ → ℝ}

/-- The only count assumed is at the central line o. -/
theorem graph [PreconnectedSpace Y] (hc : Continuous (Function.uncurry G))
    (dc : Continuous (fun z : Y × ℝ => deriv (G z.1) z.2))
    (prof : ∀ y, Bounce.Profile (G y)) (bound : ∀ y x, x ∈ Icc a b → G y x ≤ F)
    (tend : Tendsto u atTop (𝓝 F)) (under : ∀ i, u i < F)
    (ends : ∀ i y, G y a < u i ∧ G y b < u i)
    (reg : ∀ i y x, x ∈ Icc a b → G y x = u i → deriv (G y) x ≠ 0)
    (o : Y) (ct : ∀ i, two (G o) a b (u i)) :
    ∃ g : Y → ℝ, Continuous g ∧ (∀ y, g y ∈ Ioo a b ∧ G y (g y) = F) ∧
      ∀ y x, x ∈ Icc a b → G y x = F → x = g y := by
  have unique (y : Y) : ∃! x ∈ Icc a b, G y x = F := by
    apply single (prof y) (bound y) tend under (fun i => (ends i y).1)
    intro i
    exact (Crossings.crossings hc dc prof (ends i) (reg i) y o).trans (ct i)
  choose g hg using (fun y => (unique y).exists)
  have eq (y : Y) (x : ℝ) (hx : x ∈ Icc a b) (he : G y x = F) :
      x = g y := (unique y).unique ⟨hx, he⟩ (hg y)
  refine ⟨g, continuous_iff_continuousAt.mpr ?_, ?_, eq⟩
  · intro y V hv
    obtain ⟨W, sub, op, mem⟩ := mem_nhds_iff.mp hv
    have all : ∀ᶠ t in 𝓝 y, ∀ x ∈ Icc a b, G t x = F → x ∈ W := by
      apply Crossings.uniform isCompact_Icc (fun t x => G t x = F → x ∈ W)
      intro x hx
      by_cases he : G y x = F
      · have mw : x ∈ W := (eq y x hx he).symm ▸ mem
        filter_upwards [continuous_snd.continuousAt (op.mem_nhds mw)] with z hz
        exact fun _ => hz
      · filter_upwards [hc.continuousAt.eventually_ne he] with z hz
        exact fun h => (hz h).elim
    change ∀ᶠ t in 𝓝 y, g t ∈ V
    filter_upwards [all] with t ht
    exact sub (ht _ (hg t).1 (hg t).2)
  · intro y
    obtain ⟨⟨ha, hb⟩, he⟩ := hg y
    have hl := (ends 0 y).1.trans (under 0)
    have hr := (ends 0 y).2.trans (under 0)
    exact ⟨⟨ha.lt_of_ne (fun e => hl.ne (e.symm ▸ he)),
        hb.lt_of_ne (fun e => hr.ne (e ▸ he))⟩, he⟩

#print axioms Maxima.graph
#check Maxima.graph

end Maxima
