import Critical
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Analysis.Calculus.FDeriv.Analytic

/-!
From individual, simple, two-endpoint bounces of line-analytic profiles to
the hypotheses and conclusions of Critical.strip and Segment.distribution.
-/
open Filter Set MeasureTheory
open scoped Topology Real

noncomputable section
namespace Bounce
variable {f w : ℝ → ℝ} {a b h : ℝ}

/-- Use the identity theorem only for the single real variable u. -/
theorem finite_level (hf : AnalyticOnNhd ℝ f univ) (he : ∃ u, f u ≠ h) :
    {u ∈ Icc a b | f u = h}.Finite := by
  obtain ⟨u, ne⟩ := he
  have diff : ∀ᶠ z in codiscreteWithin (univ : Set ℝ), f z ≠ h :=
    (hf.eqOn_or_eventually_ne_of_preconnected (analyticOnNhd_const (v := h))
      isPreconnected_univ).resolve_left (fun k => ne (k (mem_univ u)))
  have ok := diff.filter_mono (codiscreteWithin_mono (subset_univ (Icc a b)))
  have fin := isCompact_Icc.finite_sdiff_of_mem_codiscreteWithin ok
  exact fin.subset fun y hy => ⟨hy.1, fun hn => hn hy.2⟩

structure Profile (f : ℝ → ℝ) : Prop where
  analytic : AnalyticOnNhd ℝ f univ
  varies : ∃ u v, f u ≠ f v

theorem Profile.diff (hf : Profile f) : Differentiable ℝ f :=
  fun x => (hf.analytic x (mem_univ x)).differentiableAt

theorem Profile.level (hf : Profile f) (h : ℝ) : {x ∈ Icc a b | f x = h}.Finite := by
  apply finite_level hf.analytic
  obtain ⟨u, v, ne⟩ := hf.varies
  by_contra! c
  exact ne ((c u).trans (c v).symm)

theorem Profile.critical (hf : Profile f) : {u ∈ Icc a b | deriv f u = 0}.Finite := by
  apply finite_level hf.analytic.deriv
  obtain ⟨u, v, ne⟩ := hf.varies
  by_contra! c
  exact ne (is_const_of_deriv_eq_zero hf.diff c u v)

/-- Only intervals contained in the segment and having both endpoints
on the level are tested. -/
def TestsAt (f w : ℝ → ℝ) (h a b : ℝ) : Prop :=
  ∀ l r, a ≤ l → l < r → r ≤ b → f l = h → f r = h →
    (∀ z ∈ Ioo l r, f z < h) → (∫ z in Ioo l r, w z) = 0

theorem sum_integrals (cont : Continuous f) (off : ∀ z, h ≤ f z → w z = 0)
    (S : Set ℝ) (fin : S.Finite) (contains : ∀ x ∈ Ioo a b, f x = h → x ∈ S)
    (ha : h ≤ f a) (hb : h ≤ f b) (tests : TestsAt f w h a b) :
    (∫ z in Ioc a b, w z) = 0 := by
  induction S, fin using Set.Finite.induction_on generalizing a b with
  | empty =>
    rw [integral_Ioc_eq_integral_Ioo]
    by_cases ht : ∃ z ∈ Ioo a b, f z < h
    · obtain ⟨z, hz, below⟩ := ht
      have la : f a = h := by
        by_contra he
        obtain ⟨x, hx, eq⟩ := intermediate_value_Ioo' hz.1.le cont.continuousOn
          (show h ∈ Ioo (f z) (f a) from ⟨below, ha.lt_of_ne (Ne.symm he)⟩)
        exact contains x ⟨hx.1, hx.2.trans hz.2⟩ eq
      have rb : f b = h := by
        by_contra he
        obtain ⟨x, hx, eq⟩ := intermediate_value_Ioo hz.2.le cont.continuousOn
          (show h ∈ Ioo (f z) (f b) from ⟨below, hb.lt_of_ne (Ne.symm he)⟩)
        exact contains x ⟨hz.1.trans hx.1, hx.2⟩ eq
      apply tests a b le_rfl (hz.1.trans hz.2) le_rfl la rb
      intro y hy
      by_contra! ge
      obtain ⟨x, hx, eq⟩ := isPreconnected_Ioo.intermediate_value hz hy cont.continuousOn
        (show h ∈ Icc (f z) (f y) from ⟨below.le, ge⟩)
      exact contains x hx eq
    · push Not at ht
      exact setIntegral_eq_zero_of_forall_eq_zero fun z hz => off z (ht z hz)
  | @insert x s _ _ ih =>
    by_cases hx : x ∈ Ioo a b ∧ f x = h
    · by_cases hi : IntegrableOn w (Ioc a b)
      · have ax := hx.1.1.le
        have xb := hx.1.2.le
        have left : Ioc a x ⊆ Ioc a b := fun _ hy => ⟨hy.1, hy.2.trans xb⟩
        have right : Ioc x b ⊆ Ioc a b := fun _ hy => ⟨ax.trans_lt hy.1, hy.2⟩
        rw [← Ioc_union_Ioc_eq_Ioc ax xb, setIntegral_union (Ioc_disjoint_Ioc_of_le le_rfl)
          measurableSet_Ioc (hi.mono_set left) (hi.mono_set right)]
        have l : (∫ z in Ioc a x, w z) = 0 := by
          apply ih _ ha hx.2.ge
          · exact fun l r al lr rx => tests l r al lr (rx.trans xb)
          · intro y hy eq
            exact (contains y ⟨hy.1, hy.2.trans_le xb⟩ eq).resolve_left hy.2.ne
        have r : (∫ z in Ioc x b, w z) = 0 := by
          apply ih _ hx.2.ge hb
          · exact fun l r xl lr rb => tests l r (ax.trans xl) lr rb
          · intro y hy eq
            exact (contains y ⟨ax.trans_lt hy.1, hy.2⟩ eq).resolve_left hy.1.ne'
        rw [l, r, zero_add]
      · exact integral_undef hi
    · apply ih _ ha hb tests
      intro y hy eq
      exact (contains y hy eq).resolve_left fun hom => hx (hom ▸ ⟨hy, eq⟩)

def kernel (f g : ℝ → ℝ) (h z : ℝ) :=
  (g z / (f z)^2) * ((2*h - f z) / √(h - f z))

/-- Tests at the ordinary bounces in (4). There is no restriction
on what happens at a critical value or on other bounces at the same height. -/
def Tests (f g : ℝ → ℝ) : Prop :=
  ∀ (h : ℝ), 0 < h → ∀ l r : ℝ, l < r → f l = h → f r = h →
    deriv f l ≠ 0 → deriv f r ≠ 0 → (∀ z ∈ Ioo l r, f z < h) →
    (∫ z in Ioo l r, kernel f g h z) = 0

variable {g : ℝ → ℝ} {H : ℝ}

theorem Profile.noatoms (hf : Profile f) (r : ℝ) :
    ∀ᵐ z ∂volume.restrict (Icc a b), f z ≠ r := by
  rw [ae_restrict_iff' measurableSet_Icc]
  filter_upwards [(hf.level (a := a) (b := b) r).countable.ae_notMem volume] with z hz
  exact fun hm he => hz ⟨hm, he⟩

theorem summed (hf : Profile f) (ha : H < f a) (hb : H < f b) (test : Tests f g) :
    ∀ᵐ h : ℝ, 0 < h → h < H → (∫ z in Icc a b, kernel f g h z) = 0 := by
  filter_upwards [((hf.critical (a := a) (b := b)).image f).countable.ae_notMem volume]
    with h reg
  intro pos hh
  have simple (z : ℝ) (hz : z ∈ Icc a b) (he : f z = h) : deriv f z ≠ 0 :=
    fun h0 => reg ⟨z, ⟨hz, h0⟩, he⟩
  rw [integral_Icc_eq_integral_Ioc]
  refine sum_integrals hf.diff.continuous ?_ _ (hf.level (a := a) (b := b) h)
    (fun x hx eq => ⟨Ioo_subset_Icc_self hx, eq⟩) (hh.trans ha).le (hh.trans hb).le ?_
  · intro z hz
    simp [kernel, Real.sqrt_eq_zero_of_nonpos (sub_nonpos.mpr hz)]
  · intro l r al lr rb fl fr
    exact test h pos l r lr fl fr (simple l ⟨al, lr.le.trans rb⟩ fl)
      (simple r ⟨al.trans lr.le, rb⟩ fr)

variable {F G : ℝ → ℝ → ℝ} {Y : Set ℝ}

/-- A family of parallel segments, with fixed ends in the u coordinate. -/
structure Strip (F G : ℝ → ℝ → ℝ) (Y : Set ℝ) (a b H : ℝ) : Prop where
  data : Segment.Data F G
  yo : IsOpen Y
  yc : IsPreconnected Y
  prof : ∀ y ∈ Y, Profile (F y)
  ends : ∀ y ∈ Y, H < F y a ∧ H < F y b
  tests : ∀ y ∈ Y, Tests (F y) (G y)

theorem Strip.lengths (s : Strip F G Y a b H) {y y' r : ℝ} (hy : y ∈ Y)
    (hy' : y' ∈ Y) (hr : r ∈ Ioo 0 H) :
    (volume.restrict (Icc a b)).real {z | F y z < r} =
    (volume.restrict (Icc a b)).real {z | F y' z < r} :=
  Segment.distribution s.data s.yo s.yc
    (fun t ht r _ => (s.prof t ht).noatoms r)
    (fun t ht => summed (s.prof t ht) (s.ends t ht).1 (s.ends t ht).2 (s.tests t ht))
    hy hy' hr

theorem Strip.finite (s : Strip F G Y a b H) (hne : Y.Nonempty) :
    {u ∈ Ioo 0 H | ∃ y ∈ Y, ∃ x ∈ Ioo a b, F y x = u ∧ HasDerivAt (F y) 0 x}.Finite := by
  obtain ⟨o, ho⟩ := hne
  exact Critical.strip s.data s.yo s.yc
    (fun t ht r _ => (s.prof t ht).noatoms r)
    (fun t ht => summed (s.prof t ht) (s.ends t ht).1 (s.ends t ht).2 (s.tests t ht))
    ho (s.prof o ho).diff (s.prof o ho).critical

#print axioms Bounce.Strip.lengths
#print axioms Bounce.Strip.finite
#check Bounce.Strip.lengths
#check Bounce.Strip.finite

end Bounce
end
