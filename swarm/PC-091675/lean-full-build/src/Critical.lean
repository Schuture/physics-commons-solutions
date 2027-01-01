import Segment
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
A critical value common to parallel segments can be recognized just from the
mass near the value. Local upper estimates at simple roots are combined by
compactness. The converse only needs a vanishing first derivative.
-/
open MeasureTheory Filter Set
open scoped Topology Real
noncomputable section
namespace Critical
def band (f : ℝ → ℝ) (v δ : ℝ) : Set ℝ :=
  {x | f x < v + δ} \ {x | f x < v - δ}

def bounded (μ : Measure ℝ) (f : ℝ → ℝ) (v : ℝ) (s : Set ℝ) : Prop :=
  ∃ K : ℝ, 0 < K ∧ ∀ᶠ δ : ℝ in 𝓝[>] 0, μ.real (band f v δ ∩ s) ≤ K*δ

variable {f : ℝ → ℝ} {a b v δ x : ℝ}

theorem mem_band (x : ℝ) :
    x ∈ band f v δ ↔ v-δ ≤ f x ∧ f x < v+δ := by
  simp only [band, Set.mem_sdiff, Set.mem_ofPred_eq, not_lt, and_comm]

theorem linear_lower {d : ℝ} (hd : HasDerivAt f d x) (hn : d ≠ 0) :
    ∀ᶠ y in 𝓝 x, |d|/2 * |y - x| ≤ |f y - f x| := by
  have hp : 0 < |d|/2 := by positivity
  filter_upwards [hd.isLittleO.def hp] with y hy
  simp only [Real.norm_eq_abs, smul_eq_mul] at hy
  have h := abs_sub_le ((y-x)*d) (f y - f x) 0
  rw [abs_sub_comm ((y-x)*d) (f y - f x), sub_zero, sub_zero, abs_mul] at h
  linarith

theorem local_bound (hd : DifferentiableAt ℝ f x) (h : f x = v → deriv f x ≠ 0) :
    ∃ t ∈ 𝓝 x, bounded (volume.restrict (Icc a b)) f v t := by
  by_cases he : f x = v
  · let c := |deriv f x| / 2
    have hp : 0 < c := half_pos (abs_pos.mpr (h he))
    refine ⟨{y | c * |y-x| ≤ |f y - f x|}, linear_lower hd.hasDerivAt (h he),
      2/c, by positivity, ?_⟩
    filter_upwards [self_mem_nhdsWithin] with δ hδ
    change 0 < δ at hδ
    rw [measureReal_restrict_apply' measurableSet_Icc]
    have he' : x-δ/c ≤ x+δ/c := by linarith [div_pos hδ hp]
    refine le_trans (measureReal_mono (s₂ := Icc (x-δ/c) (x+δ/c)) ?_ isCompact_Icc.measure_lt_top.ne) ?_
    · rintro y ⟨⟨hy, hm⟩, _⟩
      change c * |y-x| ≤ |f y - f x| at hm
      rw [mem_band] at hy
      have hb : |f y - f x| ≤ δ := abs_le.mpr ⟨by linarith [hy.1], by linarith [hy.2]⟩
      have hi : |y-x| ≤ δ/c := (le_div_iff₀' hp).mpr (hm.trans hb)
      rw [abs_le] at hi
      exact ⟨by linarith [hi.1], by linarith [hi.2]⟩
    · rw [Real.volume_real_Icc_of_le he']
      exact le_of_eq (by ring)
  · have hp := abs_pos.mpr (sub_ne_zero.mpr he)
    let t := {y | |f x-v|/2 < |f y-v|}
    have ht : t ∈ 𝓝 x :=
      (hd.continuousAt.sub continuousAt_const).abs.eventually (lt_mem_nhds (half_lt_self hp))
    refine ⟨t, ht, 1, one_pos, ?_⟩
    filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
      (gt_mem_nhds (half_pos hp))] with δ hδ hδ'
    change 0 < δ at hδ
    change δ < |f x-v|/2 at hδ'
    have emp : band f v δ ∩ t = ∅ := by
      apply eq_empty_of_forall_notMem
      rintro y ⟨hy, hm⟩
      rw [mem_band] at hy
      have hb : |f y-v| ≤ δ := abs_le.mpr ⟨by linarith [hy.1], by linarith [hy.2]⟩
      exact (not_lt_of_ge hb) (lt_trans hδ' hm)
    rw [emp, measureReal_empty, one_mul]
    exact hδ.le

theorem regular_bound (hd : Differentiable ℝ f)
    (hr : ∀ x ∈ Icc a b, f x = v → deriv f x ≠ 0) :
    bounded (volume.restrict (Icc a b)) f v (Icc a b) := by
  apply isCompact_Icc.induction_on (p := bounded (volume.restrict (Icc a b)) f v)
  · refine ⟨1, one_pos, ?_⟩
    filter_upwards [self_mem_nhdsWithin] with δ hδ
    simpa using (show 0 < δ from hδ).le
  · rintro s t st ⟨K, hK, ev⟩
    refine ⟨K, hK, ?_⟩
    filter_upwards [ev] with δ hδ
    exact (measureReal_mono (μ := volume.restrict (Icc a b)) (inter_subset_inter_right (band f v δ) st) (measure_ne_top _ _)).trans hδ
  · rintro s t ⟨A, hA, eA⟩ ⟨B, hB, eB⟩
    refine ⟨A+B, add_pos hA hB, ?_⟩
    filter_upwards [eA, eB] with δ sδ tδ
    rw [inter_union_distrib_left, add_mul]
    exact (measureReal_union_le _ _).trans (add_le_add sδ tδ)
  · intro x hx
    obtain ⟨t, ht, ok⟩ := local_bound (a := a) (b := b) (hd x) (hr x hx)
    exact ⟨t, mem_nhdsWithin_of_mem_nhds ht, ok⟩

theorem critical_unbounded (hd : HasDerivAt f 0 x) (hx : x ∈ Ioo a b) :
    ¬ bounded (volume.restrict (Icc a b)) f (f x) (Icc a b) := by
  rintro ⟨K, hK, ev⟩
  have hlin : ∀ᶠ y in 𝓝 x, |f y - f x| ≤ (2*K)⁻¹ * |y-x| := by
    have hp : 0 < (2*K)⁻¹ := by positivity
    simpa only [Real.norm_eq_abs, smul_zero, sub_zero] using hd.isLittleO.def hp
  obtain ⟨r, hr, small⟩ := Metric.eventually_nhds_iff.mp
    (hlin.and (show ∀ᶠ y in 𝓝 x, y ∈ Ioo a b from isOpen_Ioo.mem_nhds hx))
  obtain ⟨δ, upper, hp, hs⟩ := (ev.and ((eventually_mem_nhdsWithin).and
    (mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (div_pos hr hK)) :
      ∀ᶠ t in 𝓝[>] (0 : ℝ), t < r/K))).exists
  change 0 < δ at hp
  have sub : Icc (x-K*δ) (x+K*δ) ⊆ (band f (f x) δ ∩ Icc a b) ∩ Icc a b := by
    rintro y ⟨h1, h2⟩
    have hb : |y-x| ≤ K*δ := abs_le.mpr ⟨by linarith, by linarith⟩
    have dist : dist y x < r := by
      rw [Real.dist_eq]
      exact hb.trans_lt ((lt_div_iff₀' hK).mp hs)
    obtain ⟨hy, hy'⟩ := small dist
    have hy'' := Ioo_subset_Icc_self hy'
    refine ⟨⟨(mem_band y).mpr ?_, hy''⟩, hy''⟩
    have hh : |f y-f x| < δ := by
      apply lt_of_le_of_lt hy
      rw [inv_mul_lt_iff₀ (by positivity : (0 : ℝ) < 2*K)]
      nlinarith [mul_pos hK hp]
    rw [abs_lt] at hh
    exact ⟨by linarith [hh.1], by linarith [hh.2]⟩
  rw [measureReal_restrict_apply' measurableSet_Icc] at upper
  have low := (measureReal_mono (μ := volume) sub
    (measure_ne_top_of_subset inter_subset_right isCompact_Icc.measure_lt_top.ne)).trans upper
  rw [Real.volume_real_Icc_of_le (by linarith [mul_pos hK hp] : x-K*δ ≤ x+K*δ)] at low
  linarith [mul_pos hK hp]

theorem band_eq {g : ℝ → ℝ} {H : ℝ} (hf : Measurable f) (hg : Measurable g)
    (dist : ∀ t ∈ Ioo 0 H, (volume.restrict (Icc a b)).real {z | f z < t} =
       (volume.restrict (Icc a b)).real {z | g z < t}) (hv : v ∈ Ioo 0 H) :
    ∀ᶠ δ in 𝓝[>] (0 : ℝ),
      (volume.restrict (Icc a b)).real (band f v δ ∩ Icc a b) =
      (volume.restrict (Icc a b)).real (band g v δ ∩ Icc a b) := by
  let μ : Measure ℝ := volume.restrict (Icc a b)
  have red (p : ℝ → ℝ) (mp : Measurable p) (δ : ℝ) (hδ : 0 < δ) :
      μ.real (band p v δ ∩ Icc a b) =
      μ.real {x | p x < v+δ} - μ.real {x | p x < v-δ} := by
    have eq : μ.real (band p v δ ∩ Icc a b) = μ.real (band p v δ) := by
      simp only [μ, measureReal_restrict_apply' measurableSet_Icc, inter_assoc, inter_self]
    rw [eq, band, measureReal_sdiff _ (measurableSet_lt mp measurable_const) (measure_ne_top _ _)]
    exact fun x hx => lt_trans (show p x < v-δ from hx) (show v-δ < v+δ by linarith)
  filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (gt_mem_nhds hv.1),
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (sub_pos.mpr hv.2))] with δ hδ h1 h2
  change 0 < δ at hδ
  change δ < v at h1
  change δ < H-v at h2
  have a1 : v+δ ∈ Ioo 0 H := ⟨by linarith, by linarith⟩
  have a2 : v-δ ∈ Ioo 0 H := ⟨by linarith, by linarith⟩
  rw [red f hf δ hδ, red g hg δ hδ]
  exact congrArg₂ (· - ·) (dist _ a1) (dist _ a2)

/-- Every interior critical value below the cutoff is critical on the
reference segment. No analytic parametrization of the critical set is used. -/
theorem transfer {g : ℝ → ℝ} {H : ℝ} (hf : Measurable f) (hg : Differentiable ℝ g)
    (dist : ∀ t ∈ Ioo 0 H, (volume.restrict (Icc a b)).real {z | f z < t} =
       (volume.restrict (Icc a b)).real {z | g z < t})
    (hd : HasDerivAt f 0 x) (hx : x ∈ Ioo a b) (hv : f x ∈ Ioo 0 H) :
    ∃ z ∈ Icc a b, g z = f x ∧ deriv g z = 0 := by
  by_contra! h
  obtain ⟨K, hK, ev⟩ := regular_bound hg h
  apply critical_unbounded hd hx
  refine ⟨K, hK, ?_⟩
  filter_upwards [band_eq hf hg.continuous.measurable dist hv, ev] with δ he le
  exact he.trans_le le

/-- A finite reference set controls all the segments of one strip.
The last hypothesis uses analyticity only for the reference profile,
apart from the no-atoms and summed-drift hypotheses on individual lines. -/
theorem strip {F G : ℝ → ℝ → ℝ} {Y : Set ℝ} {H o : ℝ}
    (reg : Segment.Data F G) (yo : IsOpen Y) (yc : IsPreconnected Y)
    (noatoms : ∀ y ∈ Y, ∀ r ∈ Ioo 0 H, ∀ᵐ z ∂volume.restrict (Icc a b), F y z ≠ r)
    (sum : ∀ y ∈ Y, ∀ᵐ h : ℝ, 0 < h → h < H →
      (∫ z in Icc a b, (G y z / (F y z)^2) * ((2*h - F y z) / √(h - F y z))) = 0)
    (ho : o ∈ Y) (d : Differentiable ℝ (F o))
    (finite : {z ∈ Icc a b | deriv (F o) z = 0}.Finite) :
    {u ∈ Ioo 0 H | ∃ y ∈ Y, ∃ x ∈ Ioo a b, F y x = u ∧ HasDerivAt (F y) 0 x}.Finite := by
  apply (finite.image (F o)).subset
  rintro u ⟨hu, y, hy, x, hx, rfl, hd⟩
  obtain ⟨z, hz, he, he'⟩ := transfer (reg.meas y) d
    (fun _ hr => Segment.distribution reg yo yc noatoms sum hy ho hr) hd hx hu
  exact ⟨z, ⟨hz, he'⟩, he⟩

#print axioms Critical.transfer
#print axioms Critical.strip
#check Critical.strip
end Critical
end
