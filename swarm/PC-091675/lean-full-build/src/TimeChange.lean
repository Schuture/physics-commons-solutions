import Means
import Mathlib.Analysis.Calculus.FDeriv.Extend
import Mathlib.Analysis.Calculus.Deriv.Inverse
import Mathlib.MeasureTheory.Function.JacobianOneDim

/-! The transit time as an integral in the magnetic line coordinate.
The inverse exists on the closed time interval even though the time
density is singular at each end. The derivative formula here is interior. -/
noncomputable section
open Set Function Filter Topology MeasureTheory
namespace Verification
open scoped Interval
variable {l r h a : ℝ} {f : ℝ → ℝ}

theorem extend_leg {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {z v : ℝ → E} {T : ℝ} (pos : 0 < T)
    (cz : ContinuousOn z (Icc 0 T)) (cv : ContinuousOn v (Icc 0 T))
    (der : ∀ t ∈ Ioo (0:ℝ) T, HasDerivAt z (v t) t) (x : ℝ) (hx : x ∈ Icc 0 T) :
    HasDerivWithinAt z (v x) (Icc 0 T) x := by
  have cd : DifferentiableOn ℝ z (Ioo 0 T) :=
    fun t ht => (der t ht).differentiableAt.differentiableWithinAt
  have tv : Tendsto v (𝓝[Ioo 0 T] x) (𝓝 (v x)) := (cv x hx).mono Ioo_subset_Icc_self
  rw [hasDerivWithinAt_iff_hasFDerivWithinAt, ← closure_Ioo pos.ne]
  refine hasFDerivWithinAt_closure_of_tendsto_fderiv cd (convex_Ioo _ _) isOpen_Ioo ?_ ?_
  · rw [closure_Ioo pos.ne]
    exact fun y hy => (cz y hy).mono Ioo_subset_Icc_self
  · have td : Tendsto (deriv z) (𝓝[Ioo 0 T] x) (𝓝 (v x)) :=
      tv.congr' (eventually_mem_nhdsWithin.mono fun t ht => (der t ht).deriv.symm)
    simp only [← toSpanSingleton_deriv]
    exact ((ContinuousLinearMap.toSpanSingletonLIE ℝ E).continuous.tendsto (v x)).comp td

def density (f : ℝ → ℝ) (a h u : ℝ) := a⁻¹ * (1 / (f u * Real.sqrt (h - f u)))

/-- Transit coordinate and its inverse, including the change of variables
for a time integral. -/
theorem time_change (w : Duration.Simple f h l r) (ap : 0 < a) :
    ∃ T : ℝ, 0 < T ∧ ∃ u : ℝ → ℝ,
      ContinuousOn u (Icc 0 T) ∧ u 0 = l ∧ u T = r ∧
      (∀ t ∈ Ioo 0 T, u t ∈ Ioo l r ∧
         HasDerivAt u (f (u t) * (a * Real.sqrt (h - f (u t)))) t) ∧
      (∀ (g : ℝ → ℝ), (∫ t in (0:ℝ)..T, g (u t)) =
        ∫ y in Ioo l r, density f a h y * g y) := by
  let ρ := density f a h
  let τ (y : ℝ) := ∫ z in l..y, ρ z
  have hρ : IntegrableOn ρ (Ioo l r) :=
    (w.weighted (continuous_const (y := (1:ℝ)))).const_mul a⁻¹
  have cρ (y : ℝ) (hy : y ∈ Ioo l r) : ContinuousAt ρ y := by
    have c := w.analytic.continuous.continuousAt (x := y)
    have nf := w.pos y
    have n := Real.sqrt_pos.mpr (sub_pos.mpr (w.inside y hy))
    exact continuousAt_const.mul (continuousAt_const.div
      (c.mul (continuousAt_const.sub c).sqrt) (mul_pos nf n).ne')
  have pρ (y : ℝ) (hy : y ∈ Ioo l r) : 0 < ρ y :=
    mul_pos (inv_pos.mpr ap) (one_div_pos.mpr (mul_pos (w.pos y)
      (Real.sqrt_pos.mpr (sub_pos.mpr (w.inside y hy)))))
  have cτ : ContinuousOn τ (Icc l r) := by
    have e := (integrableOn_Icc_iff_integrableOn_Ioo).mpr hρ
    rw [← uIcc_of_le w.lr.le] at e ⊢
    exact intervalIntegral.continuousOn_primitive_interval e
  have dτ (y : ℝ) (hy : y ∈ Ioo l r) : HasDerivAt τ (ρ y) y := by
    have e : IntervalIntegrable ρ volume l y :=
      (intervalIntegrable_iff_integrableOn_Ioo_of_le hy.1.le).mpr
        (hρ.mono_set (Ioo_subset_Ioo le_rfl hy.2.le))
    exact intervalIntegral.integral_hasDerivAt_right e
      (ContinuousAt.stronglyMeasurableAtFilter isOpen_Ioo cρ y hy) (cρ y hy)
  have inc : StrictMonoOn τ (Icc l r) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc l r) cτ
    rw [interior_Icc]
    intro y hy
    rw [(dτ y hy).deriv]
    exact pρ y hy
  have zero : τ l = 0 := intervalIntegral.integral_same
  have pos : 0 < τ r := zero ▸ inc (left_mem_Icc.mpr w.lr.le) (right_mem_Icc.mpr w.lr.le) w.lr
  have im := cτ.image_Icc_of_monotoneOn w.lr.le inc.monotoneOn
  have op := cτ.image_Ioo_of_strictMonoOn w.lr.le inc
  rw [zero] at im op
  let u := invFunOn τ (Icc l r)
  have inv : LeftInvOn u τ (Icc l r) := inc.injOn.leftInvOn_invFunOn
  have back : RightInvOn u τ (Icc 0 (τ r)) :=
    (show SurjOn τ (Icc l r) (Icc 0 (τ r)) from im.ge).rightInvOn_invFunOn
  have mem : MapsTo u (Icc 0 (τ r)) (Icc l r) := by
    rintro t ht
    obtain ⟨y, hy, rfl⟩ := im.ge ht
    rwa [inv hy]
  have cu : ContinuousOn u (Icc 0 (τ r)) := by
    let v : Icc 0 (τ r) → Icc l r := fun t => ⟨u t, mem t.property⟩
    have emb := (continuousOn_iff_continuous_domRestrict.mp cτ).isClosedEmbedding inc.injOn.injective
    have cv : Continuous v := by
      apply emb.isEmbedding.continuous_iff.mpr
      have hv : (Icc l r).domRestrict τ ∘ v = Subtype.val := funext fun t => back t.property
      rw [hv]
      exact continuous_subtype_val
    exact continuousOn_iff_continuous_domRestrict.mpr (continuous_subtype_val.comp cv)
  refine ⟨τ r,pos,u,cu,zero ▸ inv (left_mem_Icc.mpr w.lr.le),inv (right_mem_Icc.mpr w.lr.le),?_,?_⟩
  · intro t ht
    have inner : u t ∈ Ioo l r := by
      obtain ⟨y,hy,eq⟩ := op.ge ht
      rw [← eq, inv (Ioo_subset_Icc_self hy)]
      exact hy
    have neigh := Icc_mem_nhds ht.1 ht.2
    have hu := HasDerivAt.of_local_left_inverse (cu.continuousAt neigh)
      (dτ _ inner) (pρ _ inner).ne' (eventually_of_mem neigh fun _ hm => back hm)
    have eq : (ρ (u t))⁻¹ = f (u t) * (a * Real.sqrt (h - f (u t))) := by
      simp only [ρ,density,one_div,mul_inv_rev,inv_inv]
      ring
    exact ⟨inner, eq ▸ hu⟩
  · intro g
    have sub := integral_Icc_deriv_smul_of_deriv_nonneg
      (g := fun t => g (u t)) cτ dτ (fun y hy => (pρ y hy).le) w.lr.le
    rw [zero, integral_Icc_eq_integral_Ioo, integral_Icc_eq_integral_Ioc] at sub
    rw [intervalIntegral.integral_of_le pos.le, ← sub]
    apply setIntegral_congr_fun measurableSet_Ioo
    intro y hy
    simp only [inv (Ioo_subset_Icc_self hy),smul_eq_mul,ρ]
end Verification

#print axioms Verification.extend_leg
#print axioms Verification.time_change
