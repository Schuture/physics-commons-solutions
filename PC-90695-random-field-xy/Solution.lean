import RFXY
import Mathlib


open MeasureTheory RFXY
open scoped BigOperators

namespace RFXYProof

instance instProbAngle : IsProbabilityMeasure angleMeasure := by
  constructor
  unfold angleMeasure
  simp only [Measure.smul_apply, Measure.restrict_apply MeasurableSet.univ, Set.univ_inter, Real.volume_Ioc, sub_zero, smul_eq_mul]
  apply ENNReal.inv_mul_cancel
  · simp [Real.pi_pos]
  · exact ENNReal.ofReal_ne_top

instance instProbUniform (L : ℕ) [NeZero L] : IsProbabilityMeasure (uniformAngles L) := by
  unfold uniformAngles; infer_instance

section basic
variable {L : ℕ} [NeZero L]

lemma continuous_energy (H : ℝ) : Continuous fun p : Angles L × Angles L => energy H p.1 p.2 := by
  unfold energy
  fun_prop

lemma continuous_energy_right (H : ℝ) (φ : Angles L) : Continuous fun θ : Angles L => energy H φ θ := by
  unfold energy
  fun_prop

/-- A crude bound for the energy. -/
def eBound (L : ℕ) [NeZero L] (H : ℝ) : ℝ := (∑ _x : Site L, ∑ _i : Fin 3, (1:ℝ)) + |H| * ∑ _x : Site L, (1:ℝ)

lemma abs_energy_le (H : ℝ) (φ θ : Angles L) : |energy H φ θ| ≤ eBound L H := by
  unfold energy eBound
  calc |(-(∑ x : Site L, ∑ i, Real.cos (θ x - θ (x + unit i))) - H * ∑ x : Site L, Real.cos (φ x - θ x))|
      ≤ |(-(∑ x : Site L, ∑ i, Real.cos (θ x - θ (x + unit i))))| + |H * ∑ x : Site L, Real.cos (φ x - θ x)| := abs_sub _ _
    _ ≤ _ := by
        rw [abs_neg, abs_mul]
        gcongr
        · refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun x _ => ?_)
          exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => Real.abs_cos_le_one _)
        · exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => Real.abs_cos_le_one _)

lemma abs_neg_mul_energy_le (β H : ℝ) (φ θ : Angles L) : |-β * energy H φ θ| ≤ |β| * eBound L H := by
  rw [abs_mul, abs_neg]
  gcongr
  exact abs_energy_le H φ θ

lemma weight_le (β H : ℝ) (φ θ : Angles L) : Real.exp (-β * energy H φ θ) ≤ Real.exp (|β| * eBound L H) :=
  Real.exp_le_exp.2 ((le_abs_self _).trans (abs_neg_mul_energy_le β H φ θ))

lemma le_weight (β H : ℝ) (φ θ : Angles L) : Real.exp (-(|β| * eBound L H)) ≤ Real.exp (-β * energy H φ θ) :=
  Real.exp_le_exp.2 (neg_le_of_abs_le (abs_neg_mul_energy_le β H φ θ))

lemma integrable_of_bdd {F : Angles L → ℝ} (hF : Measurable F) {C : ℝ} (hC : ∀ θ, |F θ| ≤ C) :
    Integrable F (uniformAngles L) :=
  Integrable.of_bound hF.aestronglyMeasurable C (Filter.Eventually.of_forall hC)

lemma integrable_mul_weight (β H : ℝ) (φ : Angles L) {F : Angles L → ℝ} (hF : Measurable F) {C : ℝ}
    (hC : ∀ θ, |F θ| ≤ C) :
    Integrable (fun θ => F θ * Real.exp (-β * energy H φ θ)) (uniformAngles L) := by
  have hm : Measurable fun θ => F θ * Real.exp (-β * energy H φ θ) :=
    hF.mul (Real.measurable_exp.comp ((continuous_energy_right H φ).measurable.const_mul _))
  refine integrable_of_bdd hm (C := C * Real.exp (|β| * eBound L H)) fun θ => ?_
  rw [abs_mul, abs_of_pos (Real.exp_pos _)]
  have h0 : 0 ≤ C := (abs_nonneg _).trans (hC θ)
  exact mul_le_mul (hC θ) (weight_le β H φ θ) (Real.exp_pos _).le h0

lemma integrable_weight (β H : ℝ) (φ : Angles L) :
    Integrable (fun θ => Real.exp (-β * energy H φ θ)) (uniformAngles L) := by
  have := integrable_mul_weight β H φ (F := fun _ => 1) measurable_const (C := 1) (by simp)
  simpa using this

lemma partition_pos (β H : ℝ) (φ : Angles L) : 0 < partition β H φ := by
  unfold partition
  have h : (0:ℝ) < ∫ _θ, Real.exp (-(|β| * eBound L H)) ∂uniformAngles L := by
    simp [Real.exp_pos]
  exact h.trans_le (integral_mono (integrable_const _) (integrable_weight β H φ) (le_weight β H φ))

lemma gibbs_const (β H : ℝ) (φ : Angles L) (c : ℝ) : gibbs β H φ (fun _ => c) = c := by
  unfold gibbs
  rw [integral_const_mul]
  exact mul_div_cancel_right₀ _ (partition_pos β H φ).ne'

lemma gibbs_mono (β H : ℝ) (φ : Angles L) {F G : Angles L → ℝ} (hF : Measurable F) (hG : Measurable G)
    {C D : ℝ} (hC : ∀ θ, |F θ| ≤ C) (hD : ∀ θ, |G θ| ≤ D) (h : ∀ θ, F θ ≤ G θ) :
    gibbs β H φ F ≤ gibbs β H φ G := by
  unfold gibbs
  refine div_le_div_of_nonneg_right ?_ (partition_pos β H φ).le
  refine integral_mono (integrable_mul_weight β H φ hF hC) (integrable_mul_weight β H φ hG hD) fun θ => ?_
  exact mul_le_mul_of_nonneg_right (h θ) (Real.exp_pos _).le

lemma abs_gibbs_le (β H : ℝ) (φ : Angles L) {F : Angles L → ℝ} (hF : Measurable F)
    {C : ℝ} (hC : ∀ θ, |F θ| ≤ C) : |gibbs β H φ F| ≤ C := by
  have h0 : 0 ≤ C := (abs_nonneg _).trans (hC 0)
  rw [abs_le]
  constructor
  · rw [← gibbs_const β H φ (-C)]
    exact gibbs_mono β H φ measurable_const hF (C := C) (D := C) (by simp [abs_of_nonneg h0]) hC (fun θ => (abs_le.1 (hC θ)).1)
  · rw [← gibbs_const β H φ C]
    exact gibbs_mono β H φ hF measurable_const (C := C) (D := C) hC (by simp [abs_of_nonneg h0]) (fun θ => (abs_le.1 (hC θ)).2)

end basic

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators

set_option linter.unusedSectionVars false

namespace RFXYProof

section joint
variable {L : ℕ} [NeZero L]

lemma continuous_weight (β H : ℝ) :
    Continuous fun p : Angles L × Angles L => Real.exp (-β * energy H p.1 p.2) :=
  Real.continuous_exp.comp (continuous_const.mul (continuous_energy H))

lemma measurable_partition (β H : ℝ) : Measurable fun φ : Angles L => partition β H φ := by
  unfold partition
  exact ((continuous_weight (L := L) β H).stronglyMeasurable.integral_prod_right' (ν := uniformAngles L)).measurable

/-- Joint density of disorder and spins. -/
noncomputable def dens (β H : ℝ) (p : Angles L × Angles L) : ℝ :=
  Real.exp (-β * energy H p.1 p.2) / partition β H p.1

lemma measurable_dens (β H : ℝ) : Measurable (dens (L := L) β H) :=
  (continuous_weight β H).measurable.div ((measurable_partition β H).comp measurable_fst)

lemma dens_nonneg (β H : ℝ) (p : Angles L × Angles L) : 0 ≤ dens β H p :=
  div_nonneg (Real.exp_pos _).le (partition_pos β H p.1).le

lemma le_partition (β H : ℝ) (φ : Angles L) : Real.exp (-(|β| * eBound L H)) ≤ partition β H φ := by
  unfold partition
  have h : Real.exp (-(|β| * eBound L H)) = ∫ _θ, Real.exp (-(|β| * eBound L H)) ∂uniformAngles L := by
    simp
  rw [h]
  exact integral_mono (integrable_const _) (integrable_weight β H φ) (le_weight β H φ)

lemma dens_le (β H : ℝ) (p : Angles L × Angles L) :
    dens β H p ≤ Real.exp (|β| * eBound L H) / Real.exp (-(|β| * eBound L H)) :=
  div_le_div₀ (Real.exp_pos _).le (weight_le β H p.1 p.2) (Real.exp_pos _) (le_partition β H p.1)

/-- Joint law of the disorder and the spins. -/
noncomputable def joint (L : ℕ) [NeZero L] (β H : ℝ) : Measure (Angles L × Angles L) :=
  ((uniformAngles L).prod (uniformAngles L)).withDensity fun p => ENNReal.ofReal (dens β H p)

lemma integral_joint (β H : ℝ) {F : Angles L × Angles L → ℝ} (hF : Measurable F) {C : ℝ}
    (hC : ∀ p, |F p| ≤ C) :
    ∫ p, F p ∂joint L β H = ∫ φ, gibbs β H φ (fun θ => F (φ, θ)) ∂uniformAngles L := by
  unfold joint
  have hm : Measurable fun p : Angles L × Angles L => ENNReal.ofReal (dens β H p) :=
    (measurable_dens β H).ennreal_ofReal
  rw [integral_withDensity_eq_integral_toReal_smul hm (Filter.Eventually.of_forall fun p => ENNReal.ofReal_lt_top)]
  have hi : Integrable (fun p : Angles L × Angles L => (ENNReal.ofReal (dens β H p)).toReal • F p)
      ((uniformAngles L).prod (uniformAngles L)) := by
    refine Integrable.of_bound (C := Real.exp (|β| * eBound L H) / Real.exp (-(|β| * eBound L H)) * C)
      ((hm.ennreal_toReal.smul hF).aestronglyMeasurable) (Filter.Eventually.of_forall fun p => ?_)
    rw [ENNReal.toReal_ofReal (dens_nonneg β H p), smul_eq_mul, Real.norm_eq_abs, abs_mul,
      abs_of_nonneg (dens_nonneg β H p)]
    exact mul_le_mul (dens_le β H p) (hC p) (abs_nonneg _) ((dens_nonneg β H p).trans (dens_le β H p))
  rw [integral_prod _ hi]
  refine integral_congr_ae (Filter.Eventually.of_forall fun φ => ?_)
  simp only [ENNReal.toReal_ofReal (dens_nonneg _ _ _), smul_eq_mul]
  unfold gibbs dens
  rw [← integral_div]
  refine integral_congr_ae (Filter.Eventually.of_forall fun θ => ?_)
  simp only
  ring

instance instFiniteJoint (β H : ℝ) : IsFiniteMeasure (joint L β H) := by
  unfold joint
  apply isFiniteMeasure_withDensity_ofReal
  exact (Integrable.of_bound (C := Real.exp (|β| * eBound L H) / Real.exp (-(|β| * eBound L H)))
    (measurable_dens β H).aestronglyMeasurable (Filter.Eventually.of_forall fun p => by
      rw [Real.norm_eq_abs, abs_of_nonneg (dens_nonneg β H p)]; exact dens_le β H p)).2

instance instProbJoint (β H : ℝ) : IsProbabilityMeasure (joint L β H) := by
  constructor
  have h := integral_joint (L := L) β H (F := fun _ => 1) measurable_const (C := 1) (by simp)
  simp only [gibbs_const, integral_const, smul_eq_mul, mul_one, Measure.real, measure_univ, ENNReal.toReal_one] at h
  have h2 : (joint L β H) Set.univ ≠ ⊤ := measure_ne_top _ _
  rw [← ENNReal.ofReal_toReal h2, h, ENNReal.ofReal_one]

lemma integral_joint_fst (β H : ℝ) {F : Angles L → ℝ} (hF : Measurable F) {C : ℝ}
    (hC : ∀ p, |F p| ≤ C) :
    ∫ p, F p.1 ∂joint L β H = ∫ φ, F φ ∂uniformAngles L := by
  rw [integral_joint β H (F := fun p => F p.1) (hF.comp measurable_fst) (C := C) (fun p => hC p.1)]
  simp only [gibbs_const]

lemma quenched_eq (β H : ℝ) {F : Angles L → ℝ} (hF : Measurable F) {C : ℝ}
    (hC : ∀ p, |F p| ≤ C) :
    quenched L β H F = ∫ p, F p.2 ∂joint L β H := by
  rw [integral_joint β H (F := fun p => F p.2) (hF.comp measurable_snd) (C := C) (fun p => hC p.2)]
  rfl

/-- Translation of configurations, as a measurable equivalence. -/
def shiftE (z : Site L) : Angles L ≃ᵐ Angles L :=
  MeasurableEquiv.piCongrLeft (fun _ : Site L => ℝ) (Equiv.addRight z).symm

lemma shiftE_apply (z : Site L) (φ : Angles L) (x : Site L) : shiftE z φ x = φ (x + z) := by
  have h := Equiv.piCongrLeft_apply_apply (fun _ : Site L => ℝ) (Equiv.addRight z).symm φ (x + z)
  have h2 : (Equiv.addRight z).symm (x + z) = x := by simp
  rw [h2] at h
  exact h

lemma measurePreserving_shiftE (z : Site L) :
    MeasurePreserving (shiftE z) (uniformAngles L) (uniformAngles L) :=
  measurePreserving_piCongrLeft (α := fun _ : Site L => ℝ) (fun _ : Site L => angleMeasure) (Equiv.addRight z).symm

lemma energy_shift (H : ℝ) (z : Site L) (φ θ : Angles L) :
    energy H (shiftE z φ) (shiftE z θ) = energy H φ θ := by
  unfold energy
  simp only [shiftE_apply]
  congr 1
  · congr 1
    rw [← Equiv.sum_comp (Equiv.addRight z) (fun x => ∑ i, Real.cos (θ x - θ (x + unit i)))]
    simp only [Equiv.coe_addRight, add_right_comm]
  · congr 1
    rw [← Equiv.sum_comp (Equiv.addRight z) (fun x => Real.cos (φ x - θ x))]
    simp only [Equiv.coe_addRight]

lemma integral_shift (z : Site L) (F : Angles L → ℝ) :
    ∫ θ, F (shiftE z θ) ∂uniformAngles L = ∫ θ, F θ ∂uniformAngles L :=
  (measurePreserving_shiftE z).integral_comp' F

lemma partition_shift (β H : ℝ) (z : Site L) (φ : Angles L) :
    partition β H (shiftE z φ) = partition β H φ := by
  unfold partition
  rw [← integral_shift z]
  simp only [energy_shift]

lemma gibbs_shift (β H : ℝ) (z : Site L) (φ : Angles L) (F : Angles L → ℝ) :
    gibbs β H (shiftE z φ) F = gibbs β H φ (fun θ => F (shiftE z θ)) := by
  unfold gibbs
  rw [partition_shift, ← integral_shift z]
  simp only [energy_shift]

lemma integral_joint_shift (β H : ℝ) (z : Site L) {F : Angles L × Angles L → ℝ} (hF : Measurable F) {C : ℝ}
    (hC : ∀ p, |F p| ≤ C) :
    ∫ p, F (shiftE z p.1, shiftE z p.2) ∂joint L β H = ∫ p, F p ∂joint L β H := by
  rw [integral_joint β H hF hC, integral_joint β H (F := fun p => F (shiftE z p.1, shiftE z p.2))
    (hF.comp (((shiftE z).measurable.comp measurable_fst).prodMk ((shiftE z).measurable.comp measurable_snd)))
    (C := C) (fun p => hC _), ← integral_shift z (fun φ => gibbs β H φ fun θ => F (φ, θ))]
  simp only [gibbs_shift]

end joint

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators

set_option linter.unusedSectionVars false

namespace RFXYProof

section L2
variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}

lemma cs_sq {X Y : Ω → ℝ} (hX : MemLp X 2 P) (hY : MemLp Y 2 P) :
    (∫ ω, X ω * Y ω ∂P) ^ 2 ≤ (∫ ω, X ω ^ 2 ∂P) * ∫ ω, Y ω ^ 2 ∂P := by
  have hXY : Integrable (fun ω => X ω * Y ω) P := hX.integrable_mul hY
  have hX2 : Integrable (fun ω => X ω ^ 2) P := hX.integrable_sq
  have hY2 : Integrable (fun ω => Y ω ^ 2) P := hY.integrable_sq
  have key : ∀ t : ℝ, 0 ≤ (∫ ω, Y ω ^ 2 ∂P) * (t * t) + (2 * ∫ ω, X ω * Y ω ∂P) * t + ∫ ω, X ω ^ 2 ∂P := by
    intro t
    have h : ∫ ω, (X ω + t * Y ω) ^ 2 ∂P =
        (∫ ω, Y ω ^ 2 ∂P) * (t * t) + (2 * ∫ ω, X ω * Y ω ∂P) * t + ∫ ω, X ω ^ 2 ∂P := by
      have h1 : (fun ω => (X ω + t * Y ω) ^ 2) = fun ω => ((t * t) * Y ω ^ 2 + (2 * t) * (X ω * Y ω)) + X ω ^ 2 := by
        funext ω; ring
      have i1 : Integrable (fun ω => (t * t) * Y ω ^ 2 + (2 * t) * (X ω * Y ω)) P :=
        (hY2.const_mul _).add (hXY.const_mul _)
      rw [h1, integral_add i1 hX2,
        integral_add (hY2.const_mul _) (hXY.const_mul _), integral_const_mul, integral_const_mul]
      ring
    rw [← h]
    exact integral_nonneg fun ω => sq_nonneg _
  have := discrim_le_zero key
  unfold discrim at this
  nlinarith

lemma cs_sqrt {X Y : Ω → ℝ} (hX : MemLp X 2 P) (hY : MemLp Y 2 P) :
    ∫ ω, X ω * Y ω ∂P ≤ √(∫ ω, X ω ^ 2 ∂P) * √(∫ ω, Y ω ^ 2 ∂P) := by
  rw [← Real.sqrt_mul (integral_nonneg fun ω => sq_nonneg _)]
  exact Real.le_sqrt_of_sq_le (cs_sq hX hY)

end L2

/-- The two trigonometric components. -/
structure Trig (g : ℝ → ℝ) : Prop where
  cont : Continuous g
  bdd : ∀ t, |g t| ≤ 1
  mean : ∫ t, g t ∂angleMeasure = 0

lemma integral_angle (g : ℝ → ℝ) :
    ∫ t, g t ∂angleMeasure = (2 * Real.pi)⁻¹ * ∫ t in (0:ℝ)..(2 * Real.pi), g t := by
  unfold angleMeasure
  rw [integral_smul_measure, intervalIntegral.integral_of_le (by positivity)]
  rw [ENNReal.toReal_inv, ENNReal.toReal_ofReal (by positivity), smul_eq_mul]

lemma trig_cos : Trig Real.cos := ⟨Real.continuous_cos, Real.abs_cos_le_one, by
  rw [integral_angle, integral_cos]; simp⟩

lemma trig_sin : Trig Real.sin := ⟨Real.continuous_sin, Real.abs_sin_le_one, by
  rw [integral_angle, integral_sin]; simp⟩

section joint
variable {L : ℕ} [NeZero L] {β H : ℝ} {g : ℝ → ℝ}

/-- Translation of disorder and spins. -/
def shiftP (z : Site L) : (Angles L × Angles L) ≃ᵐ (Angles L × Angles L) :=
  MeasurableEquiv.prodCongr (shiftE z) (shiftE z)

lemma shiftP_fst (z : Site L) (p : Angles L × Angles L) (x : Site L) : (shiftP z p).1 x = p.1 (x + z) :=
  shiftE_apply z p.1 x

lemma shiftP_snd (z : Site L) (p : Angles L × Angles L) (x : Site L) : (shiftP z p).2 x = p.2 (x + z) :=
  shiftE_apply z p.2 x

lemma measurePreserving_shiftP (β H : ℝ) (z : Site L) :
    MeasurePreserving (shiftP z) (joint L β H) (joint L β H) := by
  refine ⟨(shiftP z).measurable, ?_⟩
  ext A hA
  rw [Measure.map_apply (shiftP z).measurable hA]
  have h := integral_joint_shift β H z (F := A.indicator fun _ => (1:ℝ)) (measurable_const.indicator hA) (C := 1)
    (fun p => by by_cases h : p ∈ A <;> simp [h])
  have h1 : (fun p : Angles L × Angles L => A.indicator (fun _ => (1:ℝ)) (shiftE z p.1, shiftE z p.2)) =
      ((shiftP z) ⁻¹' A).indicator fun _ => (1:ℝ) := by
    funext p
    rfl
  rw [h1, integral_indicator hA, integral_indicator ((shiftP z).measurable hA)] at h
  simp only [integral_const, smul_eq_mul, mul_one, Measure.real, Measure.restrict_apply MeasurableSet.univ, Set.univ_inter] at h
  rw [← ENNReal.ofReal_toReal (measure_ne_top (joint L β H) A), ← h, ENNReal.ofReal_toReal (measure_ne_top _ _)]

lemma integral_shiftP (β H : ℝ) (z : Site L) (F : Angles L × Angles L → ℝ) :
    ∫ p, F (shiftP z p) ∂joint L β H = ∫ p, F p ∂joint L β H :=
  (measurePreserving_shiftP β H z).integral_comp' F

lemma memLp_S (hg : Trig g) (x : Site L) : MemLp (fun p : Angles L × Angles L => g (p.2 x)) 2 (joint L β H) :=
  MemLp.of_bound (hg.cont.measurable.comp ((measurable_pi_apply x).comp measurable_snd)).aestronglyMeasurable 1
    (Filter.Eventually.of_forall fun _ => hg.bdd _)

lemma memLp_N (hg : Trig g) (x : Site L) : MemLp (fun p : Angles L × Angles L => g (p.1 x)) 2 (joint L β H) :=
  MemLp.of_bound (hg.cont.measurable.comp ((measurable_pi_apply x).comp measurable_fst)).aestronglyMeasurable 1
    (Filter.Eventually.of_forall fun _ => hg.bdd _)

/-- Mean square increment of one component of the spin. -/
noncomputable def dsq (L : ℕ) [NeZero L] (β H : ℝ) (g : ℝ → ℝ) (x y : Site L) : ℝ :=
  ∫ p, (g (p.2 x) - g (p.2 y)) ^ 2 ∂joint L β H

lemma dsq_nonneg (x y : Site L) : 0 ≤ dsq L β H g x y := integral_nonneg fun _ => sq_nonneg _

lemma dsq_shift (x y z : Site L) : dsq L β H g (x + z) (y + z) = dsq L β H g x y := by
  unfold dsq
  rw [← integral_shiftP β H z fun p : Angles L × Angles L => (g (p.2 x) - g (p.2 y)) ^ 2]
  simp only [shiftP_snd]

lemma dsq_path (hg : Trig g) (x e : Site L) (n : ℕ) :
    dsq L β H g x (x + n • e) ≤ (n:ℝ) ^ 2 * dsq L β H g 0 e := by
  have hm : ∀ y z : Site L, Integrable (fun p : Angles L × Angles L => (g (p.2 y) - g (p.2 z)) ^ 2) (joint L β H) :=
    fun y z => ((memLp_S hg y).sub (memLp_S hg z)).integrable_sq
  have h1 : ∀ p : Angles L × Angles L, (g (p.2 x) - g (p.2 (x + n • e))) ^ 2 ≤
      (n:ℝ) * ∑ j ∈ Finset.range n, (g (p.2 (x + j • e)) - g (p.2 (x + (j + 1) • e))) ^ 2 := by
    intro p
    have h2 := Finset.sum_range_sub' (fun j => g (p.2 (x + j • e))) n
    simp only [zero_smul, add_zero] at h2
    rw [← h2]
    have h3 := sq_sum_le_card_mul_sum_sq (s := Finset.range n) (f := fun j => g (p.2 (x + j • e)) - g (p.2 (x + (j + 1) • e)))
    simpa using h3
  have hsum : Integrable (fun p : Angles L × Angles L =>
      ∑ j ∈ Finset.range n, (g (p.2 (x + j • e)) - g (p.2 (x + (j + 1) • e))) ^ 2) (joint L β H) :=
    integrable_finsetSum _ fun j _ => hm _ _
  have h4 : dsq L β H g x (x + n • e) ≤ ∫ p, (n:ℝ) * ∑ j ∈ Finset.range n,
      (g (p.2 (x + j • e)) - g (p.2 (x + (j + 1) • e))) ^ 2 ∂joint L β H :=
    integral_mono (hm _ _) (hsum.const_mul _) h1
  refine h4.trans ?_
  rw [integral_const_mul, integral_finsetSum _ fun j _ => hm _ _]
  have h5 : ∀ j ∈ Finset.range n, ∫ p, (g (p.2 (x + j • e)) - g (p.2 (x + (j + 1) • e))) ^ 2 ∂joint L β H = dsq L β H g 0 e := by
    intro j _
    have := dsq_shift (L := L) (β := β) (H := H) (g := g) 0 e (x + j • e)
    rw [← this]
    unfold dsq
    have e1 : (0 : Site L) + (x + j • e) = x + j • e := by abel
    have e2 : e + (x + j • e) = x + (j + 1) • e := by rw [add_smul, one_smul]; abel
    rw [e1, e2]
  rw [Finset.sum_congr rfl h5]
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  apply le_of_eq; ring

/-- The disorder variables at different sites are orthogonal. -/
lemma integral_N_mul (hg : Trig g) {x y : Site L} (hxy : x ≠ y) :
    ∫ p, g (p.1 x) * g (p.1 y) ∂joint L β H = 0 := by
  rw [integral_joint_fst β H (F := fun φ : Angles L => g (φ x) * g (φ y))
    ((hg.cont.measurable.comp (measurable_pi_apply x)).mul (hg.cont.measurable.comp (measurable_pi_apply y))) (C := 1)
    (fun φ => by rw [abs_mul]; exact mul_le_one₀ (hg.bdd _) (abs_nonneg _) (hg.bdd _))]
  have hind : ProbabilityTheory.iIndepFun (fun (i : Site L) (φ : Angles L) => g (φ i)) (uniformAngles L) := by
    unfold uniformAngles
    exact ProbabilityTheory.iIndepFun_pi (μ := fun _ : Site L => angleMeasure) (X := fun _ => g)
      (fun _ => hg.cont.measurable.aemeasurable)
  have h1 := (hind.indepFun hxy).integral_fun_mul_eq_mul_integral
    (hg.cont.measurable.comp (measurable_pi_apply x)).aestronglyMeasurable
    (hg.cont.measurable.comp (measurable_pi_apply y)).aestronglyMeasurable
  rw [h1]
  have h2 : ∫ φ, g (φ x) ∂uniformAngles L = 0 := by
    unfold uniformAngles
    rw [integral_comp_eval (μ := fun _ : Site L => angleMeasure) (i := x) (f := g) hg.cont.aestronglyMeasurable]
    exact hg.mean
  rw [h2, zero_mul]

lemma integral_N (hg : Trig g) (x : Site L) : ∫ φ, g (φ x) ∂uniformAngles L = 0 := by
  unfold uniformAngles
  rw [integral_comp_eval (μ := fun _ : Site L => angleMeasure) (i := x) (f := g) hg.cont.aestronglyMeasurable]
  exact hg.mean

lemma integral_sumN_sq (hg : Trig g) (B : Finset (Site L)) :
    ∫ p, (∑ y ∈ B, g (p.1 (-y))) ^ 2 ∂joint L β H ≤ B.card := by
  have h1 : ∀ p : Angles L × Angles L, (∑ y ∈ B, g (p.1 (-y))) ^ 2 = ∑ y ∈ B, ∑ z ∈ B, g (p.1 (-y)) * g (p.1 (-z)) := by
    intro p; rw [sq, Finset.sum_mul_sum]
  have hi : ∀ y z : Site L, Integrable (fun p : Angles L × Angles L => g (p.1 y) * g (p.1 z)) (joint L β H) :=
    fun y z => (memLp_N hg y).integrable_mul (memLp_N hg z)
  simp only [h1]
  rw [integral_finsetSum _ fun y _ => integrable_finsetSum _ fun z _ => hi _ _]
  have h2 : ∀ y ∈ B, ∫ p, ∑ z ∈ B, g (p.1 (-y)) * g (p.1 (-z)) ∂joint L β H ≤ 1 := by
    intro y hy
    rw [integral_finsetSum _ fun z _ => hi _ _, Finset.sum_eq_single_of_mem y hy fun z _ hz => ?_]
    · calc ∫ p, g (p.1 (-y)) * g (p.1 (-y)) ∂joint L β H ≤ ∫ _p, (1:ℝ) ∂joint L β H := by
            refine integral_mono (hi _ _) (integrable_const _) fun p => ?_
            have := hg.bdd (p.1 (-y))
            rw [← sq]
            exact (sq_le_one_iff_abs_le_one _).2 this
        _ = 1 := by simp
    · exact integral_N_mul hg (fun h => hz (neg_injective h).symm)
  calc _ ≤ ∑ y ∈ B, (1:ℝ) := Finset.sum_le_sum h2
    _ = _ := by simp

end joint

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators

set_option linter.unusedSectionVars false

namespace RFXYProof

section boxes
variable {L : ℕ} [NeZero L] {β H : ℝ} {g : ℝ → ℝ}

/-- Correlation of the field at the origin with the spin at `y`. -/
noncomputable def ns (L : ℕ) [NeZero L] (β H : ℝ) (g : ℝ → ℝ) (y : Site L) : ℝ :=
  ∫ p, g (p.1 0) * g (p.2 y) ∂joint L β H

lemma ns_eq (y z : Site L) : ns L β H g (y + z) = ∫ p, g (p.1 (-y)) * g (p.2 z) ∂joint L β H := by
  unfold ns
  rw [← integral_shiftP β H (-y) fun p : Angles L × Angles L => g (p.1 0) * g (p.2 (y + z))]
  simp only [shiftP_snd, shiftP_fst]
  have e1 : (0 : Site L) + -y = -y := by abel
  have e2 : y + z + -y = z := by abel
  rw [e1, e2]

/-- Sum over a box. -/
noncomputable def nsum (L : ℕ) [NeZero L] (β H : ℝ) (g : ℝ → ℝ) (B : Finset (Site L)) : ℝ := ∑ y ∈ B, ns L β H g y

lemma memLp_sumN (hg : Trig g) (B : Finset (Site L)) :
    MemLp (fun p : Angles L × Angles L => ∑ y ∈ B, g (p.1 (-y))) 2 (joint L β H) :=
  memLp_finsetSum _ fun y _ => memLp_N hg (-y)

lemma nsum_diff (hg : Trig g) (B : Finset (Site L)) (z : Site L) :
    ∑ y ∈ B, ns L β H g y - ∑ y ∈ B, ns L β H g (y + z) ≤ √(B.card) * √(dsq L β H g 0 z) := by
  have h1 : ∀ y : Site L, ns L β H g y = ∫ p, g (p.1 (-y)) * g (p.2 0) ∂joint L β H := by
    intro y; have := ns_eq (L := L) (β := β) (H := H) (g := g) y 0; rwa [add_zero] at this
  have hi : ∀ y z : Site L, Integrable (fun p : Angles L × Angles L => g (p.1 y) * g (p.2 z)) (joint L β H) :=
    fun y z => (memLp_N hg y).integrable_mul (memLp_S hg z)
  have h2 : ∑ y ∈ B, ns L β H g y - ∑ y ∈ B, ns L β H g (y + z) =
      ∫ p, (∑ y ∈ B, g (p.1 (-y))) * (g (p.2 0) - g (p.2 z)) ∂joint L β H := by
    have h3 : ∀ y : Site L, ns L β H g (y + z) = ∫ p, g (p.1 (-y)) * g (p.2 z) ∂joint L β H := fun y => ns_eq y z
    simp only [h3]
    simp only [h1]
    rw [← Finset.sum_sub_distrib]
    simp only [mul_sub, Finset.sum_mul]
    rw [integral_sub (integrable_finsetSum _ fun y _ => hi _ _) (integrable_finsetSum _ fun y _ => hi _ _),
      integral_finsetSum _ fun y _ => hi _ _, integral_finsetSum _ fun y _ => hi _ _, Finset.sum_sub_distrib]
  rw [h2]
  refine (cs_sqrt (memLp_sumN hg B) ((memLp_S hg 0).sub (memLp_S hg z))).trans ?_
  exact mul_le_mul (Real.sqrt_le_sqrt (integral_sumN_sq hg B)) le_rfl (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)

lemma nsum_le (hg : Trig g) (B : Finset (Site L)) : ∑ y ∈ B, ns L β H g y ≤ √(B.card) := by
  have h1 : ∀ y : Site L, ns L β H g y = ∫ p, g (p.1 (-y)) * g (p.2 0) ∂joint L β H := by
    intro y; have := ns_eq (L := L) (β := β) (H := H) (g := g) y 0; rwa [add_zero] at this
  have hi : ∀ y z : Site L, Integrable (fun p : Angles L × Angles L => g (p.1 y) * g (p.2 z)) (joint L β H) :=
    fun y z => (memLp_N hg y).integrable_mul (memLp_S hg z)
  simp only [h1]
  rw [← integral_finsetSum _ fun y _ => hi _ _]
  simp only [← Finset.sum_mul]
  refine (cs_sqrt (memLp_sumN hg B) (memLp_S hg 0)).trans ?_
  have h3 : ∫ p, g (p.2 0) ^ 2 ∂joint L β H ≤ 1 := by
    calc _ ≤ ∫ _p, (1:ℝ) ∂joint L β H := by
          refine integral_mono ((memLp_S hg 0).integrable_sq) (integrable_const _) fun p => ?_
          exact (sq_le_one_iff_abs_le_one _).2 (hg.bdd _)
      _ = 1 := by simp
  calc _ ≤ √(B.card) * √1 := mul_le_mul (Real.sqrt_le_sqrt (integral_sumN_sq hg B)) (Real.sqrt_le_sqrt h3) (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
    _ = _ := by simp

/-- Average over a set. -/
noncomputable def nav (L : ℕ) [NeZero L] (β H : ℝ) (g : ℝ → ℝ) (B : Finset (Site L)) : ℝ :=
  (∑ y ∈ B, ns L β H g y) / B.card

lemma nav_le (hg : Trig g) (B : Finset (Site L)) (hB : B.Nonempty) : nav L β H g B ≤ 1 / √(B.card) := by
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  unfold nav
  rw [div_le_div_iff₀ hc (Real.sqrt_pos.2 hc), one_mul]
  calc _ ≤ √(B.card) * √(B.card) := mul_le_mul_of_nonneg_right (nsum_le hg B) (Real.sqrt_nonneg _)
    _ = _ := Real.mul_self_sqrt hc.le

/-- Doubling step. -/
lemma nav_step (hg : Trig g) (B B' : Finset (Site L)) (z : Site L) (hB : B.Nonempty)
    (hd : Disjoint B (B.map (Equiv.addRight z).toEmbedding)) (hB' : B' = B ∪ B.map (Equiv.addRight z).toEmbedding) :
    B'.card = 2 * B.card ∧ nav L β H g B ≤ nav L β H g B' + 1 / 2 * (1 / √(B.card)) * √(dsq L β H g 0 z) := by
  have hcard : B'.card = 2 * B.card := by
    rw [hB', Finset.card_union_of_disjoint hd, Finset.card_map]; ring
  refine ⟨hcard, ?_⟩
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  have hsum : ∑ y ∈ B', ns L β H g y = ∑ y ∈ B, ns L β H g y + ∑ y ∈ B, ns L β H g (y + z) := by
    rw [hB', Finset.sum_union hd, Finset.sum_map]; rfl
  have h1 := nsum_diff (β := β) (H := H) hg B z
  unfold nav
  rw [hsum, hcard]
  push_cast
  have hs : √(B.card : ℝ) * √(B.card : ℝ) = B.card := Real.mul_self_sqrt hc.le
  have hsp : 0 < √(B.card : ℝ) := Real.sqrt_pos.2 hc
  set A := ∑ y ∈ B, ns L β H g y
  set A' := ∑ y ∈ B, ns L β H g (y + z)
  set D := √(dsq L β H g 0 z)
  have h2 : A / B.card - (A + A') / (2 * B.card) = (A - A') / (2 * B.card) := by
    field_simp; ring
  have h3 : (A - A') / (2 * B.card) ≤ √(B.card) * D / (2 * B.card) := by gcongr
  have h4 : √(B.card) * D / (2 * (B.card : ℝ)) = 1 / 2 * (1 / √(B.card)) * D := by
    nth_rewrite 2 [← hs]
    field_simp
  linarith

/-- Boxes with one corner at the origin. -/
def boxS (L : ℕ) [NeZero L] (m : Fin 3 → ℕ) : Finset (Site L) := Finset.univ.filter fun x => ∀ i, (x i).val < m i

lemma mem_boxS {m : Fin 3 → ℕ} {x : Site L} : x ∈ boxS L m ↔ ∀ i, (x i).val < m i := by simp [boxS]

lemma boxS_nonempty {m : Fin 3 → ℕ} (hm : ∀ i, 0 < m i) : (boxS L m).Nonempty :=
  ⟨0, mem_boxS.2 fun i => by simpa using hm i⟩

lemma smul_unit_same (n : ℕ) (i : Fin 3) : (n • (unit i : Site L)) i = (n : ZMod L) := by
  simp [unit]

lemma smul_unit_ne (n : ℕ) {i j : Fin 3} (h : j ≠ i) : (n • (unit i : Site L)) j = 0 := by
  simp [unit, h]

lemma box_double {m : Fin 3 → ℕ} (i : Fin 3) (hm : 0 < m i) (hL : 2 * m i ≤ L) :
    Disjoint (boxS L m) ((boxS L m).map (Equiv.addRight (m i • (unit i : Site L))).toEmbedding) ∧
    boxS L (Function.update m i (2 * m i)) =
      boxS L m ∪ (boxS L m).map (Equiv.addRight (m i • (unit i : Site L))).toEmbedding := by
  have hlt : m i < L := by omega
  have hv : ((m i : ℕ) : ZMod L).val = m i := ZMod.val_natCast_of_lt hlt
  constructor
  · rw [Finset.disjoint_left]
    intro x hx hx'
    rw [Finset.mem_map] at hx'
    obtain ⟨y, hy, rfl⟩ := hx'
    have h1 := mem_boxS.1 hx i
    have h2 := mem_boxS.1 hy i
    simp only [Equiv.coe_toEmbedding, Equiv.coe_addRight, Pi.add_apply, smul_unit_same] at h1
    rw [ZMod.val_add_of_lt (by rw [hv]; omega), hv] at h1
    omega
  · ext x
    rw [Finset.mem_union, Finset.mem_map]
    constructor
    · intro hx
      have hx := mem_boxS.1 hx
      by_cases h : (x i).val < m i
      · left
        refine mem_boxS.2 fun j => ?_
        by_cases hj : j = i
        · rw [hj]; exact h
        · have := hx j; rwa [Function.update_of_ne hj] at this
      · right
        refine ⟨x - m i • (unit i : Site L), mem_boxS.2 fun j => ?_, by simp⟩
        by_cases hj : j = i
        · subst hj
          have := hx j
          rw [Function.update_self] at this
          rw [Pi.sub_apply, smul_unit_same, ZMod.val_sub (by rw [hv]; omega), hv]
          omega
        · have := hx j
          rw [Function.update_of_ne hj] at this
          rwa [Pi.sub_apply, smul_unit_ne _ hj, sub_zero]
    · rintro (hx | ⟨y, hy, rfl⟩)
      · refine mem_boxS.2 fun j => ?_
        have := mem_boxS.1 hx j
        by_cases hj : j = i
        · subst hj; rw [Function.update_self]; omega
        · rwa [Function.update_of_ne hj]
      · refine mem_boxS.2 fun j => ?_
        have := mem_boxS.1 hy j
        simp only [Equiv.coe_toEmbedding, Equiv.coe_addRight, Pi.add_apply]
        by_cases hj : j = i
        · subst hj; rw [Function.update_self, smul_unit_same, ZMod.val_add_of_lt (by rw [hv]; omega), hv]; omega
        · rwa [Function.update_of_ne hj, smul_unit_ne _ hj, add_zero]

lemma box_step (hg : Trig g) {m : Fin 3 → ℕ} (hm : ∀ j, 0 < m j) (i : Fin 3) (hL : 2 * m i ≤ L) {d : ℝ}
    (hd0 : 0 ≤ d) (hd : ∀ i, dsq L β H g 0 (unit i) ≤ d ^ 2) :
    (boxS L (Function.update m i (2 * m i))).card = 2 * (boxS L m).card ∧
    nav L β H g (boxS L m) ≤ nav L β H g (boxS L (Function.update m i (2 * m i))) +
      1 / 2 * (1 / √((boxS L m).card)) * (m i * d) := by
  obtain ⟨h1, h2⟩ := box_double (L := L) i (hm i) hL
  obtain ⟨h3, h4⟩ := nav_step (β := β) (H := H) hg _ _ _ (boxS_nonempty hm) h1 h2
  refine ⟨h3, h4.trans ?_⟩
  gcongr
  have h5 := dsq_path (β := β) (H := H) hg (0 : Site L) (unit i) (m i)
  rw [zero_add] at h5
  apply Real.sqrt_le_iff.2 ⟨by positivity, h5.trans ?_⟩
  rw [mul_pow]
  gcongr
  exact hd i

/-- Three doublings. -/
lemma box_three (hg : Trig g) {M : ℕ} (hM : 0 < M) (hL : 2 * M ≤ L) {d : ℝ}
    (hd0 : 0 ≤ d) (hd : ∀ i, dsq L β H g 0 (unit i) ≤ d ^ 2) :
    (boxS L fun _ => 2 * M).card = 8 * (boxS L fun _ => M).card ∧
    nav L β H g (boxS L fun _ => M) ≤ nav L β H g (boxS L fun _ => 2 * M) +
      3 / 2 * (1 / √((boxS L fun _ => M).card)) * (M * d) := by
  set m0 : Fin 3 → ℕ := fun _ => M with hm0
  set m1 : Fin 3 → ℕ := Function.update m0 0 (2 * m0 0) with hm1
  set m2 : Fin 3 → ℕ := Function.update m1 1 (2 * m1 1) with hm2
  set m3 : Fin 3 → ℕ := Function.update m2 2 (2 * m2 2) with hm3
  have e1 : m1 1 = M := by simp [hm1, hm0]
  have e2 : m2 2 = M := by simp [hm2, hm1, hm0]
  have e3 : m3 = fun _ => 2 * M := by
    funext i; fin_cases i <;> simp [hm3, hm2, hm1, hm0]
  have p0 : ∀ j, 0 < m0 j := fun _ => hM
  have p1 : ∀ j, 0 < m1 j := by intro j; fin_cases j <;> simp [hm1, hm0, hM]
  have p2 : ∀ j, 0 < m2 j := by intro j; fin_cases j <;> simp [hm2, hm1, hm0, hM]
  obtain ⟨c1, s1⟩ := box_step (β := β) (H := H) hg p0 0 hL hd0 hd
  obtain ⟨c2, s2⟩ := box_step (β := β) (H := H) hg p1 1 (by rw [e1]; exact hL) hd0 hd
  obtain ⟨c3, s3⟩ := box_step (β := β) (H := H) hg p2 2 (by rw [e2]; exact hL) hd0 hd
  rw [← hm1] at c1 s1
  rw [← hm2] at c2 s2
  rw [← hm3] at c3 s3
  rw [e1] at s2
  rw [e2] at s3
  rw [e3] at c3 s3
  have hc0 : 0 < (boxS L m0).card := (boxS_nonempty p0).card_pos
  have hc0' : (0:ℝ) < (boxS L m0).card := by exact_mod_cast hc0
  refine ⟨by omega, ?_⟩
  have k1 : 1 / √((boxS L m1).card : ℝ) ≤ 1 / √((boxS L m0).card : ℝ) := by
    apply one_div_le_one_div_of_le (Real.sqrt_pos.2 hc0')
    apply Real.sqrt_le_sqrt
    exact_mod_cast (by omega : (boxS L m0).card ≤ (boxS L m1).card)
  have k2 : 1 / √((boxS L m2).card : ℝ) ≤ 1 / √((boxS L m0).card : ℝ) := by
    apply one_div_le_one_div_of_le (Real.sqrt_pos.2 hc0')
    apply Real.sqrt_le_sqrt
    exact_mod_cast (by omega : (boxS L m0).card ≤ (boxS L m2).card)
  have hMd : 0 ≤ (M:ℝ) * d := by positivity
  have q1 : 1 / 2 * (1 / √((boxS L m1).card : ℝ)) * (M * d) ≤ 1 / 2 * (1 / √((boxS L m0).card : ℝ)) * (M * d) := by gcongr
  have q2 : 1 / 2 * (1 / √((boxS L m2).card : ℝ)) * (M * d) ≤ 1 / 2 * (1 / √((boxS L m0).card : ℝ)) * (M * d) := by gcongr
  have e0 : ((m0 0 : ℕ) : ℝ) = M := rfl
  rw [e0] at s1
  linarith

lemma boxS_one : boxS L (fun _ => 1) = {0} := by
  ext x
  rw [mem_boxS, Finset.mem_singleton]
  constructor
  · intro h; funext i; have := h i
    exact (ZMod.val_eq_zero _).1 (by omega)
  · rintro rfl i; simp

lemma box_chain (hg : Trig g) {d : ℝ} (hd0 : 0 ≤ d) (hd : ∀ i, dsq L β H g 0 (unit i) ≤ d ^ 2) (K : ℕ) (hL : 2 ^ K ≤ L) :
    (boxS L fun _ => 2 ^ K).card = 8 ^ K ∧
    nav L β H g (boxS L fun _ => 1) ≤ nav L β H g (boxS L fun _ => 2 ^ K) +
      3 / 2 * d * ∑ k ∈ Finset.range K, (1 / √2) ^ k := by
  induction K with
  | zero => simp [boxS_one]
  | succ K ih =>
    have hL' : 2 * 2 ^ K ≤ L := by rw [pow_succ] at hL; omega
    obtain ⟨c, s⟩ := ih (by omega)
    obtain ⟨c', s'⟩ := box_three (β := β) (H := H) hg (M := 2 ^ K) (by positivity) hL' hd0 hd
    have e : (2:ℕ) ^ (K + 1) = 2 * 2 ^ K := by ring
    rw [e]
    refine ⟨by rw [c', c]; ring, ?_⟩
    rw [Finset.sum_range_succ]
    have h8 : 1 / √(((boxS L fun _ => 2 ^ K).card : ℕ) : ℝ) * ((2 ^ K : ℕ) : ℝ) = (1 / √2) ^ K := by
      rw [c]
      push_cast
      have h2 : √((8:ℝ) ^ K) = (2 * √2) ^ K := by
        have : (8:ℝ) ^ K = ((2 * √2) ^ K) ^ 2 := by
          rw [← pow_mul, mul_comm K 2, pow_mul, mul_pow, Real.sq_sqrt (by norm_num)]; norm_num
        rw [this, Real.sqrt_sq (by positivity)]
      rw [h2, mul_pow, div_pow, one_pow]
      field_simp
    have : 3 / 2 * (1 / √(((boxS L fun _ => 2 ^ K).card : ℕ) : ℝ)) * (((2 ^ K : ℕ) : ℝ) * d) = 3 / 2 * d * (1 / √2) ^ K := by
      rw [← h8]; ring
    rw [this] at s'
    linarith

lemma geom_le (K : ℕ) : ∑ k ∈ Finset.range K, (1 / √2 : ℝ) ^ k ≤ 4 := by
  have h1 : (1 / √2 : ℝ) ≤ 3 / 4 := by
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    have : (4/3 : ℝ) ≤ √2 := Real.le_sqrt_of_sq_le (by norm_num)
    linarith
  have h0 : (0:ℝ) ≤ 1 / √2 := by positivity
  have h2 : ∀ K : ℕ, ∑ k ∈ Finset.range K, (3/4:ℝ) ^ k = 4 - 4 * (3/4) ^ K := by
    intro K
    induction K with
    | zero => simp
    | succ n ih => rw [Finset.sum_range_succ, ih]; ring
  calc _ ≤ ∑ k ∈ Finset.range K, (3/4:ℝ) ^ k := Finset.sum_le_sum fun k _ => pow_le_pow_left₀ h0 h1 k
    _ = 4 - 4 * (3/4) ^ K := h2 K
    _ ≤ 4 := by have : (0:ℝ) ≤ (3/4) ^ K := by positivity
                linarith

/-- The main estimate: field–spin alignment is controlled by the local spin increments. -/
lemma ns_zero_le (hg : Trig g) {d : ℝ} (hd0 : 0 ≤ d) (hd : ∀ i, dsq L β H g 0 (unit i) ≤ d ^ 2) (K : ℕ) (hL : 2 ^ K ≤ L) :
    ns L β H g 0 ≤ 6 * d + 1 / √((8:ℝ) ^ K) := by
  obtain ⟨c, s⟩ := box_chain (β := β) (H := H) hg hd0 hd K hL
  have h1 : nav L β H g (boxS L fun _ => 1) = ns L β H g 0 := by simp [boxS_one, nav]
  have h2 := nav_le (β := β) (H := H) hg (boxS L fun _ => 2 ^ K) (boxS_nonempty fun _ => by positivity)
  rw [c] at h2
  push_cast at h2
  have h3 := geom_le K
  have h4 : 3 / 2 * d * ∑ k ∈ Finset.range K, (1 / √2 : ℝ) ^ k ≤ 3 / 2 * d * 4 := by gcongr
  rw [h1] at s
  linarith

end boxes

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators

set_option linter.unusedSectionVars false

namespace RFXYProof

lemma cos_lip (a b : ℝ) : Real.cos a - |b| ≤ Real.cos (a - b) := by
  have h : |Real.cos a - Real.cos (a - b)| ≤ |b| := by
    have h1 := Real.cos_sub_cos a (a - b)
    rw [h1, abs_mul, abs_mul]
    have h2 : |Real.sin ((a + (a - b)) / 2)| ≤ 1 := Real.abs_sin_le_one _
    have h3 : |Real.sin ((a - (a - b)) / 2)| ≤ |b| / 2 := by
      refine (Real.abs_sin_le_abs).trans ?_
      rw [show (a - (a - b)) / 2 = b / 2 by ring, abs_div]; norm_num
    calc |(-2:ℝ)| * |Real.sin ((a + (a - b)) / 2)| * |Real.sin ((a - (a - b)) / 2)| ≤ 2 * 1 * (|b| / 2) := by
          rw [abs_neg, abs_two]; gcongr
      _ = |b| := by ring
  have := (abs_le.1 h).2
  linarith

section energy
variable {L : ℕ} [NeZero L]

/-- Gibbs variational inequality (nonnegativity of relative entropy). -/
lemma log_partition_le (β H : ℝ) (φ : Angles L) :
    Real.log (partition β H φ) ≤ gibbs β H φ (fun θ => -β * energy H φ θ) := by
  have hZ := partition_pos β H φ
  set Z := partition β H φ with hZdef
  have hmE : Measurable fun θ => -β * energy H φ θ := (continuous_energy_right H φ).measurable.const_mul _
  have i1 := integrable_mul_weight β H φ hmE (C := |β| * eBound L H) (abs_neg_mul_energy_le β H φ)
  have i2 := integrable_weight β H φ
  have hpt : ∀ θ, Real.log Z * Real.exp (-β * energy H φ θ) - (-β * energy H φ θ) * Real.exp (-β * energy H φ θ) ≤
      Z - Real.exp (-β * energy H φ θ) := by
    intro θ
    set u := -β * energy H φ θ
    have h1 := Real.log_le_sub_one_of_pos (x := Z / Real.exp u) (by positivity)
    rw [Real.log_div hZ.ne' (Real.exp_pos _).ne', Real.log_exp] at h1
    have h2 := mul_le_mul_of_nonneg_right h1 (Real.exp_pos u).le
    have h3 : (Z / Real.exp u - 1) * Real.exp u = Z - Real.exp u := by
      field_simp
    rw [h3] at h2
    linarith
  have h := integral_mono ((i2.const_mul _).sub i1) ((integrable_const Z).sub i2) hpt
  rw [integral_sub' (i2.const_mul _) i1, integral_sub' (integrable_const Z) i2, integral_const_mul] at h
  have hw : ∫ θ, Real.exp (-β * energy H φ θ) ∂uniformAngles L = Z := rfl
  rw [hw] at h
  simp only [integral_const, Measure.real, measure_univ, ENNReal.toReal_one, smul_eq_mul, one_mul, sub_self] at h
  unfold gibbs
  rw [← hZdef, le_div_iff₀ hZ]
  linarith

/-- The number of sites, as a real number. -/
noncomputable def vol (L : ℕ) [NeZero L] : ℝ := (Fintype.card (Site L) : ℝ)

lemma vol_pos : 0 < vol L := by
  unfold vol
  exact_mod_cast Fintype.card_pos

/-- Upper bound of the energy close to the constant configuration. -/
noncomputable def emax (L : ℕ) [NeZero L] (H ε : ℝ) (φ : Angles L) : ℝ :=
  -(vol L * (3 * (1 - ε ^ 2 / 2))) - H * ∑ x : Site L, (Real.cos (φ x) - ε)

lemma energy_le_emax {H ε : ℝ} (hH : 0 ≤ H) (φ θ : Angles L) (hθ : ∀ x, θ x ∈ Set.Ioc 0 ε) :
    energy H φ θ ≤ emax L H ε φ := by
  unfold energy emax
  have h1 : vol L * (3 * (1 - ε ^ 2 / 2)) ≤ ∑ x : Site L, ∑ i, Real.cos (θ x - θ (x + unit i)) := by
    have h : ∀ x : Site L, 3 * (1 - ε ^ 2 / 2) ≤ ∑ i, Real.cos (θ x - θ (x + unit i)) := by
      intro x
      have h2 : ∀ i : Fin 3, 1 - ε ^ 2 / 2 ≤ Real.cos (θ x - θ (x + unit i)) := by
        intro i
        refine le_trans ?_ (Real.one_sub_sq_div_two_le_cos)
        have ha := hθ x
        have hb := hθ (x + unit i)
        have : (θ x - θ (x + unit i)) ^ 2 ≤ ε ^ 2 := by
          apply sq_le_sq'
          · linarith [ha.1, hb.2]
          · linarith [ha.2, hb.1]
        linarith
      calc 3 * (1 - ε ^ 2 / 2) = ∑ _i : Fin 3, (1 - ε ^ 2 / 2) := by
            rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num
        _ ≤ _ := Finset.sum_le_sum fun i _ => h2 i
    calc vol L * (3 * (1 - ε ^ 2 / 2)) = ∑ _x : Site L, 3 * (1 - ε ^ 2 / 2) := by
          simp [vol]
      _ ≤ _ := Finset.sum_le_sum fun x _ => h x
  have h2 : ∑ x : Site L, (Real.cos (φ x) - ε) ≤ ∑ x : Site L, Real.cos (φ x - θ x) := by
    refine Finset.sum_le_sum fun x _ => ?_
    refine le_trans ?_ (cos_lip (φ x) (θ x))
    have := hθ x
    rw [abs_of_pos this.1]
    linarith [this.2]
  have h3 := mul_le_mul_of_nonneg_left h2 hH
  linarith

lemma angle_Ioc {ε : ℝ} (h0 : 0 < ε) (h1 : ε ≤ 1) : (angleMeasure (Set.Ioc 0 ε)).toReal = ε / (2 * Real.pi) := by
  unfold angleMeasure
  have hs : Set.Ioc (0:ℝ) ε ∩ Set.Ioc 0 (2 * Real.pi) = Set.Ioc 0 ε := by
    apply Set.inter_eq_left.2
    apply Set.Ioc_subset_Ioc_right
    linarith [Real.pi_gt_three]
  rw [Measure.smul_apply, Measure.restrict_apply measurableSet_Ioc, hs, Real.volume_Ioc, sub_zero, smul_eq_mul,
    ENNReal.toReal_mul, ENNReal.toReal_inv, ENNReal.toReal_ofReal (by positivity), ENNReal.toReal_ofReal h0.le]
  field_simp

lemma log_partition_ge {β H ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) (φ : Angles L) :
    -(vol L * Real.log (2 * Real.pi / ε)) - β * emax L H ε φ ≤ Real.log (partition β H φ) := by
  set A : Set (Angles L) := Set.pi Set.univ fun _ => Set.Ioc 0 ε with hA
  have hAm : MeasurableSet A := MeasurableSet.univ_pi fun _ => measurableSet_Ioc
  have hAv : (uniformAngles L A).toReal = (ε / (2 * Real.pi)) ^ (Fintype.card (Site L)) := by
    unfold uniformAngles
    rw [hA, Measure.pi_pi, ENNReal.toReal_prod]
    simp only [angle_Ioc h0 h1, Finset.prod_const, Finset.card_univ]
  have hge : (ε / (2 * Real.pi)) ^ (Fintype.card (Site L)) * Real.exp (-β * emax L H ε φ) ≤ partition β H φ := by
    rw [← hAv]
    unfold partition
    have i2 := integrable_weight β H φ
    calc (uniformAngles L A).toReal * Real.exp (-β * emax L H ε φ)
        = ∫ _θ in A, Real.exp (-β * emax L H ε φ) ∂uniformAngles L := by
          rw [setIntegral_const, smul_eq_mul]; rfl
      _ ≤ ∫ θ in A, Real.exp (-β * energy H φ θ) ∂uniformAngles L := by
          refine setIntegral_mono_on (integrableOn_const (measure_ne_top _ _)) i2.integrableOn hAm fun θ hθ => ?_
          apply Real.exp_le_exp.2
          have := energy_le_emax hH φ θ (fun x => hθ x (Set.mem_univ x))
          nlinarith
      _ ≤ _ := setIntegral_le_integral i2 (Filter.Eventually.of_forall fun θ => (Real.exp_pos _).le)
  have hq : 0 < ε / (2 * Real.pi) := by positivity
  have h2 := Real.log_le_log (by positivity) hge
  rw [Real.log_mul (by positivity) (Real.exp_pos _).ne', Real.log_exp, Real.log_pow] at h2
  have h3 : Real.log (ε / (2 * Real.pi)) = -Real.log (2 * Real.pi / ε) := by
    rw [← Real.log_inv, inv_div]
  rw [h3] at h2
  unfold vol
  linarith

/-- Nearest neighbour correlation. -/
noncomputable def cc (L : ℕ) [NeZero L] (β H : ℝ) (x : Site L) : ℝ :=
  ∫ p, Real.cos (p.2 0 - p.2 x) ∂joint L β H

lemma abs_emax_le {H ε : ℝ} (φ : Angles L) :
    |emax L H ε φ| ≤ |vol L * (3 * (1 - ε ^ 2 / 2))| + |H| * (vol L * (1 + |ε|)) := by
  unfold emax
  refine (abs_sub _ _).trans ?_
  rw [abs_neg, abs_mul H]
  gcongr
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  calc _ ≤ ∑ _x : Site L, (1 + |ε|) := Finset.sum_le_sum fun x _ =>
        (abs_sub _ _).trans (by have := Real.abs_cos_le_one (φ x); linarith)
    _ = _ := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; rfl

lemma measurable_emax (H ε : ℝ) : Measurable (emax L H ε) := by
  unfold emax
  fun_prop

lemma integral_emax (H ε : ℝ) :
    ∫ φ, emax L H ε φ ∂uniformAngles L = -(vol L * (3 * (1 - ε ^ 2 / 2))) + H * (vol L * ε) := by
  unfold emax
  have hi : ∀ x : Site L, Integrable (fun φ : Angles L => Real.cos (φ x) - ε) (uniformAngles L) := by
    intro x
    exact integrable_of_bdd (by fun_prop) (C := 1 + |ε|) fun φ =>
      (abs_sub _ _).trans (by have := Real.abs_cos_le_one (φ x); linarith)
  have hi0 : ∀ x : Site L, Integrable (fun φ : Angles L => Real.cos (φ x)) (uniformAngles L) := by
    intro x
    exact integrable_of_bdd (by fun_prop) (C := 1) fun φ => Real.abs_cos_le_one _
  rw [integral_sub (integrable_const _) ((integrable_finsetSum _ fun x _ => hi x).const_mul H), integral_const_mul,
    integral_finsetSum _ fun x _ => hi x]
  have h : ∀ x : Site L, ∫ φ, (Real.cos (φ x) - ε) ∂uniformAngles L = -ε := by
    intro x
    rw [integral_sub (hi0 x) (integrable_const _), integral_N trig_cos x]
    simp
  simp only [h, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, integral_const, Measure.real, measure_univ,
    ENNReal.toReal_one, one_smul]
  unfold vol
  ring

lemma integral_energy (β H : ℝ) :
    ∫ p, energy H p.1 p.2 ∂joint L β H =
      -(vol L * ∑ i, cc L β H (unit i)) - H * (vol L * ∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H) := by
  unfold energy
  have hi1 : ∀ x y : Site L, Integrable (fun p : Angles L × Angles L => Real.cos (p.2 x - p.2 y)) (joint L β H) := by
    intro x y
    exact Integrable.of_bound (C := 1) (by fun_prop) (Filter.Eventually.of_forall fun p => Real.abs_cos_le_one _)
  have hi2 : ∀ x y : Site L, Integrable (fun p : Angles L × Angles L => Real.cos (p.1 x - p.2 y)) (joint L β H) := by
    intro x y
    exact Integrable.of_bound (C := 1) (by fun_prop) (Filter.Eventually.of_forall fun p => Real.abs_cos_le_one _)
  have hs1 : Integrable (fun p : Angles L × Angles L => ∑ x : Site L, ∑ i, Real.cos (p.2 x - p.2 (x + unit i))) (joint L β H) :=
    integrable_finsetSum _ fun x _ => integrable_finsetSum _ fun i _ => hi1 _ _
  have hs1' : Integrable (fun p : Angles L × Angles L => -∑ x : Site L, ∑ i, Real.cos (p.2 x - p.2 (x + unit i))) (joint L β H) := hs1.neg
  have hs2 : Integrable (fun p : Angles L × Angles L => H * ∑ x : Site L, Real.cos (p.1 x - p.2 x)) (joint L β H) :=
    (integrable_finsetSum _ fun x _ => hi2 _ _).const_mul H
  rw [integral_sub hs1' hs2, integral_neg, integral_const_mul,
    integral_finsetSum _ fun x _ => integrable_finsetSum _ fun i _ => hi1 _ _, integral_finsetSum _ fun x _ => hi2 _ _]
  have h1 : ∀ x : Site L, ∫ p, ∑ i, Real.cos (p.2 x - p.2 (x + unit i)) ∂joint L β H = ∑ i, cc L β H (unit i) := by
    intro x
    rw [integral_finsetSum _ fun i _ => hi1 _ _]
    refine Finset.sum_congr rfl fun i _ => ?_
    unfold cc
    rw [← integral_shiftP β H x fun p : Angles L × Angles L => Real.cos (p.2 0 - p.2 (unit i))]
    simp only [shiftP_snd, zero_add, add_comm (unit i) x]
  have h2 : ∀ x : Site L, ∫ p, Real.cos (p.1 x - p.2 x) ∂joint L β H = ∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H := by
    intro x
    rw [← integral_shiftP β H x fun p : Angles L × Angles L => Real.cos (p.1 0 - p.2 0)]
    simp only [shiftP_snd, shiftP_fst, zero_add]
  simp only [h1, h2, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rfl

/-- Energy inequality at low temperature. -/
lemma energy_ineq {β H ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) :
    ∑ i : Fin 3, (1 - cc L β H (unit i)) ≤
      H * (∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H) + (3 * ε ^ 2 / 2 + H * ε + Real.log (2 * Real.pi / ε) / β) := by
  have hpt : ∀ φ : Angles L, gibbs β H φ (fun θ => energy H φ θ) ≤ emax L H ε φ + vol L * Real.log (2 * Real.pi / ε) / β := by
    intro φ
    have a1 := (log_partition_ge hβ hH h0 h1 φ).trans (log_partition_le β H φ)
    have a2 : gibbs β H φ (fun θ => -β * energy H φ θ) = -β * gibbs β H φ (fun θ => energy H φ θ) := by
      unfold gibbs
      simp only [mul_assoc, integral_const_mul, mul_div_assoc]
    rw [a2] at a1
    have a3 : β * gibbs β H φ (fun θ => energy H φ θ) ≤ β * emax L H ε φ + vol L * Real.log (2 * Real.pi / ε) := by linarith
    have a4 : gibbs β H φ (fun θ => energy H φ θ) ≤ (β * emax L H ε φ + vol L * Real.log (2 * Real.pi / ε)) / β := by
      rw [le_div_iff₀ hβ]; linarith
    refine a4.trans (le_of_eq ?_)
    field_simp
  have hmeas : Measurable fun p : Angles L × Angles L => energy H p.1 p.2 := (continuous_energy H).measurable
  have hj := integral_joint β H (F := fun p => energy H p.1 p.2) hmeas (C := eBound L H) (fun p => abs_energy_le H p.1 p.2)
  have hgm : Measurable fun φ : Angles L => gibbs β H φ (fun θ => energy H φ θ) := by
    unfold gibbs
    refine Measurable.div ?_ (measurable_partition β H)
    exact ((((continuous_energy (L := L) H).mul (continuous_weight β H)).stronglyMeasurable).integral_prod_right' (ν := uniformAngles L)).measurable
  have hgi : Integrable (fun φ : Angles L => gibbs β H φ (fun θ => energy H φ θ)) (uniformAngles L) :=
    integrable_of_bdd hgm (C := eBound L H) fun φ => abs_gibbs_le β H φ (continuous_energy_right H φ).measurable (abs_energy_le H φ)
  have hei : Integrable (emax L H ε) (uniformAngles L) := integrable_of_bdd (measurable_emax H ε) abs_emax_le
  have hm := integral_mono hgi (hei.add (integrable_const (vol L * Real.log (2 * Real.pi / ε) / β))) hpt
  rw [← hj, integral_energy] at hm
  rw [integral_add' hei (integrable_const _), integral_emax] at hm
  simp only [integral_const, Measure.real, measure_univ, ENNReal.toReal_one, one_smul] at hm
  have hv := vol_pos (L := L)
  rw [Finset.sum_sub_distrib]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one]
  push_cast
  set S := ∑ i, cc L β H (unit i)
  set m := ∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H
  set ℓ := Real.log (2 * Real.pi / ε)
  have h5 : vol L * (3 - S) ≤ vol L * (H * m + (3 * ε ^ 2 / 2 + H * ε + ℓ / β)) := by
    have : vol L * ℓ / β = vol L * (ℓ / β) := by ring
    rw [this] at hm
    nlinarith
  exact le_of_mul_le_mul_left h5 hv

end energy

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators

set_option linter.unusedSectionVars false

namespace RFXYProof

section final
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma cc_eq (x : Site L) :
    2 * (1 - cc L β H x) = dsq L β H Real.cos 0 x + dsq L β H Real.sin 0 x := by
  unfold cc dsq
  have hi1 : Integrable (fun p : Angles L × Angles L => Real.cos (p.2 0 - p.2 x)) (joint L β H) :=
    Integrable.of_bound (C := 1) (by fun_prop) (Filter.Eventually.of_forall fun p => Real.abs_cos_le_one _)
  have hc : Integrable (fun p : Angles L × Angles L => (Real.cos (p.2 0) - Real.cos (p.2 x)) ^ 2) (joint L β H) :=
    ((memLp_S trig_cos 0).sub (memLp_S trig_cos x)).integrable_sq
  have hs : Integrable (fun p : Angles L × Angles L => (Real.sin (p.2 0) - Real.sin (p.2 x)) ^ 2) (joint L β H) :=
    ((memLp_S trig_sin 0).sub (memLp_S trig_sin x)).integrable_sq
  rw [← integral_add hc hs]
  have h : ∀ p : Angles L × Angles L, (Real.cos (p.2 0) - Real.cos (p.2 x)) ^ 2 + (Real.sin (p.2 0) - Real.sin (p.2 x)) ^ 2 =
      2 - 2 * Real.cos (p.2 0 - p.2 x) := by
    intro p
    rw [Real.cos_sub]
    nlinarith [Real.sin_sq_add_cos_sq (p.2 0), Real.sin_sq_add_cos_sq (p.2 x)]
  simp only [h]
  rw [integral_sub (integrable_const _) (hi1.const_mul 2), integral_const_mul]
  simp
  ring

lemma align_eq : ∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H = ns L β H Real.cos 0 + ns L β H Real.sin 0 := by
  unfold ns
  have hc : Integrable (fun p : Angles L × Angles L => Real.cos (p.1 0) * Real.cos (p.2 0)) (joint L β H) :=
    (memLp_N trig_cos 0).integrable_mul (memLp_S trig_cos 0)
  have hs : Integrable (fun p : Angles L × Angles L => Real.sin (p.1 0) * Real.sin (p.2 0)) (joint L β H) :=
    (memLp_N trig_sin 0).integrable_mul (memLp_S trig_sin 0)
  rw [← integral_add hc hs]
  simp only [Real.cos_sub]

/-- Increments along a coordinate direction, with sign. -/
lemma dsq_int {g : ℝ → ℝ} (hg : Trig g) (y e : Site L) (z : ℤ) :
    dsq L β H g y (y + z • e) ≤ (z.natAbs : ℝ) ^ 2 * dsq L β H g 0 e := by
  rcases Int.natAbs_eq z with h | h
  · have := dsq_path (β := β) (H := H) hg y e z.natAbs
    have e1 : z • e = z.natAbs • e := by conv_lhs => rw [h]; exact natCast_zsmul _ _
    rwa [e1]
  · have := dsq_path (β := β) (H := H) hg (y + z • e) e z.natAbs
    have e1 : y + z • e + z.natAbs • e = y := by
      conv_lhs => rw [h]
      rw [neg_smul, natCast_zsmul]; simp
    rw [e1] at this
    have e2 : dsq L β H g y (y + z • e) = dsq L β H g (y + z • e) y := by
      unfold dsq; congr 1; funext p; ring
    rwa [e2]

lemma toTorus_eq (x : Fin 3 → ℤ) :
    toTorus L x = 0 + x 0 • (unit 0 : Site L) + x 1 • (unit 1 : Site L) + x 2 • (unit 2 : Site L) := by
  funext i
  fin_cases i <;> simp [toTorus, unit]

lemma dsq_total {g : ℝ → ℝ} (hg : Trig g) (x : Fin 3 → ℤ) :
    dsq L β H g 0 (toTorus L x) ≤ 3 * (supNorm x : ℝ) ^ 2 * ∑ i, dsq L β H g 0 (unit i) := by
  set a : Site L := 0 + x 0 • (unit 0 : Site L) with ha
  set b : Site L := a + x 1 • (unit 1 : Site L) with hb
  set c : Site L := b + x 2 • (unit 2 : Site L) with hc
  have hx : toTorus L x = c := toTorus_eq x
  rw [hx]
  have hm : ∀ y z : Site L, Integrable (fun p : Angles L × Angles L => (g (p.2 y) - g (p.2 z)) ^ 2) (joint L β H) :=
    fun y z => ((memLp_S hg y).sub (memLp_S hg z)).integrable_sq
  have h1 : dsq L β H g 0 c ≤ 3 * (dsq L β H g 0 a + dsq L β H g a b + dsq L β H g b c) := by
    unfold dsq
    have m2 : Integrable (fun p : Angles L × Angles L => (g (p.2 0) - g (p.2 a)) ^ 2 + (g (p.2 a) - g (p.2 b)) ^ 2) (joint L β H) :=
      (hm _ _).add (hm _ _)
    have m3 : Integrable (fun p : Angles L × Angles L => (g (p.2 0) - g (p.2 a)) ^ 2 + (g (p.2 a) - g (p.2 b)) ^ 2 +
      (g (p.2 b) - g (p.2 c)) ^ 2) (joint L β H) := m2.add (hm _ _)
    rw [← integral_add (hm _ _) (hm _ _), ← integral_add m2 (hm _ _), ← integral_const_mul]
    refine integral_mono (hm _ _) (m3.const_mul 3) fun p => ?_
    simp only
    nlinarith [sq_nonneg ((g (p.2 0) - g (p.2 a)) - (g (p.2 a) - g (p.2 b))),
      sq_nonneg ((g (p.2 a) - g (p.2 b)) - (g (p.2 b) - g (p.2 c))),
      sq_nonneg ((g (p.2 0) - g (p.2 a)) - (g (p.2 b) - g (p.2 c)))]
  have hs : ∀ i, ((x i).natAbs : ℝ) ^ 2 ≤ (supNorm x : ℝ) ^ 2 := by
    intro i
    have : (x i).natAbs ≤ supNorm x := Finset.le_sup (f := fun i => (x i).natAbs) (Finset.mem_univ i)
    have : ((x i).natAbs : ℝ) ≤ supNorm x := by exact_mod_cast this
    gcongr
  have k : ∀ (y : Site L) (i : Fin 3), dsq L β H g y (y + x i • (unit i : Site L)) ≤ (supNorm x : ℝ) ^ 2 * dsq L β H g 0 (unit i) :=
    fun y i => (dsq_int hg y (unit i) (x i)).trans (mul_le_mul_of_nonneg_right (hs i) (dsq_nonneg _ _))
  have k0 := k 0 0
  have k1 := k a 1
  have k2 := k b 2
  rw [← ha] at k0
  rw [← hb] at k1
  rw [← hc] at k2
  rw [Fin.sum_univ_three]
  nlinarith

/-- Long-distance correlation from the local increments. -/
lemma corr_ge (x : Fin 3 → ℤ) :
    1 - 3 * (supNorm x : ℝ) ^ 2 * ∑ i : Fin 3, (1 - cc L β H (unit i)) ≤ corr L β H x := by
  have h0 : corr L β H x = cc L β H (toTorus L x) := by
    unfold corr cc
    exact quenched_eq β H (F := fun θ : Angles L => Real.cos (θ 0 - θ (toTorus L x))) (by fun_prop) (C := 1)
      (fun θ => Real.abs_cos_le_one _)
  have h1 := cc_eq (L := L) (β := β) (H := H) (toTorus L x)
  have h2 := dsq_total (L := L) (β := β) (H := H) trig_cos x
  have h3 := dsq_total (L := L) (β := β) (H := H) trig_sin x
  have h4 : ∑ i : Fin 3, (1 - cc L β H (unit i)) =
      (∑ i, dsq L β H Real.cos 0 (unit i) + ∑ i, dsq L β H Real.sin 0 (unit i)) / 2 := by
    rw [← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun i _ => ?_
    have := cc_eq (β := β) (H := H) (unit i : Site L)
    linarith
  rw [h0, h4]
  nlinarith

/-- Local order at low temperature: the expected squared increment is of order `H ^ 2`. -/
lemma local_order {H : ℝ} (hH : 0 < H) (hH1 : H ≤ 1) :
    ∃ β₀ : ℝ, 0 < β₀ ∧ ∃ L₀ : ℕ, ∀ β : ℝ, β₀ ≤ β → ∀ (L : ℕ) [NeZero L], L₀ ≤ L →
      ∑ i : Fin 3, (1 - cc L β H (unit i)) ≤ 625 / 2 * H ^ 2 := by
  set ε : ℝ := H / 16 with hε
  have hε0 : 0 < ε := by positivity
  have hε1 : ε ≤ 1 := by rw [hε]; linarith
  set ℓ := Real.log (2 * Real.pi / ε) with hℓ
  have hℓ0 : 0 < ℓ := by
    apply Real.log_pos
    rw [one_lt_div hε0]
    linarith [Real.pi_gt_three]
  obtain ⟨K, hK⟩ : ∃ K : ℕ, 1 / √((8:ℝ) ^ K) ≤ H / 16 := by
    obtain ⟨K, hK⟩ := exists_nat_ge ((16 / H) ^ 2)
    refine ⟨K, ?_⟩
    have h1 : (K:ℝ) ≤ 8 ^ K := by
      have : K < 8 ^ K := Nat.lt_pow_self (by norm_num)
      exact_mod_cast this.le
    have h2 : 16 / H ≤ √((8:ℝ) ^ K) := Real.le_sqrt_of_sq_le (hK.trans h1)
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    rw [div_le_iff₀ hH] at h2
    linarith
  refine ⟨8 * ℓ / H ^ 2, by positivity, 2 ^ K, fun β hβ L _ hL => ?_⟩
  have hβ0 : 0 < β := lt_of_lt_of_le (by positivity) hβ
  have hE := energy_ineq (L := L) hβ0 hH.le hε0 hε1
  rw [align_eq, ← hℓ] at hE
  set S := ∑ i : Fin 3, (1 - cc L β H (unit i)) with hS
  have hSi : ∀ i : Fin 3, dsq L β H Real.cos 0 (unit i) + dsq L β H Real.sin 0 (unit i) ≤ 2 * S := by
    intro i
    rw [← cc_eq, hS]
    have : 1 - cc L β H (unit i) ≤ ∑ i : Fin 3, (1 - cc L β H (unit i)) := by
      refine Finset.single_le_sum (f := fun i => 1 - cc L β H (unit i)) (fun j _ => ?_) (Finset.mem_univ i)
      have h1 := cc_eq (β := β) (H := H) (unit j : Site L)
      have h2 := dsq_nonneg (β := β) (H := H) (g := Real.cos) (0 : Site L) (unit j)
      have h3 := dsq_nonneg (β := β) (H := H) (g := Real.sin) (0 : Site L) (unit j)
      linarith
    linarith
  have hS0 : 0 ≤ S := by
    have h2 := dsq_nonneg (β := β) (H := H) (g := Real.cos) (0 : Site L) (unit 0)
    have h3 := dsq_nonneg (β := β) (H := H) (g := Real.sin) (0 : Site L) (unit 0)
    have := hSi 0
    linarith
  set d := √(2 * S) with hd
  have hd0 : 0 ≤ d := Real.sqrt_nonneg _
  have hd2 : d ^ 2 = 2 * S := Real.sq_sqrt (by linarith)
  have hc : ∀ i, dsq L β H Real.cos 0 (unit i) ≤ d ^ 2 := fun i => by
    have h3 := dsq_nonneg (β := β) (H := H) (g := Real.sin) (0 : Site L) (unit i)
    rw [hd2]; linarith [hSi i]
  have hs : ∀ i, dsq L β H Real.sin 0 (unit i) ≤ d ^ 2 := fun i => by
    have h3 := dsq_nonneg (β := β) (H := H) (g := Real.cos) (0 : Site L) (unit i)
    rw [hd2]; linarith [hSi i]
  have n1 := ns_zero_le trig_cos hd0 hc K hL
  have n2 := ns_zero_le trig_sin hd0 hs K hL
  have hb : ℓ / β ≤ H ^ 2 / 8 := by
    rw [div_le_div_iff₀ hβ0 (by norm_num)]
    rw [div_le_iff₀ (by positivity)] at hβ
    linarith
  have hn : ns L β H Real.cos 0 + ns L β H Real.sin 0 ≤ 12 * d + H / 8 := by linarith
  have h5 : S ≤ H * (12 * d + H / 8) + (3 * ε ^ 2 / 2 + H * ε + H ^ 2 / 8) := by
    have := mul_le_mul_of_nonneg_left hn hH.le
    linarith
  have h6 : d ^ 2 ≤ 24 * H * d + H ^ 2 := by
    rw [hd2]
    have : ε ^ 2 = H ^ 2 / 256 := by rw [hε]; ring
    have h7 : H * ε = H ^ 2 / 16 := by rw [hε]; ring
    rw [this, h7] at h5
    nlinarith
  have h8 : d ≤ 25 * H := by
    by_contra hcon
    push Not at hcon
    nlinarith
  have h9 : d ^ 2 ≤ (25 * H) ^ 2 := pow_le_pow_left₀ hd0 h8 2
  rw [hd2] at h9
  linarith

theorem coherence_one : Coherence (1 : ℝ) := by
  refine ⟨1 / 50, 1, by norm_num, by norm_num, fun H hH hH1 => ?_⟩
  obtain ⟨β₀, hβ₀, L₀, h⟩ := local_order hH hH1.le
  refine ⟨β₀, hβ₀, fun β hβ x hx => ⟨L₀, fun L _ hL => ?_⟩⟩
  have h1 := h β hβ L hL
  refine le_trans ?_ (corr_ge (β := β) (H := H) x)
  rw [Real.rpow_neg_one] at hx
  have h2 : (supNorm x : ℝ) * H ≤ 1 / 50 := by
    calc (supNorm x : ℝ) * H ≤ 1 / 50 * H⁻¹ * H := by gcongr
      _ = 1 / 50 := by field_simp
  have h3 : (0:ℝ) ≤ supNorm x := Nat.cast_nonneg _
  have h4 : 3 * (supNorm x : ℝ) ^ 2 * ∑ i : Fin 3, (1 - cc L β H (unit i)) ≤ 3 * (supNorm x : ℝ) ^ 2 * (625 / 2 * H ^ 2) := by
    gcongr
  have h5 : ((supNorm x : ℝ) * H) ^ 2 ≤ (1 / 50) ^ 2 := pow_le_pow_left₀ (by positivity) h2 2
  nlinarith

end final

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false

namespace RFXYProof

/-! ### Bounded measurable complex functions -/

structure BM {Ω : Type*} [MeasurableSpace Ω] (f : Ω → ℂ) : Prop where
  meas : Measurable f
  bdd : ∃ C : ℝ, ∀ ω, ‖f ω‖ ≤ C

section bm
variable {Ω : Type*} [MeasurableSpace Ω] {f g : Ω → ℂ} {P : Measure Ω}

lemma BM.const (c : ℂ) : BM (fun _ : Ω => c) := ⟨measurable_const, ‖c‖, fun _ => le_rfl⟩

lemma BM.add (hf : BM f) (hg : BM g) : BM (fun ω => f ω + g ω) := by
  obtain ⟨C, hC⟩ := hf.bdd; obtain ⟨D, hD⟩ := hg.bdd
  exact ⟨hf.meas.add hg.meas, C + D, fun ω => (norm_add_le _ _).trans (add_le_add (hC ω) (hD ω))⟩

lemma BM.sub (hf : BM f) (hg : BM g) : BM (fun ω => f ω - g ω) := by
  obtain ⟨C, hC⟩ := hf.bdd; obtain ⟨D, hD⟩ := hg.bdd
  exact ⟨hf.meas.sub hg.meas, C + D, fun ω => (norm_sub_le _ _).trans (add_le_add (hC ω) (hD ω))⟩

lemma BM.mul (hf : BM f) (hg : BM g) : BM (fun ω => f ω * g ω) := by
  obtain ⟨C, hC⟩ := hf.bdd; obtain ⟨D, hD⟩ := hg.bdd
  refine ⟨hf.meas.mul hg.meas, C * D, fun ω => ?_⟩
  rw [norm_mul]
  exact mul_le_mul (hC ω) (hD ω) (norm_nonneg _) ((norm_nonneg _).trans (hC ω))

lemma BM.conj (hf : BM f) : BM (fun ω => conj (f ω)) := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact ⟨Complex.continuous_conj.measurable.comp hf.meas, C, fun ω => by rw [RCLike.norm_conj]; exact hC ω⟩

lemma BM.sum {ι : Type*} (s : Finset ι) {F : ι → Ω → ℂ} (h : ∀ i ∈ s, BM (F i)) :
    BM (fun ω => ∑ i ∈ s, F i ω) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using BM.const (Ω := Ω) 0
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self a s)).add (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

lemma BM.comp {Ω' : Type*} [MeasurableSpace Ω'] {τ : Ω' → Ω} (hf : BM f) (hτ : Measurable τ) :
    BM (fun ω => f (τ ω)) := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact ⟨hf.meas.comp hτ, C, fun _ => hC _⟩

lemma BM.integrable [IsFiniteMeasure P] (hf : BM f) : Integrable f P := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact Integrable.of_bound hf.meas.aestronglyMeasurable C (Filter.Eventually.of_forall hC)

lemma BM.memLp [IsFiniteMeasure P] (hf : BM f) : MemLp (fun ω => ‖f ω‖) 2 P := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact MemLp.of_bound hf.meas.norm.aestronglyMeasurable C (Filter.Eventually.of_forall fun ω => by
    rw [norm_norm]; exact hC ω)

lemma BM.integrable_sq [IsFiniteMeasure P] (hf : BM f) : Integrable (fun ω => ‖f ω‖ ^ 2) P :=
  hf.memLp.integrable_sq

lemma BM.integrable_norm [IsFiniteMeasure P] (hf : BM f) : Integrable (fun ω => ‖f ω‖) P :=
  hf.integrable.norm

/-- The `L²` norm. -/
noncomputable def nm (P : Measure Ω) (f : Ω → ℂ) : ℝ := √(∫ ω, ‖f ω‖ ^ 2 ∂P)

lemma nm_nonneg (f : Ω → ℂ) : 0 ≤ nm P f := Real.sqrt_nonneg _

lemma nm_sq (f : Ω → ℂ) : nm P f ^ 2 = ∫ ω, ‖f ω‖ ^ 2 ∂P :=
  Real.sq_sqrt (integral_nonneg fun _ => sq_nonneg _)

lemma int_norm_mul_le [IsFiniteMeasure P] (hf : BM f) (hg : BM g) :
    ∫ ω, ‖f ω‖ * ‖g ω‖ ∂P ≤ nm P f * nm P g := cs_sqrt hf.memLp hg.memLp

lemma norm_int_mul_le [IsFiniteMeasure P] (hf : BM f) (hg : BM g) :
    ‖∫ ω, f ω * g ω ∂P‖ ≤ nm P f * nm P g := by
  refine (norm_integral_le_integral_norm _).trans ?_
  simp only [norm_mul]
  exact int_norm_mul_le hf hg

lemma nm_le_of_sq {c : ℝ} (hc : 0 ≤ c) (h : ∫ ω, ‖f ω‖ ^ 2 ∂P ≤ c ^ 2) : nm P f ≤ c :=
  Real.sqrt_le_iff.2 ⟨hc, h⟩

lemma nm_add_le [IsFiniteMeasure P] (hf : BM f) (hg : BM g) :
    nm P (fun ω => f ω + g ω) ≤ nm P f + nm P g := by
  apply nm_le_of_sq (add_nonneg (nm_nonneg _) (nm_nonneg _))
  have h1 : ∀ ω, ‖f ω + g ω‖ ^ 2 ≤ ‖f ω‖ ^ 2 + 2 * (‖f ω‖ * ‖g ω‖) + ‖g ω‖ ^ 2 := by
    intro ω
    have := norm_add_le (f ω) (g ω)
    nlinarith [norm_nonneg (f ω + g ω), norm_nonneg (f ω), norm_nonneg (g ω)]
  have i1 : Integrable (fun ω => ‖f ω‖ * ‖g ω‖) P := hf.memLp.integrable_mul hg.memLp
  have i2 : Integrable (fun ω => ‖f ω‖ ^ 2 + 2 * (‖f ω‖ * ‖g ω‖)) P := hf.integrable_sq.add (i1.const_mul 2)
  calc ∫ ω, ‖f ω + g ω‖ ^ 2 ∂P ≤ ∫ ω, (‖f ω‖ ^ 2 + 2 * (‖f ω‖ * ‖g ω‖) + ‖g ω‖ ^ 2) ∂P :=
        integral_mono (hf.add hg).integrable_sq (i2.add hg.integrable_sq) h1
    _ = nm P f ^ 2 + 2 * ∫ ω, ‖f ω‖ * ‖g ω‖ ∂P + nm P g ^ 2 := by
        rw [integral_add i2 hg.integrable_sq, integral_add hf.integrable_sq (i1.const_mul 2), integral_const_mul,
          nm_sq, nm_sq]
    _ ≤ (nm P f + nm P g) ^ 2 := by
        have := int_norm_mul_le (P := P) hf hg
        nlinarith

lemma nm_mono [IsFiniteMeasure P] {c : ℝ} (hc : 0 ≤ c) (hf : BM f) (hg : BM g) (h : ∀ ω, ‖f ω‖ ≤ c * ‖g ω‖) :
    nm P f ≤ c * nm P g := by
  apply nm_le_of_sq (mul_nonneg hc (nm_nonneg _))
  rw [mul_pow, nm_sq, ← integral_const_mul]
  refine integral_mono hf.integrable_sq (hg.integrable_sq.const_mul _) fun ω => ?_
  simp only
  rw [← mul_pow]
  exact pow_le_pow_left₀ (norm_nonneg _) (h ω) 2

lemma nm_const_mul (c : ℂ) (f : Ω → ℂ) : nm P (fun ω => c * f ω) = ‖c‖ * nm P f := by
  unfold nm
  simp only [norm_mul, mul_pow, integral_const_mul]
  rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (norm_nonneg _)]

lemma nm_congr_norm (h : ∀ ω, ‖f ω‖ = ‖g ω‖) : nm P f = nm P g := by
  unfold nm; simp only [h]

lemma nm_sub_comm (f g : Ω → ℂ) : nm P (fun ω => f ω - g ω) = nm P (fun ω => g ω - f ω) :=
  nm_congr_norm fun ω => norm_sub_rev _ _

lemma nm_sub_le [IsFiniteMeasure P] (hf : BM f) (hg : BM g) :
    nm P (fun ω => f ω - g ω) ≤ nm P f + nm P g := by
  have h := nm_add_le (P := P) hf ((BM.const (-1)).mul hg)
  rw [nm_const_mul] at h
  simp only [norm_neg, norm_one, one_mul, neg_mul, ← sub_eq_add_neg] at h
  exact h

lemma nm_sum_le [IsFiniteMeasure P] {ι : Type*} (s : Finset ι) {F : ι → Ω → ℂ} (h : ∀ i ∈ s, BM (F i)) :
    nm P (fun ω => ∑ i ∈ s, F i ω) ≤ ∑ i ∈ s, nm P (F i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [nm]
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    refine (nm_add_le (h a (Finset.mem_insert_self a s)) (BM.sum s fun i hi => h i (Finset.mem_insert_of_mem hi))).trans ?_
    exact add_le_add le_rfl (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

lemma int_norm_le_nm [IsProbabilityMeasure P] (hf : BM f) : ∫ ω, ‖f ω‖ ∂P ≤ nm P f := by
  have h := int_norm_mul_le (P := P) hf (BM.const 1)
  have h1 : nm P (fun _ : Ω => (1:ℂ)) = 1 := by simp [nm]
  rw [h1] at h
  simpa using h

end bm

/-! ### Actions of the torus -/

structure Act (L : ℕ) [NeZero L] {Ω : Type*} [MeasurableSpace Ω] (P : Measure Ω) (τ : Site L → Ω → Ω) : Prop where
  mp : ∀ z, MeasurePreserving (τ z) P P
  add : ∀ x y ω, τ (x + y) ω = τ x (τ y ω)
  zero : ∀ ω, τ 0 ω = ω

section act
variable {L : ℕ} [NeZero L] {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} {τ : Site L → Ω → Ω}

lemma Act.int_shift (h : Act L P τ) (z : Site L) {f : Ω → ℂ} (hf : BM f) : ∫ ω, f (τ z ω) ∂P = ∫ ω, f ω ∂P := by
  have h1 := integral_map (μ := P) (h.mp z).measurable.aemeasurable (f := f) hf.meas.aestronglyMeasurable
  rw [(h.mp z).map_eq] at h1
  exact h1.symm

lemma Act.nm_shift (h : Act L P τ) (z : Site L) {f : Ω → ℂ} (hf : BM f) : nm P (fun ω => f (τ z ω)) = nm P f := by
  unfold nm
  have h1 := integral_map (μ := P) (h.mp z).measurable.aemeasurable (f := fun ω => ‖f ω‖ ^ 2)
    (hf.meas.norm.pow_const 2).aestronglyMeasurable
  rw [(h.mp z).map_eq] at h1
  rw [h1]

lemma BM.act {f : Ω → ℂ} (hf : BM f) (h : Act L P τ) (z : Site L) : BM (fun ω => f (τ z ω)) :=
  hf.comp (h.mp z).measurable

lemma Act.inv_cancel (h : Act L P τ) (z : Site L) (ω : Ω) : τ (-z) (τ z ω) = ω := by
  rw [← h.add, neg_add_cancel, h.zero]

/-- Increment over a multiple of a vector. -/
lemma Act.nm_path [IsFiniteMeasure P] (h : Act L P τ) {U : Ω → ℂ} (hU : BM U) (e : Site L) (n : ℕ) :
    nm P (fun ω => U ω - U (τ (n • e) ω)) ≤ n * nm P (fun ω => U ω - U (τ e ω)) := by
  induction n with
  | zero => simp [h.zero, nm]
  | succ n ih =>
    have h1 : (fun ω => U ω - U (τ ((n + 1) • e) ω)) =
        fun ω => (U ω - U (τ (n • e) ω)) + (fun ω' => U ω' - U (τ e ω')) (τ (n • e) ω) := by
      funext ω
      simp only
      rw [add_smul, one_smul, add_comm (n • e) e, h.add]
      ring
    rw [h1]
    refine (nm_add_le (hU.sub (hU.act h _)) ((hU.sub (hU.act h _)).act h _)).trans ?_
    rw [h.nm_shift _ (hU.sub (hU.act h _))]
    push_cast
    linarith

end act

/-! ### Telescoping over dyadic boxes -/

section tel
variable {L : ℕ} [NeZero L]

lemma box_tel (Φ : Finset (Site L) → ℂ) {c : ℝ} (hc : 0 ≤ c) (ρ : ℕ → ℝ) (hρ : ∀ k, 0 ≤ ρ k)
    (hstep : ∀ (B B' : Finset (Site L)) (k : ℕ) (i : Fin 3), B.Nonempty →
      Disjoint B (B.map (Equiv.addRight ((2 ^ k) • (unit i : Site L))).toEmbedding) →
      B' = B ∪ B.map (Equiv.addRight ((2 ^ k) • (unit i : Site L))).toEmbedding →
      ‖Φ B - Φ B'‖ ≤ c / √(B.card) * ρ k) (K : ℕ) (hL : 2 ^ K ≤ L) :
    (boxS L fun _ => 2 ^ K).card = 8 ^ K ∧
    ‖Φ (boxS L fun _ => 1) - Φ (boxS L fun _ => 2 ^ K)‖ ≤ ∑ k ∈ Finset.range K, 3 * (c / √((8:ℝ) ^ k) * ρ k) := by
  induction K with
  | zero => simp [boxS_one]
  | succ K ih =>
    have hL' : 2 * 2 ^ K ≤ L := by rw [pow_succ] at hL; omega
    obtain ⟨c0, s⟩ := ih (by omega)
    set M : ℕ := 2 ^ K with hM
    have hMpos : 0 < M := by positivity
    set m0 : Fin 3 → ℕ := fun _ => M with hm0
    set m1 : Fin 3 → ℕ := Function.update m0 0 (2 * m0 0) with hm1
    set m2 : Fin 3 → ℕ := Function.update m1 1 (2 * m1 1) with hm2
    set m3 : Fin 3 → ℕ := Function.update m2 2 (2 * m2 2) with hm3
    have e0 : m0 0 = M := rfl
    have e1 : m1 1 = M := by simp [hm1, hm0]
    have e2 : m2 2 = M := by simp [hm2, hm1, hm0]
    have e3 : m3 = fun _ => 2 ^ (K + 1) := by
      have : 2 ^ (K + 1) = 2 * M := by rw [hM]; ring
      rw [this]
      funext i; fin_cases i <;> simp [hm3, hm2, hm1, hm0]
    have p0 : ∀ j, 0 < m0 j := fun _ => hMpos
    have p1 : ∀ j, 0 < m1 j := by intro j; fin_cases j <;> simp [hm1, hm0, hMpos]
    have p2 : ∀ j, 0 < m2 j := by intro j; fin_cases j <;> simp [hm2, hm1, hm0, hMpos]
    obtain ⟨d1, u1⟩ := box_double (L := L) (m := m0) 0 (p0 0) (by rw [e0]; exact hL')
    obtain ⟨d2, u2⟩ := box_double (L := L) (m := m1) 1 (p1 1) (by rw [e1]; exact hL')
    obtain ⟨d3, u3⟩ := box_double (L := L) (m := m2) 2 (p2 2) (by rw [e2]; exact hL')
    rw [← hm1] at u1
    rw [← hm2] at u2
    rw [← hm3] at u3
    rw [e0] at d1 u1
    rw [e1] at d2 u2
    rw [e2] at d3 u3
    have s1 := hstep _ _ K 0 (boxS_nonempty p0) d1 u1
    have s2 := hstep _ _ K 1 (boxS_nonempty p1) d2 u2
    have s3 := hstep _ _ K 2 (boxS_nonempty p2) d3 u3
    have k1 : (boxS L m1).card = 2 * (boxS L m0).card := by
      rw [u1, Finset.card_union_of_disjoint d1, Finset.card_map]; ring
    have k2 : (boxS L m2).card = 2 * (boxS L m1).card := by
      rw [u2, Finset.card_union_of_disjoint d2, Finset.card_map]; ring
    have k3 : (boxS L m3).card = 2 * (boxS L m2).card := by
      rw [u3, Finset.card_union_of_disjoint d3, Finset.card_map]; ring
    rw [e3] at k3 s3
    refine ⟨by rw [k3, k2, k1, c0]; ring, ?_⟩
    have hc0' : (0:ℝ) < (boxS L m0).card := by exact_mod_cast (boxS_nonempty p0).card_pos
    have q : ∀ B : Finset (Site L), (boxS L m0).card ≤ B.card → c / √(B.card : ℝ) * ρ K ≤ c / √((8:ℝ) ^ K) * ρ K := by
      intro B hB
      have h8 : ((8:ℝ) ^ K) = (boxS L m0).card := by rw [c0]; push_cast; rfl
      rw [h8]
      refine mul_le_mul_of_nonneg_right ?_ (hρ K)
      apply div_le_div_of_nonneg_left hc (Real.sqrt_pos.2 hc0')
      apply Real.sqrt_le_sqrt
      exact_mod_cast hB
    have t1 := s1.trans (q _ le_rfl)
    have t2 := s2.trans (q _ (by omega))
    have t3 := s3.trans (q _ (by omega))
    rw [Finset.sum_range_succ]
    have tri : ‖Φ (boxS L fun _ => 1) - Φ (boxS L fun _ => 2 ^ (K + 1))‖ ≤
        ‖Φ (boxS L fun _ => 1) - Φ (boxS L m0)‖ + ‖Φ (boxS L m0) - Φ (boxS L m1)‖ +
        ‖Φ (boxS L m1) - Φ (boxS L m2)‖ + ‖Φ (boxS L m2) - Φ (boxS L fun _ => 2 ^ (K + 1))‖ := by
      have := norm_sub_le_norm_sub_add_norm_sub (Φ (boxS L fun _ => 1)) (Φ (boxS L m0)) (Φ (boxS L fun _ => 2 ^ (K + 1)))
      have h2 := norm_sub_le_norm_sub_add_norm_sub (Φ (boxS L m0)) (Φ (boxS L m1)) (Φ (boxS L fun _ => 2 ^ (K + 1)))
      have h3 := norm_sub_le_norm_sub_add_norm_sub (Φ (boxS L m1)) (Φ (boxS L m2)) (Φ (boxS L fun _ => 2 ^ (K + 1)))
      linarith
    linarith

lemma sqrt_eight_pow (k : ℕ) : √((8:ℝ) ^ k) = (2 * √2) ^ k := by
  have : (8:ℝ) ^ k = ((2 * √2) ^ k) ^ 2 := by
    rw [← pow_mul, mul_comm k 2, pow_mul, mul_pow, Real.sq_sqrt (by norm_num)]; norm_num
  rw [this, Real.sqrt_sq (by positivity)]

end tel

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false

namespace RFXYProof

section chain
variable {L : ℕ} [NeZero L] {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P]
  {τ : Site L → Ω → Ω} {a U : Ω → ℂ}

/-- Correlation of `a` with a translate of `U`. -/
noncomputable def cr (P : Measure Ω) (τ : Site L → Ω → Ω) (a U : Ω → ℂ) (y : Site L) : ℂ :=
  ∫ ω, a ω * U (τ y ω) ∂P

lemma cr_add (h : Act L P τ) (ha : BM a) (hU : BM U) (y z : Site L) :
    cr P τ a U (y + z) = ∫ ω, a (τ (-y) ω) * U (τ z ω) ∂P := by
  unfold cr
  rw [← h.int_shift (-y) (ha.mul (hU.act h _))]
  refine integral_congr_ae (Filter.Eventually.of_forall fun ω => ?_)
  simp only
  rw [← h.add]
  have : y + z + -y = z := by abel
  rw [this]

lemma cr_zero (h : Act L P τ) : cr P τ a U 0 = ∫ ω, a ω * U ω ∂P := by
  unfold cr; simp only [h.zero]

lemma cr_eq (h : Act L P τ) (ha : BM a) (hU : BM U) (y : Site L) :
    cr P τ a U y = ∫ ω, a (τ (-y) ω) * U ω ∂P := by
  have := cr_add h ha hU y 0
  simp only [h.zero, add_zero] at this
  exact this

/-- Square-root cancellation hypothesis for the translates of `a`. -/
def SqC (P : Measure Ω) (τ : Site L → Ω → Ω) (a : Ω → ℂ) (α : ℝ) : Prop :=
  ∀ B : Finset (Site L), nm P (fun ω => ∑ y ∈ B, a (τ (-y) ω)) ≤ α * √(B.card)

/-- Average over a set. -/
noncomputable def av1 (P : Measure Ω) (τ : Site L → Ω → Ω) (a U : Ω → ℂ) (B : Finset (Site L)) : ℂ :=
  (∑ y ∈ B, cr P τ a U y) / (B.card : ℂ)

lemma sum_cr (h : Act L P τ) (ha : BM a) (hU : BM U) (B : Finset (Site L)) (z : Site L) :
    ∑ y ∈ B, cr P τ a U (y + z) = ∫ ω, (∑ y ∈ B, a (τ (-y) ω)) * U (τ z ω) ∂P := by
  simp only [Finset.sum_mul]
  rw [integral_finsetSum _ fun y _ => ((ha.act h _).mul (hU.act h _)).integrable]
  exact Finset.sum_congr rfl fun y _ => cr_add h ha hU y z

lemma norm_sum_cr_le (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα : SqC P τ a α) (B : Finset (Site L)) :
    ‖∑ y ∈ B, cr P τ a U y‖ ≤ α * √(B.card) * nm P U := by
  have h1 := sum_cr h ha hU B 0
  simp only [add_zero, h.zero] at h1
  rw [h1]
  exact (norm_int_mul_le (BM.sum _ fun y _ => ha.act h _) hU).trans
    (mul_le_mul_of_nonneg_right (hα B) (nm_nonneg _))

lemma av1_le (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα : SqC P τ a α) {B : Finset (Site L)} (hB : B.Nonempty) :
    ‖av1 P τ a U B‖ ≤ α / √(B.card) * nm P U := by
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  unfold av1
  rw [norm_div, Complex.norm_natCast, div_le_iff₀ hc]
  refine (norm_sum_cr_le h ha hU hα B).trans (le_of_eq ?_)
  have hs : √(B.card : ℝ) * √(B.card : ℝ) = B.card := Real.mul_self_sqrt hc.le
  have hsp : 0 < √(B.card : ℝ) := Real.sqrt_pos.2 hc
  field_simp
  rw [sq, hs]
  ring

lemma av1_step (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα : SqC P τ a α)
    (B B' : Finset (Site L)) (z : Site L) (hB : B.Nonempty)
    (hd : Disjoint B (B.map (Equiv.addRight z).toEmbedding)) (hB' : B' = B ∪ B.map (Equiv.addRight z).toEmbedding) :
    ‖av1 P τ a U B - av1 P τ a U B'‖ ≤ (α / 2) / √(B.card) * nm P (fun ω => U ω - U (τ z ω)) := by
  have hcard : B'.card = 2 * B.card := by
    rw [hB', Finset.card_union_of_disjoint hd, Finset.card_map]; ring
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  have hc' : (B.card : ℂ) ≠ 0 := by exact_mod_cast hB.card_pos.ne'
  have hsum : ∑ y ∈ B', cr P τ a U y = ∑ y ∈ B, cr P τ a U y + ∑ y ∈ B, cr P τ a U (y + z) := by
    rw [hB', Finset.sum_union hd, Finset.sum_map]; rfl
  have h2 : av1 P τ a U B - av1 P τ a U B' =
      (∫ ω, (∑ y ∈ B, a (τ (-y) ω)) * (U ω - U (τ z ω)) ∂P) / (2 * B.card) := by
    have hS : BM (fun ω => ∑ y ∈ B, a (τ (-y) ω)) := BM.sum _ fun y _ => ha.act h _
    have h0 := sum_cr h ha hU B 0
    simp only [add_zero, h.zero] at h0
    simp only [mul_sub]
    rw [integral_sub (hS.mul hU).integrable (hS.mul (hU.act h _)).integrable, ← h0, ← sum_cr h ha hU B z]
    unfold av1
    rw [hsum, hcard]
    push_cast
    field_simp
    ring
  rw [h2, norm_div, norm_mul, Complex.norm_natCast, Complex.norm_ofNat, div_le_iff₀ (by positivity)]
  refine (norm_int_mul_le (BM.sum _ fun y _ => ha.act h _) (hU.sub (hU.act h _))).trans ?_
  refine (mul_le_mul_of_nonneg_right (hα B) (nm_nonneg _)).trans (le_of_eq ?_)
  have hs : √(B.card : ℝ) * √(B.card : ℝ) = B.card := Real.mul_self_sqrt hc.le
  have hsp : 0 < √(B.card : ℝ) := Real.sqrt_pos.2 hc
  field_simp
  rw [sq, hs]
  ring

/-- First order multi-scale estimate. -/
theorem chain1 (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα0 : 0 ≤ α) (hα : SqC P τ a α) {d : ℝ}
    (hd : ∀ i : Fin 3, nm P (fun ω => U ω - U (τ (unit i) ω)) ≤ d) (K : ℕ) (hL : 2 ^ K ≤ L) :
    ‖∫ ω, a ω * U ω ∂P‖ ≤ α * (6 * d + nm P U / √((8:ℝ) ^ K)) := by
  have hd0 : 0 ≤ d := (nm_nonneg _).trans (hd 0)
  obtain ⟨c, s⟩ := box_tel (L := L) (av1 P τ a U) (c := α / 2) (by positivity) (fun k => 2 ^ k * d) (fun k => by positivity)
    (fun B B' k i hB hdis hB' => by
      refine (av1_step h ha hU hα B B' _ hB hdis hB').trans ?_
      refine mul_le_mul_of_nonneg_left ?_ (by positivity)
      refine (h.nm_path hU (unit i) (2 ^ k)).trans ?_
      push_cast
      gcongr
      exact hd i) K hL
  have h1 : av1 P τ a U (boxS L fun _ => 1) = ∫ ω, a ω * U ω ∂P := by
    simp [boxS_one, av1, cr_zero h]
  have h2 := av1_le h ha hU hα (B := boxS L fun _ => 2 ^ K) (boxS_nonempty fun _ => by positivity)
  rw [c] at h2
  push_cast at h2
  rw [h1] at s
  have h3 : ∑ k ∈ Finset.range K, 3 * (α / 2 / √((8:ℝ) ^ k) * (2 ^ k * d)) ≤ 6 * α * d := by
    have h4 : ∀ k ∈ Finset.range K, 3 * (α / 2 / √((8:ℝ) ^ k) * (2 ^ k * d)) = 3 / 2 * α * d * (1 / √2) ^ k := by
      intro k _
      rw [sqrt_eight_pow, mul_pow, div_pow, one_pow]
      field_simp
    rw [Finset.sum_congr rfl h4, ← Finset.mul_sum]
    have := geom_le K
    calc 3 / 2 * α * d * ∑ k ∈ Finset.range K, (1 / √2 : ℝ) ^ k ≤ 3 / 2 * α * d * 4 := by gcongr
      _ = 6 * α * d := by ring
  have h5 := norm_le_norm_add_norm_sub' (∫ ω, a ω * U ω ∂P) (av1 P τ a U (boxS L fun _ => 2 ^ K))
  have h6 : α / √((8:ℝ) ^ K) * nm P U = α * (nm P U / √((8:ℝ) ^ K)) := by ring
  rw [h6] at h2
  linarith

/-! Second order version. -/

/-- Second difference. -/
def D2 (τ : Site L → Ω → Ω) (U : Ω → ℂ) (z : Site L) (ω : Ω) : ℂ := U (τ z ω) + U (τ (-z) ω) - 2 * U ω

lemma BM.D2 (h : Act L P τ) (hU : BM U) (z : Site L) : BM (D2 τ U z) :=
  ((hU.act h _).add (hU.act h _)).sub ((BM.const 2).mul hU)

lemma D2_path (h : Act L P τ) (hU : BM U) (e : Site L) (n : ℕ) :
    nm P (D2 τ U (n • e)) ≤ (n:ℝ) ^ 2 * nm P (D2 τ U e) := by
  set U1 : Ω → ℂ := fun ω => U ω - U (τ (-e) ω) with hU1
  set U2 : Ω → ℂ := fun ω => U ω - U (τ (n • e) ω) with hU2
  have b1 : BM U1 := hU.sub (hU.act h _)
  have b2 : BM U2 := hU.sub (hU.act h _)
  have p1 := h.nm_path b1 e n
  have p2 := h.nm_path b2 (-e) n
  have e1 : nm P (fun ω => U1 ω - U1 (τ e ω)) = nm P (D2 τ U e) := by
    apply nm_congr_norm
    intro ω
    simp only [hU1, D2, ← h.add, neg_add_cancel, h.zero]
    rw [← norm_neg]; congr 1; ring
  have e2 : nm P (fun ω => U2 ω - U2 (τ (-e) ω)) = nm P (fun ω => U1 ω - U1 (τ (n • e) ω)) := by
    apply nm_congr_norm
    intro ω
    simp only [hU1, hU2, ← h.add]
    rw [add_comm (n • e) (-e)]
    congr 1; ring
  have e3 : nm P (fun ω => U2 ω - U2 (τ (n • -e) ω)) = nm P (D2 τ U (n • e)) := by
    apply nm_congr_norm
    intro ω
    simp only [hU2, D2, ← h.add, smul_neg, add_neg_cancel, h.zero]
    rw [← norm_neg]; congr 1; ring
  rw [e3, e2] at p2
  rw [e1] at p1
  calc nm P (D2 τ U (n • e)) ≤ n * nm P (fun ω => U1 ω - U1 (τ (n • e) ω)) := p2
    _ ≤ n * (n * nm P (D2 τ U e)) := by gcongr
    _ = _ := by ring

/-- Double average over a set. -/
noncomputable def av2 (P : Measure Ω) (τ : Site L → Ω → Ω) (a U : Ω → ℂ) (B : Finset (Site L)) : ℂ :=
  (∑ y ∈ B, ∑ y' ∈ B, cr P τ a U (y - y')) / (B.card : ℂ) ^ 2

lemma av2_le (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα : SqC P τ a α) {B : Finset (Site L)} (hB : B.Nonempty) :
    ‖av2 P τ a U B‖ ≤ α / √(B.card) * nm P U := by
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  unfold av2
  rw [norm_div, norm_pow, Complex.norm_natCast, div_le_iff₀ (by positivity), Finset.sum_comm]
  have h1 : ∀ y' ∈ B, ‖∑ y ∈ B, cr P τ a U (y - y')‖ ≤ α * √(B.card) * nm P U := by
    intro y' _
    simp only [sub_eq_add_neg]
    rw [sum_cr h ha hU B (-y')]
    refine (norm_int_mul_le (BM.sum _ fun y _ => ha.act h _) (hU.act h _)).trans ?_
    rw [h.nm_shift _ hU]
    exact mul_le_mul_of_nonneg_right (hα B) (nm_nonneg _)
  refine (norm_sum_le _ _).trans ((Finset.sum_le_sum h1).trans (le_of_eq ?_))
  rw [Finset.sum_const, nsmul_eq_mul]
  have hs : √(B.card : ℝ) * √(B.card : ℝ) = B.card := Real.mul_self_sqrt hc.le
  have hsp : 0 < √(B.card : ℝ) := Real.sqrt_pos.2 hc
  field_simp
  rw [sq √(B.card : ℝ), hs]
  ring

lemma av2_step (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα : SqC P τ a α)
    (B B' : Finset (Site L)) (z : Site L) (hB : B.Nonempty)
    (hd : Disjoint B (B.map (Equiv.addRight z).toEmbedding)) (hB' : B' = B ∪ B.map (Equiv.addRight z).toEmbedding) :
    ‖av2 P τ a U B - av2 P τ a U B'‖ ≤ (α / 4) / √(B.card) * nm P (D2 τ U z) := by
  have hcard : B'.card = 2 * B.card := by
    rw [hB', Finset.card_union_of_disjoint hd, Finset.card_map]; ring
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  have hc' : (B.card : ℂ) ≠ 0 := by exact_mod_cast hB.card_pos.ne'
  have hsum1 : ∀ f : Site L → ℂ, ∑ y ∈ B', f y = ∑ y ∈ B, f y + ∑ y ∈ B, f (y + z) := by
    intro f
    rw [hB', Finset.sum_union hd, Finset.sum_map]; rfl
  have hsum : ∑ y ∈ B', ∑ y' ∈ B', cr P τ a U (y - y') =
      4 * ∑ y ∈ B, ∑ y' ∈ B, cr P τ a U (y - y') +
      ∑ y' ∈ B, ∑ y ∈ B, (cr P τ a U (y + (-y' + z)) + cr P τ a U (y + (-y' + -z)) - 2 * cr P τ a U (y + -y')) := by
    rw [hsum1]
    simp only [hsum1]
    rw [Finset.sum_comm (s := B) (t := B) (f := fun y' y => cr P τ a U (y + (-y' + z)) + cr P τ a U (y + (-y' + -z)) - 2 * cr P τ a U (y + -y'))]
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    have e1 : ∀ y y' : Site L, y + z - (y' + z) = y - y' := fun y y' => by abel
    have e2 : ∀ y y' : Site L, y + z - y' = y + (-y' + z) := fun y y' => by abel
    have e3 : ∀ y y' : Site L, y - (y' + z) = y + (-y' + -z) := fun y y' => by abel
    have e4 : ∀ y y' : Site L, y - y' = y + -y' := fun y y' => sub_eq_add_neg _ _
    simp only [e1, e2, e3]
    simp only [e4]
    ring
  have hterm : ∀ y' ∈ B, ‖∑ y ∈ B, (cr P τ a U (y + (-y' + z)) + cr P τ a U (y + (-y' + -z)) - 2 * cr P τ a U (y + -y'))‖ ≤
      α * √(B.card) * nm P (D2 τ U z) := by
    intro y' _
    have hS : BM (fun ω => ∑ y ∈ B, a (τ (-y) ω)) := BM.sum _ fun y _ => ha.act h _
    have h1 : ∑ y ∈ B, (cr P τ a U (y + (-y' + z)) + cr P τ a U (y + (-y' + -z)) - 2 * cr P τ a U (y + -y')) =
        ∫ ω, (∑ y ∈ B, a (τ (-y) ω)) * D2 τ U z (τ (-y') ω) ∂P := by
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, sum_cr h ha hU, sum_cr h ha hU, sum_cr h ha hU,
        ← integral_const_mul, ← integral_add (hS.mul (hU.act h _)).integrable (hS.mul (hU.act h _)).integrable,
        ← integral_sub ((hS.mul (hU.act h _)).add (hS.mul (hU.act h _))).integrable ((BM.const 2).mul (hS.mul (hU.act h _))).integrable]
      refine integral_congr_ae (Filter.Eventually.of_forall fun ω => ?_)
      simp only [D2, ← h.add]
      rw [add_comm (-y') z, add_comm (-y') (-z)]
      ring
    rw [h1]
    refine (norm_int_mul_le hS ((BM.D2 h hU z).act h _)).trans ?_
    rw [h.nm_shift _ (BM.D2 h hU z)]
    exact mul_le_mul_of_nonneg_right (hα B) (nm_nonneg _)
  have h2 : av2 P τ a U B - av2 P τ a U B' =
      -(∑ y' ∈ B, ∑ y ∈ B, (cr P τ a U (y + (-y' + z)) + cr P τ a U (y + (-y' + -z)) - 2 * cr P τ a U (y + -y'))) /
        (4 * (B.card : ℂ) ^ 2) := by
    unfold av2
    rw [hsum, hcard]
    push_cast
    field_simp
    ring
  rw [h2, norm_div, norm_neg, norm_mul, norm_pow, Complex.norm_natCast, Complex.norm_ofNat, div_le_iff₀ (by positivity)]
  refine (norm_sum_le _ _).trans ((Finset.sum_le_sum hterm).trans (le_of_eq ?_))
  rw [Finset.sum_const, nsmul_eq_mul]
  have hs : √(B.card : ℝ) * √(B.card : ℝ) = B.card := Real.mul_self_sqrt hc.le
  have hsp : 0 < √(B.card : ℝ) := Real.sqrt_pos.2 hc
  field_simp
  rw [sq √(B.card : ℝ), hs]
  ring

lemma geom2_le (K : ℕ) : ∑ k ∈ Finset.range K, (√2 : ℝ) ^ k ≤ 3 * √2 ^ K := by
  have h1 : (4/3 : ℝ) ≤ √2 := Real.le_sqrt_of_sq_le (by norm_num)
  induction K with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, pow_succ]
    have : (0:ℝ) < √2 ^ n := by positivity
    nlinarith

/-- Second order multi-scale estimate. -/
theorem chain2 (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα0 : 0 ≤ α) (hα : SqC P τ a α) {d : ℝ}
    (hd : ∀ i : Fin 3, nm P (D2 τ U (unit i)) ≤ d) (K : ℕ) (hL : 2 ^ K ≤ L) :
    ‖∫ ω, a ω * U ω ∂P‖ ≤ α * (3 * √2 ^ K * d + nm P U / √((8:ℝ) ^ K)) := by
  have hd0 : 0 ≤ d := (nm_nonneg _).trans (hd 0)
  obtain ⟨c, s⟩ := box_tel (L := L) (av2 P τ a U) (c := α / 4) (by positivity) (fun k => 4 ^ k * d) (fun k => by positivity)
    (fun B B' k i hB hdis hB' => by
      refine (av2_step h ha hU hα B B' _ hB hdis hB').trans ?_
      refine mul_le_mul_of_nonneg_left ?_ (by positivity)
      refine (D2_path h hU (unit i) (2 ^ k)).trans ?_
      have : (((2 ^ k : ℕ) : ℝ)) ^ 2 = 4 ^ k := by push_cast; rw [← pow_mul, mul_comm, pow_mul]; norm_num
      rw [this]
      gcongr
      exact hd i) K hL
  have h1 : av2 P τ a U (boxS L fun _ => 1) = ∫ ω, a ω * U ω ∂P := by
    simp [boxS_one, av2, cr_zero h]
  have h2 := av2_le h ha hU hα (B := boxS L fun _ => 2 ^ K) (boxS_nonempty fun _ => by positivity)
  rw [c] at h2
  push_cast at h2
  rw [h1] at s
  have h3 : ∑ k ∈ Finset.range K, 3 * (α / 4 / √((8:ℝ) ^ k) * (4 ^ k * d)) ≤ 3 * α * √2 ^ K * d := by
    have h4 : ∀ k ∈ Finset.range K, 3 * (α / 4 / √((8:ℝ) ^ k) * (4 ^ k * d)) = 3 / 4 * α * d * √2 ^ k := by
      intro k _
      rw [sqrt_eight_pow]
      have : (4:ℝ) ^ k = (2 * √2) ^ k * √2 ^ k := by
        rw [← mul_pow, mul_assoc, Real.mul_self_sqrt (by norm_num)]; norm_num
      rw [this]
      field_simp
    rw [Finset.sum_congr rfl h4, ← Finset.mul_sum]
    have := geom2_le K
    calc 3 / 4 * α * d * ∑ k ∈ Finset.range K, (√2 : ℝ) ^ k ≤ 3 / 4 * α * d * (3 * √2 ^ K) := by gcongr
      _ ≤ 3 * α * √2 ^ K * d := by
        have : 0 ≤ α * √2 ^ K * d := by positivity
        nlinarith
  have h5 := norm_le_norm_add_norm_sub' (∫ ω, a ω * U ω ∂P) (av2 P τ a U (boxS L fun _ => 2 ^ K))
  have h6 : α / √((8:ℝ) ^ K) * nm P U = α * (nm P U / √((8:ℝ) ^ K)) := by ring
  rw [h6] at h2
  linarith

end chain

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false

namespace RFXYProof

/-! ### The massive Green function on the torus -/

section green
variable {L : ℕ} [NeZero L]

lemma sum_shift (f : Site L → ℝ) (z : Site L) : ∑ x, f (x + z) = ∑ x, f x :=
  Equiv.sum_comp (Equiv.addRight z) f

lemma sum_shift_sub (f : Site L → ℝ) (z : Site L) : ∑ x, f (x - z) = ∑ x, f x :=
  Equiv.sum_comp (Equiv.subRight z) f

/-- Second difference in direction `e`. -/
def dd (e : Site L) (u : Site L → ℝ) (x : Site L) : ℝ := u (x + e) + u (x - e) - 2 * u x

/-- The lattice Laplacian. -/
def lap (u : Site L → ℝ) (x : Site L) : ℝ := ∑ i : Fin 3, dd (unit i) u x

lemma sum_mul_dd (e : Site L) (u v : Site L → ℝ) :
    ∑ x, u x * dd e v x = -∑ x, (u (x + e) - u x) * (v (x + e) - v x) := by
  unfold dd
  have h1 : ∑ x, u (x + e) * v (x + e) = ∑ x, u x * v x := sum_shift (fun x => u x * v x) e
  have h2 : ∑ x, u (x + e) * v x = ∑ x, u x * v (x - e) := by
    rw [← sum_shift_sub (fun x => u (x + e) * v x) e]
    simp
  have e1 : ∑ x, u x * (v (x + e) + v (x - e) - 2 * v x) =
      ∑ x, u x * v (x + e) + ∑ x, u x * v (x - e) - 2 * ∑ x, u x * v x := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun x _ => by ring
  have e2 : ∑ x, (u (x + e) - u x) * (v (x + e) - v x) =
      ∑ x, u (x + e) * v (x + e) - ∑ x, u (x + e) * v x - ∑ x, u x * v (x + e) + ∑ x, u x * v x := by
    rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun x _ => by ring
  rw [e1, e2, h1, h2]; ring

lemma sum_dd_mul_dd_nonneg (e e' : Site L) (u : Site L → ℝ) : 0 ≤ ∑ x, dd e u x * dd e' u x := by
  have h1 : ∑ x, dd e u x * dd e' u x = ∑ x, ((u (x + e' + e) - u (x + e')) - (u (x + e) - u x)) ^ 2 := by
    have h2 : ∑ x, dd e u x * dd e' u x = ∑ x, dd e' u x * dd e u x := Finset.sum_congr rfl fun x _ => mul_comm _ _
    rw [h2, sum_mul_dd]
    have h3 : ∀ x, dd e' u (x + e) - dd e' u x = dd e' (fun x => u (x + e) - u x) x := by
      intro x
      unfold dd
      have e1 : x + e + e' = x + e' + e := by abel
      have e2 : x + e - e' = x - e' + e := by abel
      rw [e1, e2]; ring
    simp only [h3]
    have h4 := sum_mul_dd e' (fun x => u (x + e) - u x) (fun x => u (x + e) - u x)
    have h5 : ∑ x, dd e' (fun x => u (x + e) - u x) x * (u (x + e) - u x) =
        ∑ x, (u (x + e) - u x) * dd e' (fun x => u (x + e) - u x) x := Finset.sum_congr rfl fun x _ => mul_comm _ _
    rw [h5, h4, neg_neg]
    exact Finset.sum_congr rfl fun x _ => by ring
  rw [h1]
  exact Finset.sum_nonneg fun x _ => sq_nonneg _

lemma dd_le_lap (i : Fin 3) (u : Site L → ℝ) : ∑ x, dd (unit i) u x ^ 2 ≤ ∑ x, lap u x ^ 2 := by
  have h1 : ∑ x, lap u x ^ 2 = ∑ j : Fin 3, ∑ k : Fin 3, ∑ x, dd (unit j) u x * dd (unit k) u x := by
    unfold lap
    simp only [sq, Finset.sum_mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun j _ => Finset.sum_comm
  rw [h1]
  calc ∑ x, dd (unit i) u x ^ 2 = ∑ x, dd (unit i) u x * dd (unit i) u x := Finset.sum_congr rfl fun x _ => sq _
    _ ≤ ∑ k : Fin 3, ∑ x, dd (unit i) u x * dd (unit k) u x :=
        Finset.single_le_sum (f := fun k => ∑ x, dd (unit i) u x * dd (unit k) u x)
          (fun k _ => sum_dd_mul_dd_nonneg _ _ _) (Finset.mem_univ i)
    _ ≤ _ := Finset.single_le_sum (f := fun j => ∑ k : Fin 3, ∑ x, dd (unit j) u x * dd (unit k) u x)
          (fun j _ => Finset.sum_nonneg fun k _ => sum_dd_mul_dd_nonneg _ _ _) (Finset.mem_univ i)

/-- `m² - Δ` as a linear map. -/
def helm (m : ℝ) : (Site L → ℝ) →ₗ[ℝ] (Site L → ℝ) where
  toFun u x := m ^ 2 * u x - lap u x
  map_add' u v := by
    funext x
    simp only [lap, dd, Pi.add_apply, Fin.sum_univ_three]
    ring
  map_smul' c u := by
    funext x
    simp only [lap, dd, Pi.smul_apply, smul_eq_mul, Fin.sum_univ_three, RingHom.id_apply]
    ring

lemma helm_apply (m : ℝ) (u : Site L → ℝ) (x : Site L) : helm m u x = m ^ 2 * u x - lap u x := rfl

lemma sum_mul_helm (m : ℝ) (u v : Site L → ℝ) :
    ∑ x, u x * helm m v x = m ^ 2 * ∑ x, u x * v x + ∑ i : Fin 3, ∑ x, (u (x + unit i) - u x) * (v (x + unit i) - v x) := by
  have h1 : ∑ x, u x * helm m v x = m ^ 2 * ∑ x, u x * v x - ∑ i : Fin 3, ∑ x, u x * dd (unit i) v x := by
    rw [Finset.sum_comm, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [helm_apply, lap, mul_sub, Finset.mul_sum]; ring
  rw [h1]
  simp only [sum_mul_dd, Finset.sum_neg_distrib]
  ring

lemma helm_symm (m : ℝ) (u v : Site L → ℝ) : ∑ x, u x * helm m v x = ∑ x, helm m u x * v x := by
  have h2 : ∑ x, helm m u x * v x = ∑ x, v x * helm m u x := Finset.sum_congr rfl fun x _ => mul_comm _ _
  rw [h2, sum_mul_helm, sum_mul_helm]
  congr 1
  · congr 1; exact Finset.sum_congr rfl fun x _ => mul_comm _ _
  · exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun x _ => mul_comm _ _

lemma helm_coercive (m : ℝ) (u : Site L → ℝ) : m ^ 2 * ∑ x, u x ^ 2 ≤ ∑ x, u x * helm m u x := by
  rw [sum_mul_helm]
  have h1 : ∑ x, u x * u x = ∑ x, u x ^ 2 := Finset.sum_congr rfl fun x _ => (sq _).symm
  rw [h1]
  have : 0 ≤ ∑ i : Fin 3, ∑ x, (u (x + unit i) - u x) * (u (x + unit i) - u x) :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun x _ => mul_self_nonneg _
  linarith

lemma helm_surj {m : ℝ} (hm : 0 < m) : Function.Surjective (helm (L := L) m) := by
  apply LinearMap.injective_iff_surjective.1
  rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
  intro u hu
  have h1 := helm_coercive m u
  rw [hu] at h1
  simp only [Pi.zero_apply, mul_zero, Finset.sum_const_zero] at h1
  have h2 : ∑ x, u x ^ 2 = 0 := by
    apply le_antisymm
    · by_contra h
      push Not at h
      have : 0 < m ^ 2 * ∑ x, u x ^ 2 := by positivity
      linarith
    · exact Finset.sum_nonneg fun x _ => sq_nonneg _
  funext x
  have h3 := (Finset.sum_eq_zero_iff_of_nonneg fun x _ => sq_nonneg (u x)).1 h2 x (Finset.mem_univ x)
  simpa using h3

/-- Translations acting on the torus itself. -/
def tr (z x : Site L) : Site L := x + z

lemma act_tr : Act L (Measure.count : Measure (Site L)) (tr (L := L)) where
  mp z := measurePreserving_add_right _ _
  add x y ω := by unfold tr; abel
  zero ω := by simp [tr]

lemma bm_site (u : Site L → ℂ) : BM u :=
  ⟨measurable_of_finite u, ∑ x, ‖u x‖, fun x => Finset.single_le_sum (f := fun x => ‖u x‖) (fun _ _ => norm_nonneg _) (Finset.mem_univ x)⟩

lemma nm_count (u : Site L → ℂ) : nm Measure.count u = √(∑ x, ‖u x‖ ^ 2) := by
  unfold nm; rw [integral_count]

lemma nm_count_real (u : Site L → ℝ) : nm Measure.count (fun x => (u x : ℂ)) = √(∑ x, u x ^ 2) := by
  rw [nm_count]; simp

/-- Dirac mass at the origin. -/
def dl (L : ℕ) [NeZero L] (x : Site L) : ℝ := if x = 0 then 1 else 0

lemma sum_dl_mul (u : Site L → ℝ) : ∑ x, dl L x * u x = u 0 := by simp [dl]

lemma sqc_dl : SqC (Measure.count : Measure (Site L)) (tr (L := L)) (fun x => (dl L x : ℂ)) 1 := by
  intro B
  rw [nm_count, one_mul]
  apply Real.sqrt_le_sqrt
  have h1 : ∀ x : Site L, ∑ y ∈ B, ((dl L (tr (-y) x) : ℝ) : ℂ) = if x ∈ B then 1 else 0 := by
    intro x
    have : ∀ y, ((dl L (tr (-y) x) : ℝ) : ℂ) = if x = y then 1 else 0 := by
      intro y
      unfold dl tr
      by_cases h : x = y
      · simp [h]
      · have : x + -y ≠ 0 := by rwa [← sub_eq_add_neg, sub_ne_zero]
        simp [h, this]
    simp only [this]
    rw [Finset.sum_ite_eq]
  simp only [h1]
  have h2 : ∀ x : Site L, ‖(if x ∈ B then (1:ℂ) else 0)‖ ^ 2 = if x ∈ B then (1:ℝ) else 0 := by
    intro x; by_cases h : x ∈ B <;> simp [h]
  simp only [h2]
  simp

lemma integral_dl (u : Site L → ℝ) : ∫ x, (dl L x : ℂ) * (u x : ℂ) ∂(Measure.count : Measure (Site L)) = (u 0 : ℂ) := by
  rw [integral_count, ← sum_dl_mul u]; push_cast; rfl

lemma exists_dyadic {m : ℝ} (hm : 0 < m) (hm1 : m ≤ 1) : ∃ K : ℕ, (2:ℝ) ^ K ≤ 1 / m ∧ 1 / m ≤ 2 * 2 ^ K := by
  obtain ⟨n, h1, h2⟩ := exists_nat_pow_near (x := 1 / m) (y := (2:ℝ)) (by rw [le_div_iff₀ hm]; linarith) (by norm_num)
  refine ⟨n, h1, ?_⟩
  rw [pow_succ] at h2
  linarith

lemma sqrt_two_pow_sq (K : ℕ) : (√2 ^ K) ^ 2 = (2:ℝ) ^ K := by
  rw [← pow_mul, mul_comm, pow_mul, Real.sq_sqrt (by norm_num)]

lemma green_energy {m : ℝ} {G : Site L → ℝ} (hG : helm m G = dl L) :
    m ^ 2 * ∑ x, G x ^ 2 + ∑ i : Fin 3, ∑ x, (G (x + unit i) - G x) ^ 2 = G 0 := by
  have h1 := sum_mul_helm m G G
  rw [hG] at h1
  have h2 : ∑ x, G x * dl L x = G 0 := by rw [← sum_dl_mul G]; exact Finset.sum_congr rfl fun x _ => mul_comm _ _
  rw [h2] at h1
  rw [h1]
  simp only [sq]

lemma green_W0 {m : ℝ} {G W : Site L → ℝ} (hG : helm m G = dl L) (hW : helm m W = G) : W 0 = ∑ x, G x ^ 2 := by
  rw [← sum_dl_mul W]
  have h1 := helm_symm m G W
  rw [hG, hW] at h1
  rw [← h1]
  exact Finset.sum_congr rfl fun x _ => (sq _).symm

lemma green_W {m : ℝ} {G W : Site L → ℝ} (hW : helm m W = G) :
    m ^ 2 * √(∑ x, W x ^ 2) ≤ √(∑ x, G x ^ 2) := by
  set N := √(∑ x, G x ^ 2) with hN
  have hN0 : 0 ≤ N := Real.sqrt_nonneg _
  set NW := √(∑ x, W x ^ 2) with hNW
  have hNW0 : 0 ≤ NW := Real.sqrt_nonneg _
  have hNW2 : NW ^ 2 = ∑ x, W x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
  have h1 := helm_coercive m W
  rw [hW, ← hNW2] at h1
  have h2 : ∑ x, W x * G x ≤ NW * N := by
    rw [hNW, hN, ← Real.sqrt_mul (Finset.sum_nonneg fun x _ => sq_nonneg _)]
    exact Real.le_sqrt_of_sq_le (Finset.sum_mul_sq_le_sq_mul_sq _ _ _)
  rcases eq_or_lt_of_le hNW0 with h | h
  · rw [← h]; simpa using hN0
  · have : m ^ 2 * NW * NW ≤ N * NW := by nlinarith
    exact le_of_mul_le_mul_right this h

lemma green_D2 {m : ℝ} {G W : Site L → ℝ} (hW : helm m W = G) (i : Fin 3) :
    nm Measure.count (D2 (tr (L := L)) (fun x => (W x : ℂ)) (unit i)) ≤ 2 * √(∑ x, G x ^ 2) := by
  have hW1 := green_W hW
  have hN2 : √(∑ x, G x ^ 2) ^ 2 = ∑ x, G x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
  have hNW2 : √(∑ x, W x ^ 2) ^ 2 = ∑ x, W x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
  have h1 : nm Measure.count (D2 (tr (L := L)) (fun x => (W x : ℂ)) (unit i)) = √(∑ x, dd (unit i) W x ^ 2) := by
    rw [← nm_count_real]
    apply nm_congr_norm
    intro x
    simp [D2, tr, dd, sub_eq_add_neg]
  rw [h1]
  have h2 := dd_le_lap i W
  have h3 : ∑ x, lap W x ^ 2 ≤ (2 * √(∑ x, G x ^ 2)) ^ 2 := by
    have h4 : ∀ x, lap W x = m ^ 2 * W x - G x := fun x => by rw [← hW, helm_apply]; ring
    calc ∑ x, lap W x ^ 2 ≤ ∑ x, (2 * (m ^ 2) ^ 2 * W x ^ 2 + 2 * G x ^ 2) :=
          Finset.sum_le_sum fun x _ => by rw [h4]; nlinarith [sq_nonneg (m ^ 2 * W x + G x)]
      _ = 2 * (m ^ 2 * √(∑ x, W x ^ 2)) ^ 2 + 2 * √(∑ x, G x ^ 2) ^ 2 := by
          rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, mul_pow, hNW2, hN2]; ring
      _ ≤ 2 * √(∑ x, G x ^ 2) ^ 2 + 2 * √(∑ x, G x ^ 2) ^ 2 := by gcongr
      _ = (2 * √(∑ x, G x ^ 2)) ^ 2 := by ring
  exact Real.sqrt_le_iff.2 ⟨by positivity, h2.trans h3⟩

lemma green_l2 {m : ℝ} (hm : 0 < m) {G W : Site L → ℝ} (hG : helm m G = dl L) (hW : helm m W = G) {K : ℕ}
    (hKL : 2 ^ K ≤ L) (hK2 : 1 / m ≤ 2 * 2 ^ K) : √(∑ x, G x ^ 2) ≤ 10 * √2 ^ K := by
  have hW1 := green_W hW
  have hW0 := green_W0 hG hW
  have hN2 : √(∑ x, G x ^ 2) ^ 2 = ∑ x, G x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
  have hc2 := chain2 (act_tr (L := L)) (bm_site _) (bm_site _) zero_le_one sqc_dl (green_D2 hW) K hKL
  rw [integral_dl, Complex.norm_real, Real.norm_eq_abs, nm_count_real, one_mul, hW0] at hc2
  have hN0 : 0 ≤ √(∑ x, G x ^ 2) := Real.sqrt_nonneg _
  have hNW0 : 0 ≤ √(∑ x, W x ^ 2) := Real.sqrt_nonneg _
  generalize √(∑ x, G x ^ 2) = N at *
  generalize √(∑ x, W x ^ 2) = NW at *
  have hq0 : 0 < √2 ^ K := by positivity
  have hq2 : (√2 ^ K) ^ 2 = 2 ^ K := sqrt_two_pow_sq K
  have h8 : √((8:ℝ) ^ K) = (√2 ^ K) ^ 3 := by
    rw [sqrt_eight_pow, mul_pow, ← hq2]; ring
  rw [h8] at hc2
  have hc3 := (le_abs_self _).trans hc2
  nth_rewrite 1 [← hN2] at hc3
  have hqm2 : 1 ≤ 2 * (√2 ^ K) ^ 2 * m := by rw [hq2]; rwa [div_le_iff₀ hm] at hK2
  generalize √2 ^ K = q at *
  have h1 : N ^ 2 ≤ 3 * q * (2 * N) + NW / q ^ 3 := hc3
  have h2 : NW / q ^ 3 ≤ 4 * q * N := by
    rw [div_le_iff₀ (by positivity)]
    have h3 : NW ≤ (2 * q ^ 2 * m) ^ 2 * NW := by
      have : 1 ≤ (2 * q ^ 2 * m) ^ 2 := one_le_pow₀ hqm2
      nlinarith
    calc NW ≤ (2 * q ^ 2 * m) ^ 2 * NW := h3
      _ = 4 * q ^ 4 * (m ^ 2 * NW) := by ring
      _ ≤ 4 * q ^ 4 * N := by gcongr
      _ = 4 * q * N * q ^ 3 := by ring
  rcases eq_or_lt_of_le hN0 with h | h
  · rw [← h]; positivity
  · have : N * N ≤ 10 * q * N := by nlinarith
    exact le_of_mul_le_mul_right this h

lemma green_d1 {m : ℝ} {G : Site L → ℝ} (hG : helm m G = dl L) (i : Fin 3) :
    nm Measure.count (fun x => (G x : ℂ) - (G (tr (unit i) x) : ℂ)) ≤ √(G 0) := by
  have h1 : nm Measure.count (fun x => (G x : ℂ) - (G (tr (unit i) x) : ℂ)) = √(∑ x, (G (x + unit i) - G x) ^ 2) := by
    rw [← nm_count_real]
    apply nm_congr_norm
    intro x
    simp only [tr]
    rw [← norm_neg]; congr 1; push_cast; ring
  rw [h1]
  apply Real.sqrt_le_sqrt
  rw [← green_energy hG]
  have h2 : ∑ x, (G (x + unit i) - G x) ^ 2 ≤ ∑ i : Fin 3, ∑ x, (G (x + unit i) - G x) ^ 2 :=
    Finset.single_le_sum (f := fun i : Fin 3 => ∑ x, (G (x + unit i) - G x) ^ 2)
      (fun i _ => Finset.sum_nonneg fun x _ => sq_nonneg _) (Finset.mem_univ i)
  have h3 : 0 ≤ m ^ 2 * ∑ x, G x ^ 2 := mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun x _ => sq_nonneg _)
  linarith

lemma green_zero_nonneg {m : ℝ} {G : Site L → ℝ} (hG : helm m G = dl L) : 0 ≤ G 0 := by
  rw [← green_energy hG]
  have h1 : 0 ≤ ∑ i : Fin 3, ∑ x, (G (x + unit i) - G x) ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun x _ => sq_nonneg _
  have h3 : 0 ≤ m ^ 2 * ∑ x, G x ^ 2 := mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun x _ => sq_nonneg _)
  linarith

lemma green_zero_le {m : ℝ} (hm : 0 < m) (hm1 : m ≤ 1) {G W : Site L → ℝ} (hG : helm m G = dl L) (hW : helm m W = G) {K : ℕ}
    (hKL : 2 ^ K ≤ L) (hK2 : 1 / m ≤ 2 * 2 ^ K) : G 0 ≤ 144 := by
  have hNq := green_l2 hm hG hW hKL hK2
  have hG00 := green_zero_nonneg hG
  have hc1 := chain1 (act_tr (L := L)) (bm_site _) (bm_site (fun x => (G x : ℂ))) zero_le_one sqc_dl (green_d1 hG) K hKL
  rw [integral_dl, Complex.norm_real, Real.norm_eq_abs, nm_count_real, one_mul] at hc1
  have hq2 : (√2 ^ K) ^ 2 = 2 ^ K := sqrt_two_pow_sq K
  have h8 : √((8:ℝ) ^ K) = (√2 ^ K) ^ 3 := by
    rw [sqrt_eight_pow, mul_pow, ← hq2]; ring
  rw [h8] at hc1
  have hq0 : 0 < √2 ^ K := by positivity
  have hqm2 : 1 ≤ 2 * (√2 ^ K) ^ 2 := by
    rw [hq2]
    refine le_trans ?_ hK2
    rw [le_div_iff₀ hm]; linarith
  generalize √2 ^ K = q at *
  have hN0 : 0 ≤ √(∑ x, G x ^ 2) := Real.sqrt_nonneg _
  generalize √(∑ x, G x ^ 2) = N at *
  have hg0 : 0 ≤ √(G 0) := Real.sqrt_nonneg _
  have hg2 : √(G 0) ^ 2 = G 0 := Real.sq_sqrt hG00
  have h1 := (le_abs_self _).trans hc1
  generalize √(G 0) = g at *
  have h4 : N / q ^ 3 ≤ 20 := by
    rw [div_le_iff₀ (by positivity)]
    calc N ≤ 10 * q := hNq
      _ ≤ 10 * q * (2 * q ^ 2) := le_mul_of_one_le_right (by positivity) hqm2
      _ = 20 * q ^ 3 := by ring
  have h6 : g ^ 2 ≤ 6 * g + 20 := by rw [hg2]; linarith
  have h7 : g ≤ 12 := by nlinarith
  rw [← hg2]
  nlinarith

/-- Existence and norm bounds of the massive Green function, uniformly in the volume. -/
theorem green {m : ℝ} (hm : 0 < m) (hm1 : m ≤ 1) (hL : 1 / m ≤ L) :
    ∃ G : Site L → ℝ, (∀ x, m ^ 2 * G x - lap G x = dl L x) ∧
      ∑ x, G x ^ 2 ≤ 144 / m ∧ 0 ≤ G 0 ∧ G 0 ≤ 144 ∧
      m ^ 2 * ∑ x, G x ^ 2 + ∑ i : Fin 3, ∑ x, (G (x + unit i) - G x) ^ 2 = G 0 := by
  obtain ⟨G, hG⟩ := helm_surj (L := L) hm (dl L)
  obtain ⟨W, hW⟩ := helm_surj (L := L) hm G
  obtain ⟨K, hK1, hK2⟩ := exists_dyadic hm hm1
  have hKL : 2 ^ K ≤ L := by
    have : ((2 ^ K : ℕ) : ℝ) ≤ L := by push_cast; exact hK1.trans hL
    exact_mod_cast this
  refine ⟨G, fun x => by rw [← helm_apply, hG], ?_, green_zero_nonneg hG, green_zero_le hm hm1 hG hW hKL hK2, green_energy hG⟩
  have hNq := green_l2 hm hG hW hKL hK2
  have hN2 : √(∑ x, G x ^ 2) ^ 2 = ∑ x, G x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
  have hq2 : (√2 ^ K) ^ 2 = 2 ^ K := sqrt_two_pow_sq K
  rw [← hN2, le_div_iff₀ hm]
  have h5 : (2:ℝ) ^ K * m ≤ 1 := by rwa [le_div_iff₀ hm] at hK1
  calc √(∑ x, G x ^ 2) ^ 2 * m ≤ (10 * √2 ^ K) ^ 2 * m := by gcongr
    _ = 100 * (2 ^ K * m) := by rw [mul_pow, hq2]; ring
    _ ≤ 144 := by linarith

end green

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false

namespace RFXYProof

/-! ### Characters of the disorder -/

lemma integral_angle_char (k : ℤ) :
    ∫ t, Complex.exp ((k : ℂ) * t * Complex.I) ∂angleMeasure = if k = 0 then 1 else 0 := by
  unfold angleMeasure
  rw [integral_smul_measure, ← intervalIntegral.integral_of_le (by positivity)]
  rw [ENNReal.toReal_inv, ENNReal.toReal_ofReal (by positivity)]
  by_cases hk : k = 0
  · subst hk
    simp only [Int.cast_zero, zero_mul, Complex.exp_zero, intervalIntegral.integral_const, sub_zero, if_true]
    rw [← smul_assoc, smul_eq_mul, inv_mul_cancel₀ (by positivity), one_smul]
  · rw [if_neg hk]
    have hc : (k : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by exact_mod_cast hk) Complex.I_ne_zero
    have h1 : ∀ t : ℝ, Complex.exp ((k : ℂ) * t * Complex.I) = Complex.exp ((k : ℂ) * Complex.I * t) := by
      intro t; congr 1; ring
    simp only [h1]
    rw [integral_exp_mul_complex hc]
    have h2 : Complex.exp ((k : ℂ) * Complex.I * ((2 * Real.pi : ℝ) : ℂ)) = 1 := by
      rw [Complex.exp_eq_one_iff]
      exact ⟨k, by push_cast; ring⟩
    rw [h2]
    simp

section chars
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma integral_char (k : Site L → ℤ) :
    ∫ φ, Complex.exp ((∑ x, (k x : ℂ) * (φ x : ℂ)) * Complex.I) ∂uniformAngles L = if k = 0 then 1 else 0 := by
  have h1 : ∀ φ : Angles L, Complex.exp ((∑ x, (k x : ℂ) * (φ x : ℂ)) * Complex.I) =
      ∏ x, Complex.exp ((k x : ℂ) * (φ x : ℂ) * Complex.I) := by
    intro φ; rw [Finset.sum_mul, Complex.exp_sum]
  simp only [h1]
  unfold uniformAngles
  rw [integral_fintype_prod_eq_prod (𝕜 := ℂ) (fun x (t : ℝ) => Complex.exp ((k x : ℂ) * (t : ℂ) * Complex.I))]
  simp only [integral_angle_char]
  by_cases hk : k = 0
  · subst hk; simp
  · rw [if_neg hk]
    obtain ⟨x, hx⟩ : ∃ x, k x ≠ 0 := by
      by_contra h
      push Not at h
      exact hk (funext h)
    exact Finset.prod_eq_zero (Finset.mem_univ x) (if_neg hx)

lemma measurePreserving_fst (β H : ℝ) : MeasurePreserving Prod.fst (joint L β H) (uniformAngles L) := by
  refine ⟨measurable_fst, ?_⟩
  ext A hA
  rw [Measure.map_apply measurable_fst hA]
  have h := integral_joint_fst (L := L) β H (F := A.indicator fun _ => (1:ℝ)) (measurable_const.indicator hA) (C := 1)
    (fun p => by by_cases h : p ∈ A <;> simp [h])
  have h1 : (fun p : Angles L × Angles L => A.indicator (fun _ => (1:ℝ)) p.1) =
      (Prod.fst ⁻¹' A).indicator fun _ => (1:ℝ) := by
    funext p; rfl
  rw [h1, integral_indicator hA, integral_indicator (measurable_fst hA)] at h
  simp only [integral_const, smul_eq_mul, mul_one, Measure.real, Measure.restrict_apply MeasurableSet.univ, Set.univ_inter] at h
  rw [← ENNReal.ofReal_toReal (measure_ne_top (joint L β H) _), h, ENNReal.ofReal_toReal (measure_ne_top _ _)]

lemma integral_fst {F : Angles L → ℂ} (hF : Measurable F) :
    ∫ p, F p.1 ∂joint L β H = ∫ φ, F φ ∂uniformAngles L := by
  have h1 := integral_map (μ := joint L β H) (φ := Prod.fst) measurable_fst.aemeasurable (f := F) hF.aestronglyMeasurable
  rw [(measurePreserving_fst β H).map_eq] at h1
  exact h1.symm

/-- The field at `x` as a unit complex number. -/
noncomputable def nn (x : Site L) (p : Angles L × Angles L) : ℂ := Complex.exp ((p.1 x : ℂ) * Complex.I)

/-- The spin at `x` as a unit complex number. -/
noncomputable def ss (x : Site L) (p : Angles L × Angles L) : ℂ := Complex.exp ((p.2 x : ℂ) * Complex.I)

lemma norm_nn (x : Site L) (p : Angles L × Angles L) : ‖nn x p‖ = 1 := Complex.norm_exp_ofReal_mul_I _
lemma norm_ss (x : Site L) (p : Angles L × Angles L) : ‖ss x p‖ = 1 := Complex.norm_exp_ofReal_mul_I _

lemma measurable_nn (x : Site L) : Measurable (nn (L := L) x) := by
  unfold nn
  exact Complex.measurable_exp.comp ((Complex.measurable_ofReal.comp ((measurable_pi_apply x).comp measurable_fst)).mul_const _)

lemma measurable_ss (x : Site L) : Measurable (ss (L := L) x) := by
  unfold ss
  exact Complex.measurable_exp.comp ((Complex.measurable_ofReal.comp ((measurable_pi_apply x).comp measurable_snd)).mul_const _)

lemma bm_nn (x : Site L) : BM (nn (L := L) x) := ⟨measurable_nn x, 1, fun p => (norm_nn x p).le⟩
lemma bm_ss (x : Site L) : BM (ss (L := L) x) := ⟨measurable_ss x, 1, fun p => (norm_ss x p).le⟩

lemma nn_conj (x : Site L) (p : Angles L × Angles L) :
    conj (nn x p) = Complex.exp (((-1 : ℤ) : ℂ) * (p.1 x : ℂ) * Complex.I) := by
  unfold nn
  rw [← Complex.exp_conj]
  congr 1
  simp

lemma integral_exp_fst (k : Site L → ℤ) :
    ∫ p, Complex.exp ((∑ x, (k x : ℂ) * (p.1 x : ℂ)) * Complex.I) ∂joint L β H = if k = 0 then 1 else 0 := by
  have h1 : Measurable fun φ : Angles L => Complex.exp ((∑ x, (k x : ℂ) * (φ x : ℂ)) * Complex.I) := by
    refine Complex.measurable_exp.comp (Measurable.mul_const ?_ _)
    exact Finset.measurable_sum _ fun x _ => (Complex.measurable_ofReal.comp (measurable_pi_apply x)).const_mul _
  rw [integral_fst (β := β) (H := H) h1, integral_char]

/-- Generic monomial in the disorder: product over a list of signed sites. -/
lemma nn_eq_single (y : Site L) (p : Angles L × Angles L) :
    nn y p = Complex.exp ((∑ x, ((Pi.single y (1:ℤ) : Site L → ℤ) x : ℂ) * (p.1 x : ℂ)) * Complex.I) := by
  unfold nn
  congr 2
  rw [Finset.sum_eq_single y]
  · simp
  · intro x _ hx; simp [Pi.single_eq_of_ne hx]
  · intro h; exact absurd (Finset.mem_univ y) h

lemma nn_conj_eq_single (y : Site L) (p : Angles L × Angles L) :
    conj (nn y p) = Complex.exp ((∑ x, ((-Pi.single y (1:ℤ) : Site L → ℤ) x : ℂ) * (p.1 x : ℂ)) * Complex.I) := by
  rw [nn_eq_single, ← Complex.exp_conj]
  congr 1
  simp only [map_mul, map_sum, Complex.conj_I, Complex.conj_ofReal, Pi.neg_apply, Int.cast_neg]
  rw [mul_neg, ← neg_mul, ← Finset.sum_neg_distrib]
  congr 1
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [neg_mul]
  congr 2
  exact map_intCast (starRingEnd ℂ) _

lemma exp_mul_exp (k l : Site L → ℤ) (φ : Angles L) :
    Complex.exp ((∑ x, (k x : ℂ) * (φ x : ℂ)) * Complex.I) * Complex.exp ((∑ x, (l x : ℂ) * (φ x : ℂ)) * Complex.I) =
    Complex.exp ((∑ x, ((k + l) x : ℂ) * (φ x : ℂ)) * Complex.I) := by
  rw [← Complex.exp_add, ← add_mul, ← Finset.sum_add_distrib]
  congr 2
  refine Finset.sum_congr rfl fun x _ => ?_
  simp only [Pi.add_apply, Int.cast_add]; ring

lemma sum_single (y : Site L) : ∑ x, (Pi.single y (1:ℤ) : Site L → ℤ) x = 1 := by
  rw [Finset.sum_eq_single y]
  · simp
  · intro x _ hx; simp [Pi.single_eq_of_ne hx]
  · intro h; exact absurd (Finset.mem_univ y) h

/-- `E n_y conj(n_z) = δ`. -/
lemma ex_nn_conj (y z : Site L) : ∫ p, nn y p * conj (nn z p) ∂joint L β H = if y = z then 1 else 0 := by
  simp only [nn_eq_single y, nn_conj_eq_single z, exp_mul_exp]
  rw [integral_exp_fst]
  by_cases h : y = z
  · subst h; simp
  · rw [if_neg h, if_neg]
    intro h0
    have := congrFun h0 y
    simp [Pi.single_eq_of_ne h] at this

/-- `E n_y n_z = 0`. -/
lemma ex_nn_nn (y z : Site L) : ∫ p, nn y p * nn z p ∂joint L β H = 0 := by
  simp only [nn_eq_single y, nn_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ x, (Pi.single y (1:ℤ) + Pi.single z (1:ℤ) : Site L → ℤ) x = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Finset.sum_add_distrib, sum_single] at h1
  omega

lemma ex_nn (y : Site L) : ∫ p, nn y p ∂joint L β H = 0 := by
  simp only [nn_eq_single y]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ x, (Pi.single y (1:ℤ) : Site L → ℤ) x = 0 := by rw [h0]; simp
  rw [sum_single] at h1
  omega

/-- cubic moments of odd charge vanish -/
lemma ex_nn3 (x y z : Site L) : ∫ p, conj (nn x p) * (nn y p * nn z p) ∂joint L β H = 0 := by
  simp only [nn_conj_eq_single x, nn_eq_single y, nn_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ w, (-Pi.single x (1:ℤ) + (Pi.single y (1:ℤ) + Pi.single z (1:ℤ)) : Site L → ℤ) w = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Pi.neg_apply, Finset.sum_add_distrib, Finset.sum_neg_distrib, sum_single] at h1
  omega

lemma ex_nn3' (x y z : Site L) : ∫ p, conj (nn x p) * (nn y p * conj (nn z p)) ∂joint L β H = 0 := by
  simp only [nn_conj_eq_single x, nn_eq_single y, nn_conj_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ w, (-Pi.single x (1:ℤ) + (Pi.single y (1:ℤ) + -Pi.single z (1:ℤ)) : Site L → ℤ) w = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Pi.neg_apply, Finset.sum_add_distrib, Finset.sum_neg_distrib, sum_single] at h1
  omega

lemma ex_nn3'' (x y z : Site L) : ∫ p, conj (nn x p) * (conj (nn y p) * conj (nn z p)) ∂joint L β H = 0 := by
  simp only [nn_conj_eq_single x, nn_conj_eq_single y, nn_conj_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ w, (-Pi.single x (1:ℤ) + (-Pi.single y (1:ℤ) + -Pi.single z (1:ℤ)) : Site L → ℤ) w = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Pi.neg_apply, Finset.sum_add_distrib, Finset.sum_neg_distrib, sum_single] at h1
  omega

/-- fourth moments -/
lemma ex_nn4 (y z y' z' : Site L) (h1 : ¬(y = y' ∧ z = z')) (h2 : ¬(y = z' ∧ z = y')) :
    ∫ p, (nn y p * nn z p) * conj (nn y' p * nn z' p) ∂joint L β H = 0 := by
  simp only [map_mul, nn_conj_eq_single y', nn_conj_eq_single z', nn_eq_single y, nn_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h3 : ∀ w, (Pi.single y (1:ℤ) : Site L → ℤ) w + (Pi.single z (1:ℤ) : Site L → ℤ) w =
      (Pi.single y' (1:ℤ) : Site L → ℤ) w + (Pi.single z' (1:ℤ) : Site L → ℤ) w := by
    intro w
    have := congrFun h0 w
    simp only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply] at this
    linarith
  have hy := h3 y
  have hz := h3 z
  simp only [Pi.single_apply] at hy hz
  by_cases a : y = y'
  · subst a
    have b : ¬ z = z' := fun h => h1 ⟨rfl, h⟩
    simp only [if_true, if_neg b] at hz
    by_cases c : z = y
    · simp [c] at hz
    · simp [c] at hz
  · by_cases b : y = z'
    · subst b
      have c : ¬ z = y' := fun h => h2 ⟨rfl, h⟩
      simp only [if_neg c] at hz
      by_cases e : z = y
      · simp [e] at hz
      · simp [e] at hz
    · simp only [if_neg a, if_neg b, if_true] at hy
      by_cases c : y = z
      · simp [c] at hy
      · simp [c] at hy

end chars

/-! ### Schur test for almost orthogonal families -/

section schur
variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P] {ι : Type*} [Fintype ι]

lemma schur (e : ι → Ω → ℂ) (he : ∀ i, BM (e i)) (M : ι → ι → ℝ) (hM : ∀ i j, ‖∫ ω, e i ω * conj (e j ω) ∂P‖ ≤ M i j)
    (R : ℝ) (hR : ∀ i, ∑ j, M i j ≤ R) (hR' : ∀ j, ∑ i, M i j ≤ R) (c : ι → ℂ) :
    ∫ ω, ‖∑ i, c i * e i ω‖ ^ 2 ∂P ≤ R * ∑ i, ‖c i‖ ^ 2 := by
  have hf : BM (fun ω => ∑ i, c i * e i ω) := BM.sum _ fun i _ => (BM.const _).mul (he i)
  have h1 : ((∫ ω, ‖∑ i, c i * e i ω‖ ^ 2 ∂P : ℝ) : ℂ) = ∑ i, ∑ j, c i * conj (c j) * ∫ ω, e i ω * conj (e j ω) ∂P := by
    rw [← integral_complex_ofReal]
    have h2 : ∀ ω, ((‖∑ i, c i * e i ω‖ ^ 2 : ℝ) : ℂ) = ∑ i, ∑ j, c i * conj (c j) * (e i ω * conj (e j ω)) := by
      intro ω
      rw [← Complex.normSq_eq_norm_sq, ← Complex.mul_conj, map_sum, Finset.sum_mul_sum]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [map_mul]; ring
    simp only [h2]
    have hb : ∀ i j, BM (fun ω => c i * conj (c j) * (e i ω * conj (e j ω))) := fun i j =>
      (BM.const _).mul ((he i).mul (he j).conj)
    rw [integral_finsetSum _ fun i _ => (BM.sum _ fun j _ => hb i j).integrable]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [integral_finsetSum _ fun j _ => (hb i j).integrable]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [integral_const_mul]
  have h0 : 0 ≤ ∫ ω, ‖∑ i, c i * e i ω‖ ^ 2 ∂P := integral_nonneg fun _ => sq_nonneg _
  have h3 : ∫ ω, ‖∑ i, c i * e i ω‖ ^ 2 ∂P = ‖((∫ ω, ‖∑ i, c i * e i ω‖ ^ 2 ∂P : ℝ) : ℂ)‖ := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg h0]
  rw [h3, h1]
  calc ‖∑ i, ∑ j, c i * conj (c j) * ∫ ω, e i ω * conj (e j ω) ∂P‖
      ≤ ∑ i, ∑ j, ‖c i‖ * ‖c j‖ * M i j := by
        refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => ?_))
        rw [norm_mul, norm_mul, RCLike.norm_conj]
        exact mul_le_mul_of_nonneg_left (hM i j) (by positivity)
    _ ≤ ∑ i, ∑ j, (‖c i‖ ^ 2 / 2 * M i j + ‖c j‖ ^ 2 / 2 * M i j) := by
        refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
        have hm : 0 ≤ M i j := (norm_nonneg _).trans (hM i j)
        nlinarith [mul_nonneg (sq_nonneg (‖c i‖ - ‖c j‖)) hm]
    _ = ∑ i, ‖c i‖ ^ 2 / 2 * ∑ j, M i j + ∑ j, ‖c j‖ ^ 2 / 2 * ∑ i, M i j := by
        simp only [Finset.sum_add_distrib, Finset.mul_sum]
        congr 1
        exact Finset.sum_comm
    _ ≤ ∑ i, ‖c i‖ ^ 2 / 2 * R + ∑ j, ‖c j‖ ^ 2 / 2 * R := by
        gcongr with i _ j _
        · exact hR i
        · exact hR' j
    _ = R * ∑ i, ‖c i‖ ^ 2 := by
        rw [← Finset.sum_add_distrib, Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by ring

end schur

section moments
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma second_moment (c : Site L → ℂ) :
    ∫ p, ‖∑ y, c y * nn y p‖ ^ 2 ∂joint L β H ≤ ∑ y, ‖c y‖ ^ 2 := by
  have := schur (P := joint L β H) (fun y => nn y) bm_nn (fun y z => if y = z then 1 else 0)
    (fun y z => by rw [ex_nn_conj]; by_cases h : y = z <;> simp [h]) 1 (fun y => by simp) (fun y => by simp) c
  rwa [one_mul] at this

lemma fourth_moment (c : Site L → Site L → ℂ) :
    ∫ p, ‖∑ y, ∑ z, c y z * (nn y p * nn z p)‖ ^ 2 ∂joint L β H ≤ 2 * ∑ y, ∑ z, ‖c y z‖ ^ 2 := by
  have := schur (P := joint L β H) (ι := Site L × Site L) (fun i p => nn i.1 p * nn i.2 p)
    (fun i => (bm_nn i.1).mul (bm_nn i.2))
    (fun i j => (if i = j then 1 else 0) + (if i = j.swap then 1 else 0))
    (fun i j => by
      by_cases h1 : i = j
      · subst h1
        have : ‖∫ p, (nn i.1 p * nn i.2 p) * conj (nn i.1 p * nn i.2 p) ∂joint L β H‖ ≤ 1 := by
          refine (norm_integral_le_integral_norm _).trans ?_
          simp [norm_nn]
        refine this.trans ?_
        simp only [if_true]
        split_ifs <;> norm_num
      · by_cases h2 : i = j.swap
        · have : ‖∫ p, (nn i.1 p * nn i.2 p) * conj (nn j.1 p * nn j.2 p) ∂joint L β H‖ ≤ 1 := by
            refine (norm_integral_le_integral_norm _).trans ?_
            simp [norm_nn]
          refine this.trans ?_
          rw [if_neg h1, if_pos h2]; norm_num
        · rw [ex_nn4 i.1 i.2 j.1 j.2 (fun h => h1 (Prod.ext h.1 h.2)) (fun h => h2 (Prod.ext h.1 h.2))]
          simp [h1, h2])
    2 (fun i => by
      rw [Finset.sum_add_distrib]
      have : ∀ j : Site L × Site L, (i = j.swap) ↔ (i.swap = j) := fun j => by
        constructor
        · rintro rfl; simp
        · rintro rfl; simp
      simp only [this]
      simp; norm_num) (fun j => by
      rw [Finset.sum_add_distrib]
      simp; norm_num) (fun i => c i.1 i.2)
  simp only [Fintype.sum_prod_type] at this
  exact this

end moments

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false

namespace RFXYProof

section trial
variable {L : ℕ} [NeZero L]

/-- left end of an interval of length `ε` inside `(0, 2π]` close to `t` modulo `2π` -/
noncomputable def lft (ε t : ℝ) : ℝ := max 0 (toIocMod Real.two_pi_pos 0 t - ε)

lemma lft_nonneg (ε t : ℝ) : 0 ≤ lft ε t := le_max_left _ _

lemma lft_le {ε : ℝ} (h0 : 0 < ε) (h1 : ε ≤ 1) (t : ℝ) : lft ε t + ε ≤ 2 * Real.pi := by
  have h := (toIocMod_mem_Ioc Real.two_pi_pos 0 t).2
  unfold lft
  rcases le_total 0 (toIocMod Real.two_pi_pos 0 t - ε) with h2 | h2
  · rw [max_eq_right h2]; linarith
  · rw [max_eq_left h2]; linarith [Real.pi_gt_three]

lemma lft_close {ε : ℝ} (h0 : 0 < ε) (t θ : ℝ) (hθ : θ ∈ Set.Ioc (lft ε t) (lft ε t + ε)) :
    |θ - toIocMod Real.two_pi_pos 0 t| ≤ ε := by
  have h := (toIocMod_mem_Ioc Real.two_pi_pos 0 t).1
  obtain ⟨a, b⟩ := hθ
  unfold lft at a b
  rcases le_total 0 (toIocMod Real.two_pi_pos 0 t - ε) with h2 | h2
  · rw [max_eq_right h2] at a b; rw [abs_le]; constructor <;> linarith
  · rw [max_eq_left h2] at a b; rw [abs_le]; constructor <;> linarith

lemma cos_toIoc (t s : ℝ) : Real.cos (toIocMod Real.two_pi_pos 0 t - toIocMod Real.two_pi_pos 0 s) = Real.cos (t - s) := by
  have h1 := toIocMod_add_toIocDiv_zsmul Real.two_pi_pos 0 t
  have h2 := toIocMod_add_toIocDiv_zsmul Real.two_pi_pos 0 s
  set a := toIocMod Real.two_pi_pos 0 t
  set b := toIocMod Real.two_pi_pos 0 s
  rw [← h1, ← h2]
  have : a + toIocDiv Real.two_pi_pos 0 t • (2 * Real.pi) - (b + toIocDiv Real.two_pi_pos 0 s • (2 * Real.pi)) =
      (a - b) + (toIocDiv Real.two_pi_pos 0 t - toIocDiv Real.two_pi_pos 0 s : ℤ) * (2 * Real.pi) := by
    simp only [zsmul_eq_mul]; push_cast; ring
  rw [this, Real.cos_add_int_mul_two_pi]

lemma cos_toIoc' (φ s : ℝ) : Real.cos (φ - toIocMod Real.two_pi_pos 0 s) = Real.cos (φ - s) := by
  have h2 := toIocMod_add_toIocDiv_zsmul Real.two_pi_pos 0 s
  set b := toIocMod Real.two_pi_pos 0 s
  rw [← h2]
  have : φ - (b + toIocDiv Real.two_pi_pos 0 s • (2 * Real.pi)) = (φ - b) + (-toIocDiv Real.two_pi_pos 0 s : ℤ) * (2 * Real.pi) := by
    simp only [zsmul_eq_mul]; push_cast; ring
  rw [this, Real.cos_add_int_mul_two_pi]

lemma energy_near {H ε : ℝ} (hH : 0 ≤ H) (h0 : 0 < ε) (φ t θ : Angles L)
    (hθ : ∀ x, θ x ∈ Set.Ioc (lft ε (t x)) (lft ε (t x) + ε)) :
    energy H φ θ ≤ energy H φ t + vol L * ((6 + H) * ε) := by
  have hc := fun x => lft_close h0 (t x) (θ x) (hθ x)
  unfold energy
  have h1 : ∑ x : Site L, ∑ i, Real.cos (t x - t (x + unit i)) - vol L * (6 * ε) ≤ ∑ x : Site L, ∑ i, Real.cos (θ x - θ (x + unit i)) := by
    have h : ∀ x : Site L, ∑ i, Real.cos (t x - t (x + unit i)) - 6 * ε ≤ ∑ i, Real.cos (θ x - θ (x + unit i)) := by
      intro x
      have h2 : ∀ i : Fin 3, Real.cos (t x - t (x + unit i)) - 2 * ε ≤ Real.cos (θ x - θ (x + unit i)) := by
        intro i
        rw [← cos_toIoc]
        set a := toIocMod Real.two_pi_pos 0 (t x) with ha
        set b := toIocMod Real.two_pi_pos 0 (t (x + unit i)) with hb
        have h3 := cos_lip (a - b) ((a - θ x) - (b - θ (x + unit i)))
        have h4 : |(a - θ x) - (b - θ (x + unit i))| ≤ 2 * ε := by
          refine (abs_sub _ _).trans ?_
          have e1 := hc x
          have e2 := hc (x + unit i)
          rw [abs_sub_comm] at e1 e2
          linarith
        have h5 : a - b - ((a - θ x) - (b - θ (x + unit i))) = θ x - θ (x + unit i) := by ring
        rw [h5] at h3
        linarith
      calc ∑ i, Real.cos (t x - t (x + unit i)) - 6 * ε = ∑ i : Fin 3, (Real.cos (t x - t (x + unit i)) - 2 * ε) := by
            rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num; ring
        _ ≤ _ := Finset.sum_le_sum fun i _ => h2 i
    calc _ = ∑ x : Site L, (∑ i, Real.cos (t x - t (x + unit i)) - 6 * ε) := by
          rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; rfl
      _ ≤ _ := Finset.sum_le_sum fun x _ => h x
  have h2 : ∑ x : Site L, Real.cos (φ x - t x) - vol L * ε ≤ ∑ x : Site L, Real.cos (φ x - θ x) := by
    calc _ = ∑ x : Site L, (Real.cos (φ x - t x) - ε) := by
          rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]; rfl
      _ ≤ _ := by
          refine Finset.sum_le_sum fun x _ => ?_
          rw [← cos_toIoc']
          have h3 := cos_lip (φ x - toIocMod Real.two_pi_pos 0 (t x)) (θ x - toIocMod Real.two_pi_pos 0 (t x))
          have h5 : φ x - toIocMod Real.two_pi_pos 0 (t x) - (θ x - toIocMod Real.two_pi_pos 0 (t x)) = φ x - θ x := by ring
          rw [h5] at h3
          linarith [hc x]
  have h3 := mul_le_mul_of_nonneg_left h2 hH
  have h4 : H * (∑ x : Site L, Real.cos (φ x - t x) - vol L * ε) = H * ∑ x : Site L, Real.cos (φ x - t x) - H * (vol L * ε) := by ring
  rw [h4] at h3
  have h5 : vol L * ((6 + H) * ε) = vol L * (6 * ε) + H * (vol L * ε) := by ring
  rw [h5]
  linarith

lemma angle_Ioc' {ε a : ℝ} (h0 : 0 < ε) (ha : 0 ≤ a) (h1 : a + ε ≤ 2 * Real.pi) :
    (angleMeasure (Set.Ioc a (a + ε))).toReal = ε / (2 * Real.pi) := by
  unfold angleMeasure
  have hs : Set.Ioc (a:ℝ) (a + ε) ∩ Set.Ioc 0 (2 * Real.pi) = Set.Ioc a (a + ε) := by
    apply Set.inter_eq_left.2
    exact Set.Ioc_subset_Ioc ha h1
  rw [Measure.smul_apply, Measure.restrict_apply measurableSet_Ioc, hs, Real.volume_Ioc, add_sub_cancel_left, smul_eq_mul,
    ENNReal.toReal_mul, ENNReal.toReal_inv, ENNReal.toReal_ofReal (by positivity), ENNReal.toReal_ofReal h0.le]
  field_simp

/-- Lower bound for the free energy by an arbitrary trial configuration. -/
lemma log_partition_ge' {β H ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) (φ t : Angles L) :
    -(vol L * Real.log (2 * Real.pi / ε)) - β * (energy H φ t + vol L * ((6 + H) * ε)) ≤ Real.log (partition β H φ) := by
  set A : Set (Angles L) := Set.pi Set.univ fun x => Set.Ioc (lft ε (t x)) (lft ε (t x) + ε) with hA
  set M := energy H φ t + vol L * ((6 + H) * ε) with hM
  have hAm : MeasurableSet A := MeasurableSet.univ_pi fun _ => measurableSet_Ioc
  have hAv : (uniformAngles L A).toReal = (ε / (2 * Real.pi)) ^ (Fintype.card (Site L)) := by
    unfold uniformAngles
    rw [hA, Measure.pi_pi, ENNReal.toReal_prod]
    simp only [angle_Ioc' h0 (lft_nonneg _ _) (lft_le h0 h1 _), Finset.prod_const, Finset.card_univ]
  have hge : (ε / (2 * Real.pi)) ^ (Fintype.card (Site L)) * Real.exp (-β * M) ≤ partition β H φ := by
    rw [← hAv]
    unfold partition
    have i2 := integrable_weight β H φ
    calc (uniformAngles L A).toReal * Real.exp (-β * M)
        = ∫ _θ in A, Real.exp (-β * M) ∂uniformAngles L := by
          rw [setIntegral_const, smul_eq_mul]; rfl
      _ ≤ ∫ θ in A, Real.exp (-β * energy H φ θ) ∂uniformAngles L := by
          refine setIntegral_mono_on (integrableOn_const (measure_ne_top _ _)) i2.integrableOn hAm fun θ hθ => ?_
          apply Real.exp_le_exp.2
          have := energy_near hH h0 φ t θ (fun x => hθ x (Set.mem_univ x))
          nlinarith
      _ ≤ _ := setIntegral_le_integral i2 (Filter.Eventually.of_forall fun θ => (Real.exp_pos _).le)
  have hq : 0 < ε / (2 * Real.pi) := by positivity
  have h2 := Real.log_le_log (by positivity) hge
  rw [Real.log_mul (by positivity) (Real.exp_pos _).ne', Real.log_exp, Real.log_pow] at h2
  have h3 : Real.log (ε / (2 * Real.pi)) = -Real.log (2 * Real.pi / ε) := by
    rw [← Real.log_inv, inv_div]
  rw [h3] at h2
  unfold vol
  linarith

lemma trialE_measurable {u : Angles L → ℝ} (hu : Measurable u) :
    Measurable fun (φ : Angles L) (x : Site L) => u (shiftE x φ) :=
  measurable_pi_iff.2 fun x => hu.comp (shiftE x).measurable

/-- mean energy of a covariant trial field -/
lemma trial_energy (H : ℝ) {u : Angles L → ℝ} (hu : Measurable u) :
    ∫ φ, energy H φ (fun x => u (shiftE x φ)) ∂uniformAngles L =
      -(vol L * ∑ i : Fin 3, ∫ φ, Real.cos (u φ - u (shiftE (unit i) φ)) ∂uniformAngles L) -
        H * (vol L * ∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L) := by
  have hu1 : ∀ x y : Site L, Integrable (fun φ : Angles L => Real.cos (u (shiftE x φ) - u (shiftE y φ))) (uniformAngles L) := fun x y =>
    integrable_of_bdd (Real.measurable_cos.comp ((hu.comp (shiftE x).measurable).sub (hu.comp (shiftE y).measurable))) (C := 1)
      fun φ => Real.abs_cos_le_one _
  have hu2 : ∀ x : Site L, Integrable (fun φ : Angles L => Real.cos (φ x - u (shiftE x φ))) (uniformAngles L) := fun x =>
    integrable_of_bdd (Real.measurable_cos.comp ((measurable_pi_apply x).sub (hu.comp (shiftE x).measurable))) (C := 1)
      fun φ => Real.abs_cos_le_one _
  unfold energy
  have hs1 : Integrable (fun φ : Angles L => ∑ x : Site L, ∑ i, Real.cos (u (shiftE x φ) - u (shiftE (x + unit i) φ))) (uniformAngles L) :=
    integrable_finsetSum _ fun x _ => integrable_finsetSum _ fun i _ => hu1 _ _
  have hs1' : Integrable (fun φ : Angles L => -∑ x : Site L, ∑ i, Real.cos (u (shiftE x φ) - u (shiftE (x + unit i) φ))) (uniformAngles L) := hs1.neg
  have hs2 : Integrable (fun φ : Angles L => H * ∑ x : Site L, Real.cos (φ x - u (shiftE x φ))) (uniformAngles L) :=
    (integrable_finsetSum _ fun x _ => hu2 _).const_mul H
  rw [integral_sub hs1' hs2, integral_neg, integral_const_mul,
    integral_finsetSum _ fun x _ => integrable_finsetSum _ fun i _ => hu1 _ _, integral_finsetSum _ fun x _ => hu2 _]
  have h1 : ∀ x : Site L, ∫ φ, ∑ i, Real.cos (u (shiftE x φ) - u (shiftE (x + unit i) φ)) ∂uniformAngles L =
      ∑ i : Fin 3, ∫ φ, Real.cos (u φ - u (shiftE (unit i) φ)) ∂uniformAngles L := by
    intro x
    rw [integral_finsetSum _ fun i _ => hu1 _ _]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← integral_shift x fun φ : Angles L => Real.cos (u φ - u (shiftE (unit i) φ))]
    have : ∀ φ : Angles L, shiftE (x + unit i) φ = shiftE (unit i) (shiftE x φ) := by
      intro φ; funext y; simp only [shiftE_apply]; congr 1; abel
    simp only [this]
  have h2 : ∀ x : Site L, ∫ φ, Real.cos (φ x - u (shiftE x φ)) ∂uniformAngles L = ∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L := by
    intro x
    rw [← integral_shift x fun φ : Angles L => Real.cos (φ 0 - u φ)]
    simp only [shiftE_apply, zero_add]
  simp only [h1, h2, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rfl

lemma gibbs_energy_le {β H ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) (φ t : Angles L) :
    gibbs β H φ (fun θ => energy H φ θ) ≤ energy H φ t + vol L * ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) := by
  have a1 := (log_partition_ge' hβ hH h0 h1 φ t).trans (log_partition_le β H φ)
  have a2 : gibbs β H φ (fun θ => -β * energy H φ θ) = -β * gibbs β H φ (fun θ => energy H φ θ) := by
    unfold gibbs
    simp only [mul_assoc, integral_const_mul, mul_div_assoc]
  rw [a2] at a1
  have a4 : gibbs β H φ (fun θ => energy H φ θ) ≤
      (β * (energy H φ t + vol L * ((6 + H) * ε)) + vol L * Real.log (2 * Real.pi / ε)) / β := by
    rw [le_div_iff₀ hβ]; linarith
  refine a4.trans (le_of_eq ?_)
  field_simp
  ring

end trial

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false

namespace RFXYProof

section trial2
variable {L : ℕ} [NeZero L]

lemma gibbs_energy_integrable (β H : ℝ) :
    Integrable (fun φ : Angles L => gibbs β H φ (fun θ => energy H φ θ)) (uniformAngles L) := by
  have hgm : Measurable fun φ : Angles L => gibbs β H φ (fun θ => energy H φ θ) := by
    unfold gibbs
    refine Measurable.div ?_ (measurable_partition β H)
    exact ((((continuous_energy (L := L) H).mul (continuous_weight β H)).stronglyMeasurable).integral_prod_right' (ν := uniformAngles L)).measurable
  exact integrable_of_bdd hgm (C := eBound L H) fun φ => abs_gibbs_le β H φ (continuous_energy_right H φ).measurable (abs_energy_le H φ)

/-- the covariant trial configuration -/
noncomputable def tr' (u : Angles L → ℝ) (φ : Angles L) : Angles L := fun x => u (shiftE x φ)

lemma measurable_tr' {u : Angles L → ℝ} (hu : Measurable u) : Measurable (tr' u) := trialE_measurable hu

lemma measurable_energy_comp (H : ℝ) {t : Angles L → Angles L} (ht : Measurable t) :
    Measurable fun φ : Angles L => energy H φ (t φ) := by
  have ht' : ∀ x, Measurable fun φ : Angles L => t φ x := fun x => (measurable_pi_apply x).comp ht
  unfold energy
  refine Measurable.sub (Measurable.neg ?_) (Measurable.const_mul ?_ _)
  · exact Finset.measurable_sum _ fun x _ => Finset.measurable_sum _ fun i _ => Real.measurable_cos.comp ((ht' _).sub (ht' _))
  · exact Finset.measurable_sum _ fun x _ => Real.measurable_cos.comp ((measurable_pi_apply x).sub (ht' _))

lemma trialE_integrable (H : ℝ) {u : Angles L → ℝ} (hu : Measurable u) :
    Integrable (fun φ : Angles L => energy H φ (tr' u φ)) (uniformAngles L) :=
  integrable_of_bdd (measurable_energy_comp H (measurable_tr' hu)) (C := eBound L H) fun φ => abs_energy_le H φ (tr' u φ)

lemma joint_energy_le {β H ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) {u : Angles L → ℝ} (hu : Measurable u) :
    ∫ p, energy H p.1 p.2 ∂joint L β H ≤ ∫ φ, energy H φ (tr' u φ) ∂uniformAngles L +
      vol L * ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) := by
  have hmeas : Measurable fun p : Angles L × Angles L => energy H p.1 p.2 := (continuous_energy H).measurable
  have hj := integral_joint β H (F := fun p => energy H p.1 p.2) hmeas (C := eBound L H) (fun p => abs_energy_le H p.1 p.2)
  rw [hj]
  have gibbs_energy_le' := fun φ : Angles L => gibbs_energy_le hβ hH h0 h1 φ (tr' u φ)
  generalize ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) = R at *
  have hpt : ∀ φ : Angles L, gibbs β H φ (fun θ => energy H φ θ) ≤ energy H φ (tr' u φ) + vol L * R := by
    intro φ
    exact gibbs_energy_le' φ
  have hei := trialE_integrable H hu
  have h3 : ∫ φ, (energy H φ (tr' u φ) + vol L * R) ∂uniformAngles L =
      ∫ φ, energy H φ (tr' u φ) ∂uniformAngles L + vol L * R := by
    rw [integral_add hei (integrable_const _)]; simp
  rw [← h3]
  exact integral_mono (gibbs_energy_integrable β H) (hei.add (integrable_const _)) hpt

/-- Variational inequality with a covariant trial field `t φ x = u (shift x φ)`. -/
lemma variational {β H ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) {u : Angles L → ℝ} (hu : Measurable u) :
    ∑ i : Fin 3, (1 - cc L β H (unit i)) - H * (∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H) ≤
      ∑ i : Fin 3, ∫ φ, (1 - Real.cos (u φ - u (shiftE (unit i) φ))) ∂uniformAngles L -
        H * ∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L + ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) := by
  have hm := joint_energy_le (L := L) hβ hH h0 h1 hu
  have hte : ∫ φ, energy H φ (tr' u φ) ∂uniformAngles L =
      -(vol L * ∑ i : Fin 3, ∫ φ, Real.cos (u φ - u (shiftE (unit i) φ)) ∂uniformAngles L) -
        H * (vol L * ∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L) := trial_energy H hu
  rw [integral_energy, hte] at hm
  have hv := vol_pos (L := L)
  have hsub : ∀ i : Fin 3, ∫ φ, (1 - Real.cos (u φ - u (shiftE (unit i) φ))) ∂uniformAngles L =
      1 - ∫ φ, Real.cos (u φ - u (shiftE (unit i) φ)) ∂uniformAngles L := by
    intro i
    have hint : Integrable (fun φ : Angles L => Real.cos (u φ - u (shiftE (unit i) φ))) (uniformAngles L) :=
      integrable_of_bdd (Real.measurable_cos.comp (hu.sub (hu.comp (shiftE (unit i)).measurable))) (C := 1)
        fun φ => Real.abs_cos_le_one _
    rw [integral_sub (integrable_const _) hint]
    simp
  simp only [hsub, Finset.sum_sub_distrib]
  generalize (∑ i, cc L β H (unit i)) = S at *
  generalize (∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H) = m at *
  generalize (∑ i : Fin 3, ∫ φ, Real.cos (u φ - u (shiftE (unit i) φ)) ∂uniformAngles L) = S' at *
  generalize (∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L) = m' at *
  generalize ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) = R at *
  have h5 : vol L * (-S - H * m) ≤ vol L * (-S' - H * m' + R) := by linarith
  have h6 := le_of_mul_le_mul_left h5 hv
  linarith

end trial2

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false

namespace RFXYProof

lemma angle_sin3 : ∫ t, Real.sin t ^ 3 ∂angleMeasure = 0 := by
  rw [integral_angle]
  have h := integral_sin_pow_odd_mul_cos_pow (a := 0) (b := 2 * Real.pi) 1 0
  rw [Real.cos_two_pi, Real.cos_zero, intervalIntegral.integral_same] at h
  have h2 : ∫ t in (0:ℝ)..(2 * Real.pi), Real.sin t ^ 3 = 0 := by
    rw [← h]; congr 1; funext t; ring
  rw [h2, mul_zero]

lemma angle_sin : ∫ t, Real.sin t ∂angleMeasure = 0 := trig_sin.mean
lemma angle_cos : ∫ t, Real.cos t ∂angleMeasure = 0 := trig_cos.mean

lemma angle_cos_sin2 : ∫ t, Real.cos t * (Real.sin t * Real.sin t) ∂angleMeasure = 0 := by
  rw [integral_angle]
  have h : ∫ t in (0:ℝ)..(2 * Real.pi), Real.cos t * (Real.sin t * Real.sin t) = 0 := by
    have h := integral_sin_pow_mul_cos_pow_odd (a := 0) (b := 2 * Real.pi) 2 0
    rw [Real.sin_two_pi, Real.sin_zero, intervalIntegral.integral_same] at h
    rw [← h]
    congr 1; funext t; ring
  rw [h, mul_zero]

lemma angle_sin2 : ∫ t, Real.sin t * Real.sin t ∂angleMeasure = 1 / 2 := by
  rw [integral_angle]
  have h : ∫ t in (0:ℝ)..(2 * Real.pi), Real.sin t * Real.sin t = Real.pi := by
    have h := integral_sin_sq (a := 0) (b := 2 * Real.pi)
    rw [Real.sin_two_pi, Real.sin_zero, Real.cos_zero, Real.cos_two_pi] at h
    have h2 : ∫ t in (0:ℝ)..(2 * Real.pi), Real.sin t * Real.sin t = ∫ t in (0:ℝ)..(2 * Real.pi), Real.sin t ^ 2 := by
      congr 1; funext t; ring
    rw [h2, h]; ring
  rw [h]; field_simp

section prodint
variable {L : ℕ} [NeZero L]

/-- integral of a product of one-site functions -/
lemma integral_prod_sites (h : Site L → ℝ → ℝ) :
    ∫ φ : Angles L, ∏ x, h x (φ x) ∂uniformAngles L = ∏ x, ∫ t, h x t ∂angleMeasure := by
  unfold uniformAngles
  exact integral_fintype_prod_eq_prod (𝕜 := ℝ) h

lemma integral_prod_sites_zero (h : Site L → ℝ → ℝ) (v : Site L) (hv : ∫ t, h v t ∂angleMeasure = 0) :
    ∫ φ : Angles L, ∏ x, h x (φ x) ∂uniformAngles L = 0 := by
  rw [integral_prod_sites]
  exact Finset.prod_eq_zero (Finset.mem_univ v) hv

lemma prod_ite_site (g : ℝ → ℝ) (y : Site L) (φ : Angles L) :
    ∏ x, (if x = y then g (φ x) else 1) = g (φ y) := by
  rw [Finset.prod_eq_single y]
  · simp
  · intro b _ hb; simp [hb]
  · intro h; exact absurd (Finset.mem_univ y) h

lemma ex_c_s_s (a y z : Site L) : ∫ φ : Angles L, Real.cos (φ a) * (Real.sin (φ y) * Real.sin (φ z)) ∂uniformAngles L = 0 := by
  have h1 : ∀ φ : Angles L, Real.cos (φ a) * (Real.sin (φ y) * Real.sin (φ z)) =
      ∏ x, ((if x = a then Real.cos (φ x) else 1) * ((if x = y then Real.sin (φ x) else 1) * (if x = z then Real.sin (φ x) else 1))) := by
    intro φ
    rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, prod_ite_site, prod_ite_site, prod_ite_site]
  simp only [h1]
  by_cases hyz : y = z
  · subst hyz
    refine integral_prod_sites_zero (fun x t => (if x = a then Real.cos t else 1) * ((if x = y then Real.sin t else 1) * (if x = y then Real.sin t else 1))) a ?_
    by_cases h : a = y
    · simp only [h, if_true]; exact angle_cos_sin2
    · simp only [if_neg h, if_true, mul_one]; exact angle_cos
  · by_cases hya : y = a
    · have hz : z ≠ a := fun h => hyz (hya.trans h.symm)
      refine integral_prod_sites_zero (fun x t => (if x = a then Real.cos t else 1) * ((if x = y then Real.sin t else 1) * (if x = z then Real.sin t else 1))) z ?_
      simp only [if_neg hz, if_neg (Ne.symm hyz), if_true, one_mul]; exact angle_sin
    · refine integral_prod_sites_zero (fun x t => (if x = a then Real.cos t else 1) * ((if x = y then Real.sin t else 1) * (if x = z then Real.sin t else 1))) y ?_
      simp only [if_neg hya, if_neg hyz, if_true, one_mul, mul_one]; exact angle_sin

lemma ex_s_s_ne {y z : Site L} (hyz : y ≠ z) : ∫ φ : Angles L, Real.sin (φ y) * Real.sin (φ z) ∂uniformAngles L = 0 := by
  have h1 : ∀ φ : Angles L, Real.sin (φ y) * Real.sin (φ z) =
      ∏ x, ((if x = y then Real.sin (φ x) else 1) * (if x = z then Real.sin (φ x) else 1)) := by
    intro φ
    rw [Finset.prod_mul_distrib, prod_ite_site, prod_ite_site]
  simp only [h1]
  refine integral_prod_sites_zero (fun x t => (if x = y then Real.sin t else 1) * (if x = z then Real.sin t else 1)) y ?_
  simp only [if_neg hyz, if_true, mul_one]; exact angle_sin

lemma ex_s_s_eq (y : Site L) : ∫ φ : Angles L, Real.sin (φ y) * Real.sin (φ y) ∂uniformAngles L = 1 / 2 := by
  unfold uniformAngles
  rw [integral_comp_eval (μ := fun _ : Site L => angleMeasure) (i := y) (f := fun t => Real.sin t * Real.sin t)
    (Real.continuous_sin.mul Real.continuous_sin).aestronglyMeasurable]
  exact angle_sin2

lemma ex_s4 (a b c d : Site L) (h1 : ¬(a = b ∧ c = d)) (h2 : ¬(a = c ∧ b = d)) (h3 : ¬(a = d ∧ b = c)) :
    ∫ φ : Angles L, Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d))) ∂uniformAngles L = 0 := by
  have e1 : ∀ φ : Angles L, Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d))) =
      ∏ x, ((if x = a then Real.sin (φ x) else 1) * ((if x = b then Real.sin (φ x) else 1) *
        ((if x = c then Real.sin (φ x) else 1) * (if x = d then Real.sin (φ x) else 1)))) := by
    intro φ
    rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, Finset.prod_mul_distrib, prod_ite_site, prod_ite_site, prod_ite_site, prod_ite_site]
  simp only [e1]
  have key := integral_prod_sites_zero (fun x t => ((if x = a then Real.sin t else 1) * ((if x = b then Real.sin t else 1) *
        ((if x = c then Real.sin t else 1) * (if x = d then Real.sin t else 1)))))
  by_cases hab : a = b
  · have hcd : c ≠ d := fun h => h1 ⟨hab, h⟩
    refine key c ?_
    subst hab
    by_cases hca : c = a
    · simp only [if_pos hca, if_neg hcd, if_true, mul_one]
      calc _ = ∫ t, Real.sin t ^ 3 ∂angleMeasure := by congr 1; funext t; ring
        _ = 0 := angle_sin3
    · simp only [if_neg hca, if_neg hcd, if_true, mul_one, one_mul]; exact angle_sin
  · by_cases hac : a = c
    · have hbd : b ≠ d := fun h => h2 ⟨hac, h⟩
      refine key b ?_
      have hbc : b ≠ c := fun h => hab (hac.trans h.symm)
      simp only [if_neg (Ne.symm hab), if_neg hbd, if_neg hbc, if_true, mul_one, one_mul]; exact angle_sin
    · by_cases had : a = d
      · have hbc : b ≠ c := fun h => h3 ⟨had, h⟩
        refine key b ?_
        have hbd : b ≠ d := fun h => hab (had.trans h.symm)
        simp only [if_neg (Ne.symm hab), if_neg hbd, if_neg hbc, if_true, mul_one, one_mul]; exact angle_sin
      · refine key a ?_
        simp only [if_neg hab, if_neg hac, if_neg had, if_true, mul_one]; exact angle_sin

end prodint

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

lemma sin_taylor (u : ℝ) : |Real.sin u - (u - u ^ 3 / 6)| ≤ 3 * u ^ 4 := by
  rcases le_total |u| 1 with h | h
  · have := Real.sin_bound h
    refine this.trans ?_
    have h4 : |u| ^ 4 = u ^ 4 := by rw [show (4:ℕ) = 2 * 2 from rfl, pow_mul, sq_abs, ← pow_mul]
    have h5 : |u| ^ 5 ≤ u ^ 4 := by rw [← h4]; exact pow_le_pow_of_le_one (abs_nonneg _) h (by norm_num)
    have h6 : 0 ≤ u ^ 4 := by rw [← h4]; positivity
    linarith
  · have h4 : u ^ 4 = |u| ^ 4 := by rw [show (4:ℕ) = 2 * 2 from rfl, pow_mul, pow_mul, sq_abs]
    rw [h4]
    have h1 : |Real.sin u - (u - u ^ 3 / 6)| ≤ 1 + |u| + |u| ^ 3 / 6 := by
      have e1 := Real.abs_sin_le_one u
      have e2 : |u ^ 3 / 6| = |u| ^ 3 / 6 := by rw [abs_div, abs_pow]; norm_num
      calc |Real.sin u - (u - u ^ 3 / 6)| ≤ |Real.sin u| + |u - u ^ 3 / 6| := abs_sub _ _
        _ ≤ 1 + (|u| + |u ^ 3 / 6|) := add_le_add e1 (abs_sub _ _)
        _ = _ := by rw [e2]; ring
    set v := |u|
    have a1 : v ≤ v ^ 4 := by nlinarith [sq_nonneg (v - 1), sq_nonneg (v^2 - 1), pow_nonneg (abs_nonneg u) 2, pow_nonneg (abs_nonneg u) 3, mul_nonneg (abs_nonneg u) (sub_nonneg.2 h)]
    have a2 : v ^ 3 ≤ v ^ 4 := by nlinarith [pow_nonneg (abs_nonneg u) 3]
    have a3 : 1 ≤ v ^ 4 := one_le_pow₀ h
    nlinarith

lemma cos_taylor (u : ℝ) : |Real.cos u - (1 - u ^ 2 / 2)| ≤ 3 * u ^ 4 := by
  rcases le_total |u| 1 with h | h
  · have := Real.cos_bound h
    refine this.trans ?_
    rw [show |u| ^ 4 = u ^ 4 from by rw [show (4:ℕ) = 2 * 2 from rfl, pow_mul, sq_abs, ← pow_mul]]
    nlinarith [sq_nonneg (u ^ 2)]
  · have h1 : |Real.cos u - (1 - u ^ 2 / 2)| ≤ 2 + u ^ 2 / 2 := by
      have e1 := abs_le.1 (Real.abs_cos_le_one u)
      rw [abs_le]
      constructor <;> nlinarith [sq_nonneg u, e1.1, e1.2]
    have h2 : 1 ≤ u ^ 2 := by rw [← sq_abs]; exact one_le_pow₀ h
    nlinarith

section W
variable {L : ℕ} [NeZero L]

/-- Imaginary part of the linear response field at the origin. -/
noncomputable def Wf (g : Site L → ℝ) (φ : Angles L) : ℝ := ∑ y, g y * Real.sin (φ y)

lemma measurable_Wf (g : Site L → ℝ) : Measurable (Wf g) := by
  unfold Wf
  exact Finset.measurable_sum _ fun y _ => (Real.measurable_sin.comp (measurable_pi_apply y)).const_mul _

lemma abs_Wf_le (g : Site L → ℝ) (φ : Angles L) : |Wf g φ| ≤ ∑ y, |g y| := by
  unfold Wf
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun y _ => ?_)
  rw [abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_sin_le_one _)

lemma Wf_shift (g : Site L → ℝ) (e : Site L) (φ : Angles L) : Wf g (shiftE e φ) = Wf (fun y => g (y - e)) φ := by
  unfold Wf
  simp only [shiftE_apply]
  exact Fintype.sum_equiv (Equiv.addRight e) _ _ (fun y => by simp)

lemma Wf_sub (g g' : Site L → ℝ) (φ : Angles L) : Wf g φ - Wf g' φ = Wf (fun y => g y - g' y) φ := by
  unfold Wf
  rw [← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun y _ => by ring

lemma int_sin_Wf (g : Site L → ℝ) (a : Site L) :
    ∫ φ, Real.sin (φ a) * Wf g φ ∂uniformAngles L = g a / 2 := by
  unfold Wf
  have h1 : ∀ φ : Angles L, Real.sin (φ a) * ∑ y, g y * Real.sin (φ y) = ∑ y, g y * (Real.sin (φ a) * Real.sin (φ y)) := by
    intro φ; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun y _ => by ring
  simp only [h1]
  have hi : ∀ y, Integrable (fun φ : Angles L => Real.sin (φ a) * Real.sin (φ y)) (uniformAngles L) := fun y =>
    integrable_of_bdd (by fun_prop) (C := 1) fun φ => by
      rw [abs_mul]; exact mul_le_one₀ (Real.abs_sin_le_one _) (abs_nonneg _) (Real.abs_sin_le_one _)
  rw [integral_finsetSum _ fun y _ => (hi y).const_mul _]
  simp only [integral_const_mul]
  rw [Finset.sum_eq_single a]
  · rw [ex_s_s_eq]; ring
  · intro y _ hy; rw [ex_s_s_ne (Ne.symm hy), mul_zero]
  · intro h; exact absurd (Finset.mem_univ a) h

lemma int_Wf_sq (g : Site L → ℝ) : ∫ φ, Wf g φ ^ 2 ∂uniformAngles L = (∑ y, g y ^ 2) / 2 := by
  have h1 : ∀ φ : Angles L, Wf g φ ^ 2 = ∑ y, g y * (Real.sin (φ y) * Wf g φ) := by
    intro φ
    rw [sq]
    conv_lhs => rw [show Wf g φ * Wf g φ = (∑ y, g y * Real.sin (φ y)) * Wf g φ from rfl]
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun y _ => by ring
  simp only [h1]
  have hi : ∀ y, Integrable (fun φ : Angles L => Real.sin (φ y) * Wf g φ) (uniformAngles L) := fun y =>
    integrable_of_bdd ((Real.measurable_sin.comp (measurable_pi_apply y)).mul (measurable_Wf g)) (C := 1 * ∑ y, |g y|) fun φ => by
      rw [abs_mul]; exact mul_le_mul (Real.abs_sin_le_one _) (abs_Wf_le g φ) (abs_nonneg _) zero_le_one
  rw [integral_finsetSum _ fun y _ => (hi y).const_mul _]
  simp only [integral_const_mul, int_sin_Wf]
  rw [Finset.sum_div]
  exact Finset.sum_congr rfl fun y _ => by ring

lemma int_cos_Wf_sq (g : Site L → ℝ) (a : Site L) : ∫ φ, Real.cos (φ a) * Wf g φ ^ 2 ∂uniformAngles L = 0 := by
  have h1 : ∀ φ : Angles L, Real.cos (φ a) * Wf g φ ^ 2 =
      ∑ y, ∑ z, g y * g z * (Real.cos (φ a) * (Real.sin (φ y) * Real.sin (φ z))) := by
    intro φ
    unfold Wf
    rw [sq, Finset.sum_mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun z _ => by ring
  simp only [h1]
  have hi : ∀ y z, Integrable (fun φ : Angles L => g y * g z * (Real.cos (φ a) * (Real.sin (φ y) * Real.sin (φ z)))) (uniformAngles L) := fun y z =>
    (integrable_of_bdd (by fun_prop) (C := 1) fun φ => by
      rw [abs_mul, abs_mul]
      exact mul_le_one₀ (Real.abs_cos_le_one _) (by positivity) (mul_le_one₀ (Real.abs_sin_le_one _) (abs_nonneg _) (Real.abs_sin_le_one _))).const_mul _
  rw [integral_finsetSum _ fun y _ => integrable_finsetSum _ fun z _ => hi y z]
  refine Finset.sum_eq_zero fun y _ => ?_
  rw [integral_finsetSum _ fun z _ => hi y z]
  refine Finset.sum_eq_zero fun z _ => ?_
  rw [integral_const_mul, ex_c_s_s, mul_zero]

lemma abs_ex_s4 (a b c d : Site L) :
    |∫ φ : Angles L, Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d))) ∂uniformAngles L| ≤
      (if a = b ∧ c = d then 1 else 0) + (if a = c ∧ b = d then 1 else 0) + (if a = d ∧ b = c then 1 else 0) := by
  by_cases h : (a = b ∧ c = d) ∨ (a = c ∧ b = d) ∨ (a = d ∧ b = c)
  · have h1 : |∫ φ : Angles L, Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d))) ∂uniformAngles L| ≤ 1 := by
      have := norm_integral_le_of_norm_le_const (μ := uniformAngles L) (C := 1)
        (f := fun φ : Angles L => Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d))))
        (Filter.Eventually.of_forall fun φ => by
          rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_mul]
          exact mul_le_one₀ (Real.abs_sin_le_one _) (by positivity) (mul_le_one₀ (Real.abs_sin_le_one _) (by positivity)
            (mul_le_one₀ (Real.abs_sin_le_one _) (by positivity) (Real.abs_sin_le_one _))))
      simpa using this
    refine h1.trans ?_
    have p1 : (0:ℝ) ≤ if a = b ∧ c = d then 1 else 0 := by split_ifs <;> norm_num
    have p2 : (0:ℝ) ≤ if a = c ∧ b = d then 1 else 0 := by split_ifs <;> norm_num
    have p3 : (0:ℝ) ≤ if a = d ∧ b = c then 1 else 0 := by split_ifs <;> norm_num
    rcases h with h | h | h
    · rw [if_pos h]; linarith
    · rw [if_pos h]; linarith
    · rw [if_pos h]; linarith
  · push Not at h
    rw [ex_s4 a b c d (fun k => h.1 k.1 k.2) (fun k => h.2.1 k.1 k.2) (fun k => h.2.2 k.1 k.2), abs_zero]
    positivity

lemma pair1 (h : Site L → ℝ) (a : Site L) :
    ∑ b, ∑ c, ∑ d, h b * h c * h d * (if a = b ∧ c = d then 1 else 0) = h a * ∑ y, h y ^ 2 := by
  have e : ∀ b c d, h b * h c * h d * (if a = b ∧ c = d then (1:ℝ) else 0) = (if a = b then h b else 0) * (if c = d then h c * h d else 0) := by
    intro b c d; by_cases h1 : a = b <;> by_cases h2 : c = d <;> simp [h1, h2] <;> ring
  simp only [e, ← Finset.mul_sum, ← Finset.sum_mul, Finset.sum_ite_eq, Finset.mem_univ, if_true, ← sq]

lemma pair2 (h : Site L → ℝ) (a : Site L) :
    ∑ b, ∑ c, ∑ d, h b * h c * h d * (if a = c ∧ b = d then 1 else 0) = h a * ∑ y, h y ^ 2 := by
  have e : ∀ b c d, h b * h c * h d * (if a = c ∧ b = d then (1:ℝ) else 0) = (if a = c then h c else 0) * (if b = d then h b * h d else 0) := by
    intro b c d; by_cases h1 : a = c <;> by_cases h2 : b = d <;> simp [h1, h2] <;> ring
  simp only [e, ← Finset.mul_sum, ← Finset.sum_mul, Finset.sum_ite_eq, Finset.mem_univ, if_true, ← sq]

lemma pair3 (h : Site L → ℝ) (a : Site L) :
    ∑ b, ∑ c, ∑ d, h b * h c * h d * (if a = d ∧ b = c then 1 else 0) = h a * ∑ y, h y ^ 2 := by
  have e : ∀ b c d, h b * h c * h d * (if a = d ∧ b = c then (1:ℝ) else 0) = (if a = d then h d else 0) * (if b = c then h b * h c else 0) := by
    intro b c d; by_cases h1 : a = d <;> by_cases h2 : b = c <;> simp [h1, h2] <;> ring
  simp only [e, ← Finset.mul_sum, ← Finset.sum_mul, Finset.sum_ite_eq, Finset.mem_univ, if_true, ← sq]

lemma int_sin_Wf_cube (g : Site L → ℝ) (a : Site L) :
    |∫ φ, Real.sin (φ a) * Wf g φ ^ 3 ∂uniformAngles L| ≤ 3 * |g a| * ∑ y, g y ^ 2 := by
  have h1 : ∀ φ : Angles L, Real.sin (φ a) * Wf g φ ^ 3 =
      ∑ b, ∑ c, ∑ d, g b * g c * g d * (Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d)))) := by
    intro φ
    unfold Wf
    rw [pow_three, Finset.sum_mul_sum, Finset.sum_mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum]
    exact Finset.sum_congr rfl fun d _ => by ring
  simp only [h1]
  have hi : ∀ b c d, Integrable (fun φ : Angles L => g b * g c * g d * (Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d))))) (uniformAngles L) := fun b c d =>
    (integrable_of_bdd (by fun_prop) (C := 1) fun φ => by
      rw [abs_mul, abs_mul, abs_mul]
      exact mul_le_one₀ (Real.abs_sin_le_one _) (by positivity) (mul_le_one₀ (Real.abs_sin_le_one _) (by positivity)
        (mul_le_one₀ (Real.abs_sin_le_one _) (by positivity) (Real.abs_sin_le_one _)))).const_mul _
  rw [integral_finsetSum _ fun b _ => integrable_finsetSum _ fun c _ => integrable_finsetSum _ fun d _ => hi b c d]
  have h2 : ∀ b, ∫ φ : Angles L, ∑ c, ∑ d, g b * g c * g d * (Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d)))) ∂uniformAngles L =
      ∑ c, ∑ d, g b * g c * g d * ∫ φ : Angles L, (Real.sin (φ a) * (Real.sin (φ b) * (Real.sin (φ c) * Real.sin (φ d)))) ∂uniformAngles L := by
    intro b
    rw [integral_finsetSum _ fun c _ => integrable_finsetSum _ fun d _ => hi b c d]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [integral_finsetSum _ fun d _ => hi b c d]
    exact Finset.sum_congr rfl fun d _ => integral_const_mul _ _
  simp only [h2]
  calc _ ≤ ∑ b, ∑ c, ∑ d, |g b| * |g c| * |g d| *
        ((if a = b ∧ c = d then 1 else 0) + (if a = c ∧ b = d then 1 else 0) + (if a = d ∧ b = c then 1 else 0)) := by
        refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun b _ => ?_)
        refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun c _ => ?_)
        refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun d _ => ?_)
        rw [abs_mul, abs_mul, abs_mul]
        exact mul_le_mul_of_nonneg_left (abs_ex_s4 a b c d) (by positivity)
    _ = 3 * |g a| * ∑ y, g y ^ 2 := by
        simp only [mul_add, Finset.sum_add_distrib]
        rw [pair1, pair2, pair3]
        simp only [sq_abs]
        ring

lemma int_Wf_four (g : Site L → ℝ) : ∫ φ, Wf g φ ^ 4 ∂uniformAngles L ≤ 3 * (∑ y, g y ^ 2) ^ 2 := by
  have h1 : ∀ φ : Angles L, Wf g φ ^ 4 = ∑ y, g y * (Real.sin (φ y) * Wf g φ ^ 3) := by
    intro φ
    rw [pow_succ']
    conv_lhs => rw [show Wf g φ * Wf g φ ^ 3 = (∑ y, g y * Real.sin (φ y)) * Wf g φ ^ 3 from rfl]
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun y _ => by ring
  simp only [h1]
  have hi : ∀ y, Integrable (fun φ : Angles L => Real.sin (φ y) * Wf g φ ^ 3) (uniformAngles L) := fun y =>
    integrable_of_bdd ((Real.measurable_sin.comp (measurable_pi_apply y)).mul ((measurable_Wf g).pow_const 3)) (C := 1 * (∑ y, |g y|) ^ 3) fun φ => by
      rw [abs_mul, abs_pow]
      exact mul_le_mul (Real.abs_sin_le_one _) (pow_le_pow_left₀ (abs_nonneg _) (abs_Wf_le g φ) 3) (by positivity) zero_le_one
  rw [integral_finsetSum _ fun y _ => (hi y).const_mul _]
  simp only [integral_const_mul]
  calc _ ≤ ∑ y, |g y| * (3 * |g y| * ∑ z, g z ^ 2) := by
        refine Finset.sum_le_sum fun y _ => (le_abs_self _).trans ?_
        rw [abs_mul]
        exact mul_le_mul_of_nonneg_left (int_sin_Wf_cube g y) (abs_nonneg _)
    _ = _ := by
        have e : ∀ y, |g y| * (3 * |g y| * ∑ z, g z ^ 2) = (3 * ∑ z, g z ^ 2) * g y ^ 2 := fun y => by
          rw [← sq_abs (g y)]; ring
        simp only [e, ← Finset.mul_sum]
        ring

lemma one_sub_cos_le (u : ℝ) : 1 - Real.cos u ≤ u ^ 2 / 2 := by
  have := Real.one_sub_sq_div_two_le_cos (x := u); linarith

/-- The energy of the spin wave trial state. -/
lemma trial_value {H : ℝ} (hH : 0 ≤ H) (g : Site L → ℝ) :
    ∑ i : Fin 3, ∫ φ, (1 - Real.cos (H * Wf g φ - H * Wf g (shiftE (unit i) φ))) ∂uniformAngles L -
        H * ∫ φ, Real.cos (φ 0 - H * Wf g φ) ∂uniformAngles L ≤
      H ^ 2 / 4 * ∑ i : Fin 3, ∑ y, (g y - g (y - unit i)) ^ 2 - H ^ 2 / 2 * g 0 +
        (H ^ 4 / 2 * |g 0| * ∑ y, g y ^ 2 + 18 * H ^ 5 * (∑ y, g y ^ 2) ^ 2) := by
  have hb := abs_Wf_le g
  have hWm := measurable_Wf g
  set M := ∑ y, |g y| with hM
  have k1 : ∀ i : Fin 3, ∫ φ, (1 - Real.cos (H * Wf g φ - H * Wf g (shiftE (unit i) φ))) ∂uniformAngles L ≤
      H ^ 2 / 4 * ∑ y, (g y - g (y - unit i)) ^ 2 := by
    intro i
    have e : ∀ φ : Angles L, H * Wf g φ - H * Wf g (shiftE (unit i) φ) = H * Wf (fun y => g y - g (y - unit i)) φ := by
      intro φ; rw [Wf_shift, ← mul_sub, Wf_sub]
    simp only [e]
    set g' : Site L → ℝ := fun y => g y - g (y - unit i) with hg'
    have hm' := measurable_Wf g'
    have i1 : Integrable (fun φ : Angles L => Wf g' φ ^ 2) (uniformAngles L) :=
      integrable_of_bdd (hm'.pow_const 2) (C := (∑ y, |g' y|) ^ 2) fun φ => by
        rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (abs_Wf_le g' φ) 2
    have i2 : Integrable (fun φ : Angles L => 1 - Real.cos (H * Wf g' φ)) (uniformAngles L) :=
      integrable_of_bdd (measurable_const.sub (Real.measurable_cos.comp (hm'.const_mul H))) (C := 2) fun φ => by
        have := abs_le.1 (Real.abs_cos_le_one (H * Wf g' φ))
        rw [abs_le]; constructor <;> linarith [this.1, this.2]
    calc ∫ φ, (1 - Real.cos (H * Wf g' φ)) ∂uniformAngles L ≤ ∫ φ, H ^ 2 / 2 * Wf g' φ ^ 2 ∂uniformAngles L := by
          refine integral_mono i2 (i1.const_mul _) fun φ => ?_
          have := one_sub_cos_le (H * Wf g' φ)
          simp only
          nlinarith
      _ = _ := by rw [integral_const_mul, int_Wf_sq]; ring
  have k2 : H * g 0 / 2 - H ^ 3 / 2 * |g 0| * ∑ y, g y ^ 2 - 18 * H ^ 4 * (∑ y, g y ^ 2) ^ 2 ≤
      ∫ φ, Real.cos (φ 0 - H * Wf g φ) ∂uniformAngles L := by
    have hs := fun n : ℕ => (integrable_of_bdd (F := fun φ : Angles L => Real.sin (φ 0) * Wf g φ ^ n)
      ((Real.measurable_sin.comp (measurable_pi_apply 0)).mul (hWm.pow_const n)) (C := 1 * M ^ n) fun φ => by
        rw [abs_mul, abs_pow]
        exact mul_le_mul (Real.abs_sin_le_one _) (pow_le_pow_left₀ (abs_nonneg _) (hb φ) n) (by positivity) zero_le_one)
    have hc := fun n : ℕ => (integrable_of_bdd (F := fun φ : Angles L => Real.cos (φ 0) * Wf g φ ^ n)
      ((Real.measurable_cos.comp (measurable_pi_apply 0)).mul (hWm.pow_const n)) (C := 1 * M ^ n) fun φ => by
        rw [abs_mul, abs_pow]
        exact mul_le_mul (Real.abs_cos_le_one _) (pow_le_pow_left₀ (abs_nonneg _) (hb φ) n) (by positivity) zero_le_one)
    have h4 : Integrable (fun φ : Angles L => Wf g φ ^ 4) (uniformAngles L) :=
      integrable_of_bdd (hWm.pow_const 4) (C := M ^ 4) fun φ => by
        rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (hb φ) 4
    have hl : Integrable (fun φ : Angles L => Real.cos (φ 0 - H * Wf g φ)) (uniformAngles L) :=
      integrable_of_bdd (Real.measurable_cos.comp ((measurable_pi_apply 0).sub (hWm.const_mul H))) (C := 1) fun φ => Real.abs_cos_le_one _
    have hpt : ∀ φ : Angles L, ((Real.cos (φ 0) * Wf g φ ^ 0 - H ^ 2 / 2 * (Real.cos (φ 0) * Wf g φ ^ 2)) +
        (H * (Real.sin (φ 0) * Wf g φ ^ 1) - H ^ 3 / 6 * (Real.sin (φ 0) * Wf g φ ^ 3))) - 6 * H ^ 4 * Wf g φ ^ 4 ≤
        Real.cos (φ 0 - H * Wf g φ) := by
      intro φ
      rw [Real.cos_sub]
      set u := H * Wf g φ with hu
      have a1 := cos_taylor u
      have a2 := sin_taylor u
      have a3 := Real.abs_cos_le_one (φ 0)
      have a4 := Real.abs_sin_le_one (φ 0)
      have b1 : |Real.cos (φ 0) * (Real.cos u - (1 - u ^ 2 / 2))| ≤ 3 * u ^ 4 := by
        rw [abs_mul]; exact (mul_le_of_le_one_left (abs_nonneg _) a3).trans a1
      have b2 : |Real.sin (φ 0) * (Real.sin u - (u - u ^ 3 / 6))| ≤ 3 * u ^ 4 := by
        rw [abs_mul]; exact (mul_le_of_le_one_left (abs_nonneg _) a4).trans a2
      have c1 := (abs_le.1 b1).1
      have c2 := (abs_le.1 b2).1
      have d1 : H ^ 4 * Wf g φ ^ 4 = u ^ 4 := by rw [hu]; ring
      have d2 : H ^ 2 * Wf g φ ^ 2 = u ^ 2 := by rw [hu]; ring
      have d3 : H ^ 3 * Wf g φ ^ 3 = u ^ 3 := by rw [hu]; ring
      have e1 : (Real.cos (φ 0) * Wf g φ ^ 0 - H ^ 2 / 2 * (Real.cos (φ 0) * Wf g φ ^ 2)) +
        (H * (Real.sin (φ 0) * Wf g φ ^ 1) - H ^ 3 / 6 * (Real.sin (φ 0) * Wf g φ ^ 3)) - 6 * H ^ 4 * Wf g φ ^ 4 =
        Real.cos (φ 0) * (1 - (H ^ 2 * Wf g φ ^ 2) / 2) + Real.sin (φ 0) * (H * Wf g φ - (H ^ 3 * Wf g φ ^ 3) / 6) - 6 * (H ^ 4 * Wf g φ ^ 4) := by ring
      rw [e1, d1, d2, d3]
      linarith
    have hint := integral_mono ((((hc 0).sub ((hc 2).const_mul (H ^ 2 / 2))).add (((hs 1).const_mul H).sub ((hs 3).const_mul (H ^ 3 / 6)))).sub
      (h4.const_mul (6 * H ^ 4))) hl hpt
    rw [integral_sub' (((hc 0).sub ((hc 2).const_mul (H ^ 2 / 2))).add (((hs 1).const_mul H).sub ((hs 3).const_mul (H ^ 3 / 6)))) (h4.const_mul (6 * H ^ 4)),
      integral_add' ((hc 0).sub ((hc 2).const_mul (H ^ 2 / 2))) (((hs 1).const_mul H).sub ((hs 3).const_mul (H ^ 3 / 6))),
      integral_sub' (hc 0) ((hc 2).const_mul (H ^ 2 / 2)), integral_sub' ((hs 1).const_mul H) ((hs 3).const_mul (H ^ 3 / 6)),
      integral_const_mul, integral_const_mul, integral_const_mul, integral_const_mul, int_cos_Wf_sq] at hint
    simp only [pow_zero, mul_one, pow_one, int_sin_Wf, integral_N trig_cos] at hint
    have f1 := int_sin_Wf_cube g 0
    have f2 := int_Wf_four g
    have f3 := (abs_le.1 f1).2
    have f4 := mul_le_mul_of_nonneg_left f3 (show 0 ≤ H ^ 3 / 6 by positivity)
    have f5 := mul_le_mul_of_nonneg_left f2 (show 0 ≤ 6 * H ^ 4 by positivity)
    linarith
  have k3 := mul_le_mul_of_nonneg_left k2 hH
  have k4 := Finset.sum_le_sum fun (i : Fin 3) (_ : i ∈ Finset.univ) => k1 i
  rw [← Finset.mul_sum] at k4
  linarith

end W

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section fields
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma nn_act (x z : Site L) (p : Angles L × Angles L) : nn x (shiftP z p) = nn (x + z) p := by
  unfold nn; rw [shiftP_fst]

lemma ss_act (x z : Site L) (p : Angles L × Angles L) : ss x (shiftP z p) = ss (x + z) p := by
  unfold ss; rw [shiftP_snd]

lemma act_shiftP (β H : ℝ) : Act L (joint L β H) (fun z p => shiftP z p) where
  mp := fun z => measurePreserving_shiftP β H z
  add := by
    intro x y p
    apply Prod.ext
    · funext w; simp only [shiftP_fst]; congr 1; abel
    · funext w; simp only [shiftP_snd]; congr 1; abel
  zero := by
    intro p
    apply Prod.ext
    · funext w; simp only [shiftP_fst, add_zero]
    · funext w; simp only [shiftP_snd, add_zero]

/-- Linear field with real kernel `g`, seen from `x`. -/
noncomputable def Ps (g : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) : ℂ := ∑ y, (g (y - x) : ℂ) * nn y p

lemma bm_Ps (g : Site L → ℝ) (x : Site L) : BM (Ps g x) := BM.sum _ fun y _ => (BM.const _).mul (bm_nn y)

lemma Ps_act (g : Site L → ℝ) (x z : Site L) (p : Angles L × Angles L) : Ps g x (shiftP z p) = Ps g (x + z) p := by
  unfold Ps
  simp only [nn_act]
  refine Fintype.sum_equiv (Equiv.addRight z) _ _ (fun y => ?_)
  simp only [Equiv.coe_addRight]
  have e : y + z - (x + z) = y - x := by abel
  rw [e]

lemma Ps_sub (g g' : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) :
    Ps g x p - Ps g' x p = Ps (fun y => g y - g' y) x p := by
  unfold Ps
  rw [← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun y _ => by push_cast; ring

lemma Ps_add (g g' : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) :
    Ps g x p + Ps g' x p = Ps (fun y => g y + g' y) x p := by
  unfold Ps
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun y _ => by push_cast; ring

lemma Ps_trans (g : Site L → ℝ) (x e : Site L) (p : Angles L × Angles L) :
    Ps g (x + e) p = Ps (fun y => g (y - e)) x p := by
  unfold Ps
  refine Finset.sum_congr rfl fun y _ => ?_
  have e : y - (x + e) = y - e - x := by abel
  simp only [sub_sub, add_comm] at *

lemma sq_sum_sub (g : Site L → ℝ) (x : Site L) : ∑ y, g (y - x) ^ 2 = ∑ y, g y ^ 2 :=
  sum_shift_sub (fun y => g y ^ 2) x

lemma nm_Ps (g : Site L → ℝ) (x : Site L) : nm (joint L β H) (Ps g x) ≤ √(∑ y, g y ^ 2) := by
  apply nm_le_of_sq (Real.sqrt_nonneg _)
  rw [Real.sq_sqrt (Finset.sum_nonneg fun y _ => sq_nonneg _)]
  have := second_moment (β := β) (H := H) fun y => (g (y - x) : ℂ)
  refine this.trans (le_of_eq ?_)
  rw [← sq_sum_sub g x]
  exact Finset.sum_congr rfl fun y _ => by rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]

/-- The field equation for the linear response. -/
lemma lap_Ps {m : ℝ} {G : Site L → ℝ} (hG : ∀ x, m ^ 2 * G x - lap G x = dl L x) (p : Angles L × Angles L) :
    ∑ i : Fin 3, (Ps G (unit i) p + Ps G (-unit i) p - 2 * Ps G 0 p) = (m : ℂ) ^ 2 * Ps G 0 p - nn 0 p := by
  have h1 : ∀ i : Fin 3, Ps G (unit i) p + Ps G (-unit i) p - 2 * Ps G 0 p = ∑ y, ((dd (unit i) G y : ℝ) : ℂ) * nn y p := by
    intro i
    unfold Ps dd
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun y _ => ?_
    push_cast
    rw [sub_neg_eq_add, sub_zero]; ring
  simp only [h1]
  rw [Finset.sum_comm]
  have h2 : ∀ y, ∑ i : Fin 3, ((dd (unit i) G y : ℝ) : ℂ) * nn y p = (m:ℂ) ^ 2 * ((G (y - 0) : ℂ) * nn y p) - (dl L y : ℂ) * nn y p := by
    intro y
    rw [← Finset.sum_mul]
    have h3 : (∑ i : Fin 3, ((dd (unit i) G y : ℝ) : ℂ)) = ((lap G y : ℝ) : ℂ) := by unfold lap; push_cast; rfl
    have h4 : lap G y = m ^ 2 * G y - dl L y := by linarith [hG y]
    rw [h3, h4, sub_zero]
    push_cast; ring
  simp only [h2]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum]
  unfold Ps
  congr 1
  rw [Finset.sum_eq_single 0]
  · simp [dl]
  · intro y _ hy; simp [dl, hy]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- increment of the spin -/
noncomputable def dS (L : ℕ) [NeZero L] (i : Fin 3) (p : Angles L × Angles L) : ℂ := ss (unit i) p - ss 0 p
/-- increment of the linear response -/
noncomputable def zz (g : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : ℂ := Ps g (unit i) p - Ps g 0 p
/-- tangential part of the increment -/
noncomputable def ww (g : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : ℂ :=
  (1 / 2 : ℂ) * (zz g i p - ss 0 p * ss (unit i) p * conj (zz g i p))

lemma bm_dS (i : Fin 3) : BM (dS L i) := (bm_ss _).sub (bm_ss _)
lemma bm_zz (g : Site L → ℝ) (i : Fin 3) : BM (zz g i) := (bm_Ps _ _).sub (bm_Ps _ _)
lemma bm_ww (g : Site L → ℝ) (i : Fin 3) : BM (ww g i) :=
  (BM.const _).mul ((bm_zz g i).sub (((bm_ss _).mul (bm_ss _)).mul (bm_zz g i).conj))

/-- pointwise algebra behind the comparison with the linear response -/
lemma sq_identity (H : ℝ) (S S' z : ℂ) (hS : ‖S‖ = 1) (hS' : ‖S'‖ = 1) :
    ‖(S' - S) - (H:ℂ) * ((1 / 2 : ℂ) * (z - S * S' * conj z))‖ ^ 2 =
      ‖S' - S‖ ^ 2 - 2 * H * (conj z * (S' - S)).re + H ^ 2 / 2 * ‖z‖ ^ 2 - H ^ 2 / 2 * (conj z * conj z * (S * S')).re := by
  have h1 : S.re ^ 2 + S.im ^ 2 = 1 := by
    have := Complex.sq_norm S; rw [hS, Complex.normSq_apply] at this; nlinarith
  have h2 : S'.re ^ 2 + S'.im ^ 2 = 1 := by
    have := Complex.sq_norm S'; rw [hS', Complex.normSq_apply] at this; nlinarith
  simp only [Complex.sq_norm, Complex.normSq_apply]
  simp only [Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im,
    Complex.ofReal_re, Complex.ofReal_im, Complex.div_re, Complex.div_im, Complex.one_re, Complex.one_im]
  norm_num
  generalize S.re = a at *
  generalize S.im = b at *
  generalize S'.re = c at *
  generalize S'.im = d at *
  generalize z.re = x at *
  generalize z.im = y at *
  linear_combination (-H * (c * x + d * y) + H ^ 2 / 4 * (x ^ 2 + y ^ 2) * (c ^ 2 + d ^ 2)) * h1 +
    (H * (a * x + b * y) + H ^ 2 / 4 * (x ^ 2 + y ^ 2)) * h2

lemma norm_dS_sq (i : Fin 3) (p : Angles L × Angles L) :
    ‖dS L i p‖ ^ 2 = 2 * (1 - Real.cos (p.2 0 - p.2 (unit i))) := by
  unfold dS ss
  rw [Complex.sq_norm, Complex.normSq_apply]
  simp only [Complex.sub_re, Complex.sub_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
  rw [Real.cos_sub]
  nlinarith [Real.sin_sq_add_cos_sq (p.2 0), Real.sin_sq_add_cos_sq (p.2 (unit i))]

lemma int_dS_sq (i : Fin 3) : ∫ p, ‖dS L i p‖ ^ 2 ∂joint L β H = 2 * (1 - cc L β H (unit i)) := by
  simp only [norm_dS_sq]
  have hi1 : Integrable (fun p : Angles L × Angles L => Real.cos (p.2 0 - p.2 (unit i))) (joint L β H) :=
    Integrable.of_bound (C := 1) (by fun_prop) (Filter.Eventually.of_forall fun p => Real.abs_cos_le_one _)
  rw [integral_const_mul, integral_sub (integrable_const _) hi1]
  unfold cc
  simp

/-- summation by parts -/
lemma int_zz_dS (g : Site L → ℝ) (i : Fin 3) :
    ∫ p, conj (zz g i p) * dS L i p ∂joint L β H =
      -∫ p, conj (Ps g (unit i) p + Ps g (-unit i) p - 2 * Ps g 0 p) * ss 0 p ∂joint L β H := by
  have hA := act_shiftP (L := L) β H
  have b : ∀ x y : Site L, BM (fun p => conj (Ps g x p) * ss y p) := fun x y => (bm_Ps g x).conj.mul (bm_ss y)
  have s1 : ∫ p, conj (Ps g 0 p) * ss (unit i) p ∂joint L β H = ∫ p, conj (Ps g (-unit i) p) * ss 0 p ∂joint L β H := by
    rw [← hA.int_shift (unit i) (b (-unit i) 0)]
    simp only [Ps_act, ss_act, neg_add_cancel, zero_add]
  have s2 : ∫ p, conj (Ps g (unit i) p) * ss (unit i) p ∂joint L β H = ∫ p, conj (Ps g 0 p) * ss 0 p ∂joint L β H := by
    rw [← hA.int_shift (unit i) (b 0 0)]
    simp only [Ps_act, ss_act, zero_add]
  have e1 : ∀ p : Angles L × Angles L, conj (zz g i p) * dS L i p =
      (conj (Ps g (unit i) p) * ss (unit i) p - conj (Ps g (unit i) p) * ss 0 p) -
      (conj (Ps g 0 p) * ss (unit i) p - conj (Ps g 0 p) * ss 0 p) := by
    intro p; unfold zz dS; rw [map_sub]; ring
  have e2 : ∀ p : Angles L × Angles L, conj (Ps g (unit i) p + Ps g (-unit i) p - 2 * Ps g 0 p) * ss 0 p =
      (conj (Ps g (unit i) p) * ss 0 p + conj (Ps g (-unit i) p) * ss 0 p) - 2 * (conj (Ps g 0 p) * ss 0 p) := by
    intro p
    have h2 : conj (2:ℂ) = 2 := Complex.conj_ofNat 2
    rw [map_sub, map_add, map_mul, h2]; ring
  simp only [e1, e2]
  rw [integral_sub ((b _ _).sub (b _ _)).integrable ((b _ _).sub (b _ _)).integrable,
    integral_sub (b _ _).integrable (b _ _).integrable, integral_sub (b _ _).integrable (b _ _).integrable,
    integral_sub ((b _ _).add (b _ _)).integrable ((BM.const 2).mul (b _ _)).integrable,
    integral_add (b _ _).integrable (b _ _).integrable, integral_const_mul, s1, s2]
  ring

lemma sum_int_zz_dS {m : ℝ} {G : Site L → ℝ} (hG : ∀ x, m ^ 2 * G x - lap G x = dl L x) :
    ∑ i : Fin 3, ∫ p, conj (zz G i p) * dS L i p ∂joint L β H =
      ∫ p, conj (nn 0 p) * ss 0 p ∂joint L β H - (m:ℂ) ^ 2 * ∫ p, conj (Ps G 0 p) * ss 0 p ∂joint L β H := by
  simp only [int_zz_dS]
  rw [Finset.sum_neg_distrib, ← integral_finsetSum _ fun i _ =>
    ((((bm_Ps G (unit i)).add (bm_Ps G (-unit i))).sub ((BM.const 2).mul (bm_Ps G 0))).conj.mul (bm_ss 0)).integrable]
  have e : ∀ p : Angles L × Angles L, ∑ i : Fin 3, conj (Ps G (unit i) p + Ps G (-unit i) p - 2 * Ps G 0 p) * ss 0 p =
      (m:ℂ) ^ 2 * (conj (Ps G 0 p) * ss 0 p) - conj (nn 0 p) * ss 0 p := by
    intro p
    rw [← Finset.sum_mul, ← map_sum, lap_Ps hG, map_sub, map_mul, map_pow, Complex.conj_ofReal]
    ring
  simp only [e]
  rw [integral_sub ((BM.const _).mul ((bm_Ps G 0).conj.mul (bm_ss 0))).integrable ((bm_nn 0).conj.mul (bm_ss 0)).integrable,
    integral_const_mul]
  ring

lemma align_re : (∫ p, conj (nn 0 p) * ss 0 p ∂joint L β H).re = ∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H := by
  have hb : BM (fun p : Angles L × Angles L => conj (nn 0 p) * ss 0 p) := (bm_nn 0).conj.mul (bm_ss 0)
  have h := integral_re (𝕜 := ℂ) (hb.integrable (P := joint L β H))
  simp only [RCLike.re_eq_complex_re] at h
  rw [← h]
  congr 1; funext p
  unfold nn ss
  simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
  rw [Real.cos_sub]; ring

/-- The exact comparison identity. -/
theorem comparison {m : ℝ} {G : Site L → ℝ} (hG : ∀ x, m ^ 2 * G x - lap G x = dl L x) :
    1 / 2 * ∑ i : Fin 3, ∫ p, ‖dS L i p - (H:ℂ) * ww G i p‖ ^ 2 ∂joint L β H =
      (∑ i : Fin 3, (1 - cc L β H (unit i)) - H * ∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H) +
      H * m ^ 2 * (∫ p, conj (Ps G 0 p) * ss 0 p ∂joint L β H).re +
      H ^ 2 / 4 * ∑ i : Fin 3, ∫ p, ‖zz G i p‖ ^ 2 ∂joint L β H -
      H ^ 2 / 4 * (∑ i : Fin 3, ∫ p, conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p) ∂joint L β H).re := by
  have hre : ∀ {f : Angles L × Angles L → ℂ}, BM f → ∫ p, (f p).re ∂joint L β H = (∫ p, f p ∂joint L β H).re := by
    intro f hf
    have h := integral_re (𝕜 := ℂ) (hf.integrable (P := joint L β H))
    simpa only [RCLike.re_eq_complex_re] using h
  have b1 : ∀ i, BM (fun p => conj (zz G i p) * dS L i p) := fun i => (bm_zz G i).conj.mul (bm_dS i)
  have b2 : ∀ i, BM (fun p => conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p)) := fun i =>
    ((bm_zz G i).conj.mul (bm_zz G i).conj).mul ((bm_ss _).mul (bm_ss _))
  have h1 : ∀ i : Fin 3, ∫ p, ‖dS L i p - (H:ℂ) * ww G i p‖ ^ 2 ∂joint L β H =
      2 * (1 - cc L β H (unit i)) - 2 * H * (∫ p, conj (zz G i p) * dS L i p ∂joint L β H).re +
      H ^ 2 / 2 * ∫ p, ‖zz G i p‖ ^ 2 ∂joint L β H -
      H ^ 2 / 2 * (∫ p, conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p) ∂joint L β H).re := by
    intro i
    have e : ∀ p : Angles L × Angles L, ‖dS L i p - (H:ℂ) * ww G i p‖ ^ 2 =
        ‖dS L i p‖ ^ 2 - 2 * H * (conj (zz G i p) * dS L i p).re + H ^ 2 / 2 * ‖zz G i p‖ ^ 2 -
        H ^ 2 / 2 * (conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p)).re := fun p =>
      sq_identity H (ss 0 p) (ss (unit i) p) (zz G i p) (norm_ss _ _) (norm_ss _ _)
    have i1 := (bm_dS (L := L) i).integrable_sq (P := joint L β H)
    have i2 : Integrable (fun p => 2 * H * (conj (zz G i p) * dS L i p).re) (joint L β H) := ((b1 i).integrable.re).const_mul _
    have i3 : Integrable (fun p => H ^ 2 / 2 * ‖zz G i p‖ ^ 2) (joint L β H) := (bm_zz G i).integrable_sq.const_mul _
    have i4 : Integrable (fun p => H ^ 2 / 2 * (conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p)).re) (joint L β H) :=
      ((b2 i).integrable.re).const_mul _
    have i12 : Integrable (fun p => ‖dS L i p‖ ^ 2 - 2 * H * (conj (zz G i p) * dS L i p).re) (joint L β H) := i1.sub i2
    have i123 : Integrable (fun p => ‖dS L i p‖ ^ 2 - 2 * H * (conj (zz G i p) * dS L i p).re + H ^ 2 / 2 * ‖zz G i p‖ ^ 2) (joint L β H) := i12.add i3
    simp only [e]
    rw [integral_sub i123 i4, integral_add i12 i3, integral_sub i1 i2, int_dS_sq, integral_const_mul, integral_const_mul,
      integral_const_mul, hre (b1 i), hre (b2 i)]
  have h2 := congrArg Complex.re (sum_int_zz_dS (β := β) (H := H) hG)
  rw [Complex.sub_re, align_re, ← Complex.ofReal_pow, Complex.re_ofReal_mul, Complex.re_sum] at h2
  simp only [h1]
  rw [Complex.re_sum]
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum] at h2 ⊢
  rw [h2]
  ring

end fields

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section kernels
variable {L : ℕ} [NeZero L]

/-- `ℓ²` norm of a kernel. -/
noncomputable def l2 (u : Site L → ℝ) : ℝ := √(∑ x, u x ^ 2)

lemma l2_nonneg (u : Site L → ℝ) : 0 ≤ l2 u := Real.sqrt_nonneg _
lemma l2_sq (u : Site L → ℝ) : l2 u ^ 2 = ∑ x, u x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
lemma l2_eq_nm (u : Site L → ℝ) : l2 u = nm Measure.count (fun x => (u x : ℂ)) := (nm_count_real u).symm

lemma l2_add_le (u v : Site L → ℝ) : l2 (fun x => u x + v x) ≤ l2 u + l2 v := by
  simp only [l2_eq_nm]
  have := nm_add_le (P := (Measure.count : Measure (Site L))) (bm_site (fun x => (u x : ℂ))) (bm_site (fun x => (v x : ℂ)))
  simpa using this

lemma l2_sub_le (u v : Site L → ℝ) : l2 (fun x => u x - v x) ≤ l2 u + l2 v := by
  simp only [l2_eq_nm]
  have := nm_sub_le (P := (Measure.count : Measure (Site L))) (bm_site (fun x => (u x : ℂ))) (bm_site (fun x => (v x : ℂ)))
  simpa using this

lemma l2_le_of_sq {u : Site L → ℝ} {c : ℝ} (hc : 0 ≤ c) (h : ∑ x, u x ^ 2 ≤ c ^ 2) : l2 u ≤ c :=
  Real.sqrt_le_iff.2 ⟨hc, h⟩

lemma l2_shift (u : Site L → ℝ) (z : Site L) : l2 (fun x => u (x - z)) = l2 u := by
  unfold l2; rw [sum_shift_sub (fun x => u x ^ 2) z]

lemma sum_mul_le_l2 (u v : Site L → ℝ) : ∑ x, u x * v x ≤ l2 u * l2 v := by
  unfold l2
  rw [← Real.sqrt_mul (Finset.sum_nonneg fun x _ => sq_nonneg _)]
  exact Real.le_sqrt_of_sq_le (Finset.sum_mul_sq_le_sq_mul_sq _ _ _)

/-- The massive Green function. -/
noncomputable def GG (L : ℕ) [NeZero L] (m : ℝ) : Site L → ℝ :=
  if h : 0 < m then Classical.choose (helm_surj (L := L) h (dl L)) else 0

lemma GG_spec {m : ℝ} (hm : 0 < m) : helm m (GG L m) = dl L := by
  unfold GG
  rw [dif_pos hm]
  exact Classical.choose_spec (helm_surj (L := L) hm (dl L))

lemma GG_eq {m : ℝ} (hm : 0 < m) (x : Site L) : m ^ 2 * GG L m x - lap (GG L m) x = dl L x := by
  rw [← helm_apply, GG_spec hm]

lemma GG_zero_nonneg {m : ℝ} (hm : 0 < m) : 0 ≤ GG L m 0 := green_zero_nonneg (GG_spec hm)

lemma GG_bounds {m : ℝ} (hm : 0 < m) (hm1 : m ≤ 1) (hL : 1 / m ≤ L) :
    ∑ x, GG L m x ^ 2 ≤ 144 / m ∧ GG L m 0 ≤ 144 := by
  obtain ⟨W, hW⟩ := helm_surj (L := L) hm (GG L m)
  obtain ⟨K, hK1, hK2⟩ := exists_dyadic hm hm1
  have hKL : 2 ^ K ≤ L := by
    have : ((2 ^ K : ℕ) : ℝ) ≤ L := by push_cast; exact hK1.trans hL
    exact_mod_cast this
  refine ⟨?_, green_zero_le hm hm1 (GG_spec hm) hW hKL hK2⟩
  have hNq := green_l2 hm (GG_spec hm) hW hKL hK2
  have hN2 : √(∑ x, GG L m x ^ 2) ^ 2 = ∑ x, GG L m x ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun x _ => sq_nonneg _)
  have hq2 : (√2 ^ K) ^ 2 = 2 ^ K := sqrt_two_pow_sq K
  rw [← hN2, le_div_iff₀ hm]
  have h5 : (2:ℝ) ^ K * m ≤ 1 := by rwa [le_div_iff₀ hm] at hK1
  calc √(∑ x, GG L m x ^ 2) ^ 2 * m ≤ (10 * √2 ^ K) ^ 2 * m := by gcongr
    _ = 100 * (2 ^ K * m) := by rw [mul_pow, hq2]; ring
    _ ≤ 144 := by linarith

/-- kernel of the increment in direction `i` -/
def dk (i : Fin 3) (u : Site L → ℝ) (y : Site L) : ℝ := u (y - unit i) - u y

lemma sum_dk_sq (i : Fin 3) (u : Site L → ℝ) : ∑ y, dk i u y ^ 2 = ∑ x, (u (x + unit i) - u x) ^ 2 := by
  rw [← sum_shift (fun y => dk i u y ^ 2) (unit i)]
  refine Finset.sum_congr rfl fun x _ => ?_
  unfold dk
  rw [add_sub_cancel_right]; ring

lemma sum_sum_dk_le {m : ℝ} (u : Site L → ℝ) :
    m ^ 2 * ∑ x, u x ^ 2 + ∑ i : Fin 3, ∑ y, dk i u y ^ 2 = ∑ x, u x * helm m u x := by
  rw [sum_mul_helm]
  simp only [sum_dk_sq]
  simp only [sq]

lemma dk_GG_le {m : ℝ} (hm : 0 < m) (i : Fin 3) : ∑ y, dk i (GG L m) y ^ 2 ≤ GG L m 0 := by
  have h1 := green_energy (GG_spec (L := L) hm)
  rw [← h1]
  have h2 : ∑ y, dk i (GG L m) y ^ 2 ≤ ∑ j : Fin 3, ∑ x, (GG L m (x + unit j) - GG L m x) ^ 2 := by
    rw [sum_dk_sq]
    exact Finset.single_le_sum (f := fun j : Fin 3 => ∑ x, (GG L m (x + unit j) - GG L m x) ^ 2)
      (fun i _ => Finset.sum_nonneg fun x _ => sq_nonneg _) (Finset.mem_univ i)
  have h3 : 0 ≤ m ^ 2 * ∑ x, GG L m x ^ 2 := mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun x _ => sq_nonneg _)
  linarith

/-- resolvent identity, integrated -/
lemma GG_diff {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    a ^ 2 * ∑ x, (GG L a x - GG L b x) ^ 2 + ∑ i : Fin 3, ∑ y, dk i (fun x => GG L a x - GG L b x) y ^ 2 ≤
      (b ^ 2 - a ^ 2) * ∑ x, GG L a x * GG L b x ∧
    GG L a 0 - GG L b 0 = (b ^ 2 - a ^ 2) * ∑ x, GG L a x * GG L b x := by
  have hb : 0 < b := lt_of_lt_of_le ha hab
  have e1 : ∀ x, helm a (fun x => GG L a x - GG L b x) x = (b ^ 2 - a ^ 2) * GG L b x := by
    intro x
    have h1 := GG_eq (L := L) ha x
    have h2 := GG_eq (L := L) hb x
    have h3 : (fun x => GG L a x - GG L b x) = GG L a - GG L b := rfl
    rw [h3, map_sub, Pi.sub_apply, helm_apply, helm_apply]
    linarith
  constructor
  · rw [sum_sum_dk_le (m := a) (fun x => GG L a x - GG L b x)]
    simp only [e1]
    have h4 : 0 ≤ b ^ 2 - a ^ 2 := by nlinarith
    have h5 : 0 ≤ ∑ x, GG L b x ^ 2 := Finset.sum_nonneg fun x _ => sq_nonneg _
    have h6 : ∑ x, (GG L a x - GG L b x) * ((b ^ 2 - a ^ 2) * GG L b x) =
        (b ^ 2 - a ^ 2) * ∑ x, GG L a x * GG L b x - (b ^ 2 - a ^ 2) * ∑ x, GG L b x ^ 2 := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun x _ => by ring
    rw [h6]
    have := mul_nonneg h4 h5
    linarith
  · have h1 := helm_symm a (GG L a) (fun x => GG L a x - GG L b x)
    rw [GG_spec ha] at h1
    simp only [e1] at h1
    rw [sum_dl_mul] at h1
    rw [← h1, Finset.mul_sum]
    exact Finset.sum_congr rfl fun x _ => by ring

lemma GG_inner_le {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) (hb1 : b ≤ 1) (hr : b ≤ 8 * a) (hL : 1 / a ≤ L) :
    (b ^ 2 - a ^ 2) * ∑ x, GG L a x * GG L b x ≤ 408 * b := by
  have hb : 0 < b := lt_of_lt_of_le ha hab
  have hLb : 1 / b ≤ (L:ℝ) := (one_div_le_one_div_of_le ha hab).trans hL
  have h1 := (GG_bounds (L := L) ha (hab.trans hb1) hL).1
  have h2 := (GG_bounds (L := L) hb hb1 hLb).1
  have h3 := sum_mul_le_l2 (GG L a) (GG L b)
  have h4 : l2 (GG L a) * l2 (GG L b) ≤ 408 / b := by
    have h5 : l2 (GG L a) * l2 (GG L b) = √((∑ x, GG L a x ^ 2) * ∑ x, GG L b x ^ 2) := by
      unfold l2; rw [Real.sqrt_mul (Finset.sum_nonneg fun x _ => sq_nonneg _)]
    rw [h5]
    apply Real.sqrt_le_iff.2
    refine ⟨by positivity, ?_⟩
    have h6 : (1:ℝ) / a ≤ 8 / b := by rw [div_le_div_iff₀ ha hb]; linarith
    calc (∑ x, GG L a x ^ 2) * ∑ x, GG L b x ^ 2 ≤ (144 / a) * (144 / b) := by
          apply mul_le_mul h1 h2 (Finset.sum_nonneg fun x _ => sq_nonneg _) (by positivity)
      _ = 144 * 144 * (1 / a) * (1 / b) := by ring
      _ ≤ 144 * 144 * (8 / b) * (1 / b) := by gcongr
      _ = 165888 / b ^ 2 := by ring
      _ ≤ (408 / b) ^ 2 := by rw [div_pow]; gcongr; norm_num
  have h7 : 0 ≤ b ^ 2 - a ^ 2 := by nlinarith
  calc (b ^ 2 - a ^ 2) * ∑ x, GG L a x * GG L b x ≤ (b ^ 2 - a ^ 2) * (408 / b) := mul_le_mul_of_nonneg_left (h3.trans h4) h7
    _ ≤ b ^ 2 * (408 / b) := by
        apply mul_le_mul_of_nonneg_right _ (by positivity)
        have := sq_nonneg a; linarith
    _ = 408 * b := by field_simp

lemma dk_diff_le {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) (hb1 : b ≤ 1) (hr : b ≤ 8 * a) (hL : 1 / a ≤ L) (i : Fin 3) :
    ∑ y, dk i (fun x => GG L a x - GG L b x) y ^ 2 ≤ 408 * b := by
  refine le_trans ?_ ((GG_diff (L := L) ha hab).1.trans (GG_inner_le ha hab hb1 hr hL))
  have h1 : ∑ y, dk i (fun x => GG L a x - GG L b x) y ^ 2 ≤ ∑ j : Fin 3, ∑ y, dk j (fun x => GG L a x - GG L b x) y ^ 2 :=
    Finset.single_le_sum (f := fun j : Fin 3 => ∑ y, dk j (fun x => GG L a x - GG L b x) y ^ 2)
      (fun i _ => Finset.sum_nonneg fun x _ => sq_nonneg _) (Finset.mem_univ i)
  have h2 : 0 ≤ a ^ 2 * ∑ x, (GG L a x - GG L b x) ^ 2 := mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun x _ => sq_nonneg _)
  linarith

lemma GG_zero_diff_le {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) (hb1 : b ≤ 1) (hr : b ≤ 8 * a) (hL : 1 / a ≤ L) :
    GG L a 0 - GG L b 0 ≤ 408 * b := by
  rw [(GG_diff (L := L) ha hab).2]
  exact GG_inner_le ha hab hb1 hr hL

/-- `κ` bounds the operator norm of convolution with `g`. -/
def Op (g : Site L → ℝ) (κ : ℝ) : Prop := ∀ F : Site L → ℝ, ∑ y, (∑ x, F x * g (y - x)) ^ 2 ≤ κ ^ 2 * ∑ x, F x ^ 2

lemma Op.add {g g' : Site L → ℝ} {κ : ℝ} (h : Op g κ) (h' : Op g' κ) : Op (fun y => g y + g' y) (2 * κ) := by
  intro F
  have e : ∀ y, ∑ x, F x * (g (y - x) + g' (y - x)) = ∑ x, F x * g (y - x) + ∑ x, F x * g' (y - x) := by
    intro y; rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun x _ => by ring
  simp only [e]
  calc ∑ y, (∑ x, F x * g (y - x) + ∑ x, F x * g' (y - x)) ^ 2
      ≤ ∑ y, (2 * (∑ x, F x * g (y - x)) ^ 2 + 2 * (∑ x, F x * g' (y - x)) ^ 2) :=
        Finset.sum_le_sum fun y _ => by nlinarith [sq_nonneg (∑ x, F x * g (y - x) - ∑ x, F x * g' (y - x))]
    _ = 2 * ∑ y, (∑ x, F x * g (y - x)) ^ 2 + 2 * ∑ y, (∑ x, F x * g' (y - x)) ^ 2 := by
        rw [Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum]
    _ ≤ _ := by
        have := h F; have := h' F
        nlinarith

lemma Op.mono {g : Site L → ℝ} {κ κ' : ℝ} (h : Op g κ) (h0 : 0 ≤ κ) (hκ : κ ≤ κ') : Op g κ' := fun F =>
  (h F).trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ h0 hκ 2) (Finset.sum_nonneg fun x _ => sq_nonneg _))

/-- convolution solves the massive equation -/
lemma helm_conv {m : ℝ} (hm : 0 < m) (F : Site L → ℝ) :
    helm m (fun y => ∑ x, F x * GG L m (y - x)) = F := by
  funext y
  rw [helm_apply]
  unfold lap dd
  have e : ∀ i : Fin 3, (∑ x, F x * GG L m (y + unit i - x)) + (∑ x, F x * GG L m (y - unit i - x)) - 2 * ∑ x, F x * GG L m (y - x) =
      ∑ x, F x * dd (unit i) (GG L m) (y - x) := by
    intro i
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    unfold dd
    have e1 : y - x + unit i = y + unit i - x := by abel
    have e2 : y - x - unit i = y - unit i - x := by abel
    rw [e1, e2]; ring
  simp only [e]
  rw [Finset.sum_comm, Finset.mul_sum, ← Finset.sum_sub_distrib]
  have h2 : ∀ x, m ^ 2 * (F x * GG L m (y - x)) - ∑ i : Fin 3, F x * dd (unit i) (GG L m) (y - x) = F x * dl L (y - x) := by
    intro x
    rw [← GG_eq hm, ← Finset.mul_sum]; unfold lap; ring
  simp only [h2]
  rw [Finset.sum_eq_single y]
  · simp [dl]
  · intro x _ hx
    have : y - x ≠ 0 := sub_ne_zero.2 (Ne.symm hx)
    simp [dl, this]
  · intro h; exact absurd (Finset.mem_univ y) h

lemma op_dk_GG {m : ℝ} (hm : 0 < m) (i : Fin 3) : Op (dk i (GG L m)) (1 / (2 * m)) := by
  intro F
  set U : Site L → ℝ := fun y => ∑ x, F x * GG L m (y - x) with hU
  have h1 := sum_sum_dk_le (m := m) U
  rw [helm_conv hm F] at h1
  have e : ∀ y, ∑ x, F x * dk i (GG L m) (y - x) = dk i U y := by
    intro y
    simp only [hU, dk]
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    have : y - x - unit i = y - unit i - x := by abel
    rw [this]; ring
  simp only [e]
  have h2 : ∑ y, dk i U y ^ 2 ≤ ∑ j : Fin 3, ∑ y, dk j U y ^ 2 :=
    Finset.single_le_sum (f := fun j : Fin 3 => ∑ y, dk j U y ^ 2)
      (fun i _ => Finset.sum_nonneg fun x _ => sq_nonneg _) (Finset.mem_univ i)
  have h3 : ∑ x, U x * F x ≤ m ^ 2 * ∑ x, U x ^ 2 + (1 / (2 * m)) ^ 2 * ∑ x, F x ^ 2 := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun x _ => ?_
    have h4 : (m * U x - 1 / (2 * m) * F x) ^ 2 = m ^ 2 * U x ^ 2 - U x * F x + (1 / (2 * m)) ^ 2 * F x ^ 2 := by
      field_simp; ring
    nlinarith [sq_nonneg (m * U x - 1 / (2 * m) * F x)]
  linarith

end kernels

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section quad
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma nm_Ps_l2 (g : Site L → ℝ) (x : Site L) : nm (joint L β H) (Ps g x) ≤ l2 g := nm_Ps g x

/-- `L²` bound of quadratic forms. -/
lemma nm_quad (c : Site L → Site L → ℝ) {C : ℝ} (hC : 0 ≤ C) (hc : ∑ y, ∑ z, c y z ^ 2 ≤ C ^ 2) :
    nm (joint L β H) (fun p => ∑ y, ∑ z, (c y z : ℂ) * (nn y p * nn z p)) ≤ √2 * C := by
  apply nm_le_of_sq (by positivity)
  refine (fourth_moment (β := β) (H := H) fun y z => (c y z : ℂ)).trans ?_
  rw [mul_pow, Real.sq_sqrt (by norm_num)]
  refine mul_le_mul_of_nonneg_left (le_trans (le_of_eq ?_) hc) (by norm_num)
  exact Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by
    rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]

lemma nm_Ps_mul (f g : Site L → ℝ) (x x' : Site L) :
    nm (joint L β H) (fun p => Ps f x p * Ps g x' p) ≤ √2 * (l2 f * l2 g) := by
  have h1 : (fun p : Angles L × Angles L => Ps f x p * Ps g x' p) =
      fun p => ∑ y, ∑ z, ((f (y - x) * g (z - x') : ℝ) : ℂ) * (nn y p * nn z p) := by
    funext p
    unfold Ps
    rw [Finset.sum_mul_sum]
    exact Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by push_cast; ring
  rw [h1]
  apply nm_quad _ (mul_nonneg (l2_nonneg _) (l2_nonneg _))
  rw [mul_pow, l2_sq, l2_sq, ← sq_sum_sub f x, ← sq_sum_sub g x', Finset.sum_mul_sum]
  exact le_of_eq (Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by ring)

/-- product of two conjugated linear fields at the origin -/
noncomputable def Qf (f g : Site L → ℝ) (p : Angles L × Angles L) : ℂ := conj (Ps f 0 p) * conj (Ps g 0 p)

lemma bm_Qf (f g : Site L → ℝ) : BM (Qf f g) := (bm_Ps f 0).conj.mul (bm_Ps g 0).conj

lemma nm_Qf (f g : Site L → ℝ) : nm (joint L β H) (Qf f g) ≤ √2 * (l2 f * l2 g) := by
  refine le_trans (le_of_eq ?_) (nm_Ps_mul (β := β) (H := H) f g 0 0)
  apply nm_congr_norm
  intro p
  simp [Qf]

lemma sum_kernel_sq (f g : Site L → ℝ) {κ : ℝ} (hg : Op g κ) (B : Finset (Site L)) :
    ∑ y, ∑ y', (∑ x ∈ B, f (y + x) * g (y' + x)) ^ 2 ≤ κ ^ 2 * (B.card * ∑ y, f y ^ 2) := by
  classical
  have h1 : ∀ y, ∑ y', (∑ x ∈ B, f (y + x) * g (y' + x)) ^ 2 ≤ κ ^ 2 * ∑ x ∈ B, f (y + x) ^ 2 := by
    intro y
    have h := hg (fun x => if -x ∈ B then f (y - x) else 0)
    have e1 : ∀ y', ∑ x, (if -x ∈ B then f (y - x) else 0) * g (y' - x) = ∑ x ∈ B, f (y + x) * g (y' + x) := by
      intro y'
      have e0 : ∑ x, (if -x ∈ B then f (y - x) else 0) * g (y' - x) = ∑ x, (if x ∈ B then f (y + x) * g (y' + x) else 0) :=
        Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => by
          simp only [Equiv.neg_apply, ← sub_eq_add_neg]; split_ifs <;> simp)
      rw [e0, Finset.sum_ite_mem, Finset.univ_inter]
    have e2 : ∑ x, (if -x ∈ B then f (y - x) else 0) ^ 2 = ∑ x ∈ B, f (y + x) ^ 2 := by
      have e0 : ∑ x, (if -x ∈ B then f (y - x) else 0) ^ 2 = ∑ x, (if x ∈ B then f (y + x) ^ 2 else 0) :=
        Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => by
          simp only [Equiv.neg_apply, ← sub_eq_add_neg]; split_ifs <;> simp)
      rw [e0, Finset.sum_ite_mem, Finset.univ_inter]
    simp only [e1, e2] at h
    exact h
  calc _ ≤ ∑ y, κ ^ 2 * ∑ x ∈ B, f (y + x) ^ 2 := Finset.sum_le_sum fun y _ => h1 y
    _ = κ ^ 2 * ∑ x ∈ B, ∑ y, f (y + x) ^ 2 := by rw [← Finset.mul_sum, Finset.sum_comm]
    _ = _ := by
        congr 1
        have : ∀ x ∈ B, ∑ y, f (y + x) ^ 2 = ∑ y, f y ^ 2 := fun x _ => sum_shift (fun y => f y ^ 2) x
        rw [Finset.sum_congr rfl this, Finset.sum_const, nsmul_eq_mul]

lemma sqc_Qf (f g : Site L → ℝ) {κ : ℝ} (hκ : 0 ≤ κ) (hg : Op g κ) :
    SqC (joint L β H) (fun z p => shiftP z p) (Qf f g) (√2 * (κ * l2 f)) := by
  intro B
  have h1 : nm (joint L β H) (fun p => ∑ x ∈ B, Qf f g (shiftP (-x) p)) =
      nm (joint L β H) (fun p => ∑ y, ∑ z, ((∑ x ∈ B, f (y + x) * g (z + x) : ℝ) : ℂ) * (nn y p * nn z p)) := by
    apply nm_congr_norm
    intro p
    rw [← RCLike.norm_conj]
    congr 1
    rw [map_sum]
    have e : ∀ x, conj (Qf f g (shiftP (-x) p)) = ∑ y, ∑ z, ((f (y + x) * g (z + x) : ℝ) : ℂ) * (nn y p * nn z p) := by
      intro x
      unfold Qf
      rw [map_mul, Complex.conj_conj, Complex.conj_conj, Ps_act, Ps_act, zero_add]
      unfold Ps
      simp only [sub_neg_eq_add]
      rw [Finset.sum_mul_sum]
      exact Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by push_cast; ring
    simp only [e]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [Complex.ofReal_sum, Finset.sum_mul]
  rw [h1]
  have h2 := nm_quad (β := β) (H := H) (fun y z => ∑ x ∈ B, f (y + x) * g (z + x)) (C := κ * l2 f * √(B.card))
    (mul_nonneg (mul_nonneg hκ (l2_nonneg _)) (Real.sqrt_nonneg _)) (by
      refine (sum_kernel_sq f g hg B).trans (le_of_eq ?_)
      rw [mul_pow, mul_pow, l2_sq, Real.sq_sqrt (Nat.cast_nonneg _)]; ring)
  refine h2.trans (le_of_eq (by ring))

end quad

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section tel2
variable {L : ℕ} [NeZero L]

lemma box_tel' (Φ : Finset (Site L) → ℂ) (σ : ℕ → ℝ) (K₀ : ℕ)
    (hstep : ∀ (B B' : Finset (Site L)) (k : ℕ) (i : Fin 3), k < K₀ → B.Nonempty → 8 ^ k ≤ B.card →
      Disjoint B (B.map (Equiv.addRight ((2 ^ k) • (unit i : Site L))).toEmbedding) →
      B' = B ∪ B.map (Equiv.addRight ((2 ^ k) • (unit i : Site L))).toEmbedding →
      ‖Φ B - Φ B'‖ ≤ σ k) (K : ℕ) (hK₀ : K ≤ K₀) (hL : 2 ^ K ≤ L) :
    (boxS L fun _ => 2 ^ K).card = 8 ^ K ∧
    ‖Φ (boxS L fun _ => 1) - Φ (boxS L fun _ => 2 ^ K)‖ ≤ ∑ k ∈ Finset.range K, 3 * σ k := by
  induction K with
  | zero => simp [boxS_one]
  | succ K ih =>
    have hL' : 2 * 2 ^ K ≤ L := by rw [pow_succ] at hL; omega
    obtain ⟨c0, s⟩ := ih (by omega) (by omega)
    set M : ℕ := 2 ^ K with hM
    have hMpos : 0 < M := by positivity
    set m0 : Fin 3 → ℕ := fun _ => M with hm0
    set m1 : Fin 3 → ℕ := Function.update m0 0 (2 * m0 0) with hm1
    set m2 : Fin 3 → ℕ := Function.update m1 1 (2 * m1 1) with hm2
    set m3 : Fin 3 → ℕ := Function.update m2 2 (2 * m2 2) with hm3
    have e0 : m0 0 = M := rfl
    have e1 : m1 1 = M := by simp [hm1, hm0]
    have e2 : m2 2 = M := by simp [hm2, hm1, hm0]
    have e3 : m3 = fun _ => 2 ^ (K + 1) := by
      have : 2 ^ (K + 1) = 2 * M := by rw [hM]; ring
      rw [this]
      funext i; fin_cases i <;> simp [hm3, hm2, hm1, hm0]
    have p0 : ∀ j, 0 < m0 j := fun _ => hMpos
    have p1 : ∀ j, 0 < m1 j := by intro j; fin_cases j <;> simp [hm1, hm0, hMpos]
    have p2 : ∀ j, 0 < m2 j := by intro j; fin_cases j <;> simp [hm2, hm1, hm0, hMpos]
    obtain ⟨d1, u1⟩ := box_double (L := L) (m := m0) 0 (p0 0) (by rw [e0]; exact hL')
    obtain ⟨d2, u2⟩ := box_double (L := L) (m := m1) 1 (p1 1) (by rw [e1]; exact hL')
    obtain ⟨d3, u3⟩ := box_double (L := L) (m := m2) 2 (p2 2) (by rw [e2]; exact hL')
    rw [← hm1] at u1
    rw [← hm2] at u2
    rw [← hm3] at u3
    rw [e0] at d1 u1
    rw [e1] at d2 u2
    rw [e2] at d3 u3
    have k1 : (boxS L m1).card = 2 * (boxS L m0).card := by
      rw [u1, Finset.card_union_of_disjoint d1, Finset.card_map]; ring
    have k2 : (boxS L m2).card = 2 * (boxS L m1).card := by
      rw [u2, Finset.card_union_of_disjoint d2, Finset.card_map]; ring
    have k3 : (boxS L m3).card = 2 * (boxS L m2).card := by
      rw [u3, Finset.card_union_of_disjoint d3, Finset.card_map]; ring
    have t1 := hstep _ _ K 0 (by omega) (boxS_nonempty p0) (by rw [c0]) d1 u1
    have t2 := hstep _ _ K 1 (by omega) (boxS_nonempty p1) (by rw [k1, c0]; omega) d2 u2
    have t3 := hstep _ _ K 2 (by omega) (boxS_nonempty p2) (by rw [k2, k1, c0]; omega) d3 u3
    rw [e3] at k3 t3
    refine ⟨by rw [k3, k2, k1, c0]; ring, ?_⟩
    rw [Finset.sum_range_succ]
    have tri : ‖Φ (boxS L fun _ => 1) - Φ (boxS L fun _ => 2 ^ (K + 1))‖ ≤
        ‖Φ (boxS L fun _ => 1) - Φ (boxS L m0)‖ + ‖Φ (boxS L m0) - Φ (boxS L m1)‖ +
        ‖Φ (boxS L m1) - Φ (boxS L m2)‖ + ‖Φ (boxS L m2) - Φ (boxS L fun _ => 2 ^ (K + 1))‖ := by
      have := norm_sub_le_norm_sub_add_norm_sub (Φ (boxS L fun _ => 1)) (Φ (boxS L m0)) (Φ (boxS L fun _ => 2 ^ (K + 1)))
      have h2 := norm_sub_le_norm_sub_add_norm_sub (Φ (boxS L m0)) (Φ (boxS L m1)) (Φ (boxS L fun _ => 2 ^ (K + 1)))
      have h3 := norm_sub_le_norm_sub_add_norm_sub (Φ (boxS L m1)) (Φ (boxS L m2)) (Φ (boxS L fun _ => 2 ^ (K + 1)))
      linarith
    linarith

end tel2

section chain2
variable {L : ℕ} [NeZero L] {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P]
  {τ : Site L → Ω → Ω} {a U : Ω → ℂ}

lemma av1_step' (h : Act L P τ) (ha : BM a) (hU : BM U)
    (B B' : Finset (Site L)) (z : Site L) (hB : B.Nonempty) {X : ℝ}
    (hX : nm P (fun ω => ∑ y ∈ B, a (τ (-y) ω)) ≤ X)
    (hd : Disjoint B (B.map (Equiv.addRight z).toEmbedding)) (hB' : B' = B ∪ B.map (Equiv.addRight z).toEmbedding) :
    ‖av1 P τ a U B - av1 P τ a U B'‖ ≤ X / (2 * B.card) * nm P (fun ω => U ω - U (τ z ω)) := by
  have hcard : B'.card = 2 * B.card := by
    rw [hB', Finset.card_union_of_disjoint hd, Finset.card_map]; ring
  have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
  have hc' : (B.card : ℂ) ≠ 0 := by exact_mod_cast hB.card_pos.ne'
  have hsum : ∑ y ∈ B', cr P τ a U y = ∑ y ∈ B, cr P τ a U y + ∑ y ∈ B, cr P τ a U (y + z) := by
    rw [hB', Finset.sum_union hd, Finset.sum_map]; rfl
  have h2 : av1 P τ a U B - av1 P τ a U B' =
      (∫ ω, (∑ y ∈ B, a (τ (-y) ω)) * (U ω - U (τ z ω)) ∂P) / (2 * B.card) := by
    have hS : BM (fun ω => ∑ y ∈ B, a (τ (-y) ω)) := BM.sum _ fun y _ => ha.act h _
    have h0 := sum_cr h ha hU B 0
    simp only [add_zero, h.zero] at h0
    simp only [mul_sub]
    rw [integral_sub (hS.mul hU).integrable (hS.mul (hU.act h _)).integrable, ← h0, ← sum_cr h ha hU B z]
    unfold av1
    rw [hsum, hcard]
    push_cast
    field_simp
    ring
  rw [h2, norm_div, norm_mul, Complex.norm_natCast, Complex.norm_ofNat, div_le_iff₀ (by positivity)]
  refine (norm_int_mul_le (BM.sum _ fun y _ => ha.act h _) (hU.sub (hU.act h _))).trans ?_
  refine (mul_le_mul_of_nonneg_right hX (nm_nonneg _)).trans (le_of_eq ?_)
  field_simp

lemma nm_sum_act_le (h : Act L P τ) (ha : BM a) (B : Finset (Site L)) :
    nm P (fun ω => ∑ y ∈ B, a (τ (-y) ω)) ≤ B.card * nm P a := by
  refine (nm_sum_le B fun y _ => ha.act h _).trans (le_of_eq ?_)
  simp only [h.nm_shift _ ha]
  rw [Finset.sum_const, nsmul_eq_mul]

/-- First order multi-scale estimate where small scales are estimated by the plain `L²` norm of `a`. -/
theorem chain_split (h : Act L P τ) (ha : BM a) (hU : BM U) {α A : ℝ} (hα0 : 0 ≤ α) (hα : SqC P τ a α) (hA : nm P a ≤ A)
    (ρ : ℕ → ℝ) (K n : ℕ) (hn : n ≤ K)
    (hρ : ∀ k, k < K → ∀ i : Fin 3, nm P (fun ω => U ω - U (τ (2 ^ k • unit i) ω)) ≤ ρ k) (hL : 2 ^ K ≤ L) :
    ‖∫ ω, a ω * U ω ∂P‖ ≤ 3 / 2 * A * ∑ k ∈ Finset.range n, ρ k + 3 / 2 * α * ∑ k ∈ Finset.Ico n K, ρ k / √((8:ℝ) ^ k) +
      α * (nm P U / √((8:ℝ) ^ K)) := by
  have hA0 : 0 ≤ A := (nm_nonneg _).trans hA
  have hρ0 : ∀ k, k < K → 0 ≤ ρ k := fun k hk => (nm_nonneg _).trans (hρ k hk 0)
  obtain ⟨c, s⟩ := box_tel' (L := L) (av1 P τ a U) (fun k => if k < n then A / 2 * ρ k else α / 2 * (ρ k / √((8:ℝ) ^ k))) K
    (fun B B' k i hk hB hcard hdis hB' => by
      have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
      by_cases hkn : k < n
      · simp only [if_pos hkn]
        refine (av1_step' h ha hU B B' _ hB (nm_sum_act_le h ha B) hdis hB').trans ?_
        have e : (B.card : ℝ) * nm P a / (2 * B.card) = nm P a / 2 := by field_simp
        rw [e]
        exact mul_le_mul (by linarith) (hρ k hk i) (nm_nonneg _) (by linarith)
      · simp only [if_neg hkn]
        refine (av1_step' h ha hU B B' _ hB (hα B) hdis hB').trans ?_
        have hs : √(B.card : ℝ) * √(B.card : ℝ) = B.card := Real.mul_self_sqrt hc.le
        have hsp : 0 < √(B.card : ℝ) := Real.sqrt_pos.2 hc
        have e : α * √(B.card : ℝ) / (2 * B.card) = α / 2 / √(B.card : ℝ) := by
          rw [div_eq_div_iff (by positivity) (by positivity)]
          calc α * √(B.card : ℝ) * √(B.card : ℝ) = α * (√(B.card : ℝ) * √(B.card : ℝ)) := by ring
            _ = α / 2 * (2 * B.card) := by rw [hs]; ring
        rw [e]
        have h8 : √((8:ℝ) ^ k) ≤ √(B.card : ℝ) := Real.sqrt_le_sqrt (by exact_mod_cast hcard)
        have h8p : 0 < √((8:ℝ) ^ k) := by positivity
        calc α / 2 / √(B.card : ℝ) * nm P (fun ω => U ω - U (τ (2 ^ k • unit i) ω))
            ≤ α / 2 / √((8:ℝ) ^ k) * ρ k := by
              apply mul_le_mul _ (hρ k hk i) (nm_nonneg _) (by positivity)
              exact div_le_div_of_nonneg_left (by linarith) h8p h8
          _ = _ := by ring) K le_rfl hL
  have h1 : av1 P τ a U (boxS L fun _ => 1) = ∫ ω, a ω * U ω ∂P := by
    simp [boxS_one, av1, cr_zero h]
  have h2 := av1_le h ha hU hα (B := boxS L fun _ => 2 ^ K) (boxS_nonempty fun _ => by positivity)
  rw [c] at h2
  push_cast at h2
  rw [h1] at s
  have h3 : ∑ k ∈ Finset.range K, 3 * (if k < n then A / 2 * ρ k else α / 2 * (ρ k / √((8:ℝ) ^ k))) =
      3 / 2 * A * ∑ k ∈ Finset.range n, ρ k + 3 / 2 * α * ∑ k ∈ Finset.Ico n K, ρ k / √((8:ℝ) ^ k) := by
    rw [← Finset.sum_range_add_sum_Ico _ hn, Finset.mul_sum, Finset.mul_sum]
    congr 1
    · refine Finset.sum_congr rfl fun k hk => ?_
      rw [if_pos (Finset.mem_range.1 hk)]; ring
    · refine Finset.sum_congr rfl fun k hk => ?_
      rw [if_neg (not_lt.2 (Finset.mem_Ico.1 hk).1)]; ring
  rw [h3] at s
  have h5 := norm_le_norm_add_norm_sub' (∫ ω, a ω * U ω ∂P) (av1 P τ a U (boxS L fun _ => 2 ^ K))
  have h6 : α / √((8:ℝ) ^ K) * nm P U = α * (nm P U / √((8:ℝ) ^ K)) := by ring
  rw [h6] at h2
  linarith

end chain2

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

/-- Seminorms used for the line sums. -/
structure Sn {Ω : Type*} [MeasurableSpace Ω] (N : (Ω → ℂ) → ℝ) : Prop where
  add : ∀ {f g : Ω → ℂ}, BM f → BM g → N (fun ω => f ω + g ω) ≤ N f + N g
  congr : ∀ {f g : Ω → ℂ}, (∀ ω, ‖f ω‖ = ‖g ω‖) → N f = N g
  smul : ∀ (c : ℂ) (f : Ω → ℂ), N (fun ω => c * f ω) = ‖c‖ * N f
  zero : N (fun _ => 0) = 0

section sn
variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P]

lemma sn_nm : Sn (nm P) where
  add := fun hf hg => nm_add_le hf hg
  congr := fun h => nm_congr_norm h
  smul := fun c f => nm_const_mul c f
  zero := by simp [nm]

/-- `L¹` norm -/
noncomputable def n1 (P : Measure Ω) (f : Ω → ℂ) : ℝ := ∫ ω, ‖f ω‖ ∂P

lemma sn_n1 : Sn (n1 P) where
  add := fun {f g} hf hg => by
    unfold n1
    rw [← integral_add hf.integrable_norm hg.integrable_norm]
    exact integral_mono (hf.add hg).integrable_norm (hf.integrable_norm.add hg.integrable_norm) fun ω => norm_add_le _ _
  congr := fun h => by unfold n1; simp only [h]
  smul := fun c f => by unfold n1; simp only [norm_mul, integral_const_mul]
  zero := by simp [n1]

lemma Sn.sum {N : (Ω → ℂ) → ℝ} (h : Sn N) (n : ℕ) (F : ℕ → Ω → ℂ) (hF : ∀ i, BM (F i)) :
    N (fun ω => ∑ i ∈ Finset.range n, F i ω) ≤ ∑ i ∈ Finset.range n, N (F i) := by
  induction n with
  | zero => simp [h.zero]
  | succ n ih =>
    simp only [Finset.sum_range_succ]
    exact (h.add (BM.sum _ fun i _ => hF i) (hF n)).trans (add_le_add ih le_rfl)

end sn

/-- Abel summation of the spin increments along a line. -/
lemma line_identity (S Q : ℕ → ℂ) (hQ : Q 0 = 0) (H : ℂ) (R : ℕ) :
    S R - S 0 = ∑ j ∈ Finset.range R, ((S (j + 1) - S j) - H * ((1 / 2 : ℂ) * ((Q (j + 1) - Q j) - S j * S (j + 1) * conj (Q (j + 1) - Q j)))) +
      H / 2 * (Q R + (-1 * (S R * S (R + 1) * conj (Q R)) + ∑ j ∈ Finset.range R, (S (j + 1) * S (j + 2) - S j * S (j + 1)) * conj (Q (j + 1)))) := by
  induction R with
  | zero => simp [hQ]
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    have e : S (n + 1) - S 0 = (S (n + 1) - S n) + (S n - S 0) := by ring
    rw [e, ih, map_sub]
    ring

section line
variable {L : ℕ} [NeZero L] {β H : ℝ}

/-- deviation of the spin increment from the linear response -/
noncomputable def er (H : ℝ) (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : ℂ := dS L i p - (H:ℂ) * ww G i p

lemma bm_er (H : ℝ) (G : Site L → ℝ) (i : Fin 3) : BM (er H G i) := (bm_dS i).sub ((BM.const _).mul (bm_ww G i))

lemma dS_act (i : Fin 3) (x : Site L) (p : Angles L × Angles L) : dS L i (shiftP x p) = ss (x + unit i) p - ss x p := by
  unfold dS; rw [ss_act, ss_act, zero_add, add_comm]

lemma line_bound {N : (Angles L × Angles L → ℂ) → ℝ} (hN : Sn N) (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (R : ℕ) :
    N (fun p => ss (R • unit i) p - ss 0 p) ≤
      ∑ j ∈ Finset.range R, N (fun p => er H G i (shiftP (j • unit i) p)) +
      H / 2 * (2 * N (fun p => Ps G (R • unit i) p - Ps G 0 p) +
        ∑ j ∈ Finset.range R, (N (fun p => dS L i (shiftP ((j + 1) • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p)) +
          N (fun p => dS L i (shiftP (j • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p)))) := by
  have hA := act_shiftP (L := L) 0 H
  have hs : ∀ j : ℕ, (j • unit i : Site L) + unit i = (j + 1) • unit i := fun j => by rw [add_smul, one_smul]
  have e1 : ∀ p : Angles L × Angles L, ss (R • unit i) p - ss 0 p =
      ∑ j ∈ Finset.range R, er H G i (shiftP (j • unit i) p) +
      (H:ℂ) / 2 * ((Ps G (R • unit i) p - Ps G 0 p) + (-1 * (ss (R • unit i) p * ss ((R + 1) • unit i) p * conj (Ps G (R • unit i) p - Ps G 0 p)) +
        ∑ j ∈ Finset.range R, (ss ((j + 1) • unit i) p * ss ((j + 2) • unit i) p - ss (j • unit i) p * ss ((j + 1) • unit i) p) *
          conj (Ps G ((j + 1) • unit i) p - Ps G 0 p))) := by
    intro p
    have h := line_identity (fun j => ss (j • unit i) p) (fun j => Ps G (j • unit i) p - Ps G 0 p) (by simp) (H:ℂ) R
    simp only [zero_smul, sub_sub_sub_cancel_right] at h
    rw [h]
    congr 1
    refine Finset.sum_congr rfl fun j _ => ?_
    unfold er ww zz
    rw [dS_act, ss_act, ss_act, Ps_act, Ps_act, zero_add, add_comm (unit i) (j • unit i), hs]
  have b1 : ∀ j : ℕ, BM (fun p => er H G i (shiftP (j • unit i) p)) := fun j => (bm_er H G i).act hA _
  have b2 : ∀ x : Site L, BM (fun p => Ps G x p - Ps G 0 p) := fun x => (bm_Ps G _).sub (bm_Ps G _)
  have b3 : ∀ j : ℕ, BM (fun p => (ss ((j + 1) • unit i) p * ss ((j + 2) • unit i) p - ss (j • unit i) p * ss ((j + 1) • unit i) p) *
          conj (Ps G ((j + 1) • unit i) p - Ps G 0 p)) := fun j =>
    (((bm_ss _).mul (bm_ss _)).sub ((bm_ss _).mul (bm_ss _))).mul (b2 _).conj
  have b4 : BM (fun p => (-1:ℂ) * (ss (R • unit i) p * ss ((R + 1) • unit i) p * conj (Ps G (R • unit i) p - Ps G 0 p))) :=
    (BM.const _).mul (((bm_ss _).mul (bm_ss _)).mul (b2 _).conj)
  have b5 : ∀ (x : Site L) (y : Site L), BM (fun p => dS L i (shiftP x p) * (Ps G y p - Ps G 0 p)) := fun x y =>
    ((bm_dS i).act hA x).mul (b2 y)
  have t1 : ∀ j : ℕ, N (fun p => (ss ((j + 1) • unit i) p * ss ((j + 2) • unit i) p - ss (j • unit i) p * ss ((j + 1) • unit i) p) *
          conj (Ps G ((j + 1) • unit i) p - Ps G 0 p)) ≤
        N (fun p => dS L i (shiftP ((j + 1) • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p)) +
          N (fun p => dS L i (shiftP (j • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p)) := by
    intro j
    refine le_trans (le_of_eq ?_) (hN.add (b5 _ _) (b5 _ _))
    apply hN.congr
    intro p
    rw [dS_act, dS_act, hs, hs, ← add_mul, norm_mul, norm_mul, RCLike.norm_conj]
    congr 1
    have : ss ((j + 1) • unit i) p * ss ((j + 2) • unit i) p - ss (j • unit i) p * ss ((j + 1) • unit i) p =
        ss ((j + 1) • unit i) p * ((ss ((j + 1 + 1) • unit i) p - ss ((j + 1) • unit i) p) + (ss ((j + 1) • unit i) p - ss (j • unit i) p)) := by ring
    rw [this, norm_mul, norm_ss, one_mul]
  have t2 : N (fun p => (-1:ℂ) * (ss (R • unit i) p * ss ((R + 1) • unit i) p * conj (Ps G (R • unit i) p - Ps G 0 p))) =
      N (fun p => Ps G (R • unit i) p - Ps G 0 p) := by
    apply hN.congr
    intro p
    rw [norm_mul, norm_mul, norm_mul, norm_ss, norm_ss, RCLike.norm_conj]; simp
  simp only [e1]
  have hsum : BM (fun p => ∑ j ∈ Finset.range R, (ss ((j + 1) • unit i) p * ss ((j + 2) • unit i) p - ss (j • unit i) p * ss ((j + 1) • unit i) p) *
          conj (Ps G ((j + 1) • unit i) p - Ps G 0 p)) := BM.sum _ fun j _ => b3 j
  refine (hN.add (BM.sum _ fun j _ => b1 j) ((BM.const _).mul ((b2 _).add (b4.add hsum)))).trans ?_
  refine add_le_add (hN.sum R _ b1) ?_
  rw [hN.smul]
  have hh : ‖(H:ℂ) / 2‖ = H / 2 := by
    rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH]; norm_num
  rw [hh]
  refine mul_le_mul_of_nonneg_left ?_ (by linarith)
  refine (hN.add (b2 _) (b4.add hsum)).trans ?_
  have t3 := hN.add b4 hsum
  rw [t2] at t3
  have t4 := (hN.sum R _ b3).trans (Finset.sum_le_sum fun j _ => t1 j)
  linarith

end line

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section inc
variable {L : ℕ} [NeZero L]

/-- increment of a kernel -/
def inc (x : Site L) (u : Site L → ℝ) (y : Site L) : ℝ := u (y - x) - u y

lemma inc_unit (i : Fin 3) (u : Site L → ℝ) : inc (unit i) u = dk i u := rfl

lemma l2_inc_le (x : Site L) (u : Site L → ℝ) : l2 (inc x u) ≤ 2 * l2 u := by
  have := l2_sub_le (fun y => u (y - x)) u
  rw [l2_shift] at this
  unfold inc
  linarith

lemma l2_inc_path (i : Fin 3) (u : Site L → ℝ) (n : ℕ) : l2 (inc (n • unit i) u) ≤ n * l2 (dk i u) := by
  induction n with
  | zero => simp [inc, l2]
  | succ n ih =>
    have e : inc ((n + 1) • unit i) u = fun y => dk i u (y - n • unit i) + inc (n • unit i) u y := by
      funext y
      unfold inc dk
      have : y - (n + 1) • (unit i : Site L) = y - n • unit i - unit i := by rw [add_smul, one_smul]; abel
      rw [this]; ring
    rw [e]
    refine (l2_add_le _ _).trans ?_
    rw [l2_shift (dk i u)]
    push_cast
    linarith

lemma inc_sub (x : Site L) (u v : Site L → ℝ) : inc x (fun y => u y - v y) = fun y => inc x u y - inc x v y := by
  funext y; unfold inc; ring

/-- masses `8^{-j}` -/
noncomputable def mu (j : ℕ) : ℝ := (1 / 8 : ℝ) ^ j

lemma mu_pos (j : ℕ) : 0 < mu j := by unfold mu; positivity
lemma mu_le_one (j : ℕ) : mu j ≤ 1 := by unfold mu; exact pow_le_one₀ (by norm_num) (by norm_num)
lemma mu_succ (j : ℕ) : mu j = 8 * mu (j + 1) := by unfold mu; rw [pow_succ]; ring
lemma mu_succ_le (j : ℕ) : mu (j + 1) ≤ mu j := by rw [mu_succ j]; linarith [mu_pos (j + 1)]
lemma one_div_mu (j : ℕ) : 1 / mu j = 8 ^ j := by unfold mu; rw [one_div, ← inv_pow]; norm_num
lemma mu_anti {j k : ℕ} (h : j ≤ k) : mu k ≤ mu j := by
  unfold mu; exact pow_le_pow_of_le_one (by norm_num) (by norm_num) h

/-- Green function at scale `8^j`. -/
noncomputable def Gj (L : ℕ) [NeZero L] (j : ℕ) : Site L → ℝ := GG L (mu j)

lemma hLj {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j ≤ J) : 1 / mu j ≤ (L:ℝ) := by
  rw [one_div_mu]
  have : 8 ^ j ≤ L := (Nat.pow_le_pow_right (by norm_num) hj).trans hL
  exact_mod_cast this

/-- `√8 ^ j` -/
lemma l2_Gj {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j ≤ J) : l2 (Gj L j) ≤ 12 * √8 ^ j := by
  have h := (GG_bounds (L := L) (mu_pos j) (mu_le_one j) (hLj hL hj)).1
  apply l2_le_of_sq (by positivity)
  refine h.trans (le_of_eq ?_)
  have : (√8 ^ j) ^ 2 = (8:ℝ) ^ j := by rw [← pow_mul, mul_comm, pow_mul, Real.sq_sqrt (by norm_num)]
  rw [mul_pow, this, ← one_div_mu]; ring

lemma l2_dk_Gj {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j ≤ J) (i : Fin 3) : l2 (dk i (Gj L j)) ≤ 12 := by
  apply l2_le_of_sq (by norm_num)
  refine (dk_GG_le (mu_pos j) i).trans (((GG_bounds (L := L) (mu_pos j) (mu_le_one j) (hLj hL hj)).2).trans (by norm_num))

lemma sqrt8_sq (j : ℕ) : (√8 ^ j) ^ 2 = (8:ℝ) ^ j := by rw [← pow_mul, mul_comm, pow_mul, Real.sq_sqrt (by norm_num)]

lemma l2_dk_diff {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j + 1 ≤ J) (i : Fin 3) :
    l2 (dk i (fun x => Gj L (j + 1) x - Gj L j x)) ≤ 21 / √8 ^ j := by
  have h := dk_diff_le (L := L) (mu_pos (j + 1)) (mu_succ_le j) (mu_le_one j) (le_of_eq (mu_succ j)) (hLj hL hj) i
  apply l2_le_of_sq (by positivity)
  refine h.trans ?_
  rw [div_pow, sqrt8_sq, ← one_div_mu, div_div_eq_mul_div, div_one]
  have := mu_pos j
  nlinarith

lemma sqrt8_ge : (28/10 : ℝ) ≤ √8 := Real.le_sqrt_of_sq_le (by norm_num)
lemma sqrt8_le : √8 ≤ 3 := Real.sqrt_le_iff.2 ⟨by norm_num, by norm_num⟩

/-- increments of the Green function over a distance `R` -/
lemma l2_inc_Gj_aux {J n : ℕ} (hL : 8 ^ J ≤ L) (i : Fin 3) (R : ℕ) (k : ℕ) (hk : n + k ≤ J) :
    l2 (inc (R • unit i) (Gj L (n + k))) ≤ 24 * √8 ^ n + R * (42 / √8 ^ n) * (1 - 1 / 2 ^ k) := by
  induction k with
  | zero =>
    have h1 := l2_inc_le (R • unit i) (Gj L n)
    have h2 := l2_Gj (L := L) hL (show n ≤ J by omega)
    simp only [add_zero, pow_zero]
    linarith
  | succ k ih =>
    have ih' := ih (by omega)
    have e : inc (R • unit i) (Gj L (n + (k + 1))) =
        fun y => inc (R • unit i) (fun x => Gj L (n + k + 1) x - Gj L (n + k) x) y + inc (R • unit i) (Gj L (n + k)) y := by
      rw [inc_sub, ← add_assoc]; funext y; ring
    rw [e]
    refine (l2_add_le _ _).trans ?_
    have h1 := l2_inc_path i (fun x => Gj L (n + k + 1) x - Gj L (n + k) x) R
    have h2 := l2_dk_diff (L := L) hL (show n + k + 1 ≤ J by omega) i
    have h3 : 21 / √8 ^ (n + k) ≤ 42 / √8 ^ n * (1 / 2 ^ (k + 1)) := by
      rw [pow_add]
      have : (2:ℝ) ^ k ≤ √8 ^ k := pow_le_pow_left₀ (by norm_num) (by linarith [sqrt8_ge]) k
      have h4 : 1 / √8 ^ k ≤ 1 / 2 ^ k := one_div_le_one_div_of_le (by positivity) this
      calc 21 / (√8 ^ n * √8 ^ k) = 21 / √8 ^ n * (1 / √8 ^ k) := by field_simp
        _ ≤ 21 / √8 ^ n * (1 / 2 ^ k) := by gcongr
        _ = _ := by rw [pow_succ]; field_simp; norm_num
    have h5 : l2 (inc (R • unit i) (fun x => Gj L (n + k + 1) x - Gj L (n + k) x)) ≤ R * (42 / √8 ^ n * (1 / 2 ^ (k + 1))) :=
      h1.trans (mul_le_mul_of_nonneg_left (h2.trans h3) (Nat.cast_nonneg _))
    have h6 : (R:ℝ) * (42 / √8 ^ n) * (1 - 1 / 2 ^ (k + 1)) = R * (42 / √8 ^ n) * (1 - 1 / 2 ^ k) + R * (42 / √8 ^ n * (1 / 2 ^ (k + 1))) := by
      rw [pow_succ]; field_simp; ring
    rw [h6]
    linarith

lemma sqrt2_sq (q : ℕ) : (√2 ^ q) ^ 2 = (2:ℝ) ^ q := by rw [← pow_mul, mul_comm, pow_mul, Real.sq_sqrt (by norm_num)]

lemma l2_inc_line {J q R : ℕ} (hL : 8 ^ J ≤ L) (hq : q ≤ 3 * J) (hR : R ≤ 2 ^ q) (i : Fin 3) :
    l2 (inc (R • unit i) (Gj L J)) ≤ 90 * √2 ^ q := by
  set n := (q + 2) / 3 with hn
  have hnJ : n ≤ J := by omega
  have hJn : n + (J - n) = J := by omega
  have h := l2_inc_Gj_aux (L := L) (J := J) (n := n) hL i R (J - n) (by omega)
  rw [hJn] at h
  have h1 : √2 ^ q ≤ √8 ^ n := by
    have h8 : √8 ^ n = √2 ^ (3 * n) := by
      rw [pow_mul]; congr 1
      rw [show (8:ℝ) = (√2 ^ 3) ^ 2 by rw [sqrt2_sq]; norm_num, Real.sqrt_sq (by positivity)]
    rw [h8]
    exact pow_le_pow_right₀ (Real.one_le_sqrt.2 (by norm_num)) (by omega)
  have h2 : √8 ^ n ≤ 2 * √2 ^ q := by
    have h8 : √8 ^ n = √2 ^ (3 * n) := by
      rw [pow_mul]; congr 1
      rw [show (8:ℝ) = (√2 ^ 3) ^ 2 by rw [sqrt2_sq]; norm_num, Real.sqrt_sq (by positivity)]
    rw [h8]
    calc √2 ^ (3 * n) ≤ √2 ^ (q + 2) := pow_le_pow_right₀ (Real.one_le_sqrt.2 (by norm_num)) (by omega)
      _ = 2 * √2 ^ q := by rw [pow_add, Real.sq_sqrt (by norm_num)]; ring
  have hp : 0 < √2 ^ q := by positivity
  have h3 : (R:ℝ) * (42 / √8 ^ n) * (1 - 1 / 2 ^ (J - n)) ≤ 42 * √2 ^ q := by
    have h4 : (R:ℝ) ≤ (√2 ^ q) ^ 2 := by rw [sqrt2_sq]; exact_mod_cast hR
    have h5 : 42 / √8 ^ n ≤ 42 / √2 ^ q := div_le_div_of_nonneg_left (by norm_num) hp h1
    have h6 : (1 - 1 / 2 ^ (J - n) : ℝ) ≤ 1 := by
      have : (0:ℝ) < 1 / 2 ^ (J - n) := by positivity
      linarith
    have h7 : (0:ℝ) ≤ 1 - 1 / 2 ^ (J - n) := by
      have : (1:ℝ) / 2 ^ (J - n) ≤ 1 := by
        rw [div_le_one (by positivity)]; exact one_le_pow₀ (by norm_num)
      linarith
    calc (R:ℝ) * (42 / √8 ^ n) * (1 - 1 / 2 ^ (J - n)) ≤ (√2 ^ q) ^ 2 * (42 / √2 ^ q) * 1 := by gcongr
      _ = 42 * √2 ^ q := by field_simp
  linarith

end inc

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section lineest
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma Ps_sub_zero (G : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) : Ps G x p - Ps G 0 p = Ps (inc x G) 0 p := by
  have h := Ps_trans G 0 x p
  rw [zero_add] at h
  rw [h, Ps_sub]; rfl

lemma zz_act (G : Site L → ℝ) (i : Fin 3) (x : Site L) (p : Angles L × Angles L) : zz G i (shiftP x p) = Ps (dk i G) x p := by
  unfold zz
  rw [Ps_act, Ps_act, zero_add, add_comm, Ps_trans, Ps_sub]; rfl

lemma zz_eq (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : zz G i p = Ps (dk i G) 0 p := Ps_sub_zero G (unit i) p

lemma norm_ww_le (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : ‖ww G i p‖ ≤ ‖zz G i p‖ := by
  unfold ww
  rw [norm_mul]
  have h1 : ‖zz G i p - ss 0 p * ss (unit i) p * conj (zz G i p)‖ ≤ ‖zz G i p‖ + ‖zz G i p‖ := by
    refine (norm_sub_le _ _).trans (add_le_add le_rfl (le_of_eq ?_))
    rw [norm_mul, norm_mul, norm_ss, norm_ss, RCLike.norm_conj]; ring
  have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
  rw [h2]; linarith

lemma norm_dS_le2 (i : Fin 3) (p : Angles L × Angles L) : ‖dS L i p‖ ≤ 2 := by
  unfold dS
  refine (norm_sub_le _ _).trans ?_
  rw [norm_ss, norm_ss]; norm_num

lemma norm_dS_le (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) :
    ‖dS L i p‖ ≤ ‖er H G i p‖ + H * ‖zz G i p‖ := by
  have h1 : dS L i p = er H G i p + (H:ℂ) * ww G i p := by unfold er; ring
  rw [h1]
  refine (norm_add_le _ _).trans (add_le_add le_rfl ?_)
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH]
  exact mul_le_mul_of_nonneg_left (norm_ww_le G i p) hH

lemma nm_er_act (G : Site L → ℝ) (i : Fin 3) (x : Site L) :
    nm (joint L β H) (fun p => er H G i (shiftP x p)) = nm (joint L β H) (er H G i) :=
  (act_shiftP (L := L) β H).nm_shift x (bm_er H G i)

lemma nm_dS_act (i : Fin 3) (x : Site L) :
    nm (joint L β H) (fun p => dS L i (shiftP x p)) = nm (joint L β H) (dS L i) :=
  (act_shiftP (L := L) β H).nm_shift x (bm_dS i)

/-- `L²` bound of the product of a spin increment with an increment of the linear field. -/
lemma nm_dQ (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (x x' : Site L) {E Z b s : ℝ}
    (hE : nm (joint L β H) (er H G i) ≤ E) (hZ : l2 (dk i G) ≤ Z) (hb : l2 (inc x' G) ≤ b) (hs : 0 ≤ s)
    (hs2 : 6 * E + 2 * H ^ 2 * Z ^ 2 ≤ s ^ 2) :
    nm (joint L β H) (fun p => dS L i (shiftP x p) * (Ps G x' p - Ps G 0 p)) ≤ s * b := by
  have hA := act_shiftP (L := L) β H
  have hb0 : 0 ≤ b := (l2_nonneg _).trans hb
  have hZ0 : 0 ≤ Z := (l2_nonneg _).trans hZ
  have hE0 : 0 ≤ E := (nm_nonneg _).trans hE
  have bQ : BM (fun p : Angles L × Angles L => Ps G x' p - Ps G 0 p) := (bm_Ps G _).sub (bm_Ps G _)
  have bd := (bm_dS (L := L) i).act hA x
  have be := (bm_er H G i).act hA x
  have bz := (bm_zz G i).act hA x
  have bQQ : BM (fun p : Angles L × Angles L => (Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)) := bQ.mul bQ
  have bzQ := bz.mul bQ
  have n1 : nm (joint L β H) (fun p => (Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)) ≤ √2 * (b * b) := by
    simp only [Ps_sub_zero]
    refine (nm_Ps_mul (β := β) (H := H) (inc x' G) (inc x' G) 0 0).trans ?_
    have := l2_nonneg (inc x' G)
    gcongr
  have n2 : nm (joint L β H) (fun p => zz G i (shiftP x p) * (Ps G x' p - Ps G 0 p)) ≤ √2 * (Z * b) := by
    simp only [Ps_sub_zero, zz_act]
    refine (nm_Ps_mul (β := β) (H := H) (dk i G) (inc x' G) x 0).trans ?_
    have := l2_nonneg (inc x' G)
    have := l2_nonneg (dk i G)
    gcongr
  apply nm_le_of_sq (mul_nonneg hs hb0)
  have hpt : ∀ p : Angles L × Angles L, ‖dS L i (shiftP x p) * (Ps G x' p - Ps G 0 p)‖ ^ 2 ≤
      4 * (‖er H G i (shiftP x p)‖ * ‖(Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)‖) +
        H ^ 2 * ‖zz G i (shiftP x p) * (Ps G x' p - Ps G 0 p)‖ ^ 2 := by
    intro p
    have h1 := norm_dS_le2 i (shiftP x p)
    have h2 := norm_dS_le hH G i (shiftP x p)
    simp only [norm_mul]
    have h3 := norm_nonneg (dS L i (shiftP x p))
    have h4 := norm_nonneg (er H G i (shiftP x p))
    have h5 := norm_nonneg (zz G i (shiftP x p))
    have h6 := norm_nonneg (Ps G x' p - Ps G 0 p)
    generalize ‖dS L i (shiftP x p)‖ = D at *
    generalize ‖er H G i (shiftP x p)‖ = e at *
    generalize ‖zz G i (shiftP x p)‖ = z at *
    generalize ‖Ps G x' p - Ps G 0 p‖ = q at *
    have k1 : D ^ 2 ≤ 4 * e + (H * z) ^ 2 := by nlinarith [sq_nonneg (D - H * z), mul_nonneg hH h5]
    calc (D * q) ^ 2 = D ^ 2 * q ^ 2 := by ring
      _ ≤ (4 * e + (H * z) ^ 2) * q ^ 2 := mul_le_mul_of_nonneg_right k1 (sq_nonneg _)
      _ = _ := by ring
  have i1 : Integrable (fun p => 4 * (‖er H G i (shiftP x p)‖ * ‖(Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)‖)) (joint L β H) :=
    (be.memLp.integrable_mul bQQ.memLp).const_mul 4
  have i2 : Integrable (fun p => H ^ 2 * ‖zz G i (shiftP x p) * (Ps G x' p - Ps G 0 p)‖ ^ 2) (joint L β H) := bzQ.integrable_sq.const_mul _
  refine (integral_mono (bd.mul bQ).integrable_sq (i1.add i2) hpt).trans ?_
  have e1 : ∫ p, ((fun p => 4 * (‖er H G i (shiftP x p)‖ * ‖(Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)‖)) +
      (fun p => H ^ 2 * ‖zz G i (shiftP x p) * (Ps G x' p - Ps G 0 p)‖ ^ 2)) p ∂joint L β H =
      4 * ∫ p, ‖er H G i (shiftP x p)‖ * ‖(Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)‖ ∂joint L β H +
      H ^ 2 * nm (joint L β H) (fun p => zz G i (shiftP x p) * (Ps G x' p - Ps G 0 p)) ^ 2 := by
    rw [integral_add' i1 i2, integral_const_mul, integral_const_mul, nm_sq]
  rw [e1]
  have m1 := int_norm_mul_le (P := joint L β H) be bQQ
  rw [nm_er_act] at m1
  have hr2 : √2 ≤ 3 / 2 := Real.sqrt_le_iff.2 ⟨by norm_num, by norm_num⟩
  have hr0 : 0 ≤ √2 := Real.sqrt_nonneg _
  have hr22 : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have m2 : ∫ p, ‖er H G i (shiftP x p)‖ * ‖(Ps G x' p - Ps G 0 p) * (Ps G x' p - Ps G 0 p)‖ ∂joint L β H ≤ E * (3 / 2 * (b * b)) := by
    refine m1.trans (mul_le_mul hE (n1.trans ?_) (nm_nonneg _) hE0)
    exact mul_le_mul_of_nonneg_right hr2 (mul_nonneg hb0 hb0)
  have m3 : nm (joint L β H) (fun p => zz G i (shiftP x p) * (Ps G x' p - Ps G 0 p)) ^ 2 ≤ 2 * (Z * b) ^ 2 := by
    calc _ ≤ (√2 * (Z * b)) ^ 2 := pow_le_pow_left₀ (nm_nonneg _) n2 2
      _ = _ := by rw [mul_pow, hr22]
  have m4 := mul_le_mul_of_nonneg_left m3 (sq_nonneg H)
  calc _ ≤ 4 * (E * (3 / 2 * (b * b))) + H ^ 2 * (2 * (Z * b) ^ 2) := add_le_add (by linarith) m4
    _ = (6 * E + 2 * H ^ 2 * Z ^ 2) * b ^ 2 := by ring
    _ ≤ s ^ 2 * b ^ 2 := mul_le_mul_of_nonneg_right hs2 (sq_nonneg _)
    _ = (s * b) ^ 2 := by ring

/-- `L²` estimate of spin increments along a line -/
lemma line_l2 (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (R : ℕ) {E Z b s : ℝ}
    (hE : nm (joint L β H) (er H G i) ≤ E) (hZ : l2 (dk i G) ≤ Z) (hb : ∀ j ≤ R, l2 (inc (j • unit i) G) ≤ b) (hs : 0 ≤ s)
    (hs2 : 6 * E + 2 * H ^ 2 * Z ^ 2 ≤ s ^ 2) :
    nm (joint L β H) (fun p => ss (R • unit i) p - ss 0 p) ≤ R * E + H * (b + R * (s * b)) := by
  refine (line_bound (sn_nm (P := joint L β H)) hH G i R).trans ?_
  have h1 : ∑ j ∈ Finset.range R, nm (joint L β H) (fun p => er H G i (shiftP (j • unit i) p)) ≤ R * E := by
    simp only [nm_er_act, Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    exact mul_le_mul_of_nonneg_left hE (Nat.cast_nonneg _)
  have h2 : nm (joint L β H) (fun p => Ps G (R • unit i) p - Ps G 0 p) ≤ b := by
    simp only [Ps_sub_zero]
    exact (nm_Ps_l2 _ _).trans (hb R le_rfl)
  have h3 : ∑ j ∈ Finset.range R, (nm (joint L β H) (fun p => dS L i (shiftP ((j + 1) • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p)) +
          nm (joint L β H) (fun p => dS L i (shiftP (j • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p))) ≤ ∑ j ∈ Finset.range R, 2 * (s * b) := by
    refine Finset.sum_le_sum fun j hj => ?_
    have hj' : j + 1 ≤ R := Finset.mem_range.1 hj
    have k1 := nm_dQ (β := β) hH G i ((j + 1) • unit i) ((j + 1) • unit i) hE hZ (hb _ hj') hs hs2
    have k2 := nm_dQ (β := β) hH G i (j • unit i) ((j + 1) • unit i) hE hZ (hb _ hj') hs hs2
    linarith
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h3
  have h4 := mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_left h2 (show (0:ℝ) ≤ 2 by norm_num)) h3) (show 0 ≤ H / 2 by linarith)
  refine (add_le_add h1 h4).trans (le_of_eq (by ring))

/-- `L¹` estimate of spin increments along a line -/
lemma line_l1 (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (R : ℕ) {E b d : ℝ}
    (hE : nm (joint L β H) (er H G i) ≤ E) (hb : ∀ j ≤ R, l2 (inc (j • unit i) G) ≤ b) (hd : nm (joint L β H) (dS L i) ≤ d) :
    n1 (joint L β H) (fun p => ss (R • unit i) p - ss 0 p) ≤ R * E + H * (b + R * (d * b)) := by
  have hA := act_shiftP (L := L) β H
  have hd0 : 0 ≤ d := (nm_nonneg _).trans hd
  refine (line_bound (sn_n1 (P := joint L β H)) hH G i R).trans ?_
  have h1 : ∑ j ∈ Finset.range R, n1 (joint L β H) (fun p => er H G i (shiftP (j • unit i) p)) ≤ R * E := by
    calc _ ≤ ∑ j ∈ Finset.range R, E := Finset.sum_le_sum fun j _ => by
          refine (int_norm_le_nm ((bm_er H G i).act hA _)).trans ?_
          rw [nm_er_act]; exact hE
      _ = _ := by rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  have bQ : ∀ x : Site L, BM (fun p : Angles L × Angles L => Ps G x p - Ps G 0 p) := fun x => (bm_Ps G _).sub (bm_Ps G _)
  have hQ : ∀ j ≤ R, nm (joint L β H) (fun p => Ps G (j • unit i) p - Ps G 0 p) ≤ b := by
    intro j hj
    simp only [Ps_sub_zero]
    exact (nm_Ps_l2 _ _).trans (hb j hj)
  have h2 : n1 (joint L β H) (fun p => Ps G (R • unit i) p - Ps G 0 p) ≤ b := (int_norm_le_nm (bQ _)).trans (hQ R le_rfl)
  have k : ∀ (x : Site L) (j : ℕ), j ≤ R → n1 (joint L β H) (fun p => dS L i (shiftP x p) * (Ps G (j • unit i) p - Ps G 0 p)) ≤ d * b := by
    intro x j hj
    unfold n1
    simp only [norm_mul]
    refine (int_norm_mul_le ((bm_dS i).act hA x) (bQ _)).trans ?_
    rw [nm_dS_act]
    exact mul_le_mul hd (hQ j hj) (nm_nonneg _) hd0
  have h3 : ∑ j ∈ Finset.range R, (n1 (joint L β H) (fun p => dS L i (shiftP ((j + 1) • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p)) +
          n1 (joint L β H) (fun p => dS L i (shiftP (j • unit i) p) * (Ps G ((j + 1) • unit i) p - Ps G 0 p))) ≤ ∑ j ∈ Finset.range R, 2 * (d * b) := by
    refine Finset.sum_le_sum fun j hj => ?_
    have hj' : j + 1 ≤ R := Finset.mem_range.1 hj
    have k1 := k ((j + 1) • unit i) (j + 1) hj'
    have k2 := k (j • unit i) (j + 1) hj'
    linarith
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h3
  have h4 := mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_left h2 (show (0:ℝ) ≤ 2 by norm_num)) h3) (show 0 ≤ H / 2 by linarith)
  refine (add_le_add h1 h4).trans (le_of_eq (by ring))

end lineest

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section sums

lemma x_pos : 0 < √2 := by positivity
lemma x_sq : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
lemma x_ge : (7 / 5 : ℝ) ≤ √2 := Real.le_sqrt_of_sq_le (by norm_num)
lemma x_le : √2 ≤ 3 / 2 := Real.sqrt_le_iff.2 ⟨by norm_num, by norm_num⟩

lemma sqrt8_pow (k : ℕ) : √((8:ℝ) ^ k) = √2 ^ (3 * k) := by
  rw [sqrt_eight_pow, pow_mul]
  congr 1
  rw [pow_succ, x_sq]

lemma sqrt8_pow' (k : ℕ) : √8 ^ k = √2 ^ (3 * k) := by
  rw [← sqrt8_pow]
  rw [← Real.sqrt_sq (show 0 ≤ √8 ^ k by positivity), sqrt8_sq]

lemma g1 (n : ℕ) : ∑ k ∈ Finset.range n, √2 ^ (2 * k) ≤ √2 ^ (2 * n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have : √2 ^ (2 * (n + 1)) = 2 * √2 ^ (2 * n) := by rw [mul_add, pow_add, mul_one, x_sq]; ring
    rw [this]; linarith

lemma g3 (n : ℕ) : ∑ k ∈ Finset.range n, √2 ^ (3 * k) ≤ √2 ^ (3 * n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have h1 : √2 ^ (3 * (n + 1)) = 2 * √2 * √2 ^ (3 * n) := by rw [mul_add, pow_add, mul_one, pow_succ √2 2, x_sq]; ring
    have h2 : 0 < √2 ^ (3 * n) := by positivity
    rw [h1]; nlinarith [x_ge]

lemma g4 (n K : ℕ) (h : n ≤ K) : ∑ k ∈ Finset.Ico n K, (1 / √2) ^ k ≤ 4 * (1 / √2) ^ n := by
  have h0 : (1 / √2) ≤ 3 / 4 := by
    rw [div_le_iff₀ x_pos]; linarith [x_ge]
  have h1 : 0 < 1 / √2 := by positivity
  have key : ∀ K, n ≤ K → ∑ k ∈ Finset.Ico n K, (1 / √2) ^ k ≤ 4 * (1 / √2) ^ n - 4 * (1 / √2) ^ K := by
    intro K hK
    induction K, hK using Nat.le_induction with
    | base => simp
    | succ K hK ih =>
      rw [Finset.sum_Ico_succ_top hK, pow_succ (1 / √2) K]
      have h2 : 0 < (1 / √2) ^ K := by positivity
      nlinarith
  have := key K h
  have h2 : 0 < (1 / √2) ^ K := by positivity
  linarith

lemma g5 (n K : ℕ) (h : n ≤ K) : ∑ k ∈ Finset.Ico n K, (1 / √2) ^ (2 * k) ≤ 2 * (1 / √2) ^ (2 * n) := by
  have h0 : (1 / √2) ^ 2 = 1 / 2 := by rw [div_pow, x_sq]; norm_num
  have key : ∀ K, n ≤ K → ∑ k ∈ Finset.Ico n K, (1 / √2) ^ (2 * k) ≤ 2 * (1 / √2) ^ (2 * n) - 2 * (1 / √2) ^ (2 * K) := by
    intro K hK
    induction K, hK using Nat.le_induction with
    | base => simp
    | succ K hK ih =>
      rw [Finset.sum_Ico_succ_top hK, mul_add 2 K 1, pow_add (1 / √2) (2 * K), mul_one, h0]
      linarith
  have := key K h
  have h2 : 0 < (1 / √2) ^ (2 * K) := by positivity
  linarith

/-- bound for the spin increment at distance `2^k` -/
noncomputable def Wb (E H s : ℝ) (k : ℕ) : ℝ := E * √2 ^ (2 * k) + 90 * H * √2 ^ k + 90 * H * s * √2 ^ (3 * k)

lemma sum_W_low {E H s : ℝ} (hE : 0 ≤ E) (hH : 0 ≤ H) (hs : 0 ≤ s) (n : ℕ) :
    ∑ k ∈ Finset.range n, Wb E H s k ≤ E * √2 ^ (2 * n) + 270 * H * √2 ^ n + 90 * H * s * √2 ^ (3 * n) := by
  unfold Wb
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum]
  have a1 := mul_le_mul_of_nonneg_left (g1 n) hE
  have a2 := mul_le_mul_of_nonneg_left (geom2_le n) (show 0 ≤ 90 * H by positivity)
  have a3 := mul_le_mul_of_nonneg_left (g3 n) (show 0 ≤ 90 * H * s by positivity)
  linarith

lemma sum_W_high {E H s : ℝ} (hE : 0 ≤ E) (hH : 0 ≤ H) (hs : 0 ≤ s) (n K : ℕ) (hn : n ≤ K) :
    ∑ k ∈ Finset.Ico n K, Wb E H s k / √((8:ℝ) ^ k) ≤ 4 * E * (1 / √2) ^ n + 180 * H * (1 / √2) ^ (2 * n) + 90 * H * s * K := by
  have e : ∀ k, Wb E H s k / √((8:ℝ) ^ k) = E * (1 / √2) ^ k + 90 * H * (1 / √2) ^ (2 * k) + 90 * H * s := by
    intro k
    unfold Wb
    rw [sqrt8_pow]
    have h1 : √2 ^ (3 * k) = √2 ^ (2 * k) * √2 ^ k := by rw [← pow_add]; congr 1; ring
    have h2 : (1 / √2) ^ k = 1 / √2 ^ k := by rw [div_pow, one_pow]
    have h3 : (1 / √2) ^ (2 * k) = 1 / √2 ^ (2 * k) := by rw [div_pow, one_pow]
    rw [h1, h2, h3]
    have p1 : √2 ^ k ≠ 0 := by positivity
    have p2 : √2 ^ (2 * k) ≠ 0 := by positivity
    field_simp
  simp only [e]
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul, Nat.card_Ico]
  have a1 := mul_le_mul_of_nonneg_left (g4 n K hn) hE
  have a2 := mul_le_mul_of_nonneg_left (g5 n K hn) (show 0 ≤ 90 * H by positivity)
  have a3 : ((K - n : ℕ) : ℝ) * (90 * H * s) ≤ K * (90 * H * s) := by
    apply mul_le_mul_of_nonneg_right _ (by positivity)
    exact_mod_cast Nat.sub_le K n
  linarith

/-- the combination occurring at scale `j` -/
lemma scale_bound {E H s : ℝ} (hE : 0 ≤ E) (hH : 0 ≤ H) (hs : 0 ≤ s) (j J : ℕ) (hj : j ≤ J) :
    3 / 2 * (720 / √8 ^ j) * ∑ k ∈ Finset.range (2 * j), 2 * Wb E H s k +
      3 / 2 * (240 * √8 ^ j) * ∑ k ∈ Finset.Ico (2 * j) (3 * J), 2 * Wb E H s k / √((8:ℝ) ^ k) ≤
    5040 * E * √2 ^ j + 712800 * H * (1 / √2) ^ j + 194400 * H * s * (1 + J) * √2 ^ (3 * j) := by
  have h1 := sum_W_low hE hH hs (2 * j)
  have h2 := sum_W_high hE hH hs (2 * j) (3 * J) (by omega)
  have e1 : ∑ k ∈ Finset.range (2 * j), 2 * Wb E H s k = 2 * ∑ k ∈ Finset.range (2 * j), Wb E H s k := (Finset.mul_sum _ _ _).symm
  have e2 : ∑ k ∈ Finset.Ico (2 * j) (3 * J), 2 * Wb E H s k / √((8:ℝ) ^ k) = 2 * ∑ k ∈ Finset.Ico (2 * j) (3 * J), Wb E H s k / √((8:ℝ) ^ k) := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => by ring
  rw [e1, e2, sqrt8_pow']
  set y := √2 ^ j with hy
  have hy0 : 0 < y := by positivity
  have p3 : √2 ^ (3 * j) = y ^ 3 := by rw [hy, ← pow_mul, mul_comm]
  have p4 : √2 ^ (2 * (2 * j)) = y ^ 4 := by rw [hy, ← pow_mul]; congr 1; ring
  have p2 : √2 ^ (2 * j) = y ^ 2 := by rw [hy, ← pow_mul, mul_comm]
  have p6 : √2 ^ (3 * (2 * j)) = y ^ 6 := by rw [hy, ← pow_mul]; congr 1; ring
  have q1 : (1 / √2) ^ j = 1 / y := by rw [hy, div_pow, one_pow]
  have q2 : (1 / √2) ^ (2 * j) = 1 / y ^ 2 := by rw [hy, div_pow, one_pow, ← pow_mul, mul_comm]
  have q4 : (1 / √2) ^ (2 * (2 * j)) = 1 / y ^ 4 := by rw [hy, div_pow, one_pow, ← pow_mul]; congr 2; ring
  rw [p4, p2, p6] at h1
  rw [q2, q4] at h2
  rw [p3, q1]
  push_cast at h2
  have m1 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 3 / 2 * (720 / y ^ 3) * 2 by positivity)
  have m2 := mul_le_mul_of_nonneg_left h2 (show 0 ≤ 3 / 2 * (240 * y ^ 3) * 2 by positivity)
  have r1 : 3 / 2 * (720 / y ^ 3) * 2 * (E * y ^ 4 + 270 * H * y ^ 2 + 90 * H * s * y ^ 6) =
      2160 * E * y + 583200 * H * (1 / y) + 194400 * H * s * y ^ 3 := by field_simp; ring
  have r2 : 3 / 2 * (240 * y ^ 3) * 2 * (4 * E * (1 / y ^ 2) + 180 * H * (1 / y ^ 4) + 90 * H * s * (3 * J)) =
      2880 * E * y + 129600 * H * (1 / y) + 194400 * H * s * J * y ^ 3 := by field_simp; ring
  rw [r1] at m1
  rw [r2] at m2
  linarith

end sums

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section Tbound
variable {L : ℕ} [NeZero L] {β H : ℝ}

/-- square of the spin at the origin -/
noncomputable def VV (p : Angles L × Angles L) : ℂ := ss 0 p * ss 0 p

lemma bm_VV : BM (VV (L := L)) := (bm_ss 0).mul (bm_ss 0)

lemma nm_VV : nm (joint L β H) (VV (L := L)) = 1 := by
  have : nm (joint L β H) (VV (L := L)) = nm (joint L β H) (fun _ => (1:ℂ)) := by
    apply nm_congr_norm; intro p; unfold VV; rw [norm_mul, norm_ss]; simp
  rw [this]; simp [nm]

lemma nm_VV_inc (x : Site L) :
    nm (joint L β H) (fun p => VV p - VV (shiftP x p)) ≤ 2 * nm (joint L β H) (fun p => ss x p - ss 0 p) := by
  have hA := act_shiftP (L := L) β H
  apply nm_mono (by norm_num) (bm_VV.sub (bm_VV.act hA x)) ((bm_ss _).sub (bm_ss _))
  intro p
  unfold VV
  rw [ss_act, zero_add]
  have : ss 0 p * ss 0 p - ss x p * ss x p = (ss 0 p + ss x p) * (ss 0 p - ss x p) := by ring
  rw [this, norm_mul, norm_sub_rev (ss 0 p) (ss x p)]
  refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
  refine (norm_add_le _ _).trans ?_
  rw [norm_ss, norm_ss]; norm_num

lemma Qf_tel (f g : Site L → ℝ) (p : Angles L × Angles L) :
    Qf g g p - Qf f f p = Qf (fun y => g y - f y) (fun y => g y + f y) p := by
  unfold Qf
  rw [← Ps_sub, ← Ps_add, map_sub, map_add]; ring

lemma x_le' : √2 ≤ 10 / 7 := Real.sqrt_le_iff.2 ⟨by norm_num, by norm_num⟩

lemma dk_sub (i : Fin 3) (u v : Site L → ℝ) : (fun y => dk i u y - dk i v y) = dk i (fun x => u x - v x) := by
  funext y; unfold dk; ring

lemma pow_two_three (J : ℕ) : (2:ℕ) ^ (3 * J) = 8 ^ J := by rw [pow_mul]; norm_num

lemma T_scale {J : ℕ} (hL : 8 ^ J ≤ L) {E s : ℝ} (hE : 0 ≤ E) (hH : 0 ≤ H) (hs : 0 ≤ s)
    (hW : ∀ k, k < 3 * J → ∀ i : Fin 3, nm (joint L β H) (fun p => ss (2 ^ k • unit i) p - ss 0 p) ≤ Wb E H s k)
    (i : Fin 3) (j : ℕ) (hj : j + 1 ≤ J) :
    ‖∫ p, (Qf (dk i (Gj L (j + 1))) (dk i (Gj L (j + 1))) p - Qf (dk i (Gj L j)) (dk i (Gj L j)) p) * VV p ∂joint L β H‖ ≤
      5040 * E * √2 ^ j + 712800 * H * (1 / √2) ^ j + 194400 * H * s * (1 + J) * √2 ^ (3 * j) +
        240 * √2 ^ (3 * j) * (1 / √2 ^ (9 * J)) := by
  have hA := act_shiftP (L := L) β H
  simp only [Qf_tel]
  set f : Site L → ℝ := fun y => dk i (Gj L (j + 1)) y - dk i (Gj L j) y with hf
  set g : Site L → ℝ := fun y => dk i (Gj L (j + 1)) y + dk i (Gj L j) y with hg
  have hf2 : l2 f ≤ 21 / √8 ^ j := by rw [hf, dk_sub]; exact l2_dk_diff hL hj i
  have hg2 : l2 g ≤ 24 := by
    refine (l2_add_le _ _).trans ?_
    have h1 := l2_dk_Gj (L := L) hL hj i
    have h2 := l2_dk_Gj (L := L) hL (show j ≤ J by omega) i
    linarith
  have hop : Op g (8 ^ (j + 1)) := by
    have h1 : Op (dk i (Gj L (j + 1))) ((8:ℝ) ^ (j + 1) / 2) := by
      have := op_dk_GG (L := L) (mu_pos (j + 1)) i
      have e : 1 / (2 * mu (j + 1)) = (8:ℝ) ^ (j + 1) / 2 := by rw [← one_div_mu]; field_simp
      rwa [e] at this
    have h2 : Op (dk i (Gj L j)) ((8:ℝ) ^ (j + 1) / 2) := by
      have := op_dk_GG (L := L) (mu_pos j) i
      have e : 1 / (2 * mu j) = (8:ℝ) ^ j / 2 := by rw [← one_div_mu]; field_simp
      rw [e] at this
      refine this.mono (by positivity) ?_
      rw [pow_succ]
      have : (0:ℝ) < 8 ^ j := by positivity
      linarith
    have := h1.add h2
    have e : 2 * ((8:ℝ) ^ (j + 1) / 2) = 8 ^ (j + 1) := by ring
    rwa [e] at this
  have h8p : 0 < √8 ^ j := by positivity
  have hα : SqC (joint L β H) (fun z p => shiftP z p) (Qf f g) (240 * √8 ^ j) := by
    intro B
    refine (sqc_Qf (β := β) (H := H) f g (by positivity) hop B).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (Real.sqrt_nonneg _)
    have h88 : (8:ℝ) ^ (j + 1) = 8 * (√8 ^ j * √8 ^ j) := by rw [← sq, sqrt8_sq, pow_succ]; ring
    calc √2 * (8 ^ (j + 1) * l2 f) ≤ 10 / 7 * (8 ^ (j + 1) * (21 / √8 ^ j)) := by
          have := l2_nonneg f
          have := x_le'
          gcongr
      _ = 240 * √8 ^ j := by rw [h88]; field_simp; norm_num
  have hAn : nm (joint L β H) (Qf f g) ≤ 720 / √8 ^ j := by
    refine (nm_Qf (β := β) (H := H) f g).trans ?_
    calc √2 * (l2 f * l2 g) ≤ 10 / 7 * (21 / √8 ^ j * 24) := by
          have := l2_nonneg f
          have := l2_nonneg g
          have := x_le'
          gcongr
      _ = 720 / √8 ^ j := by ring
  have hc := chain_split hA (bm_Qf f g) bm_VV (α := 240 * √8 ^ j) (A := 720 / √8 ^ j) (by positivity) hα hAn
    (fun k => 2 * Wb E H s k) (3 * J) (2 * j) (by omega)
    (fun k hk i => (nm_VV_inc _).trans (mul_le_mul_of_nonneg_left (hW k hk i) (by norm_num)))
    (by rw [pow_two_three]; exact hL)
  have hsb := scale_bound hE hH hs j J (by omega)
  rw [nm_VV] at hc
  have e : 240 * √8 ^ j * (1 / √((8:ℝ) ^ (3 * J))) = 240 * √2 ^ (3 * j) * (1 / √2 ^ (9 * J)) := by
    rw [sqrt8_pow, sqrt8_pow']; congr 3; ring
  rw [e] at hc
  linarith

lemma T_scale0 {J : ℕ} (hL : 8 ^ J ≤ L) {E s : ℝ} (hE : 0 ≤ E) (hH : 0 ≤ H) (hs : 0 ≤ s)
    (hW : ∀ k, k < 3 * J → ∀ i : Fin 3, nm (joint L β H) (fun p => ss (2 ^ k • unit i) p - ss 0 p) ≤ Wb E H s k)
    (i : Fin 3) :
    ‖∫ p, Qf (dk i (Gj L 0)) (dk i (Gj L 0)) p * VV p ∂joint L β H‖ ≤
      108 * E + 4860 * H + 7290 * H * s * J + 9 * (1 / √2 ^ (9 * J)) := by
  have hA := act_shiftP (L := L) β H
  set f : Site L → ℝ := dk i (Gj L 0) with hf
  have hf2 : l2 f ≤ 12 := l2_dk_Gj hL (Nat.zero_le _) i
  have hop : Op f (1 / 2) := by
    have := op_dk_GG (L := L) (mu_pos 0) i
    have e : 1 / (2 * mu 0) = (1 / 2 : ℝ) := by simp [mu]
    rwa [e] at this
  have hα : SqC (joint L β H) (fun z p => shiftP z p) (Qf f f) 9 := by
    intro B
    refine (sqc_Qf (β := β) (H := H) f f (by norm_num) hop B).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (Real.sqrt_nonneg _)
    have := l2_nonneg f
    have := x_le'
    calc √2 * (1 / 2 * l2 f) ≤ 10 / 7 * (1 / 2 * 12) := by gcongr
      _ ≤ 9 := by norm_num
  have hc := chain_split hA (bm_Qf f f) bm_VV (α := 9) (A := nm (joint L β H) (Qf f f)) (by norm_num) hα le_rfl
    (fun k => 2 * Wb E H s k) (3 * J) 0 (by omega)
    (fun k hk i => (nm_VV_inc _).trans (mul_le_mul_of_nonneg_left (hW k hk i) (by norm_num)))
    (by rw [pow_two_three]; exact hL)
  have h2 := sum_W_high hE hH hs 0 (3 * J) (by omega)
  have e2 : ∑ k ∈ Finset.Ico 0 (3 * J), 2 * Wb E H s k / √((8:ℝ) ^ k) = 2 * ∑ k ∈ Finset.Ico 0 (3 * J), Wb E H s k / √((8:ℝ) ^ k) := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => by ring
  rw [nm_VV, e2, Finset.sum_range_zero, sqrt8_pow, show 3 * (3 * J) = 9 * J by ring] at hc
  push_cast at h2
  simp only [mul_zero, pow_zero, mul_one] at h2 hc
  linarith

/-- The multi-scale bound of the anomalous term. -/
theorem T_bound {J : ℕ} (hL : 8 ^ J ≤ L) {E s d : ℝ} (hE : 0 ≤ E) (hH : 0 ≤ H) (hs : 0 ≤ s)
    (hW : ∀ k, k < 3 * J → ∀ i : Fin 3, nm (joint L β H) (fun p => ss (2 ^ k • unit i) p - ss 0 p) ≤ Wb E H s k)
    (hd : ∀ i : Fin 3, nm (joint L β H) (dS L i) ≤ d) (i : Fin 3) :
    ‖∫ p, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) ∂joint L β H‖ ≤
      206 * d + 15300 * E * √2 ^ J + 2900000 * H + 210000 * H * s * (1 + J) * √2 ^ (3 * J) + 250 * (1 / √2 ^ (6 * J)) := by
  have hd0 : 0 ≤ d := (nm_nonneg _).trans (hd 0)
  set F : ℕ → Angles L × Angles L → ℂ := fun j => Qf (dk i (Gj L j)) (dk i (Gj L j)) with hF
  have bF : ∀ j, BM (F j) := fun j => bm_Qf _ _
  have e1 : ∀ p : Angles L × Angles L, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) =
      (F 0 p * VV p + ∑ j ∈ Finset.range J, (F (j + 1) p - F j p) * VV p) + F J p * (ss 0 p * dS L i p) := by
    intro p
    have h1 : ∑ j ∈ Finset.range J, (F (j + 1) p - F j p) * VV p = (F J p - F 0 p) * VV p := by
      rw [← Finset.sum_mul, Finset.sum_range_sub (fun j => F j p)]
    rw [h1, zz_eq]
    simp only [hF, Qf, VV, dS]
    ring
  simp only [e1]
  have b1 : BM (fun p => F 0 p * VV p) := (bF 0).mul bm_VV
  have b2 : ∀ j, BM (fun p => (F (j + 1) p - F j p) * VV p) := fun j => ((bF _).sub (bF _)).mul bm_VV
  have b3 : BM (fun p => F J p * (ss 0 p * dS L i p)) := (bF J).mul ((bm_ss 0).mul (bm_dS i))
  rw [integral_add (b1.add (BM.sum _ fun j _ => b2 j)).integrable b3.integrable,
    integral_add b1.integrable (BM.sum _ fun j _ => b2 j).integrable, integral_finsetSum _ fun j _ => (b2 j).integrable]
  have k0 := T_scale0 (β := β) hL hE hH hs hW i
  have k1 : ‖∑ j ∈ Finset.range J, ∫ p, (F (j + 1) p - F j p) * VV p ∂joint L β H‖ ≤
      15120 * E * √2 ^ J + 2851200 * H + 194400 * H * s * (1 + J) * √2 ^ (3 * J) + 240 * √2 ^ (3 * J) * (1 / √2 ^ (9 * J)) := by
    refine (norm_sum_le _ _).trans ((Finset.sum_le_sum fun j hj =>
      T_scale (β := β) hL hE hH hs hW i j (Finset.mem_range.1 hj)).trans ?_)
    rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum,
      ← Finset.sum_mul, ← Finset.mul_sum]
    have a1 := mul_le_mul_of_nonneg_left (geom2_le J) (show 0 ≤ 5040 * E by positivity)
    have a2 := mul_le_mul_of_nonneg_left (g4 0 J (Nat.zero_le _)) (show 0 ≤ 712800 * H by positivity)
    have a3 := mul_le_mul_of_nonneg_left (g3 J) (show 0 ≤ 194400 * H * s * (1 + J) by positivity)
    have a4 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (g3 J) (show (0:ℝ) ≤ 240 by norm_num)) (show 0 ≤ 1 / √2 ^ (9 * J) by positivity)
    rw [Nat.Ico_zero_eq_range, pow_zero, mul_one] at a2
    linarith
  have k2 : ‖∫ p, F J p * (ss 0 p * dS L i p) ∂joint L β H‖ ≤ 206 * d := by
    refine (norm_int_mul_le (bF J) ((bm_ss 0).mul (bm_dS i))).trans ?_
    have h1 : nm (joint L β H) (F J) ≤ 206 := by
      refine (nm_Qf (β := β) (H := H) _ _).trans ?_
      have h2 := l2_dk_Gj (L := L) hL le_rfl i
      have h3 := l2_nonneg (dk i (Gj L J))
      calc √2 * (l2 (dk i (Gj L J)) * l2 (dk i (Gj L J))) ≤ 10 / 7 * (12 * 12) := by
            have := x_le'
            gcongr
        _ ≤ 206 := by norm_num
    have h2 : nm (joint L β H) (fun p => ss 0 p * dS L i p) = nm (joint L β H) (dS L i) := by
      apply nm_congr_norm; intro p; rw [norm_mul, norm_ss, one_mul]
    rw [h2]
    exact mul_le_mul h1 (hd i) (nm_nonneg _) (by norm_num)
  have t1 := norm_add_le (∫ p, F 0 p * VV p ∂joint L β H + ∑ j ∈ Finset.range J, ∫ p, (F (j + 1) p - F j p) * VV p ∂joint L β H)
    (∫ p, F J p * (ss 0 p * dS L i p) ∂joint L β H)
  have t2 := norm_add_le (∫ p, F 0 p * VV p ∂joint L β H) (∑ j ∈ Finset.range J, ∫ p, (F (j + 1) p - F j p) * VV p ∂joint L β H)
  -- final comparison of constants
  have hy1 : 1 ≤ √2 ^ J := one_le_pow₀ (by linarith [x_ge])
  have hy3 : 1 ≤ √2 ^ (3 * J) := one_le_pow₀ (by linarith [x_ge])
  have c1 : E ≤ E * √2 ^ J := le_mul_of_one_le_right hE hy1
  have c2 : H * s * J ≤ H * s * (1 + J) * √2 ^ (3 * J) := by
    have : H * s * J ≤ H * s * (1 + J) := by
      apply mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    exact this.trans (le_mul_of_one_le_right (by positivity) hy3)
  have c3 : √2 ^ (3 * J) * (1 / √2 ^ (9 * J)) = 1 / √2 ^ (6 * J) := by
    rw [show 9 * J = 3 * J + 6 * J by ring, pow_add]; field_simp
  have c4 : 1 / √2 ^ (9 * J) ≤ 1 / √2 ^ (6 * J) :=
    one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ (by linarith [x_ge]) (by omega))
  have c5 : 240 * √2 ^ (3 * J) * (1 / √2 ^ (9 * J)) = 240 * (1 / √2 ^ (6 * J)) := by rw [mul_assoc, c3]
  rw [c5] at k1
  have c6 : 7290 * H * s * J = 7290 * (H * s * J) := by ring
  rw [c6] at k0
  have c7 : 0 < 1 / √2 ^ (6 * J) := by positivity
  have c8 : 0 ≤ H * s * (1 + J) * √2 ^ (3 * J) := by positivity
  nlinarith

end Tbound

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section Dineq
variable {L : ℕ} [NeZero L] {β H : ℝ}

/-- total deviation from linear response -/
noncomputable def Er (L : ℕ) [NeZero L] (β H : ℝ) (G : Site L → ℝ) : ℝ := √(∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂joint L β H)

lemma Er_nonneg (G : Site L → ℝ) : 0 ≤ Er L β H G := Real.sqrt_nonneg _
lemma Er_sq (G : Site L → ℝ) : Er L β H G ^ 2 = ∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂joint L β H :=
  Real.sq_sqrt (Finset.sum_nonneg fun i _ => integral_nonneg fun p => sq_nonneg _)

lemma nm_er_le (G : Site L → ℝ) (i : Fin 3) : nm (joint L β H) (er H G i) ≤ Er L β H G := by
  apply nm_le_of_sq (Er_nonneg G)
  rw [Er_sq]
  exact Finset.single_le_sum (f := fun i : Fin 3 => ∫ p, ‖er H G i p‖ ^ 2 ∂joint L β H)
    (fun i _ => integral_nonneg fun p => sq_nonneg _) (Finset.mem_univ i)

lemma sum_dk_GG {m : ℝ} (hm : 0 < m) : ∑ i : Fin 3, ∑ y, dk i (GG L m) y ^ 2 ≤ GG L m 0 := by
  have h1 := green_energy (GG_spec (L := L) hm)
  simp only [sum_dk_sq]
  have h3 : 0 ≤ m ^ 2 * ∑ x, GG L m x ^ 2 := mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun x _ => sq_nonneg _)
  linarith

/-- trial energy with the Green function at scale `8^j` -/
lemma trial_Gj {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j ≤ J) {ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) :
    ∑ i : Fin 3, (1 - cc L β H (unit i)) - H * (∫ p, Real.cos (p.1 0 - p.2 0) ∂joint L β H) ≤
      -(H ^ 2 / 4) * Gj L j 0 + (H ^ 4 / 2 * 144 * (144 * 8 ^ j) + 18 * H ^ 5 * (144 * 8 ^ j) ^ 2) +
        ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) := by
  have hv := variational (L := L) hβ hH h0 h1 ((measurable_Wf (Gj L j)).const_mul H)
  have ht := trial_value hH (Gj L j)
  have hs : ∑ i : Fin 3, ∑ y, (Gj L j y - Gj L j (y - unit i)) ^ 2 ≤ Gj L j 0 := by
    refine le_trans (le_of_eq ?_) (sum_dk_GG (L := L) (mu_pos j))
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun y _ => ?_
    unfold dk Gj; ring
  obtain ⟨hb1, hb2⟩ := GG_bounds (L := L) (mu_pos j) (mu_le_one j) (hLj hL hj)
  have hb0 : 0 ≤ Gj L j 0 := GG_zero_nonneg (mu_pos j)
  have hb1' : ∑ x, Gj L j x ^ 2 ≤ 144 * 8 ^ j := by
    refine hb1.trans (le_of_eq ?_); rw [← one_div_mu]; ring
  have hb1n : 0 ≤ ∑ x, Gj L j x ^ 2 := Finset.sum_nonneg fun x _ => sq_nonneg _
  have hb2' : |Gj L j 0| ≤ 144 := by rw [abs_of_nonneg hb0]; exact hb2
  have k1 : H ^ 4 / 2 * |Gj L j 0| * ∑ y, Gj L j y ^ 2 ≤ H ^ 4 / 2 * 144 * (144 * 8 ^ j) := by gcongr
  have k2 : 18 * H ^ 5 * (∑ y, Gj L j y ^ 2) ^ 2 ≤ 18 * H ^ 5 * (144 * 8 ^ j) ^ 2 := by gcongr
  have k3 := mul_le_mul_of_nonneg_left hs (show 0 ≤ H ^ 2 / 4 by positivity)
  linarith

/-- differences of Green functions at the origin -/
lemma Gj_zero_diff {J j : ℕ} (hL : 8 ^ J ≤ L) (k : ℕ) (hk : j + k ≤ J) :
    Gj L (j + k) 0 - Gj L j 0 ≤ 468 * mu j - 467 * mu (j + k) := by
  induction k with
  | zero => simp only [add_zero, sub_self]; linarith [mu_pos j]
  | succ k ih =>
    have h1 := ih (by omega)
    have h2 := GG_zero_diff_le (L := L) (mu_pos (j + k + 1)) (mu_succ_le (j + k)) (mu_le_one _) (le_of_eq (mu_succ (j + k)))
      (hLj hL (by omega))
    have h3 := mu_succ (j + k)
    have h4 := mu_pos (j + k + 1)
    have e : j + (k + 1) = j + k + 1 := by ring
    rw [e]
    unfold Gj at *
    linarith

/-- Basic inequality for the deviation `E`. -/
theorem dev_ineq {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j ≤ J) {ε : ℝ} (hβ : 0 < β) (hH : 0 ≤ H) (h0 : 0 < ε) (h1 : ε ≤ 1) {TT : ℝ}
    (hT : ∀ i : Fin 3, ‖∫ p, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) ∂joint L β H‖ ≤ TT) :
    1 / 2 * Er L β H (Gj L J) ^ 2 ≤ H ^ 2 / 4 * (468 * mu j) + 12 * H * (mu J ^ 2 * √8 ^ J) + 3 / 4 * H ^ 2 * TT +
      (H ^ 4 / 2 * 144 * (144 * 8 ^ j) + 18 * H ^ 5 * (144 * 8 ^ j) ^ 2) + ((6 + H) * ε + Real.log (2 * Real.pi / ε) / β) := by
  have hc := comparison (L := L) (β := β) (H := H) (G := Gj L J) (GG_eq (mu_pos J))
  have ht := trial_Gj (L := L) hL hj hβ hH h0 h1
  rw [Er_sq]
  have e1 : ∀ i : Fin 3, ∫ p, ‖er H (Gj L J) i p‖ ^ 2 ∂joint L β H = ∫ p, ‖dS L i p - (H:ℂ) * ww (Gj L J) i p‖ ^ 2 ∂joint L β H := fun i => rfl
  simp only [e1]
  rw [hc]
  -- the mass term
  have a1 : (∫ p, conj (Ps (Gj L J) 0 p) * ss 0 p ∂joint L β H).re ≤ 12 * √8 ^ J := by
    refine (Complex.re_le_norm _).trans ?_
    refine (norm_int_mul_le (bm_Ps _ 0).conj (bm_ss 0)).trans ?_
    have h2 : nm (joint L β H) (ss (L := L) 0) = 1 := by
      have : nm (joint L β H) (ss (L := L) 0) = nm (joint L β H) (fun _ => (1:ℂ)) := by
        apply nm_congr_norm; intro p; rw [norm_ss]; simp
      rw [this]; simp [nm]
    have h3 : nm (joint L β H) (fun p => conj (Ps (Gj L J) 0 p)) ≤ 12 * √8 ^ J := by
      have : nm (joint L β H) (fun p => conj (Ps (Gj L J) 0 p)) = nm (joint L β H) (Ps (Gj L J) 0) := by
        apply nm_congr_norm; intro p; rw [RCLike.norm_conj]
      rw [this]
      exact (nm_Ps_l2 _ _).trans (l2_Gj hL le_rfl)
    rw [h2, mul_one]; exact h3
  -- the quadratic term
  have a2 : ∑ i : Fin 3, ∫ p, ‖zz (Gj L J) i p‖ ^ 2 ∂joint L β H ≤ Gj L J 0 := by
    refine le_trans (Finset.sum_le_sum fun i _ => ?_) (sum_dk_GG (L := L) (mu_pos J))
    simp only [zz_eq]
    rw [← nm_sq, ← l2_sq]
    exact pow_le_pow_left₀ (nm_nonneg _) (nm_Ps_l2 _ _) 2
  have a3 : -(∑ i : Fin 3, ∫ p, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) ∂joint L β H).re ≤ 3 * TT := by
    refine (neg_le_abs _).trans ((Complex.abs_re_le_norm _).trans ((norm_sum_le _ _).trans ((Finset.sum_le_sum fun i _ => hT i).trans ?_)))
    simp
  have a4 := Gj_zero_diff (L := L) (J := J) (j := j) hL (J - j) (by omega)
  rw [show j + (J - j) = J by omega] at a4
  have a5 := mu_pos J
  have m1 := mul_le_mul_of_nonneg_left a1 (show 0 ≤ H * mu J ^ 2 by positivity)
  have m2 := mul_le_mul_of_nonneg_left a2 (show 0 ≤ H ^ 2 / 4 by positivity)
  have m3 := mul_le_mul_of_nonneg_left a3 (show 0 ≤ H ^ 2 / 4 by positivity)
  have m4 := mul_le_mul_of_nonneg_left (show Gj L J 0 - Gj L j 0 ≤ 468 * mu j by linarith) (show 0 ≤ H ^ 2 / 4 by positivity)
  linarith

/-- increments at dyadic distances -/
lemma W_bound {J : ℕ} (hL : 8 ^ J ≤ L) (hH : 0 ≤ H) {s : ℝ} (hs : 0 ≤ s)
    (hs2 : 6 * Er L β H (Gj L J) + 288 * H ^ 2 ≤ s ^ 2) (k : ℕ) (hk : k < 3 * J) (i : Fin 3) :
    nm (joint L β H) (fun p => ss (2 ^ k • unit i) p - ss 0 p) ≤ Wb (Er L β H (Gj L J)) H s k := by
  have h := line_l2 (β := β) hH (Gj L J) i (2 ^ k) (nm_er_le _ i) (l2_dk_Gj hL le_rfl i)
    (fun j hj => l2_inc_line (L := L) hL (by omega) hj i) hs (by nlinarith)
  refine h.trans (le_of_eq ?_)
  unfold Wb
  have e2 : (((2 ^ k : ℕ) : ℝ)) = √2 ^ (2 * k) := by push_cast; rw [pow_mul, x_sq]
  have e3 : √2 ^ (3 * k) = √2 ^ (2 * k) * √2 ^ k := by rw [← pow_add]; congr 1; ring
  rw [e2, e3]; ring

end Dineq

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section arith

lemma quad_le_exp (t : ℕ) : (1 + 4 * (t:ℝ)) ^ 2 ≤ 22 * 2 ^ t := by
  rcases Nat.lt_or_ge t 3 with h | h
  · interval_cases t <;> norm_num
  · induction t, h using Nat.le_induction with
    | base => norm_num
    | succ n hn ih =>
      have h3 : (3:ℝ) ≤ n := by exact_mod_cast hn
      rw [pow_succ (2:ℝ) n]
      push_cast
      nlinarith

lemma real_t4 {H w E : ℝ} (hw1 : 1 ≤ w) (hH : 0 < H) (h1 : H * w ^ 9 ≤ 1) :
    H ^ 2 * E * w ^ 2 * 11475 ≤ E ^ 2 / 16 + 526702500 * H ^ 3 := by
  have hw0 : 0 < w := by linarith
  have k1 : H ^ 4 * w ^ 4 ≤ H ^ 3 := by
    have : w ^ 4 ≤ w ^ 9 := pow_le_pow_right₀ hw1 (by norm_num)
    calc H ^ 4 * w ^ 4 ≤ H ^ 4 * w ^ 9 := by gcongr
      _ = H ^ 3 * (H * w ^ 9) := by ring
      _ ≤ H ^ 3 * 1 := by gcongr
      _ = H ^ 3 := by ring
  have k2 : (E / 4 - 22950 * (H ^ 2 * w ^ 2)) ^ 2 = E ^ 2 / 16 - H ^ 2 * E * w ^ 2 * 11475 + 526702500 * (H ^ 4 * w ^ 4) := by ring
  have k3 := sq_nonneg (E / 4 - 22950 * (H ^ 2 * w ^ 2))
  linarith

lemma real_t5 {H w E s c : ℝ} (hw1 : 1 ≤ w) (hH : 0 < H) (h1 : H * w ^ 9 ≤ 1) (h2 : 1 ≤ 512 * (H * w ^ 9)) (hc0 : 0 ≤ c)
    (hqe : c ^ 2 ≤ 22 * w) (hs2 : s ^ 2 = 6 * E + 288 * H ^ 2) :
    H ^ 3 * s * c * w ^ 6 * 157500 ≤ E ^ 2 / 16 + 2300000000 * H ^ 3 := by
  have hw0 : 0 < w := by linarith
  have H2 : 0 < H ^ 2 := by positivity
  have H3 : 0 < H ^ 3 := by positivity
  have k1 : H ^ 3 * s * c * w ^ 6 ≤ 500 * (c ^ 2 * H ^ 5 * w ^ 17) + H / (2000 * w ^ 5) * s ^ 2 := by
    have k2 : H / (2000 * w ^ 5) * s ^ 2 - H ^ 3 * s * c * w ^ 6 + 500 * (c ^ 2 * H ^ 5 * w ^ 17) =
        H / (2000 * w ^ 5) * (s - 1000 * (c * H ^ 2 * w ^ 11)) ^ 2 := by
      field_simp; ring
    have k3 : 0 ≤ H / (2000 * w ^ 5) * (s - 1000 * (c * H ^ 2 * w ^ 11)) ^ 2 := by positivity
    linarith
  have k4 : c ^ 2 * H ^ 5 * w ^ 17 ≤ 22 * H ^ 3 := by
    calc c ^ 2 * H ^ 5 * w ^ 17 ≤ (22 * w) * H ^ 5 * w ^ 17 := by gcongr
      _ = 22 * H ^ 3 * (H * w ^ 9) ^ 2 := by ring
      _ ≤ 22 * H ^ 3 * 1 ^ 2 := by gcongr
      _ = 22 * H ^ 3 := by ring
  have k7 : H / (2000 * w ^ 5) * s ^ 2 = 0.003 * (H / w ^ 5 * E) + 0.144 * (H / w ^ 5 * H ^ 2) := by rw [hs2]; field_simp; ring
  rw [k7] at k1
  have hr0 : 0 < H / w ^ 5 := by positivity
  have k5 : (H / w ^ 5) ^ 2 ≤ 512 * H ^ 3 := by
    rw [div_pow, ← pow_mul, div_le_iff₀ (by positivity)]
    calc H ^ 2 = H ^ 2 * 1 := by ring
      _ ≤ H ^ 2 * (512 * (H * w ^ 9)) := by gcongr
      _ = 512 * H ^ 3 * w ^ 9 := by ring
      _ ≤ 512 * H ^ 3 * w ^ (5 * 2) := by
          apply mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hw1 (by norm_num)) (by positivity)
  have k6 : H / w ^ 5 ≤ H := div_le_self hH.le (one_le_pow₀ hw1)
  generalize H / w ^ 5 = r at *
  have k8 : r * H ^ 2 ≤ H ^ 3 := by
    calc r * H ^ 2 ≤ H * H ^ 2 := by gcongr
      _ = H ^ 3 := by ring
  have k9 : (E / 4 - 945 * r) ^ 2 = E ^ 2 / 16 - 472.5 * (r * E) + 893025 * r ^ 2 := by ring
  have k10 := sq_nonneg (E / 4 - 945 * r)
  linarith

lemma real_D {H w E s δ : ℝ} {t : ℕ} (hw : w = 2 ^ t) (hH : 0 < H) (h1 : H * w ^ 9 ≤ 1) (h2 : 1 ≤ 512 * (H * w ^ 9)) (hE : 0 ≤ E)
    (hs : 0 ≤ s) (hs2 : s ^ 2 = 6 * E + 288 * H ^ 2) (hδ : δ ≤ H ^ 3)
    (h : 1 / 2 * E ^ 2 ≤ H ^ 2 / 4 * (468 * (1 / w ^ 9)) + 12 * H * (1 / w ^ 18) +
      3 / 4 * H ^ 2 * (206 * (25 * H) + 15300 * E * w ^ 2 + 2900000 * H + 210000 * H * s * (1 + 4 * t) * w ^ 6 + 250 * (1 / w ^ 12)) +
      (H ^ 4 / 2 * 144 * (144 * w ^ 9) + 18 * H ^ 5 * (144 * w ^ 9) ^ 2) + δ) :
    E ^ 2 ≤ 2 * 10 ^ 10 * H ^ 3 := by
  have hw1 : 1 ≤ w := by rw [hw]; exact one_le_pow₀ (by norm_num)
  have hw0 : 0 < w := by linarith
  have hqe := quad_le_exp t
  rw [← hw] at hqe
  have t4 := real_t4 (E := E) hw1 hH h1
  have t5 := real_t5 (E := E) hw1 hH h1 h2 (show 0 ≤ 1 + 4 * (t:ℝ) by positivity) hqe hs2
  have hq0 : 0 < 1 / w ^ 9 := by positivity
  have hq1 : 1 / w ^ 9 ≤ 512 * H := by
    rw [div_le_iff₀ (by positivity)]; linarith
  have e18 : 1 / w ^ 18 = (1 / w ^ 9) ^ 2 := by rw [div_pow, one_pow, ← pow_mul]
  have e12 : 1 / w ^ 12 ≤ 1 / w ^ 9 := one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ hw1 (by norm_num))
  rw [e18] at h
  have H2 : 0 < H ^ 2 := by positivity
  have H3 : 0 < H ^ 3 := by positivity
  have t7 : H ^ 4 * w ^ 9 ≤ H ^ 3 := by
    calc H ^ 4 * w ^ 9 = H ^ 3 * (H * w ^ 9) := by ring
      _ ≤ H ^ 3 * 1 := by gcongr
      _ = H ^ 3 := by ring
  have t8 : H ^ 5 * w ^ 18 ≤ H ^ 3 := by
    calc H ^ 5 * w ^ 18 = H ^ 3 * (H * w ^ 9) ^ 2 := by ring
      _ ≤ H ^ 3 * 1 ^ 2 := by gcongr
      _ = H ^ 3 := by ring
  have t6 : H ^ 2 * (1 / w ^ 12) ≤ 512 * H ^ 3 := by
    calc H ^ 2 * (1 / w ^ 12) ≤ H ^ 2 * (512 * H) := mul_le_mul_of_nonneg_left (e12.trans hq1) H2.le
      _ = 512 * H ^ 3 := by ring
  generalize 1 / w ^ 9 = q at *
  have t1 : H ^ 2 / 4 * (468 * q) ≤ 59904 * H ^ 3 := by
    calc H ^ 2 / 4 * (468 * q) ≤ H ^ 2 / 4 * (468 * (512 * H)) := by gcongr
      _ = 59904 * H ^ 3 := by ring
  have t2 : 12 * H * q ^ 2 ≤ 3145728 * H ^ 3 := by
    calc 12 * H * q ^ 2 ≤ 12 * H * (512 * H) ^ 2 := by gcongr
      _ = 3145728 * H ^ 3 := by ring
  have e1 : 3 / 4 * H ^ 2 * (206 * (25 * H) + 15300 * E * w ^ 2 + 2900000 * H + 210000 * H * s * (1 + 4 * t) * w ^ 6 + 250 * (1 / w ^ 12)) =
      2178862.5 * H ^ 3 + H ^ 2 * E * w ^ 2 * 11475 + H ^ 3 * s * (1 + 4 * t) * w ^ 6 * 157500 + 187.5 * (H ^ 2 * (1 / w ^ 12)) := by ring
  have e2 : H ^ 4 / 2 * 144 * (144 * w ^ 9) + 18 * H ^ 5 * (144 * w ^ 9) ^ 2 = 10368 * (H ^ 4 * w ^ 9) + 373248 * (H ^ 5 * w ^ 18) := by ring
  rw [e1, e2] at h
  linarith

end arith

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section change
variable {L : ℕ} [NeZero L] {β H : ℝ}

lemma l2_dk_tel {J n : ℕ} (hL : 8 ^ J ≤ L) (i : Fin 3) (k : ℕ) (hk : n + k ≤ J) :
    l2 (dk i (fun x => Gj L (n + k) x - Gj L n x)) ≤ 42 / √8 ^ n * (1 - 1 / 2 ^ k) := by
  induction k with
  | zero =>
    have e : dk i (fun x => Gj L (n + 0) x - Gj L n x) = fun _ => 0 := by funext y; simp [dk]
    rw [e]; simp [l2]
  | succ k ih =>
    have ih' := ih (by omega)
    have e : dk i (fun x => Gj L (n + (k + 1)) x - Gj L n x) =
        fun y => dk i (fun x => Gj L (n + k + 1) x - Gj L (n + k) x) y + dk i (fun x => Gj L (n + k) x - Gj L n x) y := by
      funext y; unfold dk; rw [← add_assoc]; ring
    rw [e]
    refine (l2_add_le _ _).trans ?_
    have h2 := l2_dk_diff (L := L) hL (show n + k + 1 ≤ J by omega) i
    have h3 : 21 / √8 ^ (n + k) ≤ 42 / √8 ^ n * (1 / 2 ^ (k + 1)) := by
      rw [pow_add]
      have : (2:ℝ) ^ k ≤ √8 ^ k := pow_le_pow_left₀ (by norm_num) (by linarith [sqrt8_ge]) k
      have h4 : 1 / √8 ^ k ≤ 1 / 2 ^ k := one_div_le_one_div_of_le (by positivity) this
      calc 21 / (√8 ^ n * √8 ^ k) = 21 / √8 ^ n * (1 / √8 ^ k) := by field_simp
        _ ≤ 21 / √8 ^ n * (1 / 2 ^ k) := by gcongr
        _ = _ := by rw [pow_succ]; field_simp; norm_num
    have h6 : 42 / √8 ^ n * (1 - 1 / 2 ^ (k + 1)) = 42 / √8 ^ n * (1 - 1 / 2 ^ k) + (42 / √8 ^ n * (1 / 2 ^ (k + 1))) := by
      rw [pow_succ]; field_simp; ring
    rw [h6]
    linarith

lemma nm_er_change (hH : 0 ≤ H) (G G' : Site L → ℝ) (i : Fin 3) :
    nm (joint L β H) (er H G' i) ≤ nm (joint L β H) (er H G i) + H * l2 (dk i (fun x => G x - G' x)) := by
  have e : ∀ p : Angles L × Angles L, er H G' i p = er H G i p + (H:ℂ) * (ww G i p - ww G' i p) := by
    intro p; unfold er; ring
  have h1 : nm (joint L β H) (er H G' i) = nm (joint L β H) (fun p => er H G i p + (H:ℂ) * (ww G i p - ww G' i p)) := by
    congr 1; funext p; exact e p
  rw [h1]
  have bw : BM (fun p => ww G i p - ww G' i p) := (bm_ww G i).sub (bm_ww G' i)
  refine (nm_add_le (bm_er H G i) ((BM.const _).mul bw)).trans (add_le_add le_rfl ?_)
  rw [nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH]
  refine mul_le_mul_of_nonneg_left ?_ hH
  refine le_trans ?_ (nm_Ps_l2 (β := β) (H := H) (dk i (fun x => G x - G' x)) 0)
  have h2 := nm_mono (P := joint L β H) (c := 1) (by norm_num) bw (bm_Ps (dk i (fun x => G x - G' x)) 0) (fun p => by
    rw [← dk_sub, ← Ps_sub, ← zz_eq, ← zz_eq, one_mul]
    have e2 : ww G i p - ww G' i p = (1 / 2 : ℂ) * ((zz G i p - zz G' i p) - ss 0 p * ss (unit i) p * conj (zz G i p - zz G' i p)) := by
      unfold ww; rw [map_sub]; ring
    rw [e2, norm_mul]
    have h3 : ‖(zz G i p - zz G' i p) - ss 0 p * ss (unit i) p * conj (zz G i p - zz G' i p)‖ ≤ ‖zz G i p - zz G' i p‖ + ‖zz G i p - zz G' i p‖ := by
      refine (norm_sub_le _ _).trans (add_le_add le_rfl (le_of_eq ?_))
      rw [norm_mul, norm_mul, norm_ss, norm_ss, RCLike.norm_conj]; ring
    have h4 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
    rw [h4]; linarith)
  rwa [one_mul] at h2

end change

section conv
variable (t : ℕ)

lemma cv_mu3 : mu (3 * t) = 1 / ((2:ℝ) ^ t) ^ 9 := by
  unfold mu; rw [one_div_pow, ← pow_mul, show (8:ℝ) = 2 ^ 3 by norm_num, ← pow_mul]; congr 2; ring

lemma cv_8 : (8:ℝ) ^ (3 * t) = ((2:ℝ) ^ t) ^ 9 := by
  rw [← pow_mul, show (8:ℝ) = 2 ^ 3 by norm_num, ← pow_mul]; congr 1; ring

lemma cv_x2 : √2 ^ (4 * t) = ((2:ℝ) ^ t) ^ 2 := by
  rw [show 4 * t = 2 * (2 * t) by ring, pow_mul, x_sq, ← pow_mul]; congr 1; ring

lemma cv_x6 : √2 ^ (3 * (4 * t)) = ((2:ℝ) ^ t) ^ 6 := by
  rw [show 3 * (4 * t) = 2 * (6 * t) by ring, pow_mul, x_sq, ← pow_mul]; congr 1; ring

lemma cv_x12 : √2 ^ (6 * (4 * t)) = ((2:ℝ) ^ t) ^ 12 := by
  rw [show 6 * (4 * t) = 2 * (12 * t) by ring, pow_mul, x_sq, ← pow_mul]; congr 1; ring

lemma cv_mass : mu (4 * t) ^ 2 * √8 ^ (4 * t) = 1 / ((2:ℝ) ^ t) ^ 18 := by
  have h1 : mu (4 * t) = 1 / ((2:ℝ) ^ t) ^ 12 := by
    unfold mu; rw [one_div_pow, ← pow_mul, show (8:ℝ) = 2 ^ 3 by norm_num, ← pow_mul]; congr 2; ring
  rw [h1, sqrt8_pow', cv_x6]
  field_simp

end conv

section main

/-- The deviation from the linear response is of order `H^3` in mean square. -/
theorem dev_bound {H : ℝ} (hH : 0 < H) (hH1 : H ≤ 1) {t : ℕ} (h1 : H * ((2:ℝ) ^ t) ^ 9 ≤ 1) (h2 : 1 ≤ 512 * (H * ((2:ℝ) ^ t) ^ 9)) :
    ∃ β₀ : ℝ, 0 < β₀ ∧ ∃ L₀ : ℕ, 8 ^ (4 * t) ≤ L₀ ∧ ∀ β : ℝ, β₀ ≤ β → ∀ (L : ℕ) [NeZero L], L₀ ≤ L →
      Er L β H (Gj L (4 * t)) ^ 2 ≤ 2 * 10 ^ 10 * H ^ 3 ∧ ∀ i : Fin 3, nm (joint L β H) (dS L i) ≤ 25 * H := by
  obtain ⟨β₁, hβ₁, L₁, hloc⟩ := local_order hH hH1
  set ε : ℝ := H ^ 3 / 16 with hε
  have H3 : 0 < H ^ 3 := by positivity
  have hH31 : H ^ 3 ≤ 1 := pow_le_one₀ hH.le hH1
  have hε0 : 0 < ε := by positivity
  have hε1 : ε ≤ 1 := by rw [hε]; linarith
  set ℓ := Real.log (2 * Real.pi / ε) with hℓ
  have hℓ0 : 0 < ℓ := by
    apply Real.log_pos
    rw [one_lt_div hε0]
    linarith [Real.pi_gt_three]
  refine ⟨max β₁ (2 * ℓ / H ^ 3), lt_max_of_lt_left hβ₁, max L₁ (8 ^ (4 * t)), le_max_right _ _, fun β hβ L _ hL => ?_⟩
  have hL1 : L₁ ≤ L := (le_max_left _ _).trans hL
  have hL2 : 8 ^ (4 * t) ≤ L := (le_max_right _ _).trans hL
  have hββ : β₁ ≤ β := (le_max_left _ _).trans hβ
  have hββ2 : 2 * ℓ / H ^ 3 ≤ β := (le_max_right _ _).trans hβ
  have hβ0 : 0 < β := lt_of_lt_of_le hβ₁ hββ
  have hS := hloc β hββ L hL1
  have hd : ∀ i : Fin 3, nm (joint L β H) (dS L i) ≤ 25 * H := by
    intro i
    apply nm_le_of_sq (by positivity)
    rw [int_dS_sq]
    have h3 : 1 - cc L β H (unit i) ≤ ∑ i : Fin 3, (1 - cc L β H (unit i)) := by
      refine Finset.single_le_sum (f := fun i => 1 - cc L β H (unit i)) (fun j _ => ?_) (Finset.mem_univ i)
      have h4 := int_dS_sq (β := β) (H := H) (L := L) j
      have h5 : 0 ≤ ∫ p, ‖dS L j p‖ ^ 2 ∂joint L β H := integral_nonneg fun p => sq_nonneg _
      linarith
    nlinarith
  refine ⟨?_, hd⟩
  set E := Er L β H (Gj L (4 * t)) with hE
  have hE0 : 0 ≤ E := Er_nonneg _
  set s := √(6 * E + 288 * H ^ 2) with hs
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hs2 : s ^ 2 = 6 * E + 288 * H ^ 2 := Real.sq_sqrt (by positivity)
  have hW := W_bound (L := L) (β := β) hL2 hH.le hs0 (le_of_eq hs2.symm)
  have hT := T_bound (L := L) (β := β) hL2 hE0 hH.le hs0 hW hd
  have hD := dev_ineq (L := L) (β := β) (J := 4 * t) (j := 3 * t) hL2 (by omega) hβ0 hH.le hε0 hε1 hT
  have hδ : (6 + H) * ε + ℓ / β ≤ H ^ 3 := by
    have a1 : (6 + H) * ε ≤ 7 * (H ^ 3 / 16) := by rw [hε]; exact mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    have a2 : ℓ / β ≤ H ^ 3 / 2 := by
      rw [div_le_iff₀ hβ0]
      rw [div_le_iff₀ H3] at hββ2
      linarith
    linarith
  rw [cv_mu3, cv_mass, cv_x2, cv_x6, cv_x12, cv_8] at hD
  push_cast at hD
  exact real_D (w := 2 ^ t) rfl hH h1 h2 hE0 hs0 hs2 hδ hD

end main

end RFXYProof


open MeasureTheory RFXY
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYProof

section final
variable {L : ℕ} [NeZero L] {β H : ℝ}

/-- mean absolute spin difference -/
noncomputable def md (L : ℕ) [NeZero L] (β H : ℝ) (x y : Site L) : ℝ := n1 (joint L β H) (fun p => ss y p - ss x p)

lemma md_symm (x y : Site L) : md L β H x y = md L β H y x := by
  unfold md; exact (sn_n1 (P := joint L β H)).congr fun p => norm_sub_rev _ _

lemma md_shift (x y z : Site L) : md L β H (x + z) (y + z) = md L β H x y := by
  unfold md n1
  have hA := act_shiftP (L := L) β H
  have hb : BM (fun p : Angles L × Angles L => ss y p - ss x p) := (bm_ss _).sub (bm_ss _)
  have h := integral_shiftP β H z (fun p : Angles L × Angles L => ‖ss y p - ss x p‖)
  rw [← h]
  simp only [ss_act]

lemma md_tri (x y z : Site L) : md L β H x z ≤ md L β H x y + md L β H y z := by
  unfold md
  have e : (fun p : Angles L × Angles L => ss z p - ss x p) = fun p => (ss y p - ss x p) + (ss z p - ss y p) := by
    funext p; ring
  rw [e]
  exact (sn_n1 (P := joint L β H)).add ((bm_ss _).sub (bm_ss _)) ((bm_ss _).sub (bm_ss _))

lemma md_int (y e : Site L) (z : ℤ) : md L β H y (y + z • e) = md L β H 0 (z.natAbs • e) := by
  rcases Int.natAbs_eq z with h | h
  · have e1 : z • e = z.natAbs • e := by conv_lhs => rw [h]; exact natCast_zsmul _ _
    rw [e1, add_comm]
    have := md_shift (β := β) (H := H) 0 (z.natAbs • e) y
    rwa [zero_add] at this
  · have e1 : z • e = -(z.natAbs • e) := by
      conv_lhs => rw [h]
      rw [neg_smul, natCast_zsmul]
    rw [e1, md_symm]
    have := md_shift (β := β) (H := H) 0 (z.natAbs • e) (y + -(z.natAbs • e))
    rw [zero_add] at this
    rw [← this]
    congr 1; abel

/-- lower bound for the two-point function from line increments -/
lemma corr_ge_of_lines (x : Fin 3 → ℤ) {η : ℝ} (hη : ∀ i : Fin 3, ∀ R ≤ supNorm x, md L β H 0 (R • unit i) ≤ η) :
    1 - 3 * η ≤ corr L β H x := by
  have h0 : corr L β H x = cc L β H (toTorus L x) := by
    unfold corr cc
    exact quenched_eq β H (F := fun θ : Angles L => Real.cos (θ 0 - θ (toTorus L x))) (by fun_prop) (C := 1)
      (fun θ => Real.abs_cos_le_one _)
  have hi1 : Integrable (fun p : Angles L × Angles L => Real.cos (p.2 0 - p.2 (toTorus L x))) (joint L β H) :=
    Integrable.of_bound (C := 1) (by fun_prop) (Filter.Eventually.of_forall fun p => Real.abs_cos_le_one _)
  have h1 : 1 - cc L β H (toTorus L x) ≤ md L β H 0 (toTorus L x) := by
    unfold cc md n1
    have e : (1:ℝ) - ∫ p, Real.cos (p.2 0 - p.2 (toTorus L x)) ∂joint L β H = ∫ p, (1 - Real.cos (p.2 0 - p.2 (toTorus L x))) ∂joint L β H := by
      rw [integral_sub (integrable_const _) hi1]; simp
    rw [e]
    have hb : BM (fun p : Angles L × Angles L => ss (toTorus L x) p - ss 0 p) := (bm_ss _).sub (bm_ss _)
    refine integral_mono ((integrable_const _).sub hi1) hb.integrable_norm fun p => ?_
    simp only
    have h2 : ‖ss (toTorus L x) p - ss 0 p‖ ^ 2 = 2 * (1 - Real.cos (p.2 0 - p.2 (toTorus L x))) := by
      unfold ss
      rw [Complex.sq_norm, Complex.normSq_apply]
      simp only [Complex.sub_re, Complex.sub_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
      rw [Real.cos_sub]
      nlinarith [Real.sin_sq_add_cos_sq (p.2 0), Real.sin_sq_add_cos_sq (p.2 (toTorus L x))]
    have h3 : ‖ss (toTorus L x) p - ss 0 p‖ ≤ 2 := by
      refine (norm_sub_le _ _).trans ?_
      rw [norm_ss, norm_ss]; norm_num
    nlinarith [norm_nonneg (ss (toTorus L x) p - ss 0 p)]
  have hs : ∀ i, (x i).natAbs ≤ supNorm x := fun i => Finset.le_sup (f := fun i => (x i).natAbs) (Finset.mem_univ i)
  set a : Site L := 0 + x 0 • (unit 0 : Site L) with ha
  set b : Site L := a + x 1 • (unit 1 : Site L) with hb
  set c : Site L := b + x 2 • (unit 2 : Site L) with hc
  have hx : toTorus L x = c := toTorus_eq x
  have k0 := hη 0 _ (hs 0)
  have k1 := hη 1 _ (hs 1)
  have k2 := hη 2 _ (hs 2)
  rw [← md_int 0, ← ha] at k0
  rw [← md_int a, ← hb] at k1
  rw [← md_int b, ← hc] at k2
  have t1 := md_tri (β := β) (H := H) 0 a c
  have t2 := md_tri (β := β) (H := H) a b c
  rw [hx] at h1
  rw [h0, hx]
  linarith

/-- mean absolute increments along lines, up to distance `R` -/
lemma md_line {t : ℕ} (hH : 0 < H) (h1 : H * ((2:ℝ) ^ t) ^ 9 ≤ 1) (h2 : 1 ≤ 512 * (H * ((2:ℝ) ^ t) ^ 9))
    (hL : 8 ^ (4 * t) ≤ L) (hD : Er L β H (Gj L (4 * t)) ^ 2 ≤ 2 * 10 ^ 10 * H ^ 3)
    (hd : ∀ i : Fin 3, nm (joint L β H) (dS L i) ≤ 25 * H) (i : Fin 3) (R : ℕ) :
    md L β H 0 (R • unit i) ≤ 160000 * (R * (H * √H)) + 24 * √H := by
  set g := √H with hg
  have hg0 : 0 < g := Real.sqrt_pos.2 hH
  have hg2 : g ^ 2 = H := Real.sq_sqrt hH.le
  set y := √8 ^ (3 * t) with hy
  have hy0 : 0 < y := by positivity
  have hy2 : y ^ 2 = ((2:ℝ) ^ t) ^ 9 := by rw [hy, sqrt8_sq, cv_8]
  have hgy1 : g * y ≤ 1 := by
    have : (g * y) ^ 2 ≤ 1 ^ 2 := by rw [mul_pow, hg2, hy2, one_pow]; exact h1
    exact (pow_le_pow_iff_left₀ (by positivity) (by norm_num) two_ne_zero).1 this
  have hgy2 : 1 ≤ 23 * (g * y) := by
    have : 1 ^ 2 ≤ (23 * (g * y)) ^ 2 := by
      rw [mul_pow, mul_pow, hg2, hy2, one_pow]
      have : 0 < H * ((2:ℝ) ^ t) ^ 9 := by positivity
      linarith
    exact (pow_le_pow_iff_left₀ (by norm_num) (by positivity) two_ne_zero).1 this
  have hE : Er L β H (Gj L (4 * t)) ≤ 150000 * (H * g) := by
    refine (pow_le_pow_iff_left₀ (Er_nonneg _) (by positivity) two_ne_zero).1 (hD.trans ?_)
    have e : (150000 * (H * g)) ^ 2 = 22500000000 * (H ^ 2 * g ^ 2) := by ring
    rw [e, hg2]
    have : 0 < H ^ 3 := by positivity
    have e2 : H ^ 2 * H = H ^ 3 := by ring
    rw [e2]; linarith
  have hE2 : nm (joint L β H) (er H (Gj L (3 * t)) i) ≤ 151000 * (H * g) := by
    refine (nm_er_change hH.le (Gj L (4 * t)) (Gj L (3 * t)) i).trans ?_
    have h3 := l2_dk_tel (L := L) (J := 4 * t) (n := 3 * t) hL i t (by omega)
    rw [show 3 * t + t = 4 * t by ring] at h3
    have h4 : 42 / √8 ^ (3 * t) * (1 - 1 / 2 ^ t) ≤ 966 * g := by
      have h5 : (1 - 1 / 2 ^ t : ℝ) ≤ 1 := by
        have : (0:ℝ) < 1 / 2 ^ t := by positivity
        linarith
      have h6 : 42 / y ≤ 966 * g := by rw [div_le_iff₀ hy0]; linarith
      calc 42 / √8 ^ (3 * t) * (1 - 1 / 2 ^ t) ≤ 42 / y * 1 := mul_le_mul_of_nonneg_left h5 (by positivity)
        _ ≤ 966 * g := by rw [mul_one]; exact h6
    have h7 := (nm_er_le (β := β) (H := H) (Gj L (4 * t)) i).trans hE
    have h8 := mul_le_mul_of_nonneg_left (h3.trans h4) hH.le
    have : 0 < H * g := by positivity
    linarith
  have hb : ∀ j ≤ R, l2 (inc (j • unit i) (Gj L (3 * t))) ≤ 24 * y := by
    intro j _
    have h3 := l2_inc_le (j • unit i) (Gj L (3 * t))
    have h4 := l2_Gj (L := L) (J := 4 * t) hL (show 3 * t ≤ 4 * t by omega)
    linarith
  have h := line_l1 (β := β) hH.le (Gj L (3 * t)) i R hE2 hb (hd i)
  unfold md
  refine h.trans ?_
  have e1 : H * y ≤ g := by
    calc H * y = g * (g * y) := by rw [← hg2]; ring
      _ ≤ g * 1 := by gcongr
      _ = g := by ring
  have hR0 : (0:ℝ) ≤ R := Nat.cast_nonneg _
  have e2 : (R:ℝ) * H * (H * y) ≤ R * H * g := by gcongr
  have e3 : (R:ℝ) * (151000 * (H * g)) + H * (24 * y + R * (25 * H * (24 * y))) = 151000 * (R * (H * g)) + 24 * (H * y) + 600 * (R * H * (H * y)) := by ring
  rw [e3]
  have e4 : 0 ≤ (R:ℝ) * (H * g) := by positivity
  linarith

end final

theorem coherence_three_halves : Coherence (3 / 2 : ℝ) := by
  refine ⟨1 / 2000000, 1 / 100000, by norm_num, by norm_num, fun H hH hH1 => ?_⟩
  have hHle : H ≤ 1 := by linarith
  obtain ⟨t, ht1, ht2⟩ := exists_nat_pow_near (x := 1 / H) (y := (512:ℝ)) (by rw [le_div_iff₀ hH]; linarith) (by norm_num)
  have ew : ((2:ℝ) ^ t) ^ 9 = 512 ^ t := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
  have h1 : H * ((2:ℝ) ^ t) ^ 9 ≤ 1 := by rw [ew]; rw [le_div_iff₀ hH] at ht1; linarith
  have h2 : 1 ≤ 512 * (H * ((2:ℝ) ^ t) ^ 9) := by
    rw [ew]; rw [div_lt_iff₀ hH, pow_succ] at ht2; linarith
  obtain ⟨β₀, hβ₀, L₀, hL₀, h⟩ := dev_bound hH hHle h1 h2
  refine ⟨β₀, hβ₀, fun β hβ x hx => ⟨L₀, fun L _ hL => ?_⟩⟩
  obtain ⟨hD, hd⟩ := h β hβ L hL
  have hg0 : 0 < √H := Real.sqrt_pos.2 hH
  have hrp : H ^ (-(3 / 2 : ℝ)) = (H * √H)⁻¹ := by
    rw [Real.rpow_neg hH.le, show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add hH, Real.rpow_one, ← Real.sqrt_eq_rpow]
  rw [hrp] at hx
  have hx2 : (supNorm x : ℝ) * (H * √H) ≤ 1 / 2000000 := by
    have hp : 0 < H * √H := by positivity
    calc (supNorm x : ℝ) * (H * √H) ≤ 1 / 2000000 * (H * √H)⁻¹ * (H * √H) := mul_le_mul_of_nonneg_right hx hp.le
      _ = 1 / 2000000 := by field_simp
  have hs : √H ≤ 1 / 300 := by
    apply Real.sqrt_le_iff.2 ⟨by norm_num, ?_⟩
    linarith
  have hη : ∀ i : Fin 3, ∀ R ≤ supNorm x, md L β H 0 (R • unit i) ≤ 1 / 6 := by
    intro i R hR
    refine (md_line (L := L) hH h1 h2 (hL₀.trans hL) hD hd i R).trans ?_
    have h3 : (R:ℝ) * (H * √H) ≤ supNorm x * (H * √H) := by
      apply mul_le_mul_of_nonneg_right _ (by positivity)
      exact_mod_cast hR
    linarith
  have := corr_ge_of_lines (L := L) (β := β) (H := H) x hη
  linarith

end RFXYProof


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

/-! ### Translation invariant laws of (disorder, spins) with iid disorder -/

class Law (L : ℕ) [NeZero L] (P : Measure (Angles L × Angles L)) : Prop where
  prob : IsProbabilityMeasure P
  fst : MeasurePreserving Prod.fst P (uniformAngles L)
  act : Act L P (fun z p => shiftP z p)

instance (priority := 100) lawProb {L : ℕ} [NeZero L] (P : Measure (Angles L × Angles L)) [h : Law L P] : IsProbabilityMeasure P := h.prob

instance lawJoint {L : ℕ} [NeZero L] (β H : ℝ) : Law L (joint L β H) := ⟨inferInstance, measurePreserving_fst β H, act_shiftP β H⟩

section chars
variable {L : ℕ} [NeZero L] {H : ℝ} {P : Measure (Angles L × Angles L)} [Law L P]

lemma act_shiftP : Act L P (fun z p => shiftP z p) := Law.act

lemma integral_fst {F : Angles L → ℂ} (hF : Measurable F) :
    ∫ p, F p.1 ∂P = ∫ φ, F φ ∂uniformAngles L := by
  have h0 : MeasurePreserving Prod.fst P (uniformAngles L) := Law.fst
  have h1 := integral_map (μ := P) (φ := Prod.fst) measurable_fst.aemeasurable (f := F) hF.aestronglyMeasurable
  rw [h0.map_eq] at h1
  exact h1.symm

lemma integral_exp_fst (k : Site L → ℤ) :
    ∫ p, Complex.exp ((∑ x, (k x : ℂ) * (p.1 x : ℂ)) * Complex.I) ∂P = if k = 0 then 1 else 0 := by
  have h1 : Measurable fun φ : Angles L => Complex.exp ((∑ x, (k x : ℂ) * (φ x : ℂ)) * Complex.I) := by
    refine Complex.measurable_exp.comp (Measurable.mul_const ?_ _)
    exact Finset.measurable_sum _ fun x _ => (Complex.measurable_ofReal.comp (measurable_pi_apply x)).const_mul _
  rw [integral_fst h1, integral_char]

/-- `E n_y conj(n_z) = δ`. -/
lemma ex_nn_conj (y z : Site L) : ∫ p, nn y p * conj (nn z p) ∂P = if y = z then 1 else 0 := by
  simp only [nn_eq_single y, nn_conj_eq_single z, exp_mul_exp]
  rw [integral_exp_fst]
  by_cases h : y = z
  · subst h; simp
  · rw [if_neg h, if_neg]
    intro h0
    have := congrFun h0 y
    simp [Pi.single_eq_of_ne h] at this

/-- `E n_y n_z = 0`. -/
lemma ex_nn_nn (y z : Site L) : ∫ p, nn y p * nn z p ∂P = 0 := by
  simp only [nn_eq_single y, nn_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ x, (Pi.single y (1:ℤ) + Pi.single z (1:ℤ) : Site L → ℤ) x = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Finset.sum_add_distrib, sum_single] at h1
  omega

lemma ex_nn (y : Site L) : ∫ p, nn y p ∂P = 0 := by
  simp only [nn_eq_single y]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ x, (Pi.single y (1:ℤ) : Site L → ℤ) x = 0 := by rw [h0]; simp
  rw [sum_single] at h1
  omega

/-- cubic moments of odd charge vanish -/
lemma ex_nn3 (x y z : Site L) : ∫ p, conj (nn x p) * (nn y p * nn z p) ∂P = 0 := by
  simp only [nn_conj_eq_single x, nn_eq_single y, nn_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ w, (-Pi.single x (1:ℤ) + (Pi.single y (1:ℤ) + Pi.single z (1:ℤ)) : Site L → ℤ) w = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Pi.neg_apply, Finset.sum_add_distrib, Finset.sum_neg_distrib, sum_single] at h1
  omega

lemma ex_nn3' (x y z : Site L) : ∫ p, conj (nn x p) * (nn y p * conj (nn z p)) ∂P = 0 := by
  simp only [nn_conj_eq_single x, nn_eq_single y, nn_conj_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ w, (-Pi.single x (1:ℤ) + (Pi.single y (1:ℤ) + -Pi.single z (1:ℤ)) : Site L → ℤ) w = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Pi.neg_apply, Finset.sum_add_distrib, Finset.sum_neg_distrib, sum_single] at h1
  omega

lemma ex_nn3'' (x y z : Site L) : ∫ p, conj (nn x p) * (conj (nn y p) * conj (nn z p)) ∂P = 0 := by
  simp only [nn_conj_eq_single x, nn_conj_eq_single y, nn_conj_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h1 : ∑ w, (-Pi.single x (1:ℤ) + (-Pi.single y (1:ℤ) + -Pi.single z (1:ℤ)) : Site L → ℤ) w = 0 := by rw [h0]; simp
  simp only [Pi.add_apply, Pi.neg_apply, Finset.sum_add_distrib, Finset.sum_neg_distrib, sum_single] at h1
  omega

/-- fourth moments -/
lemma ex_nn4 (y z y' z' : Site L) (h1 : ¬(y = y' ∧ z = z')) (h2 : ¬(y = z' ∧ z = y')) :
    ∫ p, (nn y p * nn z p) * conj (nn y' p * nn z' p) ∂P = 0 := by
  simp only [map_mul, nn_conj_eq_single y', nn_conj_eq_single z', nn_eq_single y, nn_eq_single z, exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have h3 : ∀ w, (Pi.single y (1:ℤ) : Site L → ℤ) w + (Pi.single z (1:ℤ) : Site L → ℤ) w =
      (Pi.single y' (1:ℤ) : Site L → ℤ) w + (Pi.single z' (1:ℤ) : Site L → ℤ) w := by
    intro w
    have := congrFun h0 w
    simp only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply] at this
    linarith
  have hy := h3 y
  have hz := h3 z
  simp only [Pi.single_apply] at hy hz
  by_cases a : y = y'
  · subst a
    have b : ¬ z = z' := fun h => h1 ⟨rfl, h⟩
    simp only [if_true, if_neg b] at hz
    by_cases c : z = y
    · simp [c] at hz
    · simp [c] at hz
  · by_cases b : y = z'
    · subst b
      have c : ¬ z = y' := fun h => h2 ⟨rfl, h⟩
      simp only [if_neg c] at hz
      by_cases e : z = y
      · simp [e] at hz
      · simp [e] at hz
    · simp only [if_neg a, if_neg b, if_true] at hy
      by_cases c : y = z
      · simp [c] at hy
      · simp [c] at hy

lemma second_moment (c : Site L → ℂ) :
    ∫ p, ‖∑ y, c y * nn y p‖ ^ 2 ∂P ≤ ∑ y, ‖c y‖ ^ 2 := by
  have := schur (P := P) (fun y => nn y) bm_nn (fun y z => if y = z then 1 else 0)
    (fun y z => by rw [ex_nn_conj]; by_cases h : y = z <;> simp [h]) 1 (fun y => by simp) (fun y => by simp) c
  rwa [one_mul] at this

lemma fourth_moment (c : Site L → Site L → ℂ) :
    ∫ p, ‖∑ y, ∑ z, c y z * (nn y p * nn z p)‖ ^ 2 ∂P ≤ 2 * ∑ y, ∑ z, ‖c y z‖ ^ 2 := by
  have := schur (P := P) (ι := Site L × Site L) (fun i p => nn i.1 p * nn i.2 p)
    (fun i => (bm_nn i.1).mul (bm_nn i.2))
    (fun i j => (if i = j then 1 else 0) + (if i = j.swap then 1 else 0))
    (fun i j => by
      by_cases h1 : i = j
      · subst h1
        have : ‖∫ p, (nn i.1 p * nn i.2 p) * conj (nn i.1 p * nn i.2 p) ∂P‖ ≤ 1 := by
          refine (norm_integral_le_integral_norm _).trans ?_
          simp [norm_nn]
        refine this.trans ?_
        simp only [if_true]
        split_ifs <;> norm_num
      · by_cases h2 : i = j.swap
        · have : ‖∫ p, (nn i.1 p * nn i.2 p) * conj (nn j.1 p * nn j.2 p) ∂P‖ ≤ 1 := by
            refine (norm_integral_le_integral_norm _).trans ?_
            simp [norm_nn]
          refine this.trans ?_
          rw [if_neg h1, if_pos h2]; norm_num
        · rw [ex_nn4 i.1 i.2 j.1 j.2 (fun h => h1 (Prod.ext h.1 h.2)) (fun h => h2 (Prod.ext h.1 h.2))]
          simp [h1, h2])
    2 (fun i => by
      rw [Finset.sum_add_distrib]
      have : ∀ j : Site L × Site L, (i = j.swap) ↔ (i.swap = j) := fun j => by
        constructor
        · rintro rfl; simp
        · rintro rfl; simp
      simp only [this]
      simp; norm_num) (fun j => by
      rw [Finset.sum_add_distrib]
      simp; norm_num) (fun i => c i.1 i.2)
  simp only [Fintype.sum_prod_type] at this
  exact this

lemma nm_Ps (g : Site L → ℝ) (x : Site L) : nm (P) (Ps g x) ≤ √(∑ y, g y ^ 2) := by
  apply nm_le_of_sq (Real.sqrt_nonneg _)
  rw [Real.sq_sqrt (Finset.sum_nonneg fun y _ => sq_nonneg _)]
  have := second_moment (P := P) fun y => (g (y - x) : ℂ)
  refine this.trans (le_of_eq ?_)
  rw [← sq_sum_sub g x]
  exact Finset.sum_congr rfl fun y _ => by rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]

/-- mean cosine of the angle between the spins at `0` and `e` -/
noncomputable def cP (P : Measure (Angles L × Angles L)) (e : Site L) : ℝ := ∫ p, Real.cos (p.2 0 - p.2 e) ∂P

lemma int_dS_sq (i : Fin 3) : ∫ p, ‖dS L i p‖ ^ 2 ∂P = 2 * (1 - cP P (unit i)) := by
  simp only [norm_dS_sq]
  have hi1 : Integrable (fun p : Angles L × Angles L => Real.cos (p.2 0 - p.2 (unit i))) (P) :=
    Integrable.of_bound (C := 1) (by fun_prop) (Filter.Eventually.of_forall fun p => Real.abs_cos_le_one _)
  rw [integral_const_mul, integral_sub (integrable_const _) hi1]
  unfold cP
  simp

/-- summation by parts -/
lemma int_zz_dS (g : Site L → ℝ) (i : Fin 3) :
    ∫ p, conj (zz g i p) * dS L i p ∂P =
      -∫ p, conj (Ps g (unit i) p + Ps g (-unit i) p - 2 * Ps g 0 p) * ss 0 p ∂P := by
  have hA := act_shiftP (L := L) (P := P)
  have b : ∀ x y : Site L, BM (fun p => conj (Ps g x p) * ss y p) := fun x y => (bm_Ps g x).conj.mul (bm_ss y)
  have s1 : ∫ p, conj (Ps g 0 p) * ss (unit i) p ∂P = ∫ p, conj (Ps g (-unit i) p) * ss 0 p ∂P := by
    rw [← hA.int_shift (unit i) (b (-unit i) 0)]
    simp only [Ps_act, ss_act, neg_add_cancel, zero_add]
  have s2 : ∫ p, conj (Ps g (unit i) p) * ss (unit i) p ∂P = ∫ p, conj (Ps g 0 p) * ss 0 p ∂P := by
    rw [← hA.int_shift (unit i) (b 0 0)]
    simp only [Ps_act, ss_act, zero_add]
  have e1 : ∀ p : Angles L × Angles L, conj (zz g i p) * dS L i p =
      (conj (Ps g (unit i) p) * ss (unit i) p - conj (Ps g (unit i) p) * ss 0 p) -
      (conj (Ps g 0 p) * ss (unit i) p - conj (Ps g 0 p) * ss 0 p) := by
    intro p; unfold zz dS; rw [map_sub]; ring
  have e2 : ∀ p : Angles L × Angles L, conj (Ps g (unit i) p + Ps g (-unit i) p - 2 * Ps g 0 p) * ss 0 p =
      (conj (Ps g (unit i) p) * ss 0 p + conj (Ps g (-unit i) p) * ss 0 p) - 2 * (conj (Ps g 0 p) * ss 0 p) := by
    intro p
    have h2 : conj (2:ℂ) = 2 := Complex.conj_ofNat 2
    rw [map_sub, map_add, map_mul, h2]; ring
  simp only [e1, e2]
  rw [integral_sub ((b _ _).sub (b _ _)).integrable ((b _ _).sub (b _ _)).integrable,
    integral_sub (b _ _).integrable (b _ _).integrable, integral_sub (b _ _).integrable (b _ _).integrable,
    integral_sub ((b _ _).add (b _ _)).integrable ((BM.const 2).mul (b _ _)).integrable,
    integral_add (b _ _).integrable (b _ _).integrable, integral_const_mul, s1, s2]
  ring

lemma sum_int_zz_dS {m : ℝ} {G : Site L → ℝ} (hG : ∀ x, m ^ 2 * G x - lap G x = dl L x) :
    ∑ i : Fin 3, ∫ p, conj (zz G i p) * dS L i p ∂P =
      ∫ p, conj (nn 0 p) * ss 0 p ∂P - (m:ℂ) ^ 2 * ∫ p, conj (Ps G 0 p) * ss 0 p ∂P := by
  simp only [int_zz_dS]
  rw [Finset.sum_neg_distrib, ← integral_finsetSum _ fun i _ =>
    ((((bm_Ps G (unit i)).add (bm_Ps G (-unit i))).sub ((BM.const 2).mul (bm_Ps G 0))).conj.mul (bm_ss 0)).integrable]
  have e : ∀ p : Angles L × Angles L, ∑ i : Fin 3, conj (Ps G (unit i) p + Ps G (-unit i) p - 2 * Ps G 0 p) * ss 0 p =
      (m:ℂ) ^ 2 * (conj (Ps G 0 p) * ss 0 p) - conj (nn 0 p) * ss 0 p := by
    intro p
    rw [← Finset.sum_mul, ← map_sum, lap_Ps hG, map_sub, map_mul, map_pow, Complex.conj_ofReal]
    ring
  simp only [e]
  rw [integral_sub ((BM.const _).mul ((bm_Ps G 0).conj.mul (bm_ss 0))).integrable ((bm_nn 0).conj.mul (bm_ss 0)).integrable,
    integral_const_mul]
  ring

lemma align_re : (∫ p, conj (nn 0 p) * ss 0 p ∂P).re = ∫ p, Real.cos (p.1 0 - p.2 0) ∂P := by
  have hb : BM (fun p : Angles L × Angles L => conj (nn 0 p) * ss 0 p) := (bm_nn 0).conj.mul (bm_ss 0)
  have h := integral_re (𝕜 := ℂ) (hb.integrable (P := P))
  simp only [RCLike.re_eq_complex_re] at h
  rw [← h]
  congr 1; funext p
  unfold nn ss
  simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
  rw [Real.cos_sub]; ring

/-- The exact comparison identity. -/
theorem comparison {m : ℝ} {G : Site L → ℝ} (hG : ∀ x, m ^ 2 * G x - lap G x = dl L x) :
    1 / 2 * ∑ i : Fin 3, ∫ p, ‖dS L i p - (H:ℂ) * ww G i p‖ ^ 2 ∂P =
      (∑ i : Fin 3, (1 - cP P (unit i)) - H * ∫ p, Real.cos (p.1 0 - p.2 0) ∂P) +
      H * m ^ 2 * (∫ p, conj (Ps G 0 p) * ss 0 p ∂P).re +
      H ^ 2 / 4 * ∑ i : Fin 3, ∫ p, ‖zz G i p‖ ^ 2 ∂P -
      H ^ 2 / 4 * (∑ i : Fin 3, ∫ p, conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p) ∂P).re := by
  have hre : ∀ {f : Angles L × Angles L → ℂ}, BM f → ∫ p, (f p).re ∂P = (∫ p, f p ∂P).re := by
    intro f hf
    have h := integral_re (𝕜 := ℂ) (hf.integrable (P := P))
    simpa only [RCLike.re_eq_complex_re] using h
  have b1 : ∀ i, BM (fun p => conj (zz G i p) * dS L i p) := fun i => (bm_zz G i).conj.mul (bm_dS i)
  have b2 : ∀ i, BM (fun p => conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p)) := fun i =>
    ((bm_zz G i).conj.mul (bm_zz G i).conj).mul ((bm_ss _).mul (bm_ss _))
  have h1 : ∀ i : Fin 3, ∫ p, ‖dS L i p - (H:ℂ) * ww G i p‖ ^ 2 ∂P =
      2 * (1 - cP P (unit i)) - 2 * H * (∫ p, conj (zz G i p) * dS L i p ∂P).re +
      H ^ 2 / 2 * ∫ p, ‖zz G i p‖ ^ 2 ∂P -
      H ^ 2 / 2 * (∫ p, conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p) ∂P).re := by
    intro i
    have e : ∀ p : Angles L × Angles L, ‖dS L i p - (H:ℂ) * ww G i p‖ ^ 2 =
        ‖dS L i p‖ ^ 2 - 2 * H * (conj (zz G i p) * dS L i p).re + H ^ 2 / 2 * ‖zz G i p‖ ^ 2 -
        H ^ 2 / 2 * (conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p)).re := fun p =>
      sq_identity H (ss 0 p) (ss (unit i) p) (zz G i p) (norm_ss _ _) (norm_ss _ _)
    have i1 := (bm_dS (L := L) i).integrable_sq (P := P)
    have i2 : Integrable (fun p => 2 * H * (conj (zz G i p) * dS L i p).re) (P) := ((b1 i).integrable.re).const_mul _
    have i3 : Integrable (fun p => H ^ 2 / 2 * ‖zz G i p‖ ^ 2) (P) := (bm_zz G i).integrable_sq.const_mul _
    have i4 : Integrable (fun p => H ^ 2 / 2 * (conj (zz G i p) * conj (zz G i p) * (ss 0 p * ss (unit i) p)).re) (P) :=
      ((b2 i).integrable.re).const_mul _
    have i12 : Integrable (fun p => ‖dS L i p‖ ^ 2 - 2 * H * (conj (zz G i p) * dS L i p).re) (P) := i1.sub i2
    have i123 : Integrable (fun p => ‖dS L i p‖ ^ 2 - 2 * H * (conj (zz G i p) * dS L i p).re + H ^ 2 / 2 * ‖zz G i p‖ ^ 2) (P) := i12.add i3
    simp only [e]
    rw [integral_sub i123 i4, integral_add i12 i3, integral_sub i1 i2, int_dS_sq, integral_const_mul, integral_const_mul,
      integral_const_mul, hre (b1 i), hre (b2 i)]
  have h2 := congrArg Complex.re (sum_int_zz_dS (P := P) hG)
  rw [Complex.sub_re, align_re, ← Complex.ofReal_pow, Complex.re_ofReal_mul, Complex.re_sum] at h2
  simp only [h1]
  rw [Complex.re_sum]
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum] at h2 ⊢
  rw [h2]
  ring

lemma nm_Ps_l2 (g : Site L → ℝ) (x : Site L) : nm (P) (Ps g x) ≤ l2 g := nm_Ps g x

/-- `L²` bound of quadratic forms. -/
lemma nm_quad (c : Site L → Site L → ℝ) {C : ℝ} (hC : 0 ≤ C) (hc : ∑ y, ∑ z, c y z ^ 2 ≤ C ^ 2) :
    nm (P) (fun p => ∑ y, ∑ z, (c y z : ℂ) * (nn y p * nn z p)) ≤ √2 * C := by
  apply nm_le_of_sq (by positivity)
  refine (fourth_moment fun y z => (c y z : ℂ)).trans ?_
  rw [mul_pow, Real.sq_sqrt (by norm_num)]
  refine mul_le_mul_of_nonneg_left (le_trans (le_of_eq ?_) hc) (by norm_num)
  exact Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by
    rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]

lemma nm_Ps_mul (f g : Site L → ℝ) (x x' : Site L) :
    nm (P) (fun p => Ps f x p * Ps g x' p) ≤ √2 * (l2 f * l2 g) := by
  have h1 : (fun p : Angles L × Angles L => Ps f x p * Ps g x' p) =
      fun p => ∑ y, ∑ z, ((f (y - x) * g (z - x') : ℝ) : ℂ) * (nn y p * nn z p) := by
    funext p
    unfold Ps
    rw [Finset.sum_mul_sum]
    exact Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by push_cast; ring
  rw [h1]
  apply nm_quad _ (mul_nonneg (l2_nonneg _) (l2_nonneg _))
  rw [mul_pow, l2_sq, l2_sq, ← sq_sum_sub f x, ← sq_sum_sub g x', Finset.sum_mul_sum]
  exact le_of_eq (Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by ring)

lemma nm_Qf (f g : Site L → ℝ) : nm (P) (Qf f g) ≤ √2 * (l2 f * l2 g) := by
  refine le_trans (le_of_eq ?_) (nm_Ps_mul (P := P) f g 0 0)
  apply nm_congr_norm
  intro p
  simp [Qf]

lemma sqc_Qf (f g : Site L → ℝ) {κ : ℝ} (hκ : 0 ≤ κ) (hg : Op g κ) :
    SqC (P) (fun z p => shiftP z p) (Qf f g) (√2 * (κ * l2 f)) := by
  intro B
  have h1 : nm (P) (fun p => ∑ x ∈ B, Qf f g (shiftP (-x) p)) =
      nm (P) (fun p => ∑ y, ∑ z, ((∑ x ∈ B, f (y + x) * g (z + x) : ℝ) : ℂ) * (nn y p * nn z p)) := by
    apply nm_congr_norm
    intro p
    rw [← RCLike.norm_conj]
    congr 1
    rw [map_sum]
    have e : ∀ x, conj (Qf f g (shiftP (-x) p)) = ∑ y, ∑ z, ((f (y + x) * g (z + x) : ℝ) : ℂ) * (nn y p * nn z p) := by
      intro x
      unfold Qf
      rw [map_mul, Complex.conj_conj, Complex.conj_conj, Ps_act, Ps_act, zero_add]
      unfold Ps
      simp only [sub_neg_eq_add]
      rw [Finset.sum_mul_sum]
      exact Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun z _ => by push_cast; ring
    simp only [e]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [Complex.ofReal_sum, Finset.sum_mul]
  rw [h1]
  have h2 := nm_quad (P := P) (fun y z => ∑ x ∈ B, f (y + x) * g (z + x)) (C := κ * l2 f * √(B.card))
    (mul_nonneg (mul_nonneg hκ (l2_nonneg _)) (Real.sqrt_nonneg _)) (by
      refine (sum_kernel_sq f g hg B).trans (le_of_eq ?_)
      rw [mul_pow, mul_pow, l2_sq, Real.sq_sqrt (Nat.cast_nonneg _)]; ring)
  refine h2.trans (le_of_eq (by ring))


end chars

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

lemma exp_le_add_exp_sq (x : ℝ) : Real.exp x ≤ x + Real.exp (x ^ 2) := by
  rcases le_or_gt |x| 1 with h | h
  · have h1 := (abs_le.1 (Real.abs_exp_sub_one_sub_id_le h)).2
    have h2 := Real.add_one_le_exp (x ^ 2)
    linarith
  · rcases le_or_gt 0 x with h0 | h0
    · rw [abs_of_nonneg h0] at h
      have : Real.exp x ≤ Real.exp (x ^ 2) := Real.exp_le_exp.2 (by nlinarith)
      linarith
    · rw [abs_of_neg h0] at h
      have h1 : Real.exp x ≤ 1 := Real.exp_le_one_iff.2 h0.le
      have h2 := Real.add_one_le_exp (x ^ 2)
      nlinarith

lemma angle_exp {g : ℝ → ℝ} (hg : Continuous g) (hb : ∀ t, |g t| ≤ 1) (h0 : ∫ t, g t ∂angleMeasure = 0) (s : ℝ) :
    ∫ t, Real.exp (s * g t) ∂angleMeasure ≤ Real.exp (s ^ 2) := by
  have i1 : Integrable (fun t => s * g t) angleMeasure := by
    refine Integrable.of_bound (C := |s|) (by fun_prop) (Filter.Eventually.of_forall fun t => ?_)
    rw [Real.norm_eq_abs, abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (hb t)
  have i2 : Integrable (fun t => Real.exp (s * g t)) angleMeasure := by
    refine Integrable.of_bound (C := Real.exp |s|) (by fun_prop) (Filter.Eventually.of_forall fun t => ?_)
    rw [Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    apply Real.exp_le_exp.2
    refine (le_abs_self _).trans ?_
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (hb t)
  have h1 : ∫ t, Real.exp (s * g t) ∂angleMeasure ≤ ∫ t, (s * g t + Real.exp (s ^ 2)) ∂angleMeasure := by
    refine integral_mono i2 (i1.add (integrable_const _)) fun t => ?_
    simp only
    refine (exp_le_add_exp_sq _).trans (add_le_add le_rfl (Real.exp_le_exp.2 ?_))
    rw [mul_pow]
    have : g t ^ 2 ≤ 1 := by
      have := hb t
      rw [← sq_abs]; nlinarith [abs_nonneg (g t)]
    nlinarith [sq_nonneg s]
  refine h1.trans (le_of_eq ?_)
  rw [integral_add i1 (integrable_const _), integral_const_mul, h0]
  simp

section lawexp
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P]

lemma integral_fst_real {F : Angles L → ℝ} (hF : Measurable F) :
    ∫ p, F p.1 ∂P = ∫ φ, F φ ∂uniformAngles L := by
  have h0 : MeasurePreserving Prod.fst P (uniformAngles L) := Law.fst
  have h1 := integral_map (μ := P) (φ := Prod.fst) measurable_fst.aemeasurable (f := F) hF.aestronglyMeasurable
  rw [h0.map_eq] at h1
  exact h1.symm

lemma exp_trig {g : ℝ → ℝ} (hg : Continuous g) (hb : ∀ t, |g t| ≤ 1) (h0 : ∫ t, g t ∂angleMeasure = 0) (c : Site L → ℝ) :
    ∫ p, Real.exp (∑ y, c y * g (p.1 y)) ∂P ≤ Real.exp (∑ y, c y ^ 2) := by
  have hm : Measurable fun φ : Angles L => Real.exp (∑ y, c y * g (φ y)) := by
    refine Real.measurable_exp.comp (Finset.measurable_sum _ fun y _ => ?_)
    exact (hg.measurable.comp (measurable_pi_apply y)).const_mul _
  rw [integral_fst_real (P := P) hm]
  simp only [Real.exp_sum]
  rw [integral_prod_sites (fun y t => Real.exp (c y * g t))]
  exact Finset.prod_le_prod₀ (fun y _ => integral_nonneg fun t => (Real.exp_pos _).le) fun y _ => angle_exp hg hb h0 (c y)

lemma Ps_re (g : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) : (Ps g x p).re = ∑ y, g (y - x) * Real.cos (p.1 y) := by
  unfold Ps nn
  rw [Complex.re_sum]
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]

lemma Ps_im (g : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) : (Ps g x p).im = ∑ y, g (y - x) * Real.sin (p.1 y) := by
  unfold Ps nn
  rw [Complex.im_sum]
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [Complex.im_ofReal_mul, Complex.exp_ofReal_mul_I_im]

/-- bounded measurable real functions -/
structure RB {Ω : Type*} [MeasurableSpace Ω] (f : Ω → ℝ) : Prop where
  meas : Measurable f
  bdd : ∃ C : ℝ, ∀ ω, |f ω| ≤ C

lemma RB.int {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℝ} {Q : Measure Ω} [IsFiniteMeasure Q] (h : RB f) : Integrable f Q := by
  obtain ⟨C, hC⟩ := h.bdd
  exact Integrable.of_bound h.meas.aestronglyMeasurable C (Filter.Eventually.of_forall hC)

lemma RB.add {Ω : Type*} [MeasurableSpace Ω] {f g : Ω → ℝ} (hf : RB f) (hg : RB g) : RB (fun ω => f ω + g ω) := by
  obtain ⟨C, hC⟩ := hf.bdd; obtain ⟨D, hD⟩ := hg.bdd
  exact ⟨hf.meas.add hg.meas, C + D, fun ω => (abs_add_le _ _).trans (add_le_add (hC ω) (hD ω))⟩

lemma RB.mul {Ω : Type*} [MeasurableSpace Ω] {f g : Ω → ℝ} (hf : RB f) (hg : RB g) : RB (fun ω => f ω * g ω) := by
  obtain ⟨C, hC⟩ := hf.bdd; obtain ⟨D, hD⟩ := hg.bdd
  refine ⟨hf.meas.mul hg.meas, C * D, fun ω => ?_⟩
  rw [abs_mul]
  exact mul_le_mul (hC ω) (hD ω) (abs_nonneg _) ((abs_nonneg _).trans (hC ω))

lemma RB.const {Ω : Type*} [MeasurableSpace Ω] (c : ℝ) : RB (fun _ : Ω => c) := ⟨measurable_const, |c|, fun _ => le_rfl⟩

lemma RB.pow {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℝ} (hf : RB f) (n : ℕ) : RB (fun ω => f ω ^ n) := by
  induction n with
  | zero => simpa using RB.const (Ω := Ω) 1
  | succ n ih => simp only [pow_succ]; exact ih.mul hf

lemma RB.sum {Ω ι : Type*} [MeasurableSpace Ω] (s : Finset ι) {F : ι → Ω → ℝ} (h : ∀ i ∈ s, RB (F i)) : RB (fun ω => ∑ i ∈ s, F i ω) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using RB.const (Ω := Ω) 0
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self a s)).add (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

lemma RB.exp {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℝ} (hf : RB f) : RB (fun ω => Real.exp (f ω)) := by
  obtain ⟨C, hC⟩ := hf.bdd
  refine ⟨Real.measurable_exp.comp hf.meas, Real.exp C, fun ω => ?_⟩
  rw [abs_of_pos (Real.exp_pos _)]
  exact Real.exp_le_exp.2 ((le_abs_self _).trans (hC ω))

lemma RB.of_bm {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℂ} (hf : BM f) : RB (fun ω => ‖f ω‖) := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact ⟨hf.meas.norm, C, fun ω => by rw [abs_of_nonneg (norm_nonneg _)]; exact hC ω⟩

lemma RB.re {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℂ} (hf : BM f) : RB (fun ω => (f ω).re) := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact ⟨Complex.measurable_re.comp hf.meas, C, fun ω => (Complex.abs_re_le_norm _).trans (hC ω)⟩

lemma RB.im {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℂ} (hf : BM f) : RB (fun ω => (f ω).im) := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact ⟨Complex.measurable_im.comp hf.meas, C, fun ω => (Complex.abs_im_le_norm _).trans (hC ω)⟩

lemma exp_four : Real.exp 4 ≤ 55 := by
  have h := Real.exp_one_lt_d9
  have h0 := Real.exp_pos 1
  have : Real.exp 4 = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
  rw [this]
  calc Real.exp 1 ^ 4 ≤ (2.7182818286 : ℝ) ^ 4 := pow_le_pow_left₀ h0.le h.le 4
    _ ≤ 55 := by norm_num

/-- Exponential moment of a normalised linear field. -/
lemma expm {g : Site L → ℝ} {σ : ℝ} (hσ : 0 < σ) (hg : l2 g ≤ σ) (x : Site L) :
    ∫ p, Real.exp (‖Ps g x p‖ / σ) ∂P ≤ 110 := by
  have hs : ∀ t : ℝ, t = 2 ∨ t = -2 → ∑ y, (t / σ * g (y - x)) ^ 2 ≤ 4 := by
    intro t ht
    have e : ∑ y, (t / σ * g (y - x)) ^ 2 = (t / σ) ^ 2 * l2 g ^ 2 := by
      rw [l2_sq, ← sq_sum_sub g x, Finset.mul_sum]
      exact Finset.sum_congr rfl fun y _ => by ring
    rw [e]
    have h1 : l2 g ^ 2 ≤ σ ^ 2 := pow_le_pow_left₀ (l2_nonneg _) hg 2
    have h2 : (t / σ) ^ 2 = 4 / σ ^ 2 := by rcases ht with rfl | rfl <;> · rw [div_pow]; norm_num
    rw [h2]
    calc 4 / σ ^ 2 * l2 g ^ 2 ≤ 4 / σ ^ 2 * σ ^ 2 := by gcongr
      _ = 4 := by field_simp
  have key : ∀ (t : ℝ), t = 2 ∨ t = -2 → ∫ p, Real.exp (t / σ * (Ps g x p).re) ∂P ≤ 55 ∧ ∫ p, Real.exp (t / σ * (Ps g x p).im) ∂P ≤ 55 := by
    intro t ht
    constructor
    · simp only [Ps_re, Finset.mul_sum, ← mul_assoc]
      exact (exp_trig (P := P) Real.continuous_cos Real.abs_cos_le_one angle_cos _).trans
        ((Real.exp_le_exp.2 (hs t ht)).trans exp_four)
    · simp only [Ps_im, Finset.mul_sum, ← mul_assoc]
      exact (exp_trig (P := P) Real.continuous_sin Real.abs_sin_le_one angle_sin _).trans
        ((Real.exp_le_exp.2 (hs t ht)).trans exp_four)
  have bR := RB.re (bm_Ps g x)
  have bI := RB.im (bm_Ps g x)
  have r1 : ∀ t : ℝ, RB (fun p => Real.exp (t / σ * (Ps g x p).re)) := fun t => ((RB.const _).mul bR).exp
  have r2 : ∀ t : ℝ, RB (fun p => Real.exp (t / σ * (Ps g x p).im)) := fun t => ((RB.const _).mul bI).exp
  have r0 : RB (fun p => Real.exp (‖Ps g x p‖ / σ)) := by
    have h := ((RB.const (1 / σ)).mul (RB.of_bm (bm_Ps g x))).exp
    have e : (fun p => Real.exp (‖Ps g x p‖ / σ)) = fun p => Real.exp (1 / σ * ‖Ps g x p‖) := by
      funext p; congr 1; ring
    rw [e]; exact h
  have hpt : ∀ p, Real.exp (‖Ps g x p‖ / σ) ≤ 1 / 2 * ((Real.exp (2 / σ * (Ps g x p).re) + Real.exp (-2 / σ * (Ps g x p).re)) +
      (Real.exp (2 / σ * (Ps g x p).im) + Real.exp (-2 / σ * (Ps g x p).im))) := by
    intro p
    have h1 : ‖Ps g x p‖ / σ ≤ |(Ps g x p).re| / σ + |(Ps g x p).im| / σ := by
      rw [← add_div]
      exact div_le_div_of_nonneg_right (Complex.norm_le_abs_re_add_abs_im _) hσ.le
    refine (Real.exp_le_exp.2 h1).trans ?_
    rw [Real.exp_add]
    have k : ∀ a : ℝ, Real.exp (|a| / σ) ^ 2 ≤ Real.exp (2 / σ * a) + Real.exp (-2 / σ * a) := by
      intro a
      have e : Real.exp (|a| / σ) ^ 2 = Real.exp (2 / σ * |a|) := by
        rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
      rw [e]
      rcases abs_cases a with ⟨h, _⟩ | ⟨h, _⟩
      · rw [h]; linarith [Real.exp_pos (-2 / σ * a)]
      · rw [h]
        have : 2 / σ * -a = -2 / σ * a := by ring
        rw [this]; linarith [Real.exp_pos (2 / σ * a)]
    have k1 := k (Ps g x p).re
    have k2 := k (Ps g x p).im
    nlinarith [sq_nonneg (Real.exp (|(Ps g x p).re| / σ) - Real.exp (|(Ps g x p).im| / σ))]
  have i3 := ((r1 2).add (r1 (-2))).add ((r2 2).add (r2 (-2)))
  refine (integral_mono (r0.int (Q := P)) ((RB.const (1 / 2)).mul i3).int hpt).trans ?_
  rw [integral_const_mul, integral_add ((r1 2).add (r1 (-2))).int ((r2 2).add (r2 (-2))).int,
    integral_add (r1 2).int (r1 (-2)).int, integral_add (r2 2).int (r2 (-2)).int]
  obtain ⟨a1, a2⟩ := key 2 (Or.inl rfl)
  obtain ⟨a3, a4⟩ := key (-2) (Or.inr rfl)
  linarith

/-- Truncation: product of a function with moderate growth and a linear field. -/
lemma nm_mul_trunc {r : Angles L × Angles L → ℂ} (hr : BM r) {f g : Site L → ℝ} {σf σg lam : ℝ} (hσf : 0 < σf) (hσg : 0 < σg)
    (hf : l2 f ≤ σf) (hg : l2 g ≤ σg) (hl : 0 ≤ lam) (x x' : Site L) (hrb : ∀ p, ‖r p‖ ≤ 2 + ‖Ps f x p‖ / σf) :
    nm P (fun p => r p * Ps g x' p) ≤ σg * (lam * nm P r + 179 * Real.exp (-(lam / 8))) := by
  have hb0 : 0 ≤ σg * (lam * nm P r + 179 * Real.exp (-(lam / 8))) :=
    mul_nonneg hσg.le (add_nonneg (mul_nonneg hl (nm_nonneg _)) (by positivity))
  apply nm_le_of_sq hb0
  have ru : RB (fun p => Real.exp (‖Ps f x p‖ / σf)) := by
    have h := ((RB.const (1 / σf)).mul (RB.of_bm (bm_Ps f x))).exp
    have e : (fun p => Real.exp (‖Ps f x p‖ / σf)) = fun p => Real.exp (1 / σf * ‖Ps f x p‖) := by
      funext p; congr 1; ring
    rw [e]; exact h
  have rv : RB (fun p => Real.exp (‖Ps g x' p‖ / σg)) := by
    have h := ((RB.const (1 / σg)).mul (RB.of_bm (bm_Ps g x'))).exp
    have e : (fun p => Real.exp (‖Ps g x' p‖ / σg)) = fun p => Real.exp (1 / σg * ‖Ps g x' p‖) := by
      funext p; congr 1; ring
    rw [e]; exact h
  have hpt : ∀ p, ‖r p * Ps g x' p‖ ^ 2 ≤ σg ^ 2 * (lam ^ 2 * ‖r p‖ ^ 2) +
      σg ^ 2 * Real.exp (-(lam / 4)) * ((64 + 96 * Real.exp (‖Ps f x p‖ / σf)) + 192 * Real.exp (‖Ps g x' p‖ / σg)) := by
    intro p
    have h1 := hrb p
    have hu : 0 ≤ ‖Ps f x p‖ / σf := div_nonneg (norm_nonneg _) hσf.le
    have hv : 0 ≤ ‖Ps g x' p‖ / σg := div_nonneg (norm_nonneg _) hσg.le
    have ev : ‖Ps g x' p‖ = σg * (‖Ps g x' p‖ / σg) := by field_simp
    have h2 := norm_nonneg (r p)
    rw [norm_mul]
    conv_lhs => rw [ev]
    generalize ‖Ps f x p‖ / σf = u at *
    generalize ‖Ps g x' p‖ / σg = v at *
    generalize ‖r p‖ = ρ at *
    have k : ρ ^ 2 * v ^ 2 ≤ lam ^ 2 * ρ ^ 2 + Real.exp (-(lam / 4)) * ((64 + 96 * Real.exp u) + 192 * Real.exp v) := by
      rcases le_or_gt v lam with hvl | hvl
      · have h3 : v ^ 2 ≤ lam ^ 2 := pow_le_pow_left₀ hv hvl 2
        have h4 : 0 ≤ Real.exp (-(lam / 4)) * ((64 + 96 * Real.exp u) + 192 * Real.exp v) := by positivity
        nlinarith [sq_nonneg ρ]
      · have h3 : ρ ^ 2 ≤ 8 + 2 * u ^ 2 := by nlinarith [sq_nonneg (u - 2)]
        have h4 : 1 ≤ Real.exp (-(lam / 4)) * Real.exp (v / 4) := by
          rw [← Real.exp_add]; exact Real.one_le_exp (by linarith)
        have h5 : u ^ 4 ≤ 24 * Real.exp u := by
          have := Real.pow_div_factorial_le_exp u hu 4
          have e : ((Nat.factorial 4 : ℕ) : ℝ) = 24 := by norm_num [Nat.factorial]
          rw [e, div_le_iff₀ (by norm_num)] at this; linarith
        have h6 : v ^ 4 ≤ 384 * Real.exp (v / 2) := by
          have := Real.pow_div_factorial_le_exp (v / 2) (by linarith) 4
          have e : ((Nat.factorial 4 : ℕ) : ℝ) = 24 := by norm_num [Nat.factorial]
          rw [e, div_le_iff₀ (by norm_num), div_pow] at this; norm_num at this; linarith
        have h7 : Real.exp (v / 4) * Real.exp (v / 4) = Real.exp (v / 2) := by rw [← Real.exp_add]; congr 1; ring
        have h8 : Real.exp (v / 2) * Real.exp (v / 2) = Real.exp v := by rw [← Real.exp_add]; congr 1; ring
        have hq := Real.exp_pos (v / 4)
        have hs := Real.exp_pos (v / 2)
        have h9 : (8 + 2 * u ^ 2) * (v ^ 2 * Real.exp (v / 4)) ≤ 64 + 96 * Real.exp u + 192 * Real.exp v := by
          have a1 : (8 + 2 * u ^ 2) * (v ^ 2 * Real.exp (v / 4)) ≤ 1 / 2 * (8 + 2 * u ^ 2) ^ 2 + 1 / 2 * (v ^ 2 * Real.exp (v / 4)) ^ 2 := by
            nlinarith [sq_nonneg ((8 + 2 * u ^ 2) - v ^ 2 * Real.exp (v / 4))]
          have a2 : (v ^ 2 * Real.exp (v / 4)) ^ 2 = v ^ 4 * Real.exp (v / 2) := by rw [← h7]; ring
          have a3 : v ^ 4 * Real.exp (v / 2) ≤ 384 * Real.exp v := by
            rw [← h8]
            calc v ^ 4 * Real.exp (v / 2) ≤ 384 * Real.exp (v / 2) * Real.exp (v / 2) := mul_le_mul_of_nonneg_right h6 hs.le
              _ = _ := by ring
          have a4 : (8 + 2 * u ^ 2) ^ 2 ≤ 128 + 8 * u ^ 4 := by nlinarith [sq_nonneg (u ^ 2 - 4)]
          rw [a2] at a1
          linarith
        have b1 : ρ ^ 2 * v ^ 2 ≤ (8 + 2 * u ^ 2) * v ^ 2 := mul_le_mul_of_nonneg_right h3 (sq_nonneg _)
        have b2 : (8 + 2 * u ^ 2) * v ^ 2 ≤ (8 + 2 * u ^ 2) * v ^ 2 * (Real.exp (-(lam / 4)) * Real.exp (v / 4)) :=
          le_mul_of_one_le_right (by positivity) h4
        have b3 : (8 + 2 * u ^ 2) * v ^ 2 * (Real.exp (-(lam / 4)) * Real.exp (v / 4)) =
            Real.exp (-(lam / 4)) * ((8 + 2 * u ^ 2) * (v ^ 2 * Real.exp (v / 4))) := by ring
        have b4 := mul_le_mul_of_nonneg_left h9 (Real.exp_pos (-(lam / 4))).le
        have b5 : 0 ≤ lam ^ 2 * ρ ^ 2 := by positivity
        rw [b3] at b2
        linarith
    calc (ρ * (σg * v)) ^ 2 = σg ^ 2 * (ρ ^ 2 * v ^ 2) := by ring
      _ ≤ σg ^ 2 * (lam ^ 2 * ρ ^ 2 + Real.exp (-(lam / 4)) * ((64 + 96 * Real.exp u) + 192 * Real.exp v)) :=
          mul_le_mul_of_nonneg_left k (sq_nonneg _)
      _ = _ := by ring
  have rr := (RB.of_bm hr).pow 2
  have b1 : RB (fun p => σg ^ 2 * (lam ^ 2 * ‖r p‖ ^ 2)) := (RB.const _).mul ((RB.const _).mul rr)
  have b2 : RB (fun p => 64 + 96 * Real.exp (‖Ps f x p‖ / σf)) := (RB.const _).add ((RB.const _).mul ru)
  have b3 : RB (fun p => 192 * Real.exp (‖Ps g x' p‖ / σg)) := (RB.const _).mul rv
  have b4 := (RB.const (σg ^ 2 * Real.exp (-(lam / 4)))).mul (b2.add b3)
  refine (integral_mono (((RB.of_bm (hr.mul (bm_Ps g x'))).pow 2).int (Q := P)) (b1.add b4).int hpt).trans ?_
  rw [integral_add b1.int b4.int, integral_const_mul, integral_const_mul, integral_const_mul, integral_add b2.int b3.int,
    integral_add (RB.const _).int ((RB.const _).mul ru).int, integral_const_mul, integral_const_mul, ← nm_sq]
  have e1 := expm (P := P) hσf hf x
  have e2 := expm (P := P) hσg hg x'
  have e3 : ∫ p : Angles L × Angles L, (64:ℝ) ∂P = 64 := by simp
  rw [e3]
  have e4 : Real.exp (-(lam / 4)) = Real.exp (-(lam / 8)) ^ 2 := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  rw [e4]
  have hq := Real.exp_pos (-(lam / 8))
  set q := Real.exp (-(lam / 8)) with hq'
  have hn := nm_nonneg (P := P) r
  have c1 : 64 + 96 * ∫ p, Real.exp (‖Ps f x p‖ / σf) ∂P + 192 * ∫ p, Real.exp (‖Ps g x' p‖ / σg) ∂P ≤ 32041 := by linarith
  calc _ ≤ σg ^ 2 * (lam ^ 2 * nm P r ^ 2) + σg ^ 2 * q ^ 2 * 32041 := by
        refine add_le_add le_rfl (mul_le_mul_of_nonneg_left c1 (by positivity))
    _ ≤ (σg * (lam * nm P r + 179 * q)) ^ 2 := by
        have : 0 ≤ σg ^ 2 * (2 * (lam * nm P r) * (179 * q)) := by positivity
        nlinarith

end lawexp

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section comb
variable {X : Type*} [DecidableEq X]

lemma pair_eq {b c x y : X} (h : ∀ w, (if w = b then (1:ℤ) else 0) + (if w = c then 1 else 0) =
    (if w = x then 1 else 0) + (if w = y then 1 else 0)) : (b = x ∧ c = y) ∨ (b = y ∧ c = x) := by
  have hb := h b
  have hc := h c
  by_cases h1 : b = x
  · left
    refine ⟨h1, ?_⟩
    subst h1
    by_contra h2
    simp only [if_true, if_neg h2] at hc
    omega
  · have h3 : b = y := by
      by_contra h3
      simp only [if_true, if_neg h1, if_neg h3] at hb
      split_ifs at hb <;> omega
    right
    refine ⟨h3, ?_⟩
    subst h3
    by_contra h2
    simp only [if_true, if_neg h2] at hc
    omega

lemma triple_eq {a b c x y z : X} (h : ∀ w, (if w = a then (1:ℤ) else 0) + (if w = b then 1 else 0) + (if w = c then 1 else 0) =
    (if w = x then 1 else 0) + (if w = y then 1 else 0) + (if w = z then 1 else 0)) :
    (a = x ∧ ((b = y ∧ c = z) ∨ (b = z ∧ c = y))) ∨ (a = y ∧ ((b = x ∧ c = z) ∨ (b = z ∧ c = x))) ∨
      (a = z ∧ ((b = x ∧ c = y) ∨ (b = y ∧ c = x))) := by
  have ha := h a
  by_cases h1 : a = x
  · left; refine ⟨h1, pair_eq fun w => ?_⟩
    have := h w; rw [h1] at this; linarith
  · by_cases h2 : a = y
    · right; left; refine ⟨h2, pair_eq fun w => ?_⟩
      have := h w; rw [h2] at this; linarith
    · by_cases h3 : a = z
      · right; right; refine ⟨h3, pair_eq fun w => ?_⟩
        have := h w; rw [h3] at this; linarith
      · exfalso
        simp only [if_true, if_neg h1, if_neg h2, if_neg h3] at ha
        split_ifs at ha <;> omega

lemma sum_ind {ι : Type*} [Fintype ι] [DecidableEq ι] (σ σ' : ι → ι) (h : ∀ i j, j = σ i ↔ i = σ' j) (j : ι) :
    ∑ i, (if j = σ i then (1:ℝ) else 0) = 1 := by
  simp only [h]
  simp

end comb

section cubic
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P]

/-- Wick ordered cubic monomials -/
noncomputable def wk (a b d : Site L) (p : Angles L × Angles L) : ℂ :=
  conj (nn a p) * conj (nn b p) * nn d p - (if d = a then conj (nn b p) else 0) - (if d = b then conj (nn a p) else 0)

/-- pure cubic monomials -/
noncomputable def wc (a b d : Site L) (p : Angles L × Angles L) : ℂ := conj (nn a p) * conj (nn b p) * conj (nn d p)

lemma bm_wk (a b d : Site L) : BM (wk a b d) := by
  unfold wk
  refine (((bm_nn a).conj.mul (bm_nn b).conj).mul (bm_nn d)).sub ?_ |>.sub ?_
  · by_cases h : d = a
    · simp only [if_pos h]; exact (bm_nn b).conj
    · simp only [if_neg h]; exact BM.const 0
  · by_cases h : d = b
    · simp only [if_pos h]; exact (bm_nn a).conj
    · simp only [if_neg h]; exact BM.const 0

lemma bm_wc (a b d : Site L) : BM (wc a b d) := ((bm_nn a).conj.mul (bm_nn b).conj).mul (bm_nn d).conj

lemma conj_nn_mul (a : Site L) (p : Angles L × Angles L) : conj (nn a p) * nn a p = 1 := by
  rw [mul_comm, Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_nn]; norm_num

lemma wk_plain {a b d : Site L} (h1 : d ≠ a) (h2 : d ≠ b) (p : Angles L × Angles L) :
    wk a b d p = conj (nn a p) * conj (nn b p) * nn d p := by
  unfold wk; rw [if_neg h1, if_neg h2]; ring

lemma wk_diag (a : Site L) (p : Angles L × Angles L) : wk a a a p = -conj (nn a p) := by
  unfold wk
  rw [if_pos rfl, mul_assoc, conj_nn_mul]; ring

lemma wk_zero1 {a b : Site L} (h : a ≠ b) (p : Angles L × Angles L) : wk a b a p = 0 := by
  unfold wk
  rw [if_pos rfl, if_neg h, mul_right_comm, conj_nn_mul]; ring

lemma wk_zero2 {a b : Site L} (h : b ≠ a) (p : Angles L × Angles L) : wk a b b p = 0 := by
  unfold wk
  rw [if_pos rfl, if_neg h, mul_assoc, conj_nn_mul]; ring

lemma sv (a w : Site L) : (Pi.single a (1:ℤ) : Site L → ℤ) w = if w = a then 1 else 0 := by
  rw [Pi.single_apply]

lemma norm_int_le_one {f : Angles L × Angles L → ℂ} (h : ∀ p, ‖f p‖ ≤ 1) (hf : BM f) : ‖∫ p, f p ∂P‖ ≤ 1 := by
  refine (norm_integral_le_integral_norm _).trans ?_
  refine (integral_mono hf.integrable_norm (integrable_const (1:ℝ)) h).trans ?_
  simp

lemma norm_wk (a b d : Site L) (p : Angles L × Angles L) : ‖wk a b d p‖ ≤ 1 := by
  by_cases h1 : d = a
  · subst h1
    by_cases h2 : d = b
    · subst h2; rw [wk_diag, norm_neg, RCLike.norm_conj, norm_nn]
    · rw [wk_zero1 h2]; simp
  · by_cases h2 : d = b
    · subst h2; rw [wk_zero2 h1]; simp
    · rw [wk_plain h1 h2]; simp [norm_nn]

lemma norm_wc (a b d : Site L) (p : Angles L × Angles L) : ‖wc a b d p‖ ≤ 1 := by
  unfold wc; simp [norm_nn]

lemma int_wk_wk (a b d a' b' d' : Site L) (h1 : ¬(a = a' ∧ b = b' ∧ d = d')) (h2 : ¬(a = b' ∧ b = a' ∧ d = d')) :
    ∫ p, wk a b d p * conj (wk a' b' d' p) ∂P = 0 := by
  by_cases c1 : d = a
  · subst c1
    by_cases c2 : d = b
    · subst c2
      by_cases c3 : d' = a'
      · subst c3
        by_cases c4 : d' = b'
        · subst c4
          have hne : d' ≠ d := fun h => h1 ⟨h.symm, h.symm, h.symm⟩
          simp only [wk_diag, map_neg, Complex.conj_conj, neg_mul_neg]
          have := ex_nn_conj (P := P) d' d
          rw [if_neg hne] at this
          rw [← this]; congr 1; funext p; ring
        · simp [wk_zero1 c4]
      · by_cases c4 : d' = b'
        · subst c4; simp [wk_zero2 c3]
        · simp only [wk_diag, wk_plain c3 c4, map_mul, Complex.conj_conj, neg_mul]
          rw [integral_neg, neg_eq_zero]
          simp only [nn_conj_eq_single d, nn_eq_single a', nn_eq_single b', nn_conj_eq_single d', exp_mul_exp]
          rw [integral_exp_fst, if_neg]
          intro h0
          have := congrFun h0 d'
          simp only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply, sv, if_true, if_neg c3, if_neg c4] at this
          split_ifs at this <;> omega
    · simp [wk_zero1 c2]
  · by_cases c2 : d = b
    · subst c2; simp [wk_zero2 c1]
    · by_cases c3 : d' = a'
      · subst c3
        by_cases c4 : d' = b'
        · subst c4
          simp only [wk_diag, wk_plain c1 c2, map_neg, Complex.conj_conj, mul_neg]
          rw [integral_neg, neg_eq_zero]
          simp only [nn_conj_eq_single a, nn_conj_eq_single b, nn_eq_single d, nn_eq_single d', exp_mul_exp]
          rw [integral_exp_fst, if_neg]
          intro h0
          have := congrFun h0 d
          simp only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply, sv, if_true, if_neg c1, if_neg c2] at this
          split_ifs at this <;> omega
        · simp [wk_zero1 c4]
      · by_cases c4 : d' = b'
        · subst c4; simp [wk_zero2 c3]
        · simp only [wk_plain c1 c2, wk_plain c3 c4, map_mul, Complex.conj_conj]
          simp only [nn_conj_eq_single a, nn_conj_eq_single b, nn_eq_single d, nn_eq_single a', nn_eq_single b',
            nn_conj_eq_single d', exp_mul_exp]
          rw [integral_exp_fst, if_neg]
          intro h0
          have hv : ∀ w, -(if w = a then (1:ℤ) else 0) + -(if w = b then 1 else 0) + (if w = d then 1 else 0) +
              ((if w = a' then 1 else 0) + (if w = b' then 1 else 0) + -(if w = d' then 1 else 0)) = 0 := by
            intro w
            have := congrFun h0 w
            simpa only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply, sv] using this
          have hdd : d = d' := by
            by_contra hne
            have := hv d
            simp only [if_true, if_neg c1, if_neg c2, if_neg hne] at this
            split_ifs at this <;> omega
          subst hdd
          rcases pair_eq (b := a) (c := b) (x := a') (y := b') (fun w => by have := hv w; linarith) with h | h
          · exact h1 ⟨h.1, h.2, rfl⟩
          · exact h2 ⟨h.1, h.2, rfl⟩

lemma int_wc_wc (a b d a' b' d' : Site L)
    (h : ¬((a = a' ∧ ((b = b' ∧ d = d') ∨ (b = d' ∧ d = b'))) ∨ (a = b' ∧ ((b = a' ∧ d = d') ∨ (b = d' ∧ d = a'))) ∨
      (a = d' ∧ ((b = a' ∧ d = b') ∨ (b = b' ∧ d = a'))))) :
    ∫ p, wc a b d p * conj (wc a' b' d' p) ∂P = 0 := by
  unfold wc
  simp only [map_mul, Complex.conj_conj, nn_conj_eq_single a, nn_conj_eq_single b, nn_conj_eq_single d, nn_eq_single a', nn_eq_single b',
            nn_eq_single d', exp_mul_exp]
  rw [integral_exp_fst, if_neg]
  intro h0
  have hv : ∀ w, -(if w = a then (1:ℤ) else 0) + -(if w = b then 1 else 0) + -(if w = d then 1 else 0) +
      ((if w = a' then 1 else 0) + (if w = b' then 1 else 0) + (if w = d' then 1 else 0)) = 0 := by
    intro w
    have := congrFun h0 w
    simpa only [Pi.add_apply, Pi.neg_apply, Pi.zero_apply, sv] using this
  exact h (triple_eq fun w => by have := hv w; linarith)

/-- translation covariant almost orthogonal cubic families -/
structure Fam (P : Measure (Angles L × Angles L)) (e : Site L → Site L → Site L → Angles L × Angles L → ℂ) (R : ℝ) : Prop where
  bm : ∀ a b d, BM (e a b d)
  shift : ∀ a b d z p, e a b d (shiftP z p) = e (a + z) (b + z) (d + z) p
  bound : ∀ c : Site L → Site L → Site L → ℝ, ∫ p, ‖∑ a, ∑ b, ∑ d, (c a b d : ℂ) * e a b d p‖ ^ 2 ∂P ≤ R * ∑ a, ∑ b, ∑ d, c a b d ^ 2

lemma fam_wk : Fam P (wk (L := L)) 2 where
  bm := bm_wk
  shift := by
    intro a b d z p
    unfold wk
    simp only [nn_act, add_left_inj]
  bound := by
    intro c
    have := schur (P := P) (ι := Site L × Site L × Site L) (fun i p => wk i.1 i.2.1 i.2.2 p)
      (fun i => bm_wk _ _ _)
      (fun i j => (if j = i then 1 else 0) + (if j = (i.2.1, i.1, i.2.2) then 1 else 0))
      (fun i j => by
        obtain ⟨a, b, d⟩ := i
        obtain ⟨a', b', d'⟩ := j
        simp only [Prod.mk.injEq]
        by_cases h1 : a = a' ∧ b = b' ∧ d = d'
        · have h1' : a' = a ∧ b' = b ∧ d' = d := ⟨h1.1.symm, h1.2.1.symm, h1.2.2.symm⟩
          rw [if_pos h1']
          have := norm_int_le_one (P := P) (f := fun p => wk a b d p * conj (wk a' b' d' p)) (fun p => by
            rw [norm_mul, RCLike.norm_conj]
            exact mul_le_one₀ (norm_wk _ _ _ _) (norm_nonneg _) (norm_wk _ _ _ _)) ((bm_wk _ _ _).mul (bm_wk _ _ _).conj)
          refine this.trans ?_
          split_ifs <;> norm_num
        · by_cases h2 : a = b' ∧ b = a' ∧ d = d'
          · have h2' : a' = b ∧ b' = a ∧ d' = d := ⟨h2.2.1.symm, h2.1.symm, h2.2.2.symm⟩
            rw [if_pos h2']
            have := norm_int_le_one (P := P) (f := fun p => wk a b d p * conj (wk a' b' d' p)) (fun p => by
              rw [norm_mul, RCLike.norm_conj]
              exact mul_le_one₀ (norm_wk _ _ _ _) (norm_nonneg _) (norm_wk _ _ _ _)) ((bm_wk _ _ _).mul (bm_wk _ _ _).conj)
            refine this.trans ?_
            split_ifs <;> norm_num
          · rw [int_wk_wk a b d a' b' d' h1 h2, norm_zero]
            positivity)
      2 (fun i => by
        rw [Finset.sum_add_distrib]
        simp; norm_num) (fun j => by
        rw [Finset.sum_add_distrib, sum_ind (fun i : Site L × Site L × Site L => i) (fun i => i) (fun i j => eq_comm),
          sum_ind (fun i : Site L × Site L × Site L => (i.2.1, i.1, i.2.2)) (fun i => (i.2.1, i.1, i.2.2)) (fun i j => by
            constructor <;> · rintro rfl; rfl)]
        norm_num) (fun i => (c i.1 i.2.1 i.2.2 : ℂ))
    simp only [Fintype.sum_prod_type] at this
    refine this.trans (le_of_eq ?_)
    congr 1
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun d _ => ?_
    rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]

lemma fam_wc : Fam P (wc (L := L)) 6 where
  bm := bm_wc
  shift := by
    intro a b d z p
    unfold wc
    simp only [nn_act]
  bound := by
    intro c
    have := schur (P := P) (ι := Site L × Site L × Site L) (fun i p => wc i.1 i.2.1 i.2.2 p)
      (fun i => bm_wc _ _ _)
      (fun i j => ((if j = i then 1 else 0) + (if j = (i.1, i.2.2, i.2.1) then 1 else 0)) +
        ((if j = (i.2.1, i.1, i.2.2) then 1 else 0) + (if j = (i.2.2, i.1, i.2.1) then 1 else 0)) +
        ((if j = (i.2.1, i.2.2, i.1) then 1 else 0) + (if j = (i.2.2, i.2.1, i.1) then 1 else 0)))
      (fun i j => by
        obtain ⟨a, b, d⟩ := i
        obtain ⟨a', b', d'⟩ := j
        simp only [Prod.mk.injEq]
        by_cases h : ((a = a' ∧ ((b = b' ∧ d = d') ∨ (b = d' ∧ d = b'))) ∨ (a = b' ∧ ((b = a' ∧ d = d') ∨ (b = d' ∧ d = a'))) ∨
          (a = d' ∧ ((b = a' ∧ d = b') ∨ (b = b' ∧ d = a'))))
        · have := norm_int_le_one (P := P) (f := fun p => wc a b d p * conj (wc a' b' d' p)) (fun p => by
            rw [norm_mul, RCLike.norm_conj]
            exact mul_le_one₀ (norm_wc _ _ _ _) (norm_nonneg _) (norm_wc _ _ _ _)) ((bm_wc _ _ _).mul (bm_wc _ _ _).conj)
          refine this.trans ?_
          have hnn : ∀ q : Prop, ∀ [Decidable q], (0:ℝ) ≤ if q then 1 else 0 := fun q _ => by split_ifs <;> norm_num
          have n1 := hnn (a' = a ∧ b' = b ∧ d' = d)
          have n2 := hnn (a' = a ∧ b' = d ∧ d' = b)
          have n3 := hnn (a' = b ∧ b' = a ∧ d' = d)
          have n4 := hnn (a' = d ∧ b' = a ∧ d' = b)
          have n5 := hnn (a' = b ∧ b' = d ∧ d' = a)
          have n6 := hnn (a' = d ∧ b' = b ∧ d' = a)
          rcases h with ⟨h1, ⟨h2, h3⟩ | ⟨h2, h3⟩⟩ | ⟨h1, ⟨h2, h3⟩ | ⟨h2, h3⟩⟩ | ⟨h1, ⟨h2, h3⟩ | ⟨h2, h3⟩⟩
          · rw [if_pos (show a' = a ∧ b' = b ∧ d' = d from ⟨h1.symm, h2.symm, h3.symm⟩)]; linarith
          · rw [if_pos (show a' = a ∧ b' = d ∧ d' = b from ⟨h1.symm, h3.symm, h2.symm⟩)]; linarith
          · rw [if_pos (show a' = b ∧ b' = a ∧ d' = d from ⟨h2.symm, h1.symm, h3.symm⟩)]; linarith
          · rw [if_pos (show a' = d ∧ b' = a ∧ d' = b from ⟨h3.symm, h1.symm, h2.symm⟩)]; linarith
          · rw [if_pos (show a' = b ∧ b' = d ∧ d' = a from ⟨h2.symm, h3.symm, h1.symm⟩)]; linarith
          · rw [if_pos (show a' = d ∧ b' = b ∧ d' = a from ⟨h3.symm, h2.symm, h1.symm⟩)]; linarith
        · rw [int_wc_wc a b d a' b' d' h, norm_zero]
          positivity)
      6 (fun i => by
        simp only [Finset.sum_add_distrib]
        simp; norm_num) (fun j => by
        simp only [Finset.sum_add_distrib]
        rw [sum_ind (fun i : Site L × Site L × Site L => i) (fun i => i) (fun i j => eq_comm),
          sum_ind (fun i : Site L × Site L × Site L => (i.1, i.2.2, i.2.1)) (fun i => (i.1, i.2.2, i.2.1)) (fun i j => by
            constructor <;> · rintro rfl; rfl),
          sum_ind (fun i : Site L × Site L × Site L => (i.2.1, i.1, i.2.2)) (fun i => (i.2.1, i.1, i.2.2)) (fun i j => by
            constructor <;> · rintro rfl; rfl),
          sum_ind (fun i : Site L × Site L × Site L => (i.2.2, i.1, i.2.1)) (fun i => (i.2.1, i.2.2, i.1)) (fun i j => by
            constructor <;> · rintro rfl; rfl),
          sum_ind (fun i : Site L × Site L × Site L => (i.2.1, i.2.2, i.1)) (fun i => (i.2.2, i.1, i.2.1)) (fun i j => by
            constructor <;> · rintro rfl; rfl),
          sum_ind (fun i : Site L × Site L × Site L => (i.2.2, i.2.1, i.1)) (fun i => (i.2.2, i.2.1, i.1)) (fun i j => by
            constructor <;> · rintro rfl; rfl)]
        norm_num) (fun i => (c i.1 i.2.1 i.2.2 : ℂ))
    simp only [Fintype.sum_prod_type] at this
    refine this.trans (le_of_eq ?_)
    congr 1
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun d _ => ?_
    rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]

end cubic

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section cubforms
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P]

/-- sum of translates of a quadratic form -/
noncomputable def AB (B : Finset (Site L)) (f g : Site L → ℝ) (p : Angles L × Angles L) : ℂ := ∑ x ∈ B, Qf f g (shiftP (-x) p)

def ker (B : Finset (Site L)) (f g : Site L → ℝ) (a b : Site L) : ℝ := ∑ x ∈ B, f (a + x) * g (b + x)

noncomputable def Cub (e : Site L → Site L → Site L → Angles L × Angles L → ℂ) (c : Site L → Site L → Site L → ℝ)
    (p : Angles L × Angles L) : ℂ := ∑ a, ∑ b, ∑ d, (c a b d : ℂ) * e a b d p

/-- contraction coefficient -/
def cf (f β : Site L → ℝ) (x : Site L) : ℝ := ∑ y, f (y + x) * β y

lemma conj_Ps_neg (f : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) :
    conj (Ps f (-x) p) = ∑ a, (f (a + x) : ℂ) * conj (nn a p) := by
  unfold Ps
  rw [map_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [map_mul, Complex.conj_ofReal, sub_neg_eq_add]

lemma Qf_act (f g : Site L → ℝ) (x : Site L) (p : Angles L × Angles L) :
    Qf f g (shiftP x p) = conj (Ps f x p) * conj (Ps g x p) := by
  unfold Qf; rw [Ps_act, Ps_act, zero_add]

lemma AB_eq (B : Finset (Site L)) (f g : Site L → ℝ) (p : Angles L × Angles L) :
    AB B f g p = ∑ a, ∑ b, (ker B f g a b : ℂ) * (conj (nn a p) * conj (nn b p)) := by
  unfold AB ker
  have h1 : ∀ x, Qf f g (shiftP (-x) p) = ∑ a, ∑ b, ((f (a + x) * g (b + x) : ℝ) : ℂ) * (conj (nn a p) * conj (nn b p)) := by
    intro x
    rw [Qf_act, conj_Ps_neg, conj_Ps_neg, Finset.sum_mul_sum]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by push_cast; ring
  simp only [h1]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [Complex.ofReal_sum, Finset.sum_mul]

lemma bm_AB (B : Finset (Site L)) (f g : Site L → ℝ) : BM (AB B f g) :=
  BM.sum _ fun x _ => (bm_Qf f g).comp (shiftP (-x)).measurable

lemma bm_Cub {e : Site L → Site L → Site L → Angles L × Angles L → ℂ} {R : ℝ} (he : Fam P e R) (c : Site L → Site L → Site L → ℝ) : BM (Cub e c) :=
  BM.sum _ fun a _ => BM.sum _ fun b _ => BM.sum _ fun d _ => (BM.const _).mul (he.bm a b d)

lemma AB_mul (B : Finset (Site L)) (f g β : Site L → ℝ) (p : Angles L × Angles L) :
    AB B f g p * Ps β 0 p = Cub wk (fun a b d => ker B f g a b * β d) p + ∑ x ∈ B, (cf f β x : ℂ) * conj (Ps g (-x) p) +
      ∑ x ∈ B, (cf g β x : ℂ) * conj (Ps f (-x) p) := by
  have h0 : AB B f g p * Ps β 0 p = ∑ a, ∑ b, ∑ d, ((ker B f g a b * β d : ℝ) : ℂ) * (conj (nn a p) * conj (nn b p) * nn d p) := by
    rw [AB_eq, Finset.sum_mul]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun b _ => ?_
    unfold Ps
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [sub_zero]; push_cast; ring
  have h1 : ∀ a b d : Site L, ((ker B f g a b * β d : ℝ) : ℂ) * (conj (nn a p) * conj (nn b p) * nn d p) =
      ((ker B f g a b * β d : ℝ) : ℂ) * wk a b d p + ((ker B f g a b * β d : ℝ) : ℂ) * (if d = a then conj (nn b p) else 0) +
        ((ker B f g a b * β d : ℝ) : ℂ) * (if d = b then conj (nn a p) else 0) := by
    intro a b d; unfold wk; ring
  rw [h0]
  simp only [h1, Finset.sum_add_distrib]
  unfold Cub
  congr 1
  · congr 1
    have e1 : ∀ a b : Site L, ∑ d, ((ker B f g a b * β d : ℝ) : ℂ) * (if d = a then conj (nn b p) else 0) =
        ((ker B f g a b * β a : ℝ) : ℂ) * conj (nn b p) := by
      intro a b; simp
    simp only [e1]
    unfold ker cf
    simp only [conj_Ps_neg]
    have e2 : ∀ x : Site L, ((∑ y, f (y + x) * β y : ℝ) : ℂ) * ∑ a, (g (a + x) : ℂ) * conj (nn a p) =
        ∑ a, ∑ b, ((f (a + x) * g (b + x) * β a : ℝ) : ℂ) * conj (nn b p) := by
      intro x
      rw [Complex.ofReal_sum, Finset.sum_mul_sum]
      exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by push_cast; ring
    simp only [e2]
    rw [Finset.sum_comm (s := B)]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm (s := B)]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_mul, Complex.ofReal_sum, Finset.sum_mul]
  · have e1 : ∀ a b : Site L, ∑ d, ((ker B f g a b * β d : ℝ) : ℂ) * (if d = b then conj (nn a p) else 0) =
        ((ker B f g a b * β b : ℝ) : ℂ) * conj (nn a p) := by
      intro a b; simp
    simp only [e1]
    unfold ker cf
    simp only [conj_Ps_neg]
    have e2 : ∀ x : Site L, ((∑ y, g (y + x) * β y : ℝ) : ℂ) * ∑ a, (f (a + x) : ℂ) * conj (nn a p) =
        ∑ a, ∑ b, ((f (a + x) * g (b + x) * β b : ℝ) : ℂ) * conj (nn a p) := by
      intro x
      rw [Complex.ofReal_sum, Finset.sum_mul_sum, Finset.sum_comm]
      exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by push_cast; ring
    simp only [e2]
    rw [Finset.sum_comm (s := B)]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm (s := B)]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_mul, Complex.ofReal_sum, Finset.sum_mul]

lemma AB_mul_conj (B : Finset (Site L)) (f g β : Site L → ℝ) (p : Angles L × Angles L) :
    AB B f g p * conj (Ps β 0 p) = Cub wc (fun a b d => ker B f g a b * β d) p := by
  rw [AB_eq, Finset.sum_mul]
  unfold Cub
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun b _ => ?_
  unfold Ps wc
  rw [map_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [map_mul, Complex.conj_ofReal, sub_zero]; push_cast; ring

/-! ### Kernel bounds -/

lemma l2_mul_sq (u : Site L → ℝ) : ∑ y, u y ^ 2 = l2 u ^ 2 := (l2_sq u).symm

lemma ker_hs1 (B : Finset (Site L)) (f g : Site L → ℝ) : ∑ a, ∑ b, ker B f g a b ^ 2 ≤ (B.card * (l2 f * l2 g)) ^ 2 := by
  have h1 : ∀ a b, ker B f g a b ^ 2 ≤ B.card * ∑ x ∈ B, f (a + x) ^ 2 * g (b + x) ^ 2 := by
    intro a b
    unfold ker
    have := sq_sum_le_card_mul_sum_sq (s := B) (f := fun x => f (a + x) * g (b + x))
    refine this.trans (le_of_eq ?_)
    congr 1
    exact Finset.sum_congr rfl fun x _ => by ring
  calc _ ≤ ∑ a, ∑ b, (B.card : ℝ) * ∑ x ∈ B, f (a + x) ^ 2 * g (b + x) ^ 2 :=
        Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun b _ => h1 a b
    _ = (B.card : ℝ) * ∑ x ∈ B, (∑ a, f (a + x) ^ 2) * (∑ b, g (b + x) ^ 2) := by
        simp only [Finset.sum_mul_sum]
        simp only [Finset.mul_sum]
        rw [Finset.sum_comm (s := B)]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_comm (s := B)]
    _ = _ := by
        have : ∀ x ∈ B, (∑ a, f (a + x) ^ 2) * (∑ b, g (b + x) ^ 2) = l2 f ^ 2 * l2 g ^ 2 := by
          intro x _
          rw [sum_shift (fun y => f y ^ 2) x, sum_shift (fun y => g y ^ 2) x, l2_sq, l2_sq]
        rw [Finset.sum_congr rfl this, Finset.sum_const, nsmul_eq_mul]; ring

lemma ker_hs2 (B : Finset (Site L)) (f g : Site L → ℝ) {κ : ℝ} (hκ : 0 ≤ κ) (hg : Op g κ) :
    ∑ a, ∑ b, ker B f g a b ^ 2 ≤ (√(B.card) * (κ * l2 f)) ^ 2 := by
  refine (sum_kernel_sq f g hg B).trans (le_of_eq ?_)
  rw [mul_pow, mul_pow, l2_sq, Real.sq_sqrt (Nat.cast_nonneg _)]; ring

/-- operator bound for the translates of the quadratic kernel -/
lemma ker_op2 (B : Finset (Site L)) (f g : Site L → ℝ) {κ : ℝ} (hg : Op g κ) (F : Site L → ℝ) :
    ∑ a, ∑ b, (∑ x, F x * ker B f g (a + x) (b + x)) ^ 2 ≤ (B.card * (κ * l2 f)) ^ 2 * ∑ x, F x ^ 2 := by
  have base : ∀ G : Site L → ℝ, ∑ a, ∑ b, (∑ x, G x * (f (a + x) * g (b + x))) ^ 2 ≤ κ ^ 2 * (l2 f ^ 2 * ∑ x, G x ^ 2) := by
    intro G
    have h1 : ∀ a, ∑ b, (∑ x, G x * (f (a + x) * g (b + x))) ^ 2 ≤ κ ^ 2 * ∑ x, G x ^ 2 * f (a + x) ^ 2 := by
      intro a
      have h := hg (fun x => G (-x) * f (a - x))
      have e1 : ∀ b, ∑ x, (G (-x) * f (a - x)) * g (b - x) = ∑ x, G x * (f (a + x) * g (b + x)) := by
        intro b
        refine Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => ?_)
        simp only [Equiv.neg_apply, ← sub_eq_add_neg]; ring
      have e2 : ∑ x, (G (-x) * f (a - x)) ^ 2 = ∑ x, G x ^ 2 * f (a + x) ^ 2 := by
        refine Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => ?_)
        simp only [Equiv.neg_apply, ← sub_eq_add_neg]; ring
      simp only [e1, e2] at h
      exact h
    calc _ ≤ ∑ a, κ ^ 2 * ∑ x, G x ^ 2 * f (a + x) ^ 2 := Finset.sum_le_sum fun a _ => h1 a
      _ = κ ^ 2 * ∑ x, G x ^ 2 * ∑ a, f (a + x) ^ 2 := by
          rw [← Finset.mul_sum, Finset.sum_comm]
          congr 1
          exact Finset.sum_congr rfl fun x _ => by rw [Finset.mul_sum]
      _ = _ := by
          congr 1
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun x _ => ?_
          rw [sum_shift (fun y => f y ^ 2) x, ← l2_sq]; ring
  have h1 : ∀ a b, (∑ x, F x * ker B f g (a + x) (b + x)) ^ 2 ≤
      B.card * ∑ w ∈ B, (∑ x, F x * (f (a + w + x) * g (b + w + x))) ^ 2 := by
    intro a b
    have e : ∑ x, F x * ker B f g (a + x) (b + x) = ∑ w ∈ B, ∑ x, F x * (f (a + w + x) * g (b + w + x)) := by
      unfold ker
      simp only [Finset.mul_sum]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun w _ => Finset.sum_congr rfl fun x _ => ?_
      rw [add_right_comm a x w, add_right_comm b x w]
    rw [e]
    exact sq_sum_le_card_mul_sum_sq
  calc _ ≤ ∑ a, ∑ b, (B.card : ℝ) * ∑ w ∈ B, (∑ x, F x * (f (a + w + x) * g (b + w + x))) ^ 2 :=
        Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun b _ => h1 a b
    _ = (B.card : ℝ) * ∑ w ∈ B, ∑ a, ∑ b, (∑ x, F x * (f (a + w + x) * g (b + w + x))) ^ 2 := by
        simp only [Finset.mul_sum]
        rw [Finset.sum_comm (s := B)]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_comm (s := B)]
    _ ≤ (B.card : ℝ) * ∑ w ∈ B, κ ^ 2 * (l2 f ^ 2 * ∑ x, F x ^ 2) := by
        refine mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun w _ => ?_) (Nat.cast_nonneg _)
        have e : ∑ a, ∑ b, (∑ x, F x * (f (a + w + x) * g (b + w + x))) ^ 2 = ∑ a, ∑ b, (∑ x, F x * (f (a + x) * g (b + x))) ^ 2 := by
          rw [← sum_shift (fun a => ∑ b, (∑ x, F x * (f (a + x) * g (b + x))) ^ 2) w]
          refine Finset.sum_congr rfl fun a _ => ?_
          exact sum_shift (fun b => (∑ x, F x * (f (a + w + x) * g (b + x))) ^ 2) w
        rw [e]; exact base F
    _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]; ring

/-! ### Norms of cubic forms -/

lemma Fam.nm_le {e : Site L → Site L → Site L → Angles L × Angles L → ℂ} {R : ℝ} (hR : 0 ≤ R) (he : Fam P e R) (c : Site L → Site L → Site L → ℝ)
    {C : ℝ} (hC : 0 ≤ C) (hc : ∑ a, ∑ b, ∑ d, c a b d ^ 2 ≤ C ^ 2) : nm P (Cub e c) ≤ √R * C := by
  apply nm_le_of_sq (by positivity)
  refine (he.bound c).trans ?_
  rw [mul_pow, Real.sq_sqrt hR]
  exact mul_le_mul_of_nonneg_left hc hR

lemma prod_ker_sq (k2 : Site L → Site L → ℝ) (β : Site L → ℝ) :
    ∑ a, ∑ b, ∑ d, (k2 a b * β d) ^ 2 = (∑ a, ∑ b, k2 a b ^ 2) * l2 β ^ 2 := by
  rw [l2_sq, Finset.sum_mul]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun d _ => by ring

lemma Fam.nm_prod {e : Site L → Site L → Site L → Angles L × Angles L → ℂ} {R : ℝ} (hR : 0 ≤ R) (he : Fam P e R) (k2 : Site L → Site L → ℝ) (β : Site L → ℝ)
    {C : ℝ} (hC : 0 ≤ C) (hc : ∑ a, ∑ b, k2 a b ^ 2 ≤ C ^ 2) :
    nm P (Cub e fun a b d => k2 a b * β d) ≤ √R * (C * l2 β) := by
  apply he.nm_le hR _ (mul_nonneg hC (l2_nonneg _))
  rw [prod_ker_sq, mul_pow]
  exact mul_le_mul_of_nonneg_right hc (sq_nonneg _)

lemma Cub_act {e : Site L → Site L → Site L → Angles L × Angles L → ℂ} {R : ℝ} (he : Fam P e R) (c : Site L → Site L → Site L → ℝ) (x : Site L) (p : Angles L × Angles L) :
    Cub e c (shiftP (-x) p) = Cub e (fun a b d => c (a + x) (b + x) (d + x)) p := by
  unfold Cub
  simp only [he.shift]
  refine Fintype.sum_equiv (Equiv.addRight (-x)) _ _ (fun a => ?_)
  refine Fintype.sum_equiv (Equiv.addRight (-x)) _ _ (fun b => ?_)
  refine Fintype.sum_equiv (Equiv.addRight (-x)) _ _ (fun d => ?_)
  simp only [Equiv.coe_addRight, neg_add_cancel_right]

lemma Fam.sqc_prod {e : Site L → Site L → Site L → Angles L × Angles L → ℂ} {R : ℝ} (hR : 0 ≤ R) (he : Fam P e R) (k2 : Site L → Site L → ℝ) (β : Site L → ℝ)
    {κ₂ : ℝ} (hκ : 0 ≤ κ₂) (hk : ∀ F : Site L → ℝ, ∑ a, ∑ b, (∑ x, F x * k2 (a + x) (b + x)) ^ 2 ≤ κ₂ ^ 2 * ∑ x, F x ^ 2) :
    SqC P (fun z p => shiftP z p) (Cub e fun a b d => k2 a b * β d) (√R * (κ₂ * l2 β)) := by
  classical
  intro B
  have h1 : (fun p => ∑ x ∈ B, Cub e (fun a b d => k2 a b * β d) (shiftP (-x) p)) =
      Cub e (fun a b d => ∑ x ∈ B, k2 (a + x) (b + x) * β (d + x)) := by
    funext p
    simp only [Cub_act he]
    unfold Cub
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [Complex.ofReal_sum, Finset.sum_mul]
  simp only [h1]
  refine (he.nm_le hR _ (C := κ₂ * l2 β * √(B.card)) (mul_nonneg (mul_nonneg hκ (l2_nonneg _)) (Real.sqrt_nonneg _)) ?_).trans (le_of_eq (by ring))
  have e1 : ∑ a, ∑ b, ∑ d, (∑ x ∈ B, k2 (a + x) (b + x) * β (d + x)) ^ 2 =
      ∑ d, ∑ a, ∑ b, (∑ x, (if x ∈ B then β (d + x) else 0) * k2 (a + x) (b + x)) ^ 2 := by
    rw [Finset.sum_comm' (t' := Finset.univ) (s' := fun _ => Finset.univ) (by simp)]
    have : ∀ a b d : Site L, ∑ x ∈ B, k2 (a + x) (b + x) * β (d + x) = ∑ x, (if x ∈ B then β (d + x) else 0) * k2 (a + x) (b + x) := by
      intro a b d
      simp only [ite_mul, zero_mul]
      rw [Finset.sum_ite_mem, Finset.univ_inter]
      exact Finset.sum_congr rfl fun x _ => by ring
    simp only [this]
    rw [Finset.sum_comm]
    rw [Finset.sum_comm (s := Finset.univ) (t := Finset.univ) (f := fun d a => ∑ b, (∑ x, (if x ∈ B then β (d + x) else 0) * k2 (a + x) (b + x)) ^ 2)]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm]
  rw [e1]
  calc _ ≤ ∑ d, κ₂ ^ 2 * ∑ x, (if x ∈ B then β (d + x) else 0) ^ 2 := Finset.sum_le_sum fun d _ => hk _
    _ = κ₂ ^ 2 * ∑ x ∈ B, ∑ d, β (d + x) ^ 2 := by
        rw [← Finset.mul_sum, Finset.sum_comm]
        congr 1
        have : ∀ x : Site L, ∑ d, (if x ∈ B then β (d + x) else 0) ^ 2 = if x ∈ B then ∑ d, β (d + x) ^ 2 else 0 := by
          intro x; split_ifs <;> simp
        simp only [this]
        rw [Finset.sum_ite_mem, Finset.univ_inter]
    _ = _ := by
        have : ∀ x ∈ B, ∑ d, β (d + x) ^ 2 = l2 β ^ 2 := fun x _ => by rw [sum_shift (fun y => β y ^ 2) x, l2_sq]
        rw [Finset.sum_congr rfl this, Finset.sum_const, nsmul_eq_mul, mul_pow, mul_pow, Real.sq_sqrt (Nat.cast_nonneg _)]; ring

/-! ### Contraction coefficients -/

lemma cf_le (f β : Site L → ℝ) (x : Site L) : |cf f β x| ≤ l2 f * l2 β := by
  unfold cf
  rw [abs_le]
  have h1 := sum_mul_le_l2 (fun y => f (y + x)) β
  have h2 := sum_mul_le_l2 (fun y => -f (y + x)) β
  have e1 : l2 (fun y => f (y + x)) = l2 f := by unfold l2; rw [sum_shift (fun y => f y ^ 2) x]
  have e2 : l2 (fun y => -f (y + x)) = l2 f := by unfold l2; simp only [neg_sq]; rw [sum_shift (fun y => f y ^ 2) x]
  rw [e1] at h1
  rw [e2] at h2
  simp only [neg_mul, Finset.sum_neg_distrib] at h2
  exact ⟨by linarith, h1⟩

lemma sum_cf_le1 (B : Finset (Site L)) (f β : Site L → ℝ) : ∑ x ∈ B, |cf f β x| ≤ B.card * (l2 f * l2 β) := by
  refine (Finset.sum_le_sum fun x _ => cf_le f β x).trans (le_of_eq ?_)
  rw [Finset.sum_const, nsmul_eq_mul]

lemma sum_cf_le2 (B : Finset (Site L)) (f β : Site L → ℝ) {κ : ℝ} (hκ : 0 ≤ κ) (hf : Op f κ) :
    ∑ x ∈ B, |cf f β x| ≤ √(B.card) * (κ * l2 β) := by
  have h1 : ∑ x, cf f β x ^ 2 ≤ (κ * l2 β) ^ 2 := by
    have h := hf (fun x => β (-x))
    have e1 : ∀ y, ∑ x, β (-x) * f (y - x) = cf f β y := by
      intro y
      unfold cf
      refine Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => ?_)
      simp only [Equiv.neg_apply]
      rw [neg_add_eq_sub]; ring
    have e2 : ∑ x, β (-x) ^ 2 = l2 β ^ 2 := by
      rw [l2_sq]
      exact Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => by simp only [Equiv.neg_apply])
    simp only [e1, e2] at h
    rw [mul_pow]; exact h
  have h2 : (∑ x ∈ B, |cf f β x|) ^ 2 ≤ (√(B.card) * (κ * l2 β)) ^ 2 := by
    refine (sq_sum_le_card_mul_sum_sq (s := B) (f := fun x => |cf f β x|)).trans ?_
    rw [mul_pow, Real.sq_sqrt (Nat.cast_nonneg _)]
    refine mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _)
    simp only [sq_abs]
    exact (Finset.sum_le_univ_sum_of_nonneg fun x => sq_nonneg _).trans h1
  exact (pow_le_pow_iff_left₀ (Finset.sum_nonneg fun x _ => abs_nonneg _)
    (mul_nonneg (Real.sqrt_nonneg _) (mul_nonneg hκ (l2_nonneg _))) two_ne_zero).1 h2

end cubforms

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

/-- Parameters: `J` is the number of mass scales, `Lam` a large logarithmic parameter. -/
structure Par (H : ℝ) (J : ℕ) (Lam : ℝ) : Prop where
  hH : 0 < H
  hH1 : H ≤ 1
  one : 1 ≤ J
  hJ : (J:ℝ) + 1 ≤ Lam
  big : 10 ^ 8 ≤ Lam
  up : H * √8 ^ J * Lam ^ 3 ≤ 1
  lo : 1 ≤ H * √8 ^ J * Lam ^ 4
  tiny : 179 * Real.exp (-(100 * Lam / 8)) ≤ H ^ 2

section addnorm
variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P]

lemma BM.nrm {f : Ω → ℂ} (hf : BM f) : BM (fun ω => ((‖f ω‖ : ℝ) : ℂ)) := by
  obtain ⟨C, hC⟩ := hf.bdd
  exact ⟨Complex.measurable_ofReal.comp hf.meas.norm, C, fun ω => by rw [Complex.norm_real, norm_norm]; exact hC ω⟩

lemma nm_nrm (f : Ω → ℂ) : nm P (fun ω => ((‖f ω‖ : ℝ) : ℂ)) = nm P f :=
  nm_congr_norm fun ω => by rw [Complex.norm_real, norm_norm]

lemma nm_le_add_of {f g h : Ω → ℂ} (hf : BM f) (hg : BM g) (hh : BM h) (H : ∀ ω, ‖f ω‖ ≤ ‖g ω‖ + ‖h ω‖) : nm P f ≤ nm P g + nm P h := by
  rw [← nm_nrm g, ← nm_nrm h]
  refine le_trans ?_ (nm_add_le (BM.nrm hg) (BM.nrm hh))
  have := nm_mono (P := P) (c := 1) (by norm_num) hf ((BM.nrm hg).add (BM.nrm hh)) (fun ω => by
    rw [one_mul, ← Complex.ofReal_add, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    exact H ω)
  rwa [one_mul] at this

end addnorm

section rems
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P] {H : ℝ}

/-- dyadic increment of the linear field -/
noncomputable def Dl (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) : ℂ := Ps (inc (2 ^ q • unit i) G) 0 p

/-- second order remainder of the spin increment over the distance `2^q` -/
noncomputable def rm (H : ℝ) (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) : ℂ :=
  ss (2 ^ q • unit i) p - ss 0 p - (H / 2 : ℂ) * (Dl G i q p - VV p * conj (Dl G i q p))

lemma bm_Dl (G : Site L → ℝ) (i : Fin 3) (q : ℕ) : BM (Dl G i q) := bm_Ps _ _
lemma bm_rm (H : ℝ) (G : Site L → ℝ) (i : Fin 3) (q : ℕ) : BM (rm H G i q) :=
  ((bm_ss _).sub (bm_ss _)).sub ((BM.const _).mul ((bm_Dl G i q).sub (bm_VV.mul (bm_Dl G i q).conj)))

lemma norm_VV (p : Angles L × Angles L) : ‖VV p‖ = 1 := by unfold VV; rw [norm_mul, norm_ss]; norm_num

lemma norm_lin_le (hH : 0 ≤ H) (D : ℂ) (p : Angles L × Angles L) : ‖(H / 2 : ℂ) * (D - VV p * conj D)‖ ≤ H * ‖D‖ := by
  rw [norm_mul]
  have h1 : ‖D - VV p * conj D‖ ≤ 2 * ‖D‖ := by
    refine (norm_sub_le _ _).trans ?_
    rw [norm_mul, norm_VV, RCLike.norm_conj]; linarith
  have h2 : ‖(H / 2 : ℂ)‖ = H / 2 := by
    rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH]; norm_num
  rw [h2]
  calc H / 2 * ‖D - VV p * conj D‖ ≤ H / 2 * (2 * ‖D‖) := mul_le_mul_of_nonneg_left h1 (by linarith)
    _ = _ := by ring

lemma norm_rm_le (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) :
    ‖rm H G i q p‖ ≤ 2 + H * ‖Dl G i q p‖ := by
  unfold rm
  refine (norm_sub_le _ _).trans (add_le_add ((norm_sub_le _ _).trans ?_) (norm_lin_le hH _ p))
  rw [norm_ss, norm_ss]; norm_num

lemma norm_inc_le (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) :
    ‖ss (2 ^ q • unit i) p - ss 0 p‖ ≤ H * ‖Dl G i q p‖ + ‖rm H G i q p‖ := by
  have e : ss (2 ^ q • unit i) p - ss 0 p = (H / 2 : ℂ) * (Dl G i q p - VV p * conj (Dl G i q p)) + rm H G i q p := by
    unfold rm; ring
  rw [e]
  exact (norm_add_le _ _).trans (add_le_add (norm_lin_le hH _ p) le_rfl)

lemma norm_VV_inc_le (G : Site L → ℝ) (hH : 0 ≤ H) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) :
    ‖VV (shiftP (2 ^ q • unit i) p) - VV p‖ ≤ 2 * (H * ‖Dl G i q p‖ + ‖rm H G i q p‖) := by
  unfold VV
  rw [ss_act, zero_add]
  have : ss (2 ^ q • unit i) p * ss (2 ^ q • unit i) p - ss 0 p * ss 0 p = (ss (2 ^ q • unit i) p + ss 0 p) * (ss (2 ^ q • unit i) p - ss 0 p) := by ring
  rw [this, norm_mul]
  refine mul_le_mul ?_ (norm_inc_le hH G i q p) (norm_nonneg _) (by norm_num)
  refine (norm_add_le _ _).trans ?_
  rw [norm_ss, norm_ss]; norm_num

lemma Dl_act (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (z : Site L) (p : Angles L × Angles L) :
    Dl G i q (shiftP z p) = Ps (inc (2 ^ q • unit i) G) z p := by
  unfold Dl; rw [Ps_act, zero_add]

lemma Dl_succ (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) :
    Dl G i (q + 1) p = Dl G i q p + Dl G i q (shiftP (2 ^ q • unit i) p) := by
  have h : ∀ (x : Site L) (p : Angles L × Angles L), Ps (inc x G) 0 p = Ps G x p - Ps G 0 p := fun x p => (Ps_sub_zero G x p).symm
  unfold Dl
  rw [h, h, h, Ps_act, Ps_act, zero_add]
  have e : (2 ^ (q + 1) • unit i : Site L) = 2 ^ q • unit i + 2 ^ q • unit i := by
    rw [← add_smul]; congr 1; rw [pow_succ]; ring
  rw [e]; ring

lemma rm_succ (G : Site L → ℝ) (i : Fin 3) (q : ℕ) (p : Angles L × Angles L) :
    rm H G i (q + 1) p = rm H G i q p + rm H G i q (shiftP (2 ^ q • unit i) p) +
      (-(H / 2 : ℂ)) * ((VV (shiftP (2 ^ q • unit i) p) - VV p) * conj (Dl G i q (shiftP (2 ^ q • unit i) p))) := by
  unfold rm
  rw [Dl_succ, ss_act, ss_act, zero_add, map_add]
  have e : (2 ^ (q + 1) • unit i : Site L) = 2 ^ q • unit i + 2 ^ q • unit i := by
    rw [← add_smul]; congr 1; rw [pow_succ]; ring
  rw [e]; ring

lemma sq2_le_sq8 {q J : ℕ} (hq : q ≤ 3 * J) : √2 ^ q ≤ √8 ^ J := by
  rw [sqrt8_pow']
  exact pow_le_pow_right₀ (Real.one_le_sqrt.2 (by norm_num)) hq

lemma l2_Dl {J q : ℕ} (hL : 8 ^ J ≤ L) (hq : q ≤ 3 * J) (i : Fin 3) : l2 (inc (2 ^ q • unit i) (Gj L J)) ≤ 90 * √2 ^ q :=
  l2_inc_line hL hq le_rfl i

lemma sqrt2_le : √2 ≤ 1.415 := Real.sqrt_le_iff.2 ⟨by norm_num, by norm_num⟩

section withpar
variable {J : ℕ} {Lam E : ℝ}

lemma Par.Lam0 (h : Par H J Lam) : 0 < Lam := lt_of_lt_of_le (by norm_num) h.big

lemma Par.hs (h : Par H J Lam) {q : ℕ} (hq : q ≤ 3 * J) : H * (90 * √2 ^ q) * (100 * Lam) ≤ 1 / Lam := by
  have h0 := h.Lam0
  have hb := h.big
  rw [le_div_iff₀ h0]
  have h1 := mul_le_mul_of_nonneg_left (sq2_le_sq8 hq) h.hH.le
  have h2 : 9000 * Lam ^ 2 ≤ Lam ^ 3 := by
    have : 0 < Lam ^ 2 := by positivity
    calc 9000 * Lam ^ 2 ≤ Lam * Lam ^ 2 := by gcongr; linarith
      _ = Lam ^ 3 := by ring
  calc H * (90 * √2 ^ q) * (100 * Lam) * Lam = (H * √2 ^ q) * (9000 * Lam ^ 2) := by ring
    _ ≤ (H * √8 ^ J) * Lam ^ 3 := by
        have := h.hH
        gcongr
    _ ≤ 1 := h.up

lemma Par.hs1 (h : Par H J Lam) {q : ℕ} (hq : q ≤ 3 * J) : H * (90 * √2 ^ q) ≤ 1 := by
  have h0 := h.Lam0
  have hb := h.big
  have h1 := h.hs hq
  have hH := h.hH
  have h2 : 0 ≤ H * (90 * √2 ^ q) := by positivity
  have h3 : 1 / Lam ≤ 1 := by rw [div_le_one h0]; linarith
  nlinarith

lemma nm_rm_mul (h : Par H J Lam) (hL : 8 ^ J ≤ L) (i : Fin 3) {q : ℕ} (hq : q ≤ 3 * J) (z : Site L) :
    nm P (fun p => rm H (Gj L J) i q p * Ps (inc (2 ^ q • unit i) (Gj L J)) z p) ≤
      90 * √2 ^ q * (100 * Lam * nm P (rm H (Gj L J) i q) + H ^ 2) := by
  have hσ : 0 < 90 * √2 ^ q := by positivity
  have h0 := h.Lam0
  have key := nm_mul_trunc (P := P) (bm_rm H (Gj L J) i q) (f := inc (2 ^ q • unit i) (Gj L J)) (g := inc (2 ^ q • unit i) (Gj L J))
    hσ hσ (l2_Dl hL hq i) (l2_Dl hL hq i) (lam := 100 * Lam) (by positivity) 0 z (fun p => by
      refine (norm_rm_le h.hH.le _ i q p).trans (add_le_add le_rfl ?_)
      rw [le_div_iff₀ hσ]
      have h1 := h.hs1 hq
      have : ‖Dl (Gj L J) i q p‖ = ‖Ps (inc (2 ^ q • unit i) (Gj L J)) 0 p‖ := rfl
      rw [this]
      have h2 := norm_nonneg (Ps (inc (2 ^ q • unit i) (Gj L J)) 0 p)
      nlinarith)
  refine key.trans (mul_le_mul_of_nonneg_left (add_le_add le_rfl h.tiny) hσ.le)

lemma nm_Dl_mul (hL : 8 ^ J ≤ L) (i : Fin 3) {q : ℕ} (hq : q ≤ 3 * J) (z z' : Site L) :
    nm P (fun p => Ps (inc (2 ^ q • unit i) (Gj L J)) z p * Ps (inc (2 ^ q • unit i) (Gj L J)) z' p) ≤ 11462 * 2 ^ q := by
  refine (nm_Ps_mul (P := P) _ _ z z').trans ?_
  have h1 := l2_Dl hL hq i
  have h2 := l2_nonneg (inc (2 ^ q • unit i) (Gj L J))
  calc √2 * (l2 (inc (2 ^ q • unit i) (Gj L J)) * l2 (inc (2 ^ q • unit i) (Gj L J))) ≤ 1.415 * ((90 * √2 ^ q) * (90 * √2 ^ q)) := by
        have := sqrt2_le
        gcongr
    _ = 11461.5 * (√2 ^ q) ^ 2 := by ring
    _ ≤ _ := by rw [sqrt2_sq]; gcongr; norm_num

/-- one step of the dyadic recursion -/
lemma rm_step (h : Par H J Lam) (hL : 8 ^ J ≤ L) (i : Fin 3) {q : ℕ} (hq : q ≤ 3 * J) :
    nm P (rm H (Gj L J) i (q + 1)) ≤ (2 + 1 / Lam) * nm P (rm H (Gj L J) i q) + 11463 * H ^ 2 * 2 ^ q := by
  set G := Gj L J with hG
  set z : Site L := 2 ^ q • unit i with hz
  have hH := h.hH
  have hA := act_shiftP (L := L) (P := P)
  have b1 := bm_rm H G i q
  have b2 : BM (fun p => rm H G i q (shiftP z p)) := b1.act hA z
  have bV : BM (fun p => VV (shiftP z p) - VV p) := (bm_VV.act hA z).sub bm_VV
  have bD : BM (fun p => Dl G i q (shiftP z p)) := (bm_Dl G i q).act hA z
  have e1 : rm H G i (q + 1) = fun p => rm H G i q p + rm H G i q (shiftP z p) +
      (-(H / 2 : ℂ)) * ((VV (shiftP z p) - VV p) * conj (Dl G i q (shiftP z p))) := by
    funext p; exact rm_succ G i q p
  rw [e1]
  refine (nm_add_le (b1.add b2) ((BM.const _).mul (bV.mul bD.conj))).trans ?_
  have h1 := nm_add_le (P := P) b1 b2
  have h2 : nm P (fun p => rm H G i q (shiftP z p)) = nm P (rm H G i q) := hA.nm_shift z b1
  rw [h2] at h1
  rw [nm_const_mul]
  have hh : ‖(-(H / 2 : ℂ))‖ = H / 2 := by
    rw [norm_neg, norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]; norm_num
  rw [hh]
  have h3 : nm P (fun p => (VV (shiftP z p) - VV p) * conj (Dl G i q (shiftP z p))) ≤
      2 * H * (11462 * 2 ^ q) + 2 * (90 * √2 ^ q * (100 * Lam * nm P (rm H G i q) + H ^ 2)) := by
    have c1 : BM (fun p => ((2 * H : ℝ) : ℂ) * (Ps (inc z G) 0 p * Ps (inc z G) z p)) := (BM.const _).mul ((bm_Ps _ _).mul (bm_Ps _ _))
    have c2 : BM (fun p => (2:ℂ) * (rm H G i q p * Ps (inc z G) z p)) := (BM.const _).mul (b1.mul (bm_Ps _ _))
    refine (nm_le_add_of (bV.mul bD.conj) c1 c2 (fun p => ?_)).trans ?_
    · rw [norm_mul, RCLike.norm_conj, Dl_act, norm_mul, norm_mul, norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs,
        abs_of_nonneg (by positivity), Complex.norm_ofNat]
      have k := norm_VV_inc_le G hH.le i q p
      have e : ‖Dl G i q p‖ = ‖Ps (inc z G) 0 p‖ := rfl
      rw [e] at k
      calc ‖VV (shiftP z p) - VV p‖ * ‖Ps (inc z G) z p‖ ≤ 2 * (H * ‖Ps (inc z G) 0 p‖ + ‖rm H G i q p‖) * ‖Ps (inc z G) z p‖ :=
            mul_le_mul_of_nonneg_right k (norm_nonneg _)
        _ = _ := by ring
    · rw [nm_const_mul, nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity), Complex.norm_ofNat]
      have k1 := nm_Dl_mul (P := P) hL i hq 0 z
      have k2 := nm_rm_mul (P := P) h hL i hq z
      exact add_le_add (mul_le_mul_of_nonneg_left k1 (by positivity)) (mul_le_mul_of_nonneg_left k2 (by norm_num))
  have h4 := mul_le_mul_of_nonneg_left h3 (show 0 ≤ H / 2 by linarith)
  have h5 := h.hs hq
  have h6 := h.hs1 hq
  have h7 := nm_nonneg (P := P) (rm H G i q)
  have h8 := mul_le_mul_of_nonneg_right h5 h7
  have h9 := mul_le_mul_of_nonneg_right h6 (sq_nonneg H)
  have h10 : (1:ℝ) ≤ 2 ^ q := one_le_pow₀ (by norm_num)
  have h11 : H ^ 2 ≤ H ^ 2 * 2 ^ q := le_mul_of_one_le_right (sq_nonneg _) h10
  calc _ ≤ (nm P (rm H G i q) + nm P (rm H G i q)) + H / 2 * (2 * H * (11462 * 2 ^ q) + 2 * (90 * √2 ^ q * (100 * Lam * nm P (rm H G i q) + H ^ 2))) :=
        add_le_add h1 h4
    _ = 2 * nm P (rm H G i q) + H * (90 * √2 ^ q) * (100 * Lam) * nm P (rm H G i q) + (11462 * (H ^ 2 * 2 ^ q) + H * (90 * √2 ^ q) * H ^ 2) := by ring
    _ ≤ 2 * nm P (rm H G i q) + 1 / Lam * nm P (rm H G i q) + (11462 * (H ^ 2 * 2 ^ q) + H ^ 2 * 2 ^ q) := by linarith
    _ = _ := by ring

/-- the remainder at distance one -/
lemma rm_zero (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) :
    nm P (rm H (Gj L J) i 0) ≤ 108 * (E + H ^ 2) := by
  set G := Gj L J with hG
  have hH := h.hH
  have hb := h.big
  have h0 := h.Lam0
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE i)
  have hH12 : H * (90 * √2 ^ 0) * (100 * Lam) ≤ 1 / Lam := h.hs (Nat.zero_le _)
  rw [pow_zero, mul_one] at hH12
  have hL1 : 1 / Lam ≤ 1 := by rw [div_le_one h0]; linarith
  have hHL : 9000 * (H * Lam) ≤ 1 := by linarith
  have hH90 : 90 * H ≤ 1 := by nlinarith
  have hz12 := l2_dk_Gj (L := L) hL le_rfl i
  have e1 : ∀ p : Angles L × Angles L, rm H G i 0 p = er H G i p + (-(H / 2 : ℂ)) * (ss 0 p * dS L i p * conj (Ps (dk i G) 0 p)) := by
    intro p
    have e : Dl G i 0 p = Ps (dk i G) 0 p := by unfold Dl; rw [pow_zero, one_smul]; rfl
    unfold rm er ww
    rw [e, zz_eq, pow_zero, one_smul]
    unfold dS VV
    ring
  have b1 := bm_er H G i
  have b2 : BM (fun p => ss 0 p * dS L i p * conj (Ps (dk i G) 0 p)) := ((bm_ss 0).mul (bm_dS i)).mul (bm_Ps _ _).conj
  have e2 : rm H G i 0 = fun p => er H G i p + (-(H / 2 : ℂ)) * (ss 0 p * dS L i p * conj (Ps (dk i G) 0 p)) := funext e1
  rw [e2]
  refine (nm_add_le b1 ((BM.const _).mul b2)).trans ?_
  rw [nm_const_mul]
  have hh : ‖(-(H / 2 : ℂ))‖ = H / 2 := by
    rw [norm_neg, norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]; norm_num
  rw [hh]
  have t := nm_mul_trunc (P := P) b1 (f := dk i G) (g := dk i G) (σf := 12) (σg := 12) (by norm_num) (by norm_num) hz12 hz12
    (lam := 100 * Lam) (by positivity) 0 0 (fun p => by
      have k1 : ‖er H G i p‖ ≤ ‖dS L i p‖ + H * ‖zz G i p‖ := by
        unfold er
        refine (norm_sub_le _ _).trans (add_le_add le_rfl ?_)
        rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
        exact mul_le_mul_of_nonneg_left (norm_ww_le G i p) hH.le
      have k2 := norm_dS_le2 i p
      rw [zz_eq] at k1
      have k3 := norm_nonneg (Ps (dk i G) 0 p)
      have k4 : H * ‖Ps (dk i G) 0 p‖ ≤ ‖Ps (dk i G) 0 p‖ / 12 := by rw [le_div_iff₀ (by norm_num)]; nlinarith
      linarith)
  have t' : nm P (fun p => er H G i p * Ps (dk i G) 0 p) ≤ 12 * (100 * Lam * E + H ^ 2) := by
    refine t.trans (mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_left (hE i) (by positivity)) h.tiny) (by norm_num))
  have h3 : nm P (fun p => ss 0 p * dS L i p * conj (Ps (dk i G) 0 p)) ≤ 12 * (100 * Lam * E + H ^ 2) + H * 204 := by
    have c2 : BM (fun p => (H:ℂ) * (Ps (dk i G) 0 p * Ps (dk i G) 0 p)) := (BM.const _).mul ((bm_Ps _ _).mul (bm_Ps _ _))
    refine (nm_le_add_of b2 (b1.mul (bm_Ps (dk i G) 0)) c2 (fun p => ?_)).trans ?_
    · rw [norm_mul, norm_mul, norm_ss, one_mul, RCLike.norm_conj, norm_mul, norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs,
        abs_of_nonneg hH.le]
      have k := norm_dS_le hH.le G i p
      rw [zz_eq] at k
      calc ‖dS L i p‖ * ‖Ps (dk i G) 0 p‖ ≤ (‖er H G i p‖ + H * ‖Ps (dk i G) 0 p‖) * ‖Ps (dk i G) 0 p‖ :=
            mul_le_mul_of_nonneg_right k (norm_nonneg _)
        _ = _ := by ring
    · refine add_le_add t' ?_
      rw [nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
      refine mul_le_mul_of_nonneg_left ((nm_Ps_mul (P := P) _ _ 0 0).trans ?_) hH.le
      have := l2_nonneg (dk i G)
      calc √2 * (l2 (dk i G) * l2 (dk i G)) ≤ 1.415 * (12 * 12) := by
            have := sqrt2_le
            gcongr
        _ ≤ 204 := by norm_num
  have h4 := mul_le_mul_of_nonneg_left h3 (show 0 ≤ H / 2 by linarith)
  have h5 := hE i
  have h6 : H * Lam * E ≤ 1 / 9000 * E := mul_le_mul_of_nonneg_right (by linarith) hE0
  have h7 : H * H ^ 2 ≤ 1 * H ^ 2 := mul_le_mul_of_nonneg_right h.hH1 (sq_nonneg _)
  nlinarith [sq_nonneg H]

lemma pow_growth {Lam : ℝ} (h0 : 0 < Lam) {q : ℕ} (hq : (q:ℝ) ≤ 3 * Lam) : (1 + 1 / (2 * Lam)) ^ q ≤ 8 := by
  have h1 : 1 + 1 / (2 * Lam) ≤ Real.exp (1 / (2 * Lam)) := by rw [add_comm]; exact Real.add_one_le_exp _
  calc (1 + 1 / (2 * Lam)) ^ q ≤ Real.exp (1 / (2 * Lam)) ^ q := pow_le_pow_left₀ (by positivity) h1 q
    _ = Real.exp (q * (1 / (2 * Lam))) := by rw [← Real.exp_nat_mul]
    _ ≤ Real.exp 2 := by
        apply Real.exp_le_exp.2
        rw [mul_one_div, div_le_iff₀ (by positivity)]; linarith
    _ ≤ 8 := by
        have := Real.exp_one_lt_d9
        have h2 : Real.exp 2 = Real.exp 1 ^ 2 := by rw [← Real.exp_nat_mul]; norm_num
        rw [h2]
        nlinarith [Real.exp_pos 1]

/-- the remainder at dyadic distances -/
lemma rm_growth (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) (q : ℕ) (hq : q ≤ 3 * J) :
    nm P (rm H (Gj L J) i q) ≤ 2 ^ q * ((1 + 1 / (2 * Lam)) ^ q * ((108 + 5732 * q) * (E + H ^ 2))) := by
  have h0 := h.Lam0
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE i)
  induction q with
  | zero => simpa using rm_zero (P := P) h hL hE i
  | succ q ih =>
    have ih' := ih (by omega)
    refine (rm_step (P := P) h hL i (show q ≤ 3 * J by omega)).trans ?_
    set κ := 1 + 1 / (2 * Lam) with hκ
    have hκ1 : 1 ≤ κ := by rw [hκ]; have : 0 < 1 / (2 * Lam) := by positivity
                           linarith
    have e1 : 2 + 1 / Lam = 2 * κ := by rw [hκ]; field_simp
    rw [e1]
    have hW : H ^ 2 ≤ E + H ^ 2 := by linarith
    have hW0 : 0 ≤ E + H ^ 2 := by positivity
    have h1 := mul_le_mul_of_nonneg_left ih' (show 0 ≤ 2 * κ by linarith)
    have h2 : (1:ℝ) ≤ κ ^ (q + 1) := one_le_pow₀ hκ1
    have h3 : 11463 * H ^ 2 * 2 ^ q ≤ 2 ^ (q + 1) * (κ ^ (q + 1) * (5732 * (E + H ^ 2))) := by
      have h4 : 5732 * (E + H ^ 2) ≤ κ ^ (q + 1) * (5732 * (E + H ^ 2)) := le_mul_of_one_le_left (by positivity) h2
      have h5 := mul_le_mul_of_nonneg_left h4 (show (0:ℝ) ≤ 2 ^ (q + 1) by positivity)
      refine le_trans ?_ h5
      rw [pow_succ (2:ℝ) q]
      have h6 : (0:ℝ) < 2 ^ q := by positivity
      have h7 := mul_le_mul_of_nonneg_left hW h6.le
      nlinarith [mul_nonneg h6.le (sq_nonneg H)]
    calc _ ≤ 2 * κ * (2 ^ q * (κ ^ q * ((108 + 5732 * q) * (E + H ^ 2)))) + 2 ^ (q + 1) * (κ ^ (q + 1) * (5732 * (E + H ^ 2))) := add_le_add h1 h3
      _ = _ := by push_cast; ring

lemma rm_bound (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) (q : ℕ) (hq : q ≤ 3 * J) :
    nm P (rm H (Gj L J) i q) ≤ 2 ^ q * (Lam ^ 2 * (E + H ^ 2)) := by
  have h0 := h.Lam0
  have hb := h.big
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE i)
  have hW0 : 0 ≤ E + H ^ 2 := by positivity
  refine (rm_growth (P := P) h hL hE i q hq).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
  have hqL : (q:ℝ) ≤ 3 * Lam := by
    have : (q:ℝ) ≤ 3 * J := by exact_mod_cast hq
    linarith [h.hJ]
  have h1 := pow_growth h0 hqL
  have h2 : (108 + 5732 * (q:ℝ)) ≤ 20000 * Lam := by linarith
  have hq0 : (0:ℝ) ≤ q := Nat.cast_nonneg _
  calc (1 + 1 / (2 * Lam)) ^ q * ((108 + 5732 * q) * (E + H ^ 2)) ≤ 8 * ((20000 * Lam) * (E + H ^ 2)) := by gcongr
    _ = (160000 * Lam) * (E + H ^ 2) := by ring
    _ ≤ Lam ^ 2 * (E + H ^ 2) := by
        apply mul_le_mul_of_nonneg_right _ hW0
        nlinarith

/-- effective strength of the diffusive increments -/
noncomputable def heff (H : ℝ) (J : ℕ) (Lam E : ℝ) : ℝ := 90 * H + √8 ^ J * (Lam ^ 2 * (E + H ^ 2))

lemma heff_nonneg (h : Par H J Lam) (hE0 : 0 ≤ E) : 0 ≤ heff H J Lam E := by
  have := h.hH; have := h.Lam0
  unfold heff; positivity

lemma H_heff (h : Par H J Lam) (hE0 : 0 ≤ E) : H * heff H J Lam E ≤ 91 * (E + H ^ 2) := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have h1 : H * √8 ^ J * Lam ^ 2 ≤ 1 := by
    refine le_trans ?_ h.up
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    exact pow_le_pow_right₀ (by linarith) (by norm_num)
  have hW0 : 0 ≤ E + H ^ 2 := by positivity
  have h2 := mul_le_mul_of_nonneg_right h1 hW0
  unfold heff
  nlinarith

lemma inc_bound (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) (q : ℕ) (hq : q ≤ 3 * J) :
    nm P (fun p => ss (2 ^ q • unit i) p - ss 0 p) ≤ √2 ^ q * heff H J Lam E := by
  have hH := h.hH
  have h0 := h.Lam0
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE i)
  have c1 : BM (fun p => (H:ℂ) * Dl (Gj L J) i q p) := (BM.const _).mul (bm_Dl _ _ _)
  refine (nm_le_add_of ((bm_ss _).sub (bm_ss _)) c1 (bm_rm H (Gj L J) i q) (fun p => ?_)).trans ?_
  · rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
    exact norm_inc_le hH.le _ i q p
  · rw [nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
    have h1 := mul_le_mul_of_nonneg_left ((nm_Ps_l2 (P := P) (inc (2 ^ q • unit i) (Gj L J)) 0).trans (l2_Dl hL hq i)) hH.le
    have h2 := rm_bound (P := P) h hL hE i q hq
    have h3 : (2:ℝ) ^ q * (Lam ^ 2 * (E + H ^ 2)) ≤ √2 ^ q * (√8 ^ J * (Lam ^ 2 * (E + H ^ 2))) := by
      rw [← sqrt2_sq q, sq, mul_assoc]
      have := sq2_le_sq8 hq
      gcongr
    unfold heff
    have e : nm P (Dl (Gj L J) i q) = nm P (Ps (inc (2 ^ q • unit i) (Gj L J)) 0) := rfl
    rw [e]
    linarith

/-- the square of the increments -/
lemma sq_bound (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) (q : ℕ) (hq : q ≤ 3 * J) :
    nm P (fun p => (ss (2 ^ q • unit i) p - ss 0 p) * (ss (2 ^ q • unit i) p - ss 0 p)) ≤ 2 ^ q * (6 * Lam ^ 2 * (E + H ^ 2)) := by
  set G := Gj L J with hG
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE i)
  have bi : BM (fun p : Angles L × Angles L => ss (2 ^ q • unit i) p - ss 0 p) := (bm_ss _).sub (bm_ss _)
  have c1 : BM (fun p => ((2 * H ^ 2 : ℝ) : ℂ) * (Ps (inc (2 ^ q • unit i) G) 0 p * Ps (inc (2 ^ q • unit i) G) 0 p)) :=
    (BM.const _).mul ((bm_Ps _ _).mul (bm_Ps _ _))
  have c2 : BM (fun p => (4:ℂ) * rm H G i q p) := (BM.const _).mul (bm_rm H G i q)
  have c3 : BM (fun p => ((2 * H : ℝ) : ℂ) * (rm H G i q p * Ps (inc (2 ^ q • unit i) G) 0 p)) := (BM.const _).mul ((bm_rm H G i q).mul (bm_Ps _ _))
  have c23 : BM (fun p => (((‖(4:ℂ) * rm H G i q p‖ : ℝ) : ℂ) + ((‖((2 * H : ℝ) : ℂ) * (rm H G i q p * Ps (inc (2 ^ q • unit i) G) 0 p)‖ : ℝ) : ℂ))) :=
    (BM.nrm c2).add (BM.nrm c3)
  have s1 := nm_le_add_of (P := P) (bi.mul bi) c1 c23 (fun p => by
    have k := norm_inc_le hH.le G i q p
    have k' := norm_rm_le hH.le G i q p
    have e : ‖Dl G i q p‖ = ‖Ps (inc (2 ^ q • unit i) G) 0 p‖ := rfl
    rw [e] at k k'
    rw [← Complex.ofReal_add, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    simp only [norm_mul, Complex.norm_real, Real.norm_eq_abs, Complex.norm_ofNat]
    rw [abs_of_nonneg (by positivity : (0:ℝ) ≤ 2), abs_of_nonneg (by positivity : 0 ≤ H ^ 2), abs_of_nonneg (by positivity : 0 ≤ H)]
    have a1 := norm_nonneg (ss (2 ^ q • unit i) p - ss 0 p)
    have a2 := norm_nonneg (rm H G i q p)
    have a3 := norm_nonneg (Ps (inc (2 ^ q • unit i) G) 0 p)
    generalize ‖ss (2 ^ q • unit i) p - ss 0 p‖ = s at *
    generalize ‖rm H G i q p‖ = r at *
    generalize ‖Ps (inc (2 ^ q • unit i) G) 0 p‖ = d at *
    have a4 : s * s ≤ (H * d + r) * (H * d + r) := mul_le_mul k k a1 (by positivity)
    have a5 : r * r ≤ r * (2 + H * d) := mul_le_mul_of_nonneg_left k' a2
    nlinarith [sq_nonneg (H * d - r)])
  refine s1.trans ?_
  have s2 := nm_add_le (P := P) (BM.nrm c2) (BM.nrm c3)
  rw [nm_nrm, nm_nrm, nm_const_mul, nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity : 0 ≤ 2 * H), Complex.norm_ofNat] at s2
  rw [nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity : 0 ≤ 2 * H ^ 2)]
  have t1 := mul_le_mul_of_nonneg_left (nm_Dl_mul (P := P) (J := J) hL i hq 0 0) (show 0 ≤ 2 * H ^ 2 by positivity)
  have t2 := rm_bound (P := P) h hL hE i q hq
  have t3 := mul_le_mul_of_nonneg_left (nm_rm_mul (P := P) h hL i hq 0) (show 0 ≤ 2 * H by positivity)
  have t4 := h.hs hq
  have t5 := h.hs1 hq
  have hr0 := nm_nonneg (P := P) (rm H G i q)
  have hl1 : 1 / Lam ≤ 1 / 4 := one_div_le_one_div_of_le (by norm_num) (by linarith)
  have t6 := mul_le_mul_of_nonneg_right (t4.trans hl1) hr0
  have t7 := mul_le_mul_of_nonneg_right t5 (sq_nonneg H)
  have h10 : (1:ℝ) ≤ 2 ^ q := one_le_pow₀ (by norm_num)
  have h11 : H ^ 2 ≤ H ^ 2 * 2 ^ q := le_mul_of_one_le_right (sq_nonneg _) h10
  have t8 : H ^ 2 * 2 ^ q * 100000 ≤ 2 ^ q * (Lam ^ 2 * (E + H ^ 2)) := by
    have : 100000 * H ^ 2 ≤ Lam ^ 2 * (E + H ^ 2) := by
      calc 100000 * H ^ 2 ≤ Lam ^ 2 * H ^ 2 := by gcongr; nlinarith
        _ ≤ _ := by gcongr; linarith
    calc H ^ 2 * 2 ^ q * 100000 = 2 ^ q * (100000 * H ^ 2) := by ring
      _ ≤ _ := by gcongr
  have e3 : 2 * H * (90 * √2 ^ q * (100 * Lam * nm P (rm H (Gj L J) i q) + H ^ 2)) =
      2 * (H * (90 * √2 ^ q) * (100 * Lam) * nm P (rm H (Gj L J) i q)) + 2 * (H * (90 * √2 ^ q) * H ^ 2) := by ring
  rw [e3] at t3
  have e4 : (2:ℝ) ^ q * (6 * Lam ^ 2 * (E + H ^ 2)) = 6 * (2 ^ q * (Lam ^ 2 * (E + H ^ 2))) := by ring
  rw [e4]
  have t9 : 0 ≤ (2:ℝ) ^ q * (Lam ^ 2 * (E + H ^ 2)) := by positivity
  linarith

end withpar

end rems

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section chaingen
variable {L : ℕ} [NeZero L] {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P]
  {τ : Site L → Ω → Ω} {a U : Ω → ℂ}

lemma av1_diff (h : Act L P τ) (ha : BM a) (hU : BM U)
    (B B' : Finset (Site L)) (z : Site L) (hB : B.Nonempty)
    (hd : Disjoint B (B.map (Equiv.addRight z).toEmbedding)) (hB' : B' = B ∪ B.map (Equiv.addRight z).toEmbedding) :
    av1 P τ a U B - av1 P τ a U B' = (∫ ω, (∑ y ∈ B, a (τ (-y) ω)) * (U ω - U (τ z ω)) ∂P) / (2 * B.card) := by
  have hcard : B'.card = 2 * B.card := by
    rw [hB', Finset.card_union_of_disjoint hd, Finset.card_map]; ring
  have hc' : (B.card : ℂ) ≠ 0 := by exact_mod_cast hB.card_pos.ne'
  have hsum : ∑ y ∈ B', cr P τ a U y = ∑ y ∈ B, cr P τ a U y + ∑ y ∈ B, cr P τ a U (y + z) := by
    rw [hB', Finset.sum_union hd, Finset.sum_map]; rfl
  have hS : BM (fun ω => ∑ y ∈ B, a (τ (-y) ω)) := BM.sum _ fun y _ => ha.act h _
  have h0 := sum_cr h ha hU B 0
  simp only [add_zero, h.zero] at h0
  simp only [mul_sub]
  rw [integral_sub (hS.mul hU).integrable (hS.mul (hU.act h _)).integrable, ← h0, ← sum_cr h ha hU B z]
  unfold av1
  rw [hsum, hcard]
  push_cast
  field_simp
  ring

/-- Multi-scale chain with a bilinear hypothesis at every scale. -/
theorem chain_gen (h : Act L P τ) (ha : BM a) (hU : BM U) {α : ℝ} (hα0 : 0 ≤ α) (hα : SqC P τ a α) (K : ℕ) (hL : 2 ^ K ≤ L) (σ : ℝ)
    (hstep : ∀ (B : Finset (Site L)) (k : ℕ) (i : Fin 3), k < K → B.Nonempty → 8 ^ k ≤ B.card →
      ‖∫ ω, (∑ y ∈ B, a (τ (-y) ω)) * (U ω - U (τ (2 ^ k • unit i) ω)) ∂P‖ ≤ B.card * (2 * σ)) :
    ‖∫ ω, a ω * U ω ∂P‖ ≤ 3 * K * σ + α * (nm P U / √((8:ℝ) ^ K)) := by
  obtain ⟨c, s⟩ := box_tel' (L := L) (av1 P τ a U) (fun k => σ) K
    (fun B B' k i hk hB hcard hdis hB' => by
      have hc : (0:ℝ) < B.card := by exact_mod_cast hB.card_pos
      rw [av1_diff h ha hU B B' _ hB hdis hB', norm_div, norm_mul, Complex.norm_natCast, Complex.norm_ofNat, div_le_iff₀ (by positivity)]
      refine (hstep B k i hk hB hcard).trans (le_of_eq (by ring))) K le_rfl hL
  have h1 : av1 P τ a U (boxS L fun _ => 1) = ∫ ω, a ω * U ω ∂P := by
    simp [boxS_one, av1, cr_zero h]
  have h2 := av1_le h ha hU hα (B := boxS L fun _ => 2 ^ K) (boxS_nonempty fun _ => by positivity)
  rw [c] at h2
  push_cast at h2
  rw [h1] at s
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at s
  have h5 := norm_le_norm_add_norm_sub' (∫ ω, a ω * U ω ∂P) (av1 P τ a U (boxS L fun _ => 2 ^ K))
  have h6 : α / √((8:ℝ) ^ K) * nm P U = α * (nm P U / √((8:ℝ) ^ K)) := by ring
  rw [h6] at h2
  linarith

end chaingen

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section tri
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P] {J : ℕ} {U : Angles L × Angles L → ℂ} {u : ℝ}

/-- a bounded observable with diffusive increments -/
structure IncB (P : Measure (Angles L × Angles L)) (J : ℕ) (U : Angles L × Angles L → ℂ) (u : ℝ) : Prop where
  bm : BM U
  one : nm P U ≤ 1
  inc : ∀ k, k < 3 * J → ∀ i : Fin 3, nm P (fun p => U p - U (shiftP (2 ^ k • unit i) p)) ≤ u * √2 ^ k

lemma pw_mono {m n : ℕ} (h : m ≤ n) : √2 ^ m ≤ √2 ^ n := pow_le_pow_right₀ (Real.one_le_sqrt.2 (by norm_num)) h
lemma pw_one (m : ℕ) : 1 ≤ √2 ^ m := one_le_pow₀ (Real.one_le_sqrt.2 (by norm_num))

lemma sum_tail (n K : ℕ) : ∑ k ∈ Finset.Ico n K, √2 ^ k / √((8:ℝ) ^ k) ≤ 2 / √2 ^ (2 * n) := by
  have e : ∀ k : ℕ, √2 ^ k / √((8:ℝ) ^ k) = (1 / 2 : ℝ) ^ k := by
    intro k
    rw [sqrt8_pow, one_div_pow, show 3 * k = k + 2 * k by ring, pow_add, pow_mul, x_sq]
    have : 0 < √2 ^ k := by positivity
    field_simp
  simp only [e]
  refine (geom_sum_Ico_le_of_lt_one (by norm_num) (by norm_num)).trans (le_of_eq ?_)
  rw [pow_mul, x_sq, one_div_pow]; field_simp; norm_num

/-- first order chain for observables with diffusive increments -/
lemma chain1' (hL : 8 ^ J ≤ L) {C : Angles L × Angles L → ℂ} (hC : BM C) {A α : ℝ} (hα0 : 0 ≤ α)
    (hα : SqC P (fun z p => shiftP z p) C α) (hA : nm P C ≤ A) (n : ℕ) (hn : n ≤ 3 * J) (hαA : α ≤ A * √2 ^ (3 * n))
    (hu0 : 0 ≤ u) (hU : IncB P J U u) :
    ‖∫ p, C p * U p ∂P‖ ≤ 8 * u * (A * √2 ^ n) + α / √2 ^ (9 * J) := by
  have hA0 : 0 ≤ A := (nm_nonneg _).trans hA
  have hc := chain_split (act_shiftP (L := L) (P := P)) hC hU.bm hα0 hα hA (fun k => u * √2 ^ k) (3 * J) n hn hU.inc
    (by rw [pow_two_three]; exact hL)
  rw [sqrt8_pow, show 3 * (3 * J) = 9 * J by ring] at hc
  have s1 : ∑ k ∈ Finset.range n, u * √2 ^ k ≤ u * (3 * √2 ^ n) := by
    rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left (geom2_le n) hu0
  have s2 : ∑ k ∈ Finset.Ico n (3 * J), u * √2 ^ k / √((8:ℝ) ^ k) ≤ u * (2 / √2 ^ (2 * n)) := by
    simp only [mul_div_assoc]
    rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left (sum_tail n _) hu0
  have t1 := mul_le_mul_of_nonneg_left s1 (show 0 ≤ 3 / 2 * A by positivity)
  have t2 := mul_le_mul_of_nonneg_left s2 (show 0 ≤ 3 / 2 * α by positivity)
  have hy : 0 < √2 ^ n := by positivity
  have t3 : 3 / 2 * α * (u * (2 / √2 ^ (2 * n))) ≤ 3 * u * (A * √2 ^ n) := by
    have e1 : √2 ^ (3 * n) = √2 ^ n * √2 ^ (2 * n) := by rw [← pow_add]; congr 1; ring
    have hy2 : 0 < √2 ^ (2 * n) := by positivity
    calc 3 / 2 * α * (u * (2 / √2 ^ (2 * n))) = 3 * u * (α / √2 ^ (2 * n)) := by ring
      _ ≤ 3 * u * (A * √2 ^ n) := by
          refine mul_le_mul_of_nonneg_left ?_ (by positivity)
          rw [div_le_iff₀ hy2, mul_assoc, ← e1]; exact hαA
  have t4 : α * (nm P U / √2 ^ (9 * J)) ≤ α / √2 ^ (9 * J) := by
    rw [← mul_div_assoc]
    exact div_le_div_of_nonneg_right (mul_le_of_le_one_right hα0 hU.one) (by positivity)
  have t5 : 0 ≤ u * (A * √2 ^ n) := by positivity
  linarith

lemma sqc_lin {g : Site L → ℝ} {κ : ℝ} (hκ : 0 ≤ κ) (hg : Op g κ) (w : Site L) :
    SqC P (fun z p => shiftP z p) (fun p => conj (Ps g w p)) κ := by
  classical
  intro B
  have h1 : nm P (fun p => ∑ y ∈ B, conj (Ps g w (shiftP (-y) p))) = nm P (Ps (fun a => ∑ y ∈ B, g (a + y)) w) := by
    apply nm_congr_norm
    intro p
    rw [← map_sum, RCLike.norm_conj]
    congr 1
    simp only [Ps_act]
    unfold Ps
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Complex.ofReal_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun y _ => ?_
    congr 3; abel
  rw [h1]
  refine (nm_Ps_l2 _ _).trans ?_
  apply l2_le_of_sq (by positivity)
  have h := hg (fun x => if -x ∈ B then 1 else 0)
  have e1 : ∀ a, ∑ x, (if -x ∈ B then (1:ℝ) else 0) * g (a - x) = ∑ y ∈ B, g (a + y) := by
    intro a
    have e0 : ∑ x, (if -x ∈ B then (1:ℝ) else 0) * g (a - x) = ∑ x, (if x ∈ B then g (a + x) else 0) :=
      Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => by
        simp only [Equiv.neg_apply, ← sub_eq_add_neg]; split_ifs <;> simp)
    rw [e0, Finset.sum_ite_mem, Finset.univ_inter]
  have e2 : ∑ x : Site L, (if -x ∈ B then (1:ℝ) else 0) ^ 2 = B.card := by
    have e0 : ∑ x : Site L, (if -x ∈ B then (1:ℝ) else 0) ^ 2 = ∑ x, (if x ∈ B then 1 else 0) :=
      Fintype.sum_equiv (Equiv.neg _) _ _ (fun x => by
        simp only [Equiv.neg_apply]; split_ifs <;> simp)
    rw [e0, Finset.sum_ite_mem, Finset.univ_inter]; simp
  simp only [e1, e2] at h
  rw [mul_pow, Real.sq_sqrt (Nat.cast_nonneg _)]; exact h

/-- kernel living at scale `8^j` -/
structure Sc (f : Site L → ℝ) (j : ℕ) : Prop where
  l : l2 f ≤ 63 / √2 ^ (3 * j)
  o : Op f (√2 ^ (6 * j))

lemma lin_bound (hL : 8 ^ J ≤ L) {g : Site L → ℝ} {i : ℕ} (hg : Sc g i) (hi : i ≤ J) (hu0 : 0 ≤ u) (hU : IncB P J U u) (w : Site L) :
    ‖∫ p, conj (Ps g w p) * U p ∂P‖ ≤ 504 * u + 1 / √2 ^ (3 * J) := by
  have hp : 0 < √2 ^ (3 * i) := by positivity
  have hA : nm P (fun p => conj (Ps g w p)) ≤ 63 / √2 ^ (3 * i) := by
    have : nm P (fun p => conj (Ps g w p)) = nm P (Ps g w) := nm_congr_norm fun p => RCLike.norm_conj _
    rw [this]; exact (nm_Ps_l2 _ _).trans hg.l
  have e6' : √2 ^ (6 * i) = (√2 ^ (3 * i)) ^ 2 := by rw [← pow_mul]; congr 1; ring
  have e9 : √2 ^ (3 * (3 * i)) = (√2 ^ (3 * i)) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have eJ : √2 ^ (9 * J) = (√2 ^ (3 * J)) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have h := chain1' (P := P) hL (bm_Ps g w).conj (by positivity) (sqc_lin (P := P) (by positivity) hg.o w) hA (3 * i) (by omega) (by
    rw [e6', e9]
    have : 63 / √2 ^ (3 * i) * (√2 ^ (3 * i)) ^ 3 = 63 * (√2 ^ (3 * i)) ^ 2 := by field_simp
    rw [this]; nlinarith [sq_nonneg (√2 ^ (3 * i))]) hu0 hU
  refine h.trans (add_le_add (le_of_eq (by field_simp; ring)) ?_)
  rw [e6', eJ]
  have hs : 0 < √2 ^ (3 * J) := by positivity
  have hle : √2 ^ (3 * i) ≤ √2 ^ (3 * J) := pw_mono (by omega)
  rw [div_le_div_iff₀ (by positivity) hs]
  have : (√2 ^ (3 * i)) ^ 2 ≤ (√2 ^ (3 * J)) ^ 2 := pow_le_pow_left₀ hp.le hle 2
  nlinarith

lemma sqrt_card_le {B : Finset (Site L)} {k : ℕ} (hB : 8 ^ k ≤ B.card) : √(B.card : ℝ) ≤ B.card / √2 ^ (3 * k) := by
  have hc : (0:ℝ) < B.card := by
    have : 0 < B.card := lt_of_lt_of_le (by positivity) hB
    exact_mod_cast this
  rw [le_div_iff₀ (by positivity), ← sqrt8_pow]
  have h1 : √((8:ℝ) ^ k) ≤ √(B.card : ℝ) := Real.sqrt_le_sqrt (by exact_mod_cast hB)
  calc √(B.card : ℝ) * √((8:ℝ) ^ k) ≤ √(B.card : ℝ) * √(B.card : ℝ) := by gcongr
    _ = B.card := Real.mul_self_sqrt hc.le

/-- the genuinely cubic part -/
lemma cub_part (hL : 8 ^ J ≤ L) {e : Site L → Site L → Site L → Angles L × Angles L → ℂ} {R : ℝ} (hR : 0 ≤ R) (he : Fam P e R)
    {f g β : Site L → ℝ} {i j k : ℕ} (hf : Sc f j) (hg : Sc g i) (hij : i ≤ j) (hj : j ≤ J) (hk : k < 3 * J)
    (hβ : l2 β ≤ 90 * √2 ^ k) {B : Finset (Site L)} (hB : 8 ^ k ≤ B.card) (hu0 : 0 ≤ u) (hU : IncB P J U u) :
    ‖∫ p, Cub e (fun a b d => ker B f g a b * β d) p * U p ∂P‖ ≤ √R * (B.card * (357210 * (8 * u + 1 / √2 ^ (3 * J)))) := by
  have hf0 := l2_nonneg f
  have hg0 := l2_nonneg g
  have hβ0 := l2_nonneg β
  have hNc : 0 < B.card := lt_of_lt_of_le (by positivity) hB
  have hN : (0:ℝ) < B.card := by exact_mod_cast hNc
  have hsN := sqrt_card_le hB
  have hf' := hf.l
  have hg' := hg.l
  have e6 : √2 ^ (6 * i) = (√2 ^ (3 * i)) ^ 2 := by rw [← pow_mul]; congr 1; ring
  have e9 : √2 ^ (3 * (3 * i)) = (√2 ^ (3 * i)) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have e3k : √2 ^ (3 * k) = (√2 ^ k) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have eJ : √2 ^ (9 * J) = (√2 ^ (3 * J)) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have hgo := hg.o
  rw [e6] at hgo
  rw [e3k] at hsN
  have hp1 : 1 ≤ √2 ^ (3 * i) := pw_one _
  have hpq : √2 ^ (3 * i) ≤ √2 ^ (3 * j) := pw_mono (by omega)
  have hqs : √2 ^ (3 * j) ≤ √2 ^ (3 * J) := pw_mono (by omega)
  have hrs : √2 ^ k ≤ √2 ^ (3 * J) := pw_mono (by omega)
  have hr1 : 1 ≤ √2 ^ k := pw_one _
  set p := √2 ^ (3 * i) with hp
  set q := √2 ^ (3 * j) with hq
  set r := √2 ^ k with hr
  set s := √2 ^ (3 * J) with hs
  have p0 : 0 < p := by linarith
  have q0 : 0 < q := by linarith
  have r0 : 0 < r := by linarith
  have s0 : 0 < s := by linarith
  have hN0 : (0:ℝ) ≤ B.card := hN.le
  -- square root cancellation
  have hS0 := he.sqc_prod (P := P) hR (ker B f g) β (κ₂ := B.card * (p ^ 2 * l2 f)) (by positivity) (ker_op2 B f g hgo)
  set α := √R * ((B.card * (p ^ 2 * (63 / q))) * (90 * r)) with hα
  have hα0 : 0 ≤ α := by positivity
  have hS : SqC P (fun z p => shiftP z p) (Cub e fun a b d => ker B f g a b * β d) α := by
    intro B'
    refine (hS0 B').trans (mul_le_mul_of_nonneg_right ?_ (Real.sqrt_nonneg _))
    rw [hα]; gcongr
  have hfin : α / s ^ 3 ≤ √R * (B.card * (5670 * (1 / s))) := by
    have h1 : p ^ 2 * r ≤ q * s ^ 2 := by
      have : p * p ≤ q * s := mul_le_mul hpq (hpq.trans hqs) p0.le q0.le
      calc p ^ 2 * r = (p * p) * r := by ring
        _ ≤ (q * s) * s := mul_le_mul this hrs r0.le (by positivity)
        _ = _ := by ring
    have h2 : p ^ 2 * r / (q * s ^ 3) ≤ 1 / s := by
      rw [div_le_div_iff₀ (by positivity) s0]
      calc p ^ 2 * r * s ≤ q * s ^ 2 * s := mul_le_mul_of_nonneg_right h1 s0.le
        _ = _ := by ring
    calc α / s ^ 3 = √R * (B.card * (5670 * (p ^ 2 * r / (q * s ^ 3)))) := by rw [hα]; field_simp; ring
      _ ≤ _ := by gcongr
  by_cases hki : k ≤ 3 * i
  · have hrp : r ≤ p := pw_mono hki
    set A := √R * ((B.card * ((63 / q) * (63 / p))) * (90 * r)) with hAd
    have hA : nm P (Cub e fun a b d => ker B f g a b * β d) ≤ A := by
      refine (he.nm_prod (P := P) hR (ker B f g) β (C := B.card * (l2 f * l2 g)) (by positivity) (ker_hs1 B f g)).trans ?_
      rw [hAd]; gcongr
    have hc := chain1' (P := P) hL (bm_Cub he _) hα0 hS hA (3 * i) (by omega) (by
      rw [e9, hα, hAd]
      have e1 : √R * ((B.card * ((63 / q) * (63 / p))) * (90 * r)) * p ^ 3 = 63 * (√R * ((B.card * (p ^ 2 * (63 / q))) * (90 * r))) := by
        field_simp
      rw [e1]
      have : 0 ≤ √R * ((B.card * (p ^ 2 * (63 / q))) * (90 * r)) := by positivity
      linarith) hu0 hU
    rw [eJ, ← hp] at hc
    refine hc.trans ?_
    have h1 : A * p ≤ √R * (B.card * 357210) := by
      have : r / q ≤ 1 := by rw [div_le_one q0]; linarith
      calc A * p = √R * (B.card * (357210 * (r / q))) := by rw [hAd]; field_simp; ring
        _ ≤ √R * (B.card * (357210 * 1)) := by gcongr
        _ = _ := by ring
    have h2 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 8 * u by linarith)
    have h3 : √R * (B.card * (5670 * (1 / s))) ≤ √R * (B.card * (357210 * (1 / s))) := by gcongr; norm_num
    calc 8 * u * (A * p) + α / s ^ 3 ≤ 8 * u * (√R * (B.card * 357210)) + √R * (B.card * (357210 * (1 / s))) := add_le_add h2 (hfin.trans h3)
      _ = _ := by ring
  · push Not at hki
    have hpr : p ≤ r := pw_mono hki.le
    set A := √R * ((B.card / r ^ 3 * (p ^ 2 * (63 / q))) * (90 * r)) with hAd
    have hA : nm P (Cub e fun a b d => ker B f g a b * β d) ≤ A := by
      refine (he.nm_prod (P := P) hR (ker B f g) β (C := √(B.card) * (p ^ 2 * l2 f)) (by positivity) (ker_hs2 B f g (by positivity) hgo)).trans ?_
      rw [hAd]; gcongr
    have hc := chain1' (P := P) hL (bm_Cub he _) hα0 hS hA k (by omega) (by
      rw [e3k, hα, hAd]
      refine le_of_eq ?_
      field_simp) hu0 hU
    rw [eJ, ← hr] at hc
    refine hc.trans ?_
    have h1 : A * r ≤ √R * (B.card * 357210) := by
      have : p ^ 2 / (r * q) ≤ 1 := by
        rw [div_le_one (by positivity)]
        calc p ^ 2 = p * p := by ring
          _ ≤ r * q := mul_le_mul hpr hpq p0.le r0.le
      calc A * r = √R * (B.card * (5670 * (p ^ 2 / (r * q)))) := by rw [hAd]; field_simp; ring
        _ ≤ √R * (B.card * (5670 * 1)) := by gcongr
        _ ≤ _ := by gcongr; norm_num
    have h2 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 8 * u by linarith)
    have h3 : √R * (B.card * (5670 * (1 / s))) ≤ √R * (B.card * (357210 * (1 / s))) := by gcongr; norm_num
    calc 8 * u * (A * r) + α / s ^ 3 ≤ 8 * u * (√R * (B.card * 357210)) + √R * (B.card * (357210 * (1 / s))) := add_le_add h2 (hfin.trans h3)
      _ = _ := by ring

lemma sum_cf_bound {f β : Site L → ℝ} {j k : ℕ} (hf : Sc f j) (hβ : l2 β ≤ 90 * √2 ^ k) {B : Finset (Site L)} (hB : 8 ^ k ≤ B.card) :
    ∑ x ∈ B, |cf f β x| ≤ B.card * 5670 := by
  have hf0 := l2_nonneg f
  have hβ0 := l2_nonneg β
  have hsN := sqrt_card_le hB
  have hf' := hf.l
  have e6 : √2 ^ (6 * j) = (√2 ^ (3 * j)) ^ 2 := by rw [← pow_mul]; congr 1; ring
  have e3k : √2 ^ (3 * k) = (√2 ^ k) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have hfo := hf.o
  rw [e6] at hfo
  rw [e3k] at hsN
  have q0 : 0 < √2 ^ (3 * j) := by positivity
  have r0 : 0 < √2 ^ k := by positivity
  by_cases hkj : k ≤ 3 * j
  · have hrq : √2 ^ k ≤ √2 ^ (3 * j) := pw_mono hkj
    refine (sum_cf_le1 B f β).trans ?_
    calc (B.card : ℝ) * (l2 f * l2 β) ≤ B.card * ((63 / √2 ^ (3 * j)) * (90 * √2 ^ k)) := by gcongr
      _ = B.card * (5670 * (√2 ^ k / √2 ^ (3 * j))) := by ring
      _ ≤ B.card * (5670 * 1) := by gcongr; rw [div_le_one q0]; exact hrq
      _ = _ := by ring
  · push Not at hkj
    have hqr : √2 ^ (3 * j) ≤ √2 ^ k := pw_mono hkj.le
    refine (sum_cf_le2 B f β (by positivity) hfo).trans ?_
    calc √(B.card : ℝ) * ((√2 ^ (3 * j)) ^ 2 * l2 β) ≤ (B.card : ℝ) / (√2 ^ k) ^ 3 * ((√2 ^ k) ^ 2 * (90 * √2 ^ k)) := by gcongr
      _ = (B.card : ℝ) * 90 := by field_simp
      _ ≤ _ := by gcongr; norm_num

lemma sqrt6_le : √6 ≤ 2.45 := Real.sqrt_le_iff.2 ⟨by norm_num, by norm_num⟩

/-- cubic correlation with a contraction -/
lemma tri_bound (hL : 8 ^ J ≤ L) {f g β : Site L → ℝ} {i j k : ℕ} (hf : Sc f j) (hg : Sc g i) (hij : i ≤ j) (hj : j ≤ J) (hk : k < 3 * J)
    (hβ : l2 β ≤ 90 * √2 ^ k) {B : Finset (Site L)} (hB : 8 ^ k ≤ B.card) (hu0 : 0 ≤ u) (hU : IncB P J U u) :
    ‖∫ p, AB B f g p * Ps β 0 p * U p ∂P‖ ≤ B.card * (10 ^ 7 * (u + 1 / √2 ^ (3 * J))) := by
  have b1 : BM (fun p => Cub wk (fun a b d => ker B f g a b * β d) p * U p) := (bm_Cub (P := P) fam_wk _).mul hU.bm
  have b2 : ∀ (F G : Site L → ℝ) (x : Site L), BM (fun p => (cf F β x : ℂ) * (conj (Ps G (-x) p) * U p)) := fun F G x =>
    (BM.const _).mul ((bm_Ps _ _).conj.mul hU.bm)
  have b3 : ∀ F G : Site L → ℝ, BM (fun p => ∑ x ∈ B, (cf F β x : ℂ) * (conj (Ps G (-x) p) * U p)) := fun F G => BM.sum _ fun x _ => b2 F G x
  have e : ∀ p, AB B f g p * Ps β 0 p * U p = Cub wk (fun a b d => ker B f g a b * β d) p * U p +
      ∑ x ∈ B, (cf f β x : ℂ) * (conj (Ps g (-x) p) * U p) + ∑ x ∈ B, (cf g β x : ℂ) * (conj (Ps f (-x) p) * U p) := by
    intro p
    rw [AB_mul, add_mul, add_mul, Finset.sum_mul, Finset.sum_mul]
    simp only [mul_assoc]
  simp only [e]
  rw [integral_add (b1.add (b3 f g)).integrable (b3 g f).integrable, integral_add b1.integrable (b3 f g).integrable]
  have k1 := cub_part (P := P) hL (by norm_num) fam_wk hf hg hij hj hk hβ hB hu0 hU
  have klin : ∀ {F G : Site L → ℝ} {jF jG : ℕ}, Sc F jF → Sc G jG → jG ≤ J →
      ‖∫ p, ∑ x ∈ B, (cf F β x : ℂ) * (conj (Ps G (-x) p) * U p) ∂P‖ ≤ B.card * 5670 * (504 * u + 1 / √2 ^ (3 * J)) := by
    intro F G jF jG hF hG hjG
    rw [integral_finsetSum _ fun x _ => (b2 F G x).integrable]
    refine (norm_sum_le _ _).trans ?_
    have h1 : ∀ x ∈ B, ‖∫ p, (cf F β x : ℂ) * (conj (Ps G (-x) p) * U p) ∂P‖ ≤ |cf F β x| * (504 * u + 1 / √2 ^ (3 * J)) := by
      intro x _
      rw [integral_const_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left (lin_bound (P := P) hL hG hjG hu0 hU (-x)) (abs_nonneg _)
    refine (Finset.sum_le_sum h1).trans ?_
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (sum_cf_bound hF hβ hB) (by positivity)
  have k2 := klin hf hg (hij.trans hj)
  have k3 := klin hg hf hj
  refine (norm_add_le _ _).trans ((add_le_add ((norm_add_le _ _).trans (add_le_add k1 k2)) k3).trans ?_)
  have hN : (0:ℝ) ≤ B.card := Nat.cast_nonneg _
  have hw : 0 ≤ 1 / √2 ^ (3 * J) := by positivity
  generalize 1 / √2 ^ (3 * J) = w at *
  have h4 : √2 * (B.card * (357210 * (8 * u + w))) ≤ 1.415 * (B.card * (357210 * (8 * u + w))) :=
    mul_le_mul_of_nonneg_right sqrt2_le (by positivity)
  refine (add_le_add (add_le_add h4 le_rfl) le_rfl).trans ?_
  have h5 : 0 ≤ (B.card:ℝ) * u := by positivity
  have h6 : 0 ≤ (B.card:ℝ) * w := by positivity
  linarith

/-- cubic correlation without contraction -/
lemma tri_bound' (hL : 8 ^ J ≤ L) {f g β : Site L → ℝ} {i j k : ℕ} (hf : Sc f j) (hg : Sc g i) (hij : i ≤ j) (hj : j ≤ J) (hk : k < 3 * J)
    (hβ : l2 β ≤ 90 * √2 ^ k) {B : Finset (Site L)} (hB : 8 ^ k ≤ B.card) (hu0 : 0 ≤ u) (hU : IncB P J U u) :
    ‖∫ p, AB B f g p * conj (Ps β 0 p) * U p ∂P‖ ≤ B.card * (10 ^ 7 * (u + 1 / √2 ^ (3 * J))) := by
  simp only [AB_mul_conj]
  have k1 := cub_part (P := P) hL (by norm_num) fam_wc hf hg hij hj hk hβ hB hu0 hU
  refine k1.trans ?_
  have hN : (0:ℝ) ≤ B.card := Nat.cast_nonneg _
  have hw : 0 ≤ 1 / √2 ^ (3 * J) := by positivity
  generalize 1 / √2 ^ (3 * J) = w at *
  refine (mul_le_mul_of_nonneg_right sqrt6_le (by positivity)).trans ?_
  have h5 : 0 ≤ (B.card:ℝ) * u := by positivity
  have h6 : 0 ≤ (B.card:ℝ) * w := by positivity
  linarith

end tri

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section vstep
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P] {J : ℕ} {H Lam E : ℝ}

lemma nm_one_of {f : Angles L × Angles L → ℂ} (h : ∀ p, ‖f p‖ = 1) : nm P f = 1 := by
  have : nm P f = nm P (fun _ => (1:ℂ)) := nm_congr_norm fun p => by rw [h p]; simp
  rw [this]; simp [nm]

lemma nm_VV1 : nm P (VV (L := L)) = 1 := nm_one_of norm_VV

lemma incS (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) :
    IncB P J (ss (L := L) 0) (heff H J Lam E) where
  bm := bm_ss 0
  one := (nm_one_of (norm_ss 0)).le
  inc := by
    intro k hk i
    have h1 := inc_bound (P := P) h hL hE i k (by omega)
    rw [mul_comm]
    refine le_trans (le_of_eq ?_) h1
    apply nm_congr_norm
    intro p
    rw [ss_act, zero_add, norm_sub_rev]

lemma incS3 (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) :
    IncB P J (fun p : Angles L × Angles L => VV p * ss 0 p) (3 * heff H J Lam E) where
  bm := bm_VV.mul (bm_ss 0)
  one := (nm_one_of (fun p => by rw [norm_mul, norm_VV, norm_ss, one_mul])).le
  inc := by
    intro k hk i
    have h1 := inc_bound (P := P) h hL hE i k (by omega)
    have h2 := nm_mono (P := P) (c := 3) (by norm_num) (f := fun p => VV p * ss 0 p - VV (shiftP (2 ^ k • unit i) p) * ss 0 (shiftP (2 ^ k • unit i) p))
      (g := fun p => ss (2 ^ k • unit i) p - ss 0 p) ((bm_VV.mul (bm_ss 0)).sub ((bm_VV.mul (bm_ss 0)).comp (shiftP (2 ^ k • unit i)).measurable))
      ((bm_ss _).sub (bm_ss _)) (fun p => by
        unfold VV
        rw [ss_act, zero_add]
        set a := ss 0 p with ha
        set b := ss (2 ^ k • unit i) p with hb
        have e : a * a * a - b * b * b = (a * a + a * b + b * b) * (a - b) := by ring
        rw [e, norm_mul, norm_sub_rev a b]
        refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
        have na : ‖a‖ = 1 := norm_ss _ _
        have nb : ‖b‖ = 1 := norm_ss _ _
        refine (norm_add_le _ _).trans ((add_le_add (norm_add_le _ _) le_rfl).trans ?_)
        rw [norm_mul, norm_mul, norm_mul, na, nb]; norm_num)
    refine h2.trans ?_
    calc 3 * nm P (fun p => ss (2 ^ k • unit i) p - ss 0 p) ≤ 3 * (√2 ^ k * heff H J Lam E) := mul_le_mul_of_nonneg_left h1 (by norm_num)
      _ = _ := by ring

/-- norm of averaged quadratic forms -/
lemma AB_norm {f g : Site L → ℝ} {i j k : ℕ} (hf : Sc f j) (hg : Sc g i) (hij : i ≤ j) {B : Finset (Site L)} (hB : 8 ^ k ≤ B.card) :
    nm P (AB B f g) * 2 ^ k ≤ B.card * 5700 := by
  have hf0 := l2_nonneg f
  have hg0 := l2_nonneg g
  have hsN := sqrt_card_le hB
  have hf' := hf.l
  have hg' := hg.l
  have e6 : √2 ^ (6 * i) = (√2 ^ (3 * i)) ^ 2 := by rw [← pow_mul]; congr 1; ring
  have e3k : √2 ^ (3 * k) = (√2 ^ k) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have hgo := hg.o
  rw [e6] at hgo
  rw [e3k] at hsN
  rw [← sqrt2_sq k]
  have hpq : √2 ^ (3 * i) ≤ √2 ^ (3 * j) := pw_mono (by omega)
  have p0 : 0 < √2 ^ (3 * i) := by positivity
  have q0 : 0 < √2 ^ (3 * j) := by positivity
  have r0 : 0 < √2 ^ k := by positivity
  have h2 := sqrt2_le
  have hN : (0:ℝ) ≤ B.card := Nat.cast_nonneg _
  by_cases hki : k ≤ 3 * i
  · have hrp : √2 ^ k ≤ √2 ^ (3 * i) := pw_mono hki
    have h1 : nm P (AB B f g) ≤ B.card * (√2 * (l2 f * l2 g)) := by
      refine (nm_sum_act_le (act_shiftP (L := L) (P := P)) (bm_Qf f g) B).trans ?_
      exact mul_le_mul_of_nonneg_left (nm_Qf _ _) hN
    set p := √2 ^ (3 * i)
    set q := √2 ^ (3 * j)
    set r := √2 ^ k
    calc nm P (AB B f g) * r ^ 2 ≤ B.card * (1.415 * ((63 / q) * (63 / p))) * (p * q) := by
          have : r ^ 2 ≤ p * q := by
            calc r ^ 2 = r * r := by ring
              _ ≤ p * q := mul_le_mul hrp (hrp.trans hpq) r0.le p0.le
          refine mul_le_mul (h1.trans ?_) this (by positivity) (by positivity)
          gcongr
      _ = B.card * 5616.135 := by field_simp; ring
      _ ≤ _ := by gcongr; norm_num
  · push Not at hki
    have hpr : √2 ^ (3 * i) ≤ √2 ^ k := pw_mono hki.le
    have h1 : nm P (AB B f g) ≤ √2 * ((√2 ^ (3 * i)) ^ 2 * l2 f) * √(B.card) := sqc_Qf (P := P) f g (by positivity) hgo B
    set p := √2 ^ (3 * i)
    set q := √2 ^ (3 * j)
    set r := √2 ^ k
    calc nm P (AB B f g) * r ^ 2 ≤ (1.415 * (p ^ 2 * (63 / q)) * (B.card / r ^ 3)) * r ^ 2 := by
          refine mul_le_mul_of_nonneg_right (h1.trans ?_) (by positivity)
          gcongr
      _ = B.card * (89.145 * (p * p / (r * q))) := by field_simp; ring
      _ ≤ B.card * (89.145 * 1) := by
          gcongr
          rw [div_le_one (by positivity)]
          exact mul_le_mul hpr hpq p0.le r0.le
      _ ≤ _ := by gcongr; norm_num

lemma sq8_eq (J : ℕ) : √2 ^ (3 * J) = √8 ^ J := (sqrt8_pow' J).symm

lemma inv_s_le (h : Par H J Lam) : 1 / √2 ^ (3 * J) ≤ H * Lam ^ 4 := by
  rw [sq8_eq, div_le_iff₀ (by positivity)]
  have := h.lo
  linarith

/-- one scale of the second order chain -/
lemma V_step (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E)
    {f g : Site L → ℝ} {i j k : ℕ} (hf : Sc f j) (hg : Sc g i) (hij : i ≤ j) (hj : j ≤ J) (hk : k < 3 * J)
    {B : Finset (Site L)} (hB : 8 ^ k ≤ B.card) (i' : Fin 3) :
    ‖∫ p, AB B f g p * (VV p - VV (shiftP (2 ^ k • unit i') p)) ∂P‖ ≤ B.card * (Lam ^ 5 * (E + H ^ 2)) := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE 0)
  set β := inc (2 ^ k • unit i') (Gj L J) with hβd
  have hβ : l2 β ≤ 90 * √2 ^ k := l2_Dl hL (by omega) i'
  have hh0 := heff_nonneg h hE0
  have hHh := H_heff h hE0
  have hW0 : 0 ≤ E + H ^ 2 := by positivity
  have t1 := tri_bound (P := P) hL hf hg hij hj hk hβ hB hh0 (incS (P := P) h hL hE)
  have t2 := tri_bound' (P := P) hL hf hg hij hj hk hβ hB (by positivity) (incS3 (P := P) h hL hE)
  have bA := bm_AB B f g
  have bi : BM (fun p : Angles L × Angles L => ss (2 ^ k • unit i') p - ss 0 p) := (bm_ss _).sub (bm_ss _)
  have b1 : BM (fun p => AB B f g p * Ps β 0 p * ss 0 p) := (bA.mul (bm_Ps _ _)).mul (bm_ss 0)
  have b2 : BM (fun p => AB B f g p * conj (Ps β 0 p) * (VV p * ss 0 p)) := (bA.mul (bm_Ps _ _).conj).mul (bm_VV.mul (bm_ss 0))
  have b3' : BM (fun p => (2:ℂ) * (ss 0 p * rm H (Gj L J) i' k p)) := (BM.const _).mul ((bm_ss 0).mul (bm_rm _ _ _ _))
  have b3 : BM (fun p => AB B f g p * ((2:ℂ) * (ss 0 p * rm H (Gj L J) i' k p))) := bA.mul b3'
  have b4 : BM (fun p => AB B f g p * ((ss (2 ^ k • unit i') p - ss 0 p) * (ss (2 ^ k • unit i') p - ss 0 p))) := bA.mul (bi.mul bi)
  have e : ∀ p, AB B f g p * (VV p - VV (shiftP (2 ^ k • unit i') p)) =
      (-(H:ℂ)) * (AB B f g p * Ps β 0 p * ss 0 p) + (H:ℂ) * (AB B f g p * conj (Ps β 0 p) * (VV p * ss 0 p)) -
        AB B f g p * ((2:ℂ) * (ss 0 p * rm H (Gj L J) i' k p)) -
        AB B f g p * ((ss (2 ^ k • unit i') p - ss 0 p) * (ss (2 ^ k • unit i') p - ss 0 p)) := by
    intro p
    have e1 : Ps β 0 p = Dl (Gj L J) i' k p := rfl
    rw [e1]
    unfold rm VV
    rw [ss_act, zero_add]; ring
  simp only [e]
  rw [integral_sub ((((BM.const _).mul b1).add ((BM.const _).mul b2)).sub b3).integrable b4.integrable,
    integral_sub (((BM.const _).mul b1).add ((BM.const _).mul b2)).integrable b3.integrable,
    integral_add ((BM.const _).mul b1).integrable ((BM.const _).mul b2).integrable, integral_const_mul, integral_const_mul]
  have nH : ‖(-(H:ℂ))‖ = H := by rw [norm_neg, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
  have nH' : ‖(H:ℂ)‖ = H := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
  have hAn := AB_norm (P := P) hf hg hij hB
  have hA0 := nm_nonneg (P := P) (AB B f g)
  have hN : (0:ℝ) ≤ B.card := Nat.cast_nonneg _
  have t3 : ‖∫ p, AB B f g p * ((2:ℂ) * (ss 0 p * rm H (Gj L J) i' k p)) ∂P‖ ≤ B.card * (11400 * (Lam ^ 2 * (E + H ^ 2))) := by
    refine (norm_int_mul_le bA b3').trans ?_
    have e2 : nm P (fun p => (2:ℂ) * (ss 0 p * rm H (Gj L J) i' k p)) = 2 * nm P (rm H (Gj L J) i' k) := by
      rw [nm_const_mul, Complex.norm_ofNat]
      congr 1
      exact nm_congr_norm fun p => by rw [norm_mul, norm_ss, one_mul]
    rw [e2]
    have r1 := rm_bound (P := P) h hL hE i' k (by omega)
    have r2 := mul_le_mul_of_nonneg_left r1 hA0
    have r3 := mul_le_mul_of_nonneg_right hAn (show 0 ≤ Lam ^ 2 * (E + H ^ 2) by positivity)
    linarith
  have t4 : ‖∫ p, AB B f g p * ((ss (2 ^ k • unit i') p - ss 0 p) * (ss (2 ^ k • unit i') p - ss 0 p)) ∂P‖ ≤ B.card * (34200 * (Lam ^ 2 * (E + H ^ 2))) := by
    refine (norm_int_mul_le bA (bi.mul bi)).trans ?_
    have r1 := sq_bound (P := P) h hL hE i' k (by omega)
    have r2 := mul_le_mul_of_nonneg_left r1 hA0
    have r3 := mul_le_mul_of_nonneg_right hAn (show 0 ≤ 6 * Lam ^ 2 * (E + H ^ 2) by positivity)
    linarith
  have t12 := norm_add_le (-(H:ℂ) * ∫ p, AB B f g p * Ps β 0 p * ss 0 p ∂P) ((H:ℂ) * ∫ p, AB B f g p * conj (Ps β 0 p) * (VV p * ss 0 p) ∂P)
  rw [norm_mul, norm_mul, nH, nH'] at t12
  have t12' := t12.trans (add_le_add (mul_le_mul_of_nonneg_left t1 hH.le) (mul_le_mul_of_nonneg_left t2 hH.le))
  refine (norm_sub_le _ _).trans ((add_le_add ((norm_sub_le _ _).trans (add_le_add t12' t3)) t4).trans ?_)
  · have hw := mul_le_mul_of_nonneg_left (inv_s_le h) hH.le
    have hw2 : H * (H * Lam ^ 4) ≤ Lam ^ 4 * (E + H ^ 2) := by
      have : 0 ≤ Lam ^ 4 * E := by positivity
      nlinarith
    set W := E + H ^ 2 with hW
    set w := 1 / √2 ^ (3 * J) with hwd
    set hf := heff H J Lam E with hhf
    have hLp : 0 < Lam ^ 4 := by positivity
    have a1 : (1:ℝ) ≤ Lam ^ 4 := one_le_pow₀ (by linarith)
    have a2 : Lam ^ 2 ≤ Lam ^ 4 := pow_le_pow_right₀ (by linarith) (by norm_num)
    have a3 : 10 ^ 8 * (Lam ^ 4 * W) ≤ Lam ^ 5 * W := by
      calc 10 ^ 8 * (Lam ^ 4 * W) ≤ Lam * (Lam ^ 4 * W) := by gcongr
        _ = _ := by ring
    have a4 : W ≤ Lam ^ 4 * W := le_mul_of_one_le_left hW0 a1
    have a5 : Lam ^ 2 * W ≤ Lam ^ 4 * W := mul_le_mul_of_nonneg_right a2 hW0
    have a6 : Lam ^ 4 * W * 1000 ≤ Lam ^ 4 * W * 1000 := le_rfl
    -- improved bound for the constant term
    have a7 : 10 ^ 8 * W ≤ Lam ^ 4 * W := by
      apply mul_le_mul_of_nonneg_right _ hW0
      calc (10:ℝ) ^ 8 ≤ Lam ^ 1 := by simpa using hb
        _ ≤ Lam ^ 4 := pow_le_pow_right₀ (by linarith) (by norm_num)
    have a8 : 10 ^ 8 * (Lam ^ 2 * W) ≤ Lam ^ 4 * W := by
      have : 10 ^ 8 * Lam ^ 2 ≤ Lam ^ 4 := by
        calc 10 ^ 8 * Lam ^ 2 ≤ Lam ^ 2 * Lam ^ 2 := by gcongr; nlinarith
          _ = _ := by ring
      nlinarith
    have key : 10 ^ 7 * (4 * (H * hf)) + 10 ^ 7 * (2 * (H * w)) + 45600 * (Lam ^ 2 * W) ≤ Lam ^ 5 * W := by
      linarith
    calc _ = B.card * (10 ^ 7 * (4 * (H * hf)) + 10 ^ 7 * (2 * (H * w)) + 45600 * (Lam ^ 2 * W)) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left key hN

end vstep

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section scales
variable {L : ℕ} [NeZero L]

lemma op_neg {g : Site L → ℝ} {κ : ℝ} (h : Op g κ) : Op (fun y => -g y) κ := by
  intro F
  have := h F
  simp only [mul_neg, Finset.sum_neg_distrib, neg_sq]
  exact this

/-- gradient kernel at scale `8^j` -/
noncomputable def dsc (L : ℕ) [NeZero L] (i : Fin 3) : ℕ → Site L → ℝ
  | 0 => dk i (Gj L 0)
  | (j + 1) => dk i (fun x => Gj L (j + 1) x - Gj L j x)

lemma op_dk_Gj (j : ℕ) (i : Fin 3) : Op (dk i (Gj L j)) ((8:ℝ) ^ j / 2) := by
  have := op_dk_GG (L := L) (mu_pos j) i
  have e : 1 / (2 * mu j) = (8:ℝ) ^ j / 2 := by rw [← one_div_mu]; field_simp
  rwa [e] at this

lemma sc_dsc {J j : ℕ} (hL : 8 ^ J ≤ L) (hj : j ≤ J) (i : Fin 3) : Sc (dsc L i j) j := by
  cases j with
  | zero =>
    refine ⟨?_, ?_⟩
    · have := l2_dk_Gj (L := L) hL (Nat.zero_le _) i
      unfold dsc
      simp only [mul_zero, pow_zero, div_one]; linarith
    · have := op_dk_Gj (L := L) 0 i
      unfold dsc
      refine this.mono (by positivity) ?_
      norm_num
  | succ j =>
    refine ⟨?_, ?_⟩
    · have h1 := l2_dk_diff (L := L) hL hj i
      unfold dsc
      refine h1.trans ?_
      rw [← sqrt8_pow' (j + 1), pow_succ]
      have h2 := sqrt8_le
      have h3 : 0 < √8 ^ j := by positivity
      have h4 : 0 < √8 := by positivity
      rw [div_le_div_iff₀ h3 (by positivity)]
      nlinarith
    · have h1 := op_dk_Gj (L := L) (j + 1) i
      have h2 := (op_neg (op_dk_Gj (L := L) j i)).mono (κ' := (8:ℝ) ^ (j + 1) / 2) (by positivity) (by
        rw [pow_succ]
        have : (0:ℝ) < 8 ^ j := by positivity
        linarith)
      have h3 := h1.add h2
      have e : 2 * ((8:ℝ) ^ (j + 1) / 2) = √2 ^ (6 * (j + 1)) := by
        rw [show 6 * (j + 1) = 2 * (3 * (j + 1)) by ring, pow_mul, x_sq, pow_mul]; norm_num; ring
      rw [e] at h3
      have e2 : dsc L i (j + 1) = fun y => dk i (Gj L (j + 1)) y + -dk i (Gj L j) y := by
        funext y; unfold dsc dk; ring
      rw [e2]; exact h3

lemma sum_dsc (i : Fin 3) (J : ℕ) (y : Site L) : ∑ j ∈ Finset.range (J + 1), dsc L i j y = dk i (Gj L J) y := by
  induction J with
  | zero => simp [dsc]
  | succ J ih => rw [Finset.sum_range_succ, ih]; unfold dsc dk; ring

lemma Ps_sum {ι : Type*} (s : Finset ι) (F : ι → Site L → ℝ) (x : Site L) (p : Angles L × Angles L) :
    Ps (fun y => ∑ j ∈ s, F j y) x p = ∑ j ∈ s, Ps (F j) x p := by
  unfold Ps
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [Complex.ofReal_sum, Finset.sum_mul]

lemma Qf_dsc (i : Fin 3) (J : ℕ) (p : Angles L × Angles L) :
    Qf (dk i (Gj L J)) (dk i (Gj L J)) p = ∑ j ∈ Finset.range (J + 1), ∑ j' ∈ Finset.range (J + 1), Qf (dsc L i j) (dsc L i j') p := by
  have e : dk i (Gj L J) = fun y => ∑ j ∈ Finset.range (J + 1), dsc L i j y := by funext y; rw [sum_dsc]
  unfold Qf
  rw [e, Ps_sum, map_sum, Finset.sum_mul_sum]

lemma Qf_comm (f g : Site L → ℝ) (p : Angles L × Angles L) : Qf f g p = Qf g f p := by unfold Qf; ring

end scales

section Tb
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P] {J : ℕ} {H Lam E : ℝ}

lemma pair_V (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E)
    {f g : Site L → ℝ} {i j : ℕ} (hf : Sc f j) (hg : Sc g i) (hij : i ≤ j) (hj : j ≤ J) :
    ‖∫ p, Qf f g p * VV p ∂P‖ ≤ Lam ^ 9 * (E + H ^ 2) := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE 0)
  have hW0 : 0 ≤ E + H ^ 2 := by positivity
  have hc := chain_gen (act_shiftP (L := L) (P := P)) (bm_Qf f g) bm_VV (α := √2 * (√2 ^ (6 * i) * l2 f))
    (by have := l2_nonneg f; positivity) (sqc_Qf (P := P) f g (by positivity) hg.o) (3 * J) (by rw [pow_two_three]; exact hL)
    (Lam ^ 5 * (E + H ^ 2) / 2) (fun B k i' hk hB hcard => by
      have := V_step (P := P) h hL hE hf hg hij hj hk hcard i'
      have e : 2 * (Lam ^ 5 * (E + H ^ 2) / 2) = Lam ^ 5 * (E + H ^ 2) := by ring
      rw [e]; exact this)
  rw [nm_VV1, sqrt8_pow, show 3 * (3 * J) = 9 * J by ring] at hc
  refine hc.trans ?_
  have e6 : √2 ^ (6 * i) = (√2 ^ (3 * i)) ^ 2 := by rw [← pow_mul]; congr 1; ring
  have eJ : √2 ^ (9 * J) = (√2 ^ (3 * J)) ^ 3 := by rw [← pow_mul]; congr 1; ring
  have hf0 := l2_nonneg f
  have hf' := hf.l
  have hpq : √2 ^ (3 * i) ≤ √2 ^ (3 * j) := pw_mono (by omega)
  have hqs : √2 ^ (3 * j) ≤ √2 ^ (3 * J) := pw_mono (by omega)
  have hw := inv_s_le h
  rw [e6, eJ]
  have p0 : 0 < √2 ^ (3 * i) := by positivity
  have q0 : 0 < √2 ^ (3 * j) := by positivity
  have s0 : 0 < √2 ^ (3 * J) := by positivity
  set p := √2 ^ (3 * i)
  set q := √2 ^ (3 * j)
  set s := √2 ^ (3 * J)
  have h1 : √2 * (p ^ 2 * l2 f) * (1 / s ^ 3) ≤ 90 * (1 / s) ^ 2 := by
    have h2 : p * p ≤ s * q := mul_le_mul (hpq.trans hqs) hpq p0.le s0.le
    have := sqrt2_le
    calc √2 * (p ^ 2 * l2 f) * (1 / s ^ 3) ≤ 1.415 * (p ^ 2 * (63 / q)) * (1 / s ^ 3) := by gcongr
      _ = 89.145 * (p * p / (s * q)) * (1 / s) ^ 2 := by field_simp; ring
      _ ≤ 89.145 * 1 * (1 / s) ^ 2 := by
          gcongr
          rw [div_le_one (by positivity)]; exact h2
      _ ≤ _ := by gcongr; norm_num
  have h3 : (1 / s) ^ 2 ≤ Lam ^ 8 * (E + H ^ 2) := by
    calc (1 / s) ^ 2 ≤ (H * Lam ^ 4) ^ 2 := pow_le_pow_left₀ (by positivity) hw 2
      _ = Lam ^ 8 * H ^ 2 := by ring
      _ ≤ _ := by gcongr; linarith
  have hJ : ((3 * J : ℕ) : ℝ) ≤ 3 * Lam := by push_cast; linarith [h.hJ]
  have h4 : 3 * ((3 * J : ℕ) : ℝ) * (Lam ^ 5 * (E + H ^ 2) / 2) ≤ 5 * (Lam ^ 6 * (E + H ^ 2)) := by
    have : 0 ≤ Lam ^ 5 * (E + H ^ 2) / 2 := by positivity
    calc _ ≤ 3 * (3 * Lam) * (Lam ^ 5 * (E + H ^ 2) / 2) := by gcongr
      _ = 4.5 * (Lam ^ 6 * (E + H ^ 2)) := by ring
      _ ≤ _ := by gcongr; norm_num
  have h5 : Lam ^ 6 * (E + H ^ 2) ≤ Lam ^ 8 * (E + H ^ 2) :=
    mul_le_mul_of_nonneg_right (pow_le_pow_right₀ (by linarith) (by norm_num)) hW0
  have h6 : 100 * (Lam ^ 8 * (E + H ^ 2)) ≤ Lam ^ 9 * (E + H ^ 2) := by
    calc 100 * (Lam ^ 8 * (E + H ^ 2)) ≤ Lam * (Lam ^ 8 * (E + H ^ 2)) := by gcongr; linarith
      _ = _ := by ring
  have h7 := mul_le_mul_of_nonneg_left h3 (show (0:ℝ) ≤ 90 by norm_num)
  have h8 : 0 ≤ Lam ^ 8 * (E + H ^ 2) := by positivity
  linarith

lemma AB_zero (f g : Site L → ℝ) (p : Angles L × Angles L) : AB {0} f g p = Qf f g p := by
  unfold AB
  rw [Finset.sum_singleton, neg_zero, (act_shiftP (L := L) (P := joint L 0 0)).zero]

/-- the three correlations attached to a pair of scales -/
lemma pair_all (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) {j j' : ℕ} (hj : j ≤ J) (hj' : j' ≤ J) :
    ‖∫ p, Qf (dsc L i j) (dsc L i j') p * VV p ∂P‖ ≤ Lam ^ 9 * (E + H ^ 2) ∧
    ‖∫ p, Qf (dsc L i j) (dsc L i j') p * Ps (dk i (Gj L J)) 0 p * ss 0 p ∂P‖ ≤ 10 ^ 7 * (heff H J Lam E + 1 / √2 ^ (3 * J)) ∧
    ‖∫ p, Qf (dsc L i j) (dsc L i j') p * conj (Ps (dk i (Gj L J)) 0 p) * (VV p * ss 0 p) ∂P‖ ≤ 10 ^ 7 * (3 * heff H J Lam E + 1 / √2 ^ (3 * J)) := by
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE 0)
  have hh0 := heff_nonneg h hE0
  have hβ : l2 (dk i (Gj L J)) ≤ 90 * √2 ^ 0 := by
    have := l2_dk_Gj (L := L) hL le_rfl i
    rw [pow_zero]; linarith
  have hk : 0 < 3 * J := by have := h.one; omega
  have hB : 8 ^ 0 ≤ ({0} : Finset (Site L)).card := by simp
  have main : ∀ {f g : Site L → ℝ} {a b : ℕ}, Sc f b → Sc g a → a ≤ b → b ≤ J →
      ‖∫ p, Qf f g p * VV p ∂P‖ ≤ Lam ^ 9 * (E + H ^ 2) ∧
      ‖∫ p, Qf f g p * Ps (dk i (Gj L J)) 0 p * ss 0 p ∂P‖ ≤ 10 ^ 7 * (heff H J Lam E + 1 / √2 ^ (3 * J)) ∧
      ‖∫ p, Qf f g p * conj (Ps (dk i (Gj L J)) 0 p) * (VV p * ss 0 p) ∂P‖ ≤ 10 ^ 7 * (3 * heff H J Lam E + 1 / √2 ^ (3 * J)) := by
    intro f g a b hf hg hab hb
    refine ⟨pair_V (P := P) h hL hE hf hg hab hb, ?_, ?_⟩
    · have := tri_bound (P := P) hL hf hg hab hb hk hβ hB hh0 (incS (P := P) h hL hE)
      simpa only [AB_zero, Finset.card_singleton, Nat.cast_one, one_mul] using this
    · have := tri_bound' (P := P) hL hf hg hab hb hk hβ hB (by positivity) (incS3 (P := P) h hL hE)
      simpa only [AB_zero, Finset.card_singleton, Nat.cast_one, one_mul] using this
  rcases le_total j' j with hjj | hjj
  · exact main (sc_dsc hL hj i) (sc_dsc hL hj' i) hjj hj
  · have := main (sc_dsc hL hj' i) (sc_dsc hL hj i) hjj hj'
    simp only [Qf_comm (dsc L i j') (dsc L i j)] at this
    exact this

/-- Second order bound of the anomalous term, for every translation invariant law. -/
theorem T_bound2 (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) (i : Fin 3) :
    ‖∫ p, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) ∂P‖ ≤ Lam ^ 12 * (E + H ^ 2) := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE 0)
  have hW0 : 0 ≤ E + H ^ 2 := by positivity
  have hh0 := heff_nonneg h hE0
  have hHh := H_heff h hE0
  set D := dk i (Gj L J) with hD
  have e0 : ∀ p, Dl (Gj L J) i 0 p = Ps D 0 p := by
    intro p; unfold Dl; rw [pow_zero, one_smul]; rfl
  have e : ∀ p : Angles L × Angles L, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) =
      ∑ j ∈ Finset.range (J + 1), ∑ j' ∈ Finset.range (J + 1), (Qf (dsc L i j) (dsc L i j') p * VV p +
        (H / 2 : ℂ) * (Qf (dsc L i j) (dsc L i j') p * Ps D 0 p * ss 0 p) +
        (-(H / 2 : ℂ)) * (Qf (dsc L i j) (dsc L i j') p * conj (Ps D 0 p) * (VV p * ss 0 p))) +
      Qf D D p * (ss 0 p * rm H (Gj L J) i 0 p) := by
    intro p
    have e1 : conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) = Qf D D p := by unfold Qf; rw [zz_eq]
    have e2 : ss (unit i) p = ss 0 p + (H / 2 : ℂ) * (Ps D 0 p - VV p * conj (Ps D 0 p)) + rm H (Gj L J) i 0 p := by
      unfold rm; rw [e0, pow_zero, one_smul]; ring
    have e3 : ∑ j ∈ Finset.range (J + 1), ∑ j' ∈ Finset.range (J + 1), (Qf (dsc L i j) (dsc L i j') p * VV p +
        (H / 2 : ℂ) * (Qf (dsc L i j) (dsc L i j') p * Ps D 0 p * ss 0 p) +
        (-(H / 2 : ℂ)) * (Qf (dsc L i j) (dsc L i j') p * conj (Ps D 0 p) * (VV p * ss 0 p))) =
        Qf D D p * (VV p + (H / 2 : ℂ) * (Ps D 0 p * ss 0 p) + (-(H / 2 : ℂ)) * (conj (Ps D 0 p) * (VV p * ss 0 p))) := by
      rw [hD, Qf_dsc, Finset.sum_mul]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun j' _ => ?_
      ring
    rw [e1, e3]
    conv_lhs => rw [e2]
    unfold VV; ring
  simp only [e]
  have b1 : ∀ j j', BM (fun p => Qf (dsc L i j) (dsc L i j') p * VV p) := fun j j' => (bm_Qf _ _).mul bm_VV
  have b2 : ∀ j j', BM (fun p => (H / 2 : ℂ) * (Qf (dsc L i j) (dsc L i j') p * Ps D 0 p * ss 0 p)) := fun j j' =>
    (BM.const _).mul (((bm_Qf _ _).mul (bm_Ps _ _)).mul (bm_ss 0))
  have b3 : ∀ j j', BM (fun p => (-(H / 2 : ℂ)) * (Qf (dsc L i j) (dsc L i j') p * conj (Ps D 0 p) * (VV p * ss 0 p))) := fun j j' =>
    (BM.const _).mul (((bm_Qf _ _).mul (bm_Ps _ _).conj).mul (bm_VV.mul (bm_ss 0)))
  have b123 := fun j j' => ((b1 j j').add (b2 j j')).add (b3 j j')
  have b4' : BM (fun p => ss 0 p * rm H (Gj L J) i 0 p) := (bm_ss 0).mul (bm_rm _ _ _ _)
  have b4 : BM (fun p => Qf D D p * (ss 0 p * rm H (Gj L J) i 0 p)) := (bm_Qf _ _).mul b4'
  rw [integral_add (BM.sum _ fun j _ => BM.sum _ fun j' _ => b123 j j').integrable b4.integrable,
    integral_finsetSum _ fun j _ => (BM.sum _ fun j' _ => b123 j j').integrable]
  have k4 : ‖∫ p, Qf D D p * (ss 0 p * rm H (Gj L J) i 0 p) ∂P‖ ≤ 22032 * (E + H ^ 2) := by
    refine (norm_int_mul_le (bm_Qf _ _) b4').trans ?_
    have h1 : nm P (Qf D D) ≤ 204 := by
      refine (nm_Qf (P := P) _ _).trans ?_
      have h2 := l2_dk_Gj (L := L) hL le_rfl i
      have h3 := l2_nonneg (dk i (Gj L J))
      calc √2 * (l2 D * l2 D) ≤ 1.415 * (12 * 12) := by
            have := sqrt2_le
            gcongr
        _ ≤ 204 := by norm_num
    have h2 : nm P (fun p => ss 0 p * rm H (Gj L J) i 0 p) = nm P (rm H (Gj L J) i 0) :=
      nm_congr_norm fun p => by rw [norm_mul, norm_ss, one_mul]
    rw [h2]
    calc nm P (Qf D D) * nm P (rm H (Gj L J) i 0) ≤ 204 * (108 * (E + H ^ 2)) :=
          mul_le_mul h1 (rm_zero (P := P) h hL hE i) (nm_nonneg _) (by norm_num)
      _ = _ := by ring
  have hw := mul_le_mul_of_nonneg_left (inv_s_le h) hH.le
  have hw2 : H * (H * Lam ^ 4) ≤ Lam ^ 4 * (E + H ^ 2) := by
    have : 0 ≤ Lam ^ 4 * E := by positivity
    nlinarith
  have hW9 : Lam ^ 4 * (E + H ^ 2) * 10 ^ 8 ≤ Lam ^ 9 * (E + H ^ 2) := by
    calc Lam ^ 4 * (E + H ^ 2) * 10 ^ 8 ≤ Lam ^ 4 * (E + H ^ 2) * Lam ^ 5 := by
          gcongr
          exact hb.trans (le_self_pow₀ (by linarith) (by norm_num))
      _ = _ := by ring
  have hW4 : E + H ^ 2 ≤ Lam ^ 4 * (E + H ^ 2) := le_mul_of_one_le_left hW0 (one_le_pow₀ (by linarith))
  have kp : ∀ j ∈ Finset.range (J + 1), ∀ j' ∈ Finset.range (J + 1), ‖∫ p, (Qf (dsc L i j) (dsc L i j') p * VV p +
        (H / 2 : ℂ) * (Qf (dsc L i j) (dsc L i j') p * Ps D 0 p * ss 0 p) +
        (-(H / 2 : ℂ)) * (Qf (dsc L i j) (dsc L i j') p * conj (Ps D 0 p) * (VV p * ss 0 p))) ∂P‖ ≤ 22 * (Lam ^ 9 * (E + H ^ 2)) := by
    intro j hj j' hj'
    obtain ⟨p1, p2, p3⟩ := pair_all (P := P) h hL hE i (show j ≤ J by have := Finset.mem_range.1 hj; omega)
      (show j' ≤ J by have := Finset.mem_range.1 hj'; omega)
    rw [integral_add ((b1 j j').add (b2 j j')).integrable (b3 j j').integrable, integral_add (b1 j j').integrable (b2 j j').integrable,
      integral_const_mul, integral_const_mul]
    refine (norm_add_le _ _).trans ((add_le_add (norm_add_le _ _) le_rfl).trans ?_)
    rw [norm_mul, norm_mul, norm_neg]
    have hh : ‖(H / 2 : ℂ)‖ = H / 2 := by
      rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]; norm_num
    rw [hh]
    have q2 := mul_le_mul_of_nonneg_left p2 (show 0 ≤ H / 2 by linarith)
    have q3 := mul_le_mul_of_nonneg_left p3 (show 0 ≤ H / 2 by linarith)
    have hWn : 0 ≤ Lam ^ 9 * (E + H ^ 2) := by positivity
    linarith
  have k123 : ‖∑ j ∈ Finset.range (J + 1), ∫ p, ∑ j' ∈ Finset.range (J + 1), (Qf (dsc L i j) (dsc L i j') p * VV p +
        (H / 2 : ℂ) * (Qf (dsc L i j) (dsc L i j') p * Ps D 0 p * ss 0 p) +
        (-(H / 2 : ℂ)) * (Qf (dsc L i j) (dsc L i j') p * conj (Ps D 0 p) * (VV p * ss 0 p))) ∂P‖ ≤ Lam * (Lam * (22 * (Lam ^ 9 * (E + H ^ 2)))) := by
    have hWn : 0 ≤ 22 * (Lam ^ 9 * (E + H ^ 2)) := by positivity
    have inner : ∀ j ∈ Finset.range (J + 1), ‖∫ p, ∑ j' ∈ Finset.range (J + 1), (Qf (dsc L i j) (dsc L i j') p * VV p +
        (H / 2 : ℂ) * (Qf (dsc L i j) (dsc L i j') p * Ps D 0 p * ss 0 p) +
        (-(H / 2 : ℂ)) * (Qf (dsc L i j) (dsc L i j') p * conj (Ps D 0 p) * (VV p * ss 0 p))) ∂P‖ ≤ Lam * (22 * (Lam ^ 9 * (E + H ^ 2))) := by
      intro j hj
      rw [integral_finsetSum _ fun j' _ => (b123 j j').integrable]
      refine (norm_sum_le _ _).trans ((Finset.sum_le_sum (kp j hj)).trans ?_)
      rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
      refine mul_le_mul_of_nonneg_right ?_ hWn
      push_cast; exact h.hJ
    refine (norm_sum_le _ _).trans ((Finset.sum_le_sum inner).trans ?_)
    rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    refine mul_le_mul_of_nonneg_right ?_ (by positivity)
    push_cast; exact h.hJ
  refine (norm_add_le _ _).trans ((add_le_add k123 k4).trans ?_)
  have f1 : Lam * (Lam * (22 * (Lam ^ 9 * (E + H ^ 2)))) = 22 * (Lam ^ 11 * (E + H ^ 2)) := by ring
  have f2 : E + H ^ 2 ≤ Lam ^ 11 * (E + H ^ 2) := le_mul_of_one_le_left hW0 (one_le_pow₀ (by linarith))
  have f3 : 10 ^ 8 * (Lam ^ 11 * (E + H ^ 2)) ≤ Lam ^ 12 * (E + H ^ 2) := by
    calc 10 ^ 8 * (Lam ^ 11 * (E + H ^ 2)) ≤ Lam * (Lam ^ 11 * (E + H ^ 2)) := by gcongr
      _ = _ := by ring
  rw [f1]
  linarith

end Tb

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

lemma norm_exp_sub_le (a b : ℝ) : ‖Complex.exp ((a:ℂ) * Complex.I) - Complex.exp ((b:ℂ) * Complex.I)‖ ≤ |a - b| := by
  rw [← abs_of_nonneg (norm_nonneg (Complex.exp ((a:ℂ) * Complex.I) - Complex.exp ((b:ℂ) * Complex.I)))]
  apply sq_le_sq.1
  rw [Complex.sq_norm, Complex.normSq_apply]
  simp only [Complex.sub_re, Complex.sub_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
  have h := Real.one_sub_sq_div_two_le_cos (x := a - b)
  rw [Real.cos_sub] at h
  nlinarith [Real.sin_sq_add_cos_sq a, Real.sin_sq_add_cos_sq b]

lemma conj_exp (a : ℝ) : ‖conj (Complex.exp ((a:ℂ) * Complex.I))‖ = 1 := by
  rw [RCLike.norm_conj, Complex.norm_exp_ofReal_mul_I]

section trial
variable {L : ℕ} [NeZero L] {H : ℝ}

/-- shot kernel -/
def dK (K : ℕ → Site L → ℝ) (n : ℕ) (y : Site L) : ℝ := K (n + 1) y - K n y

/-- angles of the multi-shot trial configuration -/
noncomputable def tt (H : ℝ) (K : ℕ → Site L → ℝ) : ℕ → Angles L × Angles L → Site L → ℝ
  | 0, _, _ => 0
  | (n + 1), p, x => tt H K n p x + H * (conj (Complex.exp ((tt H K n p x : ℂ) * Complex.I)) * Ps (dK K n) x p).im

/-- deviation of the trial increments from the linear response -/
noncomputable def rr (H : ℝ) (K : ℕ → Site L → ℝ) (i : Fin 3) (n : ℕ) (p : Angles L × Angles L) : ℝ :=
  tt H K n p (unit i) - tt H K n p 0 - H * (conj (Complex.exp ((tt H K n p 0 : ℂ) * Complex.I)) * Ps (dk i (K n)) 0 p).im

lemma Ps_unit (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : Ps G (unit i) p = Ps G 0 p + Ps (dk i G) 0 p := by
  have := Ps_sub_zero G (unit i) p
  rw [inc_unit] at this
  rw [← this]; ring

/-- the source term of the recursion -/
noncomputable def Ys (K : ℕ → Site L → ℝ) (i : Fin 3) (n : ℕ) (p : Angles L × Angles L) : ℝ :=
  ‖Ps (dk i (K n)) 0 p‖ * ‖Ps (dK K n) (unit i) p‖ + ‖Ps (dK K n) 0 p‖ * (‖Ps (dk i (K n)) 0 p‖ + ‖Ps (dk i (dK K n)) 0 p‖)

lemma Ys_nonneg (K : ℕ → Site L → ℝ) (i : Fin 3) (n : ℕ) (p : Angles L × Angles L) : 0 ≤ Ys K i n p := by unfold Ys; positivity

lemma dk_dK (K : ℕ → Site L → ℝ) (i : Fin 3) (n : ℕ) (p : Angles L × Angles L) :
    Ps (dk i (K (n + 1))) 0 p = Ps (dk i (K n)) 0 p + Ps (dk i (dK K n)) 0 p := by
  rw [Ps_add]
  congr 1
  funext y; unfold dk dK; ring

lemma rr_step (hH : 0 ≤ H) (K : ℕ → Site L → ℝ) (i : Fin 3) (n : ℕ) (p : Angles L × Angles L) :
    |rr H K i (n + 1) p| ≤ |rr H K i n p| * (1 + H * ‖Ps (dK K n) (unit i) p‖) + H ^ 2 * Ys K i n p := by
  set t := tt H K n p 0 with ht
  set t' := tt H K n p (unit i) with ht'
  set ψ := Ps (dK K n) 0 p with hψ
  set ψ' := Ps (dK K n) (unit i) p with hψ'
  set Z := Ps (dk i (K n)) 0 p with hZ
  set z := Ps (dk i (dK K n)) 0 p with hz
  set a := Complex.exp ((t : ℂ) * Complex.I) with ha
  set a' := Complex.exp ((t' : ℂ) * Complex.I) with ha'
  set b := Complex.exp (((tt H K (n + 1) p 0 : ℝ) : ℂ) * Complex.I) with hb
  have hz' : ψ' = ψ + z := Ps_unit (dK K n) i p
  have e1 : tt H K (n + 1) p 0 = t + H * (conj a * ψ).im := rfl
  have e2 : tt H K (n + 1) p (unit i) = t' + H * (conj a' * ψ').im := rfl
  have e3 : rr H K i (n + 1) p = rr H K i n p + H * (conj (a' - a) * ψ').im + H * (conj (a - b) * (Z + z)).im := by
    unfold rr
    rw [dk_dK, ← hb, e2, e1, ← ht, ← ht', ← ha, ← hZ, ← hz]
    have : conj a * z = conj a * ψ' - conj a * ψ := by rw [hz']; ring
    simp only [map_sub, sub_mul, mul_add, Complex.sub_im, Complex.add_im]
    rw [this, Complex.sub_im]
    ring
  have h1 : ‖a' - a‖ ≤ |rr H K i n p| + H * ‖Z‖ := by
    refine (norm_exp_sub_le t' t).trans ?_
    have e4 : t' - t = rr H K i n p + H * (conj a * Z).im := by unfold rr; ring
    rw [e4]
    refine (abs_add_le _ _).trans (add_le_add le_rfl ?_)
    rw [abs_mul, abs_of_nonneg hH]
    refine mul_le_mul_of_nonneg_left ((Complex.abs_im_le_norm _).trans ?_) hH
    rw [norm_mul, conj_exp, one_mul]
  have h2 : ‖a - b‖ ≤ H * ‖ψ‖ := by
    refine (norm_exp_sub_le t _).trans ?_
    rw [e1]
    have : t - (t + H * (conj a * ψ).im) = -(H * (conj a * ψ).im) := by ring
    rw [this, abs_neg, abs_mul, abs_of_nonneg hH]
    refine mul_le_mul_of_nonneg_left ((Complex.abs_im_le_norm _).trans ?_) hH
    rw [norm_mul, conj_exp, one_mul]
  have h3 : |H * (conj (a' - a) * ψ').im| ≤ H * ((|rr H K i n p| + H * ‖Z‖) * ‖ψ'‖) := by
    rw [abs_mul, abs_of_nonneg hH]
    refine mul_le_mul_of_nonneg_left ((Complex.abs_im_le_norm _).trans ?_) hH
    rw [norm_mul, RCLike.norm_conj]
    exact mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
  have h4 : |H * (conj (a - b) * (Z + z)).im| ≤ H * (H * ‖ψ‖ * (‖Z‖ + ‖z‖)) := by
    rw [abs_mul, abs_of_nonneg hH]
    refine mul_le_mul_of_nonneg_left ((Complex.abs_im_le_norm _).trans ?_) hH
    rw [norm_mul, RCLike.norm_conj]
    exact mul_le_mul h2 (norm_add_le _ _) (norm_nonneg _) (by positivity)
  rw [e3]
  refine (abs_add_le _ _).trans ((add_le_add ((abs_add_le _ _).trans (add_le_add le_rfl h3)) h4).trans (le_of_eq ?_))
  unfold Ys
  ring

/-- discrete Gronwall inequality -/
lemma rr_gron (hH : 0 ≤ H) (K : ℕ → Site L → ℝ) (hK : K 0 = 0) (i : Fin 3) (n : ℕ) (p : Angles L × Angles L) :
    |rr H K i n p| ≤ H ^ 2 * (∑ m ∈ Finset.range n, Ys K i m p) * Real.exp (∑ m ∈ Finset.range n, H * ‖Ps (dK K m) (unit i) p‖) := by
  induction n with
  | zero =>
    have : rr H K i 0 p = 0 := by
      unfold rr
      have h0 : Ps (dk i (K 0)) 0 p = 0 := by
        rw [hK]; unfold Ps dk; simp
      rw [h0]; simp [tt]
    rw [this]; simp
  | succ n ih =>
    refine (rr_step hH K i n p).trans ?_
    rw [Finset.sum_range_succ, Finset.sum_range_succ, Real.exp_add]
    set S := ∑ m ∈ Finset.range n, Ys K i m p with hS
    set s := ∑ m ∈ Finset.range n, H * ‖Ps (dK K m) (unit i) p‖ with hs
    set x := H * ‖Ps (dK K n) (unit i) p‖ with hx
    have hx0 : 0 ≤ x := by positivity
    have hS0 : 0 ≤ S := Finset.sum_nonneg fun m _ => Ys_nonneg K i m p
    have hs0 : 0 ≤ s := Finset.sum_nonneg fun m _ => by positivity
    have hY := Ys_nonneg K i n p
    have h1 : 1 + x ≤ Real.exp x := by rw [add_comm]; exact Real.add_one_le_exp x
    have h2 : 1 ≤ Real.exp s * Real.exp x := by rw [← Real.exp_add]; exact Real.one_le_exp (by linarith)
    calc |rr H K i n p| * (1 + x) + H ^ 2 * Ys K i n p
        ≤ H ^ 2 * S * Real.exp s * Real.exp x + H ^ 2 * Ys K i n p * (Real.exp s * Real.exp x) := by
          refine add_le_add (mul_le_mul ih h1 (by linarith) (by positivity)) (le_mul_of_one_le_right (by positivity) h2)
      _ = _ := by ring

/-! ### Covariance, measurability -/

lemma Ps_congr (g : Site L → ℝ) (x : Site L) {p q : Angles L × Angles L} (h : p.1 = q.1) : Ps g x p = Ps g x q := by
  unfold Ps nn; rw [h]

lemma tt_congr (H : ℝ) (K : ℕ → Site L → ℝ) (n : ℕ) {p q : Angles L × Angles L} (h : p.1 = q.1) (x : Site L) : tt H K n p x = tt H K n q x := by
  induction n with
  | zero => rfl
  | succ n ih => unfold tt; rw [ih, Ps_congr _ _ h]

lemma tt_shift (H : ℝ) (K : ℕ → Site L → ℝ) (n : ℕ) (p : Angles L × Angles L) (x z : Site L) : tt H K n (shiftP z p) x = tt H K n p (x + z) := by
  induction n with
  | zero => rfl
  | succ n ih => unfold tt; rw [ih, Ps_act]

lemma measurable_tt (H : ℝ) (K : ℕ → Site L → ℝ) (n : ℕ) (x : Site L) : Measurable fun p : Angles L × Angles L => tt H K n p x := by
  induction n with
  | zero => exact measurable_const
  | succ n ih =>
    unfold tt
    refine ih.add (Measurable.const_mul (Complex.measurable_im.comp ?_) _)
    refine Measurable.mul ?_ (bm_Ps _ _).meas
    exact Complex.continuous_conj.measurable.comp (Complex.measurable_exp.comp ((Complex.measurable_ofReal.comp ih).mul_const _))

lemma bdd_tt (H : ℝ) (K : ℕ → Site L → ℝ) (n : ℕ) (x : Site L) : ∃ C : ℝ, ∀ p : Angles L × Angles L, |tt H K n p x| ≤ C := by
  induction n with
  | zero => exact ⟨0, fun p => by simp [tt]⟩
  | succ n ih =>
    obtain ⟨C, hC⟩ := ih
    obtain ⟨D, hD⟩ := (bm_Ps (dK K n) x).bdd
    refine ⟨C + |H| * D, fun p => ?_⟩
    unfold tt
    refine (abs_add_le _ _).trans (add_le_add (hC p) ?_)
    rw [abs_mul]
    refine mul_le_mul_of_nonneg_left ((Complex.abs_im_le_norm _).trans ?_) (abs_nonneg _)
    rw [norm_mul, conj_exp, one_mul]; exact hD p

lemma rb_rr (H : ℝ) (K : ℕ → Site L → ℝ) (i : Fin 3) (n : ℕ) : RB (rr H K i n) := by
  have h1 : ∀ x : Site L, RB (fun p : Angles L × Angles L => tt H K n p x) := fun x => ⟨measurable_tt H K n x, bdd_tt H K n x⟩
  have h2 : BM (fun p : Angles L × Angles L => conj (Complex.exp ((tt H K n p 0 : ℂ) * Complex.I)) * Ps (dk i (K n)) 0 p) := by
    refine BM.mul ?_ (bm_Ps _ _)
    refine ⟨Complex.continuous_conj.measurable.comp (Complex.measurable_exp.comp ((Complex.measurable_ofReal.comp (measurable_tt H K n 0)).mul_const _)), 1, fun p => ?_⟩
    rw [conj_exp]
  have h3 := ((h1 (unit i)).add ((RB.const (-1)).mul (h1 0))).add ((RB.const (-H)).mul (RB.im h2))
  have e : rr H K i n = fun p => tt H K n p (unit i) + -1 * tt H K n p 0 + -H * (conj (Complex.exp ((tt H K n p 0 : ℂ) * Complex.I)) * Ps (dk i (K n)) 0 p).im := by
    funext p; unfold rr; ring
  rw [e]; exact h3

end trial

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

lemma poly8 {a b c d : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    (1008 * (c * b) + 1008 * (a * c) + 1512 * (a * d)) ^ 4 ≤ 1260 ^ 4 * 64 * (a ^ 8 + b ^ 8 + c ^ 8 + d ^ 8) := by
  have h1 : 1008 * (c * b) + 1008 * (a * c) + 1512 * (a * d) ≤ 1260 * (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) := by
    nlinarith [sq_nonneg (c - b), sq_nonneg (a - c), sq_nonneg (a - d), sq_nonneg b, sq_nonneg d, sq_nonneg c]
  have h0 : 0 ≤ 1008 * (c * b) + 1008 * (a * c) + 1512 * (a * d) := by positivity
  have h2 : (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) ^ 2 ≤ 4 * (a ^ 4 + b ^ 4 + c ^ 4 + d ^ 4) := by
    nlinarith [sq_nonneg (a ^ 2 - b ^ 2), sq_nonneg (a ^ 2 - c ^ 2), sq_nonneg (a ^ 2 - d ^ 2), sq_nonneg (b ^ 2 - c ^ 2),
      sq_nonneg (b ^ 2 - d ^ 2), sq_nonneg (c ^ 2 - d ^ 2)]
  have h3 : (a ^ 4 + b ^ 4 + c ^ 4 + d ^ 4) ^ 2 ≤ 4 * (a ^ 8 + b ^ 8 + c ^ 8 + d ^ 8) := by
    nlinarith [sq_nonneg (a ^ 4 - b ^ 4), sq_nonneg (a ^ 4 - c ^ 4), sq_nonneg (a ^ 4 - d ^ 4), sq_nonneg (b ^ 4 - c ^ 4),
      sq_nonneg (b ^ 4 - d ^ 4), sq_nonneg (c ^ 4 - d ^ 4)]
  calc (1008 * (c * b) + 1008 * (a * c) + 1512 * (a * d)) ^ 4 ≤ (1260 * (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2)) ^ 4 := pow_le_pow_left₀ h0 h1 4
    _ = 1260 ^ 4 * ((a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) ^ 2) ^ 2 := by ring
    _ ≤ 1260 ^ 4 * (4 * (a ^ 4 + b ^ 4 + c ^ 4 + d ^ 4)) ^ 2 := by gcongr
    _ = 1260 ^ 4 * 16 * (a ^ 4 + b ^ 4 + c ^ 4 + d ^ 4) ^ 2 := by ring
    _ ≤ 1260 ^ 4 * 16 * (4 * (a ^ 8 + b ^ 8 + c ^ 8 + d ^ 8)) := by gcongr
    _ = _ := by ring

lemma pow8_le_exp {a : ℝ} (ha : 0 ≤ a) : a ^ 8 ≤ 40320 * Real.exp a := by
  have := Real.pow_div_factorial_le_exp a ha 8
  have e : ((Nat.factorial 8 : ℕ) : ℝ) = 40320 := by norm_num [Nat.factorial]
  rw [e, div_le_iff₀ (by norm_num)] at this; linarith

lemma sum_pow4_le {ι : Type*} (s : Finset ι) (f : ι → ℝ) : (∑ i ∈ s, f i) ^ 4 ≤ (s.card : ℝ) ^ 3 * ∑ i ∈ s, f i ^ 4 := by
  have h1 := sq_sum_le_card_mul_sum_sq (s := s) (f := f)
  have h2 := sq_sum_le_card_mul_sum_sq (s := s) (f := fun i => f i ^ 2)
  have h3 : 0 ≤ ∑ i ∈ s, f i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  have hc : (0:ℝ) ≤ s.card := Nat.cast_nonneg _
  calc (∑ i ∈ s, f i) ^ 4 = ((∑ i ∈ s, f i) ^ 2) ^ 2 := by ring
    _ ≤ ((s.card : ℝ) * ∑ i ∈ s, f i ^ 2) ^ 2 := pow_le_pow_left₀ (sq_nonneg _) h1 2
    _ = (s.card : ℝ) ^ 2 * (∑ i ∈ s, f i ^ 2) ^ 2 := by ring
    _ ≤ (s.card : ℝ) ^ 2 * ((s.card : ℝ) * ∑ i ∈ s, (f i ^ 2) ^ 2) := by gcongr
    _ = _ := by
        have : ∀ i, (f i ^ 2) ^ 2 = f i ^ 4 := fun i => by ring
        simp only [this]; ring

/-- the exponential of an average is at most the sum of the exponentials -/
lemma exp_avg_le {N : ℕ} (hN : 0 < N) (f : ℕ → ℝ) :
    Real.exp (∑ m ∈ Finset.range N, 1 / (N:ℝ) * f m) ≤ ∑ m ∈ Finset.range N, Real.exp (f m) := by
  have hN' : (0:ℝ) < N := by exact_mod_cast hN
  obtain ⟨m, hm, hle⟩ := Finset.exists_max_image (Finset.range N) f ⟨0, Finset.mem_range.2 hN⟩
  have h1 : ∑ k ∈ Finset.range N, 1 / (N:ℝ) * f k ≤ f m := by
    calc ∑ k ∈ Finset.range N, 1 / (N:ℝ) * f k ≤ ∑ k ∈ Finset.range N, 1 / (N:ℝ) * f m :=
          Finset.sum_le_sum fun k hk => mul_le_mul_of_nonneg_left (hle k hk) (by positivity)
      _ = f m := by rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]; field_simp
  refine (Real.exp_le_exp.2 h1).trans ?_
  exact Finset.single_le_sum (f := fun m => Real.exp (f m)) (fun k _ => (Real.exp_pos _).le) hm

section prob
variable {L : ℕ} [NeZero L] {P : Measure (Angles L × Angles L)} [Law L P] {H : ℝ}

lemma rb_exp (g : Site L → ℝ) (x : Site L) (σ : ℝ) : RB (fun p => Real.exp (‖Ps g x p‖ / σ)) := by
  have h := ((RB.const (1 / σ)).mul (RB.of_bm (bm_Ps g x))).exp
  have e : (fun p => Real.exp (‖Ps g x p‖ / σ)) = fun p => Real.exp (1 / σ * ‖Ps g x p‖) := by
    funext p; congr 1; ring
  rw [e]; exact h

/-- mean square of the deviation of the trial configuration -/
theorem rr_l2 (hH : 0 ≤ H) (K : ℕ → Site L → ℝ) (hK : K 0 = 0) (i : Fin 3) {N : ℕ} (hN : 0 < N) (ℓ : ℕ → ℝ) (hℓ : ∀ n < N, 0 < ℓ n)
    (h1 : ∀ n < N, l2 (dK K n) ≤ 24 * ℓ n) (h2 : ∀ n < N, l2 (dk i (K n)) ≤ 42 / ℓ n) (h3 : ∀ n < N, l2 (dk i (dK K n)) ≤ 63 / ℓ n)
    (h4 : ∀ n < N, 96 * H * ℓ n * N ≤ 1) :
    ∫ p, rr H K i N p ^ 2 ∂P ≤ H ^ 4 * (10 ^ 22 * (N:ℝ) ^ 4) := by
  have hN' : (0:ℝ) < N := by exact_mod_cast hN
  have hN1 : (1:ℝ) ≤ N := by exact_mod_cast hN
  set A : ℕ → Angles L × Angles L → ℝ := fun m p => Real.exp (‖Ps (dK K m) 0 p‖ / (24 * ℓ m)) with hA
  set B : ℕ → Angles L × Angles L → ℝ := fun m p => Real.exp (‖Ps (dK K m) (unit i) p‖ / (24 * ℓ m)) with hB
  set C : ℕ → Angles L × Angles L → ℝ := fun m p => Real.exp (‖Ps (dk i (K m)) 0 p‖ / (42 / ℓ m)) with hC
  set D : ℕ → Angles L × Angles L → ℝ := fun m p => Real.exp (‖Ps (dk i (dK K m)) 0 p‖ / (63 / ℓ m)) with hD
  have rA : ∀ m, RB (A m) := fun m => rb_exp _ _ _
  have rB : ∀ m, RB (B m) := fun m => rb_exp _ _ _
  have rC : ∀ m, RB (C m) := fun m => rb_exp _ _ _
  have rD : ∀ m, RB (D m) := fun m => rb_exp _ _ _
  set c₁ : ℝ := 1260 ^ 4 * 64 * 40320 with hc₁
  have hY : ∀ m < N, ∀ p, Ys K i m p ^ 4 ≤ c₁ * ((A m p + B m p) + (C m p + D m p)) := by
    intro m hm p
    have hℓm := hℓ m hm
    set a := ‖Ps (dK K m) 0 p‖ / (24 * ℓ m) with ha
    set b := ‖Ps (dK K m) (unit i) p‖ / (24 * ℓ m) with hb
    set c := ‖Ps (dk i (K m)) 0 p‖ / (42 / ℓ m) with hc
    set d := ‖Ps (dk i (dK K m)) 0 p‖ / (63 / ℓ m) with hd
    have a0 : 0 ≤ a := by positivity
    have b0 : 0 ≤ b := by positivity
    have c0 : 0 ≤ c := by positivity
    have d0 : 0 ≤ d := by positivity
    have e : Ys K i m p = 1008 * (c * b) + 1008 * (a * c) + 1512 * (a * d) := by
      unfold Ys
      rw [ha, hb, hc, hd]; field_simp; ring
    rw [e]
    refine (poly8 a0 b0 c0 d0).trans ?_
    have := pow8_le_exp a0
    have := pow8_le_exp b0
    have := pow8_le_exp c0
    have := pow8_le_exp d0
    have e2 : A m p = Real.exp a := rfl
    have e3 : B m p = Real.exp b := rfl
    have e4 : C m p = Real.exp c := rfl
    have e5 : D m p = Real.exp d := rfl
    rw [e2, e3, e4, e5, hc₁]
    linarith
  have hpt : ∀ p, rr H K i N p ^ 2 ≤ H ^ 4 * (1 / 2 * ((N:ℝ) ^ 3 * ∑ m ∈ Finset.range N, c₁ * ((A m p + B m p) + (C m p + D m p))) +
      1 / 2 * ∑ m ∈ Finset.range N, B m p) := by
    intro p
    have hg := rr_gron hH K hK i N p
    set S := ∑ m ∈ Finset.range N, Ys K i m p with hS
    set s := ∑ m ∈ Finset.range N, H * ‖Ps (dK K m) (unit i) p‖ with hs
    have hS0 : 0 ≤ S := Finset.sum_nonneg fun m _ => Ys_nonneg K i m p
    have k1 : rr H K i N p ^ 2 ≤ (H ^ 2 * S * Real.exp s) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hg 2
    have k2 : S ^ 4 ≤ (N:ℝ) ^ 3 * ∑ m ∈ Finset.range N, c₁ * ((A m p + B m p) + (C m p + D m p)) := by
      have := sum_pow4_le (Finset.range N) (fun m => Ys K i m p)
      rw [Finset.card_range] at this
      refine this.trans (mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun m hm => hY m (Finset.mem_range.1 hm) p) (by positivity))
    have k3 : Real.exp s ^ 4 ≤ ∑ m ∈ Finset.range N, B m p := by
      have e1 : Real.exp s ^ 4 = Real.exp (4 * s) := by rw [← Real.exp_nat_mul]; norm_num
      rw [e1]
      refine le_trans (Real.exp_le_exp.2 ?_) (exp_avg_le hN fun m => ‖Ps (dK K m) (unit i) p‖ / (24 * ℓ m))
      rw [hs, Finset.mul_sum]
      refine Finset.sum_le_sum fun m hm => ?_
      have hm' := Finset.mem_range.1 hm
      have hℓm := hℓ m hm'
      have h5 := h4 m hm'
      have h6 := norm_nonneg (Ps (dK K m) (unit i) p)
      rw [one_div_mul_eq_div, div_div, le_div_iff₀ (by positivity)]
      calc 4 * (H * ‖Ps (dK K m) (unit i) p‖) * (24 * ℓ m * N) = (96 * H * ℓ m * N) * ‖Ps (dK K m) (unit i) p‖ := by ring
        _ ≤ 1 * ‖Ps (dK K m) (unit i) p‖ := mul_le_mul_of_nonneg_right h5 h6
        _ = _ := one_mul _
    have k4 : (S * Real.exp s) ^ 2 ≤ 1 / 2 * S ^ 4 + 1 / 2 * Real.exp s ^ 4 := by nlinarith [sq_nonneg (S ^ 2 - Real.exp s ^ 2)]
    calc rr H K i N p ^ 2 ≤ (H ^ 2 * S * Real.exp s) ^ 2 := k1
      _ = H ^ 4 * (S * Real.exp s) ^ 2 := by ring
      _ ≤ H ^ 4 * (1 / 2 * S ^ 4 + 1 / 2 * Real.exp s ^ 4) := mul_le_mul_of_nonneg_left k4 (by positivity)
      _ ≤ _ := by
          refine mul_le_mul_of_nonneg_left ?_ (by positivity)
          exact add_le_add (mul_le_mul_of_nonneg_left k2 (by norm_num)) (mul_le_mul_of_nonneg_left k3 (by norm_num))
  have r1 : ∀ m, RB (fun p => c₁ * ((A m p + B m p) + (C m p + D m p))) := fun m =>
    (RB.const _).mul (((rA m).add (rB m)).add ((rC m).add (rD m)))
  have r2 : RB (fun p => ∑ m ∈ Finset.range N, c₁ * ((A m p + B m p) + (C m p + D m p))) := RB.sum _ fun m _ => r1 m
  have r3 : RB (fun p => ∑ m ∈ Finset.range N, B m p) := RB.sum _ fun m _ => rB m
  have r4 : RB (fun p => 1 / 2 * ((N:ℝ) ^ 3 * ∑ m ∈ Finset.range N, c₁ * ((A m p + B m p) + (C m p + D m p)))) := (RB.const _).mul ((RB.const _).mul r2)
  have r5 : RB (fun p => 1 / 2 * ∑ m ∈ Finset.range N, B m p) := (RB.const _).mul r3
  refine (integral_mono (((rb_rr H K i N).pow 2).int (Q := P)) ((RB.const _).mul (r4.add r5)).int hpt).trans ?_
  rw [integral_const_mul, integral_add r4.int r5.int, integral_const_mul, integral_const_mul, integral_const_mul,
    integral_finsetSum _ fun m _ => (r1 m).int, integral_finsetSum _ fun m _ => (rB m).int]
  have iA : ∀ m < N, ∫ p, A m p ∂P ≤ 110 := fun m hm => expm (P := P) (by have := hℓ m hm; positivity) (h1 m hm) 0
  have iB : ∀ m < N, ∫ p, B m p ∂P ≤ 110 := fun m hm => expm (P := P) (by have := hℓ m hm; positivity) (h1 m hm) (unit i)
  have iC : ∀ m < N, ∫ p, C m p ∂P ≤ 110 := fun m hm => expm (P := P) (by have := hℓ m hm; positivity) (h2 m hm) 0
  have iD : ∀ m < N, ∫ p, D m p ∂P ≤ 110 := fun m hm => expm (P := P) (by have := hℓ m hm; positivity) (h3 m hm) 0
  have s1 : ∑ m ∈ Finset.range N, ∫ p, c₁ * ((A m p + B m p) + (C m p + D m p)) ∂P ≤ N * (c₁ * 440) := by
    refine (Finset.sum_le_sum (g := fun _ => c₁ * 440) fun m hm => ?_).trans (le_of_eq (by simp))
    have hm' := Finset.mem_range.1 hm
    rw [integral_const_mul, integral_add ((rA m).add (rB m)).int ((rC m).add (rD m)).int, integral_add (rA m).int (rB m).int,
      integral_add (rC m).int (rD m).int]
    refine mul_le_mul_of_nonneg_left ?_ (by rw [hc₁]; positivity)
    linarith [iA m hm', iB m hm', iC m hm', iD m hm']
  have s2 : ∑ m ∈ Finset.range N, ∫ p, B m p ∂P ≤ N * 110 := by
    refine (Finset.sum_le_sum (g := fun _ => (110:ℝ)) fun m hm => iB m (Finset.mem_range.1 hm)).trans (le_of_eq (by simp))
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  have hN4 : (N:ℝ) ≤ (N:ℝ) ^ 4 := le_self_pow₀ hN1 (by norm_num)
  calc _ ≤ 1 / 2 * ((N:ℝ) ^ 3 * (N * (c₁ * 440))) + 1 / 2 * (N * 110) := by gcongr
    _ = (c₁ * 220) * (N:ℝ) ^ 4 + 55 * N := by ring
    _ ≤ (c₁ * 220) * (N:ℝ) ^ 4 + 55 * (N:ℝ) ^ 4 := by gcongr
    _ = (c₁ * 220 + 55) * (N:ℝ) ^ 4 := by ring
    _ ≤ _ := by
        apply mul_le_mul_of_nonneg_right _ (by positivity)
        rw [hc₁]; norm_num

end prob

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section kj
variable {L : ℕ} [NeZero L]

/-- cumulative kernels of the shots, from large to small scales -/
noncomputable def KJ (L : ℕ) [NeZero L] (J : ℕ) (n : ℕ) (y : Site L) : ℝ :=
  if n = 0 then 0 else if n ≤ J then Gj L J y - Gj L (J - n) y else Gj L J y

lemma KJ_zero (J : ℕ) : KJ L J 0 = 0 := by funext y; simp [KJ]
lemma KJ_last (J : ℕ) : KJ L J (J + 1) = Gj L J := by funext y; simp [KJ]

lemma dK_lt {J n : ℕ} (h : n < J) : dK (KJ L J) n = fun y => Gj L (J - n - 1 + 1) y - Gj L (J - n - 1) y := by
  funext y
  unfold dK KJ
  have e1 : J - n - 1 + 1 = J - n := by omega
  have e2 : J - (n + 1) = J - n - 1 := by omega
  rw [if_neg (by omega), if_pos (by omega), e1, e2]
  by_cases h0 : n = 0
  · rw [if_pos h0, h0]; simp
  · rw [if_neg h0, if_pos (by omega)]; ring

lemma dK_last {J : ℕ} (hJ : 1 ≤ J) : dK (KJ L J) J = Gj L 0 := by
  funext y
  unfold dK KJ
  rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_pos le_rfl]
  simp

lemma KJ_bounds {J : ℕ} (hJ : 1 ≤ J) (hL : 8 ^ J ≤ L) (i : Fin 3) {n : ℕ} (hn : n < J + 1) :
    l2 (dK (KJ L J) n) ≤ 24 * √8 ^ (J - n) ∧ l2 (dk i (KJ L J n)) ≤ 42 / √8 ^ (J - n) ∧ l2 (dk i (dK (KJ L J) n)) ≤ 63 / √8 ^ (J - n) := by
  have hp : 0 < √8 ^ (J - n) := by positivity
  refine ⟨?_, ?_, ?_⟩
  · by_cases h : n < J
    · rw [dK_lt h]
      refine (l2_sub_le _ _).trans ?_
      have h1 := l2_Gj (L := L) hL (show J - n - 1 + 1 ≤ J by omega)
      have h2 := l2_Gj (L := L) hL (show J - n - 1 ≤ J by omega)
      have e1 : J - n - 1 + 1 = J - n := by omega
      rw [e1] at h1 ⊢
      have h3 : √8 ^ (J - n - 1) ≤ √8 ^ (J - n) := pow_le_pow_right₀ (by linarith [sqrt8_ge]) (by omega)
      linarith
    · have e : n = J := by omega
      subst e
      rw [dK_last hJ]
      have := l2_Gj (L := L) hL (Nat.zero_le n)
      simp only [Nat.sub_self, pow_zero, mul_one] at this ⊢
      linarith
  · by_cases h0 : n = 0
    · subst h0
      rw [KJ_zero]
      have e : l2 (dk i (0 : Site L → ℝ)) = 0 := by unfold l2 dk; simp
      rw [e]; positivity
    · have e : KJ L J n = fun x => Gj L (J - n + n) x - Gj L (J - n) x := by
        funext y; unfold KJ
        rw [if_neg h0, if_pos (by omega), show J - n + n = J by omega]
      rw [e]
      refine (l2_dk_tel (L := L) hL i n (by omega)).trans ?_
      have h1 : (1 - 1 / 2 ^ n : ℝ) ≤ 1 := by
        have : (0:ℝ) < 1 / 2 ^ n := by positivity
        linarith
      calc 42 / √8 ^ (J - n) * (1 - 1 / 2 ^ n) ≤ 42 / √8 ^ (J - n) * 1 := mul_le_mul_of_nonneg_left h1 (by positivity)
        _ = _ := mul_one _
  · by_cases h : n < J
    · rw [dK_lt h]
      refine (l2_dk_diff (L := L) hL (show J - n - 1 + 1 ≤ J by omega) i).trans ?_
      have e1 : √8 ^ (J - n) = √8 ^ (J - n - 1) * √8 := by rw [← pow_succ]; congr 1; omega
      rw [e1]
      have h2 := sqrt8_le
      have h3 : 0 < √8 ^ (J - n - 1) := by positivity
      have h4 : 0 < √8 := by positivity
      rw [div_le_div_iff₀ h3 (by positivity)]
      nlinarith
    · have e : n = J := by omega
      subst e
      rw [dK_last hJ]
      have := l2_dk_Gj (L := L) hL (Nat.zero_le n) i
      simp only [Nat.sub_self, pow_zero, div_one]
      linarith

end kj

section trlaw
variable {L : ℕ} [NeZero L]

/-- law of a covariant deterministic configuration -/
noncomputable def Ptr (u : Angles L → ℝ) : Measure (Angles L × Angles L) := (uniformAngles L).map fun φ => (φ, tr' u φ)

lemma measurable_trp {u : Angles L → ℝ} (hu : Measurable u) : Measurable fun φ : Angles L => (φ, tr' u φ) :=
  measurable_id.prodMk (measurable_tr' hu)

lemma law_Ptr {u : Angles L → ℝ} (hu : Measurable u) : Law L (Ptr u) where
  prob := by
    unfold Ptr
    refine ⟨?_⟩
    rw [Measure.map_apply (measurable_trp hu) MeasurableSet.univ, Set.preimage_univ]
    exact measure_univ
  fst := by
    refine ⟨measurable_fst, ?_⟩
    unfold Ptr
    rw [Measure.map_map measurable_fst (measurable_trp hu)]
    have : (Prod.fst ∘ fun φ : Angles L => (φ, tr' u φ)) = id := rfl
    rw [this, Measure.map_id]
  act := by
    refine ⟨fun z => ⟨(shiftP z).measurable, ?_⟩, (RFXYProof.act_shiftP (L := L) 0 0).add, (RFXYProof.act_shiftP (L := L) 0 0).zero⟩
    unfold Ptr
    rw [Measure.map_map (shiftP z).measurable (measurable_trp hu)]
    have e : ((fun p => shiftP z p) ∘ fun φ : Angles L => (φ, tr' u φ)) = (fun φ : Angles L => (φ, tr' u φ)) ∘ fun φ => shiftE z φ := by
      funext φ
      apply Prod.ext
      · funext w
        simp only [Function.comp, shiftP_fst, shiftE_apply]
      · funext w
        simp only [Function.comp, shiftP_snd]
        unfold tr'
        congr 1
        funext v
        simp only [shiftE_apply]
        congr 1; abel
    have e' : (⇑(shiftP z) ∘ fun φ : Angles L => (φ, tr' u φ)) = (fun φ : Angles L => (φ, tr' u φ)) ∘ fun φ => shiftE z φ := e
    rw [e', ← Measure.map_map (measurable_trp hu) (shiftE z).measurable, (measurePreserving_shiftE z).map_eq]

lemma int_Ptr {u : Angles L → ℝ} (hu : Measurable u) {F : Angles L × Angles L → ℝ} (hF : Measurable F) :
    ∫ p, F p ∂Ptr u = ∫ φ, F (φ, tr' u φ) ∂uniformAngles L := by
  unfold Ptr
  exact integral_map (measurable_trp hu).aemeasurable hF.aestronglyMeasurable

lemma shiftE_zero (φ : Angles L) : shiftE 0 φ = φ := by funext x; rw [shiftE_apply, add_zero]

/-- cost of the law of a covariant configuration -/
lemma cost_Ptr {u : Angles L → ℝ} (hu : Measurable u) (H : ℝ) :
    ∑ i : Fin 3, (1 - cP (Ptr u) (unit i)) - H * ∫ p, Real.cos (p.1 0 - p.2 0) ∂Ptr u =
      ∑ i : Fin 3, ∫ φ, (1 - Real.cos (u φ - u (shiftE (unit i) φ))) ∂uniformAngles L - H * ∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L := by
  have h1 : ∀ i : Fin 3, 1 - cP (Ptr u) (unit i) = ∫ φ, (1 - Real.cos (u φ - u (shiftE (unit i) φ))) ∂uniformAngles L := by
    intro i
    unfold cP
    rw [int_Ptr hu (by fun_prop)]
    have hint : Integrable (fun φ : Angles L => Real.cos (u φ - u (shiftE (unit i) φ))) (uniformAngles L) :=
      integrable_of_bdd (Real.measurable_cos.comp (hu.sub (hu.comp (shiftE (unit i)).measurable))) (C := 1)
        fun φ => Real.abs_cos_le_one _
    rw [integral_sub (integrable_const _) hint]
    simp only [tr', shiftE_zero]
    simp
  have h2 : ∫ p, Real.cos (p.1 0 - p.2 0) ∂Ptr u = ∫ φ, Real.cos (φ 0 - u φ) ∂uniformAngles L := by
    rw [int_Ptr hu (by fun_prop)]
    simp only [tr', shiftE_zero]
  simp only [h1, h2]

/-- angle at the origin of the multi-shot configuration -/
noncomputable def uT (H : ℝ) (K : ℕ → Site L → ℝ) (N : ℕ) (φ : Angles L) : ℝ := tt H K N (φ, φ) 0

lemma measurable_uT (H : ℝ) (K : ℕ → Site L → ℝ) (N : ℕ) : Measurable (uT (L := L) H K N) :=
  (measurable_tt H K N 0).comp (measurable_id.prodMk measurable_id)

lemma ae_Ptr (H : ℝ) (K : ℕ → Site L → ℝ) (N : ℕ) (x : Site L) : ∀ᵐ p ∂Ptr (uT H K N), p.2 x = tt H K N p x := by
  unfold Ptr
  rw [ae_map_iff (measurable_trp (measurable_uT H K N)).aemeasurable
    (measurableSet_eq_fun (f := fun p : Angles L × Angles L => p.2 x) ((measurable_pi_apply x).comp measurable_snd) (measurable_tt H K N x))]
  refine Filter.Eventually.of_forall fun φ => ?_
  show tt H K N (shiftE x φ, shiftE x φ) 0 = tt H K N (φ, tr' (uT H K N) φ) x
  have e : ((shiftE x φ, shiftE x φ) : Angles L × Angles L) = shiftP x (φ, φ) := by
    apply Prod.ext
    · funext w; rw [shiftP_fst]; exact shiftE_apply x φ w
    · funext w; rw [shiftP_snd]; exact shiftE_apply x φ w
  rw [e, tt_shift, zero_add]
  exact tt_congr H K N (p := (φ, φ)) (q := (φ, tr' (uT H K N) φ)) rfl x

lemma exp_quad (y : ℝ) : ‖Complex.exp ((y:ℂ) * Complex.I) - 1 - (y:ℂ) * Complex.I‖ ≤ 3 * y ^ 2 := by
  have hn : ‖(y:ℂ) * Complex.I‖ = |y| := by rw [norm_mul, Complex.norm_I, mul_one, Complex.norm_real, Real.norm_eq_abs]
  rcases le_or_gt |y| 1 with h | h
  · have := Complex.norm_exp_sub_one_sub_id_le (x := (y:ℂ) * Complex.I) (by rw [hn]; exact h)
    rw [hn, sq_abs] at this
    linarith [sq_nonneg y]
  · have h1 : ‖Complex.exp ((y:ℂ) * Complex.I) - 1 - (y:ℂ) * Complex.I‖ ≤ 2 + |y| := by
      refine (norm_sub_le _ _).trans (add_le_add ((norm_sub_le _ _).trans ?_) (le_of_eq hn))
      rw [Complex.norm_exp_ofReal_mul_I]; norm_num
    rw [← sq_abs]; nlinarith

/-- one-step remainder in exponential form -/
noncomputable def rT (H : ℝ) (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : ℂ :=
  ss (unit i) p - ss 0 p * Complex.exp (((H * (conj (ss 0 p) * Ps (dk i G) 0 p).im : ℝ) : ℂ) * Complex.I)

lemma bm_rT (H : ℝ) (G : Site L → ℝ) (i : Fin 3) : BM (rT H G i) := by
  refine (bm_ss _).sub ((bm_ss _).mul ⟨?_, 1, fun p => (Complex.norm_exp_ofReal_mul_I _).le⟩)
  refine Complex.measurable_exp.comp (Measurable.mul_const (Complex.measurable_ofReal.comp (Measurable.const_mul ?_ _)) _)
  exact Complex.measurable_im.comp ((bm_ss 0).conj.mul (bm_Ps _ _)).meas

lemma norm_rT (H : ℝ) (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) : ‖rT H G i p‖ ≤ 2 := by
  unfold rT
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_ss, norm_ss, Complex.norm_exp_ofReal_mul_I]; norm_num

lemma im_identity (S Z : ℂ) (hS : ‖S‖ = 1) : S * ((((conj S * Z).im : ℝ) : ℂ) * Complex.I) = (1 / 2 : ℂ) * (Z - S * S * conj Z) := by
  have h1 : S * conj S = 1 := by rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, hS]; norm_num
  have h2 : (((conj S * Z).im : ℝ) : ℂ) * Complex.I = (1 / 2 : ℂ) * (conj S * Z - S * conj Z) := by
    have h := Complex.sub_conj (conj S * Z)
    have e : conj (conj S * Z) = S * conj Z := by rw [map_mul, Complex.conj_conj]
    rw [e] at h
    rw [h]; push_cast; ring
  rw [h2]
  calc S * ((1 / 2 : ℂ) * (conj S * Z - S * conj Z)) = (1 / 2 : ℂ) * ((S * conj S) * Z - S * S * conj Z) := by ring
    _ = _ := by rw [h1, one_mul]

lemma er_le_rT {H : ℝ} (hH : 0 ≤ H) (G : Site L → ℝ) (i : Fin 3) (p : Angles L × Angles L) :
    ‖er H G i p‖ ≤ ‖rT H G i p‖ + (4 * H ^ 2 * (‖Ps (dk i G) 0 p‖ * ‖Ps (dk i G) 0 p‖) + H * (‖rT H G i p‖ * ‖Ps (dk i G) 0 p‖)) := by
  set S := ss 0 p with hS
  set S' := ss (unit i) p with hS'
  set Z := Ps (dk i G) 0 p with hZ
  set y : ℝ := H * (conj S * Z).im with hy
  set r := rT H G i p with hr
  set e := Complex.exp ((y:ℂ) * Complex.I) - 1 - (y:ℂ) * Complex.I with he
  have nS : ‖S‖ = 1 := norm_ss _ _
  have hrd : r = S' - S * Complex.exp ((y:ℂ) * Complex.I) := rfl
  have hid := im_identity S Z nS
  have hyI : S * ((y:ℂ) * Complex.I) = (H:ℂ) * ((1 / 2 : ℂ) * (Z - S * S * conj Z)) := by
    rw [← hid, hy]; push_cast; ring
  have hexp : S * Complex.exp ((y:ℂ) * Complex.I) = S + S * ((y:ℂ) * Complex.I) + S * e := by rw [he]; ring
  have hSS : S' - S = r + (S * ((y:ℂ) * Complex.I) + S * e) := by rw [hrd, hexp]; ring
  have main : er H G i p = r + S * e + (H / 2 : ℂ) * (S * (S' - S) * conj Z) := by
    have e0 : er H G i p = (S' - S) - (H:ℂ) * ((1 / 2 : ℂ) * (Z - S * S' * conj Z)) := by
      unfold er dS ww; rw [zz_eq]
    rw [e0]
    have e1 : S' - S = r + S * e + (H:ℂ) * ((1 / 2 : ℂ) * (Z - S * S * conj Z)) := by rw [hSS, hyI]; ring
    calc (S' - S) - (H:ℂ) * ((1 / 2 : ℂ) * (Z - S * S' * conj Z)) =
        (S' - S) - (H:ℂ) * ((1 / 2 : ℂ) * (Z - S * S * conj Z)) + (H / 2 : ℂ) * (S * (S' - S) * conj Z) := by ring
      _ = _ := by rw [e1]; ring
  have ny : |y| ≤ H * ‖Z‖ := by
    rw [hy, abs_mul, abs_of_nonneg hH]
    refine mul_le_mul_of_nonneg_left ((Complex.abs_im_le_norm _).trans ?_) hH
    rw [norm_mul, RCLike.norm_conj, nS, one_mul]
  have ne : ‖e‖ ≤ 3 * (H * ‖Z‖) ^ 2 := by
    refine (exp_quad y).trans ?_
    rw [← sq_abs y]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) ny 2) (by norm_num)
  have nd : ‖S' - S‖ ≤ ‖r‖ + H * ‖Z‖ := by
    have e2 : S' - S = r + S * (Complex.exp ((y:ℂ) * Complex.I) - 1) := by rw [hrd]; ring
    rw [e2]
    refine (norm_add_le _ _).trans (add_le_add le_rfl ?_)
    rw [norm_mul, nS, one_mul]
    have := norm_exp_sub_le y 0
    simp only [Complex.ofReal_zero, zero_mul, Complex.exp_zero, sub_zero] at this
    exact this.trans ny
  have hh : ‖(H / 2 : ℂ)‖ = H / 2 := by
    rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH]; norm_num
  rw [main]
  refine (norm_add_le _ _).trans ((add_le_add (norm_add_le _ _) le_rfl).trans ?_)
  rw [norm_mul S e, norm_mul, norm_mul, norm_mul, nS, one_mul, one_mul, RCLike.norm_conj, hh]
  have hZ0 := norm_nonneg Z
  have hr0 := norm_nonneg r
  have k := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right nd hZ0) (show 0 ≤ H / 2 by linarith)
  have k2 : 0 ≤ H * (‖r‖ * ‖Z‖) := by positivity
  have k3 : 0 ≤ H ^ 2 * (‖Z‖ * ‖Z‖) := by positivity
  nlinarith

end trlaw

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section dev
variable {L : ℕ} [NeZero L] {H : ℝ} {J : ℕ} {Lam : ℝ}

/-- the trial angle at the parameters of `Par` -/
noncomputable def uJ (L : ℕ) [NeZero L] (H : ℝ) (J : ℕ) : Angles L → ℝ := uT H (KJ L J) (J + 1)

lemma measurable_uJ (H : ℝ) (J : ℕ) : Measurable (uJ L H J) := measurable_uT _ _ _

instance lawPtr (H : ℝ) (J : ℕ) : Law L (Ptr (uJ L H J)) := law_Ptr (measurable_uJ H J)

lemma rT_le_rr (H : ℝ) (J : ℕ) (i : Fin 3) :
    ∀ᵐ p ∂Ptr (uJ L H J), ‖rT H (Gj L J) i p‖ ≤ |rr H (KJ L J) i (J + 1) p| := by
  have h0 := ae_Ptr H (KJ L J) (J + 1) (0 : Site L)
  have h1 := ae_Ptr H (KJ L J) (J + 1) (unit i : Site L)
  unfold uJ
  filter_upwards [h0, h1] with p e0 e1
  unfold rT rr ss
  rw [e0, e1, KJ_last, ← Complex.exp_add]
  have e : ∀ a b : ℝ, (a:ℂ) * Complex.I + (b:ℂ) * Complex.I = ((a + b : ℝ) : ℂ) * Complex.I := by intro a b; push_cast; ring
  rw [e]
  refine (norm_exp_sub_le _ _).trans (le_of_eq ?_)
  congr 1; ring

lemma nm_rT (h : Par H J Lam) (hL : 8 ^ J ≤ L) (i : Fin 3) : nm (Ptr (uJ L H J)) (rT H (Gj L J) i) ≤ H ^ 2 * Lam ^ 4 := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hJ := h.hJ
  have hrr := rr_l2 (P := Ptr (uJ L H J)) hH.le (KJ L J) (KJ_zero J) i (N := J + 1) (by omega) (fun n => √8 ^ (J - n))
    (fun n hn => by positivity) (fun n hn => (KJ_bounds h.one hL i hn).1) (fun n hn => (KJ_bounds h.one hL i hn).2.1)
    (fun n hn => (KJ_bounds h.one hL i hn).2.2) (fun n hn => by
      have h1 : √8 ^ (J - n) ≤ √8 ^ J := pow_le_pow_right₀ (by linarith [sqrt8_ge]) (by omega)
      have h2 : ((J + 1 : ℕ) : ℝ) ≤ Lam := by push_cast; exact hJ
      have h3 := h.up
      have h4 : 96 * Lam ≤ Lam ^ 3 := by
        have : (96:ℝ) ≤ Lam ^ 2 := by nlinarith
        calc 96 * Lam ≤ Lam ^ 2 * Lam := by gcongr
          _ = _ := by ring
      calc 96 * H * √8 ^ (J - n) * ((J + 1 : ℕ) : ℝ) ≤ 96 * H * √8 ^ J * Lam := by gcongr
        _ = H * √8 ^ J * (96 * Lam) := by ring
        _ ≤ H * √8 ^ J * Lam ^ 3 := by gcongr
        _ ≤ 1 := h3)
  apply nm_le_of_sq (by positivity)
  have hRB := rb_rr (L := L) H (KJ L J) i (J + 1)
  have hint1 : Integrable (fun p => ‖rT H (Gj L J) i p‖ ^ 2) (Ptr (uJ L H J)) := (bm_rT H (Gj L J) i).integrable_sq
  calc ∫ p, ‖rT H (Gj L J) i p‖ ^ 2 ∂Ptr (uJ L H J) ≤ ∫ p, rr H (KJ L J) i (J + 1) p ^ 2 ∂Ptr (uJ L H J) := by
        refine integral_mono_ae hint1 (hRB.pow 2).int ?_
        filter_upwards [rT_le_rr (L := L) H J i] with p hp
        show ‖rT H (Gj L J) i p‖ ^ 2 ≤ rr H (KJ L J) i (J + 1) p ^ 2
        rw [← sq_abs (rr H (KJ L J) i (J + 1) p)]
        exact pow_le_pow_left₀ (norm_nonneg _) hp 2
    _ ≤ H ^ 4 * (10 ^ 22 * ((J + 1 : ℕ) : ℝ) ^ 4) := hrr
    _ ≤ H ^ 4 * (Lam ^ 4 * Lam ^ 4) := by
        have h2 : ((J + 1 : ℕ) : ℝ) ≤ Lam := by push_cast; exact hJ
        have h3 : (10:ℝ) ^ 22 ≤ Lam ^ 4 := by
          calc (10:ℝ) ^ 22 ≤ (10 ^ 8) ^ 4 := by norm_num
            _ ≤ _ := by gcongr
        gcongr
    _ = _ := by ring

/-- deviation of the trial state from the linear response -/
lemma nm_er_tr (h : Par H J Lam) (hL : 8 ^ J ≤ L) (i : Fin 3) : nm (Ptr (uJ L H J)) (er H (Gj L J) i) ≤ H ^ 2 * Lam ^ 5 := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hr := nm_rT (L := L) h hL i
  have hz := l2_dk_Gj (L := L) hL le_rfl i
  have k1 : nm (Ptr (uJ L H J)) (fun p => Ps (dk i (Gj L J)) 0 p * Ps (dk i (Gj L J)) 0 p) ≤ 204 := by
    refine (nm_Ps_mul (P := Ptr (uJ L H J)) _ _ 0 0).trans ?_
    have := sqrt2_le
    have h2 := l2_nonneg (dk i (Gj L J))
    calc √2 * (l2 (dk i (Gj L J)) * l2 (dk i (Gj L J))) ≤ 1.415 * (12 * 12) := by gcongr
      _ ≤ _ := by norm_num
  have k2 := nm_mul_trunc (P := Ptr (uJ L H J)) (bm_rT H (Gj L J) i) (f := dk i (Gj L J)) (g := dk i (Gj L J)) (σf := 12) (σg := 12)
    (lam := 100 * Lam) (by norm_num) (by norm_num) hz hz (by positivity) 0 0 (fun p => by
      have := norm_rT H (Gj L J) i p
      have h3 := norm_nonneg (Ps (dk i (Gj L J)) 0 p)
      have : 0 ≤ ‖Ps (dk i (Gj L J)) 0 p‖ / 12 := by positivity
      linarith)
  have k3 := h.tiny
  have b1 := bm_rT H (Gj L J) i
  have bZ := bm_Ps (dk i (Gj L J)) (0 : Site L)
  have bA : BM (fun p => ((4 * H ^ 2 : ℝ) : ℂ) * (Ps (dk i (Gj L J)) 0 p * Ps (dk i (Gj L J)) 0 p)) := (BM.const _).mul (bZ.mul bZ)
  have bB : BM (fun p => (H : ℂ) * (rT H (Gj L J) i p * Ps (dk i (Gj L J)) 0 p)) := (BM.const _).mul (b1.mul bZ)
  have s2 := nm_add_le (P := Ptr (uJ L H J)) (BM.nrm bA) (BM.nrm bB)
  rw [nm_nrm, nm_nrm, nm_const_mul, nm_const_mul, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_of_nonneg (by positivity : (0:ℝ) ≤ 4 * H ^ 2), abs_of_nonneg hH.le] at s2
  have s1 := nm_le_add_of (P := Ptr (uJ L H J)) (bm_er H (Gj L J) i) b1 ((BM.nrm bA).add (BM.nrm bB)) (fun p => by
    refine (er_le_rT hH.le (Gj L J) i p).trans (add_le_add le_rfl (le_of_eq ?_))
    rw [← Complex.ofReal_add, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    rw [norm_mul, norm_mul, norm_mul, norm_mul, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs,
      abs_of_nonneg (by positivity : (0:ℝ) ≤ 4 * H ^ 2), abs_of_nonneg hH.le])
  refine (s1.trans (add_le_add hr s2)).trans ?_
  have hHL : H * Lam ^ 3 ≤ 1 := by
    have h8 : (1:ℝ) ≤ √8 ^ J := one_le_pow₀ (by linarith [sqrt8_ge])
    calc H * Lam ^ 3 = H * 1 * Lam ^ 3 := by ring
      _ ≤ H * √8 ^ J * Lam ^ 3 := by gcongr
      _ ≤ 1 := h.up
  have p2 := sq_nonneg H
  have k4 : H * nm (Ptr (uJ L H J)) (fun p => rT H (Gj L J) i p * Ps (dk i (Gj L J)) 0 p) ≤ H ^ 2 * (1200 * Lam ^ 2 + 12) := by
    calc H * nm (Ptr (uJ L H J)) (fun p => rT H (Gj L J) i p * Ps (dk i (Gj L J)) 0 p) ≤
        H * (12 * (100 * Lam * (H ^ 2 * Lam ^ 4) + H ^ 2)) := by
          refine mul_le_mul_of_nonneg_left (k2.trans ?_) hH.le
          gcongr
      _ = H ^ 2 * (1200 * Lam ^ 2 * (H * Lam ^ 3) + 12 * H) := by ring
      _ ≤ H ^ 2 * (1200 * Lam ^ 2 * 1 + 12 * 1) := by
          have := h.hH1
          gcongr
      _ = _ := by ring
  have k5 : 4 * H ^ 2 * nm (Ptr (uJ L H J)) (fun p => Ps (dk i (Gj L J)) 0 p * Ps (dk i (Gj L J)) 0 p) ≤ H ^ 2 * 816 := by
    calc _ ≤ 4 * H ^ 2 * 204 := by gcongr
      _ = _ := by ring
  have k6 : Lam ^ 4 + 816 + (1200 * Lam ^ 2 + 12) ≤ Lam ^ 5 := by
    have q1 : (1:ℝ) ≤ Lam := by linarith
    have q2 : (1:ℝ) ≤ Lam ^ 2 := one_le_pow₀ q1
    have q3 : Lam ^ 2 ≤ Lam ^ 4 := pow_le_pow_right₀ q1 (by norm_num)
    have q4 : 3000 * Lam ^ 4 ≤ Lam ^ 5 := by
      calc 3000 * Lam ^ 4 ≤ Lam * Lam ^ 4 := by gcongr; linarith
        _ = _ := by ring
    linarith
  calc _ ≤ H ^ 2 * Lam ^ 4 + (H ^ 2 * 816 + H ^ 2 * (1200 * Lam ^ 2 + 12)) := add_le_add le_rfl (add_le_add k5 k4)
    _ = H ^ 2 * (Lam ^ 4 + 816 + (1200 * Lam ^ 2 + 12)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left k6 p2

end dev

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section en
variable {L : ℕ} [NeZero L] {β H : ℝ} {J : ℕ} {Lam : ℝ}

/-- thermal cost is below `H^4` at low temperature -/
lemma thermal_ok (hH : 0 < H) (hH1 : H ≤ 1) :
    ∃ β₀ : ℝ, 0 < β₀ ∧ ∀ β : ℝ, β₀ ≤ β → (6 + H) * (H ^ 4 / 16) + Real.log (2 * Real.pi / (H ^ 4 / 16)) / β ≤ H ^ 4 := by
  have h4 : 0 < H ^ 4 := by positivity
  have h41 : H ^ 4 ≤ 1 := pow_le_one₀ hH.le hH1
  set l := Real.log (2 * Real.pi / (H ^ 4 / 16)) with hl
  have hl0 : 0 < l := by
    apply Real.log_pos
    rw [lt_div_iff₀ (by positivity)]
    have := Real.pi_gt_three
    linarith
  refine ⟨2 * l / H ^ 4, by positivity, fun β hβ => ?_⟩
  have hb : 0 < β := lt_of_lt_of_le (by positivity) hβ
  have h5 : l / β ≤ H ^ 4 / 2 := by
    rw [div_le_iff₀ hb]
    rw [div_le_iff₀ h4] at hβ
    linarith
  have h6 : (6 + H) * (H ^ 4 / 16) ≤ 7 * (H ^ 4 / 16) := by gcongr; linarith
  linarith

lemma zz_same (P Q : Measure (Angles L × Angles L)) [Law L P] [Law L Q] (g : Site L → ℝ) (i : Fin 3) :
    ∫ p, ‖zz g i p‖ ^ 2 ∂P = ∫ p, ‖zz g i p‖ ^ 2 ∂Q := by
  have hm : Measurable fun φ : Angles L => ‖zz g i (φ, φ)‖ ^ 2 :=
    ((bm_zz g i).meas.comp (measurable_id.prodMk measurable_id)).norm.pow_const 2
  have e : ∀ p : Angles L × Angles L, ‖zz g i p‖ ^ 2 = ‖zz g i (p.1, p.1)‖ ^ 2 := by
    intro p; rw [zz_eq, zz_eq]; rw [Ps_congr (dk i g) 0 (p := p) (q := (p.1, p.1)) rfl]
  have h1 := integral_fst_real (P := P) hm
  have h2 := integral_fst_real (P := Q) hm
  calc ∫ p, ‖zz g i p‖ ^ 2 ∂P = ∫ p, ‖zz g i (p.1, p.1)‖ ^ 2 ∂P := by simp only [← e]
    _ = ∫ p, ‖zz g i (p.1, p.1)‖ ^ 2 ∂Q := by rw [h1, h2]
    _ = _ := by simp only [← e]

lemma mass_term (P : Measure (Angles L × Angles L)) [Law L P] (h : Par H J Lam) (hL : 8 ^ J ≤ L) :
    |H * mu J ^ 2 * (∫ p, conj (Ps (Gj L J) 0 p) * ss 0 p ∂P).re| ≤ 12 * (H ^ 4 * Lam ^ 12) := by
  have hH := h.hH
  have h0 := h.Lam0
  have hs : 0 < √8 ^ J := by positivity
  have k1 : ‖∫ p, conj (Ps (Gj L J) 0 p) * ss 0 p ∂P‖ ≤ 12 * √8 ^ J := by
    refine (norm_int_mul_le (P := P) (bm_Ps _ _).conj (bm_ss 0)).trans ?_
    have e1 : nm P (fun p => conj (Ps (Gj L J) 0 p)) = nm P (Ps (Gj L J) 0) := nm_congr_norm fun p => RCLike.norm_conj _
    have e2 : nm P (ss (0 : Site L)) ≤ 1 := by
      apply nm_le_of_sq (by norm_num)
      simp [norm_ss]
    rw [e1]
    have h1 := (nm_Ps_l2 (P := P) (Gj L J) 0).trans (l2_Gj hL le_rfl)
    calc nm P (Ps (Gj L J) 0) * nm P (ss (0 : Site L)) ≤ (12 * √8 ^ J) * 1 := by
          apply mul_le_mul h1 e2 (nm_nonneg _) (by positivity)
      _ = _ := mul_one _
  have k2 : mu J ^ 2 * √8 ^ J = (1 / √8 ^ J) ^ 3 := by
    have e8 : √8 * √8 = 8 := Real.mul_self_sqrt (by norm_num)
    have e : mu J = (1 / √8 ^ J) ^ 2 := by
      unfold mu
      rw [div_pow, div_pow, one_pow, one_pow, ← pow_mul, mul_comm J 2, pow_mul, Real.sq_sqrt (by norm_num)]
    rw [e]
    have : 1 / √8 ^ J * √8 ^ J = 1 := by field_simp
    calc ((1 / √8 ^ J) ^ 2) ^ 2 * √8 ^ J = (1 / √8 ^ J) ^ 3 * (1 / √8 ^ J * √8 ^ J) := by ring
      _ = _ := by rw [this, mul_one]
  have k3 : 1 / √8 ^ J ≤ H * Lam ^ 4 := by have := inv_s_le h; rwa [sq8_eq] at this
  have k4 : (1 / √8 ^ J) ^ 3 ≤ (H * Lam ^ 4) ^ 3 := pow_le_pow_left₀ (by positivity) k3 3
  have hmu := mu_pos J
  rw [abs_mul, abs_of_nonneg (by positivity)]
  calc H * mu J ^ 2 * |(∫ p, conj (Ps (Gj L J) 0 p) * ss 0 p ∂P).re| ≤ H * mu J ^ 2 * (12 * √8 ^ J) :=
        mul_le_mul_of_nonneg_left ((Complex.abs_re_le_norm _).trans k1) (by positivity)
    _ = 12 * H * (mu J ^ 2 * √8 ^ J) := by ring
    _ = 12 * H * (1 / √8 ^ J) ^ 3 := by rw [k2]
    _ ≤ 12 * H * (H * Lam ^ 4) ^ 3 := by gcongr
    _ = _ := by ring

lemma T_sum (P : Measure (Angles L × Angles L)) [Law L P] {E : ℝ} (h : Par H J Lam) (hL : 8 ^ J ≤ L)
    (hE : ∀ i, nm P (er H (Gj L J) i) ≤ E) :
    |H ^ 2 / 4 * (∑ i : Fin 3, ∫ p, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) ∂P).re| ≤
      H ^ 2 * (Lam ^ 12 * (E + H ^ 2)) := by
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE 0)
  have h0 := h.Lam0
  rw [abs_mul, abs_of_nonneg (by positivity)]
  have k : ‖∑ i : Fin 3, ∫ p, conj (zz (Gj L J) i p) * conj (zz (Gj L J) i p) * (ss 0 p * ss (unit i) p) ∂P‖ ≤ 3 * (Lam ^ 12 * (E + H ^ 2)) := by
    refine (norm_sum_le _ _).trans ((Finset.sum_le_sum fun i _ => T_bound2 (P := P) h hL hE i).trans (le_of_eq ?_))
    simp
  have k0 : 0 ≤ Lam ^ 12 * (E + H ^ 2) := by positivity
  calc _ ≤ H ^ 2 / 4 * (3 * (Lam ^ 12 * (E + H ^ 2))) := mul_le_mul_of_nonneg_left ((Complex.abs_re_le_norm _).trans k) (by positivity)
    _ = H ^ 2 * (Lam ^ 12 * (E + H ^ 2)) * (3 / 4) := by ring
    _ ≤ H ^ 2 * (Lam ^ 12 * (E + H ^ 2)) * 1 := by gcongr; norm_num
    _ = _ := mul_one _

/-- self-consistent bound of the deviation of the Gibbs state from the linear response -/
theorem E_bound (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hβ : 0 < β)
    (hth : (6 + H) * (H ^ 4 / 16) + Real.log (2 * Real.pi / (H ^ 4 / 16)) / β ≤ H ^ 4) (i : Fin 3) :
    nm (joint L β H) (er H (Gj L J) i) ≤ H ^ 2 * Lam ^ 13 := by
  have hH := h.hH
  have hH1 := h.hH1
  have h0 := h.Lam0
  have hb := h.big
  set G := Gj L J with hG
  set P := joint L β H with hP
  set Q := Ptr (uJ L H J) with hQ
  have hspec : ∀ x, mu J ^ 2 * G x - lap G x = dl L x := fun x => GG_eq (mu_pos J) x
  have c1 := comparison (P := P) (H := H) hspec
  have c2 := comparison (P := Q) (H := H) hspec
  have hz : ∑ i : Fin 3, ∫ p, ‖zz G i p‖ ^ 2 ∂P = ∑ i : Fin 3, ∫ p, ‖zz G i p‖ ^ 2 ∂Q :=
    Finset.sum_congr rfl fun i _ => zz_same P Q G i
  have hcost : ∑ i : Fin 3, (1 - cP P (unit i)) - H * ∫ p, Real.cos (p.1 0 - p.2 0) ∂P ≤
      ∑ i : Fin 3, (1 - cP Q (unit i)) - H * ∫ p, Real.cos (p.1 0 - p.2 0) ∂Q + H ^ 4 := by
    have hv := variational (L := L) hβ hH.le (show 0 < H ^ 4 / 16 by positivity)
      (by have := pow_le_one₀ (n := 4) hH.le hH1; linarith) (measurable_uJ H J)
    rw [hQ, cost_Ptr (measurable_uJ H J) H]
    have e : ∀ i : Fin 3, cP P (unit i) = cc L β H (unit i) := fun i => rfl
    simp only [e]
    linarith
  set E := √(∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂P) with hEd
  have hEs0 : 0 ≤ ∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂P := Finset.sum_nonneg fun i _ => integral_nonneg fun p => sq_nonneg _
  have hEsq : E ^ 2 = ∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂P := Real.sq_sqrt hEs0
  have hE0 : 0 ≤ E := Real.sqrt_nonneg _
  have hEi : ∀ i, nm P (er H G i) ≤ E := by
    intro i
    apply nm_le_of_sq hE0
    rw [hEsq]
    exact Finset.single_le_sum (f := fun i : Fin 3 => ∫ p, ‖er H G i p‖ ^ 2 ∂P) (fun i _ => integral_nonneg fun p => sq_nonneg _) (Finset.mem_univ i)
  have hQi : ∀ i, nm Q (er H G i) ≤ H ^ 2 * Lam ^ 5 := fun i => nm_er_tr h hL i
  have hQs : ∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂Q ≤ 3 * (H ^ 2 * Lam ^ 5) ^ 2 := by
    refine (Finset.sum_le_sum fun i _ => ?_).trans (le_of_eq (by simp : ∑ i : Fin 3, (H ^ 2 * Lam ^ 5) ^ 2 = _))
    rw [← nm_sq]
    exact pow_le_pow_left₀ (nm_nonneg _) (hQi i) 2
  have m1 := abs_le.1 (mass_term (L := L) P h hL)
  have m2 := abs_le.1 (mass_term (L := L) Q h hL)
  have t1 := abs_le.1 (T_sum (L := L) P h hL hEi)
  have t2 := abs_le.1 (T_sum (L := L) Q h hL hQi)
  change 1 / 2 * (∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂P) = _ at c1
  change 1 / 2 * (∑ i : Fin 3, ∫ p, ‖er H G i p‖ ^ 2 ∂Q) = _ at c2
  rw [← hEsq, hz] at c1
  have main : 1 / 2 * E ^ 2 ≤ 1 / 2 * (3 * (H ^ 2 * Lam ^ 5) ^ 2) + H ^ 4 + 24 * (H ^ 4 * Lam ^ 12) +
      H ^ 2 * (Lam ^ 12 * (E + H ^ 2)) + H ^ 2 * (Lam ^ 12 * (H ^ 2 * Lam ^ 5 + H ^ 2)) := by
    linarith [m1.1, m1.2, m2.1, m2.2, t1.1, t1.2, t2.1, t2.2]
  refine (hEi i).trans ?_
  by_contra hcon
  push Not at hcon
  have q1 : (1:ℝ) ≤ Lam := by linarith
  have hB0 : 0 < H ^ 2 * Lam ^ 13 := by positivity
  have hH4 : 0 < H ^ 4 := by positivity
  have r1 : 8 * (H ^ 2 * Lam ^ 12) * E ≤ E * E := by
    refine mul_le_mul_of_nonneg_right ?_ hE0
    refine le_trans ?_ hcon.le
    calc 8 * (H ^ 2 * Lam ^ 12) ≤ Lam * (H ^ 2 * Lam ^ 12) := by gcongr; linarith
      _ = _ := by ring
  have r2 : (H ^ 2 * Lam ^ 13) ^ 2 < E ^ 2 := pow_lt_pow_left₀ hcon hB0.le two_ne_zero
  have r3 : (H ^ 2 * Lam ^ 13) ^ 2 = H ^ 4 * Lam ^ 26 := by ring
  have p10 : Lam ^ 10 ≤ Lam ^ 17 := pow_le_pow_right₀ q1 (by norm_num)
  have p12 : Lam ^ 12 ≤ Lam ^ 17 := pow_le_pow_right₀ q1 (by norm_num)
  have p0 : 1 ≤ Lam ^ 17 := one_le_pow₀ q1
  have p26 : 1000 * Lam ^ 17 ≤ Lam ^ 26 := by
    calc 1000 * Lam ^ 17 ≤ Lam * Lam ^ 17 := by gcongr; linarith
      _ = Lam ^ 18 := by ring
      _ ≤ _ := pow_le_pow_right₀ q1 (by norm_num)
  have main2 : 1 / 2 * E ^ 2 ≤ H ^ 2 * Lam ^ 12 * E + H ^ 4 * (1.5 * Lam ^ 10 + 1 + 24 * Lam ^ 12 + Lam ^ 12 + Lam ^ 17 + Lam ^ 12) := by
    refine main.trans (le_of_eq ?_); ring
  have r4 : H ^ 4 * (1.5 * Lam ^ 10 + 1 + 24 * Lam ^ 12 + Lam ^ 12 + Lam ^ 17 + Lam ^ 12) ≤ H ^ 4 * (100 * Lam ^ 17) :=
    mul_le_mul_of_nonneg_left (by linarith) hH4.le
  have r5 := mul_le_mul_of_nonneg_left p26 hH4.le
  have r6 : 0 < H ^ 4 * Lam ^ 17 := by positivity
  nlinarith

end en

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

section lines
variable {L : ℕ} [NeZero L] {β H : ℝ} {J : ℕ} {Lam E : ℝ}

/-- mean increments over dyadic distances -/
lemma md_dy (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm (joint L β H) (er H (Gj L J) i) ≤ E) (i : Fin 3) {q : ℕ} (hq : q ≤ 3 * J) :
    md L β H 0 (2 ^ q • unit i) ≤ 90 * (H * √2 ^ q) + 2 ^ q * (Lam ^ 2 * (E + H ^ 2)) := by
  have hH := h.hH
  unfold md n1
  refine (int_norm_le_nm ((bm_ss _).sub (bm_ss _))).trans ?_
  have b1 : BM (fun p => (H : ℂ) * Dl (Gj L J) i q p) := (BM.const _).mul (bm_Dl _ i q)
  refine (nm_le_add_of (P := joint L β H) ((bm_ss _).sub (bm_ss _)) b1 (bm_rm H (Gj L J) i q) (fun p => ?_)).trans ?_
  · refine (norm_inc_le hH.le (Gj L J) i q p).trans (le_of_eq ?_)
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
  · refine add_le_add ?_ (rm_bound h hL hE i q hq)
    rw [nm_const_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hH.le]
    have h1 : nm (joint L β H) (Dl (Gj L J) i q) ≤ 90 * √2 ^ q := (nm_Ps_l2 (P := joint L β H) _ 0).trans (l2_Dl hL hq i)
    calc H * nm (joint L β H) (Dl (Gj L J) i q) ≤ H * (90 * √2 ^ q) := mul_le_mul_of_nonneg_left h1 hH.le
      _ = _ := by ring

lemma md_zero : md L β H 0 0 = 0 := by unfold md n1; simp

/-- mean increments along lines, by binary decomposition of the distance -/
lemma md_bin (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hE : ∀ i, nm (joint L β H) (er H (Gj L J) i) ≤ E) (i : Fin 3) (Q : ℕ) (hQ : Q ≤ 3 * J) :
    ∀ R : ℕ, R < 2 ^ Q → md L β H 0 (R • unit i) ≤ Q * (90 * (H * √2 ^ Q) + 2 ^ Q * (Lam ^ 2 * (E + H ^ 2))) := by
  have hH := h.hH
  have hE0 : 0 ≤ E := (nm_nonneg _).trans (hE i)
  have h0 := h.Lam0
  have k0 : 0 ≤ Lam ^ 2 * (E + H ^ 2) := by positivity
  have hs2 : (1:ℝ) ≤ √2 := Real.one_le_sqrt.2 (by norm_num)
  induction Q with
  | zero =>
    intro R hR
    have : R = 0 := by simpa using hR
    subst this
    rw [zero_smul, md_zero]; simp
  | succ Q ih =>
    intro R hR
    have hb : 90 * (H * √2 ^ Q) + 2 ^ Q * (Lam ^ 2 * (E + H ^ 2)) ≤ 90 * (H * √2 ^ (Q + 1)) + 2 ^ (Q + 1) * (Lam ^ 2 * (E + H ^ 2)) := by
      have e1 : √2 ^ Q ≤ √2 ^ (Q + 1) := pow_le_pow_right₀ hs2 (by omega)
      have e2 : (2:ℝ) ^ Q ≤ 2 ^ (Q + 1) := pow_le_pow_right₀ (by norm_num) (by omega)
      gcongr
    have hb0 : 0 ≤ 90 * (H * √2 ^ (Q + 1)) + 2 ^ (Q + 1) * (Lam ^ 2 * (E + H ^ 2)) := by positivity
    have hc : (Q:ℝ) * (90 * (H * √2 ^ Q) + 2 ^ Q * (Lam ^ 2 * (E + H ^ 2))) ≤ Q * (90 * (H * √2 ^ (Q + 1)) + 2 ^ (Q + 1) * (Lam ^ 2 * (E + H ^ 2))) :=
      mul_le_mul_of_nonneg_left hb (Nat.cast_nonneg _)
    have ih' := ih (by omega)
    by_cases hlt : R < 2 ^ Q
    · refine (ih' R hlt).trans (hc.trans ?_)
      push_cast
      nlinarith
    · obtain ⟨R', rfl⟩ := Nat.exists_eq_add_of_le (not_lt.1 hlt)
      have hR' : R' < 2 ^ Q := by rw [pow_succ] at hR; omega
      have t1 := md_tri (β := β) (H := H) (0 : Site L) (2 ^ Q • unit i) ((2 ^ Q + R') • unit i)
      have t2 := md_shift (β := β) (H := H) (0 : Site L) (R' • unit i) (2 ^ Q • unit i)
      rw [zero_add, ← add_smul, add_comm R' (2 ^ Q)] at t2
      rw [t2] at t1
      have t3 := md_dy (β := β) h hL hE i (q := Q) (by omega)
      have t4 := ih' R' hR'
      push_cast
      linarith

/-- order at distance `R` from the parameters -/
theorem corr_ge (h : Par H J Lam) (hL : 8 ^ J ≤ L) (hβ : 0 < β)
    (hth : (6 + H) * (H ^ 4 / 16) + Real.log (2 * Real.pi / (H ^ 4 / 16)) / β ≤ H ^ 4)
    {t : ℝ} (ht0 : 0 < t) (ht : t * Lam ^ 9 ≤ 1) (x : Fin 3 → ℤ) (hx : (supNorm x : ℝ) * H ^ 2 ≤ t ^ 2) : 1 / 2 ≤ corr L β H x := by
  have hH := h.hH
  have h0 := h.Lam0
  have hb := h.big
  have hJ := h.hJ
  have hE := fun i => E_bound h hL hβ hth i
  have q1 : (1:ℝ) ≤ Lam := by linarith
  set R := supNorm x with hR
  have key : ∀ i : Fin 3, ∀ R' ≤ R, md L β H 0 (R' • unit i) ≤ 1 / 6 := by
    intro i R' hR'
    by_cases hR0 : R = 0
    · have : R' = 0 := by omega
      subst this
      rw [zero_smul, md_zero]; norm_num
    · -- dyadic scale
      set Q := Nat.log 2 R + 1 with hQ
      have hRQ : R < 2 ^ Q := Nat.lt_pow_succ_log_self (by norm_num) R
      have hQ2 : (2:ℝ) ^ Q * H ^ 2 ≤ 2 * t ^ 2 := by
        have h1 : 2 ^ Nat.log 2 R ≤ R := Nat.pow_log_le_self 2 hR0
        have h2 : ((2:ℝ) ^ Nat.log 2 R) ≤ R := by exact_mod_cast h1
        calc (2:ℝ) ^ (Nat.log 2 R + 1) * H ^ 2 = 2 * (2 ^ Nat.log 2 R * H ^ 2) := by ring
          _ ≤ 2 * (R * H ^ 2) := by gcongr
          _ ≤ 2 * t ^ 2 := by linarith
      have ht2 : t ^ 2 * Lam ^ 18 ≤ 1 := by
        calc t ^ 2 * Lam ^ 18 = (t * Lam ^ 9) ^ 2 := by ring
          _ ≤ 1 ^ 2 := by gcongr
          _ = 1 := one_pow 2
      have hL2 : 10 ^ 16 ≤ Lam ^ 2 := by
        calc (10:ℝ) ^ 16 = (10 ^ 8) ^ 2 := by norm_num
          _ ≤ _ := by gcongr
      have hQJ : Q ≤ 3 * J := by
        have e1 : (2:ℝ) ^ Q * (H ^ 2 * Lam ^ 8) < 2 ^ (3 * J) * (H ^ 2 * Lam ^ 8) := by
          have e2 : (2:ℝ) ^ (3 * J) = (√8 ^ J) ^ 2 := by
            rw [← pow_mul, mul_comm J 2, pow_mul (√8), Real.sq_sqrt (by norm_num), pow_mul]; norm_num
          have e3 : 1 ≤ 2 ^ (3 * J) * (H ^ 2 * Lam ^ 8) := by
            rw [e2]
            calc (1:ℝ) = 1 ^ 2 := by norm_num
              _ ≤ (H * √8 ^ J * Lam ^ 4) ^ 2 := by have := h.lo; gcongr
              _ = _ := by ring
          refine lt_of_lt_of_le ?_ e3
          calc (2:ℝ) ^ Q * (H ^ 2 * Lam ^ 8) = 2 ^ Q * H ^ 2 * Lam ^ 8 := by ring
            _ ≤ 2 * t ^ 2 * Lam ^ 8 := by gcongr
            _ < t ^ 2 * Lam ^ 18 := by
                have p : 0 < t ^ 2 * Lam ^ 8 := by positivity
                have p2 : 2 < Lam ^ 10 := by
                  have : Lam ^ 2 ≤ Lam ^ 10 := pow_le_pow_right₀ q1 (by norm_num)
                  linarith
                calc 2 * t ^ 2 * Lam ^ 8 = 2 * (t ^ 2 * Lam ^ 8) := by ring
                  _ < Lam ^ 10 * (t ^ 2 * Lam ^ 8) := mul_lt_mul_of_pos_right p2 p
                  _ = _ := by ring
            _ ≤ 1 := ht2
        have e4 := lt_of_mul_lt_mul_right e1 (by positivity)
        exact ((pow_lt_pow_iff_right₀ (by norm_num : (1:ℝ) < 2)).1 e4).le
      have hQL : (Q:ℝ) ≤ 3 * Lam := by
        have : (Q:ℝ) ≤ 3 * J := by exact_mod_cast hQJ
        linarith
      refine (md_bin (β := β) h hL hE i Q hQJ R' (lt_of_le_of_lt hR' hRQ)).trans ?_
      have a1 : H * √2 ^ Q ≤ 2 * t := by
        refine (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).1 ?_
        have e : (H * √2 ^ Q) ^ 2 = 2 ^ Q * H ^ 2 := by
          rw [mul_pow, ← pow_mul, mul_comm Q 2, pow_mul, Real.sq_sqrt (by norm_num)]; ring
        rw [e]
        nlinarith [sq_nonneg t]
      have a2 : (2:ℝ) ^ Q * (Lam ^ 2 * (H ^ 2 * Lam ^ 13 + H ^ 2)) ≤ 4 * (t ^ 2 * Lam ^ 15) := by
        have p13 : (1:ℝ) ≤ Lam ^ 13 := one_le_pow₀ q1
        calc (2:ℝ) ^ Q * (Lam ^ 2 * (H ^ 2 * Lam ^ 13 + H ^ 2)) = (2 ^ Q * H ^ 2) * (Lam ^ 2 * (Lam ^ 13 + 1)) := by ring
          _ ≤ (2 * t ^ 2) * (Lam ^ 2 * (Lam ^ 13 + Lam ^ 13)) := by gcongr
          _ = _ := by ring
      have a3 : 540 * (t * Lam) ≤ 1 / 100 := by
        have p8 : 54000 ≤ Lam ^ 8 := by
          have : Lam ^ 2 ≤ Lam ^ 8 := pow_le_pow_right₀ q1 (by norm_num)
          linarith
        have p : 0 ≤ t * Lam := by positivity
        have : 54000 * (t * Lam) ≤ 1 := by
          calc 54000 * (t * Lam) ≤ Lam ^ 8 * (t * Lam) := by gcongr
            _ = t * Lam ^ 9 := by ring
            _ ≤ 1 := ht
        linarith
      have a4 : 12 * (t ^ 2 * Lam ^ 16) ≤ 1 / 100 := by
        have p : 0 ≤ t ^ 2 * Lam ^ 16 := by positivity
        have : 1200 * (t ^ 2 * Lam ^ 16) ≤ 1 := by
          calc 1200 * (t ^ 2 * Lam ^ 16) ≤ Lam ^ 2 * (t ^ 2 * Lam ^ 16) := by gcongr; linarith
            _ = t ^ 2 * Lam ^ 18 := by ring
            _ ≤ 1 := ht2
        linarith
      calc (Q:ℝ) * (90 * (H * √2 ^ Q) + 2 ^ Q * (Lam ^ 2 * (H ^ 2 * Lam ^ 13 + H ^ 2))) ≤
          3 * Lam * (90 * (2 * t) + 4 * (t ^ 2 * Lam ^ 15)) := by gcongr
        _ = 540 * (t * Lam) + 12 * (t ^ 2 * Lam ^ 16) := by ring
        _ ≤ 1 / 6 := by linarith
  have := corr_ge_of_lines (β := β) (H := H) x key
  linarith

end lines

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

noncomputable def fJ (H : ℝ) (J : ℕ) : ℝ := H * √8 ^ J * ((J:ℝ) + 1) ^ 3

lemma fJ_mono {H : ℝ} (hH : 0 < H) : StrictMono (fJ H) := by
  apply strictMono_nat_of_lt_succ
  intro n
  unfold fJ
  have h1 : √8 ^ n ≤ √8 ^ (n + 1) := pow_le_pow_right₀ (by linarith [sqrt8_ge]) (by omega)
  have h2 : ((n:ℝ) + 1) ^ 3 < (((n + 1 : ℕ) : ℝ) + 1) ^ 3 := by
    apply pow_lt_pow_left₀ _ (by positivity) (by norm_num)
    push_cast; linarith
  have h3 : 0 < √8 ^ n := by positivity
  calc H * √8 ^ n * ((n:ℝ) + 1) ^ 3 < H * √8 ^ n * (((n + 1 : ℕ) : ℝ) + 1) ^ 3 := by gcongr
    _ ≤ H * √8 ^ (n + 1) * (((n + 1 : ℕ) : ℝ) + 1) ^ 3 := by gcongr

/-- choice of the number of scales -/
lemma exists_J {H : ℝ} (hH : 0 < H) {J₀ : ℕ} (h0 : fJ H J₀ ≤ 1) : ∃ J : ℕ, J₀ ≤ J ∧ fJ H J ≤ 1 ∧ 1 < fJ H (J + 1) := by
  classical
  have hun : ∃ n : ℕ, 1 < fJ H n := by
    obtain ⟨n, hn⟩ := exists_nat_gt (1 / H)
    refine ⟨n, ?_⟩
    unfold fJ
    have h1 : (1:ℝ) ≤ √8 ^ n := one_le_pow₀ (by linarith [sqrt8_ge])
    have h2 : (n:ℝ) ≤ ((n:ℝ) + 1) ^ 3 := by
      have : (0:ℝ) ≤ n := Nat.cast_nonneg _
      nlinarith [sq_nonneg (n:ℝ), mul_nonneg this (sq_nonneg (n:ℝ))]
    rw [div_lt_iff₀ hH] at hn
    calc 1 < (n:ℝ) * H := hn
      _ = H * 1 * n := by ring
      _ ≤ H * √8 ^ n * ((n:ℝ) + 1) ^ 3 := by gcongr
  have hs := Nat.find_spec hun
  set n := Nat.find hun with hn
  have hlt : J₀ < n := by
    by_contra hc
    push Not at hc
    exact absurd ((fJ_mono hH).monotone hc) (not_le.2 (lt_of_le_of_lt h0 hs))
  obtain ⟨J, hJn⟩ : ∃ J, n = J + 1 := ⟨n - 1, by omega⟩
  refine ⟨J, by omega, ?_, by rw [← hJn]; exact hs⟩
  exact not_lt.1 (Nat.find_min hun (show J < Nat.find hun by rw [← hn]; omega))

/-- the parameters exist for all weak fields -/
lemma par_of_J {H : ℝ} (hH : 0 < H) {J : ℕ} (hJ : 10 ^ 8 ≤ J) (h1 : fJ H J ≤ 1) (h2 : 1 < fJ H (J + 1)) : Par H J ((J:ℝ) + 1) := by
  have hJr : (10:ℝ) ^ 8 ≤ J := by exact_mod_cast hJ
  have h8 : (1:ℝ) ≤ √8 ^ J := one_le_pow₀ (by linarith [sqrt8_ge])
  set Λ : ℝ := (J:ℝ) + 1 with hΛ
  have hL1 : (1:ℝ) ≤ Λ := by linarith
  have hL0 : 0 < Λ := by linarith
  have hlo : 1 ≤ H * √8 ^ J * Λ ^ 4 := by
    unfold fJ at h2
    push_cast at h2
    have e : ((J:ℝ) + 1 + 1) ^ 3 ≤ 2 * Λ ^ 3 := by
      have h3 : (J:ℝ) + 1 + 1 ≤ 1.1 * Λ := by rw [hΛ]; linarith
      calc ((J:ℝ) + 1 + 1) ^ 3 ≤ (1.1 * Λ) ^ 3 := by gcongr
        _ = 1.331 * Λ ^ 3 := by ring
        _ ≤ _ := by gcongr; norm_num
    have := sqrt8_le
    refine h2.le.trans ?_
    calc H * √8 ^ (J + 1) * ((J:ℝ) + 1 + 1) ^ 3 = H * √8 ^ J * (√8 * ((J:ℝ) + 1 + 1) ^ 3) := by ring
      _ ≤ H * √8 ^ J * (3 * (2 * Λ ^ 3)) := by gcongr
      _ = H * √8 ^ J * (6 * Λ ^ 3) := by ring
      _ ≤ H * √8 ^ J * (Λ * Λ ^ 3) := by gcongr; linarith
      _ = _ := by ring
  refine ⟨hH, ?_, by omega, le_rfl, by linarith, h1, hlo, ?_⟩
  · have h3 : (1:ℝ) ≤ Λ ^ 3 := one_le_pow₀ hL1
    calc H = H * 1 * 1 := by ring
      _ ≤ H * √8 ^ J * Λ ^ 3 := by gcongr
      _ ≤ 1 := h1
  · have k1 : Λ ^ 8 ≤ 40320 * Real.exp Λ := pow8_le_exp hL0.le
    have k2 : (√8 ^ J) ^ 2 ≤ Real.exp (3 * Λ) := by
      rw [← pow_mul, mul_comm J 2, pow_mul, Real.sq_sqrt (by norm_num)]
      have e8 : (8:ℝ) ≤ Real.exp 3 := by
        have := Real.add_one_le_exp (1:ℝ)
        have e : Real.exp 3 = Real.exp 1 ^ 3 := by rw [← Real.exp_nat_mul]; norm_num
        rw [e]
        calc (8:ℝ) = 2 ^ 3 := by norm_num
          _ ≤ _ := by gcongr; linarith
      calc (8:ℝ) ^ J ≤ Real.exp 3 ^ J := by gcongr
        _ = Real.exp (J * 3) := (Real.exp_nat_mul 3 J).symm
        _ ≤ _ := Real.exp_le_exp.2 (by rw [hΛ]; linarith)
    have k3 : 179 * 40320 ≤ Real.exp Λ := by
      have := Real.add_one_le_exp Λ
      linarith
    have k4 : 1 ≤ H ^ 2 * ((√8 ^ J) ^ 2 * Λ ^ 8) := by
      calc (1:ℝ) = 1 ^ 2 := by norm_num
        _ ≤ (H * √8 ^ J * Λ ^ 4) ^ 2 := by gcongr
        _ = _ := by ring
    have k5 : 179 * ((√8 ^ J) ^ 2 * Λ ^ 8) ≤ Real.exp (5 * Λ) := by
      calc 179 * ((√8 ^ J) ^ 2 * Λ ^ 8) ≤ 179 * (Real.exp (3 * Λ) * (40320 * Real.exp Λ)) := by gcongr
        _ = (179 * 40320) * (Real.exp (3 * Λ) * Real.exp Λ) := by ring
        _ ≤ Real.exp Λ * (Real.exp (3 * Λ) * Real.exp Λ) := by gcongr
        _ = _ := by rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    have k6 : Real.exp (5 * Λ) * Real.exp (-(100 * Λ / 8)) ≤ 1 := by
      rw [← Real.exp_add]
      exact Real.exp_le_one_iff.2 (by linarith)
    have hE := Real.exp_pos (-(100 * Λ / 8))
    calc 179 * Real.exp (-(100 * Λ / 8)) = 179 * Real.exp (-(100 * Λ / 8)) * 1 := by ring
      _ ≤ 179 * Real.exp (-(100 * Λ / 8)) * (H ^ 2 * ((√8 ^ J) ^ 2 * Λ ^ 8)) := by gcongr
      _ = H ^ 2 * (179 * ((√8 ^ J) ^ 2 * Λ ^ 8) * Real.exp (-(100 * Λ / 8))) := by ring
      _ ≤ H ^ 2 * (Real.exp (5 * Λ) * Real.exp (-(100 * Λ / 8))) := by gcongr
      _ ≤ H ^ 2 * 1 := by gcongr
      _ = _ := mul_one _

/-- exponential smallness beats powers of the number of scales -/
lemma exists_J0 {δ : ℝ} (hδ : 0 < δ) : ∃ J₀ : ℕ, ∀ J : ℕ, J₀ ≤ J → ∀ H : ℝ, 0 < H → fJ H J ≤ 1 → H ^ δ * ((J:ℝ) + 1) ^ 9 ≤ 1 := by
  set r : ℝ := (√8)⁻¹ ^ δ with hr
  have h8 : (1:ℝ) < √8 := by linarith [sqrt8_ge]
  have hr0 : 0 < r := by positivity
  have hr1 : r < 1 := Real.rpow_lt_one (by positivity) (inv_lt_one_of_one_lt₀ h8) hδ
  have ht := tendsto_pow_const_mul_const_pow_of_abs_lt_one 9 (r := r) (by rw [abs_of_pos hr0]; exact hr1)
  have hev := (ht.eventually (gt_mem_nhds hr0)).exists_forall_of_atTop
  obtain ⟨N, hN⟩ := hev
  refine ⟨N, fun J hJ H hH hf => ?_⟩
  have h1 := hN (J + 1) (by omega)
  have hle : H ≤ (√8)⁻¹ ^ J := by
    unfold fJ at hf
    rw [inv_pow, ← one_div, le_div_iff₀ (by positivity)]
    have hJ0 : (0:ℝ) ≤ J := Nat.cast_nonneg _
    have h3 : (1:ℝ) ≤ ((J:ℝ) + 1) ^ 3 := one_le_pow₀ (by linarith)
    calc H * √8 ^ J = H * √8 ^ J * 1 := by ring
      _ ≤ H * √8 ^ J * ((J:ℝ) + 1) ^ 3 := by gcongr
      _ ≤ 1 := hf
  have h2 : H ^ δ ≤ r ^ J := by
    refine (Real.rpow_le_rpow hH.le hle hδ.le).trans (le_of_eq ?_)
    rw [hr, ← Real.rpow_natCast, ← Real.rpow_natCast, ← Real.rpow_mul (by positivity), ← Real.rpow_mul (by positivity), mul_comm]
  push_cast at h1
  have h4 : ((J:ℝ) + 1) ^ 9 * r ^ J * r < 1 * r := by
    calc ((J:ℝ) + 1) ^ 9 * r ^ J * r = ((J:ℝ) + 1) ^ 9 * r ^ (J + 1) := by ring
      _ < r := h1
      _ = _ := (one_mul r).symm
  have h5 := lt_of_mul_lt_mul_right h4 hr0.le
  calc H ^ δ * ((J:ℝ) + 1) ^ 9 ≤ r ^ J * ((J:ℝ) + 1) ^ 9 := by gcongr
    _ = ((J:ℝ) + 1) ^ 9 * r ^ J := mul_comm _ _
    _ ≤ 1 := h5.le

end RFXYG


open MeasureTheory RFXY RFXYProof
open scoped BigOperators ComplexConjugate

set_option linter.unusedSectionVars false
set_option linter.deprecated false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false

namespace RFXYG

/-- order of the random-field model up to distances `H^{-a}` for every `a < 2` -/
theorem coherence_lt_two {a : ℝ} (ha : a < 2) : Coherence a := by
  set δ : ℝ := 1 - a / 2 with hδ
  have hδ0 : 0 < δ := by rw [hδ]; linarith
  obtain ⟨J₁, hJ₁⟩ := exists_J0 hδ0
  set J₀ := max J₁ (10 ^ 8) with hJ₀
  have hp : 0 < √8 ^ J₀ * ((J₀:ℝ) + 1) ^ 3 := by positivity
  refine ⟨1, 1 / (√8 ^ J₀ * ((J₀:ℝ) + 1) ^ 3), one_pos, by positivity, fun H hH hH0 => ?_⟩
  have hf0 : fJ H J₀ ≤ 1 := by
    rw [lt_div_iff₀ hp] at hH0
    unfold fJ; rw [mul_assoc]; exact hH0.le
  obtain ⟨J, hJJ, hf1, hf2⟩ := exists_J hH hf0
  have hpar : Par H J ((J:ℝ) + 1) := par_of_J hH ((le_max_right _ _).trans hJJ) hf1 hf2
  obtain ⟨β₀, hβ₀, hth⟩ := thermal_ok hH hpar.hH1
  refine ⟨β₀, hβ₀, fun β hβ x hx => ⟨8 ^ J, fun L _ hL => ?_⟩⟩
  have ht := hJ₁ J ((le_max_left _ _).trans hJJ) H hH hf1
  refine corr_ge hpar hL (lt_of_lt_of_le hβ₀ hβ) (hth β hβ) (Real.rpow_pos_of_pos hH δ) ht x ?_
  have e : (H ^ δ) ^ 2 = H ^ (-a) * H ^ 2 := by
    rw [← Real.rpow_natCast (H ^ δ), ← Real.rpow_mul hH.le, ← Real.rpow_natCast H 2, ← Real.rpow_add hH]
    congr 1; rw [hδ]; push_cast; ring
  rw [e]
  rw [one_mul] at hx
  gcongr

end RFXYG


theorem rfxy_coherence : RFXY.Coherence (1999999999 / 1000000000 : ℝ) := RFXYG.coherence_lt_two (by norm_num)

