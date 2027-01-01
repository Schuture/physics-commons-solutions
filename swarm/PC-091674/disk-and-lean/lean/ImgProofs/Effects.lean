import ImgDefs.Joint

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {T Y : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
  [Fintype Y] {ν : Measure T} {B : Effects T Y}

theorem slit_uniform_integral {f : Point → ℝ} (hf : Continuous f) :
    (∫ x, f x ∂uniformSlit) = (∫ t in (-1:ℝ)..1, f (clipPoint t))/2 := by
  have he : Continuous clipPoint := continuous_projIcc
  rw [uniformSlit, integral_map he.aemeasurable hf.aestronglyMeasurable,
    integral_smul_measure, intervalIntegral.integral_of_le (by norm_num),
    ENNReal.toReal_inv,ENNReal.toReal_ofNat, smul_eq_mul,div_eq_inv_mul]

theorem slit_probability : IsProbabilityMeasure uniformSlit := by
  have hi := slit_uniform_integral (f:=fun _ => 1) continuous_const
  rw [isProbabilityMeasure_iff, ← ENNReal.toReal_eq_one_iff]
  simpa [integral_const,Measure.real,intervalIntegral.integral_const] using hi

theorem copies_probability (n : ℕ) {μ : Measure Point} (hp : IsProbabilityMeasure μ) :
    IsProbabilityMeasure (copies μ n) := by
  unfold copies
  infer_instance

omit [CompactSpace T] in
theorem effect_cross (H : POVM ν B) (y : Y) (v w : Beam T) :
    2*|B y v w| ≤ B y v v + B y w w := by
  have h (c : ℝ) := H.pos y (v+c • w)
  have ht (c : ℝ) : 0 ≤ B y v v + c * B y v w + c*(B y v w + c*B y w w) := by
    have hu := h c
    rw [H.add,H.scale,H.symm y v,H.symm y w,H.add,H.scale,H.add,H.scale,H.symm y w v] at hu
    exact hu
  rcases le_total 0 (B y v w) with h'|h'
  · rw [abs_of_nonneg h']
    linarith [ht (-1)]
  · rw [abs_of_nonpos h']
    linarith [ht 1]

variable [IsProbabilityMeasure ν]

theorem energy_bound (v : Beam T) :
    (∫ t, ‖v t‖^2 ∂ν) ≤ ‖v‖^2 := by
  have h := norm_integral_le_of_norm_le_const (f:=fun t => ‖v t‖^2)
    (C:=‖v‖^2) (μ:=ν) (ae_of_all _ fun t => by
      rw [Real.norm_eq_abs,abs_of_nonneg (sq_nonneg _)]
      exact pow_le_pow_left₀ (norm_nonneg _) (v.norm_coe_le_norm _) _)
  simp only [Real.norm_eq_abs,probReal_univ,mul_one] at h
  exact (le_abs_self _).trans h

theorem effect_total (H : POVM ν B) (v w : Beam T) :
    2 * ∑ y, |B y v w| ≤ ‖v‖^2 + ‖w‖^2 := by
  rw [Finset.mul_sum]
  have h := Finset.sum_le_sum (s:=Finset.univ) fun y _ => effect_cross H y v w
  rw [Finset.sum_add_distrib,H.total,H.total] at h
  exact h.trans (add_le_add (energy_bound v) (energy_bound w))

theorem povm_contraction (H : POVM ν B) (v w : Beam T) :
    ∑ y, |B y v w| ≤ ‖v‖ * ‖w‖ := by
  by_cases hv : v = 0
  · have hz (y) : B y 0 w = 0 := by simpa using H.scale y 0 v w
    simp [hv,hz]
  by_cases hw : w = 0
  · have hz (y) : B y v 0 = 0 := by rw [H.symm]; simpa using H.scale y 0 w v
    simp [hw,hz]
  have h := effect_total H (‖w‖ • v) (‖v‖ • w)
  have he (y) : |B y (‖w‖ • v) (‖v‖ • w)| = (‖v‖ * ‖w‖) * |B y v w| := by
    rw [H.scale,H.symm,H.scale,H.symm,abs_mul,abs_mul,
      abs_of_nonneg (norm_nonneg _),abs_of_nonneg (norm_nonneg _)]
    ring
  simp only [he, ← Finset.mul_sum,norm_smul,Real.norm_of_nonneg (norm_nonneg _)] at h
  apply le_of_mul_le_mul_left _ (mul_pos (norm_pos_iff.mpr hv) (norm_pos_iff.mpr hw))
  linarith only [h]

theorem signed_effect (H : POVM ν B) (g : Y → ℝ) (hg : ∀ y, |g y| ≤ 1) :
    ∃ A : Beam T →L[ℝ] Beam T →L[ℝ] ℝ,
      (∀ v w, A v w = ∑ y, B y v w * g y) ∧
      (∀ v w, |A v w| ≤ ‖v‖ * ‖w‖) := by
  let A (v w : Beam T) := ∑ y, B y v w * g y
  have hs (v w) : A v w = A w v := Finset.sum_congr rfl fun y _ => by rw [H.symm]
  have ha (v w z) : A (v+w) z = A v z + A w z := by
    simp only [A,H.add,add_mul,Finset.sum_add_distrib]
  have hm (c : ℝ) (v w) : A (c • v) w = c • A v w := by
    simp only [A,H.scale,smul_eq_mul,Finset.mul_sum,mul_assoc]
  have hb (v w) : |A v w| ≤ ‖v‖ * ‖w‖ := by
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    refine le_trans ?_ (povm_contraction H v w)
    refine Finset.sum_le_sum fun y _ => ?_
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (hg _)
  let L := LinearMap.mk₂ ℝ A ha hm
    (fun v w z => by rw [hs,ha,hs w v,hs z v])
    (fun c v w => by rw [hs,hm,hs w v])
  exact ⟨L.mkContinuous₂ 1 (fun v w => by
    rw [one_mul,Real.norm_eq_abs]; exact hb v w),fun _ _ => rfl,hb⟩

theorem effect_continuous (H : POVM ν B) (y : Y) :
    Continuous (fun v => B y v v) := by
  classical
  obtain ⟨A,ha,_⟩ := signed_effect H (fun z => if y=z then 1 else 0)
    (by intro z; split <;> norm_num)
  have he : (fun v => B y v v) = (fun v => A v v) := by
    ext v
    simp [ha]
  rw [he]
  fun_prop

end Img.Proofs
