import ImgProofs.Frame
import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {m : ℕ} {μ : Measure U}
  [IsProbabilityMeasure μ] [Fintype X]

theorem l1_sq_le {f : U → ℝ} (hf : MemLp f 2 μ) :
    (∫ u, |f u| ∂μ)^2 ≤ ∫ u, f u^2 ∂μ := by
  let a := ∫ u, |f u| ∂μ
  have hi := (hf.integrable (by norm_num)).abs.const_mul (2*a)
  have h : 0 ≤ ∫ u, (f u^2 - 2*a*|f u| + a^2) ∂μ := by
    refine integral_nonneg fun u => ?_
    change (0:ℝ) ≤ _
    nlinarith [sq_abs (f u), sq_nonneg (|f u| - a)]
  have his : Integrable (fun u => f u^2 - 2*a*|f u|) μ := hf.integrable_sq.sub hi
  rw [integral_add his (integrable_const _),
    integral_sub hf.integrable_sq hi, integral_const_mul] at h
  have hc : ∫ _ : U, a^2 ∂μ = a^2 := by simp
  rw [hc] at h
  unfold a at h
  linarith

theorem l1_pos {f : U → ℝ} (hf : MemLp f 2 μ) (h : 0 < ∫ u, f u ^ 2 ∂μ) :
    0 < ∫ u, |f u| ∂μ := by
  have hnn : (0 : U → ℝ) ≤ fun u => |f u| := fun _ => abs_nonneg _
  apply (integral_nonneg hnn).lt_of_ne
  intro heq
  have ha := (integral_eq_zero_iff_of_nonneg hnn
    (hf.integrable (by norm_num)).abs).mp heq.symm
  have hz : (fun u => f u ^ 2) =ᵐ[μ] 0 := by
    filter_upwards [ha] with u hu
    change |f u| = 0 at hu
    simp [abs_eq_zero.mp hu]
  apply h.ne'
  exact (integral_congr_ae hz).trans (by simp)

/-- Normalize the two parts of a mean-zero function. The common
normalization uses ∫|f|, so no arbitrary choice of sign is needed. -/
theorem densities {f : U → ℝ} (hf : MemLp f 2 μ) (h0 : ∫ u, f u ∂μ = 0)
    (h : 0 < ∫ u, f u^2 ∂μ) :
    ∃ b c : Density μ, ∀ g : U → ℝ, MemLp g 2 μ →
      (∫ u, b.f u * g u ∂μ) - (∫ u, c.f u * g u ∂μ) =
        (2 / (∫ u, |f u| ∂μ)) * ∫ u, f u * g u ∂μ := by
  let a := ∫ u, |f u| ∂μ
  have ha : 0 < a := l1_pos hf h
  have hi := hf.integrable (by norm_num)
  have hf' : MemLp (fun u => |f u|) 2 μ := by simpa using hf.norm
  have hplus (u : U) : 0 ≤ (|f u| + f u)/a :=
    div_nonneg (by linarith [neg_le_abs (f u)]) ha.le
  have hminus (u : U) : 0 ≤ (|f u| - f u)/a :=
    div_nonneg (sub_nonneg.mpr (le_abs_self _)) ha.le
  refine ⟨⟨_,hplus,(hi.abs.add hi).div_const a,?_⟩,
    ⟨_,hminus,(hi.abs.sub hi).div_const a,?_⟩,?_⟩
  · rw [integral_div, integral_add hi.abs hi, h0, add_zero]
    exact div_self ha.ne'
  · rw [integral_div, integral_sub hi.abs hi, h0, sub_zero]
    exact div_self ha.ne'
  · intro g hg
    have hg₁ : Integrable (fun u => |f u| * g u) μ := hf'.integrable_mul hg
    have hg₂ : Integrable (fun u => f u * g u) μ := hf.integrable_mul hg
    simp only [div_mul_eq_mul_div, integral_div, add_mul, sub_mul,
      integral_add hg₁ hg₂, integral_sub hg₁ hg₂]
    unfold a
    ring

theorem label_pair (L : Labels U X) (A : Frame μ m) (h : Fintype.card X ≤ m) :
    ∃ b c : Density μ, (L.channel μ).p b = (L.channel μ).p c ∧
      4 ≤ sqDist (A.target b) (A.target c) := by
  obtain ⟨v,hv,hv0,h0,hp⟩ := label_kernel L A h
  have he : 0 < ∫ u, (A.expand v u)^2 ∂μ := by
    rw [parseval]
    obtain ⟨j,hj⟩ := Function.ne_iff.mp hv
    apply lt_of_lt_of_le (sq_pos_of_ne_zero hj)
    exact Finset.single_le_sum (f := fun i => v i ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j)
  have hf := expand_L2 A v
  obtain ⟨b,c,hd⟩ := densities hf h0 he
  refine ⟨b,c,?_,?_⟩
  · funext x
    apply sub_eq_zero.mp
    exact (hd _ (label_L2 L x)).trans (by rw [hp, mul_zero])
  · let a := ∫ u, |A.expand v u| ∂μ
    have ha : 0 < a := l1_pos hf he
    have hdist : sqDist (A.target b) (A.target c) =
        (2/a)^2 * ∫ u, (A.expand v u)^2 ∂μ := by
      rw [parseval, Fintype.sum_option, hv0, zero_pow (by decide : 2 ≠ 0),
        zero_add, Finset.mul_sum, sqDist]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Frame.target, Frame.target, hd _ (frame_L2 A (some i)), frame_coord, mul_pow]
    rw [hdist, div_pow, div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
    change 4 * a ^ 2 ≤ _
    linarith [show a ^ 2 ≤ ∫ u, (A.expand v u)^2 ∂μ from l1_sq_le hf]

theorem minimum_labels (L : Labels U X) (A : Frame μ m) (h : Fintype.card X ≤ m)
    (n : ℕ) (est : (Fin n → X) → Vec m) :
    1 ≤ worst A.target (repeatExp (L.channel μ) n) est := by
  obtain ⟨b,c,hp,hgap⟩ := label_pair L A h
  have hv := tensor_law (label_valid L (μ := μ) b) n
  have ht := le_cam hv hv est (A.target b) (A.target c)
  have htv : tv (tensor ((L.channel μ).p b) n) (tensor ((L.channel μ).p b) n) = 0 :=
    by simp [tv]
  rw [htv] at ht
  have hd : 1 ≤ risk (tensor ((L.channel μ).p b) n) est (A.target b) ∨
      1 ≤ risk (tensor ((L.channel μ).p c) n) est (A.target c) := by
    rw [← hp]
    by_contra! hsmall
    linarith
  have aux (d : Density μ) (hr : 1 ≤ risk (tensor ((L.channel μ).p d) n) est (A.target d)) :
      1 ≤ worst A.target (repeatExp (L.channel μ) n) est := by
    have h1 := ENNReal.ofReal_le_ofReal hr
    rw [ENNReal.ofReal_one] at h1
    exact h1.trans (le_iSup (fun z => ENNReal.ofReal
      (risk (tensor ((L.channel μ).p z) n) est (A.target z))) d)
  exact hd.elim (aux b) (aux c)

end Img.Proofs
