import ImgProofs.Orders

noncomputable section
namespace Img.Proofs
open Real
variable {x y z δ a : ℝ} {n m : ℕ} {N : Cost}

theorem lambert_exists (hz : 0 ≤ z) : ∃ u : ℝ, 0 ≤ u ∧ u * exp u = z := by
  have he : 1 ≤ exp z := by linarith [Real.add_one_le_exp z]
  have hc : Continuous (fun u : ℝ => u * exp u) := continuous_id.mul Real.continuous_exp
  obtain ⟨x,hx,heq⟩ := intermediate_value_Icc hz hc.continuousOn
    (show z ∈ Set.Icc ((0:ℝ)*exp 0) (z*exp z) from
      ⟨by simpa, le_mul_of_one_le_right hz he⟩)
  exact ⟨x,hx.1,heq⟩

theorem lambert_spec (hz : 0 ≤ z) :
    0 ≤ lambert z ∧ lambert z * exp (lambert z) = z := by
  have h := lambert_exists hz
  simp only [lambert, dite_eq_left h]
  exact h.choose_spec

theorem lambert_unique (hx : 0 ≤ x) (he : x*exp x = z) : x = lambert z := by
  have hz : 0 ≤ z := he ▸ mul_nonneg hx (exp_pos x).le
  obtain ⟨hw,hwe⟩ := lambert_spec hz
  rcases lt_trichotomy x (lambert z) with h|h|h
  · have ht : x*exp x < lambert z * exp (lambert z) :=
      (mul_lt_mul_of_pos_right h (exp_pos _)).trans_le
        (mul_le_mul_of_nonneg_left (exp_le_exp.mpr h.le) hw)
    linarith
  · exact h
  · have ht : lambert z * exp (lambert z) < x*exp x :=
      (mul_lt_mul_of_pos_right h (exp_pos _)).trans_le
        (mul_le_mul_of_nonneg_left (exp_le_exp.mpr h.le) hx)
    linarith

theorem inverse_spec (ha : 0 < a) (hd : Width δ) (hn : 1 < n) :
    0 < inverseOrder a δ n ∧ a * leading (inverseOrder a δ n) δ = log n := by
  let z := 2 * log n / (a * exp 1 * δ)
  have hδ := hd.1
  have hL := log_pos (by exact_mod_cast hn : (1:ℝ) < n)
  have hz : 0 < z := by unfold z; positivity
  obtain ⟨hnw,hw⟩ := lambert_spec hz.le
  have hw' : 0 < lambert z := pos_of_mul_pos_left (hz.trans_eq hw.symm) (exp_pos _).le
  let x := inverseOrder a δ n
  have hx : 0 < x := div_pos hL (mul_pos ha hw')
  have hxe : x/δ * 2 = exp (lambert z + 1) := by
    rw [Real.exp_add]
    change log n / (a * lambert z) / δ * 2 = _
    apply (mul_right_cancel₀ (show lambert z ≠ 0 from hw'.ne'))
    rw [mul_right_comm (exp (lambert z)), mul_comm (exp (lambert z)), hw]
    conv_rhs => unfold z
    field_simp
  have hl : logScale x δ + log 2 = lambert z + 1 := by
    rw [logScale, ← log_mul (div_pos hx hδ).ne' (by norm_num), hxe, log_exp]
  refine ⟨hx,?_⟩
  change a * leading x δ = _
  rw [leading, hl, add_sub_cancel_right]
  change a * (log n / (a * lambert z) * lambert z) = _
  field_simp

theorem leading_distance (hd : Width δ) (hx : 0 < x) (hy : 0 < y) :
    |x-y| * (logScale (max x y) δ - 1) ≤ |leading x δ - leading y δ| := by
  rcases le_total x y with h|h
  · rw [max_eq_right h, abs_sub_comm x, abs_of_nonneg (sub_nonneg.mpr h), abs_sub_comm]
    exact (leading_step hd hx h).1.trans (le_abs_self _)
  · rw [max_eq_left h, abs_of_nonneg (sub_nonneg.mpr h)]
    exact (leading_step hd hy h).1.trans (le_abs_self _)

theorem inverse_law (ha : 1 ≤ a) (ha' : a ≤ 2) (hp : PreciseLog N a) : InverseLaw N a := by
  obtain ⟨K,hK,M,h⟩ := order_precision ha ha' hp
  have hK' : 0 < K := by linarith
  have ha₀ : 0 < a := by linarith
  refine ⟨2*K,by positivity,M,?_⟩
  intro δ hd n m ho hm
  obtain ⟨hn,hl,he⟩ := h δ hd n m ho hm
  obtain ⟨hx,hxl⟩ := inverse_spec ha₀ hd hn
  let x := inverseOrder a δ n
  have hm' : (0:ℝ) < m := by exact_mod_cast ho.1.1
  have hu : |leading m δ - leading x δ| ≤ K*logScale m δ := by
    rw [← hxl, ← mul_sub, abs_mul, abs_of_pos ha₀, abs_sub_comm] at he
    exact (le_mul_of_one_le_left (abs_nonneg _) ha).trans he
  have hd₁ := leading_distance hd hm' (show 0 < x from hx)
  have ht := log_mono hd hm' (le_max_left (m:ℝ) x)
  have hbound := (mul_le_mul_of_nonneg_left (show logScale m δ / 2 ≤
    logScale (max (m:ℝ) x) δ - 1 by linarith) (abs_nonneg ((m:ℝ)-x))).trans (hd₁.trans hu)
  refine ⟨hn,?_⟩
  change |(m:ℝ)-x| ≤ _
  exact le_of_mul_le_mul_right (by linarith only [hbound]) (by linarith : 0 < logScale m δ)

end Img.Proofs
