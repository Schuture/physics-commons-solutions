import ImgProofs.Lambert

noncomputable section
namespace Img.Proofs
open Real
variable {Q D : Cost} {δ q d A B L : ℝ}

theorem compare_orders (hd : Width δ) (hq : 0 < q) (hd' : 0 < d)
    (hA : 0 ≤ A) (hB : 0 ≤ B) (hl : 2 ≤ logScale d δ)
    (h₁ : |L - leading q δ| ≤ A * logScale q δ)
    (h₂ : |L - 2 * leading d δ| ≤ B * logScale d δ) :
    |q-2*d| * logScale (max q (2*d)) δ ≤
      2*(A+B) * logScale (max q (2*d)) δ + 4*d := by
  let x := max q (2*d)
  have h₃ := log_mono hd hq (le_max_left q (2*d))
  have h₄ := log_mono hd hd' (show d ≤ x by unfold x; exact le_max_of_le_right (by linarith))
  have h₅ : |2 * leading d δ - leading (2*d) δ| ≤ 2*d := by
    rw [leading, leading, log_double hd hd', abs_le]
    constructor <;> linarith [mul_le_mul_of_nonneg_left log_two_range.2 hd'.le,
      mul_nonneg hd'.le log_two_range.1]
  have h₆ : |leading q δ - leading (2*d) δ| ≤ (A+B) * logScale x δ + 2*d := by
    apply (abs_sub_le _ (2*leading d δ) _).trans
    apply add_le_add _ h₅
    apply (abs_sub_le _ L _).trans
    rw [abs_sub_comm (leading q δ), add_mul]
    exact add_le_add (h₁.trans (mul_le_mul_of_nonneg_left h₃ hA))
      (h₂.trans (mul_le_mul_of_nonneg_left h₄ hB))
  have h₇ := (leading_distance hd hq (by positivity : 0 < 2*d)).trans h₆
  have ht : logScale x δ / 2 ≤ logScale x δ - 1 := by linarith
  have h := (mul_le_mul_of_nonneg_left ht (abs_nonneg (q-2*d))).trans h₇
  change |q-2*d| * logScale x δ ≤ 2*(A+B)*logScale x δ + 4*d
  linarith only [h]

theorem exposure_ratio (hq : PreciseLog Q 1) (hd : PreciseLog D 2) : ExposureRatio Q D 2 := by
  obtain ⟨A,hA,m₁,h₁⟩ := order_precision le_rfl (by norm_num) hq
  obtain ⟨B,hB,m₂,h₂⟩ := order_precision (by norm_num) le_rfl hd
  intro ε he
  obtain ⟨m₃,h₃⟩ := log_eventually (8/ε)
  obtain ⟨m₄,h₄⟩ := exists_nat_gt (4*(A+B)/ε)
  obtain ⟨M,hM⟩ := orders_together hq hd (max (max m₁ m₂) (max m₃ m₄))
  refine ⟨M,?_⟩
  intro δ hδ n q d oq od hm
  obtain ⟨hqm,hdm⟩ := hM δ hδ n q d oq od hm
  obtain ⟨_,_,ha⟩ := h₁ δ hδ n q oq (by omega)
  obtain ⟨_,hl,hb⟩ := h₂ δ hδ n d od (by omega)
  rw [one_mul] at ha
  have hp : (0:ℝ) < q := by exact_mod_cast oq.1.1
  have hp' : (0:ℝ) < d := by exact_mod_cast od.1.1
  have hc := compare_orders hδ hp hp' (by linarith) (by linarith) hl ha hb
  let x := logScale (max (q:ℝ) (2*d)) δ
  have hx : logScale d δ ≤ x :=
    log_mono hδ hp' (le_max_of_le_right (by linarith))
  have hxp : 0 < x := by linarith
  have h₅ := (div_le_iff₀ he).mp ((h₃ d (by omega) δ hδ).2.trans hx)
  have h₆ := (div_lt_iff₀ he).mp (h₄.trans_le (show (m₄:ℝ) ≤ d by exact_mod_cast (by omega : m₄ ≤ d)))
  rw [div_sub' hp'.ne', mul_comm (d:ℝ) 2, abs_div, abs_of_pos hp', div_lt_iff₀ hp']
  apply lt_of_mul_lt_mul_right _ hxp.le
  apply hc.trans_lt
  change 2*(A+B)*x + 4*d < ε*d*x
  linarith only [mul_lt_mul_of_pos_right h₆ hxp, mul_le_mul_of_nonneg_right h₅ hp'.le]

theorem inverse_slit {F : Family} {r : Cost} {τ : ℝ}
    (ht : Tolerance τ) (h : SlitHyp F r) :
    HasOrders (quantumCost F τ) ∧ HasOrders (cameraCost F τ) ∧
    InverseLaw (quantumCost F τ) 1 ∧ InverseLaw (cameraCost F τ) 2 ∧
    ExposureRatio (quantumCost F τ) (cameraCost F τ) 2 := by
  obtain ⟨hq,hd⟩ := sharp_precision (photon_counts ht h)
  exact ⟨has_orders le_rfl (by norm_num) hq,has_orders (by norm_num) le_rfl hd,
    inverse_law le_rfl (by norm_num) hq,inverse_law (by norm_num) le_rfl hd, exposure_ratio hq hd⟩

end Img.Proofs
