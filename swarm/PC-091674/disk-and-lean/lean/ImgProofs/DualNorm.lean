import ImgProofs.DualMass

noncomputable section
namespace Img.Proofs.DualRow
open Matrix Real
variable {k : ℕ} {δ : ℝ} {j : Fin (k+1)} (D : DualRow δ j)

theorem norm_low (hd : Width δ) {i : Fin (k+1)} (hi : i ≤ j) :
    scale δ j * |D.v i| ≤ |D.b i| := by
  have hi' := root_pos hd.1 i.val
  have hj := root_pos hd.1 j.val
  have hl := (legΛ_bounds i).1
  have hp := (chebΛ_bounds j).1
  have ha := root_anti hd (show i.val ≤ j.val from hi)
  rw [b,abs_mul,abs_mul,abs_of_pos (columnNorm_pos hd _),columnNorm,
    abs_of_pos (mul_pos hi' (zero_lt_one.trans_le hl)),← root_sq hd.1,sq,mul_comm _ |D.v i|,
    mul_assoc]
  exact mul_le_mul_of_nonneg_left (mul_le_mul
    (ha.trans (le_mul_of_one_le_right hi'.le hl))
    (le_mul_of_one_le_right hj.le (one_le_pow₀ hp)) hj.le (by positivity)) (abs_nonneg _)

theorem norm_high (hd : Width δ) {i : Fin (k+1)} (hi : j < i) :
    scale δ j * |D.v i| ≤ D.mass * (1/4:ℝ)^(i.val-j.val) := by
  have hi' := root_pos hd.1 i.val
  have hj := root_pos hd.1 j.val
  have hl := legΛ_bounds i
  have hp := (chebΛ_bounds j).1
  have hf := scale_pos hd.1 j.val
  have hm := D.b_mass
  apply le_of_mul_le_mul_right _ (columnNorm_pos hd j.val)
  rw [mul_comm _ |D.v i|,mul_right_comm _ (scale δ j.val),
    ← abs_of_pos hf,← abs_of_pos (columnNorm_pos hd j.val),← abs_mul,← abs_mul,← D.kw_v hd,
    abs_mul,abs_of_pos (mul_pos hi' (zero_lt_one.trans_le hl.1)),
    abs_of_pos (columnNorm_pos hd _),columnNorm]
  have hr := (div_le_iff₀ hj).mp (root_geometric hd (show j.val ≤ i.val from hi.le))
  apply (mul_le_mul (D.kw_high hd hi) (mul_le_mul hr hl.2 (zero_lt_one.trans_le hl.1).le
    (by positivity)) (by have := zero_lt_one.trans_le hl.1; positivity) (by positivity)).trans
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (le_mul_of_one_le_right hj.le
    (one_le_pow₀ hp)) (by positivity))
  linarith only [show 0 ≤ D.mass * (1/4:ℝ)^(i.val-j.val) * rootS δ j by positivity]

theorem ell_bound (hd : Width δ) : |D.ell| ≤ 30/scale δ j := by
  rw [abs_of_pos D.pos,le_div_iff₀ (scale_pos hd.1 _),mul_comm,D.norm_eq]
  apply (mul_le_mul_of_nonneg_left (len_le_abs D.v) (scale_pos hd.1 _).le).trans
  let f (i : Fin (k+1)) := scale δ j * |D.v i|
  have hh : ∑ i ∈ Finset.univ.filter (fun i => j < i), f i ≤ D.mass*(1/16)/(1-1/16) := by
    apply parity_tail (fun i hi => by simp [f,D.parity i hi]) D.b_mass (by norm_num)
      (by norm_num)
    intro i hi r he
    refine (D.norm_high hd hi).trans_eq ?_
    rw [he,Nat.add_sub_cancel_left,pow_mul]
    norm_num
  have hl := (Finset.sum_le_sum (s:=Finset.univ.filter (fun i => i ≤ j))
    (fun i hi => D.norm_low hd (Finset.mem_filter.mp hi).2)).trans (D.b_low hd)
  rw [Finset.mul_sum,← Finset.sum_filter_add_sum_filter_not Finset.univ (fun i => i ≤ j)]
  simp only [not_le]
  apply le_trans (add_le_add hl hh)
  norm_num
  linarith only [D.mass_bound hd]

theorem ell_floor (hd : Width δ) : 1 ≤ 30*scale δ j*D.ell := by
  have hh : |D.v j| ≤ D.ell := by
    apply le_of_sq_le_sq _ D.pos.le
    rw [sq_abs,D.norm_eq,len_sq]
    exact Finset.single_le_sum (f:=fun i => D.v i ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j)
  have he : |D.b j| = |D.v j| * scale δ j * (legΛ j * chebΛ j^2) := by
    have hj := root_pos hd.1 j.val
    have hl := (legΛ_bounds j).1
    rw [b,abs_mul,abs_mul,abs_of_pos (columnNorm_pos hd _),columnNorm,
      abs_of_pos (mul_pos hj (zero_lt_one.trans_le hl)),← root_sq hd.1]
    ring
  have hc := D.top_large hd
  rw [he] at hc
  have ha := legΛ_bounds j
  have hb := chebΛ_bounds j
  have hp := scale_pos hd.1 j.val
  have hv := D.pos
  have hx := hc.trans (mul_le_mul (mul_le_mul_of_nonneg_right hh hp.le)
    (mul_le_mul ha.2 (pow_le_pow_left₀ (zero_lt_one.trans_le hb.1).le hb.2 2)
      (sq_nonneg _) (by norm_num)) (by have := zero_lt_one.trans_le ha.1; positivity)
      (by positivity))
  linarith only [hx]

end Img.Proofs.DualRow
