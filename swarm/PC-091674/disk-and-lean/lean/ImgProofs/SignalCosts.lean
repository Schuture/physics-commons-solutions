import ImgProofs.SignalSums

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

def noiseConversion (m : ℕ) : Conversion m 3 := exactConversion m le_rfl

theorem noise_weights (i : Fin m) : 0 < len ((noiseConversion m).T i) := by
  have h := Finset.single_le_sum (s:=Finset.univ) (f:=fun j => thetaT m j i ^ 2)
    (fun j _ => sq_nonneg _) (Finset.mem_univ i)
  rw [thetaT,chebCoeff_diag (n:=degree i) (Nat.succ_pos _)] at h
  have hl : 0 < lenSq ((noiseConversion m).T i) :=
    lt_of_lt_of_le (by nlinarith only [sep_sq (Nat.succ_pos i.val)] : 0 < (2*sep (i.val+1))^2) h
  exact Real.sqrt_pos_of_pos hl

theorem noise_combine (u : Point) :
    (fun j : Fin m => legCoord (degree j) u.val) =
    combine (noiseConversion m).T (noiseConversion m).b (fun i => chebT (degree i) u.val) := by
  funext j
  rw [cheb_conversion (m:=m) (n:=degree j) j.isLt (point_abs u),Finset.sum_range_succ',
    cheb_zero,mul_one,add_comm,← Fin.sum_univ_eq_sum_range
      (fun i => chebCoeff (degree j) (i+1)*chebT (i+1) u.val) m]
  rfl

def pairBudget (δ z : ℝ) (i : Fin m) :=
  (1/scale δ (mode i)) * (8*90^3*(1 + √z/scale δ (m/2)))

def pairPeak (δ : ℝ) (i : Fin m) :=
  (1/scale δ (mode i)) * (8*90^2/scale δ (m/2))

theorem noise_power (hd : Width δ) (hz : 0 ≤ z) (i : Fin m) :
    ((1/scale δ (mode i))*(8*90^3))^2 + z*pairPeak δ i^2 ≤ pairBudget δ z i^2 := by
  let a := 1/scale δ (mode i)
  let b := √z/scale δ (m/2)
  have hp := scale_pos hd.1 (mode i)
  have hl := scale_pos hd.1 (m/2)
  have ha : 0 < a := by unfold a; positivity
  have hb : 0 ≤ b := by unfold b; positivity
  have he : z*pairPeak δ i^2 = (a*(8*90^2)*b)^2 := by
    unfold pairPeak a b
    rw [mul_pow _ (√z / scale δ (m/2)),div_pow (√z),sq_sqrt hz]
    ring
  rw [he]
  change (a*(8*90^3))^2 + _ ≤ (a*(8*90^3*(1+b)))^2
  linarith only [mul_nonneg (sq_nonneg a) hb, sq_nonneg (a*b)]

theorem noise_cost (hd : Width δ) (m : ℕ) (z : ℝ) :
    ∑ i, len ((noiseConversion m).T i) * pairBudget δ z i ≤ balanceCost * balancedScale δ z m := by
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have h := conversion_sum (noiseConversion m) (by norm_num) (by positivity) (inv_scale_ratio hd)
  unfold pairBudget
  simp only [← mul_assoc _ _ (8*90^3*(1+√z/scale δ (m/2))),← Finset.sum_mul]
  apply (mul_le_mul_of_nonneg_right h (by positivity : (0:ℝ) ≤ 8*90^3*(1+√z/scale δ (m/2)))).trans
  unfold balanceCost balancedScale
  have hh : 0 < (1+√z/scale δ (m/2))/qScale δ m := by positivity
  simp only [div_eq_mul_inv] at hh ⊢
  linarith only [hh]

end Img.Proofs
