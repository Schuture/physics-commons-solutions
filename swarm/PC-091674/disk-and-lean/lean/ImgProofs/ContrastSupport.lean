import ImgDefs.SlitLU
import ImgProofs.ArcMean
import ImgProofs.LineSource

noncomputable section
namespace Img.Proofs
open Real Matrix MeasureTheory
variable {m n a b : ℕ}

theorem c_weight (j : ℕ) (z : ℝ) :
    chebC j z = (if j=0 then 1 else √2)*chebT j z := by
  by_cases h : j=0 <;> simp [h,chebC,cheb_zero]

theorem arc_TT (hne : a ≠ b) :
    arcMean (fun z => chebT a z * chebT b z) = 0 := by
  have he : arcMean (fun z => chebC a z * chebC b z) = 0 := by
    rcases lt_or_gt_of_ne hne with h|h
    · exact arc_ortho_lt h
    · simp_rw [mul_comm (chebC a _)]
      exact arc_ortho_lt h
  simp_rw [c_weight,mul_mul_mul_comm (if a=0 then (1:ℝ) else √2) _ (if b=0 then 1 else √2),
    arc_mul] at he
  exact (mul_eq_zero.mp he).resolve_left (by split_ifs <;> positivity)

theorem triple_vanish (hab : a ≤ b) (hs : a+b ≠ m) (hd : b-a ≠ m) :
    arcMean (fun z => chebC a z * chebC b z * chebT m z) = 0 := by
  let K := (if a=0 then (1:ℝ) else √2)*(if b=0 then 1 else √2)/2
  have he (z : ℝ) : chebC a z * chebC b z * chebT m z =
      K*(chebT (a+b) z * chebT m z + chebT (b-a) z * chebT m z) := by
    rw [← add_mul,←cheb_product _ _ hab,c_weight,c_weight]
    unfold K
    ring
  simp only [he,arc_mul]
  have hp (j : ℕ) : Continuous (fun z => chebT j z * chebT m z) :=
    (cheb_cont _).mul (cheb_cont _)
  rw [arc_add (hp _) (hp _),arc_TT hs,arc_TT hd,add_zero,mul_zero]

theorem contrast_support (n m : ℕ) : supportH m (contrastH n m) := by
  constructor
  · intro i j
    let f := fun z => chebC i z * chebC j z * chebT m z
    have hf : Continuous f := ((chebC_cont _).mul (chebC_cont _)).mul (cheb_cont _)
    change |arcMean f| ≤ 3
    have hu (z : ℝ) : |f z| ≤ 3 := by
      unfold f; rw [abs_mul,abs_mul]
      exact (mul_le_mul (mul_le_mul (chebC_abs i z) (chebC_abs j z) (abs_nonneg _)
        (by norm_num)) (cheb_abs m z) (abs_nonneg _) (by norm_num)).trans (by norm_num)
    rw [abs_le]
    simpa only [arc_const] using And.intro
      (arc_mono (continuous_const (y:=(-3:ℝ))) hf (fun u => (abs_le.mp (hu u.val)).1))
      (arc_mono hf (continuous_const (y:=(3:ℝ))) (fun u => (abs_le.mp (hu u.val)).2))
  · intro i j he
    by_contra h
    apply he
    change arcMean (fun z => chebC i z * chebC j z * chebT m z) = _
    rcases le_total i.val j.val with hij|hij
    · exact triple_vanish hij (by omega) (by omega)
    · simp_rw [mul_comm (chebC i _) (chebC j _)]
      exact triple_vanish hij (by omega) (by omega)

theorem tilt_mean (m : ℕ) (s : Bool) {f : ℝ → ℝ} (hf : Continuous f) :
    (∫ u, f u.val ∂arcMeasure m s) =
      arcMean (fun z => (1+(if s then 1 else -1)*chebT m z/2)*f z) := by
  have ht : Continuous (fun z => (1+(if s then 1 else -1)*chebT m z/2)*f z) :=
    (continuous_const.add ((continuous_const.mul (cheb_cont m)).div_const _)).mul hf
  rw [arc_integral _ _ hf,arc_mean ht,arc,← intervalIntegral.integral_div]
  apply intervalIntegral.integral_congr
  intro θ hθ
  rw [Set.uIcc_of_le pi_pos.le] at hθ
  simp only [tilt,cheb_angle m hθ,div_mul_eq_mul_div]

theorem contrast_matrix (n m : ℕ) :
    tiltGram n m true - tiltGram n m false = contrastH n m := by
  ext i j
  have hf : Continuous (fun z => chebC i z * chebC j z) := (chebC_cont _).mul (chebC_cont _)
  have hh (s : Bool) : Continuous (fun z =>
      (1+(if s then 1 else -1)*chebT m z/2)*(chebC i z * chebC j z)) :=
    (continuous_const.add ((continuous_const.mul (cheb_cont _)).div_const _)).mul hf
  rw [Matrix.sub_apply,tiltGram,tiltGram,contrastH]
  rw [Matrix.of_apply,Matrix.of_apply,Matrix.of_apply,tilt_mean m true hf,tilt_mean m false hf]
  unfold arcMean
  rw [← integral_sub (arc_int (hh true)) (arc_int (hh false))]
  congr 1
  ext u
  simp
  ring

end Img.Proofs
