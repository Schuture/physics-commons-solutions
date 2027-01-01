import ImgDefs.FoldEnergy
import ImgProofs.Regular

/-! Recover the weighted energy by the recurrence of its cosine coefficients.
The harmonics of the unweighted energy at lags ≥ 2 vanish by band limitation. -/
noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
open scoped Topology
variable {δ : ℝ} {p : ℝ → ℝ}

theorem fringe_bounds (hd : Width δ) :
    1/2 ≤ fringe δ ∧ fringe δ < 1 ∧ δ ≤ 1-fringe δ ∧ 1-fringe δ ≤ 2*δ := by
  have hs := sq_sqrt (show 0 ≤ 1+δ^2 by positivity)
  have hl : 1 ≤ √(1+δ^2) := one_le_sqrt.mpr (by nlinarith)
  have hδ := hd.1
  have hu := hd.2
  have h : 1-fringe δ = 2*δ*(√(1+δ^2)-δ) := by unfold fringe; nlinarith
  have h' : √(1+δ^2) ≤ 1+δ := sqrt_le_iff.mpr ⟨by positivity,by nlinarith⟩
  refine ⟨?_,?_,?_,?_⟩ <;> nlinarith

theorem fringe_root (δ : ℝ) : fringe δ ^ 2 + 1 = (2+4*δ^2)*fringe δ := by
  have hs := sq_sqrt (show 0 ≤ 1+δ^2 by positivity)
  have hh : (√(1+δ^2)+δ)^2 * fringe δ = 1 := by
    rw [fringe,← mul_pow,show (√(1+δ^2)+δ)*(√(1+δ^2)-δ)=1 by nlinarith,one_pow]
  rw [← hh,sq (fringe _),← add_mul]
  congr 1
  unfold fringe
  nlinarith

theorem fringe_int (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (n : ℕ) :
    Integrable (fun x => noiseWeight δ x * p x^2 * cos (2*n*x)) :=
  hw.mul_bdd (show Continuous (fun x : ℝ => cos (2*n*x)) by fun_prop).aestronglyMeasurable
    (ae_of_all _ fun x => show ‖cos (2*n*x)‖ ≤ 1 by rw [Real.norm_eq_abs]; exact abs_cos_le_one _)

theorem fringe_le (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (n : ℕ) :
    |fringeCost δ p n| ≤ wEnergy δ p := by
  rw [fringeCost,← Real.norm_eq_abs]
  refine (norm_integral_le_integral_norm _).trans (integral_mono (fringe_int hw _).norm hw ?_)
  intro x
  have hp := mul_nonneg (weight_nn δ x) (sq_nonneg (p x))
  dsimp only
  rw [Real.norm_eq_abs,abs_mul,abs_of_nonneg hp]
  exact mul_le_of_le_one_right hp (abs_cos_le_one _)

theorem harmonic_step (n : ℕ) (x : ℝ) :
    cos (2*((n+1:ℕ):ℝ)*x)+cos (2*((n-1+(1-n):ℕ):ℝ)*x) = (2-4*sin x^2)*cos (2*n*x) := by
  have hm : cos (2*((n-1+(1-n):ℕ):ℝ)*x) = cos (2*n*x-2*x) := by
    cases n with
    | zero => simp
    | succ n => simp; ring_nf
  have he : 2*cos (2*x) = 2-4*sin x^2 := by rw [cos_two_mul]; nlinarith [sin_sq_add_cos_sq x]
  rw [hm,Nat.cast_add,Nat.cast_one,show 2*((n:ℝ)+1)*x=2*n*x+2*x by ring,
    cos_add,cos_sub,← he]
  ring

theorem fringe_step (hd : Width δ) (hw : Integrable (fun x => noiseWeight δ x * p x^2))
    (n : ℕ) : 4*harmonicCost p n = (2+4*δ^2)*fringeCost δ p n -
      (fringeCost δ p (n+1)+fringeCost δ p (n-1+(1-n))) := by
  have hp := hd.1
  unfold harmonicCost fringeCost
  rw [← integral_add (fringe_int hw (n+1)) (fringe_int hw (n-1+(1-n))),← integral_const_mul,
    ← integral_const_mul,← integral_sub (g:=fun x => noiseWeight δ x * p x^2 * cos (2*((n+1:ℕ):ℝ)*x) + noiseWeight δ x * p x^2 * cos (2*((n-1+(1-n):ℕ):ℝ)*x)) ((fringe_int hw n).const_mul _)
      ((fringe_int hw (n+1)).add (fringe_int hw (n-1+(1-n))))]
  apply integral_congr_ae
  filter_upwards with x
  rw [← mul_add,harmonic_step,noiseWeight]
  field_simp
  ring

theorem fringe_zero (δ : ℝ) (p : ℝ → ℝ) : fringeCost δ p 0 = wEnergy δ p := by
  simp [fringeCost,wEnergy]

theorem fringe_lag (hd : Width δ) (hw : Integrable (fun x => noiseWeight δ x * p x^2))
    (hz : ∀ n ≥ 2, harmonicCost p n = 0) :
    fringeCost δ p 2 = fringe δ * fringeCost δ p 1 := by
  let W := fringeCost δ p
  let r := fringe δ
  have hr : 0 < r := lt_of_lt_of_le (by norm_num) (fringe_bounds hd).1
  have hu : r < 1 := (fringe_bounds hd).2.1
  have he (n : ℕ) : W 2-r*W 1 = r^n*(W (n+2)-r*W (n+1)) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [ih,pow_succ,mul_assoc]
      congr 1
      have h := fringe_step hd hw (n+2)
      rw [hz _ (by omega),show n+2-1+(1-(n+2))=n+1 by omega] at h
      unfold W r
      linear_combination -fringe δ*h + fringeCost δ p (n+2)*fringe_root δ
  have hle (n : ℕ) : |W 2-r*W 1| ≤ r^n*(2*wEnergy δ p) := by
    rw [he n,abs_mul,abs_of_pos (pow_pos hr _)]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply (abs_sub _ _).trans
    rw [abs_mul,abs_of_pos hr,two_mul]
    exact add_le_add (fringe_le hw _) ((mul_le_of_le_one_left (abs_nonneg _) hu.le).trans
      (fringe_le hw _))
  have ht := (tendsto_pow_atTop_nhds_zero_of_lt_one hr.le hu).mul_const (2*wEnergy δ p)
  rw [zero_mul] at ht
  exact sub_eq_zero.mp (abs_nonpos_iff.mp (ge_of_tendsto' ht hle))

theorem fringe_identity (hd : Width δ) (hw : Integrable (fun x => noiseWeight δ x * p x^2))
    (hz : ∀ n ≥ 2, harmonicCost p n = 0) :
    δ*√(1+δ^2)*wEnergy δ p = harmonicCost p 0 + 2*fringe δ*harmonicCost p 1 := by
  have he := fringe_step hd hw 0
  have hf := fringe_step hd hw 1
  norm_num [fringe_zero,fringe_lag hd hw hz] at he hf
  have hs : fringe δ + 2*δ*√(1+δ^2) = 1+2*δ^2 := by
    unfold fringe
    nlinarith [sq_sqrt (show 0 ≤ 1+δ^2 by positivity)]
  linear_combination -he/4 - fringe δ*hf/2 +
    wEnergy δ p*hs/2 + fringeCost δ p 1*fringe_root δ/2

end Img.Proofs
