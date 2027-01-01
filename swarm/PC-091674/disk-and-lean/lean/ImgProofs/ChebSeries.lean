import ImgDefs.Chebyshev
import ImgProofs.Angles

noncomputable section
namespace Img.Proofs
open Real

theorem centralH_zero : centralH 0 = 1 := by norm_num [centralH,Nat.centralBinom]
theorem centralH_pos (n : ℕ) : 0 < centralH n :=
  div_pos (by exact_mod_cast Nat.centralBinom_pos n) (by positivity)

theorem centralH_rec (n : ℕ) :
    2*((n:ℝ)+1)*centralH (n+1) = (2*(n:ℝ)+1)*centralH n := by
  have h : ((n:ℝ)+1) * (Nat.centralBinom (n+1):ℝ) =
      2 * (2*(n:ℝ)+1) * (Nat.centralBinom n:ℝ) := by
    exact_mod_cast Nat.succ_mul_centralBinom_succ n
  rw [centralH,centralH,pow_succ]
  field_simp
  linarith

theorem centralH_step (n : ℕ) :
    centralH (n+1) = (2*n+1:ℝ)*centralH n / (2*(n+1:ℝ)) := by
  rw [← centralH_rec,mul_div_cancel_left₀ _ (by positivity)]

theorem centralH_sq (n : ℕ) : ((n:ℝ)+1)*(centralH n)^2 ≤ 1 := by
  induction n with
  | zero => simp [centralH_zero]
  | succ n ih =>
    rw [centralH_step,Nat.cast_succ,div_pow,← mul_div_assoc,div_le_iff₀ (by positivity)]
    have hp : ((n:ℝ)+1+1)*(2*n+1:ℝ)^2 ≤ (2*(n+1:ℝ))^2*(n+1:ℝ) := by
      nlinarith [Nat.cast_nonneg (α:=ℝ) n]
    linarith only [mul_le_mul_of_nonneg_right hp (sq_nonneg (centralH n)),
      mul_le_mul_of_nonneg_left ih (sq_nonneg (2*(n+1:ℝ)))]

theorem series_mul (n i : ℕ) (θ : ℝ) :
    2*cos θ*seriesWave n i θ =
      seriesWave (n+1) i θ + seriesWave (n+1) (i+1) θ := by
  unfold seriesWave
  push_cast
  rw [show ((n:ℝ)+1-2*i)*θ = (n-2*(i:ℝ))*θ+θ by ring,
      show ((n:ℝ)+1-2*(i+1))*θ = (n-2*(i:ℝ))*θ-θ by ring,cos_add,cos_sub]
  ring

theorem inner_coeff (n i : ℕ) (hi : i ≤ n) :
    2*(n+2:ℝ)*seriesCoeff (n+2) (i+1) =
      (2*n+3:ℝ)*(seriesCoeff (n+1) (i+1) + seriesCoeff (n+1) i) -
      2*(n+1:ℝ)*seriesCoeff n i := by
  rw [seriesCoeff,seriesCoeff,seriesCoeff,seriesCoeff,
    show n+2-(i+1) = (n-i)+1 by omega,
    show n+1-(i+1) = n-i by omega,show n+1-i=n-i+1 by omega,
    centralH_step i,centralH_step (n-i)]
  field_simp
  push_cast [Nat.cast_sub hi]
  ring

theorem end_coeff (n : ℕ) : 2*(n+2:ℝ)*centralH (n+2) = (2*n+3:ℝ)*centralH (n+1) := by
  have h := centralH_rec (n+1)
  push_cast at h
  linarith

theorem series_recurrence (n : ℕ) (θ : ℝ) :
    2*(n+2:ℝ)*legSeries (n+2) θ =
      (2*n+3:ℝ)*(2*cos θ*legSeries (n+1) θ) - 2*(n+1:ℝ)*legSeries n θ := by
  let v (i) := seriesCoeff (n+2) i * seriesWave (n+2) i θ
  let a (i) := seriesCoeff (n+1) i * seriesWave (n+2) i θ
  let b (i) := seriesCoeff (n+1) i * seriesWave (n+2) (i+1) θ
  have hv : legSeries (n+2) θ = (∑ i ∈ Finset.range (n+1), v (i+1)) + v 0 + v (n+2) := by
    rw [legSeries,Finset.sum_range_succ,Finset.sum_range_succ' _ (n+1)]
  have hw : 2*cos θ*legSeries (n+1) θ =
      ((∑ i ∈ Finset.range (n+1), a (i+1)) + a 0) +
      ((∑ i ∈ Finset.range (n+1), b i) + b (n+1)) := by
    rw [← Finset.sum_range_succ' a, ← Finset.sum_range_succ b,← Finset.sum_add_distrib,
      legSeries,Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    unfold a b
    rw [mul_left_comm, series_mul,mul_add]
  have h0 : 2*(n+2:ℝ)*v 0 = (2*n+3:ℝ)*a 0 := by
    simp only [v,a,seriesCoeff,Nat.sub_zero,centralH_zero,one_mul,← mul_assoc,end_coeff]
  have h1 : 2*(n+2:ℝ)*v (n+2) = (2*n+3:ℝ)*b (n+1) := by
    simp only [v,b,seriesCoeff,Nat.sub_self,centralH_zero,mul_one,← mul_assoc,end_coeff]
  have h2 : 2*(n+2:ℝ)*(∑ i ∈ Finset.range (n+1), v (i+1)) =
      (2*n+3:ℝ)*((∑ i ∈ Finset.range (n+1), a (i+1)) + ∑ i ∈ Finset.range (n+1), b i) -
      2*(n+1:ℝ)*legSeries n θ := by
    rw [← Finset.sum_add_distrib,legSeries,Finset.mul_sum,Finset.mul_sum,
      Finset.mul_sum,← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i hi => ?_
    have he : seriesWave n i θ = seriesWave (n+2) (i+1) θ := by
      unfold seriesWave
      push_cast
      ring_nf
    unfold a b v
    rw [← mul_assoc,inner_coeff n i (Nat.le_of_lt_succ (Finset.mem_range.mp hi)),he]
    ring
  rw [hv,hw]
  linarith only [h0,h1,h2]

theorem legendre_series (n : ℕ) (θ : ℝ) : legendre n (cos θ) = legSeries n θ := by
  induction n using Nat.twoStepInduction with
  | zero => simp [legendre,legSeries,seriesCoeff,seriesWave,centralH_zero]
  | one =>
    have h : centralH 1 = 1/2 := by norm_num [centralH,Nat.centralBinom,Nat.choose]
    simp [legendre,legSeries,Finset.sum_range_succ,seriesCoeff,seriesWave,h,centralH_zero]
    ring_nf
    rw [cos_neg]
    ring
  | more n h0 h1 =>
    rw [legendre]
    dsimp only
    rw [h0,h1,div_eq_iff (by positivity)]
    linarith only [series_recurrence n θ]

end Img.Proofs
