import ImgProofs.PassCoordinate

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {δ : ℝ}

def color (i : ℕ) : ℂ := (-Complex.I)^(i%2)
theorem color_norm (i : ℕ) : ‖color i‖ = 1 := by simp [color,norm_pow]

theorem color_pow (l : ℕ) : (-Complex.I)^l = color l * (revSign l:ℂ) := by
  calc
    _ = (-Complex.I)^(l%2+2*(l/2)) := by rw [Nat.mod_add_div]
    _ = _ := by rw [pow_add,pow_mul,neg_sq,Complex.I_sq,color,revSign]; push_cast; rfl

def taylorPoint (δ : ℝ) (z : Point) (l : ℕ) (u : Point) :=
  color l * (↑(taylorMass δ l*z.val^l*u.val^l):ℂ)

theorem taylorPoint_sum (δ : ℝ) (z u : Point) :
    ∑' l, taylorPoint δ z l u = phaseWave (2*z.val) (δ*u.val) := by
  rw [phaseWave,Complex.exp_eq_exp_ℂ,NormedSpace.exp_eq_tsum_div]
  apply tsum_congr
  intro l
  have h : (↑(-(2*z.val)*(δ*u.val)):ℂ)*Complex.I =
      (-Complex.I)*↑(2*δ)*z.val*u.val := by push_cast; ring
  rw [h,mul_pow,mul_pow,mul_pow,color_pow,taylorPoint,taylorMass]
  push_cast
  simp only [mul_pow]
  ring

theorem taylorPoint_le (hd : Width δ) (z : Point) (l : ℕ) (u : Point) :
    ‖taylorPoint δ z l u‖ ≤ (1/2:ℝ)^l := by
  rw [taylorPoint,norm_mul,color_norm,one_mul,Complex.norm_real,Real.norm_eq_abs,abs_mul,
    abs_mul,abs_pow,abs_pow]
  exact (mul_le_of_le_one_right (by positivity) (pow_le_one₀ (abs_nonneg _) (point_abs u))).trans
    ((mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ (abs_nonneg _) (point_abs z))).trans
      (tm_le hd l))

theorem point_integral (hd : Width δ) (a : Source) (z : Point) :
    (∫ u, phaseWave (2*z.val) (δ*u.val) ∂a.val) =
      ∑' l, color l * ↑(taylorMass δ l*z.val^l*objPower a l) := by
  have := a.property
  have hi (l) : Integrable (taylorPoint δ z l) a.val :=
    (show Continuous (taylorPoint δ z l) by unfold taylorPoint; fun_prop).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  have hs : Summable (fun l => ∫ u, ‖taylorPoint δ z l u‖ ∂a.val) := by
    apply Summable.of_nonneg_of_le (fun l => integral_nonneg fun u => norm_nonneg _)
      _ (summable_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num))
    intro l
    simpa using integral_mono (hi l).norm (integrable_const ((1/2:ℝ)^l)) (taylorPoint_le hd z l)
  have he := (hasSum_integral_of_summable_integral_norm hi hs).tsum_eq
  simp only [taylorPoint_sum] at he
  rw [← he]
  apply tsum_congr
  intro l
  rw [objPower]
  simp only [taylorPoint,integral_const_mul,integral_complex_ofReal]

theorem color_moment (i l : ℕ) :
    color i * ↑(cosPowerMoment i l) = color l * ↑(cosPowerMoment i l) := by
  by_cases h : rawCheb i l = 0
  · simp [pass_moment,h]
  rw [color,color,(raw_cheb_rows.support _ _ h).2]

def passWave (x : ℕ → ℝ) (z : ℝ) (i : ℕ) := color i * ↑(x i * chebC i z)

theorem source_wave_sum (hd : Width δ) (a : Source) (z : Point) :
    ∑' i, passWave (passCoord δ a) z.val i =
      ∫ u, phaseWave (2*z.val) (δ*u.val) ∂a.val := by
  let f (l i : ℕ) := color i * ↑(taylorMass δ l*cosPowerMoment i l*objPower a l*chebC i z.val)
  have hf (i l : ℕ) (h : l < i) : f l i = 0 := by simp [f,cosPower_zero h]
  have hs : Summable (Function.uncurry f) := by
    apply triangle_sum (show (0:ℝ) ≤ 4 by norm_num) hf
    intro i l
    simp only [f,norm_mul,color_norm,one_mul,Complex.norm_real,Real.norm_eq_abs]
    apply (mul_le_mul (mul_le_mul (mul_le_mul (tm_le hd l) (cosPower_bound i l)
      (abs_nonneg _) (by positivity)) (objPower_bound a _) (abs_nonneg _) (by positivity))
      ((chebC_abs _ _).trans (by norm_num : (3:ℝ)/2 ≤ 2)) (abs_nonneg _) (by positivity)).trans_eq
    ring
  rw [point_integral hd]
  calc
    _ = ∑' i, ∑' l, f l i := by
      apply tsum_congr
      intro i
      rw [passWave,passCoord_sum hd,← tsum_mul_right,Complex.ofReal_tsum,← tsum_mul_left]
    _ = ∑' l, ∑' i, f l i := hs.tsum_comm
    _ = _ := by
      apply tsum_congr
      intro l
      rw [tsum_eq_sum (s:=Finset.range (l+1)) (fun i hi => hf i l (by simp at hi; omega)),
        ← power_cosine l z,Finset.mul_sum,Finset.sum_mul,Complex.ofReal_sum,Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      simp only [f,Complex.ofReal_mul]
      linear_combination (↑(taylorMass δ l):ℂ)*↑(objPower a l)*↑(chebC i z.val)*color_moment i l

end Img.Proofs
