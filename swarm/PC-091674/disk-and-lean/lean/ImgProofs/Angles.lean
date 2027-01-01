import ImgDefs.Angles

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m j : ℕ} {f g : ℝ → ℝ}

theorem tilt_pos (m : ℕ) (b : Bool) (θ : ℝ) : 0 < tilt m b θ := by
  apply div_pos _ Real.pi_pos
  split <;> linarith [abs_le.mp (abs_cos_le_one (m*θ))]

theorem tilt_cont (m : ℕ) (b : Bool) : Continuous (tilt m b) := by unfold tilt; fun_prop

theorem cos_integral (hm : 0 < m) : ∫ θ in (0:ℝ)..π, cos (m*θ) = 0 := by
  rw [intervalIntegral.integral_comp_mul_left cos (by positivity : (m:ℝ) ≠ 0),
    integral_cos, sin_nat_mul_pi, mul_zero, sin_zero, sub_zero, smul_zero]

theorem tilt_mass (hm : 0 < m) (b : Bool) : ∫ θ in (0:ℝ)..π, tilt m b θ = 1 := by
  have hh : Continuous (fun θ : ℝ => (if b then 1 else -1) * cos (m*θ) / 2) := by fun_prop
  unfold tilt
  rw [intervalIntegral.integral_div,
    intervalIntegral.integral_add intervalIntegrable_const (hh.intervalIntegrable _ _),
    intervalIntegral.integral_div, intervalIntegral.integral_const_mul, cos_integral hm,
    intervalIntegral.integral_const, smul_eq_mul]
  field_simp
  ring

theorem tilt_diff (m : ℕ) (θ : ℝ) :
    tilt m true θ - tilt m false θ = cos (m*θ)/π := by
  simp only [tilt, ite_true, Bool.false_eq_true, ite_false]
  ring

theorem tilt_diff_bound (m : ℕ) (θ : ℝ) : |tilt m true θ - tilt m false θ| ≤ 1/π := by
  rw [tilt_diff, abs_div, abs_of_pos Real.pi_pos]
  exact div_le_div_of_nonneg_right (abs_cos_le_one _) Real.pi_pos.le

theorem arc_contrast (m : ℕ) (hf : Continuous f) :
    arc m true f - arc m false f = cosineMoment m (fun θ => f (cos θ)) := by
  have hi (b) : IntervalIntegrable (fun θ => tilt m b θ * f (cos θ)) volume 0 π :=
    ((tilt_cont _ _).mul (hf.comp continuous_cos)).intervalIntegrable _ _
  rw [arc, arc, ← intervalIntegral.integral_sub (hi true) (hi false), cosineMoment,
    ← intervalIntegral.integral_div]
  congr 1
  funext θ
  rw [← sub_mul, tilt_diff, div_mul_eq_mul_div]

theorem cosine_one (hm : 0 < m) : cosineMoment m (fun _ => 1) = 0 := by
  simp only [cosineMoment, mul_one, cos_integral hm, zero_div]

theorem cosine_const (m : ℕ) (a : ℝ) (f : ℝ → ℝ) :
    cosineMoment m (fun θ => a*f θ) = a * cosineMoment m f := by
  unfold cosineMoment
  simp_rw [mul_left_comm (cos _) a]
  rw [intervalIntegral.integral_const_mul, mul_div_assoc]

theorem cos_ii (m : ℕ) (hf : Continuous f) :
    IntervalIntegrable (fun θ => cos (m*θ) * f θ) volume 0 π :=
  (show Continuous (fun θ => cos (m*θ) * f θ) by fun_prop).intervalIntegrable _ _

theorem cosine_lin (m : ℕ) (a b c : ℝ) (hf : Continuous f) (hg : Continuous g) :
    cosineMoment m (fun θ => (a*f θ - b*g θ)/c) =
      (a*cosineMoment m f - b*cosineMoment m g)/c := by
  unfold cosineMoment
  simp only [← mul_div_assoc, mul_sub, mul_left_comm (cos _) a, mul_left_comm (cos _) b]
  rw [intervalIntegral.integral_div, intervalIntegral.integral_sub
    ((cos_ii m hf).const_mul _) ((cos_ii m hg).const_mul _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
  ring

theorem cosine_shift (hm : 0 < m) (hf : Continuous f) :
    cosineMoment m (fun θ => cos θ * f θ) =
      (cosineMoment (m+1) f + cosineMoment (m-1) f)/2 := by
  have he (θ : ℝ) : cos (m*θ) * (cos θ * f θ) =
      (cos (↑(m+1)*θ)*f θ + cos (↑(m-1)*θ)*f θ) / 2 := by
    rw [Nat.cast_succ, Nat.cast_sub hm, Nat.cast_one, add_mul, sub_mul, one_mul,
      cos_add, cos_sub]
    ring
  simp only [cosineMoment, he]
  rw [intervalIntegral.integral_div, intervalIntegral.integral_add
    (cos_ii (m+1) hf) (cos_ii (m-1) hf)]
  ring

theorem monomial_zero (hj : j < m) :
    cosineMoment m (fun θ => cos θ ^ j) = 0 := by
  induction j generalizing m with
  | zero => simpa only [pow_zero] using cosine_one hj
  | succ j ih =>
    simp only [pow_succ' _ j]
    rw [cosine_shift (by omega) (by fun_prop), ih (by omega), ih (by omega)]
    norm_num

theorem arc_cancel (hj : j < m) :
    arc m true (fun u => u^j) = arc m false (fun u => u^j) := by
  apply sub_eq_zero.mp
  rw [arc_contrast m (by fun_prop), monomial_zero hj]

theorem leg_cont (j : ℕ) : Continuous (legendre j) := by
  induction j using Nat.twoStepInduction with
  | zero => rw [legendre]; fun_prop
  | one => rw [legendre]; fun_prop
  | more j h₁ h₂ => rw [legendre]; fun_prop

theorem radial_cont (j : ℕ) : Continuous (radialLeg j) := (leg_cont j).comp continuous_cos

theorem leg_rec (j m : ℕ) (hm : 0 < m) :
    cosineMoment m (radialLeg (j+2)) =
      ((2*(j:ℝ)+3)*((cosineMoment (m+1) (radialLeg (j+1)) +
        cosineMoment (m-1) (radialLeg (j+1)))/2) -
        ((j:ℝ)+1)*cosineMoment m (radialLeg j))/((j:ℝ)+2) := by
  rw [← cosine_shift hm (radial_cont _)]
  exact cosine_lin m _ _ _ (continuous_cos.mul (radial_cont (j+1))) (radial_cont j)

theorem leg_zero (hj : j < m) : cosineMoment m (radialLeg j) = 0 := by
  induction j using Nat.twoStepInduction generalizing m with
  | zero => exact cosine_one hj
  | one =>
    have h := cosine_shift (show 0 < m by omega) (f := fun _ => 1) continuous_const
    rw [cosine_one (by omega : 0 < m+1), cosine_one (by omega : 0 < m-1)] at h
    rw [show radialLeg 1 = (fun θ => cos θ) from rfl]
    simpa [radialLeg, legendre] using h
  | more j h₁ h₂ =>
    rw [leg_rec j _ (by omega), h₂ (by omega), h₂ (by omega), h₁ (by omega)]
    ring

theorem leg_top (m : ℕ) :
    cosineMoment m (radialLeg m) = (Nat.centralBinom m : ℝ) / 4^m := by
  induction m with
  | zero =>
    simp [radialLeg, legendre, cosineMoment, intervalIntegral.integral_const, Real.pi_ne_zero]
  | succ n ih =>
    have h : ((n:ℝ)+1) * (Nat.centralBinom (n+1) : ℝ) =
        2 * (2 * (n:ℝ) + 1) * (Nat.centralBinom n : ℝ) := by
      exact_mod_cast Nat.succ_mul_centralBinom_succ n
    have hc : cosineMoment (n+1) (radialLeg (n+1)) =
        (2*(n:ℝ)+1) * cosineMoment n (radialLeg n) / (2*((n:ℝ)+1)) := by
      cases n with
      | zero =>
        have hh := cosine_shift (show 0 < 1 by decide) (f := radialLeg 0) (radial_cont _)
        rw [leg_zero (by omega : 0 < 1+1), Nat.sub_self] at hh
        rw [show radialLeg 1 = (fun θ => cos θ) from rfl]
        simpa [radialLeg, legendre] using hh
      | succ j =>
        rw [leg_rec j _ (by omega), leg_zero (by omega : j+1 < j+1+1+1),
          leg_zero (by omega : j < j+1+1), Nat.add_sub_cancel]
        push_cast
        field_simp
        ring
    rw [hc, ih, pow_succ]
    field_simp
    linarith

theorem arc_separation (m : ℕ) :
    arc m true (legCoord m) - arc m false (legCoord m) = sep m := by
  have hf : Continuous (legCoord m) := continuous_const.mul (leg_cont _)
  rw [arc_contrast m hf]
  unfold legCoord
  rw [cosine_const, show (fun θ => legendre m (cos θ)) = radialLeg m from rfl, leg_top, sep]
  ring

end Img.Proofs
