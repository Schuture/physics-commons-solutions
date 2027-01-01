import ImgDefs.Legendre

noncomputable section
namespace Img.Proofs
open Real
variable {x y : ℝ}

theorem unit_gap (hx : |x| ≤ 1) : 0 ≤ 1 - x^2 := by
  nlinarith [sq_abs x, abs_nonneg x]

theorem arc_norm (hx : |x| ≤ 1) : ‖arcPoint x‖ = 1 := by
  rw [Complex.norm_def, Complex.normSq_apply]
  simp only [arcPoint,Real.mul_self_sqrt (unit_gap hx), ← sq]
  rw [add_sub_cancel,Real.sqrt_one]

theorem damp_norm (n : ℕ) (z : ℂ) : ‖damp n z‖ ≤ ‖z‖ := by
  have h1 : (n:ℝ)/((n:ℝ)+1) ≤ 1 := (div_le_one (by positivity)).mpr (by linarith)
  have h2 := pow_le_pow_left₀ (by positivity) h1 2
  apply le_of_sq_le_sq _ (norm_nonneg _)
  rw [Complex.sq_norm,Complex.sq_norm,Complex.normSq_apply,Complex.normSq_apply]
  simp only [damp]
  nlinarith only [mul_le_mul_of_nonneg_right h2 (sq_nonneg z.im)]

theorem leg_state_bound (hx : |x| ≤ 1) (n : ℕ) : ‖legState x n‖ ≤ 1 := by
  induction n with
  | zero => simp [legState]
  | succ n ih =>
    rw [legState,norm_mul,arc_norm hx,one_mul]
    exact (damp_norm n _).trans ih

theorem leg_state_lip (hx : |x| ≤ 1) (hy : |y| ≤ 1) (n : ℕ) :
    ‖legState y n - legState x n‖ ≤ n * ‖arcPoint y - arcPoint x‖ := by
  induction n with
  | zero => simp [legState]
  | succ n ih =>
    let a := damp n (legState x n)
    let b := damp n (legState y n)
    have ha : ‖a‖ ≤ 1 := (damp_norm n _).trans (leg_state_bound hx _)
    have he : b-a = damp n (legState y n - legState x n) := by
      apply Complex.ext <;> simp [a,b,damp,mul_sub]
    have hb : ‖b-a‖ ≤ n * ‖arcPoint y - arcPoint x‖ := by
      rw [he]
      exact (damp_norm n _).trans ih
    change ‖arcPoint y * b - arcPoint x * a‖ ≤ _
    rw [show arcPoint y * b - arcPoint x * a =
      arcPoint y * (b-a) + (arcPoint y - arcPoint x)*a by ring]
    apply (norm_add_le _ _).trans
    rw [norm_mul,norm_mul,arc_norm hy,one_mul,Nat.cast_succ]
    linarith [mul_le_mul_of_nonneg_left ha (norm_nonneg (arcPoint y-arcPoint x))]

theorem leg_state_step (hx : |x| ≤ 1) (n : ℕ) :
    x * (legState x (n+1)).re + Real.sqrt (1-x^2)*(legState x (n+1)).im =
      (legState x n).re := by
  rw [legState,Complex.mul_re,Complex.mul_im]
  simp only [arcPoint,damp]
  nlinarith only [congrArg (fun t : ℝ => t * (legState x n).re) (Real.sq_sqrt (unit_gap hx))]

theorem leg_state_re (hx : |x| ≤ 1) (n : ℕ) :
    (legState x n).re = legendre n x := by
  induction n using Nat.twoStepInduction with
  | zero => simp [legState,legendre]
  | one => simp [legState,legendre,arcPoint,damp]
  | more n h0 h1 =>
    rw [legendre]
    dsimp only
    rw [← h0,← h1,legState,Complex.mul_re]
    simp only [arcPoint,damp,Nat.cast_succ]
    rw [show ((n:ℝ)+1)+1=n+2 by ring]
    field_simp
    nlinarith only [congrArg (fun t : ℝ => (n+1)*t) (leg_state_step hx n)]

theorem legendre_abs (hx : |x| ≤ 1) (n : ℕ) : |legendre n x| ≤ 1 := by
  rw [← leg_state_re hx]
  exact (Complex.abs_re_le_norm _).trans (leg_state_bound hx _)

theorem legendre_lip (hx : |x| ≤ 1) (hy : |y| ≤ 1) (n : ℕ) :
    |legendre n y - legendre n x| ≤ n * ‖arcPoint y - arcPoint x‖ := by
  rw [← leg_state_re hx, ← leg_state_re hy, ← Complex.sub_re]
  exact (Complex.abs_re_le_norm _).trans (leg_state_lip hx hy _)

end Img.Proofs
