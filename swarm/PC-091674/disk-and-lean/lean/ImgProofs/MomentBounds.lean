import ImgProofs.MomentSteps

noncomputable section
namespace Img.Proofs
open Real
variable {M : Moments} {s c t : ℝ} {i l : ℕ}

def rootS (c : ℝ) (i : ℕ) := √(scale c i)
def scaledX (M : Moments) (c : ℝ) (i l : ℕ) :=
  (2^l * M i l * rootS c l) / (2^i * M i i * rootS c i)

theorem root_pos (hc : 0 < c) (i : ℕ) : 0 < rootS c i := sqrt_pos.mpr (scale_pos hc i)
theorem root_sq (hc : 0 < c) (i : ℕ) : rootS c i ^ 2 = scale c i := sq_sqrt (scale_pos hc i).le

theorem root_two (hc : 0 < c) (l : ℕ) :
    rootS c (l+2) = rootS c l * c / (4 * √((l+1:ℝ)*(l+2:ℝ))) := by
  have := root_pos hc (l+2)
  have := root_pos hc l
  apply (sq_eq_sq₀ (by positivity) (by positivity)).mp
  rw [root_sq hc,div_pow,mul_pow,root_sq hc,mul_pow,sq_sqrt (by positivity),
    scale_rec _ (l+1),scale_rec]
  push_cast
  field_simp
  ring

theorem x_diag (H : MomentRows M s) (hc : 0 < c) (i : ℕ) : scaledX M c i i = 1 := by
  have := H.pos i
  have := root_pos hc i
  exact div_self (by positivity : (2:ℝ)^i*M i i*rootS c i ≠ 0)

theorem x_support (H : MomentRows M s) (h : scaledX M c i l ≠ 0) :
    i ≤ l ∧ i%2=l%2 :=
  H.support _ _ (by intro h'; simp [scaledX,h'] at h)

theorem x_step (H : MomentRows M s) (hc : 0 < c) (h : i ≤ l) :
    scaledX M c i (l+2) = scaledX M c i l *
      (c * √((l+1:ℝ)*(l+2:ℝ)) / (((l:ℝ)+2-i)*(l+2+i+s:ℝ))) := by
  have h₁ : (i:ℝ) ≤ l := by exact_mod_cast h
  have h₂ : 0 < (l:ℝ)+2-i := by linarith
  have := H.nonneg
  have := H.pos i
  have := root_pos hc i
  have hr := H.step h
  rw [scaledX,scaledX,root_two hc,pow_add]
  field_simp
  rw [sq_sqrt (by positivity)]
  linear_combination 4*rootS c l*hr

def smallStep (s c t : ℝ) :=
  ∀ l : ℕ, c*√((l+1:ℝ)*(l+2:ℝ)) ≤ t*(4*l+4+2*s:ℝ)

theorem leg_step (hd : Width c) : smallStep 1 c (1/16) := by
  intro l
  have he : √((l+1:ℝ)*(l+2:ℝ)) ≤ l+3/2 := by
    rw [sqrt_le_iff]
    constructor <;> nlinarith
  apply (mul_le_mul hd.2 he (by positivity) (by norm_num)).trans
  linarith

theorem cheb_step (hc : 0 ≤ c) (ht : 4*c ≤ 11*t) : smallStep 0 c t := by
  intro l
  have he : √((l+1:ℝ)*(l+2:ℝ)) ≤ (16/11)*(l+1:ℝ) := by
    rw [sqrt_le_iff]
    constructor <;> nlinarith
  apply (mul_le_mul_of_nonneg_left he hc).trans
  linarith only [mul_le_mul_of_nonneg_right ht (show (0:ℝ) ≤ l+1 by positivity)]

theorem x_bound (H : MomentRows M s) (hc : 0 < c) (ht : 0 ≤ t) (hb : smallStep s c t)
    (i r : ℕ) : |scaledX M c i (i+2*r)| ≤ t^r := by
  induction r with
  | zero => simp [x_diag H hc]
  | succ r ih =>
    let l := i+2*r
    have h : i ≤ l := by unfold l; omega
    have h₁ : (i:ℝ) ≤ l := by exact_mod_cast h
    have h₂ : 0 < (l:ℝ)+2-i := by linarith
    have := H.nonneg
    rw [show i+2*r.succ = l+2 by unfold l; omega,x_step H hc h,pow_succ,abs_mul,
      abs_of_pos (by positivity : 0 < c * √((l+1:ℝ)*(l+2:ℝ)) / (((l:ℝ)+2-i)*(l+2+i+s:ℝ)))]
    apply mul_le_mul ih _ (by positivity) (by positivity)
    rw [div_le_iff₀ (by positivity)]
    refine (hb l).trans (mul_le_mul_of_nonneg_left ?_ ht)
    nlinarith only [mul_nonneg (sub_nonneg.mpr h₁) (show 0 ≤ (l:ℝ)+i+s by positivity)]

end Img.Proofs
