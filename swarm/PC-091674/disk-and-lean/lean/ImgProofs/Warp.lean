import ImgProofs.LegendreState
import ImgProofs.Binomial
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Calculus.MeanValue

noncomputable section
namespace Img.Proofs
open Real
variable {q u x y δ τ : ℝ} {m : ℕ}

theorem angle_range (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    0 < angle δ τ m ∧ angle δ τ m ≤ 1/4 := by
  obtain ⟨hh,hr⟩ := step_range hm ht
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hd' := hd.1
  unfold angle
  exact ⟨by positivity, by nlinarith [hd.2]⟩

theorem small_sine (hx : 0 ≤ x) (hx' : x ≤ 1/4) :
    x - x^3/5 ≤ sin x ∧ 5*x/6 ≤ sin x := by
  have h1 := abs_le.mp (sin_bound (x := x) (by rw [abs_of_nonneg hx]; linarith))
  rw [abs_of_nonneg hx] at h1
  have h2 := pow_le_pow_of_le_one hx (by linarith) (by decide : (3:ℕ) ≤ 5)
  have h3 : x^3 ≤ x/16 := by
    nlinarith [mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hx hx' 2) hx]
  constructor <;> linarith [show 0 ≤ x^3 by positivity]

theorem small_sinc (h : |x| ≤ 1/4) : 1 - x^2/5 ≤ sinc x := by
  have h0 : sinc |x| = sinc x := by rcases le_total x 0 with he|he <;> simp [abs_of_nonpos,abs_of_nonneg,he]
  by_cases hx : x = 0
  · simp [hx]
  have hp := abs_pos.mpr hx
  rw [← h0,sinc_of_ne_zero hp.ne',le_div_iff₀ hp,← sq_abs]
  linarith only [(small_sine hp.le h).1]

theorem warp_control_nonneg (hq : 0 < q) (hq' : q ≤ 1/4) (hu : 0 ≤ u) (hu' : u ≤ 1) :
    |warp q u - u| ≤ (3*q^2/5) * (1-u) := by
  obtain ⟨hs,hs'⟩ := small_sine hq.le hq'
  have hsin : 0 < sin q := by linarith
  let f (t : ℝ) := sin (q*t) - sin q * t
  let g (t : ℝ) := cos (q*t)*q - sin q
  have hd (t : ℝ) (_ : t ∈ Set.Icc (0:ℝ) 1) :
      HasDerivWithinAt f (g t) (Set.Icc (0:ℝ) 1) t := by
    have h := hasDerivAt_id' t
    have h1 := ((h.const_mul q).sin).sub (h.const_mul (sin q))
    simpa [f,g] using! h1.hasDerivWithinAt (s := Set.Icc (0:ℝ) 1)
  have hg (t : ℝ) (ht : t ∈ Set.Icc (0:ℝ) 1) : ‖g t‖ ≤ q^3/2 := by
    have h1 : 0 ≤ q*t := mul_nonneg hq.le ht.1
    have h2 : q*t ≤ q := mul_le_of_le_one_right hq.le ht.2
    unfold g
    rw [Real.norm_eq_abs,abs_le]
    constructor
    · nlinarith only [sin_le hq.le, mul_le_mul_of_nonneg_right
        (one_sub_sq_div_two_le_cos (x := q*t)) hq.le,
        mul_le_mul_of_nonneg_right (pow_le_pow_left₀ h1 h2 2) hq.le]
    · nlinarith only [hs,mul_le_mul_of_nonneg_right (cos_le_one (q*t)) hq.le,
        show 0 ≤ q^3 by positivity]
  have h := (convex_Icc (0:ℝ) 1).norm_image_sub_le_of_norm_hasDerivWithin_le hd hg
    (show (1:ℝ) ∈ Set.Icc (0:ℝ) 1 by simp) (show u ∈ Set.Icc (0:ℝ) 1 from ⟨hu,hu'⟩)
  rw [show f 1 = 0 by simp [f],sub_zero,Real.norm_eq_abs,Real.norm_eq_abs,
    abs_of_nonpos (sub_nonpos.mpr hu'),neg_sub] at h
  rw [warp, div_sub' hsin.ne',abs_div,abs_of_pos hsin,div_le_iff₀ hsin]
  exact h.trans (by
    nlinarith only [mul_le_mul_of_nonneg_left hs' (show 0 ≤ q^2 * (1-u) from mul_nonneg (sq_nonneg _) (sub_nonneg.mpr hu'))])

theorem warp_control (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) :
    |warp q u - u| ≤ (3*q^2/5) * (1-|u|) := by
  rcases le_total 0 u with h|h
  · rw [abs_of_nonneg h] at hu ⊢
    exact warp_control_nonneg hq hq' h hu
  · rw [abs_of_nonpos h] at hu ⊢
    have h0 := warp_control_nonneg hq hq' (neg_nonneg.mpr h) hu
    rw [show warp q (-u) - -u = -(warp q u - u) by simp [warp,neg_div]; ring,abs_neg] at h0
    exact h0

theorem warp_unit (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) :
    |warp q u| ≤ 1 := by
  have h1 := warp_control hq hq' hu
  have h2 : 3*q^2/5 ≤ 1 := by nlinarith
  linarith [abs_sub_abs_le_abs_sub (warp q u) u,
    mul_le_mul_of_nonneg_right h2 (sub_nonneg.mpr hu)]

theorem arc_control {c : ℝ} (hc : 0 ≤ c) (hx : |x| ≤ 1) (hy : |y| ≤ 1)
    (h : |y-x| ≤ c*(1-|x|)) :
    |sqrt (1-y^2) - sqrt (1-x^2)| ≤ c := by
  let s := sqrt (1-x^2)
  let t := sqrt (1-y^2)
  have hs : 0 ≤ s := sqrt_nonneg _
  have ht : 0 ≤ t := sqrt_nonneg _
  have hs2 : s^2 = 1-x^2 := sq_sqrt (unit_gap hx)
  have ht2 : t^2 = 1-y^2 := sq_sqrt (unit_gap hy)
  have hs1 : s ≤ 1 := by nlinarith
  change |t-s| ≤ c
  rcases eq_or_lt_of_le (add_nonneg ht hs) with he|he
  · rw [show t-s = 0 by linarith,abs_zero]
    exact hc
  apply le_of_mul_le_mul_right _ he
  calc
    _ = |y-x| * |y+x| := by
      rw [← abs_of_nonneg he.le,← abs_mul,← abs_mul,show (t-s)*(t+s) = -((y-x)*(y+x)) by
        nlinarith,abs_neg]
    _ ≤ c*(1-|x|)*(1+|x|) := mul_le_mul h
      ((abs_add_le y x).trans (by linarith)) (abs_nonneg _) (mul_nonneg hc (sub_nonneg.mpr hx))
    _ ≤ _ := by
      rw [mul_assoc]
      apply mul_le_mul_of_nonneg_left _ hc
      nlinarith only [hs2,sq_abs x,mul_le_of_le_one_right hs hs1,ht]

theorem warp_arc (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) :
    ‖arcPoint (warp q u) - arcPoint u‖ ≤ q^2 := by
  have hr := warp_control hq hq' hu
  have hc : 0 ≤ 3*q^2/5 := by positivity
  have h1 := hr.trans (mul_le_of_le_one_right hc (by linarith [abs_nonneg u]))
  have h2 := arc_control hc hu (warp_unit hq hq' hu) hr
  apply le_of_sq_le_sq _ (sq_nonneg _)
  rw [Complex.sq_norm,Complex.normSq_apply,Complex.sub_re,Complex.sub_im]
  simp only [arcPoint]
  have h3 := pow_le_pow_left₀ (abs_nonneg _) h1 2
  have h4 := pow_le_pow_left₀ (abs_nonneg _) h2 2
  rw [sq_abs] at h3 h4
  nlinarith only [h3,h4,sq_nonneg (q^2)]

theorem aperture_error (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) :
    |aperture q u - 1| ≤ q^2 := by
  have h : |q*u/2| ≤ q := by
    rw [abs_div,abs_mul,abs_of_pos hq,abs_of_pos (by norm_num : (0:ℝ) < 2)]
    nlinarith
  have h1 := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at h1
  have h2 := small_sinc (h.trans hq')
  have h3 := pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one (q*u/2)) 2
  rw [sq_abs] at h3
  rw [aperture,abs_le]
  constructor <;> nlinarith [sq_nonneg (sinc (q*u/2)-1)]

end Img.Proofs
