import Mathlib.Analysis.Real.Pi.Bounds
import ImgProofs.ArcMean

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {δ : ℝ}
attribute [local instance] arcsine_prob

theorem weight_nn (δ x : ℝ) : 0 ≤ noiseWeight δ x := by unfold noiseWeight; positivity

theorem weight_cont (hd : Width δ) : Continuous (noiseWeight δ) :=
  (continuous_id.pow 2).div ((continuous_sin.pow 2).add continuous_const)
    (fun _ => ne_of_gt (by have := hd.1; positivity))

theorem sinc_shift (hd : Width δ) (x : ℝ) (u : Point) :
    |x * sinc (x-δ*u.val) - sin x| ≤ 2*δ := by
  have hz : |δ*u.val| ≤ δ := by
    rw [abs_mul,abs_of_pos hd.1]
    exact mul_le_of_le_one_right hd.1.le (point_abs _)
  have h₁ : |sin (x-δ*u.val)-sin x| ≤ δ := by
    apply (abs_sin_sub_sin_le _ _).trans
    rw [sub_right_comm,sub_self,zero_sub,abs_neg]
    exact hz
  have h₂ : |δ*u.val*sinc (x-δ*u.val)| ≤ δ := by
    rw [abs_mul]
    exact (mul_le_of_le_one_right (abs_nonneg _) (abs_sinc_le_one _)).trans hz
  rw [sin_sinc (x-δ*u.val)] at h₁
  exact abs_le.mpr (by constructor <;> linarith [abs_le.mp h₁,abs_le.mp h₂])

theorem shift_square (hd : Width δ) (x : ℝ) (u : Point) :
    x^2 * slitPSF δ x u.val * π ≤ 2*sin x^2 + 8*δ^2 ∧
    sin x^2 ≤ 2*(x^2 * slitPSF δ x u.val * π) + 8*δ^2 := by
  have h := pow_le_pow_left₀ (abs_nonneg _) (sinc_shift hd x u) 2
  rw [sq_abs] at h
  rw [slitPSF,mul_assoc, div_mul_cancel₀ _ pi_pos.ne']
  constructor <;> nlinarith [sq_nonneg (x*sinc (x-δ*u.val) - 2*sin x),
    sq_nonneg (2*x*sinc (x-δ*u.val)-sin x)]

theorem psf_weight (hd : Width δ) (x : ℝ) (u : Point) :
    noiseWeight δ x * slitPSF δ x u.val ≤ 8 := by
  have hp := hd.1
  have h1 : 0 ≤ x^2 * slitPSF δ x u.val :=
    mul_nonneg (sq_nonneg _) (base_pos _)
  rw [noiseWeight, div_mul_eq_mul_div,div_le_iff₀ (by positivity)]
  linarith [(shift_square hd x u).1, sq_nonneg (sin x),
    mul_le_mul_of_nonneg_left (show (1:ℝ) ≤ π by linarith [pi_gt_three]) h1]

theorem line_weight (hd : Width δ) (a : Source) (x : ℝ) :
    noiseWeight δ x * lineImage δ a x ≤ 8 := by
  have := a.property
  change noiseWeight δ x * (∫ u, slitPSF δ x u.val ∂a.val) ≤ _
  rw [← integral_const_mul]
  exact (integral_mono_of_nonneg (ae_of_all _ (fun _ =>
    mul_nonneg (weight_nn _ _) (base_pos _))) (integrable_const _) (ae_of_all _
    (psf_weight hd x))).trans_eq (by simp)

theorem small_shift (hd : Width δ) {x : ℝ} (hx : |x| ≤ 1) (u : Point) :
    1/8 ≤ sinc (x-δ*u.val) := by
  have hz : |x-δ*u.val| ≤ 5/4 := by
    apply (abs_sub _ _).trans
    rw [abs_mul,abs_of_pos hd.1]
    linarith [hd.2,mul_le_of_le_one_right hd.1.le (point_abs u)]
  apply le_trans _ (cos_le_sinc (show |x-δ*u.val| < π/2 by linarith [pi_gt_three]))
  apply le_trans _ one_sub_sq_div_two_le_cos
  have h := pow_le_pow_left₀ (abs_nonneg _) hz 2
  rw [sq_abs] at h
  linarith

theorem line_center (hd : Width δ) (a : Source) {x : ℝ} (hx : |x| ≤ 1) :
    1/(64*π) ≤ lineImage δ a x := by
  have := a.property
  have h (u : Point) : 1/(64*π) ≤ slitPSF δ x u.val := by
    rw [← div_div,slitPSF]
    exact div_le_div_of_nonneg_right (by nlinarith [small_shift hd hx u]) pi_pos.le
  have h' := integral_mono (μ:=a.val) (integrable_const _)
    (on_points (f:=fun u => slitPSF δ x u.val) ((psf_cont _ _).comp continuous_subtype_val)) h
  simpa [lineImage,Mixtures.integral,allObjects] using h'

theorem base_average (δ x : ℝ) :
    slitImage 1 true δ x + slitImage 1 false δ x = 2 * baseLine δ x := by
  have hi (b) : IntervalIntegrable (fun θ => tilt 1 b θ * slitPSF δ x (cos θ)) volume 0 π :=
    ((tilt_cont _ _).mul ((psf_cont _ _).comp continuous_cos)).intervalIntegrable _ _
  rw [slitImage,slitImage,arc,arc,← intervalIntegral.integral_add (hi true) (hi false),
    baseLine,arc_mean (psf_cont δ x),← intervalIntegral.integral_div,
    ← intervalIntegral.integral_const_mul]
  congr 1
  funext θ
  simp only [tilt, ite_true,Bool.false_eq_true,ite_false]
  ring

theorem base_source : ∃ a : Source, a.val = arcsine ∧ ∀ δ, lineImage δ a = baseLine δ :=
  ⟨⟨arcsine,arcsine_prob⟩,rfl,fun _ => rfl⟩

theorem base_floor (hd : Width δ) (x : ℝ) :
    1/(256*π) ≤ (1+noiseWeight δ x) * baseLine δ x := by
  obtain ⟨a,_,ha⟩ := base_source
  have hπ := pi_pos
  have hδ := hd.1
  have h0 : 0 ≤ baseLine δ x := by
    rw [← ha]
    exact (line_density (line_transfer _) a).nonneg _
  by_cases hx : |x| ≤ 1
  · rw [add_mul,one_mul]
    have hs := line_center hd a hx
    rw [ha] at hs
    exact (one_div_le_one_div_of_le (by positivity) (by linarith)).trans (hs.trans (le_add_of_nonneg_right (mul_nonneg (weight_nn δ x) h0)))
  have hd' : δ^2 ≤ 24 * (x^2 * baseLine δ x * π) := by
    have h : 25*δ^2/(288*π*(1+x^2)) ≤ baseLine δ x := by
      linarith [base_average δ x, camera_floor hd 1 true x,camera_floor hd 1 false x]
    rw [div_le_iff₀ (by positivity)] at h
    have hx' : 1 ≤ x^2 := by
      have hh := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) (not_le.mp hx).le 2
      simpa using hh
    linarith only [h, sq_nonneg δ,mul_le_mul_of_nonneg_right hx' (mul_nonneg h0 hπ.le)]
  have hc : sin x^2 ≤ 2*(x^2 * baseLine δ x * π) + 8*δ^2 := by
    have eq := arc_mono (f:=fun _ => sin x^2)
      (g:=fun u => (2*x^2*π) * slitPSF δ x u + 8*δ^2) continuous_const
      ((continuous_const.mul (psf_cont _ _)).add continuous_const)
      (fun u => by linarith [(shift_square hd x u).2])
    rw [arc_const,arc_add (f:=fun u => 2*x^2*π * slitPSF δ x u) (g:=fun _ => 8*δ^2) (continuous_const.mul (psf_cont δ x)) continuous_const,
      arc_const,arc_mul] at eq
    unfold baseLine
    linarith
  rw [add_mul,one_mul]
  apply le_add_of_nonneg_of_le h0
  rw [noiseWeight,div_mul_eq_mul_div,div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [show 0 ≤ x^2 * baseLine δ x * π by positivity]

end Img.Proofs
