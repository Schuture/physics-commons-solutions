import ImgProofs.BandBounds

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m : ℕ} {a b δ B r : ℝ}

/-- Total variation on an interval of length one. -/
theorem unit_l1 (hab : b-a = 1) {f : ℝ → ℝ} (hf : Continuous f) (hp : 0 ≤ B)
    (he : (∫ z in a..b, f z^2) ≤ B^2) : (∫ z in a..b, |f z|) ≤ B := by
  let t := ∫ z in a..b, |f z|
  have hle : a ≤ b := by linarith
  have h := intervalIntegral.integral_mono_on (μ:=volume) hle
    (((continuous_const (y:=2*t)).mul hf.abs).intervalIntegrable a b)
    (((hf.pow 2).add (continuous_const (y:=t^2))).intervalIntegrable _ _)
    (fun z _ => by dsimp; nlinarith only [sq_nonneg (|f z|-t),sq_abs (f z)])
  simp only [Pi.mul_apply,Pi.add_apply] at h
  rw [intervalIntegral.integral_const_mul,intervalIntegral.integral_add
    ((hf.pow 2).intervalIntegrable _ _) intervalIntegrable_const,
    intervalIntegral.integral_const,smul_eq_mul,hab] at h
  simp only [Pi.pow_apply] at h
  change 2*t*t ≤ _ at h
  exact le_of_sq_le_sq (by change t^2 ≤ _; linarith) hp

theorem unit_primitive {f g : ℝ → ℝ}
    (hf : Continuous f) (hg : ∀ z, HasDerivAt g (f z) z)
    (he : g a = 0 ∨ g b = 0) (hu : (∫ z in a..b, |f z|) ≤ B)
    (z : ℝ) (hz : z ∈ Set.Icc a b) : |g z| ≤ B := by
  have hsub (x y : ℝ) (hx : a ≤ x) (hxy : x ≤ y) (hy : y ≤ b) :
      |g y - g x| ≤ B := by
    rw [← intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => hg z)
      (hf.intervalIntegrable _ _)]
    refine (intervalIntegral.abs_integral_le_integral_abs hxy).trans (le_trans ?_ hu)
    exact intervalIntegral.integral_mono_interval hx hxy hy
      (Filter.Eventually.of_forall fun _ => abs_nonneg _) (hf.abs.intervalIntegrable _ _)
  rcases he with h|h
  · simpa [h] using hsub a z le_rfl hz.1 hz.2
  · simpa [h] using hsub z b hz.1 hz.2 le_rfl

def shielding (x : Vec m) (z : ℝ) := (1-z^2) * bandSum x cPoly z

def shieldSlope (x : Vec m) (z : ℝ) :=
  -(2*z) * bandSum x cPoly z + (1-z^2) * bandSum x cSlope z

theorem bandSum_has (x : Vec m) (z : ℝ) :
    HasDerivAt (bandSum x cPoly) (bandSum x cSlope z) z :=
  HasDerivAt.fun_sum (A:=fun i t => x i * cPoly (degree i) t)
    (fun _ _ => (cPoly_has _ _).const_mul _)

theorem shielding_has (x : Vec m) (z : ℝ) :
    HasDerivAt (shielding x) (shieldSlope x z) z := by
  simpa [shieldSlope,shielding] using!
    (((hasDerivAt_id' z).pow 2).const_sub 1).mul (bandSum_has x z)

theorem shield_cont (x : Vec m) : Continuous (shieldSlope x) :=
  ((continuous_const.mul continuous_id').neg.mul (bandSum_cont x cPoly_cont)).add
    ((continuous_const.sub (continuous_id'.pow 2)).mul (bandSum_cont x cSlope_cont))

theorem half_sum_has (r : ℝ) (x : Vec m) (z : ℝ) : HasDerivAt
    (fun t => (1-r*t)*bandSum x cPoly t) (bandSum x (halfSlope r) z) z := by
  have he : (fun t => (1-r*t)*bandSum x cPoly t) =
      fun t => ∑ i, x i*((1-r*t)*cPoly (degree i) t) := by
    ext t
    simp only [bandSum,Finset.mul_sum,mul_left_comm (1-r*t)]
  rw [he]
  exact HasDerivAt.fun_sum (A:=fun i t => x i * ((1-r*t)*cPoly (degree i) t))
    (fun i _ => (half_deriv _ _ _).const_mul _)

theorem half_product (x : Vec m) (hr : |r| = 1) (z : ℝ) :
    shieldSlope x z = r*((1-r*z)*bandSum x cPoly z) + (1+r*z)*bandSum x (halfSlope r) z := by
  have he : shielding x = fun t => (1+r*t)*((1-r*t)*bandSum x cPoly t) := by
    ext t
    have ht : r^2 = 1 := by rw [← sq_abs,hr,one_pow]
    rw [shielding,← mul_assoc,show (1+r*t)*(1-r*t) = 1 - t^2 by
      linear_combination -t^2 * ht]
  have h := shielding_has x z
  rw [he] at h
  simpa using h.unique ((((hasDerivAt_id' z).const_mul r).const_add 1).mul (half_sum_has r x z))

theorem half_variation (x : Vec m) (hr : |r| = 1) (hab : b-a = 1)
    (hedge : r*a=1 ∨ r*b=1) (hrange : ∀ z ∈ Set.Icc a b, r*z ∈ Set.Icc (0:ℝ) 1)
    (hp : 0 ≤ B) (he : (∫ z in a..b, bandSum x (halfSlope r) z ^ 2) ≤ B^2) :
    (∫ z in a..b, |shieldSlope x z|) ≤ 3*B := by
  have hle : a ≤ b := by linarith
  have hc := bandSum_cont x (half_cont r)
  have hf := unit_l1 hab hc hp he
  have hg := unit_primitive (a:=a) (b:=b) hc (half_sum_has r x)
    (by rcases hedge with h|h <;> simp [h]) hf
  have hi : Continuous (fun z => 2*|bandSum x (halfSlope r) z|) := continuous_const.mul hc.abs
  have hu := intervalIntegral.integral_mono_on (μ:=volume) hle
    ((shield_cont x).abs.intervalIntegrable _ _)
    (((continuous_const (y:=B)).add hi).intervalIntegrable _ _) (fun z hz => by
      dsimp
      rw [half_product x hr z]
      apply (abs_add_le _ _).trans
      rw [abs_mul,hr,one_mul,abs_mul (1+r*z)]
      exact add_le_add (hg z hz) (mul_le_mul_of_nonneg_right
        (abs_le.mpr ⟨by linarith [(hrange z hz).1],by linarith [(hrange z hz).2]⟩)
        (abs_nonneg _)))
  simp only [Pi.add_apply] at hu
  rw [intervalIntegral.integral_add intervalIntegrable_const (hi.intervalIntegrable _ _),
    intervalIntegral.integral_const_mul,intervalIntegral.integral_const,smul_eq_mul,hab] at hu
  linarith

theorem band_variation (hd : 0 < δ) (x : Vec m) :
    (∫ z in (-1:ℝ)..1, |shieldSlope x z|) ≤ 6*aNorm δ x := by
  obtain ⟨_,hl,hr⟩ := band_energies hd x
  have hp : 0 ≤ aNorm δ x := sqrt_nonneg _
  have hc := (shield_cont x).abs
  have h₁ := half_variation x (by norm_num : |(-1:ℝ)|=1) (by norm_num)
    (by left; norm_num) (fun z hz => by constructor <;> linarith [hz.1,hz.2]) hp hl
  have h₂ := half_variation x abs_one (by norm_num)
    (by right; norm_num) (fun z hz => by simpa using hz) hp hr
  rw [← intervalIntegral.integral_add_adjacent_intervals (hc.intervalIntegrable _ 0)
    (hc.intervalIntegrable _ _)]
  linarith only [h₁,h₂]

end Img.Proofs
