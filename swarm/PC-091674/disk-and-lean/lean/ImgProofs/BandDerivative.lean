import ImgDefs.Section
import ImgProofs.ArcMean
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Chebyshev.Basic

/-! Smooth extensions on the two open halves of the passband. -/
noncomputable section
namespace Img.Proofs
open Real MeasureTheory Polynomial.Chebyshev
open scoped Topology
variable {n m : ℕ} {a z : ℝ}

def cPoly (n : ℕ) (z : ℝ) := √2 * (T ℝ n).eval z - chebC n 0

def cSlope (n : ℕ) (z : ℝ) := √2 * (Polynomial.derivative (T ℝ n)).eval z

theorem cPoly_has (n : ℕ) (z : ℝ) : HasDerivAt (cPoly n) (cSlope n z) z :=
  (((T ℝ n).hasDerivAt z).const_mul (√2)).sub_const _

theorem cPoly_cont (n : ℕ) : Continuous (cPoly n) :=
  continuous_iff_continuousAt.mpr fun x => (cPoly_has n x).continuousAt

theorem cSlope_cont (n : ℕ) : Continuous (cSlope n) :=
  continuous_const.mul (Polynomial.continuous _)

theorem cPoly_cos (n : ℕ) (θ : ℝ) :
    cPoly n (cos θ) = √2 * cos (n*θ) - chebC n 0 := by
  simp [cPoly,T_real_cos]

theorem cPoly_eq (hn : 0 < n) (hz : z ∈ Set.Icc (-1:ℝ) 1) :
    cPoly n z = centeredC n z := by
  have h := cPoly_cos n (arccos z)
  rw [cos_arccos hz.1 hz.2] at h
  simpa only [centeredC,chebC,ite_eq_right hn.ne',chebT] using h

theorem slope_cos (n : ℕ) (θ : ℝ) :
    cSlope n (cos θ) * (-sin θ) = √2 * (-sin (n*θ) * n) := by
  have hd := (cPoly_has n (cos θ)).comp θ (hasDerivAt_cos θ)
  have hv := ((((hasDerivAt_id' θ).const_mul (n:ℝ)).cos).const_mul (√2)).sub_const (chebC n 0)
  have hf : cPoly n ∘ cos = fun t => √2 * cos (n*t) - chebC n 0 := funext (cPoly_cos n)
  rw [hf] at hd
  simpa using hd.unique hv

theorem slope_shield (n : ℕ) (hz : z ∈ Set.Icc (-1:ℝ) 1) :
    (1-|z|) * |cSlope n z| ≤ 2*n := by
  have h := congrArg abs (slope_cos n (arccos z))
  rw [cos_arccos hz.1 hz.2,abs_mul,abs_neg,abs_mul,abs_mul,abs_neg,
    abs_of_nonneg (by positivity : 0 ≤ √2),Nat.abs_cast] at h
  have he := cos_arccos hz.1 hz.2
  have hp : 1-|z| ≤ |sin (arccos z)| := by
    have ht := sin_sq_add_cos_sq (arccos z)
    rw [he] at ht
    have hz' : |z| ≤ 1 := abs_le.mpr hz
    nlinarith [sq_abs z,sq_abs (sin (arccos z)),abs_nonneg z,
      abs_nonneg (sin (arccos z)),sq_nonneg (1-|z|-|sin (arccos z)|),
      mul_le_of_le_one_right (abs_nonneg z) hz']
  rw [mul_comm]
  apply (mul_le_mul_of_nonneg_left hp (abs_nonneg _)).trans
  rw [h]
  have hr : √2 ≤ 2 := sqrt_le_iff.mpr (by norm_num)
  simpa using mul_le_mul hr
    (mul_le_of_le_one_left (Nat.cast_nonneg n) (abs_sin_le_one _)) (by positivity)
    (by norm_num : (0:ℝ) ≤ 2)

def halfSlope (a : ℝ) (n : ℕ) (z : ℝ) :=
  -a * cPoly n z + (1-a*z)*cSlope n z

theorem half_cont (a : ℝ) (n : ℕ) : Continuous (halfSlope a n) :=
  (continuous_const.mul (cPoly_cont _)).add
    ((continuous_const.sub (continuous_const.mul continuous_id')).mul (cSlope_cont _))

theorem half_deriv (a : ℝ) (n : ℕ) (z : ℝ) :
    HasDerivAt (fun x => (1-a*x)*cPoly n x) (halfSlope a n z) z := by
  simpa [halfSlope] using! (((hasDerivAt_id' z).const_mul a).const_sub 1).mul (cPoly_has n z)

theorem half_bound (hn : 0 < n) (ha : |a| = 1) (hz : z ∈ Set.Icc (-1:ℝ) 1)
    (he : a*z = |z|) : |halfSlope a n z| ≤ 5*n := by
  unfold halfSlope
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_neg,ha,one_mul,abs_mul,he,abs_of_nonneg (sub_nonneg.mpr (abs_le.mpr hz)),
    cPoly_eq hn hz,centeredC]
  have : (1:ℝ) ≤ n := by exact_mod_cast hn
  linarith only [this,slope_shield n hz,abs_sub (chebC n z) (chebC n 0),
    chebC_abs n z,chebC_abs n 0]

theorem band_neg (hn : 0 < n) (hz : z ∈ Set.Ioo (-1:ℝ) 0) :
    bandDeriv n z = halfSlope (-1) n z := by
  refine Eq.trans (Filter.EventuallyEq.deriv_eq ?_) (half_deriv (-1) n z).deriv
  filter_upwards [isOpen_Ioo.mem_nhds hz] with x hx
  have ht : x ∈ Set.Icc (-1:ℝ) 1 := ⟨hx.1.le,by linarith [hx.2]⟩
  simp [cPoly_eq hn ht,abs_of_neg hx.2]

theorem band_pos (hn : 0 < n) (hz : z ∈ Set.Ioo (0:ℝ) 1) :
    bandDeriv n z = halfSlope 1 n z := by
  refine Eq.trans (Filter.EventuallyEq.deriv_eq ?_) (half_deriv 1 n z).deriv
  filter_upwards [isOpen_Ioo.mem_nhds hz] with x hx
  have ht : x ∈ Set.Icc (-1:ℝ) 1 := ⟨by linarith [hx.1],hx.2.le⟩
  simp [cPoly_eq hn ht,abs_of_pos hx.1]

end Img.Proofs
