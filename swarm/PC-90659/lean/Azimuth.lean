import SliceProfile
import Mathlib.Analysis.Complex.Poisson
import Mathlib.Analysis.SpecialFunctions.PolarCoord
import Mathlib.Tactic
open MeasureTheory Filter Set Metric
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 5000

/- The two dimensional angular integral in the (F) to (K) reduction. -/
theorem poisson_avg {r : ℝ} {w : ℂ} (hw : ‖w‖ < r) :
    Real.circleAverage (poissonKernel 0 w) 0 r = 1 := by
  let h : ℂ → ℂ := fun x => poissonKernel 0 w x • (1:ℂ)
  have hc : DiffContOnCl ℂ (fun _ : ℂ => (1:ℂ)) (ball 0 r) := diffContOnCl_const
  have hh : Real.circleAverage h 0 r = 1 :=
    hc.circleAverage_poissonKernel_smul (mem_ball_zero_iff.mpr hw)
  have hi : CircleIntegrable h 0 r := by
    by_contra he
    rw [Real.circleAverage.integral_undef he] at hh
    exact zero_ne_one hh
  have he : Complex.reCLM ∘ h = poissonKernel 0 w := by
    funext x
    simp [h]
  rw [← he, Complex.reCLM.circleAverage_comp_comm hi, hh]
  rfl

def az (d : ℝ) (z x : ℂ) : ℝ := d^2 / (d^2 + ‖x-z‖^2)
def av (d y w : ℝ) := d^2 / Real.sqrt (angularD d y w)

lemma angularD_pos {d : ℝ} (hd : d ≠ 0) {y w : ℝ} (hy : 0 ≤ y) (hw : 0 ≤ w) :
    0 < angularD d y w := by
  unfold angularD
  positivity

lemma param_eq {a p q b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (he : b^2 = a^2 - 4*p*q) (t : ℝ) (ht : t = 2*p/(a+b)) :
    p - t^2*q = t*b ∧ p + t^2*q = t*a := by
  subst t
  constructor <;> field_simp <;> nlinarith only [congrArg (fun x : ℝ => p*x) he]

theorem az_avg (d : ℝ) (z : ℂ) {r : ℝ} (hr : 0 < r) :
    Real.circleAverage (az d z) 0 r = av d (r^2) (‖z‖^2) := by
  by_cases hd : d=0
  · simp [hd, az, av, Real.circleAverage]
  let a := d^2 + r^2 + ‖z‖^2
  let b := Real.sqrt (angularD d (r^2) (‖z‖^2))
  let t := 2*r^2 / (a+b)
  have ha : 0 < a := by unfold a; positivity
  have hb : 0 < b := Real.sqrt_pos.mpr (angularD_pos hd (sq_nonneg _) (sq_nonneg _))
  have ht : 0 < t := by unfold t; positivity
  have hs : b^2 = a^2 - 4*r^2*‖z‖^2 := by
    unfold b
    rw [Real.sq_sqrt (angularD_pos hd (sq_nonneg _) (sq_nonneg _)).le]
    unfold angularD a
    ring
  obtain ⟨h1,h2⟩ := param_eq ha hb hs t rfl
  let w := (t:ℂ)*z
  have hn : ‖w‖^2 = t^2*‖z‖^2 := by
    unfold w
    rw [norm_mul,Complex.norm_of_nonneg ht.le,mul_pow]
  have hw : ‖w‖ < r := by nlinarith [mul_pos ht hb]
  have hp (x : ℂ) (hx : ‖x‖=r) :
      ‖x-w‖^2 = t * (d^2 + ‖x-z‖^2) := by
    rw [← Complex.normSq_eq_norm_sq,Complex.normSq_sub,
      Complex.normSq_eq_norm_sq,Complex.normSq_eq_norm_sq,hx,hn,
      ← Complex.normSq_eq_norm_sq (x-z),Complex.normSq_sub,Complex.normSq_eq_norm_sq,
      Complex.normSq_eq_norm_sq,hx]
    rw [show w=(t:ℂ)*z by rfl,map_mul,Complex.conj_ofReal,mul_left_comm x,
      Complex.re_ofReal_mul,h2]
    unfold a
    ring
  have he : Real.circleAverage (az d z) 0 r =
      Real.circleAverage (fun x => (d^2/b) • poissonKernel 0 w x) 0 r := by
    apply Real.circleAverage_congr_sphere
    intro x hx
    have hh := mem_sphere_zero_iff_norm.mp hx
    rw [abs_of_pos hr] at hh
    dsimp only
    rw [az,poissonKernel_def,sub_zero,sub_zero,hh,hn,h1,hp x hh,smul_eq_mul]
    have hd' : 0 < d^2+‖x-z‖^2 := by positivity
    field_simp
  rw [he,Real.circleAverage_fun_smul,poisson_avg hw,smul_eq_mul,mul_one]
  rfl

#print axioms Jellium.Insertion.az_avg
end
end Jellium.Insertion

