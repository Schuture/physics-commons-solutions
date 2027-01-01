import ImgDefs.Projection
import ImgProofs.Effects
import ImgProofs.Grid

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m : ℕ} {h : ℝ}

theorem edge_width (m j : ℕ) (h : ℝ) : edge m h (j+1) - edge m h j = h := by
  unfold edge
  push_cast
  ring

theorem edge_range (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) : -1 ≤ edge m h 0 ∧
    edge m h 0 ≤ edge m h (gridSize m) ∧ edge m h (gridSize m) ≤ 1 := by
  have hg := grid_length hm hh hmh
  have h1 : 0 ≤ (gridSize m:ℝ)*(h/2) := by positivity
  unfold edge gridSize at *
  push_cast at *
  constructor <;> [skip;constructor] <;> linarith

theorem edge_order (m : ℕ) (hh : 0 < h) {i j : ℕ} (hij : i ≤ j) :
    edge m h i ≤ edge m h j := by
  unfold edge
  gcongr

theorem beam_cont (v : Beam Point) : Continuous (fun t => v (clipPoint t)) :=
  v.continuous.comp continuous_projIcc

theorem interval_square {f : ℝ → ℂ} (hf : Continuous f) {a b : ℝ} (hab : a < b) :
    ‖∫ t in a..b, f t‖^2 ≤ (b-a) * ∫ t in a..b, ‖f t‖^2 := by
  let z := ∫ t in a..b, ‖f t‖
  have ht : ‖∫ t in a..b, f t‖ ≤ z :=
    intervalIntegral.norm_integral_le_integral_norm hab.le
  apply (pow_le_pow_left₀ (norm_nonneg _) ht 2).trans
  have h1 : Continuous (fun t => 2*z*‖f t‖) := by fun_prop
  have h2 : Continuous (fun t => (b-a)*‖f t‖^2) := by fun_prop
  have hp := intervalIntegral.integral_mono_on (μ:=volume) hab.le
    (h1.intervalIntegrable a b)
    ((h2.add (continuous_const (y:=z^2/(b-a)))).intervalIntegrable _ _) (fun x _ => by
      dsimp
      rw [← sub_le_iff_le_add',le_div_iff₀ (sub_pos.mpr hab)]
      nlinarith only [sq_nonneg (z-(b-a)*‖f x‖)])
  simp only [Pi.add_apply] at hp
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_add
    (h2.intervalIntegrable _ _) intervalIntegrable_const,intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const, smul_eq_mul,mul_div_cancel₀ _ (sub_pos.mpr hab).ne'] at hp
  unfold z at *
  linarith only [hp]

theorem cell_bound (hh : 0 < h) (v : Beam Point) (j : Cell m) :
    ‖projectGrid m h v j‖^2 ≤
      (∫ t in edge m h j..edge m h (j.val+1), ‖v (clipPoint t)‖^2)/2 := by
  have hw : edge m h j < edge m h (j.val+1) := by linarith [edge_width m j h]
  have hi := interval_square (beam_cont v) hw
  rw [edge_width] at hi
  simp only [projectGrid,WithLp.ofLp_toLp,norm_mul,Complex.norm_real,norm_eq_abs,
    mul_pow,sq_abs,div_pow,sq_sqrt (by positivity : 0 ≤ h/2)]
  exact (mul_le_mul_of_nonneg_left hi (by positivity : 0 ≤ h/2/h^2)).trans_eq (by field_simp)

theorem grid_bessel (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (v : Beam Point) :
    ‖projectGrid m h v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit := by
  obtain ⟨hl,hw,hr⟩ := edge_range hm hh hmh
  let f (t) := ‖v (clipPoint t)‖^2
  have hf : Continuous f := (beam_cont v).norm.pow _
  rw [PiLp.norm_sq_eq_of_L2,slit_uniform_integral (by fun_prop)]
  apply (Finset.sum_le_sum fun j _ => cell_bound (m:=m) hh v j).trans
  rw [← Finset.sum_div]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  rw [Fin.sum_univ_eq_sum_range
    (fun j => ∫ t in edge m h j..edge m h (j+1), f t) (gridSize m)]
  rw [intervalIntegral.sum_integral_adjacent_intervals
    (fun _ _ => hf.intervalIntegrable _ _)]
  exact intervalIntegral.integral_mono_interval hl hw hr
    (ae_of_all _ (fun _ => sq_nonneg _)) (hf.intervalIntegrable _ _)

theorem project_add (m : ℕ) (h : ℝ) (v w : Beam Point) :
    projectGrid m h (v+w) = projectGrid m h v + projectGrid m h w := by
  ext j
  simp only [projectGrid,cellIntegral,WithLp.ofLp_toLp,PiLp.add_apply,ContinuousMap.add_apply]
  rw [intervalIntegral.integral_add ((beam_cont v).intervalIntegrable _ _)
    ((beam_cont w).intervalIntegrable _ _), mul_add]

theorem project_scale (m : ℕ) (h : ℝ) (z : ℂ) (v : Beam Point) :
    projectGrid m h (z • v) = z • projectGrid m h v := by
  ext j
  simp only [projectGrid,cellIntegral,WithLp.ofLp_toLp,PiLp.smul_apply,
    ContinuousMap.smul_apply,smul_eq_mul]
  rw [intervalIntegral.integral_const_mul]
  ring

theorem project_real (m : ℕ) (h c : ℝ) (v : Beam Point) :
    projectGrid m h (c • v) = c • projectGrid m h v := by
  have he : (c:ℂ) • v = c • v := ContinuousMap.ext fun _ => rfl
  rw [← he,project_scale,Complex.coe_smul]

end Img.Proofs
