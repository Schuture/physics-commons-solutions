import ImgProofs.PupilProject

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {i N : ℕ}
attribute [local instance] arcsine_prob slit_probability

theorem pupil_unit (i : ℕ) : ‖fieldL2 (pupilBasis i)‖ = 1 := by
  have h := (phased_orth i).1 (Fin.last i)
  exact h

theorem pupil_size (hi : i < N) : ‖pupilBasis i‖ ≤ 2*N := by
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro t
  simp only [pupilBasis,ContinuousMap.coe_mk,phasedLeg,legCoord,norm_mul,norm_pow,norm_neg,
    Complex.norm_I,one_pow,mul_one,Complex.norm_real,norm_eq_abs,
    abs_of_nonneg (sqrt_nonneg _)]
  apply (mul_le_of_le_one_right (sqrt_nonneg _) (legendre_abs (point_abs t) _)).trans
  have h : (i:ℝ)+1 ≤ N := by exact_mod_cast hi
  exact sqrt_le_iff.mpr ⟨by positivity,by nlinarith [Nat.cast_nonneg (α:=ℝ) i]⟩

theorem mode_size (hi : i < N) (j : ℕ) : ‖modeWave i j‖ ≤ 4*N := by
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro u
  rw [modeWave,ContinuousMap.coe_mk,norm_smul,Real.norm_eq_abs]
  apply (mul_le_mul (chebC_abs j u.val) (pupil_size hi) (norm_nonneg _) (by norm_num)).trans
  linarith [Nat.cast_nonneg (α:=ℝ) N]

theorem coeff_size (i j : ℕ) (f : Response) : ‖coeffLinear i j f‖ ≤ 2*‖f‖ := by
  have he (u : Point) : ‖responseAt i j f u‖ ≤ 2*‖f‖ := by
    have hv : ‖fieldL2 (f u)‖ ≤ ‖f‖ := by
      apply le_of_sq_le_sq _ (norm_nonneg f)
      rw [field_energy]
      exact (energy_bound _).trans (pow_le_pow_left₀ (norm_nonneg _) (f.norm_coe_le_norm u) 2)
    have hn := norm_inner_le_norm (𝕜:=ℂ) (fieldL2 (pupilBasis i)) (fieldL2 (f u))
    rw [pupil_unit,one_mul] at hn
    rw [responseAt,norm_mul,Real.norm_eq_abs,Real.norm_eq_abs]
    exact mul_le_mul ((chebC_abs j _).trans (by norm_num))
      ((Complex.abs_re_le_norm _).trans (hn.trans hv)) (abs_nonneg _) (by norm_num)
  simpa only [probReal_univ,mul_one] using! norm_integral_le_of_norm_le_const
    (μ:=arcsine) (f:=responseAt i j f) (C:=2*‖f‖) (ae_of_all _ he)

theorem project_size (N : ℕ) (f : Response) : ‖projectResponse N f‖ ≤ 8*N^3*‖f‖ := by
  rw [project_eval]
  refine (norm_sum_le Finset.univ (fun i : Fin N => ∑ j : Fin N, coeffLinear i j f • modeWave i j)).trans ?_
  calc
    _ ≤ ∑ _i : Fin N, ∑ _j : Fin N, 2*‖f‖*(4*N) := by
      refine Finset.sum_le_sum fun i _ => (norm_sum_le Finset.univ (fun j : Fin N => coeffLinear i j f • modeWave i j)).trans (Finset.sum_le_sum fun j _ => ?_)
      apply (ContinuousMap.norm_le _ (by positivity)).mpr
      intro u
      rw [ContinuousMap.smul_apply,norm_smul]
      exact mul_le_mul (coeff_size i j f) (((modeWave i j).norm_coe_le_norm u).trans
        (mode_size i.isLt j)) (norm_nonneg (modeWave i j u)) (by positivity)
    _ = _ := by simp; ring

end Img.Proofs
