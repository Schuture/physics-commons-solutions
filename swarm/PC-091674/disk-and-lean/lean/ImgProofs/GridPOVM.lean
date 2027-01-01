import ImgProofs.Projection
import ImgProofs.Objects

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace
variable {m : ℕ} {h : ℝ}

theorem beamPair_self (v : Beam Point) :
    beamPair v v = ∫ t, ‖v t‖^2 ∂uniformSlit := by
  simp only [beamPair,real_inner_self_eq_norm_sq]

theorem beamPair_add (v w z : Beam Point) :
    beamPair (v+w) z = beamPair v z + beamPair w z := by
  have := slit_probability
  simp only [beamPair,ContinuousMap.add_apply,inner_add_left]
  exact integral_add (on_points (f:=fun t => ⟪v t,z t⟫_ℝ) (by fun_prop))
    (on_points (f:=fun t => ⟪w t,z t⟫_ℝ) (by fun_prop))

theorem beamPair_smul (c : ℝ) (v w : Beam Point) :
    beamPair (c • v) w = c * beamPair v w := by
  simp only [beamPair,ContinuousMap.smul_apply,real_inner_smul_left,integral_const_mul]

theorem beamPair_symm (v w : Beam Point) : beamPair v w = beamPair w v := by
  unfold beamPair
  exact integral_congr_ae (ae_of_all _ fun _ => real_inner_comm _ _)

theorem effect_some (h : ℝ) (B : GridBasis m) (j : Cell m) (v : Beam Point) :
    gridEffect h B (some j) v v = ‖⟪B j,projectGrid m h v⟫_ℂ‖^2 :=
  real_inner_self_eq_norm_sq _

theorem effect_none (h : ℝ) (B : GridBasis m) (v : Beam Point) :
    gridEffect h B none v v = beamPair v v - ‖projectGrid m h v‖^2 := by
  simp only [gridEffect,real_inner_self_eq_norm_sq]

theorem basis_povm (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (B : GridBasis m) :
    POVM uniformSlit (gridEffect h B) := by
  constructor
  · rintro (_|j) v w
    · rw [gridEffect, gridEffect,beamPair_symm v w,real_inner_comm]
    · exact real_inner_comm _ _
  · rintro (_|j) v w z
    · simp only [gridEffect,project_add,inner_add_left,beamPair_add]
      ring
    · simp only [gridEffect,project_add,inner_add_right,inner_add_left]
  · rintro (_|j) c v w
    · simp only [gridEffect,project_real,real_inner_smul_left,beamPair_smul,mul_sub]
    · simp only [gridEffect,← Complex.coe_smul c v,project_scale,inner_smul_right,← Complex.real_smul,
        real_inner_smul_left]
  · rintro (_|j) v
    · simp only [effect_none,beamPair_self,project_scale,ContinuousMap.smul_apply,norm_smul,
        Complex.norm_I,one_mul]
    · simp only [effect_some,project_scale,inner_smul_right,norm_mul,Complex.norm_I,one_mul]
  · rintro (_|j) v
    · rw [effect_none,beamPair_self]
      exact sub_nonneg.mpr (grid_bessel hm hh hmh v)
    · rw [effect_some]
      exact sq_nonneg _
  · intro v
    rw [Fintype.sum_option, effect_none,beamPair_self]
    simp only [effect_some,B.sum_sq_norm_inner_right,sub_add_cancel]

theorem grid_povm (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (B : Fin (m+1) → GridBasis m) : POVM uniformSlit (gridPOVM h B) := by
  have H (i) := basis_povm hm hh hmh (B i)
  constructor
  · intro y v w
    exact congrArg (_ * ·) ((H y.1).symm _ _ _)
  · intro y v w z
    rw [gridPOVM, (H _).add, mul_add]
    rfl
  · intro y c v w
    rw [gridPOVM, (H _).scale,mul_left_comm]
    rfl
  · intro y v
    exact congrArg (_ * ·) ((H y.1).phase _ _)
  · intro y v
    exact mul_nonneg (by positivity : 0 ≤ (m+1:ℝ)⁻¹) ((H _).pos _ _)
  · intro v
    rw [Fintype.sum_prod_type]
    simp only [gridPOVM,← Finset.mul_sum,fun i => (H i).total]
    simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul,
      Nat.cast_succ,inv_mul_cancel_left₀ (by positivity : (m:ℝ)+1 ≠ 0)]

end Img.Proofs
