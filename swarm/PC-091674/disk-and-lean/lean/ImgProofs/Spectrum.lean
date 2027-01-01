import ImgDefs.Pupil

noncomputable section
namespace Img.Proofs
open scoped InnerProductSpace ComplexConjugate
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {d : ℕ}

theorem pair_apply (v w x : E) :
    pairOperator v w x = (1/2:ℂ) • (⟪w,x⟫_ℂ • v + ⟪v,x⟫_ℂ • w) := rfl

theorem pair_symmetric (v w : E) : (pairOperator v w).IsSymmetric := by
  intro x y
  simp only [pair_apply,inner_smul_left,inner_add_left,inner_smul_right,inner_add_right,
    map_div₀,map_one,map_ofNat,inner_conj_symm]
  ring

theorem pair_mean (v w x : E) {a b : ℝ}
    (ha : ⟪v,x⟫_ℂ = (a:ℂ)) (hb : ⟪w,x⟫_ℂ = (b:ℂ)) :
    ⟪x,pairOperator v w x⟫_ℂ = ↑(a*b) := by
  rw [pair_apply,inner_smul_right,inner_add_right,inner_smul_right,inner_smul_right,
    ← inner_conj_symm x v,← inner_conj_symm x w,ha,hb,Complex.conj_ofReal,Complex.conj_ofReal]
  push_cast
  ring

theorem pair_power {v w x : E} (ha : ‖⟪v,x⟫_ℂ‖ ≤ 1) (hb : ‖⟪w,x⟫_ℂ‖ ≤ 1) :
    ‖pairOperator v w x‖^2 ≤ (‖v‖^2 + ‖w‖^2)/2 := by
  have h1 : ‖⟪w,x⟫_ℂ • v‖ ≤ ‖v‖ := by
    rw [norm_smul]
    exact mul_le_of_le_one_left (norm_nonneg _) hb
  have h2 : ‖⟪v,x⟫_ℂ • w‖ ≤ ‖w‖ := by
    rw [norm_smul]
    exact mul_le_of_le_one_left (norm_nonneg _) ha
  have h3 := (norm_add_le _ _).trans (add_le_add h1 h2)
  rw [pair_apply,norm_smul,norm_div,norm_one,show ‖(2:ℂ)‖ = 2 by norm_num]
  apply (pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_left h3
    (by norm_num : (0:ℝ) ≤ 1/2)) 2).trans
  nlinarith only [sq_nonneg (‖v‖ - ‖w‖)]

theorem born_law (B : OrthonormalBasis (Fin d) ℂ E) {x : E} (hx : ‖x‖^2 ≤ 1) :
    IsLaw (born B x) := by
  constructor
  · rintro (_|i)
    · exact sub_nonneg.mpr hx
    · exact sq_nonneg _
  · rw [Fintype.sum_option]
    simp only [born,B.sum_sq_norm_inner_right,sub_add_cancel]

/-- Spectral readout. The none label records the full complement
of the chosen subspace and contributes zero. -/
theorem spectral_basis [FiniteDimensional ℂ E] (T : E →ₗ[ℂ] E) (hT : T.IsSymmetric)
    (hd : Module.finrank ℂ E = d) :
    ∃ B : OrthonormalBasis (Fin d) ℂ E, ∃ f : Option (Fin d) → ℝ, ∀ x : E,
      (ev (born B x) f : ℂ) = ⟪x,T x⟫_ℂ ∧
      ev (born B x) (fun i => f i ^ 2) = ‖T x‖^2 := by
  let B := hT.eigenvectorBasis hd
  let e := hT.eigenvalues hd
  refine ⟨B,scoreZero e,fun x => ?_⟩
  have h (i : Fin d) : ⟪B i,T x⟫_ℂ = (e i:ℂ) * ⟪B i,x⟫_ℂ := by
    rw [← B.repr_apply_apply,← B.repr_apply_apply]
    exact hT.eigenvectorBasis_apply_self_apply hd x i
  constructor
  · rw [ev,Fintype.sum_option,← B.sum_inner_mul_inner x (T x)]
    simp only [scoreZero,born,mul_zero,zero_add,Complex.ofReal_sum,Complex.ofReal_mul,
      Complex.ofReal_pow]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [h i,← inner_conj_symm x (B i),mul_left_comm,mul_comm (e i:ℂ),
      Complex.conj_mul']
  · rw [ev,Fintype.sum_option,← B.sum_sq_norm_inner_right (T x)]
    simp only [scoreZero,born,zero_pow (show (2:ℕ) ≠ 0 by decide),mul_zero,zero_add,h,
      norm_mul,Complex.norm_real,Real.norm_eq_abs,mul_pow,sq_abs]
    exact Finset.sum_congr rfl fun _ _ => mul_comm _ _

end Img.Proofs
