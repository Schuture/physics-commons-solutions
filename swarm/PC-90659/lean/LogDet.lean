import SchurUnitary
import ScalarLog
/- The global one-sided Taylor estimate (P31), with absolute constant 6.
   Every matrix norm in this file is the Frobenius norm. -/
open Matrix Finset
open scoped Matrix ComplexConjugate Matrix.Norms.Frobenius

namespace Pressure
noncomputable section
set_option maxHeartbeats 1800000
variable {n : ℕ}

theorem frob_sqrt (A : Mat n) :
    ‖A‖ = Real.sqrt (∑ i, ∑ j, ‖A i j‖^2) := by
  simp only [Matrix.frobenius_norm_def,Real.sqrt_eq_rpow,Real.rpow_two]

theorem frob_trace (A : Mat n) : (Aᴴ*A).trace = ((‖A‖^2 : ℝ) : ℂ) := by
  rw [frob_sqrt,Real.sq_sqrt (by positivity)]
  simp only [Matrix.trace,diag_apply,Matrix.mul_apply,conjTranspose_apply,
    Complex.star_def,Complex.conj_mul',Complex.ofReal_sum,Complex.ofReal_pow]
  rw [sum_comm]

theorem rotate_trace (A U : Mat n) (hU : Uᴴ*U=1) :
    (Uᴴ*A*U).trace=A.trace := by
  have hu : U*Uᴴ=1 := mul_eq_one_comm.mp hU
  rw [trace_mul_comm,← mul_assoc,hu,one_mul]

theorem rotate_mul (A B U : Mat n) (hU : Uᴴ*U=1) :
    Uᴴ*A*U*(Uᴴ*B*U) = Uᴴ*(A*B)*U := by
  have hu : U*Uᴴ=1 := mul_eq_one_comm.mp hU
  simp only [← mul_assoc]
  rw [mul_assoc (Uᴴ*A) U Uᴴ,hu,mul_one]

theorem rotate_square (A U : Mat n) (hU : Uᴴ*U=1) :
    (Uᴴ*A*U)^2 = Uᴴ*A^2*U := by
  rw [sq,sq,rotate_mul _ _ _ hU]

theorem rotate_norm (A U : Mat n) (hU : Uᴴ*U=1) :
    ‖Uᴴ*A*U‖=‖A‖ := by
  have h : ((‖Uᴴ*A*U‖^2 : ℝ) : ℂ) = ((‖A‖^2 : ℝ) : ℂ) := by
    rw [← frob_trace,← frob_trace,conjTranspose_mul,conjTranspose_mul,
      conjTranspose_conjTranspose,← mul_assoc Uᴴ Aᴴ U,rotate_mul _ _ _ hU,rotate_trace _ _ hU]
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (Complex.ofReal_injective h)

theorem rotate_det (A U : Mat n) (hU : Uᴴ*U=1) :
    (1+Uᴴ*A*U).det=(1+A).det := by
  have ht : 1+Uᴴ*A*U=Uᴴ*(1+A)*U := by rw [mul_add,add_mul,mul_one,hU]
  have hu : Uᴴ.det*U.det=1 := by rw [← det_mul,hU,det_one]
  rw [ht,det_mul,det_mul,mul_right_comm,hu,one_mul]

theorem frob_diag (A B : Mat n) :
    (∑ i, ‖A i i‖ * ‖B i i‖) ≤ ‖A‖ * ‖B‖ := by
  have h (C : Mat n) : Real.sqrt (∑ i, ‖C i i‖^2) ≤ ‖C‖ := by
    rw [frob_sqrt]
    apply Real.sqrt_le_sqrt
    exact sum_le_sum fun i _ => single_le_sum
      (f:=fun j => ‖C i j‖^2) (fun _ _ => sq_nonneg _) (mem_univ i)
  refine (Real.sum_mul_le_sqrt_mul_sqrt univ (fun i => ‖A i i‖) (fun i => ‖B i i‖)).trans ?_
  exact mul_le_mul (h A) (h B) (Real.sqrt_nonneg _) (norm_nonneg _)

theorem frob_prod (A B : Mat n) :
    (∑ i, ‖(A*B) i i‖) ≤ ‖A‖ * ‖B‖ := by
  have h := Real.sum_mul_le_sqrt_mul_sqrt (univ : Finset (Fin n × Fin n))
    (fun p => ‖A p.1 p.2‖) (fun p => ‖B p.2 p.1‖)
  simp only [Fintype.sum_prod_type] at h
  rw [sum_comm (f:=fun i j => ‖B j i‖^2)] at h
  rw [frob_sqrt,frob_sqrt]
  refine le_trans (sum_le_sum fun i _ => ?_) h
  rw [Matrix.mul_apply]
  simpa only [norm_mul] using norm_sum_le univ (fun j => A i j * B j i)


theorem square_diag {J : Mat n} (h : J.IsUpperTriangular) (i : Fin n) :
    (J^2) i i = (J i i)^2 := by
  rw [sq,Matrix.mul_apply,sum_eq_single i,sq]
  · intro j _ hne
    rcases lt_or_gt_of_ne hne with hlt|hlt
    · rw [@h i j hlt,zero_mul]
    · rw [@h j i hlt,mul_zero]
  simp

theorem diag_defect (A E J : Mat n) (h : J=A+E) (ht : J.IsUpperTriangular) :
    (∑ i, ‖(J i i)^2 - (A^2) i i‖) ≤ ‖E‖*‖J‖ + ‖A‖*‖E‖ := by
  have hd : J^2-A^2=E*J + A*E := by rw [h]; noncomm_ring
  refine le_trans ?_ (add_le_add (frob_prod E J) (frob_prod A E))
  rw [← Finset.sum_add_distrib]
  apply sum_le_sum
  intro i _
  rw [← square_diag ht,← Matrix.sub_apply,hd,Matrix.add_apply]
  exact norm_add_le _ _


theorem triangular_log (A E J : Mat n) (h : J=A+E) (ht : J.IsUpperTriangular)
    (hd : (1+J).det ≠ 0) :
    Real.log ‖(1+J).det‖ ≤ J.trace.re - (A^2).trace.re / 2 +
      6*(‖A^2‖+‖E‖)*(‖A‖+‖E‖) := by
  have h1 : (1+J).IsUpperTriangular := Matrix.blockTriangular_one.add ht
  have hne (i : Fin n) : 1+J i i ≠ 0 := by
    simpa using h1.det_ne_zero_iff.mp hd i
  rw [det_of_isUpperTriangular h1,norm_prod,Real.log_prod]
  · simp only [Matrix.add_apply,Matrix.one_apply_eq]
    have hlog := sum_le_sum (s:=univ) fun i _ => scalar_perturb (J i i) ((A^2) i i) (hne i)
    refine hlog.trans ?_
    simp only [Matrix.trace,diag_apply,Complex.re_sum,sum_add_distrib,sum_sub_distrib,
      ← Finset.sum_div,mul_assoc,← Finset.mul_sum]
    have hj : ‖J‖ ≤ ‖A‖+‖E‖ := h ▸ norm_add_le A E
    have h2 := mul_le_mul_of_nonneg_right hj (norm_nonneg (A^2))
    have h3 := mul_le_mul_of_nonneg_left hj (norm_nonneg E)
    linarith [frob_diag J (A^2),diag_defect A E J h ht,
      mul_nonneg (norm_nonneg (A^2)) (add_nonneg (norm_nonneg A) (norm_nonneg E)),
      sq_nonneg ‖E‖]
  · intro i _
    apply norm_ne_zero_iff.mpr
    simpa using hne i

theorem log_det_upper (A E : Mat n) (hd : (1+(A+E)).det ≠ 0) :
    Real.log ‖(1+(A+E)).det‖ ≤ (A+E).trace.re - (A^2).trace.re / 2 +
      6*(‖A^2‖+‖E‖)*(‖A‖+‖E‖) := by
  obtain ⟨U,hU,ht⟩ := schur_unitary (A+E)
  have h := triangular_log (Uᴴ*A*U) (Uᴴ*E*U) (Uᴴ*(A+E)*U)
    (by rw [mul_add,add_mul]) ht (by rw [rotate_det _ _ hU]; exact hd)
  rw [rotate_det _ _ hU,rotate_trace _ _ hU,rotate_square _ _ hU,rotate_trace _ _ hU,
      rotate_norm _ _ hU,rotate_norm _ _ hU,rotate_norm _ _ hU] at h
  exact h

/-- Exponentiated (P31) also covers singular matrices. -/
theorem det_upper (A E : Mat n) :
    ‖(1+(A+E)).det‖ ≤ Real.exp ((A+E).trace.re - (A^2).trace.re / 2 +
      6*(‖A^2‖+‖E‖)*(‖A‖+‖E‖)) := by
  by_cases hd : (1+(A+E)).det = 0
  · rw [hd,norm_zero]
    exact (Real.exp_pos _).le
  exact (Real.log_le_iff_le_exp (norm_pos_iff.mpr hd)).mp (log_det_upper A E hd)
end
end Pressure

#print axioms Pressure.log_det_upper
#print axioms Pressure.det_upper
