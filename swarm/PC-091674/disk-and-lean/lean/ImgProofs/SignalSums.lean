import ImgProofs.BalancedSignals

noncomputable section
namespace Img.Proofs
open scoped InnerProductSpace
variable {m : ℕ} {δ c : ℝ} {A : Square m}

def assembly (S : BalancedSignals m δ) (A : Square m) (i : Fin m) (c : ℝ) : ModeOp (6*m) :=
  (c:ℂ) • (∑ j, (A i j:ℂ) • S.L j)

theorem assembly_symm (S : BalancedSignals m δ) (A : Square m) (i : Fin m) (c : ℝ) :
    (assembly S A i c).IsSymmetric := by
  apply real_symmetric
  intro x y
  rw [LinearMap.sum_apply,LinearMap.sum_apply,sum_inner,inner_sum]
  exact Finset.sum_congr rfl fun j _ => real_symmetric _ (S.symm j) x y

theorem assembly_signal (S : BalancedSignals m δ) (A : Square m) (i : Fin m) (c u : ℝ) :
    signal (assembly S A i c) δ u = c * act A (fun j => signal (S.L j) δ u) i := by
  simp only [signal,assembly,LinearMap.smul_apply,LinearMap.sum_apply,inner_smul_right,inner_sum,
    Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero,Complex.re_sum,act,dot]

theorem assembly_bound (S : BalancedSignals m δ) (hr : rowBound A 4) (i : Fin m)
    (hc : 0 ≤ c) {b : ℝ} (hb : 0 ≤ b) (v : ModeSpace (6*m))
    (h : ∀ j, ‖S.L j v‖ ≤ b) :
    ‖assembly S A i c v‖ ≤ c*(4*b) := by
  rw [assembly,LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hc,
    LinearMap.sum_apply]
  apply mul_le_mul_of_nonneg_left _ hc
  apply (norm_sum_le _ _).trans
  apply le_trans _ (mul_le_mul_of_nonneg_right (hr i) hb)
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun j _ => ?_
  rw [LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs]
  exact mul_le_mul_of_nonneg_left (h j) (abs_nonneg _)

theorem assembly_shot (S : BalancedSignals m δ) (hr : rowBound A 4)
    (i : Fin m) (hc : 0 ≤ c) : shotNorm (assembly S A i c) δ ≤ c*(8*90^3) := by
  apply csSup_le ⟨_, Set.mem_range_self (⟨0,by norm_num⟩ : Point)⟩
  rintro _ ⟨u,rfl⟩
  exact (assembly_bound S hr i hc (by norm_num : (0:ℝ) ≤ 2*90^3) _ (fun j => S.shot j u)).trans
    (by norm_num)

theorem assembly_op (S : BalancedSignals m δ) (hd : Width δ) (hr : rowBound A 4)
    (i : Fin m) (hc : 0 ≤ c) : opNorm (assembly S A i c) ≤ c*(8*90^2 / scale δ (m/2)) := by
  have hl := scale_pos hd.1 (m/2)
  apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
  intro v
  exact (assembly_bound S hr i hc (by positivity : 0 ≤ 2*90^2 / scale δ (m/2) * ‖v‖)
    v (fun j => (S.op j v).trans (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_left (by norm_num) hl (scale_anti hd
        (show degree j/2 ≤ m/2 by unfold degree; omega))) (norm_nonneg _)))).trans_eq (by ring)

end Img.Proofs
