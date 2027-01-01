import ImgProofs.ModeParity

noncomputable section
namespace Img.Proofs
open scoped InnerProductSpace
variable {k m M j : ℕ} {δ : ℝ}

theorem real_symmetric {K : ModeOp k} (c : ℝ) (h : K.IsSymmetric) :
    ((c:ℂ) • K).IsSymmetric := by
  intro x y
  simp only [LinearMap.smul_apply,inner_smul_left,inner_smul_right,Complex.conj_ofReal,h x y]

theorem pair_size (v w x : ModeSpace k) (hv : ‖v‖ = 1) (hw : ‖w‖ = 1)
    {b : ℝ} (ha : ‖⟪v,x⟫_ℂ‖ ≤ b) (hb : ‖⟪w,x⟫_ℂ‖ ≤ b) :
    ‖pairOperator v w x‖ ≤ b := by
  rw [pair_apply,norm_smul,norm_div,norm_one,show ‖(2:ℂ)‖ = 2 by norm_num]
  apply (mul_le_mul_of_nonneg_left (norm_add_le _ _) (by norm_num : (0:ℝ) ≤ 1/2)).trans
  rw [norm_smul,norm_smul,hv,hw]
  linarith

def restrict_rotation {C : ℝ} (N : RotatedModes M δ C) (h : halfUp m ≤ halfUp M) :
    RotatedModes m δ C where
  A := N.A
  pass v := by
    apply le_trans _ (N.pass v)
    exact Finset.sum_le_sum_of_subset_of_nonneg
      (Finset.range_mono (Nat.succ_le_succ h)) (fun _ _ _ => sq_nonneg _)
  h := N.h
  realResponse := N.realResponse
  amplitude u j hj := N.amplitude u j (hj.trans h)
  ell := N.ell
  normalizer j hj := N.normalizer j (hj.trans h)
  e := N.e
  coeff j hj := N.coeff j (hj.trans h)
  expansion j hj := N.expansion j (hj.trans h)

theorem long_rotation (hd : Width δ) (m : ℕ) :
    ∃ N : RotatedModes m δ 90, ∀ u j, j ≤ halfUp m → ∀ hj : j < 6*m+1,
      ⟪rotatedBasis (6*m) δ ⟨j,hj⟩,projected (6*m) δ u.val⟫_ℂ = (N.h u j:ℂ) := by
  obtain ⟨H⟩ := mode_series hd (12*m)
  have he : halfUp (12*m) = 6*m := by unfold halfUp; omega
  have ht : halfUp m ≤ halfUp (12*m) := by unfold halfUp; omega
  let N := specifiedModes H hd (by norm_num)
  rw [show (90:ℝ) = 3*30 by norm_num]
  refine ⟨restrict_rotation N ht,fun u j hj hj' => ?_⟩
  change _ = (rotatedResponse (12*m) δ u j:ℂ)
  rw [← rotation_real H,mode_tap_apply,he,rotatedAmp,dite_eq_left hj']
  rfl

structure BalancedSignals (m : ℕ) (δ : ℝ) where
  N : RotatedModes m δ 90
  L : Fin m → ModeOp (6*m)
  symm : ∀ i, (L i).IsSymmetric
  mean : ∀ i (u : Point), signal (L i) δ u.val = idealPort δ N.ell (N.h u) i
  shot : ∀ i (u : Point), ‖L i (projected (6*m) δ u.val)‖ ≤ 2*90^3
  op : ∀ i v, ‖L i v‖ ≤ 2*90^2 / scale δ (degree i/2) * ‖v‖
  parity : ∀ i, modeParity (L i) (degree i)

theorem balanced_signals (hd : Width δ) (m : ℕ) :
    Nonempty (BalancedSignals m δ) := by
  obtain ⟨N,hN⟩ := long_rotation hd m
  have hk (j : ℕ) (hj : j ≤ halfUp m) : j < 6*m+1 := by unfold halfUp at hj; omega
  have ha (i : Fin m) : degree i/2 ≤ halfUp m := (lower_mode i).trans (mode_le i)
  let B := rotatedBasis (6*m) δ
  let v (i : Fin m) := B ⟨degree i/2,hk _ (ha i)⟩
  let w (i : Fin m) := B ⟨mode i,hk _ (mode_le i)⟩
  have hv (i) : ‖v i‖ = 1 := B.orthonormal.norm_eq_one _
  have hw (i) : ‖w i‖ = 1 := B.orthonormal.norm_eq_one _
  let L (i : Fin m) := (gain δ N.ell i:ℂ) • pairOperator (v i) (w i)
  have hg (i : Fin m) := gain_bound hd (by norm_num : (1:ℝ) ≤ 90) N.normalizer i
  refine ⟨N,L,fun i => real_symmetric _ (pair_symmetric _ _),?_,?_,?_,?_⟩
  · intro i u
    simp only [signal,L,LinearMap.smul_apply,inner_smul_right]
    rw [pair_mean _ _ _ (hN u _ (ha i) _) (hN u _ (mode_le i) _),← Complex.ofReal_mul,
      Complex.ofReal_re]
    rfl
  · intro i u
    have h (j) (hj : j ≤ halfUp m) (hl : degree i/2 ≤ j) :
        ‖⟪B ⟨j,hk _ hj⟩,projected (6*m) δ u.val⟫_ℂ‖ ≤ 90 * scale δ (degree i/2) := by
      rw [show ⟪B ⟨j,hk _ hj⟩,projected (6*m) δ u.val⟫_ℂ = (N.h u j:ℂ) from hN u _ hj _,
        Complex.norm_real,Real.norm_eq_abs]
      apply le_trans _ (mul_le_mul_of_nonneg_left (scale_anti hd hl) (by norm_num : (0:ℝ) ≤ 90))
      apply le_of_sq_le_sq _ (mul_nonneg (by norm_num) (scale_pos hd.1 j).le)
      rw [sq_abs,mul_pow]
      exact N.amplitude u _ hj
    have hp := scale_pos hd.1 (degree i/2)
    simp only [L,LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs]
    apply (mul_le_mul (hg i) (pair_size _ _ _ (hv i) (hw i)
      (h _ (ha i) le_rfl) (h _ (mode_le i) (lower_mode i))) (norm_nonneg _) (by positivity)).trans
    field_simp
    norm_num
  · intro i x
    have h (y : ModeSpace (6*m)) (hy : ‖y‖ = 1) : ‖⟪y,x⟫_ℂ‖ ≤ ‖x‖ :=
      (norm_inner_le_norm y x).trans_eq (by rw [hy,one_mul])
    have hp := scale_pos hd.1 (degree i/2)
    simp only [L,LinearMap.smul_apply,norm_smul,Complex.norm_real,Real.norm_eq_abs]
    exact mul_le_mul (hg i)
      (pair_size _ _ _ (hv i) (hw i) (h _ (hv i)) (h _ (hw i))) (norm_nonneg _) (by positivity)

  · intro i
    have he : degree i/2 + mode i = degree i := by unfold mode halfUp; omega
    have h := parity_pair (v i) (w i)
      (rotated_parity hd ⟨degree i/2,hk _ (ha i)⟩)
      (rotated_parity hd ⟨mode i,hk _ (mode_le i)⟩) (gain δ N.ell i)
    exact he ▸ (show modeParity (L i) (degree i/2 + mode i) from h)

end Img.Proofs
