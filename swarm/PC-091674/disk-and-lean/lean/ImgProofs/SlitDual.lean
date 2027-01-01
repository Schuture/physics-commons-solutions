import ImgProofs.DualCoordinates

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem mean_square {J : Type} [Fintype J] {w : J → ℝ} (hw : IsLaw w) (f : J → ℝ) :
    ev w f ^2 ≤ ev w (fun j => f j^2) := by
  have h (j) : 2*ev w f*f j ≤ f j^2 + ev w f^2 := by nlinarith [sq_nonneg (f j-ev w f)]
  have he := ev_mono hw h
  rw [ev_mul,ev_add,ev_const hw] at he
  linarith

theorem slit_dual (hm : 0 < m) (hd : Width δ) (hz : 0 < z) :
    Nonempty (DualContrast m δ z) := by
  obtain ⟨J,hJ,w,a,hw,hg⟩ := dual_weights hm hd hz
  let g := ∑ j, w j • (a j).val.2
  have he (K) : g K = ∑ j, w j * (a j).val.2 K := by
    simp only [g,LinearMap.sum_apply,LinearMap.smul_apply,smul_eq_mul]
  obtain ⟨h,h1,h2,h3⟩ := dual_coordinates hm hd z g (fun K h => (hg K h).trans (he K).symm)
  refine ⟨⟨h,h1,h2,J,w,hw,fun j => (a j).val.1,fun K hs hp => ?_⟩⟩
  have h4 := h3 K ⟨hs,hp⟩
  rw [he] at h4
  have hu := (mean_square hw (fun j => (a j).val.2 K)).trans (ev_mono hw
    (fun j => (a j).property K))
  rw [ev_add,ev_const hw] at hu
  change (slitT m δ z * modeRead K δ h)^2 ≤ _
  rw [show slitT m δ z * modeRead K δ h = 2 * ev w (fun j => (a j).val.2 K)
    by unfold ev; linarith only [h4], mul_pow]
  rw [show (2:ℝ)^2=4 by norm_num]
  exact mul_le_mul_of_nonneg_left hu (by norm_num : (0:ℝ) ≤ 4)

theorem dual_bound (D : DualContrast m δ z) (hz : 0 ≤ z) (K : ModeOp (6*m))
    (hs : K.IsSymmetric) (hp : modeParity K m) :
    |slitT m δ z * modeRead K δ D.h| ≤ 2 * (shotNorm K δ + √z * opNorm K) := by
  have ho : 0 ≤ opNorm K := norm_nonneg _
  have ht := shot_nn K δ
  have hh := ev_bound D.law (f:=fun j => ‖K (projected (6*m) δ (D.p j).val)‖^2)
    (fun j => pow_le_pow_left₀ (norm_nonneg _) (shot_bound K δ (D.p j)) 2)
  apply le_of_sq_le_sq _ (by positivity)
  rw [sq_abs]
  apply (D.domination K hs hp).trans
  rw [mul_pow,add_sq,mul_pow (√z),sq_sqrt hz]
  unfold ev at hh
  linarith only [hh,mul_nonneg ht (mul_nonneg (sqrt_nonneg z) ho)]

end Img.Proofs
