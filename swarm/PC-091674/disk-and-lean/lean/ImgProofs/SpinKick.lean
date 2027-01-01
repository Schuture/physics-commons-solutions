import ImgProofs.SpinInverse

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k : ℕ} {z : ℝ}

theorem phase_step (hz : 0 ≤ z) (hz' : z ≤ 1/64) :
    ∃ c : ℂ, ‖c‖^2 = z ∧ ‖1+c‖ = 1 := by
  let c : ℂ := ⟨-z/2,√(z-z^2/4)⟩
  have hh : 0 ≤ z-z^2/4 := by nlinarith
  refine ⟨c,?_,?_⟩
  · rw [Complex.sq_norm,Complex.normSq_apply]
    change (-z/2)*(-z/2) + √(z-z^2/4)*√(z-z^2/4) = _
    rw [mul_self_sqrt hh]; ring
  apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
  rw [Complex.sq_norm,Complex.normSq_apply,Complex.add_re,Complex.one_re,
    Complex.add_im,Complex.one_im,zero_add]
  change (1 + -z/2)*(1 + -z/2)+√(z-z^2/4)*√(z-z^2/4) = _
  rw [mul_self_sqrt hh]; ring

theorem kick_exists (w : ModeSpace k) (hw : 0 < ‖w‖)
    (c : ℂ) (hc : ‖1+c‖ = 1) :
    ∃ U : Spin k, spinSize U ≤ ‖c‖ ∧
      ∀ x, U.U x = x + (c*⟪w,x⟫_ℂ/(‖w‖:ℂ)^2) • w := by
  let P (x : ModeSpace k) := (⟪w,x⟫_ℂ/(‖w‖:ℂ)^2) • w
  have hP (x : ModeSpace k) : ⟪P x,x-P x⟫_ℂ = 0 := by
    unfold P
    rw [inner_smul_left,inner_sub_right,inner_smul_right,inner_self_eq_norm_sq_to_K]
    change _ * (⟪w,x⟫_ℂ - _ * (‖w‖:ℂ)^2) = 0
    rw [div_mul_cancel₀ _ (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hw.ne') : (‖w‖:ℂ)^2 ≠ 0),sub_self,mul_zero]
  have h (x) (a : ℂ) : ‖a • P x + (x-P x)‖^2 = (‖a‖ * ‖P x‖)^2 + ‖x-P x‖^2 := by
    rw [norm_add_sq (𝕜:=ℂ),inner_smul_left,hP,mul_zero,norm_smul]
    simp
  have h1 (x) : ‖x‖^2 = ‖P x‖^2 + ‖x-P x‖^2 := by
    simpa using h x 1
  let L : ModeSpace k →ₗ[ℂ] ModeSpace k :=
    { toFun := fun x => x + c • P x
      map_add' := by
        intro x y
        simp only [P,inner_add_right,add_div,add_smul,smul_add]
        abel
      map_smul' := by
        intro a x
        simp only [P,inner_smul_right,smul_add,smul_smul,RingHom.id_apply]
        rw [mul_div_assoc,mul_left_comm] }
  have hL (x) : ‖L x‖ = ‖x‖ := by
    apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    have he : L x = (1+c) • P x + (x-P x) := by
      change x + c • P x = _
      rw [add_smul,one_smul]; abel
    rw [he,h,hc,one_mul,← h1]
  let V : ModeSpace k →ₗᵢ[ℂ] ModeSpace k := ⟨L,hL⟩
  let U := LinearIsometryEquiv.ofSurjective V
    (LinearMap.surjective_of_injective (f:=L) V.injective)
  refine ⟨spinOf U,?_,fun x => ?_⟩
  · apply ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg _)
    intro x
    change ‖(x + c • P x) - x‖ ≤ _
    rw [add_sub_cancel_left,norm_smul]
    exact mul_le_mul_of_nonneg_left (le_of_sq_le_sq (by linarith only [h1 x,sq_nonneg ‖x-P x‖])
      (norm_nonneg _)) (norm_nonneg _)
  change x + c • P x = _
  unfold P; rw [smul_smul,mul_div_assoc]

theorem bright_kick (v : ModeSpace k) (hv : ‖v‖ = 1) (hz : 0 ≤ z) (hz' : z ≤ 1/64) :
    ∃ A : Spin k, spinSize A^2 ≤ z ∧
      (∃ b : ℂ, ‖b‖ ≤ 12 ∧ (√z:ℂ) • v =
        b • A.U (axis 0) - (b+2*↑(√z)) • axis 0) ∧
      ∀ x, ‖x‖ = 1 → ∃ d : ℂ, ‖d‖ ≤ 3 ∧
        A.U x = x + d • (A.U (axis 0) - axis 0) := by
  let u : ModeSpace k := axis 0
  let w := (2:ℂ) • u + v
  have hu : ‖u‖ = 1 := axis_norm _
  have ha : ‖(2:ℂ) • u‖ = 2 := by rw [norm_smul,hu]; norm_num
  have hb : 1 ≤ ‖w‖ := by
    have h := norm_add_le w (-v)
    unfold w at *
    rw [add_neg_cancel_right,norm_neg,hv,ha] at h
    linarith
  have hh : ‖w‖ ≤ 3 := (norm_add_le _ _).trans (by rw [ha,hv]; norm_num)
  have hi : 1 ≤ ‖⟪w,u⟫_ℂ‖ := by
    have h0 : ⟪w,u⟫_ℂ = 2 + ⟪v,u⟫_ℂ := by
      unfold w
      rw [inner_add_left,inner_smul_left,inner_self_eq_norm_sq_to_K,hu]
      norm_num [map_ofNat]
    have h := norm_add_le ⟪w,u⟫_ℂ (-⟪v,u⟫_ℂ)
    rw [h0,add_neg_cancel_right,norm_neg] at h
    have hx := norm_inner_le_norm (𝕜:=ℂ) v u
    rw [hv,hu] at hx
    rw [h0]; norm_num at h; linarith
  have hw : 0 < ‖w‖ := by linarith
  have hn : ⟪w,u⟫_ℂ ≠ 0 := norm_pos_iff.mp (by linarith)
  obtain ⟨c,hc,hc'⟩ := phase_step hz hz'
  obtain ⟨A,hA,he⟩ := kick_exists w hw c hc'
  refine ⟨A,(pow_le_pow_left₀ (show 0 ≤ spinSize A from norm_nonneg _) hA 2).trans_eq hc,?_,?_⟩
  · rcases hz.eq_or_lt with hx|hx
    · rw [← hx]
      exact ⟨0,by norm_num,by simp⟩
    let b : ℂ := (√z:ℂ)*(‖w‖:ℂ)^2/(c*⟪w,u⟫_ℂ)
    have hy : ‖c‖ = √z := by rw [← hc,sqrt_sq (norm_nonneg _)]
    have hcz : c ≠ 0 := norm_pos_iff.mp (hy.symm ▸ sqrt_pos_of_pos hx)
    refine ⟨b,?_,?_⟩
    · unfold b
      rw [norm_div,norm_mul,norm_mul,norm_pow,Complex.norm_real,Complex.norm_real,
        Real.norm_eq_abs,Real.norm_eq_abs,abs_of_nonneg (sqrt_nonneg _),abs_of_nonneg (norm_nonneg _),hy]
      rw [div_le_iff₀ (mul_pos (sqrt_pos_of_pos hx) (by linarith))]
      nlinarith only [mul_le_mul_of_nonneg_left (show ‖w‖^2 ≤ 12*‖⟪w,u⟫_ℂ‖ by
        nlinarith) (sqrt_nonneg z)]
    change _ = b • A.U u - (b+_) • u
    have hx' : b*(c*⟪w,u⟫_ℂ/(‖w‖:ℂ)^2) = (√z:ℂ) := by unfold b; have : (‖w‖:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hw.ne'; field_simp
    rw [he,smul_add,smul_smul,hx']
    unfold w
    rw [smul_add,smul_smul,mul_comm (↑(√z):ℂ) 2,add_smul]
    abel
  intro x hx
  refine ⟨⟪w,x⟫_ℂ/⟪w,u⟫_ℂ,?_,?_⟩
  · rw [norm_div,div_le_iff₀ (by linarith)]
    have h := norm_inner_le_norm (𝕜:=ℂ) w x
    rw [hx] at h; linarith
  change _ = x + _ • (A.U u - u)
  rw [he,he,add_sub_cancel_left,smul_smul]
  congr 2
  field_simp

end Img.Proofs
