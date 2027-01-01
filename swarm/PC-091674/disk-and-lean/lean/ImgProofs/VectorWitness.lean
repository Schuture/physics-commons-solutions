import ImgProofs.EvenSupport
import ImgProofs.ParityPart
import ImgProofs.ScoreHermitian

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k m : ℕ} {δ z : ℝ}

structure SupportAtom (k : ℕ) where
  p : Point
  v : ModeSpace k
  y : ModeSpace k
  u : ModeSpace k
  unit : ‖v‖ = 1
  hy : ‖y‖ ≤ 1
  hu : ‖u‖ ≤ 1
  one : y = 0 ∨ u = 0

def atomEval (δ z : ℝ) (t : SupportAtom k) :=
  evalOp t.y (projected k δ t.p.val) + √z • evalOp t.u t.v

theorem atom_formula (K : ModeOp k) (δ z : ℝ) (t : SupportAtom k) :
    atomEval δ z t K = (⟪t.y,K (projected k δ t.p.val)⟫_ℂ).re + √z * (⟪t.u,K t.v⟫_ℂ).re := rfl

theorem atom_bound (K : ModeOp k) (δ : ℝ) (hz : 0 ≤ z) (t : SupportAtom k) :
    (atomEval δ z t K)^2 ≤ ‖K (projected k δ t.p.val)‖^2 + z * opNorm K^2 := by
  have he (x y : ModeSpace k) (hy : ‖y‖ ≤ 1) :
      (⟪y,K x⟫_ℂ).re^2 ≤ ‖K x‖^2 := by
    rw [← sq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) ((Complex.abs_re_le_norm _).trans
      ((norm_inner_le_norm _ _).trans (mul_le_of_le_one_left (norm_nonneg _) hy))) _
  rw [atom_formula]
  rcases t.one with h|h
  · rw [h,inner_zero_left,Complex.zero_re,zero_add,mul_pow,sq_sqrt hz]
    exact le_add_of_nonneg_of_le (sq_nonneg _) (mul_le_mul_of_nonneg_left
      ((he t.v t.u t.hu).trans (pow_le_pow_left₀ (norm_nonneg _)
        (by simpa only [t.unit,mul_one] using operator_action K t.v : ‖K t.v‖ ≤ opNorm K) 2)) hz)
  rw [h,inner_zero_left,Complex.zero_re,mul_zero,add_zero]
  exact (he _ _ t.hy).trans (le_add_of_nonneg_right (by positivity))

theorem polar_unit (x : ModeSpace k) :
    ∃ y : ModeSpace k, ‖y‖ = 1 ∧ (⟪y,x⟫_ℂ).re = ‖x‖ := by
  by_cases hx : x = 0
  · exact ⟨axis 0,axis_norm _,by simp [hx]⟩
  have h := norm_pos_iff.mpr hx
  refine ⟨‖x‖⁻¹ • x,?_,?_⟩
  · rw [norm_smul,Real.norm_eq_abs,abs_of_pos (by positivity),inv_mul_cancel₀ h.ne']
  rw [← Complex.coe_smul,inner_smul_left,Complex.conj_ofReal,inner_self_eq_norm_sq_to_K]
  change (((‖x‖⁻¹:ℝ):ℂ) * (‖x‖:ℂ)^2).re = _
  rw [← Complex.ofReal_pow,← Complex.ofReal_mul,Complex.ofReal_re]
  field_simp

theorem atoms_control (K : ModeOp k) {r : ℝ} (h : ∀ t, atomEval δ z t K ≤ r) :
    max (shotNorm K δ) (√z * opNorm K) ≤ r := by
  have hs : shotNorm K δ ≤ r := by
    apply csSup_le ⟨_,Set.mem_range_self (⟨0,by norm_num⟩ : Point)⟩
    rintro _ ⟨p,rfl⟩
    obtain ⟨y,hy,he⟩ := polar_unit (K (projected k δ p.val))
    have ht := h ⟨p,axis 0,y,0,axis_norm _,hy.le,by simp,Or.inr rfl⟩
    simpa only [atom_formula,he,inner_zero_left,Complex.zero_re,mul_zero,add_zero] using ht
  have hr := (shot_nn K δ).trans hs
  refine max_le hs ?_
  rcases (sqrt_nonneg z).eq_or_lt with h0|h0
  · rw [← h0,zero_mul]; exact hr
  rw [mul_comm,← le_div_iff₀ h0]
  apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
  intro v
  change ‖K v‖ ≤ _
  by_cases hv : v = 0
  · simp [hv]
  have hp := norm_pos_iff.mpr hv
  let u := ‖v‖⁻¹ • v
  have hu : ‖u‖ = 1 := by
    unfold u
    rw [norm_smul,Real.norm_eq_abs,
      abs_of_pos (by positivity),inv_mul_cancel₀ hp.ne']
  obtain ⟨y,hy,he⟩ := polar_unit (K u)
  have ht := h ⟨⟨0,by norm_num⟩,u,0,y,hu,by simp,hy.le,Or.inl rfl⟩
  have ha : √z * ‖K u‖ ≤ r := by
    simpa only [atom_formula,he,inner_zero_left,Complex.zero_re,zero_add] using ht
  have hs' : ‖K u‖ = ‖v‖⁻¹ * ‖K v‖ := by
    unfold u
    rw [← Complex.coe_smul,map_smul,Complex.coe_smul,norm_smul,Real.norm_eq_abs,abs_of_pos (by positivity)]
  rw [hs'] at ha
  field_simp at ha ⊢
  linarith

end Img.Proofs
