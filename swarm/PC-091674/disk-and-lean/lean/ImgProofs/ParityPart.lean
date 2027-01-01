import ImgProofs.DualContrast

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k m : ℕ} {δ z : ℝ}

def modeMirror (k : ℕ) : ModeOp k := ⟨⟨reflectMode,reflect_add⟩,reflect_smul⟩

def conjugated (K : ModeOp k) := (modeMirror k).comp (K.comp (modeMirror k))

def parityPart (m : ℕ) (K : ModeOp k) : ModeOp k :=
  (1/2:ℂ) • (K + ((-1:ℂ)^m) • conjugated K)

theorem reflect_twice (v : ModeSpace k) : reflectMode (reflectMode v) = v := by
  ext i : 1
  change (-1:ℂ)^i.val * ((-1:ℂ)^i.val * v i) = v i
  rw [← mul_assoc,← mul_pow]; norm_num

theorem reflect_norm (v : ModeSpace k) : ‖reflectMode v‖ = ‖v‖ := by
  apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  simp only [PiLp.norm_sq_eq_of_L2,reflectMode]
  exact Finset.sum_congr rfl fun i _ => by
    change ‖(-1:ℂ)^i.val * v i‖^2 = _
    simp [norm_pow]

theorem part_action (m : ℕ) (K : ModeOp k) (v : ModeSpace k) :
    parityPart m K v = (1/2:ℂ) • (K v + (-1:ℂ)^m • reflectMode (K (reflectMode v))) := rfl

theorem part_parity (K : ModeOp k) (m : ℕ) : modeParity (parityPart m K) m := by
  intro v
  rw [part_action,part_action,reflect_smul,reflect_add,reflect_smul,reflect_twice,reflect_twice,
    smul_comm ((-1:ℂ)^m),smul_add ((-1:ℂ)^m),smul_smul ((-1:ℂ)^m),← mul_pow]
  norm_num
  rw [add_comm]

theorem part_sum (K : ModeOp k) (m : ℕ) : parityPart m K + parityPart (m+1) K = K := by
  ext v i
  rw [LinearMap.add_apply,part_action,part_action,pow_succ]
  simp only [PiLp.add_apply,PiLp.smul_apply,smul_eq_mul]
  ring

theorem part_symmetric {K : ModeOp k} (hs : K.IsSymmetric) (m : ℕ) :
    (parityPart m K).IsSymmetric := by
  intro x y
  rw [part_action,part_action,inner_smul_left,inner_smul_right,inner_add_left,inner_add_right,
    inner_smul_left,inner_smul_right,← reflect_inner (K _),hs,hs,reflect_inner x]
  simp only [map_div₀,map_neg,map_one,map_pow,map_ofNat]

theorem part_bound (K : ModeOp k) (m : ℕ) (v : ModeSpace k) :
    ‖parityPart m K v‖^2 ≤ (‖K v‖^2 + ‖K (reflectMode v)‖^2)/2 := by
  rw [part_action,norm_smul,norm_div,norm_one,show ‖(2:ℂ)‖=2 by norm_num]
  apply (pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_left
    (norm_add_le _ _) (by norm_num : (0:ℝ) ≤ 1/2)) 2).trans
  rw [norm_smul,norm_pow,norm_neg,norm_one,one_pow,one_mul,reflect_norm]
  nlinarith only [sq_nonneg (‖K v‖-‖K (reflectMode v)‖)]

theorem part_op (K : ModeOp k) (m : ℕ) : opNorm (parityPart m K) ≤ opNorm K := by
  have hp : 0 ≤ opNorm K := norm_nonneg _
  apply ContinuousLinearMap.opNorm_le_bound _ hp
  intro v
  apply le_of_sq_le_sq _ (by positivity)
  apply (part_bound K m v).trans
  have h := pow_le_pow_left₀ (norm_nonneg _) (operator_action K (reflectMode v)) 2
  rw [reflect_norm] at h
  linarith only [h,pow_le_pow_left₀ (norm_nonneg _) (operator_action K v) 2]

theorem part_contrast (hd : Width δ) (D : DualContrast m δ z) (K : ModeOp (6*m)) :
    modeRead (parityPart m K) δ D.h = modeRead K δ D.h := by
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases he : degree i%2=m%2
  · have hn : degree i%2 ≠ (m+1)%2 := by omega
    have hh := congrArg (linearMoment (6*m) δ (degree i)) (part_sum K m)
    have hz' : linearMoment _ δ (degree i) (parityPart (m+1) K) = 0 :=
      parity_zero hd (part_parity _ _) hn
    rw [map_add,hz',add_zero] at hh
    exact congrArg (D.h i * ·) hh
  simp only [D.parity _ he,zero_mul]

end Img.Proofs
