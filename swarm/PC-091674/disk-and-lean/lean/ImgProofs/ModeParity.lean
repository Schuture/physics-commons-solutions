import ImgProofs.QuantumSharp
import ImgProofs.Observation

noncomputable section
namespace Img.Proofs
open scoped InnerProductSpace ComplexConjugate
variable {k a b : ℕ} {δ : ℝ}

theorem sign_parity (h : a%2 = b%2) : (-1:ℂ)^a = (-1:ℂ)^b := by
  have he (j : ℕ) : (-1:ℂ)^j = (-1:ℂ)^(j%2) := by
    conv_lhs => rw [← Nat.mod_add_div j 2,pow_add,pow_mul]
    norm_num
  exact (he a).trans (by rw [h,← he b])

theorem rotated_parity (hd : Width δ) (j : Fin (k+1)) :
    reflectMode (rotatedBasis k δ j) = (-1:ℂ)^j.val • rotatedBasis k δ j := by
  obtain ⟨D⟩ := dual_exists hd j
  ext i : 1
  change (-1:ℂ)^i.val * rotatedBasis k δ j i = (-1:ℂ)^j.val * rotatedBasis k δ j i
  by_cases h : i.val%2 = j.val%2
  · rw [sign_parity h]
  have hc := congrArg (fun v : ModeSpace k => v i) D.rotation
  change (D.ell:ℂ)*rotatedBasis k δ j i = (D.v i:ℂ) at hc
  rw [D.parity i h,Complex.ofReal_zero] at hc
  rw [(mul_eq_zero.mp hc).resolve_left (Complex.ofReal_ne_zero.mpr D.pos.ne'),mul_zero,mul_zero]

theorem reflect_smul (c : ℂ) (x : ModeSpace k) :
    reflectMode (c • x) = c • reflectMode x := by
  ext i : 1
  change (-1:ℂ)^i.val * (c*x i) = c * ((-1:ℂ)^i.val * x i)
  ring

theorem reflect_add (x y : ModeSpace k) :
    reflectMode (x+y) = reflectMode x + reflectMode y := by
  ext i : 1
  exact mul_add _ _ _

theorem reflect_inner (v x : ModeSpace k) : ⟪v,reflectMode x⟫_ℂ = ⟪reflectMode v,x⟫_ℂ := by
  simp only [PiLp.inner_apply,RCLike.inner_apply,reflectMode,
    map_mul,map_pow,map_neg,map_one]
  apply Finset.sum_congr rfl
  intros
  ring

theorem parity_pair (v w : ModeSpace k)
    (ha : reflectMode v = (-1:ℂ)^a • v) (hb : reflectMode w = (-1:ℂ)^b • w)
    (c : ℝ) : modeParity ((c:ℂ) • pairOperator v w) (a+b) := by
  intro x
  simp only [LinearMap.smul_apply,pair_apply,reflect_inner,reflect_smul,reflect_add,
    ha,hb,inner_smul_left,map_pow,map_neg,map_one,pow_add]
  simp only [smul_add,smul_smul]
  congr 2 <;> ring

end Img.Proofs
