import ImgDefs.DualContrast
import ImgProofs.ModeReflection
import ImgProofs.ExactAssembly

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
open scoped InnerProductSpace
variable {k m : ℕ} {δ : ℝ} {K : ModeOp k}

def evalOp (v x : ModeSpace k) : ModeOp k →ₗ[ℝ] ℝ where
  toFun K := (⟪v,K x⟫_ℂ).re
  map_add' K L := by simp [inner_add_right]
  map_smul' c K := by
    simp only [LinearMap.smul_apply,smul_eq_mul,RingHom.id_apply,← Complex.coe_smul,
      inner_smul_right,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero]

theorem eval_signal (K : ModeOp k) (δ u : ℝ) :
    signal K δ u = evalOp (projected k δ u) (projected k δ u) K := rfl

def linearMoment (k : ℕ) (δ : ℝ) (j : ℕ) : ModeOp k →ₗ[ℝ] ℝ where
  toFun K := noiseMoment K δ j
  map_add' K L := by
    have he (u) : signal (K+L) δ u = signal K δ u + signal L δ u := map_add (evalOp _ _) _ _
    simp only [noiseMoment,he,mul_add]
    exact arc_add ((chebC_cont _).mul (signal_cont _ _)) ((chebC_cont _).mul (signal_cont _ _))
  map_smul' c K := by
    have he (u) : signal (c • K) δ u = c * signal K δ u := map_smul (evalOp _ _) _ _
    simp only [noiseMoment,he,mul_left_comm (chebC _ _) c,RingHom.id_apply,smul_eq_mul]
    exact arc_mul _ (fun u => chebC j u * signal K δ u)

theorem parity_add {L : ModeOp k} (hK : modeParity K m) (hL : modeParity L m) :
    modeParity (K+L) m := by
  intro v
  rw [LinearMap.add_apply,reflect_add,hK,hL,LinearMap.add_apply,smul_add]

theorem parity_smul (h : modeParity K m) (c : ℝ) : modeParity (c • K) m := by
  intro v
  rw [LinearMap.smul_apply,LinearMap.smul_apply,← Complex.coe_smul,reflect_smul,h v,← Complex.coe_smul,smul_comm]

def paritySpace (k m : ℕ) : Submodule ℝ (ModeOp k) where
  carrier := {K | K.IsSymmetric ∧ modeParity K m}
  zero_mem' := by
    refine ⟨fun x y => by simp,fun x => ?_⟩
    ext i
    simp [reflectMode]
  add_mem' {x y} hx hy := ⟨hx.1.add hy.1,parity_add hx.2 hy.2⟩
  smul_mem' c x hx := by
    refine ⟨?_,parity_smul hx.2 c⟩
    intro u v
    simp only [LinearMap.smul_apply,← Complex.coe_smul,inner_smul_left,inner_smul_right,
      Complex.conj_ofReal,hx.1 u v]

def cleanSpace (k m : ℕ) (δ : ℝ) : Submodule ℝ (ModeOp k) where
  carrier := {K | K ∈ paritySpace k m ∧ ∀ j, 1 ≤ j → j < m → linearMoment k δ j K = 0}
  zero_mem' := ⟨Submodule.zero_mem _,fun _ _ _ => map_zero _⟩
  add_mem' {x y} hx hy := ⟨Submodule.add_mem _ hx.1 hy.1,fun j hj hj' => by
    rw [map_add,hx.2 _ hj hj',hy.2 _ hj hj',zero_add]⟩
  smul_mem' c x hx := ⟨Submodule.smul_mem _ _ hx.1,fun j hj hj' => by
    rw [map_smul,hx.2 _ hj hj',smul_zero]⟩

theorem parity_zero (hd : Width δ) (h : modeParity K m) {j : ℕ} (hj : j%2 ≠ m%2) :
    noiseMoment K δ j = 0 := by
  apply arc_odd ((chebC_cont _).mul (signal_cont _ _))
  intro u
  rw [Pi.mul_apply,Pi.mul_apply,cheb_reflect,signal_reflect hd h,mul_mul_mul_comm,← pow_add]
  have he : Odd (j+m) := ⟨(j+m)/2,by omega⟩
  rw [he.neg_one_pow,neg_one_mul]

end Img.Proofs
