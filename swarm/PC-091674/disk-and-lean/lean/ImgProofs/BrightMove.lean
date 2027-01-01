import ImgProofs.SpinKick
import ImgProofs.StraySource

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace ComplexConjugate
variable {k : ℕ} {x y : ModeSpace k} {z : ℝ}

def lamp (k : ℕ) : ModeSpace k := axis 0

def idle (k : ℕ) := spinOf (LinearIsometryEquiv.refl ℂ (ModeSpace k))

theorem idle_size (k : ℕ) : spinSize (idle k) = 0 := by
  change opNorm ((LinearMap.id : ModeOp k) - LinearMap.id) = 0
  simp [opNorm]

theorem lamp_center (δ : ℝ) (k : ℕ) : legSynth (lamp k) = plane δ 0 := by
  ext t : 1
  rw [synth_eval]
  simp [lamp,axis,Pi.single_apply,plane,phaseWave,legField,phasedLeg,legCoord,legendre]

def brightInput (x : ModeSpace k) := bare (legSynth x)

def lampCost (r : ℝ) := 2*(100*r)^2

theorem eval_add (x y z : ModeSpace k) (K : ModeOp k) :
    evalOp y (x+z) K = evalOp y x K + evalOp y z K := by
  simp only [evalOp,LinearMap.coe_mk,AddHom.coe_mk,map_add,inner_add_right,Complex.add_re]

theorem eval_scale (x y : ModeSpace k) (c : ℝ) (K : ModeOp k) :
    evalOp y (c • x) K = c * evalOp y x K := by
  change (⟪y,K (c • x)⟫_ℂ).re = _
  rw [← Complex.coe_smul,map_smul,inner_smul_right,Complex.mul_re,Complex.ofReal_re,
    Complex.ofReal_im,zero_mul,sub_zero]; rfl

theorem move_lamp (hx : ‖x‖ = 1) (hy : ‖y‖ ≤ 1) {b : ℂ} (hb : ‖b‖ ≤ 100) (r : ℝ) :
    Movement (brightInput x) 1 0 (lampCost r) (fun K => 2*r*evalOp y (b • x) K) := by
  let v := (1/100:ℝ) • (conj b • y)
  have hv : ‖v‖ ≤ 1 := by
    unfold v
    rw [norm_smul,norm_smul,Complex.norm_conj,Real.norm_eq_abs,abs_of_pos (by norm_num)]
    linarith only [(mul_le_of_le_one_right (norm_nonneg _) hy).trans hb]
  have he (K : ModeOp k) : evalOp v x K = 1/100 * evalOp y (b • x) K := by
    change (⟪v,K x⟫_ℂ).re = 1/100 * (⟪y,K (b • x)⟫_ℂ).re
    unfold v
    rw [← Complex.coe_smul,inner_smul_left,inner_smul_left,map_smul,inner_smul_right,
      Complex.conj_ofReal,starRingEnd_self_apply,Complex.mul_re,Complex.ofReal_re,
      Complex.ofReal_im,zero_mul,sub_zero]
  have hp : beamPair (legSynth x) (legSynth x) = 1 := by
    rw [beamPair_self,← field_energy,synth_isometry,hx,one_pow]
  have h := beam_shift hp hx.le hv (by simp :
    ‖fieldL2 (legSynth x)-fieldL2 (legSynth x)‖ ≤ 0) zero_le_one (100*r)
  rw [show (fun K => 2*r*evalOp y (b • x) K) =
    fun K => 2*(100*r)*evalOp v x K by funext K; rw [he]; ring]
  simpa only [zero_add,mul_zero] using! h

def trio (x y : ModeSpace k) :=
  (1/4:ℝ) • brightInput x + (1/4:ℝ) • brightInput y + (1/2:ℝ) • brightInput (lamp k)

theorem trio_shift (hx : ‖x‖ = 1) (hy : ‖y‖ = 1)
    {u : ModeSpace k} (hu : ‖u‖ ≤ 1) {b d : ℂ}
    (hb : ‖b‖ ≤ 12) (hd : ‖d‖ ≤ 3) (hz : z ≤ 1/64) (r : ℝ) :
    Movement (trio x y) 1 0 (lampCost r) (fun K => 2*r*evalOp u
      (b • x + d • y + (-(b+2*↑(√z)+d)) • lamp k) K) := by
  let f := -(b+2*↑(√z)+d)
  have hf : ‖f‖ ≤ 18 := by
    unfold f
    rw [norm_neg]
    have hs : √z ≤ 1 := sqrt_le_iff.mpr ⟨by norm_num,by linarith⟩
    apply (norm_add_le _ _).trans
    apply (add_le_add (norm_add_le _ _) hd).trans
    rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (sqrt_nonneg _)]
    norm_num; linarith
  have h1 : ‖(4:ℂ)*b‖ ≤ 100 := by rw [norm_mul]; norm_num; linarith
  have h2 : ‖(4:ℂ)*d‖ ≤ 100 := by rw [norm_mul]; norm_num; linarith
  have h3 : ‖(2:ℂ)*f‖ ≤ 100 := by rw [norm_mul]; norm_num; linarith
  have H := move_add (move_add
    (move_scale (by norm_num : (0:ℝ) ≤ 1/4) (move_lamp hx hu h1 r))
    (move_scale (by norm_num : (0:ℝ) ≤ 1/4) (move_lamp hy hu h2 r)))
    (move_scale (by norm_num : (0:ℝ) ≤ 1/2) (move_lamp (axis_norm 0) hu h3 r))
  have he (x : ModeSpace k) (c : ℂ) (a : ℝ) (K : ModeOp k) :
      evalOp u ((↑a*c) • x) K = a * evalOp u (c • x) K := by
    rw [← smul_smul,Complex.coe_smul,eval_scale]
  have h4 := he x b 4
  have h5 := he y d 4
  have h6 := he (lamp k) f 2
  norm_num at h4 h5 h6
  norm_num [show (axis (0 : Fin (k+1))) = lamp k from rfl,h4,h5,h6] at H
  unfold trio
  convert H using 1
  · ring
  · funext K; rw [eval_add,eval_add]; unfold f; ring

end Img.Proofs
