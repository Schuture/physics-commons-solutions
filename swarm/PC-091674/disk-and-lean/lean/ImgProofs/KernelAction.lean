import ImgProofs.PupilKernel

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace ComplexConjugate
attribute [local instance] slit_probability
variable {k : ℕ}

theorem kernel_action (K : ModeOp k) (v : Beam Point) :
    ⟪legProject k v,K (legProject k v)⟫_ℂ =
    ∫ p, opKernel K p * (conj (v p.1)*v p.2) ∂pupilSquare := by
  let f (i : Fin (k+1)) (s : Point) := legSynth (K (axis i)) s * conj (v s)
  let g (i : Fin (k+1)) (t : Point) := v t * conj (legField i.val t)
  have hi (i) : Integrable (fun p : Point × Point => f i p.1*g i p.2) pupilSquare :=
    compact_int (((((legSynth _).continuous.mul v.continuous.star).comp continuous_fst)).mul
      ((v.continuous.mul (legField _).continuous.star).comp continuous_snd))
  have hp (p) : opKernel K p * (conj (v p.1)*v p.2) = ∑ i, f i p.1*g i p.2 := by
    rw [opKernel,Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    unfold f g
    ring
  simp_rw [hp]
  rw [integral_finsetSum _ (fun i _ => hi i)]
  have hr : K (legProject k v) = ∑ i, K (legProject k v i • axis i) := by rw [← map_sum,axis_sum]
  rw [hr,inner_sum]
  apply Finset.sum_congr rfl
  intro i _
  unfold pupilSquare
  rw [integral_prod_mul (f i) (g i),map_smul,inner_smul_right,synth_dual,mul_comm]
  have he : legProject k v i = ∫ t, g i t ∂uniformSlit := by
    rw [proj_leg_inner,field_inner]
    simp [g,RCLike.inner_apply]
  rw [he]

def lagPoint (p : Point × Point) : Point :=
  ⟨(p.2.val-p.1.val)/2,by constructor <;> linarith [p.1.property.1,p.1.property.2,
    p.2.property.1,p.2.property.2]⟩

def lagWave (δ : ℝ) (u : Point) (p : Point × Point) :=
  phaseWave (2*(lagPoint p).val) (δ*u.val)

theorem lag_product (δ : ℝ) (u : Point) (p : Point × Point) :
    conj (plane δ u.val p.1)*plane δ u.val p.2 = lagWave δ u p := by
  simp only [plane,ContinuousMap.coe_mk,lagWave,phaseWave,lagPoint,← Complex.exp_conj,
    map_mul,Complex.conj_ofReal,Complex.conj_I,← Complex.exp_add]
  congr 1
  push_cast
  ring

def lagAvg (δ : ℝ) (a : Source) (p : Point × Point) :=
  ∫ u, lagWave δ u p ∂a.val

theorem kernel_mean (K : ModeOp k) (δ : ℝ) (a : Source) :
    Integrable (fun p => opKernel K p * lagAvg δ a p) pupilSquare ∧
    allObjects.integral a (signal K δ) =
      (∫ p, opKernel K p * lagAvg δ a p ∂pupilSquare).re := by
  have := a.property
  let f (u : Point) (p : Point × Point) := opKernel K p * lagWave δ u p
  have hc : Continuous (Function.uncurry f) := by
    apply ((kernel_cont K).comp continuous_snd).mul
    unfold lagWave lagPoint phaseWave
    fun_prop
  have hi := compact_int (μ:=a.val.prod pupilSquare) hc
  have h (p) : (∫ u, f u p ∂a.val) = opKernel K p * lagAvg δ a p :=
    integral_const_mul _ _
  have he (u : Point) : signal K δ u.val = (∫ p, f u p ∂pupilSquare).re := by
    simp only [signal,projected,kernel_action,lag_product,f]
  constructor
  · simp_rw [← h]
    exact hi.integral_prod_right
  change (∫ u, signal K δ u.val ∂a.val) = _
  simp_rw [he,← h]
  rw [← integral_integral_swap hi]
  exact integral_re hi.integral_prod_left

end Img.Proofs
