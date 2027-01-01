import ImgProofs.LegSynthesis
import Mathlib.MeasureTheory.Integral.Prod

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace ComplexConjugate
attribute [local instance] slit_probability
variable {k : ℕ}

abbrev pupilSquare := uniformSlit.prod uniformSlit

def opKernel (K : ModeOp k) (p : Point × Point) :=
  ∑ i, legSynth (K (axis i)) p.1 * conj (legField i.val p.2)

theorem kernel_cont (K : ModeOp k) : Continuous (opKernel K) :=
  continuous_finsetSum _ (fun _i _ => ((legSynth _).continuous.comp continuous_fst).mul
    ((legField _).continuous.comp continuous_snd).star)

theorem compact_int {X E : Type} [TopologicalSpace X] [MeasurableSpace X] [BorelSpace X]
    [CompactSpace X] [T2Space X] [NormedAddCommGroup E] {μ : Measure X} [IsFiniteMeasure μ]
    {f : X → E} (h : Continuous f) : Integrable f μ :=
  integrableOn_univ.mp (h.continuousOn.integrableOn_compact isCompact_univ)

theorem kernel_slice (K : ModeOp k) (s : Point) :
    (∫ t, ‖opKernel K (s,t)‖^2 ∂uniformSlit) = ∑ i, ‖legSynth (K (axis i)) s‖^2 := by
  let y : ModeSpace k := WithLp.toLp 2 (fun i => conj (legSynth (K (axis i)) s))
  have hy (i) : y i = conj (legSynth (K (axis i)) s) := rfl
  have h (t : Point) : opKernel K (s,t) = conj (legSynth y t) := by
    simp only [synth_eval y,opKernel,map_sum,map_mul,hy,starRingEnd_self_apply]
  simpa only [h,Complex.norm_conj,hy] using (synth_energy y)

theorem kernel_energy (K : ModeOp k) :
    (∫ p, ‖opKernel K p‖^2 ∂pupilSquare) ≤ ((k:ℝ)+1) * opNorm K ^ 2 := by
  have hi (i : Fin (k+1)) : Integrable (fun s => ‖legSynth (K (axis i)) s‖^2) uniformSlit :=
    compact_int ((legSynth _).continuous.norm.pow 2)
  unfold pupilSquare
  rw [integral_prod (fun p => ‖opKernel K p‖^2) (compact_int ((kernel_cont K).norm.pow 2))]
  simp_rw [kernel_slice]
  rw [integral_finsetSum _ (fun i _ => hi i)]
  simp_rw [synth_energy,← PiLp.norm_sq_eq_of_L2]
  calc
    _ ≤ ∑ _ : Fin (k+1), opNorm K^2 := by
      apply Finset.sum_le_sum
      intro i _
      apply pow_le_pow_left₀ (norm_nonneg _)
      simpa only [axis_norm,mul_one] using operator_action K (axis i)
    _ = _ := by simp

theorem kernel_cost (K : ModeOp k) :
    (∫ p, ‖opKernel K p‖ ∂pupilSquare) ≤ √((k:ℝ)+1)*opNorm K := by
  let b := ∫ p, ‖opKernel K p‖ ∂pupilSquare
  have hi : Integrable (fun p => ‖opKernel K p‖^2) pupilSquare := compact_int (μ:=pupilSquare) ((kernel_cont K).norm.pow 2)
  have hm := compact_int (μ:=pupilSquare) ((kernel_cont K).norm.const_mul (2*b))
  have h : (∫ p, 2*b*‖opKernel K p‖ ∂pupilSquare) ≤
      ∫ p, ‖opKernel K p‖ ^ 2 + b^2 ∂pupilSquare :=
    integral_mono hm (hi.add (integrable_const _)) (fun p => by
      change 2*b*‖opKernel K p‖ ≤ ‖opKernel K p‖ ^ 2 + b^2
      nlinarith [sq_nonneg (‖opKernel K p‖-b)])
  rw [integral_const_mul,integral_add hi (integrable_const _),integral_const,
    probReal_univ,one_smul] at h
  have hp : 0 ≤ opNorm K := norm_nonneg _
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,sq_sqrt (by positivity)]
  change b^2 ≤ _
  change 2*b*b ≤ _ at h
  linarith only [h,kernel_energy K]

end Img.Proofs
