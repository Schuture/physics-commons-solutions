import ImgProofs.KernelAction
import ImgProofs.PassSources

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
attribute [local instance] slit_probability
variable {k m : ℕ} {K : ModeOp k} {δ r b : ℝ} {x y : ℕ → ℝ}

def seriesAction (K : ModeOp k) (x : ℕ → ℝ) (p : Point × Point) :=
  opKernel K p * ∑' l, centerWave x (lagPoint p).val l

structure KernelSignal (K : ModeOp k) (r : ℝ) (x : ℕ → ℝ) : Prop where
  decay : fastCoeffs x
  int : Integrable (seriesAction K x) pupilSquare
  rep : r = (∫ p, seriesAction K x p ∂pupilSquare).re

theorem KernelSignal.sub (hx : KernelSignal K r x) (hy : KernelSignal K b y) :
    KernelSignal K (r-b) (x-y) := by
  have he : seriesAction K (x-y) = fun p => seriesAction K x p - seriesAction K y p := by
    funext p
    rw [seriesAction,seriesAction,seriesAction,← mul_sub,
      ← (hx.decay.center _).tsum_sub (hy.decay.center _)]
    simp only [centerWave,Pi.sub_apply,sub_mul,Complex.ofReal_sub,mul_sub]
  exact ⟨hx.decay.sub hy.decay,by rw [he]; exact hx.int.sub hy.int,by
    rw [he,integral_sub hx.int hy.int,Complex.sub_re,hx.rep,hy.rep]⟩

theorem KernelSignal.mul (hx : KernelSignal K r x) (c : ℝ) :
    KernelSignal K (c*r) (fun i => c*x i) := by
  have he : seriesAction K (fun i => c*x i) = fun p => (c:ℂ)*seriesAction K x p := by
    funext p
    rw [seriesAction,seriesAction,mul_left_comm]
    congr 1
    rw [← tsum_mul_left]
    apply tsum_congr
    intro i
    simp only [centerWave,Complex.ofReal_mul]
    ring
  exact ⟨hx.decay.mul c,by rw [he]; exact hx.int.const_mul _,by
    simp only [he,integral_const_mul,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,
      zero_mul,sub_zero,hx.rep]⟩

theorem lag_center (hd : Width δ) (a : Source) (p : Point × Point) :
    ∑' l, centerWave (passCoord δ a) (lagPoint p).val l = lagAvg δ a p - 1 := by
  have := a.property
  let o : Point := ⟨0,by norm_num⟩
  have hz : ∑' i, passWave (passCoord δ a) 0 i = 1 := by
    simpa [o,phaseWave] using source_wave_sum hd a o
  have hf := passCoord_fast hd a
  rw [center_diff,(hf.wave _).tsum_sub (hf.wave _),hz,source_wave_sum hd a (lagPoint p)]
  rfl

theorem kernel_difference (K : ModeOp k) (hd : Width δ) (a b : Source) :
    KernelSignal K (allObjects.integral a (signal K δ) - allObjects.integral b (signal K δ))
      (passCoord δ a-passCoord δ b) := by
  have ha := passCoord_fast hd a
  have hb := passCoord_fast hd b
  have he : seriesAction K (passCoord δ a-passCoord δ b) =
      fun p => opKernel K p * lagAvg δ a p - opKernel K p * lagAvg δ b p := by
    funext p
    rw [seriesAction,← mul_sub,← sub_sub_sub_cancel_right (lagAvg δ a p) (lagAvg δ b p) 1,
      ← lag_center hd a,← lag_center hd b,← (ha.center _).tsum_sub (hb.center _)]
    simp only [centerWave,Pi.sub_apply,sub_mul,Complex.ofReal_sub,mul_sub]
  obtain ⟨hi,hi'⟩ := kernel_mean K δ a
  obtain ⟨hj,hj'⟩ := kernel_mean K δ b
  exact ⟨ha.sub hb,by rw [he]; exact hi.sub hj,by
    rw [he,integral_sub hi hj,Complex.sub_re,hi',hj']⟩

theorem KernelSignal.limit (H : KernelSignal K r x) (hb : 0 ≤ b)
    (h : ∀ z, ‖∑' l, centerWave x z l‖ ≤ b) :
    |r| ≤ √((k:ℝ)+1) * opNorm K * b := by
  rw [H.rep]
  apply (Complex.abs_re_le_norm _).trans
  apply (norm_integral_le_integral_norm _).trans
  have hi := compact_int (μ:=pupilSquare) (kernel_cont K).norm
  apply (integral_mono H.int.norm (hi.mul_const b) (fun p => ?_)).trans
  · rw [integral_mul_const]
    exact mul_le_mul_of_nonneg_right (kernel_cost K) hb
  rw [seriesAction,norm_mul]
  exact mul_le_mul_of_nonneg_left (h _) (norm_nonneg _)

end Img.Proofs
