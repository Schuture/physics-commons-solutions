import ImgProofs.ScoreHermitian

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
attribute [local instance] slit_probability
variable {k : ℕ} {Y : Type} [Fintype Y] {B : Effects Point Y} {z V : ℝ}

def compressScore (B : Effects Point Y) (g : Y → ℝ) (x : ModeSpace k) :=
  ∑ i, B i (legSynth x) (legSynth x) * g i

theorem compress_total (H : POVM uniformSlit B) (x : ModeSpace k) :
    ∑ i, B i (legSynth x) (legSynth x) = ‖x‖^2 := by
  rw [H.total,← field_energy,synth_isometry]

theorem score_compression (H : POVM uniformSlit B) (g : Y → ℝ) (k : ℕ)
    (hz : 0 < z) (hv : 0 ≤ V) (hg : ∀ i, z*g i^2 ≤ V) :
    ∃ K : ModeOp k, K.IsSymmetric ∧ z*opNorm K^2 ≤ V ∧
      (∀ x, (⟪x,K x⟫_ℂ).re = compressScore B g x) ∧
      ∀ x, ‖K x‖^2 ≤ compressScore B (fun i => g i^2) x := by
  obtain ⟨K,hK,he⟩ := score_hermitian H g k
  have hs (x) : ‖K x‖^2 ≤ compressScore B (fun i => g i^2) x := by
    have hk : ‖K x‖^2 = ∑ i, B i (legSynth x) (legSynth (K x)) * g i := by
      rw [← he,inner_self_eq_norm_sq_to_K]
      change ‖K x‖^2 = ((‖K x‖:ℂ)^2).re
      rw [← Complex.ofReal_pow,Complex.ofReal_re]
    have hi (i) : 2*(B i (legSynth x) (legSynth (K x))*g i) ≤
        B i (legSynth x) (legSynth x)*g i^2 + B i (legSynth (K x)) (legSynth (K x)) := by
      have hh := effect_cross H i (g i • legSynth x) (legSynth (K x))
      rw [H.scale,H.scale,H.symm i (legSynth x) (g i • legSynth x),H.scale] at hh
      linarith only [hh,le_abs_self (g i*B i (legSynth x) (legSynth (K x)))]
    have hh := Finset.sum_le_sum (s:=Finset.univ) (fun i _ => hi i)
    rw [← Finset.mul_sum,← hk,Finset.sum_add_distrib,compress_total H] at hh
    unfold compressScore
    linarith only [hh]
  refine ⟨K,hK,?_,fun x => (congrArg Complex.re (hK x x).symm).trans (he x x),hs⟩
  have ho : opNorm K ≤ √(V/z) := by
    apply ContinuousLinearMap.opNorm_le_bound _ (sqrt_nonneg _)
    intro x
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow,sq_sqrt (by positivity),← compress_total H x,Finset.mul_sum]
    apply (hs x).trans
    refine Finset.sum_le_sum fun i _ => ?_
    rw [mul_comm (V/z)]
    exact mul_le_mul_of_nonneg_left ((le_div_iff₀ hz).mpr (by rw [mul_comm]; exact hg i))
      (H.pos _ _)
  have hp : 0 ≤ opNorm K := norm_nonneg _
  have hh := pow_le_pow_left₀ hp ho 2
  rw [sq_sqrt (by positivity),le_div_iff₀ hz,mul_comm] at hh
  exact hh

theorem effect_field (H : POVM uniformSlit B) (v w : Beam Point) :
    ∑ y, |B y v w| ≤ ‖fieldL2 v‖ * ‖fieldL2 w‖ := by
  apply (Finset.sum_le_sum fun y _ => effect_pair_bound H y v w).trans
  apply le_of_sq_le_sq _ (by positivity)
  apply (Finset.sum_mul_sq_le_sq_mul_sq _ (fun y => √(B y v v)) (fun y => √(B y w w))).trans
  simp only [sq_sqrt (H.pos _ _),H.total,← field_energy,mul_pow]
  exact le_rfl

theorem score_difference (H : POVM uniformSlit B) (g : Y → ℝ) (hg : ∀ y, |g y| ≤ 1)
    (v w : Beam Point) :
    |(∑ y, B y v v*g y) - ∑ y, B y w w*g y| ≤
      ‖fieldL2 v - fieldL2 w‖ * (‖fieldL2 v‖+‖fieldL2 w‖) := by
  have h (y) : B y v v - B y w w = B y (v-w) v + B y (v-w) w := by
    rw [sub_eq_add_neg v w,← neg_one_smul ℝ w,H.add,H.add,H.scale,H.scale,H.symm y w v]
    ring
  rw [← Finset.sum_sub_distrib,← map_sub,mul_add]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply le_trans _ (add_le_add (effect_field H (v-w) v) (effect_field H (v-w) w))
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun y _ => ?_
  rw [← sub_mul,h,abs_mul]
  exact (mul_le_of_le_one_right (abs_nonneg _) (hg y)).trans (abs_add_le _ _)

end Img.Proofs
