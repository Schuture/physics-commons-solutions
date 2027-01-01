import ImgProofs.SpinInverse

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k : ℕ} {I : Type} [Fintype I] {w : I → ℝ} {U : I → Spin k} {z : ℝ}

theorem spin_mean (sure : Bool) (h : spinOK sure z w U) :
    ev w (fun i => spinSize (U i)^2) ≤ z := by
  cases sure
  · exact h.2
  exact ev_bound h.1 h.2

theorem spin_rms (hw : IsLaw w) (hu : ev w (fun i => spinSize (U i)^2) ≤ z)
    (hz : 0 ≤ z) (hz' : z ≤ 1/64) (L : ModeOp k) (x : ModeSpace k) (hx : ‖x‖ ≤ 1) :
    ev w (fun i => ‖L ((U i).U x)‖^2) ≤
      64*(‖spinAverage w U L x‖^2 + z*opNorm (spinAverage w U L)^2) := by
  let K := spinAverage w U L
  have hl : 0 ≤ opNorm L := norm_nonneg _
  have hk : 0 ≤ opNorm K := norm_nonneg _
  have h1 : ‖L x‖ ≤ ‖K x‖ + 2*√z*opNorm L :=
    (norm_le_norm_add_norm_sub (K x) (L x)).trans (add_le_add le_rfl
      ((spin_error hw hu L x).trans (mul_le_of_le_one_right (by positivity) hx)))
  have h2 (i) : ‖L ((U i).U x)‖^2 ≤
      3*‖K x‖^2 + (12*z*opNorm L^2 + 3*opNorm L^2*spinSize (U i)^2) := by
    have hs : 0 ≤ spinSize (U i) := norm_nonneg _
    have hb : ‖L ((U i).U x)‖ ≤ (‖K x‖ + 2*√z*opNorm L) + opNorm L*spinSize (U i) := by
      apply (norm_le_norm_add_norm_sub (L x) (L ((U i).U x))).trans
      rw [norm_sub_rev,← map_sub]
      exact add_le_add h1 ((operator_action _ _).trans (mul_le_mul_of_nonneg_left
        ((spin_drift _ _).trans (mul_le_of_le_one_right hs hx)) hl))
    apply (pow_le_pow_left₀ (norm_nonneg _) hb 2).trans
    have hh (a b c : ℝ) : (a+b+c)^2 ≤ 3*a^2 + 3*b^2 + 3*c^2 :=
      by nlinarith [sq_nonneg (a-b),sq_nonneg (a-c),sq_nonneg (b-c)]
    apply (hh _ _ _).trans_eq
    rw [mul_pow (2*√z),mul_pow (2:ℝ),sq_sqrt hz]; ring
  have h3 := ev_mono hw h2
  rw [ev_add,ev_add,ev_const hw,ev_const hw,ev_mul] at h3
  have hn : opNorm L ≤ 2*opNorm K := spin_norm hw hu hz' L
  have hh := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hl hn 2) hz
  apply h3.trans
  change _ ≤ 64*(‖K x‖^2+z*opNorm K^2)
  linarith only [hh,mul_le_mul_of_nonneg_left hu (by positivity : 0 ≤ 3*opNorm L^2),
    sq_nonneg ‖K x‖,mul_nonneg hz (sq_nonneg (opNorm K))]

theorem spin_pair (w : I → ℝ) (U : I → Spin k) (K : ModeOp k) (y x : ModeSpace k) :
    evalOp y x (spinAverage w U K) = ∑ i, w i * evalOp ((U i).U y) ((U i).U x) K := by
  change evalOp y x (∑ i, w i • turn (U i) K) = _
  rw [map_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [map_smul,smul_eq_mul]
  exact congrArg (fun t : ℂ => w i*t.re) (turn_eval _ _ _ _)

end Img.Proofs
