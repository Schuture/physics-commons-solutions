/- Operator estimates for the private pair.
   The assumptions distinguish the projector on the private charge
   (which commutes with the internal hopping) from the virtual-charge
   intermediate operator. All products live in one normed ring. -/
import Mathlib.Analysis.Normed.Ring.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PrivatePair
variable {R : Type*} [NormedRing R]

/-- Uses of L change the private particle count. A word with
    a single use therefore has zero compression. -/
theorem cancelSingle (P J L Q : R)
    (hJ : P*J=J*P) (hQ : P*Q=Q*P) (hL : P*L*P=0) :
    P*((J+L)*Q*(J+L) - J*Q*J)*P = P*L*Q*L*P := by
  have c₁ : P*J*Q*L*P = 0 := by
    rw [hJ, mul_assoc J P Q, hQ]
    simp only [mul_assoc]
    rw [← mul_assoc P L P, hL, mul_zero, mul_zero]
  have c₂ : P*L*Q*J*P = 0 := by
    rw [mul_assoc (P*L*Q) J P, ← hJ, ← mul_assoc, mul_assoc (P*L) Q P,
        ← hQ, ← mul_assoc (P*L), hL, zero_mul, zero_mul]
  simp only [mul_sub, sub_mul, add_mul, mul_add, ← mul_assoc]
  rw [c₁,c₂]
  abel

theorem sandwich (U A V : R) {u a v : ℝ}
    (hu : ‖U‖ ≤ u) (ha : ‖A‖ ≤ a) (hv : ‖V‖ ≤ v) :
    ‖U*A*V‖ ≤ u*a*v := by
  have hu0 := le_trans (norm_nonneg U) hu
  have ha0 := le_trans (norm_nonneg A) ha
  have h : ‖U*A‖ ≤ u*a :=
    le_trans (norm_mul_le _ _) (mul_le_mul hu ha (norm_nonneg _) hu0)
  exact le_trans (norm_mul_le _ _) (mul_le_mul h hv (norm_nonneg _) (mul_nonneg hu0 ha0))

theorem virtualQuadratic (P J L Q : R)
    (hJ : P*J=J*P) (hQ : P*Q=Q*P) (hL : P*L*P=0)
    (p : ‖P‖ ≤ 1) (q : ‖Q‖ ≤ 1) :
    ‖P*((J+L)*Q*(J+L) - J*Q*J)*P‖ ≤ ‖L‖^2 := by
  rw [cancelSingle P J L Q hJ hQ hL, mul_assoc (P*L*Q) L P]
  have b₁ : ‖P*L‖ ≤ ‖L‖ := by
    calc
      _ ≤ ‖P‖ * ‖L‖ := norm_mul_le _ _
      _ ≤ 1 * ‖L‖ := mul_le_mul_of_nonneg_right p (norm_nonneg _)
      _ = _ := one_mul _
  have b₂ : ‖L*P‖ ≤ ‖L‖ := by
    calc
      _ ≤ ‖L‖ * ‖P‖ := norm_mul_le _ _
      _ ≤ ‖L‖ * 1 := mul_le_mul_of_nonneg_left p (norm_nonneg _)
      _ = _ := mul_one _
  simpa only [mul_one, sq] using sandwich (P*L) Q (L*P) b₁ q b₂

/-- W and U are the left and right contractions in the orbital compression.
    K preserves the private charge. The full perturbation has an extra term D. -/
theorem compression (P W U K D : R) (hP : P*P=P) (hK : P*K=K*P)
    (p : ‖P‖ ≤ 1) (w : ‖W‖ ≤ 1) (u : ‖U‖ ≤ 1)
    {t : ℝ} (hw : ‖W-W*P‖ ≤ t) (hu : ‖U-P*U‖ ≤ t) :
    ‖W*(K+D)*U-W*(P*K*P)*U‖ ≤
      ‖K‖*t^2 + 2*‖D‖*t + ‖P*D*P‖ := by
  have h₀ : P*K*P = P*K := by
    rw [mul_assoc, ← hK, ← mul_assoc, hP]
  have term :
      W*(K+D)*U-W*(P*K*P)*U =
      (W-W*P)*K*(U-P*U) + (W-W*P)*D*U +
        W*P*D*(U-P*U) + W*(P*D*P)*U := by
    have id₁ : W*P*K*P = W*P*K := by
      simpa only [← mul_assoc] using congrArg (fun x => W*x) h₀
    have id₂ : W*K*P = W*P*K := by
      rw [mul_assoc, ← hK, ← mul_assoc]
    simp only [mul_add, add_mul, sub_mul, mul_sub, ← mul_assoc, id₁, id₂]
    abel
  have wp : ‖W*P‖ ≤ 1 := by
    exact le_trans (norm_mul_le _ _) (by simpa using mul_le_mul w p (norm_nonneg _) zero_le_one)
  have h₁ := sandwich (W-W*P) K (U-P*U) hw le_rfl hu
  have h₂ := sandwich (W-W*P) D U hw le_rfl u
  have h₃ := sandwich (W*P) D (U-P*U) wp le_rfl hu
  have h₄ := sandwich W (P*D*P) U w le_rfl u
  rw [term]
  calc
    _ ≤ ‖(W-W*P)*K*(U-P*U) + (W-W*P)*D*U + W*P*D*(U-P*U)‖ +
        ‖W*(P*D*P)*U‖ := norm_add_le _ _
    _ ≤ (‖(W-W*P)*K*(U-P*U) + (W-W*P)*D*U‖ +
        ‖W*P*D*(U-P*U)‖) + ‖W*(P*D*P)*U‖ :=
      add_le_add_left (norm_add_le _ _) _
    _ ≤ ((‖(W-W*P)*K*(U-P*U)‖ + ‖(W-W*P)*D*U‖) +
        ‖W*P*D*(U-P*U)‖) + ‖W*(P*D*P)*U‖ :=
      add_le_add_left (add_le_add_left (norm_add_le _ _) _) _
    _ ≤ _ := by linarith

#print axioms cancelSingle
#print axioms virtualQuadratic
#print axioms compression
end PrivatePair
