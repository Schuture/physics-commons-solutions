import ImgProofs.BalancedSignals
import ImgProofs.TiltCondition

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ : ℝ} {f g : ℝ → ℝ} {I : Type}

def extractSlot (δ : ℝ) (j : Fin m) (f : ℝ → ℝ) :=
  (√2/scale δ (mode j)) * arcMean (fun u => chebC (degree j) u * f u)

theorem extract_sum (δ : ℝ) (j : Fin m) (s : Finset I)
    (F : I → ℝ → ℝ) (h : ∀ i, Continuous (F i)) :
    extractSlot δ j (fun u => ∑ i ∈ s, F i u) = ∑ i ∈ s, extractSlot δ j (F i) := by
  simp only [extractSlot,Finset.mul_sum]
  rw [arc_sum _ (fun i u => chebC (degree j) u * F i u)
    (fun i => (chebC_cont _).mul (h i)),Finset.mul_sum]

theorem extract_add (δ : ℝ) (j : Fin m) (hf : Continuous f) (hg : Continuous g) :
    extractSlot δ j (fun u => f u + g u) = extractSlot δ j f + extractSlot δ j g := by
  simp only [extractSlot,mul_add]
  rw [arc_add (f:=fun u => chebC (degree j) u * f u) (g:=fun u => chebC (degree j) u * g u) ((chebC_cont _).mul hf) ((chebC_cont _).mul hg),mul_add]

theorem extract_mul (δ : ℝ) (j : Fin m) (c : ℝ) (f : ℝ → ℝ) :
    extractSlot δ j (fun u => c*f u) = c*extractSlot δ j f := by
  simp only [extractSlot,mul_left_comm (chebC _ _) c]
  rw [arc_mul c (fun u => chebC (degree j) u * f u)]
  ring

theorem extract_cheb (δ : ℝ) (j : Fin m) (n : ℕ) :
    extractSlot δ j (chebT n) = atomAt δ (degree j) n := by
  have hj : degree j ≠ 0 := Nat.succ_ne_zero _
  by_cases h : n = 0
  · subst n
    simp only [extractSlot,cheb_zero,mul_one,arc_C (Nat.pos_of_ne_zero hj),mul_zero,atomAt,
      ite_eq_right (Ne.symm hj)]
  have he := arc_pair_nat (degree j) n
  simp only [show chebC n = fun u => √2 * chebT n u by funext; simp [chebC,h],
    mul_left_comm (chebC _ _) (√2)] at he
  rw [arc_mul _ (fun z => chebC (degree j) z * chebT n z)] at he
  rw [extractSlot,div_mul_eq_mul_div,he,atomAt]
  by_cases hl : n = degree j
  · subst n
    simp [mode,slotWeight]
  simp [hl,Ne.symm hl]

theorem extract_row (δ : ℝ) (N : ℕ) (i j : Fin m) (a b : ℕ → ℝ) :
    extractSlot δ j (fun u => rowEval N δ i a b (fun n => chebT n u)) =
      rowMatrix N δ i a b j := by
  unfold rowMatrix rowEval
  rw [extract_sum δ j (combo N)
    (fun p u => mixEval δ i a b p (fun n => chebT n u)) (fun p =>
      continuous_const.mul ((cheb_cont _).add (cheb_cont _)))]

  refine Finset.sum_congr rfl fun p _ => ?_
  unfold mixEval
  rw [extract_mul _ _ _ (fun u => chebT (freqSum i p) u + chebT (freqDiff i p) u),
    extract_add _ _ (cheb_cont _) (cheb_cont _),extract_cheb,extract_cheb]

end Img.Proofs
