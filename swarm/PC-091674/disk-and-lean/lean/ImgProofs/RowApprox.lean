import ImgProofs.RowMatrix
import ImgProofs.Chebyshev

noncomputable section
namespace Img.Proofs
open Real
variable {m N : ℕ} {δ : ℝ} {i : Fin m} {e f : ℕ → ℝ}

theorem eval_sub (N : ℕ) (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) (T U : ℕ → ℝ) :
    rowEval N δ i e f (fun n => T n-U n) = rowEval N δ i e f T - rowEval N δ i e f U := by
  rw [rowEval,rowEval,rowEval,← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun _ _ => by unfold mixEval; ring

theorem mix_cheb (i : Fin m) (p : ℕ × ℕ) (u : ℝ) :
    chebT (freqSum i p) u + chebT (freqDiff i p) u =
      2*chebT (degree i/2+2*p.1) u * chebT (mode i+2*p.2) u := by
  unfold freqSum freqDiff
  dsimp only
  split
  · next h => exact (cheb_product _ _ h u).symm
  · next h =>
    rw [Nat.add_comm (degree i / 2 + 2*p.1),← cheb_product _ _ (not_le.mp h).le]
    ring

theorem row_product (N : ℕ) (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) (u : ℝ) :
    rowEval N δ i e f (fun n => chebT n u) =
      scale δ (mode i) * gamma i *
        (cutWave N δ (degree i/2) e u * cutWave N δ (mode i) f u) := by
  rw [rowEval,cutWave,cutWave,← factor_sums N
    (fun r => waveTerm δ (degree i/2) e r u) (fun s => waveTerm δ (mode i) f s u),
    Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [mixEval,mix_cheb]
  unfold mixFactor waveTerm
  ring

theorem residual_bound (hd : Width δ) (i : Fin m) (u : ℝ) (n : ℕ)
    (hn : n%2 = degree i%2) :
    slotWeight δ n * |chebT n u - atomAt δ 0 n -
      rowSignal δ (scaled (m:=m) δ (fun j => chebT (degree j) u)) n| ≤ omitted δ i := by
  have hp : 0 ≤ omitted δ i := (scale_pos hd.1 _).le
  by_cases h : m < n
  · have he : n ≠ 0 := by omega
    have hg : blockTop i + 1 ≤ halfUp n := by
      unfold blockTop mode gap halfUp degree at *
      omega
    rw [signal_out _ _ _ h,atomAt,ite_eq_right he,sub_zero,sub_zero]
    exact (mul_le_of_le_one_right (slot_pos hd n).le (cheb_abs n _)).trans (scale_anti hd hg)
  cases n with
  | zero =>
    simpa [cheb_zero,signal_zero,atomAt,slotWeight,halfUp,scale] using hp
  | succ n =>
    let j : Fin m := ⟨n,by omega⟩
    rw [show n+1=degree j by rfl,signal_slot,scaled,
      mul_div_cancel_left₀ _ (scale_pos hd.1 _).ne',atomAt,
      ite_eq_right (show degree j ≠ 0 by unfold degree; omega),sub_zero,
      sub_self,abs_zero,mul_zero]
    exact hp

theorem finite_row_approx (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) (u : ℝ) :
    |scale δ (mode i) * gamma i *
      (cutWave N δ (degree i/2) e u * cutWave N δ (mode i) f u) -
      rowOffset N δ i e f - dot (rowMatrix N δ i e f)
        (scaled δ (fun j => chebT (degree j) u))| ≤ 3*omitted δ i := by
  have h := row_eval_le N hd ha hb (scale_pos hd.1 _).le (residual_bound hd i u)
  rw [eval_sub,eval_sub,row_product,row_apply] at h
  exact h

end Img.Proofs
