import ImgProofs.Products
import ImgProofs.Inverse

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ : ℝ} {i : Fin m} {e f : ℕ → ℝ}

def rowSignal (δ : ℝ) (z : Vec m) (n : ℕ) := ∑ j, atomAt δ (degree j) n * z j

theorem signal_slot (δ : ℝ) (z : Vec m) (j : Fin m) :
    rowSignal δ z (degree j) = z j / scale δ (mode j) := by
  have he (i : Fin m) : degree j = degree i ↔ j = i := by simp [degree,Fin.ext_iff]
  simp [rowSignal,atomAt,he,slotWeight,mode,div_eq_mul_inv,mul_comm]

theorem signal_zero (δ : ℝ) (z : Vec m) : rowSignal δ z 0 = 0 := by
  simp [rowSignal,atomAt,degree]

theorem signal_out (δ : ℝ) (z : Vec m) (n : ℕ) (hn : m < n) :
    rowSignal δ z n = 0 := by
  have h (j : Fin m) : n ≠ degree j := by unfold degree; omega
  simp [rowSignal,atomAt,h]

theorem slot_pos (hd : Width δ) (n : ℕ) : 0 < slotWeight δ n := scale_pos hd.1 _

theorem signal_weight (hd : Width δ) {z : Vec m} (hz : ∀ j, |z j| ≤ 1) (n : ℕ) :
    slotWeight δ n * |rowSignal δ z n| ≤ 1 := by
  rcases lt_or_ge m n with h|h
  · simp [signal_out _ _ _ h]
  cases n with
  | zero => simp [signal_zero]
  | succ n =>
    let j : Fin m := ⟨n,h⟩
    change slotWeight δ (degree j) * |rowSignal δ z (degree j)| ≤ _
    rw [signal_slot, abs_div, abs_of_pos (scale_pos hd.1 _)]
    change scale δ (mode j) * _ ≤ _
    rw [mul_div_cancel₀ _ (scale_pos hd.1 _).ne']
    exact hz j

theorem row_apply (N : ℕ) (δ : ℝ) (i : Fin m) (e f : ℕ → ℝ) (z : Vec m) :
    rowEval N δ i e f (rowSignal δ z) = dot (rowMatrix N δ i e f) z := by
  simp only [rowEval,rowMatrix,rowSignal,dot,mixEval,← Finset.sum_add_distrib,
    Finset.mul_sum,Finset.sum_mul]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring

theorem jump_zero (hd : Width δ) (j : ℕ) : dJump δ j 0 = 1 := by
  simp [dJump, (scale_pos hd.1 _).ne']

theorem leading_eval (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) (T : ℕ → ℝ) :
    mixEval δ i e f (0,0) T = scale δ (mode i) * (gamma i/2) *
      (T (degree i) + T (degree i%2)) := by
  have hs : freqSum i (0,0) = degree i := by
    simp only [freqSum,mode,halfUp]; omega
  have hd' : freqDiff i (0,0) = degree i % 2 := by
    unfold freqDiff mode halfUp
    dsimp only
    split <;> omega
  simp only [mixEval,hs,hd',mixFactor,ha.main,hb.main,jump_zero hd,mul_one]

theorem leading_correction (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f)
    {T : ℕ → ℝ} (ht : ∀ n, slotWeight δ n * |T n| ≤ 1) (hz : T 0 = 0) :
    |mixEval δ i e f (0,0) T - scale δ (mode i) * T (degree i)| ≤ 1/32 := by
  rw [leading_eval hd ha hb,gamma]
  split
  · next hi =>
    rw [hi,show 1%2 = 1 from rfl]
    ring_nf
    norm_num
  next hi =>
  rcases Nat.mod_two_eq_zero_or_one (degree i) with he|he
  · rw [he,hz]
    ring_nf
    norm_num
  have h1 : scale δ 1 * |T 1| ≤ 1 := ht 1
  have h2 := scale_anti hd (show 2 ≤ mode i by unfold mode halfUp; omega)
  have h3 : scale δ 2 ≤ (1/32:ℝ)*scale δ 1 := by
    rw [scale_rec δ 1,mul_comm (1/32:ℝ)]
    apply mul_le_mul_of_nonneg_left _ (scale_pos hd.1 _).le
    push_cast
    linarith [hd.2]
  rw [he,show (2:ℝ)/2=1 by norm_num,mul_one,mul_add,add_sub_cancel_left,abs_mul,
    abs_of_pos (scale_pos hd.1 _)]
  exact (mul_le_mul_of_nonneg_right (h2.trans h3) (abs_nonneg _)).trans
    (by rw [mul_assoc]; linarith)

theorem row_action (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f)
    {z : Vec m} (hz : ∀ j, |z j| ≤ 1) :
    |dot (rowMatrix N δ i e f) z - z i| < 71/100 := by
  have h := signal_weight hd hz
  have h1 := row_correction N hd ha hb (fun n _ => h n)
  have h2 := leading_correction hd ha hb h (signal_zero _ _)
  rw [signal_slot,mul_div_cancel₀ _ (scale_pos hd.1 _).ne'] at h2
  rw [← row_apply]
  exact (abs_sub_le _ (mixEval δ i e f (0,0) (rowSignal δ z)) _).trans_lt
    ((add_le_add h1 h2).trans_lt (by norm_num))

theorem harmonic_rows (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) :
    ∑ j, |rowMatrix N δ i e f j - (if i=j then 1 else 0)| < 71/100 := by
  let g := rowMatrix N δ i e f
  let a := fun j => g j - (if i=j then 1 else 0)
  let z := fun j => if 0 ≤ a j then (1:ℝ) else -1
  have he (j) : |a j| = a j*z j := by
    unfold z
    split
    · next h => rw [abs_of_nonneg h,mul_one]
    · next h => rw [abs_of_neg (lt_of_not_ge h),mul_neg_one]
  change ∑ j, |a j| < _
  simp only [he]
  change dot a z < _
  have hv : dot a z = dot g z - z i := by
    simp [dot,a,sub_mul,Finset.sum_sub_distrib,ite_mul]
  rw [hv]
  exact (le_abs_self _).trans_lt (row_action N hd ha hb (z:=z)
    (by intro j; unfold z; split <;> norm_num))

theorem harmonic_parity (N : ℕ) (δ : ℝ) (i j : Fin m) (e f : ℕ → ℝ)
    (h : i.val%2 ≠ j.val%2) : rowMatrix N δ i e f j = 0 := by
  apply Finset.sum_eq_zero
  intro p _
  obtain ⟨hs,hd',_⟩ := freq_parity i p
  have h1 : freqSum i p ≠ degree j := by unfold degree at *; omega
  have h2 : freqDiff i p ≠ degree j := by unfold degree at *; omega
  simp [mixEval,atomAt,h1,h2]

end Img.Proofs
