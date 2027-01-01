import ImgProofs.Balance

noncomputable section
namespace Img.Proofs
open Real
variable {m N : ℕ} {δ : ℝ} {i : Fin m} {e f : ℕ → ℝ}

theorem corr_nn (j : ℕ) (e : ℕ → ℝ) (r : ℕ) : 0 ≤ corrSize j e r := by
  unfold corrSize
  split <;> positivity

theorem corr_zero {j : ℕ} (h : Corrections j e) : corrSize j e 0 = 1 := by
  simp [corrSize,h.main]

theorem corr_raw (j : ℕ) (e : ℕ → ℝ) (r : ℕ) : |e r| ≤ 2*corrSize j e r := by
  unfold corrSize
  split <;> linarith [abs_nonneg (e r)]

theorem mix_scale (i : Fin m) (e f : ℕ → ℝ) (r s : ℕ) :
    |gamma i/2| * |e r| * |f s| ≤ corrSize (degree i/2) e r * corrSize (mode i) f s := by
  have hb : 0 < mode i := by unfold mode halfUp degree; omega
  rw [show corrSize (mode i) f s = |f s| by rw [corrSize,ite_eq_right (by omega)]]
  apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
  rw [gamma]
  split
  · have h := corr_raw (degree i/2) e r
    rw [abs_of_pos (by norm_num : (0:ℝ)<1/2)]
    linarith
  · have hi : degree i ≠ 1 := by assumption
    have ha : 0 < degree i / 2 := by unfold degree at *; omega
    rw [corrSize,ite_eq_right (by omega)]
    norm_num

theorem mix_nn (i : Fin m) (e f : ℕ → ℝ) (p : ℕ × ℕ) : 0 ≤ mixBound i e f p :=
  mul_nonneg (mul_nonneg (by positivity) (corr_nn _ _ _)) (corr_nn _ _ _)

theorem weighted_product (hd : Width δ) (i : Fin m) (e f : ℕ → ℝ) (p : ℕ × ℕ)
    {n : ℕ} (hn : halfUp n ≤ mode i + (p.1+p.2)) :
    |mixFactor δ i e f p| ≤ mixBound i e f p * slotWeight δ n := by
  have h1 := jump_product hd (a:=degree i/2) (b:=mode i)
    (by unfold mode halfUp; omega) (by unfold mode halfUp; omega) p.1 p.2
  have h2 := h1.trans (mul_le_mul_of_nonneg_left (scale_anti hd hn) (by positivity))
  have h3 := mix_scale i e f p.1 p.2
  have hs := scale_pos hd.1 (mode i)
  have hl : 0 ≤ dJump δ (degree i/2) p.1 := sqrt_nonneg _
  have hr : 0 ≤ dJump δ (mode i) p.2 := sqrt_nonneg _
  simp only [mixFactor,abs_mul,abs_of_pos hs,abs_of_nonneg hl,abs_of_nonneg hr]
  have ht := mul_le_mul h2 h3 (by positivity)
    (by have := scale_pos hd.1 (halfUp n); positivity)
  unfold mixBound slotWeight
  linarith only [ht]

theorem factor_sums (N : ℕ) (a b : ℕ → ℝ) :
    (∑ p ∈ combo N, a p.1 * b p.2) =
      (∑ i ∈ Finset.range (N+1), a i) * ∑ i ∈ Finset.range (N+1), b i := by
  rw [combo,Finset.sum_product,Finset.sum_mul]
  simp only [Finset.mul_sum]

theorem mix_total (N : ℕ) (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) :
    ∑ p ∈ combo N, mixBound i e f p ≤ 13332/10000 := by
  let u := corrSize (degree i/2) e
  let v := corrSize (mode i) f
  let S := Finset.range (N+1)
  have hn : 0 ≤ ∑ x ∈ S, v x := Finset.sum_nonneg fun _ _ => corr_nn _ _ _
  have hm : 0 ≤ ∑ x ∈ S, (x:ℝ) * v x :=
    Finset.sum_nonneg fun _ _ => mul_nonneg (Nat.cast_nonneg _) (corr_nn _ _ _)
  have h1 := mul_le_mul (ha.mass N) (hb.mass N) hn (by norm_num)
  have h2 := mul_le_mul (ha.first N) (hb.mass N) hn (by norm_num)
  have h3 := mul_le_mul (ha.mass N) (hb.first N) hm (by norm_num)
  have he (p : ℕ × ℕ) : mixBound i e f p = u p.1 * v p.2 +
      (((p.1:ℝ)*u p.1) * v p.2 + u p.1 * ((p.2:ℝ)*v p.2))/2 := by
    unfold mixBound u v
    ring
  simp only [he,Finset.sum_add_distrib,← Finset.sum_div]
  rw [factor_sums N u v,
    factor_sums N (fun r => (r:ℝ)*u r) v, factor_sums N u (fun r => (r:ℝ)*v r)]
  unfold u v
  linarith

theorem leading_mem (N : ℕ) : (0,0) ∈ combo N := by simp [combo]

theorem mix_tail (N : ℕ) (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) :
    ∑ p ∈ (combo N).erase (0,0), mixBound i e f p ≤ 3332/10000 := by
  have h := mix_total N ha hb
  rw [← Finset.sum_erase_add _ _ (leading_mem N),
    show mixBound i e f (0,0) = 1 by simp [mixBound, corr_zero ha, corr_zero hb]] at h
  linarith

theorem mix_eval_le (hd : Width δ) (p : ℕ × ℕ) {T : ℕ → ℝ} {B : ℝ}
    (ht : ∀ n, n%2 = degree i%2 → slotWeight δ n * |T n| ≤ B) :
    |mixEval δ i e f p T| ≤ 2 * B * mixBound i e f p := by
  obtain ⟨hs,hd',he,hf⟩ := freq_parity i p
  have hu (n : ℕ) (hn : n%2 = degree i%2) (hk : halfUp n ≤ mode i + (p.1+p.2)) :
      |mixFactor δ i e f p| * |T n| ≤ mixBound i e f p * B := by
    apply (mul_le_mul_of_nonneg_right (weighted_product hd i e f p hk) (abs_nonneg _)).trans
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left (ht n hn) (mix_nn _ _ _ _)
  rw [mixEval,abs_mul]
  apply (mul_le_mul_of_nonneg_left (abs_add_le _ _) (abs_nonneg _)).trans
  rw [mul_add]
  linarith only [hu _ hs he.le,hu _ hd' hf]

theorem row_eval_le (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f)
    {T : ℕ → ℝ} {B : ℝ} (hB : 0 ≤ B)
    (ht : ∀ n, n%2 = degree i%2 → slotWeight δ n * |T n| ≤ B) :
    |rowEval N δ i e f T| ≤ 3 * B := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply (Finset.sum_le_sum fun p _ => mix_eval_le hd (e:=e) (f:=f) p ht).trans
  rw [← Finset.mul_sum]
  linarith only [mul_le_mul_of_nonneg_left (mix_total N ha hb) hB,hB]

theorem row_correction (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f)
    {T : ℕ → ℝ} (ht : ∀ n, n%2 = degree i%2 → slotWeight δ n * |T n| ≤ 1) :
    |rowEval N δ i e f T - mixEval δ i e f (0,0) T| ≤ 6664/10000 := by
  rw [rowEval,← Finset.sum_erase_add _ _ (leading_mem N),add_sub_cancel_right]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply (Finset.sum_le_sum fun p _ => mix_eval_le hd (e:=e) (f:=f) p ht).trans
  rw [← Finset.mul_sum]
  linarith [mix_tail N ha hb]

end Img.Proofs
