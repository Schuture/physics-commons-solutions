import ImgProofs.CompressScale
import ImgProofs.SectionScale

noncomputable section
namespace Img.Proofs
open Real Matrix
variable {n m h : ℕ} {δ C : ℝ} {U H : Mat n}

def upperWeight (i a : ℕ) : ℝ := if i ≤ a then (20/21:ℝ)^(a-i) else 0

theorem upper_nn (i a : ℕ) : 0 ≤ upperWeight i a := by
  unfold upperWeight
  split <;> positivity

theorem upper_sum (n i : ℕ) : (∑ a : Fin n, upperWeight i a) ≤ 21 := by
  induction n generalizing i with
  | zero => norm_num
  | succ n ih =>
    rw [Fin.sum_univ_succ]
    cases i with
    | zero =>
      have hh (a : Fin n) : upperWeight 0 a.succ = (20/21:ℝ)*upperWeight 0 a := by
        simp [upperWeight,pow_succ,mul_comm]
      simp only [hh,← Finset.mul_sum,Fin.val_zero,show upperWeight 0 0 = 1 by simp [upperWeight]]
      linarith [ih 0]
    | succ i =>
      have hh (a : Fin n) : upperWeight (i+1) a.succ = upperWeight i a := by simp [upperWeight]
      simpa only [hh,Fin.val_zero,show upperWeight (i+1) 0 = 0 by simp [upperWeight],zero_add]
        using ih i

theorem down_sum (h : ℕ) : (∑ i : Fin (h+1), (7/10:ℝ)^(h-i.val)) ≤ 4 := by
  apply le_trans _ (geometric_gaps (h+1))
  exact Finset.sum_le_sum fun i _ => by
    rw [show gap i = h-i.val by unfold gap degree; omega]
    exact pow_le_pow_left₀ (by norm_num) (by norm_num) _

theorem comp_term (hd : Width δ) (_hc : 0 ≤ C) (hu : FastUpper δ C U) (he : supportH m H)
    (hh : h < halfUp m) (i j a b : Fin n) (hi : i.val ≤ h) (hj : j.val ≤ h) :
    |U i a * H a b * U j b| ≤ 6*C^2*compressScale m h δ*(1/2:ℝ)^(halfUp m-h) *
      ((7/10:ℝ)^(h-i.val)*(7/10:ℝ)^(h-j.val)) * upperWeight i a * upperWeight j b := by
  have hp := positive_compress hd m h
  have ha := upper_nn i a
  have hb := upper_nn j b
  by_cases ht : U i a * H a b * U j b = 0
  · rw [ht,abs_zero]
    positivity
  have h₁ : U i a ≠ 0 := fun h => ht (by simp [h])
  have h₂ : U j b ≠ 0 := fun h => ht (by simp [h])
  have h₃ : H a b ≠ 0 := fun h => ht (by simp [h])
  have hia : i ≤ a := le_of_not_gt fun h => h₁ (hu.upper (i:=i) (j:=a) h)
  have hjb : j ≤ b := le_of_not_gt fun h => h₂ (hu.upper (i:=j) (j:=b) h)
  have ipa : i.val%2 = a.val%2 := Classical.byContradiction fun h => h₁ (hu.parity i a h)
  have jpb : j.val%2 = b.val%2 := Classical.byContradiction fun h => h₂ (hu.parity j b h)
  obtain ⟨hab,hab'⟩ := he.2 a b h₃
  have hs := compressed_ratio hd hh hi hj (by omega) hab
  have hd' := decay_split hh hi hj hab hia hjb
  rw [abs_mul,abs_mul]
  have hw := mul_le_mul (hu.bound i a hia) (hu.bound j b hjb) (abs_nonneg _)
    ((abs_nonneg _).trans (hu.bound i a hia))
  rw [mul_right_comm]
  apply (mul_le_mul hw (he.1 a b) (abs_nonneg _) ((by positivity : 0 ≤ |U i a| * |U j b|).trans hw)).trans
  rw [upperWeight,upperWeight,ite_eq_left (show i.val ≤ a.val from hia),ite_eq_left (show j.val ≤ b.val from hjb)]
  have hk := mul_le_mul hs hd' (by positivity) hp.le
  linarith only [mul_le_mul_of_nonneg_left hk (sq_nonneg C)]

end Img.Proofs
