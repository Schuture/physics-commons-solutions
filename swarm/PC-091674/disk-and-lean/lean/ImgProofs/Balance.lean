import ImgDefs.Harmonics
import ImgProofs.Scales

noncomputable section
namespace Img.Proofs
open Real
variable {m i j a b : ℕ} {δ : ℝ}

theorem scale_anti (hd : Width δ) (h : i ≤ j) : scale δ j ≤ scale δ i := by
  simpa using scale_geom hd.1 (R:=1) (by linarith [hd.2]) h

theorem scale_shift (hd : 0 < δ) (h : i ≤ j) (d : ℕ) :
    scale δ i * scale δ (j+d) ≤ scale δ (i+d) * scale δ j := by
  induction d with
  | zero => simp
  | succ d ih =>
    have hp := scale_pos hd (i+d)
    have hq := scale_pos hd j
    rw [← Nat.add_assoc,← Nat.add_assoc, scale_rec δ (j+d),scale_rec δ (i+d),
      ← mul_assoc, mul_right_comm (scale δ (i+d))]
    refine mul_le_mul ih ?_ (by positivity) (by positivity)
    exact div_le_div_of_nonneg_left hd.le (by positivity) (by gcongr)

theorem scale_balanced (hd : 0 < δ) (hs : i+j = a+b) (ha : a ≤ b) (hb : b ≤ a+1) :
    scale δ i * scale δ j ≤ scale δ a * scale δ b := by
  rcases le_or_gt i a with h|h
  · have ht := scale_shift hd (show i ≤ b by omega) (a-i)
    rwa [show b+(a-i) = j by omega,show i+(a-i) = a by omega] at ht
  have ht := scale_shift hd (show j ≤ b by omega) (a-j)
  rw [mul_comm]
  rwa [show b+(a-j) = i by omega,show j+(a-j) = a by omega] at ht

theorem scale_add (hd : 0 < δ) (i j : ℕ) :
    scale δ (i+j) ≤ scale δ j * scale δ i := by
  have h := scale_shift hd (Nat.zero_le i) j
  rw [Nat.zero_add,show scale δ 0 = 1 by simp [scale],one_mul] at h
  exact h

theorem jump_le (hd : Width δ) (j r : ℕ) : dJump δ j r ≤ scale δ r := by
  have hp := scale_pos hd.1 j
  have hr := scale_pos hd.1 r
  apply sqrt_le_iff.mpr
  refine ⟨hr.le,(div_le_iff₀ hp).mpr ?_⟩
  apply (scale_add hd.1 j (2*r)).trans
  apply mul_le_mul_of_nonneg_right _ hp.le
  rw [two_mul,sq]
  exact scale_add hd.1 _ _

theorem step_ratio (hd : Width δ) (ha : a ≤ b) (hb : b ≤ a+1) (h : ℕ) :
    scale δ b * scale δ (a+h) ≤ (1+(h:ℝ))*scale δ a*scale δ (b+h) := by
  have hp := hd.1
  have h₁ := scale_pos hp a
  have h₂ := scale_pos hp (a+h)
  by_cases he : b = a
  · subst b
    rw [mul_assoc]
    exact le_mul_of_one_le_left (by positivity) (by simp)
  rw [show b = a+1 by omega,show a+1+h = a+h+1 by omega,
    scale_rec δ a,scale_rec δ (a+h), Nat.cast_add]
  field_simp
  nlinarith [mul_nonneg (Nat.cast_nonneg (α:=ℝ) a) (Nat.cast_nonneg (α:=ℝ) h)]

theorem jump_product (hd : Width δ) (ha : a ≤ b) (hb : b ≤ a+1) (r s : ℕ) :
    scale δ b * (dJump δ a r * dJump δ b s) ≤
      (1+((r:ℝ)+s)/2)*scale δ (b+(r+s)) := by
  have hp := hd.1
  let h := r+s
  have hc := scale_pos hp a
  have hb' := scale_pos hp b
  have hd' := scale_pos hp (b+h)
  have hr := scale_pos hp (a+2*r)
  have hs := scale_pos hp (b+2*s)
  have h1 := scale_balanced (i:=a+2*r) (j:=b+2*s) (a:=a+h) (b:=b+h)
    hp (by unfold h; omega) (by omega) (by omega)
  have h2 := step_ratio hd ha hb h
  have h3 : 1+(h:ℝ) ≤ (1+((r:ℝ)+s)/2)^2 := by
    unfold h
    rw [Nat.cast_add]
    nlinarith [sq_nonneg ((r:ℝ)+s)]
  change _ ≤ (1+((r:ℝ)+s)/2)*scale δ (b+h)
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,mul_pow,dJump,dJump,sq_sqrt (by positivity),sq_sqrt (by positivity),
    mul_pow (1+_:ℝ)]
  calc
    _ = scale δ b * (scale δ (a+2*r) * scale δ (b+2*s)) / scale δ a := by field_simp
    _ ≤ scale δ b * (scale δ (a+h) * scale δ (b+h)) / scale δ a :=
      div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left h1 hb'.le) hc.le
    _ ≤ (1+(h:ℝ))*scale δ (b+h)^2 := by
      rw [div_le_iff₀ hc]
      linarith only [mul_le_mul_of_nonneg_right h2 hd'.le]
    _ ≤ _ := mul_le_mul_of_nonneg_right h3 (sq_nonneg _)

theorem freq_parity (i : Fin m) (p : ℕ × ℕ) :
    freqSum i p % 2 = degree i % 2 ∧ freqDiff i p % 2 = degree i % 2 ∧
    halfUp (freqSum i p) = mode i + (p.1+p.2) ∧
    halfUp (freqDiff i p) ≤ mode i + (p.1+p.2) := by
  unfold freqSum freqDiff mode halfUp
  dsimp only
  split <;> omega

end Img.Proofs
