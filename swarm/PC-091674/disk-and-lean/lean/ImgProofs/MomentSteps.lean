import ImgProofs.MomentRows

noncomputable section
namespace Img.Proofs
open Real
variable {M : Moments} {s c : ℝ} {i l : ℕ}

theorem MomentRows.diag (H : MomentRows M s) (i : ℕ) :
    M (i+1) (i+1) = (i+1:ℝ) * M i i / (i+i+s+2:ℝ) := by
  have := H.nonneg
  rw [eq_div_iff (by positivity),mul_comm,H.recu]

theorem MomentRows.pos (H : MomentRows M s) (i : ℕ) : 0 < M i i := by
  have := H.nonneg
  induction i with
  | zero => rw [H.zero]; norm_num
  | succ i hi => rw [H.diag]; positivity

theorem MomentRows.step (H : MomentRows M s) (hi : i ≤ l) :
    ((l:ℝ)+2-i)*(l+2+i+s:ℝ)*M i (l+2) = (l+2:ℝ)*(l+1:ℝ)*M i l := by
  have := H.nonneg
  induction i generalizing l with
  | zero =>
    rw [H.base]
    push_cast
    linear_combination (l+2:ℝ)*H.recu 0 l
  | succ i ih =>
    obtain _|l := l
    · omega
    have hp : 0 < (l+i+s+2:ℝ) := by positivity
    apply mul_left_cancel₀ hp.ne'
    have h := H.recu i (l+2)
    have g := H.recu i l
    have r := ih (by omega : i ≤ l)
    push_cast at h ⊢
    linear_combination (l+i+s+2:ℝ)*(l+2-i:ℝ)*h - (l+3:ℝ)*(l+2:ℝ)*g + (l+3:ℝ)*r

theorem MomentRows.support (H : MomentRows M s) (i l : ℕ)
    (h : M i l ≠ 0) : i ≤ l ∧ i%2=l%2 := by
  have := H.nonneg
  induction l using Nat.strong_induction_on generalizing i with
  | h l ih =>
    match i,l with
    | 0,0 => simp
    | 0,1 => simp [H.base,H.down] at h
    | 0,l+2 =>
      have h' : M 0 l ≠ 0 := by
        intro he
        have hr := H.step (Nat.zero_le l)
        rw [he,mul_zero] at hr
        exact h ((mul_eq_zero.mp hr).resolve_left (by simp only [Nat.cast_zero,sub_zero]; positivity))
      have := ih l (by omega) 0 h'
      omega
    | i+1,0 => simp [H.down] at h
    | i+1,l+1 =>
      have h' : M i l ≠ 0 := by
        intro he
        have hr := H.recu i l
        rw [he,mul_zero] at hr
        exact h ((mul_eq_zero.mp hr).resolve_left (by positivity))
      have := ih l (by omega) i h'
      omega

def legΛ (i : ℕ) := √(2*i+1:ℝ) * 2^i * rawLeg i i
def chebΛ (i : ℕ) : ℝ := if i=0 then 1 else √2

theorem cheb_power (i : ℕ) : 2^i * rawCheb i i = 1 := by
  induction i with
  | zero => simp [raw_cheb_rows.zero]
  | succ i ih =>
    rw [pow_succ,raw_cheb_rows.diag]
    field_simp
    linear_combination (2*i+2:ℝ)*ih

theorem legΛ_sq (i : ℕ) : 1 ≤ legΛ i ^ 2 ∧ legΛ i ^ 2 ≤ (2*i+1:ℝ)/(i+1:ℝ) := by
  induction i with
  | zero => norm_num [legΛ,raw_leg_rows.zero]
  | succ i ih =>
    have he : legΛ (i+1) ^ 2 =
        legΛ i ^ 2 * ((2*i+2:ℝ)^2/((2*i+1:ℝ)*(2*i+3:ℝ))) := by
      unfold legΛ
      simp only [mul_pow,sq_sqrt (by positivity : (0:ℝ) ≤ 2*(i:ℝ)+1),
        sq_sqrt (by positivity : (0:ℝ) ≤ 2*((i+1:ℕ):ℝ)+1),raw_leg_rows.diag,pow_succ (2:ℝ) i]
      push_cast
      field_simp
      ring
    rw [he]
    push_cast
    constructor
    · apply one_le_mul_of_one_le_of_one_le ih.1
      rw [le_div_iff₀ (by positivity)]
      linarith
    · refine (mul_le_mul_of_nonneg_right ih.2 (by positivity :
        0 ≤ ((2*i+2:ℝ)^2/((2*i+1:ℝ)*(2*i+3:ℝ))))).trans ?_
      field_simp
      nlinarith

theorem legΛ_bounds (i : ℕ) : 1 ≤ legΛ i ∧ legΛ i ≤ 3/2 := by
  obtain ⟨h,g⟩ := legΛ_sq i
  have hp : 0 < legΛ i := by unfold legΛ; have := raw_leg_rows.pos i; positivity
  have hh : (2*i+1:ℝ)/(i+1:ℝ) ≤ 2 := by rw [div_le_iff₀ (by positivity)]; linarith
  constructor <;> nlinarith

theorem chebΛ_bounds (i : ℕ) : 1 ≤ chebΛ i ∧ chebΛ i ≤ 3/2 := by
  have h := sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  unfold chebΛ
  split
  · norm_num
  · constructor <;> nlinarith [sqrt_nonneg 2]

end Img.Proofs
