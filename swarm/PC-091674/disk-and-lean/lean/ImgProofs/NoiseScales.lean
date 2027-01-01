import ImgDefs.Noise
import ImgProofs.ExplicitLower
import ImgProofs.Scales

noncomputable section
namespace Img.Proofs
variable {δ z : ℝ} {m d : ℕ}

theorem central_upper (j : ℕ) :
    (2*j + 1) * (Nat.centralBinom j : ℝ)^2 ≤ ((4:ℝ)^j)^2 := by
  induction j with
  | zero => norm_num [Nat.centralBinom]
  | succ j ih =>
    have h : ((j:ℝ)+1) * (Nat.centralBinom (j+1) : ℝ) =
        2 * (2 * (j:ℝ) + 1) * (Nat.centralBinom j : ℝ) := by
      exact_mod_cast Nat.succ_mul_centralBinom_succ j
    rw [pow_succ (4:ℝ) j, Nat.cast_succ]
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < ((j:ℝ)+1)^2 by positivity)
    have he := congrArg (fun z : ℝ => z^2) h
    nlinarith only [mul_le_mul_of_nonneg_left ih (sq_nonneg ((j:ℝ)+1)),
      congrArg (fun z : ℝ => (2*((j:ℝ)+1)+1)*z) he,
      mul_nonneg (show (0:ℝ) ≤ 2*j+1 by positivity) (sq_nonneg (Nat.centralBinom j : ℝ))]

theorem central_rates (hm : 0 < m) :
    ((2:ℝ)^m)^2 ≤ 4*m*(m.choose (m/2):ℝ)^2 ∧
    m*(m.choose (m/2):ℝ)^2 ≤ ((2:ℝ)^m)^2 := by
  generalize he : m/2 = l
  rcases (show m = 2*l ∨ m = 2*l+1 by omega) with h|h
  · subst m
    have hl := central_lower (show 0 < l by omega)
    have hu := central_upper l
    rw [pow_mul, show (2:ℝ)^2 = 4 by norm_num, ← Nat.centralBinom]
    push_cast
    constructor <;> nlinarith [sq_nonneg (Nat.centralBinom l : ℝ)]
  · subst m
    have heq : Nat.centralBinom (l+1) = 2 * (2*l+1).choose l := by
      have hs := Nat.choose_symm (show l ≤ 2*l+1 by omega)
      rw [show 2*l+1-l = l+1 by omega] at hs
      rw [Nat.centralBinom, show 2*(l+1) = 2*l+1+1 by omega, Nat.choose_succ_succ', hs]
      omega
    have hl := central_lower (show 0 < l+1 by omega)
    have hu := central_upper (l+1)
    rw [heq,pow_succ (4:ℝ) l] at hl hu
    rw [pow_succ (2:ℝ) (2*l), pow_mul, show (2:ℝ)^2 = 4 by norm_num]
    push_cast at *
    have hs := sq_nonneg ((2*l+1).choose l : ℝ)
    have hs' := mul_nonneg (Nat.cast_nonneg (α := ℝ) l) hs
    constructor <;> nlinarith only [hl,hu,hs,hs']

theorem split_factorial (hd : Width δ) (m : ℕ) :
    qScale δ m * scale δ (m/2) / bigS δ m = (m.choose (m/2):ℝ) / 2^m := by
  have he : m - m/2 = halfUp m := by unfold halfUp; omega
  have ht : halfUp m + m/2 = m := by unfold halfUp; omega
  have hc := Nat.choose_mul_factorial_mul_factorial (show m/2 ≤ m by omega)
  rw [he] at hc
  have h := hd.1
  have hC : 0 < (m.choose (m/2):ℝ) := by exact_mod_cast Nat.choose_pos (by omega : m/2 ≤ m)
  unfold qScale bigS scale
  rw [div_mul_div_comm, ← pow_add, ht, show 2*δ/4 = 2*(δ/4) by ring, mul_pow, ← hc]
  push_cast
  field_simp

theorem split_rates (hd : Width δ) (hm : 0 < m) :
    1/4 ≤ m*(qScale δ m * scale δ (m/2) / bigS δ m)^2 ∧
    m*(qScale δ m * scale δ (m/2) / bigS δ m)^2 ≤ 1 := by
  rw [split_factorial hd, div_pow, ← mul_div_assoc, le_div_iff₀ (by positivity),
    div_le_iff₀ (by positivity)]
  constructor <;> linarith [(central_rates hm).1, (central_rates hm).2]

theorem depth_characterization (δ z : ℝ) (m : ℕ) :
    depth δ z m ≤ m/2 ∧
    (depth δ z m ≠ 0 → scale δ (m/2-depth δ z m)^2 ≤ z) ∧
    ∀ j, depth δ z m < j → j ≤ m/2 → z < scale δ (m/2-j)^2 := by
  obtain ⟨h1,h2,h3⟩ := Nat.findGreatest_eq_iff.mp
    (show Nat.findGreatest (fun i => scale δ (m/2-i)^2 ≤ z) (m/2) = depth δ z m from rfl)
  exact ⟨h1,h2,fun j hj hj' => lt_of_not_ge (h3 hj hj')⟩

theorem threshold_growth (hd : Width δ) (h : depth δ z m ≠ 0) :
    (256:ℝ)^depth δ z m ≤ z / scale δ (m/2)^2 := by
  obtain ⟨hle,hs,_⟩ := depth_characterization δ z m
  have hg := scale_geom hd.1 (by linarith [hd.2] : δ/4 ≤ 1/16)
    (Nat.sub_le (m/2) (depth δ z m))
  rw [Nat.sub_sub_self hle, div_pow, one_pow, ← mul_div_assoc, mul_one,
    le_div_iff₀ (by positivity)] at hg
  have hl := pow_le_pow_left₀ (mul_pos (scale_pos hd.1 _) (by positivity)).le hg 2
  rw [mul_pow, pow_right_comm, show (16:ℝ)^2 = 256 by norm_num, mul_comm] at hl
  exact (le_div_iff₀ (sq_pos_of_pos (scale_pos hd.1 _))).mpr (hl.trans (hs h))

theorem penalty_bounds (hd : Width δ) (hz : 0 ≤ z) (m : ℕ) :
    penalty δ z m ≤ z / scale δ (m/2)^2 ∧
    z / scale δ (m/2)^2 ≤ penalty δ z m + penalty δ z m ^ 2 := by
  let x := z / scale δ (m/2)^2
  let d := depth δ z m
  have hx : 0 ≤ x := by unfold x; positivity
  have h1 : (1:ℝ) ≤ (1+(d:ℝ))^2 := one_le_pow₀ (by simp)
  rw [show penalty δ z m = x / (1+(d:ℝ))^2 by have := scale_pos hd.1 (m/2); unfold penalty x d; field_simp]
  refine ⟨div_le_self hx h1, ?_⟩
  by_cases hd0 : d = 0
  · simp [hd0,x, sq_nonneg]
  have h2 : (1:ℝ)+d ≤ 2^d := by
    rw [add_comm]
    exact_mod_cast (Nat.lt_two_pow_self (n := d))
  have h3 : (((1:ℝ)+d)^2) ^ 2 ≤ x := by
    rw [← pow_mul, show (2:ℕ)*2 = 4 by norm_num]
    apply (pow_le_pow_left₀ (by positivity) h2 4).trans
    rw [pow_right_comm]
    exact (pow_le_pow_left₀ (by norm_num) (by norm_num : (2:ℝ)^4 ≤ 256) d).trans
      (threshold_growth hd hd0)
  apply le_add_of_nonneg_of_le (by positivity)
  rw [div_pow, le_div_iff₀ (by positivity), sq x]
  exact mul_le_mul_of_nonneg_left h3 hx

theorem programScale_sq (hd : Width δ) (hz : 0 ≤ z) (hm : 0 < m) :
    Between (1/4) 2 (programScale δ z m ^ 2) (noiseRate δ z m) := by
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hS := S_pos hd m
  let a := 1 / qScale δ m
  let b := Real.sqrt (m*z) / ((1 + (depth δ z m:ℝ)) * bigS δ m)
  let t := qRate δ m * penalty δ z m
  have ha : 0 < a := by unfold a; positivity
  have hb : 0 ≤ b := by unfold b; positivity
  have ht : 0 ≤ t := by unfold t qRate penalty; positivity
  have h1 : noiseRate δ z m = a^2 + t := by unfold noiseRate a t qRate; ring
  have h2 : b^2 = t * (m*(qScale δ m * scale δ (m/2) / bigS δ m)^2) := by
    unfold b t qRate penalty
    rw [div_pow, Real.sq_sqrt (by positivity)]
    field_simp
  rw [h1]
  change Between _ _ ((a+b)^2) _
  obtain ⟨h3,h4⟩ := split_rates hd hm
  constructor
  · nlinarith only [mul_le_mul_of_nonneg_left h3 ht,h2,mul_nonneg ha.le hb,sq_nonneg a]
  · nlinarith only [mul_le_mul_of_nonneg_left h4 ht,h2,sq_nonneg (a-b)]

end Img.Proofs
