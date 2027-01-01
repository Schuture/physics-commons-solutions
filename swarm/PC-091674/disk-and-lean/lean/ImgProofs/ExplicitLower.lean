import ImgDefs.Explicit
import ImgProofs.Testing
import ImgProofs.Angles

noncomputable section
namespace Img.Proofs
variable {m n : ℕ} {δ τ : ℝ} {D : Slit m}

/-- The usual elementary central binomial lower bound, squared. -/
theorem central_lower (hm : 0 < m) :
    ((4:ℝ)^m)^2 ≤ 4 * m * (Nat.centralBinom m : ℝ)^2 := by
  induction m, hm using Nat.le_induction with
  | base => norm_num [Nat.centralBinom, Nat.choose]
  | succ m hm ih =>
    have h : ((m:ℝ)+1) * (Nat.centralBinom (m+1) : ℝ) =
        2 * (2 * (m:ℝ) + 1) * (Nat.centralBinom m : ℝ) := by
      exact_mod_cast Nat.succ_mul_centralBinom_succ m
    rw [pow_succ (4:ℝ) m, Nat.cast_add, Nat.cast_one]
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < m+1 by positivity)
    nlinarith only [congrArg (fun z : ℝ => z^2) h,
      mul_le_mul_of_nonneg_left ih (show (0:ℝ) ≤ m+1 by positivity),
      sq_nonneg (Nat.centralBinom m : ℝ)]

theorem sep_sq (hm : 0 < m) : 1/2 ≤ sep m ^ 2 := by
  rw [sep, div_pow, mul_pow, Real.sq_sqrt (by positivity), le_div_iff₀ (by positivity)]
  nlinarith [central_lower hm, sq_nonneg (Nat.centralBinom m : ℝ)]

theorem sep_sufficient (ht : Tolerance τ) {a b : Vec m} {j : Fin m}
    (h : a j - b j = sep m) : 16*τ^2 < sqDist a b := by
  have hm : 0 < m := lt_of_le_of_lt (Nat.zero_le _) j.isLt
  have hτ : τ^2 ≤ (1/10:ℝ)^2 := pow_le_pow_left₀ ht.1.le ht.2 2
  calc
    _ < (1:ℝ)/2 := by linarith
    _ ≤ _ := sep_sq hm
    _ = (a j - b j)^2 := by rw [h]
    _ ≤ _ := Finset.single_le_sum (f := fun i => (a i - b i)^2)
      (fun i _ => sq_nonneg _) (Finset.mem_univ j)

theorem hard_sep (P : HardPair D δ) :
    D.beta P.plus P.last - D.beta P.minus P.last = sep m := by
  rw [P.coordsPlus, P.coordsMinus, P.top]
  exact arc_separation _

theorem trace_bound (P : HardPair D δ) (n : ℕ) : P.trace n ≤ n * taylorE δ m := by
  induction n with
  | zero => simp [P.initial]
  | succ n ih =>
    push_cast
    linarith [P.telescope n]

theorem explicit_Q_necessary (P : HardPair D δ) (hd : Width δ) (ht : Tolerance τ)
    (h : succeeds D.beta D.joint τ n) : qLower δ m < n := by
  obtain ⟨E, he, hv, g, hg⟩ := h
  have htv := distinguish (sep_sufficient ht (hard_sep P)) hv hg
  have ht' : 1 < n * taylorE δ m := by
    linarith [P.helstrom n E he hv, trace_bound P n]
  have hd' := hd.1
  rw [taylorE, ← mul_div_assoc, lt_div_iff₀ (by positivity), one_mul] at ht'
  exact (div_lt_iff₀ (by positivity : 0 < (2*δ)^m)).mpr ht'

theorem positive_floor (P : HardPair D δ) (hd : Width δ) (x : D.camera.X) :
    0 < D.camera.p P.minus x := by
  have hd' := hd.1
  have hpi := Real.pi_pos
  exact pos_of_mul_pos_right (lt_of_lt_of_le (by positivity) (P.floor x)) (P.weight x).le

theorem explicit_chi (P : HardPair D δ) (hd : Width δ) :
    chiSq (D.camera.p P.plus) (D.camera.p P.minus) ≤
    576/25 * (1 + (m+1:ℝ)^2/4) * taylorE δ m ^ 2 / δ^2 := by
  have hd' := hd.1
  have hpi := Real.pi_pos
  apply le_of_mul_le_mul_left _ (show 0 < 25*δ^2/(288*Real.pi) by positivity)
  rw [chiSq, Finset.mul_sum]
  refine le_trans (b := ∑ x, P.W x * (D.camera.p P.plus x - D.camera.p P.minus x)^2) ?_ ?_
  · refine Finset.sum_le_sum fun i _ => ?_
    have hi := positive_floor P hd i
    rw [← mul_div_assoc, div_le_iff₀ hi, mul_right_comm (P.W i)]
    exact mul_le_mul_of_nonneg_right (P.floor i) (sq_nonneg _)
  · refine P.plancherel.trans_eq ?_
    field_simp
    ring

theorem explicit_D_necessary (P : HardPair D δ) (hd : Width δ) (ht : Tolerance τ)
    (hv : D.camera.Valid) (h : succeeds D.beta (repeated D.camera) τ n) :
    dLower δ m < n := by
  have hd' := hd.1
  have hχ := camera_necessary (sep_sufficient ht (hard_sep P)) hv
    (fun x hx => ((positive_floor P hd x).ne' hx).elim) h
  have h' := hχ.trans_le (mul_le_mul_of_nonneg_left (explicit_chi P hd) (Nat.cast_nonneg n))
  have hf : (0:ℝ) < Nat.factorial m := by positivity
  have he : 0 < taylorE δ m := by unfold taylorE; positivity
  have heq : dLower δ m = Real.log 2 /
      (576 / 25 * (1 + (m+1:ℝ)^2/4) * taylorE δ m ^ 2 / δ^2) := by
    rw [dLower, taylorE, Nat.mul_comm 2 m, pow_mul]
    field_simp
  rw [heq]
  exact (div_lt_iff₀ (by positivity)).mpr h'

end Img.Proofs
