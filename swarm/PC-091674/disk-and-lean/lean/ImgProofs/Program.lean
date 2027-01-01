import ImgDefs.Noisy
import ImgProofs.NoiseScales

noncomputable section
namespace Img.Proofs
variable {P : Program} {m n : ℕ} {δ z η C τ T : ℝ}

theorem program_bounds (h : ProgramBounds P m δ z C) (hd : Width δ) (hC : 0 < C) :
    1 ≤ C * optimum P z ∧ Between (1/(2*C)) C (optimum P z) (programScale δ z m) := by
  obtain ⟨a,ha,ha'⟩ := h.design
  have he : (Set.range (objective P z)).Nonempty := ⟨_,a,rfl⟩
  have hq := q_pos hd m
  have hS := S_pos hd m
  have h1 (k : P.K) : 1/qScale δ m ≤ C * objective P z k := by
    rw [div_le_iff₀ hq]
    have hle := le_max_left (P.shot k) (Real.sqrt z * P.op k)
    exact (h.shot k).trans ((mul_le_mul_of_nonneg_left hle (by positivity : 0 ≤ C*qScale δ m)).trans_eq
      (by unfold objective; ring))
  have h2 (k : P.K) : Real.sqrt (m*z) / ((1+(depth δ z m:ℝ))*bigS δ m) ≤
      C * objective P z k := by
    rw [div_le_iff₀ (by positivity)]
    exact (h.band k).trans_eq (by ring)
  have h3 : 1/C ≤ optimum P z := by
    apply le_csInf he
    rintro y ⟨k,rfl⟩
    rw [div_le_iff₀ hC, mul_comm]
    exact (one_le_div hq).mpr (scale_le_one hd.1 (by linarith [hd.2]) _)
      |>.trans (h1 k)
  have hb : BddBelow (Set.range (objective P z)) := by
    refine ⟨1/C,?_⟩
    rintro y ⟨k,rfl⟩
    rw [div_le_iff₀ hC,mul_comm]
    exact ((one_le_div hq).mpr (scale_le_one hd.1 (by linarith [hd.2]) _)).trans (h1 k)
  refine ⟨by rw [mul_comm]; exact (div_le_iff₀ hC).mp h3, ?_,
    (csInf_le hb (Set.mem_range_self a)).trans (max_le ha ha')⟩
  apply le_csInf he
  rintro y ⟨k,rfl⟩
  rw [div_mul_eq_mul_div, one_mul, div_le_iff₀ (by positivity),programScale]
  linarith [h1 k,h2 k]

theorem program_rate (h : ProgramBounds P m δ z C) (hd : Width δ) (hC : 0 < C)
    (hm : 0 < m) (hz : 0 ≤ z) :
    Between (1/(16*C^2)) (2*C^2) (optimum P z^2) (noiseRate δ z m) := by
  have hp := (program_bounds h hd hC).2
  have hs : 0 ≤ programScale δ z m := by
    have := q_pos hd m
    have := S_pos hd m
    unfold programScale
    positivity
  have hr := programScale_sq hd hz hm
  constructor
  · apply le_trans _ (pow_le_pow_left₀ (by positivity) hp.1 2)
    rw [mul_pow,div_pow]
    field_simp
    linarith only [hr.1]
  · have h1 : 0 ≤ optimum P z := le_trans (by positivity) hp.1
    apply (pow_le_pow_left₀ h1 hp.2 2).trans
    rw [mul_pow]
    exact (mul_le_mul_of_nonneg_left hr.2 (sq_nonneg C)).trans_eq (by ring)

/-- A common testing constant for C(x + √x). -/
theorem root_test {x : ℝ} (hC : 1 ≤ C) (hx : 0 ≤ x)
    (ht : 1/2 < C*(x+Real.sqrt x)) : noisyLower C < x := by
  have hc : 0 < C := by linarith
  unfold noisyLower
  rw [div_lt_iff₀ (by positivity)]
  by_contra! h
  have h1 : C*x ≤ 1/16 := by
    nlinarith only [h, mul_le_mul_of_nonneg_right hC (mul_nonneg hc.le hx)]
  have h2 : C*Real.sqrt x ≤ 1/4 := by
    apply le_of_sq_le_sq _ (by norm_num)
    rw [mul_pow, Real.sq_sqrt hx]
    linarith
  linarith

theorem noisy_counts (ok : ℕ → Prop) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1)
    (lower : ∀ n, ok n → noisyLower C * optimum P z^2 ≤ η*n)
    (upper : ∀ n : ℕ, 0 < n → 8*C^2 * optimum P z^2 ≤ τ^2*(η*n) → ok n) :
    ok (sInf {n | ok n}) ∧ NoisyLaw (sInf {n | ok n}) P m δ z η C τ := by
  have hc : 0 < C := by linarith
  obtain ⟨ht1,ht2⟩ := program_bounds h hd hc
  have hp : 0 < optimum P z := pos_of_mul_pos_right (by linarith : 0 < C*optimum P z) hc.le
  have hτ := ht.1
  let L := 8*C^2 * optimum P z^2 / (τ^2*η)
  have hL : 0 < L := by unfold L; positivity
  have hu : ok ⌈L⌉₊ := by
    apply upper _ (Nat.ceil_pos.mpr hL)
    have ht' := (div_le_iff₀ (by positivity : 0 < τ^2*η)).mp (Nat.le_ceil L)
    linarith
  have hmin : IsLeast {n | ok n} (sInf {n | ok n}) :=
    ⟨Nat.sInf_mem ⟨_,hu⟩, fun _ hx => Nat.sInf_le hx⟩
  have hl := lower _ hmin.1
  have hupper : η * (sInf {n | ok n} : ℕ) ≤ noisyUpper C τ * optimum P z ^ 2 := by
    have hh : (sInf {n | ok n} : ℕ) ≤ (⌈L⌉₊:ℝ) := by exact_mod_cast hmin.2 hu
    apply (mul_le_mul_of_nonneg_left (hh.trans (Nat.ceil_lt_add_one hL.le).le) he.le).trans
    have h1 : η ≤ C^2 * optimum P z^2 := by
      rw [← mul_pow]
      exact he'.trans (one_le_pow₀ ht1)
    rw [mul_add, mul_one, noisyUpper, add_mul]
    refine add_le_add (le_of_eq ?_) h1
    unfold L
    field_simp
  have hr := program_rate h hd hc hm hz
  have hn : 0 < noisyLower C := by unfold noisyLower; positivity
  have hn' : 0 < noisyUpper C τ := by unfold noisyUpper; positivity
  refine ⟨hmin.1,⟨hl,hupper⟩,ht2,?_,?_⟩
  · apply le_trans _ hl
    exact le_trans (le_of_eq (by ring : _ =
      noisyLower C * (1/(16*C^2)*noiseRate δ z m))) (mul_le_mul_of_nonneg_left hr.1 hn.le)
  · exact hupper.trans ((mul_le_mul_of_nonneg_left hr.2 hn'.le).trans_eq (by ring))

end Img.Proofs
