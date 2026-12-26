import Matsubara
open Finset
open scoped BigOperators
namespace Pressure.Time
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {n m : ℕ} [NeZero n]

/- Sharp count after summing the cyclic frequency in a high loop.
   Use length m+1 so there is always a first index. -/
def survives (m n : ℕ) : Finset (Fin (m+1) → Fin n) :=
  univ.filter fun f => n ∣ ∑ i, (f i).val

lemma mem_survives (f : Fin (m+1) → Fin n) :
    f ∈ survives m n ↔ n ∣ ∑ i, (f i).val := by simp [survives]

lemma surviving_count (m : ℕ) : (survives m n).card ≤ n ^ m := by
  let tail : ↥(survives m n) → (Fin m → Fin n) := fun f i => f.val i.succ
  have hinj : Function.Injective tail := by
    intro f g heq
    have hs (i : Fin m) : f.val i.succ = g.val i.succ := congrFun heq i
    have h1 := (mem_survives f.val).mp f.property
    have h2 := (mem_survives g.val).mp g.property
    rw [Fin.sum_univ_succ] at h1 h2
    simp_rw [hs] at h1
    have hzero : (f.val 0).val = (g.val 0).val := by
      by_contra hh
      rcases lt_or_gt_of_ne hh with h|h
      · have h3 := Nat.le_of_dvd (by omega) (Nat.dvd_sub h2 h1)
        omega
      · have h3 := Nat.le_of_dvd (by omega) (Nat.dvd_sub h1 h2)
        omega
    apply Subtype.ext
    funext i
    exact Fin.cases (Fin.ext hzero) hs i
  simpa using Fintype.card_le_of_injective tail hinj

lemma surviving_power (f : Fin (m+1) → Fin n) (hf : f ∈ survives m n) :
    n - (m+1) ≤ ∑ i, (n-1-(f i).val) := by
  have hs := (mem_survives f).mp hf
  have hp : 0 < n := NeZero.pos n
  have hsum : (∑ i, (f i).val) ≤ (m+1) * (n-1) := by
    simpa using sum_le_card_nsmul univ (fun i => (f i).val) (n-1)
      (fun i _ => Nat.le_sub_one_of_lt (f i).isLt)
  have hm : (∑ i, (f i).val) ≤ m * n := by
    obtain ⟨j,hj⟩ := hs
    have hjm : j ≤ m := by
      by_contra hc
      have hle := Nat.mul_le_mul_left n (show m+1 ≤ j by omega)
      have he : (m+1)*(n-1)+(m+1) = n*(m+1) := by
        rw [mul_comm n, ← Nat.mul_succ, show (n-1).succ = n by omega]
      omega
    rw [hj, mul_comm]
    exact Nat.mul_le_mul_right n hjm
  rw [sum_tsub_distrib univ (f := fun _ => n-1)
      (g := fun i => (f i).val) (fun i _ => Nat.le_sub_one_of_lt (f i).isLt)]
  simp only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul]
  have he : (m+1)*(n-1)+(m+1) = m*n+n := by
    rw [← Nat.mul_succ, show (n-1).succ = n by omega, show (m+1)*n = m*n+n by ring]
  omega


def mode (Δ : ℂ) (a : ℝ) (k i : Fin n) : ℂ :=
  -Δ / (1 + (a : ℂ)^n) * rot k ^ i.val * (a : ℂ) ^ (n-1-i.val)

lemma prop_shifted {a : ℝ} (ha : 0 ≤ a) (Δ : ℂ) (j k : Fin n) :
    prop Δ a (j+k) = ∑ i : Fin n, mode Δ a k i * freq j ^ i.val := by
  rw [finite_prop (admissible ha) Δ, Finset.mul_sum]
  apply sum_congr rfl
  intro i _
  rw [mode, freq_add, mul_pow]
  ring

lemma mode_bound {a b : ℝ} (ha : 0 ≤ a) (hb : a ≤ b) (Δ : ℂ) (k i : Fin n) :
    ‖mode Δ a k i‖ ≤ ‖Δ‖ * b^(n-1-i.val) := by
  have h0 : 1 ≤ ‖1 + (a : ℂ)^n‖ := by
    rw [← Complex.ofReal_pow, ← Complex.ofReal_one, ← Complex.ofReal_add,
      Complex.norm_real, Real.norm_of_nonneg (by positivity)]
    exact le_add_of_nonneg_right (by positivity)
  rw [mode, norm_mul, norm_mul, norm_div, norm_neg, norm_pow, norm_rot,
      one_pow, mul_one, norm_pow, Complex.norm_real, Real.norm_of_nonneg ha]
  exact mul_le_mul (div_le_self (norm_nonneg _) h0)
    (pow_le_pow_left₀ ha hb _) (pow_nonneg ha _) (norm_nonneg _)

def word (Δ : ℂ) (a : Fin (m+1) → ℝ) (k f : Fin (m+1) → Fin n) : ℂ :=
  (∏ i, mode Δ (a i) (k i) (f i)) * ∑ j : Fin n, freq j ^ (∑ i, (f i).val)

theorem loop_expansion (Δ : ℂ) (a : Fin (m+1) → ℝ) (ha : ∀ i, 0 ≤ a i)
    (k : Fin (m+1) → Fin n) :
    (∑ j : Fin n, ∏ i, prop Δ (a i) (j + k i)) =
     ∑ f ∈ survives m n, word Δ a k f := by
  calc
    _ = ∑ f : Fin (m+1) → Fin n, word Δ a k f := by
      have hp (j : Fin n) : (∏ i, prop Δ (a i) (j + k i)) =
          ∑ f : Fin (m+1) → Fin n, ∏ i, mode Δ (a i) (k i) (f i) * freq j ^ (f i).val := by
        rw [← Fintype.prod_sum (κ := fun _ => Fin n) (fun i t =>
          mode Δ (a i) (k i) t * freq j ^ t.val)]
        exact prod_congr rfl (fun i _ => prop_shifted (ha i) Δ j (k i))
      simp_rw [hp]
      rw [sum_comm]
      apply sum_congr rfl
      intro f _
      rw [word, Finset.mul_sum]
      apply sum_congr rfl
      intro j _
      rw [prod_mul_distrib, prod_pow_eq_pow_sum]
    _ = _ := by
      symm
      apply sum_subset (subset_univ _)
      intro f _ h
      rw [word, sum_pow_zero _ (mt (mem_survives f).mpr h), mul_zero]

lemma word_bound {b : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1) (Δ : ℂ) (a : Fin (m+1) → ℝ)
    (ha : ∀ i, 0 ≤ a i) (ha' : ∀ i, a i ≤ b)
    (k f : Fin (m+1) → Fin n) (hf : f ∈ survives m n) :
    ‖word Δ a k f‖ ≤ (‖Δ‖^(m+1) * b^(n-(m+1))) * n := by
  rw [word, norm_mul, norm_prod]
  apply mul_le_mul _ _ (norm_nonneg _) (by positivity)
  · calc
      _ ≤ ∏ i, ‖Δ‖ * b^(n-1-(f i).val) :=
        Finset.prod_le_prod₀ (fun _ _ => norm_nonneg _)
          (fun i _ => mode_bound (ha i) (ha' i) Δ _ _)
      _ ≤ _ := by
        rw [prod_mul_distrib, prod_pow_eq_pow_sum, prod_const, card_univ, Fintype.card_fin]
        exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hb hb' (surviving_power f hf))
          (by positivity)
  · apply (norm_sum_le _ _).trans
    simp [norm_pow, norm_freq]


theorem high_loop_sum {b : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1) (Δ : ℂ) (a : Fin (m+1) → ℝ)
    (ha : ∀ i, 0 ≤ a i) (ha' : ∀ i, a i ≤ b) (k : Fin (m+1) → Fin n) :
    ‖∑ j : Fin n, ∏ i, prop Δ (a i) (j + k i)‖ ≤
      ((n : ℝ)*‖Δ‖)^(m+1) * b^(n-(m+1)) := by
  rw [loop_expansion Δ a ha k]
  apply (norm_sum_le _ _).trans
  apply (sum_le_card_nsmul _ _ _
    (fun f h => word_bound hb hb' Δ a ha ha' k f h)).trans
  rw [nsmul_eq_mul]
  calc
    _ ≤ (n : ℝ)^m * ((‖Δ‖^(m+1) * b^(n-(m+1))) * n) := by
      apply mul_le_mul_of_nonneg_right _ (by positivity)
      exact_mod_cast surviving_count (n := n) m
    _ = _ := by rw [mul_pow, pow_succ (n : ℝ)]; ring

theorem high_loop_exp {c Δ : ℝ} (hc : 0 < c) (hΔ : 0 < Δ) (hcut : 0 ≤ 1-c*Δ)
    (a : Fin (m+1) → ℝ) (ha : ∀ i, 0 ≤ a i) (ha' : ∀ i, a i ≤ 1-c*Δ)
    (k : Fin (m+1) → Fin n) :
    ‖∑ j : Fin n, ∏ i, prop Δ (a i) (j + k i)‖ / (n * Δ) ≤
      ((n : ℝ)*Δ)^m * Real.exp (-(↑(n-(m+1)) : ℝ) * (c*Δ)) := by
  have h := high_loop_sum hcut (sub_le_self _ (by positivity)) Δ a ha ha' k
  rw [Complex.norm_real, Real.norm_of_nonneg hΔ.le] at h
  have hn : 0 < (n : ℝ) := by exact_mod_cast NeZero.pos n
  rw [div_le_iff₀ (by positivity)]
  refine h.trans ?_
  rw [pow_succ, mul_right_comm]
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  have h1 : 1-c*Δ ≤ Real.exp (-(c*Δ)) := by linarith [Real.add_one_le_exp (-(c*Δ))]
  apply (pow_le_pow_left₀ hcut h1 _).trans
  rw [← Real.exp_nat_mul, mul_neg, neg_mul]

#print axioms Pressure.Time.high_loop_sum
#print axioms Pressure.Time.high_loop_exp

end
end Pressure.Time

