import ImgProofs.Purification

noncomputable section
namespace Img.Proofs
open Real
variable {X : Type} [Fintype X] {p q r : X → ℝ} {d e h : ℝ} {n : ℕ}

theorem tv_triangle (p q r : X → ℝ) : tv p q ≤ tv p r + tv q r := by
  unfold tv
  rw [← add_div,← Finset.sum_add_distrib]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  apply Finset.sum_le_sum
  intro x _
  rw [show p x-q x = (p x-r x)-(q x-r x) by ring]
  exact abs_sub _ _

theorem tv_dominate (hp : IsLaw p) (hr : IsLaw r) (h1 : h ≤ 1)
    (hb : ∀ x, h * p x ≤ r x) : tv p r ≤ 1-h := by
  have ht : h ≤ ∑ x, min (p x) (r x) := by
    calc
      h = ∑ x, h * p x := by rw [← Finset.mul_sum,hp.mass,mul_one]
      _ ≤ _ := Finset.sum_le_sum fun x _ =>
        le_min (mul_le_of_le_one_left (hp.nonneg _) h1) (hb x)
  rw [overlap hp hr] at ht
  linarith

theorem affinity_div (q r : X → ℝ) (d : ℝ) (hd : 0 ≤ d) :
    finiteAffinity q (fun x => r x / d) = finiteAffinity q r / √d := by
  simp only [finiteAffinity,sqrt_div' _ hd,← mul_div_assoc,Finset.sum_div]

/-- A joint law dominated by an unnormalized comparison law. -/
theorem test_compatible (hp : IsLaw p) (hq : IsLaw q)
    (hd : 1 ≤ d) (hd' : d-1 ≤ e) (hh : 0 ≤ h) (ht : h^2 ≤ d) (he : d-h^2 ≤ e)
    (hr : ∑ x, r x = d^n) (hu : ∀ x, p x ≤ r x)
    (ha : h^n ≤ finiteAffinity q r) :
    tv p q ≤ n*e + √(n*e) := by
  have hd₀ : 0 < d := by linarith
  have hdp : 0 < d^n := by positivity
  have hx (x) : 0 ≤ r x := (hp.nonneg _).trans (hu x)
  let w (x) := r x / d^n
  have hw : IsLaw w := ⟨fun _ => div_nonneg (hx _) hdp.le,by
    simp only [w,← Finset.sum_div,hr,div_self hdp.ne']⟩
  have hu' : 1/d ≤ 1 := (div_le_one hd₀).mpr hd
  have ht' : h^2/d ≤ 1 := (div_le_one hd₀).mpr ht
  have hm : 1-1/d ≤ e := by
    calc
      _ = (d-1)/d := by field_simp
      _ ≤ d-1 := div_le_self (by linarith) hd
      _ ≤ _ := hd'
  have hn : 1-h^2/d ≤ e := by
    calc
      _ = (d-h^2)/d := by field_simp
      _ ≤ d-h^2 := div_le_self (by linarith) hd
      _ ≤ _ := he
  have htv : tv p w ≤ n*e := by
    apply le_trans _ ((fidelity_power ⟨by positivity,hu'⟩ n).trans
      (mul_le_mul_of_nonneg_left hm (Nat.cast_nonneg _)))
    apply tv_dominate hp hw (pow_le_one₀ (by positivity) hu')
    intro x
    rw [div_pow,one_pow,one_div,inv_mul_eq_div]
    exact div_le_div_of_nonneg_right (hu x) hdp.le
  apply (tv_triangle p q w).trans
  refine add_le_add htv (le_sqrt_of_sq_le ?_)
  apply (tv_affinity hq hw).trans
  apply le_trans _ ((fidelity_power ⟨by positivity,ht'⟩ n).trans
    (mul_le_mul_of_nonneg_left hn (Nat.cast_nonneg _)))
  apply sub_le_sub_left
  unfold w
  rw [affinity_div _ _ _ hdp.le,div_pow,← pow_mul,mul_comm,pow_mul,
    div_pow,sq_sqrt hdp.le]
  exact div_le_div_of_nonneg_right (pow_le_pow_left₀ (by positivity) ha 2) hdp.le

end Img.Proofs
