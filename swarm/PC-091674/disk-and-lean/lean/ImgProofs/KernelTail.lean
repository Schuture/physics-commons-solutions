import ImgProofs.DualNorm

noncomputable section
namespace Img.Proofs
open Real
variable {i j s q : ℕ} {δ : ℝ}

def kTail (δ : ℝ) (i j N : ℕ) :=
  ∑ r ∈ Finset.range N, ((r:ℝ)+1) * |fourierK rawLeg δ i (j+2*(r+1))|

theorem tail_low (hd : Width δ) (h : i ≤ j) (N : ℕ) :
    kTail δ i j N ≤ (176/175)/14 := by
  have he : (176/175:ℝ)/14 = (176/175/16)/(1-1/8) := by norm_num
  rw [he]
  apply geo_sum _ _ id (by norm_num) (by norm_num) (by norm_num)
  · intro r _ _
    have hle : (r:ℝ)+1 ≤ 2^r := by exact_mod_cast (show r+1 ≤ 2^r from Nat.lt_two_pow_self)
    apply (mul_le_mul hle (leg_entry_decay hd (show i ≤ j+2*(r+1) by omega))
      (abs_nonneg _) (by positivity)).trans
    apply (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
      (pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 1/4) (by norm_num)
        (by omega : 2*(r+1) ≤ j+2*(r+1)-i)) (by norm_num : (0:ℝ) ≤ 176/175))
        (by positivity : 0 ≤ (2:ℝ)^r)).trans_eq
    rw [pow_mul,pow_succ,mul_left_comm,← mul_assoc ((2:ℝ)^r),← mul_pow]
    norm_num; ring
  · exact fun _ _ _ _ _ _ he => he

theorem leg_pair_decay (hd : Width δ) (j s q : ℕ) :
    |fourierK rawLeg δ (j+2*s) (j+2*q)| ≤ (176/175)*(1/11:ℝ)^((s-q)+(q-s)) := by
  rcases le_total s q with h|h
  · rw [show j+2*q = (j+2*s)+2*(q-s) by omega,Nat.sub_eq_zero_of_le h,zero_add]
    apply ((leg_bounds hd).envelope.up _ _).trans
    norm_num
    rw [div_eq_mul_inv,mul_comm]; norm_num
    gcongr; norm_num
  · rw [show j+2*s = (j+2*q)+2*(s-q) by omega,Nat.sub_eq_zero_of_le h,add_zero]
    exact ((leg_bounds hd).envelope.down _ _).trans_eq (by norm_num; ring)

theorem tail_high (hd : Width δ) (s j N : ℕ) :
    kTail δ (j+2*s) j N ≤ 5/2*((s:ℝ)+1) := by
  let g (r : ℕ) := (s-(r+1))+(r+1-s)
  let f (r : ℕ) := ((r:ℝ)+1) * |fourierK rawLeg δ (j+2*s) (j+2*(r+1))|
  let C := ((s:ℝ)+1)*(176/175)
  have hc : 0 ≤ C := by unfold C; positivity
  have hf (r) : f r ≤ C*(2/11:ℝ)^g r := by
    have he : (r:ℝ)+1 ≤ ((s:ℝ)+1)*2^(g r) := by
      have hg : (g r:ℝ)+1 ≤ 2^(g r) :=
        by exact_mod_cast (show g r+1 ≤ 2^(g r) from Nat.lt_two_pow_self)
      have hsq : (r:ℝ)+1 ≤ (s:ℝ)+g r := by exact_mod_cast (show r+1 ≤ s+g r by unfold g; omega)
      nlinarith [mul_le_mul_of_nonneg_left hg (Nat.cast_nonneg (α:=ℝ) s),Nat.cast_nonneg (α:=ℝ) (g r)]
    apply (mul_le_mul he (leg_pair_decay hd j s (r+1)) (abs_nonneg _)
      (by positivity)).trans_eq
    rw [show (2/11:ℝ)=2*(1/11) by ring,mul_pow]
    unfold g C
    ring
  have hs (u : Finset ℕ) (h : ∀ x ∈ u, ∀ y ∈ u, (x+1 ≤ s ↔ y+1 ≤ s)) :
      ∑ r ∈ u, f r ≤ C/(1-2/11) := by
    apply geo_sum _ _ g hc (by norm_num) (by norm_num) (fun r _ _ => hf r)
    intro x hx _ y hy _ hg
    have := h x hx y hy
    unfold g at hg
    omega
  change ∑ r ∈ Finset.range N, f r ≤ _
  rw [← Finset.sum_filter_add_sum_filter_not _ (fun r => r+1 ≤ s)]
  apply le_trans (add_le_add (hs _ (fun _ hx _ hy => iff_of_true (Finset.mem_filter.mp hx).2
    (Finset.mem_filter.mp hy).2)) (hs _ (fun _ hx _ hy => iff_of_false
    (Finset.mem_filter.mp hx).2 (Finset.mem_filter.mp hy).2)))
  unfold C
  norm_num
  linarith

end Img.Proofs
