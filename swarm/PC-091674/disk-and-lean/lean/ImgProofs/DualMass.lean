import ImgProofs.ScaledDual

noncomputable section
namespace Img.Proofs
open Matrix Real
variable {n k : ℕ} {δ C : ℝ} {j : Fin (k+1)}

theorem row_vec_l1 {A : Mat n} (hb : rowBound A C) (v : Vec n) :
    ∑ i, |(v ᵥ* A) i| ≤ C * ∑ i, |v i| := by
  calc
    _ ≤ ∑ i, ∑ l, |v l| * |A l i| := by
      apply Finset.sum_le_sum
      intro i _
      simpa only [vecMul,dotProduct,abs_mul] using Finset.abs_sum_le_sum_abs (fun l => v l * A l i) Finset.univ
    _ ≤ _ := by
      rw [Finset.sum_comm,mul_comm,Finset.sum_mul]
      exact Finset.sum_le_sum fun l _ => by
        rw [← Finset.mul_sum]
        exact mul_le_mul_of_nonneg_left (hb l) (abs_nonneg _)

def modeGap (j i : Fin n) := (i.val-j.val)/2

theorem parity_tail {v : Vec n} {j : Fin n} {t : ℝ}
    (hp : ∀ i : Fin n, i.val%2 ≠ j.val%2 → v i = 0)
    (hc : 0 ≤ C) (ht : 0 ≤ t) (hu : t < 1)
    (h : ∀ i > j, ∀ r, i.val = j.val+2*r → v i ≤ C*t^r) :
    ∑ i ∈ Finset.univ.filter (fun i => j < i), v i ≤ C*t/(1-t) := by
  have he (i : Fin n) (hi : j < i) (hv : v i ≠ 0) :
      i.val = j.val+2*(modeGap j i - 1 + 1) := by
    have h' : i.val%2 = j.val%2 := by_contra fun hn => hv (hp i hn)
    unfold modeGap; omega
  apply geo_sum _ _ (fun i => modeGap j i-1) (mul_nonneg hc ht) ht hu
  · intro i hi hv
    have hij := (Finset.mem_filter.mp hi).2
    rw [mul_assoc,← pow_succ']
    exact h i hij _ (he i hij hv)
  · intro x hx vx y hy vy hxy
    have := he x (Finset.mem_filter.mp hx).2 vx
    have := he y (Finset.mem_filter.mp hy).2 vy
    omega

namespace DualRow
variable (D : DualRow δ j)

theorem error_mass (hd : Width δ) :
    ∑ i : Fin (k+1), |D.projection i - D.b i| ≤ 18/100*D.mass := by
  have he := row_vec_l1 (near_off (leg_near hd _)) D.b
  rw [vecMul_sub,vecMul_one] at he
  exact he

theorem b_low (hd : Width δ) :
    ∑ i ∈ Finset.univ.filter (fun i => i ≤ j), |D.b i| ≤ 1+18/100*D.mass := by
  have h := D.error_mass hd
  let s := Finset.univ.filter (fun i => i ≤ j)
  have hg : ∑ i ∈ s, |D.projection i| = 1 := by
    rw [Finset.sum_eq_single j]
    · simp [D.projection_le hd le_rfl]
    · intro i hi hn
      simp [D.projection_le hd (Finset.mem_filter.mp hi).2,hn.symm]
    · simp [s]
  rw [← hg]
  apply le_trans _ (add_le_add (le_refl _)
    ((Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ s)
      (fun _ _ _ => abs_nonneg _)).trans h))
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun i _ => by
    simpa only [sub_zero,abs_sub_comm (D.b i),add_comm] using abs_sub_le (D.b i) (D.projection i) 0

theorem b_high (hd : Width δ) (i : Fin (k+1)) (h : j < i) :
    |D.b i| ≤ (9/20 * D.mass)*(1/16:ℝ)^(i.val-j.val) := by
  have hp := scale_pos hd.1 j.val
  have hi := scale_pos hd.1 i.val
  apply le_of_mul_le_mul_right _ hp
  rw [← abs_of_pos hp,← abs_mul,← D.kw_b hd,abs_mul,abs_of_pos hp,
    abs_of_nonneg (mul_nonneg hi.le (sq_nonneg _))]
  have hΛ := (legΛ_sq i).2.trans (show (2*i.val+1:ℝ)/(i.val+1:ℝ) ≤ 2 by
    rw [div_le_iff₀ (by positivity)]; linarith)
  have hr := scale_geom hd.1 (by linarith [hd.2] : δ/4 ≤ 1/16) (show j.val ≤ i.val from h.le)
  have hb := D.b_mass
  exact (mul_le_mul (D.kw_high hd h) (mul_le_mul hr hΛ (sq_nonneg _) (by positivity))
    (by positivity) (by positivity)).trans_eq (by ring)

theorem b_weighted (hd : Width δ) :
    ∑ i ∈ Finset.univ.filter (fun i => j < i), ((modeGap j i:ℝ)+1)*|D.b i| ≤
      (9/20*D.mass)*(1/128)/(1-1/128) := by
  have hb := D.b_mass
  apply parity_tail (fun i hi => by simp [D.b_parity i hi]) (by positivity) (by norm_num)
    (by norm_num)
  intro i hi r hr
  have hg : modeGap j i = r := by unfold modeGap; omega
  have hle : (r:ℝ)+1 ≤ 2^r := by exact_mod_cast (show r+1 ≤ 2^r from Nat.lt_two_pow_self)
  rw [hg]
  apply (mul_le_mul hle (D.b_high hd i hi) (abs_nonneg _) (by positivity)).trans
  rw [hr,Nat.add_sub_cancel_left,pow_mul,mul_left_comm,← mul_pow]
  norm_num

theorem mass_bound (hd : Width δ) : D.mass ≤ 123/100 := by
  have he : D.mass = (∑ i ∈ Finset.univ.filter (fun i => i ≤ j), |D.b i|) +
      (∑ i ∈ Finset.univ.filter (fun i => j < i), |D.b i|) := by
    simpa [mass] using (Finset.sum_filter_add_sum_filter_not Finset.univ
      (fun i => i ≤ j) (fun i => |D.b i|)).symm
  have hh := D.b_weighted hd
  norm_num at hh
  have hhi := (Finset.sum_le_sum (s:=Finset.univ.filter (fun i => j < i)) (fun i _ =>
    le_mul_of_one_le_left (abs_nonneg (D.b i)) (by simp : 1 ≤ (modeGap j i:ℝ)+1))).trans hh
  linarith only [D.b_low hd,he,hhi,D.b_mass]

theorem top_large (hd : Width δ) : 3/4 ≤ |D.b j| := by
  have h := (Finset.single_le_sum (f:=fun i : Fin (k+1) => |D.projection i - D.b i|)
    (fun _ _ => abs_nonneg _) (Finset.mem_univ j)).trans (D.error_mass hd)
  rw [D.projection_le hd le_rfl,ite_eq_left rfl] at h
  linarith [D.mass_bound hd,le_abs_self (D.b j),le_abs_self (1-D.b j)]

end DualRow
end Img.Proofs
