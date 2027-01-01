import ImgProofs.SectionRadius

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ C : ℝ}

theorem slit_r_range (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C) :
    0 < slitRadius m δ ∧ m/C ≤ slitRadius m δ ∧ slitRadius m δ ≤ C*m/√δ := by
  rw [← section_radius S hC]
  exact ⟨gram_pos _ hC hd,radius_bounds _ hC hd⟩

theorem degree_factor (i : Fin m) : (m:ℝ) ≤ ((gap i:ℝ)+1) * degree i := by
  have h : m = gap i + degree i := (Nat.sub_add_cancel i.isLt).symm
  have hc : 1 ≤ degree i := Nat.succ_pos _
  have h' : m ≤ (gap i + 1)*degree i := by
    rw [add_mul,one_mul]
    exact h.le.trans (Nat.add_le_add_right (Nat.le_mul_of_pos_right _ hc) _)
  exact_mod_cast h'

theorem weighted_coeff (hd : Width δ) (hc₀ : 24 ≤ C)
    (x : Vec m) (i : Fin m) (hi : degree i < m) :
    dFrac δ i * |x i| ≤ (2 * C * √(δ/m) * aNorm δ x / m) *
      (((gap i:ℝ)+1)^4 * (3/4:ℝ)^gap i) := by
  have hm := Nat.zero_lt_of_lt i.isLt
  have hC : 0 < C := by linarith
  have hδ := hd.1
  have hi' : 0 < degree i := Nat.succ_pos _
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  have hg : ((gap i:ℝ)+1)^3 ≤ ((gap i:ℝ)+1)^4 := pow_le_pow_right₀ (by simp) (by decide)
  have hc : |x i| ≤ C*((gap i:ℝ)+1)^4 / m * aNorm δ x := by
    apply (band_coord_le hd hc₀ x i).trans
    apply mul_le_mul_of_nonneg_right _ hn
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    calc
      _ ≤ C*((gap i:ℝ)+1)^2 * (((gap i:ℝ)+1)*degree i) :=
        mul_le_mul_of_nonneg_left (degree_factor i) (by positivity)
      _ = C*((gap i:ℝ)+1)^3*degree i := by ring
      _ ≤ _ := by gcongr
  have hd' := (df_strict hd i hi).trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num : (1/2:ℝ) ≤ 3/4) _)
    (by positivity))
  exact (mul_le_mul hd' hc (abs_nonneg _) (by positivity)).trans_eq (by ring)

/-- The first sum of (S:sums). -/
theorem section_sums (t : Fin m) (ht : degree t = m) (hd : Width δ) (hc₀ : 24 ≤ C) (x : Vec m) :
    (∑ i ∈ Finset.univ.erase t, dFrac δ i * |x i|) ≤
      32480 * C * √(δ/m) * aNorm δ x / m := by
  have hC : 0 < C := by linarith
  have hp := hd.1
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  let K := 2 * C * √(δ/m) * aNorm δ x / m
  have hk : 0 ≤ K := by unfold K; positivity
  calc
    _ ≤ ∑ i ∈ Finset.univ.erase t, K * (((gap i:ℝ)+1)^4 * (3/4:ℝ)^gap i) := by
      refine Finset.sum_le_sum fun i hi => weighted_coeff hd hc₀ x i ?_
      have hne : i.val ≠ t.val := fun h => (Finset.mem_erase.mp hi).1 (Fin.ext h)
      unfold degree at *
      omega
    _ ≤ ∑ i : Fin m, K * (((gap i:ℝ)+1)^4 * (3/4:ℝ)^gap i) :=
      Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _) (fun _ _ _ => by positivity)
    _ ≤ _ := by
      rw [← Finset.mul_sum]
      exact (mul_le_mul_of_nonneg_left (tail_sum m) hk).trans_eq (by unfold K; ring)

theorem section_off (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C) (x : Vec m) :
    (∑ i ∈ Finset.univ.erase S.t, dFrac δ i * |x i|) ≤
      (32480*C^2/√m) * (aNorm δ x / slitRadius m δ) := by
  have hm := top_idx S
  have hδ := hd.1
  obtain ⟨hr,_,hu⟩ := slit_r_range S hd hC
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  apply (section_sums S.t S.top hd S.size x).trans
  rw [← mul_div_assoc,le_div_iff₀ hr]
  apply (mul_le_mul_of_nonneg_left hu (by positivity :
    0 ≤ 32480 * C * √(δ/m) * aNorm δ x / m)).trans_eq
  rw [sqrt_div hd.1.le]
  field_simp

theorem section_full (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C) (x : Vec m) :
    (∑ i, dFrac δ i * |x i|) ≤ (32480*C^2+1) * (aNorm δ x / slitRadius m δ) := by
  have hm : (1:ℝ) ≤ m := by exact_mod_cast top_idx S
  have hr := (slit_r_range S hd hC).1
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ S.t),df_top hd _ S.top,add_mul]
  apply add_le_add
  · exact (section_off S hd hC x).trans (mul_le_mul_of_nonneg_right
      (div_le_self (by positivity) (one_le_sqrt.mpr hm)) (by positivity))
  · rw [one_mul,one_mul,le_div_iff₀ hr,mul_comm]
    exact last_coord hd S.t S.top x

theorem section_sum_entry (S : CameraSection m δ C) (hd : Width δ) (_hC : 0 < C)
    (x : Vec m) (i : Fin m) (I : Finset (Fin m)) :
    bigS δ m * |∑ j ∈ I, S.H i j * x j| ≤
      C * dFrac δ i * (∑ j ∈ I, dFrac δ j * |x j|) := by
  apply (mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs _ _) (S_pos hd _).le).trans
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun j _ => ?_
  rw [abs_mul,← mul_assoc,← mul_assoc]
  exact mul_le_mul_of_nonneg_right (S.entry i j) (abs_nonneg _)

theorem section_vector (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    (x : Vec m) (i : Fin m) :
    |act S.H x i| ≤
      (C*(32480*C^2+1) * aNorm δ x / (slitRadius m δ * bigS δ m)) * dFrac δ i := by
  have hs := S_pos hd m
  have hi := df_pos hd i
  have h := (section_sum_entry S hd hC x i Finset.univ).trans
    (mul_le_mul_of_nonneg_left (section_full S hd hC x) (by positivity))
  rw [mul_comm (bigS δ m),← le_div_iff₀ hs] at h
  exact h.trans_eq (by ring)

theorem section_row (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    (j : Fin m) (v : Vec m) :
    dot (thetaC m j) v ^ 2 ≤ (1/2:ℝ)^gap j *
      ((8*(C*(32480*C^2+1)))^2 * C * dRate δ (slitRadius m δ) m) *
        wEnergy δ (synthesis δ v) := by
  obtain ⟨x,rfl⟩ := section_span S hC v
  have hr := (slit_r_range S hd hC).1
  have hs := S_pos hd m
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  apply (theta_sq hd (by positivity) (section_vector S hd hC x) j).trans
  calc
    _ = (1/2:ℝ)^gap j * ((8*(C*(32480*C^2+1)))^2 *
        dRate δ (slitRadius m δ) m) * quad (aGram m δ) x := by
      rw [dRate, mul_pow, div_pow (_ * aNorm δ x),mul_pow _ (aNorm _ _),aNorm,sq_sqrt (aq_nn S hC x)]
      ring
    _ ≤ _ := by
      have hp : 0 < dRate δ (slitRadius m δ) m := by unfold dRate; positivity
      exact (mul_le_mul_of_nonneg_left (S.lower x) (by positivity :
        0 ≤ (1/2:ℝ)^gap j * ((8*(C*(32480*C^2+1)))^2 *
        dRate δ (slitRadius m δ) m))).trans_eq (by ring)

end Img.Proofs
