import ImgProofs.BandTriangle

noncomputable section
namespace Img.Proofs
open Real
variable {δ R : ℝ} {m n : ℕ}

theorem cam_next (hd : Width δ) (hm : 0 < m) :
    dCam δ (m+1) ≤ √(δ/m)*dCam δ m := by
  have hp := hd.1
  have := cam_pos hd m
  apply le_of_sq_le_sq _ (by positivity)
  rw [cam_sq hd,S_rec,mul_pow,sq_sqrt (by positivity),cam_sq hd,mul_comm (δ/_)]
  exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left hp.le
    (by positivity) (by linarith)) (S_pos hd _).le

theorem gap_power (d : ℕ) : (d:ℝ)+1 ≤ 2*(3/2:ℝ)^d := by
  induction d with
  | zero => norm_num
  | succ d ih =>
    rw [Nat.cast_succ,pow_succ]
    linarith [one_le_pow₀ (by norm_num : (1:ℝ) ≤ 3/2) (n:=d)]

theorem cam_tail_sum (hd : Width δ) (hm : 0 < m) (n : ℕ) :
    ∑ i ∈ Finset.univ.filter (fun i : Fin n => m < degree i), (degree i : ℝ)*dCam δ (degree i)
      ≤ 16*m*dCam δ (m+1) := by
  have hi := cam_pos hd (m+1)
  let A := 4*m*dCam δ (m+1)
  have ha : 0 ≤ A := by unfold A; positivity
  refine le_trans (geo_sum _ _ (fun i : Fin n => degree i-(m+1)) ha
    (by norm_num : (0:ℝ) ≤ 3/4) (by norm_num) ?_ ?_) (by unfold A; exact le_of_eq (by ring))
  · intro i h _
    have hmi : m+1 ≤ degree i := (Finset.mem_filter.mp h).2
    let d := degree i-(m+1)
    have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
    have he : (degree i:ℝ) = (m:ℝ)+1+d :=
      by exact_mod_cast (Nat.add_sub_of_le hmi).symm
    have hb : (degree i:ℝ) ≤ 4*m*(3/2:ℝ)^d := by
      have hg := gap_power d
      nlinarith only [he,hg,hm',mul_le_mul_of_nonneg_left hg (Nat.cast_nonneg (α:=ℝ) m),
        mul_nonneg (sub_nonneg.mpr hm') (Nat.cast_nonneg (α:=ℝ) d),
        one_le_pow₀ (by norm_num : (1:ℝ) ≤ 3/2) (n:=d)]
    have hp := cam_pos hd (degree i)
    apply (mul_le_mul hb (cam_geo hd hmi) hp.le (by positivity)).trans_eq
    change _ * (dCam δ (m+1) * (1/2:ℝ)^d) = A * (3/4:ℝ)^d
    rw [show (3/4:ℝ)=3/2*(1/2) by norm_num,mul_pow]
    unfold A
    ring
  · intro i hi _ j hj _ h
    have := (Finset.mem_filter.mp hi).2
    have := (Finset.mem_filter.mp hj).2
    unfold degree at *
    omega

theorem band_tail_bound (hd : Width δ) (hm : 0 < m) (x : Vec n) (hr : 0 ≤ R)
    (hl : ∀ i, degree i ≤ m → x i = 0)
    (hh : ∀ i, m < degree i → |x i| ≤ R*dCam δ (degree i)) :
    aNorm δ x ≤ 192*m*dCam δ (m+1)*R/√δ := by
  apply (band_l1 hd x).trans
  have hs := mul_le_mul_of_nonneg_left (cam_tail_sum hd hm n) hr
  refine le_trans (mul_le_mul_of_nonneg_left (le_trans ?_ hs) (by positivity :
    0 ≤ 12/√δ)) (by exact le_of_eq (by ring))
  rw [← Finset.sum_filter_of_ne (p:=fun i : Fin n => m < degree i)
    (fun i _ h => lt_of_not_ge (fun hi => h (by rw [hl i hi,abs_zero,mul_zero]))),Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => by
    rw [mul_left_comm R]
    exact mul_le_mul_of_nonneg_left (hh i (Finset.mem_filter.mp hi).2) (by positivity)

theorem band_capacity (hd : Width δ) (t : Fin m) (ht : degree t = m) (x : Vec m) (i : Fin m) :
    |x i| ≤ (1000000*aNorm δ x/(m*dCam δ m)) * normCam δ (degree i) := by
  have hp := hd.1
  have hm : 0 < m := Nat.zero_lt_of_lt i.isLt
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hi := cam_pos hd (degree i)
  have hj := cam_pos hd m
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  have h : dFrac δ i * |x i| ≤ 1000000*aNorm δ x/m := by
    by_cases he : i=t
    · subst i
      rw [df_top hd t ht,one_mul]
      have hh := band_coordinate hd.1 x t
      simp [gap,ht] at hh
      apply hh.trans
      field_simp; linarith
    have hh := (Finset.single_le_sum (f:=fun i => dFrac δ i * |x i|)
      (fun i _ => mul_nonneg (df_pos hd _).le (abs_nonneg _))
      (Finset.mem_erase.mpr ⟨he,Finset.mem_univ _⟩)).trans
      (section_sums t ht hd (C:=24) le_rfl x)
    have he : √(δ/m) ≤ 1 := sqrt_le_iff.mpr ⟨zero_le_one,by
      rw [one_pow,div_le_iff₀ (by positivity)]; linarith [hd.2]⟩
    apply hh.trans
    apply div_le_div_of_nonneg_right _ (by positivity)
    exact mul_le_mul_of_nonneg_right (by linarith) hn
  rw [df_eq hd] at h
  apply le_trans _ (mul_le_mul_of_nonneg_left (cam_le hd _) (by positivity :
    0 ≤ 1000000*aNorm δ x/(m*dCam δ m)))
  field_simp at h ⊢
  linarith

end Img.Proofs
