import ImgProofs.PassTailBound

noncomputable section
namespace Img.Proofs
open Real Filter
variable {m n : ℕ} {δ : ℝ}

def jMap (δ : ℝ) (x : Vec m) (n : ℕ) :=
  truncBand (passColumn δ (act (camH m δ) x)) n

theorem jMap_close (hd : Width δ) (t : Fin m) (ht : degree t = m) (x : Vec m) (n : ℕ) :
    aNorm δ (jMap δ x n-padBand n x) ≤ 1152000000 / √m * aNorm δ x := by
  have hm := Nat.zero_lt_of_lt t.isLt
  have hp := hd.1
  have hg := cam_pos hd m
  have ha : 0 ≤ aNorm δ x := sqrt_nonneg _
  let R := 1000000*aNorm δ x/(m*dCam δ m)
  have hr : 0 ≤ R := by unfold R; positivity
  apply (band_tail_bound hd hm _ (show (0:ℝ) ≤ 6*R by positivity) ?_ ?_).trans
  · apply (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (cam_next hd hm) (show (0:ℝ) ≤ 192*m by positivity))
      (show (0:ℝ) ≤ 6*R by positivity)) (sqrt_nonneg _)).trans_eq
    unfold R
    rw [sqrt_div hp.le]
    field_simp
    ring
  · intro i hi
    have h : i.val < m := hi
    simp only [Pi.sub_apply,padBand,dite_eq_left h,sub_eq_zero]
    exact camH_apply hd x ⟨_,h⟩
  · intro i hi
    have h : ¬ i.val < m := by unfold degree at hi; omega
    simp only [Pi.sub_apply,padBand,dite_eq_right h,sub_zero]
    exact pass_extend hd x (band_capacity hd t ht x) hr _

theorem jMap_compare (hd : Width δ) (t : Fin m) (ht : degree t = m)
    (hm : 3000000000 ≤ √(m:ℝ)) (x : Vec m) (hn : m ≤ n) :
    quad (aGram m δ) x ≤ 4*quad (aGram n δ) (jMap δ x n) ∧
    quad (aGram n δ) (jMap δ x n) ≤ 3*quad (aGram m δ) x := by
  have hmp := Nat.zero_lt_of_lt t.isLt
  have hr : (1152000000:ℝ)/√m ≤ 1/2 := by rw [div_le_iff₀ (by positivity)]; linarith
  have hs := (jMap_close hd t ht x n).trans (mul_le_mul_of_nonneg_right hr
    (show 0 ≤ aNorm δ x from sqrt_nonneg _))
  have he : aNorm δ (padBand n x) = aNorm δ x := by rw [aNorm,aNorm,pad_quad hn]
  have hh := band_close hd (padBand n x) (jMap δ x n) (hs.trans_eq
    (by rw [he]; ring))
  rwa [pad_quad hn] at hh

theorem jMap_energy (P : PassbandBounds δ) (hd : Width δ) (t : Fin m) (ht : degree t = m)
    (hm : 3000000000 ≤ √(m:ℝ)) (x : Vec m) :
    quad (aGram m δ) x ≤ 256*wEnergy δ (synthesis δ (act (camH m δ) x)) ∧
    wEnergy δ (synthesis δ (act (camH m δ) x)) ≤ 192*quad (aGram m δ) x := by
  obtain ⟨Q,hQ,h1,h2⟩ := P.column _ (act (camH m δ) x)
  have ha : quad (aGram m δ) x ≤ 4*Q := le_of_tendsto_of_tendsto tendsto_const_nhds
    (hQ.const_mul 4) ((eventually_ge_atTop m).mono fun _ hn => (jMap_compare hd t ht hm x hn).1)
  have hb : Q ≤ 3*quad (aGram m δ) x := le_of_tendsto hQ
    ((eventually_ge_atTop m).mono fun _ hn => (jMap_compare hd t ht hm x hn).2)
  constructor <;> linarith only [ha,hb,h1,h2]

theorem pass_section (P : PassbandBounds δ) (hd : Width δ) (hm : 3000000000 ≤ √(m:ℝ)) :
    Nonempty (CameraSection m δ 1000000000000) := by
  have hp : 0 < m := by
    by_contra! h
    have : m = 0 := by omega
    norm_num [this] at hm
  let t : Fin m := ⟨m-1,by omega⟩
  have ht : degree t = m := by unfold degree t; simp [Nat.sub_add_cancel hp]
  refine ⟨⟨t,ht,camH m δ,?_,?_,?_,?_,hd,by norm_num⟩⟩
  · intro i j
    exact (camH_entry hd i j).trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (by norm_num) (df_pos hd i).le) (df_pos hd j).le)
  · exact (camH_pivot hd t ht).trans (mul_le_mul_of_nonneg_right (by norm_num)
      (mul_nonneg (S_pos hd _).le (abs_nonneg _)))
  · exact fun x => (jMap_energy P hd t ht hm x).1.trans
      (mul_le_mul_of_nonneg_right (by norm_num) (wEnergy_nn _ _))
  · exact fun x => (jMap_energy P hd t ht hm x).2.trans
      (mul_le_mul_of_nonneg_right (by norm_num) (band_nonneg hd _))

end Img.Proofs
