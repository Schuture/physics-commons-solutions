import ImgProofs.FullExplicit
import ImgProofs.SlitSharp

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
variable {m n : ℕ} {δ τ C : ℝ} {A : Set Source}

theorem full_lower (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    1/(4*purCost 64)*qRate δ m < fullQ A τ m δ := by
  let n := fullCount A m δ τ
  let e := purCost 64 * qScale δ m^2
  let z := max 0 (1-e/2)
  obtain ⟨a,ha,_,j,_,hj⟩ := hard_sources hm
  obtain ⟨E,hE,hg⟩ := full_test (full_minimum A hm hd ht).1
    (class_sources hA ha true) (class_sources hA ha false) (sep_sufficient ht hj)
  have hv := slit_valid hE
  have hf := pur_cost_pos (by norm_num : (0:ℝ) < 64)
  have he : 0 ≤ e := mul_nonneg hf.le (sq_nonneg _)
  have hz : 0 ≤ z := le_max_left _ _
  have hz' : z ≤ 1 := max_le zero_le_one (by linarith)
  have hdist : 1-z^2 ≤ e := by
    have ht : 1-e/2 ≤ z := le_max_right _ _
    linarith only [ht,sq_nonneg (z-1)]
  have hw : ∀ᶠ N in atTop, Nonempty (PupilPair N m δ e) := by
    filter_upwards [eventually_ge_atTop (halfUp m)] with N hN
    obtain ⟨L⟩ := pupil_lu hd N
    exact finite_purification L hm hd (by norm_num) hN
  have ht' : tv (E.p (a true)) (E.p (a false))^2 ≤ 1 - (z^2)^n := by
    rw [← pow_mul,mul_comm, pow_mul]
    exact (tv_affinity (hv _) (hv _)).trans (sub_le_sub_left
      (pow_le_pow_left₀ (pow_nonneg hz n) (optical_affinity hm (uniform_pupil hd) hw a ha n E hE) 2) _)
  have h := ht'.trans ((fidelity_power ⟨sq_nonneg _,pow_le_one₀ hz hz'⟩ n).trans
    (mul_le_mul_of_nonneg_left hdist (Nat.cast_nonneg n)))
  have hn : 1/4 < n*e := (show 1/4 < tv (E.p (a true)) (E.p (a false))^2 by nlinarith).trans_le h
  have hq := q_pos hd m
  change 1/(4*purCost 64)*qRate δ m < n
  rw [qRate,div_mul_div_comm,div_lt_iff₀ (by positivity)]
  unfold e at hn
  linarith

theorem class_lower (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (S : CameraSection m δ C) (hC : 0 < C) (hm' : sectionThreshold C ≤ √m) :
    log 2 / chiFactor C * dRate δ (slitRadius m δ) m < classD A τ m δ := by
  obtain ⟨x,hx,hr⟩ := last_minimizer hd S.t S.top
  have hp := last_ratio S hd hC hx hr hm'
  have ht' : act S.H x S.t ≠ 0 := by
    intro he
    rw [he,abs_zero,mul_zero,mul_zero] at hp
    norm_num at hp
  have he := unit_last_tail S hd hC hr hp hm'
  obtain ⟨hv,hgap⟩ := last_packet S.t (show unitLast (act S.H x) S.t S.t = 1 from div_self ht') he
  obtain ⟨a,ha,hf,hu,hs⟩ := tilted_sources hv δ
  have ha' (b) : a b ∈ A := by
    apply hA
    change (a b).val ≪ uniformSlit
    rw [ha]; exact tilted_ac _ _
  obtain ⟨hpos,hi,hχ⟩ := camera_weighted_chi hd (a true) (a false) hf
  have hg : (9/10:ℝ)^2 ≤ sqDist (slitBeta m (a true)) (slitBeta m (a false)) := by
    apply le_trans _ (Finset.single_le_sum
      (f:=fun j => (slitBeta m (a true) j - slitBeta m (a false) j)^2)
      (fun j _ => sq_nonneg _) (Finset.mem_univ S.t))
    rw [hs]
    exact pow_le_pow_left₀ (by norm_num) hgap 2
  have hχ' : chiInt (lineImage δ (a true)) (lineImage δ (a false)) ≤
      chiFactor C * (slitRadius m δ * bigS δ m)^2 := by
    apply hχ.trans
    simp only [hu]
    exact (mul_le_mul_of_nonneg_left (last_energy S hd hC hr hp)
      (by positivity : 0 ≤ 133120*π)).trans_eq (by unfold chiFactor; ring)
  have h := class_chi hm hd ht (ha' true) (ha' false) (target_separated ht (by linarith)) hpos hi
  have hr := (slit_r_range S hd hC).1
  have hS := S_pos hd m
  rw [dRate,div_mul_div_comm,mul_one,div_lt_iff₀ (by unfold chiFactor; positivity)]
  exact h.trans_le (mul_le_mul_of_nonneg_left hχ' (Nat.cast_nonneg _))

end Img.Proofs
