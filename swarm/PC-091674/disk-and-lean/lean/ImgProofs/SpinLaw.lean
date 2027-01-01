import ImgProofs.SpinTest
import ImgProofs.OptimalBank

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ η z τ C : ℝ}

theorem optimal_spin_upper (sure : Bool) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (hz' : z ≤ 1/64) (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^81/m ≤ τ^2/2) :
    spinSuccess m δ η z τ sure (spinCount m δ η z τ sure) ∧
    η*spinCount m δ η z τ sure ≤ noisyUpper (10^81) τ * optimum (slitProgram m δ) z ^ 2 := by
  have hc : (1:ℝ) ≤ 10^81 := by norm_num
  have hq : qScale δ m ≤ 1 := scale_le_one hd.1 (by linarith [hd.2]) _
  have hp := (one_le_div (q_pos hd m)).mpr hq
  have hl := hp.trans (program_sandwich hm hd z).1
  have ha : 1 ≤ (10:ℝ)^81 * slitT m δ z := hl.trans
    (mul_le_mul_of_nonneg_right (by norm_num [balanceCost]) (slitT_pos hm hd z).le)
  let B := (10:ℝ)^81
  let T := slitT m δ z
  have ht' := ht.1
  let x := 8*B^2*T^2/(τ^2*η)
  have hx : 0 < x := by
    have : 0 < T := slitT_pos hm hd z
    unfold x B
    positivity
  let ok := spinSuccess m δ η z τ sure
  have hn : ok ⌈x⌉₊ := by
    refine spin_upper hm hd hz hz' he he' hb (Nat.ceil_pos.mpr hx) ?_ sure
    have h := (div_le_iff₀ (by positivity : 0 < τ^2*η)).mp (Nat.le_ceil x)
    change 8*B^2*T^2 ≤ _
    linarith
  refine ⟨Nat.sInf_mem (s:={n | ok n}) ⟨_,hn⟩,?_⟩
  have hh : (spinCount m δ η z τ sure:ℝ) ≤ (⌈x⌉₊:ℝ) := by
    exact_mod_cast (Nat.sInf_le (s:={n | ok n}) hn)
  apply (mul_le_mul_of_nonneg_left (hh.trans (Nat.ceil_lt_add_one hx.le).le) he.le).trans
  have h1 : η ≤ B^2*T^2 := by rw [← mul_pow]; exact he'.trans (one_le_pow₀ ha)
  rw [mul_add,mul_one,noisyUpper,add_mul]
  refine add_le_add (le_of_eq ?_) h1
  change η*x = 8*B^2/τ^2*T^2
  unfold x
  field_simp

theorem spin_program (sure : Bool) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (hz' : z ≤ 1/64) (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^81/m ≤ τ^2/2) :
    spinSuccess m δ η z τ sure (spinCount m δ η z τ sure) ∧
    Between (1/10^80) (noisyUpper (10^81) τ) (η*spinCount m δ η z τ sure)
      (optimum (slitProgram m δ) z ^ 2) := by
  obtain ⟨hs,hu⟩ := optimal_spin_upper sure hm hd ht hz hz' he he' hb
  have hτ := pow_le_pow_left₀ ht.1.le ht.2 2
  have hh : (10:ℝ)^33 ≤ m := by
    rw [div_le_iff₀ (by positivity)] at hb
    linarith only [hb,mul_le_mul_of_nonneg_right hτ (Nat.cast_nonneg (α:=ℝ) m)]
  exact ⟨hs,spin_lower hh hd hz hz' he he' ht hs,hu⟩

theorem spin_law (sure : Bool) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^81/m ≤ τ^2/2)
    (hc : 10^81 ≤ C) (B : BandDesign m δ z C) :
    NoisyLaw (spinCount m δ η z τ sure) (slitProgram m δ) m δ z η C τ := by
  have hC : 0 < C := by linarith
  have hh : shotConstant ≤ C := shot_comparison.trans (by unfold balanceCost; linarith)
  have h := slit_bounds hm hd hh B
  have ha := (program_bounds h hd hC).2
  have hr := program_rate h hd hC hm hz
  obtain ⟨_,hl,hu⟩ := spin_program sure hm hd ht hz hz' he he' hb
  let T := optimum (slitProgram m δ) z
  let y := η * spinCount m δ η z τ sure
  have h1 : noisyLower C * T^2 ≤ y := by
    apply le_trans _ hl
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    apply one_div_le_one_div_of_le (by positivity)
    nlinarith only [hc,pow_le_pow_left₀ (by norm_num) hc 2]
  have h2 : y ≤ noisyUpper C τ*T^2 := by
    apply hu.trans
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    have hh' := pow_le_pow_left₀ (by norm_num) hc 2
    exact add_le_add (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left hh' (by norm_num)) (sq_nonneg _)) hh'
  refine ⟨⟨h1,h2⟩,ha,?_,?_⟩
  · apply le_trans _ h1
    exact le_trans (le_of_eq (by ring : _ =
      noisyLower C * (1/(16*C^2)*noiseRate δ z m)))
      (mul_le_mul_of_nonneg_left hr.1 (by unfold noisyLower; positivity))
  exact h2.trans ((mul_le_mul_of_nonneg_left hr.2
    (by unfold noisyUpper; positivity : 0 ≤ noisyUpper C τ)).trans_eq (by ring))

end Img.Proofs
