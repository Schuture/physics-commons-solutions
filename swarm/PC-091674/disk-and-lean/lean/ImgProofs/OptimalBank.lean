import ImgProofs.EarlySlot

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z η τ : ℝ}

def bankOffset (L : ∀ i : Fin m, NoiseSlot δ z i) : Vec m := fun j =>
  (noiseConversion m).b j - ∑ i, (noiseConversion m).T i j * (L i).base

theorem slots_bias (hm : 0 < m) (L : ∀ i : Fin m, NoiseSlot δ z i) (u : Point) :
    sqDist (fun j => bankOffset L j +
      ∑ i, (noiseConversion m).T i j * signal (L i).K δ u.val)
      (fun j => legCoord (degree j) u.val) ≤ 10^80/m := by
  let e (i : Fin m) := signal (L i).K δ u.val - (L i).base - chebT (degree i) u.val
  let v : Vec m := fun j => ∑ i, (noiseConversion m).T i j * e i
  have hh := (len_linear (noiseConversion m).T e).trans (conversion_sum (noiseConversion m)
    (by norm_num) (by positivity : (0:ℝ) ≤ 10^32/m) (fun i => (L i).error u))
  have hl : lenSq v ≤ 10^80/m := by
    rw [← len_sq]
    apply (pow_le_pow_left₀ (len_nn _) hh 2).trans
    field_simp
    linarith only [show (1:ℝ) ≤ m by exact_mod_cast hm]
  rw [noise_combine]
  apply le_trans _ hl
  apply le_of_eq
  unfold sqDist lenSq
  apply Finset.sum_congr rfl
  intro j _
  simp only [bankOffset,combine,v,e,mul_sub,Finset.sum_sub_distrib]
  ring

theorem slot_peak {i : Fin m} (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z)
    (L : NoiseSlot δ z i) :
    ∃ R : ℝ, 0 < R ∧ opNorm L.K ≤ R ∧
      shotNorm L.K δ^2 + z*R^2 ≤ (2*10^32*slitT m δ z*(1/2:ℝ)^gap i)^2 := by
  let d := 10^32*slitT m δ z*(1/2:ℝ)^gap i
  have ht := slitT_pos hm hd z
  have hp : 0 < d := by unfold d; positivity
  have ho : 0 ≤ opNorm L.K := norm_nonneg _
  have hh : ∃ R : ℝ, 0 < R ∧ opNorm L.K ≤ R ∧ √z*R ≤ d := by
    rcases hz.eq_or_lt with he|he
    · subst z
      exact ⟨_,show 0 < opNorm L.K + 1 by linarith,by linarith,by rw [sqrt_zero,zero_mul]; exact hp.le⟩
    have h := sqrt_pos_of_pos he
    exact ⟨d/√z,by positivity,(le_div_iff₀ h).mpr (by rw [mul_comm]; exact L.noise),
      by rw [mul_div_cancel₀ _ h.ne']⟩
  obtain ⟨R,hR,h1,h2⟩ := hh
  refine ⟨R,hR,h1,?_⟩
  have h3 := pow_le_pow_left₀ (by positivity) h2 2
  rw [mul_pow,sq_sqrt hz] at h3
  have h4 : shotNorm L.K δ^2 ≤ d^2 := pow_le_pow_left₀ (shot_nn _ _) L.shot _
  rw [show 2*10^32*slitT m δ z*(1/2:ℝ)^gap i = 2*d by unfold d; ring]
  nlinarith only [h3,h4,sq_nonneg d]

theorem optimal_bank (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    Nonempty (ObservableBank m δ z (optimum (slitProgram m δ) z) (10^80)) := by
  obtain ⟨L⟩ := noise_slots hm hd z
  choose R hR h1 h2 using fun i => slot_peak hm hd hz (L i)
  have ht := slitT_pos hm hd z
  refine ⟨⟨fun i => (L i).K,fun i => (L i).symm,(noiseConversion m).T,bankOffset L,
    noise_weights,R,hR,h1,fun i => 2*10^32*slitT m δ z*(1/2:ℝ)^gap i,fun i => by positivity,
    h2,?_,slots_bias hm L⟩⟩
  apply (conversion_sum (noiseConversion m) (by norm_num)
    (by positivity : 0 ≤ 2*10^32*slitT m δ z) (fun _ => le_rfl)).trans
  change _ ≤ 10^80 * slitT m δ z
  linarith only [ht]

theorem optimal_dark_upper (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    η*protocolCount m δ η z τ ≤ noisyUpper (10^80) τ * optimum (slitProgram m δ) z ^ 2 := by
  obtain ⟨A⟩ := optimal_bank hm hd hz
  have hc : (1:ℝ) ≤ 10^80 := by norm_num
  have hq : qScale δ m ≤ 1 := scale_le_one hd.1 (by linarith [hd.2]) _
  have hp := (one_le_div (q_pos hd m)).mpr hq
  have hl := hp.trans (program_sandwich hm hd z).1
  have ha : 1 ≤ (10:ℝ)^80 * slitT m δ z := hl.trans
    (mul_le_mul_of_nonneg_right (by norm_num [balanceCost]) (slitT_pos hm hd z).le)
  let B := (10:ℝ)^80
  let T := slitT m δ z
  have ht' := ht.1
  let x := 8*B^2*T^2/(τ^2*η)
  have hx : 0 < x := by
    have : 0 < T := slitT_pos hm hd z
    unfold x B
    positivity
  let ok := countSuccess (slitBeta m) (protocolModel δ η z) τ
  have hn : ok ⌈x⌉₊ := by
    apply dark_observable A hm hz he hb (Nat.ceil_pos.mpr hx)
    have h := (div_le_iff₀ (by positivity : 0 < τ^2*η)).mp (Nat.le_ceil x)
    change 8*B^2*T^2 ≤ _
    linarith
  refine ⟨Nat.sInf_mem (s:={n | ok n}) ⟨_,hn⟩,?_⟩
  have hh : (protocolCount m δ η z τ:ℝ) ≤ (⌈x⌉₊:ℝ) := by
    exact_mod_cast (Nat.sInf_le (s:={n | ok n}) hn)
  apply (mul_le_mul_of_nonneg_left (hh.trans (Nat.ceil_lt_add_one hx.le).le) he.le).trans
  have h1 : η ≤ B^2*T^2 := by rw [← mul_pow]; exact he'.trans (one_le_pow₀ ha)
  rw [mul_add,mul_one,noisyUpper,add_mul]
  refine add_le_add (le_of_eq ?_) h1
  change η*x = 8*B^2/τ^2*T^2
  unfold x
  field_simp

end Img.Proofs
