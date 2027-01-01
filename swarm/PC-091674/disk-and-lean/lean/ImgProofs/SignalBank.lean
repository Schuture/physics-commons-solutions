import ImgProofs.SignalCosts

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ z : ℝ} {A : Square m}

def recenter (δ : ℝ) (A : Square m) (base : Vec m) : Vec m := fun j =>
  (noiseConversion m).b j - ∑ i, (noiseConversion m).T i j * (act A base i / scale δ (mode i))

theorem assembly_decode (S : BalancedSignals m δ) (A : Square m) (base : Vec m) (u : Point) :
    (fun j => recenter δ A base j + ∑ i, (noiseConversion m).T i j *
      signal (assembly S A i (1/scale δ (mode i))) δ u.val) =
    decode δ (noiseConversion m) A (idealPort δ S.N.ell (S.N.h u) - base) := by
  funext j
  simp only [assembly_signal, S.mean, decode,combine,act_sub,Pi.sub_apply,recenter,
    sub_div,mul_sub,Finset.sum_sub_distrib,show ∀ a b : ℝ, 1/a*b=b/a by intros; ring]
  ring

theorem assembly_bias (hm : 0 < m) (hd : Width δ) (S : BalancedSignals m δ)
    (hA : inversePair (harmonic_net S.N hd).G A) (hr : rowBound A 4)
    (u : Point) : sqDist
      (fun j => recenter δ A (harmonic_net S.N hd).baseline j + ∑ i, (noiseConversion m).T i j *
        signal (assembly S A i (1/scale δ (mode i))) δ u.val)
      (fun j => legCoord (degree j) u.val) ≤ balanceCost/m := by
  let N := harmonic_network S.N hd (by norm_num)
  rw [assembly_decode,noise_combine]
  apply (decode_error (noiseConversion m) (by norm_num) hd (by norm_num : (0:ℝ) ≤ 90)
    hA hr (inverse_parity (harmonic_net S.N hd).parity hA) (N.truncation u)).trans
  have hp : (0:ℝ) < m := by exact_mod_cast hm
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have hδ : δ^2 ≤ 1 := by nlinarith [hd.1,hd.2]
  unfold balanceCost
  field_simp
  linarith only [hδ,hm']

theorem balanced_bank (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    Nonempty (ObservableBank m δ z (balancedScale δ z m) balanceCost) := by
  obtain ⟨S⟩ := balanced_signals hd m
  obtain ⟨A,hA,hR⟩ := stable_inverse (harmonic_net S.N hd).rows
  have hr : rowBound A 4 := fun i => (hR i).trans (by norm_num)
  have hp (i : Fin m) : 0 < 1/scale δ (mode i) := one_div_pos.mpr (scale_pos hd.1 _)
  have hl := scale_pos hd.1 (m/2)
  refine ⟨⟨fun i => assembly S A i (1/scale δ (mode i)),fun i => assembly_symm _ _ _ _,
    (noiseConversion m).T,recenter δ A (harmonic_net S.N hd).baseline,noise_weights,
    pairPeak δ,fun i => mul_pos (hp i) (by positivity),fun i => assembly_op S hd hr i (hp i).le,
    pairBudget δ z,fun i => mul_pos (hp i) (by positivity),?_,noise_cost hd m z,
    assembly_bias hm hd S hA hr⟩⟩
  intro i
  apply le_trans _ (noise_power hd hz i)
  exact add_le_add_left (pow_le_pow_left₀ (shot_nn _ _) (assembly_shot S hr i (hp i).le) 2) _

end Img.Proofs
