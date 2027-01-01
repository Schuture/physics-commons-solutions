import ImgProofs.Pivot
import ImgProofs.WeightedChi

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m n : ℕ} {δ C τ : ℝ}

theorem unit_energy (δ : ℝ) (v : Vec m) (t : Fin m) (hv : v t ≠ 0) :
    wEnergy δ (synthesis δ (unitLast v t)) * v t ^ 2 = wEnergy δ (synthesis δ v) := by
  have he (x : ℝ) : synthesis δ (unitLast v t) x * v t = synthesis δ v x := by
    rw [synthesis,synthesis,Finset.sum_mul]
    exact Finset.sum_congr rfl fun i _ => by unfold unitLast; field_simp
  rw [wEnergy,wEnergy,← integral_mul_const]
  exact integral_congr_ae (ae_of_all _ fun x => by dsimp only; rw [mul_assoc,← mul_pow,he])

theorem last_energy (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    {x : Vec m} (hr : aNorm δ x = slitRadius m δ)
    (hp : 1 ≤ 2*C * (bigS δ m * |act S.H x S.t|)) :
    wEnergy δ (synthesis δ (unitLast (act S.H x) S.t)) ≤
      4*C^3 * (slitRadius m δ * bigS δ m)^2 := by
  have hs := S_pos hd m
  have ht : act S.H x S.t ≠ 0 := by
    intro he
    rw [he,abs_zero,mul_zero,mul_zero] at hp
    norm_num at hp
  have he : quad (aGram m δ) x = slitRadius m δ ^ 2 := by
    rw [← hr,aNorm,sq_sqrt (aq_nn S hC _)]
  have hu := S.upper x
  rw [he] at hu
  have h := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) hp 2
  rw [one_pow,← mul_assoc,mul_pow,sq_abs] at h
  apply (le_mul_of_one_le_left (wEnergy_nn _ _) h).trans
  rw [mul_assoc,mul_comm _ (wEnergy _ _),unit_energy _ _ _ ht]
  exact (mul_le_mul_of_nonneg_left hu (sq_nonneg _)).trans_eq (by ring)

/-- S:chicam. The objects are constructed from the minimizer with its
lower harmonics, without postulating any pair or testing bound. -/
theorem section_chi (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    (hm : sectionThreshold C ≤ √m) :
    ∃ a b : Source, (9/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      (∀ x, 0 < lineImage δ b x) ∧
      Integrable (fun x => (lineImage δ a x - lineImage δ b x)^2 / lineImage δ b x) ∧
      chiInt (lineImage δ a) (lineImage δ b) ≤ chiFactor C * (slitRadius m δ * bigS δ m)^2 := by
  obtain ⟨x,hx,hr⟩ := last_minimizer hd S.t S.top
  have hp := last_ratio S hd hC hx hr hm
  have ht : act S.H x S.t ≠ 0 := by
    intro he
    rw [he,abs_zero,mul_zero,mul_zero] at hp
    norm_num at hp
  have he := unit_last_tail S hd hC hr hp hm
  obtain ⟨hv,hgap⟩ := last_packet S.t (show unitLast (act S.H x) S.t S.t = 1 from div_self ht) he
  obtain ⟨a,_,hf,hu,hs⟩ := tilted_sources hv δ
  obtain ⟨hpos,hi,hχ⟩ := camera_weighted_chi hd (a true) (a false) hf
  refine ⟨a true,a false,?_,hpos,hi,?_⟩
  · apply le_trans _ (Finset.single_le_sum
      (f:=fun j => (slitBeta m (a true) j - slitBeta m (a false) j)^2)
      (fun j _ => sq_nonneg _) (Finset.mem_univ S.t))
    rw [hs]
    exact pow_le_pow_left₀ (by norm_num) hgap 2
  apply hχ.trans
  simp only [hu]
  exact (mul_le_mul_of_nonneg_left (last_energy S hd hC hr hp)
    (by positivity : 0 ≤ 133120*π)).trans_eq (by unfold chiFactor; ring)

theorem section_necessary (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    (ht : Tolerance τ) (hm : sectionThreshold C ≤ √m)
    (hn : densitySuccess (slitBeta m) (lineImage δ) τ n) :
    log 2 / chiFactor C * dRate δ (slitRadius m δ) m < n := by
  obtain ⟨a,b,hg,hp,hi,hχ⟩ := section_chi S hd hC hm
  have hgap := lt_of_lt_of_le (show 16 * τ^2 < (9/10:ℝ)^2 by
    linarith [pow_le_pow_left₀ ht.1.le ht.2 2]) hg
  have h := density_necessary (a:=a) (b:=b) hgap (line_density (line_transfer δ) _)
    (line_density (line_transfer δ) _) hp hi hn
  have hr := (slit_r_range S hd hC).1
  have hs := S_pos hd m
  rw [dRate,div_mul_div_comm,mul_one,div_lt_iff₀ (by unfold chiFactor; positivity)]
  exact h.trans_le (mul_le_mul_of_nonneg_left hχ (Nat.cast_nonneg _))

end Img.Proofs
