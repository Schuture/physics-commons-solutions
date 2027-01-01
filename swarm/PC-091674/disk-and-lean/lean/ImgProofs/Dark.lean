import ImgProofs.Program
import ImgProofs.Array
import ImgProofs.Adaptive
import ImgProofs.Detector
import ImgProofs.Quantum

noncomputable section
namespace Img.Proofs
variable {P : Program} {Θ : Type} {m n : ℕ} {δ C τ T z η : ℝ}
  {β : Θ → Vec m} {M : CountModel Θ}

theorem equivalent_risk {X Y : Type} (e : X ≃ Y) {q : Y → ℝ} {g : X → Vec m}
    {a : Vec m} {B : ℝ} (h : uniformRisk (q ∘ e) g a B) :
    uniformRisk q (g ∘ e.symm) a B := by
  obtain ⟨r,hr,hg⟩ := h
  refine ⟨r,hr,e.hasSum_iff.mp ?_⟩
  simpa [Function.comp_def] using hg

theorem dark_necessary (H : DarkInputs β M C T z η) (hC : 1 ≤ C) (he : 0 < η)
    (ht : Tolerance τ) (hT : 0 < T) (h : countSuccess β M τ n) :
    noisyLower C * T^2 ≤ η*n := by
  obtain ⟨E,he',hv,f,hf⟩ := h
  obtain ⟨U,hb,e,hp,hq⟩ := H.budget n E he' hv
  have hf1 := hf H.plus
  have hf2 := hf H.minus
  rw [hp] at hf1
  rw [hq] at hf2
  have hs : 8*τ^2 < sqDist (β H.plus) (β H.minus) :=
    lt_of_le_of_lt (by nlinarith) (target_separated ht H.gap)
  have hl := adaptive_necessary hb hs (equivalent_risk e hf1) (equivalent_risk e hf2)
  have hc : 0 < C := by linarith
  unfold noisyLower
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  rw [lt_div_iff₀ (by positivity)] at hl
  nlinarith only [hl, mul_le_mul_of_nonneg_right hC
    (show 0 ≤ C*η*n by positivity), show 0 ≤ C*η*n by positivity]

theorem dark_from_bank (A : NoiseBank β C T) (bound : Vec m)
    (pos : ∀ i, 0 < bound i) (peak : ∀ i x, |A.Y i x| ≤ bound i)
    (moment : ∀ a i, ev (A.p a i) (fun x => A.Y i x^2) + z*bound i^2 ≤ A.d i^2)
    (access : ∀ (k : Fin m → ℕ) (K : (i : Fin m) → A.X → Levels (k i) → ℝ),
      (∀ i x, IsLaw (K i x)) →
      countArray (fun a i => route (A.p a i) (K i)) (allocation A.w A.d) (η*n) z ∈ M n)
    (hm : 0 < m) (hz : 0 ≤ z)
    (he : 0 < η) (hb : C/m ≤ τ^2/2) (hn : 0 < n)
    (hl : 8*C^2 * T^2 ≤ τ^2*(η*n)) : countSuccess β M τ n := by
  have hN : 0 < η*n := by positivity
  choose k K hK hK' using fun i => dark_routing (pos i) (A.Y i) (peak i)
  let p := fun a i => route (A.p a i) (K i)
  let π := allocation A.w A.d
  let f := fun i => level (n := k i) (bound i)
  have hp (a i) : IsLaw (p a i) := (hK' i _ (A.valid a i)).1
  have hπ := alloc_pos hm A.pw A.pd
  refine ⟨_,access k K (fun i x => (hK i x).1),array_valid hp hπ hN hz,
    countDecode f A.w A.offset π (η*n) z,fun a => ?_⟩
  have hmean (i) : ev (p a i) (f i) = ev (A.p a i) (A.Y i) := (hK' i _ (A.valid a i)).2.1
  have hpower (i) : detectorPower (p a i) (f i) z ≤ 4 * A.d i ^ 2 := by
    apply ((hK' i _ (A.valid a i)).2.2 z hz).trans
    have hD : ev (A.p a i) (fun x => A.Y i x ^ 2) + z * bound i ^ 2 ≤ A.d i ^ 2 :=
      moment a i
    linarith only [hD,mul_nonneg hz (sq_nonneg (bound i))]
  refine ⟨_,?_,count_risk_formula hp hπ hN hz a f A.w A.offset (β a)⟩
  simp only [hmean]
  have hv := array_variance A hm hN _ hpower
  have hs : 4*(C*T)^2/(η*n) ≤ τ^2/2 := by
    rw [div_le_iff₀ hN]
    linarith only [hl]
  exact (add_le_add ((A.bias a).trans hb) (hv.trans hs)).trans_eq (by ring)

theorem dark_upper (H : DarkInputs β M C T z η) (hm : 0 < m) (hz : 0 ≤ z)
    (he : 0 < η) (hb : C/m ≤ τ^2/2) (hn : 0 < n)
    (hl : 8*C^2 * T^2 ≤ τ^2*(η*n)) : countSuccess β M τ n := by
  exact dark_from_bank H.bank H.bound H.pos H.peak H.moment (H.access n) hm hz he hb hn hl

theorem dark_noise (H : DarkInputs β M C (optimum P z) z η) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    countSuccess β M τ (darkCount β M τ) ∧ NoisyLaw (darkCount β M τ) P m δ z η C τ := by
  have hc : 0 < C := by linarith
  have hp := (program_bounds h hd hc).1
  have hT : 0 < optimum P z := pos_of_mul_pos_right (by linarith : 0 < C*optimum P z) hc.le
  exact noisy_counts _ h hm hd hz ht hC he he' (fun _ => dark_necessary H hC he ht hT)
    (fun _ => dark_upper H hm hz he hb)

end Img.Proofs
