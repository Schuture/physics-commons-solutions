import ImgProofs.Movement

noncomputable section
namespace Img.Proofs
open Real
variable {k n : ℕ} {A : Source → Incident} {a b : Source} {e c l d : ℝ}

theorem normalize_tv {X : Type} [Fintype X] {p q : X → ℝ}
    (hp : IsLaw p) (hq : ∀ y, 0 ≤ q y) (hm : ∑ y, q y = d)
    (hd : 0 < d) (h : 2*tv p q ≤ e) : tv p (fun x => d⁻¹ * q x) ≤ e := by
  have he : |1-d| ≤ 2*tv p q := by
    rw [tv,mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0),← hp.mass,← hm,← Finset.sum_sub_distrib]
    exact Finset.abs_sum_le_sum_abs _ _
  have hu : 2*tv (fun x => d⁻¹ * q x) q = |1-d| := by
    rw [tv,mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)]
    have hu (x) : |d⁻¹*q x - q x| = |d⁻¹-1| * q x := by
      rw [show d⁻¹*q x - q x = (d⁻¹-1)*q x by ring,abs_mul,abs_of_nonneg (hq x)]
    simp only [hu,← Finset.mul_sum,hm]
    have hk := abs_mul (d⁻¹-1) d
    rw [abs_of_pos hd,sub_mul,inv_mul_cancel₀ hd.ne',one_mul] at hk
    exact hk.symm
  linarith only [he,hu,h,tv_triangle p (fun x => d⁻¹*q x) q]

theorem movement_test {E : Experiment Source} {L : ModeOp k → ℝ}
    (hn : 0 ≤ e) (h : Movement (A a) 1 l c L) (hl : 1/2 ≤ l) (hc : c ≤ e) (hq : Mass (A b) 1)
    (hs : ∀ s : Scan k, |scan s (A b) - scan s (A a) - L s.K| ≤ e-c)
    (hE : E ∈ incidentModel A n) (hv : E.Valid) :
    tv (E.p a) (E.p b) ≤ √(n*(2*e)) + n*e := by
  obtain ⟨hp,R,d,x,hr,hd,hz,hu,hw⟩ := h
  have hd' : 0 < d := by linarith
  have hR : Mass (d⁻¹ • R) 1 := by simpa only [inv_mul_cancel₀ hd'.ne'] using mass_smul (by positivity : 0 ≤ d⁻¹) hr
  have hh : Paired (A a) (d⁻¹ • R) (√(d⁻¹)*x) := by
    simpa only [one_smul,sqrt_one,one_mul] using paired_scale zero_le_one (by positivity : 0 ≤ d⁻¹) hz
  apply incident_test hp hq hR hh _ _ hE hv
  · rw [mul_pow,sq_sqrt (by positivity : 0 ≤ d⁻¹),← div_eq_inv_mul,sub_le_iff_le_add',← sub_le_iff_le_add,le_div_iff₀ hd']
    nlinarith only [sq_nonneg (x-1),hu,hc,mul_le_mul_of_nonneg_right (hl.trans hd) hn]
  intro X _ B hB t ht
  obtain ⟨hn,he⟩ := hq.2 B hB t ht
  obtain ⟨hn',he'⟩ := hr.2 B hB t ht
  apply normalize_tv ⟨hn,he⟩ hn' he' hd'
  obtain ⟨g,hg,hg'⟩ := sign_test (fun i => A b (B i) (t i)) (fun i => R (B i) (t i))
  obtain ⟨K,hK,hK'⟩ := score_hermitian hB g k
  let s : Scan k := ⟨X,B,t,hB,ht,g,hg,K,hK,hK'⟩
  rw [hg']
  change scan s (A b) - scan s R ≤ _
  linarith only [(abs_le.mp (hs s)).2,(abs_le.mp (hw s)).1]

end Img.Proofs
