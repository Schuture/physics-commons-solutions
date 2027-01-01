import ImgProofs.DensityTest
import ImgProofs.LineSource

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {X : Type} [MeasureSpace X] {m n : ℕ} {δ τ : ℝ}

/-- Turn a weighted square-integral estimate and a pointwise floor
into a Pearson bound, including integrability of the likelihood ratio. -/
theorem weighted_chi {p q w : X → ℝ} {c : ℝ}
    (hp : IsPDF p) (hq : IsPDF q) (hc : 0 < c)
    (hpos : ∀ x, 0 < q x) (hf : ∀ x, c ≤ w x * q x)
    (hi : Integrable (fun x => w x * (p x-q x)^2)) :
    Integrable (fun x => (p x - q x)^2 / q x) ∧
    c * chiInt p q ≤ ∫ x, w x * (p x-q x)^2 := by
  have h (x : X) : c * ((p x - q x)^2/q x) ≤ w x * (p x-q x)^2 := by
    rw [← mul_div_assoc, div_le_iff₀ (hpos x),mul_right_comm (w x)]
    exact mul_le_mul_of_nonneg_right (hf x) (sq_nonneg _)
  have hme : AEStronglyMeasurable (fun x => (p x - q x)^2 / q x) volume :=
    ((hp.int.aemeasurable.sub hq.int.aemeasurable).pow_const 2 |>.div hq.int.aemeasurable).aestronglyMeasurable
  have hint : Integrable (fun x => (p x - q x)^2/q x) :=
    (hi.div_const c).mono' hme (ae_of_all _ fun x => by
      rw [norm_eq_abs, abs_of_nonneg (div_nonneg (sq_nonneg _) (hq.nonneg _)),
        le_div_iff₀ hc, mul_comm]
      exact h x)
  refine ⟨hint,?_⟩
  rw [chiInt, ← integral_const_mul]
  exact integral_mono (hint.const_mul c) hi h

theorem tilted_chi (hd : Width δ) (hm : 0 < m) (H : LineTransfer δ) (P : LinePower m δ) :
    Integrable (fun x => (slitImage m true δ x - slitImage m false δ x)^2 /
      slitImage m false δ x) ∧
    chiInt (slitImage m true δ) (slitImage m false δ) ≤
      576/25*(1+(m+1:ℝ)^2/4)*taylorE δ m^2/δ^2 := by
  have hδ := hd.1
  have hπ := pi_pos
  have hpos (x : ℝ) : 0 < slitImage m false δ x :=
    lt_of_lt_of_le (by positivity) (camera_floor hd m false x)
  have h (x : ℝ) : 25*δ^2/(288*π) ≤ (1+x^2) * slitImage m false δ x := by
    rw [mul_comm (1+x^2), ← div_le_iff₀ (by positivity), div_div]
    exact camera_floor hd m false x
  obtain ⟨a,_,ha,_⟩ := hard_sources hm
  have he (b : Bool) : IsPDF (slitImage m b δ) := ha δ b ▸ line_density H (a b)
  obtain ⟨hi,hc⟩ := weighted_chi (he true) (he false) (w := fun x => 1+x^2)
    (by positivity : 0 < 25*δ^2/(288*π)) hpos h P.int
  refine ⟨hi,?_⟩
  apply le_of_mul_le_mul_left _ (show 0 < 25*δ^2/(288*π) by positivity)
  exact (hc.trans P.bound).trans_eq (by field_simp; ring)

theorem line_necessary (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : LineTransfer δ) (P : LinePower m δ)
    (hs : densitySuccess (slitBeta m) (lineImage δ) τ n) :
    dLower δ m < n := by
  obtain ⟨a,_,ha,j,_,hj⟩ := hard_sources hm
  have hδ := hd.1
  have hπ := pi_pos
  obtain ⟨hi,hc⟩ := tilted_chi hd hm H P
  rw [← ha δ true, ← ha δ false] at hi hc
  have hpos (x : ℝ) : 0 < lineImage δ (a false) x := by
    rw [ha]
    exact lt_of_lt_of_le (by positivity) (camera_floor hd m false x)
  have hχ := density_necessary (a := a true) (b := a false) (sep_sufficient ht hj)
    (line_density H _) (line_density H _) hpos hi hs
  have h' := hχ.trans_le (mul_le_mul_of_nonneg_left hc (Nat.cast_nonneg n))
  have he : 0 < taylorE δ m := by unfold taylorE; positivity
  have heq : dLower δ m = log 2 /
      (576 / 25 * (1 + (m+1:ℝ)^2/4) * taylorE δ m ^ 2 / δ^2) := by
    rw [dLower,taylorE,Nat.mul_comm 2 m,pow_mul]
    field_simp
  rw [heq]
  exact (div_lt_iff₀ (by positivity)).mpr h'

end Img.Proofs
