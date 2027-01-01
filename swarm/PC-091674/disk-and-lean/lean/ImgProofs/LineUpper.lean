import ImgProofs.DensityAverage
import ImgProofs.LineSource
import ImgProofs.ExplicitUpper

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m n : ℕ} {δ τ h q : ℝ} {A : Coeffs m}

theorem phase_wave (a r : ℕ) (h x : ℝ) : phaseWave (freq a r*h) x = phase a r (h*x) := by
  simp only [phase,phaseWave, neg_mul, mul_assoc]

theorem line_monomial (H : LineTransfer δ) (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (a : Source) (i : Fin (m+1)) :
    Expect (lineImage δ a) (camValue h (h*δ) i)
      (allObjects.integral a (fun u => warp (h*δ) u ^ (i:ℕ))) := by
  have expn (u : ℝ) : warp (h*δ) u ^ (i:ℕ) =
      ∑ r ∈ Finset.range (i.val+1), (coeff (h*δ) i r * phase i r (h*δ*u)).re := by
    rw [← Complex.re_sum, ← binomial, ← Complex.ofReal_pow, Complex.ofReal_re]
  simp only [expn]
  rw [object_sum allObjects a (Finset.range (i.val+1))
    (fun r u => (coeff (h*δ) i r * phase i r (h*δ*u)).re) (by intro r; unfold phase; fun_prop)]
  have h1 (r : ℕ) (hr : r ∈ Finset.range (i.val+1)) :
      Expect (lineImage δ a)
        (fun x => (coeff (h*δ) i r * phase i r (h*x)).re / transfer h i r)
        (allObjects.integral a (fun u => (coeff (h*δ) i r * phase i r (h*δ*u)).re)) := by
    let z := coeff (h*δ) i r
    have ht := denominator hh hmh (Nat.le_of_lt_succ i.isLt)
      (Nat.le_of_lt_succ (Finset.mem_range.mp hr))
    have ht' : 0 < transfer h i r := by linarith
    have hb : |freq i r * h| ≤ 2 := by
      rw [abs_mul,abs_of_pos hh]
      unfold transfer at ht
      linarith
    have he := H a _ hb z
    simp only [phase_wave,abs_mul,abs_of_pos hh, ← mul_assoc h δ] at he
    change expectation (lineImage δ a) _ = transfer h i r * _ at he
    have hi : Integrable (fun x => lineImage δ a x * (z * phase i r (h*x)).re) :=
      (line_density H a).int.mul_bdd
        (show Continuous (fun x => (z * phase i r (h*x)).re) by unfold phase; fun_prop).aestronglyMeasurable
        (ae_of_all _ fun x => show ‖(z * phase i r (h*x)).re‖ ≤ ‖z‖ by
          rw [norm_eq_abs]
          exact (Complex.abs_re_le_norm _).trans_eq (by
            rw [norm_mul,phase,Complex.norm_exp_ofReal_mul_I,mul_one]))
    apply xp_congr (xp_mul (transfer h i r)⁻¹ (show Expect (lineImage δ a) _ _ from ⟨hi,he⟩))
    · intro x
      rw [div_eq_inv_mul]
    · rw [inv_mul_cancel_left₀ ht'.ne']
  exact xp_sum _ h1

theorem line_bias (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (H : LineTransfer δ)
    (B : Approximation allObjects (slitBeta m) A (angle δ τ m) (fun _ => 1)) (a : Source) :
    sqDist (densityMean (lineImage δ a) (cameraValue A (stepH τ m) (angle δ τ m) id))
      (slitBeta m a) ≤ (τ/4)^2 := by
  apply approx_bias hm hd ht B
  intro j
  simp only [one_mul]
  exact (xp_sum Finset.univ fun i _ => xp_mul (A j i)
    (line_monomial H (step_range hm ht).1 (step_range hm ht).2 a i)).val

theorem line_moments (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (H : LineTransfer δ)
    (B : Approximation allObjects (slitBeta m) A (angle δ τ m) (fun _ => 1)) (a : Source) :
    let g := cameraValue A (stepH τ m) (angle δ τ m) id
    (∀ j, Integrable (fun x => lineImage δ a x * g x j)) ∧
    (∀ j, Integrable (fun x => lineImage δ a x * (g x j)^2)) ∧
    ∑ j, (expectation (lineImage δ a) (fun x => (g x j)^2) -
      densityMean (lineImage δ a) g j ^2) ≤ varianceFactor m * (4*(sin (angle δ τ m))⁻¹^(2*m)) := by
  intro g
  have ⟨hh,hmh⟩ := step_range hm ht
  have hs := angle_sin hm hd ht
  have hp := line_density H a
  let c := 2 * (sin (angle δ τ m))⁻¹ ^ m
  let v (j : Fin m) := (∑ i, |A j i|)*c
  have hb (j : Fin m) (x : ℝ) : |g x j| ≤ v j := by
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    unfold v
    rw [Finset.sum_mul]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (cam_bound hs hh hmh (Nat.le_of_lt_succ i.isLt) x) (abs_nonneg _)
  have hg (j : Fin m) : Continuous (fun x => g x j) := by
    unfold g cameraValue camValue phase
    fun_prop
  have hi (j : Fin m) : Integrable (fun x => lineImage δ a x * g x j ^ 2) :=
    hp.int.mul_bdd ((hg j).pow 2).aestronglyMeasurable
      (ae_of_all _ fun x => show ‖g x j ^ 2‖ ≤ v j ^ 2 by
        rw [norm_pow,norm_eq_abs]
        exact pow_le_pow_left₀ (abs_nonneg _) (hb _ x) 2)
  refine ⟨fun j => (xp_sum Finset.univ fun i _ => xp_mul (A j i)
    (line_monomial H hh hmh a i)).int,hi,?_⟩
  calc
    _ ≤ ∑ j : Fin m, multiplicity j * 16^m * c^2 := by
      refine Finset.sum_le_sum fun j _ => (sub_le_self _ (sq_nonneg _)).trans ?_
      have hV := xp_const hp (v j ^ 2)
      calc
        _ ≤ expectation (lineImage δ a) (fun _ => v j^2) := by
          refine integral_mono (hi j) hV.int fun x => mul_le_mul_of_nonneg_left ?_ (hp.nonneg _)
          exact (sq_abs (g x j)).symm.trans_le (pow_le_pow_left₀ (abs_nonneg _) (hb _ x) 2)
        _ = v j ^ 2 := hV.val
        _ ≤ _ := by
          rw [show v j = _ * c from rfl,mul_pow]
          exact mul_le_mul_of_nonneg_right (coeff_sq B j) (sq_nonneg _)
    _ ≤ _ := by
      rw [← Finset.sum_mul,← Finset.sum_mul,mult_sum]
      have hc : c^2 = 4 * (sin (angle δ τ m))⁻¹ ^ (2*m) := by
        unfold c
        rw [mul_pow,← pow_mul,Nat.mul_comm m 2]
        norm_num
      rw [← hc]
      unfold varianceFactor
      apply (le_mul_of_one_le_left (by positivity) (by simp : (1:ℝ) ≤ m+1)).trans_eq
      ring

theorem line_sufficient (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : LineTransfer δ) :
    densitySuccess (slitBeta m) (lineImage δ) τ (dUpper δ τ m) := by
  have hq := angle_range hm hd ht
  have B := (explicit_approx allObjects (slitBeta m) (fun _ _ => rfl) hq.1 hq.2).2
  have hs := angle_sin hm hd ht
  have ht' := ht.1
  let g := cameraValue (legMatrix m) (stepH τ m) (angle δ τ m) id
  have hg : Measurable g := by
    apply Continuous.measurable
    unfold g cameraValue camValue phase
    fun_prop
  have hv (a : Source) := line_moments hm hd ht H B a
  refine density_sufficient (g := g) (line_density H) hg
    (fun a j => ⟨(hv a).1 j,rfl⟩) (fun a j => ⟨(hv a).2.1 j,rfl⟩)
    (line_bias hm hd ht H B) (fun a => (hv a).2.2) ?_ ?_
  · apply Nat.ceil_pos.mpr
    unfold budgetB varianceFactor
    positivity
  · have ht2 : 0 < τ^2 - (τ/4)^2 := by nlinarith
    rw [mul_comm (τ^2 - (τ/4)^2), ← div_le_iff₀ ht2]
    refine le_trans (le_of_eq ?_) (Nat.le_ceil _)
    unfold budgetB
    field_simp
    ring

end Img.Proofs
