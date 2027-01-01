import ImgProofs.GridReadout
import ImgProofs.Approximation
import ImgProofs.Binomial
import ImgProofs.Polynomial
import ImgProofs.ExplicitLower

noncomputable section
namespace Img.Proofs
variable {Θ : Type} {m : ℕ} {τ δ q h : ℝ}
  {L : Mixtures Θ} {C : Experiment Θ} {loc : C.X → ℝ}
  {A : Coeffs m} {β : Θ → Vec m} {M : Model Θ} {D : Slit m}

theorem camera_monomial (H : FourierData C L h q m loc) (hh : 0 < h)
    (hmh : m*h ≤ 1/3) (a : Θ) (i : Fin (m+1)) :
    ev (C.p a) (fun x => camValue h q i (loc x)) =
      L.integral a (fun u => warp q u ^ (i:ℕ)) := by
  have expn (u : ℝ) : warp q u ^ (i:ℕ) =
      ∑ r ∈ Finset.range (i.val+1), (coeff q i r * phase i r (q*u)).re := by
    rw [← Complex.re_sum, ← binomial, ← Complex.ofReal_pow, Complex.ofReal_re]
  simp only [camValue, expn, ev_finsum]
  rw [object_sum L a (Finset.range (i.val+1))
    (fun r u => (coeff q i r * phase i r (q*u)).re) (by intro r; unfold phase; fun_prop)]
  refine Finset.sum_congr rfl fun r hr => ?_
  have hr' := Nat.le_of_lt_succ (Finset.mem_range.mp hr)
  have ht : 0 < transfer h i r :=
    lt_of_lt_of_le (by norm_num) (denominator hh hmh (Nat.le_of_lt_succ i.isLt) hr')
  rw [ev_div, H.fourier a i r hr', mul_div_cancel_left₀ _ ht.ne']

theorem cam_bias (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : FourierData C L (stepH τ m) (angle δ τ m) m loc)
    (B : Approximation L β A (angle δ τ m) (fun _ => 1)) (a : Θ) :
    sqDist (mean (C.p a) (cameraValue A (stepH τ m) (angle δ τ m) loc)) (β a) ≤ (τ/4)^2 := by
  apply approx_bias hm hd ht B
  intro j
  simp only [mean, cameraValue, ev_sum, ev_mul, one_mul]
  exact Finset.sum_congr rfl fun i _ =>
    congrArg (A j i * ·) (camera_monomial H (step_range hm ht).1 (step_range hm ht).2 a i)

theorem cam_variance (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : FourierData C L (stepH τ m) (angle δ τ m) m loc)
    (B : Approximation L β A (angle δ τ m) (fun _ => 1)) (a : Θ) :
    variance (C.p a) (cameraValue A (stepH τ m) (angle δ τ m) loc) ≤
      varianceFactor m * (4 * (Real.sin (angle δ τ m))⁻¹ ^ (2*m)) := by
  have hs := angle_sin hm hd ht
  have ⟨hh, hmh⟩ := step_range hm ht
  refine deterministic_variance B (H.valid a)
    (fun i x => camValue (stepH τ m) (angle δ τ m) i (loc x)) (by positivity) ?_
  refine fun i => ev_bound (H.valid a) fun x => ?_
  rw [← sq_abs]
  apply (pow_le_pow_left₀ (abs_nonneg _) (cam_bound hs hh hmh
    (Nat.le_of_lt_succ i.isLt) (loc x)) 2).trans_eq
  rw [mul_pow, ← pow_mul, Nat.mul_comm m 2]
  norm_num

theorem spectral_first (H : SpectralData M L h q m) (a : Θ) (i : Fin (m+1)) :
    ev (H.p a i) (H.Y i) =
      L.integral a (fun u => aperture q u * warp q u ^ i.val) := by
  simp only [H.first, ← pow_add, show i.val/2 + halfUp i = i.val by unfold halfUp; omega]

theorem spectral_second (hs : 0 < Real.sin q) (hh : 0 < h)
    (H : SpectralData M L h q m) (a : Θ) (i : Fin (m+1)) :
    ev (H.p a i) (fun x => H.Y i x ^ 2) ≤
      2/h * (Real.sin q)⁻¹ ^ (2 * halfUp m) := by
  have hN (j : ℕ) (hj : j ≤ halfUp m) : H.N j ≤ 2/h * (Real.sin q)⁻¹ ^ (2 * halfUp m) := by
    apply (H.intervals j hj).trans
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply (sum_sq_le_l1_sq _ _ (fun _ => norm_nonneg _)).trans
    rw [binomial_norm hs, ← pow_mul, Nat.mul_comm j 2]
    exact pow_le_pow_right₀ ((one_le_inv₀ hs).mpr (Real.sin_le_one _)) (Nat.mul_le_mul_left 2 hj)
  have h1 := hN (i.val/2) (by unfold halfUp; omega)
  have h2 := hN (halfUp i) (by unfold halfUp; omega)
  linarith only [H.second a i, h1, h2]

theorem spectral_bias (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : SpectralData M L (stepH τ m) (angle δ τ m) m)
    (B : Approximation L β A (angle δ τ m) (aperture (angle δ τ m))) (a : Θ) :
    sqDist (mean ((randomized H.p).p a) (randomValue A H.Y)) (β a) ≤ (τ/4)^2 := by
  apply approx_bias hm hd ht B
  intro j
  rw [random_mean (p := H.p)]
  simp only [spectral_first H]

theorem explicit_Q_sufficient (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : SpectralData M L (stepH τ m) (angle δ τ m) m)
    (B : Approximation L β A (angle δ τ m) (aperture (angle δ τ m))) :
    succeeds β M τ (qUpper δ τ m) := by
  have hs := angle_sin hm hd ht
  have hh := (step_range hm ht).1
  have ht' := ht.1
  have hv (a : Θ) := random_variance B H.valid a (by positivity)
    (spectral_second hs hh H a)
  have hw := ceiling_sufficient (τ := τ) (random_law H.valid) H.access _ (spectral_bias hm hd ht H B)
    hv (by unfold varianceFactor; positivity) (by nlinarith)
  unfold qUpper
  convert hw using 2
  unfold budgetB
  field_simp
  ring

theorem explicit_D_sufficient (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : FourierData C L (stepH τ m) (angle δ τ m) m loc)
    (B : Approximation L β A (angle δ τ m) (fun _ => 1)) :
    succeeds β (repeated C) τ (dUpper δ τ m) := by
  have hs := angle_sin hm hd ht
  have ht' := ht.1
  have hw := ceiling_sufficient (τ := τ) H.valid (fixed_access C) _ (cam_bias hm hd ht H B)
    (cam_variance hm hd ht H B) (by unfold varianceFactor; positivity) (by nlinarith)
  unfold dUpper
  convert hw using 2
  unfold budgetB
  field_simp
  ring

theorem explicit_counts (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : ExplicitInputs D δ τ) :
    (qLower δ m < nQ D τ ∧ nQ D τ ≤ qUpper δ τ m) ∧
    (dLower δ m < nD D τ ∧ nD D τ ≤ dUpper δ τ m) := by
  obtain ⟨h1,h2⟩ := angle_range hm hd ht
  obtain ⟨aq,ad⟩ := explicit_approx H.obj D.beta H.target h1 h2
  obtain ⟨S⟩ := spectral_grid hm (step_range hm ht).1 (step_range hm ht).2 h1 h2 H.access
  have hq := explicit_Q_sufficient hm hd ht S aq
  have hc := explicit_D_sufficient hm hd ht H.optical ad
  exact ⟨⟨explicit_Q_necessary H.pair hd ht (minimum ⟨_, hq⟩).1, photon_le hq⟩,
         ⟨explicit_D_necessary H.pair hd ht H.optical.valid (minimum ⟨_, hc⟩).1, photon_le hc⟩⟩

end Img.Proofs
