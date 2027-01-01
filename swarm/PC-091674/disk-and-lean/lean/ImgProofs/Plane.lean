import ImgProofs.Effects
import ImgProofs.Quadratic

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped ContDiff
variable {T : Type} [TopologicalSpace T] [CompactSpace T]
  {m n : ℕ} {δ : ℝ}

theorem beam_exp (w : Beam T) (t : T) :
    NormedSpace.exp w t = Complex.exp (w t) := by
  rw [Complex.exp_eq_exp_ℂ]
  exact NormedSpace.map_exp (ContinuousMap.evalAlgHom ℝ ℂ t) (continuous_eval_const t) w

theorem plane_continuous (δ : ℝ) : Continuous (plane δ) := by
  apply ContinuousMap.continuous_of_continuous_uncurry
  simp only [plane,ContinuousMap.coe_mk,phaseWave]
  fun_prop

theorem tensorPlane_continuous (δ : ℝ) (n : ℕ) :
    Continuous (tensorPlane δ (n:=n)) := by
  apply ContinuousMap.continuous_of_continuous_uncurry
  simp only [tensorPlane,ContinuousMap.coe_mk,phaseWave]
  fun_prop

/-- Freeze all but one pupil coordinate. The other factors form v.
The remaining field evolves by the exponential of a bounded generator. -/
theorem slice_contrast (hm : 0 < m) (hd : 0 < δ)
    (B : Beam T →L[ℝ] Beam T →L[ℝ] ℝ) (hB : ∀ v w, |B v w| ≤ ‖v‖*‖w‖)
    (v : Beam T) (hv : ∀ t, ‖v t‖ = 1)
    (s : T → Point) (hs : Continuous s) :
    ∃ f : ℝ → ℝ, Continuous f ∧
      (∀ u (p : Beam T), (∀ t, p t = v t * phaseWave (δ*(s t).val) u) → f u = B p p) ∧
      |arc m true f - arc m false f| ≤ taylorE δ m := by
  let w : Beam T := ⟨fun t => ↑(-(δ*(s t).val)) * Complex.I, by fun_prop⟩
  have hw : ‖w‖ ≤ δ := by
    apply (w.norm_le hd.le).mpr
    intro t
    simp only [w,ContinuousMap.coe_mk,norm_mul,Complex.norm_I,mul_one,
      Complex.norm_real,Real.norm_eq_abs,abs_neg,abs_mul,abs_of_pos hd]
    exact mul_le_of_le_one_right hd.le (abs_le.mpr (s t).property)
  let a : ℝ → Beam T := fun u => v * NormedSpace.exp (u • w)
  have he (u : ℝ) (t : T) : a u t = v t * phaseWave (δ*(s t).val) u := by
    simp only [a,ContinuousMap.mul_apply,beam_exp,ContinuousMap.smul_apply,w,
      ContinuousMap.coe_mk,phaseWave, Complex.real_smul]
    push_cast
    ring_nf
  have ha (u : ℝ) : ‖a u‖ ≤ 1 := by
    apply ((a u).norm_le (by norm_num)).mpr
    intro t
    rw [he,norm_mul,hv,phaseWave,Complex.norm_exp_ofReal_mul_I,one_mul]
  have hj (j : ℕ) (u : ℝ) : ‖iteratedDeriv j a u‖ ≤ 1*δ^j := by
    unfold a
    rw [orbit_iter]
    exact (norm_mul_le _ _).trans (mul_le_mul (ha u)
      (((w^j).norm_le (by positivity)).mpr fun t => by
        rw [ContinuousMap.pow_apply,norm_pow]
        exact pow_le_pow_left₀ (norm_nonneg _) ((w.norm_coe_le_norm _).trans hw) _)
      (norm_nonneg _) (by norm_num))
  have hsm : ContDiff ℝ ∞ a := orbit_smooth v w
  refine ⟨fun u => B (a u) (a u),(smooth_form B hsm hsm).continuous,?_,
    taylor_cancel hm (smooth_form B hsm hsm) ?_⟩
  · intro u p h
    have h' : a u = p := ContinuousMap.ext fun t => (he u t).trans (h t).symm
    exact congrArg₂ (fun x y => B x y) h' h'
  · intro x
    simpa only [one_mul] using form_derivative B hB hsm hsm hj hj m x

theorem plane_contrast (hm : 0 < m) (hd : 0 < δ)
    (B : Beam Point →L[ℝ] Beam Point →L[ℝ] ℝ) (hB : ∀ v w, |B v w| ≤ ‖v‖*‖w‖) :
    |arc m true (fun u => B (plane δ u) (plane δ u)) -
      arc m false (fun u => B (plane δ u) (plane δ u))| ≤ taylorE δ m := by
  obtain ⟨f,_,he,hf⟩ := slice_contrast hm hd B hB 1 (by simp) id continuous_id
  have h (u) : f u = B (plane δ u) (plane δ u) := he u _ (fun t => by simp [plane])
  simpa only [funext h] using hf

theorem tensorPlane_contrast (hm : 0 < m) (hd : 0 < δ)
    (B : Beam (ArrayPoint (n+1)) →L[ℝ] Beam (ArrayPoint (n+1)) →L[ℝ] ℝ)
    (hB : ∀ v w, |B v w| ≤ ‖v‖*‖w‖)
    (i : Fin (n+1)) (u : ArrayPoint n) :
    ∃ f : ℝ → ℝ, Continuous f ∧
      (∀ x : Point, f x.val =
        B (tensorPlane δ (Fin.insertNth (α:=fun _ => Point) i x u))
          (tensorPlane δ (Fin.insertNth (α:=fun _ => Point) i x u))) ∧
      |arc m true f - arc m false f| ≤ taylorE δ m := by
  let v : Beam (ArrayPoint (n+1)) :=
    ⟨fun t => ∏ j, phaseWave (δ*(t (i.succAbove j)).val) (u j).val, by unfold phaseWave; fun_prop⟩
  have hv (t) : ‖v t‖ = 1 := by
    simp only [v,ContinuousMap.coe_mk,norm_prod,phaseWave,Complex.norm_exp_ofReal_mul_I,
      Finset.prod_const_one]
  obtain ⟨f,hc,he,hf⟩ := slice_contrast hm hd B hB v hv (fun t => t i) (continuous_apply _)
  refine ⟨f,hc,fun x => he _ _ (fun t => ?_),hf⟩
  simp only [tensorPlane,v,ContinuousMap.coe_mk]
  rw [Fin.prod_univ_succAbove _ i]
  simp [mul_comm]

end Img.Proofs
