import ImgDefs.Hilbert
import ImgProofs.FiniteEstimate
import Mathlib.Analysis.Normed.Operator.Extend

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace
variable {m n : ℕ} {δ : ℝ}

def pupilEmbedding (n : ℕ) : Beam (ArrayPoint n) →ₗ[ℂ] PupilSpace n := by
  have := copies_probability n slit_probability
  exact (ContinuousMap.toLp 2 (copies uniformSlit n) ℂ).toLinearMap

theorem embed_eq (v : Beam (ArrayPoint n)) :
    pupilVector v = pupilEmbedding n v := by
  have := copies_probability n slit_probability
  rw [pupilVector,dite_eq_left (inferInstance : IsFiniteMeasure (copies uniformSlit n))]
  rfl

theorem pupil_dense (n : ℕ) : DenseRange (pupilEmbedding n) := by
  have := copies_probability n slit_probability
  exact ContinuousMap.toLp_denseRange ℂ (copies uniformSlit n) ℂ (by norm_num : (2:ENNReal) ≠ ⊤)

theorem embed_norm (v : Beam (ArrayPoint n)) :
    ‖pupilEmbedding n v‖^2 = ∫ t, ‖v t‖^2 ∂copies uniformSlit n := by
  have := copies_probability n slit_probability
  have hm : pupilEmbedding n v =ᵐ[copies uniformSlit n] ⇑v :=
    ContinuousMap.coeFn_toLp _ v
  have h : ⟪pupilEmbedding n v,pupilEmbedding n v⟫_ℂ =
      ∫ t, ⟪v t,v t⟫_ℂ ∂copies uniformSlit n := by
    rw [L2.inner_def]
    apply integral_congr_ae
    filter_upwards [hm] with t ht
    rw [ht]
  simp only [inner_self_eq_norm_sq_to_K] at h
  apply Complex.ofReal_injective
  rw [← integral_complex_ofReal]
  simpa only [Complex.ofReal_pow] using! h

theorem embed_ext {x y : PupilSpace n}
    (h : ∀ v, ⟪x,pupilEmbedding n v⟫_ℂ = ⟪y,pupilEmbedding n v⟫_ℂ) : x = y := by
  apply ext_inner_right ℂ
  intro z
  exact (pupil_dense n).induction_on z (isClosed_eq (by fun_prop) (by fun_prop)) h

theorem embed_bound {Y : Type} [Fintype Y] {B : Effects (ArrayPoint n) Y}
    (h : POVM (copies uniformSlit n) B) (y : Y) (v w : Beam (ArrayPoint n)) :
    |B y v w| ≤ ‖pupilEmbedding n v‖*‖pupilEmbedding n w‖ := by
  have hs (t : Beam (ArrayPoint n)) : Real.sqrt (B y t t) ≤ ‖pupilEmbedding n t‖ := by
    rw [Real.sqrt_le_iff,embed_norm]
    exact ⟨norm_nonneg _,(Finset.single_le_sum (s:=Finset.univ) (f:=fun i => B i t t)
      (fun i _ => h.pos i t) (Finset.mem_univ y)).trans_eq (h.total t)⟩
  exact (effect_pair_bound h y v w).trans (mul_le_mul (hs v) (hs w) (by positivity) (norm_nonneg _))

end Img.Proofs
