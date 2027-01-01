import ImgProofs.MomentSpace
import Mathlib.Analysis.Normed.Module.HahnBanach

noncomputable section
namespace Img.Proofs
open Real
variable {k m : ℕ} {δ z : ℝ}

def DualTest (k : ℕ) (δ z : ℝ) :=
  {v : Point × (ModeOp k →ₗ[ℝ] ℝ) //
    ∀ K, (v.2 K)^2 ≤ ‖K (projected k δ v.1.val)‖^2 + z * opNorm K^2}

theorem norming_form {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (F : ModeOp k →ₗ[ℝ] E) (K : ModeOp k) :
    ∃ g : ModeOp k →ₗ[ℝ] ℝ, g K = ‖F K‖ ∧ ∀ L, |g L| ≤ ‖F L‖ := by
  obtain ⟨f,hf,he⟩ := exists_dual_vector'' ℝ (F K)
  refine ⟨f.toLinearMap.comp F,he,fun L => ?_⟩
  rw [← Real.norm_eq_abs]
  exact (f.le_opNorm (F L)).trans (mul_le_of_le_one_left (norm_nonneg _) hf)

theorem shot_test (hz : 0 ≤ z) (δ : ℝ) (K : ModeOp k) (u : Point) :
    ∃ i : DualTest k δ z, i.val.2 K = ‖K (projected k δ u.val)‖ := by
  let F : ModeOp k →ₗ[ℝ] ModeSpace k :=
    ⟨⟨fun L => L (projected k δ u.val),fun _ _ => rfl⟩,fun _ _ => rfl⟩
  obtain ⟨g,hg,h⟩ := norming_form F K
  refine ⟨⟨⟨u,g⟩,fun L => ?_⟩,hg⟩
  rw [← sq_abs]
  exact (pow_le_pow_left₀ (abs_nonneg _) (h L) 2).trans (le_add_of_nonneg_right (by positivity))

theorem op_test (hz : 0 ≤ z) (δ : ℝ) (K : ModeOp k) :
    ∃ i : DualTest k δ z, i.val.2 K = √z * opNorm K := by
  let F : ModeOp k →ₗ[ℝ] (ModeSpace k →L[ℂ] ModeSpace k) :=
    { toFun := fun L => L.toContinuousLinearMap
      map_add' := by intros; ext; rfl
      map_smul' := by intros; ext; rfl }
  obtain ⟨g,hg,h⟩ := norming_form F K
  let u : Point := ⟨0,by norm_num⟩
  refine ⟨⟨⟨u,√z • g⟩,fun L => ?_⟩,?_⟩
  · change (√z*g L)^2 ≤ _
    rw [mul_pow,sq_sqrt hz,← sq_abs (g L)]
    exact le_add_of_nonneg_of_le (sq_nonneg _)
      (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) (h L) 2) hz)
  exact congrArg (√z * ·) hg

theorem op_positive {K : ModeOp k} (h : K ≠ 0) : 0 < opNorm K := by
  apply norm_pos_iff.mpr
  intro he
  apply h
  ext x : 1
  exact congrArg (fun A : ModeSpace k →L[ℂ] ModeSpace k => A x) he

end Img.Proofs
