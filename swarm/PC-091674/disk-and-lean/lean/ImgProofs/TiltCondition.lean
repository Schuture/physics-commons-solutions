import ImgProofs.ContrastSupport
import ImgProofs.Leading

noncomputable section
namespace Img.Proofs
open Real MeasureTheory Matrix
variable {n m : ℕ} {C : ℝ}
attribute [local instance] arcsine_prob

def waves (v : Vec n) (z : ℝ) := ∑ i : Fin n, v i * chebC i z

theorem waves_cont (v : Vec n) : Continuous (waves v) :=
  continuous_finsetSum _ fun _ _ => continuous_const.mul (chebC_cont _)

theorem waves_square (v : Vec n) (μ : Measure Point) [IsProbabilityMeasure μ]
    (M : Mat n) (he : ∀ i j, M i j = ∫ u, chebC i u.val * chebC j u.val ∂μ) :
    (∫ u, waves v u.val ^ 2 ∂μ) = formVal M v := by
  have hw (u : Point) : waves v u.val ^ 2 =
      ∑ i : Fin n, v i * (chebC i u.val * waves v u.val) := by
    simp only [sq,← mul_assoc,← Finset.sum_mul]
    rfl
  have h₁ (i : Fin n) : Integrable
      (fun u : Point => v i * (chebC i u.val * waves v u.val)) μ :=
    on_points (continuous_const.mul (((chebC_cont _).comp continuous_subtype_val).mul
      ((waves_cont v).comp continuous_subtype_val)))
  simp only [hw,integral_finsetSum _ (fun i _ => h₁ i),formVal,Matrix.mulVec,dotProduct]
  apply Finset.sum_congr rfl
  intro i _
  rw [integral_const_mul]
  congr 1
  have h₂ (j : Fin n) : Integrable
      (fun u : Point => chebC i u.val * (v j * chebC j u.val)) μ :=
    on_points (((chebC_cont _).comp continuous_subtype_val).mul (continuous_const.mul
      ((chebC_cont _).comp continuous_subtype_val)))
  simp only [waves,Finset.mul_sum,integral_finsetSum _ (fun j _ => h₂ j)]
  apply Finset.sum_congr rfl
  intro j _
  rw [he,← integral_mul_const]
  congr 1
  ext u
  ring

theorem arc_pair_nat (i j : ℕ) :
    arcMean (fun z => chebC i z * chebC j z) = if i=j then 1 else 0 := by
  by_cases h : i=j
  · subst j
    cases i with
    | zero =>
      simp only [show chebC 0 = fun _ => 1 by ext; simp [chebC],one_mul,arc_const,ite_true]
    | succ i =>
      simpa only [ite_true] using! arc_ortho (m:=i+1) ⟨i,by omega⟩ ⟨i,by omega⟩
  rw [ite_eq_right h]
  rcases lt_or_gt_of_ne h with h|h
  · exact arc_ortho_lt h
  simp_rw [mul_comm (chebC i _) (chebC j _)]
  exact arc_ortho_lt h

theorem waves_norm (v : Vec n) : arcMean (fun z => waves v z ^ 2) = lenSq v := by
  have he (i j : Fin n) : (1 : Mat n) i j =
      ∫ u, chebC i u.val * chebC j u.val ∂arcsine := by
    simpa [Matrix.one_apply,Fin.val_inj] using! (arc_pair_nat i j).symm
  rw [arcMean,waves_square v _ 1 he,formVal,Matrix.one_mulVec,len_dot]

theorem tilt_condition (n : ℕ) (hm : 0 < m) (s : Bool) :
    conditioned (tiltGram n m s) 2 := by
  intro v
  let _ := arc_prob hm s
  let f (z : ℝ) := waves v z ^ 2
  let g (z : ℝ) := (1+(if s then 1 else -1)*chebT m z/2)*f z
  have hf : Continuous f := (waves_cont v).pow 2
  have hg : Continuous g :=
    (continuous_const.add ((continuous_const.mul (cheb_cont _)).div_const _)).mul hf
  have hp (z : ℝ) : 1/2 ≤ 1+(if s then 1 else -1)*chebT m z/2 ∧
      1+(if s then 1 else -1)*chebT m z/2 ≤ 2 := by
    obtain ⟨h₁,h₂⟩ := abs_le.mp (cheb_abs m z)
    split <;> constructor <;> linarith
  have hl := arc_mono (f:=fun z => 1/2*f z) (continuous_const.mul hf) hg
    (fun u => mul_le_mul_of_nonneg_right (hp u.val).1 (sq_nonneg _))
  have hu := arc_mono hg (g:=fun z => 2*f z) (continuous_const.mul hf)
    (fun u => mul_le_mul_of_nonneg_right (hp u.val).2 (sq_nonneg _))
  rw [arc_mul,show arcMean f = _ from waves_norm v] at hl hu
  rw [← waves_square v (arcMeasure m s) (tiltGram n m s) (fun i j => rfl),tilt_mean m s (show Continuous (fun z => waves v z ^ 2) from hf)]
  change lenSq v ≤ 2*arcMean g ∧ arcMean g ≤ 2*lenSq v
  exact ⟨by linarith,hu⟩

theorem form_transform (U M : Mat n) (v : Vec n) :
    formVal (U*M*Uᵀ) v = formVal M (v ᵥ* U) := by
  rw [formVal,formVal,← mulVec_mulVec,← mulVec_mulVec,mulVec_transpose,
    dotProduct_mulVec v U]

theorem transform_condition (hm : 0 < m) (hc : 0 ≤ C) {U : Mat n}
    (hu : sqOpBound U C) (hl : sqOpFloor U C) (s : Bool) :
    conditioned (U * tiltGram n m s * Uᵀ) (2*C) := by
  intro v
  rw [form_transform]
  obtain ⟨h₁,h₂⟩ := tilt_condition n hm s (v ᵥ* U)
  constructor
  · linarith only [hl v,mul_le_mul_of_nonneg_left h₁ hc]
  · linarith only [h₂,hu v]

theorem tilt_root (hm : 0 < m) (hc : 0 < C) {U : Mat n}
    (hu : sqOpBound U C) (hl : sqOpFloor U C) (s : Bool) :
    ∃ R : Mat n, PositiveLower R ∧ R*Rᵀ = U*tiltGram n m s*Uᵀ ∧
      conditioned (R*Rᵀ) (2*C) := by
  let M := U*tiltGram n m s*Uᵀ
  have ht : (tiltGram n m s)ᵀ = tiltGram n m s := by
    ext i j
    simp [tiltGram,mul_comm]
  have hs (i j : Fin n) : M i j = M j i := by
    have he : Mᵀ = M := by simp [M,ht,Matrix.mul_assoc]
    exact congrArg (fun A : Mat n => A j i) he
  have hh := transform_condition hm hc.le hu hl s
  have hp (v : Vec n) (hv : v ≠ 0) : 0 < formVal M v := by
    have hn : 0 < lenSq v := by
      obtain ⟨i,hi⟩ := Function.ne_iff.mp hv
      exact (sq_pos_of_ne_zero hi).trans_le (Finset.single_le_sum
        (f:=fun i => v i^2) (fun _ _ => sq_nonneg _) (Finset.mem_univ i))
    exact pos_of_mul_pos_right (hn.trans_le (hh v).1) (by positivity)
  obtain ⟨R,hr,he⟩ := factor_exists M hs hp
  exact ⟨R,hr,he,by rw [he]; exact hh⟩

end Img.Proofs
