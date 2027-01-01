import ImgProofs.NormingTests
import ImgProofs.ProgramComparison
import ImgProofs.FiniteExtension

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem clean_normalize {K : ModeOp (6*m)} (h : K ∈ cleanSpace (6*m) m δ)
    (hp : 0 < noiseMoment K δ m) (z : ℝ) :
    slitT m δ z ≤ (1/noiseMoment K δ m)* max (shotNorm K δ) (√z * opNorm K) := by
  let c := 1/noiseMoment K δ m
  have hc : 0 < c := one_div_pos.mpr hp
  have hh : c • K ∈ cleanSpace (6*m) m δ := Submodule.smul_mem _ _ h
  have hf : feasible m δ (c • K) := by
    refine ⟨hh.1.1,hh.1.2,fun j hj hj' => ?_⟩
    change linearMoment _ δ j (c • K) = _
    rcases hj'.eq_or_lt with he|he
    · subst j
      rw [map_smul,smul_eq_mul,ite_eq_left rfl]
      exact one_div_mul_cancel hp.ne'
    rw [ite_eq_right he.ne]
    exact hh.2 j hj he
  have hb : BddBelow (Set.range (objective (slitProgram m δ) z)) := by
    refine ⟨0,?_⟩
    rintro _ ⟨a,rfl⟩
    exact (shot_nn a.val δ).trans (le_max_left _ _)
  apply (csInf_le hb (Set.mem_range_self (⟨c • K,hf⟩ : (slitProgram m δ).K))).trans
  rw [mul_max_of_nonneg _ _ hc.le]
  apply max_le_max
  · apply csSup_le ⟨_,Set.mem_range_self (⟨0,by norm_num⟩ : Point)⟩
    rintro _ ⟨u,rfl⟩
    change ‖(c • K) (projected _ δ u.val)‖ ≤ _
    rw [LinearMap.smul_apply,norm_smul,Real.norm_eq_abs,abs_of_pos hc]
    exact mul_le_mul_of_nonneg_left (shot_bound K δ u) hc.le
  change √z * opNorm (c • K) ≤ c * (√z * opNorm K)
  rw [mul_left_comm c]
  apply mul_le_mul_of_nonneg_left _ (sqrt_nonneg _)
  apply ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hc.le (norm_nonneg _))
  intro v
  change ‖c • K v‖ ≤ _
  rw [norm_smul,Real.norm_eq_abs,abs_of_pos hc,mul_assoc]
  exact mul_le_mul_of_nonneg_left (operator_action K v) hc.le

theorem below_tests (hm : 0 < m) (hd : Width δ) (hz : 0 < z)
    (K : ModeOp (6*m)) (h : K ∈ cleanSpace (6*m) m δ) (hn : K ≠ 0) :
    ∃ i : DualTest (6*m) δ z, slitT m δ z/2 * noiseMoment K δ m < i.val.2 K := by
  by_contra! h0
  obtain ⟨i,hi⟩ := op_test hz.le δ K
  have ht := slitT_pos hm hd z
  have hu := hi.symm.trans_le (h0 i)
  have hp : 0 < noiseMoment K δ m := pos_of_mul_pos_right
    ((mul_pos (sqrt_pos_of_pos hz) (op_positive hn)).trans_le hu) (by positivity)
  have hs : shotNorm K δ ≤ slitT m δ z/2 * noiseMoment K δ m := by
    apply csSup_le ⟨_,Set.mem_range_self (⟨0,by norm_num⟩ : Point)⟩
    rintro _ ⟨u,rfl⟩
    obtain ⟨j,hj⟩ := shot_test hz.le δ K u
    exact hj.symm.trans_le (h0 j)
  have hl := (clean_normalize h hp z).trans (mul_le_mul_of_nonneg_left (max_le hs hu)
    (one_div_pos.mpr hp).le)
  field_simp at hl
  linarith

theorem dual_weights (hm : 0 < m) (hd : Width δ) (hz : 0 < z) :
    ∃ (J : Type) (_ : Fintype J) (w : J → ℝ) (a : J → DualTest (6*m) δ z),
      IsLaw w ∧ ∀ K ∈ cleanSpace (6*m) m δ,
        slitT m δ z/2 * noiseMoment K δ m = ∑ j, w j * (a j).val.2 K := by
  obtain ⟨i,_⟩ := op_test hz.le δ (0 : ModeOp (6*m))
  have : Nonempty (DualTest (6*m) δ z) := ⟨i⟩
  exact finite_extension _ (fun i : DualTest (6*m) δ z => i.val.2)
    ((slitT m δ z/2) • linearMoment (6*m) δ m) (below_tests hm hd hz)

end Img.Proofs
