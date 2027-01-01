import ImgProofs.Observation

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace ComplexConjugate
attribute [local instance] slit_probability
variable {k : ℕ}

def legSynth (x : ModeSpace k) : Beam Point :=
  ∑ i, x i • legField i.val

def axis (i : Fin (k+1)) : ModeSpace k := EuclideanSpace.single i 1

theorem axis_norm (i : Fin (k+1)) : ‖axis i‖ = 1 := by simp [axis]

theorem axis_sum (x : ModeSpace k) : ∑ i, x i • axis i = x := by
  ext j : 1
  simp [axis,Pi.single_apply]

theorem synth_eval (x : ModeSpace k) (t : Point) :
    legSynth x t = ∑ i, x i * legField i.val t := by
  simp [legSynth,ContinuousMap.sum_apply]

theorem synth_inner (x : ModeSpace k) (v : Beam Point) :
    ⟪fieldL2 (legSynth x),fieldL2 v⟫_ℂ = ⟪x,legProject k v⟫_ℂ := by
  simp only [legSynth,fieldL2,map_sum,map_smul,sum_inner,inner_smul_left,
    PiLp.inner_apply,RCLike.inner_apply,proj_leg_inner]
  apply Finset.sum_congr rfl
  exact fun i _ => mul_comm _ _

theorem synth_project (x : ModeSpace k) : legProject k (legSynth x) = x := by
  ext i : 1
  have h := orthonormal_iff_ite.mp (phased_orth k)
  rw [proj_leg_inner]
  unfold legSynth
  rw [map_sum,inner_sum]
  simp only [map_smul,inner_smul_right,h,mul_ite,mul_one,mul_zero,
    Finset.sum_ite_eq,Finset.mem_univ,ite_true]

theorem synth_energy (x : ModeSpace k) :
    (∫ t, ‖legSynth x t‖^2 ∂uniformSlit) = ∑ i, ‖x i‖^2 := by
  rw [← field_energy, ← PiLp.norm_sq_eq_of_L2]
  apply Complex.ofReal_injective
  simpa only [synth_project,inner_self_eq_norm_sq_to_K,Complex.ofReal_pow]
    using! synth_inner x (legSynth x)

theorem synth_dual (v : Beam Point) (x : ModeSpace k) :
    ⟪legProject k v,x⟫_ℂ = ∫ s, legSynth x s * conj (v s) ∂uniformSlit := by
  rw [← inner_conj_symm,← synth_inner,inner_conj_symm,field_inner]
  simp [RCLike.inner_apply]

end Img.Proofs
