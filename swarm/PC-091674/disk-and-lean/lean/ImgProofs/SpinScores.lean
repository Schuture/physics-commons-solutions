import ImgProofs.SpinPower

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
open scoped InnerProductSpace
attribute [local instance] slit_probability
variable {k : ℕ} {δ z : ℝ} {I X : Type} [Fintype I] [Fintype X] {w : I → ℝ} {U : I → Spin k}

def spun (w : I → ℝ) (U : I → Spin k) (δ : ℝ) (a : Source) :=
  ∑ i, w i • pullSpin (U i) (scene δ a)

theorem spun_mass (hw : IsLaw w) (U : I → Spin k) (δ : ℝ) (a : Source) :
    Mass (spun w U δ a) 1 := by
  simpa only [mul_one,hw.mass] using! mass_sum fun i => mass_smul (hw.nonneg i) (mass_turn (U i) δ a)

theorem spun_law (hw : IsLaw w) (U : I → Spin k) (δ : ℝ) (a : Source)
    {B : Effects Point X} (hB : POVM uniformSlit B) :
    IsLaw (fun x => spun w U δ a (B x) 0) := by
  let t (x) := scene δ a (B x) 0
  have ht : IsLaw t := by
    let F : Experiment Source := ⟨X,fun a x => scene δ a (B x) 0⟩
    exact single_valid (E:=F) ⟨B,hB,fun _ _ => rfl⟩ a
  have he (x) : spun w U δ a (B x) 0 = spun w U δ a (B x) (t x) := by
    simp [spun,pullSpin,Finset.sum_apply]
  simp only [he]
  obtain ⟨h1,h2⟩ := (spun_mass hw U δ a).2 B hB t ht
  exact ⟨h1,h2⟩

theorem spin_effect (A : Spin k) (δ u : ℝ) (B : ModeBasis k) (y) :
    modeEffects B y (A.W (plane δ u)) (A.W (plane δ u)) =
      born B (A.U (projected k δ u)) y := by
  have he : legMap k (A.W (plane δ u)) = A.U (projected k δ u) := spin_project A _
  cases y with
  | none =>
    rw [mode_none,beamPair_self,← field_energy,spin_energy,field_energy,plane_energy,he]
    rfl
  | some i => rw [mode_some,he]; rfl

theorem spun_score (w : I → ℝ) (U : I → Spin k) (δ : ℝ) (a : Source)
    (B : ModeBasis k) (f : Option (Fin (k+1)) → ℝ) :
    ev (fun x => spun w U δ a (modeEffects B x) 0) f =
      allObjects.integral a (fun u => ev w (fun i => ev (born B ((U i).U (projected k δ u))) f)) := by
  have hc (i : I) (x : Option (Fin (k+1))) :
      Continuous (fun u => born B ((U i).U (projected k δ u)) x) := by
    have h := (U i).U.continuous.comp (projected_cont δ k)
    cases x <;> simp only [born] <;> fun_prop
  have hd (i : I) : Continuous (fun u => ev (born B ((U i).U (projected k δ u))) f) :=
    continuous_finsetSum _ fun x _ => (hc _ _).mul continuous_const
  simp only [ev,spun,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,pullSpin,scene,spin_effect,Finset.sum_mul]
  erw [Finset.sum_comm,object_sum allObjects a _
    (fun i u => w i * ev (born B ((U i).U (projected k δ u))) f)
    (fun i => continuous_const.mul (hd i))]
  refine Finset.sum_congr rfl fun i _ => ?_
  erw [object_mul,object_sum allObjects a _
    (fun x u => born B ((U i).U (projected k δ u)) x*f x)
    (fun x => (hc i x).mul continuous_const)]
  simp only [Mixtures.integral,integral_mul_const,Finset.mul_sum,mul_assoc]

theorem spin_read (hw : IsLaw w) (hu : ev w (fun i => spinSize (U i)^2) ≤ z)
    (hz : 0 ≤ z) (hz' : z ≤ 1/64) {K : ModeOp k} (h : K.IsSymmetric) (δ : ℝ) :
    ∃ (B : ModeBasis k) (f : Option (Fin (k+1)) → ℝ), ∀ a : Source,
      ev (fun x => spun w U δ a (modeEffects B x) 0) f = allObjects.integral a (signal K δ) ∧
      ev (fun x => spun w U δ a (modeEffects B x) 0) (fun x => f x^2) ≤
        64*(shotNorm K δ ^ 2 + z*opNorm K^2) := by
  obtain ⟨L,hL,he,_⟩ := spin_inverse hw hu hz' h
  obtain ⟨B,f,hf⟩ := spectral_basis L hL finrank_euclideanSpace_fin
  subst K
  refine ⟨B,f,fun a => ?_⟩
  rw [spun_score,spun_score]
  constructor
  · apply congrArg (allObjects.integral a)
    funext u
    rw [eval_signal,spin_pair]
    refine Finset.sum_congr rfl fun i _ => congrArg (w i * ·) ?_
    exact (Complex.ofReal_re _).symm.trans (congrArg Complex.re (hf _).1)
  simp_rw [fun x => (hf x).2]
  have := a.property
  have hc : Continuous (fun u => ev w (fun i => ‖L ((U i).U (projected k δ u))‖^2)) :=
    continuous_finsetSum _ fun i _ => continuous_const.mul
      ((L.continuous_of_finiteDimensional.comp ((U i).U.continuous.comp (projected_cont δ k))).norm.pow 2)
  apply le_trans (integral_mono (on_points (μ:=a.val) (hc.comp continuous_subtype_val))
    (integrable_const _) (fun u => ?_)) (by rw [integral_const,probReal_univ,one_smul])
  have hp : ‖projected k δ u.val‖ ≤ 1 := by
    apply le_of_sq_le_sq _ zero_le_one
    rw [one_pow]
    exact (leg_bessel k _).trans_eq (plane_energy _ _)
  apply (spin_rms hw hu hz hz' L _ hp).trans
  exact mul_le_mul_of_nonneg_left (add_le_add (pow_le_pow_left₀ (norm_nonneg _) (shot_bound _ _ u) 2)
    le_rfl) (by norm_num)

end Img.Proofs
