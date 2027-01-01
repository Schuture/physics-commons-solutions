import ImgProofs.SpinScores

noncomputable section
namespace Img.Proofs
variable {I X : Type} [Fintype I] [Fintype X] {k m n : ℕ} {δ η z τ : ℝ}
  {w : I → ℝ} {U : I → Spin k}

theorem spun_scale (c : ℝ) (w : I → ℝ) (U : I → Spin k) (δ : ℝ) (a : Source) (B : PupilForm) :
    spun w U δ a (c • B) 0 = c * spun w U δ a B 0 := by
  simp only [spun,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,pullSpin,scene,Mixtures.integral,
    MeasureTheory.integral_const_mul,Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => mul_left_comm _ _ _

theorem spin_access (δ η : ℝ) (w : I → ℝ) (U : I → Spin k)
    {B : Fin m → Effects Point X} (hB : ∀ i, POVM uniformSlit (B i)) {π : Vec m} (hπ : IsLaw π) :
    Accessible (incidentModel (spinInput δ η w U))
      (mixture (fun a i => let p := fun x => spun w U δ a (B i x) 0
                           stray p p η 0) π) := by
  let D : Effects Point (Fin m × Option X) := fun y =>
    match y.2 with
    | none => 0
    | some x => π y.1 • B y.1 x
  let t (y : Fin m × Option X) : ℝ := if y.2 = none then π y.1 else 0
  have ht : IsLaw t := by
    refine ⟨fun x => ?_,?_⟩
    · unfold t; split
      · exact hπ.nonneg _
      exact le_rfl
    simp [t,Fintype.sum_prod_type,Fintype.sum_option,hπ.mass]
  have hD : POVM uniformSlit D := by
    constructor
    · rintro ⟨i,_|x⟩ v w
      · rfl
      exact congrArg (π i * ·) ((hB i).symm x v w)
    · rintro ⟨i,_|x⟩ v w u <;> simp [D,(hB i).add,mul_add]
    · rintro ⟨i,_|x⟩ c v w <;> simp [D,(hB i).scale,mul_left_comm]
    · rintro ⟨i,_|x⟩ v
      · rfl
      exact congrArg (π i * ·) ((hB i).phase x v)
    · rintro ⟨i,_|x⟩ v
      · exact le_rfl
      exact mul_nonneg (hπ.nonneg _) ((hB i).pos _ _)
    · intro v
      have he (i : Fin m) : ∑ x : X, B i x v v = _ := (hB i).total v
      simp [D,Fintype.sum_prod_type,Fintype.sum_option,← Finset.mul_sum,he,← Finset.sum_mul,hπ.mass]
  refine fun n => Or.inr ⟨_,⟨D,t,hD,ht,?_⟩,rfl⟩
  intro a
  have hp (F : PupilForm) (b : ℝ) :
      spinInput δ η w U a F b = (1-η)*b+η*spun w U δ a F 0 := by
    simp only [spinInput,Pi.add_apply,Pi.smul_apply,smul_eq_mul,vacuum,Finset.sum_apply,spun,pullSpin]
  have he : spun w U δ a 0 0 = 0 := by simpa using spun_scale 0 w U δ a 0
  rintro ⟨i,_|x⟩
  · simp [D,t,hp,stray,he]; ring
  simp [D,t,hp,stray,spun_scale]; ring

end Img.Proofs
