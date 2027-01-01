import ImgDefs.Stray
import ImgProofs.Detector
import ImgProofs.Born
import ImgProofs.Known

noncomputable section
namespace Img.Proofs
variable {X : Type} [Fintype X] {m n : ℕ} {δ η z τ C T : ℝ}

theorem stray_access (s : StrayState) {p : Source → Fin m → X → ℝ}
    (hb : ∀ i, BornSingle δ ⟨X,fun a => p a i⟩) {π : Vec m} (hπ : IsLaw π) :
    ∃ q : Fin m → X → ℝ, (∀ i, IsLaw (q i)) ∧
      Accessible (strayModel δ η z s)
        (mixture (fun a i => stray (p a i) (q i) η z) π) := by
  have hv (i) := single_valid (hb i)
  choose B hB hp using hb
  let q (i : Fin m) (x : X) := s.read (B i x)
  have hq (i) : IsLaw (q i) := by
    obtain ⟨hn,hs⟩ := s.valid.2 (B i) (hB i) (p (⟨MeasureTheory.Measure.dirac ⟨0,by norm_num⟩,inferInstance⟩) i)
      (hv i _)
    exact ⟨hn,hs⟩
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
  refine ⟨q,hq,fun n => Or.inr ⟨_,⟨D,t,hD,ht,?_⟩,rfl⟩⟩
  intro a
  have hs : s.read 0 = 0 := by simpa using s.scale 0 0
  rintro ⟨i,_|x⟩
  · simp [D,t,stray,replaced,scene,Mixtures.integral,hs]; ring
  have hh : p a i x = allObjects.integral a
      (fun u => B i x (plane δ u) (plane δ u)) := hp i a x
  simp [D,t,stray,replaced,scene,Mixtures.integral,q,s.scale,hh,
    MeasureTheory.integral_const_mul]
  ring

end Img.Proofs
