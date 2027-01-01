import ImgProofs.L2Measure
import ImgProofs.ClassRisk

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace
variable {m n : ℕ} {δ τ : ℝ} {A : Set Source}

def restrictForm (L : PupilOp n) (v w : Beam (ArrayPoint n)) :=
  (⟪L (pupilEmbedding n v),pupilEmbedding n w⟫_ℂ).re

theorem restrict_binary (D : HilbertEstimate m n δ) {s : Set (Vec m)} (hs : MeasurableSet s) :
    ∃ B : Effects (ArrayPoint n) Bool, POVM (copies uniformSlit n) B ∧
      ∀ v, (D.weight (pupilVector v)).real s = B true v v ∧
        (D.weight (pupilVector v)).real sᶜ = B false v v := by
  let t (b : Bool) := if b then s else sᶜ
  have ht (b : Bool) : MeasurableSet (t b) := by cases b; exact hs.compl; exact hs
  choose L hL he using fun b => D.operator (t b) (ht b)
  let B : Effects (ArrayPoint n) Bool := fun b => restrictForm (L b)
  have hb (b v) : (D.weight (pupilVector v)).real (t b) = B b v v := by
    rw [embed_eq,he]; rfl
  refine ⟨B,?_,fun v => ⟨hb true v,hb false v⟩⟩
  constructor
  · intro b v w
    have hh : ⟪L b (pupilEmbedding n v),pupilEmbedding n w⟫_ℂ =
        ⟪pupilEmbedding n v,L b (pupilEmbedding n w)⟫_ℂ := hL b _ _
    unfold B restrictForm
    rw [hh,← inner_conj_symm]
    rfl
  · intro b v w z
    simp only [B,restrictForm,map_add,inner_add_left,Complex.add_re]
  · intro b c v w
    rw [← Complex.coe_smul c v]
    simp only [B,restrictForm,map_smul,inner_smul_left,Complex.conj_ofReal,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero]
  · intro b v
    simp only [B,restrictForm,map_smul,inner_smul_left,inner_smul_right,Complex.conj_I,
      ← mul_assoc,mul_neg,neg_mul,Complex.I_mul_I,neg_neg,one_mul]
  · intro b v
    rw [← hb]
    exact measureReal_nonneg
  intro v
  have := D.finite (pupilVector v)
  rw [Fintype.sum_bool,← hb,← hb]
  exact (measureReal_add_measureReal_compl hs).trans
    ((D.total _).trans (by rw [embed_eq,embed_norm]))

theorem restrict_joint (D : HilbertEstimate m n δ) :
    ∃ E : JointEstimate m n δ, E.law = D.law ∧
      ∀ v, E.effect v = D.weight (pupilVector v) := by
  exact ⟨⟨fun v => D.weight (pupilVector v),fun v => D.finite _,fun _ => restrict_binary D,
    D.law,D.prob,D.born⟩,rfl,fun _ => rfl⟩

theorem hilbert_iff (hd : Width δ) :
    hilbertSuccess A m δ τ n ↔ fullSuccess A m δ τ n := by
  rw [full_iff hd]
  constructor
  · rintro ⟨D,hD⟩
    obtain ⟨E,he,_⟩ := restrict_joint D
    refine ⟨E,fun a ha => ?_⟩
    unfold fullRisk
    rw [he]; exact hD a ha
  rintro ⟨E,hE⟩
  obtain ⟨D,hd',_⟩ := extend_joint E
  refine ⟨D,fun a ha => ?_⟩
  rw [hd']; exact hE a ha

theorem hilbert_count_eq (A : Set Source) (m : ℕ) (τ : ℝ) (hd : Width δ) :
    hilbertCount A m δ τ = fullCount A m δ τ := by
  exact congrArg sInf (Set.ext fun _ => hilbert_iff hd)

theorem hilbert_minimum (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | hilbertSuccess A m δ τ n} (hilbertCount A m δ τ) := by
  rw [hilbert_count_eq A m τ hd,show {n | hilbertSuccess A m δ τ n} = {n | fullSuccess A m δ τ n}
    from Set.ext fun _ => hilbert_iff hd]
  exact full_minimum A hm hd ht

end Img.Proofs
