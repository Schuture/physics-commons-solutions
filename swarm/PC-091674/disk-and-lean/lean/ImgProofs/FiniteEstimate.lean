import ImgProofs.TensorPOVM
import ImgProofs.MeasureTest

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped Classical
variable {m n : ℕ} {δ τ : ℝ} {X : Type} [Fintype X] {p : X → ℝ}
  {E : Experiment Source} {A : Set Source}

def atoms (g : X → Vec m) (p : X → ℝ) : Measure (Vec m) :=
  ∑ x, ENNReal.ofReal (p x) • Measure.dirac (g x)

theorem atoms_finite (g : X → Vec m) (p : X → ℝ) : IsFiniteMeasure (atoms g p) := by
  unfold atoms
  have (x : X) : IsFiniteMeasure (ENNReal.ofReal (p x) • Measure.dirac (g x)) := Measure.smul_finite _ ENNReal.ofReal_ne_top
  infer_instance

theorem atoms_eval (g : X → Vec m) (hp : ∀ x, 0 ≤ p x) {s : Set (Vec m)} (hs : MeasurableSet s) :
    (atoms g p).real s = ∑ x, p x * (if g x ∈ s then 1 else 0) := by
  have (x : X) : IsFiniteMeasure (ENNReal.ofReal (p x) • Measure.dirac (g x)) := Measure.smul_finite _ ENNReal.ofReal_ne_top
  rw [Measure.real,atoms,Measure.finsetSum_apply,ENNReal.toReal_sum (fun x _ =>
    measure_ne_top _ _)]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Measure.smul_apply,smul_eq_mul,ENNReal.toReal_mul,ENNReal.toReal_ofReal (hp x),Measure.dirac_apply' _ hs]
  by_cases h : g x ∈ s <;> simp [h]

theorem atoms_prob (g : X → Vec m) (hp : IsLaw p) : IsProbabilityMeasure (atoms g p) := by
  rw [isProbabilityMeasure_iff,← ENNReal.toReal_eq_one_iff]
  change (atoms g p).real Set.univ = 1
  simp [atoms_eval g hp.nonneg MeasurableSet.univ,hp.mass]

theorem atoms_integral (g : X → Vec m) (hp : ∀ x, 0 ≤ p x) (f : Vec m → ℝ) :
    Integrable f (atoms g p) ∧ (∫ v, f v ∂atoms g p) = ∑ x, p x * f (g x) := by
  have hi (x : X) : Integrable f (ENNReal.ofReal (p x) • Measure.dirac (g x)) :=
    (integrable_dirac (by simp)).smul_measure ENNReal.ofReal_ne_top
  unfold atoms
  refine ⟨integrable_finsetSum_measure.mpr (fun x _ => hi x),?_⟩
  rw [integral_finsetSum_measure (fun x _ => hi x)]
  simp only [integral_smul_measure,integral_dirac,smul_eq_mul,ENNReal.toReal_ofReal (hp _)]

theorem atoms_binary {B : Effects (ArrayPoint n) X} (h : POVM (copies uniformSlit n) B)
    (g : X → Vec m) {s : Set (Vec m)} (hs : MeasurableSet s) :
    ∃ D : Effects (ArrayPoint n) Bool, POVM (copies uniformSlit n) D ∧
      ∀ v, (atoms g (fun x => B x v v)).real s = D true v v ∧
        (atoms g (fun x => B x v v)).real sᶜ = D false v v := by
  let K (x : X) (i : Bool) : ℝ := if g x ∈ (if i then s else sᶜ) then 1 else 0
  have hk (x : X) : IsLaw (K x) := by
    constructor
    · intro i; unfold K; split_ifs <;> norm_num
    rw [Fintype.sum_bool]
    by_cases hx : g x ∈ s <;> simp [K,hx]
  let D : Effects (ArrayPoint n) Bool := fun i v w => ∑ x, B x v w * K x i
  refine ⟨D,?_,fun v => ⟨atoms_eval g (fun x => h.pos x v) hs,
    atoms_eval g (fun x => h.pos x v) hs.compl⟩⟩
  constructor
  · intro i v w; exact Finset.sum_congr rfl fun x _ => by rw [h.symm]
  · intro i v w z; simp only [D,h.add,add_mul,Finset.sum_add_distrib]
  · intro i c v w; simp only [D,h.scale,mul_assoc,Finset.mul_sum]
  · intro i v; simp only [D,h.phase]
  · exact fun i v => Finset.sum_nonneg fun x _ => mul_nonneg (h.pos _ _) ((hk x).nonneg i)
  intro v
  unfold D
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum,(hk _).mass,mul_one,h.total]

theorem joint_estimate (h : BornJoint δ n E) (g : E.X → Vec m) :
    ∃ D : JointEstimate m n δ, ∀ a, Integrable (fun z => sqDist z (slitBeta m a)) (D.law a) ∧
      fullRisk D a = risk (E.p a) g (slitBeta m a) := by
  have hv := joint_valid h
  obtain ⟨B,hB,h⟩ := h
  refine ⟨⟨fun v => atoms g (fun x => B x v v),fun _ => atoms_finite _ _,
    fun _ hs => atoms_binary hB g hs,fun a => atoms g (E.p a),
    fun a => atoms_prob g (hv a),?_⟩,fun a => atoms_integral g (hv a).nonneg
      (fun z => sqDist z (slitBeta m a))⟩
  intro a s hs
  have := copies_probability n slit_probability
  have := copies_probability n a.property
  simp only [atoms_eval g (hv a).nonneg hs,atoms_eval g (fun x => hB.pos x _) hs,h]
  rw [integral_finsetSum _ (f:=fun x u => B x (tensorPlane δ u) (tensorPlane δ u) *
      (if g x ∈ s then 1 else 0)) (fun x _ =>
        (response_int (μ:=copies a.val n) hB (tensorPlane_continuous δ n) x).mul_const _)]
  simp only [integral_mul_const]

theorem full_iff (hd : Width δ) :
    fullSuccess A m δ τ n ↔ ∃ D : JointEstimate m n δ, ∀ a ∈ A,
      Integrable (fun z => sqDist z (slitBeta m a)) (D.law a) ∧ fullRisk D a ≤ τ^2 := by
  refine ⟨?_,Or.inl⟩
  rintro (h|⟨E,hE,_,g,hg⟩)
  · exact h
  obtain ⟨D,hD⟩ := joint_estimate ((joint_iff hd).mp hE) g
  exact ⟨D,fun a ha => ⟨(hD a).1,(hD a).2.trans_le (hg a ha)⟩⟩

end Img.Proofs
