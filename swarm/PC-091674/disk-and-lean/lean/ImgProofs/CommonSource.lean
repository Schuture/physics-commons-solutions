import ImgProofs.ParityPart

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m : ℕ} {δ z : ℝ}

theorem finite_source {I : Type} [Fintype I] {w : I → ℝ} (hw : IsLaw w)
    (x : I → Source) :
    ∃ a : Source, ∀ f : ℝ → ℝ, Continuous f →
      allObjects.integral a f = ∑ i, w i * allObjects.integral (x i) f := by
  let μ := fun i => ENNReal.ofReal (w i) • (x i).val
  have hi (i) : IsProbabilityMeasure (x i).val := (x i).property
  have hp : IsProbabilityMeasure (∑ i, μ i) := by
    rw [isProbabilityMeasure_iff,Measure.finsetSum_apply]
    simp only [μ,Measure.smul_apply,measure_univ,smul_eq_mul,mul_one,
      ← ENNReal.ofReal_sum_of_nonneg (fun i _ => hw.nonneg i),hw.mass,ENNReal.ofReal_one]
  refine ⟨⟨_,hp⟩,fun f hf => ?_⟩
  have h (i) : Integrable (fun u : Point => f u.val) (μ i) :=
    (on_points (μ:=(x i).val) (hf.comp continuous_subtype_val)).smul_measure ENNReal.ofReal_ne_top
  change (∫ u, f u.val ∂(∑ i, μ i)) = _
  rw [integral_finsetSum_measure (fun i _ => h i)]
  exact Finset.sum_congr rfl fun i _ => by
    unfold μ
    rw [integral_smul_measure,ENNReal.toReal_ofReal (hw.nonneg _),smul_eq_mul]
    rfl

theorem two_sources (a b : Source) {r : ℝ} (hr : 0 ≤ r) (hr' : r ≤ 1) :
    ∃ c : Source, ∀ f : ℝ → ℝ, Continuous f →
      allObjects.integral c f = r * allObjects.integral a f + (1-r)*allObjects.integral b f := by
  let w (i : Bool) := if i then r else 1-r
  have hw : IsLaw w := by
    constructor
    · intro i; unfold w; split <;> linarith
    simp [w]
  obtain ⟨c,hc⟩ := finite_source hw (fun i => if i then a else b)
  refine ⟨c,fun f hf => ?_⟩
  simpa only [w,Fintype.sum_bool,ite_true,Bool.false_eq_true,ite_false] using hc f hf

def mirrored (u : Point) : Point :=
  ⟨-u.val,by constructor <;> linarith [u.property.1,u.property.2]⟩

def symmetricMean (D : DualContrast m δ z) (f : ℝ → ℝ) :=
  ∑ i, D.w i * ((f (D.p i).val + f (-(D.p i).val))/2)

def spot (u : Point) : Source := ⟨Measure.dirac u,inferInstance⟩

theorem common_source (D : DualContrast m δ z) :
    ∃ b : Source, ∀ f : ℝ → ℝ, Continuous f →
      allObjects.integral b f = symmetricMean D f := by
  choose x hx using fun i => two_sources (spot (D.p i)) (spot (mirrored (D.p i)))
    (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
  obtain ⟨b,hb⟩ := finite_source D.law x
  refine ⟨b,fun f hf => ?_⟩
  rw [hb f hf]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [hx _ f hf]
  simp only [Mixtures.integral,allObjects,spot,mirrored,integral_dirac]
  ring

theorem symmetric_bound (D : DualContrast m δ z) {f g : ℝ → ℝ} {C : ℝ}
    (h : ∀ u : Point, f u.val ≤ g u.val+C) :
    symmetricMean D f ≤ symmetricMean D g+C := by
  rw [← ev_const D.law C]
  change ev D.w (fun i => _) ≤ ev D.w (fun i => _) + ev D.w (fun _ => C)
  rw [← ev_add]
  apply ev_mono D.law
  intro i
  have hi : f (-(D.p i).val) ≤ g (-(D.p i).val)+C := h (mirrored (D.p i))
  linarith only [hi,h (D.p i)]

end Img.Proofs
