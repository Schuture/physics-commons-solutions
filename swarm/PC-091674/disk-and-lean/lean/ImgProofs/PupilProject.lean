import ImgProofs.Plane
import ImgProofs.CutBasis
import ImgProofs.TiltCondition

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
variable {N : ℕ}
attribute [local instance] arcsine_prob slit_probability

abbrev Response := C(Point, Beam Point)

def incident (δ : ℝ) : Response :=
  ⟨fun u => plane δ u.val,(plane_continuous δ).comp continuous_subtype_val⟩

def modeWave (i j : ℕ) : Response :=
  ⟨fun u => chebC j u.val • pupilBasis i,
   ((chebC_cont j).comp continuous_subtype_val).smul continuous_const⟩

def responseAt (i j : ℕ) (f : Response) (u : Point) :=
  chebC j u.val * (⟪fieldL2 (pupilBasis i),fieldL2 (f u)⟫_ℂ).re

theorem at_cont (i j : ℕ) (f : Response) : Continuous (responseAt i j f) :=
  ((chebC_cont j).comp continuous_subtype_val).mul
    (Complex.continuous_re.comp (continuous_const.inner (𝕜:=ℂ)
      (fieldL2.continuous.comp f.continuous)))

theorem response_smul (i : ℕ) (c : ℝ) (v : Beam Point) :
    ⟪fieldL2 (pupilBasis i),fieldL2 (c • v)⟫_ℂ = (c:ℂ)*⟪fieldL2 (pupilBasis i),fieldL2 v⟫_ℂ := by
  rw [show c • v = (c:ℂ) • v by ext; simp [Complex.real_smul],map_smul,inner_smul_right]

def coeffLinear (i j : ℕ) : Response →ₗ[ℝ] ℝ where
  toFun f := ∫ u, responseAt i j f u ∂arcsine
  map_add' f g := by
    rw [← integral_add (on_points (at_cont i j f)) (on_points (at_cont i j g))]
    simp only [responseAt,ContinuousMap.add_apply,map_add,inner_add_right,Complex.add_re,mul_add]
  map_smul' c f := by
    rw [RingHom.id_apply,smul_eq_mul,← integral_const_mul]
    apply integral_congr_ae
    filter_upwards with u
    simp only [responseAt,ContinuousMap.smul_apply,response_smul]
    simp [mul_left_comm]

theorem coeff_incident (δ : ℝ) (i j : Fin N) :
    coeffLinear i j (incident δ) = pupilB N δ i j := by
  change (∫ u, responseAt i j (incident δ) u ∂arcsine) = _
  simp only [responseAt,field_inner]
  rfl

theorem coeff_basis (i j a b : ℕ) :
    coeffLinear i j (modeWave a b) = if i=a then (if j=b then 1 else 0) else 0 := by
  have he : ⟪fieldL2 (pupilBasis i),fieldL2 (pupilBasis a)⟫_ℂ =
      if i=a then 1 else 0 := by
    let r : Fin (i+a+1) := ⟨i,by omega⟩
    let s : Fin (i+a+1) := ⟨a,by omega⟩
    rw [field_inner]
    have ht := cut_ortho _ r s
    have hh : r=s ↔ i=a := Fin.ext_iff
    simp only [hh] at ht
    exact ht
  change (∫ u, responseAt i j (modeWave a b) u ∂arcsine) = _
  simp only [responseAt,modeWave,ContinuousMap.coe_mk,response_smul,he]
  by_cases h : i=a
  · simpa [h,arcMean] using arc_pair_nat j b
  · simp [h]

def projectResponse (N : ℕ) : Response →ₗ[ℝ] Response :=
  ∑ i : Fin N, ∑ j : Fin N, (coeffLinear i j).smulRight (modeWave i j)

theorem project_eval (N : ℕ) (f : Response) :
    projectResponse N f =
      ∑ i : Fin N, ∑ j : Fin N, coeffLinear i j f • modeWave i j := by
  simp [projectResponse,LinearMap.sum_apply]

theorem project_basis {i j : ℕ} (hi : i < N) (hj : j < N) :
    projectResponse N (modeWave i j) = modeWave i j := by
  rw [project_eval,Finset.sum_eq_single (⟨i,hi⟩ : Fin N)]
  · rw [Finset.sum_eq_single (⟨j,hj⟩ : Fin N)]
    · simp [coeff_basis]
    · intro b _ hb
      have he : b.val ≠ j := fun h => hb (Fin.ext h)
      ext u t
      simp [coeff_basis,he]
    · simp
  · intro a _ ha
    have he : a.val ≠ i := fun h => ha (Fin.ext h)
    ext u t
    simp [coeff_basis,he]
  · simp

theorem project_incident (N : ℕ) (δ : ℝ) (u : Point) :
    projectResponse N (incident δ) u = pupilCut N δ u := by
  simp only [project_eval,ContinuousMap.sum_apply,ContinuousMap.smul_apply,modeWave,
    ContinuousMap.coe_mk,coeff_incident,pupilCut,Matrix.mulVec,dotProduct,smul_smul]
  ext t
  simp only [ContinuousMap.sum_apply,ContinuousMap.smul_apply,Complex.real_smul,Complex.ofReal_sum,Finset.sum_mul]

end Img.Proofs
