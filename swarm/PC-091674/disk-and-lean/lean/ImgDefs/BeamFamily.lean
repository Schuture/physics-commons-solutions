import ImgDefs.PupilPair

noncomputable section
namespace Img
open MeasureTheory Real
open scoped InnerProductSpace
variable {T I : Type} [TopologicalSpace T] [CompactSpace T] [Fintype I]

def fieldCombination (F : I → Beam T) (v : I → ℝ) : Beam T := ∑ i, v i • F i

def orthoFields [MeasurableSpace T] [DecidableEq I] (ν : Measure T) (F : I → Beam T) :=
  ∀ i j, (∫ t, ⟪F i t,F j t⟫_ℂ ∂ν) = if i=j then 1 else 0

def productField {n : ℕ} (v : Fin n → Beam Point) : Beam (ArrayPoint n) :=
  ⟨fun t => ∏ a, v a (t a),
    continuous_finsetProd _ fun a _ => (v a).continuous.comp (continuous_apply a)⟩

def jointCut (N : ℕ) {n : ℕ} (δ : ℝ) (u : ArrayPoint n) :=
  productField (fun a => pupilCut N δ (u a))

open Matrix
variable {N n : ℕ}

def cutCoeff (N : ℕ) (δ : ℝ) (u : Point) :=
  pupilB N δ *ᵥ fun j => chebC j u.val

abbrev Paths (N n : ℕ) := Fin n → Fin N

def manyBasis (N n : ℕ) (p : Paths N n) : Beam (ArrayPoint n) :=
  productField fun r => pupilBasis (p r)

def manyCoeff (N : ℕ) (δ : ℝ) (u : ArrayPoint n) (p : Paths N n) :=
  ∏ r, cutCoeff N δ (u r) (p r)

def manyColumns (A : Mat N) (p q : Paths N n) := ∏ r, A (p r) (q r)

end Img
