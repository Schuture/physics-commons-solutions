import ImgProofs.CutBasis
import ImgProofs.GridPOVM
import ImgProofs.Basic

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {N n m : ℕ} {δ e : ℝ} {Y : Type} [Fintype Y]
attribute [local instance] slit_probability

def cutLaw (N m : ℕ) (δ : ℝ) (B : Effects Point Y) (s : Bool) (y : Y) :=
  ∫ u, B y (pupilCut N δ u) (pupilCut N δ u) ∂arcMeasure m s

def jointCutLaw (N m : ℕ) (δ : ℝ) (B : Effects (ArrayPoint n) Y) (s : Bool) (y : Y) :=
  ∫ u, B y (jointCut N δ u) (jointCut N δ u) ∂copies (arcMeasure m s) n

def pool : Effects Point Unit := fun _ => beamPair

theorem pool_measurement : POVM uniformSlit pool where
  symm _ := beamPair_symm
  add _ := beamPair_add
  scale _ := beamPair_smul
  phase _ v := by simp [pool,beamPair_self]
  pos _ v := by
    rw [pool,beamPair_self]
    exact integral_nonneg (fun _ => sq_nonneg _)
  total v := by simp [pool,beamPair_self]

theorem cut_equivalent (hm : 0 < m) (V : PupilPair N m δ e)
    {B : Effects Point Y} (H : POVM uniformSlit B) (s : Bool) (y : Y) :
    cutLaw N m δ B s y =
      ∑ k, B y (fieldCombination (fun i : Fin N => pupilBasis i) (fun i => V.V s i k))
        (fieldCombination (fun i : Fin N => pupilBasis i) (fun i => V.V s i k)) := by
  let _ := arc_prob hm s
  exact measure_gram H (fun i : Fin N => pupilBasis i) (cut_coeff_cont δ) (V.V s)
    (cut_moment hm V s) y

theorem cut_overlap (hm : 0 < m) (V : PupilPair N m δ e)
    {B : Effects Point Y} (H : POVM uniformSlit B) :
    |matPair (V.V true) (V.V false)| ≤
      finiteAffinity (cutLaw N m δ B true) (cutLaw N m δ B false) :=
  measure_overlap H _ (cut_ortho N) (fun s => V.V s) _ (cut_equivalent hm V H)

theorem cut_mass (hm : 0 < m) (V : PupilPair N m δ e) (s : Bool) :
    cutLaw N m δ pool s () = hsSq (V.V s) := by
  have h := measure_mass pool_measurement _ (cut_ortho N) (V.V s) _
    (cut_equivalent hm V pool_measurement s)
  simpa only [Fintype.sum_unique] using! h

theorem joint_equivalent (hm : 0 < m) (V : PupilPair N m δ e)
    {B : Effects (ArrayPoint n) Y} (H : POVM (copies uniformSlit n) B) (s : Bool) (y : Y) :
    jointCutLaw N m δ B s y =
      ∑ k : Paths N n, B y (fieldCombination (manyBasis N n) (fun p => manyColumns (V.V s) p k))
        (fieldCombination (manyBasis N n) (fun p => manyColumns (V.V s) p k)) := by
  let _ := copies_probability n (arc_prob hm s)
  simp only [jointCutLaw,many_cut]
  exact measure_gram H _ (many_cont δ) _ (many_moment hm V s) y

theorem many_pair (A D : Mat N) (n : ℕ) :
    (∑ p : Paths N n, ∑ q : Paths N n, manyColumns A p q * manyColumns D p q) =
      matPair A D ^ n := by
  have he (p : Paths N n) : (∑ q : Paths N n, manyColumns A p q * manyColumns D p q) =
      ∏ i, ∑ k, A (p i) k * D (p i) k := by
    simp only [manyColumns,← Finset.prod_mul_distrib]
    rw [Fintype.prod_sum (κ:=fun _ : Fin n => Fin N)]
  simp_rw [he]
  exact tensor_sum (fun j => ∑ k, A j k * D j k) n

theorem joint_overlap (hm : 0 < m) (V : PupilPair N m δ e)
    {B : Effects (ArrayPoint n) Y} (H : POVM (copies uniformSlit n) B) :
    |matPair (V.V true) (V.V false)|^n ≤
      finiteAffinity (jointCutLaw N m δ B true) (jointCutLaw N m δ B false) := by
  let _ := copies_probability n slit_probability
  rw [← abs_pow,← many_pair]
  exact measure_overlap H _ (many_ortho N n) (fun s => manyColumns (V.V s)) _
    (joint_equivalent hm V H)

end Img.Proofs
