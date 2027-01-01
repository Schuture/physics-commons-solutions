import ImgProofs.PassSources
import ImgProofs.WeightedParseval
import ImgProofs.PassTailBound
import Mathlib.Analysis.Calculus.SmoothSeries

/-! Uniform control of the series after multiplying by the triangular passband. -/
noncomputable section
namespace Img.Proofs
open Real MeasureTheory Filter
open scoped Topology
variable {δ a l r z : ℝ} {p : ℝ → ℝ} {x : ℕ → ℝ}

def fPiece (x : ℕ → ℝ) (a : ℝ) (i : ℕ) (z : ℝ) :=
  color (i+1) * ↑(x (i+1) * ((1-a*z)*cPoly (i+1) z))

def dPiece (x : ℕ → ℝ) (a : ℝ) (i : ℕ) (z : ℝ) :=
  color (i+1) * ↑(x (i+1) * halfSlope a (i+1) z)

theorem fPiece_has (x : ℕ → ℝ) (a : ℝ) (i : ℕ) (z : ℝ) :
    HasDerivAt (fPiece x a i) (dPiece x a i z) z :=
  (((half_deriv a (i+1) z).const_mul (x (i+1))).ofReal_comp).const_mul _

def HalfPatch (a l r : ℝ) := |a| = 1 ∧ ∀ z ∈ Set.Icc l r, z ∈ Point ∧ a*z = |z|

theorem patch_l : HalfPatch (-1) (-1) 0 := by
  refine ⟨by norm_num,fun z hz => ⟨⟨hz.1,by linarith [hz.2]⟩,by simp [abs_of_nonpos hz.2]⟩⟩

theorem patch_r : HalfPatch 1 0 1 := by
  refine ⟨by norm_num,fun z hz => ⟨⟨by linarith [hz.1],hz.2⟩,by simp [abs_of_nonneg hz.1]⟩⟩

theorem fPiece_sum (S : BandSignal δ p x) (ha : HalfPatch a l r) (hz : z ∈ Set.Icc l r) :
    HasSum (fun i => fPiece x a i z) (cameraG p z) := by
  obtain ⟨he,ht⟩ := ha.2 _ hz
  have hb : triangleBand (2*z) = 1-a*z := by
    rw [triangleBand,abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2),ht,
      show 2*|z|/2=|z| by ring,max_eq_left (sub_nonneg.mpr (abs_le.mpr he))]
  have h := S.decay.center z
  have hu : centerWave x z 0 = 0 := by simp [centerWave,centeredC,chebC]
  change HasSum _ (realFT p z)
  rw [S.rep,bandSignal,hb,h.tsum_eq_zero_add,hu,zero_add]
  refine (((summable_nat_add_iff 1).mpr h).hasSum.mul_left (↑(1-a*z):ℂ)).congr ?_
  intro i
  apply Finset.sum_congr rfl
  intro j _
  simp only [Nat.succ_eq_add_one,centerWave,fPiece,cPoly_eq (Nat.succ_pos _) he,Complex.ofReal_mul]
  ring

theorem dPiece_major (hx : fastCoeffs x) :
    ∃ u : ℕ → ℝ, Summable u ∧
      ∀ a l r, HalfPatch a l r → ∀ i z, z ∈ Set.Icc l r → ‖dPiece x a i z‖ ≤ u i := by
  obtain ⟨L,hL,h⟩ := hx
  refine ⟨fun i => (5*L)*(3/4:ℝ)^i,(summable_geometric_of_lt_one (by norm_num)
    (by norm_num)).mul_left _,fun a l r ha i z hz => ?_⟩
  obtain ⟨hz',he⟩ := ha.2 _ hz
  rw [dPiece,norm_mul,color_norm,one_mul,Complex.norm_real,Real.norm_eq_abs,abs_mul]
  apply (mul_le_mul (h _) (half_bound (Nat.succ_pos i) ha.1 hz' he)
    (abs_nonneg _) (by positivity)).trans
  rw [Nat.cast_succ]
  apply (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (gap_power i)
    (by norm_num : (0:ℝ) ≤ 5)) (by positivity : 0 ≤ L*(1/2:ℝ)^(i+1))).trans_eq
  dsimp only
  rw [show (3:ℝ)/4 = 1/2*(3/2) by norm_num,mul_pow,pow_succ]
  ring

theorem patch_deriv (S : BandSignal δ p x) (ha : HalfPatch a l r) (hz : z ∈ Set.Ioo l r) :
    HasDerivAt (cameraG p) (∑' i, dPiece x a i z) z := by
  obtain ⟨u,hu,hh⟩ := dPiece_major S.decay
  have h := hasDerivAt_tsum_of_isPreconnected (g:=fPiece x a) (g':=dPiece x a) hu
    isOpen_Ioo isPreconnected_Ioo (fun n t _ => fPiece_has x a n t)
    (fun n t ht => hh _ _ _ ha n t (Set.Ioo_subset_Icc_self ht)) hz
    (fPiece_sum S ha (Set.Ioo_subset_Icc_self hz)).summable hz
  apply h.congr_of_eventuallyEq
  filter_upwards [isOpen_Ioo.mem_nhds hz] with t ht
  exact (fPiece_sum S ha (Set.Ioo_subset_Icc_self ht)).tsum_eq.symm

theorem patch_lip (S : BandSignal δ p x) (ha : HalfPatch a l r) {u : ℕ → ℝ} (hu : Summable u)
    (hb : ∀ i z, z ∈ Set.Icc l r → ‖dPiece x a i z‖ ≤ u i)
    {t s : ℝ} (ht : t ∈ Set.Icc l r) (hs : s ∈ Set.Icc l r) :
    ‖cameraG p t - cameraG p s‖ ≤ (∑' i, u i) * |t-s| := by
  have hf := (fPiece_sum S ha ht).sub (fPiece_sum S ha hs)
  rw [← hf.tsum_eq,← tsum_mul_right]
  apply (norm_tsum_le_tsum_norm hf.summable.norm).trans
  apply hf.summable.norm.tsum_le_tsum _ (hu.mul_right _)
  intro i
  simpa only [Real.norm_eq_abs] using (convex_Icc l r).norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun z _ => (fPiece_has x a i z).hasDerivWithinAt) (hb i) hs ht

end Img.Proofs
