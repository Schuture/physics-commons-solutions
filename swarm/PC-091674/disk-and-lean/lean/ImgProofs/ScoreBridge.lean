import ImgProofs.DetectorPair
import ImgProofs.ScoreCompression

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
open scoped InnerProductSpace
attribute [local instance] slit_probability
variable {m : ℕ} {δ z : ℝ} {Y : Type} [Fintype Y] {B : Effects Point Y}
  {a b : Source} {D : DualContrast m δ z}

def fieldScore (δ : ℝ) (B : Effects Point Y) (g : Y → ℝ) (u : ℝ) :=
  ∑ y, B y (plane δ u) (plane δ u)*g y

theorem fieldScore_cont (H : POVM uniformSlit B) (g : Y → ℝ) (δ : ℝ) :
    Continuous (fieldScore δ B g) :=
  continuous_finsetSum _ (fun i _ => ((effect_continuous H i).comp
    (plane_continuous δ)).mul continuous_const)

theorem fieldScore_mean (H : POVM uniformSlit B) (g : Y → ℝ) (a : Source) {p : Y → ℝ}
    (h : ∀ y, p y = allObjects.integral a (fun u => B y (plane δ u) (plane δ u))) :
    allObjects.integral a (fieldScore δ B g) = ev p g := by
  unfold fieldScore
  rw [object_sum allObjects a _ (fun i u => B i (plane δ u) (plane δ u)*g i)
    (fun i => ((effect_continuous H i).comp (plane_continuous δ)).mul continuous_const)]
  simp only [ev,h,Mixtures.integral,integral_mul_const]

theorem compressed_error (hd : Width δ) (H : POVM uniformSlit B) (g : Y → ℝ)
    (hg : ∀ i, |g i| ≤ 1) (u : Point) :
    |fieldScore δ B g u.val - compressScore B g (projected (6*m) δ u.val)| ≤
      2*projLoss m δ := by
  have hp : ‖fieldL2 (plane δ u.val)‖ ≤ 1 := by
    apply le_of_sq_le_sq _ zero_le_one
    rw [field_energy,plane_energy,one_pow]
  have hq : ‖fieldL2 (legSynth (projected (6*m) δ u.val))‖ ≤ 1 := by
    rw [synth_isometry]
    apply le_of_sq_le_sq _ zero_le_one
    rw [one_pow]
    exact (leg_bessel _ _).trans_eq (plane_energy _ _)
  apply (score_difference H g hg _ _).trans
  rw [mul_comm (2:ℝ)]
  exact mul_le_mul (projection_error _ hd u) (by linarith) (by positivity)
    (by have := hd.1; unfold projLoss; positivity)

theorem score_fidelity (hd : Width δ) (H : POVM uniformSlit B) (g : Y → ℝ)
    (hg : ∀ i, |g i| ≤ 1) (K : ModeOp (6*m))
    (h : ∀ x, (⟪x,K x⟫_ℂ).re = compressScore B g x) (a : Source) :
    |allObjects.integral a (fieldScore δ B g) - allObjects.integral a (signal K δ)| ≤
      2*projLoss m δ := by
  apply object_diff _ _ (fieldScore_cont H _ _) (signal_cont K δ)
  intro u hu
  rw [signal,h]
  exact compressed_error hd H g hg (⟨u,abs_le.mp hu⟩ : Point)

theorem compressed_power (hd : Width δ) (P : DetectorPair D a b)
    (H : POVM uniformSlit B) (g : Y → ℝ) (hg : ∀ i, |g i| ≤ 1) (K : ModeOp (6*m))
    (h : ∀ x, ‖K x‖^2 ≤ compressScore B (fun i => g i^2) x) :
    (∑ i, D.w i * ‖parityPart m K (projected (6*m) δ (D.p i).val)‖^2) ≤
      4*allObjects.integral a (fieldScore δ B (fun i => g i^2)) + 2*projLoss m δ := by
  let f (u : ℝ) := ‖K (projected (6*m) δ u)‖^2
  let t (i : Y) := g i ^ 2
  have hh (i) : |t i| ≤ 1 := by
    unfold t
    rw [abs_of_nonneg (sq_nonneg _),← sq_abs]
    exact pow_le_one₀ (abs_nonneg _) (hg i)
  have h1 (u : Point) : f u.val ≤ fieldScore δ B t u.val + 2*projLoss m δ := by
    apply (h (projected (6*m) δ u.val)).trans
    have he := compressed_error (m:=m) hd H t hh u
    unfold t at *
    linarith only [(abs_le.mp he).1]
  have h2 (u : Point) : 0 ≤ fieldScore δ B t u.val :=
    Finset.sum_nonneg (fun i _ => mul_nonneg (H.pos _ _) (sq_nonneg _))
  apply le_trans _ (add_le_add_left (P.common _ (fieldScore_cont H t _) h2) (2*projLoss m δ))
  apply le_trans _ (symmetric_bound D h1)
  refine Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left ?_ (D.law.nonneg i)
  unfold f
  rw [projected_reflect hd]
  exact part_bound K m _

end Img.Proofs
