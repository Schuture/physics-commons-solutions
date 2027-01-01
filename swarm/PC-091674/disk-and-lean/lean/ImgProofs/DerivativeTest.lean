import ImgDefs.Band
import ImgProofs.Quadratic
import ImgProofs.Transform

noncomputable section
namespace Img.Proofs
open Real
open scoped ContDiff

theorem iter_re {f : ℝ → ℂ} (h : ContDiff ℝ ∞ f) (m : ℕ) :
    iteratedDeriv m (fun x => (f x).re) = fun x => (iteratedDeriv m f x).re := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [iteratedDeriv_succ,iteratedDeriv_succ,ih]
    funext x
    have he := (contDiff_infty.mp h (m+1)).differentiable_iteratedDeriv m (by norm_cast; omega) x
    exact (Complex.reCLM.hasFDerivAt.comp_hasDerivAt x he.hasDerivAt).deriv

theorem bandTest_contDiff (δ t : ℝ) (z : ℂ) : ContDiff ℝ ∞ (bandTest δ t z) := by
  have : ContDiff ℝ ∞ Complex.ofReal := Complex.ofRealCLM.contDiff
  exact Complex.reCLM.contDiff.comp (show ContDiff ℝ ∞ (fun u => z * (↑(triangleBand t) * phaseWave t (δ*u))) by unfold phaseWave; fun_prop)

theorem bandTest_iter (m : ℕ) (δ t : ℝ) (z : ℂ) (u : ℝ) :
    iteratedDeriv m (bandTest δ t z) u =
    (z * (derivativeScale m δ * bandJet m δ t u)).re := by
  let v : ℂ := z * ↑(triangleBand t)
  let w : ℂ := ↑(-δ*t) * Complex.I
  have he (x : ℝ) : NormedSpace.exp (x • w) = phaseWave t (δ*x) := by
    rw [← Complex.exp_eq_exp_ℂ,phaseWave,Complex.real_smul]
    unfold w
    push_cast
    ring_nf
  have hf : bandTest δ t z = fun x : ℝ => (v * NormedSpace.exp (x • w)).re := by
    funext x
    simp only [he,v,bandTest,mul_assoc]
  rw [hf,iter_re (orbit_smooth v w),orbit_iter]
  dsimp only
  rw [he]
  have hw : w = (↑(-2*δ)*Complex.I)*↑(t/2) := by
    unfold w
    push_cast
    ring
  unfold bandJet derivativeScale v
  rw [hw,mul_pow]
  push_cast
  congr 1
  ring

theorem scale_norm (m : ℕ) {δ : ℝ} (hd : 0 < δ) :
    ‖derivativeScale m δ‖ = (2*δ)^m := by
  rw [derivativeScale,norm_pow,norm_mul,Complex.norm_I,mul_one,Complex.norm_real,norm_eq_abs,
    abs_mul,abs_neg,abs_of_pos hd,abs_of_pos (by norm_num : (0:ℝ)<2)]

end Img.Proofs
