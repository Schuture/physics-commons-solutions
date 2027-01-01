import ImgProofs.PureShift

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k m : ℕ} {δ e : ℝ}

def symmetricBeam (v w : Beam Point) : Incident := (1/2:ℝ) • (bare v + bare w)

def signedMirror (m : ℕ) (y : ModeSpace k) := ((-1:ℂ)^m) • reflectMode y

theorem shift_formula (m : ℕ) (x y : ModeSpace k) (K : ModeOp k) :
    evalOp y x (parityPart m K) =
      (evalOp y x K + evalOp (signedMirror m y) (reflectMode x) K)/2 := by
  change (⟪y,parityPart m K x⟫_ℂ).re =
    ((⟪y,K x⟫_ℂ).re+(⟪signedMirror m y,K (reflectMode x)⟫_ℂ).re)/2
  rw [part_action,inner_smul_right,inner_add_right,inner_smul_right,reflect_inner,
    signedMirror,inner_smul_left]
  simp only [map_pow,map_neg,map_one]
  rw [show (1/2:ℂ) = ↑(1/2:ℝ) by push_cast; rfl,Complex.mul_re,Complex.ofReal_re,Complex.ofReal_im,
    Complex.add_re]
  ring

theorem double_shift {v w : Beam Point} {x y : ModeSpace k}
    (hv : beamPair v v = 1) (hw : beamPair w w = 1)
    (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1)
    (h1 : ‖fieldL2 v - fieldL2 (legSynth x)‖ ≤ e)
    (h2 : ‖fieldL2 w - fieldL2 (legSynth (reflectMode x))‖ ≤ e)
    (he : e ≤ 1) (r : ℝ) (m : ℕ) :
    Movement (symmetricBeam v w) 1 0 (2*e+2*r^2) (fun K => 2*r*evalOp y x (parityPart m K)) := by
  have h3 : ‖signedMirror m y‖ ≤ 1 := by
    simpa only [signedMirror,norm_smul,norm_pow,norm_neg,norm_one,one_pow,one_mul,reflect_norm]
  have h := move_scale (by norm_num : (0:ℝ) ≤ 1/2) (move_add (beam_shift hv hx hy h1 he r)
    (beam_shift hw ((reflect_norm x).trans_le hx) h3 h2 he r))
  have h4 : (fun K => 2*r*evalOp y x (parityPart m K)) =
      fun K => 1/2*(2*r*evalOp y x K+2*r*evalOp (signedMirror m y) (reflectMode x) K) := by
    funext K; rw [shift_formula]; ring
  rw [h4]
  unfold symmetricBeam
  norm_num only [one_div,add_zero,mul_zero] at h ⊢
  convert h using 1; ring

theorem shift_plane (hd : Width δ) (p : Point) (y : ModeSpace (6*m)) (hy : ‖y‖ ≤ 1) (r : ℝ) :
    Movement (symmetricBeam (plane δ p.val) (plane δ (-p.val))) 1 0 (2*projLoss m δ+2*r^2)
      (fun K => 2*r*evalOp y (projected _ δ p.val) (parityPart m K)) := by
  have hv (u) : beamPair (plane δ u) (plane δ u) = 1 := by rw [beamPair_self,plane_energy]
  have hx : ‖projected (6*m) δ p.val‖ ≤ 1 := by
    apply le_of_sq_le_sq _ zero_le_one
    rw [one_pow]; exact (leg_bessel _ _).trans_eq (plane_energy _ _)
  apply double_shift (hv _) (hv _) hx hy (projection_error _ hd p) _ _
  · rw [← projected_reflect hd]
    exact projection_error _ hd (mirrored p)
  have hh : δ^(6*m+1) ≤ δ := pow_le_of_le_one hd.1.le (by linarith [hd.2]) (by omega)
  have hf : (1:ℝ) ≤ ↑(6*m+1).factorial := by exact_mod_cast (6*m+1).factorial_pos
  linarith only [hd.2,(div_le_self (pow_nonneg hd.1.le _) hf).trans hh]

theorem shift_stray {x y : ModeSpace k} (hx : ‖x‖ = 1) (hy : ‖y‖ ≤ 1) (m : ℕ) (r : ℝ) :
    Movement (symmetricBeam (legSynth x) (legSynth (reflectMode x))) 1 0 (2*r^2)
      (fun K => 2*r*evalOp y x (parityPart m K)) := by
  have hv (u : ModeSpace k) (hu : ‖u‖ = 1) : beamPair (legSynth u) (legSynth u) = 1 := by
    rw [beamPair_self,← field_energy,synth_isometry,hu,one_pow]
  simpa only [mul_zero,zero_add] using
    double_shift (hv _ hx) (hv _ ((reflect_norm _).trans hx)) hx.le hy
      (by simp : ‖fieldL2 (legSynth x) - fieldL2 (legSynth x)‖ ≤ 0)
      (by simp) zero_le_one r m

end Img.Proofs
