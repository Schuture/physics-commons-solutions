import ImgProofs.Movement

noncomputable section
namespace Img.Proofs
open Real
open scoped InnerProductSpace
variable {k : ℕ} {ε : ℝ}

theorem beam_difference (v w : Beam Point) :
    beamPair v v + beamPair w w - 2*beamPair v w = ‖fieldL2 v - fieldL2 w‖^2 := by
  rw [← map_sub,field_energy,← beamPair_self,sub_eq_add_neg v,← neg_one_smul ℝ w,beamPair_add,
    beamPair_smul,beamPair_symm v (v+_),beamPair_symm w (v+_),beamPair_add,beamPair_add,
    beamPair_smul,beamPair_smul,beamPair_symm w v]
  ring

theorem scan_cross (s : Scan k) (x y : ModeSpace k) :
    evalOp y x s.K = ∑ i, s.B i (legSynth x) (legSynth y) * s.g i := by
  rw [← s.read,← inner_conj_symm]
  exact Complex.conj_re _

theorem signed_quadratic (s : Scan k) (v w : Beam Point) (r : ℝ) :
    scan s (bare (v + r • w)) = scan s (bare v) +
      2*r*(∑ i, s.B i v w * s.g i) + r^2 * scan s (bare w) := by
  have he (i) : s.B i (v+r • w) (v+r • w) = s.B i v v + 2*r*s.B i v w + r^2*s.B i w w := by
    rw [s.hB.add,s.hB.scale,s.hB.symm i v (v+_),s.hB.symm i w (v+_),s.hB.add,s.hB.add,
      s.hB.scale,s.hB.scale,s.hB.symm i w v]
    ring
  simp only [scan,LinearMap.coe_mk,AddHom.coe_mk,ev,bare,he,add_mul,mul_assoc,
    Finset.sum_add_distrib,Finset.mul_sum]

theorem scan_abs (s : Scan k) (w : Beam Point) :
    |scan s (bare w)| ≤ ‖fieldL2 w‖^2 := by
  rw [field_energy,← s.hB.total]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  refine Finset.sum_le_sum fun i _ => ?_
  change |s.B i w w * s.g i| ≤ _
  rw [abs_mul,abs_of_nonneg (s.hB.pos _ _)]
  exact mul_le_of_le_one_right (s.hB.pos _ _) (s.hg _)

theorem beam_shift {v : Beam Point} {x y : ModeSpace k}
    (hv : beamPair v v = 1) (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1)
    (he : ‖fieldL2 v - fieldL2 (legSynth x)‖ ≤ ε) (he' : ε ≤ 1) (r : ℝ) :
    Movement (bare v) 1 0 (2*ε+2*r^2) (fun K => 2*r*evalOp y x K) := by
  let u := legSynth x
  let w := legSynth y
  let f := u + r • w
  have hv' : ‖fieldL2 v‖ = 1 := by
    apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
    rw [field_energy,← beamPair_self,hv,one_pow]
  have hx' : ‖fieldL2 u‖ ≤ 1 := by rwa [show u = legSynth x from rfl,synth_isometry]
  have hy' : ‖fieldL2 w‖ ≤ 1 := by rwa [show w = legSynth y from rfl,synth_isometry]
  have hε := (norm_nonneg _).trans he
  refine ⟨by simpa only [hv] using mass_bare v,bare f,_,beamPair v f,mass_bare f,
    (mass_bare f).1,paired_basic (Or.inr ⟨v,f,rfl,rfl,rfl⟩),?_,fun s => ?_⟩
  · rw [← hv,beam_difference]
    have hg : ‖fieldL2 v - fieldL2 f‖ ≤ ε+|r| := by
      have hm : fieldL2 f = fieldL2 u + r • fieldL2 w := by
        unfold f
        rw [map_add]
        exact congrArg (fieldL2 u + ·) (map_smul (fieldL2.restrictScalars ℝ) r w)
      rw [hm,← sub_sub]
      apply (norm_sub_le _ _).trans
      rw [norm_smul,Real.norm_eq_abs]
      exact add_le_add he (mul_le_of_le_one_right (abs_nonneg _) hy')
    apply (pow_le_pow_left₀ (norm_nonneg _) hg 2).trans
    nlinarith only [sq_nonneg (ε-|r|),mul_le_of_le_one_right hε he',sq_abs r]
  have h1 : |scan s (bare u) - scan s (bare v)| ≤ 2*ε := by
    have ha := score_difference s.hB s.g s.hg u v
    rw [norm_sub_rev] at ha
    exact ha.trans ((mul_le_mul he (by linarith : ‖fieldL2 u‖+‖fieldL2 v‖ ≤ 2)
      (by positivity) hε).trans_eq (mul_comm _ _))
  have h2 : |r^2 * scan s (bare w)| ≤ r^2 := by
    rw [abs_mul,abs_of_nonneg (sq_nonneg _)]
    exact mul_le_of_le_one_right (sq_nonneg _) ((scan_abs _ _).trans
      (pow_le_one₀ (norm_nonneg _) hy'))
  change |scan s (bare (u + r • w)) - scan s (bare v) - 2*r*evalOp y x s.K| ≤ _
  rw [signed_quadratic,scan_cross]
  change |scan s (bare u) + 2*r*(∑ i, s.B i u w * s.g i) + r^2 * scan s (bare w) - scan s (bare v) - 2*r*(∑ i, s.B i u w * s.g i)| ≤ _
  rw [abs_le]
  constructor <;> linarith only [(abs_le.mp h1).1,(abs_le.mp h1).2,(abs_le.mp h2).1,
    (abs_le.mp h2).2,sq_nonneg r]

end Img.Proofs
