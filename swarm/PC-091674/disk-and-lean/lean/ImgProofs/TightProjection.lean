import ImgProofs.LegSynthesis
import ImgProofs.ProgramComparison

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
attribute [local instance] slit_probability
variable {k m : ℕ} {δ z : ℝ}

def synthMap (k : ℕ) : ModeSpace k →ₗ[ℂ] Beam Point where
  toFun := legSynth
  map_add' x y := by ext; simp [synth_eval,add_mul,Finset.sum_add_distrib]
  map_smul' c x := by ext; simp [synth_eval,mul_assoc,Finset.mul_sum]

theorem synth_isometry (x : ModeSpace k) :
    ‖fieldL2 (legSynth x)‖ = ‖x‖ := by
  apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [field_energy,synth_energy,PiLp.norm_sq_eq_of_L2]

theorem taylor_span (k : ℕ) (δ : ℝ) (u : Point) :
    ∃ x : ModeSpace k, waveTaylor (k+1) δ u = legSynth x := by
  let f := waveTaylor (k+1) δ
  let x (i : Fin (k+1)) := ∑ j : Fin (k+1), coeffLinear i j f * chebC j u.val
  refine ⟨WithLp.toLp 2 (fun i => (x i:ℂ)),?_⟩
  conv_lhs => rw [← taylor_fixed,project_eval]
  ext t
  rw [synth_eval]
  simp only [ContinuousMap.sum_apply,ContinuousMap.smul_apply,modeWave,ContinuousMap.coe_mk,
    smul_smul,Complex.real_smul]
  apply Finset.sum_congr rfl
  intro i _
  change _ = (x i:ℂ)*pupilBasis i t
  simp only [x,f,Complex.ofReal_sum,Finset.sum_mul,Complex.ofReal_mul,mul_assoc]

theorem taylor_tight (hd : Width δ) (N : ℕ) :
    ‖incident δ - waveTaylor N δ‖ ≤ δ^N / N.factorial * 2 := by
  have hp := hd.1
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro u
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro t
  let z := ((↑(-(δ*t.val)*u.val)):ℂ)*Complex.I
  have hz : ‖z‖ ≤ δ := by
    simp only [z,norm_mul,Complex.norm_real,norm_eq_abs,abs_mul,abs_neg,abs_of_pos hd.1,
      Complex.norm_I,mul_one]
    exact (mul_le_of_le_one_right (mul_nonneg hd.1.le (abs_nonneg _)) (point_abs u)).trans
      (mul_le_of_le_one_right hd.1.le (point_abs t))
  have he : waveTaylor N δ u t = ∑ r ∈ Finset.range N, z^r/r.factorial := by
    simp only [waveTaylor,ContinuousMap.sum_apply,ContinuousMap.smul_apply,powerWave,
      ContinuousMap.coe_mk,Complex.real_smul,bareLeg,legendre,cheb_zero,pow_zero]
    refine Finset.sum_congr rfl fun r _ => ?_
    unfold z
    push_cast
    simp only [mul_pow]
    ring
  rw [ContinuousMap.sub_apply,ContinuousMap.sub_apply,he]
  have hn : (1:ℝ) ≤ (N.succ:ℝ) := by simp
  exact (Complex.exp_bound' (n:=N) (x:=z)
    ((div_le_self (norm_nonneg _) hn).trans (hz.trans (by linarith [hd.2])))).trans
    (mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right
      (pow_le_pow_left₀ (norm_nonneg _) hz _) (by positivity)) (by norm_num))

theorem projection_error (k : ℕ) (hd : Width δ) (u : Point) :
    ‖fieldL2 (plane δ u.val) - fieldL2 (legSynth (projected k δ u.val))‖ ≤
      4 * (δ^(k+1)/(k+1).factorial) := by
  obtain ⟨x,hx⟩ := taylor_span k δ u
  let v := plane δ u.val
  have hh : ‖v - legSynth x‖ ≤ δ^(k+1)/(k+1).factorial * 2 := by
    rw [← hx]
    exact ((incident δ - waveTaylor (k+1) δ).norm_coe_le_norm u).trans (taylor_tight hd _)
  have h1 : ‖fieldL2 v - fieldL2 (legSynth x)‖ ≤ ‖v - legSynth x‖ := by
    rw [← map_sub]
    apply le_of_sq_le_sq _ (norm_nonneg _)
    rw [field_energy]
    exact energy_bound _
  have h2 : ‖fieldL2 (legSynth x) - fieldL2 (legSynth (projected k δ u.val))‖ ≤
      ‖v - legSynth x‖ := by
    rw [norm_sub_rev,← map_sub]
    change ‖fieldL2 (synthMap k (legMap k v) - synthMap k x)‖ ≤ _
    rw [← map_sub,synthMap]
    change ‖fieldL2 (legSynth (legMap k v - x))‖ ≤ _
    rw [synth_isometry]
    have he : legMap k (legSynth x) = x := synth_project x
    have ht : legMap k v - x = legMap k (v-legSynth x) := by rw [map_sub,he]
    rw [ht]
    exact le_of_sq_le_sq ((leg_bessel k _).trans (energy_bound _)) (norm_nonneg _)
  exact (norm_sub_le_norm_sub_add_norm_sub _ (fieldL2 (legSynth x)) _).trans
    (by unfold v at h1 h2 hh; linarith only [h1,h2,hh])

end Img.Proofs
