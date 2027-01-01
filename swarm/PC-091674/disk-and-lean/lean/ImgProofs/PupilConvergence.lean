import ImgProofs.WaveRecurrence
import ImgProofs.ProjectNorm
import Mathlib.Analysis.SpecificLimits.Normed

noncomputable section
namespace Img.Proofs
open Real Filter
open scoped Topology
variable {N : ℕ} {δ : ℝ}

def waveTaylor (N : ℕ) (δ : ℝ) :=
  ∑ r ∈ Finset.range N, (δ^r/r.factorial) • powerWave r 0 0

theorem taylor_fixed (N : ℕ) (δ : ℝ) :
    projectResponse N (waveTaylor N δ) = waveTaylor N δ := by
  rw [waveTaylor,map_sum]
  exact Finset.sum_congr rfl fun r hr => by
    rw [map_smul,power_project r (by simpa using hr) (by simpa using hr)]

theorem taylor_approx (hd : Width δ) (N : ℕ) :
    ‖incident δ - waveTaylor N δ‖ ≤ (1/4:ℝ)^N * 2 := by
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro u
  apply (ContinuousMap.norm_le _ (by positivity)).mpr
  intro t
  let z := ((↑(-(δ*t.val)*u.val)):ℂ)*Complex.I
  have hz : ‖z‖ ≤ 1/4 := by
    simp only [z,norm_mul,Complex.norm_real,norm_eq_abs,abs_mul,abs_neg,abs_of_pos hd.1,
      Complex.norm_I,mul_one]
    exact (mul_le_of_le_one_right (mul_nonneg hd.1.le (abs_nonneg _)) (point_abs u)).trans
      ((mul_le_of_le_one_right hd.1.le (point_abs t)).trans hd.2)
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
  have hf : (1:ℝ) ≤ N.factorial := by exact_mod_cast Nat.factorial_pos _
  exact (Complex.exp_bound' (n:=N) (x:=z)
    ((div_le_self (norm_nonneg _) hn).trans (hz.trans (by norm_num)))).trans
    (mul_le_mul_of_nonneg_right ((div_le_self (by positivity) hf).trans
      (pow_le_pow_left₀ (norm_nonneg _) hz _)) (by norm_num))

theorem pupil_error (hd : Width δ) (N : ℕ) (u : Point) :
    ‖pupilCut N δ u - plane δ u.val‖ ≤ (8*N^3+1)*(1/4:ℝ)^N * 2 := by
  let v := incident δ - waveTaylor N δ
  have he : projectResponse N (incident δ) - incident δ = projectResponse N v - v := by
    unfold v
    rw [map_sub,taylor_fixed]
    abel
  rw [← project_incident]
  change ‖(projectResponse N (incident δ) - incident δ) u‖ ≤ _
  rw [he]
  have h := (projectResponse N (incident δ) - incident δ).norm_coe_le_norm u
  rw [he] at h
  apply h.trans
  apply (norm_sub_le (projectResponse N v) v).trans
  have hv : ‖v‖ ≤ (1/4:ℝ)^N * 2 := taylor_approx hd N
  linarith only [project_size N v,hv,mul_le_mul_of_nonneg_left hv
    (by positivity : 0 ≤ 8*(N:ℝ)^3)]

theorem uniform_pupil (hd : Width δ) : UniformPupil δ := by
  have h : Tendsto (fun n : ℕ => (8*(n:ℝ)^3+1)*(1/4:ℝ)^n*2) atTop (𝓝 0) := by
    have hp := tendsto_pow_const_mul_const_pow_of_lt_one 3
      (by norm_num : 0 ≤ (1/4:ℝ)) (by norm_num)
    have hq := tendsto_pow_atTop_nhds_zero_of_lt_one
      (by norm_num : 0 ≤ (1/4:ℝ)) (by norm_num)
    simpa only [mul_zero,zero_add,zero_mul,add_mul,one_mul,mul_assoc] using
      (((hp.const_mul 8).add hq).mul_const 2)
  intro ε hε
  obtain ⟨N,hN⟩ := eventually_atTop.1 (h.eventually (gt_mem_nhds hε))
  exact ⟨N,fun n hn u => (pupil_error hd n u).trans (hN n hn).le⟩

end Img.Proofs
