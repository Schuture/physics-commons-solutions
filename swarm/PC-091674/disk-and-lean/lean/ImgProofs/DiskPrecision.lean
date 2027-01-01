import ImgDefs.DiskLogs
import ImgProofs.Disk
import ImgProofs.Stirling
import ImgProofs.LogLaws

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {U : Type} [MeasurableSpace U] {μ : Measure U} {m : ℕ} {δ τ : ℝ} {F : DiskFamily μ}

theorem disk_Q_log (hm : 0 < m) (hd : Width δ) :
    |log (diskQRate δ m) - leading (2*halfUp m) δ - 2*log m| ≤ 2 := by
  obtain ⟨hp,hk,hlo,_⟩ := half_bounds hm
  have hm' : (0:ℝ) < m := by positivity
  have hq := q_pos hd m
  have h1 := log_le_log hp hk
  have h2 := log_le_log hm' hlo
  rw [log_mul (by norm_num) hp.ne'] at h2
  have hf := factorial_fine (show 0 < halfUp m by exact_mod_cast hp)
  rw [diskQRate,log_mul hm'.ne' (by unfold qRate; positivity),log_q_exact hd hm,abs_le]
  constructor <;> linarith [hf.1,hf.2,log_two_range.2,
    show 0 ≤ 1/(4*(halfUp m:ℝ)) by positivity]

theorem disk_D_log (hm : 0 < m) (hd : Width δ) :
    0 ≤ log (diskDRate δ m) - 2 * leading m δ + log m/2 ∧
    log (diskDRate δ m) - 2 * leading m δ + log m/2 ≤ 2 := by
  have hS := S_pos hd m
  have h : diskDRate δ m = dRate δ 1 m / (m*Real.sqrt m) := by
    unfold diskDRate dRate
    field_simp
  have h' : 0 < dRate δ 1 m := by unfold dRate; positivity
  rw [h,log_div h'.ne' (by positivity), log_mul (by positivity) (by positivity),
    log_sqrt (by positivity),log_d_exact hd hm (by norm_num),log_one]
  obtain ⟨h1,h2⟩ := factorial_fine hm
  constructor <;> linarith [show 0 ≤ 1/(4*(m:ℝ)) by positivity]

theorem disk_precision (h : DiskLaw F τ) :
    DiskPrecision (diskQuantum F τ) (diskCamera F τ) := by
  obtain ⟨⟨c,C,hc,hC,m₀,hq⟩,a,A,ha,hA,m₁,hD⟩ := h
  let K := 2 + |log c| + |log C| + |log a| + |log A|
  have hk : 1 ≤ K := by
    unfold K
    linarith [abs_nonneg (log c), abs_nonneg (log C),
      abs_nonneg (log a), abs_nonneg (log A)]
  refine ⟨K,hk,max m₀ m₁+1,?_⟩
  intro m hm δ hd
  have hm' : 0 < m := by omega
  have hl := disk_Q_large hm' hd
  obtain ⟨hp,hes⟩ := log_between hc hC (by linarith : 0 < diskQRate δ m) (hq m (by omega) δ hd)
  have hdp := disk_D_pos hm' hd
  obtain ⟨hl,hu⟩ := hD m (by omega) δ hd
  have hδ := hd.1
  have hy := (mul_pos (mul_pos ha hδ) hdp).trans_le hl
  have hl' := log_le_log (mul_pos (mul_pos ha hδ) hdp) hl
  have hu' := log_le_log hy hu
  rw [log_mul (by positivity) hdp.ne', log_mul ha.ne' hδ.ne'] at hl'
  rw [log_mul hA.ne' hdp.ne'] at hu'
  refine ⟨hp,hy,?_,?_,?_⟩
  · rw [abs_le]
    rw [abs_le] at hes
    have ht := abs_le.mp (disk_Q_log hm' hd)
    unfold K
    constructor <;> linarith [ht.1,ht.2,abs_nonneg (log a),abs_nonneg (log A)]
  · unfold K
    linarith [(disk_D_log hm' hd).1,neg_le_abs (log a),abs_nonneg (log A),abs_nonneg (log c),
      abs_nonneg (log C)]
  · unfold K
    linarith [(disk_D_log hm' hd).2,le_abs_self (log A),abs_nonneg (log a),abs_nonneg (log c),
      abs_nonneg (log C)]

theorem leading_even (hm : 0 < m) (hd : Width δ) :
    |leading (2*halfUp m) δ - 2*halfUp m*logScale m δ| ≤ 2*m := by
  obtain ⟨hp,hk,hlo,_⟩ := half_bounds hm
  have h1 := log_mono hd (show (0:ℝ) < m by positivity) hlo
  have h2 := log_mono hd hp hk
  have h3 : logScale (2*halfUp m) δ ≤ logScale m δ + 1 := by
    rw [log_double hd hp]
    linarith [log_two_range.2]
  rw [leading,abs_le]
  constructor
  · nlinarith only [hk, mul_le_mul_of_nonneg_left h1 hp.le,mul_nonneg hp.le log_two_range.1]
  · nlinarith only [hk, mul_le_mul_of_nonneg_left h3 hp.le,
      mul_le_mul_of_nonneg_left log_two_range.2 hp.le]

variable {Q D : Cost}

theorem disk_coarse (h : DiskPrecision Q D) : DiskCoarse Q D := by
  obtain ⟨K,hK,M,hM⟩ := h
  refine ⟨K+4, by linarith,M+1,?_⟩
  intro m hm δ hd
  obtain ⟨hq,hd',heq,hed,hed'⟩ := hM m (by omega) δ hd
  have hm' : 0 < m := by omega
  have hm1 : (1:ℝ) ≤ m := by exact_mod_cast hm'
  have hp : (0:ℝ) < m := by positivity
  have hδ := hd.1
  have h1 := mul_le_mul_of_nonneg_left hm1 (by linarith : 0 ≤ K)
  have h2 := abs_le.mp (leading_even hm' hd)
  have h3 := log_nonneg hm1
  have h4 := log_le_sub_one_of_pos hp
  have h5 : -(m:ℝ) ≤ leading m δ - m*logScale m δ ∧
      leading m δ - m*logScale m δ ≤ 0 := by
    rw [leading]
    constructor <;> linarith [mul_nonneg hp.le log_two_range.1,
      mul_le_mul_of_nonneg_left log_two_range.2 hp.le]
  rw [abs_le] at heq
  have h6 (r : ℕ) : log (((m:ℝ)/δ)^(2*r)) = 2*r*logScale m δ := by
    rw [log_pow,logScale]
    push_cast
    rfl
  constructor
  · unfold Between
    rw [← log_le_log_iff (by positivity) hq, ← log_le_log_iff hq (by positivity),
      log_mul (by positivity) (by positivity),log_mul (by positivity) (by positivity),
      log_exp,log_exp,h6]
    constructor <;> linarith
  · unfold Between
    rw [← log_le_log_iff (by positivity) hd', ← log_le_log_iff hd' (by positivity),
      log_mul (by positivity) (by positivity),log_mul (by positivity) hδ.ne',
      log_mul (by positivity) (by positivity),log_exp,log_exp,h6]
    constructor <;> linarith [h5.1,h5.2]

end Img.Proofs
