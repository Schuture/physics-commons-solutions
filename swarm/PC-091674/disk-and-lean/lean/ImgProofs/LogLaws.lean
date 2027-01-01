import ImgProofs.Factorial
import ImgProofs.Sharp

noncomputable section
namespace Img.Proofs
open Real

theorem log_between {c C x y : ℝ} (hc : 0 < c) (hC : 0 < C)
    (hy : 0 < y) (h : Between c C x y) :
    0 < x ∧ |log x - log y| ≤ |log c| + |log C| := by
  have hx := (mul_pos hc hy).trans_le h.1
  have hl := log_le_log (mul_pos hc hy) h.1
  have hu := log_le_log hx h.2
  rw [log_mul hc.ne' hy.ne'] at hl
  rw [log_mul hC.ne' hy.ne'] at hu
  refine ⟨hx,abs_le.mpr ?_⟩
  constructor <;> linarith [le_abs_self (log C), neg_le_abs (log c),
    abs_nonneg (log c), abs_nonneg (log C)]

theorem precise_transfer {N T : Cost} {a : ℝ} (ho : UniformOrder N T) (ht : PreciseLog T a) :
    PreciseLog N a := by
  obtain ⟨c,C,hc,hC,n₀,hn⟩ := ho
  obtain ⟨K,hK,m₀,hm⟩ := ht
  obtain ⟨k₀,hk⟩ := log_eventually 1
  let L := |log c| + |log C|
  have hL : 0 ≤ L := add_nonneg (abs_nonneg _) (abs_nonneg _)
  refine ⟨K+L,by linarith,max n₀ (max m₀ k₀),?_⟩
  intro m h δ hd
  have hb := hn m (by omega) δ hd
  obtain ⟨hy,he⟩ := hm m (by omega) δ hd
  obtain ⟨hx,hx'⟩ := log_between hc hC hy hb
  refine ⟨hx, (abs_sub_le _ (log (T m δ)) _).trans ?_⟩
  change |log (N m δ) - log (T m δ)| ≤ L at hx'
  have hl := mul_le_mul_of_nonneg_left (hk m (by omega) δ hd).2 hL
  linarith

theorem quantum_precision : PreciseLog (fun m δ => qRate δ m) 1 := by
  obtain ⟨M,hM⟩ := log_eventually 2
  refine ⟨6,by norm_num,M,?_⟩
  intro m hm δ hd
  obtain ⟨hm',hl⟩ := hM m hm δ hd
  have hq := q_pos hd m
  rw [one_mul]
  exact ⟨by unfold qRate; positivity, log_q_rate hd hm' hl⟩

theorem camera_precision {r : Cost} (hr : RadiusRange r) :
    PreciseLog (fun m δ => dRate δ (r m δ) m) 2 := by
  obtain ⟨C,hc,n,hn⟩ := hr
  obtain ⟨M,hM⟩ := log_eventually 2
  refine ⟨4+log C,by linarith [log_nonneg hc],max n M,?_⟩
  intro m hm δ hd
  obtain ⟨hm',hl⟩ := hM m (by omega) δ hd
  have h := hn m (by omega) δ hd
  have hp := (log_radius hd hm' hc h).1
  have hS := S_pos hd m
  exact ⟨by unfold dRate; positivity, log_d_rate hd hm' hl hc h⟩

theorem sharp_precision {D : Family} {r : Cost} {τ : ℝ} (h : SharpLaw D r τ) :
    PreciseLog (quantumCost D τ) 1 ∧ PreciseLog (cameraCost D τ) 2 :=
  ⟨precise_transfer h.1 quantum_precision, precise_transfer h.2.1 (camera_precision h.2.2)⟩

theorem ratio_precision {N M : Cost} (hn : PreciseLog N 1) (hm : PreciseLog M 2) :
    PreciseLog (fun m δ => M m δ / N m δ) 1 := by
  obtain ⟨C,hC,n₀,h₁⟩ := hn
  obtain ⟨K,hK,m₀,h₂⟩ := hm
  refine ⟨C+K,by linarith,max n₀ m₀,?_⟩
  intro m h δ hd
  obtain ⟨hq,hq'⟩ := h₁ m (by omega) δ hd
  obtain ⟨hc,hc'⟩ := h₂ m (by omega) δ hd
  refine ⟨div_pos hc hq,?_⟩
  rw [log_div hc.ne' hq.ne', abs_le]
  rw [abs_le] at hq' hc'
  constructor <;> linarith

theorem precise_limit {N : Cost} {a : ℝ} (ha : 1 ≤ a) (h : PreciseLog N a) : LogLaw N a := by
  obtain ⟨K,hK,n₀,hn⟩ := h
  intro ε hε
  obtain ⟨M,hM⟩ := log_eventually (2/ε)
  obtain ⟨k,hk⟩ := exists_nat_gt (2*K/ε)
  refine ⟨max n₀ (max M k),?_⟩
  intro m hm δ hd
  obtain ⟨hp,he⟩ := hn m (by omega) δ hd
  obtain ⟨hm',hl⟩ := hM m (by omega) δ hd
  have ha' : 0 < a := by linarith
  have hl' := lt_of_lt_of_le (by positivity : 0 < 2/ε) hl
  have hgr : 0 < growth m δ := mul_pos (by positivity) hl'
  have hpos := mul_pos ha' hgr
  have hk' : 2*K < m*ε := (div_lt_iff₀ hε).mp (hk.trans_le (Nat.cast_le.mpr (by omega)))
  have hu : 2 ≤ logScale m δ * ε := (div_le_iff₀ hε).mp hl
  have h₁ : 2*K * logScale m δ < m * ε * logScale m δ :=
    mul_lt_mul_of_pos_right hk' hl'
  have h₂ := mul_le_mul_of_nonneg_left hu (by positivity : 0 ≤ a*m)
  have h₃ := mul_le_mul_of_nonneg_right ha (by positivity : 0 ≤ m*ε*logScale m δ)
  have h₄ : |a * leading m δ - a * growth m δ| ≤ a*m := by
    unfold leading growth
    rw [abs_le]
    constructor <;> linarith [mul_le_mul_of_nonneg_left log_two_range.1 (by positivity : 0 ≤ a*m),
      mul_le_mul_of_nonneg_left log_two_range.2 (by positivity : 0 ≤ a*m)]
  refine ⟨hp,hgr,?_⟩
  rw [div_sub_one hpos.ne', abs_div, abs_of_pos hpos, div_lt_iff₀ hpos]
  apply (abs_sub_le _ (a * leading m δ) _).trans_lt
  apply (add_le_add he h₄).trans_lt
  unfold growth
  linarith only [h₁,h₂,h₃]

theorem log_laws {D : Family} {r : Cost} {τ : ℝ} (ht : Tolerance τ) (h : SlitHyp D r) :
    LogLaws D τ := by
  obtain ⟨hq,hc⟩ := sharp_precision (photon_counts ht h)
  exact ⟨precise_limit le_rfl hq, precise_limit (by norm_num) hc,
    precise_limit le_rfl (ratio_precision hq hc)⟩

end Img.Proofs
