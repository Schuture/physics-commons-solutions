import ImgDefs.Coarse
import ImgProofs.Factorial

noncomputable section
namespace Img.Proofs
open Real
variable {M N : Cost} {a : ℝ}

theorem coarse_ratio (hn : CoarseLog N 1) (hm : CoarseLog M 2) :
    CoarseLog (fun m δ => M m δ / N m δ) 1 := by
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

theorem coarse_limit (ha : 1 ≤ a) (h : CoarseLog N a) : LogLaw N a := by
  obtain ⟨K,hK,n₀,hn⟩ := h
  intro ε hε
  have hK' : 0 < K := by linarith
  obtain ⟨M,hM⟩ := log_eventually (2*K/ε)
  obtain ⟨k,hk⟩ := exists_nat_gt (2*K/ε)
  refine ⟨max n₀ (max M k),?_⟩
  intro m hm δ hd
  obtain ⟨hp,he⟩ := hn m (by omega) δ hd
  obtain ⟨hm',hl⟩ := hM m (by omega) δ hd
  have ha' : 0 < a := by linarith
  have hl' := lt_of_lt_of_le (by positivity : 0 < 2*K/ε) hl
  have hgr : 0 < growth m δ := mul_pos (by positivity) hl'
  have hpos := mul_pos ha' hgr
  have hk' : 2*K < m*ε := (div_lt_iff₀ hε).mp (hk.trans_le (Nat.cast_le.mpr (by omega)))
  have hu := (div_le_iff₀ hε).mp hl
  refine ⟨hp,hgr,?_⟩
  rw [div_sub_one hpos.ne', abs_div, abs_of_pos hpos, div_lt_iff₀ hpos]
  apply he.trans_lt
  unfold growth
  linarith only [mul_lt_mul_of_pos_right hk' hl',
    mul_le_mul_of_nonneg_left hu (Nat.cast_nonneg (α := ℝ) m),
    mul_le_mul_of_nonneg_right ha (by positivity : 0 ≤ m*ε*logScale m δ)]

theorem coarse_laws {F : Family} {τ : ℝ} (hq : CoarseLog (quantumCost F τ) 1)
    (hd : CoarseLog (cameraCost F τ) 2) : LogLaws F τ :=
  ⟨coarse_limit le_rfl hq, coarse_limit (by norm_num) hd,
    coarse_limit le_rfl (coarse_ratio hq hd)⟩

end Img.Proofs
