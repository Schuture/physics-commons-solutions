import ImgProofs.CorrectionMass

noncomputable section
namespace Img.Proofs.DualRow
open Real Filter
open scoped Topology InnerProductSpace
variable {k : ℕ} {δ : ℝ} {j : Fin (k+1)} (D : DualRow δ j)

def contribution (u : Point) (l : ℕ) :=
  (∑ i, D.v i * pupilEntry δ i l) * chebC l u.val

theorem contribution_eq (hd : Width δ) (u : Point) (l : ℕ) :
    D.contribution u l = D.projection l * (columnNorm δ l / columnNorm δ j) * chebT l u.val := by
  apply mul_right_cancel₀ (columnNorm_pos hd j.val).ne'
  rw [contribution,chebC_lambda,mul_right_comm _ (_ * chebT _ _),← D.projection_eq]
  have hp := columnNorm_pos hd j.val
  rw [mul_right_comm (D.projection l * _) (chebT l _),mul_assoc (D.projection l) (_ / _),
    div_mul_cancel₀ _ hp.ne',columnNorm]
  ring

theorem contribution_wave (hd : Width δ) (u : Point) (r : ℕ) :
    waveTerm δ j D.e r u.val = D.contribution u (j.val+2*r) := by
  rw [contribution_eq _ hd,waveTerm,e,dJump,sqrt_div (scale_pos hd.1 _).le]
  change (_ * (rootS δ (j.val+2*r)/rootS δ j)) * _ = _
  have hp := root_pos hd.1 j.val
  have hq := zero_lt_one.trans_le (chebΛ_bounds j).1
  unfold columnNorm
  field_simp

theorem sum_identity (hd : Width δ) (u : Point) (N : ℕ) :
    (∑ r ∈ Finset.range N, waveTerm δ j D.e r u.val) =
      ∑ i, D.v i * ∑ l ∈ Finset.range (j.val+2*N), pupilEntry δ i l * chebC l u.val := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm (s:=Finset.univ)]
  have he (l) : D.contribution u l = ∑ i, D.v i * (pupilEntry δ i l * chebC l u.val) := by
    simp [contribution,Finset.sum_mul,mul_assoc]
  simp_rw [← he]
  apply Finset.sum_of_injOn (fun r => j.val+2*r) _ _ _ (fun r _ => D.contribution_wave hd u r)
  · intro x hx y hy h; dsimp at h; omega
  · intro x hx
    simp only [Finset.mem_coe,Finset.mem_range] at hx ⊢
    omega
  · intro l hl hn
    have hl' := Finset.mem_range.mp hl
    rw [D.contribution_eq hd]
    have hp : D.projection l = 0 := by
      by_cases h : l < j.val
      · let a : Fin (k+1) := ⟨l,by omega⟩
        have ha : a < j := h
        exact (D.projection_le hd ha.le).trans (ite_eq_right ha.ne')
      apply D.projection_parity _ hd
      intro he'
      exact hn ⟨(l-j.val)/2,Finset.mem_range.mpr (by omega),by dsimp; omega⟩
    rw [hp,zero_mul,zero_mul]

theorem wave_summable (hd : Width δ) (u : Point) :
    Summable (fun r => waveTerm δ j D.e r u.val) := by
  refine Summable.of_norm_bounded
    ((summable_geometric_of_lt_one (by norm_num : 0 ≤ (1/16:ℝ)) (by norm_num)).mul_left (11/5)) ?_
  intro r
  have hb := (Finset.single_le_sum (f:=corrSize j D.e)
    (fun i _ => corr_nn _ _ _) (Finset.mem_range.mpr (Nat.lt_succ_self r))).trans
    ((D.corrections hd).mass r)
  have hs : scale δ r ≤ (1/16:ℝ)^r := by
    simpa [scale] using scale_geom hd.1 (by linarith [hd.2] : δ/4 ≤ 1/16) (Nat.zero_le r)
  rw [Real.norm_eq_abs]
  exact (wave_term_bound hd _ _ _ _).trans
    (mul_le_mul (by linarith only [hb]) hs (scale_pos hd.1 _).le (by norm_num))

theorem response_eq (u : Point) :
    (D.ell:ℂ)*rotatedAmp k δ j (plane δ u.val) =
      ∑ i, (↑(D.v i):ℂ) * legProject k (plane δ u.val) i := by
  rw [rotatedAmp,dite_eq_left j.isLt]
  have he := congrArg (fun v : ModeSpace k => ⟪v,legProject k (plane δ u.val)⟫_ℂ) D.rotation
  simp only [← Complex.coe_smul,inner_smul_left,Complex.conj_ofReal] at he
  change (D.ell:ℂ)*⟪rotatedBasis k δ j,legProject k (plane δ u.val)⟫_ℂ = _
  rw [he,PiLp.inner_apply]
  simp only [complexify_eval,RCLike.inner_apply,Complex.conj_ofReal]
  exact Finset.sum_congr rfl fun _ _ => mul_comm _ _

theorem expansion (hd : Width δ) (u : Point) :
    HasSum (fun r => (waveTerm δ j D.e r u.val:ℂ))
      ((D.ell:ℂ)*rotatedAmp k δ j (plane δ u.val)) := by
  have h := Complex.hasSum_ofReal.mpr (D.wave_summable hd u).hasSum
  have ht := h.tendsto_sum_nat
  have hg : Tendsto (fun N : ℕ => j.val+2*N) atTop atTop :=
    tendsto_atTop_mono (f:=fun n : ℕ => n) (fun n => by omega) tendsto_id
  have hh := tendsto_finsetSum Finset.univ fun i _ =>
    ((proj_limit hd i u).comp hg).const_mul (D.v i:ℂ)
  simp only [← Complex.ofReal_sum,D.sum_identity hd] at ht
  simp only [Complex.ofReal_sum,Complex.ofReal_mul] at ht hh
  rw [D.response_eq,← tendsto_nhds_unique ht hh]
  exact h

end Img.Proofs.DualRow
