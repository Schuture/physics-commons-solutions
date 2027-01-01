import ImgProofs.SlitDual
import ImgProofs.GapProduct

noncomputable section
namespace Img.Proofs
open Real Filter
variable {m : ℕ} {δ z : ℝ}

theorem dual_gamma (hm : 0 < m) (hd : Width δ) (z : ℝ) (i : Fin m)
    (hi : degree i < m) (he : degree i%2 = m%2) :
    √z / scale δ (degree i/2) ≤ 112000 * slitT m δ z * qScale δ m := by
  have hq := q_pos hd m
  have hl := scale_pos hd.1 (m/2)
  have hp := scale_pos hd.1 (degree i/2)
  have ht := slitT_pos hm hd z
  have hc : (m:ℝ)*scale δ (m/2) ≤ 2 * scale δ (degree i/2) := by
    have h1 := last_scale hd (k:=m/2) (m:=2*(m/2)) (by omega) le_rfl
    have hm' : (m:ℝ) ≤ 2*↑(2*(m/2):ℕ) := by exact_mod_cast (show m ≤ 2*(2*(m/2)) by omega)
    have h2 := scale_anti hd (show degree i/2 ≤ m/2-1 by omega)
    exact (mul_le_mul_of_nonneg_right hm' hl.le).trans (by linarith only [h1,h2])
  have h := (div_le_iff₀ (by positivity)).mp (slitT_camera hm hd z)
  rw [div_le_iff₀ hp]
  linarith only [h,mul_le_mul_of_nonneg_right hc (mul_pos ht hq).le]

theorem dual_raw (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (D : DualContrast m δ z)
    (S : BalancedSignals m δ) (i : Fin m) (hi : degree i < m) (he : degree i%2=m%2) :
    |act (exactRows S) (scaled δ D.h) i| ≤ 10^28 * qScale δ m := by
  have hq := q_pos hd m
  have hp := scale_pos hd.1 (degree i/2)
  have ht := slitT_pos hm hd z
  have h1 : shotNorm (S.L i) δ ≤ 2*90^3 := by
    apply csSup_le ⟨_,Set.mem_range_self (⟨0,by norm_num⟩ : Point)⟩
    rintro _ ⟨u,rfl⟩
    exact S.shot _ _
  have h2 : opNorm (S.L i) ≤ 2*90^2/scale δ (degree i/2) :=
    ContinuousLinearMap.opNorm_le_bound _ (by positivity) (S.op i)
  have hh := dual_bound D hz (S.L i) (S.symm i)
    (fun v => by rw [sign_parity he.symm]; exact S.parity i v)
  have h3 : 1 ≤ balanceCost * slitT m δ z * qScale δ m :=
    (div_le_iff₀ hq).mp (program_sandwich hm hd z).1
  have hx := dual_gamma hm hd z i hi he
  have ho := mul_le_mul_of_nonneg_left h2 (sqrt_nonneg z)
  rw [show √z * (2*90^2/scale δ (degree i/2)) =
    2*90^2*(√z/scale δ (degree i/2)) by ring] at ho
  have heq : act (exactRows S) (scaled δ D.h) i = √2 * modeRead (S.L i) δ D.h := by
    simp only [act,dot,exactRows,scaled,modeRead,extractSlot,noiseMoment,Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    have hs := scale_pos hd.1 (mode j)
    field_simp
  rw [heq,abs_mul,abs_of_nonneg (sqrt_nonneg _)]
  have hc : √2 ≤ (2:ℝ) := by rw [sqrt_le_iff]; norm_num
  apply (mul_le_mul_of_nonneg_right hc (abs_nonneg _)).trans
  apply le_of_mul_le_mul_left _ ht
  rw [abs_mul,abs_of_pos ht] at hh
  unfold balanceCost at h3
  linarith only [h3,hh,ho,h1,hx]

theorem dual_scaled (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (D : DualContrast m δ z)
    (i : Fin m) : |scaled δ D.h i| ≤ 10^29 * qScale δ m := by
  obtain ⟨S⟩ := balanced_signals hd m
  have hq := q_pos hd m
  let x := scaled δ D.h
  let G := exactRows S
  obtain ⟨s,_,hs⟩ := Finset.exists_max_image Finset.univ (fun j => |x j|) ⟨i,Finset.mem_univ _⟩
  have hxs (j : Fin m) : |x j| ≤ |x s| := hs j (Finset.mem_univ _)
  apply (hxs i).trans
  by_cases he : degree s % 2 = m % 2
  · rcases (show degree s ≤ m from s.isLt).eq_or_lt with ha|ha
    · rw [show x s = qScale δ m by simp [x,scaled,D.last _ ha,mode,ha,qScale],abs_of_pos hq]
      linarith
    have hn : ∑ j, |G s j - (if s=j then 1 else 0)| ≤ 71/100 := by
      apply le_of_tendsto' (tendsto_finsetSum _ (fun j _ =>
        ((rows_limit hd S s j).sub_const (if s=j then 1 else 0)).abs))
      exact fun N => (harmonic_rows N hd (i:=s) (S.N.coeff _
        ((lower_mode s).trans (mode_le s))) (S.N.coeff _ (mode_le s))).le
    have heq : dot (fun j => G s j - (if s=j then 1 else 0)) x = act G x s - x s := by
      simp [act,dot,sub_mul,ite_mul,Finset.sum_sub_distrib]
    have hb := (abs_dot_row (fun j => G s j - (if s=j then 1 else 0)) x hxs).trans
      (mul_le_mul_of_nonneg_right hn (abs_nonneg _))
    rw [heq,abs_sub_comm] at hb
    have ht := abs_sub_le (x s) (act G x s) 0
    rw [sub_zero,sub_zero] at ht
    have hh : |act G x s| ≤ 10^28 * qScale δ m := dual_raw hm hd hz D S s ha he
    linarith
  simp only [x,scaled,D.parity s he,mul_zero,abs_zero]
  positivity

end Img.Proofs
