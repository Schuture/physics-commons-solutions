import ImgProofs.RowApprox

noncomputable section
namespace Img.Proofs
open Real Filter Topology
variable {m j N M : ℕ} {δ C : ℝ} {e : ℕ → ℝ}

theorem wave_term_bound (hd : Width δ) (j r : ℕ) (e : ℕ → ℝ) (u : ℝ) :
    |waveTerm δ j e r u| ≤ 2*corrSize j e r * scale δ r := by
  rw [waveTerm,abs_mul]
  apply (mul_le_of_le_one_right (abs_nonneg _) (cheb_abs _ _)).trans
  rw [abs_mul,abs_of_nonneg (show 0 ≤ dJump δ j r from sqrt_nonneg _)]
  exact mul_le_mul (corr_raw _ _ _) (jump_le hd _ _) (sqrt_nonneg _)
    (mul_nonneg (by norm_num) (corr_nn _ _ _))

theorem wave_sum_le (hd : Width δ) (he : Corrections j e) (u : ℝ)
    {S : Finset ℕ} (hs : S ⊆ Finset.range (M+1)) (hn : ∀ r ∈ S, N ≤ r) :
    |∑ r ∈ S, waveTerm δ j e r u| ≤ (11/5)*scale δ N := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  have ht := (Finset.sum_le_sum_of_subset_of_nonneg hs
    (fun i _ _ => corr_nn j e i)).trans (he.mass M)
  calc
    _ ≤ ∑ r ∈ S, (2*corrSize j e r)*scale δ N := by
      exact Finset.sum_le_sum fun r hr => (wave_term_bound hd j r e u).trans
        (mul_le_mul_of_nonneg_left (scale_anti hd (hn r hr))
          (mul_nonneg (by norm_num) (corr_nn _ _ _)))
    _ ≤ _ := by
      rw [← Finset.sum_mul,← Finset.mul_sum]
      exact mul_le_mul_of_nonneg_right (by linarith) (scale_pos hd.1 _).le

theorem cut_bound (hd : Width δ) (he : Corrections j e) (u : ℝ) (N : ℕ) :
    |cutWave N δ j e u| ≤ 11/5 := by
  have h := wave_sum_le hd he u (M:=N) (Finset.Subset.refl _) (fun _ _ => Nat.zero_le _)
  simpa [cutWave,show scale δ 0 = 1 by simp [scale]] using h

theorem wave_series_bound (hd : Width δ) (he : Corrections j e) {u y : ℝ}
    (h : HasSum (fun r => waveTerm δ j e r u) y) (N : ℕ) :
    |y| ≤ 11/5 ∧ |y-cutWave N δ j e u| ≤ 11/5 * scale δ (N+1) := by
  have hc : Tendsto (fun M => cutWave M δ j e u) atTop (𝓝 y) :=
    h.tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)
  refine ⟨le_of_tendsto' hc.abs (cut_bound hd he u),
    le_of_tendsto (hc.sub_const (cutWave N δ j e u)).abs ?_⟩
  filter_upwards [eventually_ge_atTop N] with M hM
  have hs : Finset.range (N+1) ⊆ Finset.range (M+1) :=
    Finset.range_mono (Nat.succ_le_succ hM)
  unfold cutWave
  rw [← Finset.sum_sdiff_eq_sub hs]
  exact wave_sum_le hd he u (Finset.sdiff_subset) (fun r hr =>
    not_lt.mp fun hx => (Finset.mem_sdiff.mp hr).2 (Finset.mem_range.mpr hx))

theorem cut_product {x y a b s : ℝ} (hx : |x| ≤ 11/5) (hb : |b| ≤ 11/5)
    (hxa : |x-a| ≤ 11/5*s) (hyb : |y-b| ≤ 11/5*s) :
    |x*y-a*b| ≤ 10*s := by
  have hs : 0 ≤ 11/5*s := (abs_nonneg _).trans hxa
  rw [show x*y-a*b=x*(y-b)+(x-a)*b by ring]
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_mul]
  linarith only [hs,mul_le_mul hx hyb (abs_nonneg _) (by norm_num),
    mul_le_mul hxa hb (abs_nonneg _) hs]

theorem row_trunc (H : RotatedModes m δ C) (hd : Width δ) (u : Point) (i : Fin m) :
    |idealPort (m:=m) δ H.ell (H.h u) i -
      scale δ (mode i) * gamma i *
        (cutWave (halfUp m) δ (degree i/2) (H.e (degree i/2)) u.val *
        cutWave (halfUp m) δ (mode i) (H.e (mode i)) u.val)| ≤ 20*omitted δ i := by
  have ha : degree i / 2 ≤ halfUp m := by unfold degree halfUp; omega
  have hb := mode_le i
  have hx := wave_series_bound hd (H.coeff _ ha) (H.expansion _ ha u) (halfUp m)
  have hy := wave_series_bound hd (H.coeff _ hb) (H.expansion _ hb u) (halfUp m)
  have hp := cut_product hx.1 (cut_bound hd (H.coeff _ hb) u.val (halfUp m)) hx.2 hy.2
  have ho : scale δ (halfUp m+1) ≤ omitted δ i :=
    scale_anti hd (by unfold blockTop gap mode degree halfUp; omega)
  have hg : |scale δ (mode i)*gamma i| ≤ 2 := by
    have h := scale_le_one hd.1 (by linarith [hd.2]) (mode i)
    rw [abs_mul,abs_of_pos (scale_pos hd.1 _),gamma]
    split <;> norm_num <;> linarith
  refine le_trans ?_ (show (2:ℝ)*(10*scale δ (halfUp m+1)) ≤ 20*omitted δ i by linarith)
  apply le_trans _ (mul_le_mul hg hp (abs_nonneg _) (by norm_num))
  rw [← abs_mul]
  exact le_of_eq (congrArg abs (by unfold idealPort gain; ring))

end Img.Proofs
