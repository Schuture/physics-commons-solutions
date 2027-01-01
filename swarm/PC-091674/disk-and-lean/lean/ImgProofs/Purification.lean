import ImgDefs.Purification
import ImgProofs.LineSource
import ImgProofs.Affinity
import ImgProofs.Quantum

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ C τ : ℝ}

theorem tv_affinity {X : Type} [Fintype X] {p q : X → ℝ} (hp : IsLaw p) (hq : IsLaw q) :
    tv p q ^ 2 ≤ 1 - finiteAffinity p q ^ 2 := by
  simpa only [finiteAffinity, sqrt_mul (hp.nonneg _)] using affinity hp hq

theorem early_total (H : CholeskyControl m δ C) (hC : 0 ≤ C) :
    ∑ h ∈ Finset.range (halfUp m), scale δ h ^ 2 * H.d h ≤ 2 * (C * qScale δ m^2) := by
  let k := halfUp m
  let B := C * qScale δ m^2
  have hb : 0 ≤ B := by unfold B; positivity
  rw [← Fin.sum_univ_eq_sum_range (fun h => scale δ h ^ 2 * H.d h) k]
  calc
    _ ≤ ∑ i : Fin k, B * (1/2:ℝ)^gap i := by
      refine Finset.sum_le_sum fun i _ => (H.early i i.isLt).trans ?_
      rw [mul_assoc (C * _)]
      apply mul_le_mul_of_nonneg_left _ hb
      have hp : ((k-i.val:ℕ):ℝ)+1 ≤ 2^(k-i.val) := by
        exact_mod_cast (show k-i.val+1 ≤ 2^(k-i.val) from Nat.lt_two_pow_self)
      apply (mul_le_mul_of_nonneg_right hp (by positivity : 0 ≤ (1/4:ℝ)^(k-i.val))).trans
      rw [← mul_pow,show (2:ℝ)*(1/4)=1/2 by norm_num]
      exact pow_le_pow_of_le_one (by norm_num) (by norm_num) (by unfold gap degree; omega)
    _ ≤ _ := by
      rw [← Finset.mul_sum,mul_comm 2]
      exact mul_le_mul_of_nonneg_left (geom_sum_half k) hb

theorem cholesky_total (H : CholeskyControl m δ C) (hd : Width δ) (hC : 0 ≤ C) :
    H.total ≤ 4 * (C * qScale δ m ^ 2) := by
  let k := halfUp m
  let B := C * qScale δ m^2
  let d := fun h => scale δ h^2 * H.d h
  have ht : HasSum (fun n => d (n+k)) (H.total - ∑ h ∈ Finset.range k, d h) :=
    (hasSum_nat_add_iff (f:=d) k).mpr (by rw [sub_add_cancel]; exact H.series)
  have hu := (hasSum_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2)
    (by norm_num)).mul_left B
  have he : H.total - ∑ h ∈ Finset.range k, d h ≤ B * (1-1/2)⁻¹ := by
    refine le_of_tendsto_of_tendsto' ht.tendsto_sum_nat hu.tendsto_sum_nat (fun n =>
      Finset.sum_le_sum fun i _ => ?_)
    have hs := scale_geom hd.1 (R:=1/2) (by linarith [hd.2]) (show k ≤ i+k by omega)
    rw [Nat.add_sub_cancel] at hs
    unfold d
    apply (mul_le_mul_of_nonneg_left (H.late _ (by unfold k; omega)) (sq_nonneg _)).trans
    have hh := pow_le_pow_left₀ (scale_pos hd.1 _).le hs 2
    rw [mul_pow] at hh
    have ha := pow_le_of_le_one (pow_nonneg (by norm_num : (0:ℝ) ≤ 1/2) i)
      (pow_le_one₀ (by norm_num) (by norm_num)) (by decide : 2 ≠ 0)
    apply (mul_le_mul_of_nonneg_right (hh.trans
      (mul_le_mul_of_nonneg_left ha (sq_nonneg _))) hC).trans_eq
    unfold B qScale k
    ring
  have he' : (∑ h ∈ Finset.range k, d h) ≤ 2 * B := early_total H hC
  change H.total ≤ 4*B
  linarith

theorem sharp_test (H : CholeskyControl m δ C) (hm : 0 < m) (hd : Width δ) (hC : 0 ≤ C) :
    Nonempty (PurifiedPair (slitBeta m) (slitJoint δ) (4*C^2*qScale δ m^2)) := by
  obtain ⟨a,ha,_,j,_,hj⟩ := hard_sources hm
  refine ⟨⟨a true,a false,?_,H.overlap^2,⟨sq_nonneg _,pow_le_one₀ H.range.1 H.range.2⟩,
    ?_,?_⟩⟩
  · apply le_trans _ (Finset.single_le_sum (f:=fun i => (slitBeta m (a true) i -
      slitBeta m (a false) i)^2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j))
    rw [hj]
    linarith [sep_sq hm]
  · apply H.energy.trans
    linarith only [mul_le_mul_of_nonneg_left (cholesky_total H hd hC) hC]
  · intro n E he hv
    rw [← pow_mul,mul_comm, pow_mul]
    exact (tv_affinity (hv _) (hv _)).trans (sub_le_sub_left
      (pow_le_pow_left₀ (pow_nonneg H.range.1 n) (H.measurement a ha n E he) 2) _)

end Img.Proofs
