import ImgProofs.ColumnLaw
import ImgProofs.Compatible

/-! One-sided purification with a signed residual. This covers the
constant-level testing step used in the noise and disk reductions. -/
noncomputable section
namespace Img.Proofs
open Real
variable {I J K L R X U : Type} [Fintype I] [Fintype J] [Fintype K] [Fintype L] [Fintype R]
  [Fintype X] [Fintype U] [DecidableEq I]
  {A : Columns I J} {V Y : Columns I K} {P : Columns I L} {Q : Columns I R} {n : ℕ} {e : ℝ}

omit [DecidableEq I] in
theorem energy_congr {V : Columns I J} {W : Columns I K}
    (h : densityMatrix V = densityMatrix W) : energy V = energy W := by
  apply Complex.ofReal_injective
  rw [← energy_diag,h,energy_diag]

omit [DecidableEq I] in
theorem energy_cross (V Y : Columns I K) :
    energy V + energy (V+Y) - 2*(pairC V (V+Y)).re = energy Y := by
  have h : pairC V (V+Y) = pairC V V + pairC V Y := by
    simp only [pairC,Pi.add_apply,map_add,mul_add,Finset.sum_add_distrib]
  rw [h,pairC_self,energy_add,Complex.add_re,Complex.ofReal_re]
  ring

theorem onesided_test (ha : energy A = 1) (hv : energy V = 1) (hs : OneSided A V Y P Q)
    (he : energy Y + energy P + energy Q ≤ e)
    {D : Device (Fin n → I) X U} (hD : IsDevice D) :
    tv (output D (tensorColumns n A)) (output D (tensorColumns n V)) ≤ n*e + √(n*e) := by
  let W := V+Y
  let M := joinColumns (joinColumns A Y) P
  let N := joinColumns W Q
  have heq : energy M = energy N := energy_congr hs
  have hd : energy M = 1 + energy Y + energy P := by simp [M,energy_join,ha]
  have hN : energy N = energy W + energy Q := energy_join W Q
  have hy := energy_nn Y
  have hp := energy_nn P
  have hq := energy_nn Q
  have hu : ‖pairC V W‖^2 ≤ energy W := by
    have h := pow_le_pow_left₀ (norm_nonneg _) (pairC_cs V W) 2
    rwa [hv,sqrt_one,one_mul,sq_sqrt (energy_nn _)] at h
  have hb : energy M - ‖pairC V W‖^2 ≤ e := by
    have ht : energy V + energy W - 2*(pairC V W).re = energy Y := energy_cross V Y
    have hl := Complex.re_le_norm (pairC V W)
    linarith only [hv,he,heq,hN,hp,ht,hl,sq_nonneg (‖pairC V W‖-1)]
  have hx (S : Type) [Fintype S] (Z : Columns I S) (h : energy Z = 1) :
      IsLaw (output D (tensorColumns n Z)) := output_law hD (by rw [energy_tensor,h,one_pow])
  apply test_compatible (r:=output D (tensorColumns n M)) (d:=energy M)
    (h:=‖pairC V W‖) (hx _ A ha) (hx _ V hv) (by linarith) (by linarith) (norm_nonneg _)
    (by linarith) hb (by rw [pass_energy hD,energy_tensor])
  · intro x
    exact output_sub (V:=A) (W:=M) (fun j => Sum.inl (Sum.inl j))
      (fun _ _ h => Sum.inl.inj (Sum.inl.inj h)) (fun _ _ => rfl) n D x
  rw [output_eq (V:=M) (W:=N) hs]
  have hl := pass_overlap hD (tensorColumns n V) (tensorColumns n W)
  rw [pairC_tensor,norm_pow] at hl
  apply hl.trans
  apply Finset.sum_le_sum
  intro x _
  exact mul_le_mul_of_nonneg_left (sqrt_le_sqrt (output_sub (V:=W) (W:=N)
    Sum.inl Sum.inl_injective (fun _ _ => rfl) n D x)) (sqrt_nonneg _)

theorem factor_test {p q : X → ℝ} (H : FactorTest p q n e) :
    tv p q ≤ n*e + √(n*e) := by
  obtain ⟨i,j,k,l,r,u,A,V,Y,P,Q,D,ha,hv,hs,he,hD,rfl,rfl⟩ := H
  exact onesided_test ha hv hs he hD

end Img.Proofs
