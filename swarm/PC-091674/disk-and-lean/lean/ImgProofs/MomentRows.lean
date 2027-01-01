import ImgProofs.ArcMean
import ImgProofs.LegendreIntegral
import ImgProofs.Scales

noncomputable section
namespace Img.Proofs
open MeasureTheory Real

abbrev Moments := ℕ → ℕ → ℝ
def rawLeg (i l : ℕ) := (∫ t in (-1:ℝ)..1, legendre i t * t^l) / 2
def rawCheb (i l : ℕ) := arcMean (fun u => chebT i u * u^l)

structure MomentRows (M : Moments) (s : ℝ) : Prop where
  nonneg : 0 ≤ s
  zero : M 0 0 = 1
  base : ∀ l, M 0 (l+1) = M 1 l
  down : ∀ i, M (i+1) 0 = 0
  recu : ∀ i l : ℕ, ((l:ℝ)+i+s+2)*M (i+1) (l+1) = (l+1:ℝ)*M i l

theorem raw_leg_eq (i l : ℕ) :
    (∫ t, legendre i t.val * t.val^l ∂uniformSlit) = rawLeg i l := by
  rw [slit_uniform_integral (f:=fun t => legendre i t.val * t.val^l)
    (((leg_cont _).mul (continuous_id'.pow _)).comp continuous_subtype_val),rawLeg]
  congr 1
  apply intervalIntegral.integral_congr
  intro t h
  rw [Set.uIcc_of_le (by norm_num : (-1:ℝ) ≤ 1)] at h
  simp only [clipPoint,Set.projIcc_of_mem _ h]

theorem raw_leg_rows : MomentRows rawLeg 1 := by
  refine ⟨by norm_num,by norm_num [rawLeg,legendre,intervalIntegral.integral_const],?_,?_,?_⟩
  · intro l
    simp [rawLeg,legendre,pow_succ,mul_comm]
  · intro i
    simp [rawLeg,leg_integral_zero (Nat.succ_pos i)]
  intro i l
  let c := (2*i+3:ℝ) / (i+2:ℝ)
  have hc : 0 < c := by unfold c; positivity
  have hd (x : ℝ) :
      HasDerivAt (fun t => (legendre (i+2) t - legendre i t)*t^(l+1))
        (c * (((l:ℝ)+i+1+2)*(legendre (i+1) x*x^(l+1)) -
          (l+1:ℝ)*(legendre i x*x^l))) x := by
    have hh := (leg_primitive i x).mul ((hasDerivAt_id' x).pow (l+1))
    simp only [Nat.add_sub_cancel,Nat.cast_succ,mul_one,Pi.pow_apply] at hh
    have hl := leg_linear (i+1) x
    simp only [Nat.succ_sub_one,Nat.cast_succ] at hl
    convert hh using 1
    unfold c
    rw [pow_succ]
    field_simp
    linear_combination (l+1:ℝ)*x^l*hl
  have hi (a : ℝ) (p q : ℕ) :
      IntervalIntegrable (fun x => a*(legendre p x*x^q)) volume (-1) 1 :=
    (continuous_const.mul ((leg_cont _).mul (continuous_id'.pow _))).intervalIntegrable _ _
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun x _ => hd x) (a:=(-1:ℝ)) (b:=1) (((hi _ _ _).sub (hi _ _ _)).const_mul c)
  rw [intervalIntegral.integral_const_mul,intervalIntegral.integral_sub (hi _ _ _) (hi _ _ _),
    intervalIntegral.integral_const_mul,intervalIntegral.integral_const_mul,
    (leg_end _).1,(leg_end _).1,(leg_end _).2,(leg_end _).2,
    show (-1:ℝ)^(i+2) = (-1)^i by rw [pow_add]; ring] at h
  simp only [sub_self,zero_mul] at h
  unfold rawLeg
  linarith only [(mul_eq_zero.mp h).resolve_left hc.ne']

theorem raw_cheb_eq (i l : ℕ) :
    rawCheb i l = (∫ x in (0:ℝ)..π, cos (i*x)*cos x^l) / π := by
  rw [rawCheb,arc_mean (f:=fun u => chebT i u * u^l) ((cheb_cont _).mul (continuous_id'.pow _))]
  congr 1
  apply intervalIntegral.integral_congr
  intro x hx
  rw [Set.uIcc_of_le pi_pos.le] at hx
  simp only [cheb_angle _ hx]

theorem raw_cheb_rows : MomentRows rawCheb 0 := by
  refine ⟨le_rfl,by simp [rawCheb,cheb_zero,arc_const],?_,?_,?_⟩
  · intro l
    simp [raw_cheb_eq,pow_succ,mul_comm]
  · intro i
    simp [rawCheb,arc_T (Nat.succ_pos i)]
  intro i l
  have hd (x : ℝ) :
      HasDerivAt (fun t => sin ((i+1:ℝ)*t)*cos t^(l+1))
        (((l:ℝ)+i+0+2)*(cos ((i+1:ℝ)*x)*cos x^(l+1)) -
          (l+1:ℝ)*(cos (i*x)*cos x^l)) x := by
    have hh := ((hasDerivAt_id' x).const_mul (i+1:ℝ)).sin.mul
      ((hasDerivAt_cos x).pow (l+1))
    simp only [Nat.add_sub_cancel,Nat.cast_succ,mul_one,Pi.pow_apply] at hh
    have he := cos_sub ((i+1:ℝ)*x) x
    rw [show (i+1:ℝ)*x-x=i*x by ring] at he
    convert hh using 1
    rw [pow_succ,he]
    ring
  have hi (a b : ℝ) (q : ℕ) :
      IntervalIntegrable (fun x => a*(cos (b*x)*cos x^q)) volume 0 π := by
    apply Continuous.intervalIntegrable; fun_prop
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (a:=0) (b:=π)
    (fun x _ => hd x) ((hi _ _ _).sub (hi _ _ _))
  rw [intervalIntegral.integral_sub (hi _ _ _) (hi _ _ _),intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul,← Nat.cast_succ,sin_nat_mul_pi] at h
  simp only [zero_mul,mul_zero,sin_zero,sub_zero] at h
  rw [raw_cheb_eq,raw_cheb_eq,← mul_div_assoc,← mul_div_assoc]
  congr 1
  linarith only [h]

end Img.Proofs
