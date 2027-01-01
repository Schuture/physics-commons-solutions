import ImgProofs.Angles
import ImgProofs.Effects

noncomputable section
namespace Img.Proofs
open MeasureTheory Real

theorem leg_end (n : ℕ) : legendre n 1 = 1 ∧ legendre n (-1) = (-1)^n := by
  induction n using Nat.twoStepInduction with
  | zero => simp [legendre]
  | one => simp [legendre]
  | more n hn hn' =>
    constructor
    · simp only [legendre,hn.1,hn'.1]
      field_simp
      ring
    · simp only [legendre,hn.2,hn'.2,pow_succ _ (n+1),pow_succ _ n]
      field_simp
      ring

theorem leg_derivs (n : ℕ) (x : ℝ) : ∃ a b : ℝ,
    HasDerivAt (legendre n) a x ∧ HasDerivAt (legendre (n+1)) b x ∧
    b = x*a + (n+1:ℝ)*legendre n x ∧ x*b-a = (n+1:ℝ)*legendre (n+1) x := by
  induction n with
  | zero =>
    refine ⟨0,1,hasDerivAt_const _ _,hasDerivAt_id' _,?_,?_⟩ <;> simp [legendre]
  | succ n ih =>
    obtain ⟨a,b,ha,hb,h1,h2⟩ := ih
    have hd := ((((hasDerivAt_id' x).mul hb).const_mul (2*(n:ℝ)+3)).sub
      (ha.const_mul (n+1:ℝ))).div_const ((n:ℝ)+2)
    have he : ((2*(n:ℝ)+3)*(1*legendre (n+1) x+x*b) - (n+1:ℝ)*a) / (n+2:ℝ) =
        x*b+(n+2:ℝ)*legendre (n+1) x := by
      rw [div_eq_iff (by positivity)]
      linarith only [congrArg (fun y : ℝ => ((n:ℝ)+1)*y) h2]
    rw [he] at hd
    refine ⟨b,_,hb,hd,?_,?_⟩
    · push_cast; ring
    · simp only [legendre]
      push_cast
      rw [show (n:ℝ)+1+1 = n+2 by ring,mul_div_cancel₀ _ (by positivity)]
      linarith only [h1,congrArg (fun y : ℝ => x*y) h2]

theorem leg_primitive (n : ℕ) (x : ℝ) :
    HasDerivAt (fun t => legendre (n+2) t - legendre n t) ((2*n+3:ℝ)*legendre (n+1) x) x := by
  obtain ⟨a,b,ha,hb,_,h₂⟩ := leg_derivs n x
  obtain ⟨b',c,hb',hc,h₃,_⟩ := leg_derivs (n+1) x
  have hbb := hb.unique hb'
  rw [← hbb,Nat.cast_succ] at h₃
  rw [show (2*n+3:ℝ)*legendre (n+1) x = c-a by linarith]
  exact hc.sub ha

theorem leg_integral_zero {n : ℕ} (hn : 0 < n) :
    ∫ x in (-1:ℝ)..1, legendre n x = 0 := by
  obtain _|n := n
  · omega
  have hi : IntervalIntegrable (fun x => (2*n+3:ℝ)*legendre (n+1) x) volume (-1) 1 :=
    (continuous_const.mul (leg_cont _)).intervalIntegrable _ _
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun x _ => leg_primitive n x) hi
  rw [intervalIntegral.integral_const_mul,(leg_end _).1,(leg_end _).1,
    (leg_end _).2,(leg_end _).2,pow_succ _ (n+1),pow_succ _ n] at h
  apply (mul_eq_zero.mp (show (2*n+3:ℝ) * (∫ x in (-1:ℝ)..1, legendre (n+1) x) = 0 by
    rw [h]; ring)).resolve_left (by positivity)

def legInner (i j : ℕ) := ∫ x in (-1:ℝ)..1, legendre i x * legendre j x

theorem leg_linear (i : ℕ) (x : ℝ) :
    (2*i+1:ℝ) * (x*legendre i x) =
      (i+1:ℝ)*legendre (i+1) x + (i:ℝ)*legendre (i-1) x := by
  cases i with
  | zero => simp [legendre]
  | succ i =>
    simp only [Nat.succ_sub_one,legendre]
    push_cast
    rw [show (i:ℝ)+1+1 = i+2 by ring,mul_div_cancel₀ _ (by positivity)]
    ring

theorem leg_swap (i j : ℕ) :
    (2*j+1:ℝ)*(((i:ℝ)+1)*legInner (i+1) j + (i:ℝ)*legInner (i-1) j) =
      (2*i+1:ℝ)*(((j:ℝ)+1)*legInner i (j+1) + (j:ℝ)*legInner i (j-1)) := by
  have hi (c : ℝ) (p q : ℕ) :
      IntervalIntegrable (fun x => c * (legendre p x * legendre q x)) volume (-1) 1 :=
    (continuous_const.mul ((leg_cont p).mul (leg_cont q))).intervalIntegrable _ _
  unfold legInner
  rw [← intervalIntegral.integral_const_mul,← intervalIntegral.integral_const_mul,
    ← intervalIntegral.integral_add (hi _ _ _) (hi _ _ _),← intervalIntegral.integral_const_mul,
    ← intervalIntegral.integral_const_mul,← intervalIntegral.integral_const_mul,
    ← intervalIntegral.integral_add (hi _ _ _) (hi _ _ _),← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun x _ => ?_
  linarith only [congrArg (fun y => (2*j+1:ℝ) * y * legendre j x) (leg_linear i x),
    congrArg (fun y => (2*i+1:ℝ) * y * legendre i x) (leg_linear j x)]

end Img.Proofs
