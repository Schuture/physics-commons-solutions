import ImgDefs.Poisson
import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
variable {X : Type} {m : ℕ} {p q : X → ℝ} {B : ℝ}

theorem abs_sum (hp : DiscreteLaw p) (hq : DiscreteLaw q) :
    HasSum (fun x => |p x - q x|) (2*totalVar p q) := by
  have h : Summable (fun x => |p x - q x|) :=
    .of_nonneg_of_le (fun _ => abs_nonneg _) (fun x => abs_le.mpr (by
      constructor <;> linarith [hp.nonneg x,hq.nonneg x])) (hp.mass.add hq.mass).summable
  simpa only [totalVar, mul_div_cancel₀ _ (two_ne_zero (α := ℝ))] using h.hasSum

theorem root_sum (hp : DiscreteLaw p) (hq : DiscreteLaw q) :
    HasSum (fun x => Real.sqrt (p x) * Real.sqrt (q x)) (affinity p q) := by
  apply Summable.hasSum
  refine Summable.of_nonneg_of_le (fun _ => by positivity) (fun x => ?_)
    (hp.mass.add hq.mass).summable
  nlinarith [Real.sq_sqrt (hp.nonneg x), Real.sq_sqrt (hq.nonneg x),
    sq_nonneg (Real.sqrt (p x) - Real.sqrt (q x)), hp.nonneg x, hq.nonneg x]

theorem disc_fidelity (hp : DiscreteLaw p) (hq : DiscreteLaw q) :
    totalVar p q ^ 2 + affinity p q ^ 2 ≤ 1 := by
  let a := totalVar p q
  let b := affinity p q
  let L := Real.sqrt (a^2+b^2)
  have hL : 0 ≤ L := Real.sqrt_nonneg _
  have he : L^2 = a^2+b^2 := Real.sq_sqrt (by positivity)
  have h (x) : a * |p x - q x| + 2*b*(Real.sqrt (p x)*Real.sqrt (q x)) ≤
      L * (p x + q x) := by
    have hs : |p x - q x|^2 + (2 * (Real.sqrt (p x)*Real.sqrt (q x)))^2 = (p x+q x)^2 := by
      rw [sq_abs,mul_pow,mul_pow,Real.sq_sqrt (hp.nonneg x),Real.sq_sqrt (hq.nonneg x)]
      ring
    have h1 (x y : ℝ) : (a*x + 2*b*y)^2 ≤ (a^2+b^2)*(x^2+(2*y)^2) := by
      nlinarith only [sq_nonneg (a*(2*y)-b*x)]
    have h2 := h1 |p x-q x| (Real.sqrt (p x)*Real.sqrt (q x))
    rw [hs,← he,← mul_pow] at h2
    exact le_of_sq_le_sq h2 (mul_nonneg hL (add_nonneg (hp.nonneg x) (hq.nonneg x)))
  have hs := hasSum_le h (((abs_sum hp hq).mul_left a).add ((root_sum hp hq).mul_left (2*b)))
    ((hp.mass.add hq.mass).mul_left L)
  change a * (2*a) + 2*b*b ≤ L*(1+1) at hs
  change a^2+b^2 ≤ 1
  nlinarith [sq_nonneg (L-1)]

theorem discrete_testing (hp : DiscreteLaw p) (hq : DiscreteLaw q)
    {g : X → Vec m} {a b : Vec m} (hp' : uniformRisk p g a B) (hq' : uniformRisk q g b B)
    (ht : totalVar p q ≤ 1/2) : sqDist a b ≤ 8*B := by
  obtain ⟨rp,lp,hp'⟩ := hp'
  obtain ⟨rq,lq,hq'⟩ := hq'
  have h (x) : (p x + q x - |p x - q x|) * sqDist a b ≤
      4*(p x*sqDist (g x) a + q x*sqDist (g x) b) := by
    have h1 := midpoint a b (g x)
    rcases le_total (p x) (q x) with h|h
    · rw [abs_of_nonpos (sub_nonpos.mpr h)]
      nlinarith only [mul_le_mul_of_nonneg_left h1 (hp.nonneg x),
        mul_le_mul_of_nonneg_right h (sqDist_nn (g x) b)]
    · rw [abs_of_nonneg (sub_nonneg.mpr h)]
      nlinarith only [mul_le_mul_of_nonneg_left h1 (hq.nonneg x),
        mul_le_mul_of_nonneg_right h (sqDist_nn (g x) a)]
  have hr := hasSum_le h (((hp.mass.add hq.mass).sub (abs_sum hp hq)).mul_right (sqDist a b))
    ((hp'.add hq').mul_left 4)
  nlinarith only [hr,lp,lq,mul_le_mul_of_nonneg_right ht (sqDist_nn a b)]

end Img.Proofs
