import ImgProofs.Factorial
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {x : ℝ}

theorem bound_from_one (f g : ℝ → ℝ)
    (hd : ∀ t : ℝ, 1 ≤ t → HasDerivAt f (g t) t)
    (hg : ∀ t : ℝ, 1 ≤ t → 0 ≤ g t) (hx : 1 ≤ x) : f 1 ≤ f x := by
  have hm := monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici (𝕜 := ℝ) 1)
    (f := f) (f' := g) (fun t h => (hd t h).continuousAt.continuousWithinAt)
    (fun t h => (hd t (interior_subset h)).hasDerivWithinAt)
    (fun t h => hg t (interior_subset h))
  exact hm (Set.mem_Ici.mpr le_rfl) hx hx

theorem log_trapezoid (hx : 1 ≤ x) :
    2*(x-1)/(x+1) ≤ log x ∧ log x ≤ (x - x⁻¹)/2 := by
  constructor
  · let f (t : ℝ) := log t - 2*(t-1)/(t+1)
    have hd (t : ℝ) (ht : 1 ≤ t) :
        HasDerivAt f ((t-1)^2/(t*(t+1)^2)) t := by
      have hp : 0 < t := by linarith
      have h := hasDerivAt_id' t
      have hi := (hasDerivAt_log hp.ne').sub (((h.sub_const 1).const_mul 2).div
        (h.add_const 1) (by dsimp; linarith))
      convert hi using 1
      field_simp
      ring
    have hb := bound_from_one f _ hd (by
      intro t ht
      have : 0 < t := by linarith
      positivity) hx
    simpa [f,sub_nonneg] using hb
  · let f (t : ℝ) := (t-t⁻¹)/2 - log t
    have hd (t : ℝ) (ht : 1 ≤ t) :
        HasDerivAt f ((t-1)^2/(2*t^2)) t := by
      have hp : 0 < t := by linarith
      have h := hasDerivAt_id' t
      have hi := ((h.sub (h.inv hp.ne')).div_const 2).sub (hasDerivAt_log hp.ne')
      convert hi using 1
      field_simp
      ring
    have hb := bound_from_one f _ hd (fun t _ => by positivity) hx
    simpa [f,sub_nonneg] using hb

theorem log_successor (hx : 0 < x) :
    1 ≤ (x+1/2) * (log (x+1) - log x) ∧
    (x+1/2) * (log (x+1) - log x) ≤ 1 + 1/(4*x) - 1/(4*(x+1)) := by
  obtain ⟨h1,h2⟩ := log_trapezoid ((one_le_div hx).mpr (show x ≤ x+1 by linarith))
  rw [← log_div (by positivity) hx.ne']
  constructor
  · apply le_trans _ (mul_le_mul_of_nonneg_left h1 (by positivity : 0 ≤ x+1/2))
    field_simp
    linarith
  · apply (mul_le_mul_of_nonneg_left h2 (by positivity : 0 ≤ x+1/2)).trans_eq
    field_simp
    ring

theorem factorial_fine (hm : 0 < m) :
    3/4 + 1/(4*(m:ℝ)) ≤ log m.factorial - (m+1/2)*log m + m ∧
    log m.factorial - (m+1/2)*log m + m ≤ 1 := by
  induction m, hm using Nat.le_induction with
  | base => norm_num
  | succ m hm ih =>
    have hs := log_successor (show (0:ℝ) < m by positivity)
    rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ,log_mul (by positivity) (by positivity)]
    constructor <;> linarith [ih.1,ih.2,hs.1,hs.2]

end Img.Proofs
