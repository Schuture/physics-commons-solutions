import ImgProofs.Poisson
import ImgProofs.Discrete
import ImgProofs.Leakage

noncomputable section
namespace Img.Proofs
open CounterTree
variable {T : CounterTree} {B : ℝ}

theorem adaptive_affinity (h : T.Budget B) :
    DiscreteLaw T.left ∧ DiscreteLaw T.right ∧
    Real.exp (-B/2) ≤ affinity T.left T.right ∧
    totalVar T.left T.right ^ 2 ≤ 1 - Real.exp (-B) := by
  have hl : DiscreteLaw T.left := path_law h (fun _ _ x _ => x)
  have hr : DiscreteLaw T.right := path_law h (fun _ _ _ x => x)
  have hc : DiscreteLaw T.tiltPath := path_law h (fun _ _ _ _ => by positivity)
  have ha := hasSum_le (path_root h) (hc.mass.mul_left (Real.exp (-B/2))) (root_sum hl hr)
  rw [mul_one] at ha
  refine ⟨hl,hr,ha,?_⟩
  have hu := pow_le_pow_left₀ (Real.exp_pos _).le ha 2
  rw [sq, ← Real.exp_add, show -B/2 + -B/2 = -B by ring] at hu
  linarith [disc_fidelity hl hr]

theorem adaptive_necessary {m : ℕ} {a b : Vec m} {τ : ℝ} {g : T.Hist → Vec m}
    (h : T.Budget B) (hs : 8*τ^2 < sqDist a b)
    (hl : uniformRisk T.left g a (τ^2)) (hr : uniformRisk T.right g b (τ^2)) :
    1/4 < B := by
  obtain ⟨hp,hq,_,ht⟩ := adaptive_affinity h
  have hl' : 1/2 < totalVar T.left T.right := by
    by_contra! hc
    exact hs.not_ge (discrete_testing hp hq hl hr hc)
  nlinarith [Real.add_one_le_exp (-B)]

/-- Cost debited by a single simultaneous array of ports. -/
theorem poisson_array {X : Type} [Fintype X] (p q : X → ℝ) {N : ℝ} (hN : 0 ≤ N) (z : ℝ) :
    ∑ x, (Real.sqrt (N*(p x+z)) - Real.sqrt (N*(q x+z)))^2 =
    N * darkDistance p q z := by
  simp only [Real.sqrt_mul hN, ← mul_sub, mul_pow, Real.sq_sqrt hN, ← Finset.mul_sum,
    darkDistance]

end Img.Proofs
