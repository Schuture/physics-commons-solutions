import ImgProofs.ProgramMinimum
import ImgProofs.OptimalBank
import ImgProofs.DarkScore

/-! Scaling of the program and detector distances above unit background.
The comparison uses the same source pair for all z ≥ 1. -/
noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ z : ℝ}

theorem scale_dark_term {a b : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1)
    (hz : 1 ≤ z) :
    z * (√(a+z) - √(b+z))^2 ≤ 8 * (√(a+1) - √(b+1))^2 := by
  have hs (t : ℝ) (ht : 0 ≤ t) :
      (√(a+t) + √(b+t))^2 * (√(a+t) - √(b+t))^2 = (a-b)^2 := by
    rw [← mul_pow,← sq_sub_sq,sq_sqrt (by positivity),sq_sqrt (by positivity)]
    ring
  have hz' : 0 ≤ z := by linarith
  have h1 : z ≤ (√(a+z)+√(b+z))^2 :=
    (show z ≤ (√(a+z))^2 by rw [sq_sqrt (by positivity)]; linarith).trans
      (pow_le_pow_left₀ (sqrt_nonneg _) (le_add_of_nonneg_right (sqrt_nonneg _)) 2)
  have hu : (√(a+1)+√(b+1))^2 ≤ 8 := by
    nlinarith only [sq_nonneg (√(a+1)-√(b+1)),sq_sqrt (show 0 ≤ a+1 by positivity),
      sq_sqrt (show 0 ≤ b+1 by positivity),ha',hb']
  apply (mul_le_mul_of_nonneg_right h1 (sq_nonneg _)).trans
  rw [hs z hz',← hs 1 (by norm_num)]
  exact mul_le_mul_of_nonneg_right hu (sq_nonneg _)

theorem scale_dark_distance {X : Type} [Fintype X] {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (hz : 1 ≤ z) :
    z * darkDistance p q z ≤ 8 * darkDistance p q 1 := by
  have hu {r : X → ℝ} (h : IsLaw r) (x) : r x ≤ 1 :=
    (Finset.single_le_sum (f:=r) (fun y _ => h.nonneg y) (Finset.mem_univ x)).trans_eq h.mass
  simp only [darkDistance,Finset.mul_sum]
  exact Finset.sum_le_sum fun x _ =>
    scale_dark_term (hp.nonneg _) (hu hp x) (hq.nonneg _) (hu hq x) hz

theorem scale_program (hm : 0 < m) (hd : Width δ) (hz : 1 ≤ z) :
    optimum (slitProgram m δ) z ^ 2 ≤ z * optimum (slitProgram m δ) 1 ^ 2 := by
  obtain ⟨K,hK,h⟩ := program_minimum hm hd 1
  let a : (slitProgram m δ).K := ⟨K,hK⟩
  have hlow : BddBelow (Set.range (objective (slitProgram m δ) z)) := by
    refine ⟨0,?_⟩
    rintro _ ⟨x,rfl⟩
    exact le_trans (mul_nonneg (sqrt_nonneg _) (show 0 ≤ opNorm x.val from norm_nonneg _))
      (le_max_right _ _)
  have ht := slitT_pos hm hd 1
  have h1 : 1 ≤ √z := by simpa using sqrt_le_sqrt hz
  have h2 : optimum (slitProgram m δ) z ≤ √z * optimum (slitProgram m δ) 1 := by
    apply (csInf_le hlow (Set.mem_range_self a)).trans
    rw [sqrt_one,one_mul] at h
    apply max_le
    · exact ((le_max_left _ _).trans_eq h).trans (le_mul_of_one_le_left ht.le h1)
    exact mul_le_mul_of_nonneg_left ((le_max_right _ _).trans_eq h) (sqrt_nonneg _)
  simpa only [mul_pow,sq_sqrt (zero_le_one.trans hz)] using
    pow_le_pow_left₀ (slitT_pos hm hd z).le h2 2

end Img.Proofs
