import ImgProofs.ScoreBridge

noncomputable section
namespace Img.Proofs
open Real
variable {z : ℝ}

theorem root_quotient {p q : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q) (hz : 0 < z) :
    (√(p+z)-√(q+z))^2 ≤ (p-q)^2/(p+q+2*z) := by
  have hu := add_nonneg hp hz.le
  have hv := add_nonneg hq hz.le
  have h : p+q+2*z ≤ (√(p+z)+√(q+z))^2 := by
    rw [add_sq,sq_sqrt hu,sq_sqrt hv]
    linarith [mul_nonneg (sqrt_nonneg (p+z)) (sqrt_nonneg (q+z))]
  rw [le_div_iff₀ (by positivity)]
  apply (mul_le_mul_of_nonneg_left h (sq_nonneg _)).trans
  rw [← mul_pow,mul_comm (√(p+z)-_),← sq_sub_sq,sq_sqrt hu,sq_sqrt hv,add_sub_add_right_eq_sub]

theorem dark_score {Y : Type} [Fintype Y] {p q : Y → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (hz : 0 < z) :
    ∃ (g : Y → ℝ) (V : ℝ), (∀ i, |g i| ≤ 1) ∧ 0 ≤ V ∧ darkDistance p q z ≤ V ∧
      V = ev p g - ev q g ∧ ev p (fun i => g i^2) ≤ V ∧ ∀ i, z*g i^2 ≤ V := by
  let d i := p i + q i + 2*z
  let g i := (p i-q i)/d i
  let f i := d i * g i^2
  have hd i : 0 < d i := by unfold d; have := hp.nonneg i; have := hq.nonneg i; positivity
  have hf i : 0 ≤ f i := mul_nonneg (hd _).le (sq_nonneg _)
  have he i : f i = (p i-q i)^2/d i := by
    unfold f g
    have := hd i
    field_simp
  refine ⟨g,∑ i, f i,?_,Finset.sum_nonneg (fun i _ => hf i),?_,?_,?_,?_⟩
  · intro i
    unfold g
    rw [abs_div,abs_of_pos (hd _),div_le_one (hd _),abs_le]
    unfold d
    constructor <;> linarith [hp.nonneg i,hq.nonneg i]
  · exact Finset.sum_le_sum fun i _ => (root_quotient (hp.nonneg i) (hq.nonneg i) hz).trans_eq
      (he i).symm
  · rw [ev,ev,← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [he,← sub_mul]
    unfold g
    ring
  · refine Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right ?_ (sq_nonneg (g i))
    unfold d
    linarith [hq.nonneg i]
  intro i
  apply le_trans _ (Finset.single_le_sum (f:=f) (fun j _ => hf j) (Finset.mem_univ i))
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  unfold d
  linarith [hp.nonneg i,hq.nonneg i]

theorem dark_numeric {V e T R : ℝ} (_ht : 0 < T) (he : 0 ≤ e) (he' : e*T^2 ≤ 10^42)
    (hh : V ≤ 3/4 * R + 4*e) (hd : (T*R)^2 ≤ 4*(4*V+2*e+V)) :
    V*T^2 ≤ 10^43 := by
  rcases le_or_gt V (8*e) with h|h
  · linarith only [mul_le_mul_of_nonneg_right h (sq_nonneg T),he']
  have hv : 0 < V := by linarith
  have hr : V ≤ 2*R := by linarith
  have h1 := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hv.le hr 2) (sq_nonneg T)
  apply le_of_mul_le_mul_left _ hv
  linarith only [h1,hd,h,hv]

end Img.Proofs
