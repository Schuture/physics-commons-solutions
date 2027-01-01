import ImgProofs.Incident

noncomputable section
namespace Img.Proofs
open Real
variable {P Q R S : Incident} {d e a b : ℝ} {X : Type} [Fintype X]

theorem root_super {x y u v : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    √x * √u + √y * √v ≤ √(x+y) * √(u+v) := by
  apply le_of_sq_le_sq _ (by positivity)
  have h := sq_nonneg (√x * √v - √y * √u)
  rw [sub_sq,mul_pow,mul_pow,sq_sqrt hx,sq_sqrt hy,sq_sqrt hu,sq_sqrt hv] at h
  rw [add_sq,mul_pow,mul_pow,mul_pow,sq_sqrt hx,sq_sqrt hy,sq_sqrt hu,sq_sqrt hv,
    sq_sqrt (add_nonneg hx hy),sq_sqrt (add_nonneg hu hv)]
  linarith only [h]

theorem paired_add (h : Paired P Q a) (h' : Paired R S b) :
    Paired (P+R) (Q+S) (a+b) := by
  obtain ⟨⟨_,hp⟩,⟨_,hq⟩,h⟩ := h
  obtain ⟨⟨_,hr⟩,⟨_,hs⟩,h'⟩ := h'
  refine ⟨⟨_,mass_add hp hr⟩,⟨_,mass_add hq hs⟩,?_⟩
  intro Y _ F G hF hG r hu
  rw [mul_add]
  apply (abs_add_le _ _).trans ((add_le_add (h F G hF hG r hu) (h' F G hF hG r hu)).trans _)
  rw [finiteAffinity,finiteAffinity,← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun x _ => ?_
  rw [affine_add hF hp hr,affine_add hG hq hs]
  exact root_super (affine_positive hF hp _) (affine_positive hF hr _)
    (affine_positive hG hq _) (affine_positive hG hs _)

theorem paired_scale (hd : 0 ≤ d) (he : 0 ≤ e) (h : Paired P Q a) :
    Paired (d • P) (e • Q) (√d * √e * a) := by
  obtain ⟨⟨_,hp⟩,⟨_,hq⟩,h⟩ := h
  refine ⟨⟨_,mass_smul hd hp⟩,⟨_,mass_smul he hq⟩,?_⟩
  intro Y _ F G hF hG r hu
  rw [mul_left_comm r,abs_mul,abs_of_nonneg (by positivity : 0 ≤ √d * √e)]
  apply (mul_le_mul_of_nonneg_left (h F G hF hG r hu) (by positivity : 0 ≤ √d * √e)).trans
  rw [finiteAffinity,Finset.mul_sum]
  refine Finset.sum_le_sum fun x _ => le_of_eq ?_
  rw [affine_smul hF hd hp,affine_smul hG he hq,sqrt_mul hd,sqrt_mul he]
  ring

theorem paired_smul (hd : 0 ≤ d) (h : Paired P Q a) :
    Paired (d • P) (d • Q) (d * a) := by
  simpa only [mul_self_sqrt hd] using paired_scale hd hd h

theorem paired_sum {I : Type} [Fintype I] {p q : I → Incident} {c : I → ℝ}
    (h : ∀ i, Paired (p i) (q i) (c i)) : Paired (∑ i, p i) (∑ i, q i) (∑ i, c i) := by
  classical
  induction (Finset.univ : Finset I) using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    apply paired_common
    simpa using mass_smul (le_refl (0:ℝ)) mass_vacuum
  | @insert i s hi ih =>
    simp only [Finset.sum_insert hi]
    exact paired_add (h i) ih

end Img.Proofs
