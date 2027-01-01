import ImgDefs.Ensemble

noncomputable section
namespace Img.Proofs
open Real
open scoped ComplexConjugate
variable {I J K X U : Type} [Fintype I] [Fintype J] [Fintype K] [Fintype X] [Fintype U]

def pairC (V W : Columns I J) : ℂ := ∑ i, ∑ j, V i j * conj (W i j)

theorem energy_nn (V : Columns I J) : 0 ≤ energy V :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem energy_join (V : Columns I J) (W : Columns I K) :
    energy (joinColumns V W) = energy V + energy W := by
  simp [energy,Fintype.sum_sum_type,joinColumns,Finset.sum_add_distrib]

theorem pairC_self (V : Columns I J) : pairC V V = (energy V:ℂ) := by
  simp [pairC,energy,Complex.mul_conj,Complex.normSq_eq_norm_sq]

theorem energy_diag (V : Columns I J) : ∑ i, densityMatrix V i i = (energy V:ℂ) :=
  pairC_self V

theorem energy_add (V W : Columns I J) :
    energy (V+W) = energy V + 2*(pairC V W).re + energy W := by
  have h (v w : ℂ) : ‖v+w‖^2 = ‖v‖^2+2*(v*conj w).re+‖w‖^2 := by
    simp only [Complex.sq_norm,Complex.normSq_apply,Complex.add_re,Complex.add_im,
      Complex.mul_re,Complex.conj_re,Complex.conj_im]
    ring
  simp only [energy,Pi.add_apply,h,Finset.sum_add_distrib,← Finset.mul_sum,
    pairC,Complex.re_sum]

omit [Fintype I] in
theorem tensor_gram (V : Columns I J) (n : ℕ) (i k : Fin n → I) :
    densityMatrix (tensorColumns n V) i k = ∏ t, densityMatrix V (i t) (k t) := by
  simp only [densityMatrix,tensorColumns,map_prod,← Finset.prod_mul_distrib]
  rw [Fintype.prod_sum (κ:=fun _ : Fin n => J)]

theorem pairC_tensor (V W : Columns I J) (n : ℕ) :
    pairC (tensorColumns n V) (tensorColumns n W) = pairC V W ^ n := by
  have h (i : Fin n → I) : (∑ j, tensorColumns n V i j * conj (tensorColumns n W i j)) =
      ∏ t, ∑ j, V (i t) j * conj (W (i t) j) := by
    simp only [tensorColumns,map_prod,← Finset.prod_mul_distrib]
    rw [Fintype.prod_sum (κ:=fun _ : Fin n => J)]
  simp only [pairC,h]
  have he := Fintype.prod_sum (κ:=fun _ : Fin n => I)
    (fun (_ : Fin n) i => ∑ j, V i j * conj (W i j))
  simpa using he.symm

theorem energy_tensor (V : Columns I J) (n : ℕ) :
    energy (tensorColumns n V) = energy V ^ n := by
  apply Complex.ofReal_injective
  rw [← pairC_self,pairC_tensor,pairC_self,Complex.ofReal_pow]

theorem pairC_cs (V W : Columns I J) : ‖pairC V W‖ ≤ √(energy V) * √(energy W) := by
  have he := energy_nn V
  have hf := energy_nn W
  rw [pairC]
  apply (norm_sum_le _ _).trans
  apply (Finset.sum_le_sum fun i _ => norm_sum_le _ _).trans
  simp only [norm_mul,RCLike.norm_conj]
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,sq_sqrt he,sq_sqrt hf,energy,energy]
  simp only [← Fintype.sum_prod_type']
  exact Finset.sum_mul_sq_le_sq_mul_sq _ _ _

theorem pass_pair [DecidableEq I] {D : Device I X U} (h : IsDevice D) (V W : Columns I J) :
    ∑ x, pairC (acted D V x) (acted D W x) = pairC V W := by
  have hx (i k : I) (j : J) :
      ∑ x, ∑ u, D x u i * V i j * (conj (D x u k) * conj (W k j)) =
        if i=k then V i j * conj (W k j) else 0 := by
    simp_rw [show ∀ x u, D x u i * V i j * (conj (D x u k) * conj (W k j)) =
      D x u i * conj (D x u k) * (V i j * conj (W k j)) by intros; ring]
    simp only [← Finset.sum_mul,h i k,ite_mul,one_mul,zero_mul]
  let f (j : J) (i k : I) (x : X) (u : U) :=
    D x u i * V i j * (conj (D x u k) * conj (W k j))
  have he (j : J) : (∑ x, ∑ u, ∑ i, ∑ k, f j i k x u) = ∑ i, V i j * conj (W i j) := by
    simp_rw [Finset.sum_comm (γ:=U) (α:=I)]
    simp_rw [Finset.sum_comm (γ:=X) (α:=I)]
    simp only [f,hx,Finset.sum_ite_eq,Finset.mem_univ,ite_true]
  simp only [pairC,acted,map_sum,map_mul,Finset.sum_mul]
  simp only [Finset.mul_sum]
  simp_rw [Finset.sum_comm (γ:=U) (α:=J)]
  rw [Finset.sum_comm,Finset.sum_comm (γ:=I)]
  exact Finset.sum_congr rfl fun j _ => he j

end Img.Proofs
