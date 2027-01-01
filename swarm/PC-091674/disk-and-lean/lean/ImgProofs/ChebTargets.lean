import ImgDefs.PhysicalPorts
import ImgProofs.Chebyshev
import ImgProofs.Vector
import ImgProofs.Objects

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ}

theorem theta_abs (i j : Fin m) : |thetaT m j i| ≤ 3 := by
  unfold thetaT
  rw [abs_of_nonneg (chebCoeff_nn _ _)]
  apply (chebCoeff_size _ _).trans
  linarith [show √2 ≤ (3:ℝ)/2 from sqrt_le_iff.mpr ⟨by norm_num,by norm_num⟩]

theorem theta_lower {i j : Fin m} (h : j < i) : thetaT m j i = 0 :=
  chebCoeff_vanish (Nat.succ_lt_succ h)

theorem theta_column (i : Fin m) :
    len (fun j => thetaT m j i) ≤ 3 * ((gap i:ℝ)+1) := by
  apply (len_le_abs _).trans
  let F (j : ℕ) := |chebCoeff (j+1) (degree i)|
  change ∑ j : Fin m, F j ≤ _
  rw [Fin.sum_univ_eq_sum_range F]
  have hi := Nat.le_of_lt i.isLt
  have h : (∑ j ∈ Finset.range m, F j) =
      (∑ j ∈ Finset.range i.val, F j) + ∑ j ∈ Finset.range (m-i.val), F (i.val+j) := by
    rw [← Finset.sum_range_add,Nat.add_sub_of_le hi]
  rw [h, Finset.sum_eq_zero (s:=Finset.range i.val) (f:=F) (by
    intro j hj
    unfold F
    rw [chebCoeff_vanish (show j+1 < degree i from
      Nat.succ_lt_succ (Finset.mem_range.mp hj)),abs_zero]),zero_add]
  apply le_trans (b:=∑ _j ∈ Finset.range (m-i.val), (3:ℝ))
  · refine Finset.sum_le_sum fun j hj => ?_
    have h' := Finset.mem_range.mp hj
    exact theta_abs i (⟨i.val+j,by omega⟩ : Fin m)
  rw [Finset.sum_const,Finset.card_range,nsmul_eq_mul,
    show m-i.val = gap i+1 by unfold gap degree; omega]
  push_cast
  exact (mul_comm _ _).le

theorem target_chebT (m : ℕ) (a : Source) :
    slitBeta m a = combine (fun i j => thetaT m j i) (thetaOffset m) (tMoment m a) := by
  have := allObjects.prob a
  funext j
  let n := degree j
  have hi (u : Point) : legCoord n u.val =
      ∑ i ∈ Finset.range (m+1), chebCoeff n i * chebT i u.val :=
    cheb_conversion j.isLt (point_abs u)
  change (∫ u, legCoord n u.val ∂allObjects.μ a) = _
  simp only [hi]
  rw [integral_finsetSum (f:=fun i (u : Point) => chebCoeff n i * chebT i u.val) _
    (fun i _ => on_points (f:=fun u => chebCoeff n i * chebT i u.val)
      (continuous_const.mul ((cheb_cont i).comp continuous_subtype_val))),
    Finset.sum_range_succ',← Fin.sum_univ_eq_sum_range
      (fun i => ∫ u, chebCoeff n (i+1) * chebT (i+1) u.val ∂allObjects.μ a) m,add_comm]
  simp only [cheb_zero,mul_one,integral_const,probReal_univ,one_smul,integral_const_mul]
  rfl

theorem chebC_pos_degree (i : Fin m) : chebC (degree i) = fun u => √2 * chebT (degree i) u := by
  funext u
  simp [chebC,degree]

theorem target_chebC (m : ℕ) (a : Source) (j : Fin m) :
    slitBeta m a j = thetaOffset m j + dot (thetaC m j) (cMoment m a) := by
  rw [target_chebT,combine,dot]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [cMoment,chebC_pos_degree,object_mul,thetaC,tMoment]
  field_simp

end Img.Proofs
