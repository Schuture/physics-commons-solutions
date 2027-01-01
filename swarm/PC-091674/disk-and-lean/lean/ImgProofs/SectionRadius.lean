import ImgProofs.BandCoeff
import ImgProofs.SectionScale
import ImgProofs.Regular
import ImgProofs.Inverse

noncomputable section
namespace Img.Proofs
open Real
variable {m : ℕ} {δ C : ℝ} {G : Square m}

theorem matrix_surj (h : ∀ v, act G v = 0 → v = 0) : Function.Surjective (act G) := by
  have hi : Function.Injective (act G) := by
    intro x y he
    exact sub_eq_zero.mp (h _ (by rw [act_sub,he,sub_self]))
  let T : Vec m →ₗ[ℝ] Vec m :=
    { toFun := act G
      map_add' := by intros; ext; simp [act, dot, mul_add, Finset.sum_add_distrib]
      map_smul' := by intros; ext; simp [act, dot, Finset.mul_sum, mul_left_comm] }
  exact LinearMap.surjective_of_injective (f := T) hi

theorem gram_symm (m : ℕ) (δ : ℝ) (i j : Fin m) : aGram m δ i j = aGram m δ j i := by
  unfold aGram
  simp_rw [mul_comm (bandDeriv (degree i) _) (bandDeriv (degree j) _),
    mul_comm (folded (degree i) _) (folded (degree j) _)]

theorem quad_diff_linear (hs : ∀ i j, G i j = G j i) (x y : Vec m) (c : ℝ) :
    quad G (fun i => x i - c*y i) =
      quad G x - 2*c*dot x (act G y) + c^2 * quad G y := by
  have he : dot y (act G x) = dot x (act G y) := by
    simp only [dot,act,Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by
      rw [hs i j]; ring
  suffices quad G (fun i => x i - c*y i) =
      quad G x - c*dot x (act G y) - c*dot y (act G x) + c^2*quad G y by
    rw [this,he]; ring
  unfold quad
  have he' (i) : ∑ j, G i j * (x j - c*y j) =
      (∑ j, G i j * x j) - c * (∑ j, G i j * y j) := by
    simp only [mul_sub,mul_left_comm _ c,Finset.sum_sub_distrib,Finset.mul_sum]
  simp only [he',act,dot,Finset.mul_sum,← Finset.sum_sub_distrib,← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  refine Finset.sum_congr rfl fun j _ => ?_
  ring

theorem radius_attained (hs : ∀ i j, G i j = G j i) (hn : ∀ x, 0 ≤ quad G x)
    (hz : ∀ x, quad G x = 0 → x = 0) (t : Fin m) :
    ∃ v x : Vec m, act G v = (fun i => if i=t then 1 else 0) ∧
    0 < v t ∧ x t = 1 ∧ quad G x = 1/v t ∧ radius G t ^ 2 = quad G x := by
  have ha : Function.Surjective (act G) := matrix_surj fun x h => hz x (by
    change dot x (act G x) = 0
    simp [h,dot])
  obtain ⟨v,hv⟩ := ha (fun i => if i=t then 1 else 0)
  have hev (u : Vec m) : dot u (act G v) = u t := by simp [hv,dot,mul_ite]
  have hq : quad G v = v t := hev v
  have hp : 0 < v t := by
    rw [← hq]
    apply lt_of_le_of_ne (hn v)
    intro he
    have hv' := congrFun hv t
    simp [hz v he.symm,act,dot] at hv'
  let x : Vec m := fun i => (1/v t) * v i
  have ht : x t = 1 := div_mul_cancel₀ _ hp.ne'
  have he : quad G x = 1/v t := by
    have h := quad_diff_linear hs 0 v (-(1/v t))
    simp only [Pi.zero_apply,neg_mul,zero_sub,neg_neg,hev,neg_sq,hq] at h
    change quad G x = _ at h
    rw [h,show quad G 0 = 0 by simp [quad]]
    field_simp
    ring
  have hm : IsLeast (energies G t) (quad G x) := by
    refine ⟨⟨x,ht,rfl⟩,?_⟩
    rintro y ⟨u,hu,rfl⟩
    have h := hn (fun i => u i - (1/v t)*v i)
    rw [quad_diff_linear hs,hev,hq,hu,show (1/v t)^2 * v t = 1/v t by field_simp] at h
    rw [he]
    linarith
  exact ⟨v,x,hv,hp,ht,he,by rw [radius,hm.csInf_eq,sq_sqrt (hn x)]⟩

theorem band_nonneg (hd : Width δ) (x : Vec m) : 0 ≤ quad (aGram m δ) x :=
  (band_energies hd.1 x).1

theorem band_definite (hd : Width δ) (x : Vec m) (hx : quad (aGram m δ) x = 0) : x = 0 := by
  funext i
  have h := band_coordinate hd.1 x i
  simpa [aNorm,hx] using h

theorem aq_nn (S : CameraSection m δ C) (_hC : 0 < C) (x : Vec m) :
    0 ≤ quad (aGram m δ) x := band_nonneg S.width x

theorem aq_zero (S : CameraSection m δ C) (x : Vec m) (hx : quad (aGram m δ) x = 0) : x = 0 :=
  band_definite S.width x hx

theorem section_span (S : CameraSection m δ C) (hC : 0 < C) :
    Function.Surjective (act S.H) := by
  apply matrix_surj
  intro v hv
  apply aq_zero S
  apply le_antisymm _ (aq_nn S hC _)
  simpa [hv,wEnergy,synthesis] using S.lower v

theorem section_nondegenerate (S : CameraSection m δ C) (hC : 0 < C)
    (v : Vec m) (hv : wEnergy δ (synthesis δ v) = 0) : v = 0 := by
  obtain ⟨x,rfl⟩ := section_span S hC v
  have hz : quad (aGram m δ) x = 0 := le_antisymm (by simpa [hv] using S.lower x) (aq_nn S hC x)
  funext i
  simp [aq_zero S _ hz,act,dot]

theorem top_idx (S : CameraSection m δ C) : 0 < m := Nat.zero_lt_of_lt S.t.isLt

theorem band_coord_le (hd : Width δ) (hc : 24 ≤ C) (x : Vec m) (i : Fin m) :
    |x i| ≤ C * ((gap i:ℝ)+1)^2 / degree i * aNorm δ x := by
  apply (band_coordinate hd.1 x i).trans
  have hn : 0 ≤ aNorm δ x := sqrt_nonneg _
  gcongr

def band_gram (hd : Width δ) (hc : 24 ≤ C) (t : Fin m) (ht : degree t = m) :
    GramData m δ C where
  G := aGram m δ
  t := t
  top := ht
  direct := by
    apply (band_direct hd t).trans
    rw [ht]
    have := hd.1
    have : (12:ℝ) ≤ C := by linarith
    gcongr
  leading x := by
    have hm : 0 < m := Nat.zero_lt_of_lt t.isLt
    have hC : 0 < C := by linarith
    have hcoord := band_coord_le hd hc x t
    rw [gap,ht,Nat.sub_self,Nat.cast_zero,zero_add,one_pow,mul_one,div_mul_eq_mul_div,
      le_div_iff₀ (by positivity)] at hcoord
    have h := pow_le_pow_left₀ (by positivity) hcoord 2
    rw [mul_pow,sq_abs,mul_pow,aNorm,sq_sqrt (band_nonneg hd _)] at h
    rw [mul_pow,mul_comm ((m:ℝ)^2)]
    exact h

theorem band_radius (hd : Width δ) (hc : 24 ≤ C) (t : Fin m) (ht : degree t = m) :
    (band_gram hd hc t ht).r = slitRadius m δ := by
  rw [slitRadius,dite_eq_left (Nat.zero_lt_of_lt t.isLt),GramData.r,band_gram]
  congr 1
  apply Fin.ext
  unfold degree at ht
  simp only
  omega

theorem slit_radius_bounds (hm : 0 < m) (hd : Width δ) :
    0 < slitRadius m δ ∧ m/24 ≤ slitRadius m δ ∧ slitRadius m δ ≤ 24*m/√δ := by
  let t : Fin m := ⟨m-1, by omega⟩
  have ht : degree t = m := by simp [degree,t]; omega
  rw [← band_radius hd (le_refl 24) t ht]
  exact ⟨gram_pos _ (by norm_num) hd,radius_bounds _ (by norm_num) hd⟩

def section_gram (S : CameraSection m δ C) (_hC : 0 < C) : GramData m δ C :=
  band_gram S.width S.size S.t S.top

theorem section_radius (S : CameraSection m δ C) (hC : 0 < C) :
    (section_gram S hC).r = slitRadius m δ := band_radius S.width S.size S.t S.top

theorem last_minimizer (hd : Width δ) (t : Fin m) (htop : degree t = m) :
    ∃ x : Vec m, x t = 1 ∧ aNorm δ x = slitRadius m δ := by
  obtain ⟨v,x,_,_,ht,_,he⟩ :=
    radius_attained (gram_symm m δ) (band_nonneg hd) (band_definite hd) t
  refine ⟨x,ht,?_⟩
  rw [aNorm,← he,sqrt_sq (show 0 ≤ radius (aGram m δ) t from sqrt_nonneg _),← band_radius hd (le_refl 24) t htop]
  rfl

theorem last_coord (hd : Width δ) (t : Fin m) (htop : degree t = m) (x : Vec m) :
    slitRadius m δ * |x t| ≤ aNorm δ x := by
  rw [← band_radius hd (le_refl 24) t htop]
  have hn : 0 ≤ (band_gram hd (le_refl 24) t htop).r := sqrt_nonneg _
  by_cases hx : x t = 0
  · rw [hx,abs_zero,mul_zero]
    exact sqrt_nonneg _
  let z := fun i => (x t)⁻¹ * x i
  have hz : z t = 1 := inv_mul_cancel₀ hx
  have hb : BddBelow (energies (aGram m δ) t) := by
    refine ⟨0,?_⟩
    rintro y ⟨u,_,rfl⟩
    exact band_nonneg hd _
  have he : quad (aGram m δ) z = (x t)⁻¹ ^ 2 * quad (aGram m δ) x := by
    have h := quad_diff_linear (gram_symm m δ) 0 x (- (x t)⁻¹)
    simp only [Pi.zero_apply,neg_mul,zero_sub,neg_neg,neg_sq, show quad (aGram m δ) 0 = 0 by
      simp [quad],dot,zero_mul,Finset.sum_const_zero,mul_zero,sub_zero,zero_add] at h
    exact h
  have h := csInf_le hb (show quad (aGram m δ) z ∈ energies (aGram m δ) t from
    ⟨z,hz,rfl⟩)
  rw [he] at h
  apply le_of_sq_le_sq _ (sqrt_nonneg _)
  rw [mul_pow,sq_abs,sq_sqrt (band_nonneg hd _)]
  change radius (aGram m δ) t ^ 2 * _ ≤ _
  have hl : 0 ≤ sInf (energies (aGram m δ) t) := by
    apply le_csInf ⟨_,gram_unit _ _⟩
    rintro y ⟨u,_,rfl⟩
    exact band_nonneg hd _
  rw [radius,sq_sqrt hl]
  exact (mul_le_mul_of_nonneg_right h (sq_nonneg _)).trans_eq (by field_simp)

end Img.Proofs
