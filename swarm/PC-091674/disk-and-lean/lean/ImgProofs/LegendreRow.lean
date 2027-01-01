import ImgDefs.Legendre
import ImgProofs.Polynomial

noncomputable section
namespace Img.Proofs
variable {m j : ℕ}

theorem shift_eval (v : ℕ → ℝ) (m : ℕ) (x : ℝ) :
    (∑ i ∈ Finset.range (m+1), shiftRow v i * x^i) =
      x * ∑ i ∈ Finset.range m, v i*x^i := by
  rw [Finset.sum_range_succ', Finset.mul_sum]
  simp only [shiftRow,zero_mul,add_zero]
  exact Finset.sum_congr rfl fun i _ => by rw [pow_succ]; ring

theorem shift_norm (v : ℕ → ℝ) (m : ℕ) :
    ∑ i ∈ Finset.range (m+1), |shiftRow v i| = ∑ i ∈ Finset.range m, |v i| := by
  rw [Finset.sum_range_succ']
  simp [shiftRow]

theorem row_eval (hj : j ≤ m) (x : ℝ) :
    ∑ i ∈ Finset.range (m+1), legRow j i * x^i = legendre j x := by
  induction j using Nat.twoStepInduction generalizing m with
  | zero => simp [legRow,legendre,ite_mul]
  | one =>
    simp [legRow,legendre,ite_mul,show 1 < m+1 by omega]
  | more n h0 h1 =>
    have hx := h0 (m:=m) (by omega)
    have hy : ∑ i ∈ Finset.range m, legRow (n+1) i * x^i = legendre (n+1) x := by
      simpa only [Nat.sub_add_cancel (by omega : 1 ≤ m)] using h1 (m:=m-1) (by omega)
    have he (i) : legRow (n+2) i * x^i =
        ((2*(n:ℝ)+3) * (shiftRow (legRow (n+1)) i * x^i) -
        (n+1) * (legRow n i * x^i))*((n:ℝ)+2)⁻¹ := by
      rw [legRow]
      ring
    simp only [he,← Finset.sum_mul,Finset.sum_sub_distrib,← Finset.mul_sum]
    rw [shift_eval,hx,hy,legendre]
    simp only [div_eq_mul_inv]

theorem row_bound (hj : j ≤ m) :
    ∑ i ∈ Finset.range (m+1), |legRow j i| ≤ (4:ℝ)^j := by
  induction j using Nat.twoStepInduction generalizing m with
  | zero => simp [legRow,apply_ite abs]
  | one =>
    norm_num [legRow,apply_ite abs,show 1 < m+1 by omega]
  | more n h0 h1 =>
    let a := 2*(n:ℝ)+3
    let b := (n:ℝ)+1
    let c := (n:ℝ)+2
    have ha : 0 < a := by unfold a; positivity
    have hb : 0 < b := by unfold b; positivity
    have hc : 0 < c := by unfold c; positivity
    have hx := h0 (m:=m) (by omega)
    have hy : ∑ i ∈ Finset.range m, |legRow (n+1) i| ≤ (4:ℝ)^(n+1) := by
      simpa only [Nat.sub_add_cancel (by omega : 1 ≤ m)] using h1 (m:=m-1) (by omega)
    have ht (i : ℕ) : c*|legRow (n+2) i| ≤ a*|shiftRow (legRow (n+1)) i| + b*|legRow n i| := by
      change c*|(a*shiftRow _ i - b*legRow n i)/c| ≤ _
      rw [abs_div,abs_of_pos hc,mul_div_cancel₀ _ hc.ne']
      simpa only [abs_mul,abs_of_pos ha,abs_of_pos hb] using
        abs_sub (a*shiftRow (legRow (n+1)) i) (b*legRow n i)
    apply le_of_mul_le_mul_left _ hc
    rw [Finset.mul_sum]
    apply (Finset.sum_le_sum fun i _ => ht i).trans
    rw [Finset.sum_add_distrib,← Finset.mul_sum,← Finset.mul_sum,shift_norm]
    apply (add_le_add (mul_le_mul_of_nonneg_left hy ha.le) (mul_le_mul_of_nonneg_left hx hb.le)).trans
    rw [pow_succ (4:ℝ) (n+1), pow_succ (4:ℝ) n]
    unfold a b c
    nlinarith only [show 0 ≤ (4:ℝ)^n by positivity,
      show 0 ≤ (n:ℝ)*4^n by positivity]

theorem poly_legendre (i : Fin m) (x : ℝ) :
    poly (legMatrix m) i x = legCoord (i.val+1) x := by
  unfold poly legMatrix legCoord
  simp only [mul_assoc,← Finset.mul_sum]
  rw [Fin.sum_univ_eq_sum_range (fun j => legRow (i.val+1) j * x^j),row_eval i.isLt]
  simp [multiplicity]

theorem coeff_legendre (i : Fin m) :
    ∑ j, |legMatrix m i j| ≤ Real.sqrt (multiplicity i) * 4^(i.val+1) := by
  simp only [legMatrix,abs_mul,abs_of_nonneg (Real.sqrt_nonneg _),← Finset.mul_sum]
  rw [Fin.sum_univ_eq_sum_range (fun j => |legRow (i.val+1) j|)]
  exact mul_le_mul_of_nonneg_left (row_bound i.isLt) (Real.sqrt_nonneg _)

end Img.Proofs
