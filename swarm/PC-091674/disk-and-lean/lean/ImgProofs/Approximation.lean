import ImgProofs.Warp
import ImgProofs.LegendreRow

noncomputable section
namespace Img.Proofs
open Real
variable {q u w : ℝ} {m : ℕ}

theorem weighted_legendre (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1)
    (hw : |w-1| ≤ q^2) (n : ℕ) :
    |w * legendre n (warp q u) - legendre n u| ≤ ((n:ℝ)+1)*q^2 := by
  have hy := warp_unit hq hq' hu
  have h := (legendre_lip hu hy n).trans (mul_le_mul_of_nonneg_left (warp_arc hq hq' hu)
    (Nat.cast_nonneg _))
  have h1 := legendre_abs hy n
  rw [show w * legendre n (warp q u) - legendre n u =
    (w-1)*legendre n (warp q u) + (legendre n (warp q u)-legendre n u) by ring]
  apply (abs_add_le _ _).trans
  rw [abs_mul]
  linarith only [h,mul_le_mul hw h1 (abs_nonneg _) (sq_nonneg _)]

theorem angular_approx (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) (hw : |w-1| ≤ q^2)
    (j : Fin m) :
    |w * poly (legMatrix m) j (warp q u) - poly (legMatrix m) j u| ≤
      sqrt (multiplicity j) * ((m+1:ℝ)*q^2) := by
  have ha := weighted_legendre hq hq' hu hw (j.val+1)
  have h1 : ((j.val+1:ℕ):ℝ) ≤ m := by exact_mod_cast j.isLt
  simp only [poly_legendre,legCoord,Nat.cast_add,Nat.cast_one,mul_left_comm w (sqrt _),
    ← mul_sub,abs_mul,abs_of_nonneg (sqrt_nonneg _),multiplicity]
  refine mul_le_mul_of_nonneg_left (ha.trans ?_) (sqrt_nonneg _)
  exact mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg _)

theorem explicit_approx {Θ : Type} (L : Mixtures Θ) (β : Θ → Vec m)
    (ht : ∀ a j, β a j = L.integral a (legCoord (j.val+1))) (hq : 0 < q) (hq' : q ≤ 1/4) :
    Approximation L β (legMatrix m) q (aperture q) ∧
    Approximation L β (legMatrix m) q (fun _ => 1) := by
  have h (a j) : β a j = L.integral a (poly (legMatrix m) j) := by
    rw [ht, funext (poly_legendre j)]
  have hw : Continuous (aperture q) :=
    (continuous_sinc.comp (show Continuous (fun u => q*u/2) by fun_prop)).pow 2
  exact ⟨⟨hw,h,coeff_legendre,fun _ hu => angular_approx hq hq' hu (aperture_error hq hq' hu)⟩,
    ⟨continuous_const,h,coeff_legendre,fun _ hu => angular_approx hq hq' hu (by simp [sq_nonneg])⟩⟩

end Img.Proofs
