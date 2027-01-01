import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
variable {X : Type} [Fintype X] {p q : X → ℝ}

/-- A purely classical instance of the purified-state inequality. -/
theorem affinity (hp : IsLaw p) (hq : IsLaw q) :
    tv p q ^ 2 ≤ 1 - (∑ i, Real.sqrt (p i * q i))^2 := by
  let u (i : X) := Real.sqrt (p i)
  let v (i : X) := Real.sqrt (q i)
  have up (i : X) : u i ^ 2 = p i := Real.sq_sqrt (hp.nonneg i)
  have vq (i : X) : v i ^ 2 = q i := Real.sq_sqrt (hq.nonneg i)
  have ha (i : X) : |u i - v i| * (u i + v i) = |p i - q i| := by
    rw [← abs_of_nonneg (show 0 ≤ u i + v i from add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)),
      ← abs_mul, mul_comm (u i - v i), ← sq_sub_sq, up, vq]
  have h := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    (fun i => |u i - v i|) (fun i => u i + v i)
  have hr (i : X) : Real.sqrt (p i * q i) = u i * v i := Real.sqrt_mul (hp.nonneg i) _
  simp only [ha, sq_abs, sub_sq, add_sq, up, vq, mul_assoc, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, ← Finset.mul_sum, hp.mass, hq.mass] at h
  simp only [tv, hr]
  linarith

theorem affinity_tensor (hp : IsLaw p) (hq : IsLaw q) (n : ℕ) :
    tv (tensor p n) (tensor q n) ^ 2 ≤ 1 - ((∑ i, Real.sqrt (p i * q i))^2)^n := by
  apply (affinity (tensor_law hp n) (tensor_law hq n)).trans_eq
  rw [← pow_mul, Nat.mul_comm, pow_mul, ← tensor_sum (fun i => Real.sqrt (p i * q i)) n]
  have ht (x : Fin n → X) : Real.sqrt (tensor p n x * tensor q n x) =
      tensor (fun i => Real.sqrt (p i * q i)) n x := by
    symm
    rw [← Real.sqrt_sq (by unfold tensor; exact Finset.prod_nonneg fun i _ => Real.sqrt_nonneg _ :
      0 ≤ tensor (fun i => Real.sqrt (p i * q i)) n x)]
    congr 1
    rw [tensor, ← Finset.prod_pow]
    simp only [Real.sq_sqrt (mul_nonneg (hp.nonneg _) (hq.nonneg _)), Finset.prod_mul_distrib]
    rfl
  simp only [ht]

end Img.Proofs
