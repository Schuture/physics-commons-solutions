import ImgDefs.Cube
import ImgProofs.Vector
import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
variable {p d : ℕ} {u : Fin p → Vec d}

theorem bit_involution (i : Fin p) : Function.Involutive (flipBit i) := by
  intro x
  funext j
  by_cases h : i = j <;> simp [flipBit,h]

theorem projection_identity (u : Fin p → Vec d) (c : Vec p) (x : Vec d) :
    dot (fun j => ∑ i, u i j * c i) x = ∑ i, dot (u i) x * c i := by
  simp only [dot, Finset.sum_mul]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => mul_right_comm _ _ _

theorem bessel_finite (h : OrthogonalRows u) (x : Vec d) :
    ∑ i, dot (u i) x ^ 2 ≤ lenSq x := by
  let w := fun j => ∑ i, u i j * dot (u i) x
  let R := ∑ i, dot (u i) x ^ 2
  have h1 : dot w x = R := by
    rw [projection_identity u (fun i => dot (u i) x)]
    simp only [R,sq]
  have h2 (i : Fin p) : dot (u i) w = dot (u i) x := by
    have hm : dot (u i) w = dot w (u i) := by simp [dot,mul_comm]
    rw [hm,projection_identity u (fun i => dot (u i) x)]
    simp [h _ _,ite_mul]
  have h3 : lenSq w = R := by
    rw [show lenSq w = dot w w by simp [lenSq,dot,sq],
      projection_identity u (fun i => dot (u i) x)]
    simp only [h2,R,sq]
  have h4 := dot_sq w x
  rw [h1,h3] at h4
  change R ≤ _
  by_contra! hc
  have hr := lt_of_le_of_lt (lenSq_nn _) hc
  nlinarith

variable {X : Type} [Fintype X] {r s : X → ℝ}

theorem risk_bessel (h : OrthogonalRows u) (hr : IsLaw r) (g : X → Vec d) (b : Vec d) :
    ∑ i, projectedLoss r g b (u i) ≤ risk r g b := by
  unfold projectedLoss risk
  rw [← ev_sum r (fun x i => (dot (u i) (g x) - dot (u i) b)^2)]
  apply ev_mono hr
  intro x
  simpa only [dot,mul_sub,Finset.sum_sub_distrib,lenSq,sqDist] using
    bessel_finite h (fun j => g x j - b j)

theorem bit_test (hr : IsLaw r) (hs : IsLaw s) (g : X → Vec d) (a b w : Vec d)
    (ht : tv r s ≤ 1/2) :
    (dot w a - dot w b)^2 ≤ 4*(projectedLoss r g a w + projectedLoss s g b w) := by
  have he := le_cam (m := 1) hr hs (fun x _ => dot w (g x))
    (fun _ => dot w a) (fun _ => dot w b)
  simp [risk,sqDist] at he
  unfold projectedLoss
  nlinarith only [he,mul_le_mul_of_nonneg_right ht (sq_nonneg (dot w a - dot w b))]

variable {Θ : Type} {E : Experiment Θ} {β : Θ → Vec d} {A : Cube p → Θ}

/-- Assouad's test in p orthogonal directions. Squared-error testing
by the midpoint inequality gives 1/18 in place of the 1/36 from signs. -/
theorem assouad (hp : 0 < p) (h : OrthogonalRows u) (hv : E.Valid)
    (gap : ∀ x i, (dot (u i) (β (A x)) - dot (u i) (β (A (flipBit i x))))^2 = 4 / (9*p))
    (near : ∀ x i, tv (E.p (A x)) (E.p (A (flipBit i x))) ≤ 1/2)
    (g : E.X → Vec d) :
    (Fintype.card (Cube p):ℝ)/18 ≤ ∑ x, risk (E.p (A x)) g (β (A x)) := by
  let R := fun (i : Fin p) (x : Cube p) => projectedLoss (E.p (A x)) g (β (A x)) (u i)
  have h1 (i : Fin p) : (Fintype.card (Cube p):ℝ)/(18*p) ≤ ∑ x, R i x := by
    have h2 (x : Cube p) : 4/(9*(p:ℝ)) ≤ 4 * (R i x + R i (flipBit i x)) := by
      rw [← gap x i]
      exact bit_test (hv _) (hv _) g _ _ _ (near x i)
    have h3 := Finset.sum_le_sum (s := Finset.univ) (fun x _ => h2 x)
    have h4 : ∑ x, R i (flipBit i x) = ∑ x, R i x :=
      Equiv.sum_comp (bit_involution i).toPerm (R i)
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← Finset.mul_sum,
      Finset.sum_add_distrib,h4] at h3
    field_simp at h3 ⊢
    linarith only [h3]
  have h5 := Finset.sum_le_sum (s := Finset.univ) (fun i _ => h1 i)
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,Finset.sum_comm] at h5
  rw [show (p:ℝ) * ((Fintype.card (Cube p):ℝ)/(18*p)) = Fintype.card (Cube p)/18 by field_simp] at h5
  exact h5.trans (Finset.sum_le_sum fun x _ => risk_bessel h (hv _) g _)

theorem cube_impossible {τ : ℝ} (hp : 0 < p) (ht : Tolerance τ)
    (h : OrthogonalRows u) (hv : E.Valid)
    (gap : ∀ x i, (dot (u i) (β (A x)) - dot (u i) (β (A (flipBit i x))))^2 = 4 / (9*p))
    (near : ∀ x i, tv (E.p (A x)) (E.p (A (flipBit i x))) ≤ 1/2)
    {g : E.X → Vec d} (hg : worst β E g ≤ ENNReal.ofReal (τ^2)) : False := by
  have h1 := (assouad hp h hv gap near g).trans (Finset.sum_le_sum (fun x _ =>
    (worst_le (sq_nonneg τ)).mp hg (A x)))
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h1
  have hc : 0 < (Fintype.card (Cube p):ℝ) := by exact_mod_cast Fintype.card_pos
  have ht' : τ^2 < 1/18 := by linarith [pow_le_pow_left₀ ht.1.le ht.2 2]
  linarith only [h1,mul_lt_mul_of_pos_left ht' hc]

end Img.Proofs
