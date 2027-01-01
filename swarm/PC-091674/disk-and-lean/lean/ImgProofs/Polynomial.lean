import ImgProofs.Objects
import ImgDefs.Explicit
import ImgProofs.Moments

noncomputable section
namespace Img.Proofs
variable {X Θ : Type} {m : ℕ} {τ δ q M : ℝ}
  {A : Coeffs m} {β : Θ → Vec m} {L : Mixtures Θ} {w : ℝ → ℝ}

theorem mult_sum (m : ℕ) : (∑ j : Fin m, multiplicity j) = (m:ℝ)*(m+2) := by
  unfold multiplicity
  rw [Fin.sum_univ_eq_sum_range (fun j => 2 * ((j:ℝ) + 1) + 1)]
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, ih]
    push_cast
    ring

theorem mult_nn (j : Fin m) : 0 ≤ multiplicity j := by unfold multiplicity; positivity

theorem coeff_sq (H : Approximation L β A q w) (j : Fin m) :
    (∑ i, |A j i|)^2 ≤ multiplicity j * 16^m := by
  calc
    _ ≤ (Real.sqrt (multiplicity j) * 4^((j:ℕ)+1))^2 :=
      pow_le_pow_left₀ (Finset.sum_nonneg fun _ _ => abs_nonneg _) (H.coeffBound j) _
    _ = multiplicity j * 16^((j:ℕ)+1) := by
      rw [mul_pow, Real.sq_sqrt (mult_nn j), ← pow_mul, Nat.mul_comm, pow_mul]
      norm_num
    _ ≤ _ := mul_le_mul_of_nonneg_left (pow_le_pow_right₀ (by norm_num) j.isLt) (mult_nn _)

theorem warp_continuous (q : ℝ) : Continuous (warp q) := by unfold warp; fun_prop

theorem poly_continuous (A : Coeffs m) (j : Fin m) : Continuous (poly A j) := by
  unfold poly
  fun_prop

theorem moments_to_poly (L : Mixtures Θ) (a : Θ) (A : Coeffs m) (q : ℝ)
    (w : ℝ → ℝ) (j : Fin m) (hw : Continuous w) :
    (∑ i, A j i * L.integral a (fun u => w u * warp q u ^ (i:ℕ))) =
      L.integral a (fun u => w u * poly A j (warp q u)) := by
  have hc := warp_continuous q
  simp only [poly, Finset.mul_sum,mul_left_comm (w _) (A j _)]
  rw [object_sum L a Finset.univ
    (fun (i : Fin (m+1)) u => A j i * (w u * warp q u ^ (i:ℕ))) (by intro i; fun_prop)]
  simp only [object_mul]

theorem angle_bias (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    (m:ℝ)*(m+2)*(((m:ℝ)+1)*angle δ τ m ^ 2)^2 ≤ (τ/4)^2 := by
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have ht' := ht.1
  have hd' := hd.1
  have hz : 0 < (m:ℝ) := by positivity
  calc
    _ ≤ ((2*(m:ℝ))*((m:ℝ)+1)*angle δ τ m^2)^2 := by
      rw [mul_assoc (2*(m:ℝ)), mul_pow (2*(m:ℝ))]
      exact mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg _)
    _ ≤ (4*(m:ℝ)^2 * angle δ τ m^2)^2 :=
      pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg _)) _
    _ = (4*τ*δ^2)^2 := by
      rw [angle, stepH, mul_pow _ δ, div_pow, Real.sq_sqrt ht'.le]
      field_simp
    _ ≤ _ := by
      have hd2 := pow_le_pow_left₀ hd'.le hd.2 2
      apply pow_le_pow_left₀ (by positivity)
      nlinarith

theorem approx_bias (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : Approximation L β A (angle δ τ m) w)
    (a : Θ) (b : Vec m) (hb : ∀ j, b j =
      ∑ i, A j i * L.integral a (fun u => w u * warp (angle δ τ m) u ^ (i:ℕ))) :
    sqDist b (β a) ≤ (τ/4)^2 := by
  refine le_trans ?_ (angle_bias hm hd ht)
  rw [← mult_sum, Finset.sum_mul]
  refine Finset.sum_le_sum fun j _ => ?_
  rw [hb, moments_to_poly L a A _ w j H.weight, H.target, ← sq_abs]
  have ha := object_diff L a
    (H.weight.mul ((poly_continuous A j).comp (warp_continuous (angle δ τ m))))
    (poly_continuous A j) (fun u hu => H.angular u hu j)
  exact (pow_le_pow_left₀ (abs_nonneg _) ha 2).trans_eq
    (by rw [mul_pow, Real.sq_sqrt (mult_nn j)])

variable [Fintype X] {p : Θ → Fin (m+1) → X → ℝ} {Y : Fin (m+1) → X → ℝ}

theorem random_ev (p : Θ → Fin (m+1) → X → ℝ) (a : Θ) (f : Fin (m+1) × X → ℝ) :
    ev ((randomized p).p a) f =
      ∑ i, (m+1:ℝ)⁻¹ * ev (p a i) (fun x => f (i,x)) := by
  simp only [ev, randomized, Fintype.sum_prod_type, Nat.cast_add, Nat.cast_one,
    Finset.mul_sum, mul_assoc]

theorem random_law (hp : ∀ a i, IsLaw (p a i)) : (randomized p).Valid := by
  intro a
  constructor
  · intro z
    exact mul_nonneg (by positivity : 0 ≤ (↑(m+1):ℝ)⁻¹) ((hp a z.1).nonneg _)
  · have h := random_ev p a (fun _ => 1)
    simp only [ev_const (hp a _), mul_one, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, nsmul_eq_mul, Nat.cast_add, Nat.cast_one,
      mul_inv_cancel₀ (by positivity : (m:ℝ)+1 ≠ 0)] at h
    simpa only [ev, mul_one, randomized, Nat.cast_add, Nat.cast_one] using h

theorem random_mean (A : Coeffs m) (Y : Fin (m+1) → X → ℝ) (a : Θ) (j : Fin m) :
    mean ((randomized p).p a) (randomValue A Y) j =
      ∑ i, A j i * ev (p a i) (Y i) := by
  rw [mean, random_ev]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [randomValue, ev_mul, inv_mul_cancel_left₀ (by positivity : (m:ℝ)+1 ≠ 0)]

theorem random_moment (a : Θ) (A : Coeffs m) (Y : Fin (m+1) → X → ℝ) (j : Fin m) :
    ev ((randomized p).p a) (fun z => randomValue A Y z j ^ 2) =
      ∑ i, (m+1:ℝ) * (A j i)^2 * ev (p a i) (fun x => Y i x^2) := by
  rw [random_ev]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [randomValue, mul_pow, ev_mul]
  field_simp

theorem random_variance (H : Approximation L β A q w)
    (hp : ∀ a i, IsLaw (p a i)) (a : Θ) (hM : 0 ≤ M)
    (hY : ∀ i, ev (p a i) (fun x => Y i x ^ 2) ≤ M) :
    variance ((randomized p).p a) (randomValue A Y) ≤ varianceFactor m * M := by
  let v (j : Fin m) := (m+1:ℝ) * (multiplicity j * 16^m) * M
  refine (var_le_raw (random_law hp a) _ v ?_).trans_eq ?_
  · intro j
    rw [random_moment]
    calc
      _ ≤ ∑ i, (m+1:ℝ) * (A j i)^2 * M := Finset.sum_le_sum fun i _ =>
        mul_le_mul_of_nonneg_left (hY i) (by positivity)
      _ ≤ _ := by
        rw [← Finset.sum_mul, ← Finset.mul_sum]
        exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
          ((sum_sq_abs _ (A j)).trans (coeff_sq H j)) (by positivity)) hM
  · unfold v varianceFactor
    rw [← Finset.sum_mul, ← Finset.mul_sum, ← Finset.sum_mul, mult_sum]
    ring

theorem deterministic_variance (H : Approximation L β A q w)
    {P : X → ℝ} (hp : IsLaw P) (Y : Fin (m+1) → X → ℝ) (hM : 0 ≤ M)
    (hY : ∀ i, ev P (fun x => Y i x ^ 2) ≤ M) :
    variance P (fun x j => ∑ i, A j i * Y i x) ≤ varianceFactor m * M := by
  let v (j : Fin m) := multiplicity j * 16^m * M
  refine (var_le_raw hp _ v ?_).trans ?_
  · intro j
    exact (ev_linear_sq hp (A j) Y hY).trans (mul_le_mul_of_nonneg_right (coeff_sq H j) hM)
  · unfold v varianceFactor
    rw [← Finset.sum_mul, ← Finset.sum_mul, mult_sum]
    calc
      _ ≤ (m+1:ℝ) * ((m:ℝ)*(m+2)*16^m * M) :=
        le_mul_of_one_le_left (by positivity) (by simp)
      _ = _ := by ring

end Img.Proofs
