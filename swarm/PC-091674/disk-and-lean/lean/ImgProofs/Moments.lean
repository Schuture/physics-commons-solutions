import ImgProofs.Average

noncomputable section
namespace Img.Proofs
variable {X J : Type} [Fintype X] {p : X → ℝ} {m : ℕ}

theorem ev_finsum (p : X → ℝ) (s : Finset J) (f : X → J → ℝ) :
    ev p (fun x => ∑ i ∈ s, f x i) = ∑ i ∈ s, ev p (fun x => f x i) := by
  simp only [ev, Finset.mul_sum]
  rw [Finset.sum_comm]

theorem ev_div (p : X → ℝ) (c : ℝ) (f : X → ℝ) :
    ev p (fun x => f x / c) = ev p f / c := by
  simp only [ev, div_eq_mul_inv, ← mul_assoc, Finset.sum_mul]

theorem ev_abs (hp : IsLaw p) {f : X → ℝ} {c : ℝ} (h : ∀ i, |f i| ≤ c) :
    |ev p f| ≤ c := by
  rw [abs_le]
  exact ⟨(ev_const hp (-c)).symm.le.trans (ev_mono hp fun i => (abs_le.mp (h i)).1),
    ev_bound hp fun i => (abs_le.mp (h i)).2⟩

theorem sum_sq_le_l1_sq (s : Finset J) (f : J → ℝ) (hn : ∀ i, 0 ≤ f i) :
    ∑ i ∈ s, f i ^ 2 ≤ (∑ i ∈ s, f i)^2 := by
  rw [sq, Finset.sum_mul]
  exact Finset.sum_le_sum fun i hi =>
    (sq (f i)).le.trans (mul_le_mul_of_nonneg_left
      (Finset.single_le_sum (f := f) (fun j _ => hn j) hi) (hn i))

theorem sum_sq_abs (s : Finset J) (f : J → ℝ) :
    ∑ i ∈ s, f i^2 ≤ (∑ i ∈ s, |f i|)^2 := by
  simpa only [sq_abs] using sum_sq_le_l1_sq s (fun i => |f i|) (fun i => abs_nonneg _)

theorem sq_sum [Fintype J] (f : J → ℝ) : (∑ i, f i)^2 ≤ Fintype.card J * ∑ i, f i^2 := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun _ => (1:ℝ)) f

/-- No independence between components is needed. -/
theorem ev_linear_sq [Fintype J] (hp : IsLaw p) (A : J → ℝ) (Y : J → X → ℝ)
    {M : ℝ} (hY : ∀ i, ev p (fun x => Y i x ^ 2) ≤ M) :
    ev p (fun x => (∑ i, A i * Y i x)^2) ≤ (∑ i, |A i|)^2 * M := by
  have cross (i j : J) : ev p (fun x => A i * Y i x * (A j * Y j x)) ≤ |A i| * |A j| * M := by
    calc
      _ ≤ ev p (fun x => (|A i| * |A j| / 2) * (Y i x ^ 2 + Y j x ^ 2)) := by
        refine ev_mono hp fun x => ?_
        apply (le_abs_self _).trans
        rw [abs_mul, abs_mul, abs_mul]
        have h : 2 * |Y i x| * |Y j x| ≤ Y i x^2 + Y j x^2 := by
          nlinarith [sq_nonneg (|Y i x| - |Y j x|), sq_abs (Y i x), sq_abs (Y j x)]
        nlinarith only [mul_le_mul_of_nonneg_left h (mul_nonneg (abs_nonneg (A i))
          (abs_nonneg (A j)))]
      _ ≤ _ := by
        rw [ev_mul, ev_add]
        nlinarith only [mul_le_mul_of_nonneg_left (add_le_add (hY i) (hY j))
          (mul_nonneg (abs_nonneg (A i)) (abs_nonneg (A j)))]
  simp only [sq, Finset.sum_mul, Finset.mul_sum, ev_sum]
  exact Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => cross j i

theorem var_le_coords (hp : IsLaw p) (f : X → Vec m) (b v : Vec m)
    (h : ∀ j, ev p (fun x => (f x j - b j)^2) ≤ v j) :
    variance p f ≤ ∑ j, v j := by
  apply (var_le hp f b).trans
  rw [risk_coord]
  exact Finset.sum_le_sum fun i _ => h i

theorem var_le_raw (hp : IsLaw p) (f : X → Vec m) (v : Vec m)
    (h : ∀ j, ev p (fun x => f x j^2) ≤ v j) :
    variance p f ≤ ∑ j, v j :=
  var_le_coords hp f (fun _ => 0) v (by simpa using h)

end Img.Proofs
