import ImgDefs.Noisy
import ImgProofs.Power
import ImgProofs.Allocation

noncomputable section
namespace Img.Proofs
variable {X Θ : Type} {m : ℕ} {C T N z : ℝ}

theorem count_risk {p : X → ℝ} (hp : DiscreteLaw p) (g : X → Vec m) (b t v : Vec m)
    (h : ∀ j, Centered p (fun x => g x j - b j) (v j)) :
    HasSum (fun x => p x * sqDist (g x) t) (sqDist b t + ∑ j, v j) := by
  have hc (j : Fin m) : HasSum (fun x => p x * (g x j - t j)^2)
      ((b j - t j)^2 + v j) := by
    convert ((hp.mass.mul_right ((b j - t j)^2)).add
      ((h j).zero.mul_right (2*(b j-t j)))).add (h j).power using 1
    · funext x; ring
    · ring
  simpa only [sqDist, Finset.mul_sum, Finset.sum_add_distrib] using
    hasSum_sum (s := Finset.univ) (fun i _ => hc i)

variable {Y : Fin m → Type} [∀ i, Fintype (Y i)]
  {p : Θ → (i : Fin m) → Y i → ℝ} {π : Vec m}

theorem array_valid (hp : ∀ a i, IsLaw (p a i)) (hπ : ∀ i, 0 < π i)
    (hN : 0 < N) (hz : 0 ≤ z) : (countArray p π N z).Valid := by
  intro a
  exact (centered_family (Σ i, Y i) _ _ _
    (fun y => poisson_centered (mul_nonneg (mul_pos hN (hπ y.1)).le
      (add_nonneg ((hp a y.1).nonneg y.2) hz)) 0)).law

theorem count_risk_formula (hp : ∀ a i, IsLaw (p a i)) (hπ : ∀ i, 0 < π i)
    (hN : 0 < N) (hz : 0 ≤ z) (a : Θ) (f : (i : Fin m) → Y i → ℝ)
    (w : Fin m → Vec m) (b t : Vec m) :
    HasSum (fun k => (countArray p π N z).p a k * sqDist (countDecode f w b π N z k) t)
      (sqDist (fun j => b j + ∑ i, w i j * ev (p a i) (f i)) t +
        ∑ i, lenSq (w i) * detectorPower (p a i) (f i) z / (N*π i)) := by
  let v := fun j => ∑ i, w i j ^ 2 * detectorPower (p a i) (f i) z / (N*π i)
  have hv : ∑ i, lenSq (w i) * detectorPower (p a i) (f i) z / (N*π i) = ∑ j, v j := by
    unfold v lenSq
    rw [Finset.sum_comm (f := fun j i => w i j ^ 2 * detectorPower (p a i) (f i) z / (N*π i))]
    simp only [div_eq_mul_inv,Finset.sum_mul]
  rw [hv]
  apply count_risk (array_valid hp hπ hN hz a)
  intro j
  have hc := centered_family (Σ i, Y i) _ _ _ (fun y =>
    poisson_centered (mul_nonneg (mul_pos hN (hπ y.1)).le
      (add_nonneg ((hp a y.1).nonneg y.2) hz))
        (w y.1 j * f y.1 y.2 / (N*π y.1)))
  convert hc using 1
  · funext k
    rw [countDecode, add_sub_add_left_eq_sub,Fintype.sum_sigma,Fintype.sum_sigma,
      ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [ev,Finset.mul_sum,← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    have := hπ i
    field_simp
    ring
  · rw [Fintype.sum_sigma]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [detectorPower,div_eq_mul_inv,Finset.mul_sum,Finset.sum_mul]
    refine Finset.sum_congr rfl fun x _ => ?_
    have := hπ i
    field_simp

theorem array_variance {β : Θ → Vec m} (H : NoiseBank β C T) (hm : 0 < m)
    (hN : 0 < N) (D : Vec m) (h : ∀ i, D i ≤ 4*H.d i^2) :
    ∑ i, lenSq (H.w i) * D i / (N * allocation H.w H.d i) ≤ 4*(C*T)^2/N := by
  let s := ∑ i, len (H.w i) * H.d i
  have hs : 0 < s := alloc_den_pos hm H.pw H.pd
  calc
    _ ≤ ∑ i, (4*s/N)*(len (H.w i) * H.d i) := by
      refine Finset.sum_le_sum fun i _ => ?_
      have hp := alloc_pos hm H.pw H.pd i
      rw [div_le_iff₀ (mul_pos hN hp),← len_sq]
      apply (mul_le_mul_of_nonneg_left (h i) (sq_nonneg (len (H.w i)))).trans_eq
      change _ = _ * (N * (len (H.w i) * H.d i / s))
      field_simp
    _ = 4*s^2/N := by rw [← Finset.mul_sum]; unfold s; ring
    _ ≤ _ := by
      gcongr
      exact H.cost

end Img.Proofs
