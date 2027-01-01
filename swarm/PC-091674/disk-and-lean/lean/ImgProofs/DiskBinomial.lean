import ImgDefs.DiskGram
import ImgProofs.NoiseScales

noncomputable section
namespace Img.Proofs
variable {m p j : ℕ}

theorem disk_dimension (m : ℕ) :
    diskDim m + 1 = (m+2).choose 2 ∧ 2 * diskDim m = m * (m+3) := by
  have hp := Nat.choose_pos (show 2 ≤ m+2 by omega)
  refine ⟨Nat.sub_add_cancel hp,?_⟩
  unfold diskDim
  rw [Nat.choose_two_right,show m+2-1 = m+1 by omega]
  have he : ∃ k, (m+2)*(m+1) = 2*k := by
    rcases Nat.even_or_odd m with ⟨k,hk⟩|⟨k,hk⟩
    · exact ⟨(k+1)*(m+1),by rw [hk]; ring⟩
    · exact ⟨(m+2)*(k+1),by rw [hk]; ring⟩
  obtain ⟨k,hk⟩ := he
  have h' : (m+2)*(m+1) = m*(m+3)+2 := by ring
  omega

theorem short_index (i : Fin (m+1)) :
    shortIndex i ≤ m/2 ∧ m.choose (shortIndex i) = m.choose i.val := by
  unfold shortIndex
  refine ⟨by omega,?_⟩
  rcases le_total i.val (m-i.val) with h|h
  · rw [min_eq_left h]
  · rw [min_eq_right h, Nat.choose_symm (by omega : i.val ≤ m)]

theorem choose_three (m j : ℕ) :
    ((m:ℝ)+1)^3 * m.choose j ≤ 6*((j:ℝ)+1)^3 * (m+3).choose (j+3) := by
  have h : (m+1)*(m+2)*(m+3)*m.choose j =
      (j+1)*(j+2)*(j+3)*(m+3).choose (j+3) := by
    calc
      _ = (m+2)*(m+3)*((m+1)*m.choose j) := by ring
      _ = (m+3)*(j+1)*((m+2)*(m+1).choose (j+1)) := by
        rw [Nat.add_one_mul_choose_eq m j]; ring
      _ = (j+1)*(j+2)*((m+3)*(m+2).choose (j+2)) := by
        rw [Nat.add_one_mul_choose_eq (m+1) (j+1)]; ring
      _ = _ := by rw [Nat.add_one_mul_choose_eq (m+2) (j+2)]; ring
  have he : ((m:ℝ)+1)*(m+2)*(m+3)*m.choose j =
      ((j:ℝ)+1)*(j+2)*(j+3)*(m+3).choose (j+3) := by exact_mod_cast h
  have hl : ((m:ℝ)+1)^3 ≤ (m+1)*(m+2)*(m+3) := by
    nlinarith [Nat.cast_nonneg (α := ℝ) m]
  have hr : ((j:ℝ)+1)*(j+2)*(j+3) ≤ 6*(j+1)^3 := by
    nlinarith [Nat.cast_nonneg (α := ℝ) j,show 0 ≤ (j:ℝ)^3 by positivity]
  exact (mul_le_mul_of_nonneg_right hl (Nat.cast_nonneg _)).trans
    (he.trans_le (mul_le_mul_of_nonneg_right hr (Nat.cast_nonneg _)))

theorem any_choose_sqrt (m j : ℕ) :
    Real.sqrt m * (m+3).choose j ≤ 8 * (2:ℝ)^m := by
  have hc := (central_rates (show 0 < m+3 by omega)).2
  have h1 := mul_le_mul (show (m:ℝ) ≤ ↑(m+3:ℕ) by simp)
    (pow_le_pow_left₀ (Nat.cast_nonneg (α := ℝ) _) (Nat.cast_le.mpr
      (Nat.choose_le_middle j (m+3))) 2) (sq_nonneg _) (Nat.cast_nonneg _)
  rw [pow_add] at hc
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow,Real.sq_sqrt (by positivity)]
  exact (h1.trans hc).trans_eq (by ring)

theorem weighted_choose (i : Fin (m+1)) :
    m * Real.sqrt m * ((m:ℝ)+1)^2 * (m.choose i.val:ℝ) ≤
    48*((shortIndex i:ℝ)+1)^3 * (2:ℝ)^m := by
  rw [← (short_index i).2]
  let j := shortIndex i
  have h0 : (m:ℝ) ≤ m+1 := by linarith
  calc
    _ ≤ (m+1) * Real.sqrt m * ((m:ℝ)+1)^2 * (m.choose j:ℝ) := by gcongr
    _ = Real.sqrt m * (((m:ℝ)+1)^3 * m.choose j) := by ring
    _ ≤ Real.sqrt m * (6*((j:ℝ)+1)^3 * (m+3).choose (j+3)) :=
      mul_le_mul_of_nonneg_left (choose_three m j) (Real.sqrt_nonneg _)
    _ ≤ _ := by
      change _ ≤ 48*((j:ℝ)+1)^3 * (2:ℝ)^m
      linarith only [mul_le_mul_of_nonneg_left (any_choose_sqrt m (j+3))
        (by positivity : 0 ≤ ((j:ℝ)+1)^3)]

theorem band_size (hm : 0 < m) (h : band m p) :
    0 < p ∧ 10000 * (p:ℝ)^2 ≤ m := by
  have h1 := pow_le_pow_left₀ (by positivity) h.1 2
  rw [Real.sq_sqrt (by positivity)] at h1
  have h2 := Real.sqrt_pos.mpr (show (0:ℝ) < m by positivity)
  have h3 : (0:ℝ) < p := by linarith [h.2]
  exact ⟨by exact_mod_cast h3,by linarith⟩

theorem choose_step (h : j < m/2) (hl : m/2 ≤ j+p) :
    m * (m.choose (j+1):ℝ) ≤ m * (m.choose j:ℝ) + 8*p*(m.choose (m/2):ℝ) := by
  let A := (m.choose j:ℝ)
  let B := (m.choose (j+1):ℝ)
  let D := (m.choose (m/2):ℝ)
  have h0 : B * ((j:ℝ)+1) = A * ((m:ℝ)-j) := by
    rw [← Nat.cast_sub (by omega : j ≤ m)]
    unfold A B
    exact_mod_cast Nat.choose_succ_right_eq m j
  have hA : 0 ≤ A := Nat.cast_nonneg _
  have hB : 0 ≤ B := Nat.cast_nonneg _
  have hD : 0 ≤ D := Nat.cast_nonneg _
  have hd : B ≤ D := by unfold B D; exact_mod_cast Nat.choose_le_middle (j+1) m
  have hj : 2*(j:ℝ) ≤ m := by exact_mod_cast (by omega : 2*j ≤ m)
  have hp : (m:ℝ) ≤ 2*(j:ℝ)+2*p+1 := by exact_mod_cast (by omega : m ≤ 2*j+2*p+1)
  change m*B ≤ m*A + 8*p*D
  rcases le_total B A with h'|h'
  · exact le_add_of_le_of_nonneg (mul_le_mul_of_nonneg_left h' (by positivity)) (by positivity)
  nlinarith only [h0,mul_le_mul_of_nonneg_right hj (sub_nonneg.mpr h'),
    mul_le_mul_of_nonneg_right hp hB,mul_le_mul_of_nonneg_left hd (Nat.cast_nonneg (α := ℝ) p),
    mul_nonneg (Nat.cast_nonneg (α := ℝ) p) hD]

theorem band_choose (hm : 0 < m) (hb : band m p) (hj : j ≤ m/2) (hj' : m/2 ≤ j+p) :
    (m.choose (m/2):ℝ) ≤ 2*m.choose j := by
  let D := (m.choose (m/2):ℝ)
  have h0 : 0 ≤ D := Nat.cast_nonneg _
  have hu : ∀ v : ℕ, v ≤ m/2 → v ≤ p →
      m*D ≤ m * (m.choose (m/2-v):ℝ) + 8*v*p*D := by
    intro v
    induction v with
    | zero => intros; simp [D]
    | succ v ih =>
      intro hv h'
      have hs := choose_step (j := m/2-(v+1)) (m:=m) (p:=p) (by omega) (by omega)
      rw [show m/2-(v+1)+1=m/2-v by omega] at hs
      rw [Nat.cast_succ]
      unfold D at *
      linarith only [ih (by omega) (by omega),hs]
  have h1 := hu (m/2-j) (by omega) (by omega)
  rw [Nat.sub_sub_self hj] at h1
  have h2 : ((m/2-j:ℕ):ℝ) ≤ p := by exact_mod_cast (by omega : m/2-j ≤ p)
  have h3 : 16*((m/2-j:ℕ):ℝ)*p ≤ (m:ℝ) := by
    nlinarith only [(band_size hm hb).2,mul_le_mul_of_nonneg_right h2 (Nat.cast_nonneg (α := ℝ) p),
      sq_nonneg (p:ℝ)]
  change D ≤ _
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < m by positivity)
  nlinarith only [h1,mul_le_mul_of_nonneg_right h3 h0]

end Img.Proofs
