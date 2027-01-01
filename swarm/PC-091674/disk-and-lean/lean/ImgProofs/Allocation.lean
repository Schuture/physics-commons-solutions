import ImgProofs.Vector

/-! Importance sampling of scalar measurements with one shared budget. -/
noncomputable section
namespace Img.Proofs
variable {m : ℕ} {X Θ : Type} {w : Fin m → Vec m} {d π : Vec m}

theorem alloc_den_pos (hm : 0 < m) (hw : ∀ i, 0 < len (w i)) (hd : ∀ i, 0 < d i) :
    0 < ∑ i, len (w i) * d i :=
  Finset.sum_pos (fun i _ => mul_pos (hw i) (hd i)) ⟨⟨0,hm⟩, Finset.mem_univ _⟩

theorem alloc_pos (hm : 0 < m) (hw : ∀ i, 0 < len (w i)) (hd : ∀ i, 0 < d i)
    (i : Fin m) : 0 < allocation w d i :=
  div_pos (mul_pos (hw i) (hd i)) (alloc_den_pos hm hw hd)

theorem alloc_law (hm : 0 < m) (hw : ∀ i, 0 < len (w i)) (hd : ∀ i, 0 < d i) :
    IsLaw (allocation w d) := by
  refine ⟨fun i => (alloc_pos hm hw hd i).le, ?_⟩
  simp only [allocation, div_eq_mul_inv, ← Finset.sum_mul]
  exact mul_inv_cancel₀ (alloc_den_pos hm hw hd).ne'

variable [Fintype X] {p : Θ → Fin m → X → ℝ}

theorem mix_ev (p : Θ → Fin m → X → ℝ) (a : Θ) (π : Vec m) (f : Fin m × X → ℝ) :
    ev ((mixture p π).p a) f = ∑ i, π i * ev (p a i) (fun x => f (i,x)) := by
  simp only [ev, mixture, Fintype.sum_prod_type, Finset.mul_sum, mul_assoc]

theorem mix_valid (hp : ∀ a i, IsLaw (p a i)) (hπ : IsLaw π) : (mixture p π).Valid := by
  intro a
  refine ⟨fun z => mul_nonneg (hπ.nonneg z.1) ((hp _ _).nonneg z.2), ?_⟩
  simpa only [mixture, Fintype.sum_prod_type, ← Finset.mul_sum, (hp a _).mass,
    mul_one] using (show ∑ i, π i = 1 from hπ.mass) -- normalized separately for each setting

theorem allocated_mean (hp : ∀ a i, IsLaw (p a i)) (hπ : IsLaw π) (hpos : ∀ i, 0 < π i)
    (a : Θ) (w : Fin m → Vec m) (b : Vec m) (Y : Fin m → X → ℝ) (j : Fin m) :
    mean ((mixture p π).p a) (allocated w b π Y) j =
      b j + ∑ i, w i j * ev (p a i) (Y i) := by
  unfold mean allocated
  rw [ev_add, ev_const (mix_valid hp hπ a), mix_ev p a π]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [ev_div, ev_mul, mul_div_cancel₀ _ (hpos i).ne']

theorem allocated_scatter (a : Θ) (w : Fin m → Vec m) (b π : Vec m) (Y : Fin m → X → ℝ)
    (hpos : ∀ i, 0 < π i) :
    risk ((mixture p π).p a) (allocated w b π Y) b =
      ∑ i, lenSq (w i) * ev (p a i) (fun x => Y i x ^ 2) / π i := by
  rw [risk, mix_ev p a π]
  refine Finset.sum_congr rfl fun i _ => ?_
  have h (x : X) : sqDist (allocated w b π Y (i,x)) b =
      lenSq (w i) * (Y i x ^ 2) / π i ^ 2 := by
    simp only [sqDist, allocated, add_sub_cancel_left, lenSq, inv_pow, mul_pow, div_eq_mul_inv,
      Finset.sum_mul]
  simp only [h, ev_div, ev_mul]
  have := hpos i
  field_simp

theorem allocated_variance (hm : 0 < m) (hw : ∀ i, 0 < len (w i)) (hd : ∀ i, 0 < d i)
    (hp : ∀ a i, IsLaw (p a i)) (a : Θ) (b : Vec m) (Y : Fin m → X → ℝ)
    {V : ℝ} (hY : ∀ i, ev (p a i) (fun x => Y i x ^ 2) ≤ V * d i ^ 2) :
    variance ((mixture p (allocation w d)).p a) (allocated w b (allocation w d) Y) ≤
      V * (∑ i, len (w i) * d i)^2 := by
  apply (var_le (mix_valid hp (alloc_law hm hw hd) a) _ b).trans
  rw [allocated_scatter a w b _ Y (alloc_pos hm hw hd)]
  let T := ∑ i, len (w i) * d i
  calc
    _ ≤ ∑ i, V * T * (len (w i) * d i) := by
      refine Finset.sum_le_sum fun i _ => ?_
      have hπ := alloc_pos hm hw hd i
      rw [← len_sq, div_le_iff₀ hπ]
      apply (mul_le_mul_of_nonneg_left (hY i) (sq_nonneg _)).trans_eq
      have hT : 0 < T := alloc_den_pos hm hw hd
      change _ = _ * (len (w i) * d i / T)
      field_simp
    _ = _ := by rw [← Finset.mul_sum]; unfold T; ring

theorem allocated_bias (hp : ∀ a i, IsLaw (p a i)) (hπ : IsLaw π) (hpos : ∀ i, 0 < π i)
    (a : Θ) (w : Fin m → Vec m) (b : Vec m) (Y : Fin m → X → ℝ)
    (z t : Vec m) (hid : ∀ j, t j = b j + ∑ i, w i j * z i) :
    sqDist (mean ((mixture p π).p a) (allocated w b π Y)) t ≤
      (∑ i, len (w i) * |ev (p a i) (Y i) - z i|)^2 := by
  let e := fun i => ev (p a i) (Y i) - z i
  have h := pow_le_pow_left₀ (len_nn _) (len_linear w e) 2
  rw [len_sq] at h
  refine le_trans (le_of_eq ?_) h
  unfold sqDist lenSq
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [allocated_mean hp hπ hpos a w b Y, hid j, add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
  simp only [e, mul_sub]

end Img.Proofs
