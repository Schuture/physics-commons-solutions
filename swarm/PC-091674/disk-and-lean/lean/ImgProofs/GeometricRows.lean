import ImgProofs.KernelBounds

noncomputable section
namespace Img.Proofs
open Real
variable {I : Type} {t A : ℝ}

theorem geo_sum (s : Finset I) (f : I → ℝ) (g : I → ℕ)
    (ha : 0 ≤ A) (ht : 0 ≤ t) (hu : t < 1)
    (h : ∀ x ∈ s, f x ≠ 0 → f x ≤ A * t ^ (g x))
    (hi : ∀ x ∈ s, f x ≠ 0 → ∀ y ∈ s, f y ≠ 0 → g x = g y → x = y) :
    ∑ x ∈ s, f x ≤ A / (1-t) := by
  classical
  let u := s.filter fun x => f x ≠ 0
  let v := fun n : ℕ => A*t^n
  have he : Set.InjOn g u := by
    intro x hx y hy he
    obtain ⟨p,q⟩ := Finset.mem_filter.mp hx
    obtain ⟨r,l⟩ := Finset.mem_filter.mp hy
    exact hi x p q y r l he
  have hg := (hasSum_geometric_of_lt_one ht hu).mul_left A
  calc
    _ = ∑ x ∈ u, f x := (Finset.sum_subset (Finset.filter_subset _ _)
      (fun x hx hx' => by_contra fun hn => hx' (Finset.mem_filter.mpr ⟨hx,hn⟩))).symm
    _ ≤ ∑ x ∈ u, v (g x) := Finset.sum_le_sum fun x hx =>
      h x (Finset.mem_filter.mp hx).1 (Finset.mem_filter.mp hx).2
    _ = ∑ n ∈ u.image g, v n := (Finset.sum_image he).symm
    _ ≤ _ := by
      rw [div_eq_mul_inv,← hg.tsum_eq]
      exact hg.summable.sum_le_tsum _ fun _ _ => by positivity

def spread (R : ℝ) (i j : ℕ) := R^((i-j)+(j-i))

theorem spread_flip (R : ℝ) (i j : ℕ) : spread R i j = spread R j i := by
  rw [spread,spread,Nat.add_comm]

theorem spread_triangle {R : ℝ} (hr : 1 ≤ R) (i j k : ℕ) :
    spread R i k ≤ spread R i j * spread R j k := by
  rw [spread,spread,spread,← pow_add]
  exact pow_le_pow_right₀ hr (by omega)

theorem spread_step (R : ℝ) (i r : ℕ) : spread R i (i+2*r) = (R^2)^r := by
  rw [spread,show i-(i+2*r)+(i+2*r-i)=2*r by omega,pow_mul]

theorem sided_sum (s : Finset I) (f : I → ℝ) (v : I → ℕ) (hv : Function.Injective v)
    (i : ℕ) (ha : 0 ≤ A) (ht : 0 ≤ t) (hu : t < 1)
    (h : ∀ x ∈ s, f x ≠ 0 → ∃ r : ℕ, (v x=i+2*(r+1) ∨ i=v x+2*(r+1)) ∧ f x ≤ A*t^(r+1))
    (d : ∀ x ∈ s, f x ≠ 0 → ∀ y ∈ s, f y ≠ 0 → (v x < i ↔ v y < i)) :
    ∑ x ∈ s, f x ≤ A*t/(1-t) := by
  let g := fun x => (v x-i+(i-v x))/2 - 1
  apply geo_sum s _ g (mul_nonneg ha ht) ht hu
  · intro x hx hf
    obtain ⟨r,hr,hb⟩ := h x hx hf
    have he : g x = r := by unfold g; omega
    rw [he,mul_assoc,← pow_succ']
    exact hb
  · intro x hx hf y hy hg he
    obtain ⟨r,hr,_⟩ := h x hx hf
    obtain ⟨p,hp,_⟩ := h y hy hg
    have hd := d x hx hf y hy hg
    change (v x-i+(i-v x))/2-1 = (v y-i+(i-v y))/2-1 at he
    apply hv
    omega

variable {K : Moments} {a b R : ℝ}

def offMass (a b R : ℝ) :=
  a*b/(1-a*b) + (1/(1-a*b))*(a*R^2)/(1-a*R^2) + (1/(1-a*b))*(b*R^2)/(1-b*R^2)

theorem KernelEnvelope.weighted (H : KernelEnvelope K a b) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : a*b < 1) (hr : 1 ≤ R) (hu : a*R^2 < 1) (hd : b*R^2 < 1)
    (s : Finset I) (v : I → ℕ) (hv : Function.Injective v) (i : ℕ) :
    ∑ x ∈ s, |K i (v x) - (if i=v x then 1 else 0)| * spread R i (v x) ≤ offMass a b R := by
  classical
  let f (x : I) := |K i (v x) - (if i=v x then 1 else 0)| * spread R i (v x)
  have hc : 0 < 1-a*b := by linarith
  have hp (x) (hx : f x ≠ 0) : i%2=(v x)%2 := by
    by_contra h
    have h' : i ≠ v x := by omega
    simp [f,H.parity i _ h,h'] at hx
  have he (x) (hx : i ≠ v x) : f x = |K i (v x)| * spread R i (v x) := by simp [f,hx]
  have hu' : ∑ x ∈ s.filter (fun x => i < v x), f x ≤ (1/(1-a*b))*(a*R^2)/(1-a*R^2) := by
    apply sided_sum _ _ v hv i (by positivity) (by positivity) hu
    · intro x hx hf
      have hx' := (Finset.mem_filter.mp hx).2
      have h := hp x hf
      let r := (v x-i)/2-1
      have hx'' : v x = i+2*(r+1) := by unfold r; omega
      refine ⟨r,Or.inl hx'',?_⟩
      rw [he x (by omega),hx'',spread_step,mul_pow]
      exact (mul_le_mul_of_nonneg_right (H.up _ _) (by positivity :
        0 ≤ (R^2)^(r+1))).trans_eq (by ring)
    · intro x hx _ y hy _
      have := (Finset.mem_filter.mp hx).2
      have := (Finset.mem_filter.mp hy).2
      omega
  have hd' : ∑ x ∈ s.filter (fun x => v x < i), f x ≤ (1/(1-a*b))*(b*R^2)/(1-b*R^2) := by
    apply sided_sum _ _ v hv i (by positivity) (by positivity) hd
    · intro x hx hf
      have hx' := (Finset.mem_filter.mp hx).2
      have h := hp x hf
      let r := (i-v x)/2-1
      have hx'' : i = v x+2*(r+1) := by unfold r; omega
      refine ⟨r,Or.inr hx'',?_⟩
      rw [he x (by omega),hx'',spread_flip,spread_step,mul_pow]
      exact (mul_le_mul_of_nonneg_right (H.down _ _) (by positivity :
        0 ≤ (R^2)^(r+1))).trans_eq (by ring)
    · intro x hx _ y hy _
      exact iff_of_true (Finset.mem_filter.mp hx).2 (Finset.mem_filter.mp hy).2
  have hz : ∑ x ∈ s.filter (fun x => i=v x), f x ≤ a*b/(1-a*b) := by
    have he' (x : I) (hx : i = v x) : f x ≤ a*b/(1-a*b) := by
      simpa [f,← hx,spread] using H.diag i
    simpa using geo_sum (s.filter fun x => i=v x) f (fun _ => 0)
      (show 0 ≤ a*b/(1-a*b) by positivity) (le_refl (0:ℝ)) zero_lt_one
      (fun x hx _ => by simpa using he' x (Finset.mem_filter.mp hx).2)
      (fun x hx _ y hy _ _ => hv (((Finset.mem_filter.mp hx).2).symm.trans (Finset.mem_filter.mp hy).2))
  apply le_trans _ (add_le_add (add_le_add hz hu') hd')
  simp only [Finset.sum_filter,← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro x _
  change f x ≤ _
  rcases lt_trichotomy i (v x) with h|h|h
  · simp [h,h.ne,h.not_gt]
  · simp [h]
  · simp [h,h.ne',h.not_gt]

end Img.Proofs
