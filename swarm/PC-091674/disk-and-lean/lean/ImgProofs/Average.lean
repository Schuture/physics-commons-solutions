import ImgProofs.Basic

/-! Exact finite-sample variance, allowing correlated coordinates within one photon. -/
noncomputable section
namespace Img.Proofs
variable {X Θ : Type} [Fintype X] {m n : ℕ} {p : X → ℝ}

theorem centered_shift (hp : IsLaw p) (f : X → ℝ) (c : ℝ) :
    ev p (fun x => (c + (f x - ev p f))^2) =
      c^2 + ev p (fun x => (f x - ev p f)^2) := by
  simp only [add_sq, ev_add, ev_mul, ev_sub, ev_const hp, sub_self, mul_zero, add_zero]

/-- Second moment of the sum with its mean removed and a fixed offset added. -/
theorem shifted_sum (hp : IsLaw p) (f : X → ℝ) (n : ℕ) (c : ℝ) :
    ev (tensor p n) (fun x => (c + ∑ i, (f (x i) - ev p f))^2) =
    c^2 + n * ev p (fun x => (f x - ev p f)^2) := by
  induction n generalizing c with
  | zero => simpa only [Finset.univ_eq_empty, Finset.sum_empty, add_zero, Nat.cast_zero,
      zero_mul] using ev_const (tensor_law hp 0) (c^2)
  | succ n ih =>
    rw [ev_cons]
    simp only [Fin.sum_univ_succ, Fin.cons_zero, Fin.cons_succ, ← add_assoc, ih,
      ev_add, ev_const hp, centered_shift hp]
    push_cast
    ring

theorem scalar_average (hp : IsLaw p) (f : X → ℝ) (b : ℝ) (hn : 0 < n) :
    ev (tensor p n) (fun x => ((∑ i, f (x i)) / n - b)^2) =
    (ev p f - b)^2 + (n:ℝ)⁻¹ * ev p (fun x => (f x - ev p f)^2) := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have aux (x : Fin n → X) : ((∑ i, f (x i)) / n - b)^2 =
      ((n:ℝ)^2)⁻¹ * ((n:ℝ) * (ev p f - b) + ∑ i, (f (x i) - ev p f))^2 := by
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp
    ring
  simp only [aux, ev_mul, shifted_sum hp]
  field_simp

theorem bias_variance (hp : IsLaw p) (f : X → Vec m) (b : Vec m) (hn : 0 < n) :
    risk (tensor p n) (average f n) b = sqDist (mean p f) b + variance p f / n := by
  rw [variance, risk_coord, risk_coord, sqDist, div_eq_inv_mul, Finset.mul_sum,
    ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun j _ => scalar_average hp (fun x => f x j) (b j) hn

theorem scatter (hp : IsLaw p) (f : X → Vec m) (b : Vec m) :
    risk p f b = sqDist (mean p f) b + variance p f := by
  rw [variance, risk_coord, risk_coord, sqDist, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  have h := centered_shift hp (fun x => f x j) (mean p f j - b j)
  apply Eq.trans _ h
  congr 1
  funext x
  unfold mean
  ring

theorem var_le (hp : IsLaw p) (f : X → Vec m) (b : Vec m) : variance p f ≤ risk p f b := by
  rw [scatter hp f b]
  exact le_add_of_nonneg_left (sqDist_nn _ _)

theorem iid_success {E : Experiment Θ} (hv : E.Valid) {β : Θ → Vec m}
    {M : Model Θ} (ha : Accessible M E) {τ : ℝ} (f : E.X → Vec m) (hn : 0 < n)
    (h : ∀ a, sqDist (mean (E.p a) f) (β a) + variance (E.p a) f / n ≤ τ^2) :
    succeeds β M τ n := by
  refine ⟨_, ha n, valid_repeat hv n, average f n, (worst_le (sq_nonneg τ)).mpr ?_⟩
  intro a
  exact (bias_variance (hv a) f (β a) hn).trans_le (h a)

theorem sufficient {E : Experiment Θ} (hv : E.Valid) {β : Θ → Vec m}
    {M : Model Θ} (ha : Accessible M E) {τ B V : ℝ} (f : E.X → Vec m)
    (hb : ∀ a, sqDist (mean (E.p a) f) (β a) ≤ B)
    (hV : ∀ a, variance (E.p a) f ≤ V) (hn : 0 < n) (h : V ≤ (τ^2 - B) * n) :
    succeeds β M τ n := by
  apply iid_success hv ha f hn
  intro a
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have ht := (div_le_iff₀ hn').mpr ((hV a).trans h)
  linarith [hb a]

theorem ceiling_sufficient {E : Experiment Θ} (hv : E.Valid) {β : Θ → Vec m}
    {M : Model Θ} (ha : Accessible M E) {τ B V : ℝ} (f : E.X → Vec m)
    (hb : ∀ a, sqDist (mean (E.p a) f) (β a) ≤ B)
    (hV : ∀ a, variance (E.p a) f ≤ V) (hv' : 0 < V) (h : B < τ^2) :
    succeeds β M τ ⌈V / (τ^2 - B)⌉₊ := by
  have ht := sub_pos.mpr h
  apply sufficient hv ha f hb hV (Nat.ceil_pos.mpr (div_pos hv' ht))
  rw [mul_comm]
  exact (div_le_iff₀ ht).mp (Nat.le_ceil _)

end Img.Proofs
