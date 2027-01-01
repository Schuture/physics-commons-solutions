import ImgDefs.Basic

noncomputable section
namespace Img.Proofs
variable {X Θ : Type} [Fintype X] {m n : ℕ} {p q : X → ℝ}

theorem tensor_sum (f : X → ℝ) (n : ℕ) :
    ∑ x, tensor f n x = (∑ x, f x)^n := by
  simpa [tensor] using (Fintype.prod_sum (κ := fun _ : Fin n => X) (fun _ i => f i)).symm

theorem tensor_law (hp : IsLaw p) (n : ℕ) : IsLaw (tensor p n) :=
  ⟨fun x => Finset.prod_nonneg (fun i _ => hp.nonneg (x i)), by rw [tensor_sum, hp.mass, one_pow]⟩

omit [Fintype X] in
theorem tensor_dom (h : Dominated p q) (n : ℕ) :
    Dominated (tensor p n) (tensor q n) := by
  intro x hx
  obtain ⟨i, hi, he⟩ := Finset.prod_eq_zero_iff.mp hx
  exact Finset.prod_eq_zero hi (h (x i) he)

theorem valid_repeat {E : Experiment Θ} (h : E.Valid) (n : ℕ) :
    (repeatExp E n).Valid := fun a => tensor_law (h a) n

theorem ev_const (hp : IsLaw p) (c : ℝ) : ev p (fun _ => c) = c := by
  simp only [ev, ← Finset.sum_mul, hp.mass, one_mul]

theorem ev_add (p f g : X → ℝ) : ev p (fun x => f x + g x) = ev p f + ev p g := by
  simp [ev, mul_add, Finset.sum_add_distrib]

theorem ev_sub (p f g : X → ℝ) : ev p (fun x => f x - g x) = ev p f - ev p g := by
  simp [ev, mul_sub, Finset.sum_sub_distrib]

theorem ev_mul (p : X → ℝ) (c : ℝ) (f : X → ℝ) :
    ev p (fun x => c * f x) = c * ev p f := by
  simp only [ev, Finset.mul_sum, mul_left_comm c]

theorem ev_sum {ι : Type} [Fintype ι] (p : X → ℝ) (f : X → ι → ℝ) :
    ev p (fun x => ∑ i, f x i) = ∑ i, ev p (fun x => f x i) := by
  simp only [ev, Finset.mul_sum]
  rw [Finset.sum_comm]

theorem ev_mono (hp : IsLaw p) {f g : X → ℝ} (h : ∀ x, f x ≤ g x) : ev p f ≤ ev p g :=
  Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (hp.nonneg i)

theorem ev_bound (hp : IsLaw p) {f : X → ℝ} {r : ℝ} (h : ∀ x, f x ≤ r) : ev p f ≤ r :=
  (ev_mono hp (g := fun _ => r) h).trans_eq (ev_const hp r)

theorem sqDist_nn (a b : Vec m) : 0 ≤ sqDist a b := Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem risk_coord (p : X → ℝ) (f : X → Vec m) (b : Vec m) :
    risk p f b = ∑ j, ev p (fun x => (f x j - b j)^2) :=
  ev_sum p (fun x j => (f x j - b j)^2)

theorem risk_nonneg (hp : IsLaw p) (f : X → Vec m) (b : Vec m) :
    0 ≤ risk p f b :=
  Finset.sum_nonneg fun x _ => mul_nonneg (hp.nonneg x) (sqDist_nn _ _)

theorem worst_le {β : Θ → Vec m} {E : Experiment Θ} {g : E.X → Vec m} {r : ℝ}
    (hr : 0 ≤ r) : worst β E g ≤ ENNReal.ofReal r ↔ ∀ a, risk (E.p a) g (β a) ≤ r := by
  simp only [worst, iSup_le_iff, ENNReal.ofReal_le_ofReal_iff hr]

theorem minimum {β : Θ → Vec m} {M : Model Θ} {τ : ℝ}
    (h : ∃ n, succeeds β M τ n) :
    IsLeast {n | succeeds β M τ n} (photons β M τ) :=
  ⟨Nat.sInf_mem h, fun _ hx => Nat.sInf_le hx⟩

theorem photon_le {β : Θ → Vec m} {M : Model Θ} {τ : ℝ}
    (h : succeeds β M τ n) : photons β M τ ≤ n :=
  Nat.sInf_le (s := {n | succeeds β M τ n}) h

theorem fixed_access (E : Experiment Θ) : Accessible (repeated E) E := fun _ => rfl

theorem success_mono {β : Θ → Vec m} {M : Model Θ} {E : Experiment Θ} {τ : ℝ}
    (ha : Accessible M E) (h : succeeds β (repeated E) τ n) : succeeds β M τ n := by
  obtain ⟨F, hF, hv, g, hg⟩ := h
  change F = repeatExp E n at hF
  subst F
  exact ⟨_, ha n, hv, g, hg⟩

theorem sum_cons (n : ℕ) (f : (Fin (n+1) → X) → ℝ) :
    ∑ x, f x = ∑ a : X, ∑ x : Fin n → X, f (Fin.cons a x) := by
  rw [← (Fin.consEquiv fun _ : Fin (n+1) => X).sum_comp f, Fintype.sum_prod_type]
  rfl

omit [Fintype X] in
theorem tensor_cons (p : X → ℝ) (a : X) (x : Fin n → X) :
    tensor p (n+1) (Fin.cons a x) = p a * tensor p n x := by
  simp [tensor, Fin.prod_univ_succ]

theorem ev_cons (p : X → ℝ) (n : ℕ) (f : (Fin (n+1) → X) → ℝ) :
    ev (tensor p (n+1)) f = ev p (fun a => ev (tensor p n) (fun x => f (Fin.cons a x))) := by
  unfold ev
  rw [sum_cons]
  simp only [tensor_cons, mul_assoc, Finset.mul_sum]

end Img.Proofs
