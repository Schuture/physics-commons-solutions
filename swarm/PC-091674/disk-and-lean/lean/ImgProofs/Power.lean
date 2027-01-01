import ImgDefs.Power
import ImgProofs.Poisson

noncomputable section
namespace Img.Proofs
variable {X Y : Type} {p f : X → ℝ} {q g : Y → ℝ} {V W : ℝ}

theorem product_series (hp : HasSum p V) (hq : HasSum q W) :
    HasSum (fun a : X × Y => p a.1 * q a.2) (V*W) := by
  apply hp.mul hq
  apply summable_mul_of_summable_norm
  · simpa only [Real.norm_eq_abs] using hp.summable.abs
  · simpa only [Real.norm_eq_abs] using hq.summable.abs

theorem centered_of_equiv (e : X ≃ Y) (h : Centered (q ∘ e) (g ∘ e) W) : Centered q g W where
  law := ⟨fun y => by simpa using h.law.nonneg (e.symm y), e.hasSum_iff.mp h.law.mass⟩
  zero := e.hasSum_iff.mp h.zero
  power := e.hasSum_iff.mp h.power

theorem centered_product (h : Centered p f V) (h' : Centered q g W) :
    Centered (fun a : X × Y => p a.1 * q a.2) (fun a => f a.1 + g a.2) (V+W) := by
  constructor
  · refine ⟨fun a => mul_nonneg (h.law.nonneg _) (h'.law.nonneg _), ?_⟩
    simpa using product_series h.law.mass h'.law.mass
  · convert (product_series h.zero h'.law.mass).add (product_series h.law.mass h'.zero) using 1
    · funext a; ring
    · ring
  · have hcross := (product_series h.zero h'.zero).mul_left 2
    convert ((product_series h.power h'.law.mass).add hcross).add
      (product_series h.law.mass h'.power) using 1
    · funext a; ring
    · ring

theorem centered_family (I : Type) [inst : Fintype I] (p f : I → ℕ → ℝ) (V : I → ℝ)
    (h : ∀ i, Centered (p i) (f i) (V i)) :
    Centered (fun a : I → ℕ => ∏ i, p i (a i)) (fun a => ∑ i, f i (a i)) (∑ i, V i) := by
  revert p f V
  refine Fintype.induction_empty_option (P := fun J => ∀ (p f : J → ℕ → ℝ) (V : J → ℝ),
    (∀ i, Centered (p i) (f i) (V i)) →
    Centered (fun a : J → ℕ => ∏ i, p i (a i)) (fun a => ∑ i, f i (a i)) (∑ i, V i))
    (fun α β _ e ih p f V h => ?_) (fun p f V h => ?_) (fun α _ ih p f V h => ?_) I
  · let := Fintype.ofEquiv _ e.symm
    have hc := ih (fun i => p (e i)) (fun i => f (e i)) (fun i => V (e i)) (fun i => h (e i))
    apply centered_of_equiv (e.arrowCongr (Equiv.refl ℕ))
    rw [← e.sum_comp V]
    convert hc using 1
    · funext a
      rw [Function.comp_apply, ← e.prod_comp]
      simp
    · funext a
      rw [Function.comp_apply, ← e.sum_comp]
      simp
  · have hone : DiscreteLaw (fun _ : PEmpty.{1} → ℕ => (1:ℝ)) :=
      ⟨fun _ => zero_le_one, by simp⟩
    simp only [Fintype.prod_empty,Fintype.sum_empty]
    exact ⟨hone,by simp,by simp⟩
  · apply centered_of_equiv (Equiv.piOptionEquivProd (β := fun _ : Option α => ℕ)).symm
    simp only [Function.comp_def, Fintype.prod_option, Fintype.sum_option]
    exact centered_product (h none)
      (ih (fun i => p (some i)) (fun i => f (some i)) (fun i => V (some i)) (fun i => h _))

theorem poisson_shift (r : ℝ) (n : ℕ) :
    poisson r (n+1) * (n+1) = poisson r n * r := by
  rw [poisson, poisson, Nat.factorial_succ, pow_succ]
  push_cast
  field_simp

theorem poisson_centered {r : ℝ} (hr : 0 ≤ r) (c : ℝ) :
    Centered (poisson r) (fun n => c*(n-r)) (c^2*r) := by
  have hl := poisson_law hr
  have hm : HasSum (fun n : ℕ => poisson r n * n) r := by
    have h := hl.mass.mul_right r
    rw [one_mul] at h
    have h' : HasSum (fun n : ℕ => poisson r (n+1) * (↑(n+1:ℕ):ℝ)) r := by
      simpa only [Nat.cast_succ,poisson_shift] using h
    simpa using (hasSum_nat_add_iff (f := fun n : ℕ => poisson r n * n) 1).mp h'
  have hm2 : HasSum (fun n : ℕ => poisson r n * n * ((n:ℝ)-1)) (r*r) := by
    have h : HasSum (fun n : ℕ => poisson r (n+1) * (↑(n+1:ℕ):ℝ) *
        ((↑(n+1:ℕ):ℝ)-1)) (r*r) := by
      convert hm.mul_right r using 1
      funext i
      rw [Nat.cast_succ,poisson_shift]
      ring
    simpa using (hasSum_nat_add_iff (f := fun n : ℕ => poisson r n * n * ((n:ℝ)-1)) 1).mp h
  refine ⟨hl,?_,?_⟩
  · convert (hm.sub (hl.mass.mul_right r)).mul_left c using 1
    · funext i; ring
    · ring
  · convert ((hm2.add (hm.mul_right (1-2*r))).add (hl.mass.mul_right (r^2))).mul_left
      (c^2) using 1
    · funext i; ring
    · ring

theorem poisson_power [Fintype X] (hp : IsLaw p) (f : X → ℝ) {N z : ℝ}
    (hN : 0 < N) (hz : 0 ≤ z) :
    Centered (arrayLaw p N z) (fun k => arrayStat f N z k - ev p f) (detectorPower p f z / N) := by
  have hc := centered_family X (fun x => poisson (N*(p x+z)))
    (fun x i => (f x/N)*(i-N*(p x+z))) (fun x => (f x/N)^2*(N*(p x+z)))
    (fun x => poisson_centered (mul_nonneg hN.le (add_nonneg (hp.nonneg x) hz)) (f x/N))
  convert hc using 1
  · rfl
  · funext k
    rw [arrayStat,ev,← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    field_simp
    ring
  · rw [detectorPower,div_eq_mul_inv, Finset.sum_mul]
    refine Finset.sum_congr rfl fun x _ => ?_
    field_simp

end Img.Proofs
