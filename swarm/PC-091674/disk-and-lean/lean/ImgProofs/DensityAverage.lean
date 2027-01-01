import ImgProofs.Density

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {X Θ : Type} [MeasureSpace X] {m n : ℕ} {p f : X → ℝ} {a b : ℝ}

theorem xp_shifted_square (hp : IsPDF p) (hf : Expect p f a)
    (hg : Expect p (fun x => f x^2) b) (c : ℝ) :
    Expect p (fun x => (f x-c)^2) (b - 2*c*a + c^2) :=
  xp_congr (xp_add (xp_sub hg (xp_mul (2*c) hf)) (xp_const hp (c^2))) (by intro x; ring) rfl

variable [SigmaFinite (volume : Measure X)]

theorem xp_pair (hp : IsPDF p) (hf : Expect p f a)
    (hg : Expect p (fun x => f x^2) b) (i j : Fin n) :
    Expect (tensor p n) (fun x => f (x i)*f (x j)) (a^2 + if i=j then b-a^2 else 0) := by
  by_cases hij : i=j
  · subst j
    have he (k : Fin n) : Expect p (fun x => if i=k then f x^2 else 1)
        (if i=k then b else 1) := by
      by_cases h : i=k
      · simpa only [h,ite_true] using hg
      · simpa [h] using xp_const hp 1
    apply xp_congr (xp_prod he)
    · intro x
      simp [Finset.prod_ite_eq,sq]
    · simp [Finset.prod_ite_eq]
  · have he (k : Fin n) : Expect p (fun x =>
        (if i=k then f x else 1) * (if j=k then f x else 1))
        ((if i=k then a else 1) * (if j=k then a else 1)) := by
      by_cases h : i=k
      · subst k
        simpa [Ne.symm hij] using hf
      by_cases h' : j=k
      · subst k
        simpa [hij] using hf
      simpa [h,h'] using xp_const hp 1
    apply xp_congr (xp_prod he)
    · intro x
      rw [Finset.prod_mul_distrib]; simp [Finset.prod_ite_eq]
    · rw [Finset.prod_mul_distrib]; simp [Finset.prod_ite_eq,hij,sq]

theorem density_average_scalar (hp : IsPDF p) (hf : Expect p f a)
    (hg : Expect p (fun x => f x^2) b) (hn : 0 < n) (c : ℝ) :
    Expect (tensor p n) (fun x => ((∑ i, f (x i)) / n - c)^2)
    ((a-c)^2 + (b-a^2)/n) := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have hs (i j : Fin n) := xp_pair hp (xp_sub hf (xp_const hp c)) (xp_shifted_square hp hf hg c) i j
  have h := xp_sum Finset.univ (fun i _ => xp_sum Finset.univ (fun j _ => hs i j))
  apply xp_congr (xp_mul ((n:ℝ)^2)⁻¹ h)
  · intro x
    simp only [← Finset.mul_sum, ← Finset.sum_mul,Finset.sum_sub_distrib,
      Finset.sum_const, Finset.card_univ,Fintype.card_fin,nsmul_eq_mul]
    field_simp
  · simp only [Finset.sum_add_distrib,Finset.sum_ite_eq,Finset.mem_univ,ite_true,
      Finset.sum_const, Finset.card_univ,Fintype.card_fin,nsmul_eq_mul]
    field_simp
    ring

theorem density_average (hp : IsPDF p) {g : X → Vec m} {u v : Vec m}
    (hf : ∀ j, Expect p (fun x => g x j) (u j))
    (hg : ∀ j, Expect p (fun x => g x j ^ 2) (v j)) (hn : 0 < n) (c : Vec m) :
    Expect (tensor p n) (fun x => sqDist (average g n x) c)
      (sqDist u c + (∑ j, (v j-u j^2))/n) := by
  have h := xp_sum Finset.univ fun j _ => density_average_scalar hp (hf j) (hg j) hn (c j)
  rw [Finset.sum_add_distrib, ← Finset.sum_div] at h
  exact h

theorem density_sufficient {P : Θ → X → ℝ} {β : Θ → Vec m} {τ B V : ℝ} {g : X → Vec m}
    {u v : Θ → Vec m} (hp : ∀ a, IsPDF (P a)) (hm : Measurable g)
    (hf : ∀ a j, Expect (P a) (fun x => g x j) (u a j))
    (hg : ∀ a j, Expect (P a) (fun x => g x j ^ 2) (v a j))
    (hb : ∀ a, sqDist (u a) (β a) ≤ B) (hv : ∀ a, ∑ j, (v a j-u a j^2) ≤ V)
    (hn : 0 < n) (h : V ≤ (τ^2-B)*n) :
    densitySuccess β P τ n := by
  refine ⟨average g n, Measurable.of_eval (fun j => ?_), fun a => ?_⟩
  · unfold average
    fun_prop
  have he := density_average (hp a) (hf a) (hg a) hn (β a)
  refine ⟨he.int,he.val.trans_le ?_⟩
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  linarith [hb a, (div_le_iff₀ hn').mpr ((hv a).trans h)]

end Img.Proofs
