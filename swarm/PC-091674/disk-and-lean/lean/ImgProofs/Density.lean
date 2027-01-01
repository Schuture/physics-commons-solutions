import ImgDefs.Density
import ImgProofs.Testing

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {X Θ : Type} [MeasureSpace X] {m n : ℕ} {p q f g : X → ℝ} {a b : ℝ}

theorem density_minimum {β : Θ → Vec m} {P : Θ → X → ℝ} {τ : ℝ}
    (h : ∃ n, densitySuccess β P τ n) :
    IsLeast {n | densitySuccess β P τ n} (densityPhotons β P τ) :=
  ⟨Nat.sInf_mem h, fun _ hx => Nat.sInf_le hx⟩

theorem xp_const (hp : IsPDF p) (a : ℝ) : Expect p (fun _ => a) a :=
  ⟨hp.int.mul_const a, by rw [expectation, integral_mul_const, hp.mass, one_mul]⟩

theorem xp_sub (hf : Expect p f a) (hg : Expect p g b) :
    Expect p (fun x => f x - g x) (a-b) := by
  constructor
  · simp only [mul_sub]
    exact hf.int.sub hg.int
  · simp only [expectation,mul_sub, integral_sub hf.int hg.int]
    exact congrArg₂ (· - ·) hf.val hg.val

theorem xp_add (hf : Expect p f a) (hg : Expect p g b) :
    Expect p (fun x => f x + g x) (a+b) := by
  constructor
  · simp only [mul_add]
    exact hf.int.add hg.int
  · simp only [expectation,mul_add, integral_add hf.int hg.int]
    exact congrArg₂ (· + ·) hf.val hg.val

theorem xp_mul (c : ℝ) (hf : Expect p f a) :
    Expect p (fun x => c * f x) (c*a) := by
  constructor
  · simp only [mul_left_comm _ c]
    exact hf.int.const_mul c
  · unfold expectation
    simp only [mul_left_comm _ c]
    rw [integral_const_mul, ← hf.val]
    rfl

theorem xp_sum {ι : Type} (s : Finset ι) {F : ι → X → ℝ} {c : ι → ℝ}
    (h : ∀ i ∈ s, Expect p (F i) (c i)) :
    Expect p (fun x => ∑ i ∈ s, F i x) (∑ i ∈ s, c i) := by
  have hi (i) (h' : i ∈ s) := (h i h').int
  constructor
  · simp only [Finset.mul_sum]
    exact integrable_finsetSum _ hi
  · simp only [expectation, Finset.mul_sum]
    rw [integral_finsetSum _ hi]
    exact Finset.sum_congr rfl fun i h' => (h i h').val

theorem xp_congr (hf : Expect p f a) (h : ∀ x, f x = g x) (he : a=b) :
    Expect p g b := funext h ▸ he ▸ hf

variable [SigmaFinite (volume : Measure X)]

theorem density_tensor (hp : IsPDF p) (n : ℕ) : IsPDF (tensor p n) := by
  refine ⟨fun x => Finset.prod_nonneg (fun i _ => hp.nonneg (x i)),?_,?_⟩
  · exact Integrable.fintype_prod (f := fun _ : Fin n => p) (μ := fun _ => volume)
      (fun _ => hp.int)
  · simp [tensor,integral_fintype_prod_volume_eq_pow,hp.mass]

theorem xp_prod {F : Fin n → X → ℝ} {c : Fin n → ℝ} (h : ∀ i, Expect p (F i) (c i)) :
    Expect (tensor p n) (fun x => ∏ i, F i (x i)) (∏ i, c i) := by
  constructor
  · simp only [tensor, ← Finset.prod_mul_distrib]
    exact Integrable.fintype_prod (f := fun i : Fin n => fun x => p x * F i x)
      (μ := fun _ => volume) (fun i => (h i).int)
  · simp only [tensor, expectation, ← Finset.prod_mul_distrib]
    rw [integral_fintype_prod_volume_eq_prod (E := fun _ : Fin n => X)
      (fun i x => p x * F i x)]
    exact Finset.prod_congr rfl fun i _ => (h i).val

end Img.Proofs
