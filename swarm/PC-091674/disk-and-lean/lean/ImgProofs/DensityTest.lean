import ImgProofs.Density

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {X Θ : Type} [MeasureSpace X] {m n : ℕ} {p q : X → ℝ}

theorem density_le_cam (hp : IsPDF p) (hq : IsPDF q)
    {g : X → Vec m} {a b : Vec m}
    (ha : Integrable (fun x => p x * sqDist (g x) a))
    (hb : Integrable (fun x => q x * sqDist (g x) b)) :
    (1 - densityTV p q) * sqDist a b ≤ 2 * (densityRisk p g a + densityRisk q g b) := by
  have hi := (hp.int.sub hq.int).abs
  have h := integral_mono (((hp.int.add hq.int).sub hi).mul_const (sqDist a b))
    ((ha.add hb).const_mul 4) (by
      intro x
      have h1 : p x + q x - |p x - q x| = 2 * min (p x) (q x) := by
        rcases le_total (p x) (q x) with h|h
        · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
          ring
        · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
          ring
      change (p x + q x - |p x - q x|) * _ ≤ 4 * (p x * _ + q x * _)
      rw [h1]
      have h2 := mul_le_mul_of_nonneg_left (midpoint a b (g x))
        (le_min (hp.nonneg x) (hq.nonneg x))
      have h3 := mul_le_mul_of_nonneg_right (min_le_left (p x) (q x)) (sqDist_nn (g x) a)
      have h4 := mul_le_mul_of_nonneg_right (min_le_right (p x) (q x)) (sqDist_nn (g x) b)
      linarith only [h2,h3,h4])
  erw [integral_mul_const, integral_const_mul, integral_sub (hp.int.add hq.int) hi,
    integral_add hp.int hq.int,integral_add ha hb,hp.mass,hq.mass] at h
  unfold densityTV densityRisk expectation
  simp only [Pi.sub_apply] at h
  linarith only [h]

theorem chi_as_ratio (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => (p x - q x)^2 / q x)) :
    Integrable (fun x => p x^2/q x) ∧ (∫ x, p x^2/q x) = 1 + chiInt p q := by
  have he : (fun x => p x^2/q x) = fun x => (p x-q x)^2/q x + 2*p x - q x := by
    funext x
    have h := hpos x
    field_simp
    ring
  rw [he]
  refine ⟨(hi.add (hp.int.const_mul _)).sub hq.int,?_⟩
  erw [integral_sub (hi.add (hp.int.const_mul _)) hq.int,
    integral_add hi (hp.int.const_mul _), integral_const_mul, hp.mass,hq.mass, chiInt]
  ring

theorem ratio_as_chi (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => p x^2/q x)) :
    Integrable (fun x => (p x-q x)^2/q x) := by
  have he : (fun x => (p x-q x)^2/q x) = fun x => p x^2/q x - 2*p x + q x := by
    funext x
    have h := hpos x
    field_simp
    ring
  rw [he]
  exact (hi.sub (hp.int.const_mul _)).add hq.int

theorem density_tv_chi (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => (p x - q x)^2 / q x)) :
    densityTV p q ≤ Real.sqrt (chiInt p q) / 2 := by
  let c := ∫ x, |p x-q x|
  have h := integral_mono (((hp.int.sub hq.int).abs).const_mul (2*c))
    (hi.add (hq.int.const_mul (c^2))) (by
      intro x
      change 2*c*|p x-q x| ≤ (p x-q x)^2/q x + c^2 * q x
      rw [← sub_le_iff_le_add, le_div_iff₀ (hpos x)]
      nlinarith only [sq_nonneg (|p x-q x| - c*q x), sq_abs (p x-q x)])
  erw [integral_const_mul,integral_add hi (hq.int.const_mul _),integral_const_mul,hq.mass] at h
  change c/2 ≤ _
  apply div_le_div_of_nonneg_right _ (by norm_num)
  apply Real.le_sqrt_of_sq_le
  unfold chiInt
  unfold c at *
  simp only [Pi.sub_apply] at h
  linarith only [h]

variable [SigmaFinite (volume : Measure X)]

theorem density_chi_tensor (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => (p x - q x)^2 / q x)) (n : ℕ) :
    Integrable (fun x => (tensor p n x - tensor q n x)^2 / tensor q n x) ∧
    1 + chiInt (tensor p n) (tensor q n) = (1 + chiInt p q)^n := by
  obtain ⟨hi',he⟩ := chi_as_ratio hp hq hpos hi
  have heq : (fun x => tensor p n x ^ 2 / tensor q n x) =
      fun x : Fin n → X => ∏ i, p (x i)^2/q (x i) := by
    simp only [tensor,Finset.prod_div_distrib,Finset.prod_pow]
  have hpos' : ∀ x, 0 < tensor q n x :=
    fun x => Finset.prod_pos (fun _ _ => hpos _)
  have hi'' := ratio_as_chi (density_tensor hp n) (density_tensor hq n) hpos' (by
    rw [heq]
    exact Integrable.fintype_prod (f := fun _ : Fin n => fun x => p x^2/q x)
      (μ := fun _ => volume) (fun _ => hi'))
  refine ⟨hi'',?_⟩
  rw [← (chi_as_ratio (density_tensor hp n) (density_tensor hq n) hpos' hi'').2,
    heq, integral_fintype_prod_volume_eq_pow (ι := Fin n) (fun x => p x^2/q x), Fintype.card_fin, he]

theorem density_chi_test (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => (p x - q x)^2 / q x))
    (h : n * chiInt p q ≤ Real.log 2) :
    densityTV (tensor p n) (tensor q n) ≤ 1/2 := by
  obtain ⟨hi',he⟩ := density_chi_tensor hp hq hpos hi n
  have hc : 0 ≤ chiInt p q :=
    integral_nonneg fun x => div_nonneg (sq_nonneg _) (hq.nonneg x)
  have hbound : 1 + chiInt (tensor p n) (tensor q n) ≤ 2 := by
    rw [he]
    calc
      _ ≤ Real.exp (chiInt p q) ^ n := pow_le_pow_left₀ (by positivity)
        (by rw [add_comm]; exact Real.add_one_le_exp _) _
      _ = Real.exp (n * chiInt p q) := (Real.exp_nat_mul _ n).symm
      _ ≤ Real.exp (Real.log 2) := Real.exp_le_exp.mpr h
      _ = 2 := Real.exp_log (by norm_num)
  apply (density_tv_chi (density_tensor hp n) (density_tensor hq n)
    (fun x => Finset.prod_pos (fun _ _ => hpos _)) hi').trans
  exact div_le_div_of_nonneg_right (Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith⟩) (by norm_num)

theorem density_necessary {β : Θ → Vec m} {τ : ℝ} {a b : Θ} {P : Θ → X → ℝ}
    (hsep : 16 * τ^2 < sqDist (β a) (β b)) (hp : IsPDF (P a)) (hq : IsPDF (P b))
    (hpos : ∀ x, 0 < P b x) (hi : Integrable (fun x => (P a x-P b x)^2/P b x))
    (hs : densitySuccess β P τ n) : Real.log 2 < n * chiInt (P a) (P b) := by
  obtain ⟨g,_,hg⟩ := hs
  by_contra! h
  have htv := density_chi_test hp hq hpos hi h
  have htest := density_le_cam (density_tensor hp n) (density_tensor hq n)
    (g := g) (a := β a) (b := β b) (hg a).1 (hg b).1
  have h1 := mul_le_mul_of_nonneg_right htv (sqDist_nn (β a) (β b))
  linarith only [h1, htest, (hg a).2, (hg b).2, hsep, sq_nonneg τ]

end Img.Proofs
