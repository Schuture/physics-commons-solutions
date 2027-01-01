import ImgProofs.Weight

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ} {δ : ℝ} {f g : ℝ → ℝ}
attribute [local instance] arcsine_prob

structure Regular (δ : ℝ) (f : ℝ → ℝ) : Prop where
  cont : Continuous f
  int : Integrable f
  wt : ∃ M, ∀ x, noiseWeight δ x * |f x| ≤ M

theorem regular_image (hd : Width δ) (a : Source) : Regular δ (lineImage δ a) := by
  refine ⟨image_cont _ _,image_int _ _,8,fun x => ?_⟩
  rw [abs_of_nonneg ((line_density (line_transfer δ) a).nonneg _)]
  exact line_weight hd _ _

theorem regular_base (hd : Width δ) : Regular δ (baseLine δ) := by
  obtain ⟨a,_,ha⟩ := base_source
  rw [← ha]
  exact regular_image hd _

theorem Regular.add (hf : Regular δ f) (hg : Regular δ g) :
    Regular δ (fun x => f x + g x) := by
  obtain ⟨M,hM⟩ := hf.wt
  obtain ⟨N,hN⟩ := hg.wt
  refine ⟨hf.cont.add hg.cont,hf.int.add hg.int,M+N,fun x => ?_⟩
  apply (mul_le_mul_of_nonneg_left (abs_add_le _ _) (weight_nn δ x)).trans
  rw [mul_add]
  exact add_le_add (hM x) (hN x)

theorem Regular.mul (hf : Regular δ f) (c : ℝ) : Regular δ (fun x => c * f x) := by
  obtain ⟨M,hM⟩ := hf.wt
  refine ⟨continuous_const.mul hf.cont,hf.int.const_mul c,|c| * M,fun x => ?_⟩
  rw [abs_mul,mul_left_comm]
  exact mul_le_mul_of_nonneg_left (hM x) (abs_nonneg _)

theorem Regular.sub (hf : Regular δ f) (hg : Regular δ g) :
    Regular δ (fun x => f x - g x) := by
  simpa only [neg_one_mul,← sub_eq_add_neg] using hf.add (hg.mul (-1))

theorem regular_sum {I : Type} (s : Finset I) (F : I → ℝ → ℝ) (h : ∀ i, Regular δ (F i)) :
    Regular δ (fun x => ∑ i ∈ s, F i x) := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    exact ⟨continuous_const,integrable_zero _ _ _,0,by simp⟩
  | @insert i s hi ih =>
    simp only [Finset.sum_insert hi]
    exact (h i).add ih

theorem column_abs (δ : ℝ) (j : ℕ) (x : ℝ) :
    |signColumn δ j x| ≤ (3/2)*baseLine δ x := by
  rw [signColumn,baseLine,← arc_mul]
  exact (abs_integral_le_integral_abs).trans
    (arc_mono ((chebC_cont _).mul (psf_cont _ _)).abs (continuous_const.mul (psf_cont _ _))
      fun u => by
        rw [Pi.mul_apply,abs_mul,abs_of_nonneg (show 0 ≤ slitPSF δ x u.val from base_pos _)]
        exact mul_le_mul_of_nonneg_right (chebC_abs _ _) (base_pos _))

theorem column_cont (δ : ℝ) (j : ℕ) : Continuous (signColumn δ j) := by
  have hc : Continuous (fun z : ℝ × Point => chebC j z.2.val * slitPSF δ z.1 z.2.val) :=
    ((chebC_cont j).comp (continuous_subtype_val.comp continuous_snd)).mul (psf_cont_both δ)
  have h := continuous_parametric_integral_of_continuous (μ:=arcsine)
    (f:=fun x (u : Point) => chebC j u.val * slitPSF δ x u.val) hc isCompact_univ
  rw [Measure.restrict_univ] at h
  exact h

theorem regular_column (hd : Width δ) (j : ℕ) : Regular δ (signColumn δ j) := by
  refine ⟨column_cont δ j,?_,12,?_⟩
  · exact ((regular_base hd).int.const_mul (3/2)).mono'
      (column_cont δ j).aestronglyMeasurable (ae_of_all _ fun x => by
        rw [norm_eq_abs]; exact column_abs _ _ _)
  intro x
  apply (mul_le_mul_of_nonneg_left (column_abs δ j x) (weight_nn δ x)).trans
  rw [mul_left_comm]
  obtain ⟨a,_,ha⟩ := base_source
  rw [← ha]
  linarith [line_weight hd a x]

theorem regular_syn (hd : Width δ) (v : Vec m) : Regular δ (synthesis δ v) :=
  regular_sum _ (fun i x => v i * signColumn δ (degree i) x)
    (fun _ => (regular_column hd _).mul _)

theorem regular_rem (hd : Width δ) (a : Source) (v : Vec m) : Regular δ (remainder δ a v) :=
  ((regular_image hd a).sub (regular_base hd)).sub (regular_syn hd _)

theorem wPair_int (hd : Width δ) (hf : Regular δ f) (hg : Regular δ g) :
    Integrable (fun x => noiseWeight δ x * f x * g x) := by
  obtain ⟨M,hM⟩ := hf.wt
  refine (hg.int.abs.const_mul M).mono'
    (((weight_cont hd).mul hf.cont).mul hg.cont).aestronglyMeasurable (ae_of_all _ fun x => ?_)
  rw [norm_eq_abs,abs_mul,abs_mul,abs_of_nonneg (weight_nn _ _)]
  exact mul_le_mul_of_nonneg_right (hM x) (abs_nonneg _)

theorem wEnergy_int (hd : Width δ) (hf : Regular δ f) :
    Integrable (fun x => noiseWeight δ x * f x^2) := by
  simpa only [mul_assoc,sq] using wPair_int hd hf hf

theorem wEnergy_nn (δ : ℝ) (f : ℝ → ℝ) : 0 ≤ wEnergy δ f :=
  integral_nonneg (fun _ => mul_nonneg (weight_nn _ _) (sq_nonneg _))

theorem wPair_symm (δ : ℝ) (f g : ℝ → ℝ) : wPair δ f g = wPair δ g f :=
  integral_congr_ae (ae_of_all _ fun _ => mul_right_comm _ _ _)

theorem wPair_self (δ : ℝ) (f : ℝ → ℝ) : wPair δ f f = wEnergy δ f := by
  simp only [wPair,wEnergy,sq,mul_assoc]

theorem wPair_sq (hd : Width δ) (hf : Regular δ f) (hg : Regular δ g) :
    wPair δ f g ^ 2 ≤ wEnergy δ f * wEnergy δ g := by
  have h (t : ℝ) :
      0 ≤ wEnergy δ f * (t*t) + (2*wPair δ f g)*t + wEnergy δ g := by
    rw [wEnergy,wEnergy,wPair,← integral_mul_const,← integral_const_mul,← integral_mul_const,
      ← integral_add ((wEnergy_int hd hf).mul_const _)
        (((wPair_int hd hf hg).const_mul _).mul_const _),
      ← integral_add (f:=fun x => noiseWeight δ x * f x^2 * (t*t) + 2 * (noiseWeight δ x * f x * g x) * t) (((wEnergy_int hd hf).mul_const _).add
        (((wPair_int hd hf hg).const_mul _).mul_const _)) (wEnergy_int hd hg)]
    apply integral_nonneg
    intro x
    exact le_trans (mul_nonneg (weight_nn δ x) (sq_nonneg (f x*t+g x))) (by ring_nf; exact le_rfl)
  have hh := discrim_le_zero h
  unfold discrim at hh
  linarith

end Img.Proofs
