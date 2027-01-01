import ImgProofs.Regular
import ImgProofs.Scales
import ImgProofs.Inverse

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ} {δ : ℝ} {f g p : ℝ → ℝ}

theorem wPair_sub (hd : Width δ) (hp : Regular δ p) (hf : Regular δ f) (hg : Regular δ g) :
    wPair δ p (fun x => f x - g x) = wPair δ p f - wPair δ p g := by
  simp only [wPair,mul_sub]
  exact integral_sub (wPair_int hd hp hf) (wPair_int hd hp hg)

theorem wPair_syn (hd : Width δ) (hp : Regular δ p) (v : Vec m) :
    wPair δ p (synthesis δ v) = dot (fun i => wPair δ p (signColumn δ (degree i))) v := by
  have hi (i : Fin m) : Integrable
      (fun x => noiseWeight δ x * p x * (v i * signColumn δ (degree i) x)) :=
    wPair_int hd hp ((regular_column hd _).mul _)
  simp only [wPair,synthesis,Finset.mul_sum]
  rw [integral_finsetSum _ (fun i _ => hi i)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← integral_mul_const]
  exact integral_congr_ae (ae_of_all _ fun _ => by ring)

theorem wPair_gram (hd : Width δ) (v y : Vec m) :
    wPair δ (synthesis δ v) (synthesis δ y) = dot (act (wGram m δ) v) y := by
  rw [wPair_syn hd (regular_syn hd _)]
  congr 1
  funext i
  rw [wPair_symm,wPair_syn hd (regular_column hd _)]
  rfl

theorem wGram_solve (hd : Width δ)
    (h : ∀ v : Vec m, wEnergy δ (synthesis δ v) = 0 → v = 0) :
    ∃ A : Square m, ∀ j, act (wGram m δ) (A j) = thetaC m j := by
  let G := wGram m δ
  have hinj : Function.Injective (act G) := by
    intro u v he
    apply sub_eq_zero.mp
    apply h
    rw [← wPair_self,wPair_gram hd,act_sub,he,sub_self]
    simp [dot]
  let T : Vec m →ₗ[ℝ] Vec m :=
    { toFun := act G
      map_add' := by intros; ext; simp [act, dot, mul_add, Finset.sum_add_distrib]
      map_smul' := by intros; ext; simp [act, dot, Finset.mul_sum, mul_left_comm] }
  have hs : Function.Surjective (act G) := LinearMap.surjective_of_injective (f:=T) hinj
  choose A ha using fun i => hs (thetaC m i)
  exact ⟨A,ha⟩

theorem wGram_duals (hd : Width δ) {D : ℝ} (hD : 0 ≤ D)
    (h : ∀ v : Vec m, wEnergy δ (synthesis δ v) = 0 → v = 0)
    (hl : ∀ (j : Fin m) (v : Vec m), dot (thetaC m j) v ^ 2 ≤
      (1/2:ℝ)^gap j * D * wEnergy δ (synthesis δ v)) :
    ∃ A : Square m, (∀ j, act (wGram m δ) (A j) = thetaC m j) ∧
      (∑ j, wEnergy δ (synthesis δ (A j))) ≤ 2 * D := by
  obtain ⟨A,ha⟩ := wGram_solve hd h
  refine ⟨A,ha,?_⟩
  apply le_trans _ (mul_le_mul_of_nonneg_right (geom_sum_half m) hD)
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun j _ => ?_
  have he := hl j (A j)
  rw [← ha j,← wPair_gram hd,wPair_self] at he
  by_cases hh : wEnergy δ (synthesis δ (A j)) = 0
  · rw [hh]
    positivity
  rw [sq] at he
  exact le_of_mul_le_mul_right he (lt_of_le_of_ne (wEnergy_nn _ _) (Ne.symm hh))

theorem score_mean (hd : Width δ) (hp : Regular δ p) (v : Vec m) :
    Expect p (wScore δ v) (wPair δ (synthesis δ v) p) := by
  have he (x) : p x * wScore δ v x = noiseWeight δ x * synthesis δ v x * p x := mul_comm _ _
  constructor
  · simp only [he]
    exact wPair_int hd (regular_syn hd _) hp
  · simp only [expectation,wPair,he]

theorem score_sq (hd : Width δ) (a : Source) (v : Vec m) :
    ∃ r, Expect (lineImage δ a) (fun x => wScore δ v x ^ 2) r ∧
      r ≤ 8 * wEnergy δ (synthesis δ v) := by
  have h (x : ℝ) : lineImage δ a x * wScore δ v x ^ 2 ≤
      8 * (noiseWeight δ x * synthesis δ v x ^ 2) := by
    apply le_trans _ (mul_le_mul_of_nonneg_right (line_weight hd a x)
      (mul_nonneg (weight_nn _ _) (sq_nonneg (synthesis δ v x))))
    unfold wScore
    exact le_of_eq (by ring)
  have hi := (wEnergy_int hd (regular_syn hd v)).const_mul 8
  have hc : Continuous (wScore δ v) := (weight_cont hd).mul (regular_syn hd _).cont
  have hint : Integrable (fun x => lineImage δ a x * wScore δ v x ^ 2) := by
    refine hi.mono' ((image_cont δ a).mul (hc.pow 2)).aestronglyMeasurable
      (ae_of_all _ fun x => ?_)
    rw [norm_eq_abs, abs_of_nonneg (mul_nonneg ((line_density (line_transfer _) a).nonneg _)
      (sq_nonneg _))]
    exact h x
  refine ⟨_,⟨hint,rfl⟩,?_⟩
  rw [wEnergy, ← integral_const_mul]
  exact integral_mono hint hi h

end Img.Proofs
