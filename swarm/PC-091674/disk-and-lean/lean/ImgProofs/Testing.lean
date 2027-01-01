import ImgProofs.Basic

/-! Overlap form of Le Cam's inequality, and finite product bounds. -/
noncomputable section
namespace Img.Proofs
variable {X Θ : Type} [Fintype X] {m n : ℕ} {p q : X → ℝ}

theorem overlap (hp : IsLaw p) (hq : IsLaw q) :
    ∑ x, min (p x) (q x) = 1 - tv p q := by
  have h : 2 * ∑ x, min (p x) (q x) = ∑ x, (p x + q x - |p x - q x|) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rcases le_total (p i) (q i) with hi|hi
    · rw [min_eq_left hi, abs_of_nonpos (sub_nonpos.mpr hi)]
      ring
    · rw [min_eq_right hi, abs_of_nonneg (sub_nonneg.mpr hi)]
      ring
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, hp.mass, hq.mass] at h
  unfold tv
  linarith

theorem midpoint (a b z : Vec m) : sqDist a b ≤ 2 * (sqDist z a + sqDist z b) := by
  unfold sqDist
  rw [← Finset.sum_add_distrib, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by nlinarith [sq_nonneg (2*z i - a i - b i)]

theorem le_cam (hp : IsLaw p) (hq : IsLaw q) (g : X → Vec m) (a b : Vec m) :
    (1 - tv p q) * sqDist a b ≤ 2 * (risk p g a + risk q g b) := by
  rw [← overlap hp hq]
  unfold risk ev
  rw [Finset.sum_mul, ← Finset.sum_add_distrib, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  calc
    _ ≤ min (p i) (q i) * (2 * (sqDist (g i) a + sqDist (g i) b)) :=
      mul_le_mul_of_nonneg_left (midpoint _ _ _) (le_min (hp.nonneg _) (hq.nonneg _))
    _ = 2 * (min (p i) (q i) * sqDist (g i) a + min (p i) (q i) * sqDist (g i) b) := by ring
    _ ≤ _ := by
      gcongr
      · exact sqDist_nn _ _
      · exact min_le_left _ _
      · exact sqDist_nn _ _
      · exact min_le_right _ _

theorem testing (hp : IsLaw p) (hq : IsLaw q) (g : X → Vec m) (a b : Vec m)
    (h : tv p q ≤ 1/2) : sqDist a b / 16 ≤ max (risk p g a) (risk q g b) := by
  have h' := mul_le_mul_of_nonneg_right (show 1/2 ≤ 1 - tv p q by linarith) (sqDist_nn a b)
  linarith [sqDist_nn a b, le_cam hp hq g a b, le_max_left (risk p g a) (risk q g b),
    le_max_right (risk p g a) (risk q g b)]

theorem tv_tensor (hp : IsLaw p) (hq : IsLaw q) (n : ℕ) :
    tv (tensor p n) (tensor q n) ≤ n * tv p q := by
  induction n with
  | zero => simp [tv, tensor]
  | succ n ih =>
    have hstep : tv (tensor p (n+1)) (tensor q (n+1)) ≤
        tv (tensor p n) (tensor q n) + tv p q := by
      unfold tv
      rw [sum_cons, ← add_div]
      apply div_le_div_of_nonneg_right _ (by norm_num)
      calc
        _ ≤ ∑ a, ∑ x, (p a * |tensor p n x - tensor q n x| + |p a - q a| * tensor q n x) := by
          refine Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun x _ => ?_
          rw [tensor_cons, tensor_cons, show p a * tensor p n x - q a * tensor q n x =
            p a * (tensor p n x - tensor q n x) + (p a - q a) * tensor q n x by ring]
          simpa only [abs_mul, abs_of_nonneg (hp.nonneg a),
            abs_of_nonneg ((tensor_law hq n).nonneg x)] using
            (abs_add_le (p a * (tensor p n x - tensor q n x)) ((p a - q a) * tensor q n x))
        _ = _ := by
          simp only [Finset.sum_add_distrib, ← Finset.mul_sum, (tensor_law hq n).mass, mul_one,
            ← Finset.sum_mul, hp.mass, one_mul]
    push_cast
    linarith

theorem chi_nn (p : X → ℝ) (hq : IsLaw q) : 0 ≤ chiSq p q :=
  Finset.sum_nonneg fun i _ => div_nonneg (sq_nonneg _) (hq.nonneg i)

theorem chi_id (hp : IsLaw p) (hq : IsLaw q) (hac : Dominated p q) :
    1 + chiSq p q = ∑ x, p x ^ 2 / q x := by
  have h : chiSq p q = ∑ x, (p x ^ 2 / q x - 2 * p x + q x) := by
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases hi : q i = 0
    · simp [hac i hi, hi]
    · field_simp
      ring
  rw [h, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hp.mass, hq.mass]
  ring

theorem chi_tensor (hp : IsLaw p) (hq : IsLaw q) (hac : Dominated p q) (n : ℕ) :
    1 + chiSq (tensor p n) (tensor q n) = (1 + chiSq p q)^n := by
  rw [chi_id (tensor_law hp n) (tensor_law hq n) (tensor_dom hac n), chi_id hp hq hac,
    ← tensor_sum (fun x => p x ^ 2 / q x)]
  simp only [tensor, Finset.prod_div_distrib, Finset.prod_pow]

theorem tv_chi (hq : IsLaw q) (hac : Dominated p q) :
    tv p q ≤ Real.sqrt (chiSq p q) / 2 := by
  unfold tv chiSq
  apply div_le_div_of_nonneg_right _ (by norm_num)
  have h := Real.sum_sqrt_mul_sqrt_le (f := q) (g := fun i => (p i - q i)^2 / q i)
    Finset.univ hq.nonneg (fun i => div_nonneg (sq_nonneg _) (hq.nonneg i))
  rw [hq.mass, Real.sqrt_one, one_mul] at h
  refine le_trans (le_of_eq ?_) h
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases hi : q i = 0
  · simp [hi, hac i hi]
  · rw [← Real.sqrt_mul (hq.nonneg i), mul_div_cancel₀ _ hi, Real.sqrt_sq_eq_abs]

theorem chi_test (hp : IsLaw p) (hq : IsLaw q) (hac : Dominated p q)
    (h : n * chiSq p q ≤ Real.log 2) : tv (tensor p n) (tensor q n) ≤ 1/2 := by
  have hc := chi_nn p hq
  have hbound : 1 + chiSq (tensor p n) (tensor q n) ≤ 2 := by
    rw [chi_tensor hp hq hac]
    calc
      _ ≤ Real.exp (chiSq p q) ^ n := pow_le_pow_left₀ (by positivity)
        (by rw [add_comm]; exact Real.add_one_le_exp _) _
      _ = Real.exp (n * chiSq p q) := (Real.exp_nat_mul _ n).symm
      _ ≤ Real.exp (Real.log 2) := Real.exp_le_exp.mpr h
      _ = 2 := Real.exp_log (by norm_num)
  apply (tv_chi (tensor_law hq n) (tensor_dom hac n)).trans
  exact div_le_div_of_nonneg_right (Real.sqrt_le_iff.mpr ⟨by norm_num, by linarith⟩) (by norm_num)

/-- Every successful procedure must distinguish the two objects. -/
theorem distinguish {β : Θ → Vec m} {τ : ℝ} {a b : Θ}
    (hsep : 16 * τ^2 < sqDist (β a) (β b)) {E : Experiment Θ} (hv : E.Valid)
    {g : E.X → Vec m} (hg : worst β E g ≤ ENNReal.ofReal (τ^2)) :
    1/2 < tv (E.p a) (E.p b) := by
  by_contra! h
  have hr := (worst_le (sq_nonneg τ)).mp hg
  linarith [(testing (hv a) (hv b) g (β a) (β b) h).trans (max_le (hr a) (hr b))]

theorem camera_necessary {β : Θ → Vec m} {τ : ℝ} {a b : Θ}
    (hsep : 16 * τ^2 < sqDist (β a) (β b)) {E : Experiment Θ} (hv : E.Valid)
    (hac : Dominated (E.p a) (E.p b)) (hs : succeeds β (repeated E) τ n) :
    Real.log 2 < n * chiSq (E.p a) (E.p b) := by
  obtain ⟨F, hF, hvF, g, hg⟩ := hs
  change F = repeatExp E n at hF
  subst F
  by_contra! hc
  exact (distinguish hsep hvF hg).not_ge (chi_test (hv a) (hv b) hac hc)

end Img.Proofs
