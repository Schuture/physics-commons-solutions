import Efimov


section

/-! Proved facts about the definitions in `Efimov.lean`: the convention, existence and uniqueness of
the exponent, existence of critical potentials, elementary properties of the min-max levels, and
the implications between the milestones. -/

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal NNReal

namespace Efimov

theorem convention : Convention := by
  rintro ⟨x, y⟩
  refine ⟨Prod.ext ?_ ?_, ?_, ?_, ?_⟩ <;> simp only [exchange] <;> module

/-! ### The exponent -/

theorem sinh_convex : ConvexOn ℝ (Set.Ici 0) Real.sinh := by
  apply MonotoneOn.convexOn_of_deriv (convex_Ici 0) Real.continuous_sinh.continuousOn
    Real.differentiable_sinh.differentiableOn
  rw [Real.deriv_sinh, interior_Ici]
  intro a ha b hb hab
  exact Real.cosh_le_cosh.2 (by rwa [abs_of_pos ha, abs_of_pos hb])

theorem mul_sinh_le {a b : ℝ} (hb : 0 ≤ b) (hab : b ≤ a) : a * Real.sinh b ≤ b * Real.sinh a := by
  rcases (hb.trans hab).eq_or_lt with h | ha
  · obtain rfl : b = 0 := le_antisymm (h ▸ hab) hb
    simp
  have := sinh_convex.2 (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 ha.le) (sub_nonneg.2 ((div_le_one ha).2 hab))
    (div_nonneg hb ha.le) (by ring : 1 - b / a + b / a = 1)
  simp only [smul_eq_mul, mul_zero, zero_add, Real.sinh_zero, div_mul_cancel₀ b ha.ne'] at this
  calc a * Real.sinh b ≤ a * (b / a * Real.sinh a) := by gcongr
    _ = b * Real.sinh a := by field_simp

/-- With `u = π s / 6` the exponent equation reads `u (4 cosh² u - 3) cosh u = K sinh u`. -/
theorem exponent_iff (s : ℝ) : IsEfimovExponent s ↔ 0 < s ∧
    s * ((4 * Real.cosh (Real.pi * s / 6) ^ 2 - 3) * Real.cosh (Real.pi * s / 6)) =
      8 / √3 * Real.sinh (Real.pi * s / 6) := by
  have h : Real.cosh (Real.pi * s / 2) =
      (4 * Real.cosh (Real.pi * s / 6) ^ 2 - 3) * Real.cosh (Real.pi * s / 6) := by
    rw [show Real.pi * s / 2 = 3 * (Real.pi * s / 6) by ring, Real.cosh_three_mul]; ring
  rw [IsEfimovExponent, h]

theorem exponent_not_lt {s t : ℝ} (hs : IsEfimovExponent s) (ht : IsEfimovExponent t) : ¬ s < t := by
  intro hst
  rw [exponent_iff] at hs ht
  obtain ⟨hs0, hs⟩ := hs
  obtain ⟨ht0, ht⟩ := ht
  have hp := Real.pi_pos
  set u := Real.pi * s / 6 with hu
  set v := Real.pi * t / 6 with hv
  have hu0 : 0 < u := by positivity
  have huv : u < v := by rw [hu, hv]; gcongr
  have hSu : 0 < Real.sinh u := Real.sinh_pos_iff.2 hu0
  have hSv : 0 < Real.sinh v := Real.sinh_pos_iff.2 (hu0.trans huv)
  have hcu := Real.cosh_pos u
  have hcv := Real.cosh_pos v
  have hc : Real.cosh u < Real.cosh v :=
    Real.cosh_lt_cosh.2 (by rwa [abs_of_pos hu0, abs_of_pos (hu0.trans huv)])
  have h1u := Real.one_le_cosh u
  -- tanh v / v ≤ tanh u / u
  have key : u * (Real.sinh v * Real.cosh u) ≤ v * (Real.sinh u * Real.cosh v) := by
    have h := mul_sinh_le (a := v + u) (b := v - u) (by linarith) (by linarith)
    rw [Real.sinh_add, Real.sinh_sub] at h
    nlinarith
  have key' : s * (Real.sinh v * Real.cosh u) ≤ t * (Real.sinh u * Real.cosh v) := by
    have : Real.pi / 6 * (s * (Real.sinh v * Real.cosh u)) ≤
        Real.pi / 6 * (t * (Real.sinh u * Real.cosh v)) := by
      calc _ = u * (Real.sinh v * Real.cosh u) := by rw [hu]; ring
        _ ≤ _ := key
        _ = _ := by rw [hv]; ring
    exact le_of_mul_le_mul_left this (by positivity)
  have cross : s * ((4 * Real.cosh u ^ 2 - 3) * Real.cosh u) * Real.sinh v =
      t * ((4 * Real.cosh v ^ 2 - 3) * Real.cosh v) * Real.sinh u := by rw [hs, ht]; ring
  have hpos : 0 < t * (Real.sinh u * Real.cosh v) := by positivity
  have hA : 0 < 4 * Real.cosh u ^ 2 - 3 := by nlinarith
  have hAB : 4 * Real.cosh u ^ 2 - 3 < 4 * Real.cosh v ^ 2 - 3 := by nlinarith
  have := mul_le_mul_of_nonneg_left key' hA.le
  have := mul_lt_mul_of_pos_right hAB hpos
  nlinarith

theorem exponent_unique {s t : ℝ} (hs : IsEfimovExponent s) (ht : IsEfimovExponent t) : s = t :=
  le_antisymm (not_lt.1 (exponent_not_lt ht hs)) (not_lt.1 (exponent_not_lt hs ht))

theorem exponent_exists : ∃ s, IsEfimovExponent s := by
  have hp := Real.pi_gt_d2
  have hp' := Real.pi_lt_d2
  have h3 : (0 : ℝ) < √3 := by positivity
  have h3s : √3 * √3 = 3 := Real.mul_self_sqrt (by norm_num)
  have h3a : √3 < 1.7321 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have h3b : (1.732 : ℝ) < √3 := by rw [Real.lt_sqrt (by norm_num)]; norm_num
  let g : ℝ → ℝ := fun s =>
    √3 * (s * Real.cosh (Real.pi * s / 2)) - 8 * Real.sinh (Real.pi * s / 6)
  have hg : Continuous g := by
    have := Real.continuous_cosh
    have := Real.continuous_sinh
    fun_prop
  have lo : g (1 / 2) ≤ 0 := by
    have h1 : Real.cosh (Real.pi * (1 / 2) / 2) ≤ 1.48 := by
      refine (Real.cosh_le_exp_half_sq _).trans ?_
      have hx : (Real.pi * (1 / 2) / 2) ^ 2 / 2 ≤ 0.32 := by nlinarith
      refine (Real.exp_le_exp.2 hx).trans ?_
      have := Real.add_one_le_exp (-0.32 : ℝ)
      rw [show (0.32 : ℝ) = -(-0.32) by norm_num, Real.exp_neg]
      refine (inv_anti₀ (by norm_num) this).trans (by norm_num)
    have h2 : Real.pi * (1 / 2) / 6 ≤ Real.sinh (Real.pi * (1 / 2) / 6) :=
      Real.self_le_sinh_iff.2 (by positivity)
    have h4 := Real.cosh_pos (Real.pi * (1 / 2) / 2)
    simp only [g]
    nlinarith
  have hi : 0 ≤ g 2 := by
    have h1 : (1 : ℝ) ≤ Real.pi * 2 / 6 := by linarith
    have h2 : Real.pi * 2 / 6 ≤ Real.sinh (Real.pi * 2 / 6) := Real.self_le_sinh_iff.2 (by linarith)
    have h4 := Real.cosh_sq (Real.pi * 2 / 6)
    have h5 : Real.sinh (Real.pi * 2 / 6) < Real.cosh (Real.pi * 2 / 6) := Real.sinh_lt_cosh _
    have h6 : Real.cosh (Real.pi * 2 / 2) =
      (4 * Real.cosh (Real.pi * 2 / 6) ^ 2 - 3) * Real.cosh (Real.pi * 2 / 6) := by
      rw [show Real.pi * 2 / 2 = 3 * (Real.pi * 2 / 6) by ring, Real.cosh_three_mul]; ring
    simp only [g]
    rw [h6]
    set c := Real.cosh (Real.pi * 2 / 6)
    set S := Real.sinh (Real.pi * 2 / 6)
    have hS : 1 ≤ S := h1.trans h2
    have h7 : 5 ≤ 4 * c ^ 2 - 3 := by nlinarith
    have h8 : 5 * c ≤ (4 * c ^ 2 - 3) * c := by nlinarith
    nlinarith
  obtain ⟨s, hs, hs0⟩ := intermediate_value_Icc (by norm_num : (1 / 2 : ℝ) ≤ 2) hg.continuousOn
    (Set.mem_Icc.2 ⟨lo, hi⟩)
  refine ⟨s, by linarith [hs.1], ?_⟩
  simp only [g] at hs0
  rw [div_mul_eq_mul_div, eq_div_iff h3.ne']
  linarith

/-! ### Critical potentials exist -/

section critical

variable {f : Space → ℝ}

theorem integrable_grad (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) :
    Integrable (fun x => ‖fderiv ℝ f x‖ ^ 2) := by
  have h1 : Continuous (fun x => ‖fderiv ℝ f x‖ ^ 2) :=
    ((hf.continuous_fderiv (by simp)).norm).pow 2
  refine h1.integrable_of_hasCompactSupport ?_
  exact (hc.fderiv ℝ).comp_left (g := fun L : Space →L[ℝ] ℝ => ‖L‖ ^ 2) (by simp)

theorem integrable_pot {W : Space → ℝ} (hW : Continuous W) (hf : ContDiff ℝ ∞ f)
    (hc : HasCompactSupport f) : Integrable (fun x => W x * f x ^ 2) := by
  refine (hW.mul (hf.continuous.pow 2)).integrable_of_hasCompactSupport ?_
  have h : HasCompactSupport (fun x => f x ^ 2) :=
    hc.comp_left (g := fun t : ℝ => t ^ 2) (by simp)
  exact h.mul_left

theorem pairForm_eq {W : Space → ℝ} (hW : Continuous W) (hf : ContDiff ℝ ∞ f)
    (hc : HasCompactSupport f) (l : ℝ) :
    pairForm (fun x => l * W x) f = (∫ x, ‖fderiv ℝ f x‖ ^ 2) + l * ∫ x, W x * f x ^ 2 := by
  rw [pairForm, integral_add (integrable_grad hf hc)
    (integrable_pot (W := fun x => l * W x) (by fun_prop) hf hc), ← integral_const_mul]
  simp only [mul_assoc]

theorem lintegral_sq {F : Type*} [NormedAddCommGroup F] {μ : Measure Space} {u : Space → F}
    (hu : Integrable (fun x => ‖u x‖ ^ 2) μ) (hm : AEStronglyMeasurable u μ) :
    eLpNorm u 2 μ ^ (2 : ℝ) = ENNReal.ofReal (∫ x, ‖u x‖ ^ 2 ∂μ) := by
  have h := eLpNorm_nnreal_pow_eq_lintegral (p := 2) (μ := μ) (f := u) (by norm_num) hm
  rw [ofReal_integral_eq_lintegral_ofReal hu (Eventually.of_forall fun x => by positivity)]
  have e : ((2 : ℝ≥0) : ℝ) = 2 := by norm_num
  rw [e] at h
  refine Eq.trans ?_ (h.trans (lintegral_congr fun x => ?_))
  · rfl
  · rw [ENNReal.ofReal_pow (norm_nonneg _), ofReal_norm]
    exact ENNReal.rpow_natCast _ 2

/-- A Sobolev bound: the potential energy is controlled by the kinetic energy. -/
theorem potential_le_kinetic {W : Space → ℝ} (hW : Continuous W) (hWc : HasCompactSupport W) :
    ∃ C : ℝ, 0 < C ∧ ∀ f : Space → ℝ, ContDiff ℝ ∞ f → HasCompactSupport f →
      ∫ x, |W x| * f x ^ 2 ≤ C * ∫ x, ‖fderiv ℝ f x‖ ^ 2 := by
  obtain ⟨M, hM⟩ := hW.bounded_above_of_compact_support hWc
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  set K := tsupport W with hK
  have hKc : IsCompact K := hWc
  have hKfin : volume K < ⊤ := hKc.measure_lt_top
  set A : ℝ≥0∞ := SNormLESNormFDerivOfEqConst ℝ (volume : Measure Space) 2 *
    volume K ^ (1 / (2 : ℝ≥0∞).toReal - 1 / (6 : ℝ≥0∞).toReal) with hA
  have hAfin : A ≠ ⊤ := by
    refine ENNReal.mul_ne_top ENNReal.coe_ne_top (ENNReal.rpow_ne_top_of_nonneg (by norm_num) hKfin.ne)
  have hA2 : A ^ (2 : ℝ) ≠ ⊤ := ENNReal.rpow_ne_top_of_nonneg (by norm_num) hAfin
  refine ⟨M * (A ^ (2 : ℝ)).toReal + 1, by positivity, fun f hf hc => ?_⟩
  have hgrad := integrable_grad hf hc
  have hG0 : 0 ≤ ∫ x, ‖fderiv ℝ f x‖ ^ 2 := integral_nonneg fun x => by positivity
  have hf2 : Integrable (fun x => ‖f x‖ ^ 2) := by
    simpa using integrable_pot (W := fun _ => 1) continuous_const hf hc
  have s1 : eLpNorm f 2 (volume.restrict K) ≤ A * eLpNorm (fderiv ℝ f) 2 volume := by
    have a1 := eLpNorm_le_eLpNorm_mul_rpow_measure_univ (μ := volume.restrict K) (f := f)
      (p := 2) (q := 6) (by norm_num) hf.continuous.aestronglyMeasurable
    have a2 : eLpNorm f 6 (volume.restrict K) ≤ eLpNorm f 6 volume :=
      eLpNorm_mono_measure _ Measure.restrict_le_self
    have a3 := eLpNorm_le_eLpNorm_fderiv_of_eq (volume : Measure Space) (u := f)
      (hf.of_le (by simp)) hc (p := 2) (p' := 6) (by norm_num) (by simp)
      (by simp only [finrank_euclideanSpace, Fintype.card_fin]; norm_num)
    rw [Measure.restrict_apply_univ] at a1
    calc _ ≤ _ := a1
      _ ≤ (SNormLESNormFDerivOfEqConst ℝ (volume : Measure Space) 2 *
          eLpNorm (fderiv ℝ f) 2 volume) *
          volume K ^ (1 / (2 : ℝ≥0∞).toReal - 1 / (6 : ℝ≥0∞).toReal) := by
            gcongr; exact a2.trans (by exact_mod_cast a3)
      _ = _ := by rw [hA]; ring
  have s2 : ∫ x in K, ‖f x‖ ^ 2 ≤ (A ^ (2 : ℝ)).toReal * ∫ x, ‖fderiv ℝ f x‖ ^ 2 := by
    have := ENNReal.rpow_le_rpow s1 (by norm_num : (0 : ℝ) ≤ 2)
    rw [ENNReal.mul_rpow_of_nonneg _ _ (by norm_num),
      lintegral_sq hf2.restrict hf.continuous.aestronglyMeasurable,
      lintegral_sq hgrad (hf.continuous_fderiv (by simp)).aestronglyMeasurable] at this
    have h := ENNReal.toReal_mono (ENNReal.mul_ne_top hA2 ENNReal.ofReal_ne_top) this
    rwa [ENNReal.toReal_mul, ENNReal.toReal_ofReal hG0,
      ENNReal.toReal_ofReal (integral_nonneg fun x => by positivity)] at h
  have s3 : ∫ x, |W x| * f x ^ 2 = ∫ x in K, |W x| * f x ^ 2 := by
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => ?_).symm
    rw [image_eq_zero_of_notMem_tsupport hx]; simp
  have s4 : ∫ x in K, |W x| * f x ^ 2 ≤ ∫ x in K, M * ‖f x‖ ^ 2 := by
    refine integral_mono (integrable_pot (W := fun x => |W x|) (by fun_prop) hf hc).restrict
      (hf2.restrict.const_mul M) fun x => ?_
    have := hM x
    rw [Real.norm_eq_abs] at this
    simp only [Real.norm_eq_abs, sq_abs]
    gcongr
  rw [integral_const_mul] at s4
  rw [s3]
  nlinarith [mul_le_mul_of_nonneg_left s2 hM0]

/-- Every admissible nonzero profile has a finite positive critical coupling, so the class
`IsCritical` is exactly the class of potentials `λ₀ V₀`. -/
theorem exists_critical_coupling {W : Space → ℝ} (h1 : ContDiff ℝ ∞ W) (h2 : HasCompactSupport W)
    (h3 : ∀ x y, ‖x‖ = ‖y‖ → W x = W y) (h4 : ∀ x, W x ≤ 0) (h5 : ∃ x, W x ≠ 0) :
    ∃ l : ℝ, 0 < l ∧ IsCritical (fun x => l * W x) := by
  have hWcont := h1.continuous
  let T : (Space → ℝ) → ℝ := fun f => ∫ x, ‖fderiv ℝ f x‖ ^ 2
  let P : (Space → ℝ) → ℝ := fun f => ∫ x, |W x| * f x ^ 2
  have hT : ∀ f, 0 ≤ T f := fun f => integral_nonneg fun x => by positivity
  have hP : ∀ f, 0 ≤ P f := fun f => integral_nonneg fun x => by positivity
  have hform : ∀ (l : ℝ) f, ContDiff ℝ ∞ f → HasCompactSupport f →
      pairForm (fun x => l * W x) f = T f - l * P f := by
    intro l f hf hc
    rw [pairForm_eq hWcont hf hc]
    have : ∫ x, W x * f x ^ 2 = -P f := by
      simp only [P, ← integral_neg]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      simp only [abs_of_nonpos (h4 x)]; ring
    rw [this]; ring
  obtain ⟨C, hC, hSob⟩ := potential_le_kinetic hWcont h2
  have hPW : 0 < P W := by
    obtain ⟨x, hx⟩ := h5
    refine (integral_pos_iff_support_of_nonneg (fun x => by positivity)
      (integrable_pot (W := fun x => |W x|) (by fun_prop) h1 h2)).2 ?_
    refine (IsOpen.measure_pos volume ?_ ⟨x, ?_⟩)
    · exact (show Continuous fun x => |W x| * W x ^ 2 by fun_prop).isOpen_support
    · simp [hx]
  let L : Set ℝ := {l | ∀ f, ContDiff ℝ ∞ f → HasCompactSupport f → l * P f ≤ T f}
  have hmem : C⁻¹ ∈ L := fun f hf hc => by
    rw [inv_mul_le_iff₀ hC]; exact hSob f hf hc
  have hbdd : BddAbove L := ⟨T W / P W, fun l hl => (le_div_iff₀ hPW).2 (hl W h1 h2)⟩
  have hpos : 0 < sSup L := (inv_pos.2 hC).trans_le (le_csSup hbdd hmem)
  have hsup : sSup L ∈ L := by
    intro f hf hc
    rcases (hP f).eq_or_lt with h0 | h0
    · rw [← h0, mul_zero]; exact hT f
    · exact (le_div_iff₀ h0).1 (csSup_le ⟨_, hmem⟩ fun l hl => (le_div_iff₀ h0).2 (hl f hf hc))
  refine ⟨sSup L, hpos, contDiff_const.mul h1, h2.mul_left, fun x y h => by rw [h3 x y h],
    fun x => mul_nonpos_of_nonneg_of_nonpos hpos.le (h4 x), fun f hf hc => ?_, fun ε hε => ?_⟩
  · rw [hform _ f hf hc]; linarith [hsup f hf hc]
  · by_contra hcon
    push Not at hcon
    have : (1 + ε) * sSup L ∈ L := by
      intro f hf hc
      have := hcon f hf hc
      simp only [← mul_assoc] at this
      rw [hform _ f hf hc] at this
      linarith
    have := le_csSup hbdd this
    nlinarith

/-- The class of critical potentials is not empty. -/
theorem exists_critical : ∃ V, IsCritical V := by
  let W : Space → ℝ := fun x => -Real.smoothTransition (1 - ‖x‖ ^ 2)
  have h1 : ContDiff ℝ ∞ W :=
    (Real.smoothTransition.contDiff.comp (contDiff_const.sub (contDiff_norm_sq ℝ))).neg
  have h2 : HasCompactSupport W := by
    refine HasCompactSupport.intro (isCompact_closedBall (0 : Space) 1) fun x hx => ?_
    have : 1 < ‖x‖ := by simpa using hx
    simp only [W, neg_eq_zero]
    exact Real.smoothTransition.zero_of_nonpos (by nlinarith)
  obtain ⟨l, _, hl⟩ := exists_critical_coupling h1 h2 (fun x y h => by simp only [W, h])
    (fun x => neg_nonpos.2 (Real.smoothTransition.nonneg _)) ⟨0, by simp [W]⟩
  exact ⟨_, hl⟩

end critical

/-! ### The min-max levels -/

/-- The variational principle: a trial space gives an upper bound, once the set is bounded below. -/
theorem level_le {D : Submodule ℝ (Config → ℝ)} {V : Space → ℝ} {n : ℕ} {E : ℝ}
    (hb : BddBelow {E : ℝ | ∃ S : Submodule ℝ (Config → ℝ), S ≤ D ∧ Module.finrank ℝ S = n + 1 ∧
      ∀ ψ ∈ S, energy V ψ ≤ E * normSq ψ})
    (S : Submodule ℝ (Config → ℝ)) (hS : S ≤ D) (hn : Module.finrank ℝ S = n + 1)
    (h : ∀ ψ ∈ S, energy V ψ ≤ E * normSq ψ) : level D V n ≤ E :=
  csInf_le hb ⟨S, hS, hn, h⟩

theorem normSq_nonneg (ψ : Config → ℝ) : 0 ≤ normSq ψ := integral_nonneg fun p => by positivity

theorem normSq_pos {ψ : Config → ℝ} (h : ψ ∈ testFunctions) (h0 : ψ ≠ 0) : 0 < normSq ψ := by
  obtain ⟨p, hp⟩ := Function.ne_iff.1 h0
  have hc : Continuous fun p => ψ p ^ 2 := h.1.continuous.pow 2
  refine (integral_pos_iff_support_of_nonneg (fun p => by positivity)
    (hc.integrable_of_hasCompactSupport
      (h.2.comp_left (g := fun t : ℝ => t ^ 2) (by simp)))).2 ?_
  exact hc.isOpen_support.measure_pos volume ⟨p, by simpa using hp⟩

/-- The defining set of every level is bounded below, so `level` is a genuine infimum. -/
theorem level_bddBelow {D : Submodule ℝ (Config → ℝ)} (hD : D ≤ testFunctions) {V : Space → ℝ}
    (hV : Continuous V) {M : ℝ} (hM : ∀ x, -M ≤ V x) (n : ℕ) :
    BddBelow {E : ℝ | ∃ S : Submodule ℝ (Config → ℝ), S ≤ D ∧ Module.finrank ℝ S = n + 1 ∧
      ∀ ψ ∈ S, energy V ψ ≤ E * normSq ψ} := by
  refine ⟨-(3 * M), ?_⟩
  rintro E ⟨S, hS, hn, h⟩
  have : Nontrivial S := Module.nontrivial_of_finrank_pos (R := ℝ) (by omega)
  obtain ⟨⟨ψ, hψ⟩, hne⟩ := exists_ne (0 : S)
  have hne : ψ ≠ 0 := fun h => hne (Subtype.ext h)
  have ht := hD (hS hψ)
  have hpos := normSq_pos ht hne
  refine le_of_mul_le_mul_right ?_ hpos
  refine le_trans ?_ (h ψ hψ)
  have hsq : HasCompactSupport fun p => ψ p ^ 2 :=
    ht.2.comp_left (g := fun t : ℝ => t ^ 2) (by simp)
  have hc := ht.1.continuous
  have hi2 : Integrable (fun p => ψ p ^ 2) := (hc.pow 2).integrable_of_hasCompactSupport hsq
  have hVc : Continuous (totalPotential V) := by unfold totalPotential; fun_prop
  have hi3 : Integrable (fun p => totalPotential V p * ψ p ^ 2) :=
    (hVc.mul (hc.pow 2)).integrable_of_hasCompactSupport hsq.mul_left
  have dx : ∀ p : Config, fderiv ℝ (fun x => ψ (x, p.2)) p.1 =
      (fderiv ℝ ψ p).comp (ContinuousLinearMap.inl ℝ Space Space) := fun p =>
    ((ht.1.differentiable (by simp) p).hasFDerivAt.comp p.1 (hasFDerivAt_prodMk_left p.1 p.2)).fderiv
  have dy : ∀ p : Config, fderiv ℝ (fun y => ψ (p.1, y)) p.2 =
      (fderiv ℝ ψ p).comp (ContinuousLinearMap.inr ℝ Space Space) := fun p =>
    ((ht.1.differentiable (by simp) p).hasFDerivAt.comp p.2 (hasFDerivAt_prodMk_right p.1 p.2)).fderiv
  have hd := ht.1.continuous_fderiv (by simp : (∞ : WithTop ℕ∞) ≠ 0)
  have hds := ht.2.fderiv ℝ
  have hi1 : Integrable (fun p : Config => ‖fderiv ℝ (fun x => ψ (x, p.2)) p.1‖ ^ 2
      + 3 / 4 * ‖fderiv ℝ (fun y => ψ (p.1, y)) p.2‖ ^ 2) := by
    simp only [dx, dy]
    refine Continuous.integrable_of_hasCompactSupport ?_ ?_
    · exact ((hd.clm_comp continuous_const).norm.pow 2).add
        (continuous_const.mul ((hd.clm_comp continuous_const).norm.pow 2))
    · exact hds.comp_left (g := fun L : Config →L[ℝ] ℝ =>
        ‖L.comp (ContinuousLinearMap.inl ℝ Space Space)‖ ^ 2
          + 3 / 4 * ‖L.comp (ContinuousLinearMap.inr ℝ Space Space)‖ ^ 2) (by simp)
  rw [energy, normSq, ← integral_const_mul]
  refine integral_mono (hi2.const_mul _) (hi1.add hi3) fun p => ?_
  have : -(3 * M) ≤ totalPotential V p := by
    unfold totalPotential
    linarith [hM p.1, hM (p.2 - (1 / 2 : ℝ) • p.1), hM (p.2 + (1 / 2 : ℝ) • p.1)]
  have h2 := mul_le_mul_of_nonneg_right this (sq_nonneg (ψ p))
  have h3 : 0 ≤ ‖fderiv ℝ (fun x => ψ (x, p.2)) p.1‖ ^ 2
      + 3 / 4 * ‖fderiv ℝ (fun y => ψ (p.1, y)) p.2‖ ^ 2 := by positivity
  linarith

theorem bosonicSector_le : bosonicSector ≤ testFunctions := fun _ h => h.1

/-! ### Implications between the milestones -/

theorem exists_mul_bound {f g : ℕ → ℝ} (hg : ∀ n, 0 < g n) {K : ℝ}
    (h : ∀ᶠ n in atTop, f n ≤ K * g n) : ∃ b, 0 < b ∧ ∀ n, f n ≤ b * g n := by
  obtain ⟨N, hN⟩ := eventually_atTop.1 h
  refine ⟨|K| + 1 + ∑ i ∈ Finset.range N, |f i| / g i, ?_, fun n => ?_⟩
  · have : 0 ≤ ∑ i ∈ Finset.range N, |f i| / g i :=
      Finset.sum_nonneg fun i _ => div_nonneg (abs_nonneg _) (hg i).le
    positivity
  have hs : 0 ≤ ∑ i ∈ Finset.range N, |f i| / g i :=
    Finset.sum_nonneg fun i _ => div_nonneg (abs_nonneg _) (hg i).le
  by_cases hn : N ≤ n
  · refine (hN n hn).trans (mul_le_mul_of_nonneg_right ?_ (hg n).le)
    linarith [le_abs_self K]
  · have h1 : |f n| / g n ≤ ∑ i ∈ Finset.range N, |f i| / g i :=
      Finset.single_le_sum (f := fun i => |f i| / g i)
        (fun i _ => div_nonneg (abs_nonneg _) (hg i).le) (Finset.mem_range.2 (not_le.1 hn))
    rw [← div_le_iff₀ (hg n)]
    have h2 : f n / g n ≤ |f n| / g n := div_le_div_of_nonneg_right (le_abs_self _) (hg n).le
    linarith [abs_nonneg K]

/-- Eventual two-sided geometric bounds extend to all indices. -/
theorem window_of_eventually {x : ℕ → ℝ} (hx : ∀ n, 0 < x n) {q Q a b : ℝ} (hq : 0 < q)
    (hQ : 0 < Q) (ha : 0 < a)
    (h1 : ∀ᶠ n in atTop, a * q ^ n ≤ x n) (h2 : ∀ᶠ n in atTop, x n ≤ b * Q ^ n) :
    ∃ a' b' : ℝ, 0 < a' ∧ 0 < b' ∧ ∀ n, a' * q ^ n ≤ x n ∧ x n ≤ b' * Q ^ n := by
  obtain ⟨b', hb', h2'⟩ := exists_mul_bound (fun n => pow_pos hQ n) h2
  obtain ⟨c, hc, h1'⟩ := exists_mul_bound (f := fun n => q ^ n) (g := x) (K := a⁻¹) hx
    (h1.mono fun n h => by rw [inv_mul_eq_div, le_div_iff₀ ha]; linarith)
  refine ⟨c⁻¹, b', inv_pos.2 hc, hb', fun n => ⟨?_, h2' n⟩⟩
  rw [inv_mul_le_iff₀ hc]; exact h1' n

theorem counting_of_law {V : Space → ℝ} (h : GeometricLaw V) : ∃ s, IsEfimovExponent s ∧
    Tendsto (fun n : ℕ => Real.log (-bosonLevel V n) / n) atTop (𝓝 (-(2 * Real.pi / s))) := by
  obtain ⟨hneg, s, hs, hlim⟩ := h
  refine ⟨s, hs, ?_⟩
  have h1 := (Real.continuousAt_log (Real.exp_pos _).ne').tendsto.comp hlim
  rw [Real.log_exp] at h1
  have h2 := h1.cesaro
  have h3 : Tendsto (fun n : ℕ => (n : ℝ)⁻¹ * Real.log (-bosonLevel V 0)) atTop (𝓝 0) := by
    simpa using tendsto_inv_atTop_nhds_zero_nat.mul_const (Real.log (-bosonLevel V 0))
  have h4 := h2.add h3
  rw [add_zero] at h4
  refine h4.congr fun n => ?_
  have h5 : ∀ i, (Real.log ∘ fun n => bosonLevel V (n + 1) / bosonLevel V n) i =
      Real.log (-bosonLevel V (i + 1)) - Real.log (-bosonLevel V i) := fun i => by
    rw [Function.comp_apply, ← neg_div_neg_eq,
      Real.log_div (neg_pos.2 (hneg _)).ne' (neg_pos.2 (hneg _)).ne']
  simp only [h5]
  rw [Finset.sum_range_sub (fun i => Real.log (-bosonLevel V i))]
  ring

theorem all_implies_counting (h : GeometricLawForAll) : SectorCounting :=
  fun V hV => ⟨(h V hV).1, counting_of_law (h V hV)⟩

theorem all_implies_tower (h : GeometricLawForAll) : GeometricTower := fun V hV => by
  obtain ⟨hn, s, hs, hl⟩ := h V hV
  exact ⟨hn, s, hs, id, strictMono_id, hl⟩

theorem all_implies_ratios (h : GeometricLawForAll) : RatioBounds := fun V hV => by
  obtain ⟨hn, s, hs, hl⟩ := h V hV
  have hlt : Real.exp (-(2 * Real.pi / s)) < 1 := by
    rw [Real.exp_lt_one_iff]
    have := hs.1
    have := Real.pi_pos
    have : 0 < 2 * Real.pi / s := by positivity
    linarith
  obtain ⟨C, hC1, hC2⟩ := exists_between hlt
  have hp := Real.exp_pos (-(2 * Real.pi / s))
  refine ⟨hn, Real.exp (-(2 * Real.pi / s)) / 2, C, by positivity, hC2, ?_⟩
  filter_upwards [hl.eventually_const_lt (half_lt_self hp), hl.eventually_lt_const hC1] with n a b
  exact ⟨a.le, b.le⟩

theorem all_implies_one (h : GeometricLawForAll) : GeometricLawForOne := by
  obtain ⟨V, hV⟩ := exists_critical
  exact ⟨V, hV, h V hV⟩

theorem counting_implies_window (h : SectorCounting) : ExponentialWindow := fun V hV => by
  obtain ⟨hn, s, hs, hl⟩ := h V hV
  have hs0 := hs.1
  have hp := Real.pi_pos
  set l := 2 * Real.pi / s with hldef
  have hl0 : 0 < l := by positivity
  have hx : ∀ n, 0 < -bosonLevel V n := fun n => neg_pos.2 (hn n)
  have e1 : ∀ᶠ n : ℕ in atTop, 1 * Real.exp (-(2 * l)) ^ n ≤ -bosonLevel V n := by
    filter_upwards [hl.eventually_const_lt (show -(2 * l) < -l by linarith),
      eventually_gt_atTop 0] with n h1 h2
    have h2 : (0 : ℝ) < n := by exact_mod_cast h2
    rw [lt_div_iff₀ h2] at h1
    rw [one_mul, ← Real.exp_nat_mul, ← Real.le_log_iff_exp_le (hx n)]
    linarith
  have e2 : ∀ᶠ n : ℕ in atTop, -bosonLevel V n ≤ 1 * Real.exp (-(l / 2)) ^ n := by
    filter_upwards [hl.eventually_lt_const (show -l < -(l / 2) by linarith),
      eventually_gt_atTop 0] with n h1 h2
    have h2 : (0 : ℝ) < n := by exact_mod_cast h2
    rw [div_lt_iff₀ h2] at h1
    rw [one_mul, ← Real.exp_nat_mul, ← Real.log_le_iff_le_exp (hx n)]
    linarith
  obtain ⟨a, b, ha, hb, hab⟩ :=
    window_of_eventually hx (Real.exp_pos _) (Real.exp_pos _) one_pos e1 e2
  exact ⟨a, Real.exp (-(2 * l)), b, Real.exp (-(l / 2)), ha, Real.exp_pos _, hb, Real.exp_pos _, by
    rw [Real.exp_lt_one_iff]; linarith, fun n => ⟨by linarith [(hab n).2], by linarith [(hab n).1]⟩⟩

theorem ratios_implies_window (h : RatioBounds) : ExponentialWindow := fun V hV => by
  obtain ⟨hn, c, C, hc, hC, hr⟩ := h V hV
  have hx : ∀ n, 0 < -bosonLevel V n := fun n => neg_pos.2 (hn n)
  obtain ⟨N, hN⟩ := eventually_atTop.1 hr
  have hC0 : 0 < C := hc.trans_le ((hN N le_rfl).1.trans (hN N le_rfl).2)
  have step : ∀ n, N ≤ n → c * -bosonLevel V n ≤ -bosonLevel V (n + 1) ∧
      -bosonLevel V (n + 1) ≤ C * -bosonLevel V n := fun n hnN => by
    have := hN n hnN
    rw [← neg_div_neg_eq, le_div_iff₀ (hx n), div_le_iff₀ (hx n)] at this
    exact this
  have geo : ∀ k, -bosonLevel V N * c ^ k ≤ -bosonLevel V (N + k) ∧
      -bosonLevel V (N + k) ≤ -bosonLevel V N * C ^ k := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      have := step (N + k) (by omega)
      constructor
      · calc -bosonLevel V N * c ^ (k + 1) = c * (-bosonLevel V N * c ^ k) := by ring
          _ ≤ c * -bosonLevel V (N + k) := by gcongr; exact ih.1
          _ ≤ _ := this.1
      · calc -bosonLevel V (N + (k + 1)) ≤ C * -bosonLevel V (N + k) := this.2
          _ ≤ C * (-bosonLevel V N * C ^ k) := by gcongr; exact ih.2
          _ = _ := by ring
  have e1 : ∀ᶠ n in atTop, (-bosonLevel V N / c ^ N) * c ^ n ≤ -bosonLevel V n := by
    filter_upwards [eventually_ge_atTop N] with n h
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
    refine le_of_eq_of_le ?_ (geo k).1
    rw [pow_add]; field_simp
  have e2 : ∀ᶠ n in atTop, -bosonLevel V n ≤ (-bosonLevel V N / C ^ N) * C ^ n := by
    filter_upwards [eventually_ge_atTop N] with n h
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
    refine (geo k).2.trans_eq ?_
    rw [pow_add]; field_simp
  obtain ⟨a, b, ha, hb, hab⟩ :=
    window_of_eventually hx hc hC0 (div_pos (hx N) (pow_pos hc N)) e1 e2
  exact ⟨a, c, b, C, ha, hc, hb, hC0, hC, fun n =>
    ⟨by linarith [(hab n).2], by linarith [(hab n).1]⟩⟩

theorem window_implies_effect (h : ExponentialWindow) : EfimovEffect := fun V hV => by
  obtain ⟨a, q, b, Q, ha, hq, hb, hQ, hQ1, hw⟩ := h V hV
  refine ⟨fun n => (hw n).2.trans_lt (neg_lt_zero.2 (by positivity)), ?_⟩
  have h0 := ((tendsto_pow_atTop_nhds_zero_of_lt_one hQ.le hQ1).const_mul b).neg
  rw [mul_zero, neg_zero] at h0
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le h0 tendsto_const_nhds (fun n => (hw n).1)
    fun n => (hw n).2.trans (neg_nonpos.2 (by positivity))

theorem effect_implies_infinite (h : EfimovEffect) : InfiniteForAll := fun V hV => (h V hV).1

theorem infinite_implies_one (h : InfiniteForAll) : InfiniteForOne := by
  obtain ⟨V, hV⟩ := exists_critical
  exact ⟨V, hV, h V hV⟩

end Efimov

end


section

/-! Shared definitions: the six-dimensional Euclidean configuration space `E6`, with
`z = (x, Y)`, `Y = (2/√3) y`, so that the kinetic energy is the plain Dirichlet integral and the
hyperradius is the norm. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

/-- Six-dimensional configuration space; the norm is the hyperradius. -/
abbrev E6 := WithLp 2 (Space × Space)

/-- `(x, Y) ↦ (-x, Y)`. -/
noncomputable def flip6 : E6 ≃ₗᵢ[ℝ] E6 :=
  LinearIsometryEquiv.withLpProdCongr 2 (LinearIsometryEquiv.neg ℝ) (LinearIsometryEquiv.refl ℝ Space)

/-- Simultaneous rotation of both vectors. -/
noncomputable def rot6 (R : Space ≃ₗᵢ[ℝ] Space) : E6 ≃ₗᵢ[ℝ] E6 :=
  LinearIsometryEquiv.withLpProdCongr 2 R R

@[simp] theorem flip6_fst (z : E6) : (flip6 z).fst = -z.fst := rfl
@[simp] theorem flip6_snd (z : E6) : (flip6 z).snd = z.snd := rfl
@[simp] theorem rot6_fst (R) (z : E6) : (rot6 R z).fst = R z.fst := rfl
@[simp] theorem rot6_snd (R) (z : E6) : (rot6 R z).snd = R z.snd := rfl

/-- The linear map `(x, Y) ↦ (x/2 + (√3/2) Y, (√3/2) x - Y/2)`. -/
noncomputable def exLin : E6 →ₗ[ℝ] E6 where
  toFun z := WithLp.toLp 2 ((1/2 : ℝ) • z.fst + (√3/2) • z.snd, (√3/2) • z.fst - (1/2 : ℝ) • z.snd)
  map_add' z w := by
    apply (WithLp.equiv 2 (Space × Space)).injective
    refine Prod.ext ?_ ?_ <;> simp <;> module
  map_smul' c z := by
    apply (WithLp.equiv 2 (Space × Space)).injective
    refine Prod.ext ?_ ?_ <;> simp <;> module

@[simp] theorem exLin_fst (z : E6) : (exLin z).fst = (1/2 : ℝ) • z.fst + (√3/2) • z.snd := rfl
@[simp] theorem exLin_snd (z : E6) : (exLin z).snd = (√3/2) • z.fst - (1/2 : ℝ) • z.snd := rfl

theorem sqrt3_sq : √3 * √3 = 3 := Real.mul_self_sqrt (by norm_num)

theorem E6.ext {z w : E6} (h1 : z.fst = w.fst) (h2 : z.snd = w.snd) : z = w := by
  apply (WithLp.equiv 2 (Space × Space)).injective
  exact Prod.ext h1 h2

theorem exLin_exLin (z : E6) : exLin (exLin z) = z := by
  have h := sqrt3_sq
  apply E6.ext
  · simp only [exLin_fst, exLin_snd]
    have : (1/2 : ℝ) • ((1/2 : ℝ) • z.fst + (√3/2) • z.snd) + (√3/2) • ((√3/2) • z.fst - (1/2 : ℝ) • z.snd)
      = (1/4 + (√3 * √3)/4) • z.fst := by module
    rw [this, h]; norm_num
  · simp only [exLin_fst, exLin_snd]
    have : (√3/2) • ((1/2 : ℝ) • z.fst + (√3/2) • z.snd) - (1/2 : ℝ) • ((√3/2) • z.fst - (1/2 : ℝ) • z.snd)
      = (1/4 + (√3 * √3)/4) • z.snd := by module
    rw [this, h]; norm_num

theorem exLin_norm (z : E6) : ‖exLin z‖ = ‖z‖ := by
  have h := sqrt3_sq
  have : ‖exLin z‖ ^ 2 = ‖z‖ ^ 2 := by
    rw [WithLp.prod_norm_sq_eq_of_L2, WithLp.prod_norm_sq_eq_of_L2, exLin_fst, exLin_snd,
      norm_add_sq_real, norm_sub_sq_real]
    simp only [norm_smul, inner_smul_left, inner_smul_right, Real.norm_eq_abs, mul_pow, sq_abs]
    simp only [conj_trivial]
    nlinarith [h, sq_nonneg ‖z.fst‖, sq_nonneg ‖z.snd‖]
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).1 this

/-- The exchange of particles 1 and 3 on `E6`, a linear isometry and an involution. -/
noncomputable def ex6 : E6 ≃ₗᵢ[ℝ] E6 where
  toLinearEquiv := LinearEquiv.ofInvolutive exLin exLin_exLin
  norm_map' := exLin_norm

@[simp] theorem ex6_fst (z : E6) : (ex6 z).fst = (1/2 : ℝ) • z.fst + (√3/2) • z.snd := rfl
@[simp] theorem ex6_snd (z : E6) : (ex6 z).snd = (√3/2) • z.fst - (1/2 : ℝ) • z.snd := rfl
@[simp] theorem ex6_ex6 (z : E6) : ex6 (ex6 z) = z := exLin_exLin z
@[simp] theorem flip6_flip6 (z : E6) : flip6 (flip6 z) = z := by
  apply E6.ext <;> simp

/-- Symmetry of the bosonic sector with total angular momentum zero. -/
structure Inv6 (ψ : E6 → ℝ) : Prop where
  flip : ∀ z, ψ (flip6 z) = ψ z
  ex : ∀ z, ψ (ex6 z) = ψ z
  rot : ∀ (R : Space ≃ₗᵢ[ℝ] Space) z, ψ (rot6 R z) = ψ z

/-- Test functions of the sector on `E6`. -/
def D6 : Submodule ℝ (E6 → ℝ) where
  carrier := {ψ | ContDiff ℝ ∞ ψ ∧ HasCompactSupport ψ ∧ Inv6 ψ}
  zero_mem' := ⟨contDiff_const, HasCompactSupport.zero, ⟨by simp, by simp, by simp⟩⟩
  add_mem' := fun ha hb => ⟨ha.1.add hb.1, ha.2.1.add hb.2.1,
    ⟨fun z => by simp [ha.2.2.flip z, hb.2.2.flip z], fun z => by simp [ha.2.2.ex z, hb.2.2.ex z],
     fun R z => by simp [ha.2.2.rot R z, hb.2.2.rot R z]⟩⟩
  smul_mem' := fun c _ ha => ⟨contDiff_const.mul ha.1, ha.2.1.mul_left (f := fun _ => c),
    ⟨fun z => by simp [ha.2.2.flip z], fun z => by simp [ha.2.2.ex z],
     fun R z => by simp [ha.2.2.rot R z]⟩⟩

/-- The sum of the three pair potentials on `E6`. -/
noncomputable def pot6 (V : Space → ℝ) (z : E6) : ℝ :=
  V z.fst + V (ex6 z).fst + V (ex6 (flip6 z)).fst

/-- The bilinear energy form on `E6`. -/
noncomputable def en6 (V : Space → ℝ) (ψ χ : E6 → ℝ) : ℝ :=
  ∫ z, (⟪∇ ψ z, ∇ χ z⟫_ℝ + pot6 V z * ψ z * χ z)

/-- The `L²` pairing on `E6`. -/
noncomputable def ip6 (ψ χ : E6 → ℝ) : ℝ := ∫ z, ψ z * χ z

/-- Min-max values on `E6`. -/
noncomputable def lev6 (V : Space → ℝ) (n : ℕ) : ℝ :=
  sInf {E : ℝ | ∃ S : Submodule ℝ (E6 → ℝ), S ≤ D6 ∧ Module.finrank ℝ S = n + 1 ∧
    ∀ ψ ∈ S, en6 V ψ ψ ≤ E * ip6 ψ ψ}

end Efimov

end


section

/-! Interface: the two explicit positive functions `Ψ` (generalized ground state) and `Φ`
(comparison function) on `E6`, with all properties used by the later analysis. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

/-- The region where one of the pairs is closer than `a`. -/
def tube (a : ℝ) : Set E6 :=
  {z | ‖z.fst‖ < a ∨ ‖(ex6 z).fst‖ < a ∨ ‖(ex6 (flip6 z)).fst‖ < a}

/-- The Schrödinger operator applied to a smooth function. -/
noncomputable def Hop (V : Space → ℝ) (Θ : E6 → ℝ) (z : E6) : ℝ := -(Δ Θ) z + pot6 V z * Θ z

/-- `Ψ` and `Φ` are smooth and positive. For `‖z‖ ≥ R₀` and outside the tubes they are homogeneous of
degree `-2` with `H Ψ = -(s²/‖z‖²) Ψ` and `H Φ = (3/‖z‖²) Φ`; inside the tubes the defects are bounded
as stated. The radial distribution of `Ψ² dz` is `v r dr` up to `O(dr)`. -/
structure Geom (V : Space → ℝ) (s : ℝ) where
  Ψ : E6 → ℝ
  Φ : E6 → ℝ
  a : ℝ
  R₀ : ℝ
  C : ℝ
  v : ℝ
  a_pos : 0 < a
  R₀_ge : 1 ≤ R₀
  a_le : 4 * a ≤ R₀
  C_ge : 1 ≤ C
  v_pos : 0 < v
  smoothΨ : ContDiff ℝ ∞ Ψ
  smoothΦ : ContDiff ℝ ∞ Φ
  posΨ : ∀ z, 0 < Ψ z
  posΦ : ∀ z, 0 < Φ z
  invΨ : Inv6 Ψ
  hopΨ : ∀ z, R₀ ≤ ‖z‖ → |Hop V Ψ z + s ^ 2 / ‖z‖ ^ 2 * Ψ z| ≤
    (tube a).indicator (fun z => C / ‖z‖ ^ 2 * Ψ z) z
  hopΦ : ∀ z, R₀ ≤ ‖z‖ → |Hop V Φ z - 3 / ‖z‖ ^ 2 * Φ z| ≤
    (tube a).indicator (fun z => C / ‖z‖ * Φ z) z
  eulerΨ : ∀ z, R₀ ≤ ‖z‖ → |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z
  eulerΦ : ∀ z, R₀ ≤ ‖z‖ → |fderiv ℝ Φ z z + 2 * Φ z| ≤ (tube a).indicator (fun z => C * Φ z) z
  tubeΨ : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖
  radial : ∀ G : ℝ → ℝ, Continuous G → (∀ r ≤ R₀, G r = 0) →
    IntegrableOn (fun r => G r * r) (Ioi 0) →
    Integrable (fun z : E6 => G ‖z‖ * Ψ z ^ 2) ∧
    |(∫ z : E6, G ‖z‖ * Ψ z ^ 2) - v * ∫ r in Ioi 0, G r * r| ≤ C * ∫ r in Ioi 0, |G r|
  radial_tube : ∀ G : ℝ → ℝ, Continuous G → (∀ r, 0 ≤ G r) → (∀ r ≤ R₀, G r = 0) →
    IntegrableOn G (Ioi 0) →
    IntegrableOn (fun z : E6 => G ‖z‖ * Ψ z ^ 2) (tube a) ∧
    ∫ z in tube a, G ‖z‖ * Ψ z ^ 2 ≤ C * ∫ r in Ioi 0, G r

end Efimov

end


section

/-! Calculus on `E6`: integration by parts, ground state representation, radial functions. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

section general

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

theorem lap_eq {ι : Type*} [Fintype ι] (v : OrthonormalBasis ι ℝ E) {f : E → ℝ}
    (hf : ContDiff ℝ 2 f) (x : E) :
    (Δ f) x = ∑ i, fderiv ℝ (fun y => fderiv ℝ f y (v i)) x (v i) := by
  rw [InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis f v]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [iteratedFDeriv_two_apply]
  have h1 : DifferentiableAt ℝ (fderiv ℝ f) x :=
    ((hf.fderiv_right (m := 1) (by norm_num)).differentiable (by norm_num)) x
  rw [fderiv_clm_apply h1 (differentiableAt_const _)]
  simp

theorem lap_continuous {f : E → ℝ} (hf : ContDiff ℝ 2 f) : Continuous (Δ f) := by
  have : Δ f = fun x => ∑ i, fderiv ℝ (fun y => fderiv ℝ f y (stdOrthonormalBasis ℝ E i)) x
      (stdOrthonormalBasis ℝ E i) := by
    ext x; exact lap_eq _ hf x
  rw [this]
  refine continuous_finsetSum _ fun i _ => ?_
  have h1 : ContDiff ℝ 1 (fun y => fderiv ℝ f y (stdOrthonormalBasis ℝ E i)) :=
    (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  exact (h1.continuous_fderiv (by norm_num)).clm_apply continuous_const

theorem grad_mul {f g : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) :
    ∇ (fun z => f z * g z) x = f x • ∇ g x + g x • ∇ f x := by
  have h : fderiv ℝ (fun z => f z * g z) x = f x • fderiv ℝ g x + g x • fderiv ℝ f x :=
    (hf.hasFDerivAt.mul hg.hasFDerivAt).fderiv
  refine ext_inner_right ℝ fun y => ?_
  rw [inner_gradient_left, h, inner_add_left, inner_smul_left, inner_smul_left,
    inner_gradient_left, inner_gradient_left]
  simp

theorem inner_grad_eq_sum {ι : Type*} [Fintype ι] (v : OrthonormalBasis ι ℝ E) (f g : E → ℝ) (x : E) :
    ⟪∇ f x, ∇ g x⟫_ℝ = ∑ i, fderiv ℝ f x (v i) * fderiv ℝ g x (v i) := by
  rw [← v.sum_inner_mul_inner]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [inner_gradient_left, inner_gradient_right]; simp

theorem grad_continuous {f : E → ℝ} (hf : ContDiff ℝ 1 f) : Continuous (∇ f) := by
  unfold gradient
  exact (InnerProductSpace.toDual ℝ E).symm.continuous.comp (hf.continuous_fderiv (by norm_num))

theorem grad_compact {f : E → ℝ} (hc : HasCompactSupport f) : HasCompactSupport (∇ f) := by
  have := hc.fderiv ℝ
  exact this.comp_left (g := fun L => (InnerProductSpace.toDual ℝ E).symm L) (by simp)

theorem norm_grad (f : E → ℝ) (x : E) : ‖∇ f x‖ = ‖fderiv ℝ f x‖ := by
  unfold gradient; simp

variable [MeasurableSpace E] [BorelSpace E]

theorem integral_inner_grad {Θ χ : E → ℝ} (hΘ : ContDiff ℝ 2 Θ) (hχ : ContDiff ℝ 1 χ)
    (hc : HasCompactSupport χ) :
    ∫ z, ⟪∇ Θ z, ∇ χ z⟫_ℝ = -∫ z, (Δ Θ) z * χ z := by
  let v := stdOrthonormalBasis ℝ E
  have hT : ∀ i, ContDiff ℝ 1 (fun y => fderiv ℝ Θ y (v i)) := fun i =>
    (hΘ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hXc : ∀ i, Continuous (fun y => fderiv ℝ χ y (v i)) := fun i =>
    (hχ.continuous_fderiv (by norm_num)).clm_apply continuous_const
  have hXs : ∀ i, HasCompactSupport (fun y => fderiv ℝ χ y (v i)) := fun i =>
    (hc.fderiv ℝ).comp_left (g := fun L : E →L[ℝ] ℝ => L (v i)) (by simp)
  have hTc : ∀ i, Continuous (fun y => fderiv ℝ (fun y => fderiv ℝ Θ y (v i)) y (v i)) := fun i =>
    ((hT i).continuous_fderiv (by norm_num)).clm_apply continuous_const
  have e1 : ∀ i, Integrable (fun z => fderiv ℝ Θ z (v i) * fderiv ℝ χ z (v i)) := fun i =>
    ((hT i).continuous.mul (hXc i)).integrable_of_hasCompactSupport ((hXs i).mul_left)
  have e2 : ∀ i, Integrable (fun z => fderiv ℝ (fun y => fderiv ℝ Θ y (v i)) z (v i) * χ z) := fun i =>
    ((hTc i).mul hχ.continuous).integrable_of_hasCompactSupport hc.mul_left
  have e3 : ∀ i, Integrable (fun z => fderiv ℝ Θ z (v i) * χ z) := fun i =>
    ((hT i).continuous.mul hχ.continuous).integrable_of_hasCompactSupport hc.mul_left
  simp only [inner_grad_eq_sum v, lap_eq v hΘ, Finset.sum_mul]
  rw [integral_finsetSum _ fun i _ => e1 i, integral_finsetSum _ fun i _ => e2 i,
    ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (e2 i) (e1 i) (e3 i)
    (fun x _ => (hT i).differentiable (by norm_num) x)
    (fun x _ => hχ.differentiable (by norm_num) x)

end general

section energy

variable {V : Space → ℝ}

theorem pot6_continuous (hV : Continuous V) : Continuous (pot6 V) := by
  unfold pot6
  have h1 : Continuous fun z : E6 => z.fst := (WithLp.fstL 2 ℝ Space Space).continuous
  exact ((hV.comp h1).add (hV.comp (h1.comp ex6.continuous))).add
    (hV.comp (h1.comp (ex6.continuous.comp flip6.continuous)))

theorem Hop_continuous (hV : Continuous V) {Θ : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ) :
    Continuous (Hop V Θ) :=
  (lap_continuous hΘ).neg.add ((pot6_continuous hV).mul hΘ.continuous)

/-- The form on a smooth function and a test function through the operator. -/
theorem en6_eq_integral_Hop (hV : Continuous V) {Θ χ : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ)
    (hχ : ContDiff ℝ 1 χ) (hc : HasCompactSupport χ) :
    en6 V Θ χ = ∫ z, Hop V Θ z * χ z := by
  have h1 : Integrable fun z => ⟪∇ Θ z, ∇ χ z⟫_ℝ :=
    ((grad_continuous (hΘ.of_le (by norm_num))).inner
      (grad_continuous hχ)).integrable_of_hasCompactSupport (by
        refine (grad_compact hc).mono fun z hz => ?_
        simp only [Function.mem_support] at hz ⊢
        contrapose! hz; simp [hz])
  have h2 : Integrable fun z => pot6 V z * Θ z * χ z :=
    (((pot6_continuous hV).mul hΘ.continuous).mul hχ.continuous).integrable_of_hasCompactSupport
      hc.mul_left
  have h3 : Integrable fun z => (Δ Θ) z * χ z :=
    ((lap_continuous hΘ).mul hχ.continuous).integrable_of_hasCompactSupport hc.mul_left
  have h4 : Integrable fun z => -((Δ Θ) z * χ z) := h3.neg
  rw [en6, integral_add h1 h2, integral_inner_grad hΘ hχ hc, ← integral_neg, ← integral_add h4 h2]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [Hop]; ring

theorem inner_grad_mul_mul {Θ κ η : E6 → ℝ} {z : E6} (h1 : DifferentiableAt ℝ Θ z)
    (h2 : DifferentiableAt ℝ κ z) (h3 : DifferentiableAt ℝ η z) :
    ⟪∇ (fun z => Θ z * κ z) z, ∇ (fun z => Θ z * η z) z⟫_ℝ
      = Θ z ^ 2 * ⟪∇ κ z, ∇ η z⟫_ℝ + ⟪∇ Θ z, ∇ (fun z => Θ z * (κ z * η z)) z⟫_ℝ := by
  have h4 : DifferentiableAt ℝ (fun z => κ z * η z) z := h2.mul h3
  rw [grad_mul h1 h2, grad_mul h1 h3, grad_mul h1 h4, grad_mul h2 h3]
  simp only [inner_add_left, inner_add_right, inner_smul_left, inner_smul_right, conj_trivial]
  rw [real_inner_comm (∇ Θ z) (∇ κ z)]
  ring

/-- Ground state representation (polarized). -/
theorem en6_mul_mul (hV : Continuous V) {Θ κ η : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ)
    (hκ : ContDiff ℝ 1 κ) (hη : ContDiff ℝ 1 η) (hc : HasCompactSupport η) :
    en6 V (fun z => Θ z * κ z) (fun z => Θ z * η z)
      = ∫ z, (Θ z ^ 2 * ⟪∇ κ z, ∇ η z⟫_ℝ + Hop V Θ z * Θ z * (κ z * η z)) := by
  have hT1 := hΘ.of_le (by norm_num : (1 : WithTop ℕ∞) ≤ 2)
  have dΘ := hT1.differentiable (by norm_num)
  have dκ := hκ.differentiable (by norm_num)
  have dη := hη.differentiable (by norm_num)
  have hcg : HasCompactSupport fun z => ⟪∇ κ z, ∇ η z⟫_ℝ := by
    refine (grad_compact hc).mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]
  have i1 : Integrable fun z => Θ z ^ 2 * ⟪∇ κ z, ∇ η z⟫_ℝ :=
    ((hΘ.continuous.pow 2).mul ((grad_continuous hκ).inner
      (grad_continuous hη))).integrable_of_hasCompactSupport hcg.mul_left
  have hχ : ContDiff ℝ 1 fun z => Θ z * (κ z * η z) := hT1.mul (hκ.mul hη)
  have hχc : HasCompactSupport fun z => Θ z * (κ z * η z) := (hc.mul_left).mul_left
  have key := en6_eq_integral_Hop hV hΘ hχ hχc
  have i2 : Integrable fun z => Hop V Θ z * (Θ z * (κ z * η z)) :=
    ((Hop_continuous hV hΘ).mul hχ.continuous).integrable_of_hasCompactSupport hχc.mul_left
  have i3 : Integrable fun z => ⟪∇ Θ z, ∇ (fun z => Θ z * (κ z * η z)) z⟫_ℝ
      + pot6 V z * Θ z * (Θ z * (κ z * η z)) := by
    refine Integrable.add ?_ ?_
    · refine ((grad_continuous hT1).inner (grad_continuous hχ)).integrable_of_hasCompactSupport ?_
      refine (grad_compact hχc).mono fun z hz => ?_
      simp only [Function.mem_support] at hz ⊢
      contrapose! hz; simp [hz]
    · exact (((pot6_continuous hV).mul hΘ.continuous).mul
        hχ.continuous).integrable_of_hasCompactSupport hχc.mul_left
  have e : en6 V (fun z => Θ z * κ z) (fun z => Θ z * η z)
      = ∫ z, (Θ z ^ 2 * ⟪∇ κ z, ∇ η z⟫_ℝ + (⟪∇ Θ z, ∇ (fun z => Θ z * (κ z * η z)) z⟫_ℝ
        + pot6 V z * Θ z * (Θ z * (κ z * η z)))) := by
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only
    rw [inner_grad_mul_mul (dΘ z) (dκ z) (dη z)]; ring
  rw [e, integral_add i1 i3]
  rw [en6] at key
  rw [key, ← integral_add i1 i2]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only; ring

/-- Ground state representation of the quadratic form. -/
theorem en6_ground (hV : Continuous V) {Θ κ : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ)
    (hκ : ContDiff ℝ 1 κ) (hc : HasCompactSupport κ) :
    en6 V (fun z => Θ z * κ z) (fun z => Θ z * κ z)
      = ∫ z, (Θ z ^ 2 * ‖∇ κ z‖ ^ 2 + Hop V Θ z * Θ z * κ z ^ 2) := by
  rw [en6_mul_mul hV hΘ hκ hκ hc]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [real_inner_self_eq_norm_sq]; ring

end energy

end Efimov

end


section

/-! Radial functions `z ↦ h (log ‖z‖)` on `E6`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace RadGen

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem hasFDerivAt_rad {h : ℝ → ℝ} {z : E} (hz : z ≠ 0)
    (hh : DifferentiableAt ℝ h (Real.log ‖z‖)) :
    HasFDerivAt (fun w : E => h (Real.log ‖w‖))
      ((deriv h (Real.log ‖z‖) / ‖z‖ ^ 2) • innerSL ℝ z) z := by
  have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
  have e : (fun w : E => h (Real.log ‖w‖)) = fun w : E => h (1 / 2 * Real.log (‖w‖ ^ 2)) := by
    ext w; simp only [Real.log_pow]; congr 1; push_cast; ring
  have e0 : (1 / 2 * Real.log (‖z‖ ^ 2)) = Real.log ‖z‖ := by
    rw [Real.log_pow]; push_cast; ring
  rw [e]
  have h1 : HasFDerivAt (fun w : E => ‖w‖ ^ 2) (2 • innerSL ℝ z) z := by
    simpa using (hasStrictFDerivAt_norm_sq z).hasFDerivAt
  have h2 : HasFDerivAt (fun w : E => 1 / 2 * Real.log (‖w‖ ^ 2))
      ((1 / 2 : ℝ) • ((‖z‖ ^ 2)⁻¹ • (2 • innerSL ℝ z))) z :=
    (h1.log (pow_ne_zero 2 hn)).const_mul _
  have h3 : HasDerivAt h (deriv h (Real.log ‖z‖)) (1 / 2 * Real.log (‖z‖ ^ 2)) := by
    rw [e0]; exact hh.hasDerivAt
  refine (h3.comp_hasFDerivAt z h2).congr_fderiv ?_
  ext w
  simp only [smul_apply, smul_eq_mul, nsmul_eq_mul, Nat.cast_ofNat]
  field_simp

theorem fderiv_rad {h : ℝ → ℝ} {z : E} (hz : z ≠ 0) (hh : DifferentiableAt ℝ h (Real.log ‖z‖))
    (w : E) : fderiv ℝ (fun w : E => h (Real.log ‖w‖)) z w
      = deriv h (Real.log ‖z‖) / ‖z‖ ^ 2 * ⟪z, w⟫_ℝ := by
  rw [(hasFDerivAt_rad hz hh).fderiv, smul_apply, innerSL_apply_apply, smul_eq_mul]

theorem second (v : E) (hv1 : ‖v‖ = 1) {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h) {z : E} (hz : z ≠ 0) :
    fderiv ℝ (fun y => fderiv ℝ (fun w : E => h (Real.log ‖w‖)) y v) z v
      = (deriv (deriv h) (Real.log ‖z‖) - 2 * deriv h (Real.log ‖z‖)) / ‖z‖ ^ 4 *
          (⟪z, v⟫_ℝ * ⟪v, z⟫_ℝ) + deriv h (Real.log ‖z‖) / ‖z‖ ^ 2 := by
  have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
  have d1 : ContDiff ℝ 1 (deriv h) := by
    have h2 : ContDiff ℝ ((1 : ℕ∞ω) + 1) h := by norm_num; exact hh
    exact (contDiff_succ_iff_deriv.1 h2).2.2
  have dh := hh.differentiable (by norm_num)
  have ev : (fun y => fderiv ℝ (fun w : E => h (Real.log ‖w‖)) y v) =ᶠ[𝓝 z]
      fun y => (deriv h (Real.log ‖y‖)) * ((‖y‖ ^ 2)⁻¹ * ⟪y, v⟫_ℝ) := by
    filter_upwards [isOpen_ne.mem_nhds hz] with y hy
    rw [fderiv_rad hy (dh _)]; ring
  rw [ev.fderiv_eq]
  have a1 := hasFDerivAt_rad hz (h := deriv h) (d1.differentiable (by norm_num) _)
  have a2 : HasFDerivAt (fun w : E => ‖w‖ ^ 2) (2 • innerSL ℝ z) z := by
    simpa using (hasStrictFDerivAt_norm_sq z).hasFDerivAt
  have a3 : HasFDerivAt (fun w : E => (‖w‖ ^ 2)⁻¹) (-((‖z‖ ^ 2) ^ 2)⁻¹ • (2 • innerSL ℝ z)) z :=
    (hasDerivAt_inv (pow_ne_zero 2 hn)).comp_hasFDerivAt z a2
  have a4 : HasFDerivAt (fun y : E => ⟪y, v⟫_ℝ) (innerSL ℝ v) z := by
    refine ((innerSL ℝ v).hasFDerivAt (x := z)).congr_of_eventuallyEq
      (Eventually.of_forall fun y => ?_)
    rw [innerSL_apply_apply, real_inner_comm]
  have a6 : fderiv ℝ (fun y => deriv h (Real.log ‖y‖) * ((‖y‖ ^ 2)⁻¹ * ⟪y, v⟫_ℝ)) z = _ :=
    (a1.mul (a3.mul a4)).fderiv
  have hv : ⟪v, v⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, hv1]; norm_num
  rw [a6]
  simp only [add_apply, smul_apply, smul_eq_mul,
    innerSL_apply_apply, nsmul_eq_mul, Nat.cast_ofNat, hv, Pi.mul_apply]
  rw [real_inner_comm z v]
  field_simp
  ring

/-- Laplacian of a function of `log ‖z‖`. -/
theorem lap [FiniteDimensional ℝ E] {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h)
    (hR : ContDiff ℝ 2 (fun w : E => h (Real.log ‖w‖))) {z : E} (hz : z ≠ 0) :
    (Δ (fun w : E => h (Real.log ‖w‖))) z = (deriv (deriv h) (Real.log ‖z‖)
      + (Module.finrank ℝ E - 2 : ℝ) * deriv h (Real.log ‖z‖)) / ‖z‖ ^ 2 := by
  let v := stdOrthonormalBasis ℝ E
  have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
  rw [lap_eq v hR]
  simp only [second _ (v.norm_eq_one _) hh hz]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, v.sum_inner_mul_inner, real_inner_self_eq_norm_sq]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

theorem lap_mul [FiniteDimensional ℝ E]
    {f g : E → ℝ} (hf : ContDiff ℝ 2 f) (hg : ContDiff ℝ 2 g) (x : E) :
    (Δ (fun z => f z * g z)) x = f x * (Δ g) x + 2 * ⟪∇ f x, ∇ g x⟫_ℝ + g x * (Δ f) x := by
  let v := stdOrthonormalBasis ℝ E
  have df := hf.differentiable (by norm_num)
  have dg := hg.differentiable (by norm_num)
  have d2 : ∀ {f : E → ℝ}, ContDiff ℝ 2 f → ∀ i, Differentiable ℝ (fun y => fderiv ℝ f y (v i)) :=
    fun hf i => ((hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const).differentiable
      (by norm_num)
  rw [lap_eq v (hf.mul hg), lap_eq v hf, lap_eq v hg, inner_grad_eq_sum v, Finset.mul_sum,
    Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : (fun y => fderiv ℝ (fun z => f z * g z) y (v i))
      = fun y => f y * fderiv ℝ g y (v i) + g y * fderiv ℝ f y (v i) := by
    ext y
    have : fderiv ℝ (fun z => f z * g z) y = f y • fderiv ℝ g y + g y • fderiv ℝ f y :=
      ((df y).hasFDerivAt.mul (dg y).hasFDerivAt).fderiv
    rw [this]; simp
  rw [e]
  have h1 := ((df x).hasFDerivAt.mul (d2 hg i x).hasFDerivAt).add
    ((dg x).hasFDerivAt.mul (d2 hf i x).hasFDerivAt)
  have h2 : fderiv ℝ (fun y => f y * fderiv ℝ g y (v i) + g y * fderiv ℝ f y (v i)) x = _ :=
    h1.fderiv
  rw [h2]
  simp only [add_apply, smul_apply, smul_eq_mul]
  ring

end RadGen

/-- A function of the logarithm of the hyperradius. -/
noncomputable def rad (h : ℝ → ℝ) (z : E6) : ℝ := h (Real.log ‖z‖)

theorem rad_eventually_zero {h : ℝ → ℝ} {t₀ : ℝ} (ht₀ : 0 ≤ t₀) (h0 : ∀ t ≤ t₀, h t = 0) :
    ∀ z : E6, ‖z‖ < Real.exp t₀ → rad h z = 0 := by
  intro z hz
  apply h0
  rcases eq_or_ne z 0 with rfl | hne
  · simpa using ht₀
  · rw [Real.log_le_iff_le_exp (norm_pos_iff.2 hne)]; exact hz.le

theorem rad_contDiff {n : ℕ∞} {h : ℝ → ℝ} (hh : ContDiff ℝ n h) {t₀ : ℝ} (ht₀ : 0 ≤ t₀)
    (h0 : ∀ t ≤ t₀, h t = 0) : ContDiff ℝ n (rad h) := by
  rw [contDiff_iff_contDiffAt]
  intro z
  by_cases hz : z = 0
  · have : rad h =ᶠ[𝓝 z] fun _ => 0 := by
      have hU : Metric.ball (0 : E6) (Real.exp t₀) ∈ 𝓝 z := by
        rw [hz]; exact Metric.ball_mem_nhds _ (Real.exp_pos _)
      filter_upwards [hU] with w hw
      exact rad_eventually_zero ht₀ h0 w (by simpa using hw)
    exact contDiffAt_const.congr_of_eventuallyEq this
  · exact hh.contDiffAt.comp z ((contDiffAt_id.norm ℝ hz).log (norm_ne_zero_iff.2 hz))

theorem rad_compact {h : ℝ → ℝ} {T : ℝ} (hT : ∀ t, T ≤ t → h t = 0) :
    HasCompactSupport (rad h) := by
  refine HasCompactSupport.intro (isCompact_closedBall (0 : E6) (Real.exp T)) fun z hz => ?_
  have h1 : Real.exp T < ‖z‖ := by simpa using hz
  apply hT
  rw [Real.le_log_iff_exp_le ((Real.exp_pos T).trans h1)]
  exact h1.le

theorem rad_inv (h : ℝ → ℝ) : Inv6 (rad h) :=
  ⟨fun z => by simp [rad], fun z => by simp [rad], fun R z => by simp [rad]⟩

theorem fderiv_rad {h : ℝ → ℝ} {z : E6} (hz : z ≠ 0) (hh : DifferentiableAt ℝ h (Real.log ‖z‖))
    (w : E6) : fderiv ℝ (rad h) z w = deriv h (Real.log ‖z‖) / ‖z‖ ^ 2 * ⟪z, w⟫_ℝ :=
  RadGen.fderiv_rad hz hh w

theorem grad_rad {h : ℝ → ℝ} {z : E6} (hz : z ≠ 0) (hh : DifferentiableAt ℝ h (Real.log ‖z‖)) :
    ∇ (rad h) z = (deriv h (Real.log ‖z‖) / ‖z‖ ^ 2) • z := by
  refine ext_inner_right ℝ fun w => ?_
  rw [inner_gradient_left, fderiv_rad hz hh, real_inner_smul_left]

theorem norm_grad_rad {h : ℝ → ℝ} {z : E6} (hz : z ≠ 0)
    (hh : DifferentiableAt ℝ h (Real.log ‖z‖)) :
    ‖∇ (rad h) z‖ ^ 2 = deriv h (Real.log ‖z‖) ^ 2 / ‖z‖ ^ 2 := by
  have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
  rw [grad_rad hz hh, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
  field_simp

theorem finrank_E6 : Module.finrank ℝ E6 = 6 := by
  have : Module.finrank ℝ E6 = Module.finrank ℝ (Space × Space) :=
    (WithLp.linearEquiv 2 ℝ (Space × Space)).finrank_eq
  rw [this, Module.finrank_prod]; simp

/-- Laplacian of a radial function in six dimensions. -/
theorem lap_rad {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h) {t₀ : ℝ} (ht₀ : 0 ≤ t₀) (h0 : ∀ t ≤ t₀, h t = 0)
    {z : E6} (hz : z ≠ 0) :
    (Δ (rad h)) z = (deriv (deriv h) (Real.log ‖z‖) + 4 * deriv h (Real.log ‖z‖)) / ‖z‖ ^ 2 := by
  have h1 := RadGen.lap (E := E6) hh (rad_contDiff (n := 2) hh ht₀ h0) hz
  rw [finrank_E6] at h1
  norm_num at h1
  exact h1

/-- The operator applied to `Θ · h(log ‖z‖)`. -/
theorem Hop_mul_rad {V : Space → ℝ} {Θ : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ) {h : ℝ → ℝ}
    (hh : ContDiff ℝ 2 h) {t₀ : ℝ} (ht₀ : 0 ≤ t₀) (h0 : ∀ t ≤ t₀, h t = 0) {z : E6} (hz : z ≠ 0) :
    Hop V (fun z => Θ z * rad h z) z = rad h z * Hop V Θ z
      - (2 * deriv h (Real.log ‖z‖) * fderiv ℝ Θ z z
          + Θ z * (deriv (deriv h) (Real.log ‖z‖) + 4 * deriv h (Real.log ‖z‖))) / ‖z‖ ^ 2 := by
  have hR : ContDiff ℝ 2 (rad h) := rad_contDiff (n := 2) hh ht₀ h0
  have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
  rw [Hop, Hop, RadGen.lap_mul hΘ hR, lap_rad hh ht₀ h0 hz,
    grad_rad hz (hh.differentiable (by norm_num) _), real_inner_smul_right, inner_gradient_left]
  field_simp
  ring

end Efimov

end


section

/-! Definitions shared by the analytic modules: approximate eigenfunctions and the radial profile. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

/-- An approximate eigenfunction with eigenvalue `-lam` and residual `lam ^ 10` relative to the
form norm. The constant `M` satisfies `-M ≤ 3 * V x`. -/
structure ApproxEig (V : Space → ℝ) (M lam : ℝ) (ψ : E6 → ℝ) : Prop where
  mem : ψ ∈ D6
  norm : ip6 ψ ψ = 1
  self : en6 V ψ ψ = -lam
  res : ∀ χ ∈ D6, |en6 V ψ χ + lam * ip6 ψ χ| ≤ lam ^ 10 * √(en6 V χ χ + (M + 1) * ip6 χ χ)

/-- The logarithm of the length scale belonging to the energy `-lam`. -/
noncomputable def tl (lam : ℝ) : ℝ := -Real.log lam / 2

/-- The radial profile at energy `-lam`: the function `k (t - tl lam)`, cut off smoothly in
`[T, T + 1]` and in `[3 * tl lam + 1, 3 * tl lam + 2]`. -/
noncomputable def prof (k : ℝ → ℝ) (T lam t : ℝ) : ℝ :=
  Real.smoothTransition (t - T) * k (t - tl lam) * Real.smoothTransition (2 + 3 * tl lam - t)

/-- The model function `Ψ(z) * prof (log ‖z‖)`. -/
noncomputable def model {V : Space → ℝ} {s : ℝ} (g : Geom V s) (k : ℝ → ℝ) (T lam : ℝ) (z : E6) : ℝ :=
  g.Ψ z * rad (prof k T lam) z

end Efimov

end


section

/-! Radial smoothness: an even smooth function of one variable composed with the norm is smooth.
The derivative of `x ↦ g ‖x‖` is `x ↦ dd g ‖x‖ • ⟪x, ·⟫`, where `dd g r = ∫₀¹ g''(σ r) dσ` is the smooth
extension of `g'(r) / r`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace

namespace Efimov

namespace RadialSmooth

/-- Moment integrals `∫₀¹ σⁿ h(σ r) dσ`. -/
noncomputable def mom (n : ℕ) (h : ℝ → ℝ) (r : ℝ) : ℝ := ∫ σ in (0:ℝ)..1, σ ^ n * h (σ * r)

theorem hasDerivAt_mom (n : ℕ) {h : ℝ → ℝ} (hh : ContDiff ℝ 1 h) (r : ℝ) :
    HasDerivAt (mom n h) (mom (n + 1) (deriv h) r) r := by
  have hc : Continuous h := hh.continuous
  have hd : Continuous (deriv h) := hh.continuous_deriv le_rfl
  obtain ⟨C, hC⟩ := (isCompact_closedBall (0 : ℝ) (|r| + 1)).exists_bound_of_continuousOn
    (f := deriv h) hd.continuousOn
  have key := intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume)
    (F := fun x σ => σ ^ n * h (σ * x)) (F' := fun x σ => σ ^ (n + 1) * deriv h (σ * x))
    (x₀ := r) (s := Metric.ball r 1) (a := 0) (b := 1) (bound := fun _ => C)
    (Metric.ball_mem_nhds r one_pos) ?_ ?_ ?_ ?_ ?_ ?_
  · exact key.2
  · exact Eventually.of_forall fun x =>
      (Continuous.aestronglyMeasurable (by fun_prop))
  · exact (Continuous.intervalIntegrable (by fun_prop) _ _)
  · exact Continuous.aestronglyMeasurable (by fun_prop)
  · refine Eventually.of_forall fun σ hσ x hx => ?_
    rw [uIoc_of_le zero_le_one] at hσ
    have h1 : |σ| ≤ 1 := by rw [abs_of_pos hσ.1]; exact hσ.2
    have h2 : |x| ≤ |r| + 1 := by
      have : |x - r| < 1 := by simpa [Real.dist_eq] using hx
      have := abs_sub_abs_le_abs_sub x r
      linarith
    have h3 : ‖deriv h (σ * x)‖ ≤ C := by
      apply hC
      rw [mem_closedBall_zero_iff, Real.norm_eq_abs, abs_mul]
      calc |σ| * |x| ≤ 1 * |x| := by gcongr
        _ ≤ _ := by linarith
    rw [norm_mul, norm_pow, Real.norm_eq_abs]
    calc |σ| ^ (n + 1) * ‖deriv h (σ * x)‖ ≤ 1 * ‖deriv h (σ * x)‖ := by
          gcongr; exact pow_le_one₀ (abs_nonneg _) h1
      _ ≤ C := by linarith
  · exact intervalIntegrable_const
  · refine Eventually.of_forall fun σ _ x _ => ?_
    have h1 : HasDerivAt h (deriv h (σ * x)) (σ * x) :=
      (hh.differentiable one_ne_zero _).hasDerivAt
    have h2 : HasDerivAt (fun x : ℝ => σ * x) σ x := by
      simpa using (hasDerivAt_id x).const_mul σ
    have h3 := (h1.comp x h2).const_mul (σ ^ n)
    refine h3.congr_deriv ?_
    ring

theorem contDiff_mom_nat (m : ℕ) : ∀ (n : ℕ) {h : ℝ → ℝ}, ContDiff ℝ ∞ h →
    ContDiff ℝ m (mom n h) := by
  induction m with
  | zero =>
    intro n h hh
    refine contDiff_zero.2 (continuous_iff_continuousAt.2 fun r => ?_)
    exact (hasDerivAt_mom n (hh.of_le (by simp)) r).continuousAt
  | succ m ih =>
    intro n h hh
    have hd : ∀ r, HasDerivAt (mom n h) (mom (n + 1) (deriv h) r) r := fun r =>
      hasDerivAt_mom n (hh.of_le (by simp)) r
    push_cast
    refine contDiff_succ_iff_deriv.2 ⟨fun r => (hd r).differentiableAt, by simp, ?_⟩
    rw [show deriv (mom n h) = mom (n + 1) (deriv h) from funext fun r => (hd r).deriv]
    exact ih (n + 1) (contDiff_infty_iff_deriv.1 hh).2

theorem contDiff_mom (n : ℕ) {h : ℝ → ℝ} (hh : ContDiff ℝ ∞ h) : ContDiff ℝ ∞ (mom n h) :=
  contDiff_infty.2 fun m => contDiff_mom_nat m n hh

theorem mom_even (n : ℕ) {h : ℝ → ℝ} (heven : ∀ r, h (-r) = h r) (r : ℝ) :
    mom n h (-r) = mom n h r := by
  simp only [mom, mul_neg, heven]

/-- Hadamard's lemma in one variable: `h(r) = h(0) + r ∫₀¹ h'(σ r) dσ`. -/
theorem eq_add_mul_mom {h : ℝ → ℝ} (hh : ContDiff ℝ 1 h) (r : ℝ) :
    h r = h 0 + r * mom 0 (deriv h) r := by
  have hd : Continuous (deriv h) := hh.continuous_deriv le_rfl
  have h1 : ∀ σ ∈ uIcc (0:ℝ) 1, HasDerivAt (fun σ => h (σ * r)) (deriv h (σ * r) * r) σ := by
    intro σ _
    have h1 : HasDerivAt h (deriv h (σ * r)) (σ * r) :=
      (hh.differentiable one_ne_zero _).hasDerivAt
    have h2 : HasDerivAt (fun x : ℝ => x * r) r σ := by
      simpa using (hasDerivAt_id σ).mul_const r
    exact h1.comp σ h2
  have h2 := intervalIntegral.integral_eq_sub_of_hasDerivAt h1
    (Continuous.intervalIntegrable (by fun_prop) _ _)
  simp only [one_mul, zero_mul, intervalIntegral.integral_mul_const] at h2
  simp only [mom, pow_zero, one_mul]
  linarith

/-- The derivative of an even function is odd. -/
theorem deriv_odd {g : ℝ → ℝ} (heven : ∀ r, g (-r) = g r) (r : ℝ) : deriv g (-r) = -deriv g r := by
  have h := deriv_comp_neg g r
  simp only [heven] at h
  linarith

/-- The derivative of an odd function is even. -/
theorem deriv_even {g : ℝ → ℝ} (hodd : ∀ r, g (-r) = -g r) (r : ℝ) : deriv g (-r) = deriv g r := by
  have h := deriv_comp_neg g r
  simp only [hodd, deriv.fun_neg] at h
  linarith

/-- `g'(r) / r` for an even smooth function `g`, as a smooth function on the whole line. -/
noncomputable def dd (g : ℝ → ℝ) : ℝ → ℝ := mom 0 (deriv (deriv g))

theorem contDiff_dd {g : ℝ → ℝ} (hg : ContDiff ℝ ∞ g) : ContDiff ℝ ∞ (dd g) :=
  contDiff_mom 0 (contDiff_infty_iff_deriv.1 (contDiff_infty_iff_deriv.1 hg).2).2

theorem dd_even {g : ℝ → ℝ} (heven : ∀ r, g (-r) = g r) (r : ℝ) : dd g (-r) = dd g r :=
  mom_even 0 (deriv_even (deriv_odd heven)) r

theorem deriv_eq_mul_dd {g : ℝ → ℝ} (hg : ContDiff ℝ ∞ g) (heven : ∀ r, g (-r) = g r) (r : ℝ) :
    deriv g r = r * dd g r := by
  have h0 : deriv g 0 = 0 := by
    have := deriv_odd heven 0
    simp only [neg_zero] at this
    linarith
  have := eq_add_mul_mom (h := deriv g) ((contDiff_infty_iff_deriv.1 hg).2.of_le (by simp)) r
  rw [h0, zero_add] at this
  exact this

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The gradient of a radial function, also at the origin. -/
theorem hasFDerivAt_comp_norm {g : ℝ → ℝ} (hg : ContDiff ℝ ∞ g) (heven : ∀ r, g (-r) = g r)
    (x : E) : HasFDerivAt (fun x : E => g ‖x‖) (dd g ‖x‖ • innerSL ℝ x) x := by
  have hd : ∀ r, HasDerivAt g (r * dd g r) r := fun r => by
    rw [← deriv_eq_mul_dd hg heven r]
    exact (hg.differentiable (by simp) r).hasDerivAt
  by_cases hx : x = 0
  · subst hx
    have h0 := hd 0
    rw [zero_mul, hasDerivAt_iff_isLittleO] at h0
    rw [hasFDerivAt_iff_isLittleO]
    have := h0.comp_tendsto (tendsto_norm_zero (E := E))
    simp only [Function.comp_def, sub_zero, smul_zero] at this
    simpa using this.trans_isBigO (Asymptotics.isBigO_refl _ _).norm_left
  · have hx' : 0 < ‖x‖ := norm_pos_iff.2 hx
    have h1 : HasFDerivAt (fun x : E => ‖x‖ ^ 2) (2 • innerSL ℝ x) x :=
      (hasStrictFDerivAt_norm_sq x).hasFDerivAt
    have h2 : HasDerivAt (fun s => g (√s)) (‖x‖ * dd g ‖x‖ * (1 / (2 * ‖x‖))) (‖x‖ ^ 2) := by
      have a1 : √(‖x‖ ^ 2) = ‖x‖ := Real.sqrt_sq hx'.le
      have a2 := Real.hasDerivAt_sqrt (x := ‖x‖ ^ 2) (by positivity)
      rw [a1] at a2
      have a3 := hd (√(‖x‖ ^ 2))
      have a4 := HasDerivAt.comp (‖x‖ ^ 2) a3 a2
      rw [a1] at a4
      exact a4
    have h3 := h2.comp_hasFDerivAt x h1
    have h4 : ((fun s => g (√s)) ∘ fun x : E => ‖x‖ ^ 2) = fun x : E => g ‖x‖ := by
      funext y
      simp only [Function.comp_apply, Real.sqrt_sq (norm_nonneg y)]
    rw [h4] at h3
    refine h3.congr_fderiv ?_
    ext y
    simp only [smul_apply, smul_eq_mul, nsmul_eq_mul, Nat.cast_ofNat]
    field_simp

theorem contDiff_comp_norm_nat (m : ℕ) : ∀ {g : ℝ → ℝ}, ContDiff ℝ ∞ g → (∀ r, g (-r) = g r) →
    ContDiff ℝ m (fun x : E => g ‖x‖) := by
  induction m with
  | zero => intro g hg _; exact contDiff_zero.2 (hg.continuous.comp continuous_norm)
  | succ m ih =>
    intro g hg heven
    push_cast
    refine contDiff_succ_iff_fderiv.2 ⟨fun x => (hasFDerivAt_comp_norm hg heven x).differentiableAt,
      by simp, ?_⟩
    rw [show fderiv ℝ (fun x : E => g ‖x‖) = fun x => dd g ‖x‖ • innerSL ℝ x from
      funext fun x => (hasFDerivAt_comp_norm hg heven x).fderiv]
    exact (ih (contDiff_dd hg) (dd_even heven)).smul (innerSL ℝ : E →L[ℝ] E →L[ℝ] ℝ).contDiff

end RadialSmooth

/-- (radial smoothness) An even smooth function of the norm is smooth. -/
theorem contDiff_comp_norm {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {g : ℝ → ℝ} (hg : ContDiff ℝ ∞ g) (heven : ∀ r, g (-r) = g r) :
    ContDiff ℝ ∞ (fun x : E => g ‖x‖) :=
  contDiff_infty.2 fun m => RadialSmooth.contDiff_comp_norm_nat m hg heven

end Efimov

end


section

/-! Two-body problem at critical coupling: the positive zero-energy resonance function.

* The radial equation `w'' = U w` is solved globally by a contraction in a weighted sup norm.
* `u(x) = w(|x|) / |x|` is a smooth radial solution of `Δu = V u` (radial smoothness is
  `contDiff_comp_norm` in `RadialSmooth.lean`).
* `u > 0`: if `u` vanished on a first sphere, the truncations `u * cut (n * u)` would have form
  tending to zero (ground state representation), and adding a small multiple of a subharmonic bump
  would make the form negative.
* Outside the support of `V`, `w` is affine; its slope is nonnegative as `u > 0` and it cannot be
  positive, since then `u` is bounded below and the coupling would be subcritical. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace Laplacian BoundedContinuousFunction

namespace Efimov

namespace TwoBody

open RadialSmooth

/-! ### The linear equation `w'' = U w` on the line -/

theorem cosh_moment {l : ℝ} (hl : 0 < l) (r : ℝ) :
    r ^ 2 * ∫ σ in (0:ℝ)..1, (1 - σ) * Real.cosh (l * (σ * r)) =
      (Real.cosh (l * r) - 1) / l ^ 2 := by
  have h : ∀ σ ∈ uIcc (0:ℝ) 1, HasDerivAt
      (fun σ => (1 - σ) * r * Real.sinh (l * (σ * r)) / l + Real.cosh (l * (σ * r)) / l ^ 2)
      (r ^ 2 * ((1 - σ) * Real.cosh (l * (σ * r)))) σ := by
    intro σ _
    have h1 : HasDerivAt (fun σ : ℝ => l * (σ * r)) (l * r) σ := by
      simpa using ((hasDerivAt_id σ).mul_const r).const_mul l
    have h4 : HasDerivAt (fun σ : ℝ => (1 - σ) * r) (-r) σ := by
      simpa using ((hasDerivAt_id σ).const_sub 1).mul_const r
    refine (((h4.mul h1.sinh).div_const l).add (h1.cosh.div_const (l ^ 2))).congr_deriv ?_
    field_simp
    ring
  rw [← intervalIntegral.integral_const_mul, intervalIntegral.integral_eq_sub_of_hasDerivAt h
    (Continuous.intervalIntegrable (by fun_prop) _ _)]
  simp
  ring

/-- Global solution of the Volterra equation, by a contraction in a weighted sup norm. -/
theorem exists_volterra {U : ℝ → ℝ} (hU : Continuous U) {M : ℝ} (hM : ∀ r, |U r| ≤ M) :
    ∃ w : ℝ → ℝ, Continuous w ∧ ∀ r, w r = r + r ^ 2 *
      ∫ σ in (0:ℝ)..1, (1 - σ) * (U (σ * r) * w (σ * r)) := by
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 0)
  obtain ⟨l, hl, hl2⟩ : ∃ l : ℝ, 0 < l ∧ l ^ 2 = 2 * M + 1 :=
    ⟨√(2 * M + 1), by positivity, Real.sq_sqrt (by positivity)⟩
  let A : (ℝ →ᵇ ℝ) → ℝ → ℝ := fun v r => r ^ 2 *
    ∫ σ in (0:ℝ)..1, (1 - σ) * (U (σ * r) * (Real.cosh (l * (σ * r)) * v (σ * r)))
  have hAc : ∀ v, Continuous (A v) := by
    intro v
    refine (continuous_pow 2).mul ?_
    refine intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ 0 1
    have := v.continuous
    fun_prop
  have hA : ∀ v r, |A v r| ≤ ‖v‖ / 2 * Real.cosh (l * r) := by
    intro v r
    have hcv := v.continuous
    have b1 : |∫ σ in (0:ℝ)..1, (1 - σ) * (U (σ * r) * (Real.cosh (l * (σ * r)) * v (σ * r)))| ≤
        ∫ σ in (0:ℝ)..1, M * ‖v‖ * ((1 - σ) * Real.cosh (l * (σ * r))) := by
      rw [← Real.norm_eq_abs]
      refine intervalIntegral.norm_integral_le_of_norm_le zero_le_one
        (Eventually.of_forall fun σ hσ => ?_)
        (Continuous.intervalIntegrable (by fun_prop) _ _)
      have h0 : 0 ≤ 1 - σ := sub_nonneg.2 hσ.2
      have h1 := v.norm_coe_le_norm (σ * r)
      have h2 := hM (σ * r)
      have h3 := Real.cosh_pos (l * (σ * r))
      rw [norm_mul, norm_mul, norm_mul, Real.norm_of_nonneg h0, Real.norm_of_nonneg h3.le,
        Real.norm_eq_abs (U _)]
      calc (1 - σ) * (|U (σ * r)| * (Real.cosh (l * (σ * r)) * ‖v (σ * r)‖))
          ≤ (1 - σ) * (M * (Real.cosh (l * (σ * r)) * ‖v‖)) := by gcongr
        _ = _ := by ring
    have hc := Real.one_le_cosh (l * r)
    calc |A v r| = r ^ 2 * |∫ σ in (0:ℝ)..1, (1 - σ) *
          (U (σ * r) * (Real.cosh (l * (σ * r)) * v (σ * r)))| := by
          simp only [A, abs_mul, abs_pow, sq_abs]
      _ ≤ r ^ 2 * ∫ σ in (0:ℝ)..1, M * ‖v‖ * ((1 - σ) * Real.cosh (l * (σ * r))) := by gcongr
      _ = M * ‖v‖ * ((Real.cosh (l * r) - 1) / l ^ 2) := by
          rw [intervalIntegral.integral_const_mul, ← cosh_moment hl r]; ring
      _ ≤ ‖v‖ / 2 * Real.cosh (l * r) := by
          have h1 : M * ((Real.cosh (l * r) - 1) / l ^ 2) ≤ Real.cosh (l * r) / 2 := by
            rw [hl2, mul_div_assoc', div_le_div_iff₀ (by positivity) two_pos]
            nlinarith
          calc _ = ‖v‖ * (M * ((Real.cosh (l * r) - 1) / l ^ 2)) := by ring
            _ ≤ ‖v‖ * (Real.cosh (l * r) / 2) := by gcongr
            _ = _ := by ring
  have hAsub : ∀ v v' r, A v r - A v' r = A (v - v') r := by
    intro v v' r
    have hcv := v.continuous
    have hcv' := v'.continuous
    simp only [A]
    rw [← mul_sub, ← intervalIntegral.integral_sub
      (Continuous.intervalIntegrable (by fun_prop) _ _)
      (Continuous.intervalIntegrable (by fun_prop) _ _)]
    congr 1
    refine intervalIntegral.integral_congr fun σ _ => ?_
    simp only [BoundedContinuousFunction.coe_sub, Pi.sub_apply]
    ring
  have hlin : ∀ r, |r| ≤ 1 / l * Real.cosh (l * r) := by
    intro r
    have h1 := Real.cosh_abs (l * r)
    have h2 : |l * r| ≤ Real.sinh |l * r| := Real.self_le_sinh_iff.2 (abs_nonneg _)
    have h3 := (Real.sinh_lt_cosh |l * r|).le
    rw [abs_mul, abs_of_pos hl] at h1 h2 h3
    rw [one_div, inv_mul_eq_div, le_div_iff₀ hl]
    rw [← h1] 
    linarith
  let T : (ℝ →ᵇ ℝ) → (ℝ →ᵇ ℝ) := fun v => BoundedContinuousFunction.ofNormedAddCommGroup
    (fun r => (r + A v r) / Real.cosh (l * r))
    ((continuous_id.add (hAc v)).div₀ (by fun_prop) fun r => (Real.cosh_pos _).ne')
    (1 / l + ‖v‖ / 2) (fun r => by
      have hc := Real.cosh_pos (l * r)
      rw [norm_div, Real.norm_of_nonneg hc.le, div_le_iff₀ hc, add_mul]
      exact (norm_add_le _ _).trans (add_le_add (hlin r) (hA v r)))
  have hTapp : ∀ v r, T v r = (r + A v r) / Real.cosh (l * r) := fun v r => rfl
  have hT : ContractingWith (1 / 2) T := by
    refine ⟨by rw [← NNReal.coe_lt_coe]; norm_num, LipschitzWith.of_dist_le_mul fun v v' => ?_⟩
    rw [dist_eq_norm, dist_eq_norm]
    refine (BoundedContinuousFunction.norm_le (by positivity)).2 fun r => ?_
    have hc := Real.cosh_pos (l * r)
    rw [BoundedContinuousFunction.coe_sub, Pi.sub_apply, hTapp, hTapp, ← sub_div,
      add_sub_add_left_eq_sub, hAsub, norm_div, Real.norm_of_nonneg hc.le, div_le_iff₀ hc]
    refine (hA (v - v') r).trans (le_of_eq ?_)
    push_cast
    ring
  have hfix : T hT.fixedPoint = hT.fixedPoint := hT.fixedPoint_isFixedPt
  set v := hT.fixedPoint with hv
  refine ⟨fun r => Real.cosh (l * r) * v r, by have := v.continuous; fun_prop, fun r => ?_⟩
  have h := hTapp v r
  rw [hfix] at h
  have hc := Real.cosh_pos (l * r)
  simp only [h, A]
  field_simp

/-- Smoothness of solutions of `w'' = U w`. -/
theorem ode_smooth {U w w' : ℝ → ℝ} (hU : ContDiff ℝ ∞ U) (h1 : ∀ r, HasDerivAt w (w' r) r)
    (h2 : ∀ r, HasDerivAt w' (U r * w r) r) : ContDiff ℝ ∞ w := by
  have e1 : deriv w = w' := funext fun r => (h1 r).deriv
  have e2 : deriv w' = fun r => U r * w r := funext fun r => (h2 r).deriv
  refine contDiff_infty.2 fun n => ?_
  induction n with
  | zero => exact contDiff_zero.2 (continuous_iff_continuousAt.2 fun r => (h1 r).continuousAt)
  | succ n ih =>
    have a1 : ContDiff ℝ (n + 1) w' := by
      refine contDiff_succ_iff_deriv.2 ⟨fun r => (h2 r).differentiableAt, by simp, ?_⟩
      rw [e2]
      exact (hU.of_le (by exact_mod_cast le_top)).mul ih
    push_cast
    refine contDiff_succ_iff_deriv.2 ⟨fun r => (h1 r).differentiableAt, by simp, ?_⟩
    rw [e1]
    exact a1.of_le (by exact_mod_cast Nat.le_succ n)

/-- The odd global solution of `w'' = U w`, `w'(0) = 1`, for a bounded even smooth `U`. -/
theorem exists_odd_solution {U : ℝ → ℝ} (hU : ContDiff ℝ ∞ U) (heven : ∀ r, U (-r) = U r)
    {M : ℝ} (hM : ∀ r, |U r| ≤ M) : ∃ w w' : ℝ → ℝ, (∀ r, HasDerivAt w (w' r) r) ∧
      (∀ r, HasDerivAt w' (U r * w r) r) ∧ w' 0 = 1 ∧ (∀ r, w (-r) = -w r) ∧
      ContDiff ℝ ∞ w := by
  obtain ⟨u, hu, hvol⟩ := exists_volterra hU.continuous hM
  have hφ : Continuous fun s => U s * u s := hU.continuous.mul hu
  have hφ' : Continuous fun s => s * (U s * u s) := continuous_id.mul hφ
  have e : ∀ r, u r = r + (r * (∫ s in (0:ℝ)..r, U s * u s) - ∫ s in (0:ℝ)..r, s * (U s * u s)) := by
    intro r
    rw [hvol r]
    have h := intervalIntegral.mul_integral_comp_mul_right
      (f := fun s => (r - s) * (U s * u s)) (a := 0) (b := 1) (c := r)
    simp only [zero_mul, one_mul] at h
    have h' : ∫ s in (0:ℝ)..r, (r - s) * (U s * u s) =
        r * (∫ s in (0:ℝ)..r, U s * u s) - ∫ s in (0:ℝ)..r, s * (U s * u s) := by
      rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_sub
        (Continuous.intervalIntegrable (by fun_prop) _ _)
        (Continuous.intervalIntegrable (by fun_prop) _ _)]
      refine intervalIntegral.integral_congr fun s _ => ?_
      ring
    rw [← h', ← h, pow_two, mul_assoc, ← intervalIntegral.integral_const_mul]
    congr 2
    refine intervalIntegral.integral_congr fun σ _ => ?_
    ring
  let u' : ℝ → ℝ := fun r => 1 + ∫ s in (0:ℝ)..r, U s * u s
  have d1 : ∀ r, HasDerivAt u' (U r * u r) r := fun r =>
    (hφ.integral_hasStrictDerivAt 0 r).hasDerivAt.const_add 1
  have d2 : ∀ r, HasDerivAt u (u' r) r := by
    intro r
    have a1 := (hφ.integral_hasStrictDerivAt 0 r).hasDerivAt
    have a2 := (hφ'.integral_hasStrictDerivAt 0 r).hasDerivAt
    have a3 := (hasDerivAt_id r).add (((hasDerivAt_id r).mul a1).sub a2)
    have a4 : HasDerivAt u _ r := a3.congr_of_eventuallyEq (Eventually.of_forall fun r => e r)
    refine a4.congr_deriv ?_
    simp only [u', id]
    ring
  have n1 : ∀ r, HasDerivAt (fun r => u (-r)) (-(u' (-r))) r := fun r =>
    ((d2 (-r)).comp r (hasDerivAt_neg r)).congr_deriv (by ring)
  have n2 : ∀ r, HasDerivAt (fun r => u' (-r)) (-(U r * u (-r))) r := fun r =>
    ((d1 (-r)).comp r (hasDerivAt_neg r)).congr_deriv (by rw [heven]; ring)
  have o1 : ∀ r, HasDerivAt (fun r => (u r - u (-r)) / 2) ((u' r + u' (-r)) / 2) r := fun r =>
    (((d2 r).sub (n1 r)).div_const 2).congr_deriv (by ring)
  have o2 : ∀ r, HasDerivAt (fun r => (u' r + u' (-r)) / 2) (U r * ((u r - u (-r)) / 2)) r :=
    fun r => (((d1 r).add (n2 r)).div_const 2).congr_deriv (by ring)
  refine ⟨_, _, o1, o2, ?_, fun r => ?_, ode_smooth hU o1 o2⟩
  · simp [u']
  · simp only [neg_neg]; ring

/-! ### Green's identity and the ground state representation -/

/-- The standard orthonormal basis of `Space`. -/
noncomputable abbrev bs : OrthonormalBasis (Fin 3) ℝ Space := EuclideanSpace.basisFun (Fin 3) ℝ

/-- Pointwise scalar product of the gradients of two functions. -/
noncomputable def gr (u v : Space → ℝ) (x : Space) : ℝ :=
  ∑ i, fderiv ℝ u x (bs i) * fderiv ℝ v x (bs i)

theorem gr_self (u : Space → ℝ) (x : Space) : gr u u x = ‖fderiv ℝ u x‖ ^ 2 := by
  rw [bs.norm_dual, gr]
  exact Finset.sum_congr rfl fun i _ => (pow_two _).symm

theorem contDiff_fderiv_apply {u : Space → ℝ} (hu : ContDiff ℝ ∞ u) (v : Space) :
    ContDiff ℝ ∞ (fun x => fderiv ℝ u x v) :=
  (contDiff_infty_iff_fderiv.1 hu).2.clm_apply contDiff_const

theorem laplacian_apply {u : Space → ℝ} (hu : ContDiff ℝ ∞ u) (x : Space) :
    (Δ u) x = ∑ i, fderiv ℝ (fun y => fderiv ℝ u y (bs i)) x (bs i) := by
  rw [InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis u bs]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [iteratedFDeriv_two_apply]
  have h : DifferentiableAt ℝ (fderiv ℝ u) x :=
    (contDiff_infty_iff_fderiv.1 hu).2.differentiable (by simp) x
  have h2 := (h.hasFDerivAt.clm_apply (hasFDerivAt_const (bs i) x)).fderiv
  rw [h2]
  simp

theorem continuous_gr {u v : Space → ℝ} (hu : ContDiff ℝ ∞ u) (hv : ContDiff ℝ ∞ v) :
    Continuous (gr u v) :=
  continuous_finsetSum _ fun i _ =>
    (contDiff_fderiv_apply hu (bs i)).continuous.mul (contDiff_fderiv_apply hv (bs i)).continuous

theorem contDiff_laplacian {u : Space → ℝ} (hu : ContDiff ℝ ∞ u) : ContDiff ℝ ∞ (Δ u) := by
  rw [show Δ u = fun x => ∑ i, fderiv ℝ (fun y => fderiv ℝ u y (bs i)) x (bs i) from
    funext (laplacian_apply hu)]
  exact ContDiff.sum fun i _ => contDiff_fderiv_apply (contDiff_fderiv_apply hu _) _

theorem hasCompactSupport_gr {u v : Space → ℝ} (hc : HasCompactSupport v) :
    HasCompactSupport (gr u v) := by
  refine (hc.fderiv ℝ).mono' fun x hx => ?_
  refine subset_closure ?_
  rw [Function.mem_support] at hx ⊢
  contrapose! hx
  simp [gr, hx]

/-- Green's identity: `∫ ∇u · ∇v = -∫ (Δu) v` for a test function `v`. -/
theorem green {u v : Space → ℝ} (hu : ContDiff ℝ ∞ u) (hv : ContDiff ℝ ∞ v)
    (hc : HasCompactSupport v) : ∫ x, gr u v x = -∫ x, (Δ u) x * v x := by
  have hd : ∀ i, HasCompactSupport (fun x => fderiv ℝ v x (bs i)) := fun i =>
    hc.fderiv_apply ℝ (bs i)
  have c1 : ∀ i, ContDiff ℝ ∞ (fun x => fderiv ℝ u x (bs i)) := fun i =>
    contDiff_fderiv_apply hu _
  have c2 : ∀ i, ContDiff ℝ ∞ (fun x => fderiv ℝ v x (bs i)) := fun i =>
    contDiff_fderiv_apply hv _
  have c3 : ∀ i, ContDiff ℝ ∞ (fun x => fderiv ℝ (fun y => fderiv ℝ u y (bs i)) x (bs i)) :=
    fun i => contDiff_fderiv_apply (c1 i) _
  have i1 : ∀ i, Integrable (fun x => fderiv ℝ u x (bs i) * fderiv ℝ v x (bs i)) := fun i =>
    ((c1 i).continuous.mul (c2 i).continuous).integrable_of_hasCompactSupport (hd i).mul_left
  have i2 : ∀ i, Integrable
      (fun x => fderiv ℝ (fun y => fderiv ℝ u y (bs i)) x (bs i) * v x) := fun i =>
    ((c3 i).continuous.mul hv.continuous).integrable_of_hasCompactSupport hc.mul_left
  have i3 : ∀ i, Integrable (fun x => fderiv ℝ u x (bs i) * v x) := fun i =>
    ((c1 i).continuous.mul hv.continuous).integrable_of_hasCompactSupport hc.mul_left
  simp only [gr]
  rw [integral_finsetSum _ fun i _ => i1 i]
  have e : ∀ i, ∫ x, fderiv ℝ u x (bs i) * fderiv ℝ v x (bs i) =
      -∫ x, fderiv ℝ (fun y => fderiv ℝ u y (bs i)) x (bs i) * v x := fun i =>
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (i2 i) (i1 i) (i3 i)
      (fun x _ => (c1 i).differentiable (by simp) x) (fun x _ => hv.differentiable (by simp) x)
  rw [Finset.sum_congr rfl fun i _ => e i, Finset.sum_neg_distrib,
    ← integral_finsetSum _ fun i _ => i2 i]
  congr 1
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  simp only [laplacian_apply hu, Finset.sum_mul]

theorem fderiv_mul_apply {u v : Space → ℝ} (hu : ContDiff ℝ ∞ u) (hv : ContDiff ℝ ∞ v)
    (x y : Space) : fderiv ℝ (fun x => u x * v x) x y =
      u x * fderiv ℝ v x y + v x * fderiv ℝ u x y := by
  rw [fderiv_fun_mul (hu.differentiable (by simp) x) (hv.differentiable (by simp) x)]
  simp

/-- Ground state representation: if `Δ u = V u`, then the form of `u g` is `∫ u² |∇g|²`. -/
theorem pairForm_mul {V u g : Space → ℝ} (hu : ContDiff ℝ ∞ u)
    (hΔ : ∀ x, (Δ u) x = V x * u x) (hg : ContDiff ℝ ∞ g) (hc : HasCompactSupport g) :
    pairForm V (fun x => u x * g x) = ∫ x, u x ^ 2 * ‖fderiv ℝ g x‖ ^ 2 := by
  have hv : ContDiff ℝ ∞ (fun x => u x * (g x * g x)) := hu.mul (hg.mul hg)
  have hvc : HasCompactSupport (fun x => u x * (g x * g x)) := hc.mul_left.mul_left
  have h1 := green hu hv hvc
  have i1 : Integrable (gr u fun x => u x * (g x * g x)) :=
    (continuous_gr hu hv).integrable_of_hasCompactSupport (hasCompactSupport_gr hvc)
  have i2 : Integrable (fun x => (Δ u) x * (u x * (g x * g x))) :=
    ((contDiff_laplacian hu).continuous.mul hv.continuous).integrable_of_hasCompactSupport
      hvc.mul_left
  have i3 : Integrable (fun x => u x ^ 2 * ‖fderiv ℝ g x‖ ^ 2) := by
    have c1 : Continuous (fun x => ‖fderiv ℝ g x‖ ^ 2) :=
      (hg.continuous_fderiv (by simp)).norm.pow 2
    have c2 : HasCompactSupport (fun x => ‖fderiv ℝ g x‖ ^ 2) :=
      (hc.fderiv ℝ).comp_left (g := fun L : Space →L[ℝ] ℝ => ‖L‖ ^ 2) (by simp)
    exact ((hu.continuous.pow 2).mul c1).integrable_of_hasCompactSupport c2.mul_left
  have e : ∀ x, ‖fderiv ℝ (fun x => u x * g x) x‖ ^ 2 + V x * (u x * g x) ^ 2 =
      u x ^ 2 * ‖fderiv ℝ g x‖ ^ 2 +
        (gr u (fun x => u x * (g x * g x)) x + (Δ u) x * (u x * (g x * g x))) := by
    intro x
    have e1 : ∀ i, fderiv ℝ (fun x => u x * (g x * g x)) x (bs i) =
        u x * (g x * fderiv ℝ g x (bs i) + g x * fderiv ℝ g x (bs i)) +
          g x * g x * fderiv ℝ u x (bs i) := fun i => by
      rw [fderiv_mul_apply hu (hg.mul hg), fderiv_mul_apply hg hg]
    rw [hΔ, bs.norm_dual, bs.norm_dual, gr, Finset.mul_sum]
    simp only [fderiv_mul_apply hu hg, e1]
    rw [← add_assoc, ← Finset.sum_add_distrib]
    congr 1
    · exact Finset.sum_congr rfl fun i _ => by ring
    · ring
  have i4 : Integrable (fun x => gr u (fun x => u x * (g x * g x)) x +
      (Δ u) x * (u x * (g x * g x))) := i1.add i2
  rw [pairForm, integral_congr_ae (Eventually.of_forall e), integral_add i3 i4,
    integral_add i1 i2, h1]
  ring

/-- Expansion of the form of `F + t η` for test functions. -/
theorem pairForm_add_smul {V F η : Space → ℝ} (hV : Continuous V) (hF : ContDiff ℝ ∞ F)
    (hFc : HasCompactSupport F) (hη : ContDiff ℝ ∞ η) (hηc : HasCompactSupport η) (t : ℝ) :
    pairForm V (fun x => F x + t * η x) = pairForm V F +
      2 * t * (∫ x, (V x * η x - (Δ η) x) * F x) + t ^ 2 * pairForm V η := by
  have i1 : Integrable (fun x => ‖fderiv ℝ F x‖ ^ 2 + V x * F x ^ 2) :=
    (integrable_grad hF hFc).add (integrable_pot hV hF hFc)
  have i2 : Integrable (fun x => ‖fderiv ℝ η x‖ ^ 2 + V x * η x ^ 2) :=
    (integrable_grad hη hηc).add (integrable_pot hV hη hηc)
  have i3 : Integrable (gr η F) :=
    (continuous_gr hη hF).integrable_of_hasCompactSupport (hasCompactSupport_gr hFc)
  have i4 : Integrable (fun x => V x * η x * F x) :=
    ((hV.mul hη.continuous).mul hF.continuous).integrable_of_hasCompactSupport hFc.mul_left
  have i5 : Integrable (fun x => (Δ η) x * F x) :=
    ((contDiff_laplacian hη).continuous.mul hF.continuous).integrable_of_hasCompactSupport
      hFc.mul_left
  have h1 := green hη hF hFc
  have e : ∀ x, ‖fderiv ℝ (fun x => F x + t * η x) x‖ ^ 2 + V x * (F x + t * η x) ^ 2 =
      (‖fderiv ℝ F x‖ ^ 2 + V x * F x ^ 2) + (2 * t * (gr η F x + V x * η x * F x) +
        t ^ 2 * (‖fderiv ℝ η x‖ ^ 2 + V x * η x ^ 2)) := by
    intro x
    have hd : ∀ y, fderiv ℝ (fun x => F x + t * η x) x y =
        fderiv ℝ F x y + t * fderiv ℝ η x y := fun y => by
      rw [fderiv_fun_add (hF.differentiable (by simp) x)
        ((hη.differentiable (by simp) x).const_mul t),
        fderiv_const_mul (hη.differentiable (by simp) x)]
      simp
    rw [bs.norm_dual, bs.norm_dual, bs.norm_dual, gr]
    simp only [hd]
    have : ∑ i, (fderiv ℝ F x (bs i) + t * fderiv ℝ η x (bs i)) ^ 2 =
        ∑ i, fderiv ℝ F x (bs i) ^ 2 + 2 * t * (∑ i, fderiv ℝ η x (bs i) * fderiv ℝ F x (bs i)) +
          t ^ 2 * ∑ i, fderiv ℝ η x (bs i) ^ 2 := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [this]
    ring
  have h2 : ∫ x, (V x * η x - (Δ η) x) * F x = ∫ x, (gr η F x + V x * η x * F x) := by
    rw [integral_add i3 i4, h1, neg_add_eq_sub, ← integral_sub i4 i5]
    exact integral_congr_ae (Eventually.of_forall fun x => by ring)
  have i6 : Integrable (fun x => 2 * t * (gr η F x + V x * η x * F x)) :=
    (i3.add i4).const_mul _
  have i7 : Integrable (fun x => t ^ 2 * (‖fderiv ℝ η x‖ ^ 2 + V x * η x ^ 2)) := i2.const_mul _
  have i8 : Integrable (fun x => 2 * t * (gr η F x + V x * η x * F x) +
      t ^ 2 * (‖fderiv ℝ η x‖ ^ 2 + V x * η x ^ 2)) := i6.add i7
  rw [h2, pairForm, integral_congr_ae (Eventually.of_forall e), integral_add i1 i8,
    integral_add i6 i7, integral_const_mul, integral_const_mul]
  simp only [pairForm]
  ring

/-! ### Positivity of zero modes from stability -/

theorem laplacian_norm_sq (x : Space) : (Δ (fun x : Space => ‖x‖ ^ 2)) x = 6 := by
  have h1 : ∀ y v : Space, fderiv ℝ (fun x : Space => ‖x‖ ^ 2) y v = 2 * inner ℝ y v := by
    intro y v
    rw [(hasStrictFDerivAt_norm_sq y).hasFDerivAt.fderiv]
    simp
  rw [laplacian_apply (contDiff_norm_sq ℝ)]
  simp only [h1]
  have h2 : ∀ i, fderiv ℝ (fun y : Space => 2 * inner ℝ y (bs i)) x (bs i) = 2 := by
    intro i
    have h3 : HasFDerivAt (fun y : Space => 2 * inner ℝ y (bs i))
        ((2 : ℝ) • (innerSL ℝ (bs i))) x := by
      have := ((innerSL ℝ (bs i)).hasFDerivAt (x := x)).const_mul 2
      refine this.congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)
      simp [real_inner_comm]
    rw [h3.fderiv]
    simp
  rw [Finset.sum_congr rfl fun i _ => h2 i]
  norm_num

/-- A nonnegative test function which is strictly subharmonic on a given ball. -/
theorem exists_subharmonic_bump {R : ℝ} (hR : 0 < R) : ∃ η : Space → ℝ, ContDiff ℝ ∞ η ∧
    HasCompactSupport η ∧ (∀ x, 0 ≤ η x) ∧ ∀ x, ‖x‖ < R → (Δ η) x = 6 := by
  let χ : ContDiffBump (0 : Space) := ⟨R, R + 1, hR, by linarith⟩
  refine ⟨fun x => ‖x‖ ^ 2 * χ x, (contDiff_norm_sq ℝ).mul χ.contDiff,
    χ.hasCompactSupport.mul_left, fun x => mul_nonneg (by positivity) χ.nonneg, fun x hx => ?_⟩
  have h1 : (fun x : Space => ‖x‖ ^ 2 * χ x) =ᶠ[𝓝 x] fun x => ‖x‖ ^ 2 := by
    filter_upwards [χ.eventuallyEq_one_of_mem_ball (x := x) (by simpa using hx)] with y hy
    simp [hy]
  rw [(InnerProductSpace.laplacian_congr_nhds h1).eq_of_nhds]
  exact laplacian_norm_sq x

/-- A smooth cutoff on the line, `0` on `s ≤ 1` and `1` on `s ≥ 2`. -/
noncomputable def cut (s : ℝ) : ℝ := Real.smoothTransition (s - 1)

theorem contDiff_cut : ContDiff ℝ ∞ cut :=
  Real.smoothTransition.contDiff.comp (contDiff_id.sub contDiff_const)

theorem cut_zero {s : ℝ} (h : s ≤ 1) : cut s = 0 :=
  Real.smoothTransition.zero_of_nonpos (by linarith)

theorem cut_one {s : ℝ} (h : 2 ≤ s) : cut s = 1 :=
  Real.smoothTransition.one_of_one_le (by linarith)

theorem cut_nonneg (s : ℝ) : 0 ≤ cut s := Real.smoothTransition.nonneg _

/-- Interior cutoffs adapted to a function `u` which is positive in a ball and vanishes on the
boundary sphere. -/
theorem exists_cutoffs {u : Space → ℝ} (hu : ContDiff ℝ ∞ u) {R : ℝ}
    (hpos : ∀ x, ‖x‖ < R → 0 < u x) (hzero : ∀ x, ‖x‖ = R → u x = 0) :
    ∃ (g : ℕ → Space → ℝ) (K : ℝ), (∀ n, ContDiff ℝ ∞ (g n)) ∧
      (∀ n x, R ≤ ‖x‖ → g n x = 0) ∧ (∀ n x, 0 ≤ g n x) ∧
      (∀ (n : ℕ) x, ‖x‖ < R → 2 ≤ ((n : ℝ) + 1) * u x → g n x = 1) ∧
      (∀ n x, R ≤ ‖x‖ → fderiv ℝ (g n) x = 0) ∧
      (∀ (n : ℕ) x, ‖x‖ < R → 2 < ((n : ℝ) + 1) * u x → fderiv ℝ (g n) x = 0) ∧
      (∀ n x, u x ^ 2 * ‖fderiv ℝ (g n) x‖ ^ 2 ≤ K) := by
  let g : ℕ → Space → ℝ := fun n x => if ‖x‖ < R then cut (((n : ℝ) + 1) * u x) else 0
  have hin : ∀ (n : ℕ) x, ‖x‖ < R → g n =ᶠ[𝓝 x] fun y => cut (((n : ℝ) + 1) * u y) := by
    intro n x hx
    filter_upwards [(isOpen_lt continuous_norm continuous_const).mem_nhds hx] with y hy
    exact ite_eq_left hy
  have hout : ∀ (n : ℕ) x, R ≤ ‖x‖ → g n =ᶠ[𝓝 x] fun _ => 0 := by
    intro n x hx
    rcases hx.eq_or_lt with h | h
    · have h1 : ∀ᶠ y in 𝓝 x, ((n : ℝ) + 1) * u y < 1 := by
        have hc : Continuous fun y => ((n : ℝ) + 1) * u y := continuous_const.mul hu.continuous
        refine hc.continuousAt.eventually_lt continuousAt_const ?_
        simp [hzero x h.symm]
      filter_upwards [h1] with y hy
      simp only [g]
      split_ifs
      · exact cut_zero hy.le
      · rfl
    · filter_upwards [(isOpen_lt continuous_const continuous_norm).mem_nhds h] with y hy
      exact ite_eq_right (not_lt.2 (le_of_lt hy))
  have hsm : ∀ n : ℕ, ContDiff ℝ ∞ fun y => cut (((n : ℝ) + 1) * u y) := fun n =>
    contDiff_cut.comp (contDiff_const.mul hu)
  have hflat : ∀ (n : ℕ) x, ‖x‖ < R → 2 < ((n : ℝ) + 1) * u x → fderiv ℝ (g n) x = 0 := by
    intro n x hx h2
    have h1 : ∀ᶠ y in 𝓝 x, 2 < ((n : ℝ) + 1) * u y := by
      have hc : Continuous fun y => ((n : ℝ) + 1) * u y := continuous_const.mul hu.continuous
      exact continuousAt_const.eventually_lt hc.continuousAt h2
    have h3 : g n =ᶠ[𝓝 x] fun _ => 1 := by
      filter_upwards [hin n x hx, h1] with y hy hy2
      rw [hy]
      exact cut_one hy2.le
    rw [h3.fderiv_eq]
    simp
  obtain ⟨C, hC⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 2)).exists_bound_of_continuousOn
    (f := deriv cut) (contDiff_cut.continuous_deriv (by simp)).continuousOn
  obtain ⟨L, hL⟩ := (isCompact_closedBall (0 : Space) R).exists_bound_of_continuousOn
    (f := fderiv ℝ u) (hu.continuous_fderiv (by simp)).continuousOn
  refine ⟨g, (2 * C * L) ^ 2, fun n => contDiff_iff_contDiffAt.2 fun x => ?_, fun n x hx => ?_,
    fun n x => ?_, fun n x hx h2 => ?_, fun n x hx => ?_, hflat, fun n x => ?_⟩
  · rcases lt_or_ge ‖x‖ R with hx | hx
    · exact (hsm n).contDiffAt.congr_of_eventuallyEq (hin n x hx)
    · exact contDiffAt_const.congr_of_eventuallyEq (hout n x hx)
  · exact ite_eq_right (not_lt.2 hx)
  · simp only [g]
    split_ifs
    · exact cut_nonneg _
    · exact le_rfl
  · simp only [g]
    rw [ite_eq_left hx, cut_one h2]
  · rw [(hout n x hx).fderiv_eq]
    simp
  · rcases lt_or_ge ‖x‖ R with hx | hx
    · rcases lt_or_ge 2 (((n : ℝ) + 1) * u x) with h2 | h2
      · rw [hflat n x hx h2]
        simp only [norm_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero]
        positivity
      · have hux := hpos x hx
        have hn : (0 : ℝ) < (n : ℝ) + 1 := by positivity
        have hC' := hC (((n : ℝ) + 1) * u x) ⟨by positivity, h2⟩
        have hL' := hL x (by simpa using hx.le)
        have hd : HasFDerivAt (g n)
            (deriv cut (((n : ℝ) + 1) * u x) • (((n : ℝ) + 1) • fderiv ℝ u x)) x := by
          have a1 := ((hu.differentiable (by simp) x).hasFDerivAt).const_mul ((n : ℝ) + 1)
          have a2 : HasDerivAt cut (deriv cut (((n : ℝ) + 1) * u x)) (((n : ℝ) + 1) * u x) :=
            (contDiff_cut.differentiable (by simp) _).hasDerivAt
          have a3 := a2.comp_hasFDerivAt x a1
          exact a3.congr_of_eventuallyEq (hin n x hx)
        rw [hd.fderiv, ← mul_pow, norm_smul, norm_smul, Real.norm_of_nonneg hn.le]
        have hC0 : 0 ≤ C := (norm_nonneg _).trans hC'
        have hL0 : 0 ≤ L := (norm_nonneg _).trans hL'
        refine pow_le_pow_left₀ (by positivity) ?_ 2
        calc u x * (‖deriv cut (((n : ℝ) + 1) * u x)‖ * (((n : ℝ) + 1) * ‖fderiv ℝ u x‖))
            = (((n : ℝ) + 1) * u x) * ‖deriv cut (((n : ℝ) + 1) * u x)‖ * ‖fderiv ℝ u x‖ := by ring
          _ ≤ 2 * C * L := by gcongr
    · rw [(hout n x hx).fderiv_eq]
      simp only [fderiv_fun_const, Pi.zero_apply, norm_zero, ne_eq, OfNat.ofNat_ne_zero,
        not_false_eq_true, zero_pow, mul_zero]
      positivity

/-- A zero-energy solution that is positive in a ball cannot vanish on its boundary, if the
quadratic form is nonnegative. -/
theorem not_vanish_on_sphere {V : Space → ℝ} (hV : Continuous V) (hVn : ∀ x, V x ≤ 0)
    (stable : ∀ f : Space → ℝ, ContDiff ℝ ∞ f → HasCompactSupport f → 0 ≤ pairForm V f)
    {u : Space → ℝ} (hu : ContDiff ℝ ∞ u) (hΔ : ∀ x, (Δ u) x = V x * u x) {R : ℝ} (hR : 0 < R)
    (hpos : ∀ x, ‖x‖ < R → 0 < u x) (hzero : ∀ x, ‖x‖ = R → u x = 0) : False := by
  obtain ⟨g, K, hg, hgout, hg0, hg1, hgd, hgf, hgK⟩ := exists_cutoffs hu hpos hzero
  obtain ⟨η, hη, hηc, hη0, hηΔ⟩ := exists_subharmonic_bump hR
  have hgc : ∀ n, HasCompactSupport (g n) := fun n =>
    HasCompactSupport.intro (isCompact_closedBall (0 : Space) R) fun x hx =>
      hgout n x (le_of_lt (by simpa using hx))
  let F : ℕ → Space → ℝ := fun n x => u x * g n x
  have hF : ∀ n, ContDiff ℝ ∞ (F n) := fun n => hu.mul (hg n)
  have hFc : ∀ n, HasCompactSupport (F n) := fun n => (hgc n).mul_left
  -- the form of the truncated functions tends to zero
  have hQ : Tendsto (fun n => pairForm V (F n)) atTop (𝓝 0) := by
    have e : ∀ n, pairForm V (F n) = ∫ x, u x ^ 2 * ‖fderiv ℝ (g n) x‖ ^ 2 := fun n =>
      pairForm_mul hu hΔ (hg n) (hgc n)
    simp only [e]
    rw [← integral_zero Space ℝ (μ := volume)]
    refine tendsto_integral_of_dominated_convergence
      ((Metric.closedBall (0 : Space) R).indicator fun _ => K) (fun n => ?_) ?_ (fun n => ?_) ?_
    · exact ((hu.continuous.pow 2).mul
        (((hg n).continuous_fderiv (by simp)).norm.pow 2)).aestronglyMeasurable
    · exact (integrable_indicator_iff measurableSet_closedBall).2
        (integrableOn_const (isCompact_closedBall (0 : Space) R).measure_lt_top.ne)
    · refine Eventually.of_forall fun x => ?_
      rw [Real.norm_of_nonneg (by positivity)]
      by_cases hx : x ∈ Metric.closedBall (0 : Space) R
      · rw [indicator_of_mem hx]
        exact hgK n x
      · rw [indicator_of_notMem hx, hgd n x (le_of_lt (by simpa using hx))]
        simp
    · refine Eventually.of_forall fun x => ?_
      rcases lt_or_ge ‖x‖ R with hx | hx
      · refine tendsto_const_nhds.congr' ?_
        have hux := hpos x hx
        obtain ⟨N, hN⟩ := exists_nat_gt (2 / u x)
        filter_upwards [eventually_ge_atTop N] with n hn
        rw [hgf n x hx]
        · simp
        · rw [div_lt_iff₀ hux] at hN
          have : (N : ℝ) ≤ n := by exact_mod_cast hn
          nlinarith
      · simp only [hgd _ x hx]
        simp
  -- a uniform lower bound for the mass of the truncated functions
  obtain ⟨m, hm, hmu⟩ : ∃ m : ℝ, 0 < m ∧ ∀ x, ‖x‖ ≤ R / 2 → m ≤ u x := by
    obtain ⟨x0, hx0, hmin⟩ := (isCompact_closedBall (0 : Space) (R / 2)).exists_isMinOn
      ⟨0, by simp; positivity⟩ hu.continuous.continuousOn
    refine ⟨u x0, hpos x0 ?_, fun x hx => hmin (by simpa using hx)⟩
    have : ‖x0‖ ≤ R / 2 := by simpa using hx0
    linarith
  obtain ⟨n0, hn0⟩ := exists_nat_gt (2 / m)
  have hB : ∀ n, n0 ≤ n → ∫ x, (V x * η x - (Δ η) x) * F n x ≤
      -(6 * m * (volume (Metric.closedBall (0 : Space) (R / 2))).toReal) := by
    intro n hn
    have hfin : volume (Metric.closedBall (0 : Space) (R / 2)) ≠ ⊤ :=
      (isCompact_closedBall (0 : Space) (R / 2)).measure_lt_top.ne
    have h1 : ∫ x, (Metric.closedBall (0 : Space) (R / 2)).indicator (fun _ => -(6 * m)) x =
        -(6 * m * (volume (Metric.closedBall (0 : Space) (R / 2))).toReal) := by
      rw [integral_indicator measurableSet_closedBall, setIntegral_const, smul_eq_mul,
        Measure.real]
      ring
    rw [← h1]
    refine integral_mono ?_ ?_ fun x => ?_
    · exact (((hV.mul hη.continuous).sub (contDiff_laplacian hη).continuous).mul
        (hF n).continuous).integrable_of_hasCompactSupport (hFc n).mul_left
    · exact (integrable_indicator_iff measurableSet_closedBall).2 (integrableOn_const hfin)
    · rcases lt_or_ge ‖x‖ R with hx | hx
      · have hux := hpos x hx
        have a1 : V x * η x ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (hVn x) (hη0 x)
        have a2 : 0 ≤ F n x := mul_nonneg hux.le (hg0 n x)
        simp only [hηΔ x hx]
        by_cases hx2 : x ∈ Metric.closedBall (0 : Space) (R / 2)
        · rw [indicator_of_mem hx2]
          have hmx := hmu x (by simpa using hx2)
          have h3 : g n x = 1 := by
            refine hg1 n x hx ?_
            rw [div_lt_iff₀ hm] at hn0
            have : (n0 : ℝ) ≤ n := by exact_mod_cast hn
            have hn' : (0 : ℝ) ≤ n := by positivity
            nlinarith
          have h4 : F n x = u x := by simp [F, h3]
          rw [h4]
          nlinarith
        · rw [indicator_of_notMem hx2]
          exact mul_nonpos_of_nonpos_of_nonneg (by linarith) a2
      · have h3 : F n x = 0 := by simp [F, hgout n x hx]
        have hx2 : x ∉ Metric.closedBall (0 : Space) (R / 2) := by
          simp only [Metric.mem_closedBall, dist_zero_right, not_le]
          linarith
        simp only [h3, mul_zero, indicator_of_notMem hx2]
        exact le_rfl
  set c : ℝ := 6 * m * (volume (Metric.closedBall (0 : Space) (R / 2))).toReal with hc
  have hc0 : 0 < c := by
    have : 0 < (volume (Metric.closedBall (0 : Space) (R / 2))).toReal :=
      ENNReal.toReal_pos (Metric.measure_closedBall_pos volume _ (by positivity)).ne'
        (isCompact_closedBall (0 : Space) (R / 2)).measure_lt_top.ne
    positivity
  have hQη := stable η hη hηc
  set q := pairForm V η with hq
  -- the trial functions `F n + t η`
  have key : ∀ t : ℝ, 0 < t → 0 ≤ 0 + 2 * t * (-c) + t ^ 2 * q := by
    intro t ht
    refine ge_of_tendsto ((hQ.add_const (2 * t * (-c))).add_const (t ^ 2 * q)) ?_
    filter_upwards [eventually_ge_atTop n0] with n hn
    have h1 := stable (fun x => F n x + t * η x) ((hF n).add (contDiff_const.mul hη))
      ((hFc n).add hηc.mul_left)
    rw [pairForm_add_smul hV (hF n) (hFc n) hη hηc t] at h1
    have h2 := hB n hn
    nlinarith
  have h := key (c / (q + 1)) (by positivity)
  have hq1 : 0 < q + 1 := by linarith
  have e : 0 + 2 * (c / (q + 1)) * (-c) + (c / (q + 1)) ^ 2 * q =
      -(c ^ 2 * (q + 2) / (q + 1) ^ 2) := by
    field_simp
    ring
  rw [e] at h
  have : 0 < c ^ 2 * (q + 2) / (q + 1) ^ 2 := by positivity
  linarith

/-! ### The radial zero-energy solution -/

theorem laplacian_comp_norm {g : ℝ → ℝ} (hg : ContDiff ℝ ∞ g) (heven : ∀ r, g (-r) = g r)
    (x : Space) : (Δ (fun x : Space => g ‖x‖)) x =
      3 * dd g ‖x‖ + ‖x‖ ^ 2 * dd (dd g) ‖x‖ := by
  have h1 : ∀ y v : Space, fderiv ℝ (fun x : Space => g ‖x‖) y v = dd g ‖y‖ * inner ℝ y v := by
    intro y v
    rw [(hasFDerivAt_comp_norm hg heven y).fderiv]
    simp
  rw [laplacian_apply (contDiff_comp_norm hg heven)]
  simp only [h1]
  have h2 : ∀ i, fderiv ℝ (fun y : Space => dd g ‖y‖ * inner ℝ y (bs i)) x (bs i) =
      dd g ‖x‖ + dd (dd g) ‖x‖ * inner ℝ x (bs i) ^ 2 := by
    intro i
    have h3 : HasFDerivAt (fun y : Space => inner ℝ y (bs i)) (innerSL ℝ (bs i)) x := by
      refine ((innerSL ℝ (bs i)).hasFDerivAt (x := x)).congr_of_eventuallyEq
        (Eventually.of_forall fun y => ?_)
      simp [real_inner_comm]
    have h4 : HasFDerivAt (fun y : Space => dd g ‖y‖ * inner ℝ y (bs i)) _ x :=
      (hasFDerivAt_comp_norm (contDiff_dd hg) (dd_even heven) x).mul h3
    rw [h4.fderiv]
    simp
    ring
  rw [Finset.sum_congr rfl fun i _ => h2 i, Finset.sum_add_distrib, ← Finset.mul_sum,
    bs.sum_sq_inner_left x]
  simp
  ring

/-- From an odd solution of `w'' = U w` to a smooth radial zero-energy solution `w(r)/r`. -/
theorem exists_profile {U w w' : ℝ → ℝ} (hU : ContDiff ℝ ∞ U)
    (h1 : ∀ r, HasDerivAt w (w' r) r) (h2 : ∀ r, HasDerivAt w' (U r * w r) r) (h0 : w' 0 = 1)
    (hodd : ∀ r, w (-r) = -w r) (hw : ContDiff ℝ ∞ w) :
    ∃ q : ℝ → ℝ, ContDiff ℝ ∞ q ∧ (∀ r, q (-r) = q r) ∧ q 0 = 1 ∧ (∀ r, w r = r * q r) ∧
      ∀ x : Space, (Δ (fun x : Space => q ‖x‖)) x = U ‖x‖ * q ‖x‖ := by
  have hw0 : w 0 = 0 := by
    have := hodd 0
    simp only [neg_zero] at this
    linarith
  have e1 : deriv w = w' := funext fun r => (h1 r).deriv
  set q : ℝ → ℝ := mom 0 (deriv w) with hqdef
  have hq : ContDiff ℝ ∞ q := contDiff_mom 0 (contDiff_infty_iff_deriv.1 hw).2
  have hqe : ∀ r, q (-r) = q r := mom_even 0 (deriv_even hodd)
  have hwq : ∀ r, w r = r * q r := fun r => by
    have := eq_add_mul_mom (h := w) (hw.of_le (by simp)) r
    rw [hw0, zero_add] at this
    exact this
  have hdq : ∀ r, HasDerivAt q (r * dd q r) r := fun r => by
    rw [← deriv_eq_mul_dd hq hqe r]
    exact (hq.differentiable (by simp) r).hasDerivAt
  have hddq : ∀ r, HasDerivAt (dd q) (r * dd (dd q) r) r := fun r => by
    rw [← deriv_eq_mul_dd (contDiff_dd hq) (dd_even hqe) r]
    exact ((contDiff_dd hq).differentiable (by simp) r).hasDerivAt
  have hw' : w' = fun r => q r + r * (r * dd q r) := by
    funext r
    have a1 : HasDerivAt w (1 * q r + r * (r * dd q r)) r := by
      rw [show w = fun r => r * q r from funext hwq]
      exact (hasDerivAt_id r).mul (hdq r)
    rw [(h1 r).unique a1, one_mul]
  have key : ∀ r, r * (3 * dd q r + r ^ 2 * dd (dd q) r) = r * (U r * q r) := by
    intro r
    have a1 : HasDerivAt w' (r * dd q r + (1 * (r * dd q r) + r * (1 * dd q r +
        r * (r * dd (dd q) r)))) r := by
      rw [hw']
      exact (hdq r).add ((hasDerivAt_id r).mul ((hasDerivAt_id r).mul (hddq r)))
    have a2 := (h2 r).unique a1
    rw [hwq r] at a2
    linarith
  have heq : (fun r => 3 * dd q r + r ^ 2 * dd (dd q) r) = fun r => U r * q r := by
    have c1 := (contDiff_dd hq).continuous
    have c2 := (contDiff_dd (contDiff_dd hq)).continuous
    have c3 := hU.continuous
    have c4 := hq.continuous
    refine Continuous.ext_on (dense_compl_singleton (0 : ℝ)) (by fun_prop) (by fun_prop)
      fun r hr => ?_
    exact mul_left_cancel₀ (by simpa using hr) (key r)
  refine ⟨q, hq, hqe, ?_, hwq, fun x => ?_⟩
  · have := congrFun hw' 0
    simp only [zero_mul, add_zero] at this
    rw [← this, h0]
  · rw [laplacian_comp_norm hq hqe]
    exact congrFun heq ‖x‖

/-- The profile of the zero-energy solution is positive when the form is nonnegative. -/
theorem profile_pos {V : Space → ℝ} (hV : Continuous V) (hVn : ∀ x, V x ≤ 0)
    (stable : ∀ f : Space → ℝ, ContDiff ℝ ∞ f → HasCompactSupport f → 0 ≤ pairForm V f)
    {q : ℝ → ℝ} (hq : ContDiff ℝ ∞ q) (hqe : ∀ r, q (-r) = q r) (hq0 : q 0 = 1)
    (hΔ : ∀ x : Space, (Δ (fun x : Space => q ‖x‖)) x = V x * q ‖x‖) {r : ℝ} (hr : 0 ≤ r) :
    0 < q r := by
  by_contra hneg
  push Not at hneg
  have hivt : ∀ s, 0 ≤ s → q s ≤ 0 → ∃ t, 0 ≤ t ∧ t ≤ s ∧ q t = 0 := by
    intro s hs hqs
    obtain ⟨t, ht, ht0⟩ := intermediate_value_Icc' hs hq.continuous.continuousOn
      (mem_Icc.2 ⟨hqs, by rw [hq0]; exact zero_le_one⟩)
    exact ⟨t, ht.1, ht.2, ht0⟩
  let Z : Set ℝ := {t | 0 ≤ t ∧ q t = 0}
  have hZne : Z.Nonempty := by
    obtain ⟨t, h1, _, h3⟩ := hivt r hr hneg
    exact ⟨t, h1, h3⟩
  have hZb : BddBelow Z := ⟨0, fun t ht => ht.1⟩
  have hZc : IsClosed Z :=
    (isClosed_le continuous_const continuous_id).inter
      (isClosed_eq hq.continuous continuous_const)
  have hR := hZc.csInf_mem hZne hZb
  set R := sInf Z with hRdef
  have hR0 : 0 < R := by
    refine lt_of_le_of_ne hR.1 fun h => ?_
    have := hR.2
    rw [← h, hq0] at this
    exact one_ne_zero this
  refine not_vanish_on_sphere hV hVn stable (contDiff_comp_norm (E := Space) hq hqe) hΔ hR0
    (fun x hx => ?_) fun x hx => by rw [hx]; exact hR.2
  by_contra h
  push Not at h
  obtain ⟨t, h1, h2, h3⟩ := hivt ‖x‖ (norm_nonneg x) h
  exact absurd (csInf_le hZb (show t ∈ Z from ⟨h1, h3⟩)) (not_le.2 (h2.trans_lt hx))

/-- If a positive zero-energy solution is bounded away from zero, the coupling is subcritical. -/
theorem not_threshold_of_lower_bound {V : Space → ℝ} (hV : ContDiff ℝ ∞ V)
    (hVc : HasCompactSupport V) (hVn : ∀ x, V x ≤ 0)
    (threshold : ∀ ε : ℝ, 0 < ε → ∃ f : Space → ℝ, ContDiff ℝ ∞ f ∧ HasCompactSupport f ∧
      pairForm (fun x => (1 + ε) * V x) f < 0)
    {u : Space → ℝ} (hu : ContDiff ℝ ∞ u) (hΔ : ∀ x, (Δ u) x = V x * u x) {c : ℝ} (hc : 0 < c)
    (hcu : ∀ x, c ≤ u x) : False := by
  have hu0 : ∀ x, 0 < u x := fun x => hc.trans_le (hcu x)
  have hW : Continuous (fun x => V x * u x ^ 2) := hV.continuous.mul (hu.continuous.pow 2)
  have hWc : HasCompactSupport (fun x => V x * u x ^ 2) :=
    HasCompactSupport.mul_right (f := V) (f' := fun x => u x ^ 2) hVc
  obtain ⟨C, hC, hSob⟩ := potential_le_kinetic hW hWc
  obtain ⟨ψ, hψ, hψc, hlt⟩ := threshold (c ^ 2 / C) (by positivity)
  obtain ⟨g, hg, hgc, hψg⟩ : ∃ g : Space → ℝ, ContDiff ℝ ∞ g ∧ HasCompactSupport g ∧
      ψ = fun x => u x * g x := by
    refine ⟨fun x => ψ x * (u x)⁻¹, hψ.mul (hu.inv fun x => (hu0 x).ne'), hψc.mul_right, ?_⟩
    funext x
    have := (hu0 x).ne'
    field_simp
  have h1 : pairForm V ψ = ∫ x, u x ^ 2 * ‖fderiv ℝ g x‖ ^ 2 := by
    rw [hψg]
    exact pairForm_mul hu hΔ hg hgc
  have hgi := integrable_grad hg hgc
  have h2 : c ^ 2 * ∫ x, ‖fderiv ℝ g x‖ ^ 2 ≤ pairForm V ψ := by
    rw [h1, ← integral_const_mul]
    refine integral_mono (hgi.const_mul _) ?_ fun x => ?_
    · have c1 : Continuous (fun x => ‖fderiv ℝ g x‖ ^ 2) :=
        (hg.continuous_fderiv (by simp)).norm.pow 2
      have c2 : HasCompactSupport (fun x => ‖fderiv ℝ g x‖ ^ 2) :=
        (hgc.fderiv ℝ).comp_left (g := fun L : Space →L[ℝ] ℝ => ‖L‖ ^ 2) (by simp)
      exact ((hu.continuous.pow 2).mul c1).integrable_of_hasCompactSupport c2.mul_left
    · have := pow_le_pow_left₀ hc.le (hcu x) 2
      exact mul_le_mul_of_nonneg_right this (by positivity)
  have h3 : -(C * ∫ x, ‖fderiv ℝ g x‖ ^ 2) ≤ ∫ x, V x * ψ x ^ 2 := by
    have h4 := hSob g hg hgc
    have h5 : ∫ x, |V x * u x ^ 2| * g x ^ 2 = -∫ x, V x * ψ x ^ 2 := by
      rw [← integral_neg]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      have h6 : V x * u x ^ 2 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (hVn x) (by positivity)
      simp only [abs_of_nonpos h6, hψg]
      ring
    rw [h5] at h4
    linarith
  have h7 := pairForm_eq hV.continuous hψ hψc (1 + c ^ 2 / C)
  have h8 : pairForm V ψ = (∫ x, ‖fderiv ℝ ψ x‖ ^ 2) + ∫ x, V x * ψ x ^ 2 := by
    have h := pairForm_eq hV.continuous hψ hψc 1
    simp only [one_mul] at h
    exact h
  rw [h7] at hlt
  have h9 : c ^ 2 / C * -(C * ∫ x, ‖fderiv ℝ g x‖ ^ 2) ≤ c ^ 2 / C * ∫ x, V x * ψ x ^ 2 :=
    mul_le_mul_of_nonneg_left h3 (by positivity)
  have h10 : c ^ 2 / C * -(C * ∫ x, ‖fderiv ℝ g x‖ ^ 2) = -(c ^ 2 * ∫ x, ‖fderiv ℝ g x‖ ^ 2) := by
    field_simp
  rw [h10] at h9
  rw [h8] at h2
  linarith

/-- Where `U` vanishes the solution of `w'' = U w` is affine. -/
theorem affine_outside {U w w' : ℝ → ℝ} (h1 : ∀ r, HasDerivAt w (w' r) r)
    (h2 : ∀ r, HasDerivAt w' (U r * w r) r) {a : ℝ} (hUa : ∀ r, a ≤ r → U r = 0) {r : ℝ}
    (hr : a ≤ r) : w r = w a + w' a * (r - a) := by
  have hw' : ∀ s, a ≤ s → w' s = w' a := by
    intro s hs
    have h3 := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := a) (b := s) (f := w')
      (f' := fun _ => 0) (fun t ht => by
        rw [uIcc_of_le hs] at ht
        simpa [hUa t ht.1] using h2 t) intervalIntegrable_const
    simp only [intervalIntegral.integral_zero] at h3
    linarith
  have h3 := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := a) (b := r) (f := w)
    (f' := fun _ => w' a) (fun t ht => by
      rw [uIcc_of_le hr] at ht
      rw [← hw' t ht.1]
      exact h1 t) intervalIntegrable_const
  simp only [intervalIntegral.integral_const, smul_eq_mul] at h3
  linarith

end TwoBody

open TwoBody in
/-- The zero-energy resonance: a smooth positive radial solution of `(-Δ + V) f = 0` which equals
`1/|x|` outside a ball containing the support of `V`. -/
theorem exists_resonance {V : Space → ℝ} (hV : IsCritical V) :
    ∃ (f : Space → ℝ) (a : ℝ), 0 < a ∧ ContDiff ℝ ∞ f ∧ (∀ x, 0 < f x) ∧
      (∀ x y, ‖x‖ = ‖y‖ → f x = f y) ∧ (∀ x, a ≤ ‖x‖ → f x = ‖x‖⁻¹) ∧
      (∀ x, a ≤ ‖x‖ → V x = 0) ∧ (∀ x, (Δ f) x = V x * f x) := by
  -- the one-variable profile of the potential
  obtain ⟨e, he⟩ : ∃ e : Space, ‖e‖ = 1 := ⟨EuclideanSpace.single 0 1, by simp⟩
  obtain ⟨U, hUdef⟩ : ∃ U : ℝ → ℝ, U = fun r => V (r • e) := ⟨_, rfl⟩
  have hU : ContDiff ℝ ∞ U := by
    rw [hUdef]
    exact hV.smooth.comp (contDiff_id.smul contDiff_const)
  have hVU : ∀ x, V x = U ‖x‖ := fun x => by
    rw [hUdef]
    exact hV.radial _ _ (by simp [norm_smul, he])
  have hUe : ∀ r, U (-r) = U r := fun r => by
    rw [hUdef]
    exact hV.radial _ _ (by simp [norm_smul])
  obtain ⟨M, hM⟩ := hV.smooth.continuous.bounded_above_of_compact_support hV.compact
  -- the zero-energy solution
  obtain ⟨w, w', h1, h2, h0, hodd, hw⟩ := exists_odd_solution hU hUe (M := M) fun r => by
    rw [hUdef]
    exact hM _
  obtain ⟨q, hq, hqe, hq0, hwq, hΔ⟩ := exists_profile hU h1 h2 h0 hodd hw
  simp only [← hVU] at hΔ
  have hqpos : ∀ r, 0 ≤ r → 0 < q r := fun r hr =>
    profile_pos hV.smooth.continuous hV.nonpos hV.stable hq hqe hq0 hΔ hr
  have hu : ContDiff ℝ ∞ (fun x : Space => q ‖x‖) := contDiff_comp_norm hq hqe
  -- outside the support of the potential
  obtain ⟨a, ha, haV⟩ : ∃ a : ℝ, 0 < a ∧ ∀ x, a ≤ ‖x‖ → V x = 0 := by
    obtain ⟨R, hR⟩ := hV.compact.isCompact.isBounded.subset_closedBall (0 : Space)
    refine ⟨max R 0 + 1, by positivity, fun x hx => image_eq_zero_of_notMem_tsupport fun h => ?_⟩
    have h3 : ‖x‖ ≤ R := by simpa using hR h
    linarith [le_max_left R 0]
  have hUa : ∀ r, a ≤ r → U r = 0 := fun r hr => by
    rw [hUdef]
    refine haV _ ?_
    rw [norm_smul, he, mul_one, Real.norm_of_nonneg (ha.le.trans hr)]
    exact hr
  have haff : ∀ r, a ≤ r → r * q r = a * q a + w' a * (r - a) := fun r hr => by
    rw [← hwq, ← hwq]
    exact affine_outside h1 h2 hUa hr
  have hqa := hqpos a ha.le
  -- the slope is nonnegative by positivity and nonpositive by criticality
  have hslope : w' a = 0 := by
    refine le_antisymm ?_ ?_
    · by_contra hneg
      push Not at hneg
      obtain ⟨r0, hr0, hmin⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := a)).exists_isMinOn
        ⟨0, left_mem_Icc.2 ha.le⟩ hq.continuous.continuousOn
      have hm0 := hqpos r0 hr0.1
      have hmina : q r0 ≤ q a := hmin (right_mem_Icc.2 ha.le)
      refine not_threshold_of_lower_bound hV.smooth hV.compact hV.nonpos hV.threshold hu hΔ
        (c := min (q r0) (w' a)) (lt_min hm0 hneg) fun x => ?_
      rcases le_total ‖x‖ a with hx | hx
      · exact (min_le_left _ _).trans (hmin ⟨norm_nonneg x, hx⟩)
      · have hx0 : 0 < ‖x‖ := ha.trans_le hx
        have h3 := haff ‖x‖ hx
        have h4 := min_le_left (q r0) (w' a)
        have h5 := min_le_right (q r0) (w' a)
        refine le_of_mul_le_mul_left ?_ hx0
        rw [h3]
        calc ‖x‖ * min (q r0) (w' a)
            = a * min (q r0) (w' a) + min (q r0) (w' a) * (‖x‖ - a) := by ring
          _ ≤ a * q a + w' a * (‖x‖ - a) :=
              add_le_add (mul_le_mul_of_nonneg_left (h4.trans hmina) ha.le)
                (mul_le_mul_of_nonneg_right h5 (sub_nonneg.2 hx))
    · by_contra hneg
      push Not at hneg
      have h3 : a ≤ a + a * q a / (-w' a) := by
        have : 0 < -w' a := by linarith
        have : 0 ≤ a * q a / (-w' a) := by positivity
        linarith
      have h4 := haff _ h3
      have h5 : a * q a + w' a * (a + a * q a / (-w' a) - a) = 0 := by
        have : w' a ≠ 0 := hneg.ne
        field_simp
        ring
      rw [h5] at h4
      have h6 := mul_pos (ha.trans_le h3) (hqpos _ (ha.le.trans h3))
      exact h6.ne' h4
  have hb : 0 < a * q a := mul_pos ha hqa
  refine ⟨fun x => (a * q a)⁻¹ * q ‖x‖, a, ha, contDiff_const.mul hu,
    fun x => mul_pos (inv_pos.2 hb) (hqpos _ (norm_nonneg x)), fun x y h => by simp only [h],
    fun x hx => ?_, haV, fun x => ?_⟩
  · have hx0 : 0 < ‖x‖ := ha.trans_le hx
    have h3 := haff ‖x‖ hx
    rw [hslope, zero_mul, add_zero] at h3
    simp only
    rw [← h3]
    have := (hqpos ‖x‖ hx0.le).ne'
    field_simp
  · have h3 := InnerProductSpace.laplacian_smul (a * q a)⁻¹ (f := fun x : Space => q ‖x‖) (x := x)
      (hu.contDiffAt.of_le (by simp))
    have h4 : ((a * q a)⁻¹ • fun x : Space => q ‖x‖) = fun x => (a * q a)⁻¹ * q ‖x‖ := by
      funext y
      simp
    rw [h4] at h3
    rw [h3, hΔ, smul_eq_mul]
    ring

end Efimov

end


section

/-! Transfer of the min-max problem from `Config` to the Euclidean space `E6`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace Transfer

theorem sqrt3_ne : (√3 : ℝ) ≠ 0 := by positivity

theorem sqrt3_mul_inv : (√3 / 2 : ℝ) * (2 / √3) = 1 := by
  have := sqrt3_ne
  field_simp

theorem inv_mul_sqrt3 : (2 / √3 : ℝ) * (√3 / 2) = 1 := by
  have := sqrt3_ne
  field_simp

end Transfer

open Transfer

/-- The change of variables `(x, y) ↦ (x, (2/√3) y)` from `Config` to `E6`. -/
noncomputable def toE6 : Config ≃L[ℝ] E6 where
  toFun p := WithLp.toLp 2 (p.1, (2 / √3 : ℝ) • p.2)
  invFun z := (z.fst, (√3 / 2 : ℝ) • z.snd)
  map_add' p q := by
    apply E6.ext <;> simp
  map_smul' c p := by
    apply E6.ext
    · simp
    · simp [smul_comm c]
  left_inv p := by
    refine Prod.ext rfl ?_
    change (√3 / 2 : ℝ) • ((2 / √3 : ℝ) • p.2) = p.2
    rw [smul_smul, sqrt3_mul_inv, one_smul]
  right_inv z := by
    apply E6.ext
    · rfl
    · change (2 / √3 : ℝ) • ((√3 / 2 : ℝ) • z.snd) = z.snd
      rw [smul_smul, inv_mul_sqrt3, one_smul]
  continuous_toFun := by
    refine (WithLp.prod_continuous_toLp 2 Space Space).comp ?_
    fun_prop
  continuous_invFun := by
    refine Continuous.prodMk ?_ ?_
    · exact (WithLp.fstL 2 ℝ Space Space).continuous
    · exact (WithLp.sndL 2 ℝ Space Space).continuous.const_smul (√3 / 2 : ℝ)

@[simp] theorem toE6_fst (p : Config) : (toE6 p).fst = p.1 := rfl
@[simp] theorem toE6_snd (p : Config) : (toE6 p).snd = (2 / √3 : ℝ) • p.2 := rfl
theorem toE6_symm_apply (z : E6) : toE6.symm z = (z.fst, (√3 / 2 : ℝ) • z.snd) := rfl

theorem flip6_toE6 (x y : Space) : flip6 (toE6 (x, y)) = toE6 (-x, y) := by
  apply E6.ext <;> simp

theorem rot6_toE6 (R : Space ≃ₗᵢ[ℝ] Space) (x y : Space) :
    rot6 R (toE6 (x, y)) = toE6 (R x, R y) := by
  apply E6.ext <;> simp

theorem ex6_toE6 (p : Config) : ex6 (toE6 p) = toE6 (exchange p) := by
  have h0 := sqrt3_ne
  have h := sqrt3_sq
  apply E6.ext
  · rw [ex6_fst, toE6_fst, toE6_fst, toE6_snd, smul_smul, sqrt3_mul_inv, one_smul]
    rfl
  · rw [ex6_snd, toE6_fst, toE6_snd, toE6_snd]
    change (√3 / 2) • p.1 - (1 / 2 : ℝ) • (2 / √3) • p.2
      = (2 / √3 : ℝ) • ((3 / 4 : ℝ) • p.1 - (1 / 2 : ℝ) • p.2)
    have h1 : (√3 / 2 : ℝ) = (2 / √3) * (3 / 4) := by
      field_simp
      nlinarith [h]
    rw [h1]
    module

/-- The total pair potential in the two coordinate systems (second and third pair swapped). -/
theorem pot6_toE6 (V : Space → ℝ) (p : Config) : pot6 V (toE6 p) = totalPotential V p := by
  have h1 : (ex6 (toE6 p)).fst = p.2 + (1 / 2 : ℝ) • p.1 := by
    rw [ex6_fst, toE6_fst, toE6_snd, smul_smul, sqrt3_mul_inv, one_smul, add_comm]
  have h2 : (ex6 (flip6 (toE6 p))).fst = p.2 - (1 / 2 : ℝ) • p.1 := by
    rw [ex6_fst, flip6_fst, flip6_snd, toE6_fst, toE6_snd, smul_smul, sqrt3_mul_inv, one_smul]
    module
  unfold pot6 totalPotential
  rw [h1, h2, toE6_fst]
  ring

/-! ### The change of variables on functions -/

/-- Composition with `toE6`, a linear equivalence between functions on `E6` and on `Config`. -/
noncomputable def pull6 : (E6 → ℝ) ≃ₗ[ℝ] (Config → ℝ) :=
  LinearEquiv.funCongrLeft ℝ ℝ toE6.toEquiv

@[simp] theorem pull6_apply (ψ : E6 → ℝ) (p : Config) : pull6 ψ p = ψ (toE6 p) := rfl

theorem pull6_eq_comp (ψ : E6 → ℝ) : pull6 ψ = ψ ∘ toE6 := rfl

@[simp] theorem pull6_symm_apply (ψ : Config → ℝ) (z : E6) :
    pull6.symm ψ z = ψ (toE6.symm z) := rfl

theorem contDiff_pull6_iff {ψ : E6 → ℝ} : ContDiff ℝ ∞ (pull6 ψ) ↔ ContDiff ℝ ∞ ψ :=
  toE6.contDiff_comp_iff

theorem hasCompactSupport_pull6_iff {ψ : E6 → ℝ} :
    HasCompactSupport (pull6 ψ) ↔ HasCompactSupport ψ := by
  constructor
  · intro h
    have h' := h.comp_homeomorph toE6.symm.toHomeomorph
    have e : (pull6 ψ) ∘ toE6.symm.toHomeomorph = ψ := by
      funext z
      exact congrArg ψ (toE6.apply_symm_apply z)
    rwa [e] at h'
  · intro h
    exact h.comp_homeomorph toE6.toHomeomorph

theorem pull6_symmetry_iff {ψ : E6 → ℝ} :
    ((∀ x y, pull6 ψ (-x, y) = pull6 ψ (x, y)) ∧ (∀ p, pull6 ψ (exchange p) = pull6 ψ p) ∧
      ∀ (R : Space ≃ₗᵢ[ℝ] Space) x y, pull6 ψ (R x, R y) = pull6 ψ (x, y)) ↔ Inv6 ψ := by
  constructor
  · rintro ⟨h1, h2, h3⟩
    refine ⟨fun z => ?_, fun z => ?_, fun R z => ?_⟩
    · obtain ⟨p, rfl⟩ := toE6.surjective z
      rw [show p = (p.1, p.2) from rfl, flip6_toE6]
      exact h1 p.1 p.2
    · obtain ⟨p, rfl⟩ := toE6.surjective z
      rw [ex6_toE6]
      exact h2 p
    · obtain ⟨p, rfl⟩ := toE6.surjective z
      rw [show p = (p.1, p.2) from rfl, rot6_toE6]
      exact h3 R p.1 p.2
  · intro h
    refine ⟨fun x y => ?_, fun p => ?_, fun R x y => ?_⟩
    · rw [pull6_apply, pull6_apply, ← flip6_toE6]
      exact h.flip _
    · rw [pull6_apply, pull6_apply, ← ex6_toE6]
      exact h.ex _
    · rw [pull6_apply, pull6_apply, ← rot6_toE6]
      exact h.rot R _

/-- `pull6` maps `D6` onto the bosonic sector. -/
theorem pull6_mem_bosonicSector_iff {ψ : E6 → ℝ} : pull6 ψ ∈ bosonicSector ↔ ψ ∈ D6 := by
  change ((ContDiff ℝ ∞ (pull6 ψ) ∧ HasCompactSupport (pull6 ψ)) ∧ _) ↔
    (ContDiff ℝ ∞ ψ ∧ HasCompactSupport ψ ∧ Inv6 ψ)
  rw [contDiff_pull6_iff, hasCompactSupport_pull6_iff, pull6_symmetry_iff, and_assoc]

theorem pull6_symm_mem_D6_iff {ψ : Config → ℝ} : pull6.symm ψ ∈ D6 ↔ ψ ∈ bosonicSector := by
  rw [← pull6_mem_bosonicSector_iff, LinearEquiv.apply_symm_apply]

/-! ### Kinetic energy -/

theorem inner_toE6 (w : E6) (p : Config) :
    ⟪w, toE6 p⟫_ℝ = ⟪w.fst, p.1⟫_ℝ + 2 / √3 * ⟪w.snd, p.2⟫_ℝ := by
  rw [WithLp.prod_inner_apply]
  change ⟪w.fst, p.1⟫_ℝ + ⟪w.snd, (2 / √3 : ℝ) • p.2⟫_ℝ = _
  rw [real_inner_smul_right]

/-- The kinetic energy density of the three-body problem is the plain Dirichlet density on `E6`. -/
theorem kinetic_toE6 {ψ : E6 → ℝ} {p : Config} (h : DifferentiableAt ℝ ψ (toE6 p)) :
    ‖fderiv ℝ (fun x => pull6 ψ (x, p.2)) p.1‖ ^ 2
      + 3 / 4 * ‖fderiv ℝ (fun y => pull6 ψ (p.1, y)) p.2‖ ^ 2
      = ⟪∇ ψ (toE6 p), ∇ ψ (toE6 p)⟫_ℝ := by
  have h3 := sqrt3_sq
  have h0 := sqrt3_ne
  have hψ : HasFDerivAt ψ (InnerProductSpace.toDual ℝ E6 (∇ ψ (toE6 p))) (toE6 p) :=
    h.hasGradientAt.hasFDerivAt
  have hΛ : HasFDerivAt toE6 (toE6 : Config →L[ℝ] E6) p := toE6.hasFDerivAt
  have hx : HasFDerivAt (fun x => pull6 ψ (x, p.2))
      (InnerProductSpace.toDual ℝ Space (∇ ψ (toE6 p)).fst) p.1 := by
    have hi : HasFDerivAt (fun x : Space => ((x, p.2) : Config))
        (ContinuousLinearMap.inl ℝ Space Space) p.1 := hasFDerivAt_prodMk_left p.1 p.2
    have := (hψ.comp p hΛ).comp p.1 hi
    refine this.congr_fderiv ?_
    ext v
    change ⟪∇ ψ (toE6 p), toE6 (v, 0)⟫_ℝ = ⟪(∇ ψ (toE6 p)).fst, v⟫_ℝ
    rw [inner_toE6, inner_zero_right, mul_zero, add_zero]
  have hy : HasFDerivAt (fun y => pull6 ψ (p.1, y))
      (InnerProductSpace.toDual ℝ Space ((2 / √3 : ℝ) • (∇ ψ (toE6 p)).snd)) p.2 := by
    have hi : HasFDerivAt (fun y : Space => ((p.1, y) : Config))
        (ContinuousLinearMap.inr ℝ Space Space) p.2 := hasFDerivAt_prodMk_right p.1 p.2
    have := (hψ.comp p hΛ).comp p.2 hi
    refine this.congr_fderiv ?_
    ext v
    change ⟪∇ ψ (toE6 p), toE6 (0, v)⟫_ℝ = ⟪(2 / √3 : ℝ) • (∇ ψ (toE6 p)).snd, v⟫_ℝ
    rw [inner_toE6, inner_zero_right, zero_add, real_inner_smul_left]
  rw [hx.fderiv, hy.fderiv, LinearIsometryEquiv.norm_map, LinearIsometryEquiv.norm_map,
    real_inner_self_eq_norm_sq, WithLp.prod_norm_sq_eq_of_L2, norm_smul, mul_pow, Real.norm_eq_abs,
    sq_abs]
  have : (2 / √3 : ℝ) ^ 2 = 4 / 3 := by
    rw [div_pow, sq (√3 : ℝ), h3]; norm_num
  rw [this]
  ring

/-! ### The measure -/

theorem Transfer.map_scale_volume :
    Measure.map (Prod.map id ((2 / √3 : ℝ) • ·)) (volume : Measure Config)
      = ENNReal.ofReal ((√3 / 2) ^ 3) • (volume : Measure Config) := by
  have h0 := sqrt3_ne
  have hr : (2 / √3 : ℝ) ≠ 0 := by positivity
  rw [Measure.volume_eq_prod, ← Measure.map_prod_map _ _ measurable_id (measurable_const_smul _),
    Measure.map_id, Measure.map_addHaar_smul _ hr, Measure.prod_smul_right]
  congr 2
  have : Module.finrank ℝ Space = 3 := by simp
  rw [this, abs_of_pos (by positivity), ← inv_pow, inv_div]

/-- Change of variables: `∫ F(Λ p) dp = (√3/2)³ ∫ F`, for every `F`. -/
theorem integral_comp_toE6 (F : E6 → ℝ) :
    ∫ p : Config, F (toE6 p) = (√3 / 2) ^ 3 * ∫ z, F z := by
  have h0 := sqrt3_ne
  have hr : (2 / √3 : ℝ) ≠ 0 := by positivity
  have he : MeasurableEmbedding (Prod.map (id : Space → Space) ((2 / √3 : ℝ) • · : Space → Space)) :=
    MeasurableEmbedding.id.prodMap (measurableEmbedding_const_smul₀ hr)
  have h1 : ∫ p : Config, F (toE6 p)
      = ∫ q : Config, F (WithLp.toLp 2 q)
          ∂(Measure.map (Prod.map id ((2 / √3 : ℝ) • ·)) (volume : Measure Config)) := by
    rw [he.integral_map]
    rfl
  have h2 : ∫ q : Config, F (WithLp.toLp 2 q) = ∫ z, F z :=
    (WithLp.volume_preserving_symm_measurableEquiv_toLp_prod Space Space).symm.integral_comp' F
  rw [h1, map_scale_volume, integral_smul_measure, h2, ENNReal.toReal_ofReal (by positivity),
    smul_eq_mul]

/-! ### The two quadratic forms -/

/-- `energy V (ψ ∘ Λ) = (√3/2)³ en6 V ψ ψ` for differentiable `ψ`. -/
theorem energy_pull6 (V : Space → ℝ) {ψ : E6 → ℝ} (h : Differentiable ℝ ψ) :
    energy V (pull6 ψ) = (√3 / 2) ^ 3 * en6 V ψ ψ := by
  unfold energy en6
  rw [← integral_comp_toE6]
  refine integral_congr_ae (Eventually.of_forall fun p => ?_)
  change ‖fderiv ℝ (fun x => pull6 ψ (x, p.2)) p.1‖ ^ 2
      + 3 / 4 * ‖fderiv ℝ (fun y => pull6 ψ (p.1, y)) p.2‖ ^ 2 + totalPotential V p * pull6 ψ p ^ 2
    = ⟪∇ ψ (toE6 p), ∇ ψ (toE6 p)⟫_ℝ + pot6 V (toE6 p) * ψ (toE6 p) * ψ (toE6 p)
  rw [kinetic_toE6 (h _), pot6_toE6, pull6_apply]
  ring

/-- `normSq (ψ ∘ Λ) = (√3/2)³ ip6 ψ ψ`. -/
theorem normSq_pull6 (ψ : E6 → ℝ) : normSq (pull6 ψ) = (√3 / 2) ^ 3 * ip6 ψ ψ := by
  unfold normSq ip6
  rw [← integral_comp_toE6]
  refine integral_congr_ae (Eventually.of_forall fun p => ?_)
  change pull6 ψ p ^ 2 = ψ (toE6 p) * ψ (toE6 p)
  rw [pull6_apply, sq]

theorem energy_le_iff_en6_le (V : Space → ℝ) (E : ℝ) {ψ : E6 → ℝ} (h : ψ ∈ D6) :
    energy V (pull6 ψ) ≤ E * normSq (pull6 ψ) ↔ en6 V ψ ψ ≤ E * ip6 ψ ψ := by
  have hc : (0 : ℝ) < (√3 / 2) ^ 3 := by positivity
  have hd : Differentiable ℝ ψ := h.1.differentiable (by simp)
  rw [energy_pull6 V hd, normSq_pull6, mul_left_comm, mul_le_mul_iff_right₀ hc]

/-! ### The min-max values -/

theorem bosonLevel_eq_lev6 (V : Space → ℝ) (n : ℕ) : bosonLevel V n = lev6 V n := by
  unfold bosonLevel level lev6
  congr 1
  ext E
  constructor
  · rintro ⟨S, hS, hd, h⟩
    refine ⟨S.map (pull6.symm : (Config → ℝ) →ₗ[ℝ] (E6 → ℝ)), ?_, ?_, ?_⟩
    · rintro _ ⟨ψ, hψ, rfl⟩
      exact pull6_symm_mem_D6_iff.2 (hS hψ)
    · rw [LinearEquiv.finrank_map_eq, hd]
    · rintro _ ⟨ψ, hψ, rfl⟩
      have hm : pull6.symm ψ ∈ D6 := pull6_symm_mem_D6_iff.2 (hS hψ)
      refine (energy_le_iff_en6_le V E hm).1 ?_
      rw [LinearEquiv.apply_symm_apply]
      exact h ψ hψ
  · rintro ⟨S, hS, hd, h⟩
    refine ⟨S.map (pull6 : (E6 → ℝ) →ₗ[ℝ] (Config → ℝ)), ?_, ?_, ?_⟩
    · rintro _ ⟨ψ, hψ, rfl⟩
      exact pull6_mem_bosonicSector_iff.2 (hS hψ)
    · rw [LinearEquiv.finrank_map_eq, hd]
    · rintro _ ⟨ψ, hψ, rfl⟩
      exact (energy_le_iff_en6_le V E (hS hψ)).2 (h ψ hψ)

end Efimov

end


section

/-! Abstract min-max values of a symmetric form relative to a positive definite one, and
approximate eigenvectors obtained by finite-dimensional linear algebra only. -/

open Module

namespace Efimov.MinMax

variable {D : Type*} [AddCommGroup D] [Module ℝ D]

/-- Min-max value number `n` of `b` relative to `s`. -/
noncomputable def absLevel (b s : LinearMap.BilinForm ℝ D) (n : ℕ) : ℝ :=
  sInf {E : ℝ | ∃ S : Submodule ℝ D, finrank ℝ S = n + 1 ∧ ∀ x ∈ S, b x x ≤ E * s x x}

/-! ### Auxiliary finite-dimensional linear algebra -/

/-- Simultaneous diagonalisation of a symmetric form relative to a positive definite one on a
finite-dimensional real vector space, eigenvalues in increasing order. -/
theorem mma_diag {V : Type*} [AddCommGroup V] [Module ℝ V] [FiniteDimensional ℝ V]
    (B S : LinearMap.BilinForm ℝ V) (hB : ∀ x y, B x y = B y x) (hS : ∀ x y, S x y = S y x)
    (hpos : ∀ x, x ≠ 0 → 0 < S x x) {N : ℕ} (hN : finrank ℝ V = N) :
    ∃ (v : Fin N → V) (e : Fin N → ℝ), Monotone e ∧
      (∀ i j, S (v i) (v j) = if i = j then 1 else 0) ∧
      (∀ i j, B (v i) (v j) = if i = j then e i else 0) := by
  have hnn : ∀ x, 0 ≤ S x x := fun x => by
    by_cases hx : x = 0
    · simp [hx]
    · exact (hpos x hx).le
  let cd : InnerProductSpace.Core ℝ V :=
    { inner := fun x y => S x y
      conj_inner_symm := fun x y => by simpa using hS y x
      re_inner_nonneg := fun x => by simpa using hnn x
      add_left := fun x y z => by simp
      smul_left := fun x y r => by simp
      definite := fun x hx => by
        by_contra h
        exact (hpos x h).ne' hx }
  let : NormedAddCommGroup V := cd.toNormedAddCommGroup
  let : InnerProductSpace ℝ V := InnerProductSpace.ofCore cd.toCore
  have hin : ∀ x y : V, inner ℝ x y = S x y := fun x y => rfl
  have hnd : S.Nondegenerate := by
    refine ⟨fun x hx => ?_, fun x hx => ?_⟩
    · by_contra h
      exact (hpos x h).ne' (hx x)
    · by_contra h
      exact (hpos x h).ne' (hx x)
  let T : V →ₗ[ℝ] V := LinearMap.BilinForm.symmCompOfNondegenerate B S hnd
  have hT : ∀ x y, S (T x) y = B x y := fun x y =>
    LinearMap.BilinForm.symmCompOfNondegenerate_left_apply B hnd y x
  have hTs : T.IsSymmetric := fun x y => by
    rw [hin, hin, hT, hS x, hT, hB]
  refine ⟨fun i => hTs.eigenvectorBasis hN i.rev, fun i => hTs.eigenvalues hN i.rev,
    fun i j hij => hTs.eigenvalues_antitone hN (Fin.rev_le_rev.2 hij), fun i j => ?_, fun i j => ?_⟩
  · have := (hTs.eigenvectorBasis hN).orthonormal
    rw [orthonormal_iff_ite] at this
    simpa [hin] using this i.rev j.rev
  · have := (hTs.eigenvectorBasis hN).orthonormal
    rw [orthonormal_iff_ite] at this
    have h2 := this i.rev j.rev
    rw [hin] at h2
    rw [← hT, hTs.apply_eigenvectorBasis]
    simp [h2]

section Helpers1

theorem mma_sum_left {ι : Type*} [Fintype ι] (B : LinearMap.BilinForm ℝ D) (v : ι → D)
    (a : ι → ℝ) (y : D) : B (∑ i, a i • v i) y = ∑ i, a i * B (v i) y := by
  simp [map_sum, LinearMap.sum_apply]

theorem mma_sum_right {ι : Type*} [Fintype ι] (B : LinearMap.BilinForm ℝ D) (v : ι → D)
    (a : ι → ℝ) (y : D) : B y (∑ i, a i • v i) = ∑ i, a i * B y (v i) := by
  simp [map_sum]

theorem mma_apply_sum {ι : Type*} [Fintype ι] [DecidableEq ι] (B : LinearMap.BilinForm ℝ D)
    (v : ι → D) (e : ι → ℝ) (h : ∀ i j, B (v i) (v j) = if i = j then e i else 0) (c : ι → ℝ)
    (j : ι) : B (v j) (∑ i, c i • v i) = e j * c j := by
  rw [mma_sum_right]
  simp [h, mul_comm]

theorem mma_sum_sum {ι : Type*} [Fintype ι] [DecidableEq ι] (B : LinearMap.BilinForm ℝ D)
    (v : ι → D) (e : ι → ℝ) (h : ∀ i j, B (v i) (v j) = if i = j then e i else 0) (a c : ι → ℝ) :
    B (∑ i, a i • v i) (∑ i, c i • v i) = ∑ i, e i * (a i * c i) := by
  rw [mma_sum_left]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mma_apply_sum B v e h]
  ring

/-- An orthonormal family is linearly independent. -/
theorem mma_linInd {ι : Type*} [Fintype ι] [DecidableEq ι] (s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) : LinearIndependent ℝ v := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have := mma_apply_sum s v (fun _ => 1) h g i
  rw [hg] at this
  simpa using this.symm

theorem mma_finrank_span {ι : Type*} [Fintype ι] [DecidableEq ι] (s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) :
    finrank ℝ (Submodule.span ℝ (Set.range v)) = Fintype.card ι :=
  finrank_span_eq_card (mma_linInd s v h)

theorem mma_expand {ι : Type*} [Fintype ι] [DecidableEq ι] (s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) {x : D}
    (hx : x ∈ Submodule.span ℝ (Set.range v)) : x = ∑ i, s (v i) x • v i := by
  obtain ⟨c, rfl⟩ := (Submodule.mem_span_range_iff_exists_fun ℝ).1 hx
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mma_apply_sum s v (fun _ => 1) h, one_mul]

theorem mma_expand_left {ι : Type*} [Fintype ι] [DecidableEq ι] (B s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) {x : D}
    (hx : x ∈ Submodule.span ℝ (Set.range v)) (y : D) :
    B x y = ∑ i, s (v i) x * B (v i) y := by
  have h1 := congrArg (fun z => B z y) (mma_expand s v h hx)
  simp only [mma_sum_left] at h1
  exact h1

theorem mma_expand_right {ι : Type*} [Fintype ι] [DecidableEq ι] (B s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) {x : D}
    (hx : x ∈ Submodule.span ℝ (Set.range v)) (y : D) :
    B y x = ∑ i, s (v i) x * B y (v i) := by
  have h1 := congrArg (fun z => B y z) (mma_expand s v h hx)
  simp only [mma_sum_right] at h1
  exact h1

/-- The trace of a form does not depend on the orthonormal basis. -/
theorem mma_trace {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
    (B s : LinearMap.BilinForm ℝ D) (hs : ∀ x y, s x y = s y x) (u : ι → D) (v : κ → D)
    (hu : ∀ i j, s (u i) (u j) = if i = j then 1 else 0)
    (hv : ∀ i j, s (v i) (v j) = if i = j then 1 else 0)
    (huv : Submodule.span ℝ (Set.range u) = Submodule.span ℝ (Set.range v)) :
    ∑ i, B (u i) (u i) = ∑ k, B (v k) (v k) := by
  have h1 : ∀ i, B (u i) (u i) = ∑ k, s (v k) (u i) * B (v k) (u i) := fun i =>
    mma_expand_left B s v hv (huv ▸ Submodule.subset_span ⟨i, rfl⟩) _
  have h2 : ∀ k, B (v k) (v k) = ∑ i, s (v k) (u i) * B (v k) (u i) := fun k => by
    rw [mma_expand_right B s u hu (huv ▸ Submodule.subset_span ⟨k, rfl⟩ : v k ∈ _) (v k)]
    exact Finset.sum_congr rfl fun i _ => by rw [hs (v k) (u i)]
  simp_rw [h1, h2]
  exact Finset.sum_comm

/-- For `x` in the span of an orthonormal family diagonalising `B`. -/
theorem mma_form_eq {ι : Type*} [Fintype ι] [DecidableEq ι] (B s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) (e : ι → ℝ)
    (hB : ∀ i j, B (v i) (v j) = if i = j then e i else 0) {x : D}
    (hx : x ∈ Submodule.span ℝ (Set.range v)) : B x x = ∑ i, e i * s (v i) x ^ 2 := by
  have h1 := congrArg (fun z => B z z) (mma_expand s v h hx)
  simp only [mma_sum_sum B v e hB] at h1
  rw [h1]
  exact Finset.sum_congr rfl fun i _ => by ring

theorem mma_norm_eq {ι : Type*} [Fintype ι] [DecidableEq ι] (s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) {x : D}
    (hx : x ∈ Submodule.span ℝ (Set.range v)) : s x x = ∑ i, s (v i) x ^ 2 := by
  simpa using mma_form_eq s s v h (fun _ => 1) h hx

/-- Upper bound of a diagonalised form on the span. -/
theorem mma_form_le {ι : Type*} [Fintype ι] [DecidableEq ι] (B s : LinearMap.BilinForm ℝ D)
    (v : ι → D) (h : ∀ i j, s (v i) (v j) = if i = j then 1 else 0) (e : ι → ℝ)
    (hB : ∀ i j, B (v i) (v j) = if i = j then e i else 0) {E : ℝ} (hE : ∀ i, e i ≤ E) {x : D}
    (hx : x ∈ Submodule.span ℝ (Set.range v)) : B x x ≤ E * s x x := by
  rw [mma_form_eq B s v h e hB hx, mma_norm_eq s v h hx, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hE i) (sq_nonneg _)

end Helpers1

section Helpers2
variable (b s : LinearMap.BilinForm ℝ D)

theorem mma_mem_lower (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ} (hM : ∀ x, -M * s x x ≤ b x x)
    {n : ℕ} {E : ℝ} (S : Submodule ℝ D) (hS : finrank ℝ S = n + 1)
    (h : ∀ x ∈ S, b x x ≤ E * s x x) : -M ≤ E := by
  have hne : S ≠ ⊥ := by
    rintro rfl
    simp at hS
  obtain ⟨x, hx, hx0⟩ := (Submodule.ne_bot_iff S).1 hne
  have h1 := (hM x).trans (h x hx)
  exact le_of_mul_le_mul_right h1 (hpos x hx0)

theorem mma_absLevel_le (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ} (hM : ∀ x, -M * s x x ≤ b x x)
    {n : ℕ} {E : ℝ} (S : Submodule ℝ D) (hS : finrank ℝ S = n + 1)
    (h : ∀ x ∈ S, b x x ≤ E * s x x) : absLevel b s n ≤ E := by
  refine csInf_le ⟨-M, ?_⟩ ⟨S, hS, h⟩
  rintro E' ⟨S', hS', h'⟩
  exact mma_mem_lower b s hpos hM S' hS' h'

theorem mma_nonempty {n : ℕ} (hneg : absLevel b s n < 0) :
    {E : ℝ | ∃ S : Submodule ℝ D, finrank ℝ S = n + 1 ∧ ∀ x ∈ S, b x x ≤ E * s x x}.Nonempty := by
  by_contra h
  rw [Set.not_nonempty_iff_eq_empty] at h
  rw [absLevel, h, Real.sInf_empty] at hneg
  exact lt_irrefl _ hneg

/-- A subspace of dimension `n + 1` contains one of dimension `m + 1` for `m ≤ n`. -/
theorem mma_exists_sub {m n : ℕ} (hmn : m ≤ n) (S : Submodule ℝ D) (hS : finrank ℝ S = n + 1) :
    ∃ S' : Submodule ℝ D, S' ≤ S ∧ finrank ℝ S' = m + 1 := by
  obtain ⟨f, hf⟩ := exists_linearIndependent_of_le_finrank (R := ℝ) (M := S) (n := m + 1) (by omega)
  refine ⟨Submodule.span ℝ (Set.range fun i => (f i : D)), ?_, ?_⟩
  · rw [Submodule.span_le]
    rintro _ ⟨i, rfl⟩
    exact (f i).2
  · have h2 : LinearIndependent ℝ fun i => (f i : D) :=
      hf.map' S.subtype (Submodule.ker_subtype S)
    rw [finrank_span_eq_card h2, Fintype.card_fin]

/-- Eigenvalues on a finite-dimensional subspace are above the min-max values. -/
theorem mma_level_le_eigen (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ}
    (hM : ∀ x, -M * s x x ≤ b x x) {N : ℕ} (v : Fin N → D) (e : Fin N → ℝ) (he : Monotone e)
    (h1 : ∀ i j, s (v i) (v j) = if i = j then 1 else 0)
    (h2 : ∀ i j, b (v i) (v j) = if i = j then e i else 0) (k : Fin N) :
    absLevel b s k ≤ e k := by
  let v' : Fin (k + 1) → D := fun i => v (Fin.castLE k.2 i)
  have h1' : ∀ i j, s (v' i) (v' j) = if i = j then 1 else 0 := fun i j => by
    simp only [v', h1]
    simp
  have h2' : ∀ i j, b (v' i) (v' j) = if i = j then e (Fin.castLE k.2 i) else 0 := fun i j => by
    simp only [v', h2]
    simp
  refine mma_absLevel_le b s hpos hM (Submodule.span ℝ (Set.range v')) ?_ fun x hx => ?_
  · rw [mma_finrank_span s v' h1', Fintype.card_fin]
  · refine mma_form_le b s v' h1' _ h2' (fun i => he ?_) hx
    rw [Fin.le_def]
    simpa using Nat.lt_succ_iff.1 i.2

/-- Diagonalisation on a finite-dimensional subspace of the form domain. -/
theorem mma_diag_sub (hb : ∀ x y, b x y = b y x) (hs : ∀ x y, s x y = s y x)
    (hpos : ∀ x, x ≠ 0 → 0 < s x x) (F : Submodule ℝ D) [FiniteDimensional ℝ F] {N : ℕ}
    (hN : finrank ℝ F = N) :
    ∃ (v : Fin N → D) (e : Fin N → ℝ), Monotone e ∧ Submodule.span ℝ (Set.range v) = F ∧
      (∀ i j, s (v i) (v j) = if i = j then 1 else 0) ∧
      (∀ i j, b (v i) (v j) = if i = j then e i else 0) := by
  obtain ⟨v, e, he, h1, h2⟩ := mma_diag (V := F) (b.domRestrict₁₂ F F) (s.domRestrict₁₂ F F)
    (fun x y => hb x y) (fun x y => hs x y)
    (fun x hx => hpos x (fun h => hx (Subtype.ext h))) hN
  have h1' : ∀ i j, s (v i : D) (v j) = if i = j then 1 else 0 := h1
  refine ⟨fun i => v i, e, he, ?_, h1', h2⟩
  refine Submodule.eq_of_le_of_finrank_eq ?_ ?_
  · rw [Submodule.span_le]
    rintro _ ⟨i, rfl⟩
    exact (v i).2
  · rw [mma_finrank_span s _ h1', Fintype.card_fin, hN]

/-- The trace on an `(n+1)`-dimensional subspace is at least the sum of the first `n + 1`
min-max values. -/
theorem mma_sum_level_le (hb : ∀ x y, b x y = b y x) (hs : ∀ x y, s x y = s y x)
    (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ} (hM : ∀ x, -M * s x x ≤ b x x) {n : ℕ}
    (u : Fin n → D) (hu : ∀ i j, s (u i) (u j) = if i = j then 1 else 0) :
    ∑ i : Fin n, absLevel b s i ≤ ∑ i, b (u i) (u i) := by
  have hfin : FiniteDimensional ℝ (Submodule.span ℝ (Set.range u)) :=
    FiniteDimensional.span_of_finite ℝ (Set.finite_range u)
  obtain ⟨v, e, he, hsp, h1, h2⟩ := mma_diag_sub b s hb hs hpos (Submodule.span ℝ (Set.range u))
    (N := n) (by rw [mma_finrank_span s u hu, Fintype.card_fin])
  rw [mma_trace b s hs u v hu h1 hsp.symm]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [h2, ite_eq_left rfl]
  exact mma_level_le_eigen b s hpos hM v e he h1 h2 i

/-- Eigenvalues are below any `E` with `b ≤ E s` on a subspace of the right dimension. -/
theorem mma_eigen_le (hpos : ∀ x, x ≠ 0 → 0 < s x x) {N : ℕ} (v : Fin N → D) (e : Fin N → ℝ)
    (he : Monotone e) (h1 : ∀ i j, s (v i) (v j) = if i = j then 1 else 0)
    (h2 : ∀ i j, b (v i) (v j) = if i = j then e i else 0) (k : Fin N) (S : Submodule ℝ D)
    (hSF : S ≤ Submodule.span ℝ (Set.range v)) (hS : finrank ℝ S = k + 1) {E : ℝ}
    (h : ∀ x ∈ S, b x x ≤ E * s x x) : e k ≤ E := by
  have hfin : FiniteDimensional ℝ S := FiniteDimensional.of_finrank_pos (by omega)
  let f : S →ₗ[ℝ] (Fin k → ℝ) :=
    LinearMap.pi fun i => (s (v (Fin.castLE k.2.le i))).comp S.subtype
  have hker : LinearMap.ker f ≠ ⊥ := LinearMap.ker_ne_bot_of_finrank_lt (by
    rw [hS, finrank_fin_fun]; omega)
  obtain ⟨x, hx, hx0⟩ := (Submodule.ne_bot_iff _).1 hker
  have hx1 : ∀ i : Fin N, i < k → s (v i) x = 0 := fun i hi => by
    have := congrFun (LinearMap.mem_ker.1 hx) ⟨i, hi⟩
    simpa [f] using this
  have hxF : (x : D) ∈ Submodule.span ℝ (Set.range v) := hSF x.2
  have hx0' : (x : D) ≠ 0 := fun h0 => hx0 (Subtype.ext h0)
  have h3 : e k * s x x ≤ b x x := by
    rw [mma_form_eq b s v h1 e h2 hxF, mma_norm_eq s v h1 hxF, Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    rcases lt_or_ge i k with hi | hi
    · simp [hx1 i hi]
    · exact mul_le_mul_of_nonneg_right (he hi) (sq_nonneg _)
  exact le_of_mul_le_mul_right (h3.trans (h x x.2)) (hpos _ hx0')

end Helpers2

section Helpers3
variable (b s : LinearMap.BilinForm ℝ D)

/-- Residual bound for test vectors orthogonal to all `ψ i`. -/
theorem mma_residual_orth (hb : ∀ x y, b x y = b y x) (hs : ∀ x y, s x y = s y x)
    (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ} (hM : ∀ x, -M * s x x ≤ b x x) {n : ℕ}
    (ψ : Fin n → D) (e : Fin n → ℝ)
    (h1 : ∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0)
    (h2 : ∀ i j, b (ψ i) (ψ j) = if i = j then e i else 0) {η : ℝ}
    (hη : ∑ i, e i ≤ ∑ i : Fin n, absLevel b s i + η) (j : Fin n) (χ : D)
    (hχ : ∀ i, s (ψ i) χ = 0) :
    b (ψ j) χ ^ 2 ≤ η * (b χ χ - e j * s χ χ + η * s χ χ) := by
  have hχχ : 0 ≤ s χ χ := by
    by_cases h : χ = 0
    · simp [h]
    · exact (hpos χ h).le
  have key : ∀ t : ℝ,
      0 ≤ (b χ χ - e j * s χ χ + η * s χ χ) * (t * t) + (2 * b (ψ j) χ) * t + η := by
    intro t
    obtain ⟨q, hq⟩ : ∃ q, q = 1 + t ^ 2 * s χ χ := ⟨_, rfl⟩
    have hq0 : 0 < q := by rw [hq]; positivity
    have hsq0 : 0 < √q := Real.sqrt_pos.2 hq0
    have hsq : (√q)⁻¹ * (√q)⁻¹ * q = 1 := by
      nth_rewrite 3 [← Real.mul_self_sqrt hq0.le]
      field_simp
    obtain ⟨w, hw⟩ : ∃ w, w = (√q)⁻¹ • (ψ j + t • χ) := ⟨_, rfl⟩
    have hww : s w w = 1 := by
      rw [← hsq, hw, hq]
      simp only [map_smul, map_add, LinearMap.smul_apply, LinearMap.add_apply, smul_eq_mul, h1,
        hχ, hs χ (ψ j), ite_true]
      ring
    have hbw : b w w * q = e j + 2 * t * b (ψ j) χ + t ^ 2 * b χ χ := by
      have : b w w = (√q)⁻¹ * (√q)⁻¹ * (e j + 2 * t * b (ψ j) χ + t ^ 2 * b χ χ) := by
        rw [hw]
        simp only [map_smul, map_add, LinearMap.smul_apply, LinearMap.add_apply, smul_eq_mul, h2,
          hb χ (ψ j), ite_true]
        ring
      rw [this, mul_right_comm, hsq, one_mul]
    have hwi : ∀ i, i ≠ j → s w (ψ i) = 0 := fun i hi => by
      rw [hw]
      simp [h1, hs χ (ψ i), hχ, hi.symm]
    let u : Fin n → D := Function.update ψ j w
    have huj : u j = w := Function.update_self ..
    have hui : ∀ i, i ≠ j → u i = ψ i := fun i hi => Function.update_of_ne hi _ _
    have hu : ∀ i k, s (u i) (u k) = if i = k then 1 else 0 := by
      intro i k
      by_cases hi : i = j
      · subst hi
        by_cases hk : k = i
        · subst hk
          simp [huj, hww]
        · rw [huj, hui k hk, hwi k hk]
          simp [Ne.symm hk]
      · by_cases hk : k = j
        · subst hk
          rw [huj, hui i hi, hs, hwi i hi]
          simp [hi]
        · rw [hui i hi, hui k hk, h1]
    have h3 := mma_sum_level_le b s hb hs hpos hM u hu
    have h4 : ∑ i, (b (u i) (u i) - e i) = b w w - e j := by
      rw [Finset.sum_eq_single j]
      · rw [huj]
      · intro i _ hi
        rw [hui i hi, h2]
        simp
      · simp
    rw [Finset.sum_sub_distrib] at h4
    have h6 : e j - η ≤ b w w := by linarith
    have h7 := mul_le_mul_of_nonneg_right h6 hq0.le
    rw [hbw, hq] at h7
    linarith
  have := discrim_le_zero key
  rw [discrim] at this
  linarith

end Helpers3

section Helpers4
variable (b s : LinearMap.BilinForm ℝ D)

theorem mma_nonneg (hpos : ∀ x, x ≠ 0 → 0 < s x x) (x : D) : 0 ≤ s x x := by
  by_cases h : x = 0
  · simp [h]
  · exact (hpos x h).le

/-- The component of `χ` orthogonal to an orthonormal family. -/
theorem mma_proj_orth {ι : Type*} [Fintype ι] [DecidableEq ι] (ψ : ι → D)
    (h1 : ∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0) (χ : D) (i : ι) :
    s (ψ i) (χ - ∑ k, s (ψ k) χ • ψ k) = 0 := by
  rw [map_sub, mma_apply_sum s ψ (fun _ => 1) h1]
  ring

theorem mma_proj_form {ι : Type*} [Fintype ι] [DecidableEq ι] (ψ : ι → D) (e : ι → ℝ)
    (h2 : ∀ i j, b (ψ i) (ψ j) = if i = j then e i else 0) (χ : D) (i : ι) :
    b (ψ i) (χ - ∑ k, s (ψ k) χ • ψ k) = b (ψ i) χ - e i * s (ψ i) χ := by
  rw [map_sub, mma_apply_sum b ψ e h2]

/-- Pythagoras for the orthogonal component. -/
theorem mma_proj_norm (hs : ∀ x y, s x y = s y x) {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ψ : ι → D) (h1 : ∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0) (χ : D) :
    s (χ - ∑ k, s (ψ k) χ • ψ k) (χ - ∑ k, s (ψ k) χ • ψ k) = s χ χ - ∑ k, s (ψ k) χ ^ 2 := by
  have h3 : s (∑ k, s (ψ k) χ • ψ k) (χ - ∑ k, s (ψ k) χ • ψ k) = 0 := by
    rw [mma_sum_left]
    exact Finset.sum_eq_zero fun i _ => by rw [mma_proj_orth s ψ h1, mul_zero]
  have h4 : ∀ P y : D, s (χ - P) y = s χ y - s P y := fun P y => by simp
  rw [h4, h3, sub_zero, map_sub, mma_sum_right]
  congr 1
  exact Finset.sum_congr rfl fun i _ => by rw [hs χ, sq]

/-- Residual bound for arbitrary test vectors. -/
theorem mma_residual (hb : ∀ x y, b x y = b y x) (hs : ∀ x y, s x y = s y x)
    (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ} (hM0 : 0 ≤ M) (hM : ∀ x, -M * s x x ≤ b x x) {n : ℕ}
    (ψ : Fin n → D) (e : Fin n → ℝ)
    (h1 : ∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0)
    (h2 : ∀ i j, b (ψ i) (ψ j) = if i = j then e i else 0) (he1 : ∀ i, e i ≤ 1) {η : ℝ}
    (hη0 : 0 ≤ η) (hη1 : η ≤ 1)
    (hη : ∑ i, e i ≤ ∑ i : Fin n, absLevel b s i + η) (j : Fin n) (χ : D) :
    (b (ψ j) χ - e j * s (ψ j) χ) ^ 2 ≤ η * (2 * M + 6) * (b χ χ + (M + 1) * s χ χ) := by
  obtain ⟨P, hP⟩ : ∃ P, P = ∑ k, s (ψ k) χ • ψ k := ⟨_, rfl⟩
  have h3 := mma_residual_orth b s hb hs hpos hM ψ e h1 h2 hη j (χ - P)
    (fun i => by rw [hP]; exact mma_proj_orth s ψ h1 χ i)
  have h4 : b (ψ j) (χ - P) = b (ψ j) χ - e j * s (ψ j) χ := by
    rw [hP]; exact mma_proj_form b s ψ e h2 χ j
  rw [h4] at h3
  have hej : -M ≤ e j := by
    have := hM (ψ j)
    rw [h1, h2] at this
    simpa using this
  have hn := mma_nonneg s hpos (χ - P)
  have hn' := mma_nonneg s hpos χ
  have h5 : ∑ k, s (ψ k) χ ^ 2 ≤ s χ χ := by
    have := mma_proj_norm s hs ψ h1 χ
    rw [← hP] at this
    linarith
  have h6 : b P P + (M + 1) * s P P ≤ (M + 2) * s χ χ := by
    have hbP : b P P = ∑ k, e k * (s (ψ k) χ * s (ψ k) χ) := by
      rw [hP]; exact mma_sum_sum b ψ e h2 _ _
    have hsP : s P P = ∑ k, 1 * (s (ψ k) χ * s (ψ k) χ) := by
      rw [hP]; exact mma_sum_sum s ψ (fun _ => 1) h1 _ _
    calc b P P + (M + 1) * s P P
        = ∑ k, (e k + (M + 1)) * s (ψ k) χ ^ 2 := by
          rw [hbP, hsP, Finset.mul_sum, ← Finset.sum_add_distrib]
          exact Finset.sum_congr rfl fun k _ => by ring
      _ ≤ ∑ k, (M + 2) * s (ψ k) χ ^ 2 :=
          Finset.sum_le_sum fun k _ =>
            mul_le_mul_of_nonneg_right (by linarith [he1 k]) (sq_nonneg _)
      _ = (M + 2) * ∑ k, s (ψ k) χ ^ 2 := by rw [Finset.mul_sum]
      _ ≤ (M + 2) * s χ χ := mul_le_mul_of_nonneg_left h5 (by linarith)
  have h7 : 0 ≤ b (χ + P) (χ + P) + (M + 1) * s (χ + P) (χ + P) := by
    have := hM (χ + P)
    have := mma_nonneg s hpos (χ + P)
    linarith
  have h8 : b (χ - P) (χ - P) + (M + 1) * s (χ - P) (χ - P) ≤
      2 * (b χ χ + (M + 1) * s χ χ) + 2 * (b P P + (M + 1) * s P P) := by
    have h9 : ∀ B : LinearMap.BilinForm ℝ D,
        B (χ - P) (χ - P) + B (χ + P) (χ + P) = 2 * B χ χ + 2 * B P P := fun B => by
      simp only [map_sub, map_add, LinearMap.sub_apply, LinearMap.add_apply]
      ring
    have hb9 := h9 b
    have hs9 := congrArg (fun z => (M + 1) * z) (h9 s)
    simp only [mul_add] at hs9
    linarith
  have h10 : s χ χ ≤ b χ χ + (M + 1) * s χ χ := by
    have := hM χ
    linarith
  calc (b (ψ j) χ - e j * s (ψ j) χ) ^ 2
      ≤ η * (b (χ - P) (χ - P) - e j * s (χ - P) (χ - P) + η * s (χ - P) (χ - P)) := h3
    _ ≤ η * ((2 * M + 6) * (b χ χ + (M + 1) * s χ χ)) := by
        refine mul_le_mul_of_nonneg_left ?_ hη0
        have h11 : -e j * s (χ - P) (χ - P) ≤ M * s (χ - P) (χ - P) :=
          mul_le_mul_of_nonneg_right (by linarith) hn
        have h12 : η * s (χ - P) (χ - P) ≤ 1 * s (χ - P) (χ - P) :=
          mul_le_mul_of_nonneg_right hη1 hn
        have h13 : 2 * (M + 2) * s χ χ ≤ 2 * (M + 2) * (b χ χ + (M + 1) * s χ χ) :=
          mul_le_mul_of_nonneg_left h10 (by linarith)
        linarith
    _ = η * (2 * M + 6) * (b χ χ + (M + 1) * s χ χ) := by ring

end Helpers4

section Helpers5
variable (b s : LinearMap.BilinForm ℝ D)

/-- Triangle inequality for the seminorm of a positive semidefinite symmetric form. -/
theorem mma_sqrt_sub_le (B : LinearMap.BilinForm ℝ D) (hB : ∀ x y, B x y = B y x)
    (h0 : ∀ x, 0 ≤ B x x) (x y : D) : √(B (x - y) (x - y)) ≤ √(B x x) + √(B y y) := by
  have hcs : B x y * B y x ≤ B x x * B y y :=
    LinearMap.BilinForm.apply_mul_apply_le_of_forall_zero_le B h0 x y
  rw [hB y x, ← sq] at hcs
  have h1 : |B x y| ≤ √(B x x) * √(B y y) := by
    rw [← Real.sqrt_mul (h0 x)]
    exact Real.abs_le_sqrt hcs
  have h2 := neg_le_of_abs_le h1
  refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
  have h3 : B (x - y) (x - y) = B x x - 2 * B x y + B y y := by
    simp only [map_sub, LinearMap.sub_apply, hB y x]
    ring
  rw [h3, add_sq, Real.sq_sqrt (h0 x), Real.sq_sqrt (h0 y)]
  linarith

/-- Coefficients of a quasi-mode along approximate eigenvectors with energies `≤ -lam`. -/
theorem mma_coeff_le {ι : Type*} [Fintype ι] {c r e : ι → ℝ} {g A κ T lam' : ℝ}
    (hA : A = √(∑ i, c i ^ 2)) (hκ : √(∑ i, r i ^ 2) ≤ κ) (he : ∀ i, e i + lam' ≤ -g)
    (hT : ∑ i, c i * (r i + (e i + lam') * c i) ≥ -(T * A)) : g * A * A ≤ (T + κ) * A := by
  have hA0 : 0 ≤ A := by rw [hA]; positivity
  have hA2 : A * A = ∑ i, c i ^ 2 := by
    rw [hA]; exact Real.mul_self_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _)
  have h1 : ∑ i, c i * r i ≤ A * κ := by
    refine (Real.sum_mul_le_sqrt_mul_sqrt _ c r).trans ?_
    rw [← hA]
    exact mul_le_mul_of_nonneg_left hκ hA0
  have h2 : ∑ i, (e i + lam') * c i ^ 2 ≤ -g * (A * A) := by
    rw [hA2, Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (he i) (sq_nonneg _)
  have h3 : ∑ i, c i * (r i + (e i + lam') * c i) =
      ∑ i, c i * r i + ∑ i, (e i + lam') * c i ^ 2 := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [h3] at hT
  linarith

/-- Form values on the span of an orthonormal family together with an orthogonal vector. -/
theorem mma_form_ext (hb : ∀ x y, b x y = b y x) {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ψ : ι → D) (e : ι → ℝ) (h2 : ∀ i j, b (ψ i) (ψ j) = if i = j then e i else 0) (y : D)
    (t : ℝ) (a : ι → ℝ) :
    b (t • y + ∑ i, a i • ψ i) (t • y + ∑ i, a i • ψ i) =
      t ^ 2 * b y y + 2 * t * ∑ i, a i * b (ψ i) y + ∑ i, e i * a i ^ 2 := by
  obtain ⟨P, hP⟩ : ∃ P, P = ∑ i, a i • ψ i := ⟨_, rfl⟩
  have hPP : b P P = ∑ i, e i * a i ^ 2 := by
    rw [hP, mma_sum_sum b ψ e h2]
    exact Finset.sum_congr rfl fun i _ => by ring
  have hPy : b P y = ∑ i, a i * b (ψ i) y := by rw [hP, mma_sum_left]
  rw [← hP, ← hPP, ← hPy]
  simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, hb y P]
  ring

/-- The span of an orthonormal family and one more orthogonal vector. -/
theorem mma_ext_finrank (hs : ∀ x y, s x y = s y x) {n : ℕ} (ψ : Fin n → D)
    (h1 : ∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0) (y : D) (hy : ∀ i, s (ψ i) y = 0)
    (hy0 : 0 < s y y) :
    finrank ℝ (Submodule.span ℝ (Set.range fun o : Option (Fin n) => o.elim y ψ)) = n + 1 := by
  have hli : LinearIndependent ℝ fun o : Option (Fin n) => o.elim y ψ := by
    rw [Fintype.linearIndependent_iff]
    intro g hg
    rw [Fintype.sum_option] at hg
    simp only [Option.elim] at hg
    have h3 := mma_form_ext s hs ψ (fun _ => 1) h1 y (g none) (fun i => g (some i))
    rw [hg] at h3
    simp only [map_zero, hy, mul_zero, Finset.sum_const_zero, add_zero, one_mul] at h3
    have h4 : 0 ≤ ∑ i, g (some i) ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
    have h5 : 0 ≤ g none ^ 2 * s y y := by positivity
    have h6 : ∑ i, g (some i) ^ 2 = 0 := by linarith
    have h7 : g none ^ 2 * s y y = 0 := by linarith
    have h8 : g none = 0 := by
      rcases mul_eq_zero.1 h7 with h | h
      · exact pow_eq_zero_iff (two_ne_zero) |>.1 h
      · exact absurd h hy0.ne'
    rw [Finset.sum_eq_zero_iff_of_nonneg fun i _ => sq_nonneg _] at h6
    rintro (_ | i)
    · exact h8
    · exact pow_eq_zero_iff (two_ne_zero) |>.1 (h6 i (Finset.mem_univ i))
  rw [finrank_span_eq_card hli, Fintype.card_option, Fintype.card_fin]

end Helpers5

/-! ### Main statements -/

section
variable (b s : LinearMap.BilinForm ℝ D) (hb : ∀ x y, b x y = b y x) (hs : ∀ x y, s x y = s y x)
  (hpos : ∀ x, x ≠ 0 → 0 < s x x) {M : ℝ} (hM0 : 0 ≤ M) (hM : ∀ x, -M * s x x ≤ b x x)
include hb hs hpos hM0 hM

set_option linter.unusedSectionVars false in
theorem absLevel_le {n : ℕ} {E : ℝ} (S : Submodule ℝ D) (hS : finrank ℝ S = n + 1)
    (h : ∀ x ∈ S, b x x ≤ E * s x x) : absLevel b s n ≤ E :=
  mma_absLevel_le b s hpos hM S hS h

set_option linter.unusedSectionVars false in
theorem absLevel_mono (hneg : ∀ n, absLevel b s n < 0) {m n : ℕ} (hmn : m ≤ n) :
    absLevel b s m ≤ absLevel b s n := by
  refine le_csInf (mma_nonempty b s (hneg n)) ?_
  rintro E ⟨S, hS, h⟩
  obtain ⟨S', hle, hS'⟩ := mma_exists_sub hmn S hS
  exact mma_absLevel_le b s hpos hM S' hS' fun x hx => h x (hle hx)

/-- Approximate eigenvectors. (`hneg` makes all defining sets nonempty, since `sInf ∅ = 0`.) -/
theorem exists_approx_eigen (hneg : ∀ n, absLevel b s n < 0) (n : ℕ) {δ : ℝ} (hδ : 0 < δ) :
    ∃ (ψ : Fin (n + 1) → D) (e : Fin (n + 1) → ℝ),
      (∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0) ∧
      (∀ i j, b (ψ i) (ψ j) = if i = j then e i else 0) ∧
      (∀ i : Fin (n + 1), absLevel b s i ≤ e i ∧ e i ≤ absLevel b s i + δ) ∧
      (∀ i χ, (b (ψ i) χ - e i * s (ψ i) χ) ^ 2 ≤ δ * (b χ χ + (M + 1) * s χ χ)) := by
  obtain ⟨d, hd⟩ : ∃ d, d = min 1 δ / (((n : ℝ) + 1) * (2 * M + 6)) := ⟨_, rfl⟩
  have hm0 : 0 < min 1 δ := lt_min one_pos hδ
  have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have hden : 1 ≤ ((n : ℝ) + 1) * (2 * M + 6) := by nlinarith [mul_nonneg hn0 hM0]
  have hd0 : 0 < d := by rw [hd]; positivity
  have hd1 : ((n : ℝ) + 1) * d * (2 * M + 6) = min 1 δ := by
    rw [hd]
    field_simp
  have hd2 : d ≤ min 1 δ := by
    rw [hd]
    exact div_le_self hm0.le hden
  have hS : ∀ j : Fin (n + 1), ∃ S : Submodule ℝ D, finrank ℝ S = j + 1 ∧
      ∀ x ∈ S, b x x ≤ (absLevel b s j + d) * s x x := by
    intro j
    obtain ⟨E, ⟨S, hS, hE⟩, hlt⟩ := exists_lt_of_csInf_lt (mma_nonempty b s (hneg j))
      (lt_add_of_pos_right (absLevel b s j) hd0)
    exact ⟨S, hS, fun x hx =>
      (hE x hx).trans (mul_le_mul_of_nonneg_right hlt.le (mma_nonneg s hpos x))⟩
  choose S hS1 hS2 using hS
  have hfd : ∀ j, FiniteDimensional ℝ (S j) := fun j =>
    FiniteDimensional.of_finrank_pos (by rw [hS1]; omega)
  obtain ⟨F, hF⟩ : ∃ F, F = ⨆ j, S j := ⟨_, rfl⟩
  have hFfd : FiniteDimensional ℝ F := by rw [hF]; infer_instance
  have hSF : ∀ j, S j ≤ F := fun j => hF ▸ le_iSup S j
  obtain ⟨v, e, he, hsp, h1, h2⟩ := mma_diag_sub b s hb hs hpos F rfl
  have hN : n + 1 ≤ finrank ℝ F := by
    have := Submodule.finrank_mono (hSF (Fin.last n))
    rw [hS1] at this
    simpa using this
  let c : Fin (n + 1) → Fin (finrank ℝ F) := Fin.castLE hN
  have hup : ∀ j : Fin (n + 1), e (c j) ≤ absLevel b s j + d := fun j =>
    mma_eigen_le b s hpos v e he h1 h2 (c j) (S j) ((hSF j).trans hsp.ge) (hS1 j) (hS2 j)
  have hlow : ∀ j : Fin (n + 1), absLevel b s j ≤ e (c j) := fun j =>
    mma_level_le_eigen b s hpos hM v e he h1 h2 (c j)
  have h1' : ∀ i j, s (v (c i)) (v (c j)) = if i = j then 1 else 0 := fun i j => by
    rw [h1]
    simp [c]
  have h2' : ∀ i j, b (v (c i)) (v (c j)) = if i = j then e (c i) else 0 := fun i j => by
    rw [h2]
    simp [c]
  refine ⟨fun i => v (c i), fun i => e (c i), h1', h2', fun i => ⟨hlow i, (hup i).trans ?_⟩,
    fun i χ => ?_⟩
  · linarith [min_le_right 1 δ]
  · have hη1 : ((n : ℝ) + 1) * d ≤ 1 := by
      have h3 : ((n : ℝ) + 1) * d * 1 ≤ ((n : ℝ) + 1) * d * (2 * M + 6) :=
        mul_le_mul_of_nonneg_left (by linarith) (by positivity)
      linarith [min_le_left 1 δ]
    have h3 := mma_residual b s hb hs hpos hM0 hM (fun i => v (c i)) (fun i => e (c i)) h1' h2'
      (fun i => by linarith [hup i, hneg i, min_le_left 1 δ]) (η := ((n : ℝ) + 1) * d)
      (by positivity) hη1 ?_ i χ
    · rw [hd1] at h3
      refine h3.trans (mul_le_mul_of_nonneg_right (min_le_right 1 δ) ?_)
      have := hM χ
      have := mma_nonneg s hpos χ
      linarith
    · calc ∑ i, e (c i) ≤ ∑ i : Fin (n + 1), (absLevel b s i + d) :=
            Finset.sum_le_sum fun i _ => hup i
        _ = ∑ i : Fin (n + 1), absLevel b s i + ((n : ℝ) + 1) * d := by
            rw [Finset.sum_add_distrib]
            simp

set_option linter.unusedVariables false in
/-- A quasi-mode at `-lam'` above the approximate eigenvectors `ψ` gives one more level below
`-lam' + (small)`. -/
theorem absLevel_le_of_quasimode {n : ℕ} (ψ : Fin (n + 1) → D) (e : Fin (n + 1) → ℝ)
    (h1 : ∀ i j, s (ψ i) (ψ j) = if i = j then 1 else 0)
    (h2 : ∀ i j, b (ψ i) (ψ j) = if i = j then e i else 0)
    {δ lam lam' ε ε' : ℝ} (hδ : 0 ≤ δ) (hlam' : 0 < lam') (hlam : lam' < lam)
    (hε : 0 ≤ ε) (hε' : 0 ≤ ε')
    (he : ∀ i, e i ≤ -lam)
    (h3 : ∀ i χ, (b (ψ i) χ - e i * s (ψ i) χ) ^ 2 ≤ δ * (b χ χ + (M + 1) * s χ χ))
    (φ : D)
    (hφ : ∀ χ, |b φ χ + lam' * s φ χ| ≤ ε * √(s χ χ) + ε' * √(b χ χ + (M + 1) * s χ χ))
    (hsmall : (ε + ε' * √(M + 1) + √((n + 1) * δ * (b φ φ + (M + 1) * s φ φ))) ^ 2
        / (lam - lam') ^ 2 ≤ s φ φ / 2)
    (hφ0 : 0 < s φ φ) :
    absLevel b s (n + 1) ≤ -lam' + 2 / s φ φ * (ε * √(s φ φ)
      + 2 * ε' * √(b φ φ + (M + 1) * s φ φ)
      + 4 * (ε + ε' * √(M + 1) + √((n + 1) * δ * (b φ φ + (M + 1) * s φ φ))) ^ 2
          / (lam - lam')) := by
  -- the energy norm as a bilinear form
  obtain ⟨Nf, hNf⟩ : ∃ Nf : LinearMap.BilinForm ℝ D, Nf = b + (M + 1) • s := ⟨_, rfl⟩
  have hNa : ∀ x y, b x y + (M + 1) * s x y = Nf x y := fun x y => by rw [hNf]; simp
  have hs0 := mma_nonneg s hpos
  have hNs : ∀ x y, Nf x y = Nf y x := fun x y => by rw [← hNa, ← hNa, hb, hs]
  have hN0 : ∀ x, 0 ≤ Nf x x := fun x => by rw [← hNa]; linarith [hM x, hs0 x]
  simp only [hNa] at hφ hsmall h3 ⊢
  obtain ⟨κ, hκ⟩ : ∃ κ, κ = √(((n : ℝ) + 1) * δ * Nf φ φ) := ⟨_, rfl⟩
  obtain ⟨R, hR⟩ : ∃ R, R = √(M + 1) := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g, g = lam - lam' := ⟨_, rfl⟩
  obtain ⟨K, hK⟩ : ∃ K, K = ε + ε' * R + κ := ⟨_, rfl⟩
  rw [← hκ, ← hR, ← hg, ← hK] at hsmall ⊢
  have hg0 : 0 < g := by rw [hg]; linarith
  have hκ0 : 0 ≤ κ := by rw [hκ]; positivity
  have hR0 : 0 ≤ R := by rw [hR]; positivity
  have hK0 : 0 ≤ K := by rw [hK]; positivity
  have hκK : κ ≤ K := by
    rw [hK]
    have := mul_nonneg hε' hR0
    linarith
  -- coefficients along the approximate eigenvectors
  obtain ⟨c, hc⟩ : ∃ c : Fin (n + 1) → ℝ, c = fun i => s (ψ i) φ := ⟨_, rfl⟩
  obtain ⟨r, hr⟩ : ∃ r : Fin (n + 1) → ℝ, r = fun i => b (ψ i) φ - e i * s (ψ i) φ := ⟨_, rfl⟩
  have hrκ : √(∑ i, r i ^ 2) ≤ κ := by
    rw [hκ]
    refine Real.sqrt_le_sqrt ?_
    calc ∑ i, r i ^ 2 ≤ ∑ i : Fin (n + 1), δ * Nf φ φ :=
          Finset.sum_le_sum fun i _ => by rw [hr]; exact h3 i φ
      _ = ((n : ℝ) + 1) * δ * Nf φ φ := by
          simp
          ring
  obtain ⟨A, hA⟩ : ∃ A, A = √(∑ i, c i ^ 2) := ⟨_, rfl⟩
  have hA0 : 0 ≤ A := by rw [hA]; positivity
  have hA2 : A * A = ∑ i, c i ^ 2 := by
    rw [hA]
    exact Real.mul_self_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _)
  obtain ⟨P, hP⟩ : ∃ P, P = ∑ i, c i • ψ i := ⟨_, rfl⟩
  have hsP : s P P = A * A := by
    rw [hP, mma_sum_sum s ψ (fun _ => 1) h1, hA2]
    exact Finset.sum_congr rfl fun i _ => by ring
  have hsP' : √(s P P) = A := by rw [hsP, Real.sqrt_mul_self hA0]
  have hNP : Nf P P ≤ (M + 1) * (A * A) := by
    have h4 : b P P ≤ 0 := by
      rw [hP, mma_sum_sum b ψ e h2]
      exact Finset.sum_nonpos fun i _ =>
        mul_nonpos_of_nonpos_of_nonneg (by linarith [he i]) (mul_self_nonneg _)
    rw [← hNa, hsP]
    linarith
  have hNP' : √(Nf P P) ≤ R * A := by
    refine (Real.sqrt_le_sqrt hNP).trans ?_
    rw [Real.sqrt_mul (by linarith), Real.sqrt_mul_self hA0, hR]
  -- the quasi-mode is almost orthogonal to the approximate eigenvectors
  have hbφP : b φ P + lam' * s φ P = ∑ i, c i * (r i + (e i + lam') * c i) := by
    rw [hP, mma_sum_right, mma_sum_right, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [hb φ, hs φ, hr, hc]
    ring
  have hgA : g * A * A ≤ K * A := by
    rw [hK]
    refine mma_coeff_le (T := ε + ε' * R) (e := e) (lam' := lam') hA hrκ
      (fun i => by linarith [he i]) ?_
    rw [← hbφP]
    have h5 := hφ P
    rw [hsP'] at h5
    have h6 := neg_le_of_abs_le h5
    have h7 : ε' * √(Nf P P) ≤ ε' * (R * A) := mul_le_mul_of_nonneg_left hNP' hε'
    linarith
  have hgA' : g * A ≤ K := by
    rcases hA0.eq_or_lt with h | h
    · rw [← h]
      simpa using hK0
    · exact le_of_mul_le_mul_right hgA h
  have hA3 : A * A ≤ s φ φ / 2 := by
    refine le_trans ?_ hsmall
    rw [le_div_iff₀ (by positivity)]
    calc A * A * g ^ 2 = (g * A) ^ 2 := by ring
      _ ≤ K ^ 2 := pow_le_pow_left₀ (by positivity) hgA' 2
  -- the orthogonal component
  obtain ⟨y, hy⟩ : ∃ y, y = φ - P := ⟨_, rfl⟩
  have hy1 : ∀ i, s (ψ i) y = 0 := fun i => by
    rw [hy, hP, hc]
    exact mma_proj_orth s ψ h1 φ i
  have hy2 : ∀ i, b (ψ i) y = r i := fun i => by
    rw [hy, hP, hc, hr]
    exact mma_proj_form b s ψ e h2 φ i
  have hsy : s y y = s φ φ - A * A := by
    rw [hy, hP, hA2, hc]
    exact mma_proj_norm s hs ψ h1 φ
  have hsy1 : s φ φ / 2 ≤ s y y := by linarith
  have hsy0 : 0 < s y y := by linarith
  have hKA : K * A ≤ K ^ 2 / g := by
    rw [le_div_iff₀ hg0]
    calc K * A * g = K * (g * A) := by ring
      _ ≤ K * K := mul_le_mul_of_nonneg_left hgA' hK0
      _ = K ^ 2 := by ring
  have hκg : κ ^ 2 / g ≤ K ^ 2 / g := by gcongr
  have hNφ : 0 ≤ ε' * √(Nf φ φ) := by positivity
  have hQ : b y y + lam' * s y y ≤ ε * √(s φ φ) + ε' * √(Nf φ φ) + K * A := by
    have h5 := (abs_le.1 (hφ y)).2
    have h6 : ε * √(s y y) ≤ ε * √(s φ φ) :=
      mul_le_mul_of_nonneg_left
        (Real.sqrt_le_sqrt (by rw [hsy]; linarith [mul_self_nonneg A])) hε
    have h7 : ε' * √(Nf y y) ≤ ε' * (√(Nf φ φ) + R * A) := by
      refine mul_le_mul_of_nonneg_left ?_ hε'
      rw [hy]
      exact (mma_sqrt_sub_le Nf hNs hN0 φ P).trans (by linarith)
    have h8 : b P y = ∑ i, c i * r i := by
      rw [hP, mma_sum_left]
      exact Finset.sum_congr rfl fun i _ => by rw [hy2]
    have h9 : s P y = 0 := by
      rw [hP, mma_sum_left]
      exact Finset.sum_eq_zero fun i _ => by rw [hy1, mul_zero]
    have h10 : b y y = b φ y - b P y := by
      rw [← LinearMap.sub_apply, ← map_sub, ← hy]
    have h11 : s y y = s φ y - s P y := by
      rw [← LinearMap.sub_apply, ← map_sub, ← hy]
    have h12 : -(∑ i, c i * r i) ≤ A * κ := by
      have h13 := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ (fun i => -c i) r
      simp only [neg_mul, Finset.sum_neg_distrib, neg_sq] at h13
      rw [← hA] at h13
      exact h13.trans (mul_le_mul_of_nonneg_left hrκ hA0)
    have h14 := mul_nonneg hε hA0
    rw [h10, h11, h8, h9, hK]
    linarith
  -- the trial space
  refine mma_absLevel_le b s hpos hM
    (Submodule.span ℝ (Set.range fun o : Option (Fin (n + 1)) => o.elim y ψ))
    (mma_ext_finrank s hs ψ h1 y hy1 hsy0) fun x hx => ?_
  obtain ⟨a', ha'⟩ := (Submodule.mem_span_range_iff_exists_fun ℝ).1 hx
  rw [Fintype.sum_option] at ha'
  simp only [Option.elim] at ha'
  obtain ⟨t, ht⟩ : ∃ t, t = a' none := ⟨_, rfl⟩
  obtain ⟨a, ha⟩ : ∃ a : Fin (n + 1) → ℝ, a = fun i => a' (some i) := ⟨_, rfl⟩
  have hx1 : x = t • y + ∑ i, a i • ψ i := by rw [← ha', ht, ha]
  have hbx := mma_form_ext b hb ψ e h2 y t a
  have hsx := mma_form_ext s hs ψ (fun _ => 1) h1 y t a
  rw [← hx1] at hbx hsx
  simp only [hy1, hy2, mul_zero, Finset.sum_const_zero, add_zero, one_mul] at hbx hsx
  obtain ⟨α, hα⟩ : ∃ α, α = √(∑ i, a i ^ 2) := ⟨_, rfl⟩
  have hα0 : 0 ≤ α := by rw [hα]; positivity
  have hα2 : α * α = ∑ i, a i ^ 2 := by
    rw [hα]
    exact Real.mul_self_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _)
  have har : 2 * t * ∑ i, a i * r i ≤ 2 * |t| * (α * κ) := by
    have h5 : |∑ i, a i * r i| ≤ α * κ := by
      have h13 := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ (fun i => -a i) r
      have h14 := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ a r
      simp only [neg_mul, Finset.sum_neg_distrib, neg_sq] at h13
      rw [← hα] at h13 h14
      have h15 := mul_le_mul_of_nonneg_left hrκ hα0
      exact abs_le.2 ⟨by linarith, by linarith⟩
    calc 2 * t * ∑ i, a i * r i ≤ |2 * t * ∑ i, a i * r i| := le_abs_self _
      _ = 2 * |t| * |∑ i, a i * r i| := by rw [abs_mul, abs_mul, abs_two]
      _ ≤ 2 * |t| * (α * κ) := mul_le_mul_of_nonneg_left h5 (by positivity)
  have hea : ∑ i, e i * a i ^ 2 ≤ -lam * (α * α) := by
    rw [hα2, Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (he i) (sq_nonneg _)
  have hamgm : 2 * |t| * (α * κ) - g * (α * α) ≤ t ^ 2 * (κ ^ 2 / g) := by
    rw [← mul_div_assoc, le_div_iff₀ hg0, ← sq_abs t]
    linarith [sq_nonneg (g * α - |t| * κ)]
  obtain ⟨C, hC⟩ : ∃ C, C = ε * √(s φ φ) + 2 * ε' * √(Nf φ φ) + 4 * K ^ 2 / g := ⟨_, rfl⟩
  rw [← hC]
  have hKg : 0 ≤ K ^ 2 / g := by positivity
  have hC0 : 0 ≤ C := by rw [hC]; positivity
  have hC1 : (ε * √(s φ φ) + ε' * √(Nf φ φ) + K * A) + κ ^ 2 / g ≤ C := by
    rw [hC, mul_div_assoc]
    linarith
  have hts : t ^ 2 ≤ 2 / s φ φ * s x x := by
    rw [div_mul_eq_mul_div, le_div_iff₀ hφ0, hsx, ← hα2]
    have h5 := mul_le_mul_of_nonneg_left hsy1 (sq_nonneg t)
    linarith [mul_self_nonneg α]
  have hfin : b x x + lam' * s x x ≤ t ^ 2 * C := by
    have h5 := mul_le_mul_of_nonneg_left hQ (sq_nonneg t)
    have h6 := mul_le_mul_of_nonneg_left hC1 (sq_nonneg t)
    rw [hbx, hsx, ← hα2]
    rw [hg] at hamgm
    rw [hg] at h6
    linarith
  have hfin2 := mul_le_mul_of_nonneg_right hts hC0
  calc b x x ≤ -lam' * s x x + t ^ 2 * C := by linarith
    _ ≤ -lam' * s x x + 2 / s φ φ * s x x * C := by linarith
    _ = (-lam' + 2 / s φ φ * C) * s x x := by ring

end

end Efimov.MinMax

end


section

/-! Poincaré inequality on bounded convex sets, and a finite-rank approximation lemma that
replaces the Rellich compactness theorem.

* `Efimov.poincare_convex`: `∫_K (η - η̄)² ≤ 2 ^ d * diam K ^ 2 * ∫_K ‖∇η‖²`.  Proof: Jensen bounds
  the left side by the average over `K × K` of `(η x - η y)²`; this is estimated along segments
  (`Poinc.segment_est`) and by the change of variables `x ↦ (1 - s) y + s x`
  (`Poinc.scaling_est`), used in `x` for `s ≥ 1/2` and in `y` for `s ≤ 1/2`.
* `Efimov.finite_rank_approx`: sum of the previous estimate over a finite family of disjoint
  small half-open cubes (`Poinc.cube`) covering the ball. -/

open MeasureTheory Set Metric Module
open scoped ContDiff

namespace Efimov

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-! ### Auxiliary estimates for the Poincaré inequality -/

namespace Poinc

open scoped ENNReal

/-- Cauchy–Schwarz for a finite measure. -/
lemma sq_integral_le {α : Type*} [MeasurableSpace α] (μ : Measure α) [IsFiniteMeasure μ]
    {f : α → ℝ} (hf : Integrable f μ) (hf2 : Integrable (fun x => f x ^ 2) μ) :
    (∫ x, f x ∂μ) ^ 2 ≤ μ.real univ * ∫ x, f x ^ 2 ∂μ := by
  set m := μ.real univ with hm
  set I := ∫ x, f x ∂μ with hI
  have hm0 : 0 ≤ m := measureReal_nonneg
  have key : 0 ≤ ∫ x, (m * f x - I) ^ 2 ∂μ := integral_nonneg fun x => sq_nonneg _
  have e : ∫ x, (m * f x - I) ^ 2 ∂μ = m * (m * ∫ x, f x ^ 2 ∂μ - I ^ 2) := by
    have h1 : (fun x => (m * f x - I) ^ 2)
        = fun x => (m ^ 2 * f x ^ 2 - (2 * m * I) * f x) + I ^ 2 := by
      funext x; ring
    have i1 : Integrable (fun x => m ^ 2 * f x ^ 2) μ := hf2.const_mul _
    have i2 : Integrable (fun x => (2 * m * I) * f x) μ := hf.const_mul _
    have i3 : Integrable (fun x => m ^ 2 * f x ^ 2 - (2 * m * I) * f x) μ := i1.sub i2
    rw [h1, integral_add i3 (integrable_const _), integral_sub i1 i2, integral_const_mul,
      integral_const_mul, integral_const, smul_eq_mul, ← hI, ← hm]
    ring
  rw [e] at key
  rcases hm0.eq_or_lt with h0 | hpos
  · have hμ : μ = 0 := by
      have : μ univ = 0 := by
        have := hm.symm.trans h0.symm
        rwa [measureReal_eq_zero_iff] at this
      exact Measure.measure_univ_eq_zero.1 this
    have : I = 0 := by rw [hI, hμ, integral_zero_measure]
    rw [this, ← h0]; simp
  · have := (mul_nonneg_iff_of_pos_left hpos).1 key
    linarith

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
/-- Pointwise estimate along a segment. -/
lemma segment_est {η : E → ℝ} (hη : ContDiff ℝ 1 η) (x y : E) :
    (η x - η y) ^ 2
      ≤ ‖x - y‖ ^ 2 * ∫ s in Ioc (0 : ℝ) 1, ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2 := by
  have hcont : Continuous (fderiv ℝ η) := hη.continuous_fderiv (by norm_num)
  have hline : Continuous fun s : ℝ => y + s • (x - y) := by fun_prop
  have hd : ∀ s : ℝ, HasDerivAt (fun s : ℝ => η (y + s • (x - y)))
      (fderiv ℝ η (y + s • (x - y)) (x - y)) s := by
    intro s
    have h1 : HasDerivAt (fun s : ℝ => y + s • (x - y)) (x - y) s := by
      simpa using ((hasDerivAt_id s).smul_const (x - y)).const_add y
    exact ((hη.differentiable (by norm_num) _).hasFDerivAt).comp_hasDerivAt s h1
  have hc1 : Continuous fun s : ℝ => fderiv ℝ η (y + s • (x - y)) (x - y) :=
    (hcont.comp hline).clm_apply continuous_const
  have hc2 : Continuous fun s : ℝ => ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2 :=
    ((hcont.comp hline).norm).pow 2
  have h1 : ∫ s in Ioc (0 : ℝ) 1, fderiv ℝ η (y + s • (x - y)) (x - y) = η x - η y := by
    have := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := (0 : ℝ)) (b := 1)
      (fun s _ => hd s) (hc1.intervalIntegrable _ _)
    rw [intervalIntegral.integral_of_le zero_le_one] at this
    rw [this]; simp
  have hi1 : IntegrableOn (fun s : ℝ => fderiv ℝ η (y + s • (x - y)) (x - y)) (Ioc 0 1) :=
    (hc1.integrableOn_Icc).mono_set Ioc_subset_Icc_self
  have hi2 : IntegrableOn (fun s : ℝ => (fderiv ℝ η (y + s • (x - y)) (x - y)) ^ 2) (Ioc 0 1) :=
    ((hc1.pow 2).integrableOn_Icc).mono_set Ioc_subset_Icc_self
  have hi3 : IntegrableOn (fun s : ℝ => ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2) (Ioc 0 1) :=
    (hc2.integrableOn_Icc).mono_set Ioc_subset_Icc_self
  have h2 := sq_integral_le (volume.restrict (Ioc (0 : ℝ) 1)) hi1 hi2
  rw [h1] at h2
  have h3 : (volume.restrict (Ioc (0 : ℝ) 1)).real univ = 1 := by
    simp [measureReal_def]
  rw [h3, one_mul] at h2
  refine h2.trans ?_
  rw [← integral_const_mul]
  refine integral_mono hi2 (hi3.const_mul _) fun s => ?_
  have h4 : |fderiv ℝ η (y + s • (x - y)) (x - y)| ≤ ‖fderiv ℝ η (y + s • (x - y))‖ * ‖x - y‖ := by
    simpa using (fderiv ℝ η (y + s • (x - y))).le_opNorm (x - y)
  calc (fderiv ℝ η (y + s • (x - y)) (x - y)) ^ 2
      = |fderiv ℝ η (y + s • (x - y)) (x - y)| ^ 2 := (sq_abs _).symm
    _ ≤ (‖fderiv ℝ η (y + s • (x - y))‖ * ‖x - y‖) ^ 2 := by gcongr
    _ = ‖x - y‖ ^ 2 * ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2 := by ring

/-- Change of variables `x ↦ a + s x` on a set mapped into itself. -/
lemma scaling_est {K : Set E} (hKm : MeasurableSet K) {g : E → ℝ≥0∞} (hg : Measurable g)
    (a : E) {s : ℝ} (hs : 1 / 2 ≤ s) (hmap : ∀ x ∈ K, a + s • x ∈ K) :
    ∫⁻ x in K, g (a + s • x) ≤ 2 ^ finrank ℝ E * ∫⁻ z in K, g z := by
  have hs0 : 0 < s := by linarith
  have hG : Measurable (K.indicator g) := hg.indicator hKm
  calc ∫⁻ x in K, g (a + s • x)
      = ∫⁻ x in K, K.indicator g (a + s • x) := by
        refine setLIntegral_congr_fun hKm fun x hx => ?_
        simp [indicator_of_mem (hmap x hx)]
    _ ≤ ∫⁻ x, K.indicator g (a + s • x) := setLIntegral_le_lintegral _ _
    _ = ∫⁻ z, K.indicator g (a + z) ∂(Measure.map (s • ·) (volume : Measure E)) := by
        rw [lintegral_map (f := fun z => K.indicator g (a + z))
          (hG.comp (measurable_const_add a)) (measurable_const_smul s)]
    _ = ENNReal.ofReal |(s ^ finrank ℝ E)⁻¹| * ∫⁻ z, K.indicator g z := by
        rw [Measure.map_addHaar_smul _ hs0.ne', lintegral_smul_measure, smul_eq_mul,
          lintegral_add_left_eq_self (fun z => K.indicator g z) a]
    _ ≤ 2 ^ finrank ℝ E * ∫⁻ z in K, g z := by
        rw [lintegral_indicator hKm]
        gcongr
        have h2 : |(s ^ finrank ℝ E)⁻¹| ≤ 2 ^ finrank ℝ E := by
          rw [abs_of_nonneg (by positivity), ← inv_pow]
          gcongr
          rw [inv_le_comm₀ hs0 (by norm_num)]
          linarith
        calc ENNReal.ofReal |(s ^ finrank ℝ E)⁻¹| ≤ ENNReal.ofReal (2 ^ finrank ℝ E) :=
              ENNReal.ofReal_le_ofReal h2
          _ = 2 ^ finrank ℝ E := by
              rw [ENNReal.ofReal_pow (by norm_num)]; simp

/-- Tonelli plus scaling: the double integral of `(η x - η y)²` over `K × K`. -/
lemma double_est {K : Set E} (hK : Convex ℝ K) (hKm : MeasurableSet K)
    (hKb : Bornology.IsBounded K) {η : E → ℝ} (hη : ContDiff ℝ 1 η) :
    ∫⁻ x in K, ∫⁻ y in K, ENNReal.ofReal ((η x - η y) ^ 2)
      ≤ ENNReal.ofReal (diam K ^ 2) * (2 ^ finrank ℝ E * volume K *
          ∫⁻ z in K, ENNReal.ofReal (‖fderiv ℝ η z‖ ^ 2)) := by
  set g : E → ℝ≥0∞ := fun z => ENNReal.ofReal (‖fderiv ℝ η z‖ ^ 2) with hg
  have hcont : Continuous (fderiv ℝ η) := hη.continuous_fderiv (by norm_num)
  have hgc : Continuous g := ENNReal.continuous_ofReal.comp ((hcont.norm).pow 2)
  have hgm : Measurable g := hgc.measurable
  have hKfin : volume K ≠ ⊤ := hKb.measure_lt_top.ne
  have step1 : ∀ x ∈ K, ∀ y ∈ K, ENNReal.ofReal ((η x - η y) ^ 2)
      ≤ ENNReal.ofReal (diam K ^ 2) * ∫⁻ s in Ioc (0 : ℝ) 1, g (y + s • (x - y)) := by
    intro x hx y hy
    have h1 := segment_est hη x y
    have h2 : ‖x - y‖ ≤ diam K := by
      rw [← dist_eq_norm]; exact dist_le_diam_of_mem hKb hx hy
    have hline : Continuous fun s : ℝ => y + s • (x - y) := by fun_prop
    have hc2 : Continuous fun s : ℝ => ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2 :=
      ((hcont.comp hline).norm).pow 2
    have hi3 : IntegrableOn (fun s : ℝ => ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2) (Ioc 0 1) :=
      (hc2.integrableOn_Icc).mono_set Ioc_subset_Icc_self
    have h3 : ∫⁻ s in Ioc (0 : ℝ) 1, g (y + s • (x - y))
        = ENNReal.ofReal (∫ s in Ioc (0 : ℝ) 1, ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2) := by
      rw [ofReal_integral_eq_lintegral_ofReal hi3
        (Filter.Eventually.of_forall fun s => sq_nonneg _)]
    rw [h3, ← ENNReal.ofReal_mul (by positivity)]
    apply ENNReal.ofReal_le_ofReal
    refine h1.trans ?_
    have h4 : 0 ≤ ∫ s in Ioc (0 : ℝ) 1, ‖fderiv ℝ η (y + s • (x - y))‖ ^ 2 :=
      integral_nonneg fun s => sq_nonneg _
    gcongr
  have hG : Measurable fun p : (E × ℝ) × E => g (p.2 + p.1.2 • (p.1.1 - p.2)) := by
    refine (hgc.comp ?_).measurable
    fun_prop
  have step2 : ∀ s ∈ Ioc (0 : ℝ) 1, ∫⁻ x in K, ∫⁻ y in K, g (y + s • (x - y))
      ≤ 2 ^ finrank ℝ E * volume K * ∫⁻ z in K, g z := by
    intro s hs
    rcases le_total (1 / 2) s with h | h
    · have hm2 : AEMeasurable (Function.uncurry fun x y : E => g (y + s • (x - y)))
          ((volume.restrict K).prod (volume.restrict K)) := by
        refine (Continuous.measurable ?_).aemeasurable
        refine hgc.comp ?_
        fun_prop
      rw [lintegral_lintegral_swap hm2]
      calc ∫⁻ y in K, ∫⁻ x in K, g (y + s • (x - y))
          ≤ ∫⁻ _ in K, 2 ^ finrank ℝ E * ∫⁻ z in K, g z := by
            refine setLIntegral_mono' hKm fun y hy => ?_
            have := scaling_est hKm hgm ((1 - s) • y) h
              (fun x hx => hK hy hx (by linarith [hs.2]) hs.1.le (by ring))
            refine le_trans (le_of_eq ?_) this
            refine lintegral_congr fun x => ?_
            congr 1
            module
        _ = 2 ^ finrank ℝ E * volume K * ∫⁻ z in K, g z := by
            rw [setLIntegral_const]; ring
    · calc ∫⁻ x in K, ∫⁻ y in K, g (y + s • (x - y))
          ≤ ∫⁻ _ in K, 2 ^ finrank ℝ E * ∫⁻ z in K, g z := by
            refine setLIntegral_mono' hKm fun x hx => ?_
            have := scaling_est hKm hgm (s • x) (s := 1 - s) (by linarith)
              (fun y hy => hK hx hy hs.1.le (by linarith [hs.2]) (by ring))
            refine le_trans (le_of_eq ?_) this
            refine lintegral_congr fun y => ?_
            congr 1
            module
        _ = 2 ^ finrank ℝ E * volume K * ∫⁻ z in K, g z := by
            rw [setLIntegral_const]; ring
  calc ∫⁻ x in K, ∫⁻ y in K, ENNReal.ofReal ((η x - η y) ^ 2)
      ≤ ∫⁻ x in K, ∫⁻ y in K, ENNReal.ofReal (diam K ^ 2) *
          ∫⁻ s in Ioc (0 : ℝ) 1, g (y + s • (x - y)) :=
        setLIntegral_mono' hKm fun x hx => setLIntegral_mono' hKm fun y hy => step1 x hx y hy
    _ = ENNReal.ofReal (diam K ^ 2) *
          ∫⁻ x in K, ∫⁻ y in K, ∫⁻ s in Ioc (0 : ℝ) 1, g (y + s • (x - y)) := by
        rw [← lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
        refine lintegral_congr fun x => ?_
        rw [← lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
    _ = ENNReal.ofReal (diam K ^ 2) *
          ∫⁻ x in K, ∫⁻ s in Ioc (0 : ℝ) 1, ∫⁻ y in K, g (y + s • (x - y)) := by
        congr 1
        refine lintegral_congr fun x => ?_
        refine lintegral_lintegral_swap ?_
        refine (Continuous.measurable ?_).aemeasurable
        refine hgc.comp ?_
        fun_prop
    _ = ENNReal.ofReal (diam K ^ 2) *
          ∫⁻ s in Ioc (0 : ℝ) 1, ∫⁻ x in K, ∫⁻ y in K, g (y + s • (x - y)) := by
        congr 1
        refine lintegral_lintegral_swap ?_
        exact (hG.lintegral_prod_right' (ν := volume.restrict K)).aemeasurable
    _ ≤ ENNReal.ofReal (diam K ^ 2) *
          ∫⁻ _ in Ioc (0 : ℝ) 1, 2 ^ finrank ℝ E * volume K * ∫⁻ z in K, g z := by
        gcongr 1
        exact setLIntegral_mono' measurableSet_Ioc step2
    _ = ENNReal.ofReal (diam K ^ 2) * (2 ^ finrank ℝ E * volume K * ∫⁻ z in K, g z) := by
        rw [setLIntegral_const]; simp

end Poinc

/-! ### The Poincaré inequality -/

/-- Poincaré inequality on a bounded convex set of positive measure, with explicit constant. -/
theorem poincare_convex {K : Set E} (hK : Convex ℝ K) (hKm : MeasurableSet K)
    (hKb : Bornology.IsBounded K) (hK0 : volume K ≠ 0) {η : E → ℝ} (hη : ContDiff ℝ 1 η) :
    ∫ z in K, (η z - ⨍ w in K, η w) ^ 2
      ≤ 2 ^ finrank ℝ E * diam K ^ 2 * ∫ z in K, ‖fderiv ℝ η z‖ ^ 2 := by
  have hKfin : volume K ≠ ⊤ := hKb.measure_lt_top.ne
  have : IsFiniteMeasure (volume.restrict K) := ⟨by simpa using hKfin.lt_top⟩
  have hVpos : 0 < volume.real K := ENNReal.toReal_pos hK0 hKfin
  have hcont : Continuous η := hη.continuous
  have hcont' : Continuous (fderiv ℝ η) := hη.continuous_fderiv (by norm_num)
  have ic : ∀ f : E → ℝ, Continuous f → IntegrableOn f K := fun f hf =>
    (hf.continuousOn.integrableOn_compact hKb.isCompact_closure).mono_set subset_closure
  set m := ⨍ w in K, η w with hm
  have hmV : volume.real K * m = ∫ w in K, η w := by
    rw [hm, setAverage_eq, smul_eq_mul, mul_inv_cancel_left₀ hVpos.ne']
  have jensen : ∀ z, (η z - m) ^ 2 ≤ (volume.real K)⁻¹ * ∫ w in K, (η z - η w) ^ 2 := by
    intro z
    have h := Poinc.sq_integral_le (volume.restrict K) (f := fun w => η z - η w)
      (ic _ (by fun_prop)) (ic _ (by fun_prop))
    have h2 : ∫ w in K, (η z - η w) = volume.real K * (η z - m) := by
      rw [integral_sub (integrable_const _) (ic _ hcont), setIntegral_const, smul_eq_mul, mul_sub,
        hmV]
    rw [h2, measureReal_restrict_apply_univ, mul_pow, sq (volume.real K), mul_assoc] at h
    have h3 := le_of_mul_le_mul_left h hVpos
    rwa [le_inv_mul_iff₀ hVpos]
  have hD : 0 ≤ ∫ z in K, ‖fderiv ℝ η z‖ ^ 2 := integral_nonneg fun s => sq_nonneg _
  rw [← ENNReal.ofReal_le_ofReal_iff (by positivity)]
  have hi1 : IntegrableOn (fun z => (η z - m) ^ 2) K := ic _ (by fun_prop)
  have hi2 : IntegrableOn (fun z => ‖fderiv ℝ η z‖ ^ 2) K := ic _ (by fun_prop)
  have hVE : ENNReal.ofReal (volume.real K) = volume K := ENNReal.ofReal_toReal hKfin
  calc ENNReal.ofReal (∫ z in K, (η z - m) ^ 2)
      = ∫⁻ z in K, ENNReal.ofReal ((η z - m) ^ 2) :=
        ofReal_integral_eq_lintegral_ofReal hi1 (Filter.Eventually.of_forall fun s => sq_nonneg _)
    _ ≤ ∫⁻ z in K, (volume K)⁻¹ * ∫⁻ w in K, ENNReal.ofReal ((η z - η w) ^ 2) := by
        refine lintegral_mono fun z => ?_
        refine (ENNReal.ofReal_le_ofReal (jensen z)).trans (le_of_eq ?_)
        rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_inv_of_pos hVpos, hVE,
          ofReal_integral_eq_lintegral_ofReal (ic _ (by fun_prop))
            (Filter.Eventually.of_forall fun s => sq_nonneg _)]
    _ = (volume K)⁻¹ * ∫⁻ z in K, ∫⁻ w in K, ENNReal.ofReal ((η z - η w) ^ 2) := by
        rw [lintegral_const_mul' _ _ (ENNReal.inv_ne_top.2 hK0)]
    _ ≤ (volume K)⁻¹ * (ENNReal.ofReal (diam K ^ 2) * (2 ^ finrank ℝ E * volume K *
          ∫⁻ z in K, ENNReal.ofReal (‖fderiv ℝ η z‖ ^ 2))) := by
        gcongr
        exact Poinc.double_est hK hKm hKb hη
    _ = ENNReal.ofReal (2 ^ finrank ℝ E * diam K ^ 2 * ∫ z in K, ‖fderiv ℝ η z‖ ^ 2) := by
        rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_mul (by positivity),
          ofReal_integral_eq_lintegral_ofReal hi2
            (Filter.Eventually.of_forall fun s => sq_nonneg _),
          ENNReal.ofReal_pow (by norm_num : (0 : ℝ) ≤ 2)]
        have h2 : ENNReal.ofReal 2 = 2 := by simp
        rw [h2]
        calc (volume K)⁻¹ * (ENNReal.ofReal (diam K ^ 2) * (2 ^ finrank ℝ E * volume K *
              ∫⁻ z in K, ENNReal.ofReal (‖fderiv ℝ η z‖ ^ 2)))
            = ((volume K)⁻¹ * volume K) * (2 ^ finrank ℝ E * ENNReal.ofReal (diam K ^ 2) *
              ∫⁻ z in K, ENNReal.ofReal (‖fderiv ℝ η z‖ ^ 2)) := by ring
          _ = _ := by rw [ENNReal.inv_mul_cancel hK0 hKfin, one_mul]

/-! ### Small cubes and the finite-rank approximation -/

namespace Poinc

/-- `L²` norm on a bounded convex set: Dirichlet part plus the square of the integral. -/
lemma sq_est {K : Set E} (hK : Convex ℝ K) (hKm : MeasurableSet K)
    (hKb : Bornology.IsBounded K) (hK0 : volume K ≠ 0) {η : E → ℝ} (hη : ContDiff ℝ 1 η) :
    ∫ z in K, η z ^ 2
      ≤ 2 ^ finrank ℝ E * diam K ^ 2 * (∫ z in K, ‖fderiv ℝ η z‖ ^ 2)
        + (volume.real K)⁻¹ * (∫ z in K, η z) ^ 2 := by
  have hKfin : volume K ≠ ⊤ := hKb.measure_lt_top.ne
  have : IsFiniteMeasure (volume.restrict K) := ⟨by simpa using hKfin.lt_top⟩
  have hVpos : 0 < volume.real K := ENNReal.toReal_pos hK0 hKfin
  have hcont : Continuous η := hη.continuous
  have ic : ∀ f : E → ℝ, Continuous f → IntegrableOn f K := fun f hf =>
    (hf.continuousOn.integrableOn_compact hKb.isCompact_closure).mono_set subset_closure
  have hP := poincare_convex hK hKm hKb hK0 hη
  have hm : ⨍ w in K, η w = (volume.real K)⁻¹ * ∫ w in K, η w := by
    rw [setAverage_eq, smul_eq_mul]
  set m := ⨍ w in K, η w
  have e : ∫ z in K, (η z - m) ^ 2
      = (∫ z in K, η z ^ 2) - (volume.real K)⁻¹ * (∫ z in K, η z) ^ 2 := by
    have h1 : (fun z => (η z - m) ^ 2) = fun z => (η z ^ 2 - (2 * m) * η z) + m ^ 2 := by
      funext z; ring
    have i1 : IntegrableOn (fun z => η z ^ 2) K := ic _ (by fun_prop)
    have i2 : IntegrableOn (fun z => (2 * m) * η z) K := ic _ (by fun_prop)
    have i3 : IntegrableOn (fun z => η z ^ 2 - (2 * m) * η z) K := ic _ (by fun_prop)
    rw [h1, integral_add i3 (integrable_const _), integral_sub i1 i2, integral_const_mul,
      setIntegral_const, smul_eq_mul, hm]
    field_simp
    ring
  rw [e] at hP
  linarith

/-- Half-open cube of side `ℓ` with integer index `n`, in coordinates of an orthonormal basis. -/
def cube (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
    (ℓ : ℝ) (n : Fin (finrank ℝ E) → ℤ) : Set E :=
  {z | ∀ i, inner ℝ (stdOrthonormalBasis ℝ E i) z ∈ Ico (ℓ * n i) (ℓ * (n i + 1))}

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_eq (ℓ : ℝ) (n : Fin (finrank ℝ E) → ℤ) :
    cube E ℓ n = ⋂ i, (innerSL ℝ (stdOrthonormalBasis ℝ E i)).toLinearMap ⁻¹'
      Ico (ℓ * n i) (ℓ * (n i + 1)) := by
  ext z; simp [cube]

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_convex (ℓ : ℝ) (n : Fin (finrank ℝ E) → ℤ) : Convex ℝ (cube E ℓ n) := by
  rw [cube_eq]
  exact convex_iInter fun i => (convex_Ico _ _).linear_preimage _

lemma cube_measurable (ℓ : ℝ) (n : Fin (finrank ℝ E) → ℤ) : MeasurableSet (cube E ℓ n) := by
  rw [cube_eq]
  exact MeasurableSet.iInter fun i =>
    (innerSL ℝ (stdOrthonormalBasis ℝ E i)).continuous.measurable measurableSet_Ico

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_dist {ℓ : ℝ} {n : Fin (finrank ℝ E) → ℤ} {z w : E} (hz : z ∈ cube E ℓ n)
    (hw : w ∈ cube E ℓ n) : dist z w ≤ √(finrank ℝ E * ℓ ^ 2) := by
  apply Real.le_sqrt_of_sq_le
  rw [dist_eq_norm, ← (stdOrthonormalBasis ℝ E).sum_sq_norm_inner_right (z - w)]
  calc ∑ i, ‖inner ℝ (stdOrthonormalBasis ℝ E i) (z - w)‖ ^ 2
      ≤ ∑ _i : Fin (finrank ℝ E), ℓ ^ 2 := by
        refine Finset.sum_le_sum fun i _ => ?_
        obtain ⟨h1, h2⟩ := hz i
        obtain ⟨h3, h4⟩ := hw i
        rw [inner_sub_right, Real.norm_eq_abs, sq_abs]
        apply sq_le_sq'
        · linarith
        · linarith
    _ = finrank ℝ E * ℓ ^ 2 := by simp

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_bounded (ℓ : ℝ) (n : Fin (finrank ℝ E) → ℤ) : Bornology.IsBounded (cube E ℓ n) :=
  Metric.isBounded_iff.2 ⟨_, fun _ hz _ hw => cube_dist hz hw⟩

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_diam_sq (ℓ : ℝ) (n : Fin (finrank ℝ E) → ℤ) :
    diam (cube E ℓ n) ^ 2 ≤ finrank ℝ E * ℓ ^ 2 := by
  have h : diam (cube E ℓ n) ≤ √(finrank ℝ E * ℓ ^ 2) :=
    diam_le_of_forall_dist_le (Real.sqrt_nonneg _) fun _ hz _ hw => cube_dist hz hw
  calc diam (cube E ℓ n) ^ 2 ≤ √(finrank ℝ E * ℓ ^ 2) ^ 2 := by
        gcongr
    _ = finrank ℝ E * ℓ ^ 2 := Real.sq_sqrt (by positivity)

lemma cube_volume_ne_zero {ℓ : ℝ} (hℓ : 0 < ℓ) (n : Fin (finrank ℝ E) → ℤ) :
    volume (cube E ℓ n) ≠ 0 := by
  set b := stdOrthonormalBasis ℝ E with hb
  set U : Set E := ⋂ i, (innerSL ℝ (b i)) ⁻¹' Ioo (ℓ * n i) (ℓ * (n i + 1)) with hU
  have hUo : IsOpen U := isOpen_iInter_of_finite fun i =>
    isOpen_Ioo.preimage (innerSL ℝ (b i)).continuous
  have hUs : U ⊆ cube E ℓ n := by
    intro z hz i
    have := mem_iInter.1 hz i
    exact Ioo_subset_Ico_self (by simpa using this)
  have hUn : U.Nonempty := by
    refine ⟨∑ j, (ℓ * (n j + 1 / 2)) • b j, mem_iInter.2 fun i => ?_⟩
    have : inner ℝ (b i) (∑ j, (ℓ * ((n j : ℝ) + 1 / 2)) • b j) = ℓ * (n i + 1 / 2) :=
      b.orthonormal.inner_right_fintype (fun j => ℓ * ((n j : ℝ) + 1 / 2)) i
    simp only [mem_preimage, innerSL_apply_apply, this, mem_Ioo]
    constructor <;> nlinarith
  have := (hUo.measure_pos volume hUn).trans_le (measure_mono hUs)
  exact this.ne'

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_floor {ℓ : ℝ} (hℓ : 0 < ℓ) {n : Fin (finrank ℝ E) → ℤ} {z : E} :
    z ∈ cube E ℓ n ↔ n = fun i => ⌊inner ℝ (stdOrthonormalBasis ℝ E i) z / ℓ⌋ := by
  rw [funext_iff]
  refine forall_congr' fun i => ?_
  rw [eq_comm, Int.floor_eq_iff, le_div_iff₀ hℓ, div_lt_iff₀ hℓ, mem_Ico, mul_comm ℓ, mul_comm ℓ]

omit [MeasurableSpace E] [BorelSpace E] in
lemma cube_disjoint {ℓ : ℝ} (hℓ : 0 < ℓ) {n m : Fin (finrank ℝ E) → ℤ} (h : n ≠ m) :
    Disjoint (cube E ℓ n) (cube E ℓ m) := by
  rw [Set.disjoint_left]
  intro z hz hz'
  exact h (((cube_floor hℓ).1 hz).trans ((cube_floor hℓ).1 hz').symm)

omit [MeasurableSpace E] [BorelSpace E] in
/-- Finitely many cubes cover a ball. -/
lemma cube_cover {ℓ : ℝ} (hℓ : 0 < ℓ) (R : ℝ) :
    ball (0 : E) R ⊆ ⋃ n ∈ Fintype.piFinset
      (fun _ : Fin (finrank ℝ E) => Finset.Icc ⌊-R / ℓ⌋ ⌊R / ℓ⌋), cube E ℓ n := by
  intro z hz
  rw [mem_ball_zero_iff] at hz
  refine mem_iUnion₂.2 ⟨fun i => ⌊inner ℝ (stdOrthonormalBasis ℝ E i) z / ℓ⌋, ?_,
    (cube_floor hℓ).2 rfl⟩
  rw [Fintype.mem_piFinset]
  intro i
  have h1 : |inner ℝ (stdOrthonormalBasis ℝ E i) z| ≤ R := by
    refine (abs_real_inner_le_norm _ _).trans ?_
    rw [(stdOrthonormalBasis ℝ E).norm_eq_one, one_mul]
    exact hz.le
  obtain ⟨h2, h3⟩ := abs_le.1 h1
  rw [Finset.mem_Icc]
  constructor
  · apply Int.floor_mono
    gcongr
  · apply Int.floor_mono
    gcongr

/-- The estimate for an arbitrary finite disjoint family of small bounded convex sets. -/
lemma family_est {ι : Type*} (T : Finset ι) (Q : ι → Set E) {S : Set E} {ε : ℝ} (hε : 0 ≤ ε)
    (hconv : ∀ n, Convex ℝ (Q n)) (hmeas : ∀ n, MeasurableSet (Q n))
    (hbdd : ∀ n, Bornology.IsBounded (Q n)) (hvol : ∀ n, volume (Q n) ≠ 0)
    (hdisj : ∀ n m, n ≠ m → Disjoint (Q n) (Q m))
    (hsmall : ∀ n, 2 ^ finrank ℝ E * diam (Q n) ^ 2 ≤ ε) (hcover : S ⊆ ⋃ n ∈ T, Q n)
    {η : E → ℝ} (hη : ContDiff ℝ 1 η) (hηs : HasCompactSupport η) :
    ∫ z in S, η z ^ 2
      ≤ (∑ n ∈ T, (volume.real (Q n))⁻¹) * ∑ n ∈ T, (∫ z in Q n, η z) ^ 2
        + ε * ∫ z, ‖fderiv ℝ η z‖ ^ 2 := by
  have hCle : ∀ n ∈ T, (volume.real (Q n))⁻¹ ≤ ∑ n ∈ T, (volume.real (Q n))⁻¹ := fun n hn =>
    Finset.single_le_sum (f := fun n => (volume.real (Q n))⁻¹)
      (fun n _ => inv_nonneg.2 measureReal_nonneg) hn
  generalize (∑ n ∈ T, (volume.real (Q n))⁻¹) = C at hCle ⊢
  have hcont : Continuous η := hη.continuous
  have hcont' : Continuous (fderiv ℝ η) := hη.continuous_fderiv (by norm_num)
  have hs1 : HasCompactSupport (fun z => η z ^ 2) :=
    hηs.comp_left (g := fun t : ℝ => t ^ 2) (by simp)
  have hs2 : HasCompactSupport (fderiv ℝ η) := hηs.fderiv (𝕜 := ℝ)
  have hs3 : HasCompactSupport (fun z => ‖fderiv ℝ η z‖ ^ 2) :=
    hs2.comp_left (g := fun t : E →L[ℝ] ℝ => ‖t‖ ^ 2) (by simp)
  have hc1 : Continuous (fun z => η z ^ 2) := by fun_prop
  have hc2 : Continuous (fun z => ‖fderiv ℝ η z‖ ^ 2) := by fun_prop
  have hi1 : Integrable (fun z => η z ^ 2) := hc1.integrable_of_hasCompactSupport hs1
  have hi2 : Integrable (fun z => ‖fderiv ℝ η z‖ ^ 2) := hc2.integrable_of_hasCompactSupport hs3
  have hdisj' : Set.Pairwise (↑T : Set ι) (Function.onFun Disjoint Q) :=
    fun n _ m _ hnm => hdisj n m hnm
  calc ∫ z in S, η z ^ 2
      ≤ ∫ z in ⋃ n ∈ T, Q n, η z ^ 2 :=
        setIntegral_mono_set hi1.integrableOn
          (Filter.Eventually.of_forall fun z => sq_nonneg _) hcover.eventuallyLE
    _ = ∑ n ∈ T, ∫ z in Q n, η z ^ 2 :=
        integral_biUnion_finset T (fun n _ => hmeas n) hdisj' (fun n _ => hi1.integrableOn)
    _ ≤ ∑ n ∈ T, (ε * (∫ z in Q n, ‖fderiv ℝ η z‖ ^ 2) + C * (∫ z in Q n, η z) ^ 2) := by
        refine Finset.sum_le_sum fun n hn => ?_
        have h0 : 0 ≤ ∫ z in Q n, ‖fderiv ℝ η z‖ ^ 2 := integral_nonneg fun z => sq_nonneg _
        refine (sq_est (hconv n) (hmeas n) (hbdd n) (hvol n) hη).trans ?_
        exact add_le_add (mul_le_mul_of_nonneg_right (hsmall n) h0)
          (mul_le_mul_of_nonneg_right (hCle n hn) (sq_nonneg _))
    _ = ε * (∑ n ∈ T, ∫ z in Q n, ‖fderiv ℝ η z‖ ^ 2)
          + C * ∑ n ∈ T, (∫ z in Q n, η z) ^ 2 := by
        rw [Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum]
    _ = ε * (∫ z in ⋃ n ∈ T, Q n, ‖fderiv ℝ η z‖ ^ 2)
          + C * ∑ n ∈ T, (∫ z in Q n, η z) ^ 2 := by
        rw [integral_biUnion_finset T (fun n _ => hmeas n) hdisj' (fun n _ => hi2.integrableOn)]
    _ ≤ ε * (∫ z, ‖fderiv ℝ η z‖ ^ 2) + C * ∑ n ∈ T, (∫ z in Q n, η z) ^ 2 :=
        add_le_add_left (mul_le_mul_of_nonneg_left
          (setIntegral_le_integral hi2 (Filter.Eventually.of_forall fun z => sq_nonneg _)) hε) _
    _ = C * ∑ n ∈ T, (∫ z in Q n, η z) ^ 2 + ε * ∫ z, ‖fderiv ℝ η z‖ ^ 2 := add_comm _ _

omit [MeasurableSpace E] [BorelSpace E] in
variable (E) in
/-- A side length for which the constant in the Poincaré inequality is at most `ε`. -/
lemma exists_side {ε : ℝ} (hε : 0 < ε) : ∃ ℓ : ℝ, 0 < ℓ ∧
    ∀ n, 2 ^ finrank ℝ E * diam (cube E ℓ n) ^ 2 ≤ ε := by
  have hd0 : (0 : ℝ) ≤ finrank ℝ E := Nat.cast_nonneg _
  have hc0 : (0 : ℝ) < 2 ^ finrank ℝ E * (finrank ℝ E + 1) := by positivity
  refine ⟨√(ε / (2 ^ finrank ℝ E * (finrank ℝ E + 1))), Real.sqrt_pos.2 (by positivity),
    fun n => ?_⟩
  refine (mul_le_mul_of_nonneg_left (cube_diam_sq _ n) (by positivity)).trans ?_
  rw [Real.sq_sqrt (by positivity), ← mul_assoc, ← mul_div_assoc, div_le_iff₀ hc0, mul_comm ε]
  gcongr
  linarith

end Poinc

/-- Finite-rank approximation: the `L²` mass in a ball is controlled by finitely many averages up
to a small multiple of the Dirichlet integral. -/
theorem finite_rank_approx (R : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ (N : ℕ) (A : Fin N → Set E) (C : ℝ), 0 ≤ C ∧ (∀ i, MeasurableSet (A i)) ∧
      (∀ i, Bornology.IsBounded (A i)) ∧
      ∀ η : E → ℝ, ContDiff ℝ 1 η → HasCompactSupport η →
        ∫ z in ball (0 : E) R, η z ^ 2
          ≤ C * ∑ i, (∫ z in A i, η z) ^ 2 + ε * ∫ z, ‖fderiv ℝ η z‖ ^ 2 := by
  obtain ⟨ℓ, hℓ, hsmall⟩ := Poinc.exists_side E hε
  obtain ⟨T, hT⟩ : ∃ T : Finset (Fin (finrank ℝ E) → ℤ),
      ball (0 : E) R ⊆ ⋃ n ∈ T, Poinc.cube E ℓ n := ⟨_, Poinc.cube_cover hℓ R⟩
  refine ⟨T.card, fun i => Poinc.cube E ℓ (T.equivFin.symm i).1,
    ∑ n ∈ T, (volume.real (Poinc.cube E ℓ n))⁻¹,
    Finset.sum_nonneg fun n _ => inv_nonneg.2 measureReal_nonneg,
    fun i => Poinc.cube_measurable _ _, fun i => Poinc.cube_bounded _ _, fun η hη hηs => ?_⟩
  have hsum : ∑ i : Fin T.card, (∫ z in Poinc.cube E ℓ (T.equivFin.symm i).1, η z) ^ 2
      = ∑ n ∈ T, (∫ z in Poinc.cube E ℓ n, η z) ^ 2 := by
    rw [Equiv.sum_comp T.equivFin.symm
      (fun n : T => (∫ z in Poinc.cube E ℓ n.1, η z) ^ 2)]
    exact Finset.sum_coe_sort T (fun n => (∫ z in Poinc.cube E ℓ n, η z) ^ 2)
  rw [hsum]
  exact Poinc.family_est T (Poinc.cube E ℓ) hε.le (Poinc.cube_convex ℓ) (Poinc.cube_measurable ℓ)
    (Poinc.cube_bounded ℓ) (Poinc.cube_volume_ne_zero hℓ) (fun _ _ h => Poinc.cube_disjoint hℓ h)
    hsmall hT hη hηs

end Efimov

end


section

/-! The one-dimensional problem `-h'' - s² h + exp(2τ) h = F`: the solution decaying at `+∞`
(the Macdonald function `K_{is}(exp τ)`), its Wronskian integral, its quasi-periodicity at `-∞`,
and solvability of the inhomogeneous equation with scale-invariant estimates.

Outline of the proofs.
* Two real solutions `y1, y2` of the homogeneous equation are the real and imaginary parts of the
  Frobenius series `∑ c_m exp ((2m + is) τ)`; they have Wronskian `s` and agree with
  `cos (s τ)`, `sin (s τ)` up to `O(exp (2τ))` at `-∞`. All solutions are combinations of them.
* The decaying solution is a limit of solutions vanishing at `n = 1, 2, …`; the decay comes from the
  maximum principle and the comparison function `exp (-(3/4) exp τ)`.
* The inhomogeneous equation is solved by variation of constants, and the estimates follow by
  integrating one total derivative. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff

namespace Efimov

/-- `k` is a nonzero solution of `k'' = (exp(2τ) - s²) k` decaying at `+∞`. -/
structure IsRadialSol (s : ℝ) (k : ℝ → ℝ) : Prop where
  smooth : ContDiff ℝ ∞ k
  ode : ∀ τ, deriv (deriv k) τ = (Real.exp (2 * τ) - s ^ 2) * k τ
  decay : ∃ C, ∀ τ, |k τ| ≤ C * Real.exp (-Real.exp τ / 2) ∧
    |deriv k τ| ≤ C * Real.exp (-Real.exp τ / 2)
  nonzero : ∃ τ, k τ ≠ 0

namespace RadialODE

/-! ### The Frobenius series at `-∞` -/

/-- Coefficients of the Frobenius series. -/
noncomputable def coef (s : ℝ) : ℕ → ℂ
  | 0 => 1
  | (m + 1) => coef s m / (4 * ((m : ℂ) + 1) * (((m : ℂ) + 1) + Complex.I * s))

lemma norm_coef_le (s : ℝ) (m : ℕ) : ‖coef s m‖ ≤ 1 / (m.factorial : ℝ) := by
  induction m with
  | zero => simp [coef]
  | succ m ih =>
    have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
    have hf : (0 : ℝ) < (m.factorial : ℝ) := by positivity
    have h3 : ‖((m : ℂ) + 1)‖ = (m : ℝ) + 1 := by
      have : ((m : ℂ) + 1) = (((m : ℝ) + 1 : ℝ) : ℂ) := by push_cast; rfl
      rw [this, Complex.norm_real, Real.norm_of_nonneg hm.le]
    have h4 : (m : ℝ) + 1 ≤ ‖(((m : ℂ) + 1) + Complex.I * s)‖ := by
      calc (m : ℝ) + 1 = (((m : ℂ) + 1) + Complex.I * s).re := by simp
        _ ≤ |(((m : ℂ) + 1) + Complex.I * s).re| := le_abs_self _
        _ ≤ _ := Complex.abs_re_le_norm _
    have h1 : ((m : ℝ) + 1) ≤ ‖4 * ((m : ℂ) + 1) * (((m : ℂ) + 1) + Complex.I * s)‖ := by
      rw [norm_mul, norm_mul, h3]
      have h2 : ‖(4 : ℂ)‖ = 4 := by simp
      rw [h2]
      have h5 : (1 : ℝ) ≤ (m : ℝ) + 1 := by linarith [(Nat.cast_nonneg m : (0 : ℝ) ≤ m)]
      nlinarith
    rw [coef, norm_div, Nat.factorial_succ]
    push_cast
    rw [div_le_div_iff₀ (lt_of_lt_of_le hm h1) (by positivity)]
    have h6 : ‖coef s m‖ * (m.factorial : ℝ) ≤ 1 := by
      rwa [le_div_iff₀ hf] at ih
    calc ‖coef s m‖ * (((m : ℝ) + 1) * (m.factorial : ℝ))
        = (‖coef s m‖ * (m.factorial : ℝ)) * ((m : ℝ) + 1) := by ring
      _ ≤ 1 * ((m : ℝ) + 1) := by gcongr
      _ ≤ _ := by linarith

/-- The exponents of the Frobenius series. -/
noncomputable def ex (s : ℝ) (m : ℕ) : ℂ := 2 * (m : ℂ) + Complex.I * s

/-- The general term of the `j`-th derivative of the series. -/
noncomputable def trm (s : ℝ) (j m : ℕ) (τ : ℝ) : ℂ :=
  coef s m * ex s m ^ j * Complex.exp (ex s m * τ)

/-- The `j`-th derivative of the series. -/
noncomputable def phi (s : ℝ) (j : ℕ) (τ : ℝ) : ℂ := ∑' m, trm s j m τ

lemma norm_ex_le (s : ℝ) (m : ℕ) : ‖ex s m‖ ≤ 2 * m + |s| := by
  unfold ex
  refine (norm_add_le _ _).trans ?_
  simp

lemma norm_trm (s : ℝ) (j m : ℕ) (τ : ℝ) :
    ‖trm s j m τ‖ ≤ (j.factorial : ℝ) * Real.exp |s| * (Real.exp 2 ^ m / m.factorial) *
      Real.exp (2 * m * τ) := by
  unfold trm
  rw [norm_mul, norm_mul, norm_pow, Complex.norm_exp]
  have h1 : (ex s m * τ).re = 2 * m * τ := by simp [ex]
  rw [h1]
  have hx : 0 ≤ 2 * (m : ℝ) + |s| := by positivity
  have h2 : ‖ex s m‖ ^ j ≤ (j.factorial : ℝ) * (Real.exp |s| * Real.exp 2 ^ m) := by
    have h3 := Real.pow_div_factorial_le_exp (2 * (m : ℝ) + |s|) hx j
    rw [div_le_iff₀ (by positivity)] at h3
    calc ‖ex s m‖ ^ j ≤ (2 * (m : ℝ) + |s|) ^ j := by
          gcongr; exact norm_ex_le s m
      _ ≤ Real.exp (2 * (m : ℝ) + |s|) * (j.factorial : ℝ) := h3
      _ = (j.factorial : ℝ) * (Real.exp |s| * Real.exp 2 ^ m) := by
          rw [Real.exp_add, ← Real.exp_nat_mul]; ring_nf
  have h4 := norm_coef_le s m
  calc ‖coef s m‖ * ‖ex s m‖ ^ j * Real.exp (2 * m * τ)
      ≤ (1 / (m.factorial : ℝ)) * ((j.factorial : ℝ) * (Real.exp |s| * Real.exp 2 ^ m)) *
        Real.exp (2 * m * τ) := by gcongr
    _ = _ := by ring

/-- A summable majorant on `(-∞, T]`. -/
noncomputable def maj (s : ℝ) (j : ℕ) (T : ℝ) (m : ℕ) : ℝ :=
  (j.factorial : ℝ) * Real.exp |s| * (Real.exp (2 + 2 * T) ^ m / m.factorial)

lemma summable_maj (s : ℝ) (j : ℕ) (T : ℝ) : Summable (maj s j T) :=
  (Real.summable_pow_div_factorial _).mul_left _

lemma norm_trm_le_maj (s : ℝ) (j m : ℕ) {τ T : ℝ} (h : τ ≤ T) :
    ‖trm s j m τ‖ ≤ maj s j T m := by
  refine (norm_trm s j m τ).trans ?_
  unfold maj
  have h1 : Real.exp (2 * m * τ) ≤ Real.exp (2 * T) ^ m := by
    rw [← Real.exp_nat_mul]
    apply Real.exp_le_exp.mpr
    have : (0 : ℝ) ≤ m := Nat.cast_nonneg m
    nlinarith
  calc _ ≤ (j.factorial : ℝ) * Real.exp |s| * (Real.exp 2 ^ m / m.factorial) *
        Real.exp (2 * T) ^ m := by gcongr
    _ = _ := by rw [Real.exp_add, mul_pow]; ring

lemma summable_trm (s : ℝ) (j : ℕ) (τ : ℝ) : Summable (fun m => trm s j m τ) :=
  Summable.of_norm_bounded (summable_maj s j τ) (fun m => norm_trm_le_maj s j m le_rfl)

lemma hasDerivAt_trm (s : ℝ) (j m : ℕ) (τ : ℝ) :
    HasDerivAt (trm s j m) (trm s (j + 1) m τ) τ := by
  unfold trm
  have h1 : HasDerivAt (fun x : ℝ => ex s m * (x : ℂ)) (ex s m) τ := by
    simpa using (Complex.ofRealCLM.hasDerivAt (x := τ)).const_mul (ex s m)
  have h2 := (h1.cexp).const_mul (coef s m * ex s m ^ j)
  convert h2 using 1
  ring

lemma hasDerivAt_phi (s : ℝ) (j : ℕ) (τ : ℝ) :
    HasDerivAt (phi s j) (phi s (j + 1) τ) τ := by
  unfold phi
  exact hasDerivAt_tsum_of_isPreconnected (summable_maj s (j + 1) (τ + 1)) isOpen_Iio
    isPreconnected_Iio (fun m y _ => hasDerivAt_trm s j m y)
    (fun m y hy => norm_trm_le_maj s (j + 1) m (le_of_lt hy))
    (show τ ∈ Iio (τ + 1) by simp) (summable_trm s j τ) (by simp)

/-- The series solves the homogeneous equation. -/
lemma phi_ode (s : ℝ) (τ : ℝ) :
    phi s 2 τ = ((Real.exp (2 * τ) - s ^ 2 : ℝ) : ℂ) * phi s 0 τ := by
  have h1 : ∀ m, trm s 2 m τ + (s : ℂ) ^ 2 * trm s 0 m τ =
      4 * (m : ℂ) * ((m : ℂ) + Complex.I * s) * coef s m * Complex.exp (ex s m * τ) := by
    intro m
    unfold trm ex
    have : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination (coef s m * Complex.exp ((2 * (m : ℂ) + Complex.I * s) * τ) * s ^ 2) * this
  have hS : Summable (fun m => trm s 2 m τ + (s : ℂ) ^ 2 * trm s 0 m τ) :=
    (summable_trm s 2 τ).add ((summable_trm s 0 τ).mul_left _)
  have h2 : ∑' m, (trm s 2 m τ + (s : ℂ) ^ 2 * trm s 0 m τ) =
      phi s 2 τ + (s : ℂ) ^ 2 * phi s 0 τ := by
    unfold phi
    rw [(summable_trm s 2 τ).tsum_add ((summable_trm s 0 τ).mul_left _), tsum_mul_left]
  have h3 : ∀ m, trm s 2 (m + 1) τ + (s : ℂ) ^ 2 * trm s 0 (m + 1) τ =
      Complex.exp (2 * τ) * trm s 0 m τ := by
    intro m
    rw [h1]
    unfold trm ex
    rw [coef]
    have h5 : ((m : ℂ) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero m
    have h6 : (((m : ℂ) + 1) + Complex.I * s) ≠ 0 := by
      intro h
      have := congrArg Complex.re h
      simp at this
      have h7 : (0 : ℝ) ≤ m := Nat.cast_nonneg m
      linarith
    have h7 : Complex.exp ((2 * ((m + 1 : ℕ) : ℂ) + Complex.I * s) * τ) =
        Complex.exp (2 * τ) * Complex.exp ((2 * (m : ℂ) + Complex.I * s) * τ) := by
      rw [← Complex.exp_add]
      congr 1
      push_cast
      ring
    rw [h7]
    push_cast
    field_simp
  rw [hS.tsum_eq_zero_add] at h2
  simp_rw [h3] at h2
  rw [h1 0, tsum_mul_left] at h2
  have h4 : phi s 0 τ = ∑' m, trm s 0 m τ := rfl
  rw [← h4] at h2
  push_cast
  simp only [Nat.cast_zero, mul_zero, zero_mul, zero_add] at h2
  linear_combination -h2

lemma phi_asymp (s : ℝ) (j : ℕ) : ∃ C, ∀ τ ≤ 0,
    ‖phi s j τ - (Complex.I * s) ^ j * Complex.exp (Complex.I * s * τ)‖ ≤
      C * Real.exp (2 * τ) := by
  refine ⟨∑' m, maj s j 0 (m + 1), fun τ hτ => ?_⟩
  have h0 : phi s j τ - (Complex.I * s) ^ j * Complex.exp (Complex.I * s * τ) =
      ∑' m, trm s j (m + 1) τ := by
    unfold phi
    rw [(summable_trm s j τ).tsum_eq_zero_add]
    simp [trm, coef, ex]
  rw [h0]
  have hs : Summable (fun m => maj s j 0 (m + 1)) :=
    (summable_nat_add_iff 1).mpr (summable_maj s j 0)
  refine tsum_of_norm_bounded (g := fun m => maj s j 0 (m + 1) * Real.exp (2 * τ))
    (hs.hasSum.mul_right _) (fun m => ?_)
  refine (norm_trm s j (m + 1) τ).trans ?_
  unfold maj
  simp only [mul_zero, add_zero]
  have h1 : Real.exp (2 * ((m + 1 : ℕ) : ℝ) * τ) ≤ Real.exp (2 * τ) := by
    apply Real.exp_le_exp.mpr
    push_cast
    have : (0 : ℝ) ≤ m := Nat.cast_nonneg m
    nlinarith
  exact mul_le_mul_of_nonneg_left h1 (by positivity)

/-! ### Real solutions of the homogeneous equation -/

/-- Smoothness of solutions, including a smooth right-hand side. -/
lemma contDiff_of_inhom {s : ℝ} {F h h' : ℝ → ℝ} (hF : ContDiff ℝ ∞ F)
    (d1 : ∀ τ, HasDerivAt h (h' τ) τ)
    (d2 : ∀ τ, HasDerivAt h' ((Real.exp (2 * τ) - s ^ 2) * h τ - F τ) τ) : ContDiff ℝ ∞ h := by
  have e1 : deriv h = h' := funext fun τ => (d1 τ).deriv
  have e2 : deriv h' = fun τ => (Real.exp (2 * τ) - s ^ 2) * h τ - F τ :=
    funext fun τ => (d2 τ).deriv
  have key : ∀ n : ℕ, ContDiff ℝ n h ∧ ContDiff ℝ n h' := by
    intro n
    induction n with
    | zero =>
      exact ⟨contDiff_zero.mpr (continuous_iff_continuousAt.mpr fun τ => (d1 τ).continuousAt),
        contDiff_zero.mpr (continuous_iff_continuousAt.mpr fun τ => (d2 τ).continuousAt)⟩
    | succ n ih =>
      constructor
      · push_cast
        rw [contDiff_succ_iff_deriv]
        refine ⟨fun τ => (d1 τ).differentiableAt, by simp, ?_⟩
        rw [e1]
        exact ih.2
      · push_cast
        rw [contDiff_succ_iff_deriv]
        refine ⟨fun τ => (d2 τ).differentiableAt, by simp, ?_⟩
        rw [e2]
        exact (((Real.contDiff_exp.comp (contDiff_const.mul contDiff_id)).sub contDiff_const).mul
          ih.1).sub (contDiff_infty.mp hF n)
  exact contDiff_infty.mpr fun n => (key n).1

/-- A solution of `y'' = (exp (2τ) - s²) y` together with its derivative. -/
structure Sol (s : ℝ) (y y' : ℝ → ℝ) : Prop where
  d1 : ∀ τ, HasDerivAt y (y' τ) τ
  d2 : ∀ τ, HasDerivAt y' ((Real.exp (2 * τ) - s ^ 2) * y τ) τ

lemma Sol.cont {s : ℝ} {y y' : ℝ → ℝ} (h : Sol s y y') : Continuous y :=
  continuous_iff_continuousAt.mpr fun τ => (h.d1 τ).continuousAt

lemma Sol.cont' {s : ℝ} {y y' : ℝ → ℝ} (h : Sol s y y') : Continuous y' :=
  continuous_iff_continuousAt.mpr fun τ => (h.d2 τ).continuousAt

lemma Sol.contDiff {s : ℝ} {y y' : ℝ → ℝ} (h : Sol s y y') : ContDiff ℝ ∞ y :=
  contDiff_of_inhom (F := fun _ => 0) contDiff_const h.d1 fun τ => by simpa using h.d2 τ

lemma Sol.lin {s : ℝ} {y y' z z' : ℝ → ℝ} (h : Sol s y y') (g : Sol s z z') (a b : ℝ) :
    Sol s (fun τ => a * y τ + b * z τ) (fun τ => a * y' τ + b * z' τ) where
  d1 τ := ((h.d1 τ).const_mul a).add ((g.d1 τ).const_mul b)
  d2 τ := by
    convert! ((h.d2 τ).const_mul a).add ((g.d2 τ).const_mul b) using 1
    ring

/-- The Wronskian of two solutions is constant. -/
lemma Sol.wronsk {s : ℝ} {y y' z z' : ℝ → ℝ} (h : Sol s y y') (g : Sol s z z') (σ τ : ℝ) :
    y τ * z' τ - y' τ * z τ = y σ * z' σ - y' σ * z σ := by
  have hd : ∀ x, HasDerivAt (fun x => y x * z' x - y' x * z x) 0 x := by
    intro x
    convert! ((h.d1 x).mul (g.d2 x)).sub ((h.d2 x).mul (g.d1 x)) using 1
    ring
  exact is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) τ σ

/-- The two basic solutions coming from the Frobenius series. -/
lemma exists_fund_asymp (s : ℝ) : ∃ y1 y1' y2 y2' : ℝ → ℝ, Sol s y1 y1' ∧ Sol s y2 y2' ∧
    ∃ C, 0 ≤ C ∧ ∀ τ ≤ 0,
      |y1 τ - Real.cos (s * τ)| ≤ C * Real.exp (2 * τ) ∧
      |y1' τ + s * Real.sin (s * τ)| ≤ C * Real.exp (2 * τ) ∧
      |y2 τ - Real.sin (s * τ)| ≤ C * Real.exp (2 * τ) ∧
      |y2' τ - s * Real.cos (s * τ)| ≤ C * Real.exp (2 * τ) := by
  obtain ⟨C0, hC0⟩ := phi_asymp s 0
  obtain ⟨C1, hC1⟩ := phi_asymp s 1
  have hre : ∀ j τ, HasDerivAt (fun x => (phi s j x).re) ((phi s (j + 1) τ).re) τ := fun j τ =>
    Complex.reCLM.hasFDerivAt.comp_hasDerivAt τ (hasDerivAt_phi s j τ)
  have him : ∀ j τ, HasDerivAt (fun x => (phi s j x).im) ((phi s (j + 1) τ).im) τ := fun j τ =>
    Complex.imCLM.hasFDerivAt.comp_hasDerivAt τ (hasDerivAt_phi s j τ)
  refine ⟨fun τ => (phi s 0 τ).re, fun τ => (phi s 1 τ).re, fun τ => (phi s 0 τ).im,
    fun τ => (phi s 1 τ).im, ⟨hre 0, fun τ => ?_⟩, ⟨him 0, fun τ => ?_⟩, max C0 C1 ⊔ 0,
    le_max_right _ _, fun τ hτ => ?_⟩
  · have := hre 1 τ
    rwa [show 1 + 1 = 2 from rfl, phi_ode, Complex.re_ofReal_mul] at this
  · have := him 1 τ
    rwa [show 1 + 1 = 2 from rfl, phi_ode, Complex.im_ofReal_mul] at this
  · have hC0' : C0 * Real.exp (2 * τ) ≤ (max C0 C1 ⊔ 0) * Real.exp (2 * τ) := by
      gcongr
      exact (le_max_left _ _).trans (le_max_left _ _)
    have hC1' : C1 * Real.exp (2 * τ) ≤ (max C0 C1 ⊔ 0) * Real.exp (2 * τ) := by
      gcongr
      exact (le_max_right _ _).trans (le_max_left _ _)
    have h0 := (hC0 τ hτ).trans hC0'
    have h1 := (hC1 τ hτ).trans hC1'
    have e : Complex.exp (Complex.I * s * τ) =
        Real.cos (s * τ) + Real.sin (s * τ) * Complex.I := by
      rw [show Complex.I * s * τ = ((s * τ : ℝ) : ℂ) * Complex.I by push_cast; ring,
        Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
    rw [e] at h0 h1
    refine ⟨?_, ?_, ?_, ?_⟩
    · refine le_trans ?_ ((Complex.abs_re_le_norm _).trans h0)
      simp [-Complex.ofReal_cos, -Complex.ofReal_sin]
    · refine le_trans (le_of_eq ?_) ((Complex.abs_re_le_norm _).trans h1)
      congr 1
      simp [-Complex.ofReal_cos, -Complex.ofReal_sin]
    · refine le_trans (le_of_eq ?_) ((Complex.abs_im_le_norm _).trans h0)
      congr 1
      simp [-Complex.ofReal_cos, -Complex.ofReal_sin]
    · refine le_trans (le_of_eq ?_) ((Complex.abs_im_le_norm _).trans h1)
      congr 1
      simp [-Complex.ofReal_cos, -Complex.ofReal_sin]

/-! ### Asymptotics at `-∞` of all solutions -/

lemma tendsto_exp_two_atBot : Tendsto (fun τ : ℝ => Real.exp (2 * τ)) atBot (𝓝 0) :=
  Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atBot (by norm_num))

lemma tendsto_of_le_exp {f : ℝ → ℝ} {C : ℝ} (h : ∀ τ ≤ 0, |f τ| ≤ C * Real.exp (2 * τ)) :
    Tendsto f atBot (𝓝 0) := by
  have h0 : Tendsto (fun τ : ℝ => C * Real.exp (2 * τ)) atBot (𝓝 0) := by
    simpa using tendsto_exp_two_atBot.const_mul C
  refine squeeze_zero_norm' ?_ h0
  filter_upwards [eventually_le_atBot 0] with τ hτ
  exact h τ hτ

/-- If `f - p → 0` and `g - q → 0` at `-∞` with `p`, `q` bounded, then `f g - p q → 0`. -/
lemma tendsto_mul_sub {f g p q : ℝ → ℝ} {C D : ℝ}
    (hf : Tendsto (fun τ => f τ - p τ) atBot (𝓝 0))
    (hg : Tendsto (fun τ => g τ - q τ) atBot (𝓝 0))
    (hp : ∀ τ, |p τ| ≤ C) (hq : ∀ τ, |q τ| ≤ D) :
    Tendsto (fun τ => f τ * g τ - p τ * q τ) atBot (𝓝 0) := by
  have h1 := hf.mul hg
  have h2 := bdd_le_mul_tendsto_zero' C (Eventually.of_forall hp) hg
  have h3 := bdd_le_mul_tendsto_zero' D (Eventually.of_forall hq) hf
  have h4 := (h1.add h2).add h3
  simp only [mul_zero, add_zero] at h4
  refine h4.congr fun τ => ?_
  ring

lemma abs_cos_sin_le (a b x : ℝ) : |a * Real.cos x + b * Real.sin x| ≤ |a| + |b| := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  have h1 := Real.abs_cos_le_one x
  have h2 := Real.abs_sin_le_one x
  have h3 := abs_nonneg a
  have h4 := abs_nonneg b
  nlinarith

/-- The two basic solutions, with their Wronskian. -/
lemma exists_fund (s : ℝ) : ∃ y1 y1' y2 y2' : ℝ → ℝ, Sol s y1 y1' ∧ Sol s y2 y2' ∧
    (∀ τ, y1 τ * y2' τ - y1' τ * y2 τ = s) ∧
    ∃ C, 0 ≤ C ∧ ∀ τ ≤ 0,
      |y1 τ - Real.cos (s * τ)| ≤ C * Real.exp (2 * τ) ∧
      |y1' τ + s * Real.sin (s * τ)| ≤ C * Real.exp (2 * τ) ∧
      |y2 τ - Real.sin (s * τ)| ≤ C * Real.exp (2 * τ) ∧
      |y2' τ - s * Real.cos (s * τ)| ≤ C * Real.exp (2 * τ) := by
  obtain ⟨y1, y1', y2, y2', h1, h2, C, hC, h⟩ := exists_fund_asymp s
  refine ⟨y1, y1', y2, y2', h1, h2, fun τ => ?_, C, hC, h⟩
  have t1 : Tendsto (fun τ => y1 τ * y2' τ - Real.cos (s * τ) * (s * Real.cos (s * τ))) atBot
      (𝓝 0) := by
    refine tendsto_mul_sub (C := 1) (D := |s|) (tendsto_of_le_exp fun τ hτ => (h τ hτ).1)
      (tendsto_of_le_exp fun τ hτ => (h τ hτ).2.2.2)
      (fun τ => Real.abs_cos_le_one _) (fun τ => ?_)
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
  have t2 : Tendsto (fun τ => y1' τ * y2 τ - (-(s * Real.sin (s * τ))) * Real.sin (s * τ)) atBot
      (𝓝 0) := by
    refine tendsto_mul_sub (C := |s|) (D := 1)
      (tendsto_of_le_exp (C := C) fun τ hτ => ?_) (tendsto_of_le_exp fun τ hτ => (h τ hτ).2.2.1)
      (fun τ => ?_) (fun τ => Real.abs_sin_le_one _)
    · simpa using (h τ hτ).2.1
    · rw [abs_neg, abs_mul]
      exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_sin_le_one _)
  have t3 := t1.sub t2
  have t4 : Tendsto (fun _ : ℝ => y1 τ * y2' τ - y1' τ * y2 τ - s) atBot (𝓝 (0 - 0)) := by
    refine t3.congr fun σ => ?_
    rw [← h1.wronsk h2 τ σ]
    have := Real.sin_sq_add_cos_sq (s * σ)
    linear_combination (-s) * this
  have t5 := tendsto_nhds_unique t4 tendsto_const_nhds
  linarith

/-- Every solution is a linear combination of the two basic ones. -/
lemma Sol.repr {s : ℝ} (hs : s ≠ 0) {y1 y1' y2 y2' y y' : ℝ → ℝ} (h1 : Sol s y1 y1')
    (h2 : Sol s y2 y2') (hW : ∀ τ, y1 τ * y2' τ - y1' τ * y2 τ = s) (h : Sol s y y') :
    ∃ a b, ∀ τ, y τ = a * y1 τ + b * y2 τ ∧ y' τ = a * y1' τ + b * y2' τ := by
  refine ⟨(y 0 * y2' 0 - y' 0 * y2 0) / s, (y1 0 * y' 0 - y1' 0 * y 0) / s, fun τ => ?_⟩
  rw [← h.wronsk h2 0 τ, ← h1.wronsk h 0 τ]
  have hW' := hW τ
  constructor
  · field_simp
    linear_combination (-y τ) * hW'
  · field_simp
    linear_combination (-y' τ) * hW'

/-- Asymptotics of an arbitrary solution at `-∞`. -/
lemma Sol.asymp {s : ℝ} (hs : s ≠ 0) {y y' : ℝ → ℝ} (h : Sol s y y') :
    ∃ a b C, 0 ≤ C ∧ (∀ τ ≤ 0,
      |y τ - (a * Real.cos (s * τ) + b * Real.sin (s * τ))| ≤ C * Real.exp (2 * τ) ∧
      |y' τ - ((s * b) * Real.cos (s * τ) + (-(s * a)) * Real.sin (s * τ))| ≤
        C * Real.exp (2 * τ)) ∧
      (a = 0 → b = 0 → ∀ τ, y τ = 0) := by
  obtain ⟨y1, y1', y2, y2', h1, h2, hW, C, hC, H⟩ := exists_fund s
  obtain ⟨a, b, hab⟩ := Sol.repr hs h1 h2 hW h
  refine ⟨a, b, (|a| + |b|) * C, by positivity, fun τ hτ => ?_, fun ha hb τ => ?_⟩
  · obtain ⟨g1, g2, g3, g4⟩ := H τ hτ
    have ha := abs_nonneg a
    have hb := abs_nonneg b
    constructor
    · rw [(hab τ).1]
      calc |a * y1 τ + b * y2 τ - (a * Real.cos (s * τ) + b * Real.sin (s * τ))|
          = |a * (y1 τ - Real.cos (s * τ)) + b * (y2 τ - Real.sin (s * τ))| := by
            congr 1; ring
        _ ≤ |a| * |y1 τ - Real.cos (s * τ)| + |b| * |y2 τ - Real.sin (s * τ)| := by
            refine (abs_add_le _ _).trans ?_
            rw [abs_mul, abs_mul]
        _ ≤ |a| * (C * Real.exp (2 * τ)) + |b| * (C * Real.exp (2 * τ)) := by gcongr
        _ = _ := by ring
    · rw [(hab τ).2]
      calc |a * y1' τ + b * y2' τ - ((s * b) * Real.cos (s * τ) + (-(s * a)) * Real.sin (s * τ))|
          = |a * (y1' τ + s * Real.sin (s * τ)) + b * (y2' τ - s * Real.cos (s * τ))| := by
            congr 1; ring
        _ ≤ |a| * |y1' τ + s * Real.sin (s * τ)| + |b| * |y2' τ - s * Real.cos (s * τ)| := by
            refine (abs_add_le _ _).trans ?_
            rw [abs_mul, abs_mul]
        _ ≤ |a| * (C * Real.exp (2 * τ)) + |b| * (C * Real.exp (2 * τ)) := by gcongr
        _ = _ := by ring
  · rw [(hab τ).1, ha, hb]; ring

/-- Solutions are bounded on `(-∞, 0]`, together with their derivative. -/
lemma Sol.bdd_neg {s : ℝ} (hs : s ≠ 0) {y y' : ℝ → ℝ} (h : Sol s y y') :
    ∃ M, ∀ τ ≤ 0, |y τ| ≤ M ∧ |y' τ| ≤ M := by
  obtain ⟨a, b, C, hC, H, -⟩ := h.asymp hs
  refine ⟨(|a| + |b|) + (|s * b| + |-(s * a)|) + C, fun τ hτ => ?_⟩
  obtain ⟨g1, g2⟩ := H τ hτ
  have hE1 : Real.exp (2 * τ) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have hCE : C * Real.exp (2 * τ) ≤ C := mul_le_of_le_one_right hC hE1
  have h1 := abs_cos_sin_le a b (s * τ)
  have h2 := abs_cos_sin_le (s * b) (-(s * a)) (s * τ)
  have h3 := abs_sub_abs_le_abs_sub (y τ) (a * Real.cos (s * τ) + b * Real.sin (s * τ))
  have h4 := abs_sub_abs_le_abs_sub (y' τ)
    ((s * b) * Real.cos (s * τ) + (-(s * a)) * Real.sin (s * τ))
  have p1 := abs_nonneg a
  have p2 := abs_nonneg b
  have p3 := abs_nonneg (s * b)
  have p4 := abs_nonneg (-(s * a))
  constructor <;> linarith

/-! ### The decaying solution -/

/-- A maximum principle for `w'' ≤ q w` with `q > 0`. -/
lemma nonneg_of_supersol {q w w' w'' : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (h1 : ∀ x, HasDerivAt w (w' x) x) (h2 : ∀ x, HasDerivAt w' (w'' x) x)
    (hq : ∀ x ∈ Icc a b, 0 < q x) (hle : ∀ x ∈ Icc a b, w'' x ≤ q x * w x)
    (ha : 0 ≤ w a) (hb : 0 ≤ w b) : ∀ x ∈ Icc a b, 0 ≤ w x := by
  have hcont : Continuous w := continuous_iff_continuousAt.mpr fun x => (h1 x).continuousAt
  obtain ⟨x₀, hx₀, hmin⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.2 hab) hcont.continuousOn
  by_contra hcon
  push Not at hcon
  obtain ⟨x, hx, hlt⟩ := hcon
  have hneg : w x₀ < 0 := lt_of_le_of_lt (hmin hx) hlt
  have hxa : x₀ ≠ a := by rintro rfl; linarith
  have hxb : x₀ ≠ b := by rintro rfl; linarith
  have hI : x₀ ∈ Ioo a b := ⟨lt_of_le_of_ne hx₀.1 hxa.symm, lt_of_le_of_ne hx₀.2 hxb⟩
  have hloc : IsLocalMin w x₀ := hmin.isLocalMin (Icc_mem_nhds hI.1 hI.2)
  have hd : w' x₀ = 0 := hloc.hasDerivAt_eq_zero (h1 x₀)
  have e1 : deriv w = w' := funext fun x => (h1 x).deriv
  have hneg2 : w'' x₀ < 0 := by
    have h3 := hle x₀ hx₀
    have h4 := mul_neg_of_pos_of_neg (hq x₀ hx₀) hneg
    linarith
  have hmax : IsLocalMax w x₀ := by
    refine isLocalMax_of_deriv_deriv_neg ?_ ?_ (h1 x₀).continuousAt
    · rw [e1, (h2 x₀).deriv]; exact hneg2
    · rw [e1, hd]
  have hconst : w =ᶠ[𝓝 x₀] fun _ => w x₀ := by
    filter_upwards [hloc, hmax] with y h3 h4
    exact le_antisymm h4 h3
  have h5 : deriv w =ᶠ[𝓝 x₀] deriv (fun _ => w x₀) := hconst.deriv
  have h6 : deriv (deriv w) x₀ = 0 := by
    rw [h5.deriv_eq]
    simp
  rw [e1, (h2 x₀).deriv] at h6
  linarith

/-- The first derivative of the comparison function. -/
lemma hasDerivAt_cmp (τ : ℝ) :
    HasDerivAt (fun τ => Real.exp (-(3 / 4 * Real.exp τ)))
      (-(3 / 4 * Real.exp τ) * Real.exp (-(3 / 4 * Real.exp τ))) τ := by
  have h1 : HasDerivAt (fun τ : ℝ => -(3 / 4 * Real.exp τ)) (-(3 / 4 * Real.exp τ)) τ :=
    ((Real.hasDerivAt_exp τ).const_mul (3 / 4 : ℝ)).neg
  convert! h1.exp using 1
  ring

/-- The second derivative of the comparison function. -/
lemma hasDerivAt_cmp' (τ : ℝ) :
    HasDerivAt (fun τ => -(3 / 4 * Real.exp τ) * Real.exp (-(3 / 4 * Real.exp τ)))
      ((9 / 16 * Real.exp τ ^ 2 - 3 / 4 * Real.exp τ) * Real.exp (-(3 / 4 * Real.exp τ))) τ := by
  have h1 : HasDerivAt (fun τ : ℝ => -(3 / 4 * Real.exp τ)) (-(3 / 4 * Real.exp τ)) τ :=
    ((Real.hasDerivAt_exp τ).const_mul (3 / 4 : ℝ)).neg
  convert! h1.mul (hasDerivAt_cmp τ) using 1
  ring

lemma exp_two_mul' (τ : ℝ) : Real.exp (2 * τ) = Real.exp τ ^ 2 := by
  rw [← Real.exp_nat_mul]; norm_num

/-- Decay up to a zero. -/
lemma Sol.decay_aux {s T n : ℝ} (hs : 0 < s) (hT : 2 * s + 1 ≤ Real.exp T) {y y' : ℝ → ℝ}
    (h : Sol s y y') (hTn : T ≤ n) (hn : y n = 0) : ∀ τ ∈ Icc T n,
    |y τ| ≤ |y T| * Real.exp (3 / 4 * Real.exp T) * Real.exp (-(3 / 4 * Real.exp τ)) := by
  set D := |y T| * Real.exp (3 / 4 * Real.exp T) with hD
  have hD0 : 0 ≤ D := by positivity
  have hDT : D * Real.exp (-(3 / 4 * Real.exp T)) = |y T| := by
    rw [hD, mul_assoc, ← Real.exp_add]; simp
  have hE : ∀ x ∈ Icc T n, 2 * s + 1 ≤ Real.exp x := fun x hx =>
    hT.trans (Real.exp_le_exp.mpr hx.1)
  have hq : ∀ x ∈ Icc T n, 0 < Real.exp (2 * x) - s ^ 2 := by
    intro x hx
    have := hE x hx
    rw [exp_two_mul']
    nlinarith
  have hcmp : ∀ x ∈ Icc T n, (9 / 16 * Real.exp x ^ 2 - 3 / 4 * Real.exp x) ≤
      Real.exp (2 * x) - s ^ 2 := by
    intro x hx
    have := hE x hx
    rw [exp_two_mul']
    nlinarith
  have key : ∀ σ : ℝ, σ = 1 ∨ σ = -1 → ∀ τ ∈ Icc T n,
      0 ≤ D * Real.exp (-(3 / 4 * Real.exp τ)) + σ * y τ := by
    intro σ hσ
    refine nonneg_of_supersol (q := fun x => Real.exp (2 * x) - s ^ 2) hTn
      (fun x => ((hasDerivAt_cmp x).const_mul D).add ((h.d1 x).const_mul σ))
      (fun x => ((hasDerivAt_cmp' x).const_mul D).add ((h.d2 x).const_mul σ)) hq ?_ ?_ ?_
    · intro x hx
      have h1 := hcmp x hx
      have h2 : 0 ≤ D * Real.exp (-(3 / 4 * Real.exp x)) := by positivity
      have h3 := mul_le_mul_of_nonneg_right h1 h2
      nlinarith
    · rw [hDT]
      rcases hσ with rfl | rfl
      · linarith [neg_abs_le (y T)]
      · linarith [le_abs_self (y T)]
    · rw [hn]
      have : 0 ≤ D * Real.exp (-(3 / 4 * Real.exp n)) := by positivity
      linarith
  intro τ hτ
  rw [abs_le]
  have h1 := key 1 (Or.inl rfl) τ hτ
  have h2 := key (-1) (Or.inr rfl) τ hτ
  constructor <;> linarith

/-- Bounds with the weight `exp (-exp τ / 2)`. -/
lemma bdd_weight {f : ℝ → ℝ} (hf : Continuous f) {A T B : ℝ} (h1 : ∀ τ ≤ 0, |f τ| ≤ A)
    (h2 : ∀ τ, T ≤ τ → |f τ| ≤ B * Real.exp (-Real.exp τ / 2)) :
    ∃ C, ∀ τ, |f τ| ≤ C * Real.exp (-Real.exp τ / 2) := by
  obtain ⟨M, hM⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := T)).exists_bound_of_continuousOn
    hf.continuousOn
  refine ⟨|B| + (|A| + |M|) * Real.exp (Real.exp T / 2), fun τ => ?_⟩
  have hE : 0 < Real.exp (-Real.exp τ / 2) := Real.exp_pos _
  rcases le_total T τ with hτ | hτ
  · refine (h2 τ hτ).trans ?_
    gcongr
    have := le_abs_self B
    have h3 : 0 ≤ (|A| + |M|) * Real.exp (Real.exp T / 2) := by positivity
    linarith
  · have h3 : |f τ| ≤ |A| + |M| := by
      rcases le_total τ 0 with h0 | h0
      · linarith [h1 τ h0, le_abs_self A, abs_nonneg M]
      · have := hM τ ⟨h0, hτ⟩
        rw [Real.norm_eq_abs] at this
        linarith [le_abs_self M, abs_nonneg A]
    have h4 : 1 ≤ Real.exp (Real.exp T / 2) * Real.exp (-Real.exp τ / 2) := by
      rw [← Real.exp_add]
      apply Real.one_le_exp
      have := Real.exp_le_exp.mpr hτ
      linarith
    calc |f τ| ≤ (|A| + |M|) * 1 := by linarith
      _ ≤ (|A| + |M|) * (Real.exp (Real.exp T / 2) * Real.exp (-Real.exp τ / 2)) := by gcongr
      _ ≤ _ := by
        have := mul_nonneg (abs_nonneg B) hE.le
        nlinarith

/-- Decay of the derivative. -/
lemma Sol.decay_deriv {s T D : ℝ} (hs : 0 < s) (hT : 2 * s + 1 ≤ Real.exp T) {y y' : ℝ → ℝ}
    (h : Sol s y y') (hD : 0 ≤ D)
    (hy : ∀ τ, T ≤ τ → |y τ| ≤ D * Real.exp (-(3 / 4 * Real.exp τ))) :
    ∀ τ, T ≤ τ → |y' τ| ≤ D * (2 + 32 * Real.exp 2) * Real.exp (-Real.exp τ / 2) := by
  intro τ hτ
  obtain ⟨ξ, hξ, h1⟩ := exists_hasDerivAt_eq_slope y y' (show τ < τ + 1 by linarith)
    h.cont.continuousOn (fun x _ => h.d1 x)
  obtain ⟨η, hη, h2⟩ := exists_hasDerivAt_eq_slope y' _ hξ.1
    h.cont'.continuousOn (fun x _ => h.d2 x)
  have hmono : ∀ x, τ ≤ x →
      Real.exp (-(3 / 4 * Real.exp x)) ≤ Real.exp (-(3 / 4 * Real.exp τ)) := by
    intro x hx
    apply Real.exp_le_exp.mpr
    have := Real.exp_le_exp.mpr hx
    linarith
  set g := Real.exp (-(3 / 4 * Real.exp τ)) with hg
  have hg0 : 0 < g := Real.exp_pos _
  have b1 : |y τ| ≤ D * g := hy τ hτ
  have b2 : |y (τ + 1)| ≤ D * g :=
    (hy (τ + 1) (by linarith)).trans (by gcongr; exact hmono _ (by linarith))
  have b3 : |y η| ≤ D * g :=
    (hy η (by linarith [hη.1])).trans (by gcongr; exact hmono _ hη.1.le)
  have hηb : Real.exp (2 * η) ≤ Real.exp 2 * Real.exp τ ^ 2 := by
    rw [← exp_two_mul', ← Real.exp_add]
    apply Real.exp_le_exp.mpr
    linarith [hη.2, hξ.2]
  have hEη : 2 * s + 1 ≤ Real.exp η := hT.trans (Real.exp_le_exp.mpr (by linarith [hη.1]))
  have b4 : |(Real.exp (2 * η) - s ^ 2) * y η| ≤ Real.exp 2 * Real.exp τ ^ 2 * (D * g) := by
    rw [abs_mul]
    have : |Real.exp (2 * η) - s ^ 2| ≤ Real.exp 2 * Real.exp τ ^ 2 := by
      rw [abs_of_nonneg]
      · nlinarith
      · rw [exp_two_mul']; nlinarith
    gcongr
  have hξ1 : 0 < ξ - τ := by linarith [hξ.1]
  have hξ2 : ξ - τ ≤ 1 := by linarith [hξ.2]
  have b5 : |y' ξ - y' τ| ≤ Real.exp 2 * Real.exp τ ^ 2 * (D * g) := by
    have : y' ξ - y' τ = (Real.exp (2 * η) - s ^ 2) * y η * (ξ - τ) := by
      rw [h2]; field_simp
    rw [this, abs_mul, abs_of_pos hξ1]
    calc _ ≤ |(Real.exp (2 * η) - s ^ 2) * y η| * 1 := by gcongr
      _ ≤ _ := by linarith
  have b6 : |y' ξ| ≤ 2 * (D * g) := by
    rw [h1]
    have : (y (τ + 1) - y τ) / (τ + 1 - τ) = y (τ + 1) - y τ := by simp
    rw [this]
    refine (abs_sub _ _).trans ?_
    linarith
  have b7 : |y' τ| ≤ (2 + Real.exp 2 * Real.exp τ ^ 2) * (D * g) := by
    have : |y' τ| ≤ |y' ξ| + |y' ξ - y' τ| := by
      have := abs_sub_abs_le_abs_sub (y' τ) (y' ξ)
      rw [abs_sub_comm] at this
      linarith
    linarith
  have hx : 0 < Real.exp τ := Real.exp_pos τ
  have b8 : (2 + Real.exp 2 * Real.exp τ ^ 2) ≤
      (2 + 32 * Real.exp 2) * Real.exp (Real.exp τ / 4) := by
    have h3 := Real.quadratic_le_exp_of_nonneg (show 0 ≤ Real.exp τ / 4 by positivity)
    have h4 : 0 < Real.exp 2 := Real.exp_pos 2
    have h5 : Real.exp τ ^ 2 ≤ 32 * Real.exp (Real.exp τ / 4) := by nlinarith
    have h6 : 1 ≤ Real.exp (Real.exp τ / 4) := Real.one_le_exp (by positivity)
    nlinarith
  have b9 : Real.exp (Real.exp τ / 4) * g = Real.exp (-Real.exp τ / 2) := by
    rw [hg, ← Real.exp_add]; congr 1; ring
  calc |y' τ| ≤ (2 + Real.exp 2 * Real.exp τ ^ 2) * (D * g) := b7
    _ ≤ (2 + 32 * Real.exp 2) * Real.exp (Real.exp τ / 4) * (D * g) := by gcongr
    _ = D * (2 + 32 * Real.exp 2) * (Real.exp (Real.exp τ / 4) * g) := by ring
    _ = _ := by rw [b9]

lemma exists_angle (u v : ℝ) :
    ∃ θ ∈ Icc 0 Real.pi, Real.cos θ * u + Real.sin θ * v = 0 := by
  have hc : ContinuousOn (fun θ => Real.cos θ * u + Real.sin θ * v) (Icc 0 Real.pi) := by
    fun_prop
  rcases le_total 0 u with h | h
  · have h1 := intermediate_value_Icc' Real.pi_pos.le hc
    have h2 : (0 : ℝ) ∈ Icc (Real.cos Real.pi * u + Real.sin Real.pi * v)
        (Real.cos 0 * u + Real.sin 0 * v) := by
      simp [h]
    obtain ⟨θ, hθ, h3⟩ := h1 h2
    exact ⟨θ, hθ, h3⟩
  · have h1 := intermediate_value_Icc Real.pi_pos.le hc
    have h2 : (0 : ℝ) ∈ Icc (Real.cos 0 * u + Real.sin 0 * v)
        (Real.cos Real.pi * u + Real.sin Real.pi * v) := by
      simp [h]
    obtain ⟨θ, hθ, h3⟩ := h1 h2
    exact ⟨θ, hθ, h3⟩

/-- Existence of a nonzero decaying solution, by compactness. -/
theorem exists_sol_decay {s : ℝ} (hs : 0 < s) : ∃ k k' : ℝ → ℝ, Sol s k k' ∧
    (∃ C, ∀ τ, |k τ| ≤ C * Real.exp (-Real.exp τ / 2) ∧
      |k' τ| ≤ C * Real.exp (-Real.exp τ / 2)) ∧ ∃ τ, k τ ≠ 0 := by
  obtain ⟨y1, y1', y2, y2', h1, h2, hW, -⟩ := exists_fund s
  obtain ⟨T, hT⟩ : ∃ T, 2 * s + 1 ≤ Real.exp T :=
    ⟨Real.log (2 * s + 1), by rw [Real.exp_log (by positivity)]⟩
  choose θ hθ1 hθ2 using fun n : ℕ => exists_angle (y1 n) (y2 n)
  obtain ⟨θ₀, -, φ, hφ, hlim⟩ := isCompact_Icc.tendsto_subseq hθ1
  have hk := h1.lin h2 (Real.cos θ₀) (Real.sin θ₀)
  set k : ℝ → ℝ := fun τ => Real.cos θ₀ * y1 τ + Real.sin θ₀ * y2 τ with hkdef
  set k' : ℝ → ℝ := fun τ => Real.cos θ₀ * y1' τ + Real.sin θ₀ * y2' τ with hkdef'
  have hdec : ∀ τ, T ≤ τ → |k τ| ≤ |k T| * Real.exp (3 / 4 * Real.exp T) *
      Real.exp (-(3 / 4 * Real.exp τ)) := by
    intro τ hτ
    have l0 : ∀ x : ℝ, Tendsto (fun j => |Real.cos (θ (φ j)) * y1 x + Real.sin (θ (φ j)) * y2 x|)
        atTop (𝓝 |k x|) := by
      intro x
      have : Continuous (fun t => |Real.cos t * y1 x + Real.sin t * y2 x|) := by fun_prop
      exact (this.tendsto θ₀).comp hlim
    refine le_of_tendsto_of_tendsto (l0 τ) (((l0 T).mul_const _).mul_const _) ?_
    filter_upwards [eventually_ge_atTop ⌈τ⌉₊] with j hj
    have hj' : τ ≤ (φ j : ℝ) := (Nat.le_ceil τ).trans (by exact_mod_cast hj.trans (hφ.id_le j))
    exact (h1.lin h2 (Real.cos (θ (φ j))) (Real.sin (θ (φ j)))).decay_aux hs hT (hτ.trans hj')
      (hθ2 (φ j)) τ ⟨hτ, hj'⟩
  have hdec' := hk.decay_deriv hs hT (by positivity) hdec
  obtain ⟨M, hM⟩ := hk.bdd_neg hs.ne'
  obtain ⟨C1, hC1⟩ := bdd_weight hk.cont (T := T)
    (B := |k T| * Real.exp (3 / 4 * Real.exp T)) (fun τ hτ => (hM τ hτ).1) (fun τ hτ => by
      refine (hdec τ hτ).trans ?_
      gcongr
      have := Real.exp_pos τ
      linarith)
  obtain ⟨C2, hC2⟩ := bdd_weight hk.cont' (fun τ hτ => (hM τ hτ).2) hdec'
  refine ⟨k, k', hk, ⟨max C1 C2, fun τ => ⟨(hC1 τ).trans ?_, (hC2 τ).trans ?_⟩⟩, ?_⟩
  · gcongr; exact le_max_left _ _
  · gcongr; exact le_max_right _ _
  · by_contra hcon
    push Not at hcon
    have hz : k' 0 = 0 := by
      have e : k = fun _ => 0 := funext hcon
      have := (hk.d1 0).deriv
      rw [e] at this
      simpa using this.symm
    have hz0 : k 0 = 0 := hcon 0
    have hW0 := hW 0
    have e1 : Real.sin θ₀ * s = 0 := by
      rw [← hW0]
      simp only [hkdef] at hz0
      simp only [hkdef'] at hz
      linear_combination y1 0 * hz - y1' 0 * hz0
    have e2 : Real.cos θ₀ * s = 0 := by
      rw [← hW0]
      simp only [hkdef] at hz0
      simp only [hkdef'] at hz
      linear_combination y2' 0 * hz0 - y2 0 * hz
    have e3 := (mul_eq_zero.mp e1).resolve_right hs.ne'
    have e4 := (mul_eq_zero.mp e2).resolve_right hs.ne'
    have := Real.sin_sq_add_cos_sq θ₀
    rw [e3, e4] at this
    norm_num at this

lemma sol_of_isRadialSol {s : ℝ} {k : ℝ → ℝ} (hk : IsRadialSol s k) : Sol s k (deriv k) where
  d1 τ := (hk.smooth.differentiable (by simp) τ).hasDerivAt
  d2 τ := by
    rw [← hk.ode τ]
    have : ContDiff ℝ ∞ (deriv k) := (contDiff_infty_iff_deriv.mp hk.smooth).2
    exact (this.differentiable (by simp) τ).hasDerivAt

/-! ### Integrability -/

lemma cube_mul_exp_le {x : ℝ} (hx : 0 ≤ x) : x ^ 3 * Real.exp (-x / 2) ≤ 48 := by
  have h := Real.pow_div_factorial_le_exp (x / 2) (by positivity) 3
  have h1 : Real.exp (x / 2) * Real.exp (-x / 2) = 1 := by
    rw [← Real.exp_add]; ring_nf; simp
  have h2 : 0 < Real.exp (-x / 2) := Real.exp_pos _
  have h3 : ((3 : ℕ).factorial : ℝ) = 6 := by norm_num [Nat.factorial]
  rw [h3] at h
  have h4 := mul_le_mul_of_nonneg_right h h2.le
  rw [h1] at h4
  nlinarith

lemma integrable_wt :
    Integrable (fun τ : ℝ => Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)) := by
  have hc : Continuous (fun τ : ℝ => Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)) := by
    fun_prop
  rw [← integrableOn_univ, ← Iic_union_Ioi (a := (0 : ℝ))]
  refine IntegrableOn.union ?_ ?_
  · refine Integrable.mono' (integrableOn_exp_mul_Iic (a := 2) (by norm_num) 0)
      hc.aestronglyMeasurable (ae_of_all _ fun τ => ?_)
    rw [Real.norm_of_nonneg (by positivity)]
    refine mul_le_of_le_one_right (Real.exp_pos _).le (Real.exp_le_one_iff.mpr ?_)
    have := Real.exp_pos τ
    linarith
  · refine Integrable.mono' ((integrableOn_exp_mul_Ioi (a := -1) (by norm_num) 0).const_mul 48)
      hc.aestronglyMeasurable (ae_of_all _ fun τ => ?_)
    rw [Real.norm_of_nonneg (by positivity)]
    have h := cube_mul_exp_le (Real.exp_pos τ).le
    have h1 : Real.exp τ * Real.exp (-1 * τ) = 1 := by
      rw [← Real.exp_add]; ring_nf; simp
    have h2 : 0 < Real.exp (-1 * τ) := Real.exp_pos _
    calc Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)
        = (Real.exp τ ^ 3 * Real.exp (-Real.exp τ / 2)) * Real.exp (-1 * τ) := by
          rw [exp_two_mul']
          linear_combination (-(Real.exp τ ^ 2 * Real.exp (-Real.exp τ / 2))) * h1
      _ ≤ 48 * Real.exp (-1 * τ) := by gcongr

lemma integrable_of_bdd_wt {f : ℝ → ℝ} (hf : Continuous f) {C : ℝ}
    (h : ∀ τ, |f τ| ≤ C * (Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2))) : Integrable f :=
  (integrable_wt.const_mul C).mono' hf.aestronglyMeasurable (ae_of_all _ h)

lemma integrable_of_tail {f : ℝ → ℝ} (hf : Continuous f) {τ₀ T C : ℝ} (h0 : ∀ τ ≤ τ₀, f τ = 0)
    (h1 : ∀ τ, T ≤ τ → |f τ| ≤ C * (Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2))) :
    Integrable f := by
  have hU : (univ : Set ℝ) = Iic τ₀ ∪ (Icc τ₀ T ∪ Ici T) := by
    ext x
    simp only [mem_univ, mem_union, mem_Iic, mem_Icc, mem_Ici, true_iff]
    rcases le_total x τ₀ with h | h
    · exact Or.inl h
    · rcases le_total x T with h' | h'
      · exact Or.inr (Or.inl ⟨h, h'⟩)
      · exact Or.inr (Or.inr h')
  rw [← integrableOn_univ, hU]
  refine IntegrableOn.union ?_ (IntegrableOn.union hf.continuousOn.integrableOn_Icc ?_)
  · have hz : IntegrableOn (fun _ : ℝ => (0 : ℝ)) (Iic τ₀) := integrableOn_zero
    exact hz.congr_fun (fun x hx => (h0 x hx).symm) measurableSet_Iic
  · refine Integrable.mono' (integrable_wt.const_mul C).integrableOn hf.aestronglyMeasurable ?_
    exact (ae_restrict_mem measurableSet_Ici).mono fun x hx => h1 x hx

lemma tendsto_wt_atTop : Tendsto (fun τ : ℝ => Real.exp (-Real.exp τ / 2)) atTop (𝓝 0) := by
  refine Real.tendsto_exp_atBot.comp ?_
  exact (tendsto_neg_atTop_atBot.comp Real.tendsto_exp_atTop).atBot_div_const (by norm_num)

/-! ### The inhomogeneous equation -/

/-- Variation of constants, with zero data on the left; the orthogonality to `k` makes the solution
a multiple of `k` on the right. -/
lemma exists_inhom {s : ℝ} (hs : 0 < s) {k k' : ℝ → ℝ} (hk : Sol s k k') (hne : ∃ τ, k τ ≠ 0)
    {F : ℝ → ℝ} (hF : Continuous F) (hFc : HasCompactSupport F) (hFk : ∫ τ, F τ * k τ = 0)
    {τ₀ : ℝ} (hF0 : ∀ τ ≤ τ₀, F τ = 0) :
    ∃ h h' : ℝ → ℝ, (∀ τ, HasDerivAt h (h' τ) τ) ∧
      (∀ τ, HasDerivAt h' ((Real.exp (2 * τ) - s ^ 2) * h τ - F τ) τ) ∧
      (∀ τ ≤ τ₀, h τ = 0 ∧ h' τ = 0) ∧
      ∃ α T, ∀ τ, T ≤ τ → h τ = α * k τ ∧ h' τ = α * k' τ := by
  obtain ⟨y1, y1', y2, y2', h1, h2, hW, -⟩ := exists_fund s
  obtain ⟨a, b, hab⟩ := Sol.repr hs.ne' h1 h2 hW hk
  have hab0 : 0 < a ^ 2 + b ^ 2 := by
    by_contra hcon
    have ha : a = 0 := by nlinarith [sq_nonneg a, sq_nonneg b]
    have hb : b = 0 := by nlinarith [sq_nonneg a, sq_nonneg b]
    obtain ⟨τ, hτ⟩ := hne
    exact hτ (by rw [(hab τ).1, ha, hb]; ring)
  obtain ⟨T, hT⟩ := hFc.isCompact.bddAbove
  have hFT : ∀ τ, T < τ → F τ = 0 := fun τ hτ =>
    image_eq_zero_of_notMem_tsupport fun hmem => absurd (hT hmem) (not_le.mpr hτ)
  have c1 : Continuous (fun x => F x * y1 x) := hF.mul h1.cont
  have c2 : Continuous (fun x => F x * y2 x) := hF.mul h2.cont
  set I1 : ℝ → ℝ := fun τ => ∫ x in τ₀..τ, F x * y1 x with hI1
  set I2 : ℝ → ℝ := fun τ => ∫ x in τ₀..τ, F x * y2 x with hI2
  have d1 : ∀ τ, HasDerivAt I1 (F τ * y1 τ) τ := fun τ =>
    (c1.integral_hasStrictDerivAt τ₀ τ).hasDerivAt
  have d2 : ∀ τ, HasDerivAt I2 (F τ * y2 τ) τ := fun τ =>
    (c2.integral_hasStrictDerivAt τ₀ τ).hasDerivAt
  have z1 : ∀ τ ≤ τ₀, I1 τ = 0 := by
    intro τ hτ
    simp only [hI1]
    rw [intervalIntegral.integral_congr (g := fun _ => 0), intervalIntegral.integral_zero]
    intro x hx
    rw [uIcc_of_ge hτ] at hx
    simp [hF0 x hx.2]
  have z2 : ∀ τ ≤ τ₀, I2 τ = 0 := by
    intro τ hτ
    simp only [hI2]
    rw [intervalIntegral.integral_congr (g := fun _ => 0), intervalIntegral.integral_zero]
    intro x hx
    rw [uIcc_of_ge hτ] at hx
    simp [hF0 x hx.2]
  have w : ∀ (y : ℝ → ℝ) (τ : ℝ), max T τ₀ ≤ τ → ∫ x in τ₀..τ, F x * y x = ∫ x, F x * y x := by
    intro y τ hτ
    apply intervalIntegral.integral_eq_integral_of_support_subset
    intro x hx
    rw [Function.mem_support] at hx
    have hFx : F x ≠ 0 := left_ne_zero_of_mul hx
    constructor
    · by_contra hcon
      exact hFx (hF0 x (not_lt.mp hcon))
    · by_contra hcon
      exact hFx (hFT x (lt_of_le_of_lt ((le_max_left _ _).trans hτ) (not_le.mp hcon)))
  set J1 := ∫ x, F x * y1 x with hJ1
  set J2 := ∫ x, F x * y2 x with hJ2
  have hJ : a * J1 + b * J2 = 0 := by
    have i1 : Integrable (fun x => F x * y1 x) :=
      c1.integrable_of_hasCompactSupport hFc.mul_right
    have i2 : Integrable (fun x => F x * y2 x) :=
      c2.integrable_of_hasCompactSupport hFc.mul_right
    rw [hJ1, hJ2, ← integral_const_mul, ← integral_const_mul,
      ← integral_add (i1.const_mul a) (i2.const_mul b), ← hFk]
    congr 1
    ext x
    rw [(hab x).1]
    ring
  refine ⟨fun τ => (I2 τ * y1 τ - I1 τ * y2 τ) / s, fun τ => (I2 τ * y1' τ - I1 τ * y2' τ) / s,
    fun τ => ?_, fun τ => ?_, fun τ hτ => ?_, (a * J2 - b * J1) / (s * (a ^ 2 + b ^ 2)), max T τ₀,
    fun τ hτ => ?_⟩
  · convert! (((d2 τ).mul (h1.d1 τ)).sub ((d1 τ).mul (h2.d1 τ))).div_const s using 1
    ring
  · convert! (((d2 τ).mul (h1.d2 τ)).sub ((d1 τ).mul (h2.d2 τ))).div_const s using 1
    have := hW τ
    field_simp
    linear_combination (F τ) * this
  · simp [z1 τ hτ, z2 τ hτ]
  · have e1 : I1 τ = J1 := w y1 τ hτ
    have e2 : I2 τ = J2 := w y2 τ hτ
    simp only [e1, e2, (hab τ).1, (hab τ).2]
    have hne' := hab0.ne'
    have hsne := hs.ne'
    constructor
    · field_simp
      linear_combination (b * y1 τ - a * y2 τ) * hJ
    · field_simp
      linear_combination (b * y1' τ - a * y2' τ) * hJ

/-- The pointwise inequality behind the estimates (with `E = exp τ`, `E' = exp (-τ)`): the left side
is dominated by a total derivative plus the weighted square of the right-hand side `F`. -/
lemma pointwise_ineq {s M : ℝ} (hM1 : 1 ≤ M) (hM2 : s ^ 4 + 1 / 4 ≤ 2 * M * s ^ 2)
    (h h' F E E' : ℝ) (hEE : E * E' = 1) :
    1 / 4 * ((E' ^ 2 + E ^ 2) * h ^ 2) + (E' ^ 2 + 1) * h' ^ 2 ≤
      (h' ^ 2 + (E ^ 2 - s ^ 2) * h ^ 2 - F * h +
        M * (2 * E' ^ 2 * (h' ^ 2 + s ^ 2 * h ^ 2) + 2 * (E' ^ 2 * h' * F))) +
      (M + 1 / 2) * (E' ^ 2 * F ^ 2) := by
  have e : (h' ^ 2 + (E ^ 2 - s ^ 2) * h ^ 2 - F * h +
        M * (2 * E' ^ 2 * (h' ^ 2 + s ^ 2 * h ^ 2) + 2 * (E' ^ 2 * h' * F))) +
      (M + 1 / 2) * (E' ^ 2 * F ^ 2) -
      (1 / 4 * ((E' ^ 2 + E ^ 2) * h ^ 2) + (E' ^ 2 + 1) * h' ^ 2) =
      1 / 2 * (E * h - E' * F) ^ 2 + (1 / 2 * E * h - s ^ 2 * E' * h) ^ 2 +
      E' ^ 2 * ((M - 1) * h' ^ 2 + M * (h' + F) ^ 2) +
      (2 * M * s ^ 2 - (s ^ 4 + 1 / 4)) * (E' * h) ^ 2 := by
    linear_combination (h * F + s ^ 2 * h ^ 2) * hEE
  have h1 : 0 ≤ (M - 1) * h' ^ 2 := mul_nonneg (by linarith) (sq_nonneg _)
  have h2 : 0 ≤ M * (h' + F) ^ 2 := mul_nonneg (by linarith) (sq_nonneg _)
  have h3 : 0 ≤ (2 * M * s ^ 2 - (s ^ 4 + 1 / 4)) * (E' * h) ^ 2 :=
    mul_nonneg (by linarith) (sq_nonneg _)
  have h4 : 0 ≤ E' ^ 2 * ((M - 1) * h' ^ 2 + M * (h' + F) ^ 2) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have h5 := sq_nonneg (E * h - E' * F)
  have h6 := sq_nonneg (1 / 2 * E * h - s ^ 2 * E' * h)
  linarith

lemma exp_neg_two_mul' (τ : ℝ) : Real.exp (-(2 * τ)) = Real.exp (-τ) ^ 2 := by
  rw [← exp_two_mul']; congr 1; ring

lemma tendsto_exp_neg_two_atTop : Tendsto (fun τ : ℝ => Real.exp (-(2 * τ))) atTop (𝓝 0) :=
  Real.tendsto_exp_atBot.comp
    (tendsto_neg_atTop_atBot.comp (tendsto_id.const_mul_atTop (by norm_num : (0 : ℝ) < 2)))

end RadialODE

/-! ### The main statements -/

theorem exists_isRadialSol {s : ℝ} (hs : 0 < s) : ∃ k, IsRadialSol s k := by
  obtain ⟨k, k', hk, ⟨C, hC⟩, hne⟩ := RadialODE.exists_sol_decay hs
  have e1 : deriv k = k' := funext fun τ => (hk.d1 τ).deriv
  exact ⟨k, hk.contDiff, fun τ => by rw [e1, (hk.d2 τ).deriv], ⟨C, by rw [e1]; exact hC⟩, hne⟩

/-- Quasi-periodicity at `-∞`. -/
theorem IsRadialSol.shift {s : ℝ} (hs : 0 < s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ C, ∀ τ ≤ 0, |k τ + k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ) ∧
      |deriv k τ + deriv k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ) := by
  obtain ⟨a, b, C, hC, H, -⟩ := (RadialODE.sol_of_isRadialSol hk).asymp hs.ne'
  refine ⟨2 * C, fun τ hτ => ?_⟩
  have hp : 0 < Real.pi / s := div_pos Real.pi_pos hs
  obtain ⟨g1, g2⟩ := H τ hτ
  obtain ⟨g3, g4⟩ := H (τ - Real.pi / s) (by linarith)
  have hE : C * Real.exp (2 * (τ - Real.pi / s)) ≤ C * Real.exp (2 * τ) := by
    gcongr
    linarith
  have e0 : s * (τ - Real.pi / s) = s * τ - Real.pi := by field_simp
  have e1 : Real.cos (s * (τ - Real.pi / s)) = - Real.cos (s * τ) := by
    rw [e0, Real.cos_sub_pi]
  have e2 : Real.sin (s * (τ - Real.pi / s)) = - Real.sin (s * τ) := by
    rw [e0, Real.sin_sub_pi]
  rw [e1, e2] at g3 g4
  rw [abs_le] at g1 g2 g3 g4 ⊢
  rw [abs_le]
  constructor <;> constructor <;> linarith [g1.1, g1.2, g2.1, g2.2, g3.1, g3.2, g4.1, g4.2]

/-- The Wronskian integral. -/
theorem IsRadialSol.wronskian {s : ℝ} (hs : 0 < s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ B, 0 < B ∧ ∀ u : ℝ, (1 - Real.exp (-(2 * u))) *
      ∫ τ, k τ * k (τ - u) * Real.exp (2 * τ) = B * Real.sin (s * u) := by
  have hS := RadialODE.sol_of_isRadialSol hk
  obtain ⟨a, b, C, hC, H, hz⟩ := hS.asymp hs.ne'
  obtain ⟨D, hD⟩ := hk.decay
  have hD0 : 0 ≤ D := by
    have h1 := (abs_nonneg _).trans (hD 0).1
    exact nonneg_of_mul_nonneg_left h1 (Real.exp_pos _)
  have hwt1 : ∀ τ : ℝ, Real.exp (-Real.exp τ / 2) ≤ 1 := fun τ =>
    Real.exp_le_one_iff.mpr (by have := Real.exp_pos τ; linarith)
  have hab : 0 < a ^ 2 + b ^ 2 := by
    by_contra hcon
    have ha : a = 0 := by nlinarith [sq_nonneg a, sq_nonneg b]
    have hb : b = 0 := by nlinarith [sq_nonneg a, sq_nonneg b]
    obtain ⟨τ, hτ⟩ := hk.nonzero
    exact hτ (hz ha hb τ)
  refine ⟨s * (a ^ 2 + b ^ 2), by positivity, fun u => ?_⟩
  have hkc : Continuous k := hS.cont
  have hkc' : Continuous (deriv k) := hS.cont'
  have hd : ∀ τ, HasDerivAt (fun τ => deriv k τ * k (τ - u) - k τ * deriv k (τ - u))
      ((1 - Real.exp (-(2 * u))) * (k τ * k (τ - u) * Real.exp (2 * τ))) τ := by
    intro τ
    have h1 := hS.d1 τ
    have h2 := hS.d2 τ
    have h3 : HasDerivAt (fun τ => k (τ - u)) (deriv k (τ - u)) τ :=
      (hS.d1 (τ - u)).comp_sub_const τ u
    have h4 := (hS.d2 (τ - u)).comp_sub_const τ u
    convert! (h2.mul h3).sub (h1.mul h4) using 1
    have : Real.exp (2 * (τ - u)) = Real.exp (2 * τ) * Real.exp (-(2 * u)) := by
      rw [← Real.exp_add]; ring_nf
    rw [this]; ring
  have hint : Integrable (fun τ => k τ * k (τ - u) * Real.exp (2 * τ)) := by
    refine RadialODE.integrable_of_bdd_wt (C := D * D) (by fun_prop) fun τ => ?_
    rw [abs_mul, abs_mul, abs_of_pos (Real.exp_pos (2 * τ))]
    have h1 := (hD τ).1
    have h2 : |k (τ - u)| ≤ D * 1 := (hD (τ - u)).1.trans (by gcongr; exact hwt1 _)
    calc |k τ| * |k (τ - u)| * Real.exp (2 * τ)
        ≤ (D * Real.exp (-Real.exp τ / 2)) * (D * 1) * Real.exp (2 * τ) := by gcongr
      _ = _ := by ring
  have htop : Tendsto (fun τ => deriv k τ * k (τ - u) - k τ * deriv k (τ - u)) atTop (𝓝 0) := by
    have h0 : Tendsto (fun τ : ℝ => (2 * D * D) * Real.exp (-Real.exp τ / 2)) atTop (𝓝 0) := by
      simpa using RadialODE.tendsto_wt_atTop.const_mul (2 * D * D)
    refine squeeze_zero_norm (fun τ => ?_) h0
    have h1 := (hD τ).1
    have h1' := (hD τ).2
    have h2 : |k (τ - u)| ≤ D * 1 := (hD (τ - u)).1.trans (by gcongr; exact hwt1 _)
    have h2' : |deriv k (τ - u)| ≤ D * 1 := (hD (τ - u)).2.trans (by gcongr; exact hwt1 _)
    rw [Real.norm_eq_abs]
    calc |deriv k τ * k (τ - u) - k τ * deriv k (τ - u)|
        ≤ |deriv k τ| * |k (τ - u)| + |k τ| * |deriv k (τ - u)| := by
          refine (abs_sub _ _).trans ?_
          rw [abs_mul, abs_mul]
      _ ≤ (D * Real.exp (-Real.exp τ / 2)) * (D * 1) +
          (D * Real.exp (-Real.exp τ / 2)) * (D * 1) := by gcongr
      _ = _ := by ring
  have hsub : Tendsto (fun τ : ℝ => τ - u) atBot atBot :=
    tendsto_atBot_add_const_right _ (-u) tendsto_id
  have t1 : Tendsto (fun τ => k τ - (a * Real.cos (s * τ) + b * Real.sin (s * τ))) atBot (𝓝 0) :=
    RadialODE.tendsto_of_le_exp fun τ hτ => (H τ hτ).1
  have t2 : Tendsto (fun τ => deriv k τ - ((s * b) * Real.cos (s * τ) +
      (-(s * a)) * Real.sin (s * τ))) atBot (𝓝 0) :=
    RadialODE.tendsto_of_le_exp fun τ hτ => (H τ hτ).2
  have t3 := RadialODE.tendsto_mul_sub t2 (t1.comp hsub)
    (fun τ => RadialODE.abs_cos_sin_le _ _ _) (fun τ => RadialODE.abs_cos_sin_le _ _ _)
  have t4 := RadialODE.tendsto_mul_sub t1 (t2.comp hsub)
    (fun τ => RadialODE.abs_cos_sin_le _ _ _) (fun τ => RadialODE.abs_cos_sin_le _ _ _)
  have hbot : Tendsto (fun τ => deriv k τ * k (τ - u) - k τ * deriv k (τ - u)) atBot
      (𝓝 (-(s * (a ^ 2 + b ^ 2) * Real.sin (s * u)))) := by
    have t5 := (t3.sub t4).add_const (-(s * (a ^ 2 + b ^ 2) * Real.sin (s * u)))
    simp only [sub_zero, zero_add] at t5
    refine t5.congr fun τ => ?_
    have e1 : s * u = s * τ - s * (τ - u) := by ring
    rw [e1, Real.sin_sub]
    ring
  have key := integral_of_hasDerivAt_of_tendsto hd (hint.const_mul _) hbot htop
  rw [integral_const_mul] at key
  rw [key]
  ring

/-- Solvability of the inhomogeneous equation with scale-invariant bounds. -/
theorem IsRadialSol.green {s : ℝ} (hs : 0 < s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ C, 0 < C ∧ ∀ (F : ℝ → ℝ), ContDiff ℝ ∞ F → HasCompactSupport F → ∫ τ, F τ * k τ = 0 →
      ∀ τ₀, (∀ τ ≤ τ₀, F τ = 0) →
      ∃ h : ℝ → ℝ, ContDiff ℝ ∞ h ∧
        (∀ τ, -deriv (deriv h) τ - s ^ 2 * h τ + Real.exp (2 * τ) * h τ = F τ) ∧
        (∀ τ ≤ τ₀, h τ = 0) ∧
        Integrable (fun τ => (Real.exp (-(2 * τ)) + Real.exp (2 * τ)) * h τ ^ 2) ∧
        Integrable (fun τ => (Real.exp (-(2 * τ)) + 1) * deriv h τ ^ 2) ∧
        ∫ τ, (Real.exp (-(2 * τ)) + Real.exp (2 * τ)) * h τ ^ 2
          ≤ C * ∫ τ, Real.exp (-(2 * τ)) * F τ ^ 2 ∧
        ∫ τ, (Real.exp (-(2 * τ)) + 1) * deriv h τ ^ 2
          ≤ C * ∫ τ, Real.exp (-(2 * τ)) * F τ ^ 2 := by
  obtain ⟨M, hM1, hM2⟩ : ∃ M : ℝ, 1 ≤ M ∧ s ^ 4 + 1 / 4 ≤ 2 * M * s ^ 2 := by
    refine ⟨1 + s ^ 2 / 2 + 1 / (8 * s ^ 2), ?_, ?_⟩
    · have : 0 ≤ s ^ 2 / 2 + 1 / (8 * s ^ 2) := by positivity
      linarith
    · have e : 2 * (1 + s ^ 2 / 2 + 1 / (8 * s ^ 2)) * s ^ 2 = 2 * s ^ 2 + s ^ 4 + 1 / 4 := by
        field_simp
        ring
      rw [e]
      nlinarith [sq_nonneg s]
  refine ⟨4 * M + 2, by linarith, fun F hF hFc hFk τ₀ hF0 => ?_⟩
  have hS := RadialODE.sol_of_isRadialSol hk
  obtain ⟨h, h', d1, d2, hz, α, T₁, hT₁⟩ :=
    RadialODE.exists_inhom hs hS hk.nonzero hF.continuous hFc hFk hF0
  have e1 : deriv h = h' := funext fun τ => (d1 τ).deriv
  have hc : Continuous h := continuous_iff_continuousAt.mpr fun τ => (d1 τ).continuousAt
  have hc' : Continuous h' := continuous_iff_continuousAt.mpr fun τ => (d2 τ).continuousAt
  have hFcont := hF.continuous
  obtain ⟨D, hD⟩ := hk.decay
  -- decay of `h`
  have hb : ∀ τ, T₁ ≤ τ → |h τ| ≤ (|α| * D) * Real.exp (-Real.exp τ / 2) ∧
      |h' τ| ≤ (|α| * D) * Real.exp (-Real.exp τ / 2) := by
    intro τ hτ
    obtain ⟨g1, g2⟩ := hT₁ τ hτ
    rw [g1, g2, abs_mul, abs_mul, mul_assoc]
    exact ⟨by gcongr; exact (hD τ).1, by gcongr; exact (hD τ).2⟩
  have hlim : ∀ g : ℝ → ℝ, (∀ τ, T₁ ≤ τ → |g τ| ≤ (|α| * D) * Real.exp (-Real.exp τ / 2)) →
      Tendsto g atTop (𝓝 0) := by
    intro g hg
    have h0 : Tendsto (fun τ : ℝ => (|α| * D) * Real.exp (-Real.exp τ / 2)) atTop (𝓝 0) := by
      simpa using RadialODE.tendsto_wt_atTop.const_mul (|α| * D)
    refine squeeze_zero_norm' ?_ h0
    filter_upwards [eventually_ge_atTop T₁] with τ hτ
    exact hg τ hτ
  -- integrability
  have int_sq : ∀ g : ℝ → ℝ, Continuous g → (∀ τ ≤ τ₀, g τ = 0) →
      (∀ τ, T₁ ≤ τ → |g τ| ≤ (|α| * D) * Real.exp (-Real.exp τ / 2)) →
      ∀ ρ : ℝ → ℝ, Continuous ρ → (∀ τ, 0 ≤ τ → |ρ τ| ≤ Real.exp (2 * τ)) →
      Integrable (fun τ => ρ τ * g τ ^ 2) := by
    intro g hg hg0 hgT ρ hρ hρ1
    refine RadialODE.integrable_of_tail (τ₀ := τ₀) (T := max T₁ 0) (C := (|α| * D) ^ 2)
      (by fun_prop) (fun τ hτ => by simp [hg0 τ hτ]) (fun τ hτ => ?_)
    have h1 := hgT τ ((le_max_left _ _).trans hτ)
    have h2 := hρ1 τ ((le_max_right _ _).trans hτ)
    have hw0 : 0 < Real.exp (-Real.exp τ / 2) := Real.exp_pos _
    have hw1 : Real.exp (-Real.exp τ / 2) ≤ 1 :=
      Real.exp_le_one_iff.mpr (by have := Real.exp_pos τ; linarith)
    rw [abs_mul, abs_pow]
    calc |ρ τ| * |g τ| ^ 2
        ≤ Real.exp (2 * τ) * ((|α| * D) * Real.exp (-Real.exp τ / 2)) ^ 2 := by gcongr
      _ = (|α| * D) ^ 2 * (Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)) *
          Real.exp (-Real.exp τ / 2) := by ring
      _ ≤ (|α| * D) ^ 2 * (Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)) * 1 := by gcongr
      _ = _ := by ring
  have ih := int_sq h hc (fun τ hτ => (hz τ hτ).1) (fun τ hτ => (hb τ hτ).1)
  have ih' := int_sq h' hc' (fun τ hτ => (hz τ hτ).2) (fun τ hτ => (hb τ hτ).2)
  have ρ1 : ∀ τ : ℝ, 0 ≤ τ → |(1 : ℝ)| ≤ Real.exp (2 * τ) := fun τ hτ => by
    rw [abs_one]; exact Real.one_le_exp (by linarith)
  have ρ2 : ∀ τ : ℝ, 0 ≤ τ → |Real.exp (-(2 * τ))| ≤ Real.exp (2 * τ) := fun τ hτ => by
    rw [abs_of_pos (Real.exp_pos _)]; exact Real.exp_le_exp.mpr (by linarith)
  have ρ3 : ∀ τ : ℝ, 0 ≤ τ → |Real.exp (2 * τ)| ≤ Real.exp (2 * τ) := fun τ _ => by
    rw [abs_of_pos (Real.exp_pos _)]
  have i1 := ih (fun _ => 1) continuous_const ρ1
  have i2 := ih (fun τ => Real.exp (-(2 * τ))) (by fun_prop) ρ2
  have i3 := ih (fun τ => Real.exp (2 * τ)) (by fun_prop) ρ3
  have i1' := ih' (fun _ => 1) continuous_const ρ1
  have i2' := ih' (fun τ => Real.exp (-(2 * τ))) (by fun_prop) ρ2
  have iF : Integrable (fun τ => Real.exp (-(2 * τ)) * F τ ^ 2) := by
    refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
    refine hFc.mono fun τ hτ => ?_
    rw [Function.mem_support] at hτ ⊢
    intro h0
    exact hτ (by rw [h0]; ring)
  have iFh : Integrable (fun τ => F τ * h τ) :=
    (hFcont.mul hc).integrable_of_hasCompactSupport hFc.mul_right
  have iFh' : Integrable (fun τ => Real.exp (-(2 * τ)) * h' τ * F τ) :=
    Continuous.integrable_of_hasCompactSupport (by fun_prop) hFc.mul_left
  have iA : Integrable (fun τ => (Real.exp (-(2 * τ)) + Real.exp (2 * τ)) * h τ ^ 2) :=
    (i2.add i3).congr (ae_of_all _ fun τ => by simp only [Pi.add_apply]; ring)
  have iB : Integrable (fun τ => (Real.exp (-(2 * τ)) + 1) * h' τ ^ 2) :=
    (i2'.add i1').congr (ae_of_all _ fun τ => by simp only [Pi.add_apply]; ring)
  -- the total derivative
  set Φ : ℝ → ℝ := fun τ => h τ * h' τ +
    M * (h τ ^ 2 - Real.exp (-(2 * τ)) * (h' τ ^ 2 + s ^ 2 * h τ ^ 2)) with hΦ
  set Φ' : ℝ → ℝ := fun τ => h' τ ^ 2 + (Real.exp (2 * τ) - s ^ 2) * h τ ^ 2 - F τ * h τ +
    M * (2 * Real.exp (-(2 * τ)) * (h' τ ^ 2 + s ^ 2 * h τ ^ 2) +
      2 * (Real.exp (-(2 * τ)) * h' τ * F τ)) with hΦ'
  have hd : ∀ τ, HasDerivAt Φ (Φ' τ) τ := by
    intro τ
    have g1 := d1 τ
    have g2 := d2 τ
    have g3 : HasDerivAt (fun τ : ℝ => Real.exp (-(2 * τ))) (-2 * Real.exp (-(2 * τ))) τ := by
      have g0 : HasDerivAt (fun τ : ℝ => 2 * τ) 2 τ := by
        simpa using (hasDerivAt_id τ).const_mul (2 : ℝ)
      have : HasDerivAt (fun τ : ℝ => -(2 * τ)) (-2) τ := g0.neg
      convert! this.exp using 1
      ring
    have e : Real.exp (-(2 * τ)) * Real.exp (2 * τ) = 1 := by
      rw [← Real.exp_add]; simp
    convert! (g1.mul g2).add (((g1.pow 2).sub (g3.mul ((g2.pow 2).add
      ((g1.pow 2).const_mul (s ^ 2))))).const_mul M) using 1
    simp only [hΦ', Pi.pow_apply, Pi.add_apply]
    push_cast
    linear_combination (2 * M * h τ * h' τ) * e
  have iΦ' : Integrable Φ' := by
    have := ((((i1'.add i3).sub (i1.const_mul (s ^ 2))).sub iFh).add
      (((i2'.const_mul (2 * M)).add (i2.const_mul (2 * M * s ^ 2))).add (iFh'.const_mul (2 * M))))
    refine this.congr (ae_of_all _ fun τ => ?_)
    simp only [hΦ', Pi.add_apply, Pi.sub_apply]
    ring
  have hbot : Tendsto Φ atBot (𝓝 0) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_le_atBot τ₀] with τ hτ
    simp [hΦ, (hz τ hτ).1, (hz τ hτ).2]
  have htop : Tendsto Φ atTop (𝓝 0) := by
    have l1 := hlim h fun τ hτ => (hb τ hτ).1
    have l2 := hlim h' fun τ hτ => (hb τ hτ).2
    have := (l1.mul l2).add (((l1.pow 2).sub (RadialODE.tendsto_exp_neg_two_atTop.mul
      ((l2.pow 2).add ((l1.pow 2).const_mul (s ^ 2))))).const_mul M)
    simpa using this
  have hint0 : ∫ τ, Φ' τ = 0 := by
    rw [integral_of_hasDerivAt_of_tendsto hd iΦ' hbot htop]; simp
  have hpt : ∀ τ, 1 / 4 * ((Real.exp (-(2 * τ)) + Real.exp (2 * τ)) * h τ ^ 2) +
      (Real.exp (-(2 * τ)) + 1) * h' τ ^ 2 ≤
      Φ' τ + (M + 1 / 2) * (Real.exp (-(2 * τ)) * F τ ^ 2) := by
    intro τ
    have := RadialODE.pointwise_ineq hM1 hM2 (h τ) (h' τ) (F τ) (Real.exp τ) (Real.exp (-τ))
      (by rw [← Real.exp_add]; simp)
    rw [← RadialODE.exp_neg_two_mul', ← RadialODE.exp_two_mul'] at this
    exact this
  have hmain := integral_mono ((iA.const_mul (1 / 4)).add iB)
    (iΦ'.add (iF.const_mul (M + 1 / 2))) hpt
  have hA0 : 0 ≤ ∫ τ, (Real.exp (-(2 * τ)) + Real.exp (2 * τ)) * h τ ^ 2 :=
    integral_nonneg fun τ => by positivity
  have hB0 : 0 ≤ ∫ τ, (Real.exp (-(2 * τ)) + 1) * h' τ ^ 2 :=
    integral_nonneg fun τ => by positivity
  have hN0 : 0 ≤ ∫ τ, Real.exp (-(2 * τ)) * F τ ^ 2 :=
    integral_nonneg fun τ => by positivity
  simp only [Pi.add_apply] at hmain
  rw [integral_add (iA.const_mul (1 / 4)) iB, integral_add iΦ' (iF.const_mul (M + 1 / 2)),
    integral_const_mul, integral_const_mul, hint0, zero_add] at hmain
  refine ⟨h, RadialODE.contDiff_of_inhom hF d1 d2, fun τ => ?_, fun τ hτ => (hz τ hτ).1,
    iA, ?_, ?_, ?_⟩
  · rw [e1, (d2 τ).deriv]; ring
  · rw [e1]; exact iB
  · nlinarith
  · rw [e1]
    nlinarith

end Efimov

end


section

/-! The energy and the `L²` pairing on `D6` as bilinear forms, and approximate eigenfunctions. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

variable {V : Space → ℝ}

namespace Forms

theorem mem_smooth {ψ : E6 → ℝ} (h : ψ ∈ D6) : ContDiff ℝ ∞ ψ := h.1

theorem mem_compact {ψ : E6 → ℝ} (h : ψ ∈ D6) : HasCompactSupport ψ := h.2.1

theorem mem_inv {ψ : E6 → ℝ} (h : ψ ∈ D6) : Inv6 ψ := h.2.2

theorem mem_diff {ψ : E6 → ℝ} (h : ψ ∈ D6) : Differentiable ℝ ψ :=
  (mem_smooth h).differentiable (by simp)

theorem grad_add {ψ χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : χ ∈ D6) (z : E6) :
    ∇ (ψ + χ) z = ∇ ψ z + ∇ χ z := by
  unfold gradient
  rw [fderiv_add (mem_diff h1 z) (mem_diff h2 z), map_add]

theorem grad_smul {ψ : E6 → ℝ} (h1 : ψ ∈ D6) (c : ℝ) (z : E6) :
    ∇ (c • ψ) z = c • ∇ ψ z := by
  unfold gradient
  rw [fderiv_const_smul (mem_diff h1 z) c]
  simp

theorem grad_cont {ψ : E6 → ℝ} (h : ψ ∈ D6) : Continuous (∇ ψ) :=
  grad_continuous ((mem_smooth h).of_le (by exact_mod_cast le_top))

theorem int_grad {ψ χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : χ ∈ D6) :
    Integrable fun z => ⟪∇ ψ z, ∇ χ z⟫_ℝ :=
  ((grad_cont h1).inner (grad_cont h2)).integrable_of_hasCompactSupport (by
    refine (grad_compact (mem_compact h2)).mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz])

theorem int_mul {ψ χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : χ ∈ D6) :
    Integrable fun z => ψ z * χ z :=
  ((mem_smooth h1).continuous.mul (mem_smooth h2).continuous).integrable_of_hasCompactSupport
    (mem_compact h2).mul_left

theorem int_pot (hV : Continuous V) {ψ χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : χ ∈ D6) :
    Integrable fun z => pot6 V z * ψ z * χ z :=
  (((pot6_continuous hV).mul (mem_smooth h1).continuous).mul
    (mem_smooth h2).continuous).integrable_of_hasCompactSupport (mem_compact h2).mul_left

theorem int_en (hV : Continuous V) {ψ χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : χ ∈ D6) :
    Integrable fun z => (⟪∇ ψ z, ∇ χ z⟫_ℝ + pot6 V z * ψ z * χ z) :=
  (int_grad h1 h2).add (int_pot hV h1 h2)

theorem en6_comm (ψ χ : E6 → ℝ) : en6 V ψ χ = en6 V χ ψ := by
  unfold en6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only
  rw [real_inner_comm]; ring

theorem ip6_comm (ψ χ : E6 → ℝ) : ip6 ψ χ = ip6 χ ψ := by
  unfold ip6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only
  ring

theorem en6_add_left (hV : Continuous V) {ψ ψ' χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : ψ' ∈ D6)
    (h3 : χ ∈ D6) : en6 V (ψ + ψ') χ = en6 V ψ χ + en6 V ψ' χ := by
  unfold en6
  rw [← integral_add (int_en hV h1 h3) (int_en hV h2 h3)]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [grad_add h1 h2, inner_add_left, Pi.add_apply]
  ring

theorem en6_smul_left {ψ : E6 → ℝ} (h1 : ψ ∈ D6) (c : ℝ) (χ : E6 → ℝ) :
    en6 V (c • ψ) χ = c * en6 V ψ χ := by
  unfold en6
  rw [← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [grad_smul h1, real_inner_smul_left, Pi.smul_apply, smul_eq_mul]
  ring

theorem ip6_add_left {ψ ψ' χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : ψ' ∈ D6)
    (h3 : χ ∈ D6) : ip6 (ψ + ψ') χ = ip6 ψ χ + ip6 ψ' χ := by
  unfold ip6
  rw [← integral_add (int_mul h1 h3) (int_mul h2 h3)]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [Pi.add_apply]
  ring

theorem ip6_smul_left (ψ : E6 → ℝ) (c : ℝ) (χ : E6 → ℝ) :
    ip6 (c • ψ) χ = c * ip6 ψ χ := by
  unfold ip6
  rw [← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only [Pi.smul_apply, smul_eq_mul]
  ring

theorem en6_add_right (hV : Continuous V) {ψ ψ' χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : ψ' ∈ D6)
    (h3 : χ ∈ D6) : en6 V χ (ψ + ψ') = en6 V χ ψ + en6 V χ ψ' := by
  rw [en6_comm, en6_add_left hV h1 h2 h3, en6_comm ψ, en6_comm ψ']

theorem en6_smul_right {ψ : E6 → ℝ} (h1 : ψ ∈ D6) (c : ℝ) (χ : E6 → ℝ) :
    en6 V χ (c • ψ) = c * en6 V χ ψ := by
  rw [en6_comm, en6_smul_left h1, en6_comm ψ]

theorem ip6_add_right {ψ ψ' χ : E6 → ℝ} (h1 : ψ ∈ D6) (h2 : ψ' ∈ D6)
    (h3 : χ ∈ D6) : ip6 χ (ψ + ψ') = ip6 χ ψ + ip6 χ ψ' := by
  rw [ip6_comm, ip6_add_left h1 h2 h3, ip6_comm ψ, ip6_comm ψ']

theorem ip6_smul_right (ψ : E6 → ℝ) (c : ℝ) (χ : E6 → ℝ) :
    ip6 χ (c • ψ) = c * ip6 χ ψ := by
  rw [ip6_comm, ip6_smul_left, ip6_comm ψ]

end Forms

/-- The energy form on `D6`. -/
noncomputable def bF (hV : Continuous V) : LinearMap.BilinForm ℝ D6 :=
  LinearMap.mk₂ ℝ (fun ψ χ : D6 => en6 V ψ χ)
    (fun ψ ψ' χ => Forms.en6_add_left hV ψ.2 ψ'.2 χ.2)
    (fun c ψ χ => Forms.en6_smul_left ψ.2 c χ)
    (fun χ ψ ψ' => Forms.en6_add_right hV ψ.2 ψ'.2 χ.2)
    (fun c χ ψ => Forms.en6_smul_right ψ.2 c χ)

/-- The `L²` form on `D6`. -/
noncomputable def sF : LinearMap.BilinForm ℝ D6 :=
  LinearMap.mk₂ ℝ (fun ψ χ : D6 => ip6 ψ χ)
    (fun ψ ψ' χ => Forms.ip6_add_left ψ.2 ψ'.2 χ.2)
    (fun c ψ χ => Forms.ip6_smul_left ψ c χ)
    (fun χ ψ ψ' => Forms.ip6_add_right ψ.2 ψ'.2 χ.2)
    (fun c χ ψ => Forms.ip6_smul_right ψ c χ)

theorem bF_apply (hV : Continuous V) (ψ χ : D6) : bF hV ψ χ = en6 V ψ χ := rfl

theorem sF_apply (ψ χ : D6) : sF ψ χ = ip6 ψ χ := rfl

theorem lev6_eq_absLevel (hV : Continuous V) (n : ℕ) : lev6 V n = MinMax.absLevel (bF hV) sF n := by
  unfold lev6 MinMax.absLevel
  congr 1
  ext E
  constructor
  · rintro ⟨S, hS, hd, h⟩
    refine ⟨S.comap D6.subtype, ?_, fun x hx => h x hx⟩
    rw [(Submodule.comapSubtypeEquivOfLe hS).finrank_eq, hd]
  · rintro ⟨S, hd, h⟩
    refine ⟨S.map D6.subtype, Submodule.map_subtype_le D6 S, ?_, ?_⟩
    · rw [← (Submodule.equivMapOfInjective D6.subtype D6.injective_subtype S).finrank_eq, hd]
    · rintro _ ⟨x, hx, rfl⟩
      exact h x hx

theorem ip6_self_pos {ψ : E6 → ℝ} (h : ψ ∈ D6) (h0 : ψ ≠ 0) : 0 < ip6 ψ ψ := by
  unfold ip6
  obtain ⟨x, hx⟩ := Function.ne_iff.1 h0
  exact ((Forms.mem_smooth h).continuous.mul (Forms.mem_smooth h).continuous).integral_pos_of_hasCompactSupport_nonneg_nonzero
    (Forms.mem_compact h).mul_left (fun z => mul_self_nonneg _) (x := x) (by simpa using hx)

theorem en6_lower {M : ℝ} (hV : Continuous V) (hM : ∀ x, -M ≤ 3 * V x) {ψ : E6 → ℝ} (h : ψ ∈ D6) :
    ∫ z, ‖∇ ψ z‖ ^ 2 ≤ en6 V ψ ψ + M * ip6 ψ ψ := by
  unfold en6 ip6
  have h1 := Forms.int_en hV h h
  have h2 := (Forms.int_mul h h).const_mul M
  rw [← integral_const_mul, ← integral_add h1 h2]
  have h3 : Integrable fun z => ‖∇ ψ z‖ ^ 2 := by
    refine (Forms.int_grad h h).congr (Eventually.of_forall fun z => ?_)
    simp only [real_inner_self_eq_norm_sq]
  refine integral_mono h3 (h1.add h2) fun z => ?_
  simp only [real_inner_self_eq_norm_sq]
  have hp : -M ≤ pot6 V z := by
    unfold pot6
    linarith [hM z.fst, hM (ex6 z).fst, hM (ex6 (flip6 z)).fst]
  nlinarith [mul_nonneg (by linarith : 0 ≤ pot6 V z + M) (mul_self_nonneg (ψ z))]

end Efimov

end


section

/-! Toolbox: closure properties of `D6`, radial integrals against `Ψ²` in the variable `t = log ‖z‖`,
and the energy form tested against `Ψ · h(log ‖z‖)`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

variable {V : Space → ℝ} {s : ℝ}

theorem D6_mul {ψ w : E6 → ℝ} (h : ψ ∈ D6) (hw : ContDiff ℝ ∞ w) (hi : Inv6 w) :
    (fun z => w z * ψ z) ∈ D6 := by
  obtain ⟨h1, h2, h3⟩ := h
  refine ⟨hw.mul h1, h2.mul_left, ⟨fun z => ?_, fun z => ?_, fun R z => ?_⟩⟩
  · simp only [hi.flip, h3.flip]
  · simp only [hi.ex, h3.ex]
  · simp only [hi.rot, h3.rot]

theorem D6_div (g : Geom V s) {ψ : E6 → ℝ} (h : ψ ∈ D6) : (fun z => ψ z / g.Ψ z) ∈ D6 := by
  have h1 : ContDiff ℝ ∞ (fun z => (g.Ψ z)⁻¹) := g.smoothΨ.inv fun z => (g.posΨ z).ne'
  have h2 : Inv6 (fun z => (g.Ψ z)⁻¹) :=
    ⟨fun z => by simp only [g.invΨ.flip], fun z => by simp only [g.invΨ.ex],
      fun R z => by simp only [g.invΨ.rot]⟩
  have h3 := D6_mul h h1 h2
  have e : (fun z => ψ z / g.Ψ z) = fun z => (g.Ψ z)⁻¹ * ψ z := by
    ext z; rw [div_eq_inv_mul]
  rw [e]; exact h3

theorem D6_rad_mul {ψ : E6 → ℝ} (h : ψ ∈ D6) {w : ℝ → ℝ} (hw : ContDiff ℝ ∞ w) {t₀ : ℝ}
    (ht₀ : 0 ≤ t₀) (h0 : ∀ t ≤ t₀, w t = 0) : (fun z => rad w z * ψ z) ∈ D6 :=
  D6_mul h (rad_contDiff (n := ⊤) hw ht₀ h0) (rad_inv w)

theorem Tools.rad_compact' {h : ℝ → ℝ} (hc : HasCompactSupport h) : HasCompactSupport (rad h) := by
  obtain ⟨T, hT⟩ := hc.isCompact.bddAbove
  refine rad_compact (T := T + 1) fun t ht => ?_
  by_contra hne
  have := hT (subset_tsupport h hne)
  linarith

theorem Geom.mul_rad_mem (g : Geom V s) {h : ℝ → ℝ} (hh : ContDiff ℝ ∞ h) (hc : HasCompactSupport h)
    {t₀ : ℝ} (ht₀ : 0 ≤ t₀) (h0 : ∀ t ≤ t₀, h t = 0) : (fun z => g.Ψ z * rad h z) ∈ D6 :=
  D6_mul ⟨rad_contDiff (n := ⊤) hh ht₀ h0, Tools.rad_compact' hc, rad_inv h⟩ g.smoothΨ g.invΨ

theorem Geom.log_nonneg (g : Geom V s) : 0 ≤ Real.log g.R₀ := Real.log_nonneg g.R₀_ge

namespace Tools

/-- The function of the radius attached to a function of the logarithm. -/
noncomputable def lift (R₀ : ℝ) (G : ℝ → ℝ) (r : ℝ) : ℝ := G (Real.log (max r R₀))

theorem lift_continuous {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (hG : Continuous G) :
    Continuous (lift R₀ G) := by
  unfold lift
  refine hG.comp (Continuous.log (continuous_id.max continuous_const) fun r => ?_)
  exact (lt_of_lt_of_le hR (le_max_right _ _)).ne'

theorem lift_zero {R₀ : ℝ} {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) :
    ∀ r ≤ R₀, lift R₀ G r = 0 := by
  intro r hr
  rw [lift, max_eq_right hr]; exact h0 _ le_rfl

theorem lift_exp {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) (t : ℝ) :
    lift R₀ G (Real.exp t) = G t := by
  rcases le_total (Real.exp t) R₀ with h | h
  · rw [lift_zero h0 _ h, h0 t ((Real.le_log_iff_exp_le hR).2 h)]
  · rw [lift, max_eq_left h, Real.log_exp]

theorem log_le {R₀ : ℝ} (hR : 1 ≤ R₀) {z : E6} (hz : ‖z‖ ≤ R₀) : Real.log ‖z‖ ≤ Real.log R₀ := by
  rcases eq_or_ne z 0 with rfl | hne
  · simpa using Real.log_nonneg hR
  · exact Real.log_le_log (norm_pos_iff.2 hne) hz

theorem lift_norm {R₀ : ℝ} (hR : 1 ≤ R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) (z : E6) :
    lift R₀ G ‖z‖ = rad G z := by
  rcases le_total ‖z‖ R₀ with h | h
  · rw [lift_zero h0 _ h, rad, h0 _ (log_le hR h)]
  · rw [lift, max_eq_left h, rad]

theorem exp_mul_exp (t : ℝ) : Real.exp t * Real.exp t = Real.exp (2 * t) := by
  rw [← Real.exp_add]; ring_nf

theorem lift_mul_integrable {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0)
    (hi : Integrable (fun t => G t * Real.exp (2 * t))) :
    IntegrableOn (fun r => lift R₀ G r * r) (Ioi 0) := by
  rw [← integrable_comp_exp]
  refine hi.congr (Eventually.of_forall fun t => ?_)
  simp only [lift_exp hR h0, smul_eq_mul, ← exp_mul_exp]; ring

theorem lift_mul_integral {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) :
    ∫ r in Ioi 0, lift R₀ G r * r = ∫ t, G t * Real.exp (2 * t) := by
  rw [← integral_comp_exp]
  refine integral_congr_ae (Eventually.of_forall fun t => ?_)
  simp only [lift_exp hR h0, smul_eq_mul, ← exp_mul_exp]; ring

theorem lift_integrable {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0)
    (hi : Integrable (fun t => G t * Real.exp t)) :
    IntegrableOn (lift R₀ G) (Ioi 0) := by
  rw [← integrable_comp_exp]
  refine hi.congr (Eventually.of_forall fun t => ?_)
  simp only [lift_exp hR h0, smul_eq_mul]; ring

theorem lift_integral {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) :
    ∫ r in Ioi 0, lift R₀ G r = ∫ t, G t * Real.exp t := by
  rw [← integral_comp_exp]
  refine integral_congr_ae (Eventually.of_forall fun t => ?_)
  simp only [lift_exp hR h0, smul_eq_mul]; ring

theorem lift_abs_integral {R₀ : ℝ} (hR : 0 < R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) :
    ∫ r in Ioi 0, |lift R₀ G r| = ∫ t, |G t| * Real.exp t := by
  rw [← integral_comp_exp]
  refine integral_congr_ae (Eventually.of_forall fun t => ?_)
  simp only [lift_exp hR h0, smul_eq_mul]; ring

theorem R₀_pos (g : Geom V s) : 0 < g.R₀ := lt_of_lt_of_le one_pos g.R₀_ge

theorem C_pos (g : Geom V s) : 0 < g.C := lt_of_lt_of_le one_pos g.C_ge

/-- Weight comparison on the half line where the functions live. -/
theorem abs_exp_le {R₀ : ℝ} (hR : 1 ≤ R₀) {G : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, G t = 0) (t : ℝ) :
    |G t| * Real.exp t ≤ |G t| * Real.exp (2 * t) := by
  rcases le_total t (Real.log R₀) with h | h
  · simp [h0 t h]
  · have ht : 0 ≤ t := (Real.log_nonneg hR).trans h
    exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) (abs_nonneg _)

end Tools

/-- `∫ G(t) Ψ² dz = v ∫ G(t) e^{2t} dt + O(∫ |G| e^t dt)`. -/
theorem Geom.radial_log (g : Geom V s) {G : ℝ → ℝ} (hG : Continuous G)
    (h0 : ∀ t ≤ Real.log g.R₀, G t = 0) (hi : Integrable (fun t => G t * Real.exp (2 * t))) :
    Integrable (fun z : E6 => rad G z * g.Ψ z ^ 2) ∧
    |(∫ z, rad G z * g.Ψ z ^ 2) - g.v * ∫ t, G t * Real.exp (2 * t)|
      ≤ g.C * ∫ t, |G t| * Real.exp t := by
  have hR := Tools.R₀_pos g
  have key := g.radial (Tools.lift g.R₀ G) (Tools.lift_continuous hR hG) (Tools.lift_zero h0)
    (Tools.lift_mul_integrable hR h0 hi)
  rw [Tools.lift_mul_integral hR h0, Tools.lift_abs_integral hR h0] at key
  simpa only [Tools.lift_norm g.R₀_ge h0] using key

theorem Geom.radial_log_le (g : Geom V s) {G : ℝ → ℝ} (hG : Continuous G) (hpos : ∀ t, 0 ≤ G t)
    (h0 : ∀ t ≤ Real.log g.R₀, G t = 0) (hi : Integrable (fun t => G t * Real.exp (2 * t))) :
    ∫ z, rad G z * g.Ψ z ^ 2 ≤ (g.v + g.C) * ∫ t, G t * Real.exp (2 * t) := by
  have h1 := (abs_le.1 (g.radial_log hG h0 hi).2).2
  have h2 : ∫ t, |G t| * Real.exp t ≤ ∫ t, G t * Real.exp (2 * t) := by
    refine integral_mono_of_nonneg (Eventually.of_forall fun t => by positivity) hi
      (Eventually.of_forall fun t => ?_)
    have := Tools.abs_exp_le g.R₀_ge h0 t
    simpa only [abs_of_nonneg (hpos t)] using this
  have h3 := mul_le_mul_of_nonneg_left h2 (Tools.C_pos g).le
  linarith

theorem Geom.tube_log (g : Geom V s) {G : ℝ → ℝ} (hG : Continuous G) (hpos : ∀ t, 0 ≤ G t)
    (h0 : ∀ t ≤ Real.log g.R₀, G t = 0) (hi : Integrable (fun t => G t * Real.exp t)) :
    IntegrableOn (fun z : E6 => rad G z * g.Ψ z ^ 2) (tube g.a) ∧
    ∫ z in tube g.a, rad G z * g.Ψ z ^ 2 ≤ g.C * ∫ t, G t * Real.exp t := by
  have hR := Tools.R₀_pos g
  have key := g.radial_tube (Tools.lift g.R₀ G) (Tools.lift_continuous hR hG)
    (fun r => hpos _) (Tools.lift_zero h0) (Tools.lift_integrable hR h0 hi)
  rw [Tools.lift_integral hR h0] at key
  simpa only [Tools.lift_norm g.R₀_ge h0] using key

theorem tube_measurable (a : ℝ) : MeasurableSet (tube a) := by
  have h1 : Continuous fun z : E6 => z.fst := (WithLp.fstL 2 ℝ Space Space).continuous
  have h2 : Continuous fun z : E6 => (ex6 z).fst := h1.comp ex6.continuous
  have h3 : Continuous fun z : E6 => (ex6 (flip6 z)).fst :=
    h1.comp (ex6.continuous.comp flip6.continuous)
  have : IsOpen (tube a) :=
    (isOpen_lt h1.norm continuous_const).union
      ((isOpen_lt h2.norm continuous_const).union (isOpen_lt h3.norm continuous_const))
  exact this.measurableSet

namespace Tools

theorem two_le_infty : (2 : WithTop ℕ∞) ≤ ∞ := by
  have : ((2 : ℕ∞) : WithTop ℕ∞) ≤ ∞ := WithTop.coe_le_coe.2 le_top
  exact this

theorem deriv_zero {h : ℝ → ℝ} {t₁ : ℝ} (hc : Continuous (deriv h)) (h0 : ∀ t ≤ t₁, h t = 0) :
    ∀ t ≤ t₁, deriv h t = 0 := by
  have h1 : ∀ t < t₁, deriv h t = 0 := fun t ht => by
    have : h =ᶠ[𝓝 t] fun _ => 0 := by
      filter_upwards [Iio_mem_nhds ht] with u hu using h0 u (le_of_lt hu)
    rw [this.deriv_eq]; simp
  intro t ht
  have hcl : IsClosed {t | deriv h t = 0} := isClosed_eq hc continuous_const
  have : Iic t₁ ⊆ {t | deriv h t = 0} := by
    rw [← closure_Iio]; exact hcl.closure_subset_iff.2 h1
  exact this ht

theorem deriv_contDiff {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h) : ContDiff ℝ 1 (deriv h) := by
  have h2 : ContDiff ℝ ((1 : ℕ∞ω) + 1) h := by norm_num; exact hh
  exact (contDiff_succ_iff_deriv.1 h2).2.2

theorem deriv2_continuous {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h) : Continuous (deriv (deriv h)) :=
  (deriv_contDiff hh).continuous_deriv (by norm_num)

theorem hop_zero {f : E6 → ℝ} {z : E6} (hf : f =ᶠ[𝓝 z] fun _ => 0) : Hop V f z = 0 := by
  have h1 := (InnerProductSpace.laplacian_congr_nhds hf).eq_of_nhds
  rw [Hop, h1, hf.eq_of_nhds]
  simp

theorem rad_continuous {G : ℝ → ℝ} (hG : Continuous G) {t₀ : ℝ} (ht₀ : 0 ≤ t₀)
    (h0 : ∀ t ≤ t₀, G t = 0) : Continuous (rad G) :=
  contDiff_zero.1 (rad_contDiff (n := 0) (contDiff_zero.2 hG) ht₀ h0)

theorem rad_eventually {R₀ : ℝ} (hR : 1 ≤ R₀) {h : ℝ → ℝ} (h0 : ∀ t ≤ Real.log R₀, h t = 0)
    {z : E6} (hz : ‖z‖ < R₀) : rad h =ᶠ[𝓝 z] fun _ => 0 := by
  have hU : {w : E6 | ‖w‖ < R₀} ∈ 𝓝 z := (isOpen_lt continuous_norm continuous_const).mem_nhds hz
  filter_upwards [hU] with w hw
  exact h0 _ (log_le hR (le_of_lt hw))

end Tools

/-- The operator applied to `Ψ · h(log ‖z‖)`. -/
theorem Geom.hop_rad (g : Geom V s) {h : ℝ → ℝ} (hh : ContDiff ℝ 2 h)
    (h0 : ∀ t ≤ Real.log g.R₀, h t = 0) (z : E6) :
    |Hop V (fun z => g.Ψ z * rad h z) z + g.Ψ z / ‖z‖ ^ 2 *
        (deriv (deriv h) (Real.log ‖z‖) + s ^ 2 * h (Real.log ‖z‖))|
      ≤ (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z *
          (|h (Real.log ‖z‖)| + 2 * |deriv h (Real.log ‖z‖)|)) z := by
  have hC := Tools.C_pos g
  rcases lt_or_ge ‖z‖ g.R₀ with hz | hz
  · have h1 := Tools.deriv_zero (Tools.deriv_contDiff hh).continuous h0
    have h2 := Tools.deriv_zero (Tools.deriv2_continuous hh) h1
    have hl := Tools.log_le g.R₀_ge hz.le
    have e : (fun z => g.Ψ z * rad h z) =ᶠ[𝓝 z] fun _ => 0 := by
      filter_upwards [Tools.rad_eventually g.R₀_ge h0 hz] with w hw
      rw [hw, mul_zero]
    rw [Tools.hop_zero e, h2 _ hl, h0 _ hl]
    simp only [mul_zero, add_zero, abs_zero]
    refine indicator_nonneg (fun w _ => ?_) z
    have := g.posΨ w
    positivity
  · have hρ : 0 < ‖z‖ := (Tools.R₀_pos g).trans_le hz
    have hz0 : z ≠ 0 := norm_pos_iff.1 hρ
    have hΨ := g.posΨ z
    rw [Hop_mul_rad (g.smoothΨ.of_le Tools.two_le_infty) hh g.log_nonneg h0 hz0]
    have e1 := g.hopΨ z hz
    have e2 := g.eulerΨ z hz
    set A := h (Real.log ‖z‖) with hA
    set B := deriv h (Real.log ‖z‖) with hB
    set D := deriv (deriv h) (Real.log ‖z‖) with hD
    have e : rad h z * Hop V g.Ψ z - (2 * B * fderiv ℝ g.Ψ z z + g.Ψ z * (D + 4 * B)) / ‖z‖ ^ 2
        + g.Ψ z / ‖z‖ ^ 2 * (D + s ^ 2 * A)
        = A * (Hop V g.Ψ z + s ^ 2 / ‖z‖ ^ 2 * g.Ψ z)
          - 2 * B / ‖z‖ ^ 2 * (fderiv ℝ g.Ψ z z + 2 * g.Ψ z) := by
      rw [show rad h z = A from rfl]; field_simp; ring
    rw [e]
    by_cases ht : z ∈ tube g.a
    · rw [indicator_of_mem ht] at e1 e2 ⊢
      calc |A * (Hop V g.Ψ z + s ^ 2 / ‖z‖ ^ 2 * g.Ψ z)
            - 2 * B / ‖z‖ ^ 2 * (fderiv ℝ g.Ψ z z + 2 * g.Ψ z)|
          ≤ |A * (Hop V g.Ψ z + s ^ 2 / ‖z‖ ^ 2 * g.Ψ z)|
            + |2 * B / ‖z‖ ^ 2 * (fderiv ℝ g.Ψ z z + 2 * g.Ψ z)| := abs_sub _ _
        _ = |A| * |Hop V g.Ψ z + s ^ 2 / ‖z‖ ^ 2 * g.Ψ z|
            + 2 * |B| / ‖z‖ ^ 2 * |fderiv ℝ g.Ψ z z + 2 * g.Ψ z| := by
            rw [abs_mul, abs_mul, abs_div, abs_mul, abs_two, abs_of_pos (pow_pos hρ 2)]
        _ ≤ |A| * (g.C / ‖z‖ ^ 2 * g.Ψ z) + 2 * |B| / ‖z‖ ^ 2 * (g.C * g.Ψ z) := by
            gcongr
        _ = g.C / ‖z‖ ^ 2 * g.Ψ z * (|A| + 2 * |B|) := by ring
    · rw [indicator_of_notMem ht] at e1 e2 ⊢
      rw [abs_nonpos_iff.1 e1, abs_nonpos_iff.1 e2]
      simp

/-- Weak form of the reduced radial equation: for `χ` in the sector, `en6 (Ψ h) χ + μ ⟨Ψ h, χ⟩`
equals the integral of `Ψ χ` against `e^{-2t}(-h'' - s² h + μ e^{2t} h)` up to a tube term. -/
theorem Geom.weak_rad (hV : Continuous V) (g : Geom V s) {h : ℝ → ℝ} (hh : ContDiff ℝ ∞ h)
    (hc : HasCompactSupport h) (h0 : ∀ t ≤ Real.log g.R₀, h t = 0) {χ : E6 → ℝ} (hχ : χ ∈ D6) (μ : ℝ) :
    |en6 V (fun z => g.Ψ z * rad h z) χ + μ * ip6 (fun z => g.Ψ z * rad h z) χ
      - ∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) *
          (-deriv (deriv h) t - s ^ 2 * h t + μ * Real.exp (2 * t) * h t)) z * χ z|
      ≤ g.C * ∫ z in tube g.a, g.Ψ z *
          rad (fun t => Real.exp (-(2 * t)) * (|h t| + 2 * |deriv h t|)) z * |χ z| := by
  have hh2 : ContDiff ℝ 2 h := hh.of_le Tools.two_le_infty
  have h1 := Tools.deriv_zero (Tools.deriv_contDiff hh2).continuous h0
  have h2 := Tools.deriv_zero (Tools.deriv2_continuous hh2) h1
  have c0 := hh2.continuous
  have c1 := (Tools.deriv_contDiff hh2).continuous
  have c2 := Tools.deriv2_continuous hh2
  have ht₀ := g.log_nonneg
  have hC := Tools.C_pos g
  obtain ⟨hχ1, hχ2, -⟩ := hχ
  have cχ := hχ1.continuous
  have hf : ContDiff ℝ 2 (fun z => g.Ψ z * rad h z) :=
    (g.smoothΨ.of_le Tools.two_le_infty).mul (rad_contDiff (n := 2) hh2 ht₀ h0)
  set F : ℝ → ℝ := fun t => Real.exp (-(2 * t)) *
          (-deriv (deriv h) t - s ^ 2 * h t + μ * Real.exp (2 * t) * h t) with hF
  set W : ℝ → ℝ := fun t => Real.exp (-(2 * t)) * (|h t| + 2 * |deriv h t|) with hW
  have cF : Continuous (rad F) := Tools.rad_continuous (by fun_prop) ht₀
    (fun t ht => by simp [hF, h0 t ht, h2 t ht])
  have cW : Continuous (rad W) := Tools.rad_continuous (by fun_prop) ht₀
    (fun t ht => by simp [hW, h0 t ht, h1 t ht])
  have cΨ := g.smoothΨ.continuous
  have i1 : Integrable (fun z => Hop V (fun z => g.Ψ z * rad h z) z * χ z) :=
    ((Hop_continuous hV hf).mul cχ).integrable_of_hasCompactSupport hχ2.mul_left
  have i2 : Integrable (fun z => μ * (g.Ψ z * rad h z * χ z)) :=
    ((hf.continuous.mul cχ).integrable_of_hasCompactSupport hχ2.mul_left).const_mul μ
  have i12 : Integrable (fun z => Hop V (fun z => g.Ψ z * rad h z) z * χ z
      + μ * (g.Ψ z * rad h z * χ z)) := i1.add i2
  have i3 : Integrable (fun z => g.Ψ z * rad F z * χ z) :=
    ((cΨ.mul cF).mul cχ).integrable_of_hasCompactSupport hχ2.mul_left
  have i4 : Integrable (fun z => g.C * (g.Ψ z * rad W z * |χ z|)) :=
    (((cΨ.mul cW).mul cχ.abs).integrable_of_hasCompactSupport
      (hχ2.comp_left (g := fun x : ℝ => |x|) abs_zero).mul_left).const_mul g.C
  rw [en6_eq_integral_Hop hV hf (hχ1.of_le (by exact_mod_cast le_top)) hχ2, ip6,
    ← integral_const_mul, ← integral_const_mul, ← integral_add i1 i2, ← integral_sub i12 i3,
    ← integral_indicator (tube_measurable g.a), ← Real.norm_eq_abs]
  refine norm_integral_le_of_norm_le (i4.indicator (tube_measurable g.a))
    (Eventually.of_forall fun z => ?_)
  rw [Real.norm_eq_abs]
  have key := g.hop_rad hh2 h0 z
  rcases eq_or_ne z 0 with rfl | hz
  · have hl : Real.log ‖(0 : E6)‖ ≤ Real.log g.R₀ := by simpa using ht₀
    have a1 : rad F 0 = 0 := by simp only [rad, hF, h0 _ hl, h2 _ hl]; simp
    have a2 : rad h 0 = 0 := h0 _ hl
    have a3 : rad W 0 = 0 := by simp only [rad, hW, h0 _ hl, h1 _ hl]; simp
    have a4 : Hop V (fun z => g.Ψ z * rad h z) 0 = 0 := by
      refine Tools.hop_zero ?_
      filter_upwards [Tools.rad_eventually g.R₀_ge h0 (z := 0)
        (by simpa using Tools.R₀_pos g)] with w hw
      rw [hw, mul_zero]
    simp only [a1, a2, a4]
    simp only [mul_zero, zero_mul, add_zero, sub_zero, abs_zero]
    refine indicator_nonneg (fun w _ => ?_) _
    have := g.posΨ w
    have : 0 ≤ rad W w := by simp only [rad, hW]; positivity
    positivity
  · have hρ : 0 < ‖z‖ := norm_pos_iff.2 hz
    have x1 : Real.exp (2 * Real.log ‖z‖) = ‖z‖ ^ 2 := by
      rw [two_mul, Real.exp_add, Real.exp_log hρ]; ring
    have x2 : Real.exp (-(2 * Real.log ‖z‖)) = (‖z‖ ^ 2)⁻¹ := by rw [Real.exp_neg, x1]
    have e1 : Hop V (fun z => g.Ψ z * rad h z) z * χ z + μ * (g.Ψ z * rad h z * χ z)
        - g.Ψ z * rad F z * χ z
        = (Hop V (fun z => g.Ψ z * rad h z) z + g.Ψ z / ‖z‖ ^ 2 *
          (deriv (deriv h) (Real.log ‖z‖) + s ^ 2 * h (Real.log ‖z‖))) * χ z := by
      simp only [rad, hF, x1, x2]; field_simp; ring
    rw [e1, abs_mul]
    refine (mul_le_mul_of_nonneg_right key (abs_nonneg _)).trans (le_of_eq ?_)
    by_cases ht : z ∈ tube g.a
    · rw [indicator_of_mem ht, indicator_of_mem ht]
      simp only [rad, hW, x2]; field_simp
    · rw [indicator_of_notMem ht, indicator_of_notMem ht, zero_mul]

namespace Tools

/-- Cauchy-Schwarz with square roots. -/
theorem cs {α : Type*} [MeasurableSpace α] {ν : Measure α} {f k : α → ℝ}
    (hf : AEStronglyMeasurable f ν) (hk : AEStronglyMeasurable k ν) (f0 : ∀ x, 0 ≤ f x)
    (k0 : ∀ x, 0 ≤ k x) (hf2 : Integrable (fun x => f x ^ 2) ν)
    (hk2 : Integrable (fun x => k x ^ 2) ν) :
    ∫ x, f x * k x ∂ν ≤ √(∫ x, f x ^ 2 ∂ν) * √(∫ x, k x ^ 2 ∂ν) := by
  have h2 : ENNReal.ofReal 2 = 2 := by norm_num
  have := integral_mul_le_Lp_mul_Lq_of_nonneg (μ := ν) (p := 2) (q := 2)
    Real.HolderConjugate.two_two (f := f) (g := k)
    (Eventually.of_forall f0) (Eventually.of_forall k0)
    (by rw [h2]; exact (memLp_two_iff_integrable_sq hf).2 hf2)
    (by rw [h2]; exact (memLp_two_iff_integrable_sq hk).2 hk2)
  simpa only [Real.sqrt_eq_rpow, Real.rpow_two] using this

/-- Common form of the two Cauchy-Schwarz bounds, on a set `A`. -/
theorem cs_aux (g : Geom V s) (A : Set E6) {H q : ℝ → ℝ} (hH : Continuous H) (hq : Continuous q)
    (hq0 : ∀ t, 0 < q t) {t₀ : ℝ} (h0 : ∀ t ≤ t₀, H t = 0) (ht₀ : 0 ≤ t₀) {K : ℝ}
    (hi : IntegrableOn (fun z : E6 => rad (fun t => q t * H t ^ 2) z * g.Ψ z ^ 2) A)
    (hK : ∫ z in A, rad (fun t => q t * H t ^ 2) z * g.Ψ z ^ 2 ≤ K)
    {χ : E6 → ℝ} (hχ : Continuous χ) (hχc : HasCompactSupport χ) :
    ∫ z in A, g.Ψ z * |rad H z| * |χ z| ≤
      √K * √(∫ z in {z : E6 | Real.exp t₀ ≤ ‖z‖}, χ z ^ 2 / q (Real.log ‖z‖)) := by
  set B : Set E6 := {z : E6 | Real.exp t₀ ≤ ‖z‖} with hB
  have mB : MeasurableSet B := (isClosed_le continuous_const continuous_norm).measurableSet
  have mlog : Measurable fun z : E6 => Real.log ‖z‖ := Real.measurable_log.comp measurable_norm
  have mq : Measurable fun z : E6 => q (Real.log ‖z‖) := hq.measurable.comp mlog
  have mH : Measurable fun z : E6 => rad H z := hH.measurable.comp mlog
  set f : E6 → ℝ := fun z => √(q (Real.log ‖z‖)) * |rad H z| * g.Ψ z with hf
  set k : E6 → ℝ := B.indicator fun z => |χ z| / √(q (Real.log ‖z‖)) with hk
  have mf : Measurable f := (mq.sqrt.mul mH.abs).mul g.smoothΨ.continuous.measurable
  have mk : Measurable k := (hχ.measurable.abs.div mq.sqrt).indicator mB
  have f0 : ∀ z, 0 ≤ f z := fun z => by
    have := g.posΨ z
    simp only [hf]; positivity
  have k0 : ∀ z, 0 ≤ k z := fun z => indicator_nonneg (fun w _ => by positivity) z
  have f2 : ∀ z, f z ^ 2 = rad (fun t => q t * H t ^ 2) z * g.Ψ z ^ 2 := fun z => by
    simp only [hf, rad, mul_pow, sq_abs, Real.sq_sqrt (hq0 _).le]
  have k2 : ∀ z, k z ^ 2 = B.indicator (fun z => χ z ^ 2 / q (Real.log ‖z‖)) z := fun z => by
    by_cases hz : z ∈ B
    · simp only [hk, indicator_of_mem hz, div_pow, sq_abs, Real.sq_sqrt (hq0 _).le]
    · simp only [hk, indicator_of_notMem hz]; norm_num
  have e : ∀ z, g.Ψ z * |rad H z| * |χ z| = f z * k z := fun z => by
    by_cases hz : z ∈ B
    · have hs : √(q (Real.log ‖z‖)) ≠ 0 := (Real.sqrt_pos.2 (hq0 _)).ne'
      simp only [hk, hf, indicator_of_mem hz]; field_simp
    · have : rad H z = 0 := rad_eventually_zero ht₀ h0 z (not_le.1 hz)
      simp only [hf, this, abs_zero, mul_zero, zero_mul]
  -- integrability of the second factor
  have ik : IntegrableOn (fun z => χ z ^ 2 / q (Real.log ‖z‖)) B := by
    have c : Continuous fun z : E6 => χ z ^ 2 / q (Real.log (max ‖z‖ (Real.exp t₀))) := by
      refine (hχ.pow 2).div (hq.comp (Continuous.log (continuous_norm.max continuous_const)
        fun z => ?_)) fun z => (hq0 _).ne'
      exact (lt_of_lt_of_le (Real.exp_pos t₀) (le_max_right _ _)).ne'
    have hs : HasCompactSupport fun z : E6 => χ z ^ 2 / q (Real.log (max ‖z‖ (Real.exp t₀))) := by
      refine hχc.mono fun z hz => ?_
      simp only [Function.mem_support] at hz ⊢
      contrapose! hz; simp [hz]
    refine (c.integrable_of_hasCompactSupport hs).integrableOn.congr_fun (fun z hz => ?_) mB
    simp only [max_eq_left (show Real.exp t₀ ≤ ‖z‖ from hz)]
  have ik' : Integrable (fun z => k z ^ 2) := by
    simp only [k2]; exact ik.integrable_indicator mB
  have hf2 : IntegrableOn (fun z => f z ^ 2) A := by simp only [f2]; exact hi
  have key := cs (ν := volume.restrict A) mf.aestronglyMeasurable mk.aestronglyMeasurable f0 k0
    hf2 ik'.integrableOn
  simp only [e]
  refine key.trans (mul_le_mul (Real.sqrt_le_sqrt ?_) (Real.sqrt_le_sqrt ?_) (Real.sqrt_nonneg _)
    (Real.sqrt_nonneg _))
  · simp only [f2]; exact hK
  · refine (setIntegral_le_integral ik' (Eventually.of_forall fun z => sq_nonneg _)).trans
      (le_of_eq ?_)
    simp only [k2]
    rw [integral_indicator mB]

end Tools

/-- Cauchy-Schwarz in the tube with a positive weight `q`. -/
theorem Geom.tube_cs (g : Geom V s) {H q : ℝ → ℝ} (hH : Continuous H) (hq : Continuous q)
    (hq0 : ∀ t, 0 < q t) {t₀ : ℝ} (ht₀ : Real.log g.R₀ ≤ t₀) (h0 : ∀ t ≤ t₀, H t = 0)
    (hi : Integrable (fun t => q t * H t ^ 2 * Real.exp t)) {χ : E6 → ℝ} (hχ : Continuous χ)
    (hχc : HasCompactSupport χ) :
    ∫ z in tube g.a, g.Ψ z * |rad H z| * |χ z| ≤
      √(g.C * ∫ t, q t * H t ^ 2 * Real.exp t) *
        √(∫ z in {z : E6 | Real.exp t₀ ≤ ‖z‖}, χ z ^ 2 / q (Real.log ‖z‖)) := by
  have h1 := g.tube_log (G := fun t => q t * H t ^ 2) (by fun_prop)
    (fun t => mul_nonneg (hq0 t).le (sq_nonneg _))
    (fun t ht => by simp [h0 t (ht.trans ht₀)]) hi
  exact Tools.cs_aux g _ hH hq hq0 h0 (g.log_nonneg.trans ht₀) h1.1 h1.2 hχ hχc

/-- Cauchy-Schwarz on the whole space for the pairing with a radial multiple of `Ψ`. -/
theorem Geom.rad_cs (g : Geom V s) {H : ℝ → ℝ} (hH : Continuous H) {t₀ : ℝ}
    (ht₀ : Real.log g.R₀ ≤ t₀) (h0 : ∀ t ≤ t₀, H t = 0)
    (hi : Integrable (fun t => H t ^ 2 * Real.exp (2 * t))) {χ : E6 → ℝ} (hχ : Continuous χ)
    (hχc : HasCompactSupport χ) :
    ∫ z, g.Ψ z * |rad H z| * |χ z| ≤
      √((g.v + g.C) * ∫ t, H t ^ 2 * Real.exp (2 * t)) *
        √(∫ z in {z : E6 | Real.exp t₀ ≤ ‖z‖}, χ z ^ 2) := by
  have c : Continuous fun t => H t ^ 2 := by fun_prop
  have z0 : ∀ t ≤ Real.log g.R₀, H t ^ 2 = 0 := fun t ht => by simp [h0 t (ht.trans ht₀)]
  have h1 := (g.radial_log c z0 hi).1
  have h2 := g.radial_log_le c (fun t => sq_nonneg _) z0 hi
  have key := Tools.cs_aux g univ (q := fun _ => 1) hH continuous_const (fun _ => one_pos) h0
    (g.log_nonneg.trans ht₀) (K := (g.v + g.C) * ∫ t, H t ^ 2 * Real.exp (2 * t))
    (by simpa only [one_mul, integrableOn_univ] using h1)
    (by simpa only [one_mul, Measure.restrict_univ] using h2) hχ hχc
  simpa only [div_one, Measure.restrict_univ] using key

namespace Tools

/-- The comparison profile for the form norm. -/
noncomputable def cmp (K : ℝ) (h : ℝ → ℝ) (t : ℝ) : ℝ :=
  Real.exp (-(2 * t)) * deriv h t ^ 2 + K * h t ^ 2

theorem exp_log_sq {z : E6} (hz : 0 < ‖z‖) : Real.exp (2 * Real.log ‖z‖) = ‖z‖ ^ 2 := by
  rw [two_mul, Real.exp_add, Real.exp_log hz]; ring

theorem exp_neg_log_sq {z : E6} (hz : 0 < ‖z‖) :
    Real.exp (-(2 * Real.log ‖z‖)) = (‖z‖ ^ 2)⁻¹ := by rw [Real.exp_neg, exp_log_sq hz]

theorem cmp_mul_exp (K : ℝ) (h : ℝ → ℝ) (t : ℝ) :
    cmp K h t * Real.exp (2 * t) = deriv h t ^ 2 + K * (h t ^ 2 * Real.exp (2 * t)) := by
  have : Real.exp (-(2 * t)) * Real.exp (2 * t) = 1 := by rw [← Real.exp_add]; simp
  calc cmp K h t * Real.exp (2 * t) = (Real.exp (-(2 * t)) * Real.exp (2 * t)) * deriv h t ^ 2
      + K * (h t ^ 2 * Real.exp (2 * t)) := by simp only [cmp]; ring
    _ = _ := by rw [this, one_mul]

theorem hop_le (g : Geom V s) {z : E6} (hz : g.R₀ ≤ ‖z‖) : Hop V g.Ψ z ≤ g.C * g.Ψ z := by
  have hC := C_pos g
  have hΨ := g.posΨ z
  have hρ1 : 1 ≤ ‖z‖ ^ 2 := one_le_pow₀ (g.R₀_ge.trans hz)
  have b2 := (abs_le.1 (g.hopΨ z hz)).2
  have b3 : (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z) z ≤ g.C * g.Ψ z := by
    by_cases ht : z ∈ tube g.a
    · rw [indicator_of_mem ht]
      exact mul_le_mul_of_nonneg_right (div_le_self hC.le hρ1) hΨ.le
    · rw [indicator_of_notMem ht]; positivity
  have b4 : 0 ≤ s ^ 2 / ‖z‖ ^ 2 * g.Ψ z := by positivity
  linarith

theorem form_pt (g : Geom V s) {M : ℝ} (hM : 0 ≤ M) {h : ℝ → ℝ} (hh2 : ContDiff ℝ 2 h)
    (h0 : ∀ t ≤ Real.log g.R₀, h t = 0) (z : E6) :
    g.Ψ z ^ 2 * ‖∇ (rad h) z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * rad h z ^ 2
      + (M + 1) * (g.Ψ z * rad h z * (g.Ψ z * rad h z))
      ≤ rad (cmp (g.C + M + 1) h) z * g.Ψ z ^ 2 := by
  have hC := C_pos g
  have hΨ := g.posΨ z
  rcases lt_or_ge ‖z‖ g.R₀ with hz | hz
  · have e1 := rad_eventually g.R₀_ge h0 hz
    have e2 : ∇ (rad h) z = 0 := by
      rw [gradient, e1.fderiv_eq]; simp
    have e3 : 0 ≤ rad (cmp (g.C + M + 1) h) z := by simp only [rad, cmp]; positivity
    have e4 : rad h z = 0 := e1.eq_of_nhds
    have e5 : 0 ≤ rad (cmp (g.C + M + 1) h) z * g.Ψ z ^ 2 := by positivity
    rw [e2, e4]
    simpa using e5
  · have hρ : 0 < ‖z‖ := (R₀_pos g).trans_le hz
    have hz0 : z ≠ 0 := norm_pos_iff.1 hρ
    have b1 : Hop V g.Ψ z * g.Ψ z * rad h z ^ 2 ≤ g.C * g.Ψ z * g.Ψ z * rad h z ^ 2 :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right (hop_le g hz) hΨ.le) (sq_nonneg _)
    rw [norm_grad_rad hz0 (hh2.differentiable (by norm_num) _)]
    have e3 : rad (cmp (g.C + M + 1) h) z * g.Ψ z ^ 2
        = g.Ψ z ^ 2 * (deriv h (Real.log ‖z‖) ^ 2 / ‖z‖ ^ 2)
          + g.C * g.Ψ z * g.Ψ z * rad h z ^ 2
          + (M + 1) * (g.Ψ z * rad h z * (g.Ψ z * rad h z)) := by
      simp only [rad, cmp, exp_neg_log_sq hρ]; ring
    rw [e3]
    linarith

theorem sq_compact {α : Type*} [TopologicalSpace α] {u : α → ℝ} (hu : HasCompactSupport u) :
    HasCompactSupport fun t => u t ^ 2 := by
  refine hu.mono fun z hz => ?_
  simp only [Function.mem_support] at hz ⊢
  contrapose! hz; simp [hz]

theorem form_int (hV : Continuous V) {Θ κ : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ) (hκ : ContDiff ℝ 1 κ)
    (hc : HasCompactSupport κ) :
    Integrable (fun z => Θ z ^ 2 * ‖∇ κ z‖ ^ 2 + Hop V Θ z * Θ z * κ z ^ 2) := by
  have cΘ := hΘ.continuous
  have s1 : HasCompactSupport fun z => Θ z ^ 2 * ‖∇ κ z‖ ^ 2 := by
    refine (grad_compact hc).mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]
  have s2 : HasCompactSupport fun z => Hop V Θ z * Θ z * κ z ^ 2 := by
    refine hc.mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]
  have c1 : Continuous fun z => Θ z ^ 2 * ‖∇ κ z‖ ^ 2 :=
    (cΘ.pow 2).mul ((grad_continuous hκ).norm.pow 2)
  have c2 : Continuous fun z => Hop V Θ z * Θ z * κ z ^ 2 :=
    ((Hop_continuous hV hΘ).mul cΘ).mul (hκ.continuous.pow 2)
  exact (c1.integrable_of_hasCompactSupport s1).add (c2.integrable_of_hasCompactSupport s2)

end Tools

/-- Form norm of `Ψ · h(log ‖z‖)`. -/
theorem Geom.form_rad_le (hV : Continuous V) (g : Geom V s) {M : ℝ} (hM : 0 ≤ M) :
    ∃ C', 0 < C' ∧ ∀ h : ℝ → ℝ, ContDiff ℝ ∞ h → HasCompactSupport h →
      (∀ t ≤ Real.log g.R₀, h t = 0) →
      en6 V (fun z => g.Ψ z * rad h z) (fun z => g.Ψ z * rad h z)
        + (M + 1) * ip6 (fun z => g.Ψ z * rad h z) (fun z => g.Ψ z * rad h z)
      ≤ C' * ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2) := by
  have hC := Tools.C_pos g
  have hv := g.v_pos
  have hK1 : 1 ≤ g.C + M + 1 := by linarith
  refine ⟨(g.v + g.C) * (g.C + M + 1), by positivity, fun h hh hc h0 => ?_⟩
  have hh2 : ContDiff ℝ 2 h := hh.of_le Tools.two_le_infty
  have h1 := Tools.deriv_zero (Tools.deriv_contDiff hh2).continuous h0
  have c0 := hh2.continuous
  have c1 := (Tools.deriv_contDiff hh2).continuous
  have ht₀ := g.log_nonneg
  have cΨ := g.smoothΨ.continuous
  have hΨ2 : ContDiff ℝ 2 g.Ψ := g.smoothΨ.of_le Tools.two_le_infty
  have hr2 : ContDiff ℝ 2 (rad h) := rad_contDiff (n := 2) hh2 ht₀ h0
  have hr1 : ContDiff ℝ 1 (rad h) := hr2.of_le (by norm_num)
  have hrc : HasCompactSupport (rad h) := Tools.rad_compact' hc
  -- the comparison function
  have cG : Continuous (Tools.cmp (g.C + M + 1) h) := by unfold Tools.cmp; fun_prop
  have pG : ∀ t, 0 ≤ Tools.cmp (g.C + M + 1) h t := fun t => by
    simp only [Tools.cmp]; positivity
  have zG : ∀ t ≤ Real.log g.R₀, Tools.cmp (g.C + M + 1) h t = 0 := fun t ht => by
    simp [Tools.cmp, h0 t ht, h1 t ht]
  have j1 : Integrable fun t => deriv h t ^ 2 :=
    (c1.pow 2).integrable_of_hasCompactSupport (Tools.sq_compact hc.deriv)
  have j2 : Integrable fun t => h t ^ 2 * Real.exp (2 * t) := by
    have c2 : Continuous fun t => h t ^ 2 * Real.exp (2 * t) := by fun_prop
    exact c2.integrable_of_hasCompactSupport (Tools.sq_compact hc).mul_right
  have iG : Integrable fun t => Tools.cmp (g.C + M + 1) h t * Real.exp (2 * t) := by
    simp only [Tools.cmp_mul_exp]; exact j1.add (j2.const_mul _)
  have key := g.radial_log_le cG pG zG iG
  have hle : ∫ t, Tools.cmp (g.C + M + 1) h t * Real.exp (2 * t)
      ≤ (g.C + M + 1) * ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2) := by
    rw [← integral_const_mul]
    refine integral_mono iG ((j2.add j1).const_mul _) fun t => ?_
    have := mul_nonneg (sub_nonneg.2 hK1) (sq_nonneg (deriv h t))
    simp only [Tools.cmp_mul_exp]
    linarith
  -- the energy side
  have i1 := Tools.form_int hV hΨ2 hr1 hrc
  have i2 : Integrable fun z => (M + 1) * (g.Ψ z * rad h z * (g.Ψ z * rad h z)) := by
    have c3 : Continuous fun z => g.Ψ z * rad h z := cΨ.mul hr1.continuous
    have s3 : HasCompactSupport fun z => g.Ψ z * rad h z := hrc.mul_left
    have s4 : HasCompactSupport fun z => g.Ψ z * rad h z * (g.Ψ z * rad h z) := s3.mul_left
    exact ((c3.mul c3).integrable_of_hasCompactSupport s4).const_mul _
  have iG' : Integrable fun z : E6 => rad (Tools.cmp (g.C + M + 1) h) z * g.Ψ z ^ 2 :=
    (g.radial_log cG zG iG).1
  rw [en6_ground hV hΨ2 hr1 hrc, ip6, ← integral_const_mul, ← integral_add i1 i2]
  calc _ ≤ ∫ z, rad (Tools.cmp (g.C + M + 1) h) z * g.Ψ z ^ 2 :=
        integral_mono (i1.add i2) iG' (Tools.form_pt g hM hh2 h0)
    _ ≤ (g.v + g.C) * ∫ t, Tools.cmp (g.C + M + 1) h t * Real.exp (2 * t) := key
    _ ≤ (g.v + g.C) * ((g.C + M + 1) * ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2)) :=
        mul_le_mul_of_nonneg_left hle (by positivity)
    _ = _ := by ring

end Efimov

end


section

/-! Trial functions `Ψ · h(log ‖z‖)` show that every min-max value is negative. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace TrialNeg

/-! ### Linear algebra -/

/-- A family on which both forms are diagonal and the first one is negative. -/
theorem absLevel_neg {D : Type*} [AddCommGroup D] [Module ℝ D] (b s : LinearMap.BilinForm ℝ D)
    (hb : ∀ x y, b x y = b y x) (hs : ∀ x y, s x y = s y x) (hpos : ∀ x, x ≠ 0 → 0 < s x x)
    {M : ℝ} (hM0 : 0 ≤ M) (hM : ∀ x, -M * s x x ≤ b x x) {n : ℕ} (u : Fin (n + 1) → D)
    (h1 : ∀ i j, i ≠ j → b (u i) (u j) = 0) (h2 : ∀ i j, i ≠ j → s (u i) (u j) = 0)
    (h3 : ∀ i, b (u i) (u i) < 0) : MinMax.absLevel b s n < 0 := by
  have hu : ∀ i, 0 < s (u i) (u i) := fun i => hpos _ fun h => by
    have := h3 i
    rw [h] at this
    simp at this
  let c : Fin (n + 1) → ℝ := fun i => (√(s (u i) (u i)))⁻¹
  have hc : ∀ i, 0 < c i := fun i => inv_pos.2 (Real.sqrt_pos.2 (hu i))
  have hc2 : ∀ i, c i * c i * s (u i) (u i) = 1 := fun i => by
    have h := Real.mul_self_sqrt (hu i).le
    have h' : √(s (u i) (u i)) ≠ 0 := (Real.sqrt_pos.2 (hu i)).ne'
    simp only [c]
    nth_rw 3 [← h]
    field_simp
  let v : Fin (n + 1) → D := fun i => c i • u i
  let e : Fin (n + 1) → ℝ := fun i => c i * c i * b (u i) (u i)
  have hv1 : ∀ i j, s (v i) (v j) = if i = j then 1 else 0 := fun i j => by
    by_cases hij : i = j
    · subst hij
      simp only [v, map_smul, LinearMap.smul_apply, smul_eq_mul, ↓reduceIte]
      rw [← hc2 i]; ring
    · simp [v, hij, h2 i j hij]
  have hv2 : ∀ i j, b (v i) (v j) = if i = j then e i else 0 := fun i j => by
    by_cases hij : i = j
    · subst hij
      simp only [v, e, map_smul, LinearMap.smul_apply, smul_eq_mul, ↓reduceIte]
      ring
    · simp [v, hij, h1 i j hij]
  have he : ∀ i, e i < 0 := fun i => mul_neg_of_pos_of_neg (mul_pos (hc i) (hc i)) (h3 i)
  obtain ⟨i₀, hi₀⟩ := Finite.exists_max e
  refine lt_of_le_of_lt ?_ (he i₀)
  refine MinMax.absLevel_le b s hb hs hpos hM0 hM (Submodule.span ℝ (Set.range v)) ?_ fun x hx => ?_
  · rw [MinMax.mma_finrank_span s v hv1, Fintype.card_fin]
  · exact MinMax.mma_form_le b s v hv1 e hv2 hi₀ hx

/-! ### The one-dimensional profile -/

theorem deriv_comp_div {f : ℝ → ℝ} (hf : Differentiable ℝ f) (L t : ℝ) :
    deriv (fun t => f (t / L)) t = deriv f (t / L) / L := by
  have h1 : HasDerivAt f (deriv f (t / L)) (t / L) := (hf _).hasDerivAt
  have h2 : HasDerivAt (fun t : ℝ => t / L) (1 / L) t := (hasDerivAt_id t).div_const L
  have h3 : HasDerivAt (fun t => f (t / L)) (deriv f (t / L) * (1 / L)) t := h1.comp t h2
  rw [h3.deriv]; ring

/-- A test function on the line whose kinetic energy is below `s²` times its norm. -/
theorem exists_profile {s : ℝ} (hs : 0 < s) : ∃ (h : ℝ → ℝ) (L : ℝ), 0 < L ∧ ContDiff ℝ ∞ h ∧
    HasCompactSupport h ∧ (∀ t ≤ 0, h t = 0) ∧ (∀ t, L ≤ t → h t = 0) ∧
    ∫ t, deriv h t ^ 2 < s ^ 2 * ∫ t, h t ^ 2 := by
  let f : ContDiffBump (1 / 2 : ℝ) := ⟨1 / 4, 1 / 2, by norm_num, by norm_num⟩
  have hf : ContDiff ℝ ∞ (f : ℝ → ℝ) := f.contDiff
  have hfl : ∀ t ≤ 0, f t = 0 := fun t ht => f.zero_of_le_dist (by
    rw [Real.dist_eq, abs_of_nonpos (by linarith)]
    change (1 / 2 : ℝ) ≤ _
    linarith)
  have hfr : ∀ t, 1 ≤ t → f t = 0 := fun t ht => f.zero_of_le_dist (by
    rw [Real.dist_eq, abs_of_nonneg (by linarith)]
    change (1 / 2 : ℝ) ≤ _
    linarith)
  have hA : 0 < ∫ t, f t ^ 2 := by
    refine (f.continuous.pow 2).integral_pos_of_hasCompactSupport_nonneg_nonzero ?_
      (fun t => sq_nonneg _) (x := 1 / 2) ?_
    · exact f.hasCompactSupport.comp_left (g := fun x : ℝ => x ^ 2) (by simp)
    · exact pow_ne_zero 2 (f.pos_of_mem_ball (Metric.mem_ball_self f.rOut_pos)).ne'
  set A := ∫ t, f t ^ 2 with hAdef
  set B := ∫ t, deriv f t ^ 2 with hBdef
  have hB : 0 ≤ B := integral_nonneg fun t => sq_nonneg _
  have hs2 : 0 < s ^ 2 * A := by positivity
  set L := B / (s ^ 2 * A) + 1 with hLdef
  have hL1 : 1 ≤ L := by
    have : 0 ≤ B / (s ^ 2 * A) := by positivity
    linarith
  have hL : 0 < L := by linarith
  have hLB : B < s ^ 2 * A * L := by
    rw [hLdef, mul_add, mul_div_cancel₀ _ hs2.ne']; linarith
  have hder : ∀ t, deriv (fun t => f (t / L)) t = deriv f (t / L) / L := fun t => by
    exact deriv_comp_div (hf.differentiable (by simp)) L t
  refine ⟨fun t => f (t / L), L, hL, hf.comp (contDiff_id.div_const L), ?_, fun t ht => hfl _
    (div_nonpos_of_nonpos_of_nonneg ht hL.le), fun t ht => hfr _ ((one_le_div hL).2 ht), ?_⟩
  · refine HasCompactSupport.intro (isCompact_Icc (a := 0) (b := L)) fun t ht => ?_
    simp only [mem_Icc, not_and_or, not_le] at ht
    rcases ht with ht | ht
    · exact hfl _ (div_nonpos_of_nonpos_of_nonneg ht.le hL.le)
    · exact hfr _ ((one_le_div hL).2 ht.le)
  · have e1 : ∫ t, f (t / L) ^ 2 = L * A := by
      rw [Measure.integral_comp_div (fun t => f t ^ 2) L, abs_of_pos hL, smul_eq_mul]
    have e3 : ∫ t, deriv f (t / L) ^ 2 = L * B := by
      rw [Measure.integral_comp_div (fun t => deriv f t ^ 2) L, abs_of_pos hL, smul_eq_mul]
    have e2 : ∫ t, deriv (fun t => f (t / L)) t ^ 2 = B / L := by
      simp only [hder, div_pow]
      rw [integral_div, e3]
      field_simp
    rw [e1, e2, div_lt_iff₀ hL]
    have : s ^ 2 * A * L ≤ s ^ 2 * (L * A) * L := by
      have h3 : 0 ≤ s ^ 2 * A * L := by positivity
      nlinarith
    linarith

theorem deriv_zero_left {h : ℝ → ℝ} (hh : ContDiff ℝ 1 h) {T : ℝ} (h0 : ∀ t ≤ T, h t = 0) :
    ∀ t ≤ T, deriv h t = 0 := by
  have hc : IsClosed {t | deriv h t = 0} := isClosed_eq (hh.continuous_deriv le_rfl) continuous_const
  have h1 : Iio T ⊆ {t | deriv h t = 0} := fun t ht => by
    have : h =ᶠ[𝓝 t] fun _ => 0 := by
      filter_upwards [Iio_mem_nhds ht] with u hu using h0 u (le_of_lt hu)
    simpa using this.deriv_eq
  intro t ht
  have h2 := hc.closure_subset_iff.2 h1
  rw [closure_Iio] at h2
  exact h2 ht

/-! ### The energy of a single trial function -/

section single

variable {V : Space → ℝ} {s : ℝ}

theorem int_sq {f : ℝ → ℝ} (hf : Continuous f) (hc : HasCompactSupport f) :
    Integrable fun t => f t ^ 2 := by
  have h1 : Continuous fun t => f t ^ 2 := hf.pow 2
  have h2 : HasCompactSupport fun t => f t ^ 2 := hc.mono fun t ht => by
    simp only [Function.mem_support] at ht ⊢
    contrapose! ht; simp [ht]
  exact h1.integrable_of_hasCompactSupport h2

theorem density_int (hV : Continuous V) {Θ κ : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ) (hκ : ContDiff ℝ 1 κ)
    (hc : HasCompactSupport κ) :
    Integrable fun z => Θ z ^ 2 * ‖∇ κ z‖ ^ 2 + Hop V Θ z * Θ z * κ z ^ 2 := by
  have a1 : Continuous fun z => Θ z ^ 2 := hΘ.continuous.pow 2
  have a2 : Continuous fun z => ‖∇ κ z‖ := (grad_continuous hκ).norm
  have a3 : Continuous fun z => ‖∇ κ z‖ ^ 2 := a2.pow 2
  have a4 : Continuous fun z => Θ z ^ 2 * ‖∇ κ z‖ ^ 2 := a1.mul a3
  have a5 : Continuous fun z => Hop V Θ z * Θ z := (Hop_continuous hV hΘ).mul hΘ.continuous
  have a6 : Continuous fun z => κ z ^ 2 := hκ.continuous.pow 2
  have a7 : Continuous fun z => Hop V Θ z * Θ z * κ z ^ 2 := a5.mul a6
  have s1 : HasCompactSupport fun z => Θ z ^ 2 * ‖∇ κ z‖ ^ 2 :=
    (grad_compact hc).mono fun z hz => by
      simp only [Function.mem_support] at hz ⊢
      contrapose! hz; simp [hz]
  have s2 : HasCompactSupport fun z => Hop V Θ z * Θ z * κ z ^ 2 :=
    hc.mono fun z hz => by
      simp only [Function.mem_support] at hz ⊢
      contrapose! hz; simp [hz]
  exact (a4.integrable_of_hasCompactSupport s1).add (a7.integrable_of_hasCompactSupport s2)

/-- Pointwise bound of the energy density in the ground state representation. -/
theorem density_le (g : Geom V s) {h : ℝ → ℝ} (hh : ContDiff ℝ ∞ h)
    (h0 : ∀ t ≤ Real.log g.R₀, h t = 0) (z : E6) :
    g.Ψ z ^ 2 * ‖∇ (rad h) z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * rad h z ^ 2
      ≤ rad (fun t => Real.exp (-(2 * t)) * (deriv h t ^ 2 - s ^ 2 * h t ^ 2)) z * g.Ψ z ^ 2
        + g.C * (tube g.a).indicator
            (fun z => rad (fun t => Real.exp (-(2 * t)) * h t ^ 2) z * g.Ψ z ^ 2) z := by
  have hR : 0 < g.R₀ := lt_of_lt_of_le one_pos g.R₀_ge
  have hd0 := deriv_zero_left (hh.of_le (by exact_mod_cast le_top)) h0
  rcases lt_or_ge ‖z‖ g.R₀ with hz | hz
  · have h1 : rad h z = 0 := rad_eventually_zero g.log_nonneg h0 z (by rwa [Real.exp_log hR])
    have h2 : rad h =ᶠ[𝓝 z] fun _ => 0 := by
      filter_upwards [(isOpen_lt continuous_norm continuous_const).mem_nhds hz] with w hw
      exact rad_eventually_zero g.log_nonneg h0 w (by rwa [Real.exp_log hR])
    have h3 : ∇ (rad h) z = 0 := by rw [h2.gradient_eq]; exact gradient_fun_const _ _
    have h4 : h (Real.log ‖z‖) = 0 := h1
    have h5 : deriv h (Real.log ‖z‖) = 0 := by
      apply hd0
      rcases eq_or_ne z 0 with rfl | hne
      · simpa using g.log_nonneg
      · exact Real.log_le_log (norm_pos_iff.2 hne) hz.le
    have h6 : (tube g.a).indicator
        (fun z => rad (fun t => Real.exp (-(2 * t)) * h t ^ 2) z * g.Ψ z ^ 2) z = 0 := by
      refine indicator_apply_eq_zero.2 fun _ => ?_
      simp [rad, h4]
    rw [h1, h3, h6]
    simp [rad, h4, h5]
  · have hn : 0 < ‖z‖ := lt_of_lt_of_le hR hz
    have hz0 : z ≠ 0 := norm_pos_iff.1 hn
    have he : Real.exp (-(2 * Real.log ‖z‖)) = 1 / ‖z‖ ^ 2 := by
      rw [Real.exp_neg, two_mul, Real.exp_add, Real.exp_log hn, one_div, sq]
    have h1 := (abs_le.1 (g.hopΨ z hz)).2
    have hP := g.posΨ z
    rw [norm_grad_rad hz0 (hh.differentiable (by simp) _)]
    have h2 : Hop V g.Ψ z ≤ -(s ^ 2 / ‖z‖ ^ 2 * g.Ψ z)
        + (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z) z := by linarith
    have h3 : Hop V g.Ψ z * (g.Ψ z * rad h z ^ 2) ≤ (-(s ^ 2 / ‖z‖ ^ 2 * g.Ψ z)
        + (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z) z) * (g.Ψ z * rad h z ^ 2) :=
      mul_le_mul_of_nonneg_right h2 (by positivity)
    have h4 : (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z) z * (g.Ψ z * rad h z ^ 2)
        = g.C * (tube g.a).indicator
            (fun z => rad (fun t => Real.exp (-(2 * t)) * h t ^ 2) z * g.Ψ z ^ 2) z := by
      by_cases hzt : z ∈ tube g.a
      · rw [indicator_of_mem hzt, indicator_of_mem hzt]
        simp only [rad, he]
        ring
      · rw [indicator_of_notMem hzt, indicator_of_notMem hzt]; ring
    rw [← h4]
    simp only [rad, he] at h3 ⊢
    have h5 : g.Ψ z ^ 2 * (deriv h (Real.log ‖z‖) ^ 2 / ‖z‖ ^ 2)
        + -(s ^ 2 / ‖z‖ ^ 2 * g.Ψ z) * (g.Ψ z * h (Real.log ‖z‖) ^ 2)
        = 1 / ‖z‖ ^ 2 * (deriv h (Real.log ‖z‖) ^ 2 - s ^ 2 * h (Real.log ‖z‖) ^ 2) * g.Ψ z ^ 2 := by
      ring
    rw [← h5]
    linarith

/-- Energy of `Ψ · h(log ‖z‖)` for `h` supported in `[T, ∞)`. -/
theorem en6_rad_le (hV : Continuous V) (g : Geom V s) {h : ℝ → ℝ} (hh : ContDiff ℝ ∞ h)
    (hc : HasCompactSupport h) {T : ℝ} (hT : Real.log g.R₀ ≤ T) (h0 : ∀ t ≤ T, h t = 0) :
    en6 V (fun z => g.Ψ z * rad h z) (fun z => g.Ψ z * rad h z)
      ≤ g.v * ((∫ t, deriv h t ^ 2) - s ^ 2 * ∫ t, h t ^ 2)
        + Real.exp (-T) * (g.C * ((∫ t, deriv h t ^ 2) + (s ^ 2 + g.C) * ∫ t, h t ^ 2)) := by
  have h0' : ∀ t ≤ Real.log g.R₀, h t = 0 := fun t ht => h0 t (ht.trans hT)
  have hh1 : ContDiff ℝ 1 h := hh.of_le (by exact_mod_cast le_top)
  have hd0 := deriv_zero_left hh1 h0
  have hd0' := deriv_zero_left hh1 h0'
  have hdc : Continuous (deriv h) := hh1.continuous_deriv le_rfl
  have hC : 0 ≤ g.C := zero_le_one.trans g.C_ge
  have hrad : ContDiff ℝ ∞ (rad h) := rad_contDiff (n := ⊤) hh g.log_nonneg h0'
  have hrad1 : ContDiff ℝ 1 (rad h) := hrad.of_le (by exact_mod_cast le_top)
  have hΨ2 : ContDiff ℝ 2 g.Ψ := by exact_mod_cast contDiff_infty.1 g.smoothΨ 2
  obtain ⟨X, hX⟩ : ∃ X, ∀ t, X ≤ t → h t = 0 := by
    obtain ⟨r, hr⟩ := hc.isCompact.isBounded.subset_closedBall 0
    refine ⟨r + 1, fun t ht => ?_⟩
    by_contra hne
    have := hr (subset_tsupport h (Function.mem_support.2 hne))
    rw [mem_closedBall_zero_iff, Real.norm_eq_abs] at this
    linarith [le_abs_self t]
  have hradc : HasCompactSupport (rad h) := rad_compact hX
  -- square integrability on the line
  have ih : Integrable fun t => h t ^ 2 := int_sq hh.continuous hc
  have id : Integrable fun t => deriv h t ^ 2 := int_sq hdc hc.deriv
  set G : ℝ → ℝ := fun t => Real.exp (-(2 * t)) * (deriv h t ^ 2 - s ^ 2 * h t ^ 2) with hG
  set F : ℝ → ℝ := fun t => Real.exp (-(2 * t)) * h t ^ 2 with hF
  have hexp : Continuous fun t : ℝ => Real.exp (-(2 * t)) := by fun_prop
  have hGc : Continuous G := hexp.mul ((hdc.pow 2).sub (continuous_const.mul (hh.continuous.pow 2)))
  have hFc : Continuous F := hexp.mul (hh.continuous.pow 2)
  have hee : ∀ t : ℝ, Real.exp (-(2 * t)) * Real.exp (2 * t) = 1 := fun t => by
    rw [← Real.exp_add]; simp
  have hee' : ∀ t : ℝ, Real.exp (-(2 * t)) * Real.exp t = Real.exp (-t) := fun t => by
    rw [← Real.exp_add]; congr 1; ring
  have hGe : ∀ t, G t * Real.exp (2 * t) = deriv h t ^ 2 - s ^ 2 * h t ^ 2 := fun t => by
    simp only [hG]
    rw [mul_right_comm, hee, one_mul]
  have hFe : ∀ t, F t * Real.exp t = Real.exp (-t) * h t ^ 2 := fun t => by
    simp only [hF]
    rw [mul_right_comm, hee']
  have hFe_le : ∀ t, F t * Real.exp t ≤ Real.exp (-T) * h t ^ 2 := fun t => by
    rw [hFe]
    rcases le_total t T with ht | ht
    · simp [h0 t ht]
    · exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) (sq_nonneg _)
  have hGe_le : ∀ t, |G t| * Real.exp t
      ≤ Real.exp (-T) * (deriv h t ^ 2 + s ^ 2 * h t ^ 2) := fun t => by
    have e1 : |G t| * Real.exp t = Real.exp (-t) * |deriv h t ^ 2 - s ^ 2 * h t ^ 2| := by
      simp only [hG]
      rw [abs_mul, abs_of_pos (Real.exp_pos _), mul_right_comm, hee']
    rw [e1]
    rcases le_total t T with ht | ht
    · simp [h0 t ht, hd0 t ht]
    · refine mul_le_mul (Real.exp_le_exp.2 (by linarith)) ?_ (abs_nonneg _) (Real.exp_pos _).le
      rw [abs_le]
      constructor <;> nlinarith [sq_nonneg (deriv h t), sq_nonneg (h t), sq_nonneg (s * h t)]
  have iGe : Integrable fun t => G t * Real.exp (2 * t) := by
    simp only [hGe]; exact id.sub (ih.const_mul _)
  have iFe : Integrable fun t => F t * Real.exp t := by
    have h1 : Continuous fun t => F t * Real.exp t := hFc.mul Real.continuous_exp
    refine h1.integrable_of_hasCompactSupport (hc.mono fun t ht => ?_)
    simp only [Function.mem_support, hF] at ht ⊢
    contrapose! ht; simp [ht]
  have hG0 : ∀ t ≤ Real.log g.R₀, G t = 0 := fun t ht => by simp [hG, h0' t ht, hd0' t ht]
  have hF0 : ∀ t ≤ Real.log g.R₀, F t = 0 := fun t ht => by simp [hF, h0' t ht]
  have hFpos : ∀ t, 0 ≤ F t := fun t => by positivity
  obtain ⟨j1, b1⟩ := g.radial_log hGc hG0 iGe
  obtain ⟨j2, b2⟩ := g.tube_log hFc hFpos hF0 iFe
  have j3 := (integrable_indicator_iff (tube_measurable g.a)).2 j2
  -- the ground state representation
  rw [en6_ground hV hΨ2 hrad1 hradc]
  have iL := density_int hV hΨ2 hrad1 hradc
  have key := integral_mono iL (j1.add (j3.const_mul g.C)) (density_le g hh h0')
  have split : ∫ z, ((fun z => rad G z * g.Ψ z ^ 2)
      + fun z => g.C * (tube g.a).indicator (fun z => rad F z * g.Ψ z ^ 2) z) z
      = (∫ z, rad G z * g.Ψ z ^ 2) + g.C * ∫ z in tube g.a, rad F z * g.Ψ z ^ 2 := by
    rw [integral_add' j1 (j3.const_mul g.C), integral_const_mul,
      integral_indicator (tube_measurable g.a)]
  have key2 : ∫ z, (g.Ψ z ^ 2 * ‖∇ (rad h) z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * rad h z ^ 2)
      ≤ (∫ z, rad G z * g.Ψ z ^ 2) + g.C * ∫ z in tube g.a, rad F z * g.Ψ z ^ 2 := by
    rw [← split]; exact key
  have c1 : ∫ t, G t * Real.exp (2 * t) = (∫ t, deriv h t ^ 2) - s ^ 2 * ∫ t, h t ^ 2 := by
    simp only [hGe]
    rw [integral_sub id (ih.const_mul _), integral_const_mul]
  have c2 : ∫ t, |G t| * Real.exp t
      ≤ Real.exp (-T) * ((∫ t, deriv h t ^ 2) + s ^ 2 * ∫ t, h t ^ 2) := by
    have := integral_mono_of_nonneg (μ := volume)
      (Eventually.of_forall fun t => mul_nonneg (abs_nonneg (G t)) (Real.exp_pos t).le)
      ((id.add (ih.const_mul (s ^ 2))).const_mul (Real.exp (-T)))
      (Eventually.of_forall hGe_le)
    rw [integral_const_mul] at this
    have e : ∫ t, ((fun t => deriv h t ^ 2) + fun t => s ^ 2 * h t ^ 2) t
        = (∫ t, deriv h t ^ 2) + s ^ 2 * ∫ t, h t ^ 2 := by
      rw [integral_add' id (ih.const_mul _), integral_const_mul]
    rw [← e]
    exact this
  have c3 : ∫ t, F t * Real.exp t ≤ Real.exp (-T) * ∫ t, h t ^ 2 := by
    rw [← integral_const_mul]
    exact integral_mono iFe (ih.const_mul _) hFe_le
  have b1' := (abs_le.1 b1).2
  rw [c1] at b1'
  have d2 := mul_le_mul_of_nonneg_left c2 hC
  have d3 := mul_le_mul_of_nonneg_left (b2.trans (mul_le_mul_of_nonneg_left c3 hC)) hC
  calc _ ≤ _ := key2
    _ ≤ g.v * ((∫ t, deriv h t ^ 2) - s ^ 2 * ∫ t, h t ^ 2)
        + g.C * (Real.exp (-T) * ((∫ t, deriv h t ^ 2) + s ^ 2 * ∫ t, h t ^ 2))
        + g.C * (g.C * (Real.exp (-T) * ∫ t, h t ^ 2)) := by linarith
    _ = _ := by ring

end single

/-! ### Separation of the supports -/

theorem sep {h₁ h₂ : ℝ → ℝ} {a b : ℝ} (hab : a < b) (hb : 0 ≤ b) (h1 : ∀ t, a ≤ t → h₁ t = 0)
    (h2 : ∀ t ≤ b, h₂ t = 0) (z : E6) :
    rad h₁ =ᶠ[𝓝 z] (fun _ => 0) ∨ rad h₂ =ᶠ[𝓝 z] (fun _ => 0) := by
  rcases lt_or_ge ‖z‖ (Real.exp b) with hz | hz
  · right
    filter_upwards [(isOpen_lt continuous_norm continuous_const).mem_nhds hz] with w hw
    exact rad_eventually_zero hb h2 w hw
  · left
    have hz' : Real.exp a < ‖z‖ := lt_of_lt_of_le (Real.exp_lt_exp.2 hab) hz
    filter_upwards [(isOpen_lt continuous_const continuous_norm).mem_nhds hz'] with w hw
    apply h1
    exact (Real.le_log_iff_exp_le ((Real.exp_pos a).trans hw)).2 (le_of_lt hw)

theorem en6_zero {V : Space → ℝ} {Θ κ₁ κ₂ : E6 → ℝ}
    (h : ∀ z, κ₁ =ᶠ[𝓝 z] (fun _ => 0) ∨ κ₂ =ᶠ[𝓝 z] (fun _ => 0)) :
    en6 V (fun z => Θ z * κ₁ z) (fun z => Θ z * κ₂ z) = 0 := by
  have aux : ∀ {κ : E6 → ℝ} {z : E6}, κ =ᶠ[𝓝 z] (fun _ => 0) →
      ∇ (fun z => Θ z * κ z) z = 0 := fun {κ z} hk => by
    have : (fun z => Θ z * κ z) =ᶠ[𝓝 z] fun _ => 0 := by
      filter_upwards [hk] with w hw
      rw [hw, mul_zero]
    rw [this.gradient_eq]; exact gradient_fun_const _ _
  unfold en6
  rw [← integral_zero E6 ℝ]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  rcases h z with hk | hk
  · simp only [aux hk, hk.eq_of_nhds, inner_zero_left]; ring
  · simp only [aux hk, hk.eq_of_nhds, inner_zero_right]; ring

theorem ip6_zero {Θ κ₁ κ₂ : E6 → ℝ}
    (h : ∀ z, κ₁ =ᶠ[𝓝 z] (fun _ => 0) ∨ κ₂ =ᶠ[𝓝 z] (fun _ => 0)) :
    ip6 (fun z => Θ z * κ₁ z) (fun z => Θ z * κ₂ z) = 0 := by
  unfold ip6
  rw [← integral_zero E6 ℝ]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  rcases h z with hk | hk
  · simp only [hk.eq_of_nhds]; ring
  · simp only [hk.eq_of_nhds]; ring

end TrialNeg

theorem lev6_neg {V : Space → ℝ} (hV : IsCritical V) {s : ℝ} (hs : 0 < s) (g : Geom V s) (n : ℕ) :
    lev6 V n < 0 := by
  have hVc : Continuous V := hV.smooth.continuous
  obtain ⟨M, hM0, hM⟩ : ∃ M : ℝ, 0 ≤ M ∧ ∀ x, -M ≤ 3 * V x := by
    obtain ⟨C, hC⟩ := hV.compact.exists_bound_of_continuous hVc
    refine ⟨3 * C, by linarith [(norm_nonneg _).trans (hC 0)], fun x => ?_⟩
    have := (abs_le.1 (hC x)).1
    linarith
  obtain ⟨h₀, L, hL, hh, hc, hl, hr, hA⟩ := TrialNeg.exists_profile hs
  -- far out the energy is negative
  obtain ⟨T₀, hT₀, hfar⟩ : ∃ T₀, Real.log g.R₀ ≤ T₀ ∧ ∀ T, T₀ ≤ T →
      g.v * ((∫ t, deriv h₀ t ^ 2) - s ^ 2 * ∫ t, h₀ t ^ 2)
        + Real.exp (-T) * (g.C * ((∫ t, deriv h₀ t ^ 2) + (s ^ 2 + g.C) * ∫ t, h₀ t ^ 2)) < 0 := by
    have h1 := (Real.tendsto_exp_neg_atTop_nhds_zero.mul_const
      (g.C * ((∫ t, deriv h₀ t ^ 2) + (s ^ 2 + g.C) * ∫ t, h₀ t ^ 2))).const_add
        (g.v * ((∫ t, deriv h₀ t ^ 2) - s ^ 2 * ∫ t, h₀ t ^ 2))
    have h2 : g.v * ((∫ t, deriv h₀ t ^ 2) - s ^ 2 * ∫ t, h₀ t ^ 2) + 0 *
        (g.C * ((∫ t, deriv h₀ t ^ 2) + (s ^ 2 + g.C) * ∫ t, h₀ t ^ 2)) < 0 := by
      have := mul_neg_of_pos_of_neg g.v_pos (sub_neg.2 hA)
      linarith
    obtain ⟨T₁, hT₁⟩ := eventually_atTop.1 (h1.eventually_lt_const h2)
    exact ⟨max T₁ (Real.log g.R₀), le_max_right _ _, fun T hT => hT₁ T ((le_max_left _ _).trans hT)⟩
  have hT0 : 0 ≤ T₀ := g.log_nonneg.trans hT₀
  let T : Fin (n + 1) → ℝ := fun j => T₀ + (j : ℕ) * (L + 1)
  have hTge : ∀ j, T₀ ≤ T j := fun j => by
    have : 0 ≤ ((j : ℕ) : ℝ) * (L + 1) := by positivity
    simp only [T]; linarith
  have hTlt : ∀ i j : Fin (n + 1), i < j → T i + L < T j := fun i j hij => by
    have h1 : ((i : ℕ) : ℝ) + 1 ≤ ((j : ℕ) : ℝ) := by exact_mod_cast hij
    have h2 := mul_le_mul_of_nonneg_right h1 (by linarith : 0 ≤ L + 1)
    simp only [T]; linarith
  let h : Fin (n + 1) → ℝ → ℝ := fun j t => h₀ (t - T j)
  have hhs : ∀ j, ContDiff ℝ ∞ (h j) := fun j => hh.comp (contDiff_id.sub contDiff_const)
  have hhl : ∀ j, ∀ t ≤ T j, h j t = 0 := fun j t ht => hl _ (by linarith)
  have hhr : ∀ j, ∀ t, T j + L ≤ t → h j t = 0 := fun j t ht => hr _ (by linarith)
  have hhc : ∀ j, HasCompactSupport (h j) := fun j =>
    hc.comp_homeomorph (Homeomorph.subRight (T j))
  have hh0 : ∀ j, ∀ t ≤ Real.log g.R₀, h j t = 0 := fun j t ht =>
    hhl j t (ht.trans (hT₀.trans (hTge j)))
  let u : Fin (n + 1) → D6 := fun j =>
    ⟨fun z => g.Ψ z * rad (h j) z, g.mul_rad_mem (hhs j) (hhc j) g.log_nonneg (hh0 j)⟩
  have hsep : ∀ i j, i ≠ j → ∀ z : E6,
      rad (h i) =ᶠ[𝓝 z] (fun _ => 0) ∨ rad (h j) =ᶠ[𝓝 z] (fun _ => 0) := fun i j hij z => by
    rcases lt_or_gt_of_ne hij with hlt | hlt
    · exact TrialNeg.sep (hTlt i j hlt) (hT0.trans (hTge j)) (hhr i) (hhl j) z
    · exact (TrialNeg.sep (hTlt j i hlt) (hT0.trans (hTge i)) (hhr j) (hhl i) z).symm
  rw [lev6_eq_absLevel hVc]
  refine TrialNeg.absLevel_neg (bF hVc) sF ?_ ?_ ?_ hM0 ?_ u ?_ ?_ ?_
  · intro x y; rw [bF_apply, bF_apply, Forms.en6_comm]
  · intro x y; rw [sF_apply, sF_apply, Forms.ip6_comm]
  · intro x hx
    rw [sF_apply]
    exact ip6_self_pos x.2 fun h => hx (Subtype.ext h)
  · intro x
    rw [bF_apply, sF_apply]
    have h1 := en6_lower hVc hM x.2
    have h2 : 0 ≤ ∫ z, ‖∇ (x : E6 → ℝ) z‖ ^ 2 := integral_nonneg fun z => sq_nonneg _
    linarith
  · intro i j hij
    rw [bF_apply]
    exact TrialNeg.en6_zero (hsep i j hij)
  · intro i j hij
    rw [sF_apply]
    exact TrialNeg.ip6_zero (hsep i j hij)
  · intro j
    rw [bF_apply]
    have h1 := TrialNeg.en6_rad_le hVc g (hhs j) (hhc j) (hT₀.trans (hTge j)) (hhl j)
    have e1 : ∫ t, h j t ^ 2 = ∫ t, h₀ t ^ 2 :=
      integral_sub_right_eq_self (fun t => h₀ t ^ 2) (T j)
    have e2 : ∫ t, deriv (h j) t ^ 2 = ∫ t, deriv h₀ t ^ 2 := by
      have : ∀ t, deriv (h j) t = deriv h₀ (t - T j) := fun t => deriv_comp_sub_const h₀ (T j) t
      simp only [this]
      exact integral_sub_right_eq_self (fun t => deriv h₀ t ^ 2) (T j)
    rw [e1, e2] at h1
    exact lt_of_le_of_lt h1 (hfar _ (hTge j))

end Efimov

end


section

/-! The min-max values tend to zero, and approximate eigenfunctions with small eigenvalue have
little mass in any fixed ball.

First theorem: `Ψ` is smooth and positive on all of `E6`, so every test function is `Ψ κ` and the
ground state representation bounds the form below by the integral of `(H Ψ / Ψ) χ²`. The quotient is at
least `-δ` outside a large ball and bounded inside. A subspace of large dimension contains a
nonzero function whose averages over finitely many given sets vanish, and `finite_rank_approx`
makes its mass in the ball small.

Second theorem: approximate eigenfunctions with well separated eigenvalues are almost orthogonal,
so by a Bessel inequality only boundedly many of them have a large average over a fixed set. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace Effect

/-! ### Auxiliary facts on test functions -/

theorem two_le_infty : (2 : WithTop ℕ∞) ≤ ∞ := by
  have h : ((2 : ℕ∞) : WithTop ℕ∞) ≤ ((⊤ : ℕ∞) : WithTop ℕ∞) := WithTop.coe_le_coe.2 le_top
  exact h

theorem sq_integrable {ψ : E6 → ℝ} (h : ψ ∈ D6) : Integrable (fun z => ψ z ^ 2) := by
  have h1 : Continuous fun z => ψ z ^ 2 := h.1.continuous.pow 2
  refine h1.integrable_of_hasCompactSupport ?_
  exact h.2.1.comp_left (g := fun x : ℝ => x ^ 2) (by norm_num)

theorem ip6_self (ψ : E6 → ℝ) : ip6 ψ ψ = ∫ z, ψ z ^ 2 := by
  unfold ip6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only; ring

theorem ip6_symm (ψ χ : E6 → ℝ) : ip6 ψ χ = ip6 χ ψ := by
  unfold ip6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only; ring

theorem en6_symm (V : Space → ℝ) (ψ χ : E6 → ℝ) : en6 V ψ χ = en6 V χ ψ := by
  unfold en6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only
  rw [real_inner_comm]; ring

/-- The Dirichlet integral written with the Frechet derivative. -/
theorem dirichlet_le {V : Space → ℝ} (hV : Continuous V) {M : ℝ} (hM : ∀ x, -M ≤ 3 * V x)
    {ψ : E6 → ℝ} (h : ψ ∈ D6) :
    ∫ z, ‖fderiv ℝ ψ z‖ ^ 2 ≤ en6 V ψ ψ + M * ip6 ψ ψ := by
  have h1 := en6_lower hV hM h
  simpa only [norm_grad] using h1

theorem exists_lower {V : Space → ℝ} (hV : IsCritical V) : ∃ M, 0 ≤ M ∧ ∀ x, -M ≤ 3 * V x := by
  obtain ⟨B, hB⟩ := hV.compact.exists_bound_of_continuous hV.smooth.continuous
  refine ⟨3 * B, ?_, fun x => ?_⟩
  · have := (norm_nonneg _).trans (hB 0)
    linarith
  · have h1 := hB x
    rw [Real.norm_eq_abs] at h1
    have h2 := (abs_le.1 h1).1
    linarith

/-! ### Lower bound of the form -/

theorem hop_ge {V : Space → ℝ} {s : ℝ} (g : Geom V s) {z : E6} (hz : g.R₀ ≤ ‖z‖) :
    -((s ^ 2 + g.C) / ‖z‖ ^ 2) * g.Ψ z ≤ Hop V g.Ψ z := by
  have h1 := g.hopΨ z hz
  have hC : 0 ≤ g.C := zero_le_one.trans g.C_ge
  have h2 : (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z) z ≤ g.C / ‖z‖ ^ 2 * g.Ψ z := by
    refine indicator_apply_le' (fun _ => le_rfl) fun _ => ?_
    have := (g.posΨ z).le
    positivity
  have h3 := (abs_le.1 (h1.trans h2)).1
  have e : -((s ^ 2 + g.C) / ‖z‖ ^ 2) * g.Ψ z
      = -(g.C / ‖z‖ ^ 2 * g.Ψ z) - s ^ 2 / ‖z‖ ^ 2 * g.Ψ z := by ring
  rw [e]; linarith

theorem hop_ge_ball {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) (R : ℝ) :
    ∃ B, 0 ≤ B ∧ ∀ z : E6, ‖z‖ ≤ R → -B * g.Ψ z ≤ Hop V g.Ψ z := by
  have hc : Continuous fun z => Hop V g.Ψ z / g.Ψ z :=
    (Hop_continuous hV (g.smoothΨ.of_le two_le_infty)).div g.smoothΨ.continuous
      fun z => (g.posΨ z).ne'
  obtain ⟨B, hB⟩ := (isCompact_closedBall (0 : E6) R).exists_bound_of_continuousOn hc.continuousOn
  refine ⟨max B 0, le_max_right _ _, fun z hz => ?_⟩
  have h1 := hB z (by simpa using hz)
  rw [Real.norm_eq_abs] at h1
  have h2 := (abs_le.1 (h1.trans (le_max_left B 0))).1
  rwa [le_div_iff₀ (g.posΨ z)] at h2

theorem en6_ge {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) {δ : ℝ} (hδ : 0 < δ) :
    ∃ R B, 0 ≤ B ∧ ∀ χ ∈ D6,
      -(δ * ip6 χ χ) - B * ∫ z in Metric.ball (0 : E6) R, χ z ^ 2 ≤ en6 V χ χ := by
  have hC : 0 ≤ g.C := zero_le_one.trans g.C_ge
  have hq : 0 ≤ (s ^ 2 + g.C) / δ := by positivity
  set R : ℝ := g.R₀ + (s ^ 2 + g.C) / δ with hR
  have hR0 : g.R₀ ≤ R := by linarith
  have hR1 : 1 ≤ R := g.R₀_ge.trans hR0
  have hR2 : s ^ 2 + g.C ≤ δ * R ^ 2 := by
    have h1 : (s ^ 2 + g.C) / δ ≤ R := by have := g.R₀_ge; linarith
    have h2 : R ≤ R ^ 2 := by nlinarith
    have h3 := (div_le_iff₀ hδ).1 (h1.trans h2)
    linarith
  obtain ⟨B, hB, hBR⟩ := hop_ge_ball hV g R
  refine ⟨R, B, hB, fun χ hχ => ?_⟩
  have hκ1 : ContDiff ℝ ∞ fun z => χ z / g.Ψ z := hχ.1.div g.smoothΨ fun z => (g.posΨ z).ne'
  have hκ2 : HasCompactSupport fun z => χ z / g.Ψ z := by
    have h1 : HasCompactSupport fun z => χ z * (g.Ψ z)⁻¹ := hχ.2.1.mul_right
    simpa only [div_eq_mul_inv] using h1
  have hgr := en6_ground hV (Θ := g.Ψ) (κ := fun z => χ z / g.Ψ z)
    (g.smoothΨ.of_le two_le_infty) (hκ1.of_le (by exact_mod_cast le_top)) hκ2
  have e1 : (fun z => g.Ψ z * (χ z / g.Ψ z)) = χ := by
    ext z; exact mul_div_cancel₀ _ (g.posΨ z).ne'
  rw [e1] at hgr
  have i1 := sq_integrable hχ
  have i4 : Integrable fun z => -(δ * χ z ^ 2) := (i1.const_mul δ).neg
  have i2 : Integrable ((Metric.ball (0 : E6) R).indicator fun z => χ z ^ 2) :=
    i1.indicator Metric.isOpen_ball.measurableSet
  have i3 : Integrable fun z => g.Ψ z ^ 2 * ‖∇ (fun z => χ z / g.Ψ z) z‖ ^ 2
      + Hop V g.Ψ z * g.Ψ z * (χ z / g.Ψ z) ^ 2 := by
    refine Integrable.add ?_ ?_
    · refine Continuous.integrable_of_hasCompactSupport ?_ ?_
      · exact (g.smoothΨ.continuous.pow 2).mul
          ((grad_continuous (hκ1.of_le (by exact_mod_cast le_top))).norm.pow 2)
      · exact ((grad_compact hκ2).comp_left (g := fun v => ‖v‖ ^ 2) (by simp)).mul_left
    · refine Continuous.integrable_of_hasCompactSupport ?_ ?_
      · exact ((Hop_continuous hV (g.smoothΨ.of_le two_le_infty)).mul
          g.smoothΨ.continuous).mul (hκ1.continuous.pow 2)
      · exact (hκ2.comp_left (g := fun x : ℝ => x ^ 2) (by norm_num)).mul_left
  rw [hgr, ip6_self, ← integral_indicator Metric.isOpen_ball.measurableSet, ← integral_const_mul,
    ← integral_const_mul, ← integral_neg, ← integral_sub i4 (i2.const_mul B)]
  refine integral_mono (i4.sub (i2.const_mul B)) i3 fun z => ?_
  have hp := g.posΨ z
  have e2 : Hop V g.Ψ z * g.Ψ z * (χ z / g.Ψ z) ^ 2 = Hop V g.Ψ z / g.Ψ z * χ z ^ 2 := by
    field_simp
  have h0 : 0 ≤ g.Ψ z ^ 2 * ‖∇ (fun z => χ z / g.Ψ z) z‖ ^ 2 := by positivity
  have h4 : 0 ≤ χ z ^ 2 := sq_nonneg _
  simp only [e2]
  by_cases hz : z ∈ Metric.ball (0 : E6) R
  · rw [indicator_of_mem hz]
    have hz' : ‖z‖ ≤ R := by
      have : ‖z‖ < R := by simpa using hz
      exact this.le
    have h1 : -B ≤ Hop V g.Ψ z / g.Ψ z := (le_div_iff₀ hp).2 (hBR z hz')
    have h2 := mul_le_mul_of_nonneg_right h1 h4
    have h3 : 0 ≤ δ * χ z ^ 2 := by positivity
    linarith
  · rw [indicator_of_notMem hz]
    have hz' : R ≤ ‖z‖ := by simpa using hz
    have hz0 : 0 < ‖z‖ := by linarith
    have h1 : -((s ^ 2 + g.C) / ‖z‖ ^ 2) ≤ Hop V g.Ψ z / g.Ψ z :=
      (le_div_iff₀ hp).2 (hop_ge g (hR0.trans hz'))
    have h5 : (s ^ 2 + g.C) / ‖z‖ ^ 2 ≤ δ := by
      rw [div_le_iff₀ (by positivity)]
      refine hR2.trans ?_
      gcongr
    have h2 := mul_le_mul_of_nonneg_right h1 h4
    have h3 := mul_le_mul_of_nonneg_right h5 h4
    linarith

/-! ### A vector of a large subspace with vanishing averages -/

theorem integrable_of_mem {ψ : E6 → ℝ} (h : ψ ∈ D6) : Integrable ψ :=
  h.1.continuous.integrable_of_hasCompactSupport h.2.1

/-- The integral over a set as a linear functional on a space of test functions. -/
noncomputable def avg {S : Submodule ℝ (E6 → ℝ)} (hS : S ≤ D6) (A : Set E6) : S →ₗ[ℝ] ℝ where
  toFun χ := ∫ z in A, (χ : E6 → ℝ) z
  map_add' χ χ' :=
    integral_add (integrable_of_mem (hS χ.2)).integrableOn (integrable_of_mem (hS χ'.2)).integrableOn
  map_smul' c _ := integral_const_mul c _

theorem exists_avg_zero {S : Submodule ℝ (E6 → ℝ)} (hS : S ≤ D6) {n N : ℕ}
    (hfin : Module.finrank ℝ S = n + 1) (hn : N ≤ n) (A : Fin N → Set E6) :
    ∃ χ ∈ S, χ ≠ 0 ∧ ∀ i, ∫ z in A i, χ z = 0 := by
  have : Module.Finite ℝ S := Module.finite_of_finrank_pos (by omega)
  have h1 : LinearMap.ker (LinearMap.pi fun i => avg hS (A i)) ≠ ⊥ := by
    refine LinearMap.ker_ne_bot_of_finrank_lt ?_
    rw [hfin, Module.finrank_fin_fun]; omega
  obtain ⟨χ, hχ, hχ0⟩ := (Submodule.ne_bot_iff _).1 h1
  refine ⟨χ, χ.2, fun h => hχ0 (Subtype.ext h), fun i => ?_⟩
  have h2 := congrFun (LinearMap.mem_ker.1 hχ) i
  simpa [avg] using h2

/-- The min-max values are bounded below by `-δ` from some index on. -/
theorem lev6_ge {V : Space → ℝ} (hV : IsCritical V) {s : ℝ} (g : Geom V s)
    (hneg : ∀ n, lev6 V n < 0) {δ : ℝ} (hδ : 0 < δ) : ∃ N : ℕ, ∀ n, N ≤ n → -δ ≤ lev6 V n := by
  have hVc := hV.smooth.continuous
  obtain ⟨M, hM0, hM⟩ := exists_lower hV
  obtain ⟨R, B, hB, hR⟩ := en6_ge hVc g (half_pos hδ)
  have hε : 0 < δ / (2 * (B + 1) * (M + 1)) := by positivity
  obtain ⟨N, A, C₀, hC₀, hAm, hAb, hA⟩ := finite_rank_approx (E := E6) R hε
  refine ⟨N, fun n hn => ?_⟩
  refine le_csInf ?_ ?_
  · by_contra hne
    have h1 := hneg n
    rw [lev6, not_nonempty_iff_eq_empty.1 hne, Real.sInf_empty] at h1
    exact lt_irrefl _ h1
  · rintro E ⟨S, hS, hfin, hE⟩
    by_contra hlt
    have hlt' : E < -δ := not_le.1 hlt
    obtain ⟨χ, hχS, hχ0, hχA⟩ := exists_avg_zero hS hfin hn A
    have hχ := hS hχS
    have hpos := ip6_self_pos hχ hχ0
    have h1 := hE χ hχS
    have h2 := hR χ hχ
    have h3 := hA χ (hχ.1.of_le (by exact_mod_cast le_top)) hχ.2.1
    simp only [hχA] at h3
    have h4 := dirichlet_le hVc hM hχ
    have h5 : E * ip6 χ χ ≤ -δ * ip6 χ χ := mul_le_mul_of_nonneg_right hlt'.le hpos.le
    have h6 : ∫ z, ‖fderiv ℝ χ z‖ ^ 2 ≤ (M + 1) * ip6 χ χ := by nlinarith
    have h7 : ∫ z in Metric.ball (0 : E6) R, χ z ^ 2 ≤ δ / (2 * (B + 1)) * ip6 χ χ := by
      have h8 := mul_le_mul_of_nonneg_left h6 hε.le
      have e : δ / (2 * (B + 1) * (M + 1)) * ((M + 1) * ip6 χ χ) = δ / (2 * (B + 1)) * ip6 χ χ := by
        field_simp
      rw [e] at h8
      simpa using h3.trans (by simpa using h8)
    have h9 : B * ∫ z in Metric.ball (0 : E6) R, χ z ^ 2 < δ / 2 * ip6 χ χ := by
      have h10 := mul_le_mul_of_nonneg_left h7 hB
      have h11 : B * (δ / (2 * (B + 1)) * ip6 χ χ) < δ / 2 * ip6 χ χ := by
        rw [← mul_assoc]
        refine mul_lt_mul_of_pos_right ?_ hpos
        rw [← mul_div_assoc, div_lt_div_iff₀ (by positivity) (by norm_num)]
        nlinarith
      exact h10.trans_lt h11
    linarith

end Effect

theorem lev6_tendsto {V : Space → ℝ} (hV : IsCritical V) {s : ℝ} (g : Geom V s)
    (hneg : ∀ n, lev6 V n < 0) : Tendsto (lev6 V) atTop (𝓝 0) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨N, hN⟩ := Effect.lev6_ge hV g hneg (half_pos hε)
  refine ⟨N, fun n hn => ?_⟩
  rw [Real.dist_eq, sub_zero, abs_lt]
  have h1 := hN n hn
  have h2 := hneg n
  constructor <;> linarith

namespace Effect

/-! ### Almost orthogonality of approximate eigenfunctions -/

/-- Bessel inequality for almost orthonormal vectors. -/
theorem bessel_almost {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (e : F) {K : ℕ}
    (u : Fin K → F) {τ : ℝ} (h1 : ∀ j, ⟪u j, u j⟫_ℝ = 1)
    (h2 : ∀ j k, j ≠ k → |⟪u j, u k⟫_ℝ| ≤ τ) (hτ0 : 0 ≤ τ) (hτ : K * τ ≤ 1) :
    ∑ j, ⟪e, u j⟫_ℝ ^ 2 ≤ 2 * ‖e‖ ^ 2 := by
  set α : Fin K → ℝ := fun j => ⟪e, u j⟫_ℝ with hα
  set S : ℝ := ∑ j, α j ^ 2 with hS
  set w : F := ∑ j, α j • u j with hw
  have e1 : ⟪e, w⟫_ℝ = S := by
    rw [hw, inner_sum, hS]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [real_inner_smul_right, hα]; ring
  have e2 : ‖w‖ ^ 2 ≤ 2 * S := by
    rw [← real_inner_self_eq_norm_sq, hw, sum_inner]
    have h3 : ∀ j, ⟪α j • u j, ∑ k, α k • u k⟫_ℝ ≤ α j ^ 2 + τ * ∑ k, |α j| * |α k| := by
      intro j
      rw [inner_sum, ← Finset.add_sum_erase _ _ (Finset.mem_univ j)]
      have h4 : ⟪α j • u j, α j • u j⟫_ℝ = α j ^ 2 := by
        rw [real_inner_smul_left, real_inner_smul_right, h1]; ring
      rw [h4]
      gcongr
      calc ∑ k ∈ Finset.univ.erase j, ⟪α j • u j, α k • u k⟫_ℝ
          ≤ ∑ k ∈ Finset.univ.erase j, τ * (|α j| * |α k|) := by
            refine Finset.sum_le_sum fun k hk => ?_
            have hjk : j ≠ k := (Finset.ne_of_mem_erase hk).symm
            rw [real_inner_smul_left, real_inner_smul_right]
            calc α j * (α k * ⟪u j, u k⟫_ℝ) ≤ |α j * (α k * ⟪u j, u k⟫_ℝ)| := le_abs_self _
              _ = |⟪u j, u k⟫_ℝ| * (|α j| * |α k|) := by rw [abs_mul, abs_mul]; ring
              _ ≤ τ * (|α j| * |α k|) := by
                  refine mul_le_mul_of_nonneg_right (h2 j k hjk) (by positivity)
        _ ≤ ∑ k, τ * (|α j| * |α k|) :=
            Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset _ _)
              fun k _ _ => by positivity
        _ = τ * ∑ k, |α j| * |α k| := by rw [Finset.mul_sum]
    have h5 : ∑ j, ∑ k, |α j| * |α k| ≤ K * S := by
      rw [← Finset.sum_mul_sum, ← sq]
      have h6 := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := fun j => |α j|)
      simpa [sq_abs, hS] using h6
    have hS0 : 0 ≤ S := Finset.sum_nonneg fun j _ => sq_nonneg _
    calc ∑ j, ⟪α j • u j, ∑ k, α k • u k⟫_ℝ
        ≤ ∑ j, (α j ^ 2 + τ * ∑ k, |α j| * |α k|) := Finset.sum_le_sum fun j _ => h3 j
      _ = S + τ * ∑ j, ∑ k, |α j| * |α k| := by rw [Finset.sum_add_distrib, Finset.mul_sum]
      _ ≤ S + τ * (K * S) := by gcongr
      _ = S + (K * τ) * S := by ring
      _ ≤ S + 1 * S := by gcongr
      _ = 2 * S := by ring
  have h0 : 0 ≤ ‖e - (1 / 2 : ℝ) • w‖ ^ 2 := sq_nonneg _
  rw [norm_sub_sq_real, real_inner_smul_right, e1, norm_smul, mul_pow] at h0
  norm_num at h0
  linarith

/-- Two approximate eigenfunctions with well separated eigenvalues are almost orthogonal. -/
theorem almost_orth {V : Space → ℝ} {M lam lam' : ℝ} {ψ ψ' : E6 → ℝ}
    (h : ApproxEig V M lam ψ) (h' : ApproxEig V M lam' ψ') (h0 : 0 < lam') (hl : lam' ≤ lam / 2) :
    |ip6 ψ ψ'| ≤ 4 * √(M + 1) * lam ^ 9 := by
  have hl0 : 0 < lam := by linarith
  have hr : ∀ {μ : ℝ} {χ : E6 → ℝ}, 0 < μ → ApproxEig V M μ χ →
      √(en6 V χ χ + (M + 1) * ip6 χ χ) ≤ √(M + 1) := by
    intro μ χ hμ hχ
    refine Real.sqrt_le_sqrt ?_
    rw [hχ.self, hχ.norm]; linarith
  have h1 := (h.res ψ' h'.mem).trans
    (mul_le_mul_of_nonneg_left (hr h0 h') (by positivity : (0 : ℝ) ≤ lam ^ 10))
  have h2 := (h'.res ψ h.mem).trans
    (mul_le_mul_of_nonneg_left (hr hl0 h) (by positivity : (0 : ℝ) ≤ lam' ^ 10))
  rw [en6_symm V ψ' ψ, ip6_symm ψ' ψ] at h2
  have hp : lam' ^ 10 ≤ lam ^ 10 := pow_le_pow_left₀ h0.le (by linarith) 10
  have h3 : |(lam - lam') * ip6 ψ ψ'| ≤ 2 * (lam ^ 10 * √(M + 1)) := by
    have e : (lam - lam') * ip6 ψ ψ' = (en6 V ψ ψ' + lam * ip6 ψ ψ')
        - (en6 V ψ ψ' + lam' * ip6 ψ ψ') := by ring
    rw [e]
    have h4 := abs_sub (en6 V ψ ψ' + lam * ip6 ψ ψ') (en6 V ψ ψ' + lam' * ip6 ψ ψ')
    have h5 : lam' ^ 10 * √(M + 1) ≤ lam ^ 10 * √(M + 1) :=
      mul_le_mul_of_nonneg_right hp (Real.sqrt_nonneg _)
    linarith
  rw [abs_mul, abs_of_nonneg (by linarith : (0 : ℝ) ≤ lam - lam')] at h3
  have h6 : lam / 2 * |ip6 ψ ψ'| ≤ 2 * (lam ^ 10 * √(M + 1)) :=
    (mul_le_mul_of_nonneg_right (by linarith) (abs_nonneg _)).trans h3
  have h7 : lam / 2 * |ip6 ψ ψ'| ≤ lam / 2 * (4 * √(M + 1) * lam ^ 9) := by
    refine h6.trans (le_of_eq ?_); ring
  exact le_of_mul_le_mul_left h7 (by positivity)

/-- Successive choice of parameters that at least halve in every step. -/
theorem exists_seq_halving {P : ℝ → (E6 → ℝ) → Prop}
    (h : ∀ Λ : ℝ, 0 < Λ → ∃ lam ψ, 0 < lam ∧ lam < Λ ∧ P lam ψ) {Λ₁ : ℝ} (hΛ : 0 < Λ₁) :
    ∃ (lam : ℕ → ℝ) (ψ : ℕ → E6 → ℝ), (∀ n, 0 < lam n) ∧ (∀ n, lam n < Λ₁) ∧
      (∀ n, P (lam n) (ψ n)) ∧ ∀ m n, m < n → lam n ≤ lam m / 2 := by
  choose L u h1 h2 h3 using h
  let q : ℕ → {Λ : ℝ // 0 < Λ} := fun n =>
    Nat.rec ⟨Λ₁, hΛ⟩ (fun _ Λ => ⟨L Λ.1 Λ.2 / 2, half_pos (h1 Λ.1 Λ.2)⟩) n
  let lam : ℕ → ℝ := fun n => L (q n).1 (q n).2
  have hpos : ∀ n, 0 < lam n := fun n => h1 _ _
  have hstep : ∀ n, lam (n + 1) < lam n / 2 := fun n => h2 (q (n + 1)).1 (q (n + 1)).2
  have hanti : Antitone lam := antitone_nat_of_succ_le fun n => by
    have := hstep n; have := hpos n; linarith
  refine ⟨lam, fun n => u (q n).1 (q n).2, hpos, fun n => ?_, fun n => h3 _ _, fun m n hmn => ?_⟩
  · exact (hanti (Nat.zero_le n)).trans_lt (h2 (q 0).1 (q 0).2)
  · exact (hanti (Nat.succ_le_of_lt hmn)).trans (hstep m).le

/-! ### Weak convergence to zero -/

theorem memLp_two {ψ : E6 → ℝ} (h : ψ ∈ D6) : MemLp ψ 2 (volume : Measure E6) :=
  h.1.continuous.memLp_of_hasCompactSupport h.2.1

theorem inner_toLp {ψ χ : E6 → ℝ} (hψ : ψ ∈ D6) (hχ : χ ∈ D6) :
    ⟪(memLp_two hψ).toLp ψ, (memLp_two hχ).toLp χ⟫_ℝ = ip6 ψ χ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [(memLp_two hψ).coeFn_toLp, (memLp_two hχ).coeFn_toLp] with z h1 h2
  rw [h1, h2]
  simp [mul_comm]

/-- The averages of approximate eigenfunctions over a fixed bounded set tend to zero. -/
theorem weak {V : Space → ℝ} {M : ℝ} {A : Set E6} (hA : MeasurableSet A)
    (hAb : Bornology.IsBounded A) {η : ℝ} (hη : 0 < η) :
    ∃ Λ, 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ → ApproxEig V M lam ψ → (∫ z in A, ψ z) ^ 2 ≤ η := by
  by_contra hcon
  have hbad : ∀ Λ : ℝ, 0 < Λ → ∃ lam ψ, 0 < lam ∧ lam < Λ ∧
      (ApproxEig V M lam ψ ∧ η < (∫ z in A, ψ z) ^ 2) := by
    intro Λ hΛ
    by_contra h1
    refine hcon ⟨Λ, hΛ, fun lam ψ h2 h3 h4 => ?_⟩
    by_contra h5
    exact h1 ⟨lam, ψ, h2, h3, h4, not_le.1 h5⟩
  have hvol : volume A ≠ ⊤ := hAb.measure_lt_top.ne
  obtain ⟨K, hK⟩ := exists_nat_gt (2 * volume.real A / η)
  have hs : 0 ≤ √(M + 1) := Real.sqrt_nonneg _
  have hD : 0 < K * (4 * √(M + 1)) + 1 := by positivity
  obtain ⟨lam, ψ, hl0, hl1, hP, hhalf⟩ :=
    exists_seq_halving hbad (Λ₁ := (K * (4 * √(M + 1)) + 1)⁻¹) (inv_pos.2 hD)
  set τ : ℝ := 4 * √(M + 1) * (K * (4 * √(M + 1)) + 1)⁻¹ with hτ
  have hτ0 : 0 ≤ τ := by positivity
  have hτ1 : K * τ ≤ 1 := by
    rw [hτ, ← mul_assoc, ← div_eq_mul_inv, div_le_one hD]; linarith
  have hle1 : (K * (4 * √(M + 1)) + 1)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by
    have : 0 ≤ K * (4 * √(M + 1)) := by positivity
    linarith)
  have horth : ∀ m n, m < n → |ip6 (ψ m) (ψ n)| ≤ τ := by
    intro m n hmn
    refine (almost_orth (hP m).1 (hP n).1 (hl0 n) (hhalf m n hmn)).trans ?_
    rw [hτ]
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    calc lam m ^ 9 ≤ lam m ^ 1 :=
          pow_le_pow_of_le_one (hl0 m).le ((hl1 m).le.trans hle1) (by norm_num)
      _ = lam m := pow_one _
      _ ≤ _ := (hl1 m).le
  have hmem : ∀ n, ψ n ∈ D6 := fun n => (hP n).1.mem
  have hB := bessel_almost (indicatorConstLp 2 hA hvol (1 : ℝ))
    (fun j : Fin K => (memLp_two (hmem j)).toLp (ψ j)) (τ := τ)
    (fun j => (inner_toLp (hmem j) (hmem j)).trans (hP j).1.norm)
    (fun j k hjk => by
      rw [inner_toLp (hmem j) (hmem k)]
      rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hjk) with h1 | h1
      · exact horth _ _ h1
      · rw [ip6_symm]; exact horth _ _ h1) hτ0 hτ1
  have h1 : ∀ j : Fin K, ⟪indicatorConstLp 2 hA hvol (1 : ℝ),
      (memLp_two (hmem j)).toLp (ψ j)⟫_ℝ = ∫ z in A, ψ j z := by
    intro j
    rw [L2.inner_indicatorConstLp_one]
    refine setIntegral_congr_ae hA ?_
    filter_upwards [(memLp_two (hmem j)).coeFn_toLp] with z hz _
    exact hz
  have h2 : ‖indicatorConstLp 2 hA hvol (1 : ℝ)‖ ^ 2 = volume.real A := by
    rw [← real_inner_self_eq_norm_sq, L2.real_inner_indicatorConstLp_one_indicatorConstLp_one,
      inter_self]
  simp only [h1, h2] at hB
  have h3 : K * η ≤ ∑ j : Fin K, (∫ z in A, ψ j z) ^ 2 := by
    have h4 : ∑ _j : Fin K, η ≤ ∑ j : Fin K, (∫ z in A, ψ j z) ^ 2 :=
      Finset.sum_le_sum fun j _ => (hP j).2.le
    simpa using h4
  rw [div_lt_iff₀ hη] at hK
  linarith

end Effect

theorem vanish {V : Space → ℝ} (hV : IsCritical V) {M : ℝ} (hM : ∀ x, -M ≤ 3 * V x) (hM0 : 0 ≤ M)
    (R : ℝ) {η : ℝ} (hη : 0 < η) :
    ∃ Λ, 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ → ApproxEig V M lam ψ →
      ∫ z in Metric.ball (0 : E6) R, ψ z ^ 2 ≤ η := by
  have hVc := hV.smooth.continuous
  have hε : 0 < η / (2 * (M + 1)) := by positivity
  obtain ⟨N, A, C, hC, hAm, hAb, hA⟩ := finite_rank_approx (E := E6) R hε
  have hη' : 0 < η / (2 * ((C + 1) * (N + 1))) := by positivity
  choose L hL0 hL using fun i => Effect.weak (V := V) (M := M) (hAm i) (hAb i) hη'
  have hev : ∀ᶠ x in 𝓝[>] (0 : ℝ), 0 < x ∧ ∀ i, x ≤ L i := by
    refine (eventually_mem_nhdsWithin (a := (0 : ℝ)) (s := Ioi 0)).and (eventually_all.2 fun i => ?_)
    exact mem_nhdsWithin_of_mem_nhds (Iic_mem_nhds (hL0 i))
  obtain ⟨Λ, hΛ0, hΛ⟩ := hev.exists
  refine ⟨Λ, hΛ0, fun lam ψ h0 h1 h => ?_⟩
  have h2 := hA ψ (h.mem.1.of_le (by exact_mod_cast le_top)) h.mem.2.1
  have h3 := Effect.dirichlet_le hVc hM h.mem
  rw [h.self, h.norm] at h3
  have h4 : ∑ i, (∫ z in A i, ψ z) ^ 2 ≤ N * (η / (2 * ((C + 1) * (N + 1)))) := by
    have h5 : ∑ i, (∫ z in A i, ψ z) ^ 2 ≤ ∑ _i : Fin N, η / (2 * ((C + 1) * (N + 1))) :=
      Finset.sum_le_sum fun i _ => hL i lam ψ h0 (h1.trans_le (hΛ i)) h
    simpa using h5
  have h6 : C * (N * (η / (2 * ((C + 1) * (N + 1))))) ≤ η / 2 := by
    have hN : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    have e : C * (N * (η / (2 * ((C + 1) * (N + 1))))) = (C * N * η) / (2 * ((C + 1) * (N + 1))) := by
      ring
    rw [e, div_le_div_iff₀ (by positivity) (by norm_num)]
    have h7 : C * N ≤ (C + 1) * (N + 1) := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right h7 hη.le]
  have h8 : η / (2 * (M + 1)) * ∫ z, ‖fderiv ℝ ψ z‖ ^ 2 ≤ η / 2 := by
    have h9 : ∫ z, ‖fderiv ℝ ψ z‖ ^ 2 ≤ M + 1 := by linarith
    refine (mul_le_mul_of_nonneg_left h9 hε.le).trans (le_of_eq ?_)
    have : M + 1 ≠ 0 := by positivity
    field_simp
  have h10 := mul_le_mul_of_nonneg_left h4 hC
  linarith

end Efimov

end


section

/-! The radial distribution of `Ψ² dz`, derived from approximate homogeneity (Euler identity outside
the tubes) and the size of `Ψ` inside the tubes. Polar coordinates on `E6`, a cap estimate for the
directions inside the tubes, and convergence of the angular integral of `(r² Ψ(r ω))²`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace RadConst

open scoped ENNReal

/-! ### Polar coordinates -/

section general

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem continuous_smul_sph :
    Continuous fun p : ℝ × Metric.sphere (0 : E) 1 => p.1 • (p.2 : E) :=
  continuous_fst.smul (continuous_subtype_val.comp continuous_snd)

variable [MeasurableSpace E] [BorelSpace E]

theorem measurable_smul_sph [SecondCountableTopology E] :
    Measurable fun p : ℝ × Metric.sphere (0 : E) 1 => p.1 • (p.2 : E) :=
  continuous_smul_sph.measurable

/-- Polar coordinates for nonnegative functions. -/
theorem lintegral_polar_gen [FiniteDimensional ℝ E] [Nontrivial E] (μ : Measure E)
    [μ.IsAddHaarMeasure] {F : E → ℝ≥0∞} (hF : Measurable F) :
    ∫⁻ z, F z ∂μ = ∫⁻ r in Ioi (0 : ℝ), ENNReal.ofReal (r ^ (Module.finrank ℝ E - 1)) *
      ∫⁻ w : Metric.sphere (0 : E) 1, F (r • (w : E)) ∂μ.toSphere := by
  have : ProperSpace E := FiniteDimensional.proper_real E
  have : SecondCountableTopology E := secondCountable_of_proper
  have hP := μ.measurePreserving_homeomorphUnitSphereProd
  have hm : Measurable fun p : Metric.sphere (0 : E) 1 × Ioi (0 : ℝ) =>
      F ((p.2 : ℝ) • (p.1 : E)) :=
    hF.comp (measurable_smul_sph.comp
      ((measurable_subtype_coe.comp measurable_snd).prodMk measurable_fst))
  have hm2 : Measurable fun r : Ioi (0 : ℝ) =>
      ∫⁻ w : Metric.sphere (0 : E) 1, F ((r : ℝ) • (w : E)) ∂μ.toSphere :=
    Measurable.lintegral_prod_left' hm
  calc ∫⁻ z, F z ∂μ = ∫⁻ z in ({0}ᶜ : Set E), F z ∂μ := by rw [restrict_compl_singleton]
    _ = ∫⁻ z : ({0}ᶜ : Set E), F z ∂(μ.comap Subtype.val) :=
        (lintegral_subtype_comap (measurableSet_singleton _).compl F).symm
    _ = ∫⁻ p : Metric.sphere (0 : E) 1 × Ioi (0 : ℝ), F ((p.2 : ℝ) • (p.1 : E))
          ∂(μ.toSphere.prod (Measure.volumeIoiPow (Module.finrank ℝ E - 1))) := by
        rw [← hP.lintegral_comp_emb (Homeomorph.measurableEmbedding _)]
        refine lintegral_congr fun z => ?_
        have h := (homeomorphUnitSphereProd E).symm_apply_apply z
        have h2 := congrArg Subtype.val h
        rw [homeomorphUnitSphereProd_symm_apply_coe] at h2
        rw [h2]
    _ = ∫⁻ r : Ioi (0 : ℝ), ∫⁻ w : Metric.sphere (0 : E) 1, F ((r : ℝ) • (w : E)) ∂μ.toSphere
          ∂(Measure.volumeIoiPow (Module.finrank ℝ E - 1)) :=
        lintegral_prod_symm' _ hm
    _ = ∫⁻ r : Ioi (0 : ℝ), ENNReal.ofReal ((r : ℝ) ^ (Module.finrank ℝ E - 1)) *
          ∫⁻ w : Metric.sphere (0 : E) 1, F ((r : ℝ) • (w : E)) ∂μ.toSphere
          ∂(Measure.comap Subtype.val volume) := by
        rw [Measure.volumeIoiPow, lintegral_withDensity_eq_lintegral_mul _ (by fun_prop) hm2]
        rfl
    _ = _ := lintegral_subtype_comap measurableSet_Ioi
        (fun r : ℝ => ENNReal.ofReal (r ^ (Module.finrank ℝ E - 1)) *
          ∫⁻ w : Metric.sphere (0 : E) 1, F (r • (w : E)) ∂μ.toSphere)

end general

theorem finrank6 : Module.finrank ℝ E6 = 6 := by
  have : Module.finrank ℝ E6 = Module.finrank ℝ (Space × Space) :=
    (WithLp.linearEquiv 2 ℝ (Space × Space)).finrank_eq
  rw [this, Module.finrank_prod]; simp

/-- The unit sphere of `E6`. -/
abbrev Sph := Metric.sphere (0 : E6) 1

/-- The surface measure on the unit sphere of `E6`. -/
noncomputable def sig : Measure Sph := (volume : Measure E6).toSphere

local instance : IsFiniteMeasure sig := by unfold sig; infer_instance

local instance : sig.IsOpenPosMeasure := by unfold sig; infer_instance

/-- Polar coordinates for nonnegative functions. -/
theorem lintegral_polar {F : E6 → ℝ≥0∞} (hF : Measurable F) :
    ∫⁻ z, F z = ∫⁻ r in Ioi (0 : ℝ), ENNReal.ofReal (r ^ 5) *
      ∫⁻ w : Sph, F (r • (w : E6)) ∂sig := by
  have h := lintegral_polar_gen (volume : Measure E6) hF
  rw [finrank6] at h
  exact h

/-! ### The cap estimate -/

/-- The constant in the cap estimate. -/
noncomputable def capC : ℝ := 64 * (volume (Metric.ball (0 : Space) 1)).toReal ^ 2

theorem capC_nonneg : 0 ≤ capC := by unfold capC; positivity

theorem vol_ball_space {t : ℝ} (ht : 0 < t) : volume (Metric.ball (0 : Space) t)
    = ENNReal.ofReal (t ^ 3 * (volume (Metric.ball (0 : Space) 1)).toReal) := by
  have h3 : Module.finrank ℝ Space = 3 := by simp
  rw [Measure.addHaar_ball_of_pos _ _ ht, h3, ENNReal.ofReal_mul (by positivity),
    ENNReal.ofReal_toReal measure_ball_lt_top.ne]

theorem continuous_fst6 : Continuous fun z : E6 => z.fst :=
  (WithLp.fstL 2 ℝ Space Space).continuous

theorem norm_snd_le (z : E6) : ‖z.snd‖ ≤ ‖z‖ := by
  have h := WithLp.prod_norm_sq_eq_of_L2 z
  exact abs_le_of_sq_le_sq' (by nlinarith [sq_nonneg ‖z.fst‖]) (norm_nonneg _) |>.2

theorem measurableSet_slab (L : E6 ≃ₗᵢ[ℝ] E6) (δ : ℝ) :
    MeasurableSet {z : E6 | ‖z‖ < 2 ∧ ‖(L z).fst‖ < 2 * δ} :=
  ((isOpen_lt continuous_norm continuous_const).inter
    (isOpen_lt (continuous_fst6.comp L.continuous).norm continuous_const)).measurableSet

theorem vol_slab (L : E6 ≃ₗᵢ[ℝ] E6) {δ : ℝ} (hδ : 0 < δ) :
    volume {z : E6 | ‖z‖ < 2 ∧ ‖(L z).fst‖ < 2 * δ} ≤ ENNReal.ofReal (capC * δ ^ 3) := by
  have h1 : {z : E6 | ‖z‖ < 2 ∧ ‖(L z).fst‖ < 2 * δ}
      ⊆ L ⁻¹' ((WithLp.ofLp : E6 → Space × Space) ⁻¹'
        (Metric.ball (0 : Space) (2 * δ) ×ˢ Metric.ball (0 : Space) 2)) := by
    rintro z ⟨hz1, hz2⟩
    refine ⟨mem_ball_zero_iff.2 hz2, mem_ball_zero_iff.2 ?_⟩
    calc ‖(L z).snd‖ ≤ ‖L z‖ := norm_snd_le _
      _ = ‖z‖ := L.norm_map z
      _ < 2 := hz1
  have hB : MeasurableSet (Metric.ball (0 : Space) (2 * δ) ×ˢ Metric.ball (0 : Space) 2) :=
    measurableSet_ball.prod measurableSet_ball
  have hO : MeasurePreserving (WithLp.ofLp : E6 → Space × Space) :=
    WithLp.volume_preserving_ofLp Space Space
  refine (measure_mono h1).trans ?_
  rw [L.measurePreserving.measure_preimage (hO.measurable hB).nullMeasurableSet,
    hO.measure_preimage hB.nullMeasurableSet, Measure.volume_eq_prod, Measure.prod_prod,
    vol_ball_space (t := 2 * δ) (by positivity), vol_ball_space (t := 2) two_pos,
    ← ENNReal.ofReal_mul (by positivity)]
  refine le_of_eq (congrArg _ ?_)
  unfold capC
  ring

/-- Cap estimate on the sphere. -/
theorem cap (L : E6 ≃ₗᵢ[ℝ] E6) {δ : ℝ} (hδ : 0 < δ) :
    sig {w : Sph | ‖(L (w : E6)).fst‖ < δ} ≤ ENNReal.ofReal (capC * δ ^ 3) := by
  set A : Set Sph := {w : Sph | ‖(L (w : E6)).fst‖ < δ} with hA
  have hAm : MeasurableSet A :=
    (isOpen_lt ((continuous_fst6.comp L.continuous).comp continuous_subtype_val).norm
      continuous_const).measurableSet
  set S : Set E6 := {z : E6 | ‖z‖ < 2 ∧ ‖(L z).fst‖ < 2 * δ} with hS
  have hSm : MeasurableSet S := measurableSet_slab L δ
  have hp := lintegral_polar (F := S.indicator 1) (measurable_one.indicator hSm)
  rw [lintegral_indicator_one hSm] at hp
  refine le_trans ?_ (vol_slab L hδ)
  rw [← hS, hp]
  calc sig A = ∫⁻ r in Ioo (1 : ℝ) 2, sig A := by
        rw [setLIntegral_const, Real.volume_Ioo]; norm_num
    _ ≤ ∫⁻ r in Ioo (1 : ℝ) 2, ENNReal.ofReal (r ^ 5) *
          ∫⁻ w : Sph, S.indicator 1 (r • (w : E6)) ∂sig := by
        refine setLIntegral_mono' measurableSet_Ioo fun r hr => ?_
        have h1 : (1 : ℝ≥0∞) ≤ ENNReal.ofReal (r ^ 5) :=
          ENNReal.one_le_ofReal.2 (one_le_pow₀ hr.1.le)
        have h0 : (0 : ℝ) < r := one_pos.trans hr.1
        have h2 : sig A ≤ ∫⁻ w : Sph, S.indicator 1 (r • (w : E6)) ∂sig := by
          rw [← lintegral_indicator_one hAm]
          refine lintegral_mono fun w => ?_
          by_cases hw : w ∈ A
          · have hw' : r • (w : E6) ∈ S := by
              have hw1 : ‖(w : E6)‖ = 1 := by simp
              refine ⟨?_, ?_⟩
              · rw [norm_smul, hw1, Real.norm_of_nonneg h0.le, mul_one]; exact hr.2
              · rw [map_smul, WithLp.smul_fst, norm_smul, Real.norm_of_nonneg h0.le]
                have hw2 : ‖(L (w : E6)).fst‖ < δ := hw
                have := norm_nonneg (L (w : E6)).fst
                nlinarith [hr.1, hr.2]
            rw [indicator_of_mem hw, indicator_of_mem hw']
            exact le_rfl
          · rw [indicator_of_notMem hw]; exact zero_le
        calc sig A = 1 * sig A := (one_mul _).symm
          _ ≤ _ := mul_le_mul' h1 h2
    _ ≤ _ := lintegral_mono_set (Ioo_subset_Ioi_self.trans (Ioi_subset_Ioi zero_le_one))

/-! ### The tubes -/

theorem isOpen_tube (a : ℝ) : IsOpen (tube a) := by
  have h1 : IsOpen {z : E6 | ‖z.fst‖ < a} := isOpen_lt continuous_fst6.norm continuous_const
  have h2 : IsOpen {z : E6 | ‖(ex6 z).fst‖ < a} :=
    isOpen_lt (continuous_fst6.comp ex6.continuous).norm continuous_const
  have h3 : IsOpen {z : E6 | ‖(ex6 (flip6 z)).fst‖ < a} :=
    isOpen_lt (continuous_fst6.comp (ex6.continuous.comp flip6.continuous)).norm continuous_const
  exact h1.union (h2.union h3)

theorem sig_tube {a r : ℝ} (ha : 0 < a) (hr : 0 < r) :
    sig {w : Sph | r • (w : E6) ∈ tube a} ≤ ENNReal.ofReal (3 * capC * a ^ 3 / r ^ 3) := by
  have key : ∀ L : E6 ≃ₗᵢ[ℝ] E6, sig {w : Sph | ‖(L (r • (w : E6))).fst‖ < a}
      ≤ ENNReal.ofReal (capC * (a / r) ^ 3) := by
    intro L
    refine le_trans (measure_mono fun w hw => ?_) (cap L (div_pos ha hr))
    have hw' : ‖(L (r • (w : E6))).fst‖ < a := hw
    rw [map_smul, WithLp.smul_fst, norm_smul, Real.norm_of_nonneg hr.le] at hw'
    exact (lt_div_iff₀' hr).2 hw'
  have hsub : {w : Sph | r • (w : E6) ∈ tube a} ⊆
      {w : Sph | ‖((LinearIsometryEquiv.refl ℝ E6) (r • (w : E6))).fst‖ < a} ∪
        ({w : Sph | ‖(ex6 (r • (w : E6))).fst‖ < a} ∪
          {w : Sph | ‖((flip6.trans ex6) (r • (w : E6))).fst‖ < a}) := fun w hw => hw
  refine (measure_mono hsub).trans ((measure_union_le _ _).trans ?_)
  refine (add_le_add (key _) ((measure_union_le _ _).trans (add_le_add (key _) (key _)))).trans ?_
  have h0 : 0 ≤ capC * (a / r) ^ 3 := mul_nonneg capC_nonneg (by positivity)
  rw [← ENNReal.ofReal_add h0 h0, ← ENNReal.ofReal_add h0 (by positivity)]
  refine le_of_eq (congrArg _ ?_)
  rw [div_pow]
  ring

/-! ### The angular integral -/

/-- The integrand of the angular integral. -/
noncomputable def ang (Ψ : E6 → ℝ) (r : ℝ) (w : Sph) : ℝ := (r ^ 2 * Ψ (r • (w : E6))) ^ 2

/-- The angular integral of `(r² Ψ(r ω))²`. -/
noncomputable def J (Ψ : E6 → ℝ) (r : ℝ) : ℝ := ∫ w, ang Ψ r w ∂sig

theorem ang_nonneg (Ψ : E6 → ℝ) (r : ℝ) (w : Sph) : 0 ≤ ang Ψ r w := sq_nonneg _

theorem continuous_ang {Ψ : E6 → ℝ} (hs : Continuous Ψ) :
    Continuous fun p : ℝ × Sph => ang Ψ p.1 p.2 :=
  ((continuous_fst.pow 2).mul (hs.comp continuous_smul_sph)).pow 2

theorem continuous_J {Ψ : E6 → ℝ} (hs : Continuous Ψ) : Continuous (J Ψ) := by
  have h := continuous_parametric_integral_of_continuous (μ := sig) (f := ang Ψ)
    (continuous_ang hs) (isCompact_univ (X := Sph))
  simp only [Measure.restrict_univ] at h
  exact h

theorem integrable_ang {Ψ : E6 → ℝ} (hs : Continuous Ψ) (r : ℝ) : Integrable (ang Ψ r) sig :=
  ((continuous_ang hs).comp (Continuous.prodMk_right r)).integrable_of_hasCompactSupport
    (HasCompactSupport.of_compactSpace _)

/-- The bound for `Ψ` in all three tubes. -/
theorem tube_bound {Ψ : E6 → ℝ} {a R₀ C : ℝ} (hi : Inv6 Ψ)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖)
    {z : E6} (hz : R₀ ≤ ‖z‖) (hzt : z ∈ tube a) : Ψ z ≤ C / ‖z‖ := by
  rcases hzt with h | h | h
  · exact (htube z hz h).2
  · have h1 := (htube (ex6 z) (by rwa [ex6.norm_map]) h).2
    rwa [ex6.norm_map, hi.ex] at h1
  · have h1 := (htube (ex6 (flip6 z)) (by rwa [ex6.norm_map, flip6.norm_map]) h).2
    rwa [ex6.norm_map, flip6.norm_map, hi.ex, hi.flip] at h1

theorem norm_smul_sph {r : ℝ} (hr : 0 ≤ r) (w : Sph) : ‖r • (w : E6)‖ = r := by
  rw [norm_smul, Real.norm_of_nonneg hr, norm_eq_of_mem_sphere w, mul_one]

theorem hasDerivAt_ray {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : E → ℝ}
    (hf : Differentiable ℝ f) (w : E) (r : ℝ) :
    HasDerivAt (fun r : ℝ => f (r • w)) (fderiv ℝ f (r • w) w) r := by
  have h1 : HasDerivAt (fun r : ℝ => r • w) ((1 : ℝ) • w) r := (hasDerivAt_id r).smul_const w
  rw [one_smul] at h1
  exact (hf (r • w)).hasFDerivAt.comp_hasDerivAt r h1

theorem contDiff_ray {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : E → ℝ}
    (hf : ContDiff ℝ 1 f) (w : E) : ContDiff ℝ 1 (fun r : ℝ => f (r • w)) :=
  hf.comp (contDiff_id.smul contDiff_const)

theorem hasDerivAt_ang {Ψ : E6 → ℝ} (hs : ContDiff ℝ ∞ Ψ) (w : Sph) (r : ℝ) :
    HasDerivAt (fun r => ang Ψ r w)
      (2 * (r ^ 2 * Ψ (r • (w : E6))) *
        (r * (fderiv ℝ Ψ (r • (w : E6)) (r • (w : E6)) + 2 * Ψ (r • (w : E6))))) r := by
  have h2 := hasDerivAt_ray (hs.differentiable (by simp)) (w : E6) r
  have h3 := (((hasDerivAt_pow 2 r).mul h2).pow 2)
  refine h3.congr_deriv ?_
  rw [map_smul]
  simp only [smul_eq_mul, Nat.cast_ofNat, Pi.mul_apply]
  ring

/-- The derivative of the angular integrand is supported in the tubes. -/
theorem deriv_ang_le {Ψ : E6 → ℝ} {a R₀ C : ℝ} (hR : 1 ≤ R₀) (hC : 1 ≤ C)
    (hs : ContDiff ℝ ∞ Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (heuler : ∀ z, R₀ ≤ ‖z‖ →
      |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖)
    (w : Sph) {r : ℝ} (hr : R₀ ≤ r) :
    ‖deriv (fun r => ang Ψ r w) r‖ₑ
      ≤ ENNReal.ofReal (2 * C ^ 3 * r) * (tube a).indicator 1 (r • (w : E6)) := by
  have h0 : 0 < r := by linarith
  have hC0 : 0 < C := by linarith
  have hn : ‖r • (w : E6)‖ = r := norm_smul_sph h0.le w
  have he := heuler (r • (w : E6)) (by rwa [hn])
  have hΨ := hp (r • (w : E6))
  have habs : |2 * (r ^ 2 * Ψ (r • (w : E6))) *
      (r * (fderiv ℝ Ψ (r • (w : E6)) (r • (w : E6)) + 2 * Ψ (r • (w : E6))))|
      = 2 * (r ^ 2 * Ψ (r • (w : E6))) *
        (r * |fderiv ℝ Ψ (r • (w : E6)) (r • (w : E6)) + 2 * Ψ (r • (w : E6))|) := by
    rw [abs_mul, abs_of_pos (by positivity : 0 < 2 * (r ^ 2 * Ψ (r • (w : E6)))), abs_mul,
      abs_of_pos h0]
  rw [(hasDerivAt_ang hs w r).deriv, Real.enorm_eq_ofReal_abs, habs]
  by_cases hw : r • (w : E6) ∈ tube a
  · rw [indicator_of_mem hw] at he ⊢
    have hb := tube_bound hi htube (by rwa [hn]) hw
    rw [hn] at hb
    rw [Pi.one_apply, mul_one]
    refine ENNReal.ofReal_le_ofReal ?_
    calc 2 * (r ^ 2 * Ψ (r • (w : E6))) *
          (r * |fderiv ℝ Ψ (r • (w : E6)) (r • (w : E6)) + 2 * Ψ (r • (w : E6))|)
        ≤ 2 * (r ^ 2 * (C / r)) * (r * (C * (C / r))) := by gcongr; exact he.trans (by gcongr)
      _ = 2 * C ^ 3 * r := by field_simp
  · rw [indicator_of_notMem hw] at he
    have h1 : |fderiv ℝ Ψ (r • (w : E6)) (r • (w : E6)) + 2 * Ψ (r • (w : E6))| = 0 :=
      le_antisymm he (abs_nonneg _)
    rw [h1, mul_zero, mul_zero, ENNReal.ofReal_zero]
    exact zero_le

theorem contDiff_ang {Ψ : E6 → ℝ} (hs : ContDiff ℝ ∞ Ψ) (w : Sph) :
    ContDiff ℝ 1 (fun r => ang Ψ r w) := by
  have h2 : ContDiff ℝ 1 Ψ := hs.of_le (by exact_mod_cast le_top)
  exact ((contDiff_id.pow 2).mul (contDiff_ray h2 (w : E6))).pow 2

/-- Variation of the angular integrand in the radius. -/
theorem enorm_ang_sub_le {Ψ : E6 → ℝ} {a R₀ C : ℝ} (hR : 1 ≤ R₀) (hC : 1 ≤ C)
    (hs : ContDiff ℝ ∞ Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (heuler : ∀ z, R₀ ≤ ‖z‖ →
      |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖)
    (w : Sph) {r₁ r₂ : ℝ} (hr₁ : R₀ ≤ r₁) (h12 : r₁ ≤ r₂) :
    ‖ang Ψ r₂ w - ang Ψ r₁ w‖ₑ ≤ ∫⁻ r in Icc r₁ r₂,
      ENNReal.ofReal (2 * C ^ 3 * r) * (tube a).indicator 1 (r • (w : E6)) := by
  refine (enorm_sub_le_lintegral_deriv_of_contDiffOn_Icc
    (contDiff_ang hs w).contDiffOn h12).trans ?_
  exact setLIntegral_mono' measurableSet_Icc fun r hr =>
    deriv_ang_le hR hC hs hp hi heuler htube w (hr₁.trans hr.1)

theorem lintegral_inv_sq_le {M r₁ r₂ : ℝ} (hM : 0 ≤ M) (hr₁ : 0 < r₁) :
    ∫⁻ r in Icc r₁ r₂, ENNReal.ofReal (M / r ^ 2) ≤ ENNReal.ofReal (M / r₁) := by
  have hint : IntegrableOn (fun r : ℝ => M * r ^ (-2 : ℝ)) (Ioi r₁) :=
    (integrableOn_Ioi_rpow_of_lt (by norm_num) hr₁).const_mul M
  calc ∫⁻ r in Icc r₁ r₂, ENNReal.ofReal (M / r ^ 2)
      ≤ ∫⁻ r in Ici r₁, ENNReal.ofReal (M / r ^ 2) := lintegral_mono_set Icc_subset_Ici_self
    _ = ∫⁻ r in Ioi r₁, ENNReal.ofReal (M / r ^ 2) := by
        rw [restrict_Ioi_eq_restrict_Ici]
    _ = ∫⁻ r in Ioi r₁, ENNReal.ofReal (M * r ^ (-2 : ℝ)) := by
        refine setLIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
        have h0 : (0 : ℝ) < r := hr₁.trans hr
        have : r ^ (-2 : ℝ) = (r ^ 2)⁻¹ := by
          rw [Real.rpow_neg h0.le]; norm_cast
        simp only [this, div_eq_mul_inv]
    _ = ENNReal.ofReal (∫ r in Ioi r₁, M * r ^ (-2 : ℝ)) := by
        rw [ofReal_integral_eq_lintegral_ofReal hint]
        filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
        have h0 : (0 : ℝ) < r := hr₁.trans hr
        positivity
    _ = ENNReal.ofReal (M / r₁) := by
        rw [integral_const_mul, integral_Ioi_rpow_of_lt (by norm_num) hr₁]
        congr 1
        have : r₁ ^ ((-2 : ℝ) + 1) = r₁⁻¹ := by
          rw [show (-2 : ℝ) + 1 = -1 by norm_num, Real.rpow_neg_one]
        rw [this]
        field_simp
        norm_num

theorem measurable_tube_fun (a c : ℝ) : Measurable fun p : ℝ × Sph =>
    ENNReal.ofReal (c * p.1) * (tube a).indicator (1 : E6 → ℝ≥0∞) (p.1 • (p.2 : E6)) := by
  refine Measurable.mul (by fun_prop) ?_
  exact (measurable_one.indicator (isOpen_tube a).measurableSet).comp measurable_smul_sph

theorem lintegral_tube_fun (a r : ℝ) {c : ℝ≥0∞} (hc : c ≠ ⊤) :
    ∫⁻ w : Sph, c * (tube a).indicator (1 : E6 → ℝ≥0∞) (r • (w : E6)) ∂sig
      = c * sig {w : Sph | r • (w : E6) ∈ tube a} := by
  have hTr : MeasurableSet {w : Sph | r • (w : E6) ∈ tube a} :=
    measurable_smul_sph.comp measurable_prodMk_left (isOpen_tube a).measurableSet
  rw [lintegral_const_mul' _ _ hc, ← lintegral_indicator_one hTr]
  rfl

/-- Integrated tube indicator over a radial interval. -/
theorem lintegral_tube_le {a C r₁ r₂ : ℝ} (ha : 0 < a) (hC : 0 < C) (h0 : 0 < r₁) :
    ∫⁻ w : Sph, (∫⁻ r in Icc r₁ r₂, ENNReal.ofReal (2 * C ^ 3 * r) *
      (tube a).indicator (1 : E6 → ℝ≥0∞) (r • (w : E6))) ∂sig
      ≤ ENNReal.ofReal (6 * C ^ 3 * capC * a ^ 3 / r₁) := by
  have hK := capC_nonneg
  have hM : 0 ≤ 6 * C ^ 3 * capC * a ^ 3 := by positivity
  refine (lintegral_lintegral_swap (f := fun (w : Sph) (r : ℝ) => ENNReal.ofReal (2 * C ^ 3 * r) *
      (tube a).indicator (1 : E6 → ℝ≥0∞) (r • (w : E6)))
    ((measurable_tube_fun a (2 * C ^ 3)).comp measurable_swap).aemeasurable).trans_le ?_
  refine le_trans (setLIntegral_mono' measurableSet_Icc fun r hr => ?_)
    (lintegral_inv_sq_le hM h0 (r₂ := r₂))
  have hr0 : 0 < r := h0.trans_le hr.1
  rw [lintegral_tube_fun a r ENNReal.ofReal_ne_top]
  refine (mul_le_mul_right (sig_tube ha hr0) _).trans ?_
  rw [← ENNReal.ofReal_mul (by positivity)]
  refine ENNReal.ofReal_le_ofReal (le_of_eq ?_)
  field_simp
  ring

theorem J_sub_le {Ψ : E6 → ℝ} {a R₀ C : ℝ} (ha : 0 < a) (hR : 1 ≤ R₀) (hC : 1 ≤ C)
    (hs : ContDiff ℝ ∞ Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (heuler : ∀ z, R₀ ≤ ‖z‖ →
      |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖)
    {r₁ r₂ : ℝ} (hr₁ : R₀ ≤ r₁) (h12 : r₁ ≤ r₂) :
    |J Ψ r₂ - J Ψ r₁| ≤ 6 * C ^ 3 * capC * a ^ 3 / r₁ := by
  have h0 : 0 < r₁ := by linarith
  have hC0 : 0 < C := by linarith
  have hK := capC_nonneg
  have hM : 0 ≤ 6 * C ^ 3 * capC * a ^ 3 / r₁ := by positivity
  rw [← ENNReal.ofReal_le_ofReal_iff hM, ← Real.enorm_eq_ofReal_abs]
  have h1 : J Ψ r₂ - J Ψ r₁ = ∫ w, (ang Ψ r₂ w - ang Ψ r₁ w) ∂sig :=
    (integral_sub (integrable_ang hs.continuous r₂) (integrable_ang hs.continuous r₁)).symm
  rw [h1]
  refine (enorm_integral_le_lintegral_enorm _).trans ?_
  exact (lintegral_mono fun w => enorm_ang_sub_le hR hC hs hp hi heuler htube w hr₁ h12).trans
    (lintegral_tube_le ha hC0 h0)

/-! ### The limit of the angular integral -/

/-- Directions which stay outside the tubes. -/
def goodDir : Set Sph :=
  {w | 1 / 4 < ‖(w : E6).fst‖ ∧ 1 / 4 < ‖(ex6 (w : E6)).fst‖ ∧ 1 / 4 < ‖(ex6 (flip6 (w : E6))).fst‖}

theorem isOpen_goodDir : IsOpen goodDir := by
  have hv : Continuous fun w : Sph => (w : E6) := continuous_subtype_val
  have h1 : IsOpen {w : Sph | 1 / 4 < ‖(w : E6).fst‖} :=
    isOpen_lt continuous_const (continuous_fst6.comp hv).norm
  have h2 : IsOpen {w : Sph | 1 / 4 < ‖(ex6 (w : E6)).fst‖} :=
    isOpen_lt continuous_const (continuous_fst6.comp (ex6.continuous.comp hv)).norm
  have h3 : IsOpen {w : Sph | 1 / 4 < ‖(ex6 (flip6 (w : E6))).fst‖} :=
    isOpen_lt continuous_const
      (continuous_fst6.comp (ex6.continuous.comp (flip6.continuous.comp hv))).norm
  exact h1.inter (h2.inter h3)

theorem goodDir_nonempty : goodDir.Nonempty := by
  obtain ⟨e, he⟩ : ∃ e : Space, ‖e‖ = 1 := ⟨EuclideanSpace.single 0 1, by simp⟩
  let z : E6 := WithLp.toLp 2 (e, 0)
  have hz1 : z.fst = e := rfl
  have hz2 : z.snd = 0 := rfl
  have hz : ‖z‖ = 1 := by
    have h := WithLp.prod_norm_sq_eq_of_L2 z
    rw [hz1, hz2, he, norm_zero] at h
    have h0 := norm_nonneg z
    nlinarith
  refine ⟨⟨z, by simpa using hz⟩, ?_, ?_, ?_⟩
  · change 1 / 4 < ‖z.fst‖
    rw [hz1, he]; norm_num
  · change 1 / 4 < ‖(ex6 z).fst‖
    rw [ex6_fst, hz1, hz2, smul_zero, add_zero, norm_smul, he]; norm_num
  · change 1 / 4 < ‖(ex6 (flip6 z)).fst‖
    rw [ex6_fst, flip6_fst, flip6_snd, hz1, hz2, smul_zero, add_zero, norm_smul, norm_neg, he]
    norm_num

theorem goodDir_notMem_tube {a R₀ r : ℝ} (hR : 1 ≤ R₀) (haR : 4 * a ≤ R₀) (hr : R₀ ≤ r)
    {w : Sph} (hw : w ∈ goodDir) : r • (w : E6) ∉ tube a := by
  have h0 : 0 < r := by linarith
  have key : ∀ x : Space, 1 / 4 < ‖x‖ → ¬ ‖r • x‖ < a := by
    intro x hx
    rw [norm_smul, Real.norm_of_nonneg h0.le, not_lt]
    nlinarith
  rintro (h | h | h)
  · exact key _ hw.1 h
  · rw [map_smul] at h
    exact key _ hw.2.1 h
  · rw [map_smul, map_smul] at h
    exact key _ hw.2.2 h

theorem J_lower {Ψ : E6 → ℝ} {a R₀ C : ℝ} (hR : 1 ≤ R₀) (haR : 4 * a ≤ R₀) (hC : 1 ≤ C)
    (hs : ContDiff ℝ ∞ Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (heuler : ∀ z, R₀ ≤ ‖z‖ →
      |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖) :
    ∃ c : ℝ, 0 < c ∧ ∀ r, R₀ ≤ r → c ≤ J Ψ r := by
  refine ⟨∫ w in goodDir, ang Ψ R₀ w ∂sig, ?_, fun r hr => ?_⟩
  · rw [setIntegral_pos_iff_support_of_nonneg_ae
      (Eventually.of_forall fun w => ang_nonneg Ψ R₀ w)
      (integrable_ang hs.continuous R₀).integrableOn]
    have hsupp : Function.support (ang Ψ R₀) = univ := by
      refine eq_univ_of_forall fun w => ?_
      have h1 := hp (R₀ • (w : E6))
      have h2 : 0 < R₀ := by linarith
      have h3 : 0 < ang Ψ R₀ w := by unfold ang; positivity
      exact h3.ne'
    rw [hsupp, univ_inter]
    exact isOpen_goodDir.measure_pos sig goodDir_nonempty
  · have h1 : ∫ w in goodDir, ang Ψ R₀ w ∂sig = ∫ w in goodDir, ang Ψ r w ∂sig := by
      refine setIntegral_congr_fun isOpen_goodDir.measurableSet fun w hw => ?_
      have h2 := enorm_ang_sub_le hR hC hs hp hi heuler htube w le_rfl hr
      have h3 : ∫⁻ t in Icc R₀ r, ENNReal.ofReal (2 * C ^ 3 * t) *
          (tube a).indicator (1 : E6 → ℝ≥0∞) (t • (w : E6)) = 0 := by
        rw [← lintegral_zero (μ := volume.restrict (Icc R₀ r))]
        refine setLIntegral_congr_fun measurableSet_Icc fun t ht => ?_
        rw [indicator_of_notMem (goodDir_notMem_tube hR haR ht.1 hw), mul_zero]
      rw [h3] at h2
      have h4 : ang Ψ r w - ang Ψ R₀ w = 0 := enorm_eq_zero.1 (le_antisymm h2 zero_le)
      linarith
    rw [h1]
    exact setIntegral_le_integral (integrable_ang hs.continuous r)
      (Eventually.of_forall fun w => ang_nonneg Ψ r w)

theorem exists_limit {Ψ : E6 → ℝ} {a R₀ C : ℝ} (ha : 0 < a) (hR : 1 ≤ R₀) (haR : 4 * a ≤ R₀)
    (hC : 1 ≤ C) (hs : ContDiff ℝ ∞ Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (heuler : ∀ z, R₀ ≤ ‖z‖ →
      |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖) :
    ∃ v : ℝ, 0 < v ∧ ∀ r, R₀ ≤ r → |J Ψ r - v| ≤ 6 * C ^ 3 * capC * a ^ 3 / r := by
  have hK := capC_nonneg
  set M := 6 * C ^ 3 * capC * a ^ 3 with hMdef
  have hM : 0 ≤ M := by positivity
  have hJ : ∀ r₁ r₂, R₀ ≤ r₁ → r₁ ≤ r₂ → |J Ψ r₂ - J Ψ r₁| ≤ M / r₁ := fun r₁ r₂ h1 h2 =>
    J_sub_le ha hR hC hs hp hi heuler htube h1 h2
  have hcau : CauchySeq (J Ψ) := by
    rw [Metric.cauchySeq_iff']
    intro ε hε
    refine ⟨max R₀ (M / ε + 1), fun n hn => ?_⟩
    have h1 : 0 < max R₀ (M / ε + 1) := lt_max_of_lt_left (by linarith)
    rw [Real.dist_eq]
    refine (hJ _ n (le_max_left _ _) hn).trans_lt ?_
    rw [div_lt_iff₀ h1]
    have h2 : M / ε + 1 ≤ max R₀ (M / ε + 1) := le_max_right _ _
    have h3 : M / ε < max R₀ (M / ε + 1) := by linarith
    rwa [div_lt_iff₀' hε] at h3
  obtain ⟨v, hv⟩ := cauchySeq_tendsto_of_complete hcau
  obtain ⟨c, hc, hcJ⟩ := J_lower hR haR hC hs hp hi heuler htube
  refine ⟨v, hc.trans_le (ge_of_tendsto hv (eventually_ge_atTop R₀ |>.mono hcJ)), fun r hr => ?_⟩
  have h1 : Tendsto (fun s => |J Ψ s - J Ψ r|) atTop (𝓝 |v - J Ψ r|) :=
    (hv.sub_const _).abs
  rw [abs_sub_comm]
  exact le_of_tendsto h1 ((eventually_ge_atTop r).mono fun s hrs => hJ r s hr hrs)

/-! ### Radial integrals -/

theorem lintegral_radial {Ψ : E6 → ℝ} (hs : Continuous Ψ) {G : ℝ → ℝ} (hG : Continuous G) :
    ∫⁻ z : E6, ENNReal.ofReal (G ‖z‖ * Ψ z ^ 2)
      = ∫⁻ r in Ioi (0 : ℝ), ENNReal.ofReal (G r * r * J Ψ r) := by
  have hm : Measurable fun z : E6 => ENNReal.ofReal (G ‖z‖ * Ψ z ^ 2) :=
    ((hG.comp continuous_norm).mul (hs.pow 2)).measurable.ennreal_ofReal
  rw [lintegral_polar hm]
  refine setLIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
  have h0 : (0 : ℝ) < r := hr
  have h1 : ∀ w : Sph, ENNReal.ofReal (r ^ 5) *
        ENNReal.ofReal (G ‖r • (w : E6)‖ * Ψ (r • (w : E6)) ^ 2)
      = ENNReal.ofReal (ang Ψ r w) * ENNReal.ofReal (G r * r) := by
    intro w
    rw [norm_smul_sph h0.le, ← ENNReal.ofReal_mul (by positivity),
      ← ENNReal.ofReal_mul (ang_nonneg Ψ r w)]
    congr 1
    unfold ang
    ring
  rw [← lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, lintegral_congr h1,
    lintegral_mul_const' _ _ ENNReal.ofReal_ne_top,
    ← ofReal_integral_eq_lintegral_ofReal (integrable_ang hs r)
      (Eventually.of_forall fun w => ang_nonneg Ψ r w)]
  have hJ : 0 ≤ J Ψ r := integral_nonneg fun w => ang_nonneg Ψ r w
  rw [mul_comm (G r * r), ENNReal.ofReal_mul hJ]
  rfl

theorem integrable_and_integral {Ψ : E6 → ℝ} (hs : Continuous Ψ) {G : ℝ → ℝ} (hG : Continuous G)
    (hi : IntegrableOn (fun r => G r * r * J Ψ r) (Ioi 0)) :
    Integrable (fun z : E6 => G ‖z‖ * Ψ z ^ 2) ∧
      ∫ z : E6, G ‖z‖ * Ψ z ^ 2 = ∫ r in Ioi (0 : ℝ), G r * r * J Ψ r := by
  have hcont : Continuous fun z : E6 => G ‖z‖ * Ψ z ^ 2 :=
    (hG.comp continuous_norm).mul (hs.pow 2)
  have hint : Integrable (fun z : E6 => G ‖z‖ * Ψ z ^ 2) := by
    refine ⟨hcont.aestronglyMeasurable, ?_⟩
    have h1 : ∫⁻ z : E6, ‖G ‖z‖ * Ψ z ^ 2‖ₑ
        = ∫⁻ r in Ioi (0 : ℝ), ‖G r * r * J Ψ r‖ₑ := by
      have h2 := lintegral_radial hs hG.abs
      have h3 : ∀ z : E6, ‖G ‖z‖ * Ψ z ^ 2‖ₑ = ENNReal.ofReal (|G ‖z‖| * Ψ z ^ 2) := by
        intro z
        rw [Real.enorm_eq_ofReal_abs, abs_mul, abs_of_nonneg (sq_nonneg (Ψ z))]
      rw [lintegral_congr h3, h2]
      refine setLIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
      have h0 : (0 : ℝ) < r := hr
      have hJ : 0 ≤ J Ψ r := integral_nonneg fun w => ang_nonneg Ψ r w
      rw [Real.enorm_eq_ofReal_abs, abs_mul, abs_mul, abs_of_nonneg hJ, abs_of_pos h0]
    rw [HasFiniteIntegral, h1]
    exact hi.2
  refine ⟨hint, ?_⟩
  rw [integral_eq_lintegral_pos_part_sub_lintegral_neg_part hint,
    integral_eq_lintegral_pos_part_sub_lintegral_neg_part hi, lintegral_radial hs hG]
  have h4 : ∫⁻ z : E6, ENNReal.ofReal (-(G ‖z‖ * Ψ z ^ 2))
      = ∫⁻ r in Ioi (0 : ℝ), ENNReal.ofReal (-(G r * r * J Ψ r)) := by
    have h5 := lintegral_radial hs hG.neg
    simp only [Pi.neg_apply, neg_mul] at h5
    exact h5
  rw [h4]

theorem radial_part {Ψ : E6 → ℝ} (hs : Continuous Ψ) {R₀ v M : ℝ} (hR : 1 ≤ R₀)
    (hv : ∀ r, R₀ ≤ r → |J Ψ r - v| ≤ M / r)
    {G : ℝ → ℝ} (hG : Continuous G) (hG0 : ∀ r ≤ R₀, G r = 0)
    (hGi : IntegrableOn (fun r => G r * r) (Ioi 0)) :
    Integrable (fun z : E6 => G ‖z‖ * Ψ z ^ 2) ∧
      |(∫ z : E6, G ‖z‖ * Ψ z ^ 2) - v * ∫ r in Ioi 0, G r * r| ≤ M * ∫ r in Ioi 0, |G r| := by
  have hle : ∀ r, |G r| ≤ |G r * r| := by
    intro r
    rcases le_or_gt r R₀ with h | h
    · rw [hG0 r h]; simp
    · rw [abs_mul]
      exact le_mul_of_one_le_right (abs_nonneg _) (by rw [abs_of_pos] <;> linarith)
  have hGabs : IntegrableOn (fun r => |G r|) (Ioi 0) :=
    hGi.norm.mono' hG.abs.aestronglyMeasurable (Eventually.of_forall fun r => by
      rw [Real.norm_eq_abs, abs_abs]; exact hle r)
  have hbd : ∀ r, |G r * r * (J Ψ r - v)| ≤ M * |G r| := by
    intro r
    rcases le_or_gt r R₀ with h | h
    · rw [hG0 r h]; simp
    · have h0 : 0 < r := by linarith
      rw [abs_mul, abs_mul, abs_of_pos h0]
      calc |G r| * r * |J Ψ r - v| ≤ |G r| * r * (M / r) := by gcongr; exact hv r h.le
        _ = M * |G r| := by field_simp
  have hd : IntegrableOn (fun r => G r * r * (J Ψ r - v)) (Ioi 0) :=
    (hGabs.const_mul M).mono'
      ((hG.mul continuous_id).mul ((continuous_J hs).sub continuous_const)).aestronglyMeasurable
      (Eventually.of_forall hbd)
  have hi : IntegrableOn (fun r => G r * r * J Ψ r) (Ioi 0) := by
    refine (hd.add (hGi.mul_const v)).congr (Eventually.of_forall fun r => ?_)
    simp only [Pi.add_apply]
    ring
  obtain ⟨h1, h2⟩ := integrable_and_integral hs hG hi
  refine ⟨h1, ?_⟩
  have h3 : (∫ z : E6, G ‖z‖ * Ψ z ^ 2) - v * ∫ r in Ioi 0, G r * r
      = ∫ r in Ioi (0 : ℝ), G r * r * (J Ψ r - v) := by
    rw [h2, ← integral_const_mul, ← integral_sub hi (hGi.const_mul v)]
    refine integral_congr_ae (Eventually.of_forall fun r => ?_)
    simp only
    ring
  rw [h3, ← integral_const_mul, ← Real.norm_eq_abs]
  exact norm_integral_le_of_norm_le (hGabs.const_mul M) (Eventually.of_forall hbd)

theorem tube_part {Ψ : E6 → ℝ} {a R₀ C : ℝ} (ha : 0 < a) (hC : 1 ≤ C)
    (hs : Continuous Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖)
    {G : ℝ → ℝ} (hG : Continuous G) (hGn : ∀ r, 0 ≤ G r) (hG0 : ∀ r ≤ R₀, G r = 0)
    (hGi : IntegrableOn G (Ioi 0)) :
    IntegrableOn (fun z : E6 => G ‖z‖ * Ψ z ^ 2) (tube a) ∧
      ∫ z in tube a, G ‖z‖ * Ψ z ^ 2 ≤ 3 * capC * a ^ 3 * C ^ 2 * ∫ r in Ioi 0, G r := by
  have hK := capC_nonneg
  have hC0 : 0 < C := by linarith
  set K := 3 * capC * a ^ 3 * C ^ 2 with hKdef
  have hK0 : 0 ≤ K := by positivity
  have hcont : Continuous fun z : E6 => G ‖z‖ * Ψ z ^ 2 :=
    (hG.comp continuous_norm).mul (hs.pow 2)
  have hTm : MeasurableSet (tube a) := (isOpen_tube a).measurableSet
  have hm : Measurable fun z : E6 => ENNReal.ofReal (G ‖z‖ * Ψ z ^ 2) :=
    hcont.measurable.ennreal_ofReal
  have hnn : ∀ z : E6, 0 ≤ G ‖z‖ * Ψ z ^ 2 := fun z => mul_nonneg (hGn _) (sq_nonneg _)
  have main : ∫⁻ z in tube a, ENNReal.ofReal (G ‖z‖ * Ψ z ^ 2)
      ≤ ENNReal.ofReal (K * ∫ r in Ioi 0, G r) := by
    rw [← integral_const_mul, ofReal_integral_eq_lintegral_ofReal (hGi.const_mul K)
      (Eventually.of_forall fun r => mul_nonneg hK0 (hGn r)), ← lintegral_indicator hTm,
      lintegral_polar (hm.indicator hTm)]
    refine setLIntegral_mono' measurableSet_Ioi fun r hr => ?_
    have h0 : (0 : ℝ) < r := hr
    have hpt : ∀ w : Sph, (tube a).indicator
        (fun z : E6 => ENNReal.ofReal (G ‖z‖ * Ψ z ^ 2)) (r • (w : E6))
        ≤ ENNReal.ofReal (G r * (C / r) ^ 2) *
          (tube a).indicator (1 : E6 → ℝ≥0∞) (r • (w : E6)) := by
      intro w
      by_cases hw : r • (w : E6) ∈ tube a
      · rw [indicator_of_mem hw, indicator_of_mem hw, Pi.one_apply, mul_one, norm_smul_sph h0.le]
        refine ENNReal.ofReal_le_ofReal ?_
        rcases le_or_gt r R₀ with h | h
        · rw [hG0 r h]; simp
        · have hb := tube_bound hi htube (z := r • (w : E6))
            (by rw [norm_smul_sph h0.le]; exact h.le) hw
          rw [norm_smul_sph h0.le] at hb
          have := (hp (r • (w : E6))).le
          have := hGn r
          gcongr
      · rw [indicator_of_notMem hw]; exact zero_le
    calc ENNReal.ofReal (r ^ 5) * ∫⁻ w : Sph, (tube a).indicator
          (fun z : E6 => ENNReal.ofReal (G ‖z‖ * Ψ z ^ 2)) (r • (w : E6)) ∂sig
        ≤ ENNReal.ofReal (r ^ 5) * ∫⁻ w : Sph, ENNReal.ofReal (G r * (C / r) ^ 2) *
          (tube a).indicator (1 : E6 → ℝ≥0∞) (r • (w : E6)) ∂sig :=
          mul_le_mul_right (lintegral_mono hpt) _
      _ = ENNReal.ofReal (r ^ 5) * (ENNReal.ofReal (G r * (C / r) ^ 2) *
          sig {w : Sph | r • (w : E6) ∈ tube a}) := by
          rw [lintegral_tube_fun a r ENNReal.ofReal_ne_top]
      _ ≤ ENNReal.ofReal (r ^ 5) * (ENNReal.ofReal (G r * (C / r) ^ 2) *
          ENNReal.ofReal (3 * capC * a ^ 3 / r ^ 3)) :=
          mul_le_mul_right (mul_le_mul_right (sig_tube ha h0) _) _
      _ = ENNReal.ofReal (K * G r) := by
          have h5 := hGn r
          rw [← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity)]
          congr 1
          rw [hKdef]
          field_simp
  have hint : IntegrableOn (fun z : E6 => G ‖z‖ * Ψ z ^ 2) (tube a) := by
    refine ⟨hcont.aestronglyMeasurable, ?_⟩
    rw [hasFiniteIntegral_iff_ofReal (Eventually.of_forall hnn)]
    exact main.trans_lt ENNReal.ofReal_lt_top
  refine ⟨hint, ?_⟩
  rw [← ofReal_integral_eq_lintegral_ofReal hint (Eventually.of_forall hnn)] at main
  exact (ENNReal.ofReal_le_ofReal_iff (mul_nonneg hK0 (integral_nonneg fun r => hGn r))).1 main

end RadConst

theorem exists_radial_const {Ψ : E6 → ℝ} {a R₀ C : ℝ} (ha : 0 < a) (hR : 1 ≤ R₀)
    (haR : 4 * a ≤ R₀) (hC : 1 ≤ C) (hs : ContDiff ℝ ∞ Ψ) (hp : ∀ z, 0 < Ψ z) (hi : Inv6 Ψ)
    (heuler : ∀ z, R₀ ≤ ‖z‖ →
      |fderiv ℝ Ψ z z + 2 * Ψ z| ≤ (tube a).indicator (fun z => C * Ψ z) z)
    (htube : ∀ z, R₀ ≤ ‖z‖ → ‖z.fst‖ < a → (C * ‖z‖)⁻¹ ≤ Ψ z ∧ Ψ z ≤ C / ‖z‖) :
    ∃ v C' : ℝ, 0 < v ∧ C ≤ C' ∧
      (∀ G : ℝ → ℝ, Continuous G → (∀ r ≤ R₀, G r = 0) →
        IntegrableOn (fun r => G r * r) (Ioi 0) →
        Integrable (fun z : E6 => G ‖z‖ * Ψ z ^ 2) ∧
        |(∫ z : E6, G ‖z‖ * Ψ z ^ 2) - v * ∫ r in Ioi 0, G r * r| ≤ C' * ∫ r in Ioi 0, |G r|) ∧
      (∀ G : ℝ → ℝ, Continuous G → (∀ r, 0 ≤ G r) → (∀ r ≤ R₀, G r = 0) →
        IntegrableOn G (Ioi 0) →
        IntegrableOn (fun z : E6 => G ‖z‖ * Ψ z ^ 2) (tube a) ∧
        ∫ z in tube a, G ‖z‖ * Ψ z ^ 2 ≤ C' * ∫ r in Ioi 0, G r) := by
  obtain ⟨v, hv, hvJ⟩ := RadConst.exists_limit ha hR haR hC hs hp hi heuler htube
  refine ⟨v, max C (max (6 * C ^ 3 * RadConst.capC * a ^ 3) (3 * RadConst.capC * a ^ 3 * C ^ 2)),
    hv, le_max_left _ _, fun G hG hG0 hGi => ?_, fun G hG hGn hG0 hGi => ?_⟩
  · obtain ⟨h1, h2⟩ := RadConst.radial_part hs.continuous hR hvJ hG hG0 hGi
    refine ⟨h1, h2.trans (mul_le_mul_of_nonneg_right ?_ (integral_nonneg fun r => abs_nonneg _))⟩
    exact (le_max_left _ _).trans (le_max_right _ _)
  · obtain ⟨h1, h2⟩ := RadConst.tube_part ha hC hs.continuous hp hi htube hG hGn hG0 hGi
    refine ⟨h1, h2.trans (mul_le_mul_of_nonneg_right ?_ (integral_nonneg fun r => hGn r))⟩
    exact (le_max_right _ _).trans (le_max_right _ _)

end Efimov

end


section

/-! Construction of the geometric data `Geom V s`: the explicit functions `Ψ` and `Φ` built from the
two-body resonance, their differential equations and their size near the tubes. -/

open MeasureTheory Filter Topology Set Asymptotics
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

section
namespace Efimov
namespace GeomC

set_option linter.unusedSectionVars false

section general

variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [NormedAddCommGroup F] [InnerProductSpace ℝ F] [FiniteDimensional ℝ F]

theorem contDiff_d {f : E → ℝ} (hf : ContDiff ℝ 2 f) (v : E) :
    ContDiff ℝ 1 (fun y => fderiv ℝ f y v) :=
  (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

/-- Chain rule for the Laplacian of `P ∘ f` with `P` a function of one real variable. -/
theorem lap_comp_real {P P' : ℝ → ℝ} {f : E → ℝ} (hf : ContDiff ℝ 2 f) (hP : ContDiff ℝ 2 P)
    (h1 : ∀ x, HasDerivAt P (P' (f x)) (f x)) {x : E} {p2 : ℝ}
    (h2 : HasDerivAt P' p2 (f x)) :
    (Δ (fun y => P (f y))) x = P' (f x) * (Δ f) x + p2 * ‖∇ f x‖ ^ 2 := by
  let v := stdOrthonormalBasis ℝ E
  have df := hf.differentiable (by norm_num)
  have e1 : ∀ y w, fderiv ℝ (fun y => P (f y)) y w = P' (f y) * fderiv ℝ f y w := by
    intro y w
    have : HasFDerivAt (fun y => P (f y)) (P' (f y) • fderiv ℝ f y) y :=
      (h1 y).comp_hasFDerivAt y (df y).hasFDerivAt
    rw [this.fderiv]; simp
  have hPf : ContDiff ℝ 2 (fun y => P (f y)) := hP.comp hf
  rw [lap_eq v hPf, lap_eq v hf, ← real_inner_self_eq_norm_sq, inner_grad_eq_sum v,
    Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e2 : (fun y => fderiv ℝ (fun y => P (f y)) y (v i))
      = fun y => P' (f y) * fderiv ℝ f y (v i) := by
    ext y; exact e1 y (v i)
  rw [e2]
  have h3 : HasFDerivAt (fun y => P' (f y)) (p2 • fderiv ℝ f x) x :=
    h2.comp_hasFDerivAt x (df x).hasFDerivAt
  have h4 := h3.mul ((contDiff_d hf (v i)).differentiable (by norm_num) x).hasFDerivAt
  have h5 : fderiv ℝ (fun y => P' (f y) * fderiv ℝ f y (v i)) x = _ := h4.fderiv
  rw [h5]
  simp only [add_apply, smul_apply, smul_eq_mul]
  ring

/-- Scaling of the Laplacian. -/
theorem lap_scale {f : E → ℝ} (hf : ContDiff ℝ 2 f) (α : ℝ) (x : E) :
    (Δ (fun y => f (α • y))) x = α ^ 2 * (Δ f) (α • x) := by
  let v := stdOrthonormalBasis ℝ E
  have hl : ∀ y : E, HasFDerivAt (fun y : E => α • y) (α • ContinuousLinearMap.id ℝ E) y :=
    fun y => (hasFDerivAt_id y).const_smul α
  have e : ∀ {g : E → ℝ}, Differentiable ℝ g → ∀ y w,
      fderiv ℝ (fun y => g (α • y)) y w = α * fderiv ℝ g (α • y) w := by
    intro g hg y w
    have : HasFDerivAt (fun y => g (α • y)) ((fderiv ℝ g (α • y)).comp
        (α • ContinuousLinearMap.id ℝ E)) y := (hg (α • y)).hasFDerivAt.comp y (hl y)
    rw [this.fderiv]; simp
  have hg : ContDiff ℝ 2 (fun y => f (α • y)) := hf.comp (contDiff_const_smul α)
  rw [lap_eq v hg, lap_eq v hf, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e2 : (fun y => fderiv ℝ (fun y => f (α • y)) y (v i))
      = fun y => α * fderiv ℝ f (α • y) (v i) := by
    ext y; exact e (hf.differentiable (by norm_num)) y (v i)
  rw [e2]
  have h3 := e ((contDiff_d hf (v i)).differentiable (by norm_num)) x (v i)
  have h4 : DifferentiableAt ℝ (fun y => fderiv ℝ f (α • y) (v i)) x :=
    (((contDiff_d hf (v i)).comp (contDiff_const_smul α)).differentiable (by norm_num)) x
  rw [fderiv_const_mul h4]
  simp only [smul_apply, smul_eq_mul]
  rw [h3]; ring

theorem fderiv_slice_fst {G : WithLp 2 (E × F) → ℝ} (hG : Differentiable ℝ G) (x : E) (y : F) (w : E) :
    fderiv ℝ (fun x => G (WithLp.toLp 2 (x, y))) x w
      = fderiv ℝ G (WithLp.toLp 2 (x, y)) (WithLp.toLp 2 (w, 0)) := by
  let L : E →L[ℝ] WithLp 2 (E × F) :=
    (WithLp.prodContinuousLinearEquiv 2 ℝ E F).symm.toContinuousLinearMap.comp
      (ContinuousLinearMap.inl ℝ E F)
  have h1 : HasFDerivAt (fun x : E => (WithLp.toLp 2 (x, y) : WithLp 2 (E × F))) L x := by
    have : (fun x : E => (WithLp.toLp 2 (x, y) : WithLp 2 (E × F)))
        = fun x => L x + WithLp.toLp 2 (0, y) := by
      ext x : 1
      show WithLp.toLp 2 (x, y) = WithLp.toLp 2 (x, (0 : F)) + WithLp.toLp 2 (0, y)
      rw [← WithLp.toLp_add]; simp
    rw [this]; exact L.hasFDerivAt.add_const _
  have h2 := (hG (WithLp.toLp 2 (x, y))).hasFDerivAt.comp x h1
  have h3 : fderiv ℝ (fun x => G (WithLp.toLp 2 (x, y))) x = _ := h2.fderiv
  rw [h3]; rfl

theorem fderiv_slice_snd {G : WithLp 2 (E × F) → ℝ} (hG : Differentiable ℝ G) (x : E) (y : F) (w : F) :
    fderiv ℝ (fun y => G (WithLp.toLp 2 (x, y))) y w
      = fderiv ℝ G (WithLp.toLp 2 (x, y)) (WithLp.toLp 2 (0, w)) := by
  let L : F →L[ℝ] WithLp 2 (E × F) :=
    (WithLp.prodContinuousLinearEquiv 2 ℝ E F).symm.toContinuousLinearMap.comp
      (ContinuousLinearMap.inr ℝ E F)
  have h1 : HasFDerivAt (fun y : F => (WithLp.toLp 2 (x, y) : WithLp 2 (E × F))) L y := by
    have : (fun y : F => (WithLp.toLp 2 (x, y) : WithLp 2 (E × F)))
        = fun y => L y + WithLp.toLp 2 (x, 0) := by
      ext y : 1
      show WithLp.toLp 2 (x, y) = WithLp.toLp 2 ((0 : E), y) + WithLp.toLp 2 (x, 0)
      rw [← WithLp.toLp_add]; simp
    rw [this]; exact L.hasFDerivAt.add_const _
  have h2 := (hG (WithLp.toLp 2 (x, y))).hasFDerivAt.comp y h1
  have h3 : fderiv ℝ (fun y => G (WithLp.toLp 2 (x, y))) y = _ := h2.fderiv
  rw [h3]; rfl

/-- The Laplacian of a product space is the sum of the Laplacians of the two slices. -/
theorem lap_prod {G : WithLp 2 (E × F) → ℝ} (hG : ContDiff ℝ 2 G) (x : E) (y : F) :
    (Δ G) (WithLp.toLp 2 (x, y)) = (Δ (fun x => G (WithLp.toLp 2 (x, y)))) x
      + (Δ (fun y => G (WithLp.toLp 2 (x, y)))) y := by
  let v := stdOrthonormalBasis ℝ E
  let w := stdOrthonormalBasis ℝ F
  have dG := hG.differentiable (by norm_num)
  have c1 : ContDiff ℝ 2 (fun x : E => G (WithLp.toLp 2 (x, y))) :=
    hG.comp ((WithLp.prodContinuousLinearEquiv 2 ℝ E F).symm.contDiff.comp
      (contDiff_id.prodMk contDiff_const))
  have c2 : ContDiff ℝ 2 (fun y : F => G (WithLp.toLp 2 (x, y))) :=
    hG.comp ((WithLp.prodContinuousLinearEquiv 2 ℝ E F).symm.contDiff.comp
      (contDiff_const.prodMk contDiff_id))
  rw [lap_eq (v.prod w) hG, lap_eq v c1, lap_eq w c2, Fintype.sum_sum_type]
  congr 1
  · refine Finset.sum_congr rfl fun i _ => ?_
    have e1 : (v.prod w) (Sum.inl i) = WithLp.toLp 2 (v i, 0) := by simp [OrthonormalBasis.prod_apply]
    rw [e1]
    have e2 : (fun x => fderiv ℝ (fun x => G (WithLp.toLp 2 (x, y))) x (v i))
        = fun x => fderiv ℝ G (WithLp.toLp 2 (x, y)) (WithLp.toLp 2 (v i, 0)) := by
      ext x; exact fderiv_slice_fst dG x y (v i)
    rw [e2, fderiv_slice_fst (G := fun z => fderiv ℝ G z (WithLp.toLp 2 (v i, 0)))
      ((contDiff_d hG _).differentiable (by norm_num))]
  · refine Finset.sum_congr rfl fun i _ => ?_
    have e1 : (v.prod w) (Sum.inr i) = WithLp.toLp 2 (0, w i) := by simp [OrthonormalBasis.prod_apply]
    rw [e1]
    have e2 : (fun y => fderiv ℝ (fun y => G (WithLp.toLp 2 (x, y))) y (w i))
        = fun y => fderiv ℝ G (WithLp.toLp 2 (x, y)) (WithLp.toLp 2 (0, w i)) := by
      ext y; exact fderiv_slice_snd dG x y (w i)
    rw [e2, fderiv_slice_snd (G := fun z => fderiv ℝ G z (WithLp.toLp 2 (0, w i)))
      ((contDiff_d hG _).differentiable (by norm_num))]

/-- Invariance of the Laplacian under linear isometries. -/
theorem lap_isom (L : E ≃ₗᵢ[ℝ] E) {G : E → ℝ} (hG : ContDiff ℝ 2 G) (x : E) :
    (Δ (fun z => G (L z))) x = (Δ G) (L x) := by
  let v := stdOrthonormalBasis ℝ E
  have e : ∀ {g : E → ℝ}, Differentiable ℝ g → ∀ y w,
      fderiv ℝ (fun y => g (L y)) y w = fderiv ℝ g (L y) (L w) := by
    intro g hg y w
    have : HasFDerivAt (fun y => g (L y)) ((fderiv ℝ g (L y)).comp
        (L.toContinuousLinearEquiv : E →L[ℝ] E)) y :=
      (hg (L y)).hasFDerivAt.comp y L.toContinuousLinearEquiv.hasFDerivAt
    rw [this.fderiv]; rfl
  have hg : ContDiff ℝ 2 (fun y => G (L y)) := hG.comp L.contDiff
  rw [lap_eq v hg, lap_eq (v.map L) hG]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e2 : (fun y => fderiv ℝ (fun y => G (L y)) y (v i))
      = fun y => fderiv ℝ G (L y) (L (v i)) := by
    ext y; exact e (hG.differentiable (by norm_num)) y (v i)
  rw [e2, e ((contDiff_d hG (L (v i))).differentiable (by norm_num))]
  simp

end general

end GeomC
end Efimov
end

section
namespace Efimov
namespace GeomC

open RadialSmooth

/-- The angular profile: `S'' = μ S`, `S` odd. -/
structure Prof (S : ℝ → ℝ) (μ : ℝ) : Prop where
  smooth : ContDiff ℝ ∞ S
  odd : ∀ t, S (-t) = - S t
  ode : ∀ t, deriv (deriv S) t = μ * S t

/-- `q r = S (arctan r) / r`. -/
noncomputable def qf (S : ℝ → ℝ) : ℝ → ℝ := mom 0 (deriv (fun r => S (Real.arctan r)))

/-- `c r = S' (arctan r)`. -/
noncomputable def cf (S : ℝ → ℝ) (r : ℝ) : ℝ := deriv S (Real.arctan r)

variable {S : ℝ → ℝ} {μ : ℝ}

theorem Prof.deriv_smooth (h : Prof S μ) : ContDiff ℝ ∞ (deriv S) :=
  (contDiff_infty_iff_deriv.1 h.smooth).2

theorem Prof.hasDeriv (h : Prof S μ) (t : ℝ) : HasDerivAt S (deriv S t) t :=
  (h.smooth.differentiable (by simp) t).hasDerivAt

theorem Prof.hasDeriv2 (h : Prof S μ) (t : ℝ) : HasDerivAt (deriv S) (μ * S t) t := by
  rw [← h.ode]; exact (h.deriv_smooth.differentiable (by simp) t).hasDerivAt

theorem Prof.zero (h : Prof S μ) : S 0 = 0 := by
  have := h.odd 0; simp only [neg_zero] at this; linarith

theorem Prof.comp_smooth (h : Prof S μ) : ContDiff ℝ ∞ (fun r => S (Real.arctan r)) :=
  h.smooth.comp Real.contDiff_arctan

theorem Prof.qf_smooth (h : Prof S μ) : ContDiff ℝ ∞ (qf S) :=
  contDiff_mom 0 (contDiff_infty_iff_deriv.1 h.comp_smooth).2

theorem Prof.qf_even (h : Prof S μ) (r : ℝ) : qf S (-r) = qf S r :=
  mom_even 0 (fun r => deriv_even (fun r => by rw [Real.arctan_neg, h.odd]) r) r

theorem Prof.S_eq (h : Prof S μ) (r : ℝ) : S (Real.arctan r) = r * qf S r := by
  have := eq_add_mul_mom (h := fun r => S (Real.arctan r)) (h.comp_smooth.of_le (by simp)) r
  simpa [h.zero, qf] using this

theorem Prof.hasDeriv_u (h : Prof S μ) (r : ℝ) :
    HasDerivAt (fun r => S (Real.arctan r)) (cf S r / (1 + r ^ 2)) r := by
  have := (h.hasDeriv (Real.arctan r)).comp r (Real.hasDerivAt_arctan r)
  refine this.congr_deriv ?_
  rw [cf]; ring

theorem Prof.hasDeriv_c (h : Prof S μ) (r : ℝ) :
    HasDerivAt (cf S) (μ * (r * qf S r) / (1 + r ^ 2)) r := by
  have := (h.hasDeriv2 (Real.arctan r)).comp r (Real.hasDerivAt_arctan r)
  refine this.congr_deriv ?_
  rw [h.S_eq]; ring

theorem Prof.hasDeriv_q (h : Prof S μ) (r : ℝ) : HasDerivAt (qf S) (r * dd (qf S) r) r := by
  rw [← deriv_eq_mul_dd h.qf_smooth h.qf_even r]
  exact (h.qf_smooth.differentiable (by simp) r).hasDerivAt

theorem Prof.dd_smooth (h : Prof S μ) : ContDiff ℝ ∞ (dd (qf S)) := contDiff_dd h.qf_smooth

theorem Prof.hasDeriv_p (h : Prof S μ) (r : ℝ) :
    HasDerivAt (dd (qf S)) (r * dd (dd (qf S)) r) r := by
  rw [← deriv_eq_mul_dd h.dd_smooth (dd_even h.qf_even) r]
  exact (h.dd_smooth.differentiable (by simp) r).hasDerivAt

/-- First relation: `q + r q' = c / (1 + r²)`. -/
theorem Prof.rel1 (h : Prof S μ) (r : ℝ) :
    qf S r + r ^ 2 * dd (qf S) r = cf S r / (1 + r ^ 2) := by
  have h1 : HasDerivAt (fun r => r * qf S r) (1 * qf S r + r * (r * dd (qf S) r)) r :=
    (hasDerivAt_id r).mul (h.hasDeriv_q r)
  have h2 := h.hasDeriv_u r
  have e : (fun r => S (Real.arctan r)) = fun r => r * qf S r := funext h.S_eq
  rw [e] at h2
  have := h1.unique h2
  linarith [this]

/-- Second relation: the Laplacian of `q(|v|)` in three dimensions. -/
theorem Prof.rel2 (h : Prof S μ) (r : ℝ) :
    3 * dd (qf S) r + r ^ 2 * dd (dd (qf S)) r = (μ * qf S r - 2 * cf S r) / (1 + r ^ 2) ^ 2 := by
  have hpos : ∀ r : ℝ, (1 + r ^ 2) ≠ 0 := fun r => by positivity
  have cq : Continuous (qf S) := h.qf_smooth.continuous
  have cp : Continuous (dd (qf S)) := h.dd_smooth.continuous
  have cpp : Continuous (dd (dd (qf S))) := (contDiff_dd h.dd_smooth).continuous
  have cc : Continuous (cf S) := continuous_iff_continuousAt.2 fun r => (h.hasDeriv_c r).continuousAt
  have key : ∀ r : ℝ, r ≠ 0 →
      3 * dd (qf S) r + r ^ 2 * dd (dd (qf S)) r = (μ * qf S r - 2 * cf S r) / (1 + r ^ 2) ^ 2 := by
    intro r hr
    have h1 : HasDerivAt (fun r => qf S r + r ^ 2 * dd (qf S) r)
        (r * dd (qf S) r + ((2 * r) * dd (qf S) r + r ^ 2 * (r * dd (dd (qf S)) r))) r := by
      have h0 : HasDerivAt (fun r : ℝ => r ^ 2) (2 * r) r := by simpa using hasDerivAt_pow 2 r
      exact (h.hasDeriv_q r).add (h0.mul (h.hasDeriv_p r))
    have h2 : HasDerivAt (fun r => cf S r / (1 + r ^ 2))
        ((μ * (r * qf S r) / (1 + r ^ 2) * (1 + r ^ 2) - cf S r * (2 * r)) / (1 + r ^ 2) ^ 2) r := by
      have h0 : HasDerivAt (fun r : ℝ => 1 + r ^ 2) (2 * r) r := by
        simpa using (hasDerivAt_pow 2 r).const_add 1
      exact (h.hasDeriv_c r).div h0 (hpos r)
    have e : (fun r => qf S r + r ^ 2 * dd (qf S) r) = fun r => cf S r / (1 + r ^ 2) :=
      funext h.rel1
    rw [e] at h1
    have h3 := h1.unique h2
    have h4 : r * (3 * dd (qf S) r + r ^ 2 * dd (dd (qf S)) r)
        = r * ((μ * qf S r - 2 * cf S r) / (1 + r ^ 2) ^ 2) := by
      have := hpos r
      rw [div_mul_cancel₀ _ this] at h3
      calc _ = r * dd (qf S) r + ((2 * r) * dd (qf S) r + r ^ 2 * (r * dd (dd (qf S)) r)) := by ring
        _ = _ := h3
        _ = _ := by ring
    exact mul_left_cancel₀ hr h4
  have := Continuous.ext_on (dense_compl_singleton (0 : ℝ))
    (f := fun r => 3 * dd (qf S) r + r ^ 2 * dd (dd (qf S)) r)
    (g := fun r => (μ * qf S r - 2 * cf S r) / (1 + r ^ 2) ^ 2) (by fun_prop)
    (Continuous.div (by fun_prop) (by fun_prop) fun r => pow_ne_zero 2 (hpos r))
    (fun r hr => key r hr)
  exact congrFun this r

/-- `P(α) = α² q(α b) / 2`. -/
theorem Prof.hasDeriv_P (h : Prof S μ) (b α : ℝ) :
    HasDerivAt (fun α => 1 / 2 * α ^ 2 * qf S (α * b))
      (1 / 2 * α * (qf S (α * b) + cf S (α * b) / (1 + (α * b) ^ 2))) α := by
  have h1 : HasDerivAt (fun α : ℝ => α * b) b α := by simpa using (hasDerivAt_id α).mul_const b
  have h2 : HasDerivAt (fun α => qf S (α * b)) ((α * b) * dd (qf S) (α * b) * b) α :=
    (h.hasDeriv_q (α * b)).comp α h1
  have h3 : HasDerivAt (fun α : ℝ => 1 / 2 * α ^ 2) α α := by
    have := (hasDerivAt_pow 2 α).const_mul (1 / 2 : ℝ)
    refine this.congr_deriv ?_
    norm_num
    ring
  refine (h3.mul h2).congr_deriv ?_
  rw [← h.rel1]; ring

theorem Prof.hasDeriv_P2 (h : Prof S μ) (b α : ℝ) :
    HasDerivAt (fun α => 1 / 2 * α * (qf S (α * b) + cf S (α * b) / (1 + (α * b) ^ 2)))
      ((cf S (α * b) + 1 / 2 * μ * (α * b) ^ 2 * qf S (α * b)) / (1 + (α * b) ^ 2) ^ 2) α := by
  have hpos : (1 + (α * b) ^ 2) ≠ 0 := by positivity
  have h1 : HasDerivAt (fun α : ℝ => α * b) b α := by simpa using (hasDerivAt_id α).mul_const b
  have h2 : HasDerivAt (fun α => qf S (α * b)) ((α * b) * dd (qf S) (α * b) * b) α :=
    (h.hasDeriv_q (α * b)).comp α h1
  have h3 : HasDerivAt (fun α => cf S (α * b))
      (μ * ((α * b) * qf S (α * b)) / (1 + (α * b) ^ 2) * b) α := HasDerivAt.comp (h₂ := cf S) α (h.hasDeriv_c (α * b)) h1
  have h4 : HasDerivAt (fun α : ℝ => 1 + (α * b) ^ 2) (2 * (α * b) * b) α := by
    simpa using (h1.pow 2).const_add 1
  have h5 : HasDerivAt (fun α : ℝ => 1 / 2 * α) (1 / 2) α := by
    simpa using (hasDerivAt_id α).const_mul (1 / 2 : ℝ)
  refine (h5.mul (h2.add (h3.div h4 hpos))).congr_deriv ?_
  simp only [Pi.add_apply, Pi.div_apply]
  have h6 := h.rel1 (α * b)
  have h7 : (α * b) ^ 2 * dd (qf S) (α * b) = cf S (α * b) / (1 + (α * b) ^ 2) - qf S (α * b) := by
    linarith
  have h8 : 1 / 2 * α * (α * b * dd (qf S) (α * b) * b) = 1 / 2 * ((α * b) ^ 2 * dd (qf S) (α * b)) := by
    ring
  rw [mul_add (1 / 2 * α) (α * b * dd (qf S) (α * b) * b), h8, h7]
  field_simp
  ring

end GeomC
end Efimov
end

section
namespace Efimov
namespace GeomC

set_option linter.unusedSectionVars false

open RadialSmooth

/-- Data of the two-body resonance. -/
structure Res (V : Space → ℝ) (f : Space → ℝ) (a : ℝ) : Prop where
  a_pos : 0 < a
  smooth : ContDiff ℝ ∞ f
  pos : ∀ x, 0 < f x
  radial : ∀ x y, ‖x‖ = ‖y‖ → f x = f y
  far : ∀ x, a ≤ ‖x‖ → f x = ‖x‖⁻¹
  pot : ∀ x, a ≤ ‖x‖ → V x = 0
  eq : ∀ x, (Δ f) x = V x * f x

/-- The contribution of one pair. -/
noncomputable def pf (S : ℝ → ℝ) (f : Space → ℝ) (z : E6) : ℝ :=
  1 / 2 * f z.fst ^ 2 * qf S (f z.fst * ‖z.snd‖)

variable {S : ℝ → ℝ} {μ : ℝ} {V f : Space → ℝ} {a : ℝ}

theorem Res.grad_far (h : Res V f a) {x : Space} (hx : a < ‖x‖) (w : Space) :
    fderiv ℝ f x w = -(‖x‖⁻¹ / ‖x‖ ^ 2) * ⟪x, w⟫_ℝ := by
  have hx0 : 0 < ‖x‖ := h.a_pos.trans hx
  have hne : x ≠ 0 := norm_pos_iff.1 hx0
  have e : f =ᶠ[𝓝 x] fun y => Real.exp (-Real.log ‖y‖) := by
    have h1 : ∀ᶠ y : Space in 𝓝 x, a < ‖y‖ := continuous_norm.continuousAt.eventually_const_lt hx
    filter_upwards [h1] with y hy
    rw [h.far y hy.le, Real.exp_neg, Real.exp_log (h.a_pos.trans hy)]
  have hd : HasDerivAt (fun t : ℝ => Real.exp (-t)) (-Real.exp (-Real.log ‖x‖)) (Real.log ‖x‖) := by
    simpa using ((hasDerivAt_id (Real.log ‖x‖)).neg).exp
  rw [e.fderiv_eq, RadGen.fderiv_rad (h := fun t => Real.exp (-t)) hne hd.differentiableAt, hd.deriv,
    Real.exp_neg, Real.exp_log hx0]
  ring

theorem Res.norm_grad_far (h : Res V f a) {x : Space} (hx : a < ‖x‖) :
    ‖∇ f x‖ ^ 2 = (‖x‖⁻¹) ^ 4 := by
  have hx0 : 0 < ‖x‖ := h.a_pos.trans hx
  have e : ∇ f x = (-(‖x‖⁻¹ / ‖x‖ ^ 2)) • x := by
    refine ext_inner_right ℝ fun w => ?_
    rw [inner_gradient_left, h.grad_far hx, real_inner_smul_left]
  rw [e, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
  field_simp

section
variable (hS : Prof S μ) (hf : Res V f a)
include hS hf

theorem pf_eq (z : E6) :
    pf S f z = 1 / 2 * f z.fst ^ 2 * (fun v : Space => qf S ‖v‖) (f z.fst • z.snd) := by
  simp only [pf, norm_smul, Real.norm_eq_abs, abs_of_pos (hf.pos _)]

theorem pf_smooth : ContDiff ℝ ∞ (pf S f) := by
  have e : pf S f = fun z : E6 =>
      1 / 2 * f z.fst ^ 2 * (fun v : Space => qf S ‖v‖) (f z.fst • z.snd) := funext (pf_eq hS hf)
  rw [e]
  have h1 : ContDiff ℝ ∞ (fun v : Space => qf S ‖v‖) := contDiff_comp_norm hS.qf_smooth hS.qf_even
  have h2 : ContDiff ℝ ∞ (fun z : E6 => z.fst) := (WithLp.fstL 2 ℝ Space Space).contDiff
  have h3 : ContDiff ℝ ∞ (fun z : E6 => z.snd) := (WithLp.sndL 2 ℝ Space Space).contDiff
  have h4 : ContDiff ℝ ∞ (fun z : E6 => f z.fst) := hf.smooth.comp h2
  exact (contDiff_const.mul (h4.pow 2)).mul (h1.comp (h4.smul h3))

/-- The two-body operator applied to the pair function. -/
theorem lap_pf (x Y : Space) :
    -(Δ (pf S f)) (WithLp.toLp 2 (x, Y)) + V x * pf S f (WithLp.toLp 2 (x, Y))
      = -(1 / 2 * V x * f x ^ 2 * cf S (f x * ‖Y‖) / (1 + (f x * ‖Y‖) ^ 2))
        - ‖∇ f x‖ ^ 2 * (cf S (f x * ‖Y‖) + 1 / 2 * μ * (f x * ‖Y‖) ^ 2 * qf S (f x * ‖Y‖))
            / (1 + (f x * ‖Y‖) ^ 2) ^ 2
        - 1 / 2 * f x ^ 4 * (μ * qf S (f x * ‖Y‖) - 2 * cf S (f x * ‖Y‖))
            / (1 + (f x * ‖Y‖) ^ 2) ^ 2 := by
  have h2 : (2 : ℕ∞ω) ≤ ∞ := by norm_cast
  rw [lap_prod ((pf_smooth hS hf).of_le h2)]
  -- first slice
  have s1 : (fun x : Space => pf S f (WithLp.toLp 2 (x, Y)))
      = fun x => (fun α => 1 / 2 * α ^ 2 * qf S (α * ‖Y‖)) (f x) := rfl
  have hP : ContDiff ℝ 2 (fun α => 1 / 2 * α ^ 2 * qf S (α * ‖Y‖)) :=
    (contDiff_const.mul (contDiff_id.pow 2)).mul
      ((hS.qf_smooth.of_le h2).comp (contDiff_id.mul contDiff_const))
  have e1 := lap_comp_real (hf.smooth.of_le h2) hP (fun x => hS.hasDeriv_P ‖Y‖ (f x)) (x := x)
    (hS.hasDeriv_P2 ‖Y‖ (f x))
  -- second slice
  have hQ : ContDiff ℝ ∞ (fun v : Space => qf S ‖v‖) := contDiff_comp_norm hS.qf_smooth hS.qf_even
  have s2 : (fun Y : Space => pf S f (WithLp.toLp 2 (x, Y)))
      = (1 / 2 * f x ^ 2) • (fun Y : Space => (fun v : Space => qf S ‖v‖) (f x • Y)) := by
    ext Y; exact pf_eq hS hf (WithLp.toLp 2 (x, Y))
  have hQs : ContDiff ℝ 2 (fun Y : Space => (fun v : Space => qf S ‖v‖) (f x • Y)) :=
    (hQ.of_le h2).comp (contDiff_const_smul (f x))
  have e2 : (Δ (fun Y : Space => pf S f (WithLp.toLp 2 (x, Y)))) Y
      = 1 / 2 * f x ^ 2 * (f x ^ 2 * ((μ * qf S (f x * ‖Y‖) - 2 * cf S (f x * ‖Y‖))
            / (1 + (f x * ‖Y‖) ^ 2) ^ 2)) := by
    rw [s2, InnerProductSpace.laplacian_smul _ hQs.contDiffAt, lap_scale (hQ.of_le h2),
      TwoBody.laplacian_comp_norm hS.qf_smooth hS.qf_even, hS.rel2, norm_smul, Real.norm_eq_abs,
      abs_of_pos (hf.pos x), smul_eq_mul]
  have e3 : pf S f (WithLp.toLp 2 (x, Y)) = 1 / 2 * f x ^ 2 * qf S (f x * ‖Y‖) := rfl
  rw [s1, e1, e2, hf.eq, e3]
  ring

/-- Outside the interaction range the pair function solves the free equation with a centrifugal
term. -/
theorem lap_pf_far {z : E6} (hz : a < ‖z.fst‖) :
    -(Δ (pf S f)) z + V z.fst * pf S f z = -(μ / ‖z‖ ^ 2 * pf S f z) := by
  have h0 : 0 < ‖z.fst‖ := hf.a_pos.trans hz
  have h1 := lap_pf hS hf z.fst z.snd
  have ez : WithLp.toLp 2 (z.fst, z.snd) = z := rfl
  rw [ez, hf.norm_grad_far hz, hf.pot _ hz.le, hf.far _ hz.le] at h1
  rw [hf.pot _ hz.le, h1, pf, hf.far _ hz.le, WithLp.prod_norm_sq_eq_of_L2]
  have h2 : ‖z.fst‖ ^ 2 + ‖z.snd‖ ^ 2 ≠ 0 := by positivity
  generalize qf S (‖z.fst‖⁻¹ * ‖z.snd‖) = q
  generalize cf S (‖z.fst‖⁻¹ * ‖z.snd‖) = c
  field_simp
  ring

/-- Euler derivative of the pair function. -/
theorem euler_pf (z : E6) :
    fderiv ℝ (pf S f) z z = 1 / 2 * f z.fst * (qf S (f z.fst * ‖z.snd‖)
        + cf S (f z.fst * ‖z.snd‖) / (1 + (f z.fst * ‖z.snd‖) ^ 2)) * fderiv ℝ f z.fst z.fst
      + 1 / 2 * f z.fst ^ 2 * (cf S (f z.fst * ‖z.snd‖) / (1 + (f z.fst * ‖z.snd‖) ^ 2)
          - qf S (f z.fst * ‖z.snd‖)) := by
  have dF := (pf_smooth hS hf).differentiable (by simp)
  have ez : (z : E6) = WithLp.toLp 2 (z.fst, 0) + WithLp.toLp 2 (0, z.snd) := by
    apply E6.ext <;> simp
  have e0 : fderiv ℝ (pf S f) z z = fderiv ℝ (pf S f) z (WithLp.toLp 2 (z.fst, 0))
      + fderiv ℝ (pf S f) z (WithLp.toLp 2 (0, z.snd)) := by
    rw [← map_add, ← ez]
  have e1 := fderiv_slice_fst dF z.fst z.snd z.fst
  have e2 := fderiv_slice_snd dF z.fst z.snd z.snd
  have ez' : WithLp.toLp 2 (z.fst, z.snd) = z := rfl
  rw [ez'] at e1 e2
  rw [e0, ← e1, ← e2]
  congr 1
  · have : HasFDerivAt (fun x : Space => pf S f (WithLp.toLp 2 (x, z.snd)))
        ((1 / 2 * f z.fst * (qf S (f z.fst * ‖z.snd‖) + cf S (f z.fst * ‖z.snd‖)
          / (1 + (f z.fst * ‖z.snd‖) ^ 2))) • fderiv ℝ f z.fst) z.fst :=
      (hS.hasDeriv_P ‖z.snd‖ (f z.fst)).comp_hasFDerivAt z.fst
        (hf.smooth.differentiable (by simp) _).hasFDerivAt
    rw [this.fderiv]; simp
  · have s2 : (fun Y : Space => pf S f (WithLp.toLp 2 (z.fst, Y)))
        = fun Y : Space => (1 / 2 * f z.fst ^ 2) * (fun v : Space => qf S ‖v‖) (f z.fst • Y) := by
      ext Y; exact pf_eq hS hf (WithLp.toLp 2 (z.fst, Y))
    have h1 : HasFDerivAt (fun Y : Space => f z.fst • Y)
        (f z.fst • ContinuousLinearMap.id ℝ Space) z.snd :=
      (f z.fst • ContinuousLinearMap.id ℝ Space).hasFDerivAt
    have h2 := (hasFDerivAt_comp_norm (E := Space) hS.qf_smooth hS.qf_even
      (f z.fst • z.snd)).comp z.snd h1
    have h3 := h2.const_mul (1 / 2 * f z.fst ^ 2)
    have h4 : fderiv ℝ (fun Y : Space => (1 / 2 * f z.fst ^ 2) *
        (fun v : Space => qf S ‖v‖) (f z.fst • Y)) z.snd = _ := h3.fderiv
    rw [s2, h4]
    have h5 := hS.rel1 (f z.fst * ‖z.snd‖)
    simp only [smul_apply, ContinuousLinearMap.comp_apply, innerSL_apply_apply, smul_eq_mul,
      ContinuousLinearMap.id_apply, norm_smul, Real.norm_eq_abs, abs_of_pos (hf.pos _),
      real_inner_self_eq_norm_sq]
    rw [← h5]
    ring

theorem euler_pf_far {z : E6} (hz : a < ‖z.fst‖) : fderiv ℝ (pf S f) z z = -(2 * pf S f z) := by
  have h0 : 0 < ‖z.fst‖ := hf.a_pos.trans hz
  rw [euler_pf hS hf, hf.grad_far hz, real_inner_self_eq_norm_sq, pf, hf.far _ hz.le]
  field_simp
  ring

end

end GeomC
end Efimov
end

section
namespace Efimov
namespace GeomC

set_option linter.unusedSectionVars false

/-- The filter "`z` in the first tube of radius `A`, `‖z‖ → ∞`". -/
noncomputable def lt (A : ℝ) : Filter E6 := comap (fun z : E6 => ‖z‖) atTop ⊓ 𝓟 {z | ‖z.fst‖ < A}

variable {S : ℝ → ℝ} {μ : ℝ} {V f : Space → ℝ} {a A : ℝ}

theorem lt_norm : Tendsto (fun z : E6 => ‖z‖) (lt A) atTop := tendsto_comap.mono_left inf_le_left

theorem lt_mem : ∀ᶠ z in lt A, ‖z.fst‖ < A := by
  have : {z : E6 | ‖z.fst‖ < A} ∈ lt A := mem_inf_of_right (mem_principal_self _)
  exact this

theorem lt_iff {p : E6 → Prop} : (∀ᶠ z in lt A, p z) ↔ ∃ R : ℝ, ∀ z : E6, R ≤ ‖z‖ → ‖z.fst‖ < A → p z := by
  rw [lt, eventually_inf_principal, eventually_comap, eventually_atTop]
  constructor
  · rintro ⟨R, h⟩; exact ⟨R, fun z hz => h _ hz z rfl⟩
  · rintro ⟨R, h⟩; exact ⟨R, fun b hb z hz => h z (hz ▸ hb)⟩

theorem bdd_fst {g : Space → ℝ} (hg : Continuous g) :
    (fun z : E6 => g z.fst) =O[lt A] fun _ => (1 : ℝ) := by
  obtain ⟨C, hC⟩ := (isCompact_closedBall (0 : Space) A).exists_bound_of_continuousOn hg.continuousOn
  refine IsBigO.of_bound C ?_
  filter_upwards [lt_mem] with z hz
  simpa using hC z.fst (by simpa using hz.le)

theorem snd_ge : ∀ᶠ z in lt A, ‖z‖ / 2 ≤ ‖z.snd‖ := by
  filter_upwards [lt_mem, lt_norm.eventually_ge_atTop (2 * A), lt_norm.eventually_ge_atTop 0] with z h1 h2 h3
  have h4 : ‖z‖ ^ 2 = ‖z.fst‖ ^ 2 + ‖z.snd‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 _
  have h5 : 0 ≤ ‖z.fst‖ := norm_nonneg _
  by_contra h6
  push Not at h6
  nlinarith [norm_nonneg z.snd]

theorem norm_pos_ev : ∀ᶠ z in lt A, 0 < ‖z‖ := lt_norm.eventually_gt_atTop 0

theorem inv_snd : (fun z : E6 => ‖z.snd‖⁻¹) =O[lt A] fun z => ‖z‖⁻¹ := by
  refine IsBigO.of_bound 2 ?_
  filter_upwards [snd_ge, norm_pos_ev] with z h1 h2
  rw [norm_inv, norm_inv, norm_norm, norm_norm, ← div_eq_mul_inv, inv_eq_one_div,
    div_le_div_iff₀ (by linarith) h2]
  linarith

theorem snd_le : (fun z : E6 => ‖z.snd‖) =O[lt A] fun z => ‖z‖ := by
  refine IsBigO.of_bound 1 (Eventually.of_forall fun z => ?_)
  rw [norm_norm, norm_norm, one_mul]
  have h4 : ‖z‖ ^ 2 = ‖z.fst‖ ^ 2 + ‖z.snd‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 _
  exact abs_le_of_sq_le_sq' (by nlinarith [sq_nonneg ‖z.fst‖]) (norm_nonneg _) |>.2

/-- The argument of the profile. -/
noncomputable def rr (f : Space → ℝ) (z : E6) : ℝ := f z.fst * ‖z.snd‖

section
variable (hS : Prof S μ) (hf : Res V f a)
include hf

theorem f_inv : (fun z : E6 => (f z.fst)⁻¹) =O[lt A] fun _ => (1 : ℝ) :=
  bdd_fst (hf.smooth.continuous.inv₀ fun x => (hf.pos x).ne')

theorem f_bdd : (fun z : E6 => f z.fst) =O[lt A] fun _ => (1 : ℝ) := bdd_fst hf.smooth.continuous

theorem rr_inv : (fun z : E6 => (rr f z)⁻¹) =O[lt A] fun z => ‖z‖⁻¹ := by
  have := (f_inv (A := A) hf).mul inv_snd
  refine (this.congr (fun z => ?_) fun z => ?_)
  · rw [rr, mul_inv]
  · ring

theorem rr_pos : ∀ᶠ z in lt A, 0 < rr f z := by
  filter_upwards [snd_ge, norm_pos_ev] with z h1 h2
  exact mul_pos (hf.pos _) (by linarith)

theorem rr_tendsto : Tendsto (rr f) (lt A) atTop := by
  have h1 : Tendsto (fun z : E6 => ‖z‖⁻¹) (lt A) (𝓝 0) := tendsto_inv_atTop_zero.comp lt_norm
  have h2 : Tendsto (fun z : E6 => (rr f z)⁻¹) (lt A) (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.2 ⟨(rr_inv hf).trans_tendsto h1,
      (rr_pos hf).mono fun z hz => inv_pos.2 hz⟩
  have := tendsto_inv_nhdsGT_zero.comp h2
  simpa [Function.comp_def] using this

theorem arct : Tendsto (fun z => Real.arctan (rr f z)) (lt A) (𝓝 (Real.pi / 2)) :=
  (Real.tendsto_arctan_atTop.mono_right nhdsWithin_le_nhds).comp (rr_tendsto hf)

theorem arct_sub : (fun z => Real.arctan (rr f z) - Real.pi / 2) =O[lt A] fun z => ‖z‖⁻¹ := by
  refine IsBigO.trans ?_ (rr_inv hf)
  refine IsBigO.of_bound 1 ?_
  filter_upwards [rr_pos hf] with z hz
  have h1 : Real.arctan (rr f z) - Real.pi / 2 = -Real.arctan (rr f z)⁻¹ := by
    rw [Real.arctan_inv_of_pos hz]; ring
  have h2 : 0 ≤ (rr f z)⁻¹ := (inv_pos.2 hz).le
  have h3 : 0 ≤ Real.arctan (rr f z)⁻¹ := Real.arctan_nonneg.2 h2
  rw [h1, norm_neg, one_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg h3, abs_of_nonneg h2]
  exact Real.arctan_le_self h2

include hS

theorem S_bdd : (fun z => S (Real.arctan (rr f z))) =O[lt A] fun _ => (1 : ℝ) :=
  ((hS.smooth.continuous.tendsto _).comp (arct hf)).isBigO_one ℝ

theorem S_inv (h0 : S (Real.pi / 2) ≠ 0) :
    (fun z => (S (Real.arctan (rr f z)))⁻¹) =O[lt A] fun _ => (1 : ℝ) :=
  (((hS.smooth.continuous.tendsto _).comp (arct hf)).inv₀ h0).isBigO_one ℝ

theorem c_bdd : (fun z => cf S (rr f z)) =O[lt A] fun _ => (1 : ℝ) :=
  ((hS.deriv_smooth.continuous.tendsto _).comp (arct hf)).isBigO_one ℝ

theorem c_sub : (fun z => cf S (rr f z) - deriv S (Real.pi / 2)) =O[lt A] fun z => ‖z‖⁻¹ :=
  (((hS.hasDeriv2 (Real.pi / 2)).differentiableAt.isBigO_sub).comp_tendsto (arct hf)).trans
    (arct_sub hf)

theorem q_eq : (fun z => qf S (rr f z)) =ᶠ[lt A] fun z => S (Real.arctan (rr f z)) * (rr f z)⁻¹ := by
  filter_upwards [rr_pos hf] with z hz
  rw [hS.S_eq]; field_simp

theorem q_O : (fun z => qf S (rr f z)) =O[lt A] fun z => ‖z‖⁻¹ := by
  refine (q_eq hS hf).trans_isBigO ?_
  simpa using (S_bdd hS hf).mul (rr_inv hf)

theorem den_O : (fun z => (1 + rr f z ^ 2)⁻¹) =O[lt A] fun z => (‖z‖⁻¹) ^ 2 := by
  refine IsBigO.trans ?_ ((rr_inv hf).pow 2)
  refine IsBigO.of_bound 1 ?_
  filter_upwards [rr_pos hf] with z hz
  rw [one_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by positivity), abs_of_pos (by positivity),
    inv_pow]
  exact inv_anti₀ (by positivity) (by linarith)

theorem inv_O_one : (fun z : E6 => ‖z‖⁻¹) =O[lt A] fun _ => (1 : ℝ) :=
  (tendsto_inv_atTop_zero.comp lt_norm).isBigO_one ℝ

/-- Upper bound for the pair function in the tube. -/
theorem pf_O : pf S f =O[lt A] fun z => ‖z‖⁻¹ := by
  have h1 : pf S f = fun z => 1 / 2 * f z.fst ^ 2 * qf S (rr f z) := rfl
  rw [h1]
  have h2 : (fun z : E6 => 1 / 2 * f z.fst ^ 2) =O[lt A] fun _ => (1 : ℝ) := by
    simpa using ((f_bdd hf).pow 2).const_mul_left (1 / 2)
  simpa using h2.mul (q_O hS hf)

/-- Lower bound for the pair function in the tube. -/
theorem pf_inv_O (h0 : S (Real.pi / 2) ≠ 0) : (fun z : E6 => ‖z‖⁻¹) =O[lt A] pf S f := by
  have h1 : (fun z : E6 => (pf S f z)⁻¹) =O[lt A] fun z => ‖z‖ := by
    have e : (fun z : E6 => (pf S f z)⁻¹) =ᶠ[lt A] fun z =>
        2 * ((f z.fst)⁻¹ * (S (Real.arctan (rr f z)))⁻¹ * ‖z.snd‖) := by
      filter_upwards [q_eq hS hf, rr_pos hf] with z h1 h2
      have h3 : pf S f z = 1 / 2 * f z.fst ^ 2 * qf S (rr f z) := rfl
      have h4 : 0 < f z.fst := hf.pos _
      have h5 : 0 < ‖z.snd‖ := by
        rw [rr] at h2; exact (pos_iff_pos_of_mul_pos h2).1 h4
      rw [h3, h1, rr]
      simp only [mul_inv, inv_inv]
      field_simp
    refine e.trans_isBigO ?_
    have := (((f_inv (A := A) hf).mul (S_inv hS hf h0)).mul snd_le).const_mul_left 2
    simpa using this
  have h2 := h1.inv_rev (by
    filter_upwards [((hS.smooth.continuous.tendsto _).comp (arct (A := A) hf)).eventually_ne h0,
      q_eq hS hf, rr_pos hf] with z h1 h2 h3 h4
    have h5 : pf S f z = 1 / 2 * f z.fst ^ 2 * qf S (rr f z) := rfl
    have h6 : f z.fst ≠ 0 := (hf.pos _).ne'
    rw [inv_eq_zero, h5, h2] at h4
    simp only [Function.comp_apply] at h1
    simp [h6, h1, h3.ne'] at h4)
  simpa using h2

/-- Euler defect in the tube. -/
theorem euler_O (h0 : S (Real.pi / 2) ≠ 0) :
    (fun z => fderiv ℝ (pf S f) z z + 2 * pf S f z) =O[lt A] pf S f := by
  refine IsBigO.trans ?_ (pf_inv_O hS hf h0)
  have e : (fun z => fderiv ℝ (pf S f) z z + 2 * pf S f z) = fun z =>
      1 / 2 * (f z.fst * (qf S (rr f z) + cf S (rr f z) * (1 + rr f z ^ 2)⁻¹) *
        fderiv ℝ f z.fst z.fst)
      + 1 / 2 * (f z.fst ^ 2 * (cf S (rr f z) * (1 + rr f z ^ 2)⁻¹ + qf S (rr f z))) := by
    ext z
    rw [euler_pf hS hf, pf]
    simp only [rr]
    ring
  rw [e]
  have h1 : (fun z => cf S (rr f z) * (1 + rr f z ^ 2)⁻¹) =O[lt A] fun z => ‖z‖⁻¹ := by
    have := (c_bdd (A := A) hS hf).mul (den_O hS hf)
    refine this.trans ?_
    have h2 := (inv_O_one (A := A) hS hf).mul (isBigO_refl (fun z : E6 => ‖z‖⁻¹) (lt A))
    refine IsBigO.congr h2 (fun z => by ring) fun z => by ring
  have h3 : (fun z : E6 => fderiv ℝ f z.fst z.fst) =O[lt A] fun _ => (1 : ℝ) := by
    refine bdd_fst (g := fun x => fderiv ℝ f x x) ?_
    exact (hf.smooth.continuous_fderiv (by simp)).clm_apply continuous_id
  refine IsBigO.add ?_ ?_
  · have := (((f_bdd (A := A) hf).mul ((q_O hS hf).add h1)).mul h3).const_mul_left (1 / 2)
    simpa using this
  · have := (((f_bdd (A := A) hf).pow 2).mul (h1.add (q_O hS hf))).const_mul_left (1 / 2)
    simpa using this

/-- The two-body operator on the pair function in the tube. -/
theorem hop_O (hV : Continuous V) :
    (fun z => (-(Δ (pf S f)) z + V z.fst * pf S f z)
      + 1 / 2 * V z.fst * deriv S (Real.pi / 2) * (‖z‖⁻¹) ^ 2) =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
  have e : ∀ᶠ z in lt A, (-(Δ (pf S f)) z + V z.fst * pf S f z)
      + 1 / 2 * V z.fst * deriv S (Real.pi / 2) * (‖z‖⁻¹) ^ 2
      = -(1 / 2) * V z.fst * (cf S (rr f z) * (f z.fst ^ 2 * ‖z.fst‖ ^ 2 - 1) *
            ((1 + rr f z ^ 2)⁻¹ * (‖z‖⁻¹) ^ 2)
          + (cf S (rr f z) - deriv S (Real.pi / 2)) * (‖z‖⁻¹) ^ 2)
        - ‖∇ f z.fst‖ ^ 2 * (cf S (rr f z) * (1 + rr f z ^ 2)⁻¹ ^ 2
            + 1 / 2 * μ * S (Real.arctan (rr f z)) * (rr f z * (1 + rr f z ^ 2)⁻¹ ^ 2))
        - 1 / 2 * f z.fst ^ 4 * ((μ * qf S (rr f z) - 2 * cf S (rr f z)) * (1 + rr f z ^ 2)⁻¹ ^ 2) := by
    filter_upwards [norm_pos_ev] with z hz
    have h1 := lap_pf hS hf z.fst z.snd
    have ez : WithLp.toLp 2 (z.fst, z.snd) = z := rfl
    rw [ez] at h1
    rw [h1, hS.S_eq]
    have h2 : ‖z‖ ^ 2 = ‖z.fst‖ ^ 2 + ‖z.snd‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 _
    have h3 : (1 + (f z.fst * ‖z.snd‖) ^ 2) ≠ 0 := by positivity
    simp only [rr]
    have h4 : f z.fst ^ 2 / (1 + (f z.fst * ‖z.snd‖) ^ 2) - (‖z‖⁻¹) ^ 2
        = (f z.fst ^ 2 * ‖z.fst‖ ^ 2 - 1) * ((1 + (f z.fst * ‖z.snd‖) ^ 2)⁻¹ * (‖z‖⁻¹) ^ 2) := by
      field_simp
      rw [h2]; ring
    have h5 : f z.fst ^ 2 / (1 + (f z.fst * ‖z.snd‖) ^ 2) = (‖z‖⁻¹) ^ 2 +
        (f z.fst ^ 2 * ‖z.fst‖ ^ 2 - 1) * ((1 + (f z.fst * ‖z.snd‖) ^ 2)⁻¹ * (‖z‖⁻¹) ^ 2) := by
      rw [← h4]; ring
    have h6 : 1 / 2 * V z.fst * f z.fst ^ 2 * cf S (f z.fst * ‖z.snd‖) / (1 + (f z.fst * ‖z.snd‖) ^ 2)
        = 1 / 2 * V z.fst * cf S (f z.fst * ‖z.snd‖) *
          (f z.fst ^ 2 / (1 + (f z.fst * ‖z.snd‖) ^ 2)) := by ring
    rw [h6, h5]
    simp only [div_eq_mul_inv, inv_pow]
    ring
  refine IsBigO.congr' ?_ (e.mono fun z hz => hz.symm) EventuallyEq.rfl
  have bV : (fun z : E6 => V z.fst) =O[lt A] fun _ => (1 : ℝ) := bdd_fst hV
  have bG : (fun z : E6 => ‖∇ f z.fst‖ ^ 2) =O[lt A] fun _ => (1 : ℝ) :=
    bdd_fst (g := fun x => ‖∇ f x‖ ^ 2) ((grad_continuous (hf.smooth.of_le (by simp))).norm.pow 2)
  have bX : (fun z : E6 => f z.fst ^ 2 * ‖z.fst‖ ^ 2 - 1) =O[lt A] fun _ => (1 : ℝ) :=
    bdd_fst (g := fun x => f x ^ 2 * ‖x‖ ^ 2 - 1)
      (((hf.smooth.continuous.pow 2).mul (continuous_norm.pow 2)).sub continuous_const)
  have b4 : (fun z : E6 => 1 / 2 * f z.fst ^ 4) =O[lt A] fun _ => (1 : ℝ) :=
    bdd_fst (g := fun x => 1 / 2 * f x ^ 4) (continuous_const.mul (hf.smooth.continuous.pow 4))
  have hd := den_O (A := A) hS hf
  have hc := c_bdd (A := A) hS hf
  have h1i := inv_O_one (A := A) hS hf
  have up : ∀ {g : E6 → ℝ} {n : ℕ}, g =O[lt A] (fun z => (‖z‖⁻¹) ^ (3 + n)) →
      g =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
    intro g n hg
    refine hg.trans ?_
    have := (isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 3) (lt A)).mul (h1i.pow n)
    refine IsBigO.congr this (fun z => ?_) fun z => ?_
    · rw [pow_add]
    · simp
  have hrd : (fun z => rr f z * (1 + rr f z ^ 2)⁻¹ ^ 2) =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
    refine IsBigO.trans ?_ ((rr_inv hf).pow 3)
    refine IsBigO.of_bound 1 ?_
    filter_upwards [rr_pos hf] with z hz
    rw [one_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by positivity),
      abs_of_pos (by positivity), inv_pow, inv_pow, ← div_eq_mul_inv, inv_eq_one_div,
      div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [pow_pos hz 2, pow_pos hz 4]
  refine ((IsBigO.sub ?_ ?_)).sub ?_
  · have t1 : (fun z => cf S (rr f z) * (f z.fst ^ 2 * ‖z.fst‖ ^ 2 - 1) *
        ((1 + rr f z ^ 2)⁻¹ * (‖z‖⁻¹) ^ 2)) =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
      refine up (n := 1) ?_
      refine IsBigO.congr ((hc.mul bX).mul (hd.mul (isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 2) (lt A))))
        (fun z => rfl) fun z => by ring
    have t2 : (fun z => (cf S (rr f z) - deriv S (Real.pi / 2)) * (‖z‖⁻¹) ^ 2) =O[lt A]
        fun z => (‖z‖⁻¹) ^ 3 :=
      IsBigO.congr ((c_sub (A := A) hS hf).mul (isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 2) (lt A)))
        (fun z => rfl) fun z => by ring
    exact IsBigO.congr ((bV.const_mul_left (-(1 / 2))).mul (t1.add t2)) (fun z => rfl) fun z => by ring
  · have t1 : (fun z => cf S (rr f z) * (1 + rr f z ^ 2)⁻¹ ^ 2) =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
      refine up (n := 1) ?_
      exact IsBigO.congr (hc.mul (hd.pow 2)) (fun z => rfl) fun z => by ring
    have t2 : (fun z => 1 / 2 * μ * S (Real.arctan (rr f z)) * (rr f z * (1 + rr f z ^ 2)⁻¹ ^ 2))
        =O[lt A] fun z => (‖z‖⁻¹) ^ 3 :=
      IsBigO.congr (((S_bdd (A := A) hS hf).const_mul_left (1 / 2 * μ)).mul hrd) (fun z => rfl)
        fun z => by ring
    exact IsBigO.congr (bG.mul (t1.add t2)) (fun z => rfl) fun z => by ring
  · have t1 : (fun z => μ * qf S (rr f z) - 2 * cf S (rr f z)) =O[lt A] fun _ => (1 : ℝ) :=
      (((q_O (A := A) hS hf).trans h1i).const_mul_left μ).sub (hc.const_mul_left 2)
    refine up (n := 1) ?_
    exact IsBigO.congr (b4.mul (t1.mul (hd.pow 2))) (fun z => rfl) fun z => by ring

end

end GeomC
end Efimov
end

section
namespace Efimov
namespace GeomC

set_option linter.unusedSectionVars false

/-- Angular dependence of the pair function outside the interaction range. -/
noncomputable def nf (S : ℝ → ℝ) (u : ℝ) : ℝ := 1 / 2 * u⁻¹ * qf S √(u⁻¹ - 1)

/-- The value of the pair function on the axis of another pair. -/
noncomputable def kap (S : ℝ → ℝ) : ℝ := 2 / √3 * S (Real.pi / 6)

variable {S : ℝ → ℝ} {μ : ℝ} {V f : Space → ℝ} {a A : ℝ}

theorem nf_val (hS : Prof S μ) : nf S (3 / 4) = kap S := by
  have h3 : (0 : ℝ) < √3 := by positivity
  have h1 : √((3 / 4 : ℝ)⁻¹ - 1) = 1 / √3 := by
    rw [show ((3 / 4 : ℝ)⁻¹ - 1) = 1 / 3 by norm_num, Real.sqrt_div zero_le_one, Real.sqrt_one]
  have h2 : Real.arctan (1 / √3) = Real.pi / 6 := by
    rw [← Real.tan_pi_div_six]
    exact Real.arctan_tan (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  have h4 := hS.S_eq (1 / √3)
  rw [h2] at h4
  rw [nf, h1, kap, h4]
  have h5 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  field_simp
  rw [h5]
  ring

theorem nf_diff (hS : Prof S μ) : DifferentiableAt ℝ (nf S) (3 / 4) := by
  have h1 : DifferentiableAt ℝ (fun u : ℝ => u⁻¹) (3 / 4) := differentiableAt_inv (by norm_num)
  have h2 : DifferentiableAt ℝ (fun u : ℝ => √(u⁻¹ - 1)) (3 / 4) :=
    (h1.sub_const 1).sqrt (by norm_num)
  have h3 : DifferentiableAt ℝ (fun u : ℝ => qf S √(u⁻¹ - 1)) (3 / 4) :=
    (hS.qf_smooth.differentiable (by simp) _).comp _ h2
  exact (h1.const_mul (1 / 2)).mul h3

section
variable (hS : Prof S μ) (hf : Res V f a)
include hS hf

theorem pf_far {w : E6} (hw : a ≤ ‖w.fst‖) :
    pf S f w = nf S (‖w.fst‖ ^ 2 / ‖w‖ ^ 2) * (‖w‖⁻¹) ^ 2 := by
  have h0 : 0 < ‖w.fst‖ := hf.a_pos.trans_le hw
  have h2 : ‖w‖ ^ 2 = ‖w.fst‖ ^ 2 + ‖w.snd‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 _
  have h3 : 0 < ‖w‖ ^ 2 := by rw [h2]; positivity
  have h4 : (‖w.fst‖ ^ 2 / ‖w‖ ^ 2)⁻¹ - 1 = (‖w.fst‖⁻¹ * ‖w.snd‖) ^ 2 := by
    rw [h2]; field_simp; ring
  rw [pf, hf.far _ hw, nf, h4, Real.sqrt_sq (by positivity)]
  generalize qf S (‖w.fst‖⁻¹ * ‖w.snd‖) = q
  have h5 : ‖w‖ ≠ 0 := fun h => by simp [h] at h3
  field_simp

end

theorem ratio_O : (fun z : E6 => ‖(ex6 z).fst‖ ^ 2 / ‖z‖ ^ 2 - 3 / 4) =O[lt A] fun z => ‖z‖⁻¹ := by
  refine IsBigO.of_bound (A ^ 2 + |A|) ?_
  filter_upwards [lt_mem, lt_norm.eventually_ge_atTop 1] with z h1 h2
  have h4 : ‖z‖ ^ 2 = ‖z.fst‖ ^ 2 + ‖z.snd‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 _
  have hA : 0 < A := (norm_nonneg _).trans_lt h1
  have hz : 0 < ‖z‖ := by linarith
  have h5 : ‖(ex6 z).fst‖ ^ 2 = 1 / 4 * ‖z.fst‖ ^ 2 + 3 / 4 * ‖z.snd‖ ^ 2
      + √3 / 2 * ⟪z.fst, z.snd⟫_ℝ := by
    have := sqrt3_sq
    rw [ex6_fst, norm_add_sq_real, norm_smul, norm_smul, real_inner_smul_left, real_inner_smul_right,
      Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 2),
      abs_of_pos (by positivity : (0 : ℝ) < √3 / 2)]
    nlinarith
  have h6 : |⟪z.fst, z.snd⟫_ℝ| ≤ A * ‖z‖ := by
    refine (abs_real_inner_le_norm _ _).trans ?_
    have : ‖z.snd‖ ≤ ‖z‖ := by
      refine abs_le_of_sq_le_sq' (by nlinarith [sq_nonneg ‖z.fst‖]) hz.le |>.2
    exact mul_le_mul h1.le this (norm_nonneg _) hA.le
  have h7 : √3 / 2 ≤ 1 := by
    have : √3 ≤ 2 := by rw [Real.sqrt_le_left (by norm_num)]; norm_num
    linarith
  have h8 : ‖(ex6 z).fst‖ ^ 2 / ‖z‖ ^ 2 - 3 / 4
      = (-(1 / 2) * ‖z.fst‖ ^ 2 + √3 / 2 * ⟪z.fst, z.snd⟫_ℝ) / ‖z‖ ^ 2 := by
    rw [h5, div_sub' (by positivity), h4]
    congr 1; ring
  rw [h8, Real.norm_eq_abs, norm_inv, norm_norm, abs_div, abs_of_pos (by positivity : 0 < ‖z‖ ^ 2),
    div_le_iff₀ (by positivity)]
  have h9 : |-(1 / 2) * ‖z.fst‖ ^ 2 + √3 / 2 * ⟪z.fst, z.snd⟫_ℝ| ≤ A ^ 2 + A * ‖z‖ := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < √3 / 2),
      abs_of_nonneg (sq_nonneg ‖z.fst‖)]
    have h10 : ‖z.fst‖ ^ 2 ≤ A ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1.le 2
    have h11 : √3 / 2 * |⟪z.fst, z.snd⟫_ℝ| ≤ 1 * (A * ‖z‖) :=
      mul_le_mul h7 h6 (abs_nonneg _) zero_le_one
    rw [show |(-(1 / 2) : ℝ)| = 1 / 2 by rw [abs_neg]; norm_num]
    nlinarith [sq_nonneg ‖z.fst‖]
  refine h9.trans ?_
  rw [abs_of_pos hA]
  have h12 : (A ^ 2 + A) * ‖z‖⁻¹ * ‖z‖ ^ 2 = (A ^ 2 + A) * ‖z‖ := by field_simp
  rw [h12]
  nlinarith [sq_nonneg A]

theorem ratio_tendsto : Tendsto (fun z : E6 => ‖(ex6 z).fst‖ ^ 2 / ‖z‖ ^ 2) (lt A) (𝓝 (3 / 4)) := by
  have h1 := (ratio_O (A := A)).trans_tendsto (tendsto_inv_atTop_zero.comp lt_norm)
  have h2 := h1.add_const (3 / 4)
  rw [zero_add] at h2
  exact h2.congr fun z => by ring

theorem ex_far (B : ℝ) : ∀ᶠ z in lt A, B < ‖(ex6 z).fst‖ := by
  have h1 := (ratio_tendsto (A := A)).eventually_const_lt (show (1 / 4 : ℝ) < 3 / 4 by norm_num)
  filter_upwards [h1, lt_norm.eventually_gt_atTop (2 * |B|), norm_pos_ev] with z h1 h2 h3
  rw [lt_div_iff₀ (by positivity)] at h1
  by_contra h4
  push Not at h4
  have h5 : ‖(ex6 z).fst‖ ≤ |B| := h4.trans (le_abs_self B)
  nlinarith [norm_nonneg (ex6 z).fst, abs_nonneg B]

theorem flip_tendsto : Tendsto (fun z : E6 => flip6 z) (lt A) (lt A) := by
  refine tendsto_inf.2 ⟨tendsto_comap_iff.2 ?_, tendsto_principal.2 ?_⟩
  · refine (lt_norm (A := A)).congr fun z => ?_
    simp
  · filter_upwards [lt_mem] with z hz
    simpa using hz

section
variable (hS : Prof S μ) (hf : Res V f a)
include hS hf

theorem ex_O : (fun z : E6 => pf S f (ex6 z) - kap S * (‖z‖⁻¹) ^ 2) =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
  have h1 := ((nf_diff hS).isBigO_sub.comp_tendsto (ratio_tendsto (A := A))).trans ratio_O
  have h2 := h1.mul (isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 2) (lt A))
  refine IsBigO.congr' h2 ?_ (Eventually.of_forall fun z => by ring)
  filter_upwards [ex_far (A := A) a] with z hz
  simp only [Function.comp_apply]
  rw [pf_far hS hf hz.le, ex6.norm_map, nf_val hS]
  ring

theorem ex_flip_O : (fun z : E6 => pf S f (ex6 (flip6 z)) - kap S * (‖z‖⁻¹) ^ 2) =O[lt A]
    fun z => (‖z‖⁻¹) ^ 3 := by
  have := (ex_O (A := A) hS hf).comp_tendsto flip_tendsto
  refine IsBigO.congr this (fun z => ?_) fun z => ?_ <;> simp [Function.comp_apply]

end

end GeomC
end Efimov
end

section
namespace Efimov
namespace GeomC

set_option linter.unusedSectionVars false

variable {S : ℝ → ℝ} {μ : ℝ} {V f : Space → ℝ} {a A : ℝ}

theorem euler_isom {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (L : E ≃ₗᵢ[ℝ] E)
    {G : E → ℝ} (hG : Differentiable ℝ G) (z : E) :
    fderiv ℝ (fun z => G (L z)) z z = fderiv ℝ G (L z) (L z) := by
  have h : HasFDerivAt (fun z => G (L z))
      ((fderiv ℝ G (L z)).comp (L.toContinuousLinearEquiv : E →L[ℝ] E)) z :=
    (hG (L z)).hasFDerivAt.comp z L.toContinuousLinearEquiv.hasFDerivAt
  rw [h.fderiv]; rfl

theorem euler_add {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {G₁ G₂ G₃ : E → ℝ} (h1 : Differentiable ℝ G₁) (h2 : Differentiable ℝ G₂)
    (h3 : Differentiable ℝ G₃) (z : E) :
    fderiv ℝ (fun z => G₁ z + G₂ z + G₃ z) z z
      = fderiv ℝ G₁ z z + fderiv ℝ G₂ z z + fderiv ℝ G₃ z z := by
  have h : HasFDerivAt (fun z => G₁ z + G₂ z + G₃ z) _ z :=
    ((h1 z).hasFDerivAt.add (h2 z).hasFDerivAt).add (h3 z).hasFDerivAt
  rw [h.fderiv]; rfl

/-- The sum over the three pairs. -/
noncomputable def ps (S : ℝ → ℝ) (f : Space → ℝ) (z : E6) : ℝ :=
  pf S f z + pf S f (ex6 z) + pf S f (ex6 (flip6 z))

theorem efe_fst (z : E6) : ‖(ex6 (flip6 (ex6 z))).fst‖ = ‖(ex6 (flip6 z)).fst‖ := by
  have h3 := sqrt3_sq
  rw [← norm_neg]
  congr 1
  simp only [ex6_fst, ex6_snd, flip6_fst, flip6_snd]
  have : -((1 / 2 : ℝ) • -((1 / 2 : ℝ) • z.fst + (√3 / 2) • z.snd)
      + (√3 / 2) • ((√3 / 2) • z.fst - (1 / 2 : ℝ) • z.snd))
      = (1 / 4 - (√3 * √3) / 4) • z.fst + (√3 / 2) • z.snd := by module
  rw [this, h3]; module

theorem efe_snd (z : E6) : ‖(ex6 (flip6 (ex6 z))).snd‖ = ‖(ex6 (flip6 z)).snd‖ := by
  have h3 := sqrt3_sq
  congr 1
  simp only [ex6_fst, ex6_snd, flip6_fst, flip6_snd]
  have : ((√3 / 2) • -((1 / 2 : ℝ) • z.fst + (√3 / 2) • z.snd)
      - (1 / 2 : ℝ) • ((√3 / 2) • z.fst - (1 / 2 : ℝ) • z.snd))
      = -((√3 / 2) • z.fst) + (1 / 4 - (√3 * √3) / 4) • z.snd := by module
  rw [this, h3]; module

theorem ex_rot (R : Space ≃ₗᵢ[ℝ] Space) (z : E6) : ex6 (rot6 R z) = rot6 R (ex6 z) := by
  apply E6.ext <;> simp

theorem flip_rot (R : Space ≃ₗᵢ[ℝ] Space) (z : E6) : flip6 (rot6 R z) = rot6 R (flip6 z) := by
  apply E6.ext <;> simp

section
variable (hS : Prof S μ) (hf : Res V f a)
include hf

theorem pf_congr {z w : E6} (h1 : ‖z.fst‖ = ‖w.fst‖) (h2 : ‖z.snd‖ = ‖w.snd‖) :
    pf S f z = pf S f w := by
  rw [pf, pf, hf.radial _ _ h1, h2]

theorem ps_inv : Inv6 (ps S f) := by
  refine ⟨fun z => ?_, fun z => ?_, fun R z => ?_⟩
  · have h1 : pf S f (flip6 z) = pf S f z := pf_congr hf (by simp) (by simp)
    rw [ps, ps, flip6_flip6, h1]; ring
  · have h1 : pf S f (ex6 (flip6 (ex6 z))) = pf S f (ex6 (flip6 z)) :=
      pf_congr hf (efe_fst z) (efe_snd z)
    rw [ps, ps, ex6_ex6, h1]; ring
  · have h1 : ∀ w, pf S f (rot6 R w) = pf S f w := fun w => pf_congr hf (by simp) (by simp)
    rw [ps, ps, ex_rot, flip_rot, ex_rot, h1, h1, h1]

include hS

theorem pf_iso_smooth (L : E6 ≃ₗᵢ[ℝ] E6) : ContDiff ℝ ∞ (fun z => pf S f (L z)) :=
  (pf_smooth hS hf).comp L.contDiff

theorem ps_smooth : ContDiff ℝ ∞ (ps S f) :=
  ((pf_smooth hS hf).add (pf_iso_smooth hS hf ex6)).add (pf_iso_smooth hS hf (flip6.trans ex6))

theorem ps_lap (z : E6) : (Δ (ps S f)) z = (Δ (pf S f)) z + (Δ (pf S f)) (ex6 z)
    + (Δ (pf S f)) (ex6 (flip6 z)) := by
  have h2 : (2 : ℕ∞ω) ≤ ∞ := by norm_cast
  have c1 := (pf_smooth hS hf).of_le h2
  have c2 := (pf_iso_smooth hS hf ex6).of_le h2
  have c3 := (pf_iso_smooth hS hf (flip6.trans ex6)).of_le h2
  have e : ps S f = (pf S f + fun z => pf S f (ex6 z)) + fun z => pf S f ((flip6.trans ex6) z) := rfl
  have c12 : ContDiff ℝ 2 (pf S f + fun z => pf S f (ex6 z)) := c1.add c2
  rw [e, ContDiffAt.laplacian_add c12.contDiffAt c3.contDiffAt,
    ContDiffAt.laplacian_add c1.contDiffAt c2.contDiffAt, lap_isom ex6 c1,
    lap_isom (flip6.trans ex6) c1]
  rfl

theorem ps_euler (z : E6) : fderiv ℝ (ps S f) z z = fderiv ℝ (pf S f) z z
    + fderiv ℝ (pf S f) (ex6 z) (ex6 z)
    + fderiv ℝ (pf S f) (ex6 (flip6 z)) (ex6 (flip6 z)) := by
  have dF := (pf_smooth hS hf).differentiable (by simp)
  have h1 := euler_add dF ((pf_iso_smooth hS hf ex6).differentiable (by simp))
    ((pf_iso_smooth hS hf (flip6.trans ex6)).differentiable (by simp)) z
  rw [euler_isom ex6 dF, euler_isom (flip6.trans ex6) dF] at h1
  exact h1

/-- Outside all interaction ranges. -/
theorem ps_hop_far {z : E6} (h1 : a < ‖z.fst‖) (h2 : a < ‖(ex6 z).fst‖)
    (h3 : a < ‖(ex6 (flip6 z)).fst‖) : Hop V (ps S f) z = -(μ / ‖z‖ ^ 2 * ps S f z) := by
  have e1 := lap_pf_far hS hf h1
  have e2 := lap_pf_far hS hf h2
  have e3 := lap_pf_far hS hf h3
  rw [hf.pot _ h1.le] at e1
  rw [hf.pot _ h2.le, ex6.norm_map] at e2
  rw [hf.pot _ h3.le, ex6.norm_map, flip6.norm_map] at e3
  rw [Hop, ps_lap hS hf, pot6, hf.pot _ h1.le, hf.pot _ h2.le, hf.pot _ h3.le, ps]
  linarith

theorem ps_euler_far {z : E6} (h1 : a < ‖z.fst‖) (h2 : a < ‖(ex6 z).fst‖)
    (h3 : a < ‖(ex6 (flip6 z)).fst‖) : fderiv ℝ (ps S f) z z = -(2 * ps S f z) := by
  rw [ps_euler hS hf, euler_pf_far hS hf h1, euler_pf_far hS hf h2, euler_pf_far hS hf h3, ps]
  ring

theorem kap_O : (fun z : E6 => kap S * (‖z‖⁻¹) ^ 2) =O[lt A] fun z => (‖z‖⁻¹) ^ 2 :=
  (isBigO_refl _ _).const_mul_left _

theorem pow_O {m n : ℕ} (h : n ≤ m) :
    (fun z : E6 => (‖z‖⁻¹) ^ m) =O[lt A] fun z => (‖z‖⁻¹) ^ n := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
  refine IsBigO.congr ((isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ n) (lt A)).mul
    ((inv_O_one (A := A) hS hf).pow k)) (fun z => (pow_add _ _ _).symm) fun z => by simp

theorem ex_O2 : (fun z : E6 => pf S f (ex6 z)) =O[lt A] fun z => (‖z‖⁻¹) ^ 2 := by
  have h1 := ((ex_O (A := A) hS hf).trans (pow_O hS hf (by norm_num : 2 ≤ 3))).add
    (kap_O (A := A) hS hf)
  simpa using h1

theorem ex_flip_O2 : (fun z : E6 => pf S f (ex6 (flip6 z))) =O[lt A] fun z => (‖z‖⁻¹) ^ 2 := by
  have h1 := ((ex_flip_O (A := A) hS hf).trans (pow_O hS hf (by norm_num : 2 ≤ 3))).add
    (kap_O (A := A) hS hf)
  simpa using h1

theorem ps_O : ps S f =O[lt A] fun z => ‖z‖⁻¹ := by
  have p1 : (fun z : E6 => (‖z‖⁻¹) ^ 2) =O[lt A] fun z => ‖z‖⁻¹ := by
    simpa using pow_O (A := A) hS hf (by norm_num : 1 ≤ 2)
  exact ((pf_O hS hf).add ((ex_O2 hS hf).trans p1)).add ((ex_flip_O2 hS hf).trans p1)

variable (hp : ∀ z, 0 < pf S f z) (h0 : S (Real.pi / 2) ≠ 0)
include hp h0

theorem pf_le_ps : pf S f =O[lt A] ps S f := by
  refine IsBigO.of_bound 1 (Eventually.of_forall fun z => ?_)
  have h1 := hp z
  have h2 := hp (ex6 z)
  have h3 := hp (ex6 (flip6 z))
  rw [one_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos h1, ps, abs_of_pos (by linarith)]
  linarith

theorem inv_O_ps : (fun z : E6 => ‖z‖⁻¹) =O[lt A] ps S f :=
  (pf_inv_O hS hf h0).trans (pf_le_ps hS hf hp h0)

theorem ps_euler_O : (fun z => fderiv ℝ (ps S f) z z + 2 * ps S f z) =O[lt A] ps S f := by
  refine IsBigO.trans ?_ (pf_le_ps hS hf hp h0)
  refine IsBigO.congr' (euler_O hS hf h0) ?_ EventuallyEq.rfl
  filter_upwards [ex_far (A := A) a, flip_tendsto.eventually (ex_far (A := A) a)] with z h1 h2
  rw [ps_euler hS hf, euler_pf_far hS hf h1, euler_pf_far hS hf h2, ps]
  ring

theorem ps_hop_eq (hV : Continuous V) :
    ((fun z => Hop V (ps S f) z + μ / ‖z‖ ^ 2 * ps S f z)
      - fun z => V z.fst * ((2 * kap S - 1 / 2 * deriv S (Real.pi / 2)) * (‖z‖⁻¹) ^ 2))
      =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
  have bV : (fun z : E6 => V z.fst) =O[lt A] fun _ => (1 : ℝ) := bdd_fst hV
  have h1 := hop_O (A := A) hS hf hV
  have h2 := bV.mul ((ex_O (A := A) hS hf).add (ex_flip_O (A := A) hS hf))
  have h3 : (fun z => μ * ((‖z‖⁻¹) ^ 2 * pf S f z)) =O[lt A] fun z => (‖z‖⁻¹) ^ 3 := by
    refine IsBigO.const_mul_left ?_ μ
    exact IsBigO.congr ((isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 2) (lt A)).mul (pf_O hS hf))
      (fun z => rfl) fun z => by ring
  simp only [one_mul] at h2
  refine IsBigO.congr' ((h1.add h2).add h3) ?_ EventuallyEq.rfl
  filter_upwards [ex_far (A := A) a, flip_tendsto.eventually (ex_far (A := A) a)] with z k1 k2
  have e2 := lap_pf_far hS hf k1
  have e3 := lap_pf_far hS hf k2
  rw [hf.pot _ k1.le, ex6.norm_map] at e2
  rw [hf.pot _ k2.le, ex6.norm_map, flip6.norm_map] at e3
  simp only [Pi.sub_apply]
  rw [Hop, ps_lap hS hf, pot6, hf.pot _ k1.le, hf.pot _ k2.le, ps]
  have e4 : μ / ‖z‖ ^ 2 = μ * (‖z‖⁻¹) ^ 2 := by rw [inv_pow]; rfl
  rw [e4] at e2 e3 ⊢
  linear_combination -e2 - e3

theorem ps_hop_O (hV : Continuous V) :
    (fun z => Hop V (ps S f) z + μ / ‖z‖ ^ 2 * ps S f z) =O[lt A] fun z => ‖z‖⁻¹ * ps S f z := by
  have bV : (fun z : E6 => V z.fst) =O[lt A] fun _ => (1 : ℝ) := bdd_fst hV
  have h1 := (ps_hop_eq (A := A) hS hf hp h0 hV).trans (pow_O hS hf (by norm_num : 2 ≤ 3))
  have h2 : (fun z : E6 => V z.fst * ((2 * kap S - 1 / 2 * deriv S (Real.pi / 2)) * (‖z‖⁻¹) ^ 2))
      =O[lt A] fun z => (‖z‖⁻¹) ^ 2 := by
    refine IsBigO.congr (bV.mul ((isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 2) (lt A)).const_mul_left
      (2 * kap S - 1 / 2 * deriv S (Real.pi / 2)))) (fun z => rfl) fun z => by ring
  have h3 := h1.add h2
  have h4 : (fun z : E6 => (‖z‖⁻¹) ^ 2) =O[lt A] fun z => ‖z‖⁻¹ * ps S f z :=
    IsBigO.congr ((isBigO_refl (fun z : E6 => ‖z‖⁻¹) (lt A)).mul (inv_O_ps hS hf hp h0))
      (fun z => by ring) fun z => rfl
  refine IsBigO.congr (h3.trans h4) (fun z => ?_) fun z => rfl
  simp

theorem ps_hop_O_sharp (hV : Continuous V) (hb : deriv S (Real.pi / 2) = 4 * kap S) :
    (fun z => Hop V (ps S f) z + μ / ‖z‖ ^ 2 * ps S f z) =O[lt A]
      fun z => (‖z‖⁻¹) ^ 2 * ps S f z := by
  have h1 := ps_hop_eq (A := A) hS hf hp h0 hV
  have h4 : (fun z : E6 => (‖z‖⁻¹) ^ 3) =O[lt A] fun z => (‖z‖⁻¹) ^ 2 * ps S f z :=
    IsBigO.congr ((isBigO_refl (fun z : E6 => (‖z‖⁻¹) ^ 2) (lt A)).mul (inv_O_ps hS hf hp h0))
      (fun z => by ring) fun z => rfl
  refine IsBigO.congr (h1.trans h4) (fun z => ?_) fun z => rfl
  simp only [Pi.sub_apply, hb]
  ring

end

end GeomC
end Efimov
end

section
namespace Efimov
namespace GeomC

set_option linter.unusedSectionVars false

variable {S : ℝ → ℝ} {μ : ℝ} {V f : Space → ℝ} {a A : ℝ}

theorem O_bound {F G : E6 → ℝ} (h : F =O[lt A] G) :
    ∃ C R : ℝ, 0 < C ∧ ∀ z : E6, R ≤ ‖z‖ → ‖z.fst‖ < A → |F z| ≤ C * |G z| := by
  obtain ⟨C, hC, h⟩ := h.exists_pos
  obtain ⟨R, hR⟩ := lt_iff.1 h.bound
  exact ⟨C, R, hC, fun z h1 h2 => by simpa [Real.norm_eq_abs] using hR z h1 h2⟩

theorem pot6_ex (hV : ∀ x y, ‖x‖ = ‖y‖ → V x = V y) (z : E6) : pot6 V (ex6 z) = pot6 V z := by
  rw [pot6, pot6, ex6_ex6, hV _ _ (efe_fst z)]; ring

theorem pot6_flip (hV : ∀ x y, ‖x‖ = ‖y‖ → V x = V y) (z : E6) : pot6 V (flip6 z) = pot6 V z := by
  rw [pot6, pot6, flip6_flip6, hV (flip6 z).fst z.fst (by simp)]; ring

theorem hop_ex (hV : ∀ x y, ‖x‖ = ‖y‖ → V x = V y) {Θ : E6 → ℝ} (hi : Inv6 Θ) (hΘ : ContDiff ℝ ∞ Θ)
    (z : E6) : Hop V Θ (ex6 z) = Hop V Θ z := by
  have h := lap_isom ex6 (hΘ.of_le (by norm_cast : (2 : ℕ∞ω) ≤ ∞)) z
  have e : (fun z => Θ (ex6 z)) = Θ := funext hi.ex
  rw [e] at h
  rw [Hop, Hop, ← h, pot6_ex hV, hi.ex]

theorem hop_flip (hV : ∀ x y, ‖x‖ = ‖y‖ → V x = V y) {Θ : E6 → ℝ} (hi : Inv6 Θ) (hΘ : ContDiff ℝ ∞ Θ)
    (z : E6) : Hop V Θ (flip6 z) = Hop V Θ z := by
  have h := lap_isom flip6 (hΘ.of_le (by norm_cast : (2 : ℕ∞ω) ≤ ∞)) z
  have e : (fun z => Θ (flip6 z)) = Θ := funext hi.flip
  rw [e] at h
  rw [Hop, Hop, ← h, pot6_flip hV, hi.flip]

theorem eul_ex {Θ : E6 → ℝ} (hi : Inv6 Θ) (hΘ : ContDiff ℝ ∞ Θ) (z : E6) :
    fderiv ℝ Θ (ex6 z) (ex6 z) = fderiv ℝ Θ z z := by
  have h := euler_isom ex6 (hΘ.differentiable (by simp)) z
  have e : (fun z => Θ (ex6 z)) = Θ := funext hi.ex
  rw [e] at h; exact h.symm

theorem eul_flip {Θ : E6 → ℝ} (hi : Inv6 Θ) (hΘ : ContDiff ℝ ∞ Θ) (z : E6) :
    fderiv ℝ Θ (flip6 z) (flip6 z) = fderiv ℝ Θ z z := by
  have h := euler_isom flip6 (hΘ.differentiable (by simp)) z
  have e : (fun z => Θ (flip6 z)) = Θ := funext hi.flip
  rw [e] at h; exact h.symm

/-- From the first tube to all three. -/
theorem tube_ext {P : E6 → Prop} (h1 : ∀ z, P (ex6 z) → P z) (h2 : ∀ z, P (flip6 z) → P z) {R : ℝ}
    (h : ∀ z : E6, R ≤ ‖z‖ → ‖z.fst‖ < A → P z) : ∀ z : E6, R ≤ ‖z‖ → z ∈ tube A → P z := by
  rintro z hz (h3 | h3 | h3)
  · exact h z hz h3
  · exact h1 z (h _ (by rwa [ex6.norm_map]) h3)
  · exact h2 z (h1 _ (h _ (by rwa [ex6.norm_map, flip6.norm_map]) h3))

theorem not_tube {z : E6} (h : z ∉ tube A) :
    A ≤ ‖z.fst‖ ∧ A ≤ ‖(ex6 z).fst‖ ∧ A ≤ ‖(ex6 (flip6 z)).fst‖ := by
  simp only [tube, mem_ofPred_eq, not_or, not_lt] at h
  exact h

/-- Extension of a tube bound to the whole exterior region, with an exact identity off the tubes. -/
theorem ind_bound {F G : E6 → ℝ} {R : ℝ} (hin : ∀ z : E6, R ≤ ‖z‖ → z ∈ tube A → |F z| ≤ G z)
    (hout : ∀ z : E6, z ∉ tube A → F z = 0) :
    ∀ z : E6, R ≤ ‖z‖ → |F z| ≤ (tube A).indicator G z := by
  intro z hz
  by_cases h : z ∈ tube A
  · rw [indicator_of_mem h]; exact hin z hz h
  · rw [indicator_of_notMem h, hout z h, abs_zero]

section
variable (hS : Prof S μ) (hf : Res V f a) (hV : Continuous V) (hVr : ∀ x y, ‖x‖ = ‖y‖ → V x = V y)
  (hA : a < A) (hp : ∀ z, 0 < pf S f z) (h0 : S (Real.pi / 2) ≠ 0)
include hS hf hV hVr hA hp h0

theorem ps_pos (z : E6) : 0 < ps S f z := by
  have h1 := hp z
  have h2 := hp (ex6 z)
  have h3 := hp (ex6 (flip6 z))
  rw [ps]; linarith

theorem ps_hop_bound : ∃ C R : ℝ, 0 < C ∧ ∀ z : E6, R ≤ ‖z‖ →
    |Hop V (ps S f) z + μ / ‖z‖ ^ 2 * ps S f z| ≤
      (tube A).indicator (fun z => C / ‖z‖ * ps S f z) z := by
  obtain ⟨C, R, hC, h⟩ := O_bound (ps_hop_O (A := A) hS hf hp h0 hV)
  have hpos := ps_pos hS hf hV hVr hA hp h0
  refine ⟨C, R, hC, ind_bound (tube_ext ?_ ?_ fun z h1 h2 => ?_) fun z hz => ?_⟩
  · intro z hz
    rwa [hop_ex hVr (ps_inv hf) (ps_smooth hS hf), (ps_inv hf).ex, ex6.norm_map] at hz
  · intro z hz
    rwa [hop_flip hVr (ps_inv hf) (ps_smooth hS hf), (ps_inv hf).flip, flip6.norm_map] at hz
  · refine (h z h1 h2).trans (le_of_eq ?_)
    rw [abs_of_nonneg (mul_nonneg (inv_nonneg.2 (norm_nonneg _)) (hpos z).le)]
    rw [div_eq_mul_inv]; ring
  · obtain ⟨h1, h2, h3⟩ := not_tube hz
    rw [ps_hop_far hS hf (hA.trans_le h1) (hA.trans_le h2) (hA.trans_le h3)]; ring

theorem ps_hop_bound_sharp (hb : deriv S (Real.pi / 2) = 4 * kap S) :
    ∃ C R : ℝ, 0 < C ∧ ∀ z : E6, R ≤ ‖z‖ →
      |Hop V (ps S f) z + μ / ‖z‖ ^ 2 * ps S f z| ≤
        (tube A).indicator (fun z => C / ‖z‖ ^ 2 * ps S f z) z := by
  obtain ⟨C, R, hC, h⟩ := O_bound (ps_hop_O_sharp (A := A) hS hf hp h0 hV hb)
  have hpos := ps_pos hS hf hV hVr hA hp h0
  refine ⟨C, R, hC, ind_bound (tube_ext ?_ ?_ fun z h1 h2 => ?_) fun z hz => ?_⟩
  · intro z hz
    rwa [hop_ex hVr (ps_inv hf) (ps_smooth hS hf), (ps_inv hf).ex, ex6.norm_map] at hz
  · intro z hz
    rwa [hop_flip hVr (ps_inv hf) (ps_smooth hS hf), (ps_inv hf).flip, flip6.norm_map] at hz
  · refine (h z h1 h2).trans (le_of_eq ?_)
    rw [abs_of_nonneg (mul_nonneg (by positivity) (hpos z).le)]
    rw [div_eq_mul_inv, inv_pow]; ring
  · obtain ⟨h1, h2, h3⟩ := not_tube hz
    rw [ps_hop_far hS hf (hA.trans_le h1) (hA.trans_le h2) (hA.trans_le h3)]; ring

theorem ps_euler_bound : ∃ C R : ℝ, 0 < C ∧ ∀ z : E6, R ≤ ‖z‖ →
    |fderiv ℝ (ps S f) z z + 2 * ps S f z| ≤ (tube A).indicator (fun z => C * ps S f z) z := by
  obtain ⟨C, R, hC, h⟩ := O_bound (ps_euler_O (A := A) hS hf hp h0)
  have hpos := ps_pos hS hf hV hVr hA hp h0
  refine ⟨C, R, hC, ind_bound (tube_ext ?_ ?_ fun z h1 h2 => ?_) fun z hz => ?_⟩
  · intro z hz
    rwa [eul_ex (ps_inv hf) (ps_smooth hS hf), (ps_inv hf).ex] at hz
  · intro z hz
    rwa [eul_flip (ps_inv hf) (ps_smooth hS hf), (ps_inv hf).flip] at hz
  · refine (h z h1 h2).trans (le_of_eq ?_)
    rw [abs_of_pos (hpos z)]
  · obtain ⟨h1, h2, h3⟩ := not_tube hz
    rw [ps_euler_far hS hf (hA.trans_le h1) (hA.trans_le h2) (hA.trans_le h3)]; ring

theorem ps_tube_bound : ∃ C R : ℝ, 0 < C ∧ ∀ z : E6, R ≤ ‖z‖ → ‖z.fst‖ < A →
    (C * ‖z‖)⁻¹ ≤ ps S f z ∧ ps S f z ≤ C / ‖z‖ := by
  obtain ⟨C₁, R₁, hC₁, h1⟩ := O_bound (ps_O (A := A) hS hf)
  obtain ⟨C₂, R₂, hC₂, h2⟩ := O_bound (inv_O_ps (A := A) hS hf hp h0)
  have hpos := ps_pos hS hf hV hVr hA hp h0
  refine ⟨max C₁ C₂, max R₁ (max R₂ 1), lt_max_of_lt_left hC₁, fun z hz hx => ?_⟩
  have hz1 : R₁ ≤ ‖z‖ := (le_max_left _ _).trans hz
  have hz2 : R₂ ≤ ‖z‖ := ((le_max_left _ _).trans (le_max_right _ _)).trans hz
  have hz3 : 1 ≤ ‖z‖ := ((le_max_right _ _).trans (le_max_right _ _)).trans hz
  have hz0 : 0 < ‖z‖ := by linarith
  have k1 := h1 z hz1 hx
  have k2 := h2 z hz2 hx
  rw [abs_of_pos (hpos z), abs_of_pos (inv_pos.2 hz0)] at k1
  rw [abs_of_pos (hpos z), abs_of_pos (inv_pos.2 hz0)] at k2
  constructor
  · rw [mul_inv]
    have h3 : C₂⁻¹ * ‖z‖⁻¹ ≤ ps S f z := by
      rw [inv_mul_le_iff₀ hC₂]; exact k2
    refine le_trans ?_ h3
    exact mul_le_mul_of_nonneg_right (inv_anti₀ hC₂ (le_max_right _ _)) (inv_nonneg.2 hz0.le)
  · refine k1.trans ?_
    rw [div_eq_mul_inv]
    exact mul_le_mul_of_nonneg_right (le_max_left _ _) (inv_nonneg.2 hz0.le)

end

/-- Positivity of the pair function. -/
theorem pf_pos (hS : Prof S μ) (hf : Res V f a) (h1 : 0 < deriv S 0)
    (h2 : ∀ t ∈ Ioo 0 (Real.pi / 2), 0 < S t) (z : E6) : 0 < pf S f z := by
  have hq : ∀ r : ℝ, 0 ≤ r → 0 < qf S r := by
    intro r hr
    rcases hr.eq_or_lt with rfl | hr
    · have := hS.rel1 0
      simp [cf] at this
      rw [this]; exact h1
    · have h3 := hS.S_eq r
      have h4 : 0 < S (Real.arctan r) :=
        h2 _ ⟨Real.arctan_pos.2 hr, Real.arctan_lt_pi_div_two r⟩
      rw [h3] at h4
      exact (pos_iff_pos_of_mul_pos h4).1 hr
  have h3 := hf.pos z.fst
  have h4 := hq (f z.fst * ‖z.snd‖) (by positivity)
  rw [pf]; positivity

theorem prof_sinh (s : ℝ) : Prof (fun t => Real.sinh (s * t)) (s ^ 2) := by
  have h1 : ∀ t, HasDerivAt (fun t => Real.sinh (s * t)) (s * Real.cosh (s * t)) t := fun t => by
    have := ((hasDerivAt_id t).const_mul s).sinh
    simpa [mul_comm] using this
  have h2 : ∀ t, HasDerivAt (fun t => s * Real.cosh (s * t)) (s ^ 2 * Real.sinh (s * t)) t := fun t => by
    have := (((hasDerivAt_id t).const_mul s).cosh).const_mul s
    refine this.congr_deriv ?_
    simp; ring
  refine ⟨Real.contDiff_sinh.comp (contDiff_const.mul contDiff_id), fun t => by simp, fun t => ?_⟩
  have e : deriv (fun t => Real.sinh (s * t)) = fun t => s * Real.cosh (s * t) :=
    funext fun t => (h1 t).deriv
  rw [e, (h2 t).deriv]

theorem deriv_sinh_mul (s t : ℝ) :
    deriv (fun t => Real.sinh (s * t)) t = s * Real.cosh (s * t) := by
  have := ((hasDerivAt_id t).const_mul s).sinh
  rw [show (fun t => Real.sinh (s * t)) = fun x => Real.sinh (s * id x) from rfl, this.deriv]
  simp [mul_comm]

theorem prof_sin (σ : ℝ) : Prof (fun t => Real.sin (σ * t)) (-σ ^ 2) := by
  have h1 : ∀ t, HasDerivAt (fun t => Real.sin (σ * t)) (σ * Real.cos (σ * t)) t := fun t => by
    have := ((hasDerivAt_id t).const_mul σ).sin
    simpa [mul_comm] using this
  have h2 : ∀ t, HasDerivAt (fun t => σ * Real.cos (σ * t)) (-σ ^ 2 * Real.sin (σ * t)) t := fun t => by
    have := (((hasDerivAt_id t).const_mul σ).cos).const_mul σ
    refine this.congr_deriv ?_
    simp; ring
  refine ⟨Real.contDiff_sin.comp (contDiff_const.mul contDiff_id), fun t => by simp, fun t => ?_⟩
  have e : deriv (fun t => Real.sin (σ * t)) = fun t => σ * Real.cos (σ * t) :=
    funext fun t => (h1 t).deriv
  rw [e, (h2 t).deriv]

theorem deriv_sin_mul (σ t : ℝ) :
    deriv (fun t => Real.sin (σ * t)) t = σ * Real.cos (σ * t) := by
  have := ((hasDerivAt_id t).const_mul σ).sin
  rw [show (fun t => Real.sin (σ * t)) = fun x => Real.sin (σ * id x) from rfl, this.deriv]
  simp [mul_comm]

end GeomC

open GeomC in
theorem exists_geom {V : Space → ℝ} (hV : IsCritical V) {s : ℝ} (hs : IsEfimovExponent s) :
    Nonempty (Geom V s) := by
  obtain ⟨f, a, ha, hf1, hf2, hf3, hf4, hf5, hf6⟩ := exists_resonance hV
  have hf : Res V f a := ⟨ha, hf1, hf2, hf3, hf4, hf5, hf6⟩
  have hs0 : 0 < s := hs.1
  have hpi := Real.pi_pos
  have hVc : Continuous V := hV.smooth.continuous
  have h3 : (0 : ℝ) < √3 := by positivity
  have h33 : √3 < 2 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  -- first profile
  set S₁ : ℝ → ℝ := fun t => Real.sinh (s * t) with hS₁
  have P1 : Prof S₁ (s ^ 2) := prof_sinh s
  have p1 : ∀ z, 0 < pf S₁ f z := pf_pos P1 hf (by rw [hS₁, deriv_sinh_mul]; simpa using hs0)
    fun t ht => Real.sinh_pos_iff.2 (mul_pos hs0 ht.1)
  have q1 : S₁ (Real.pi / 2) ≠ 0 := (Real.sinh_pos_iff.2 (by positivity)).ne'
  have b1 : deriv S₁ (Real.pi / 2) = 4 * kap S₁ := by
    have h := hs.2
    rw [hS₁, deriv_sinh_mul, kap]
    rw [show s * (Real.pi / 2) = Real.pi * s / 2 by ring, h,
      show s * (Real.pi / 6) = Real.pi * s / 6 by ring]
    ring
  -- second profile
  set S₂ : ℝ → ℝ := fun t => Real.sin (√3 * t) with hS₂
  have P2 : Prof S₂ (-√3 ^ 2) := prof_sin √3
  have r2 : ∀ t, 0 < t → t ≤ Real.pi / 2 → 0 < S₂ t := fun t h1 h2 =>
    Real.sin_pos_of_pos_of_lt_pi (by positivity) (by nlinarith)
  have p2 : ∀ z, 0 < pf S₂ f z := pf_pos P2 hf (by rw [hS₂, deriv_sin_mul]; simp)
    fun t ht => r2 t ht.1 ht.2.le
  have q2 : S₂ (Real.pi / 2) ≠ 0 := (r2 _ (by positivity) le_rfl).ne'
  have hA : a < 2 * a := by linarith
  obtain ⟨C₁, R₁, hC₁, e1⟩ := ps_hop_bound_sharp P1 hf hVc hV.radial hA p1 q1 b1
  obtain ⟨C₂, R₂, hC₂, e2⟩ := ps_hop_bound P2 hf hVc hV.radial hA p2 q2
  obtain ⟨C₃, R₃, hC₃, e3⟩ := ps_euler_bound P1 hf hVc hV.radial hA p1 q1
  obtain ⟨C₄, R₄, hC₄, e4⟩ := ps_euler_bound P2 hf hVc hV.radial hA p2 q2
  obtain ⟨C₅, R₅, hC₅, e5⟩ := ps_tube_bound P1 hf hVc hV.radial hA p1 q1
  have pos1 := ps_pos P1 hf hVc hV.radial hA p1 q1
  have pos2 := ps_pos P2 hf hVc hV.radial hA p2 q2
  set C := C₁ + C₂ + C₃ + C₄ + C₅ + 1 with hC
  set R := max (max (max R₁ R₂) (max R₃ R₄)) (max R₅ (max 1 (4 * (2 * a)))) with hR
  have k1 : R₁ ≤ R := by simp [hR]
  have k2 : R₂ ≤ R := by simp [hR]
  have k3 : R₃ ≤ R := by simp [hR]
  have k4 : R₄ ≤ R := by simp [hR]
  have k5 : R₅ ≤ R := by simp [hR]
  have k6 : 1 ≤ R := by simp [hR]
  have k7 : 4 * (2 * a) ≤ R := by simp [hR]
  have hC1 : 1 ≤ C := by rw [hC]; linarith
  have ind_le : ∀ {F G : E6 → ℝ} {z : E6}, F z ≤ G z →
      (tube (2 * a)).indicator F z ≤ (tube (2 * a)).indicator G z := by
    intro F G z h
    by_cases hz : z ∈ tube (2 * a)
    · rwa [indicator_of_mem hz, indicator_of_mem hz]
    · rw [indicator_of_notMem hz, indicator_of_notMem hz]
  have euler1 : ∀ z, R ≤ ‖z‖ → |fderiv ℝ (ps S₁ f) z z + 2 * ps S₁ f z| ≤
      (tube (2 * a)).indicator (fun z => C * ps S₁ f z) z := fun z hz =>
    (e3 z (k3.trans hz)).trans (ind_le (mul_le_mul_of_nonneg_right (by rw [hC]; linarith) (pos1 z).le))
  have tube1 : ∀ z : E6, R ≤ ‖z‖ → ‖z.fst‖ < 2 * a →
      (C * ‖z‖)⁻¹ ≤ ps S₁ f z ∧ ps S₁ f z ≤ C / ‖z‖ := by
    intro z hz hx
    have hz0 : 0 < ‖z‖ := by linarith
    have hCC : C₅ ≤ C := by rw [hC]; linarith
    obtain ⟨h1, h2⟩ := e5 z (k5.trans hz) hx
    exact ⟨(inv_anti₀ (by positivity) (mul_le_mul_of_nonneg_right hCC hz0.le)).trans h1,
      h2.trans (div_le_div_of_nonneg_right hCC hz0.le)⟩
  obtain ⟨v, C', hv, hCC', rad1, rad2⟩ := exists_radial_const (by positivity : 0 < 2 * a) k6 k7 hC1
    (ps_smooth P1 hf) pos1 (ps_inv hf) euler1 tube1
  refine ⟨{
    Ψ := ps S₁ f
    Φ := ps S₂ f
    a := 2 * a
    R₀ := R
    C := C'
    v := v
    a_pos := by positivity
    R₀_ge := k6
    a_le := k7
    C_ge := hC1.trans hCC'
    v_pos := hv
    smoothΨ := ps_smooth P1 hf
    smoothΦ := ps_smooth P2 hf
    posΨ := pos1
    posΦ := pos2
    invΨ := ps_inv hf
    hopΨ := fun z hz => ?_
    hopΦ := fun z hz => ?_
    eulerΨ := fun z hz => ?_
    eulerΦ := fun z hz => ?_
    tubeΨ := fun z hz hx => ?_
    radial := rad1
    radial_tube := rad2 }⟩
  · refine (e1 z (k1.trans hz)).trans (ind_le ?_)
    have hz0 : 0 < ‖z‖ := by linarith
    exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right (by linarith) (by positivity))
      (pos1 z).le
  · have h4 : Hop V (ps S₂ f) z - 3 / ‖z‖ ^ 2 * ps S₂ f z
        = Hop V (ps S₂ f) z + -√3 ^ 2 / ‖z‖ ^ 2 * ps S₂ f z := by
      rw [Real.sq_sqrt (by norm_num)]; ring
    rw [h4]
    refine (e2 z (k2.trans hz)).trans (ind_le ?_)
    have hz0 : 0 < ‖z‖ := by linarith
    exact mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right (by linarith) (by positivity))
      (pos2 z).le
  · exact (euler1 z hz).trans (ind_le (mul_le_mul_of_nonneg_right hCC' (pos1 z).le))
  · exact (e4 z (k4.trans hz)).trans
      (ind_le (mul_le_mul_of_nonneg_right (by linarith) (pos2 z).le))
  · have hz0 : 0 < ‖z‖ := by linarith
    obtain ⟨h1, h2⟩ := tube1 z hz hx
    exact ⟨(inv_anti₀ (by positivity) (mul_le_mul_of_nonneg_right hCC' hz0.le)).trans h1,
      h2.trans (div_le_div_of_nonneg_right hCC' hz0.le)⟩

end Efimov
end

end


section

/-! Poincaré inequality across the tubes: subtracting a radial function built from averages over
the cross-section of the tube.

Outline. `TubePoinc.av a e K r` is the mean value of `K (x, r • e)` over `‖x‖ < a`; by rotation
invariance it is the mean value of `K (x, Y)` for every `Y` with `‖Y‖ = r`. Its derivative is
estimated by Jensen's inequality and polar coordinates in `Y` (`TubePoinc.av_deriv_le`). In the
cylinder `‖x‖ < a` the function `K` is compared with the mean value at `‖Y‖` by the Poincaré
inequality in the cross-section (`TubePoinc.dev_le`), and the mean values at `‖Y‖` and at `‖z‖`
are compared by the bound for the derivative. The three parts of the tube are images of the
cylinder under symmetries (`TubePoinc.tube_le`). -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace TubePoinc

/-! ### The cylinder `‖x‖ < a` and Fubini on `E6` -/

/-- The point of `E6` with the components `x` and `Y`. -/
noncomputable def pt (x Y : Space) : E6 := WithLp.toLp 2 (x, Y)

theorem pt_fst (x Y : Space) : (pt x Y).fst = x := rfl
theorem pt_snd (x Y : Space) : (pt x Y).snd = Y := rfl
theorem rot6_pt (R : Space ≃ₗᵢ[ℝ] Space) (x Y : Space) : rot6 R (pt x Y) = pt (R x) (R Y) := rfl

theorem norm_sq_eq (z : E6) : ‖z‖ ^ 2 = ‖z.fst‖ ^ 2 + ‖z.snd‖ ^ 2 := WithLp.prod_norm_sq_eq_of_L2 z

theorem norm_fst_le (z : E6) : ‖z.fst‖ ≤ ‖z‖ :=
  le_of_sq_le_sq (by rw [norm_sq_eq z]; nlinarith [sq_nonneg ‖z.snd‖]) (norm_nonneg _)

theorem norm_snd_le (z : E6) : ‖z.snd‖ ≤ ‖z‖ :=
  le_of_sq_le_sq (by rw [norm_sq_eq z]; nlinarith [sq_nonneg ‖z.fst‖]) (norm_nonneg _)

theorem norm_le_add (z : E6) : ‖z‖ ≤ ‖z.fst‖ + ‖z.snd‖ :=
  le_of_sq_le_sq (by rw [norm_sq_eq z]; nlinarith [mul_nonneg (norm_nonneg z.fst) (norm_nonneg z.snd)])
    (by positivity)

theorem cont_fst : Continuous fun z : E6 => z.fst := (WithLp.fstL 2 ℝ Space Space).continuous
theorem cont_snd : Continuous fun z : E6 => z.snd := (WithLp.sndL 2 ℝ Space Space).continuous

theorem cont_pt : Continuous fun p : Space × Space => pt p.1 p.2 :=
  WithLp.prod_continuous_toLp 2 Space Space

/-- The set of configurations whose first component is shorter than `a`. -/
def cyl (a : ℝ) : Set E6 := {z | ‖z.fst‖ < a}

theorem cyl_measurable (a : ℝ) : MeasurableSet (cyl a) :=
  (isOpen_lt cont_fst.norm continuous_const).measurableSet

theorem cyl_eq (a : ℝ) : (fun p : Space × Space => pt p.1 p.2) ⁻¹' (cyl a)
    = Metric.ball (0 : Space) a ×ˢ (univ : Set Space) := by
  ext p
  simp [cyl, pt_fst]

theorem restrict_eq (a : ℝ) : (volume : Measure (Space × Space)).restrict
      ((fun p : Space × Space => pt p.1 p.2) ⁻¹' (cyl a))
    = (volume.restrict (Metric.ball (0 : Space) a)).prod (volume : Measure Space) := by
  rw [cyl_eq, Measure.volume_eq_prod, ← Measure.prod_restrict, Measure.restrict_univ]

theorem mp_pt : MeasurePreserving (fun p : Space × Space => pt p.1 p.2) :=
  WithLp.volume_preserving_toLp Space Space

theorem emb_pt : MeasurableEmbedding (fun p : Space × Space => pt p.1 p.2) :=
  (MeasurableEquiv.toLp 2 (Space × Space)).measurableEmbedding

theorem integrable_pt {a : ℝ} {F : E6 → ℝ} (hF : IntegrableOn F (cyl a)) :
    Integrable (fun p : Space × Space => F (pt p.1 p.2))
      ((volume.restrict (Metric.ball (0 : Space) a)).prod (volume : Measure Space)) := by
  rw [← restrict_eq]
  exact ((mp_pt.restrict_preimage_emb emb_pt (cyl a)).integrable_comp_emb emb_pt).2 hF

/-- Fubini on the cylinder. -/
theorem fubini {a : ℝ} {F : E6 → ℝ} (hF : IntegrableOn F (cyl a)) :
    ∫ z in cyl a, F z = ∫ Y, ∫ x in Metric.ball (0 : Space) a, F (pt x Y) := by
  rw [← mp_pt.setIntegral_preimage_emb emb_pt F (cyl a), restrict_eq,
    integral_prod_symm _ (integrable_pt hF)]

theorem fubini_integrable {a : ℝ} {F : E6 → ℝ} (hF : IntegrableOn F (cyl a)) :
    Integrable (fun Y => ∫ x in Metric.ball (0 : Space) a, F (pt x Y)) :=
  (integrable_pt hF).integral_prod_right

/-! ### Reduction of the tube to the cylinder -/

theorem tube_eq (a : ℝ) : tube a = cyl a ∪ (ex6 ⁻¹' (cyl a) ∪ (flip6.trans ex6) ⁻¹' (cyl a)) := rfl

theorem tube_le {a : ℝ} {F : E6 → ℝ} (hF : Integrable F) (h0 : ∀ z, 0 ≤ F z)
    (h1 : ∀ z, F (flip6 z) = F z) (h2 : ∀ z, F (ex6 z) = F z) :
    ∫ z in tube a, F z ≤ 3 * ∫ z in cyl a, F z := by
  have hU : ∀ s t : Set E6, ∫ z in s ∪ t, F z ≤ (∫ z in s, F z) + ∫ z in t, F z := by
    intro s t
    rw [← integral_add_measure hF.restrict hF.restrict]
    exact integral_mono_measure (Measure.restrict_union_le s t) (Eventually.of_forall h0)
      (hF.restrict.add_measure hF.restrict)
  have e1 : ∫ z in ex6 ⁻¹' (cyl a), F z = ∫ z in cyl a, F z := by
    rw [← ex6.measurePreserving.setIntegral_preimage_emb ex6.toHomeomorph.measurableEmbedding F (cyl a)]
    simp only [h2]
  have e2 : ∫ z in (flip6.trans ex6) ⁻¹' (cyl a), F z = ∫ z in cyl a, F z := by
    rw [← (flip6.trans ex6).measurePreserving.setIntegral_preimage_emb
      (flip6.trans ex6).toHomeomorph.measurableEmbedding F (cyl a)]
    simp only [LinearIsometryEquiv.trans_apply, h2, h1]
  rw [tube_eq]
  have h3 := hU (cyl a) (ex6 ⁻¹' (cyl a) ∪ (flip6.trans ex6) ⁻¹' (cyl a))
  have h4 := hU (ex6 ⁻¹' (cyl a)) ((flip6.trans ex6) ⁻¹' (cyl a))
  rw [e1, e2] at h4
  linarith

/-! ### Rotations -/

theorem exists_rot {e : Space} (he : ‖e‖ = 1) (Y : Space) :
    ∃ R : Space ≃ₗᵢ[ℝ] Space, R (‖Y‖ • e) = Y :=
  ⟨_, Submodule.reflection_sub (by rw [norm_smul, he, norm_norm, mul_one])⟩

theorem ball_rot (a : ℝ) {F : E6 → ℝ} (hF : ∀ (R : Space ≃ₗᵢ[ℝ] Space) z, F (rot6 R z) = F z)
    {e : Space} (he : ‖e‖ = 1) (Y : Space) :
    ∫ x in Metric.ball (0 : Space) a, F (pt x Y)
      = ∫ x in Metric.ball (0 : Space) a, F (pt x (‖Y‖ • e)) := by
  obtain ⟨R, hR⟩ := exists_rot he Y
  have hB : R ⁻¹' (Metric.ball (0 : Space) a) = Metric.ball (0 : Space) a := by
    ext x; simp
  have h := R.measurePreserving.setIntegral_preimage_emb R.toHomeomorph.measurableEmbedding
    (fun x => F (pt x Y)) (Metric.ball (0 : Space) a)
  rw [hB] at h
  rw [← h]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  change F (pt (R x) Y) = F (pt x (‖Y‖ • e))
  rw [← hF R (pt x (‖Y‖ • e)), rot6_pt, hR]

theorem setAverage_ball_rot (a : ℝ) {F : E6 → ℝ}
    (hF : ∀ (R : Space ≃ₗᵢ[ℝ] Space) z, F (rot6 R z) = F z)
    {e : Space} (he : ‖e‖ = 1) (Y : Space) :
    ⨍ x in Metric.ball (0 : Space) a, F (pt x Y)
      = ⨍ x in Metric.ball (0 : Space) a, F (pt x (‖Y‖ • e)) := by
  rw [setAverage_eq, setAverage_eq, ball_rot a hF he Y]

/-! ### The mean value over the cross-section -/

/-- Mean value of `K` over the cross-section `‖x‖ < a` at `Y = r • e`. -/
noncomputable def av (a : ℝ) (e : Space) (K : E6 → ℝ) (r : ℝ) : ℝ :=
  ⨍ x in Metric.ball (0 : Space) a, K (pt x (r • e))

theorem contDiff_pt {n : WithTop ℕ∞} : ContDiff ℝ n (fun p : Space × Space => pt p.1 p.2) :=
  (WithLp.prodContinuousLinearEquiv 2 ℝ Space Space).symm.contDiff

theorem norm_pt_zero (e : Space) : ‖pt 0 e‖ = ‖e‖ := by
  have h := norm_sq_eq (pt 0 e)
  rw [pt_fst, pt_snd, norm_zero] at h
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).1 (by rw [h]; ring)

theorem norm_pt_zero' (e : Space) : ‖pt e 0‖ = ‖e‖ := by
  have h := norm_sq_eq (pt e 0)
  rw [pt_fst, pt_snd, norm_zero] at h
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).1 (by rw [h]; ring)

theorem pt_line (x e : Space) (r : ℝ) : pt x (r • e) = pt x 0 + r • pt 0 e := by
  apply E6.ext
  · change x = x + r • (0 : Space)
    rw [smul_zero, add_zero]
  · change r • e = 0 + r • e
    rw [zero_add]

/-- Derivative of a function along a line. -/
theorem hasDerivAt_line {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {K : E → ℝ}
    (hK : Differentiable ℝ K) (u v : E) (r : ℝ) :
    HasDerivAt (fun r : ℝ => K (u + r • v)) (fderiv ℝ K (u + r • v) v) r := by
  have h : HasDerivAt (fun r : ℝ => u + r • v) v r := by
    simpa using ((hasDerivAt_id r).smul_const v).const_add u
  exact (hK _).hasFDerivAt.comp_hasDerivAt r h

theorem ball_finite (a : ℝ) : IsFiniteMeasure (volume.restrict (Metric.ball (0 : Space) a)) :=
  ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩

theorem ball_pos {a : ℝ} (ha : 0 < a) : 0 < volume.real (Metric.ball (0 : Space) a) :=
  ENNReal.toReal_pos (Metric.measure_ball_pos _ _ ha).ne' measure_ball_lt_top.ne

theorem ball_int {f : Space → ℝ} (hf : Continuous f) (a : ℝ) :
    IntegrableOn f (Metric.ball (0 : Space) a) :=
  (hf.continuousOn.integrableOn_compact (isCompact_closedBall 0 a)).mono_set
    Metric.ball_subset_closedBall

theorem exists_zero_radius {K : E6 → ℝ} (hc : HasCompactSupport K) :
    ∃ ρ : ℝ, 0 < ρ ∧ ∀ z, ρ < ‖z‖ → K z = 0 := by
  obtain ⟨ρ, hρ⟩ := hc.isBounded.subset_closedBall 0
  refine ⟨max ρ 1, by positivity, fun z hz => ?_⟩
  by_contra h
  have := hρ (subset_tsupport K (Function.mem_support.2 h))
  rw [mem_closedBall_zero_iff] at this
  exact absurd (lt_of_le_of_lt (le_max_left ρ 1) hz) (not_lt.2 this)

theorem av_contDiff (a : ℝ) (e : Space) {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K)
    (hc : HasCompactSupport K) : ContDiff ℝ ∞ (av a e K) := by
  obtain ⟨ρ, -, hρ⟩ := exists_zero_radius hc
  have hf : LocallyIntegrable ((Metric.ball (0 : Space) a).indicator fun _ => (1 : ℝ)) volume :=
    (locallyIntegrable_const (1 : ℝ)).indicator measurableSet_ball
  have hg : ContDiff ℝ ∞ (fun p : ℝ × Space => K (pt (-p.2) (p.1 • e))) :=
    hK.comp (contDiff_pt.comp (contDiff_snd.neg.prodMk (contDiff_fst.smul contDiff_const)))
  have h := contDiffOn_convolution_right_with_param (μ := (volume : Measure Space)) (n := ⊤)
    (ContinuousLinearMap.lsmul ℝ ℝ) (g := fun (r : ℝ) (x : Space) => K (pt (-x) (r • e)))
    (s := univ) (k := Metric.closedBall 0 ρ) isOpen_univ (isCompact_closedBall 0 ρ)
    (fun r x _ hx => by
      apply hρ
      have h1 : ρ < ‖x‖ := by simpa using hx
      have h2 := norm_fst_le (pt (-x) (r • e))
      rw [pt_fst, norm_neg] at h2
      exact h1.trans_le h2) hf hg.contDiffOn
  rw [univ_prod_univ, contDiffOn_univ] at h
  have h2 : ContDiff ℝ ∞ fun r : ℝ => (r, (0 : Space)) := contDiff_id.prodMk contDiff_const
  have h3 := (contDiff_const (c := (volume.real (Metric.ball (0 : Space) a))⁻¹)).mul (h.comp h2)
  convert h3 using 1
  funext r
  rw [av, setAverage_eq, smul_eq_mul, ← integral_indicator measurableSet_ball]
  congr 1
  simp only [Function.comp_def, convolution]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ Metric.ball (0 : Space) a
  · simp [indicator_of_mem hx]
  · simp [indicator_of_notMem hx]

theorem av_hasDerivAt (a : ℝ) (e : Space) {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K)
    (hc : HasCompactSupport K) (r : ℝ) :
    HasDerivAt (av a e K)
      (⨍ x in Metric.ball (0 : Space) a, fderiv ℝ K (pt x (r • e)) (pt 0 e)) r := by
  have hK1 : Continuous (fderiv ℝ K) := hK.continuous_fderiv (by simp)
  obtain ⟨M, hM⟩ := (hc.fderiv ℝ).exists_bound_of_continuous hK1
  have hd : ∀ (x : Space) (r : ℝ), HasDerivAt (fun r : ℝ => K (pt x (r • e)))
      (fderiv ℝ K (pt x (r • e)) (pt 0 e)) r := fun x r => by
    simp only [pt_line x e]
    exact hasDerivAt_line (hK.differentiable (by simp)) _ _ r
  have c1 : ∀ r : ℝ, Continuous fun x : Space => pt x (r • e) := fun r =>
    cont_pt.comp (continuous_id.prodMk continuous_const)
  have hfin := ball_finite a
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (μ := volume.restrict (Metric.ball (0 : Space) a)) (x₀ := r) (s := univ)
    (F := fun r x => K (pt x (r • e)))
    (F' := fun r x => fderiv ℝ K (pt x (r • e)) (pt 0 e))
    (bound := fun _ => M * ‖pt 0 e‖) univ_mem
    (Eventually.of_forall fun r => (hK.continuous.comp (c1 r)).aestronglyMeasurable)
    (ball_int (hK.continuous.comp (c1 r)) a)
    (((hK1.comp (c1 r)).clm_apply continuous_const).aestronglyMeasurable)
    (Eventually.of_forall fun x r _ => ContinuousLinearMap.le_of_opNorm_le _ (hM _) _)
    (integrable_const _)
    (Eventually.of_forall fun x r _ => hd x r)
  have h := key.2.const_mul (volume.real (Metric.ball (0 : Space) a))⁻¹
  have e1 : av a e K = fun r => (volume.real (Metric.ball (0 : Space) a))⁻¹ *
      ∫ x in Metric.ball (0 : Space) a, K (pt x (r • e)) := by
    funext r; rw [av, setAverage_eq, smul_eq_mul]
  rw [e1, setAverage_eq, smul_eq_mul]
  exact h

/-- Jensen's inequality for the derivative of the mean value. -/
theorem av_deriv_sq_le {a : ℝ} (ha : 0 < a) {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ}
    (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K) (r : ℝ) :
    deriv (av a e K) r ^ 2 ≤ ⨍ x in Metric.ball (0 : Space) a, ‖∇ K (pt x (r • e))‖ ^ 2 := by
  have hK1 : Continuous (fderiv ℝ K) := hK.continuous_fderiv (by simp)
  have c1 : Continuous fun x : Space => pt x (r • e) :=
    cont_pt.comp (continuous_id.prodMk continuous_const)
  have hfin := ball_finite a
  have hv : 0 < volume.real (Metric.ball (0 : Space) a) := ball_pos ha
  have c2 : Continuous fun x : Space => fderiv ℝ K (pt x (r • e)) (pt 0 e) :=
    (hK1.comp c1).clm_apply continuous_const
  have c3 : Continuous fun x : Space => ‖∇ K (pt x (r • e))‖ ^ 2 :=
    (((grad_continuous (hK.of_le (by simp))).comp c1).norm).pow 2
  have h1 := Poinc.sq_integral_le (volume.restrict (Metric.ball (0 : Space) a))
    (ball_int c2 a) (ball_int (c2.pow 2) a)
  have h2 : ∫ x in Metric.ball (0 : Space) a, (fderiv ℝ K (pt x (r • e)) (pt 0 e)) ^ 2
      ≤ ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x (r • e))‖ ^ 2 := by
    refine integral_mono (ball_int (c2.pow 2) a) (ball_int c3 a) fun x => ?_
    have h3 := ContinuousLinearMap.le_opNorm (fderiv ℝ K (pt x (r • e))) (pt 0 e)
    rw [norm_pt_zero, he, mul_one, Real.norm_eq_abs] at h3
    simp only
    rw [norm_grad, ← sq_abs]
    gcongr
  rw [(av_hasDerivAt a e hK hc r).deriv, setAverage_eq, setAverage_eq, smul_eq_mul, smul_eq_mul,
    mul_pow]
  rw [measureReal_restrict_apply_univ] at h1
  calc (volume.real (Metric.ball (0 : Space) a))⁻¹ ^ 2 *
        (∫ x in Metric.ball (0 : Space) a, fderiv ℝ K (pt x (r • e)) (pt 0 e)) ^ 2
      ≤ (volume.real (Metric.ball (0 : Space) a))⁻¹ ^ 2 *
          (volume.real (Metric.ball (0 : Space) a) *
            ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x (r • e))‖ ^ 2) := by
        gcongr
        exact h1.trans (by gcongr)
    _ = _ := by field_simp

/-! ### The gradient and the weight -/

theorem grad_zero {K : E6 → ℝ} {R : ℝ} (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) {z : E6} (hz : ‖z‖ < R) :
    ∇ K z = 0 := by
  have h : K =ᶠ[𝓝 z] fun _ => (0 : ℝ) := by
    have hU : {w : E6 | ‖w‖ < R} ∈ 𝓝 z := (isOpen_lt continuous_norm continuous_const).mem_nhds hz
    filter_upwards [hU] with w hw
    exact h0 w (le_of_lt hw)
  unfold gradient
  rw [h.fderiv_eq]
  simp

theorem norm_grad_rot {K : E6 → ℝ} (hK : Inv6 K) (R : Space ≃ₗᵢ[ℝ] Space) (z : E6) :
    ‖∇ K (rot6 R z)‖ = ‖∇ K z‖ := by
  have h1 : K ∘ (rot6 R).toContinuousLinearEquiv = K := funext fun w => hK.rot R w
  have h2 := (rot6 R).toContinuousLinearEquiv.comp_right_fderiv (f := K) (x := z)
  rw [h1] at h2
  rw [norm_grad, norm_grad, h2]
  exact (ContinuousLinearMap.opNorm_comp_linearIsometryEquiv _ (rot6 R)).symm

/-- A continuous positive weight which equals `‖Y‖⁻²` for `‖Y‖ ≥ R / 2`. -/
noncomputable def wt (R r : ℝ) : ℝ := ((max r (R / 2)) ^ 2)⁻¹

theorem wt_cont {R : ℝ} (hR : 0 < R) : Continuous (wt R) := by
  unfold wt
  refine Continuous.inv₀ (by fun_prop) fun r => ?_
  have : 0 < max r (R / 2) := lt_max_of_lt_right (by positivity)
  positivity

theorem wt_nonneg (R r : ℝ) : 0 ≤ wt R r := by unfold wt; positivity

theorem wt_of_le {R r : ℝ} (h : R / 2 ≤ r) : wt R r = (r ^ 2)⁻¹ := by
  rw [wt, max_eq_left h]

theorem wt_le {V : Space → ℝ} {s : ℝ} (g : Geom V s) {R : ℝ} (hR : 4 * g.R₀ ≤ R) {z : E6}
    (hz : z ∈ cyl g.a) (hz2 : R ≤ ‖z‖) : wt R ‖z.snd‖ ≤ 2 * g.C ^ 2 * g.Ψ z ^ 2 := by
  have h1 : ‖z.fst‖ < g.a := hz
  have h2 := g.a_le
  have h3 := g.R₀_ge
  have h4 := g.C_ge
  have h5 := norm_sq_eq z
  have hn : 0 < ‖z‖ := by linarith
  have h6 : ‖z.fst‖ ≤ ‖z‖ / 2 := by linarith
  have h7 : ‖z‖ ^ 2 ≤ 2 * ‖z.snd‖ ^ 2 := by nlinarith [norm_nonneg z.fst]
  have h8 := (g.tubeΨ z (by linarith) h1).1
  have hC : 0 < g.C := by linarith
  rw [inv_le_iff_one_le_mul₀ (by positivity)] at h8
  have h9 : 0 < g.Ψ z := g.posΨ z
  have h10 : 1 ≤ (g.Ψ z * (g.C * ‖z‖)) ^ 2 := one_le_pow₀ h8
  have h11 : 0 < ‖z.snd‖ := by
    rcases (norm_nonneg z.snd).eq_or_lt with h | h
    · rw [← h] at h7; nlinarith
    · exact h
  have h12 : wt R ‖z.snd‖ ≤ (‖z.snd‖ ^ 2)⁻¹ := by
    unfold wt
    gcongr
    exact le_max_left _ _
  refine h12.trans ?_
  rw [inv_le_iff_one_le_mul₀ (by positivity)]
  calc 1 ≤ (g.Ψ z * (g.C * ‖z‖)) ^ 2 := h10
    _ = g.C ^ 2 * g.Ψ z ^ 2 * ‖z‖ ^ 2 := by ring
    _ ≤ g.C ^ 2 * g.Ψ z ^ 2 * (2 * ‖z.snd‖ ^ 2) := by gcongr
    _ = _ := by ring

theorem grad_sq_compact {K : E6 → ℝ} (hc : HasCompactSupport K) :
    HasCompactSupport fun z => ‖∇ K z‖ ^ 2 :=
  (grad_compact hc).comp_left (g := fun v : E6 => ‖v‖ ^ 2) (by simp)

theorem grad_sq_cont {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) : Continuous fun z => ‖∇ K z‖ ^ 2 :=
  (grad_continuous (hK.of_le (by simp))).norm.pow 2

theorem wt_grad_integrable {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K)
    {R : ℝ} (hR : 0 < R) : Integrable fun z : E6 => wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2 :=
  (((wt_cont hR).comp cont_snd.norm).mul (grad_sq_cont hK)).integrable_of_hasCompactSupport
    (grad_sq_compact hc).mul_left

theorem psi_grad_integrable {V : Space → ℝ} {s : ℝ} (g : Geom V s) {K : E6 → ℝ}
    (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K) :
    Integrable fun z : E6 => g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 :=
  ((g.smoothΨ.continuous.pow 2).mul (grad_sq_cont hK)).integrable_of_hasCompactSupport
    (grad_sq_compact hc).mul_left

/-- The weighted Dirichlet integral over the cylinder is controlled by the energy. -/
theorem wt_grad_le {V : Space → ℝ} {s : ℝ} (g : Geom V s) {R : ℝ} (hR : 4 * g.R₀ ≤ R)
    {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K)
    (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) :
    ∫ z in cyl g.a, wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2
      ≤ 2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := by
  have hR0 : 0 < R := by have := g.R₀_ge; linarith
  have i1 := wt_grad_integrable hK hc hR0
  have i2 := psi_grad_integrable g hK hc
  calc ∫ z in cyl g.a, wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2
      ≤ ∫ z in cyl g.a, 2 * g.C ^ 2 * (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) := by
        refine setIntegral_mono_on i1.integrableOn (i2.const_mul _).integrableOn
          (cyl_measurable _) fun z hz => ?_
        rcases lt_or_ge ‖z‖ R with h | h
        · rw [grad_zero h0 h]; simp
        · have := wt_le g hR hz h
          calc wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2 ≤ (2 * g.C ^ 2 * g.Ψ z ^ 2) * ‖∇ K z‖ ^ 2 := by gcongr
            _ = _ := by ring
    _ = 2 * g.C ^ 2 * ∫ z in cyl g.a, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := integral_const_mul _ _
    _ ≤ _ := mul_le_mul_of_nonneg_left
        (setIntegral_le_integral i2 (Eventually.of_forall fun z => by positivity)) (by positivity)

/-! ### Estimate of the derivative of the mean value -/

/-- Cross-section mean of `‖∇ K‖²` at `Y = r • e`. -/
noncomputable def Hm (a : ℝ) (e : Space) (K : E6 → ℝ) (r : ℝ) : ℝ :=
  ⨍ x in Metric.ball (0 : Space) a, ‖∇ K (pt x (r • e))‖ ^ 2

theorem Hm_nonneg (a : ℝ) (e : Space) (K : E6 → ℝ) (r : ℝ) : 0 ≤ Hm a e K r := by
  rw [Hm, setAverage_eq, smul_eq_mul]
  have : 0 ≤ ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x (r • e))‖ ^ 2 :=
    integral_nonneg fun x => by positivity
  positivity

theorem norm_pt_lt {a R : ℝ} (haR : 2 * a ≤ R) {x : Space} (hx : x ∈ Metric.ball (0 : Space) a)
    {Y : Space} (hY : ‖Y‖ ≤ R / 2) : ‖pt x Y‖ < R := by
  have h := norm_le_add (pt x Y)
  rw [pt_fst, pt_snd] at h
  have h2 : ‖x‖ < a := by simpa using hx
  linarith

theorem norm_smul_e {e : Space} (he : ‖e‖ = 1) (r : ℝ) : ‖r • e‖ = |r| := by
  rw [norm_smul, he, mul_one, Real.norm_eq_abs]

theorem Hm_zero {a R : ℝ} (haR : 2 * a ≤ R) {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ}
    (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) {r : ℝ} (hr : |r| ≤ R / 2) : Hm a e K r = 0 := by
  rw [Hm, setAverage_eq]
  have : ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x (r • e))‖ ^ 2 = 0 := by
    refine setIntegral_eq_zero_of_forall_eq_zero fun x hx => ?_
    rw [grad_zero h0 (norm_pt_lt haR hx (by rw [norm_smul_e he]; exact hr))]
    simp
  rw [this, smul_zero]

theorem Hm_integral {a R : ℝ} (ha : 0 < a) (hR : 0 < R) (haR : 2 * a ≤ R) {e : Space}
    (he : ‖e‖ = 1) {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K) (hi : Inv6 K)
    (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) :
    IntegrableOn (Hm a e K) (Ioi 0) ∧
    ∫ z in cyl a, wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2
      = (3 * volume.real (Metric.ball (0 : Space) a) * volume.real (Metric.ball (0 : Space) 1))
        * ∫ r in Ioi 0, Hm a e K r := by
  have hv := ball_pos ha
  have i1 := (wt_grad_integrable hK hc hR).integrableOn (s := cyl a)
  have e1 : ∀ Y : Space, ∫ x in Metric.ball (0 : Space) a,
      wt R ‖(pt x Y).snd‖ * ‖∇ K (pt x Y)‖ ^ 2
      = volume.real (Metric.ball (0 : Space) a) * (wt R ‖Y‖ * Hm a e K ‖Y‖) := by
    intro Y
    simp only [pt_snd]
    rw [integral_const_mul, ball_rot a (F := fun z => ‖∇ K z‖ ^ 2)
      (fun S z => by rw [norm_grad_rot hi]) he Y, Hm, setAverage_eq, smul_eq_mul]
    field_simp
  have e2 := fubini_integrable i1
  have e3 := fubini i1
  simp only [e1] at e2 e3
  have i2 : Integrable fun Y : Space => wt R ‖Y‖ * Hm a e K ‖Y‖ :=
    (integrable_const_mul_iff (isUnit_iff_ne_zero.2 hv.ne') _).1 e2
  have hdim : Module.finrank ℝ Space = 3 := by simp
  have e4 : EqOn (fun y : ℝ => y ^ (Module.finrank ℝ Space - 1) • (wt R y * Hm a e K y))
      (Hm a e K) (Ioi 0) := by
    intro y hy
    have hy0 : 0 < y := hy
    simp only [hdim, smul_eq_mul]
    rcases le_total (R / 2) y with h | h
    · rw [wt_of_le h]
      field_simp
    · rw [Hm_zero haR he h0 (by rw [abs_of_pos hy0]; exact h)]; simp
  constructor
  · rw [integrable_fun_norm_addHaar volume (f := fun y => wt R y * Hm a e K y)] at i2
    exact i2.congr_fun e4 measurableSet_Ioi
  · rw [e3, integral_const_mul,
      integral_fun_norm_addHaar volume (fun y => wt R y * Hm a e K y),
      setIntegral_congr_fun measurableSet_Ioi e4, hdim, nsmul_eq_mul, smul_eq_mul]
    push_cast
    ring

/-- The bound for the derivative of the mean value. -/
theorem av_deriv_le {V : Space → ℝ} {s : ℝ} (g : Geom V s) {R : ℝ} (hR : 4 * g.R₀ ≤ R)
    {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K)
    (hi : Inv6 K) (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) :
    IntegrableOn (fun r => deriv (av g.a e K) r ^ 2) (Ioi 0) ∧
    ∫ r in Ioi 0, deriv (av g.a e K) r ^ 2 ≤
      (3 * volume.real (Metric.ball (0 : Space) g.a) * volume.real (Metric.ball (0 : Space) 1))⁻¹
        * (2 * g.C ^ 2) * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := by
  have h1 := g.a_le
  have h2 := g.R₀_ge
  have h3 := g.a_pos
  have hR0 : 0 < R := by linarith
  obtain ⟨i1, e1⟩ := Hm_integral h3 hR0 (by linarith) he hK hc hi h0
  have hle := wt_grad_le g hR hK hc h0
  have hv := ball_pos h3
  have hv1 := ball_pos (zero_lt_one' ℝ)
  have hpos : 0 < 3 * volume.real (Metric.ball (0 : Space) g.a)
      * volume.real (Metric.ball (0 : Space) 1) := by positivity
  have hd : Continuous fun r => deriv (av g.a e K) r ^ 2 :=
    ((av_contDiff g.a e hK hc).continuous_deriv (by simp)).pow 2
  have i2 : IntegrableOn (fun r => deriv (av g.a e K) r ^ 2) (Ioi 0) := by
    refine Integrable.mono' i1 hd.aestronglyMeasurable (Eventually.of_forall fun r => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
    exact av_deriv_sq_le h3 he hK hc r
  refine ⟨i2, ?_⟩
  calc ∫ r in Ioi 0, deriv (av g.a e K) r ^ 2 ≤ ∫ r in Ioi 0, Hm g.a e K r :=
        integral_mono i2 i1 fun r => av_deriv_sq_le h3 he hK hc r
    _ = (3 * volume.real (Metric.ball (0 : Space) g.a) * volume.real (Metric.ball (0 : Space) 1))⁻¹
        * ∫ z in cyl g.a, wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2 := by
        rw [e1, inv_mul_cancel_left₀ hpos.ne']
    _ ≤ (3 * volume.real (Metric.ball (0 : Space) g.a) * volume.real (Metric.ball (0 : Space) 1))⁻¹
        * (2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) := by gcongr
    _ = _ := by ring

/-! ### One-dimensional estimates -/

/-- The substitution `r = exp t`. -/
theorem exp_subst {f : ℝ → ℝ} (hf : Differentiable ℝ f) :
    ∫ t, deriv (fun t => f (Real.exp t)) t ^ 2 * Real.exp (-t) = ∫ r in Ioi 0, deriv f r ^ 2 := by
  have h := integral_image_eq_integral_abs_deriv_smul (s := univ) (f := Real.exp) (f' := Real.exp)
    MeasurableSet.univ (fun x _ => (Real.hasDerivAt_exp x).hasDerivWithinAt)
    (Real.exp_injective.injOn) (fun r => deriv f r ^ 2)
  rw [image_univ, Real.range_exp, setIntegral_univ] at h
  rw [h]
  refine integral_congr_ae (Eventually.of_forall fun t => ?_)
  have h1 : deriv (fun t => f (Real.exp t)) t = deriv f (Real.exp t) * Real.exp t :=
    ((hf _).hasDerivAt.comp t (Real.hasDerivAt_exp t)).deriv
  simp only [h1, smul_eq_mul, abs_of_pos (Real.exp_pos t), Real.exp_neg]
  field_simp

/-- Cauchy–Schwarz for the increment of a function on the half-line. -/
theorem incr_sq_le {f : ℝ → ℝ} (hf : ContDiff ℝ 1 f)
    (hi : IntegrableOn (fun r => deriv f r ^ 2) (Ioi 0)) {r₁ r₂ : ℝ} (h1 : 0 ≤ r₁) (h2 : r₁ ≤ r₂) :
    (f r₂ - f r₁) ^ 2 ≤ (r₂ - r₁) * ∫ r in Ioi 0, deriv f r ^ 2 := by
  have hc : Continuous (deriv f) := hf.continuous_deriv (by norm_num)
  have e1 : ∫ r in Ioc r₁ r₂, deriv f r = f r₂ - f r₁ := by
    rw [← intervalIntegral.integral_of_le h2]
    exact intervalIntegral.integral_deriv_eq_sub (fun x _ => hf.differentiable (by norm_num) x)
      (hc.intervalIntegrable _ _)
  have h3 := Poinc.sq_integral_le (volume.restrict (Ioc r₁ r₂)) (f := deriv f)
    hc.integrableOn_Ioc (hc.pow 2).integrableOn_Ioc
  rw [e1, measureReal_restrict_apply_univ, Real.volume_real_Ioc_of_le h2] at h3
  refine h3.trans (mul_le_mul_of_nonneg_left ?_ (by linarith))
  exact setIntegral_mono_set hi (Eventually.of_forall fun r => sq_nonneg _)
    (Eventually.of_forall fun r hr => lt_of_le_of_lt h1 hr.1)

/-- A continuous cutoff version of `r⁻²`, zero for `r ≤ R / 4`, equal to `r⁻²` for `r ≥ R / 2`. -/
noncomputable def cut (R r : ℝ) : ℝ := max 0 (min 1 (4 * r / R - 1)) * wt (R / 2) r

theorem cut_cont {R : ℝ} (hR : 0 < R) : Continuous (cut R) := by
  unfold cut
  exact (by fun_prop : Continuous fun r : ℝ => max 0 (min 1 (4 * r / R - 1))).mul
    (wt_cont (by positivity))

theorem cut_nonneg (R r : ℝ) : 0 ≤ cut R r := mul_nonneg (le_max_left _ _) (wt_nonneg _ _)

theorem cut_zero {R : ℝ} (hR : 0 < R) {r : ℝ} (hr : r ≤ R / 4) : cut R r = 0 := by
  have h : 4 * r / R - 1 ≤ 0 := by
    rw [sub_nonpos, div_le_one hR]; linarith
  rw [cut, min_eq_right (by linarith), max_eq_left h, zero_mul]

theorem cut_eq {R : ℝ} (hR : 0 < R) {r : ℝ} (hr : R / 2 ≤ r) : cut R r = (r ^ 2)⁻¹ := by
  have h : 1 ≤ 4 * r / R - 1 := by
    rw [le_sub_iff_add_le, le_div_iff₀ hR]; linarith
  rw [cut, min_eq_left h, max_eq_right zero_le_one, one_mul, wt_of_le (by linarith)]

theorem cut_le {R : ℝ} {r : ℝ} (hr : R / 4 ≤ r) : cut R r ≤ (r ^ 2)⁻¹ := by
  have h : max 0 (min 1 (4 * r / R - 1)) ≤ 1 := max_le zero_le_one (min_le_left _ _)
  rw [cut, wt_of_le (by linarith)]
  calc _ ≤ 1 * (r ^ 2)⁻¹ := by gcongr
    _ = _ := one_mul _

theorem cut_integral {R : ℝ} (hR : 0 < R) :
    IntegrableOn (cut R) (Ioi 0) ∧ ∫ r in Ioi 0, cut R r ≤ 4 / R := by
  have hR4 : 0 < R / 4 := by positivity
  have i0 : IntegrableOn (fun r : ℝ => r ^ (-2 : ℝ)) (Ioi (R / 4)) :=
    integrableOn_Ioi_rpow_of_lt (by norm_num) hR4
  have e0 := integral_Ioi_rpow_of_lt (a := -2) (by norm_num) hR4
  have hle : ∀ r ∈ Ioi (R / 4), cut R r ≤ r ^ (-2 : ℝ) := by
    intro r hr
    have hr0 : 0 < r := hR4.trans hr
    refine (cut_le (le_of_lt hr)).trans (le_of_eq ?_)
    rw [Real.rpow_neg hr0.le]
    norm_num
  have i1 : IntegrableOn (cut R) (Ioi (R / 4)) := by
    refine Integrable.mono' i0 (cut_cont hR).aestronglyMeasurable ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall fun r hr => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (cut_nonneg _ _)]
    exact hle r hr
  have hz : ∀ r ∈ Ioi (0 : ℝ) \ Ioi (R / 4), cut R r = 0 := fun r hr =>
    cut_zero hR (not_lt.1 hr.2)
  have i2 : IntegrableOn (cut R) (Ioi 0) := i1.of_forall_sdiff_eq_zero measurableSet_Ioi hz
  refine ⟨i2, ?_⟩
  rw [setIntegral_eq_of_subset_of_forall_sdiff_eq_zero measurableSet_Ioi
    (Ioi_subset_Ioi hR4.le) hz]
  calc ∫ r in Ioi (R / 4), cut R r ≤ ∫ r in Ioi (R / 4), r ^ (-2 : ℝ) :=
        setIntegral_mono_on i1 i0 measurableSet_Ioi hle
    _ = 4 / R := by
        rw [e0]
        norm_num
        rw [Real.rpow_neg_one]
        field_simp

/-! ### Estimate in the cylinder -/

theorem av_zero {a R : ℝ} (haR : 2 * a ≤ R) {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ}
    (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) {r : ℝ} (hr : |r| ≤ R / 2) : av a e K r = 0 := by
  rw [av, setAverage_eq]
  have : ∫ x in Metric.ball (0 : Space) a, K (pt x (r • e)) = 0 :=
    setIntegral_eq_zero_of_forall_eq_zero fun x hx =>
      h0 _ (norm_pt_lt haR hx (by rw [norm_smul_e he]; exact hr)).le
  rw [this, smul_zero]

theorem av_zero_large (a : ℝ) {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ} {ρ : ℝ}
    (hρ : ∀ z, ρ < ‖z‖ → K z = 0) {r : ℝ} (hr : ρ < |r|) : av a e K r = 0 := by
  rw [av, setAverage_eq]
  have : ∫ x in Metric.ball (0 : Space) a, K (pt x (r • e)) = 0 :=
    setIntegral_eq_zero_of_forall_eq_zero fun x _ => hρ _ (by
      have h := norm_snd_le (pt x (r • e))
      rw [pt_snd, norm_smul_e he] at h
      exact hr.trans_le h)
  rw [this, smul_zero]

theorem norm_fderiv_comp_le {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedAddCommGroup F] [NormedSpace ℝ F] {K : E → ℝ} (hK : Differentiable ℝ K)
    (L : F →L[ℝ] E) (hL : ∀ v, ‖L v‖ ≤ ‖v‖) (c : E) (x : F) :
    ‖fderiv ℝ (fun x => K (L x + c)) x‖ ≤ ‖fderiv ℝ K (L x + c)‖ := by
  have h1 : HasFDerivAt (fun x => L x + c) L x := L.hasFDerivAt.add_const c
  have h2 : fderiv ℝ (fun x => K (L x + c)) x = (fderiv ℝ K (L x + c)).comp L :=
    ((hK _).hasFDerivAt.comp x h1).fderiv
  rw [h2]
  have h3 : ‖L‖ ≤ 1 := L.opNorm_le_bound zero_le_one fun v => by rw [one_mul]; exact hL v
  calc _ ≤ ‖fderiv ℝ K (L x + c)‖ * ‖L‖ := ContinuousLinearMap.opNorm_comp_le _ _
    _ ≤ ‖fderiv ℝ K (L x + c)‖ * 1 := by gcongr
    _ = _ := mul_one _

/-- The embedding `x ↦ (x, 0)`. -/
noncomputable def emb : Space →L[ℝ] E6 :=
  ((WithLp.prodContinuousLinearEquiv 2 ℝ Space Space).symm : Space × Space →L[ℝ] E6).comp
    (ContinuousLinearMap.inl ℝ Space Space)

theorem emb_apply (x : Space) : emb x = pt x 0 := rfl

theorem pt_eq_emb (x Y : Space) : pt x Y = emb x + pt 0 Y := by
  rw [emb_apply]
  apply E6.ext
  · change x = x + 0
    rw [add_zero]
  · change Y = 0 + Y
    rw [zero_add]

/-- Poincaré inequality in one cross-section. -/
theorem cross {a : ℝ} (ha : 0 < a) {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ}
    (hK : ContDiff ℝ ∞ K) (hi : Inv6 K) (Y : Space) :
    ∫ x in Metric.ball (0 : Space) a, (K (pt x Y) - av a e K ‖Y‖) ^ 2
      ≤ 32 * a ^ 2 * ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x Y)‖ ^ 2 := by
  have c1 : ContDiff ℝ 1 fun x : Space => K (pt x Y) :=
    (hK.of_le (by simp)).comp (contDiff_pt.comp (contDiff_id.prodMk contDiff_const))
  have h := poincare_convex (convex_ball (0 : Space) a) measurableSet_ball Metric.isBounded_ball
    (Metric.measure_ball_pos _ _ ha).ne' c1
  rw [setAverage_ball_rot a hi.rot he Y] at h
  have hdim : Module.finrank ℝ Space = 3 := by simp
  rw [hdim] at h
  have hD : ∫ x in Metric.ball (0 : Space) a, ‖fderiv ℝ (fun x : Space => K (pt x Y)) x‖ ^ 2
      ≤ ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x Y)‖ ^ 2 := by
    refine integral_mono (ball_int ((c1.continuous_fderiv (by norm_num)).norm.pow 2) a)
      (ball_int ((grad_sq_cont hK).comp (cont_pt.comp (continuous_id.prodMk continuous_const))) a)
      fun x => ?_
    have h1 := norm_fderiv_comp_le (hK.differentiable (by simp)) emb
      (fun v => by rw [emb_apply, norm_pt_zero']) (pt 0 Y) x
    simp only [← pt_eq_emb] at h1
    simp only
    rw [norm_grad]
    gcongr
  have hd : Metric.diam (Metric.ball (0 : Space) a) ≤ 2 * a := Metric.diam_ball ha.le
  have hd0 : 0 ≤ Metric.diam (Metric.ball (0 : Space) a) := Metric.diam_nonneg
  have hI : 0 ≤ ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x Y)‖ ^ 2 :=
    integral_nonneg fun x => by positivity
  refine h.trans ?_
  calc _ ≤ 2 ^ 3 * (2 * a) ^ 2 * ∫ x in Metric.ball (0 : Space) a, ‖∇ K (pt x Y)‖ ^ 2 := by
        gcongr
    _ = _ := by ring

/-- The deviation of `K` from its cross-section mean. -/
theorem dev_le {V : Space → ℝ} {s : ℝ} (g : Geom V s) {R : ℝ} (hR : 4 * g.R₀ ≤ R)
    {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K)
    (hi : Inv6 K) (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) :
    IntegrableOn (fun z : E6 => wt R ‖z.snd‖ * (K z - av g.a e K ‖z.snd‖) ^ 2) (cyl g.a) ∧
    ∫ z in cyl g.a, wt R ‖z.snd‖ * (K z - av g.a e K ‖z.snd‖) ^ 2
      ≤ 64 * g.a ^ 2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := by
  have h1 := g.a_le
  have h2 := g.R₀_ge
  have h3 := g.a_pos
  have hR0 : 0 < R := by linarith
  have cav : Continuous (av g.a e K) := (av_contDiff g.a e hK hc).continuous
  have cF : Continuous fun z : E6 => wt R ‖z.snd‖ * (K z - av g.a e K ‖z.snd‖) ^ 2 :=
    ((wt_cont hR0).comp cont_snd.norm).mul
      ((hK.continuous.sub (cav.comp cont_snd.norm)).pow 2)
  obtain ⟨ρ, hρ0, hρ⟩ := exists_zero_radius hc
  have i1 : IntegrableOn (fun z : E6 => wt R ‖z.snd‖ * (K z - av g.a e K ‖z.snd‖) ^ 2)
      (cyl g.a) := by
    refine (cF.continuousOn.integrableOn_compact
      (isCompact_closedBall (0 : E6) (g.a + ρ))).of_forall_sdiff_eq_zero (cyl_measurable _) ?_
    rintro z ⟨hz1, hz2⟩
    have hz1' : ‖z.fst‖ < g.a := hz1
    have hz2' : g.a + ρ < ‖z‖ := by simpa using hz2
    have h4 := norm_le_add z
    have h5 : ρ < ‖z.snd‖ := by linarith
    have h6 : ρ < ‖z‖ := by linarith
    rw [hρ z h6, av_zero_large g.a he hρ (by rwa [abs_of_nonneg (norm_nonneg _)])]
    simp
  refine ⟨i1, ?_⟩
  have i2 := (wt_grad_integrable hK hc hR0).integrableOn (s := cyl g.a)
  rw [fubini i1]
  have hle := wt_grad_le g hR hK hc h0
  calc ∫ Y, ∫ x in Metric.ball (0 : Space) g.a,
        wt R ‖(pt x Y).snd‖ * (K (pt x Y) - av g.a e K ‖(pt x Y).snd‖) ^ 2
      ≤ ∫ Y, 32 * g.a ^ 2 * ∫ x in Metric.ball (0 : Space) g.a,
          wt R ‖(pt x Y).snd‖ * ‖∇ K (pt x Y)‖ ^ 2 := by
        refine integral_mono (fubini_integrable i1) ((fubini_integrable i2).const_mul _) fun Y => ?_
        simp only [pt_snd]
        rw [integral_const_mul, integral_const_mul, mul_left_comm]
        exact mul_le_mul_of_nonneg_left (cross h3 he hK hi Y) (wt_nonneg _ _)
    _ = 32 * g.a ^ 2 * ∫ z in cyl g.a, wt R ‖z.snd‖ * ‖∇ K z‖ ^ 2 := by
        rw [integral_const_mul, fubini i2]
    _ ≤ 32 * g.a ^ 2 * (2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) := by gcongr
    _ = _ := by ring

/-- Pointwise estimate in the cylinder. -/
theorem pointwise {V : Space → ℝ} {s : ℝ} (g : Geom V s) {R : ℝ} (hR : 4 * g.R₀ ≤ R)
    {K : E6 → ℝ} (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) {f : ℝ → ℝ} (hf0 : ∀ r, |r| ≤ R / 2 → f r = 0)
    {J : ℝ} (hJ0 : 0 ≤ J)
    (hJ : ∀ r₁ r₂, 0 ≤ r₁ → r₁ ≤ r₂ → (f r₂ - f r₁) ^ 2 ≤ (r₂ - r₁) * J) {z : E6}
    (hz : z ∈ cyl g.a) :
    g.Ψ z ^ 2 * (K z - f ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹
      ≤ 4 * g.C ^ 2 / R * (wt R ‖z.snd‖ * (K z - f ‖z.snd‖) ^ 2)
        + 2 * g.a ^ 2 * J * (cut R ‖z‖ * g.Ψ z ^ 2) := by
  have h1 := g.a_le
  have h2 := g.R₀_ge
  have h3 := g.a_pos
  have h4 := g.C_ge
  have hR0 : 0 < R := by linarith
  have hz1 : ‖z.fst‖ < g.a := hz
  have hsnd := norm_snd_le z
  have hadd := norm_le_add z
  have hsq := norm_sq_eq z
  have n0 := norm_nonneg z
  have n1 := norm_nonneg z.fst
  have n2 := norm_nonneg z.snd
  have hrhs1 : 0 ≤ 4 * g.C ^ 2 / R * (wt R ‖z.snd‖ * (K z - f ‖z.snd‖) ^ 2) := by
    have := wt_nonneg R ‖z.snd‖
    positivity
  have hrhs2 : 0 ≤ 2 * g.a ^ 2 * J * (cut R ‖z‖ * g.Ψ z ^ 2) := by
    have := cut_nonneg R ‖z‖
    positivity
  rcases le_total ‖z‖ (R / 2) with h | h
  · have e1 : K z = 0 := h0 z (by linarith)
    have e2 : f ‖z‖ = 0 := hf0 _ (by rwa [abs_of_nonneg n0])
    rw [e1, e2]
    simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero,
      zero_mul]
    rw [e1] at hrhs1
    exact add_nonneg hrhs1 hrhs2
  · have hzpos : 0 < ‖z‖ := by linarith
    rw [max_eq_left h]
    obtain ⟨-, hΨ⟩ := g.tubeΨ z (by linarith) hz1
    have hΨ0 := g.posΨ z
    -- first bracket
    have b1 : g.Ψ z ^ 2 * (K z - f ‖z.snd‖) ^ 2 * ‖z‖⁻¹
        ≤ 2 * g.C ^ 2 / R * (wt R ‖z.snd‖ * (K z - f ‖z.snd‖) ^ 2) := by
      rcases le_total ‖z.snd‖ (R / 2) with h5 | h5
      · have e1 : K z = 0 := h0 z (by linarith)
        have e2 : f ‖z.snd‖ = 0 := hf0 _ (by rwa [abs_of_nonneg n2])
        rw [e1, e2]; simp
      · have hs0 : 0 < ‖z.snd‖ := by linarith
        rw [wt_of_le h5]
        have h6 : g.Ψ z ^ 2 ≤ g.C ^ 2 * (‖z.snd‖ ^ 2)⁻¹ := by
          calc g.Ψ z ^ 2 ≤ (g.C / ‖z‖) ^ 2 := by gcongr
            _ ≤ (g.C / ‖z.snd‖) ^ 2 := by gcongr
            _ = _ := by rw [div_pow, div_eq_mul_inv]
        have h7 : ‖z‖⁻¹ ≤ 2 / R := by
          rw [inv_le_comm₀ hzpos (by positivity), inv_div]; exact h
        calc g.Ψ z ^ 2 * (K z - f ‖z.snd‖) ^ 2 * ‖z‖⁻¹
            ≤ (g.C ^ 2 * (‖z.snd‖ ^ 2)⁻¹) * (K z - f ‖z.snd‖) ^ 2 * (2 / R) := by gcongr
          _ = _ := by ring
    -- second bracket
    have b2 : g.Ψ z ^ 2 * (f ‖z‖ - f ‖z.snd‖) ^ 2 * ‖z‖⁻¹
        ≤ g.a ^ 2 * J * (cut R ‖z‖ * g.Ψ z ^ 2) := by
      rw [cut_eq hR0 h]
      have h5 : ‖z‖ - ‖z.snd‖ ≤ g.a ^ 2 * ‖z‖⁻¹ := by
        rw [← div_eq_mul_inv, le_div_iff₀ hzpos]
        nlinarith
      have h6 := (hJ _ _ n2 hsnd).trans (mul_le_mul_of_nonneg_right h5 hJ0)
      calc g.Ψ z ^ 2 * (f ‖z‖ - f ‖z.snd‖) ^ 2 * ‖z‖⁻¹
          ≤ g.Ψ z ^ 2 * (g.a ^ 2 * ‖z‖⁻¹ * J) * ‖z‖⁻¹ := by gcongr
        _ = _ := by field_simp
    have b3 : (K z - f ‖z‖) ^ 2 ≤ 2 * (K z - f ‖z.snd‖) ^ 2 + 2 * (f ‖z‖ - f ‖z.snd‖) ^ 2 := by
      nlinarith [sq_nonneg ((K z - f ‖z.snd‖) + (f ‖z‖ - f ‖z.snd‖))]
    calc g.Ψ z ^ 2 * (K z - f ‖z‖) ^ 2 * ‖z‖⁻¹
        ≤ g.Ψ z ^ 2 * (2 * (K z - f ‖z.snd‖) ^ 2 + 2 * (f ‖z‖ - f ‖z.snd‖) ^ 2) * ‖z‖⁻¹ := by
          gcongr
      _ = 2 * (g.Ψ z ^ 2 * (K z - f ‖z.snd‖) ^ 2 * ‖z‖⁻¹)
          + 2 * (g.Ψ z ^ 2 * (f ‖z‖ - f ‖z.snd‖) ^ 2 * ‖z‖⁻¹) := by ring
      _ ≤ 2 * (2 * g.C ^ 2 / R * (wt R ‖z.snd‖ * (K z - f ‖z.snd‖) ^ 2))
          + 2 * (g.a ^ 2 * J * (cut R ‖z‖ * g.Ψ z ^ 2)) := by gcongr
      _ = _ := by ring

/-- Integral over the tube of the deviation from a radial function. -/
theorem tube_int_le {V : Space → ℝ} {s : ℝ} (g : Geom V s) {R : ℝ} (hR : 4 * g.R₀ ≤ R)
    {e : Space} (he : ‖e‖ = 1) {K : E6 → ℝ} (hK : ContDiff ℝ ∞ K) (hc : HasCompactSupport K)
    (hi : Inv6 K) (h0 : ∀ z, ‖z‖ ≤ R → K z = 0) :
    ∫ z in tube g.a, g.Ψ z ^ 2 * (K z - av g.a e K ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹
      ≤ 3 * (4 * g.C ^ 2 / R * (64 * g.a ^ 2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2)
        + 2 * g.a ^ 2 * (∫ r in Ioi 0, deriv (av g.a e K) r ^ 2) * (g.C * (4 / R))) := by
  have h1 := g.a_le
  have h2 := g.R₀_ge
  have h3 := g.a_pos
  have h4 := g.C_ge
  have hR0 : 0 < R := by linarith
  have hf : ContDiff ℝ ∞ (av g.a e K) := av_contDiff g.a e hK hc
  obtain ⟨iJ, -⟩ := av_deriv_le g hR he hK hc hi h0
  have hJ0 : 0 ≤ ∫ r in Ioi 0, deriv (av g.a e K) r ^ 2 := integral_nonneg fun r => sq_nonneg _
  obtain ⟨ρ, hρ0, hρ⟩ := exists_zero_radius hc
  have cm : Continuous fun z : E6 => (max ‖z‖ (R / 2))⁻¹ := by
    refine Continuous.inv₀ (by fun_prop) fun z => ?_
    have : 0 < max ‖z‖ (R / 2) := lt_max_of_lt_right (by positivity)
    exact this.ne'
  have cF : Continuous fun z : E6 =>
      g.Ψ z ^ 2 * (K z - av g.a e K ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹ :=
    ((g.smoothΨ.continuous.pow 2).mul
      ((hK.continuous.sub (hf.continuous.comp continuous_norm)).pow 2)).mul cm
  have sF : HasCompactSupport fun z : E6 =>
      g.Ψ z ^ 2 * (K z - av g.a e K ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹ := by
    refine HasCompactSupport.intro (isCompact_closedBall (0 : E6) ρ) fun z hz => ?_
    have hz1 : ρ < ‖z‖ := by simpa using hz
    rw [hρ z hz1, av_zero_large g.a he hρ (by rwa [abs_of_nonneg (norm_nonneg _)])]
    simp
  have iF := cF.integrable_of_hasCompactSupport (μ := volume) sF
  have pF : ∀ z : E6, 0 ≤ g.Ψ z ^ 2 * (K z - av g.a e K ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹ := by
    intro z
    have : 0 ≤ max ‖z‖ (R / 2) := le_max_of_le_left (norm_nonneg _)
    positivity
  refine (tube_le iF pF (fun z => ?_) (fun z => ?_)).trans ?_
  · simp only [g.invΨ.flip, hi.flip, LinearIsometryEquiv.norm_map]
  · simp only [g.invΨ.ex, hi.ex, LinearIsometryEquiv.norm_map]
  obtain ⟨i1, l1⟩ := dev_le g hR he hK hc hi h0
  obtain ⟨ic, lc⟩ := cut_integral hR0
  obtain ⟨i2, l2⟩ := g.radial_tube (cut R) (cut_cont hR0) (cut_nonneg R)
    (fun r hr => cut_zero hR0 (by linarith)) ic
  have hsub : cyl g.a ⊆ tube g.a := fun z hz => Or.inl hz
  have l3 : ∫ z in cyl g.a, cut R ‖z‖ * g.Ψ z ^ 2 ≤ g.C * (4 / R) := by
    have p2 : ∀ z : E6, 0 ≤ cut R ‖z‖ * g.Ψ z ^ 2 := fun z =>
      mul_nonneg (cut_nonneg _ _) (sq_nonneg _)
    calc ∫ z in cyl g.a, cut R ‖z‖ * g.Ψ z ^ 2 ≤ ∫ z in tube g.a, cut R ‖z‖ * g.Ψ z ^ 2 :=
          setIntegral_mono_set i2 (Eventually.of_forall p2) (Eventually.of_forall hsub)
      _ ≤ g.C * ∫ r in Ioi 0, cut R r := l2
      _ ≤ g.C * (4 / R) := by gcongr
  have i3 := i1.const_mul (4 * g.C ^ 2 / R)
  have i4 := (i2.mono_set hsub).const_mul
    (2 * g.a ^ 2 * (∫ r in Ioi 0, deriv (av g.a e K) r ^ 2))
  refine mul_le_mul_of_nonneg_left ?_ (by norm_num)
  calc ∫ z in cyl g.a, g.Ψ z ^ 2 * (K z - av g.a e K ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹
      ≤ ∫ z in cyl g.a, (4 * g.C ^ 2 / R * (wt R ‖z.snd‖ * (K z - av g.a e K ‖z.snd‖) ^ 2)
          + 2 * g.a ^ 2 * (∫ r in Ioi 0, deriv (av g.a e K) r ^ 2)
            * (cut R ‖z‖ * g.Ψ z ^ 2)) :=
        setIntegral_mono_on iF.integrableOn (i3.fun_add i4)
          (cyl_measurable _) fun z hz => pointwise g hR h0
            (fun r hr => av_zero (by linarith) he h0 hr) hJ0
            (fun r₁ r₂ hr1 hr2 => incr_sq_le (hf.of_le (by simp)) iJ hr1 hr2) hz
    _ = 4 * g.C ^ 2 / R * (∫ z in cyl g.a, wt R ‖z.snd‖ * (K z - av g.a e K ‖z.snd‖) ^ 2)
          + 2 * g.a ^ 2 * (∫ r in Ioi 0, deriv (av g.a e K) r ^ 2)
            * ∫ z in cyl g.a, cut R ‖z‖ * g.Ψ z ^ 2 := by
        rw [integral_add i3 i4, integral_const_mul,
          integral_const_mul]
    _ ≤ _ := by gcongr

end TubePoinc

theorem tube_poincare {V : Space → ℝ} {s : ℝ} (g : Geom V s) :
    ∃ C₁, 0 < C₁ ∧ ∀ R, 4 * g.R₀ ≤ R → ∀ K ∈ D6, (∀ z, ‖z‖ ≤ R → K z = 0) →
      ∃ q : ℝ → ℝ, ContDiff ℝ ∞ q ∧ HasCompactSupport q ∧ (∀ t ≤ Real.log (R / 2), q t = 0) ∧
        ∫ z in tube g.a, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖
          ≤ C₁ / R * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 ∧
        ∫ t, deriv q t ^ 2 * Real.exp (-t) ≤ C₁ * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := by
  have h1 := g.a_le
  have h2 := g.R₀_ge
  have h3 := g.a_pos
  have h4 := g.C_ge
  have hC : 0 < g.C := by linarith
  have hv := TubePoinc.ball_pos h3
  have hv1 := TubePoinc.ball_pos (zero_lt_one' ℝ)
  obtain ⟨e, he⟩ : ∃ e : Space, ‖e‖ = 1 := exists_norm_eq Space zero_le_one
  obtain ⟨cJ, hcJ⟩ : ∃ cJ : ℝ, cJ = (3 * volume.real (Metric.ball (0 : Space) g.a)
      * volume.real (Metric.ball (0 : Space) 1))⁻¹ * (2 * g.C ^ 2) := ⟨_, rfl⟩
  have hcJ0 : 0 < cJ := by rw [hcJ]; positivity
  refine ⟨768 * g.a ^ 2 * g.C ^ 4 + 24 * g.a ^ 2 * g.C * cJ + cJ, by positivity, ?_⟩
  rintro R hR K ⟨hK, hc, hi⟩ h0
  have hR0 : 0 < R := by linarith
  have hf : ContDiff ℝ ∞ (TubePoinc.av g.a e K) := TubePoinc.av_contDiff g.a e hK hc
  obtain ⟨iJ, hJ⟩ := TubePoinc.av_deriv_le g hR he hK hc hi h0
  rw [← hcJ] at hJ
  have hA : 0 ≤ ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := integral_nonneg fun z => by positivity
  have hz : ∀ r, |r| ≤ R / 2 → TubePoinc.av g.a e K r = 0 := fun r hr =>
    TubePoinc.av_zero (by linarith) he h0 hr
  obtain ⟨ρ, hρ0, hρ⟩ := TubePoinc.exists_zero_radius hc
  have hq0 : ∀ t ≤ Real.log (R / 2), TubePoinc.av g.a e K (Real.exp t) = 0 := by
    intro t ht
    refine hz _ ?_
    rw [abs_of_pos (Real.exp_pos t)]
    exact (Real.le_log_iff_exp_le (by positivity)).1 ht
  refine ⟨fun t => TubePoinc.av g.a e K (Real.exp t), hf.comp Real.contDiff_exp, ?_, hq0, ?_, ?_⟩
  · refine HasCompactSupport.intro (isCompact_Icc (a := Real.log (R / 2)) (b := Real.log ρ))
      fun t ht => ?_
    rcases le_total t (Real.log (R / 2)) with h | h
    · exact hq0 t h
    · have h5 : Real.log ρ < t := by
        by_contra h6
        exact ht ⟨h, not_lt.1 h6⟩
      refine TubePoinc.av_zero_large g.a he hρ ?_
      rw [abs_of_pos (Real.exp_pos t)]
      exact (Real.log_lt_iff_lt_exp hρ0).1 h5
  · have e1 : ∀ z : E6,
        g.Ψ z ^ 2 * (K z - rad (fun t => TubePoinc.av g.a e K (Real.exp t)) z) ^ 2 / ‖z‖
        = g.Ψ z ^ 2 * (K z - TubePoinc.av g.a e K ‖z‖) ^ 2 * (max ‖z‖ (R / 2))⁻¹ := by
      intro z
      rcases le_total ‖z‖ (R / 2) with h | h
      · have e2 : K z = 0 := h0 z (by linarith)
        have e3 : TubePoinc.av g.a e K ‖z‖ = 0 := hz _ (by rwa [abs_of_nonneg (norm_nonneg _)])
        rw [e2, e3]
        rcases (norm_nonneg z).eq_or_lt with h5 | h5
        · rw [← h5]; simp
        · rw [rad, Real.exp_log h5, e3]; simp
      · have h5 : 0 < ‖z‖ := by linarith
        rw [rad, Real.exp_log h5, max_eq_left h, div_eq_mul_inv]
    simp only [e1]
    refine (TubePoinc.tube_int_le g hR he hK hc hi h0).trans ?_
    calc 3 * (4 * g.C ^ 2 / R * (64 * g.a ^ 2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2)
          + 2 * g.a ^ 2 * (∫ r in Ioi 0, deriv (TubePoinc.av g.a e K) r ^ 2) * (g.C * (4 / R)))
        ≤ 3 * (4 * g.C ^ 2 / R * (64 * g.a ^ 2 * g.C ^ 2 * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2)
          + 2 * g.a ^ 2 * (cJ * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) * (g.C * (4 / R))) := by gcongr
      _ = (768 * g.a ^ 2 * g.C ^ 4 + 24 * g.a ^ 2 * g.C * cJ) / R
            * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right
          (div_le_div_of_nonneg_right (by linarith) hR0.le) hA
  · rw [TubePoinc.exp_subst (hf.differentiable (by simp))]
    refine hJ.trans (mul_le_mul_of_nonneg_right ?_ hA)
    have : 0 ≤ 768 * g.a ^ 2 * g.C ^ 4 + 24 * g.a ^ 2 * g.C * cJ := by positivity
    linarith

end Efimov

end


section

/-! The spectral gap above the radial channel, obtained by comparing the ground-state
representations with respect to `Ψ` and `Φ`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace Gap

/-- The square of the Euler derivative of `κ₁ = P k / F` in terms of the one of `k`. -/
theorem alg_euler {P F k k₁ Dk Dk₁ DP DF C ι : ℝ} (hP0 : 0 < P) (hF0 : 0 < F)
    (hkk : F * k₁ = P * k) (hD : DF * k₁ + F * Dk₁ = DP * k + P * Dk)
    (h3 : |DP + 2 * P| ≤ ι * (C * P)) (h4 : |DF + 2 * F| ≤ ι * (C * F)) :
    P ^ 2 * Dk ^ 2 - ι * (4 * C * P ^ 2 * (|Dk| * |k|)) ≤ F ^ 2 * Dk₁ ^ 2 := by
  have e1 : F * Dk₁ = P * Dk + ((DP + 2 * P) * k - (DF + 2 * F) * k₁) := by linear_combination hD + 2 * hkk
  have e2 : F * |k₁| = P * |k| := by
    calc F * |k₁| = |F * k₁| := by rw [abs_mul, abs_of_pos hF0]
      _ = P * |k| := by rw [hkk, abs_mul, abs_of_pos hP0]
  set E : ℝ := (DP + 2 * P) * k - (DF + 2 * F) * k₁ with hE
  have hEb : |E| ≤ 2 * ι * C * P * |k| := by
    calc |E| ≤ |(DP + 2 * P) * k| + |(DF + 2 * F) * k₁| := abs_sub _ _
      _ = |DP + 2 * P| * |k| + |DF + 2 * F| * |k₁| := by rw [abs_mul, abs_mul]
      _ ≤ ι * (C * P) * |k| + ι * (C * F) * |k₁| :=
          add_le_add (mul_le_mul_of_nonneg_right h3 (abs_nonneg _))
            (mul_le_mul_of_nonneg_right h4 (abs_nonneg _))
      _ = ι * C * P * |k| + ι * C * (F * |k₁|) := by ring
      _ = 2 * ι * C * P * |k| := by rw [e2]; ring
  have h5 : -(P * |Dk| * |E|) ≤ P * Dk * E := by
    have : |P * Dk * E| = P * |Dk| * |E| := by rw [abs_mul, abs_mul, abs_of_pos hP0]
    rw [← this]; exact neg_abs_le _
  have h6 : P * |Dk| * |E| ≤ P * |Dk| * (2 * ι * C * P * |k|) :=
    mul_le_mul_of_nonneg_left hEb (by positivity)
  have e3 : F ^ 2 * Dk₁ ^ 2 = P ^ 2 * Dk ^ 2 + 2 * (P * Dk * E) + E ^ 2 := by
    rw [← mul_pow, e1]; ring
  rw [e3]
  nlinarith [sq_nonneg E]

/-- Weighted arithmetic-geometric mean inequality at distance `ρ ≥ R / 2`. -/
theorem alg_amgm {ρ x y R : ℝ} (hρ : 0 < ρ) (hR : 0 < R) (hRρ : R / 2 ≤ ρ) :
    |x| * |y| / ρ ≤ x ^ 2 / ρ + 1 / (2 * R) * y ^ 2 := by
  have h1 : |x| * |y| ≤ x ^ 2 + ρ / (2 * R) * y ^ 2 := by
    have h2 : 1 / 4 ≤ ρ / (2 * R) := by
      rw [div_le_div_iff₀ (by norm_num) (by positivity)]; linarith
    have h3 : 1 / 4 * y ^ 2 ≤ ρ / (2 * R) * y ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg y)
    have h4 : |x| * |y| ≤ x ^ 2 + 1 / 4 * y ^ 2 := by
      nlinarith [sq_nonneg (|x| - |y| / 2), sq_abs x, sq_abs y]
    linarith
  calc |x| * |y| / ρ ≤ (x ^ 2 + ρ / (2 * R) * y ^ 2) / ρ := by gcongr
    _ = x ^ 2 / ρ + 1 / (2 * R) * y ^ 2 := by field_simp

/-- The pointwise inequality behind the gap estimate, as an inequality between real numbers. -/
theorem alg {ρ P F k k₁ DK Dk Dk₁ nK nk nk₁ hP hF DP DF qd C R s ι : ℝ}
    (hρ : 1 ≤ ρ) (hR : 0 < R) (hRρ : R / 2 ≤ ρ) (hP0 : 0 < P) (hF0 : 0 < F) (hC : 1 ≤ C) (hι : 0 ≤ ι)
    (hnK : 0 ≤ nK)
    (hkk : F * k₁ = P * k) (hD : DF * k₁ + F * Dk₁ = DP * k + P * Dk)
    (hCS : Dk₁ ^ 2 ≤ nk₁ ^ 2 * ρ ^ 2) (hpar : nk ^ 2 * ρ ^ 2 - Dk ^ 2 = nK ^ 2 * ρ ^ 2 - DK ^ 2)
    (hDk : Dk = DK - qd) (hDK : |DK| ≤ nK * ρ)
    (h1 : |hP + s ^ 2 / ρ ^ 2 * P| ≤ ι * (C / ρ ^ 2 * P))
    (h2 : |hF - 3 / ρ ^ 2 * F| ≤ ι * (C / ρ * F))
    (h3 : |DP + 2 * P| ≤ ι * (C * P)) (h4 : |DF + 2 * F| ≤ ι * (C * F)) :
    (3 + s ^ 2) * (P ^ 2 * k ^ 2 / ρ ^ 2) ≤
      (F ^ 2 * nk₁ ^ 2 + hF * F * k₁ ^ 2) - (P ^ 2 * nk ^ 2 + hP * P * k ^ 2) + P ^ 2 * nK ^ 2
        + ι * (10 * C * (P ^ 2 * k ^ 2 / ρ)
            + 2 * C / R * (P ^ 2 * nK ^ 2 + P ^ 2 * qd ^ 2 / ρ ^ 2)) := by
  have hρ0 : 0 < ρ := by linarith
  -- the radial derivative part
  have a1 := alg_euler hP0 hF0 hkk hD h3 h4
  have a2 : (P ^ 2 * Dk ^ 2 - ι * (4 * C * P ^ 2 * (|Dk| * |k|))) / ρ ^ 2 ≤ F ^ 2 * nk₁ ^ 2 := by
    rw [div_le_iff₀ (by positivity)]
    calc _ ≤ F ^ 2 * Dk₁ ^ 2 := a1
      _ ≤ F ^ 2 * (nk₁ ^ 2 * ρ ^ 2) := mul_le_mul_of_nonneg_left hCS (by positivity)
      _ = F ^ 2 * nk₁ ^ 2 * ρ ^ 2 := by ring
  have a3 : nk ^ 2 ≤ nK ^ 2 + Dk ^ 2 / ρ ^ 2 := by
    have : nk ^ 2 = nK ^ 2 + (Dk ^ 2 - DK ^ 2) / ρ ^ 2 := by
      field_simp; linarith
    rw [this]
    have : (Dk ^ 2 - DK ^ 2) / ρ ^ 2 ≤ Dk ^ 2 / ρ ^ 2 := by
      gcongr; linarith [sq_nonneg DK]
    linarith
  have a4 : P ^ 2 * nk ^ 2 ≤ P ^ 2 * nK ^ 2 + P ^ 2 * Dk ^ 2 / ρ ^ 2 := by
    calc P ^ 2 * nk ^ 2 ≤ P ^ 2 * (nK ^ 2 + Dk ^ 2 / ρ ^ 2) :=
          mul_le_mul_of_nonneg_left a3 (by positivity)
      _ = _ := by ring
  -- the cross term
  have a5 : |Dk| * |k| / ρ ^ 2 ≤ 2 * (k ^ 2 / ρ) + 1 / (2 * R) * (nK ^ 2 + qd ^ 2 / ρ ^ 2) := by
    have b1 : |Dk| ≤ nK * ρ + |qd| := by
      rw [hDk]; exact (abs_sub _ _).trans (by linarith)
    have b2 : |Dk| * |k| / ρ ^ 2 ≤ |k| * |nK| / ρ + |k| * |qd / ρ| / ρ := by
      have : |k| * |nK| / ρ + |k| * |qd / ρ| / ρ = (nK * ρ + |qd|) * |k| / ρ ^ 2 := by
        rw [abs_div, abs_of_pos hρ0, abs_of_nonneg hnK]; field_simp
      rw [this]; gcongr
    have b3 := alg_amgm (x := k) (y := nK) hρ0 hR hRρ
    have b4 := alg_amgm (x := k) (y := qd / ρ) hρ0 hR hRρ
    rw [div_pow] at b4
    linarith
  have a6 : ι * (4 * C * P ^ 2 * (|Dk| * |k|)) / ρ ^ 2 ≤
      ι * (8 * C * (P ^ 2 * k ^ 2 / ρ) + 2 * C / R * (P ^ 2 * nK ^ 2 + P ^ 2 * qd ^ 2 / ρ ^ 2)) := by
    calc ι * (4 * C * P ^ 2 * (|Dk| * |k|)) / ρ ^ 2
        = ι * (4 * C * P ^ 2) * (|Dk| * |k| / ρ ^ 2) := by ring
      _ ≤ ι * (4 * C * P ^ 2) * (2 * (k ^ 2 / ρ) + 1 / (2 * R) * (nK ^ 2 + qd ^ 2 / ρ ^ 2)) :=
          mul_le_mul_of_nonneg_left a5 (by positivity)
      _ = _ := by field_simp; ring
  -- the potential terms
  have a7 : 3 / ρ ^ 2 * (P ^ 2 * k ^ 2) - ι * (C * (P ^ 2 * k ^ 2 / ρ)) ≤ hF * F * k₁ ^ 2 := by
    have c1 := (abs_le.1 h2).1
    have c2 : (3 / ρ ^ 2 * F - ι * (C / ρ * F)) * (F * k₁ ^ 2) ≤ hF * (F * k₁ ^ 2) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    have c3 : (3 / ρ ^ 2 * F - ι * (C / ρ * F)) * (F * k₁ ^ 2)
        = 3 / ρ ^ 2 * (F * k₁) ^ 2 - ι * (C * ((F * k₁) ^ 2 / ρ)) := by ring
    rw [c3, hkk, mul_pow] at c2
    linarith
  have a8 : hP * P * k ^ 2 ≤ -(s ^ 2 / ρ ^ 2 * (P ^ 2 * k ^ 2)) + ι * (C * (P ^ 2 * k ^ 2 / ρ)) := by
    have c1 := (abs_le.1 h1).2
    have c2 : hP * (P * k ^ 2) ≤ (-(s ^ 2 / ρ ^ 2 * P) + ι * (C / ρ ^ 2 * P)) * (P * k ^ 2) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    have c3 : C / ρ ^ 2 ≤ C / ρ := by
      apply div_le_div_of_nonneg_left (by linarith) hρ0
      nlinarith
    have c4 : ι * (C / ρ ^ 2 * P) * (P * k ^ 2) ≤ ι * (C / ρ * P) * (P * k ^ 2) := by gcongr
    calc hP * P * k ^ 2 = hP * (P * k ^ 2) := by ring
      _ ≤ -(s ^ 2 / ρ ^ 2 * P) * (P * k ^ 2) + ι * (C / ρ ^ 2 * P) * (P * k ^ 2) := by linarith
      _ ≤ -(s ^ 2 / ρ ^ 2 * P) * (P * k ^ 2) + ι * (C / ρ * P) * (P * k ^ 2) := by linarith
      _ = _ := by ring
  rw [sub_div] at a2
  have e : (3 + s ^ 2) * (P ^ 2 * k ^ 2 / ρ ^ 2)
      = 3 / ρ ^ 2 * (P ^ 2 * k ^ 2) + s ^ 2 / ρ ^ 2 * (P ^ 2 * k ^ 2) := by ring
  rw [e]
  have e2 : ι * (10 * C * (P ^ 2 * k ^ 2 / ρ)
            + 2 * C / R * (P ^ 2 * nK ^ 2 + P ^ 2 * qd ^ 2 / ρ ^ 2))
      = ι * (8 * C * (P ^ 2 * k ^ 2 / ρ) + 2 * C / R * (P ^ 2 * nK ^ 2 + P ^ 2 * qd ^ 2 / ρ ^ 2))
        + 2 * (ι * (C * (P ^ 2 * k ^ 2 / ρ))) := by ring
  rw [e2]
  linarith

/-- Integrability of continuous compactly supported functions divided by powers of the norm. -/
theorem integrable_div {f : E6 → ℝ} (hf : Continuous f) (hc : HasCompactSupport f) {r : ℝ}
    (hr : 0 < r) (h0 : ∀ z, ‖z‖ ≤ r → f z = 0) (n : ℕ) : Integrable fun z => f z / ‖z‖ ^ n := by
  have e : (fun z => f z / ‖z‖ ^ n) = fun z => f z * ((max ‖z‖ r) ^ n)⁻¹ := by
    ext z
    rcases le_total ‖z‖ r with h | h
    · simp [h0 z h]
    · rw [max_eq_left h, div_eq_mul_inv]
  rw [e]
  have hcont : Continuous fun z : E6 => ((max ‖z‖ r) ^ n)⁻¹ := by
    refine Continuous.inv₀ (by fun_prop) fun z => ?_
    have : 0 < max ‖z‖ r := lt_max_of_lt_right hr
    positivity
  exact (hf.mul hcont).integrable_of_hasCompactSupport hc.mul_right

section general

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem fderiv_sub_apply {f g : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (w : E) :
    fderiv ℝ (fun z => f z - g z) x w = fderiv ℝ f x w - fderiv ℝ g x w := by
  have h : fderiv ℝ (fun z => f z - g z) x = fderiv ℝ f x - fderiv ℝ g x :=
    (hf.hasFDerivAt.sub hg.hasFDerivAt).fderiv
  rw [h]; rfl

theorem fderiv_mul_apply {f g : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (w : E) :
    fderiv ℝ (fun z => f z * g z) x w = f x * fderiv ℝ g x w + g x * fderiv ℝ f x w := by
  have h : fderiv ℝ (fun z => f z * g z) x = f x • fderiv ℝ g x + g x • fderiv ℝ f x :=
    (hf.hasFDerivAt.mul hg.hasFDerivAt).fderiv
  rw [h]; simp

theorem diff_quot {f g h : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (hh : DifferentiableAt ℝ h x) (h0 : h x ≠ 0) :
    DifferentiableAt ℝ (fun z => f z * g z / h z) x := by
  simp only [div_eq_mul_inv]
  exact (hf.mul hg).mul (hh.inv h0)

variable [CompleteSpace E]

/-- Cauchy-Schwarz for the Euler derivative. -/
theorem euler_abs_le (f : E → ℝ) (z : E) : |fderiv ℝ f z z| ≤ ‖∇ f z‖ * ‖z‖ := by
  rw [← inner_gradient_left]
  exact abs_real_inner_le_norm _ _

theorem euler_sq_le (f : E → ℝ) (z : E) :
    (fderiv ℝ f z z) ^ 2 ≤ ‖∇ f z‖ ^ 2 * ‖z‖ ^ 2 := by
  rw [← mul_pow, ← sq_abs (fderiv ℝ f z z)]
  exact pow_le_pow_left₀ (abs_nonneg _) (euler_abs_le f z) 2

/-- Subtracting a function whose gradient is radial. -/
theorem tang_sub {K r : E → ℝ} {z : E} {c : ℝ} (hK : DifferentiableAt ℝ K z)
    (hr : DifferentiableAt ℝ r z) (hg : ∀ w, fderiv ℝ r z w = c * ⟪z, w⟫_ℝ) :
    ‖∇ (fun w => K w - r w) z‖ ^ 2 * ‖z‖ ^ 2 - (fderiv ℝ (fun w => K w - r w) z z) ^ 2
      = ‖∇ K z‖ ^ 2 * ‖z‖ ^ 2 - (fderiv ℝ K z z) ^ 2 := by
  have h2 : ∇ (fun w => K w - r w) z = ∇ K z - c • z := by
    refine ext_inner_right ℝ fun w => ?_
    rw [inner_gradient_left, fderiv_sub_apply hK hr, inner_sub_left, inner_gradient_left,
      real_inner_smul_left, hg]
  rw [fderiv_sub_apply hK hr, hg, h2, norm_sub_sq_real, real_inner_smul_right,
    inner_gradient_left, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, real_inner_self_eq_norm_sq]
  ring

end general

theorem rad_differentiableAt {q : ℝ → ℝ} {z : E6} (hz : z ≠ 0) (hq : Differentiable ℝ q) :
    DifferentiableAt ℝ (rad q) z :=
  (RadGen.hasFDerivAt_rad hz (hq (Real.log ‖z‖))).differentiableAt

theorem euler_rad {q : ℝ → ℝ} {z : E6} (hz : z ≠ 0) (hq : Differentiable ℝ q) :
    fderiv ℝ (rad q) z z = rad (deriv q) z := by
  have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
  rw [fderiv_rad hz (hq _), real_inner_self_eq_norm_sq, rad]
  field_simp

/-- The pointwise inequality behind the gap estimate, far out. -/
theorem pointwise {V : Space → ℝ} {s : ℝ} (g : Geom V s) {K : E6 → ℝ} (hK : Differentiable ℝ K)
    {q : ℝ → ℝ} (hq : Differentiable ℝ q) {R : ℝ} (hR : 4 * g.R₀ ≤ R) {z : E6} (hz : R / 2 ≤ ‖z‖) :
    (3 + s ^ 2) * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2) ≤
      (g.Φ z ^ 2 * ‖∇ (fun w => g.Ψ w * (K w - rad q w) / g.Φ w) z‖ ^ 2
          + Hop V g.Φ z * g.Φ z * (g.Ψ z * (K z - rad q z) / g.Φ z) ^ 2)
        - (g.Ψ z ^ 2 * ‖∇ (fun w => K w - rad q w) z‖ ^ 2
          + Hop V g.Ψ z * g.Ψ z * (K z - rad q z) ^ 2)
        + g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2
        + (tube g.a).indicator (fun z => 10 * g.C * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖)
            + 2 * g.C / R * (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2
              + g.Ψ z ^ 2 * rad (deriv q) z ^ 2 / ‖z‖ ^ 2)) z := by
  have hR0 := g.R₀_ge
  have hz1 : g.R₀ ≤ ‖z‖ := by linarith
  have hz2 : 1 ≤ ‖z‖ := by linarith
  have hz0 : z ≠ 0 := norm_pos_iff.1 (by linarith)
  have hP := g.posΨ z
  have hF := g.posΦ z
  have dP : DifferentiableAt ℝ g.Ψ z := g.smoothΨ.differentiable (by norm_num) z
  have dF : DifferentiableAt ℝ g.Φ z := g.smoothΦ.differentiable (by norm_num) z
  have dr : DifferentiableAt ℝ (rad q) z := rad_differentiableAt hz0 hq
  have dk : DifferentiableAt ℝ (fun w => K w - rad q w) z := (hK z).fun_sub dr
  have dk₁ : DifferentiableAt ℝ (fun w => g.Ψ w * (K w - rad q w) / g.Φ w) z :=
    diff_quot dP dk dF hF.ne'
  have hprod : (fun w => g.Φ w * (g.Ψ w * (K w - rad q w) / g.Φ w))
      = fun w => g.Ψ w * (K w - rad q w) := by
    ext w; rw [mul_div_cancel₀ _ (g.posΦ w).ne']
  have hD : fderiv ℝ g.Φ z z * (g.Ψ z * (K z - rad q z) / g.Φ z)
      + g.Φ z * fderiv ℝ (fun w => g.Ψ w * (K w - rad q w) / g.Φ w) z z
      = fderiv ℝ g.Ψ z z * (K z - rad q z) + g.Ψ z * fderiv ℝ (fun w => K w - rad q w) z z := by
    have e1 := fderiv_mul_apply dF dk₁ z
    have e2 := fderiv_mul_apply dP dk z
    rw [hprod, e2] at e1
    linarith
  have hs1 : fderiv ℝ (fun w => K w - rad q w) z z = fderiv ℝ K z z - rad (deriv q) z := by
    rw [fderiv_sub_apply (hK z) dr, euler_rad hz0 hq]
  have hs2 := tang_sub (hK z) dr (fderiv_rad hz0 (hq _))
  have ind : ∀ f : E6 → ℝ, (tube g.a).indicator f z = (tube g.a).indicator 1 z * f z := by
    intro f
    by_cases h : z ∈ tube g.a <;> simp [h]
  have hι : 0 ≤ (tube g.a).indicator (1 : E6 → ℝ) z :=
    indicator_nonneg (fun _ _ => zero_le_one) z
  have h1 := g.hopΨ z hz1
  have h2 := g.hopΦ z hz1
  have h3 := g.eulerΨ z hz1
  have h4 := g.eulerΦ z hz1
  rw [ind] at h1 h2 h3 h4
  rw [ind]
  exact alg hz2 (by linarith) hz hP hF g.C_ge hι (norm_nonneg _)
    (mul_div_cancel₀ _ hF.ne') hD (euler_sq_le _ z) hs2 hs1 (euler_abs_le K z) h1 h2 h3 h4

theorem rad_exp {p : ℝ → ℝ} (h0 : p 0 = 0) (P : ℝ) (z : E6) :
    rad (fun t => p t ^ 2 * Real.exp (-(2 * t))) z * P ^ 2 = P ^ 2 * rad p z ^ 2 / ‖z‖ ^ 2 := by
  rcases eq_or_ne z 0 with rfl | hz
  · simp [rad, h0]
  · have hn : 0 < ‖z‖ := norm_pos_iff.2 hz
    have : Real.exp (-(2 * Real.log ‖z‖)) = (‖z‖ ^ 2)⁻¹ := by
      rw [Real.exp_neg, two_mul, Real.exp_add, Real.exp_log hn, sq]
    simp only [rad, this]; ring

theorem exp_aux (p : ℝ → ℝ) (t : ℝ) :
    p t ^ 2 * Real.exp (-(2 * t)) * Real.exp t = p t ^ 2 * Real.exp (-t) := by
  rw [mul_assoc, ← Real.exp_add]; congr 2; ring

theorem exp_aux2 (p : ℝ → ℝ) (t : ℝ) :
    p t ^ 2 * Real.exp (-(2 * t)) * Real.exp (2 * t) = p t ^ 2 := by
  rw [mul_assoc, ← Real.exp_add]; simp

theorem compact_sq_mul {p w : ℝ → ℝ} (hc : HasCompactSupport p) :
    HasCompactSupport fun t => p t ^ 2 * w t := by
  refine hc.mono fun t ht => ?_
  simp only [Function.mem_support] at ht ⊢
  contrapose! ht; simp [ht]

/-- The weighted square of a radial function over the tubes. -/
theorem tube_rad {V : Space → ℝ} {s : ℝ} (g : Geom V s) {p : ℝ → ℝ} (hp : Continuous p)
    (hc : HasCompactSupport p) (h0 : ∀ t ≤ Real.log g.R₀, p t = 0) :
    IntegrableOn (fun z => g.Ψ z ^ 2 * rad p z ^ 2 / ‖z‖ ^ 2) (tube g.a) ∧
    ∫ z in tube g.a, g.Ψ z ^ 2 * rad p z ^ 2 / ‖z‖ ^ 2
      ≤ g.C * ∫ t, p t ^ 2 * Real.exp (-t) := by
  have hG : Continuous fun t => p t ^ 2 * Real.exp (-(2 * t)) := by fun_prop
  have hi : Integrable fun t => p t ^ 2 * Real.exp (-(2 * t)) * Real.exp t := by
    simp only [exp_aux]
    exact (by fun_prop : Continuous fun t => p t ^ 2 * Real.exp (-t)).integrable_of_hasCompactSupport
      (compact_sq_mul hc)
  have h := g.tube_log hG (fun t => by positivity) (fun t ht => by simp [h0 t ht]) hi
  simpa only [rad_exp (h0 0 g.log_nonneg), exp_aux] using h

/-- The weighted square of a radial function over the whole space, from below. -/
theorem full_rad {V : Space → ℝ} {s : ℝ} (g : Geom V s) {p : ℝ → ℝ} (hp : Continuous p)
    (hc : HasCompactSupport p) (h0 : ∀ t ≤ Real.log g.R₀, p t = 0) :
    Integrable (fun z => g.Ψ z ^ 2 * rad p z ^ 2 / ‖z‖ ^ 2) ∧
    g.v * (∫ t, p t ^ 2) - g.C * (∫ t, p t ^ 2 * Real.exp (-t))
      ≤ ∫ z, g.Ψ z ^ 2 * rad p z ^ 2 / ‖z‖ ^ 2 := by
  have hG : Continuous fun t => p t ^ 2 * Real.exp (-(2 * t)) := by fun_prop
  have hi : Integrable fun t => p t ^ 2 * Real.exp (-(2 * t)) * Real.exp (2 * t) := by
    simp only [exp_aux2]
    refine (by fun_prop : Continuous fun t => p t ^ 2).integrable_of_hasCompactSupport ?_
    simpa using compact_sq_mul (w := fun _ => 1) hc
  have h := g.radial_log hG (fun t ht => by simp [h0 t ht]) hi
  have habs : ∀ t, |p t ^ 2 * Real.exp (-(2 * t))| = p t ^ 2 * Real.exp (-(2 * t)) := fun t =>
    abs_of_nonneg (by positivity)
  simp only [rad_exp (h0 0 g.log_nonneg), exp_aux2, habs, exp_aux] at h
  refine ⟨h.1, ?_⟩
  have := (abs_le.1 h.2).1
  linarith

/-- A function supported in `t ≥ log (R / 2)` gains a factor `2 / R` from the weight `e^{-t}`. -/
theorem exp_gain {p : ℝ → ℝ} (hp : Continuous p) (hc : HasCompactSupport p) {R : ℝ} (hR : 0 < R)
    (h0 : ∀ t ≤ Real.log (R / 2), p t = 0) :
    ∫ t, p t ^ 2 * Real.exp (-t) ≤ 2 / R * ∫ t, p t ^ 2 := by
  have i1 : Integrable fun t => p t ^ 2 * Real.exp (-t) :=
    (by fun_prop : Continuous fun t => p t ^ 2 * Real.exp (-t)).integrable_of_hasCompactSupport
      (compact_sq_mul hc)
  have i2 : Integrable fun t => p t ^ 2 := by
    refine (by fun_prop : Continuous fun t => p t ^ 2).integrable_of_hasCompactSupport ?_
    simpa using compact_sq_mul (w := fun _ => 1) hc
  rw [← integral_const_mul]
  refine integral_mono i1 (i2.const_mul _) fun t => ?_
  simp only
  rcases le_or_gt t (Real.log (R / 2)) with h | h
  · simp [h0 t h]
  · have h1 : Real.exp (-t) ≤ 2 / R := by
      calc Real.exp (-t) ≤ Real.exp (-Real.log (R / 2)) := Real.exp_le_exp.2 (by linarith)
        _ = 2 / R := by rw [Real.exp_neg, Real.exp_log (by positivity), inv_div]
    rw [mul_comm (2 / R)]
    exact mul_le_mul_of_nonneg_left h1 (sq_nonneg _)

theorem rad_zero {q : ℝ → ℝ} {r : ℝ} (hr : 1 ≤ r) (h0 : ∀ t ≤ Real.log r, q t = 0) {z : E6}
    (hz : ‖z‖ ≤ r) : rad q z = 0 := by
  apply h0
  rcases eq_or_ne z 0 with rfl | hne
  · simpa using Real.log_nonneg hr
  · exact Real.log_le_log (norm_pos_iff.2 hne) hz

theorem rad_smooth {q : ℝ → ℝ} (hq : ContDiff ℝ ∞ q) {r : ℝ} (hr : 1 ≤ r)
    (h0 : ∀ t ≤ Real.log r, q t = 0) : ContDiff ℝ ∞ (rad q) :=
  rad_contDiff (n := ⊤) hq (Real.log_nonneg hr) h0

theorem rad_cpt {q : ℝ → ℝ} (hc : HasCompactSupport q) : HasCompactSupport (rad q) := by
  obtain ⟨T, hT⟩ := hc.isCompact.bddAbove
  refine rad_compact (T := T + 1) fun t ht => ?_
  by_contra h
  have := hT (subset_tsupport q h)
  linarith

theorem grad_zero {f : E6 → ℝ} {r : ℝ} (h : ∀ z, ‖z‖ ≤ r → f z = 0) {z : E6} (hz : ‖z‖ < r) :
    ‖∇ f z‖ = 0 := by
  have hU : Metric.ball (0 : E6) r ∈ 𝓝 z := Metric.isOpen_ball.mem_nhds (by simpa using hz)
  have he : f =ᶠ[𝓝 z] fun _ => 0 := by
    filter_upwards [hU] with w hw
    exact h w (by simpa using (Metric.mem_ball.1 hw).le)
  rw [norm_grad, he.fderiv_eq]; simp

theorem compact_of_zero {F : Type*} [Zero F] {f : E6 → ℝ} {k : E6 → F} (hk : HasCompactSupport k)
    (h : ∀ z, k z = 0 → f z = 0) : HasCompactSupport f := by
  refine hk.mono fun z hz => ?_
  simp only [Function.mem_support] at hz ⊢
  exact fun h' => hz (h z h')

theorem int_grad {Θ k : E6 → ℝ} (hΘ : Continuous Θ) (hk : ContDiff ℝ 1 k)
    (hkc : HasCompactSupport k) : Integrable fun z => Θ z ^ 2 * ‖∇ k z‖ ^ 2 := by
  have h1 : Continuous fun z => ‖∇ k z‖ := (grad_continuous hk).norm
  have h2 : Continuous fun z => Θ z ^ 2 * ‖∇ k z‖ ^ 2 := by fun_prop
  exact h2.integrable_of_hasCompactSupport
    (compact_of_zero (grad_compact hkc) fun z hz => by simp [hz])

theorem int_pot {V : Space → ℝ} (hV : Continuous V) {Θ k : E6 → ℝ} (hΘ : ContDiff ℝ 2 Θ)
    (hk : Continuous k) (hkc : HasCompactSupport k) :
    Integrable fun z => Hop V Θ z * Θ z * k z ^ 2 := by
  have h1 : Continuous (Hop V Θ) := Hop_continuous hV hΘ
  have h2 : Continuous Θ := hΘ.continuous
  have h3 : Continuous fun z => Hop V Θ z * Θ z * k z ^ 2 := by fun_prop
  exact h3.integrable_of_hasCompactSupport (compact_of_zero hkc fun z hz => by simp [hz])

/-- Integrated form of the pointwise inequality, for abstract integrands. -/
theorem integrate {A B D E W : E6 → ℝ} {c : ℝ} {T : Set E6} (hT : MeasurableSet T)
    (hA : Integrable A) (hB : Integrable B) (hD : Integrable D) (hE : Integrable E)
    (hW : IntegrableOn W T) (hBD : ∫ z, B z = ∫ z, D z)
    (key : ∀ z, c * A z ≤ B z - D z + E z + T.indicator W z) :
    c * ∫ z, A z ≤ (∫ z, E z) + ∫ z in T, W z := by
  have hW' := (integrable_indicator_iff hT).2 hW
  have h := integral_mono (hA.const_mul c) (((hB.sub hD).add hE).add hW') key
  have e1 : ∫ z, (((B - D) + E) + T.indicator W) z
      = (∫ z, B z) - (∫ z, D z) + (∫ z, E z) + ∫ z in T, W z := by
    rw [integral_add' ((hB.sub hD).add hE) hW', integral_add' (hB.sub hD) hE,
      integral_sub' hB hD, integral_indicator hT]
  rw [integral_const_mul, e1, hBD] at h
  linarith

/-- The comparison of the two ground state representations. -/
theorem energies {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) {κ : E6 → ℝ}
    (hκ : ContDiff ℝ ∞ κ) (hκc : HasCompactSupport κ) :
    Integrable (fun z => g.Φ z ^ 2 * ‖∇ (fun w => g.Ψ w * κ w / g.Φ w) z‖ ^ 2
          + Hop V g.Φ z * g.Φ z * (g.Ψ z * κ z / g.Φ z) ^ 2) ∧
    Integrable (fun z => g.Ψ z ^ 2 * ‖∇ κ z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * κ z ^ 2) ∧
    ∫ z, (g.Φ z ^ 2 * ‖∇ (fun w => g.Ψ w * κ w / g.Φ w) z‖ ^ 2
          + Hop V g.Φ z * g.Φ z * (g.Ψ z * κ z / g.Φ z) ^ 2)
      = ∫ z, (g.Ψ z ^ 2 * ‖∇ κ z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * κ z ^ 2) := by
  have hΨ2 : ContDiff ℝ 2 g.Ψ := g.smoothΨ.of_le (by simp)
  have hΦ2 : ContDiff ℝ 2 g.Φ := g.smoothΦ.of_le (by simp)
  have hκ' : ContDiff ℝ 1 κ := hκ.of_le (by simp)
  obtain ⟨κ₁, hκ₁def⟩ : ∃ κ₁ : E6 → ℝ, κ₁ = fun w => g.Ψ w * κ w / g.Φ w := ⟨_, rfl⟩
  have hκ₁ : ContDiff ℝ ∞ κ₁ := by
    rw [hκ₁def]; exact (g.smoothΨ.mul hκ).div g.smoothΦ fun z => (g.posΦ z).ne'
  have hκ₁' : ContDiff ℝ 1 κ₁ := hκ₁.of_le (by simp)
  have hκ₁c : HasCompactSupport κ₁ :=
    compact_of_zero hκc fun z hz => by rw [hκ₁def]; simp [hz]
  have hprod : (fun z => g.Φ z * κ₁ z) = fun z => g.Ψ z * κ z := by
    ext w; rw [hκ₁def]; simp only; rw [mul_div_cancel₀ _ (g.posΦ w).ne']
  have e : ∀ z, g.Ψ z * κ z / g.Φ z = κ₁ z := fun z => by rw [hκ₁def]
  simp only [e]
  refine ⟨(int_grad hΦ2.continuous hκ₁' hκ₁c).add (int_pot hV hΦ2 hκ₁'.continuous hκ₁c),
    (int_grad hΨ2.continuous hκ' hκc).add (int_pot hV hΨ2 hκ'.continuous hκc), ?_⟩
  rw [← en6_ground hV hΦ2 hκ₁' hκ₁c, ← en6_ground hV hΨ2 hκ' hκc, hprod]

theorem deriv_zero {q : ℝ → ℝ} {t₁ t₂ : ℝ} (h : t₁ < t₂) (hq0 : ∀ t ≤ t₂, q t = 0) :
    ∀ t ≤ t₁, deriv q t = 0 := fun t ht => by
  have : q =ᶠ[𝓝 t] fun _ => 0 := by
    filter_upwards [Iio_mem_nhds (lt_of_le_of_lt ht h)] with x hx
    exact hq0 x (le_of_lt hx)
  rw [this.deriv_eq]; simp

/-- Integrability of the weighted squares of a function vanishing near the origin. -/
theorem int_sq {Θ k : E6 → ℝ} (hΘ : Continuous Θ) (hk : Continuous k) (hkc : HasCompactSupport k)
    {r : ℝ} (hr : 0 < r) (h0 : ∀ z, ‖z‖ ≤ r → k z = 0) :
    Integrable (fun z => Θ z ^ 2 * k z ^ 2 / ‖z‖ ^ 2) ∧
    Integrable (fun z => Θ z ^ 2 * k z ^ 2 / ‖z‖) := by
  have h1 : Continuous fun z => Θ z ^ 2 * k z ^ 2 := by fun_prop
  have h2 : HasCompactSupport fun z => Θ z ^ 2 * k z ^ 2 :=
    compact_of_zero hkc fun z hz => by simp [hz]
  have h3 : ∀ z, ‖z‖ ≤ r → Θ z ^ 2 * k z ^ 2 = 0 := fun z hz => by simp [h0 z hz]
  refine ⟨integrable_div h1 h2 hr h3 2, ?_⟩
  have := integrable_div h1 h2 hr h3 1
  simpa only [pow_one] using this

/-- The pointwise inequality everywhere. -/
theorem pointwise_all {V : Space → ℝ} {s : ℝ} (g : Geom V s) {K : E6 → ℝ}
    (hK : Differentiable ℝ K) {q : ℝ → ℝ} (hq : Differentiable ℝ q) {R : ℝ} (hR : 4 * g.R₀ ≤ R)
    (hK0 : ∀ z, ‖z‖ ≤ R / 2 → K z - rad q z = 0) (z : E6) :
    (3 + s ^ 2) * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2) ≤
      (g.Φ z ^ 2 * ‖∇ (fun w => g.Ψ w * (K w - rad q w) / g.Φ w) z‖ ^ 2
          + Hop V g.Φ z * g.Φ z * (g.Ψ z * (K z - rad q z) / g.Φ z) ^ 2)
        - (g.Ψ z ^ 2 * ‖∇ (fun w => K w - rad q w) z‖ ^ 2
          + Hop V g.Ψ z * g.Ψ z * (K z - rad q z) ^ 2)
        + g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2
        + (tube g.a).indicator (fun z => 10 * g.C * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖)
            + 2 * g.C / R * (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2
              + g.Ψ z ^ 2 * rad (deriv q) z ^ 2 / ‖z‖ ^ 2)) z := by
  have hC := g.C_ge
  have hRpos : 0 < R := by linarith [g.R₀_ge]
  rcases le_or_gt (R / 2) ‖z‖ with hz | hz
  · exact pointwise g hK hq hR hz
  · have h1 : ‖∇ (fun w => K w - rad q w) z‖ = 0 := grad_zero hK0 hz
    have h2 : ‖∇ (fun w => g.Ψ w * (K w - rad q w) / g.Φ w) z‖ = 0 :=
      grad_zero (fun w hw => by simp [hK0 w hw]) hz
    have h3 : 0 ≤ (tube g.a).indicator (fun z => 10 * g.C * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖)
            + 2 * g.C / R * (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2
              + g.Ψ z ^ 2 * rad (deriv q) z ^ 2 / ‖z‖ ^ 2)) z :=
      indicator_nonneg (fun w _ => by positivity) z
    have h4 : 0 ≤ g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := by positivity
    rw [h1, h2, hK0 z hz.le]
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, zero_div,
      add_zero, sub_zero, zero_add]
    linarith

/-- The gap estimate before inserting the Poincaré inequality on the tubes. -/
theorem core {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) {K : E6 → ℝ}
    (hK : ContDiff ℝ ∞ K) (hKc : HasCompactSupport K) {q : ℝ → ℝ} (hq : ContDiff ℝ ∞ q)
    (hqc : HasCompactSupport q) {R : ℝ} (hR : 4 * g.R₀ ≤ R) (hK0 : ∀ z, ‖z‖ ≤ R → K z = 0)
    (hq0 : ∀ t ≤ Real.log (R / 2), q t = 0) :
    (3 + s ^ 2) * ∫ z, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2 ≤
      (∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2)
        + (10 * g.C * (∫ z in tube g.a, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖)
          + 2 * g.C / R * ((∫ z in tube g.a, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2)
            + ∫ z in tube g.a, g.Ψ z ^ 2 * rad (deriv q) z ^ 2 / ‖z‖ ^ 2)) := by
  have hR0 := g.R₀_ge
  have hR2 : 1 ≤ R / 2 := by linarith
  have hκ : ContDiff ℝ ∞ fun w => K w - rad q w := hK.sub (rad_smooth hq hR2 hq0)
  have hκc : HasCompactSupport fun w => K w - rad q w := hKc.sub (rad_cpt hqc)
  have hκ0 : ∀ z, ‖z‖ ≤ R / 2 → K z - rad q z = 0 := fun z hz => by
    rw [hK0 z (by linarith), rad_zero hR2 hq0 hz, sub_zero]
  obtain ⟨i1, i2, en⟩ := energies hV g hκ hκc
  have i3 := int_grad g.smoothΨ.continuous (hK.of_le (by simp)) hKc
  obtain ⟨i4, i5⟩ := int_sq g.smoothΨ.continuous hκ.continuous hκc (by linarith : 0 < R / 2) hκ0
  have hlog : Real.log g.R₀ < Real.log (R / 2) := Real.log_lt_log (by linarith) (by linarith)
  have i6 := (tube_rad g (hq.continuous_deriv (by simp)) hqc.deriv (deriv_zero hlog hq0)).1
  have i7 := (i5.integrableOn (s := tube g.a)).const_mul (10 * g.C)
  have i8 := ((i3.integrableOn (s := tube g.a)).add i6).const_mul (2 * g.C / R)
  have h := integrate (tube_measurable g.a) i4 i1 i2 i3 (i7.add i8) en
    (pointwise_all g (hK.differentiable (by simp)) (hq.differentiable (by simp)) hR hκ0)
  refine h.trans (le_of_eq ?_)
  congr 1
  rw [integral_add' i7 i8, integral_const_mul, integral_const_mul,
    integral_add' i3.integrableOn i6]

/-- The tube part of the weighted square of `K`, split into `K - rad q` and `rad q`. -/
theorem tube_split {V : Space → ℝ} {s : ℝ} (g : Geom V s) {K : E6 → ℝ} {q : ℝ → ℝ}
    (h0 : ∀ z, ‖z‖ ≤ 1 → K z = 0) (hq0 : ∀ z : E6, ‖z‖ ≤ 1 → rad q z = 0) (z : E6) :
    g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2 ≤ 2 * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖)
      + 2 * (g.Ψ z ^ 2 * rad q z ^ 2 / ‖z‖ ^ 2) := by
  rcases le_or_gt ‖z‖ 1 with hz | hz
  · simp [h0 z hz, hq0 z hz]
  · have hz0 : 0 < ‖z‖ := by linarith
    have h1 : g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2 ≤ 2 * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2)
        + 2 * (g.Ψ z ^ 2 * rad q z ^ 2 / ‖z‖ ^ 2) := by
      have : 2 * (g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2) + 2 * (g.Ψ z ^ 2 * rad q z ^ 2 / ‖z‖ ^ 2)
          = g.Ψ z ^ 2 * (2 * (K z - rad q z) ^ 2 + 2 * rad q z ^ 2) / ‖z‖ ^ 2 := by ring
      rw [this]
      gcongr
      nlinarith [sq_nonneg (K z - 2 * rad q z)]
    have h2 : g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2 ≤ g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ := by
      apply div_le_div_of_nonneg_left (by positivity) hz0
      nlinarith
    linarith

/-- Lower bound of the form by its value for the pure inverse square potential. -/
theorem lower {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) {K : E6 → ℝ}
    (hK : ContDiff ℝ ∞ K) (hKc : HasCompactSupport K) {R : ℝ} (hR : g.R₀ ≤ R)
    (hK0 : ∀ z, ‖z‖ ≤ R → K z = 0) :
    (∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) ≤
      (∫ z, (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * K z ^ 2))
        + s ^ 2 * (∫ z, g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2)
        + g.C * ∫ z in tube g.a, g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2 := by
  have hRpos : 0 < R := by linarith [g.R₀_ge]
  have hm := tube_measurable g.a
  have i1 := int_grad g.smoothΨ.continuous (hK.of_le (by simp)) hKc
  have i2 := int_pot hV (g.smoothΨ.of_le (by simp)) hK.continuous hKc
  have i3 := (int_sq g.smoothΨ.continuous hK.continuous hKc hRpos hK0).1
  have i4 := (integrable_indicator_iff hm).2 ((i3.integrableOn (s := tube g.a)).const_mul g.C)
  have key : ∀ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 ≤
      (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * K z ^ 2)
        + s ^ 2 * (g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2)
        + (tube g.a).indicator (fun z => g.C * (g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2)) z := by
    intro z
    rcases le_or_gt ‖z‖ R with hz | hz
    · have h3 : 0 ≤ (tube g.a).indicator (fun z => g.C * (g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2)) z :=
        indicator_nonneg (fun w _ => by have := g.C_ge; positivity) z
      rw [hK0 z hz]
      simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, zero_div,
        add_zero]
      linarith
    · have h1 := (abs_le.1 (g.hopΨ z (hR.trans hz.le))).1
      have h2 : (tube g.a).indicator (fun z => g.C * (g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2)) z
          = (tube g.a).indicator (fun z => g.C / ‖z‖ ^ 2 * g.Ψ z) z * (g.Ψ z * K z ^ 2) := by
        by_cases h : z ∈ tube g.a
        · simp only [indicator_of_mem h]; ring
        · simp only [indicator_of_notMem h, zero_mul]
      rw [h2]
      have h3 : 0 ≤ g.Ψ z * K z ^ 2 := mul_nonneg (g.posΨ z).le (sq_nonneg _)
      have h4 := mul_le_mul_of_nonneg_right h1 h3
      have e : (Hop V g.Ψ z + s ^ 2 / ‖z‖ ^ 2 * g.Ψ z) * (g.Ψ z * K z ^ 2)
          = Hop V g.Ψ z * g.Ψ z * K z ^ 2 + s ^ 2 * (g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2) := by ring
      rw [e] at h4
      linarith
  have h := integral_mono i1 (((i1.add i2).add (i3.const_mul (s ^ 2))).add i4) key
  rw [integral_add' ((i1.add i2).add (i3.const_mul (s ^ 2))) i4,
    integral_add' (i1.add i2) (i3.const_mul (s ^ 2)), integral_indicator hm, integral_const_mul,
    integral_const_mul] at h
  exact h

/-- Expansion of the weighted square of `K - rad q`. -/
theorem expand {V : Space → ℝ} {s : ℝ} (g : Geom V s) {K : E6 → ℝ}
    (hK : ContDiff ℝ ∞ K) (hKc : HasCompactSupport K) {q : ℝ → ℝ} (hq : ContDiff ℝ ∞ q)
    (hqc : HasCompactSupport q) {r : ℝ} (hr : 1 ≤ r) (hK0 : ∀ z, ‖z‖ ≤ r → K z = 0)
    (hq0 : ∀ t ≤ Real.log r, q t = 0) :
    ∫ z, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2 =
      (∫ z, g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2)
        - 2 * (∫ z, g.Ψ z ^ 2 * K z * rad q z / ‖z‖ ^ 2)
        + ∫ z, g.Ψ z ^ 2 * rad q z ^ 2 / ‖z‖ ^ 2 := by
  have hr0 : 0 < r := by linarith
  have c1 := g.smoothΨ.continuous
  have c2 := hK.continuous
  have c3 := (rad_smooth hq hr hq0).continuous
  have i1 := (int_sq c1 c2 hKc hr0 hK0).1
  have i2 : Integrable fun z => g.Ψ z ^ 2 * K z * rad q z / ‖z‖ ^ 2 :=
    integrable_div (by fun_prop) (compact_of_zero hKc fun z hz => by simp [hz]) hr0
      (fun z hz => by simp [hK0 z hz]) 2
  have i3 := (int_sq c1 c3 (rad_cpt hqc) hr0 fun z hz => rad_zero hr hq0 hz).1
  have e : (∫ z, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2)
      = ∫ z, (g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2 - 2 * (g.Ψ z ^ 2 * K z * rad q z / ‖z‖ ^ 2)
          + g.Ψ z ^ 2 * rad q z ^ 2 / ‖z‖ ^ 2) :=
    integral_congr_ae (Eventually.of_forall fun z => by simp only; ring)
  have i4 : Integrable fun z => g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2
      - 2 * (g.Ψ z ^ 2 * K z * rad q z / ‖z‖ ^ 2) := i1.sub (i2.const_mul 2)
  rw [e, integral_add i4 i3, integral_sub i1 (i2.const_mul 2), integral_const_mul]

/-- The final algebra for the coercivity estimate. -/
theorem alg_coercive {A B P S N T J Q s v c C₂ R : ℝ} (hR : 0 < R) (hC₂ : 0 < C₂) (hc : 0 < c)
    (hv : 0 < v) (hB : 0 ≤ B) (hS : 0 ≤ S) (hQ : 0 ≤ Q)
    (hR1 : 2 * ((5 / 2 + s ^ 2) * C₂ + (3 + s ^ 2) * (c * C₂)) ≤ R)
    (hR2 : (5 * c + c * C₂) / v ≤ R)
    (h1 : (3 + s ^ 2) * N ≤ (1 + C₂ / R) * A) (h2 : T ≤ C₂ / R * (A + Q))
    (h3 : A ≤ J + s ^ 2 * B + c * T) (h4 : v * Q - c * (2 / R * Q) ≤ S)
    (h5 : N = B - 2 * P + S) :
    5 / 2 * B + v * Q ≤ J + 2 * (3 + s ^ 2) * |P| := by
  -- the constant in front of the square
  have hd : 0 < 1 + C₂ / R := by positivity
  obtain ⟨β, hβ⟩ : ∃ β, β = (3 + s ^ 2) * (1 - c * C₂ / R) / (1 + C₂ / R) := ⟨_, rfl⟩
  have hβ1 : 5 / 2 + s ^ 2 ≤ β := by
    rw [hβ, le_div_iff₀ hd]
    have : (3 + s ^ 2) * (1 - c * C₂ / R) - (5 / 2 + s ^ 2) * (1 + C₂ / R)
        = (R - 2 * ((5 / 2 + s ^ 2) * C₂ + (3 + s ^ 2) * (c * C₂))) / (2 * R) := by
      field_simp; ring
    have h : 0 ≤ (R - 2 * ((5 / 2 + s ^ 2) * C₂ + (3 + s ^ 2) * (c * C₂))) / (2 * R) :=
      div_nonneg (by linarith) (by positivity)
    linarith
  have hβ2 : β ≤ 3 + s ^ 2 := by
    rw [hβ, div_le_iff₀ hd]
    have h : 0 ≤ (3 + s ^ 2) * (c * C₂ / R + C₂ / R) := by positivity
    linarith
  have hδ : 0 ≤ 1 - c * C₂ / R := by
    by_contra h
    have h' : (3 + s ^ 2) * (1 - c * C₂ / R) / (1 + C₂ / R) ≤ 0 :=
      div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonneg_of_nonpos (by positivity) (by linarith)) hd.le
    rw [← hβ] at h'
    nlinarith [sq_nonneg s]
  have h6 : β * N ≤ (1 - c * C₂ / R) * A := by
    have e : β * N = (1 - c * C₂ / R) / (1 + C₂ / R) * ((3 + s ^ 2) * N) := by rw [hβ]; ring
    rw [e]
    calc _ ≤ (1 - c * C₂ / R) / (1 + C₂ / R) * ((1 + C₂ / R) * A) :=
          mul_le_mul_of_nonneg_left h1 (div_nonneg hδ hd.le)
      _ = _ := by field_simp
  have h7 : c * T ≤ c * C₂ / R * (A + Q) := by
    calc c * T ≤ c * (C₂ / R * (A + Q)) := mul_le_mul_of_nonneg_left h2 hc.le
      _ = _ := by ring
  -- the cross term
  have h8 : β * P ≤ (3 + s ^ 2) * |P| := by
    calc β * P ≤ β * |P| := mul_le_mul_of_nonneg_left (le_abs_self _) (by nlinarith [sq_nonneg s])
      _ ≤ _ := mul_le_mul_of_nonneg_right hβ2 (abs_nonneg _)
  -- the radial part
  have h9 : 5 / 2 * S ≤ β * S := mul_le_mul_of_nonneg_right (by nlinarith [sq_nonneg s]) hS
  have h10 : (5 * c + c * C₂) / R ≤ v := by
    rw [div_le_iff₀ hR]; rw [div_le_iff₀ hv] at hR2; linarith
  have h11 : (5 * c + c * C₂) / R * Q ≤ v * Q := mul_le_mul_of_nonneg_right h10 hQ
  have h12 : (5 / 2) * B ≤ (β - s ^ 2) * B := mul_le_mul_of_nonneg_right (by linarith) hB
  have e1 : (5 * c + c * C₂) / R * Q = 5 / 2 * (c * (2 / R * Q)) + c * C₂ / R * Q := by ring
  have e2 : β * N = β * B - 2 * (β * P) + β * S := by rw [h5]; ring
  have h13 : 0 ≤ v * Q := by positivity
  rw [e1] at h11
  rw [e2] at h6
  linarith

end Gap

theorem gap {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) :
    ∃ C₂ R₂, 0 < C₂ ∧ 4 * g.R₀ ≤ R₂ ∧ ∀ R, R₂ ≤ R → ∀ K ∈ D6, (∀ z, ‖z‖ ≤ R → K z = 0) →
      ∃ q : ℝ → ℝ, ContDiff ℝ ∞ q ∧ HasCompactSupport q ∧ (∀ t ≤ Real.log (R / 2), q t = 0) ∧
        (3 + s ^ 2) * ∫ z, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖ ^ 2
          ≤ (1 + C₂ / R) * ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 ∧
        ∫ z in tube g.a, g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2
          ≤ C₂ / R * ((∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) + ∫ t, q t ^ 2) := by
  obtain ⟨C₁, hC₁, H⟩ := tube_poincare g
  have hR0 := g.R₀_ge
  have hC := g.C_ge
  have hC0 : 0 < g.C := by linarith
  refine ⟨10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 2 * C₁ + 4 * g.C, 4 * g.R₀, by positivity,
    le_rfl, ?_⟩
  intro R hR K hK hK0
  obtain ⟨q, hq, hqc, hq0, h1, h2⟩ := H R hR K hK hK0
  have hRpos : 0 < R := by linarith
  have hR2 : 1 ≤ R / 2 := by linarith
  have hlog : Real.log g.R₀ < Real.log (R / 2) := Real.log_lt_log (by linarith) (by linarith)
  have i3 := Gap.int_grad g.smoothΨ.continuous (hK.1.of_le (by simp)) hK.2.1
  have hκ : ContDiff ℝ ∞ fun w => K w - rad q w := hK.1.sub (Gap.rad_smooth hq hR2 hq0)
  have hκc : HasCompactSupport fun w => K w - rad q w := hK.2.1.sub (Gap.rad_cpt hqc)
  have hκ0 : ∀ z, ‖z‖ ≤ R / 2 → K z - rad q z = 0 := fun z hz => by
    rw [hK0 z (by linarith), Gap.rad_zero hR2 hq0 hz, sub_zero]
  have hA : 0 ≤ ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 := integral_nonneg fun z => by positivity
  have hQ : 0 ≤ ∫ t, q t ^ 2 := integral_nonneg fun t => by positivity
  refine ⟨q, hq, hqc, hq0, ?_, ?_⟩
  · have h3 := Gap.core hV g hK.1 hK.2.1 hq hqc hR hK0 hq0
    have h4 : ∫ z in tube g.a, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 ≤ ∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 :=
      setIntegral_le_integral i3 (Eventually.of_forall fun z => by positivity)
    have h5 := (Gap.tube_rad g (hq.continuous_deriv (by simp)) hqc.deriv
      (Gap.deriv_zero hlog hq0)).2
    have h6 := mul_le_mul_of_nonneg_left h2 hC0.le
    generalize (∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) = A at *
    generalize (∫ z in tube g.a, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖) = T₁ at *
    generalize (∫ z in tube g.a, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) = T₂ at *
    generalize (∫ z in tube g.a, g.Ψ z ^ 2 * rad (deriv q) z ^ 2 / ‖z‖ ^ 2) = T₃ at *
    have h7 : 10 * g.C * T₁ ≤ 10 * g.C * (C₁ / R * A) := by gcongr
    have h8 : 2 * g.C / R * (T₂ + T₃) ≤ 2 * g.C / R * (A + g.C * (C₁ * A)) := by
      gcongr; exact h5.trans h6
    have h9 : 0 ≤ (2 * C₁ + 4 * g.C) / R * A := by positivity
    have e : (1 + (10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 2 * C₁ + 4 * g.C) / R) * A
        = A + (10 * g.C * (C₁ / R * A) + 2 * g.C / R * (A + g.C * (C₁ * A)))
          + (2 * C₁ + 4 * g.C) / R * A := by ring
    rw [e]
    linarith
  · obtain ⟨j1, j2⟩ := Gap.tube_rad g hq.continuous hqc fun t ht => hq0 t (ht.trans hlog.le)
    have j3 := Gap.exp_gain hq.continuous hqc hRpos hq0
    have j4 := (Gap.int_sq g.smoothΨ.continuous hK.1.continuous hK.2.1 hRpos hK0).1
    have j5 := (Gap.int_sq g.smoothΨ.continuous hκ.continuous hκc
      (by linarith : 0 < R / 2) hκ0).2
    have k1 := (j5.integrableOn (s := tube g.a)).const_mul 2
    have k2 := j1.const_mul 2
    have h3 := setIntegral_mono (μ := volume) (s := tube g.a) j4.integrableOn (k1.add k2)
      (Gap.tube_split g (q := q) (fun z hz => hK0 z (by linarith))
        fun z hz => Gap.rad_zero hR2 hq0 (hz.trans hR2))
    rw [integral_add' k1 k2, integral_const_mul, integral_const_mul] at h3
    have j6 := mul_le_mul_of_nonneg_left j3 hC0.le
    generalize (∫ z, g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2) = A at *
    generalize (∫ z in tube g.a, g.Ψ z ^ 2 * (K z - rad q z) ^ 2 / ‖z‖) = T₁ at *
    generalize (∫ t, q t ^ 2) = Q at *
    have h9 : 0 ≤ (10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 4 * g.C) / R * A := by positivity
    have h10 : 0 ≤ (10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 2 * C₁) / R * Q := by positivity
    have e : (10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 2 * C₁ + 4 * g.C) / R * (A + Q)
        = 2 * (C₁ / R * A) + 2 * (g.C * (2 / R * Q))
          + (10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 4 * g.C) / R * A
          + (10 * g.C * C₁ + 2 * g.C + 2 * g.C ^ 2 * C₁ + 2 * C₁) / R * Q := by ring
    rw [e]
    linarith

/-- Coercivity of the form far out, up to the pairing with a radial function `q`. -/
theorem coercive {V : Space → ℝ} (hV : Continuous V) {s : ℝ} (g : Geom V s) :
    ∃ R₃, 4 * g.R₀ ≤ R₃ ∧ ∀ R, R₃ ≤ R → ∀ K ∈ D6, (∀ z, ‖z‖ ≤ R → K z = 0) →
      ∃ q : ℝ → ℝ, ContDiff ℝ ∞ q ∧ HasCompactSupport q ∧ (∀ t ≤ Real.log (R / 2), q t = 0) ∧
        5 / 2 * (∫ z, g.Ψ z ^ 2 * K z ^ 2 / ‖z‖ ^ 2) + g.v * ∫ t, q t ^ 2
          ≤ (∫ z, (g.Ψ z ^ 2 * ‖∇ K z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * K z ^ 2))
            + 2 * (3 + s ^ 2) * |∫ z, g.Ψ z ^ 2 * K z * rad q z / ‖z‖ ^ 2| := by
  obtain ⟨C₂, R₂, hC₂, hR₂, H⟩ := gap hV g
  have hR0 := g.R₀_ge
  have hC := g.C_ge
  have hC0 : 0 < g.C := by linarith
  have hv := g.v_pos
  refine ⟨max R₂ (max (2 * ((5 / 2 + s ^ 2) * C₂ + (3 + s ^ 2) * (g.C * C₂)))
    ((5 * g.C + g.C * C₂) / g.v)), hR₂.trans (le_max_left _ _), ?_⟩
  intro R hR K hK hK0
  have hRa : R₂ ≤ R := (le_max_left _ _).trans hR
  have hRb := (le_max_left _ _).trans ((le_max_right R₂ _).trans hR)
  have hRc := (le_max_right _ _).trans ((le_max_right R₂ _).trans hR)
  obtain ⟨q, hq, hqc, hq0, h1, h2⟩ := H R hRa K hK hK0
  have hR4 : 4 * g.R₀ ≤ R := hR₂.trans hRa
  have hRpos : 0 < R := by linarith
  have hR2 : 1 ≤ R / 2 := by linarith
  have hlog : Real.log g.R₀ < Real.log (R / 2) := Real.log_lt_log (by linarith) (by linarith)
  refine ⟨q, hq, hqc, hq0, ?_⟩
  have h3 := Gap.lower hV g hK.1 hK.2.1 (by linarith) hK0
  have h4 := (Gap.full_rad g hq.continuous hqc fun t ht => hq0 t (ht.trans hlog.le)).2
  have h4' := mul_le_mul_of_nonneg_left (Gap.exp_gain hq.continuous hqc hRpos hq0) hC0.le
  have h5 := Gap.expand g hK.1 hK.2.1 hq hqc hR2 (fun z hz => hK0 z (by linarith)) hq0
  exact Gap.alg_coercive hRpos hC₂ hC0 hv (integral_nonneg fun z => by positivity)
    (integral_nonneg fun z => by positivity) (integral_nonneg fun t => by positivity)
    hRb hRc h1 h2 h3 (by linarith) h5

end Efimov

end


section

/-! The radial averages of an approximate eigenfunction are close to a multiple of the radial
solution `k`, by duality with the inhomogeneous radial equation. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace Duality

/-! ### The scaling `τ = t - tl lam` -/

lemma exp_two_tl {lam : ℝ} (h : 0 < lam) : Real.exp (2 * tl lam) = lam⁻¹ := by
  rw [tl, show 2 * (-Real.log lam / 2) = -Real.log lam by ring, Real.exp_neg, Real.exp_log h]

lemma exp_sub_tl {lam : ℝ} (h : 0 < lam) (t : ℝ) :
    Real.exp (2 * (t - tl lam)) = lam * Real.exp (2 * t) := by
  rw [mul_sub, Real.exp_sub, exp_two_tl h]
  field_simp

lemma exp_add_tl {lam : ℝ} (h : 0 < lam) (τ : ℝ) :
    Real.exp (2 * (τ + tl lam)) = lam⁻¹ * Real.exp (2 * τ) := by
  rw [mul_add, Real.exp_add, exp_two_tl h]
  ring

lemma exp_neg_sub_tl {lam : ℝ} (h : 0 < lam) (t : ℝ) :
    Real.exp (-(2 * (t - tl lam))) = lam⁻¹ * Real.exp (-(2 * t)) := by
  rw [Real.exp_neg, exp_sub_tl h, Real.exp_neg, mul_inv]

/-! ### The cutoff -/

/-- The cutoff, equal to `1` for `t ≤ X` and to `0` for `t ≥ X + 1`. -/
noncomputable def cut (X t : ℝ) : ℝ := Real.smoothTransition (X + 1 - t)

lemma cut_contDiff (X : ℝ) : ContDiff ℝ ∞ (cut X) :=
  Real.smoothTransition.contDiff.comp (contDiff_const.sub contDiff_id)

lemma cut_one {X t : ℝ} (h : t ≤ X) : cut X t = 1 :=
  Real.smoothTransition.one_of_one_le (by linarith)

lemma cut_zero {X t : ℝ} (h : X + 1 ≤ t) : cut X t = 0 :=
  Real.smoothTransition.zero_of_nonpos (by linarith)

lemma cut_nonneg (X t : ℝ) : 0 ≤ cut X t := Real.smoothTransition.nonneg _

lemma cut_le_one (X t : ℝ) : cut X t ≤ 1 := Real.smoothTransition.le_one _

/-- The derivative of the cutoff is bounded uniformly in the position. -/
lemma exists_deriv_cut_bound : ∃ K : ℝ, 0 ≤ K ∧ ∀ X t, |deriv (cut X) t| ≤ K := by
  have hc : Continuous (deriv Real.smoothTransition) :=
    (Real.smoothTransition.contDiff (n := 1)).continuous_deriv (by norm_num)
  obtain ⟨K, hK⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).exists_bound_of_continuousOn
    hc.continuousOn
  have hK0 : 0 ≤ K := (norm_nonneg _).trans (hK 0 ⟨le_rfl, zero_le_one⟩)
  have h1 : ∀ x, |deriv Real.smoothTransition x| ≤ K := by
    intro x
    rcases lt_or_ge x 0 with hx | hx
    · have : Real.smoothTransition =ᶠ[𝓝 x] fun _ => 0 := by
        filter_upwards [Iio_mem_nhds hx] with y hy
        exact Real.smoothTransition.zero_of_nonpos (le_of_lt hy)
      rw [this.deriv_eq]
      simpa using hK0
    · rcases lt_or_ge 1 x with hx' | hx'
      · have : Real.smoothTransition =ᶠ[𝓝 x] fun _ => 1 := by
          filter_upwards [Ioi_mem_nhds hx'] with y hy
          exact Real.smoothTransition.one_of_one_le (le_of_lt hy)
        rw [this.deriv_eq]
        simpa using hK0
      · exact hK x ⟨hx, hx'⟩
  refine ⟨K, hK0, fun X t => ?_⟩
  have e : deriv (cut X) t = -deriv Real.smoothTransition (X + 1 - t) := by
    unfold cut
    exact deriv_comp_const_sub (f := Real.smoothTransition) (X + 1) t
  rw [e, abs_neg]
  exact h1 _

/-! ### Solving the scaled inhomogeneous equation -/

/-- Pointwise bounds for the product with a cutoff. -/
lemma cut_sq_bounds {a a' c c' K : ℝ} (h0 : 0 ≤ c) (h1 : c ≤ 1) (hc : |c'| ≤ K) :
    (a * c) ^ 2 ≤ a ^ 2 ∧ (a' * c + a * c') ^ 2 ≤ 2 * a' ^ 2 + 2 * K ^ 2 * a ^ 2 := by
  have hc2 : c ^ 2 ≤ 1 := by nlinarith
  have hc' : c' ^ 2 ≤ K ^ 2 := by
    rw [← sq_abs c']
    exact pow_le_pow_left₀ (abs_nonneg _) hc 2
  constructor
  · rw [mul_pow]
    nlinarith [sq_nonneg a]
  · nlinarith [sq_nonneg (a' * c - a * c'), mul_le_mul_of_nonneg_left hc2 (sq_nonneg a'),
      mul_le_mul_of_nonneg_left hc' (sq_nonneg a)]

/-- Solution of `-h'' - s² h + lam e^{2t} h = e^{2t} G`, cut off at `X`, with bounds that do not
depend on `X`. -/
theorem exists_cut_solution {s : ℝ} (hs : 0 < s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ C, 0 < C ∧ ∀ T, 0 ≤ T → ∀ lam, 0 < lam → lam ≤ 1 → ∀ G : ℝ → ℝ, ContDiff ℝ ∞ G →
      HasCompactSupport G → (∀ t ≤ T, G t = 0) →
      ∫ t, Real.exp (2 * t) * G t * k (t - tl lam) = 0 → ∀ X,
      ∃ h : ℝ → ℝ, ContDiff ℝ ∞ h ∧ HasCompactSupport h ∧ (∀ t ≤ T, h t = 0) ∧
        (∀ t < X, Real.exp (-(2 * t)) *
          (-deriv (deriv h) t - s ^ 2 * h t + lam * Real.exp (2 * t) * h t) = G t) ∧
        ∫ t, Real.exp (-(2 * t)) * (h t ^ 2 + deriv h t ^ 2)
          ≤ C * ∫ t, Real.exp (2 * t) * G t ^ 2 ∧
        ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2)
          ≤ C * lam⁻¹ ^ 2 * ∫ t, Real.exp (2 * t) * G t ^ 2 := by
  obtain ⟨K, hK0, hK⟩ := exists_deriv_cut_bound
  obtain ⟨C, hC, green⟩ := IsRadialSol.green hs hk
  refine ⟨(3 + 2 * K ^ 2) * C, by positivity, ?_⟩
  intro T hT lam hlam hlam1 G hG hGc hG0 hGk X
  set a := tl lam with ha
  have hli : 0 < lam⁻¹ := inv_pos.2 hlam
  have hli1 : 1 ≤ lam⁻¹ := (one_le_inv₀ hlam).2 hlam1
  -- the scaled right-hand side
  set F : ℝ → ℝ := fun τ => Real.exp (2 * (τ + a)) * G (τ + a) with hFdef
  have hF : ContDiff ℝ ∞ F := by
    have h1 : ContDiff ℝ ∞ fun τ : ℝ => τ + a := contDiff_id.add contDiff_const
    exact (contDiff_const.mul h1).exp.mul (hG.comp h1)
  have hFc : HasCompactSupport F := by
    have h1 : HasCompactSupport fun τ => G (τ + a) :=
      hGc.comp_homeomorph (Homeomorph.addRight a)
    exact h1.mul_left
  have hFk : ∫ τ, F τ * k τ = 0 := by
    rw [← hGk, ← integral_add_right_eq_self (fun t => Real.exp (2 * t) * G t * k (t - a)) a]
    simp [hFdef]
  have hF0 : ∀ τ ≤ T - a, F τ = 0 := by
    intro τ hτ
    simp only [hFdef]
    rw [hG0 _ (by linarith), mul_zero]
  obtain ⟨u, hu, hode, hu0, iu, iu', bu, bu'⟩ := green F hF hFc hFk (T - a) hF0
  -- the norm of the right-hand side
  set J := ∫ t, Real.exp (2 * t) * G t ^ 2 with hJ
  have hJ0 : 0 ≤ J := integral_nonneg fun t => by positivity
  have eF : ∫ τ, Real.exp (-(2 * τ)) * F τ ^ 2 = lam⁻¹ * J := by
    rw [← integral_sub_right_eq_self (fun τ => Real.exp (-(2 * τ)) * F τ ^ 2) a, hJ,
      ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun t => ?_)
    simp only [hFdef, sub_add_cancel]
    rw [exp_neg_sub_tl hlam]
    have e1 : Real.exp (-(2 * t)) * Real.exp (2 * t) = 1 := by rw [← Real.exp_add]; simp
    linear_combination (lam⁻¹ * Real.exp (2 * t) * G t ^ 2) * e1
  rw [eF] at bu bu'
  -- the solution in the original variable
  set v : ℝ → ℝ := fun t => u (t - a) with hv
  have hvs : ContDiff ℝ ∞ v := hu.comp (contDiff_id.sub contDiff_const)
  have dv : deriv v = fun t => deriv u (t - a) := by
    ext t; exact deriv_comp_sub_const (f := u) a t
  have ddv : deriv (deriv v) = fun t => deriv (deriv u) (t - a) := by
    rw [dv]; ext t; exact deriv_comp_sub_const (f := deriv u) a t
  have hv0 : ∀ t ≤ T, v t = 0 := fun t ht => hu0 _ (by linarith)
  have iv : Integrable fun t => (lam⁻¹ * Real.exp (-(2 * t)) + lam * Real.exp (2 * t)) * v t ^ 2 := by
    refine (iu.comp_sub_right a).congr (Eventually.of_forall fun t => ?_)
    simp only [hv]
    rw [exp_neg_sub_tl hlam, exp_sub_tl hlam]
  have iv' : Integrable fun t => (lam⁻¹ * Real.exp (-(2 * t)) + 1) * deriv v t ^ 2 := by
    refine (iu'.comp_sub_right a).congr (Eventually.of_forall fun t => ?_)
    simp only [dv]
    rw [exp_neg_sub_tl hlam]
  have bv : ∫ t, (lam⁻¹ * Real.exp (-(2 * t)) + lam * Real.exp (2 * t)) * v t ^ 2
      ≤ C * (lam⁻¹ * J) := by
    refine le_of_eq_of_le ?_ bu
    rw [← integral_sub_right_eq_self
      (fun τ => (Real.exp (-(2 * τ)) + Real.exp (2 * τ)) * u τ ^ 2) a]
    refine integral_congr_ae (Eventually.of_forall fun t => ?_)
    simp only [hv]
    rw [exp_neg_sub_tl hlam, exp_sub_tl hlam]
  have bv' : ∫ t, (lam⁻¹ * Real.exp (-(2 * t)) + 1) * deriv v t ^ 2 ≤ C * (lam⁻¹ * J) := by
    refine le_of_eq_of_le ?_ bu'
    rw [← integral_sub_right_eq_self
      (fun τ => (Real.exp (-(2 * τ)) + 1) * deriv u τ ^ 2) a]
    refine integral_congr_ae (Eventually.of_forall fun t => ?_)
    simp only [dv]
    rw [exp_neg_sub_tl hlam]
  have ov : ∀ t, -deriv (deriv v) t - s ^ 2 * v t + lam * Real.exp (2 * t) * v t
      = Real.exp (2 * t) * G t := by
    intro t
    have h1 := hode (t - a)
    rw [exp_sub_tl hlam] at h1
    rw [ddv]
    change -deriv (deriv u) (t - a) - s ^ 2 * u (t - a) + lam * Real.exp (2 * t) * u (t - a) = _
    rw [h1]
    simp [hFdef]
  -- the product with the cutoff
  have dh : ∀ t, deriv (fun t => v t * cut X t) t = deriv v t * cut X t + v t * deriv (cut X) t :=
    fun t => deriv_fun_mul (hvs.differentiable (by simp) t)
      ((cut_contDiff X).differentiable (by simp) t)
  have pw : ∀ t, (v t * cut X t) ^ 2 ≤ v t ^ 2 ∧
      (deriv v t * cut X t + v t * deriv (cut X) t) ^ 2
        ≤ 2 * deriv v t ^ 2 + 2 * K ^ 2 * v t ^ 2 := fun t =>
    cut_sq_bounds (cut_nonneg X t) (cut_le_one X t) (hK X t)
  refine ⟨fun t => v t * cut X t, hvs.mul (cut_contDiff X), ?_, ?_, ?_, ?_, ?_⟩
  · refine HasCompactSupport.intro (isCompact_Icc (a := T) (b := X + 1)) fun t ht => ?_
    rw [mem_Icc, not_and_or, not_le, not_le] at ht
    rcases ht with ht | ht
    · rw [hv0 t ht.le, zero_mul]
    · rw [cut_zero ht.le, mul_zero]
  · intro t ht
    simp only; rw [hv0 t ht, zero_mul]
  · intro t ht
    have ev : (fun t => v t * cut X t) =ᶠ[𝓝 t] v := by
      filter_upwards [Iio_mem_nhds ht] with y hy
      rw [cut_one (le_of_lt hy), mul_one]
    rw [ev.deriv.deriv_eq]
    simp only
    rw [cut_one ht.le, mul_one, ov t, ← mul_assoc, ← Real.exp_add]
    simp
  · have i1 := (iv.const_mul (lam * (1 + 2 * K ^ 2))).add (iv'.const_mul (lam * 2))
    calc ∫ t, Real.exp (-(2 * t)) * ((v t * cut X t) ^ 2 + deriv (fun t => v t * cut X t) t ^ 2)
        ≤ ∫ t, (lam * (1 + 2 * K ^ 2) *
              ((lam⁻¹ * Real.exp (-(2 * t)) + lam * Real.exp (2 * t)) * v t ^ 2)
            + lam * 2 * ((lam⁻¹ * Real.exp (-(2 * t)) + 1) * deriv v t ^ 2)) := by
          refine integral_mono_of_nonneg (Eventually.of_forall fun t => by positivity) i1
            (Eventually.of_forall fun t => ?_)
          simp only [dh]
          obtain ⟨p1, p2⟩ := pw t
          have e0 : lam * lam⁻¹ = 1 := mul_inv_cancel₀ hlam.ne'
          have e1 : 0 < Real.exp (-(2 * t)) := Real.exp_pos _
          have e2 : 0 < Real.exp (2 * t) := Real.exp_pos _
          calc _ ≤ Real.exp (-(2 * t)) * (v t ^ 2 + (2 * deriv v t ^ 2 + 2 * K ^ 2 * v t ^ 2)) := by
                gcongr
            _ ≤ Real.exp (-(2 * t)) * (v t ^ 2 + (2 * deriv v t ^ 2 + 2 * K ^ 2 * v t ^ 2))
                + (lam * (1 + 2 * K ^ 2) * (lam * Real.exp (2 * t) * v t ^ 2)
                  + lam * 2 * deriv v t ^ 2) := by
                have : 0 ≤ lam * (1 + 2 * K ^ 2) * (lam * Real.exp (2 * t) * v t ^ 2)
                  + lam * 2 * deriv v t ^ 2 := by positivity
                linarith
            _ = _ := by
                linear_combination (-(Real.exp (-(2 * t)) * ((1 + 2 * K ^ 2) * v t ^ 2
                  + 2 * deriv v t ^ 2))) * e0
      _ = lam * (1 + 2 * K ^ 2) *
            (∫ t, (lam⁻¹ * Real.exp (-(2 * t)) + lam * Real.exp (2 * t)) * v t ^ 2)
          + lam * 2 * ∫ t, (lam⁻¹ * Real.exp (-(2 * t)) + 1) * deriv v t ^ 2 := by
          rw [integral_add (iv.const_mul _) (iv'.const_mul _), integral_const_mul,
            integral_const_mul]
      _ ≤ lam * (1 + 2 * K ^ 2) * (C * (lam⁻¹ * J)) + lam * 2 * (C * (lam⁻¹ * J)) := by
          gcongr
      _ = (3 + 2 * K ^ 2) * C * J := by
          have e0 : lam * lam⁻¹ = 1 := mul_inv_cancel₀ hlam.ne'
          linear_combination ((3 + 2 * K ^ 2) * C * J) * e0
  · have i1 := (iv.const_mul (lam⁻¹ * (1 + 2 * K ^ 2))).add (iv'.const_mul 2)
    calc ∫ t, ((v t * cut X t) ^ 2 * Real.exp (2 * t) + deriv (fun t => v t * cut X t) t ^ 2)
        ≤ ∫ t, (lam⁻¹ * (1 + 2 * K ^ 2) *
              ((lam⁻¹ * Real.exp (-(2 * t)) + lam * Real.exp (2 * t)) * v t ^ 2)
            + 2 * ((lam⁻¹ * Real.exp (-(2 * t)) + 1) * deriv v t ^ 2)) := by
          refine integral_mono_of_nonneg (Eventually.of_forall fun t => by positivity) i1
            (Eventually.of_forall fun t => ?_)
          simp only [dh]
          obtain ⟨p1, p2⟩ := pw t
          have e0 : lam⁻¹ * lam = 1 := inv_mul_cancel₀ hlam.ne'
          have e1 : 0 < Real.exp (-(2 * t)) := Real.exp_pos _
          have e2 : 0 < Real.exp (2 * t) := Real.exp_pos _
          have e3 : v t ^ 2 ≤ Real.exp (2 * t) * v t ^ 2 := by
            rcases le_total t T with ht | ht
            · rw [hv0 t ht]; simp
            · have : 1 ≤ Real.exp (2 * t) := Real.one_le_exp (by linarith)
              nlinarith [sq_nonneg (v t)]
          calc _ ≤ v t ^ 2 * Real.exp (2 * t) + (2 * deriv v t ^ 2 + 2 * K ^ 2 * v t ^ 2) := by
                gcongr
            _ ≤ v t ^ 2 * Real.exp (2 * t)
                  + (2 * deriv v t ^ 2 + 2 * K ^ 2 * (Real.exp (2 * t) * v t ^ 2)) := by
                gcongr
            _ ≤ v t ^ 2 * Real.exp (2 * t)
                  + (2 * deriv v t ^ 2 + 2 * K ^ 2 * (Real.exp (2 * t) * v t ^ 2))
                + (lam⁻¹ * (1 + 2 * K ^ 2) * (lam⁻¹ * Real.exp (-(2 * t)) * v t ^ 2)
                  + 2 * (lam⁻¹ * Real.exp (-(2 * t)) * deriv v t ^ 2)) := by
                have : 0 ≤ lam⁻¹ * (1 + 2 * K ^ 2) * (lam⁻¹ * Real.exp (-(2 * t)) * v t ^ 2)
                  + 2 * (lam⁻¹ * Real.exp (-(2 * t)) * deriv v t ^ 2) := by positivity
                linarith
            _ = _ := by
                linear_combination (-(Real.exp (2 * t) * ((1 + 2 * K ^ 2) * v t ^ 2))) * e0
      _ = lam⁻¹ * (1 + 2 * K ^ 2) *
            (∫ t, (lam⁻¹ * Real.exp (-(2 * t)) + lam * Real.exp (2 * t)) * v t ^ 2)
          + 2 * ∫ t, (lam⁻¹ * Real.exp (-(2 * t)) + 1) * deriv v t ^ 2 := by
          rw [integral_add (iv.const_mul _) (iv'.const_mul _), integral_const_mul,
            integral_const_mul]
      _ ≤ lam⁻¹ * (1 + 2 * K ^ 2) * (C * (lam⁻¹ * J)) + 2 * (C * (lam⁻¹ * J)) := by
          gcongr
      _ ≤ lam⁻¹ * (1 + 2 * K ^ 2) * (C * (lam⁻¹ * J)) + lam⁻¹ * 2 * (C * (lam⁻¹ * J)) := by
          have : 2 ≤ lam⁻¹ * 2 := by linarith
          gcongr
      _ = (3 + 2 * K ^ 2) * C * lam⁻¹ ^ 2 * J := by ring

/-! ### The normalized dual function -/

/-- Cauchy-Schwarz on the line. -/
lemma sq_integral_mul_le {f g : ℝ → ℝ} (hf : Integrable fun t => f t ^ 2)
    (hg : Integrable fun t => g t ^ 2) (hfg : Integrable fun t => f t * g t) :
    (∫ t, f t * g t) ^ 2 ≤ (∫ t, f t ^ 2) * ∫ t, g t ^ 2 := by
  have h : ∀ x : ℝ, 0 ≤ (∫ t, f t ^ 2) * (x * x) + (2 * ∫ t, f t * g t) * x + ∫ t, g t ^ 2 := by
    intro x
    have e : ∫ t, (x * f t + g t) ^ 2
        = (∫ t, f t ^ 2) * (x * x) + (2 * ∫ t, f t * g t) * x + ∫ t, g t ^ 2 := by
      have e1 : (fun t => (x * f t + g t) ^ 2)
          = fun t => ((x * x) * f t ^ 2 + (2 * x) * (f t * g t)) + g t ^ 2 := by
        ext t; ring
      have i1 : Integrable fun t => (x * x) * f t ^ 2 + (2 * x) * (f t * g t) :=
        (hf.const_mul _).add (hfg.const_mul _)
      rw [e1, integral_add i1 hg, integral_add (hf.const_mul _) (hfg.const_mul _),
        integral_const_mul, integral_const_mul]
      ring
    rw [← e]
    exact integral_nonneg fun t => sq_nonneg _
  have := discrim_le_zero h
  rw [discrim] at this
  nlinarith

/-- The decaying solution is square integrable with weight `e^{2τ}`. -/
lemma integrable_exp_mul_sq {s : ℝ} {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    Integrable fun τ => Real.exp (2 * τ) * k τ ^ 2 := by
  obtain ⟨D, hD⟩ := hk.decay
  have hkc : Continuous k := hk.smooth.continuous
  refine RadialODE.integrable_of_bdd_wt (C := D ^ 2) (by fun_prop) fun τ => ?_
  have h1 := (hD τ).1
  have hw0 : 0 < Real.exp (-Real.exp τ / 2) := Real.exp_pos _
  have hw1 : Real.exp (-Real.exp τ / 2) ≤ 1 :=
    Real.exp_le_one_iff.mpr (by have := Real.exp_pos τ; linarith)
  rw [abs_mul, abs_of_pos (Real.exp_pos _), abs_pow]
  calc Real.exp (2 * τ) * |k τ| ^ 2
      ≤ Real.exp (2 * τ) * (D * Real.exp (-Real.exp τ / 2)) ^ 2 := by gcongr
    _ = D ^ 2 * (Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)) * Real.exp (-Real.exp τ / 2) := by
        ring
    _ ≤ D ^ 2 * (Real.exp (2 * τ) * Real.exp (-Real.exp τ / 2)) * 1 := by gcongr
    _ = _ := by ring

/-- A test function with pairing `1` against `k (t - tl lam)`, supported in `t > T`, of norm
`O(√lam)`, together with the bound for the pairing with `k (t - tl lam)`. -/
theorem exists_dual {s : ℝ} {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ C, 0 < C ∧ ∀ T, ∃ Λ, 0 < Λ ∧ ∀ lam, 0 < lam → lam < Λ →
      ∃ B : ℝ → ℝ, ContDiff ℝ ∞ B ∧ HasCompactSupport B ∧ (∀ t ≤ T, B t = 0) ∧
        ∫ t, Real.exp (2 * t) * B t * k (t - tl lam) = 1 ∧
        ∫ t, Real.exp (2 * t) * B t ^ 2 ≤ C * lam ∧
        ∀ G : ℝ → ℝ, Continuous G → HasCompactSupport G →
          (∫ t, Real.exp (2 * t) * G t * k (t - tl lam)) ^ 2
            ≤ C * lam⁻¹ * ∫ t, Real.exp (2 * t) * G t ^ 2 := by
  have hkc : Continuous k := hk.smooth.continuous
  obtain ⟨τ₁, hτ₁⟩ := hk.nonzero
  obtain ⟨b, -, hbc, hbs, hbr, hb1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) (univ_mem : (univ : Set ℝ) ∈ 𝓝 τ₁)
  have hb0 : ∀ τ, 0 ≤ b τ := fun τ => (hbr ⟨τ, rfl⟩).1
  have hbcont : Continuous b := hbs.continuous
  set B₀ : ℝ → ℝ := fun τ => b τ * k τ with hB₀
  have hBs : ContDiff ℝ ∞ B₀ := hbs.mul hk.smooth
  have hBc : HasCompactSupport B₀ := hbc.mul_right
  have hBcont : Continuous B₀ := hBs.continuous
  -- the three constants
  set m₀ := ∫ τ, Real.exp (2 * τ) * B₀ τ * k τ with hm₀
  set m₁ := ∫ τ, Real.exp (2 * τ) * B₀ τ ^ 2 with hm₁
  set m₂ := ∫ τ, Real.exp (2 * τ) * k τ ^ 2 with hm₂
  have hm₀pos : 0 < m₀ := by
    refine Continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero (x := τ₁) (by fun_prop)
      ?_ ?_ ?_
    · exact (hBc.mul_left (f := fun τ => Real.exp (2 * τ))).mul_right
    · intro τ
      change 0 ≤ Real.exp (2 * τ) * B₀ τ * k τ
      have h1 : Real.exp (2 * τ) * B₀ τ * k τ = Real.exp (2 * τ) * (b τ * k τ ^ 2) := by
        simp only [hB₀]; ring
      rw [h1]
      have := hb0 τ
      positivity
    · simp only [hB₀, hb1, one_mul]
      have := Real.exp_pos (2 * τ₁)
      positivity
  have hm₁0 : 0 ≤ m₁ := integral_nonneg fun τ => by positivity
  have hm₂0 : 0 ≤ m₂ := integral_nonneg fun τ => by positivity
  -- a lower bound for the support
  obtain ⟨R, hR⟩ : ∃ R, ∀ τ ≤ R, B₀ τ = 0 := by
    obtain ⟨R, hR⟩ := hBc.isCompact.bddBelow
    refine ⟨R - 1, fun τ hτ => ?_⟩
    by_contra h
    have := hR (subset_tsupport _ (Function.mem_support.2 h))
    linarith
  refine ⟨m₁ / m₀ ^ 2 + m₂ + 1, by positivity, fun T => ⟨Real.exp (-(2 * (T - R))),
    Real.exp_pos _, fun lam hlam hlamT => ?_⟩⟩
  have htl : T - R ≤ tl lam := by
    have h1 : Real.log lam < -(2 * (T - R)) := (Real.log_lt_iff_lt_exp hlam).2 hlamT
    rw [tl]; linarith
  set a := tl lam with ha
  have hli : 0 < lam⁻¹ := inv_pos.2 hlam
  have e0 : lam * lam⁻¹ = 1 := mul_inv_cancel₀ hlam.ne'
  have e0' : m₀⁻¹ * m₀ = 1 := inv_mul_cancel₀ hm₀pos.ne'
  -- change of variables
  have cov : ∀ f : ℝ → ℝ, ∫ t, Real.exp (2 * t) * f (t - a)
      = lam⁻¹ * ∫ τ, Real.exp (2 * τ) * f τ := by
    intro f
    rw [← integral_add_right_eq_self (fun t => Real.exp (2 * t) * f (t - a)) a,
      ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun τ => ?_)
    simp only [add_sub_cancel_right]
    rw [exp_add_tl hlam]; ring
  refine ⟨fun t => lam * m₀⁻¹ * B₀ (t - a), ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact contDiff_const.mul (hBs.comp (contDiff_id.sub contDiff_const))
  · have h1 : HasCompactSupport fun t => B₀ (t - a) :=
      hBc.comp_homeomorph (Homeomorph.subRight a)
    exact h1.mul_left
  · intro t ht
    simp only
    rw [hR _ (by linarith), mul_zero]
  · have c1 : ∫ t, Real.exp (2 * t) * (B₀ (t - a) * k (t - a)) = lam⁻¹ * m₀ := by
      rw [cov fun τ => B₀ τ * k τ, hm₀]
      simp only [mul_assoc]
    calc ∫ t, Real.exp (2 * t) * (lam * m₀⁻¹ * B₀ (t - a)) * k (t - a)
        = lam * m₀⁻¹ * ∫ t, Real.exp (2 * t) * (B₀ (t - a) * k (t - a)) := by
          rw [← integral_const_mul]
          refine integral_congr_ae (Eventually.of_forall fun t => ?_)
          simp only; ring
      _ = 1 := by
          rw [c1]
          linear_combination e0 + lam * lam⁻¹ * e0'
  · have c1 : ∫ t, Real.exp (2 * t) * B₀ (t - a) ^ 2 = lam⁻¹ * m₁ := cov fun τ => B₀ τ ^ 2
    calc ∫ t, Real.exp (2 * t) * (lam * m₀⁻¹ * B₀ (t - a)) ^ 2
        = (lam * m₀⁻¹) ^ 2 * ∫ t, Real.exp (2 * t) * B₀ (t - a) ^ 2 := by
          rw [← integral_const_mul]
          refine integral_congr_ae (Eventually.of_forall fun t => ?_)
          simp only; ring
      _ = m₁ / m₀ ^ 2 * lam := by
          rw [c1, div_eq_mul_inv, ← inv_pow]
          linear_combination (lam * m₀⁻¹ ^ 2 * m₁) * e0
      _ ≤ (m₁ / m₀ ^ 2 + m₂ + 1) * lam := by gcongr; linarith
  · intro G hG hGc
    have i1 : Integrable fun t => (Real.exp t * G t) ^ 2 := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      refine hGc.mono fun t ht => ?_
      rw [Function.mem_support] at ht ⊢
      exact fun h0 => ht (by rw [h0]; ring)
    have e2 : ∀ t, Real.exp t ^ 2 = Real.exp (2 * t) := fun t => by
      rw [← Real.exp_nat_mul]; norm_num
    have i2 : Integrable fun t => (Real.exp t * k (t - a)) ^ 2 := by
      refine (((integrable_exp_mul_sq hk).comp_sub_right a).const_mul lam⁻¹).congr
        (Eventually.of_forall fun t => ?_)
      simp only
      rw [exp_sub_tl hlam, mul_pow, e2]
      linear_combination (Real.exp (2 * t) * k (t - a) ^ 2) * e0
    have i3 : Integrable fun t => (Real.exp t * G t) * (Real.exp t * k (t - a)) := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      exact (hGc.mul_left (f := fun t => Real.exp t)).mul_right
    have key := sq_integral_mul_le i1 i2 i3
    have q1 : ∫ t, (Real.exp t * G t) * (Real.exp t * k (t - a))
        = ∫ t, Real.exp (2 * t) * G t * k (t - a) := by
      refine integral_congr_ae (Eventually.of_forall fun t => ?_)
      simp only; rw [← e2]; ring
    have q2 : ∫ t, (Real.exp t * G t) ^ 2 = ∫ t, Real.exp (2 * t) * G t ^ 2 := by
      refine integral_congr_ae (Eventually.of_forall fun t => ?_)
      simp only; rw [← e2]; ring
    have q3 : ∫ t, (Real.exp t * k (t - a)) ^ 2 = lam⁻¹ * m₂ := by
      rw [hm₂, ← cov fun τ => k τ ^ 2]
      refine integral_congr_ae (Eventually.of_forall fun t => ?_)
      simp only; rw [← e2]; ring
    rw [q1, q2, q3] at key
    have hJ0 : 0 ≤ ∫ t, Real.exp (2 * t) * G t ^ 2 := integral_nonneg fun t => by positivity
    refine key.trans ?_
    calc (∫ t, Real.exp (2 * t) * G t ^ 2) * (lam⁻¹ * m₂)
        = m₂ * lam⁻¹ * ∫ t, Real.exp (2 * t) * G t ^ 2 := by ring
      _ ≤ (m₁ / m₀ ^ 2 + m₂ + 1) * lam⁻¹ * ∫ t, Real.exp (2 * t) * G t ^ 2 := by
          have : 0 ≤ m₁ / m₀ ^ 2 := by positivity
          gcongr; linarith

/-! ### The weak equation for an approximate eigenfunction -/

lemma en6_comm (V : Space → ℝ) (ψ χ : E6 → ℝ) : en6 V ψ χ = en6 V χ ψ := by
  unfold en6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only
  rw [real_inner_comm (∇ ψ z) (∇ χ z)]
  ring

lemma ip6_comm (ψ χ : E6 → ℝ) : ip6 ψ χ = ip6 χ ψ := by
  unfold ip6
  exact integral_congr_ae (Eventually.of_forall fun z => mul_comm _ _)

lemma deriv_zero_of_le {h : ℝ → ℝ} (hh : Differentiable ℝ h) {T : ℝ} (h0 : ∀ t ≤ T, h t = 0) :
    ∀ t ≤ T, deriv h t = 0 := by
  intro t ht
  have h1 : HasDerivWithinAt h (deriv h t) (Iic t) t := (hh t).hasDerivAt.hasDerivWithinAt
  have h2 : HasDerivWithinAt h 0 (Iic t) t :=
    (hasDerivWithinAt_const t (Iic t) (0 : ℝ)).congr (fun x hx => h0 x (le_trans hx ht)) (h0 t ht)
  exact (uniqueDiffWithinAt_Iic t).eq_deriv _ h1 h2

/-- An approximate eigenfunction tested against `Ψ · h (log ‖z‖)`. -/
theorem weak_bound {V : Space → ℝ} (hV : Continuous V) {M : ℝ} (hM0 : 0 ≤ M) {s : ℝ}
    (g : Geom V s) :
    ∃ C, 0 < C ∧ ∀ T, Real.log g.R₀ ≤ T → ∀ lam ψ, ApproxEig V M lam ψ →
      ∀ h : ℝ → ℝ, ContDiff ℝ ∞ h → HasCompactSupport h → (∀ t ≤ T, h t = 0) →
        |∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) *
            (-deriv (deriv h) t - s ^ 2 * h t + lam * Real.exp (2 * t) * h t)) z * ψ z|
          ≤ lam ^ 10 * √(C * ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2)) +
            √(C * ∫ t, Real.exp (-(2 * t)) * (h t ^ 2 + deriv h t ^ 2)) *
              √(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) := by
  obtain ⟨C', hC', form⟩ := g.form_rad_le hV hM0
  have hgC : 0 < g.C := lt_of_lt_of_le one_pos g.C_ge
  refine ⟨C' + 5 * g.C ^ 3, by positivity, ?_⟩
  intro T hT lam ψ hψ h hh hc h0
  have h0' : ∀ t ≤ Real.log g.R₀, h t = 0 := fun t ht => h0 t (ht.trans hT)
  have hχ : (fun z => g.Ψ z * rad h z) ∈ D6 := g.mul_rad_mem hh hc g.log_nonneg h0'
  have hw := g.weak_rad hV hh hc h0' hψ.mem lam
  have hr := hψ.res _ hχ
  have hf := form h hh hc h0'
  rw [en6_comm, ip6_comm] at hr
  -- derivatives
  have hhc : Continuous h := hh.continuous
  have hdc : Continuous (deriv h) := (hh.of_le (by simp : (1 : ℕ∞ω) ≤ ∞)).continuous_deriv le_rfl
  have hdcs : HasCompactSupport (deriv h) := hc.deriv
  have hd0 : ∀ t ≤ T, deriv h t = 0 := deriv_zero_of_le (hh.differentiable (by simp)) h0
  -- the tube term
  set H : ℝ → ℝ := fun t => Real.exp (-(2 * t)) * (|h t| + 2 * |deriv h t|) with hH
  have hHc : Continuous H := by fun_prop
  have hHs : HasCompactSupport H := by
    refine HasCompactSupport.mul_left ?_
    refine HasCompactSupport.add ?_ ?_
    · exact hc.comp_left (g := fun x : ℝ => |x|) abs_zero
    · exact (hdcs.comp_left (g := fun x : ℝ => |x|) abs_zero).mul_left
  have hH0 : ∀ t ≤ T, H t = 0 := by
    intro t ht
    simp only [hH]
    rw [h0 t ht, hd0 t ht]; simp
  have hHnn : ∀ t, 0 ≤ H t := fun t => by positivity
  have hHi : Integrable fun t => Real.exp t * H t ^ 2 * Real.exp t := by
    refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
    refine hHs.mono fun t ht => ?_
    rw [Function.mem_support] at ht ⊢
    exact fun h1 => ht (by rw [h1]; ring)
  have ht := g.tube_cs hHc Real.continuous_exp Real.exp_pos hT hH0 hHi
    hψ.mem.1.continuous hψ.mem.2.1
  have e1 : ∫ z in tube g.a, g.Ψ z * |rad H z| * |ψ z| = ∫ z in tube g.a, g.Ψ z * rad H z * |ψ z| := by
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    change g.Ψ z * |rad H z| * |ψ z| = _
    rw [abs_of_nonneg (show 0 ≤ rad H z from hHnn _)]
  have e2 : ∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / Real.exp (Real.log ‖z‖)
      = ∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖ := by
    refine setIntegral_congr_fun (measurableSet_le measurable_const measurable_norm) fun z hz => ?_
    rw [Real.exp_log (lt_of_lt_of_le (Real.exp_pos T) hz)]
  rw [e1, e2] at ht
  -- the integral of the square
  set J₁ := ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2) with hJ₁
  set J₂ := ∫ t, Real.exp (-(2 * t)) * (h t ^ 2 + deriv h t ^ 2) with hJ₂
  set ε := √(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) with hε
  have hJ₁0 : 0 ≤ J₁ := integral_nonneg fun t => by positivity
  have hJ₂0 : 0 ≤ J₂ := integral_nonneg fun t => by positivity
  have hε0 : 0 ≤ ε := Real.sqrt_nonneg _
  have hJ : ∫ t, Real.exp t * H t ^ 2 * Real.exp t ≤ 5 * J₂ := by
    rw [hJ₂, ← integral_const_mul]
    have i2 : Integrable fun t => 5 * (Real.exp (-(2 * t)) * (h t ^ 2 + deriv h t ^ 2)) := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      refine HasCompactSupport.mul_left (HasCompactSupport.mul_left ?_)
      refine HasCompactSupport.add ?_ ?_
      · exact hc.comp_left (g := fun x : ℝ => x ^ 2) (by norm_num)
      · exact hdcs.comp_left (g := fun x : ℝ => x ^ 2) (by norm_num)
    refine integral_mono hHi i2 fun t => ?_
    simp only [hH]
    have e3 : Real.exp t * Real.exp (-(2 * t)) * Real.exp t = 1 := by
      rw [← Real.exp_add, ← Real.exp_add]; ring_nf; simp
    have e4 : (|h t| + 2 * |deriv h t|) ^ 2 ≤ 5 * (h t ^ 2 + deriv h t ^ 2) := by
      rw [← sq_abs (h t), ← sq_abs (deriv h t)]
      nlinarith [sq_nonneg (2 * |h t| - |deriv h t|)]
    calc Real.exp t * (Real.exp (-(2 * t)) * (|h t| + 2 * |deriv h t|)) ^ 2 * Real.exp t
        = (Real.exp t * Real.exp (-(2 * t)) * Real.exp t) * (Real.exp (-(2 * t)) *
            (|h t| + 2 * |deriv h t|) ^ 2) := by ring
      _ = Real.exp (-(2 * t)) * (|h t| + 2 * |deriv h t|) ^ 2 := by rw [e3, one_mul]
      _ ≤ Real.exp (-(2 * t)) * (5 * (h t ^ 2 + deriv h t ^ 2)) := by gcongr
      _ = _ := by ring
  have hT1 : g.C * ∫ z in tube g.a, g.Ψ z * rad H z * |ψ z| ≤ √((C' + 5 * g.C ^ 3) * J₂) * ε := by
    calc g.C * ∫ z in tube g.a, g.Ψ z * rad H z * |ψ z|
        ≤ g.C * (√(g.C * ∫ t, Real.exp t * H t ^ 2 * Real.exp t) * ε) := by gcongr
      _ ≤ g.C * (√(g.C * (5 * J₂)) * ε) := by gcongr
      _ = √(g.C ^ 2 * (g.C * (5 * J₂))) * ε := by
          rw [Real.sqrt_mul (sq_nonneg g.C) (g.C * (5 * J₂)), Real.sqrt_sq hgC.le]; ring
      _ ≤ √((C' + 5 * g.C ^ 3) * J₂) * ε := by
          refine mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt ?_) hε0
          have : 0 ≤ C' * J₂ := by positivity
          linarith
  have hR1 : lam ^ 10 * √(en6 V (fun z => g.Ψ z * rad h z) (fun z => g.Ψ z * rad h z)
        + (M + 1) * ip6 (fun z => g.Ψ z * rad h z) (fun z => g.Ψ z * rad h z))
      ≤ lam ^ 10 * √((C' + 5 * g.C ^ 3) * J₁) := by
    have : 0 ≤ lam ^ 10 := by positivity
    gcongr
    refine hf.trans ?_
    have : 0 ≤ 5 * g.C ^ 3 * J₁ := by positivity
    linarith
  have hr' := hr.trans hR1
  have hw' := hw.trans hT1
  rw [abs_le] at hr' hw' ⊢
  constructor <;> linarith [hr'.1, hr'.2, hw'.1, hw'.2]

/-- A test function vanishes beyond some radius, expressed in the logarithmic variable. -/
lemma exists_log_support {ψ : E6 → ℝ} (h : HasCompactSupport ψ) :
    ∃ X : ℝ, ∀ z, ψ z ≠ 0 → Real.log ‖z‖ < X := by
  obtain ⟨R, hR⟩ := h.isCompact.isBounded.subset_closedBall 0
  refine ⟨Real.log (max R 1) + 1, fun z hz => ?_⟩
  have h1 : ‖z‖ ≤ max R 1 := by
    have := hR (subset_tsupport _ (Function.mem_support.2 hz))
    rw [mem_closedBall_zero_iff] at this
    exact this.trans (le_max_left _ _)
  rcases eq_or_ne z 0 with rfl | hne
  · have := Real.log_nonneg (le_max_right R 1)
    simp only [norm_zero, Real.log_zero]
    linarith
  · have := Real.log_le_log (norm_pos_iff.2 hne) h1
    linarith

/-- The estimate for right-hand sides orthogonal to the radial solution. -/
theorem orth_bound {V : Space → ℝ} (hV : Continuous V) {M : ℝ} (hM0 : 0 ≤ M) {s : ℝ} (hs : 0 < s)
    (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ C, 0 < C ∧ ∀ T, Real.log g.R₀ ≤ T → ∀ lam ψ, 0 < lam → lam ≤ 1 → ApproxEig V M lam ψ →
      ∀ G : ℝ → ℝ, ContDiff ℝ ∞ G → HasCompactSupport G → (∀ t ≤ T, G t = 0) →
        ∫ t, Real.exp (2 * t) * G t * k (t - tl lam) = 0 →
          |∫ z, ψ z * g.Ψ z * rad G z|
            ≤ C * (√(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) + lam) *
              √(∫ t, Real.exp (2 * t) * G t ^ 2) := by
  obtain ⟨C₁, hC₁, sol⟩ := exists_cut_solution hs hk
  obtain ⟨C₂, hC₂, wk⟩ := weak_bound hV hM0 g
  refine ⟨√(C₂ * C₁), by positivity, ?_⟩
  intro T hT lam ψ hlam hlam1 hψ G hG hGc hG0 hGk
  obtain ⟨X, hX⟩ := exists_log_support hψ.mem.2.1
  obtain ⟨h, hh, hc, h0, heq, b1, b2⟩ :=
    sol T (g.log_nonneg.trans hT) lam hlam hlam1 G hG hGc hG0 hGk X
  have key := wk T hT lam ψ hψ h hh hc h0
  have e1 : ∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) *
      (-deriv (deriv h) t - s ^ 2 * h t + lam * Real.exp (2 * t) * h t)) z * ψ z
      = ∫ z, ψ z * g.Ψ z * rad G z := by
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    by_cases hz : ψ z = 0
    · simp only [hz, mul_zero, zero_mul]
    · have h1 : rad (fun t => Real.exp (-(2 * t)) *
          (-deriv (deriv h) t - s ^ 2 * h t + lam * Real.exp (2 * t) * h t)) z = rad G z :=
        heq _ (hX z hz)
      simp only [h1]; ring
  rw [e1] at key
  set J := ∫ t, Real.exp (2 * t) * G t ^ 2 with hJ
  set ε := √(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) with hε
  have hJ0 : 0 ≤ J := integral_nonneg fun t => by positivity
  have hε0 : 0 ≤ ε := Real.sqrt_nonneg _
  have hli : 0 < lam⁻¹ := inv_pos.2 hlam
  refine key.trans ?_
  calc lam ^ 10 * √(C₂ * ∫ t, (h t ^ 2 * Real.exp (2 * t) + deriv h t ^ 2)) +
        √(C₂ * ∫ t, Real.exp (-(2 * t)) * (h t ^ 2 + deriv h t ^ 2)) * ε
      ≤ lam ^ 10 * √(C₂ * (C₁ * lam⁻¹ ^ 2 * J)) + √(C₂ * (C₁ * J)) * ε := by gcongr
    _ = lam ^ 10 * (√(C₂ * C₁) * lam⁻¹ * √J) + √(C₂ * C₁) * √J * ε := by
        rw [show C₂ * (C₁ * lam⁻¹ ^ 2 * J) = (C₂ * C₁) * lam⁻¹ ^ 2 * J by ring,
          show C₂ * (C₁ * J) = (C₂ * C₁) * J by ring, Real.sqrt_mul (by positivity) J,
          Real.sqrt_mul (by positivity) (lam⁻¹ ^ 2), Real.sqrt_mul (by positivity) J,
          Real.sqrt_sq hli.le]
    _ = √(C₂ * C₁) * (ε + lam ^ 9) * √J := by
        have e0 : lam * lam⁻¹ = 1 := mul_inv_cancel₀ hlam.ne'
        linear_combination (lam ^ 9 * √(C₂ * C₁) * √J) * e0
    _ ≤ √(C₂ * C₁) * (ε + lam) * √J := by
        have : lam ^ 9 ≤ lam := pow_le_of_le_one hlam.le hlam1 (by norm_num)
        gcongr

/-! ### Subtracting the dual function -/

/-- One-dimensional part of the reduction to orthogonal right-hand sides. -/
lemma sub_dual {C₁ lam T : ℝ} (hC₁ : 0 < C₁) (hlam : 0 < lam) {κ B G : ℝ → ℝ} (hκ : Continuous κ)
    (hB : ContDiff ℝ ∞ B) (hBc : HasCompactSupport B) (hB0 : ∀ t ≤ T, B t = 0)
    (hBk : ∫ t, Real.exp (2 * t) * B t * κ t = 1)
    (hBn : ∫ t, Real.exp (2 * t) * B t ^ 2 ≤ C₁ * lam)
    (hG : ContDiff ℝ ∞ G) (hGc : HasCompactSupport G) (hG0 : ∀ t ≤ T, G t = 0) {α : ℝ}
    (hα : ∫ t, Real.exp (2 * t) * G t * κ t = α)
    (hα2 : α ^ 2 ≤ C₁ * lam⁻¹ * ∫ t, Real.exp (2 * t) * G t ^ 2) :
    ContDiff ℝ ∞ (fun t => G t - α * B t) ∧ HasCompactSupport (fun t => G t - α * B t) ∧
      (∀ t ≤ T, G t - α * B t = 0) ∧
      ∫ t, Real.exp (2 * t) * (G t - α * B t) * κ t = 0 ∧
      ∫ t, Real.exp (2 * t) * (G t - α * B t) ^ 2
        ≤ (2 + 2 * C₁ ^ 2) * ∫ t, Real.exp (2 * t) * G t ^ 2 := by
  have hGcont : Continuous G := hG.continuous
  have hBcont : Continuous B := hB.continuous
  refine ⟨hG.sub (contDiff_const.mul hB), hGc.sub hBc.mul_left, ?_, ?_, ?_⟩
  · intro t ht
    rw [hG0 t ht, hB0 t ht]; ring
  · have i1 : Integrable fun t => Real.exp (2 * t) * G t * κ t := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      exact (hGc.mul_left (f := fun t => Real.exp (2 * t))).mul_right
    have i2 : Integrable fun t => Real.exp (2 * t) * B t * κ t := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      exact (hBc.mul_left (f := fun t => Real.exp (2 * t))).mul_right
    calc ∫ t, Real.exp (2 * t) * (G t - α * B t) * κ t
        = ∫ t, (Real.exp (2 * t) * G t * κ t - α * (Real.exp (2 * t) * B t * κ t)) := by
          refine integral_congr_ae (Eventually.of_forall fun t => ?_)
          simp only; ring
      _ = α - α * 1 := by
          rw [integral_sub i1 (i2.const_mul α), integral_const_mul, hBk, hα]
      _ = 0 := by ring
  · have sq0 : (fun x : ℝ => x ^ 2) 0 = 0 := by norm_num
    have i1 : Integrable fun t => Real.exp (2 * t) * G t ^ 2 := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      exact (hGc.comp_left (g := fun x : ℝ => x ^ 2) sq0).mul_left
    have i3 : Integrable fun t => Real.exp (2 * t) * B t ^ 2 := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      exact (hBc.comp_left (g := fun x : ℝ => x ^ 2) sq0).mul_left
    have i2 : Integrable fun t => 2 * (Real.exp (2 * t) * G t ^ 2)
        + 2 * α ^ 2 * (Real.exp (2 * t) * B t ^ 2) := (i1.const_mul 2).add (i3.const_mul _)
    set J := ∫ t, Real.exp (2 * t) * G t ^ 2 with hJ
    have hJ0 : 0 ≤ J := integral_nonneg fun t => by positivity
    have hJB0 : 0 ≤ ∫ t, Real.exp (2 * t) * B t ^ 2 := integral_nonneg fun t => by positivity
    have hli : 0 < lam⁻¹ := inv_pos.2 hlam
    calc ∫ t, Real.exp (2 * t) * (G t - α * B t) ^ 2
        ≤ ∫ t, (2 * (Real.exp (2 * t) * G t ^ 2) + 2 * α ^ 2 * (Real.exp (2 * t) * B t ^ 2)) := by
          refine integral_mono_of_nonneg (Eventually.of_forall fun t => by positivity) i2
            (Eventually.of_forall fun t => ?_)
          have h1 : (G t - α * B t) ^ 2 ≤ 2 * G t ^ 2 + 2 * α ^ 2 * B t ^ 2 := by
            nlinarith [sq_nonneg (G t + α * B t)]
          calc Real.exp (2 * t) * (G t - α * B t) ^ 2
              ≤ Real.exp (2 * t) * (2 * G t ^ 2 + 2 * α ^ 2 * B t ^ 2) := by gcongr
            _ = _ := by ring
      _ = 2 * J + 2 * α ^ 2 * ∫ t, Real.exp (2 * t) * B t ^ 2 := by
          rw [integral_add (i1.const_mul 2) (i3.const_mul _), integral_const_mul,
            integral_const_mul]
      _ ≤ 2 * J + 2 * (C₁ * lam⁻¹ * J) * (C₁ * lam) := by gcongr
      _ = (2 + 2 * C₁ ^ 2) * J := by
          have e0 : lam * lam⁻¹ = 1 := mul_inv_cancel₀ hlam.ne'
          linear_combination (2 * C₁ ^ 2 * J) * e0

/-- Integrability of the pairing. -/
lemma pairing_integrable {V : Space → ℝ} {s : ℝ} (g : Geom V s) {ψ : E6 → ℝ} (hψ : ψ ∈ D6) {T : ℝ}
    (hT0 : 0 ≤ T) {G : ℝ → ℝ} (hG : ContDiff ℝ ∞ G) (hG0 : ∀ t ≤ T, G t = 0) :
    Integrable fun z => ψ z * g.Ψ z * rad G z := by
  have hr : Continuous (rad G) := (rad_contDiff (n := ⊤) hG hT0 hG0).continuous
  have h1 : HasCompactSupport fun z => ψ z * g.Ψ z := hψ.2.1.mul_right
  exact ((hψ.1.continuous.mul g.smoothΨ.continuous).mul hr).integrable_of_hasCompactSupport
    h1.mul_right

/-- The pairing of a normalized function with a radial multiple of `Ψ`. -/
lemma pairing_le {V : Space → ℝ} {s : ℝ} (g : Geom V s) {ψ : E6 → ℝ} (hψ : ψ ∈ D6)
    (hn : ip6 ψ ψ = 1) {T : ℝ} (hT : Real.log g.R₀ ≤ T) {B : ℝ → ℝ} (hB : Continuous B)
    (hBc : HasCompactSupport B) (hB0 : ∀ t ≤ T, B t = 0) :
    |∫ z, ψ z * g.Ψ z * rad B z| ≤ √((g.v + g.C) * ∫ t, Real.exp (2 * t) * B t ^ 2) := by
  have hv := g.v_pos
  have hgC : 0 < g.C := lt_of_lt_of_le one_pos g.C_ge
  have sq0 : (fun x : ℝ => x ^ 2) 0 = 0 := by norm_num
  have iB : Integrable fun t => B t ^ 2 * Real.exp (2 * t) := by
    refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
    exact (hBc.comp_left (g := fun x : ℝ => x ^ 2) sq0).mul_right
  have h1 := g.rad_cs hB hT hB0 iB hψ.1.continuous hψ.2.1
  have h2 : |∫ z, ψ z * g.Ψ z * rad B z| ≤ ∫ z, g.Ψ z * |rad B z| * |ψ z| := by
    refine abs_integral_le_integral_abs.trans (le_of_eq ?_)
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only
    rw [abs_mul, abs_mul, abs_of_pos (g.posΨ z)]; ring
  have h3 : ∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 ≤ 1 := by
    have hc2 : HasCompactSupport fun z => ψ z ^ 2 := by
      refine hψ.2.1.mono fun z hz => ?_
      rw [Function.mem_support] at hz ⊢
      exact fun h0 => hz (by rw [h0]; norm_num)
    have i1 : Integrable fun z => ψ z ^ 2 :=
      (hψ.1.continuous.pow 2).integrable_of_hasCompactSupport hc2
    calc ∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 ≤ ∫ z, ψ z ^ 2 :=
          setIntegral_le_integral i1 (Eventually.of_forall fun z => sq_nonneg _)
      _ = ip6 ψ ψ := by
          unfold ip6
          exact integral_congr_ae (Eventually.of_forall fun z => sq (ψ z))
      _ = 1 := hn
  have h4 : ∫ t, B t ^ 2 * Real.exp (2 * t) = ∫ t, Real.exp (2 * t) * B t ^ 2 :=
    integral_congr_ae (Eventually.of_forall fun t => mul_comm _ _)
  rw [h4] at h1
  have hJ0 : 0 ≤ ∫ t, Real.exp (2 * t) * B t ^ 2 := integral_nonneg fun t => by positivity
  calc |∫ z, ψ z * g.Ψ z * rad B z|
      ≤ √((g.v + g.C) * ∫ t, Real.exp (2 * t) * B t ^ 2)
          * √(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2) := h2.trans h1
    _ ≤ √((g.v + g.C) * ∫ t, Real.exp (2 * t) * B t ^ 2) * √1 := by gcongr
    _ = _ := by rw [Real.sqrt_one, mul_one]

end Duality

theorem duality {V : Space → ℝ} (hV : IsCritical V) {M : ℝ} (hM : ∀ x, -M ≤ 3 * V x) (hM0 : 0 ≤ M)
    {s : ℝ} (hs : 0 < s) (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ C₃, 0 < C₃ ∧ ∀ T, Real.log g.R₀ ≤ T → ∃ Λ, 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ →
      ApproxEig V M lam ψ → ∃ c : ℝ, |c| ≤ C₃ * √lam ∧
        ∀ G : ℝ → ℝ, ContDiff ℝ ∞ G → HasCompactSupport G → (∀ t ≤ T, G t = 0) →
          |(∫ z, ψ z * g.Ψ z * rad G z)
              - c * g.v * ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)|
            ≤ C₃ * (√(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) + lam) *
              √(∫ t, Real.exp (2 * t) * G t ^ 2) := by
  have _ := hM
  have hVc : Continuous V := hV.smooth.continuous
  obtain ⟨C₁, hC₁, dual⟩ := Duality.exists_dual hk
  obtain ⟨C₂, hC₂, orth⟩ := Duality.orth_bound hVc hM0 hs g hk
  have hv := g.v_pos
  have hgC : 0 < g.C := lt_of_lt_of_le one_pos g.C_ge
  have hkc : Continuous k := hk.smooth.continuous
  refine ⟨C₂ * √(2 + 2 * C₁ ^ 2) + g.v⁻¹ * √((g.v + g.C) * C₁), by positivity, ?_⟩
  intro T hT
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  obtain ⟨Λ, hΛ, dualT⟩ := dual T
  refine ⟨min Λ 1, lt_min hΛ one_pos, fun lam ψ hlam hlamΛ hψ => ?_⟩
  have hlam1 : lam ≤ 1 := hlamΛ.le.trans (min_le_right _ _)
  obtain ⟨B, hB, hBc, hB0, hBk, hBn, hpair⟩ := dualT lam hlam (hlamΛ.trans_le (min_le_left _ _))
  -- the pairing with the dual function
  set p := ∫ z, ψ z * g.Ψ z * rad B z with hp
  have hp1 : |p| ≤ √((g.v + g.C) * C₁) * √lam := by
    refine (Duality.pairing_le g hψ.mem hψ.norm hT hB.continuous hBc hB0).trans ?_
    rw [← Real.sqrt_mul (by positivity), mul_assoc]
    gcongr
  refine ⟨g.v⁻¹ * p, ?_, fun G hG hGc hG0 => ?_⟩
  · rw [abs_mul, abs_of_pos (inv_pos.2 hv)]
    calc g.v⁻¹ * |p| ≤ g.v⁻¹ * (√((g.v + g.C) * C₁) * √lam) := by gcongr
      _ ≤ (C₂ * √(2 + 2 * C₁ ^ 2) + g.v⁻¹ * √((g.v + g.C) * C₁)) * √lam := by
          have : 0 ≤ C₂ * √(2 + 2 * C₁ ^ 2) * √lam := by positivity
          linarith
  · set α := ∫ t, Real.exp (2 * t) * G t * k (t - tl lam) with hα
    obtain ⟨hDs, hDc, hD0, hDk, hDn⟩ := Duality.sub_dual hC₁ hlam (κ := fun t => k (t - tl lam))
      (by fun_prop) hB hBc hB0 hBk hBn hG hGc hG0 hα.symm (hpair G hG.continuous hGc)
    have key := orth T hT lam ψ hlam hlam1 hψ _ hDs hDc hD0 hDk
    have e1 : ∫ z, ψ z * g.Ψ z * rad (fun t => G t - α * B t) z
        = (∫ z, ψ z * g.Ψ z * rad G z) - g.v⁻¹ * p * g.v * α := by
      calc ∫ z, ψ z * g.Ψ z * rad (fun t => G t - α * B t) z
          = ∫ z, (ψ z * g.Ψ z * rad G z - α * (ψ z * g.Ψ z * rad B z)) := by
            refine integral_congr_ae (Eventually.of_forall fun z => ?_)
            simp only [rad]; ring
        _ = (∫ z, ψ z * g.Ψ z * rad G z) - α * p := by
            rw [integral_sub (Duality.pairing_integrable g hψ.mem hT0 hG hG0)
              ((Duality.pairing_integrable g hψ.mem hT0 hB hB0).const_mul α), integral_const_mul]
        _ = _ := by
            have e0 : g.v⁻¹ * g.v = 1 := inv_mul_cancel₀ hv.ne'
            linear_combination (α * p) * e0
    rw [e1] at key
    set J := ∫ t, Real.exp (2 * t) * G t ^ 2 with hJ
    set ε := √(∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) with hε
    have hJ0 : 0 ≤ J := integral_nonneg fun t => by positivity
    have hε0 : 0 ≤ ε := Real.sqrt_nonneg _
    refine key.trans ?_
    calc C₂ * (ε + lam) * √(∫ t, Real.exp (2 * t) * (G t - α * B t) ^ 2)
        ≤ C₂ * (ε + lam) * √((2 + 2 * C₁ ^ 2) * J) := by gcongr
      _ = C₂ * √(2 + 2 * C₁ ^ 2) * (ε + lam) * √J := by
          rw [Real.sqrt_mul (by positivity)]; ring
      _ ≤ (C₂ * √(2 + 2 * C₁ ^ 2) + g.v⁻¹ * √((g.v + g.C) * C₁)) * (ε + lam) * √J := by
          have h1 : 0 ≤ g.v⁻¹ * √((g.v + g.C) * C₁) := by positivity
          refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right ?_ ?_) (Real.sqrt_nonneg _)
          · linarith
          · linarith

end Efimov

end


section

/-! Properties of the model functions `Ψ · k(log ‖z‖ - tl lam)`: membership, size, overlaps, and the
equations they satisfy.

Outline. All one-dimensional estimates are pointwise bounds by a moment `exp (a τ) * wt τ` of the
weight `wt τ = exp (-exp τ / 2)`, where `τ = t - tl lam`. On the set `t ≥ 3 * tl lam` of the outer
cutoff the factor `exp (9 (t - 3 tl lam)) ≥ 1` is inserted, which turns into `lam ^ 9`. On the set
`t ≤ T + 1` of the inner cutoff `t` is bounded. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace ModelFun

/-! ### The smooth transition function -/

lemma st_contDiff : ContDiff ℝ ∞ Real.smoothTransition := Real.smoothTransition.contDiff

lemma st1_contDiff : ContDiff ℝ ∞ (deriv Real.smoothTransition) :=
  (contDiff_infty_iff_deriv.mp st_contDiff).2

lemma st2_contDiff : ContDiff ℝ ∞ (deriv (deriv Real.smoothTransition)) :=
  (contDiff_infty_iff_deriv.mp st1_contDiff).2

lemma st1_left {x : ℝ} (hx : x ≤ 0) : deriv Real.smoothTransition x = 0 := by
  have h : IsLocalMin Real.smoothTransition x := Eventually.of_forall fun y => by
    rw [Real.smoothTransition.zero_of_nonpos hx]; exact Real.smoothTransition.nonneg y
  exact h.deriv_eq_zero

lemma st1_right {x : ℝ} (hx : 1 ≤ x) : deriv Real.smoothTransition x = 0 := by
  have h : IsLocalMax Real.smoothTransition x := Eventually.of_forall fun y => by
    rw [Real.smoothTransition.one_of_one_le hx]; exact Real.smoothTransition.le_one y
  exact h.deriv_eq_zero

lemma st2_left {x : ℝ} (hx : x ≤ 0) : deriv (deriv Real.smoothTransition) x = 0 := by
  have hcl : IsClosed {x | deriv (deriv Real.smoothTransition) x = 0} :=
    isClosed_eq st2_contDiff.continuous continuous_const
  have hsub : Iio (0 : ℝ) ⊆ {x | deriv (deriv Real.smoothTransition) x = 0} := by
    intro y hy
    have h : deriv Real.smoothTransition =ᶠ[𝓝 y] fun _ => 0 := by
      filter_upwards [Iio_mem_nhds hy] with z hz
      exact st1_left (le_of_lt hz)
    simpa using h.deriv_eq
  have h2 := hcl.closure_subset_iff.2 hsub
  rw [closure_Iio] at h2
  exact h2 hx

lemma st2_right {x : ℝ} (hx : 1 ≤ x) : deriv (deriv Real.smoothTransition) x = 0 := by
  have hcl : IsClosed {x | deriv (deriv Real.smoothTransition) x = 0} :=
    isClosed_eq st2_contDiff.continuous continuous_const
  have hsub : Ioi (1 : ℝ) ⊆ {x | deriv (deriv Real.smoothTransition) x = 0} := by
    intro y hy
    have h : deriv Real.smoothTransition =ᶠ[𝓝 y] fun _ => 0 := by
      filter_upwards [Ioi_mem_nhds hy] with z hz
      exact st1_right (le_of_lt hz)
    simpa using h.deriv_eq
  have h2 := hcl.closure_subset_iff.2 hsub
  rw [closure_Ioi] at h2
  exact h2 hx

lemma st_bound : ∃ B, 1 ≤ B ∧ ∀ x, |deriv Real.smoothTransition x| ≤ B ∧
    |deriv (deriv Real.smoothTransition) x| ≤ B := by
  obtain ⟨B1, h1⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).exists_bound_of_continuousOn
    st1_contDiff.continuous.continuousOn
  obtain ⟨B2, h2⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).exists_bound_of_continuousOn
    st2_contDiff.continuous.continuousOn
  refine ⟨max 1 (max B1 B2), le_max_left _ _, fun x => ?_⟩
  have h0 : (0 : ℝ) ≤ max 1 (max B1 B2) := zero_le_one.trans (le_max_left _ _)
  rcases le_total x 0 with hx | hx
  · rw [st1_left hx, st2_left hx, abs_zero]; exact ⟨h0, h0⟩
  rcases le_total 1 x with hx' | hx'
  · rw [st1_right hx', st2_right hx', abs_zero]; exact ⟨h0, h0⟩
  · exact ⟨(h1 x ⟨hx, hx'⟩).trans ((le_max_left _ _).trans (le_max_right _ _)),
      (h2 x ⟨hx, hx'⟩).trans ((le_max_right _ _).trans (le_max_right _ _))⟩

/-! ### The weight controlling the decaying solution -/

/-- The decaying weight `exp (-exp τ / 2)`. -/
noncomputable def wt (τ : ℝ) : ℝ := Real.exp (-Real.exp τ / 2)

lemma wt_pos (τ : ℝ) : 0 < wt τ := Real.exp_pos _

lemma wt_le_one (τ : ℝ) : wt τ ≤ 1 := by
  refine Real.exp_le_one_iff.mpr ?_
  have := Real.exp_pos τ
  linarith

lemma wt_sq_le (τ : ℝ) : wt τ ^ 2 ≤ wt τ := by
  have h1 := wt_pos τ
  have h2 := wt_le_one τ
  nlinarith

lemma wt_continuous : Continuous wt := by unfold wt; fun_prop

lemma exp_mul_wt_le {a : ℝ} {n : ℕ} (hn : a + 1 ≤ n) {τ : ℝ} (hτ : 0 ≤ τ) :
    Real.exp (a * τ) * wt τ ≤ (2 ^ n * (n.factorial : ℝ)) * Real.exp (-τ) := by
  have h1 : Real.exp (a * τ) ≤ Real.exp (-τ) * Real.exp τ ^ n := by
    rw [← Real.exp_nat_mul, ← Real.exp_add]
    apply Real.exp_le_exp.2
    nlinarith
  have h2 := Real.pow_div_factorial_le_exp (Real.exp τ / 2) (by positivity) n
  have h3 : Real.exp τ ^ n ≤ 2 ^ n * (n.factorial : ℝ) * Real.exp (Real.exp τ / 2) := by
    rw [div_pow, div_div, div_le_iff₀ (by positivity)] at h2
    linarith
  have h4 : Real.exp (Real.exp τ / 2) * wt τ = 1 := by
    rw [wt, ← Real.exp_add]; ring_nf; simp
  have h5 := wt_pos τ
  calc Real.exp (a * τ) * wt τ ≤ (Real.exp (-τ) * Real.exp τ ^ n) * wt τ := by gcongr
    _ ≤ (Real.exp (-τ) * (2 ^ n * (n.factorial : ℝ) * Real.exp (Real.exp τ / 2))) * wt τ := by
        gcongr
    _ = (2 ^ n * (n.factorial : ℝ)) * Real.exp (-τ) * (Real.exp (Real.exp τ / 2) * wt τ) := by ring
    _ = _ := by rw [h4, mul_one]

lemma integrable_exp_wt {a : ℝ} (ha : 0 < a) :
    Integrable (fun τ => Real.exp (a * τ) * wt τ) := by
  obtain ⟨n, hn⟩ := exists_nat_ge (a + 1)
  have hc : Continuous (fun τ : ℝ => Real.exp (a * τ) * wt τ) := by
    have := wt_continuous
    fun_prop
  rw [← integrableOn_univ, ← Iic_union_Ioi (a := (0 : ℝ))]
  refine IntegrableOn.union ?_ ?_
  · refine Integrable.mono' (integrableOn_exp_mul_Iic (a := a) ha 0)
      hc.aestronglyMeasurable (ae_of_all _ fun τ => ?_)
    have h := wt_pos τ
    rw [Real.norm_of_nonneg (by positivity)]
    exact mul_le_of_le_one_right (Real.exp_pos _).le (wt_le_one τ)
  · refine Integrable.mono' ((integrableOn_exp_mul_Ioi (a := -1) (by norm_num) 0).const_mul
      (2 ^ n * (n.factorial : ℝ))) hc.aestronglyMeasurable
      ((ae_restrict_mem measurableSet_Ioi).mono fun τ hτ => ?_)
    have h := wt_pos τ
    rw [Real.norm_of_nonneg (by positivity)]
    have h2 := exp_mul_wt_le hn (le_of_lt (mem_Ioi.1 hτ))
    rwa [show -τ = -1 * τ by ring] at h2

lemma integrable_exp_neg_abs : Integrable (fun τ : ℝ => Real.exp (-|τ|)) := by
  rw [← integrableOn_univ, ← Iic_union_Ioi (a := (0 : ℝ))]
  refine IntegrableOn.union ?_ ?_
  · refine (integrableOn_exp_mul_Iic (a := 1) (by norm_num) 0).congr_fun (fun τ hτ => ?_)
      measurableSet_Iic
    simp only [abs_of_nonpos (mem_Iic.1 hτ)]; simp
  · refine (integrableOn_exp_mul_Ioi (a := -1) (by norm_num) 0).congr_fun (fun τ hτ => ?_)
      measurableSet_Ioi
    simp only [abs_of_pos (mem_Ioi.1 hτ)]; simp

/-- The moments of the weight. -/
noncomputable def mom (a : ℝ) : ℝ := ∫ τ, Real.exp (a * τ) * wt τ

lemma mom_nonneg (a : ℝ) : 0 ≤ mom a :=
  integral_nonneg fun τ => mul_nonneg (Real.exp_pos _).le (wt_pos τ).le

/-! ### The length scale -/

lemma exp_two_tl {lam : ℝ} (h : 0 < lam) : Real.exp (2 * tl lam) = lam⁻¹ := by
  rw [tl, show 2 * (-Real.log lam / 2) = -Real.log lam by ring, Real.exp_neg, Real.exp_log h]

lemma exp_mul_tl {lam : ℝ} (h : 0 < lam) (a : ℝ) :
    Real.exp (-(a * tl lam)) = lam ^ (a / 2 : ℝ) := by
  rw [tl, Real.rpow_def_of_pos h]; congr 1; ring

lemma lam_mul_exp {lam : ℝ} (h : 0 < lam) (t : ℝ) :
    lam * Real.exp (2 * t) = Real.exp (2 * (t - tl lam)) := by
  rw [mul_sub, Real.exp_sub, exp_two_tl h]; field_simp

lemma tl_nonneg {lam : ℝ} (h : 0 < lam) (h1 : lam ≤ 1) : 0 ≤ tl lam := by
  have := Real.log_nonpos h.le h1
  rw [tl]; linarith

lemma tl_anti {lam lam' : ℝ} (h : 0 < lam') (h1 : lam' ≤ lam) : tl lam ≤ tl lam' := by
  have := Real.log_le_log h h1
  rw [tl, tl]; linarith

lemma le_tl {lam T : ℝ} (h : 0 < lam) (h1 : lam ≤ Real.exp (-(2 * T))) : T ≤ tl lam := by
  have := (Real.log_le_iff_le_exp h).2 h1
  rw [tl]; linarith

variable {V : Space → ℝ} {s : ℝ} {k : ℝ → ℝ}

/-! ### Derivatives of the profile -/

lemma hasDerivAt_k (hk : IsRadialSol s k) (τ : ℝ) : HasDerivAt k (deriv k τ) τ :=
  (hk.smooth.differentiable (by simp) τ).hasDerivAt

lemma hasDerivAt_dk (hk : IsRadialSol s k) (τ : ℝ) :
    HasDerivAt (deriv k) ((Real.exp (2 * τ) - s ^ 2) * k τ) τ := by
  rw [← hk.ode τ]
  have : ContDiff ℝ ∞ (deriv k) := (contDiff_infty_iff_deriv.mp hk.smooth).2
  exact (this.differentiable (by simp) τ).hasDerivAt

lemma dk_continuous (hk : IsRadialSol s k) : Continuous (deriv k) :=
  (contDiff_infty_iff_deriv.mp hk.smooth).2.continuous

lemma hasDerivAt_st (x : ℝ) :
    HasDerivAt Real.smoothTransition (deriv Real.smoothTransition x) x :=
  (st_contDiff.differentiable (by simp) x).hasDerivAt

lemma hasDerivAt_st1 (x : ℝ) :
    HasDerivAt (deriv Real.smoothTransition) (deriv (deriv Real.smoothTransition) x) x :=
  (st1_contDiff.differentiable (by simp) x).hasDerivAt

lemma hasDerivAt_trip {a b c : ℝ → ℝ} {a' b' c' T u w t : ℝ} (ha : HasDerivAt a a' (t - T))
    (hb : HasDerivAt b b' (t - u)) (hc : HasDerivAt c c' (w - t)) :
    HasDerivAt (fun t => a (t - T) * b (t - u) * c (w - t))
      (a' * b (t - u) * c (w - t) + a (t - T) * b' * c (w - t) - a (t - T) * b (t - u) * c') t := by
  have h1 := ha.comp_sub_const t T
  have h2 := hb.comp_sub_const t u
  have h3 := hc.comp_const_sub w t
  refine ((h1.mul h2).mul h3).congr_deriv ?_
  simp only [Pi.mul_apply]
  ring

lemma prof_contDiff (hk : IsRadialSol s k) (T lam : ℝ) : ContDiff ℝ ∞ (prof k T lam) := by
  unfold prof
  exact ((st_contDiff.comp (contDiff_id.sub contDiff_const)).mul
    (hk.smooth.comp (contDiff_id.sub contDiff_const))).mul
    (st_contDiff.comp (contDiff_const.sub contDiff_id))

lemma prof_zero_left {T lam t : ℝ} (h : t ≤ T) : prof k T lam t = 0 := by
  rw [prof, Real.smoothTransition.zero_of_nonpos (sub_nonpos.2 h), zero_mul, zero_mul]

lemma prof_zero_right {T lam t : ℝ} (h : 2 + 3 * tl lam ≤ t) : prof k T lam t = 0 := by
  rw [prof, Real.smoothTransition.zero_of_nonpos (sub_nonpos.2 h), mul_zero]

lemma prof_compact (k : ℝ → ℝ) (T lam : ℝ) : HasCompactSupport (prof k T lam) := by
  refine HasCompactSupport.intro (isCompact_Icc (a := T) (b := 2 + 3 * tl lam)) fun t ht => ?_
  rw [mem_Icc, not_and_or, not_le, not_le] at ht
  rcases ht with h | h
  · exact prof_zero_left h.le
  · exact prof_zero_right h.le

lemma deriv_prof (hk : IsRadialSol s k) (T lam t : ℝ) : deriv (prof k T lam) t =
    deriv Real.smoothTransition (t - T) * k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      + Real.smoothTransition (t - T) * deriv k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      - Real.smoothTransition (t - T) * k (t - tl lam) *
        deriv Real.smoothTransition (2 + 3 * tl lam - t) :=
  (hasDerivAt_trip (hasDerivAt_st _) (hasDerivAt_k hk _) (hasDerivAt_st _)).deriv

lemma deriv2_prof (hk : IsRadialSol s k) (T lam t : ℝ) : deriv (deriv (prof k T lam)) t =
    (deriv (deriv Real.smoothTransition) (t - T) * k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      + deriv Real.smoothTransition (t - T) * deriv k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      - deriv Real.smoothTransition (t - T) * k (t - tl lam) *
        deriv Real.smoothTransition (2 + 3 * tl lam - t))
    + (deriv Real.smoothTransition (t - T) * deriv k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      + Real.smoothTransition (t - T) *
        ((Real.exp (2 * (t - tl lam)) - s ^ 2) * k (t - tl lam)) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      - Real.smoothTransition (t - T) * deriv k (t - tl lam) *
        deriv Real.smoothTransition (2 + 3 * tl lam - t))
    - (deriv Real.smoothTransition (t - T) * k (t - tl lam) *
        deriv Real.smoothTransition (2 + 3 * tl lam - t)
      + Real.smoothTransition (t - T) * deriv k (t - tl lam) *
        deriv Real.smoothTransition (2 + 3 * tl lam - t)
      - Real.smoothTransition (t - T) * k (t - tl lam) *
        deriv (deriv Real.smoothTransition) (2 + 3 * tl lam - t)) := by
  have e : deriv (prof k T lam) = fun t =>
    deriv Real.smoothTransition (t - T) * k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      + Real.smoothTransition (t - T) * deriv k (t - tl lam) *
        Real.smoothTransition (2 + 3 * tl lam - t)
      - Real.smoothTransition (t - T) * k (t - tl lam) *
        deriv Real.smoothTransition (2 + 3 * tl lam - t) := funext fun t => deriv_prof hk T lam t
  rw [e]
  exact (((hasDerivAt_trip (hasDerivAt_st1 _) (hasDerivAt_k hk _) (hasDerivAt_st _)).add
    (hasDerivAt_trip (hasDerivAt_st _) (hasDerivAt_dk hk _) (hasDerivAt_st _))).sub
    (hasDerivAt_trip (hasDerivAt_st _) (hasDerivAt_k hk _) (hasDerivAt_st1 _))).deriv

/-- The defect of the equation produced by the inner cutoff. -/
noncomputable def near (k : ℝ → ℝ) (T lam t : ℝ) : ℝ :=
  deriv (deriv Real.smoothTransition) (t - T) * k (t - tl lam)
    + 2 * deriv Real.smoothTransition (t - T) * deriv k (t - tl lam)

/-- The defect of the equation produced by the outer cutoff. -/
noncomputable def far (k : ℝ → ℝ) (lam t : ℝ) : ℝ :=
  deriv (deriv Real.smoothTransition) (2 + 3 * tl lam - t) * k (t - tl lam)
    - 2 * deriv Real.smoothTransition (2 + 3 * tl lam - t) * deriv k (t - tl lam)

lemma near_continuous (hk : IsRadialSol s k) (T lam : ℝ) : Continuous (near k T lam) := by
  have h1 := hk.smooth.continuous
  have h2 := dk_continuous hk
  have h3 := st1_contDiff.continuous
  have h4 := st2_contDiff.continuous
  unfold near
  fun_prop

lemma far_continuous (hk : IsRadialSol s k) (lam : ℝ) : Continuous (far k lam) := by
  have h1 := hk.smooth.continuous
  have h2 := dk_continuous hk
  have h3 := st1_contDiff.continuous
  have h4 := st2_contDiff.continuous
  unfold far
  fun_prop

lemma near_zero_left {T lam t : ℝ} (h : t ≤ T) : near k T lam t = 0 := by
  rw [near, st1_left (sub_nonpos.2 h), st2_left (sub_nonpos.2 h)]; ring

lemma near_zero_right {T lam t : ℝ} (h : T + 1 ≤ t) : near k T lam t = 0 := by
  rw [near, st1_right (by linarith), st2_right (by linarith)]; ring

lemma far_zero_left {lam t : ℝ} (h : t ≤ 3 * tl lam + 1) : far k lam t = 0 := by
  rw [far, st1_right (by linarith), st2_right (by linarith)]; ring

/-- The equation satisfied by the profile. -/
lemma prof_defect (hk : IsRadialSol s k) {T lam : ℝ} (hlam : 0 < lam) (hT : T ≤ 3 * tl lam)
    (t : ℝ) : -deriv (deriv (prof k T lam)) t - s ^ 2 * prof k T lam t
      + lam * Real.exp (2 * t) * prof k T lam t = -near k T lam t - far k lam t := by
  rw [deriv2_prof hk, lam_mul_exp hlam, prof, near, far]
  rcases le_total t (T + 1) with h | h
  · rw [st1_right (x := 2 + 3 * tl lam - t) (by linarith),
      st2_right (x := 2 + 3 * tl lam - t) (by linarith),
      Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam - t) (by linarith)]
    ring
  · rw [st1_right (x := t - T) (by linarith), st2_right (x := t - T) (by linarith),
      Real.smoothTransition.one_of_one_le (x := t - T) (by linarith)]
    ring

/-! ### Bounds -/

lemma prof_abs_le (T lam t : ℝ) : |prof k T lam t| ≤ |k (t - tl lam)| := by
  rw [prof, abs_mul, abs_mul, abs_of_nonneg (Real.smoothTransition.nonneg _),
    abs_of_nonneg (Real.smoothTransition.nonneg _)]
  have h1 := Real.smoothTransition.le_one (t - T)
  have h2 := Real.smoothTransition.le_one (2 + 3 * tl lam - t)
  have h3 := Real.smoothTransition.nonneg (t - T)
  have h4 := Real.smoothTransition.nonneg (2 + 3 * tl lam - t)
  have h5 := abs_nonneg (k (t - tl lam))
  calc _ ≤ 1 * |k (t - tl lam)| * 1 := by gcongr
    _ = _ := by ring

lemma deriv_prof_abs_le (hk : IsRadialSol s k) {B : ℝ}
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (T lam t : ℝ) :
    |deriv (prof k T lam) t| ≤ 2 * B * |k (t - tl lam)| + |deriv k (t - tl lam)| := by
  rw [deriv_prof hk]
  have h1 := Real.smoothTransition.le_one (t - T)
  have h2 := Real.smoothTransition.le_one (2 + 3 * tl lam - t)
  have h3 := Real.smoothTransition.nonneg (t - T)
  have h4 := Real.smoothTransition.nonneg (2 + 3 * tl lam - t)
  have hB0 : 0 ≤ B := (abs_nonneg _).trans (hB 0).1
  have a1 : |deriv Real.smoothTransition (t - T) * k (t - tl lam) *
      Real.smoothTransition (2 + 3 * tl lam - t)| ≤ B * |k (t - tl lam)| * 1 := by
    rw [abs_mul, abs_mul, abs_of_nonneg h4]
    gcongr
    exact (hB _).1
  have a2 : |Real.smoothTransition (t - T) * deriv k (t - tl lam) *
      Real.smoothTransition (2 + 3 * tl lam - t)| ≤ 1 * |deriv k (t - tl lam)| * 1 := by
    rw [abs_mul, abs_mul, abs_of_nonneg h4, abs_of_nonneg h3]
    gcongr
  have a3 : |Real.smoothTransition (t - T) * k (t - tl lam) *
      deriv Real.smoothTransition (2 + 3 * tl lam - t)| ≤ 1 * |k (t - tl lam)| * B := by
    rw [abs_mul, abs_mul, abs_of_nonneg h3]
    gcongr
    exact (hB _).1
  refine (abs_sub _ _).trans ?_
  refine (add_le_add (abs_add_le _ _) le_rfl).trans ?_
  linarith

lemma deriv_prof_zero_left (hk : IsRadialSol s k) {T lam t : ℝ} (h : t ≤ T) :
    deriv (prof k T lam) t = 0 := by
  rw [deriv_prof hk, st1_left (sub_nonpos.2 h),
    Real.smoothTransition.zero_of_nonpos (sub_nonpos.2 h)]
  ring

lemma far_abs_le {B K : ℝ}
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ) (lam t : ℝ) :
    |far k lam t| ≤ 3 * B * K * wt (t - tl lam) := by
  have hB0 : 0 ≤ B := (abs_nonneg _).trans (hB 0).1
  obtain ⟨b1, b2⟩ := hB (2 + 3 * tl lam - t)
  obtain ⟨k1, k2⟩ := hK (t - tl lam)
  rw [far]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_mul, abs_mul, abs_two]
  calc _ ≤ B * (K * wt (t - tl lam)) + 2 * B * (K * wt (t - tl lam)) := by gcongr
    _ = _ := by ring

/-- The outer defect is smaller than any power of `lam`; the ninth power is enough here. -/
lemma far_sq_le {B K : ℝ}
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ) {lam : ℝ} (h0 : 0 < lam)
    (h1 : lam ≤ 1) (t : ℝ) :
    (Real.exp (-(2 * t)) * far k lam t) ^ 2 * Real.exp (2 * t) ≤
      lam ^ 9 * (3 * B * K) ^ 2 * (Real.exp (9 * (t - tl lam)) * wt (t - tl lam)) := by
  have hw := wt_pos (t - tl lam)
  rcases le_total t (3 * tl lam + 1) with h | h
  · rw [far_zero_left h, mul_zero, zero_pow two_ne_zero, zero_mul]
    positivity
  · have ht := tl_nonneg h0 h1
    have e1 : (Real.exp (-(2 * t)) * far k lam t) ^ 2 * Real.exp (2 * t)
        = Real.exp (-(2 * t)) * far k lam t ^ 2 := by
      have : Real.exp (-(2 * t)) * Real.exp (2 * t) = 1 := by rw [← Real.exp_add]; simp
      linear_combination (Real.exp (-(2 * t)) * far k lam t ^ 2) * this
    have e2 : lam ^ 9 = Real.exp (-(18 * tl lam)) := by
      rw [exp_mul_tl h0, show (18 / 2 : ℝ) = ((9 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    have e3 : (1 : ℝ) ≤ lam ^ 9 * Real.exp (9 * (t - tl lam)) := by
      rw [e2, ← Real.exp_add]
      apply Real.one_le_exp
      linarith
    have e4 : Real.exp (-(2 * t)) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
    have e5 : far k lam t ^ 2 ≤ (3 * B * K) ^ 2 * wt (t - tl lam) := by
      calc far k lam t ^ 2 = |far k lam t| ^ 2 := (sq_abs _).symm
        _ ≤ (3 * B * K * wt (t - tl lam)) ^ 2 := by
            gcongr
            exact far_abs_le hB hK lam t
        _ = (3 * B * K) ^ 2 * wt (t - tl lam) ^ 2 := by ring
        _ ≤ _ := by
            gcongr
            exact wt_sq_le _
    rw [e1]
    calc Real.exp (-(2 * t)) * far k lam t ^ 2 ≤ 1 * ((3 * B * K) ^ 2 * wt (t - tl lam)) := by
          gcongr
      _ ≤ (lam ^ 9 * Real.exp (9 * (t - tl lam))) * ((3 * B * K) ^ 2 * wt (t - tl lam)) := by
          gcongr
      _ = _ := by ring

/-! ### Integrals -/

lemma integral_le_mom {f : ℝ → ℝ} (hf : Continuous f) {a c u : ℝ} (ha : 0 < a)
    (h : ∀ t, |f t| ≤ c * (Real.exp (a * (t - u)) * wt (t - u))) :
    Integrable f ∧ ∫ t, |f t| ≤ c * mom a := by
  have hi : Integrable (fun t => c * (Real.exp (a * (t - u)) * wt (t - u))) :=
    ((integrable_exp_wt ha).comp_sub_right u).const_mul c
  have h1 : Integrable f := hi.mono' hf.aestronglyMeasurable (ae_of_all _ h)
  refine ⟨h1, (integral_mono h1.abs hi h).trans (le_of_eq ?_)⟩
  rw [integral_const_mul, integral_sub_right_eq_self (fun τ => Real.exp (a * τ) * wt τ) u]
  rfl

lemma continuous_rad {H : ℝ → ℝ} (hH : Continuous H) {t₀ : ℝ} (ht₀ : 0 ≤ t₀)
    (h0 : ∀ t ≤ t₀, H t = 0) : Continuous (rad H) := by
  have h : ContDiff ℝ ((0 : ℕ∞) : WithTop ℕ∞) H := contDiff_zero.2 hH
  exact (rad_contDiff h ht₀ h0).continuous

lemma integrable_pair (g : Geom V s) {H : ℝ → ℝ} (hH : Continuous H) {t₀ : ℝ} (ht₀ : 0 ≤ t₀)
    (h0 : ∀ t ≤ t₀, H t = 0) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    Integrable (fun z => g.Ψ z * rad H z * χ z) :=
  ((g.smoothΨ.continuous.mul (continuous_rad hH ht₀ h0)).mul
    hχ.1.continuous).integrable_of_hasCompactSupport hχ.2.1.mul_left

lemma integral_sq_le {χ : E6 → ℝ} (hχ : χ ∈ D6) (A : Set E6) : ∫ z in A, χ z ^ 2 ≤ ip6 χ χ := by
  have h1 : Integrable (fun z => χ z * χ z) :=
    (hχ.1.continuous.mul hχ.1.continuous).integrable_of_hasCompactSupport hχ.2.1.mul_left
  have h3 : 0 ≤ᵐ[volume] fun z : E6 => χ z * χ z := ae_of_all _ fun z => mul_self_nonneg (χ z)
  simp only [sq]
  exact setIntegral_le_integral h1 h3

/-- Pairing of `χ` with a radial multiple of `Ψ`. -/
lemma pair_le (g : Geom V s) {H : ℝ → ℝ} (hH : Continuous H) {t₀ : ℝ}
    (ht₀ : Real.log g.R₀ ≤ t₀) (h0 : ∀ t ≤ t₀, H t = 0)
    (hi : Integrable (fun t => H t ^ 2 * Real.exp (2 * t))) {Q : ℝ}
    (hQ : ∫ t, H t ^ 2 * Real.exp (2 * t) ≤ Q) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    |∫ z, g.Ψ z * rad H z * χ z| ≤ √((g.v + g.C) * Q) * √(ip6 χ χ) := by
  have hC : 0 ≤ g.v + g.C := add_nonneg g.v_pos.le (zero_le_one.trans g.C_ge)
  have h1 := g.rad_cs hH ht₀ h0 hi hχ.1.continuous hχ.2.1
  refine abs_integral_le_integral_abs.trans ?_
  have e : (fun z => |g.Ψ z * rad H z * χ z|) = fun z => g.Ψ z * |rad H z| * |χ z| := by
    ext z; rw [abs_mul, abs_mul, abs_of_pos (g.posΨ z)]
  rw [e]
  refine h1.trans ?_
  gcongr
  exact integral_sq_le hχ _

/-- Pairing of `χ` with a radial multiple of `Ψ` in the tube. -/
lemma tube_le (g : Geom V s) {H : ℝ → ℝ} (hH : Continuous H) {t₀ : ℝ}
    (ht₀ : Real.log g.R₀ ≤ t₀) (h0 : ∀ t ≤ t₀, H t = 0) (hpos : ∀ t, 0 ≤ H t)
    (hi : Integrable (fun t => H t ^ 2 * Real.exp t)) {Q : ℝ}
    (hQ : ∫ t, H t ^ 2 * Real.exp t ≤ Q) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    ∫ z in tube g.a, g.Ψ z * rad H z * |χ z| ≤ √(g.C * Q) * √(ip6 χ χ) := by
  have hC : 0 ≤ g.C := zero_le_one.trans g.C_ge
  have h1 := g.tube_cs hH (q := fun _ => 1) continuous_const (fun _ => one_pos) ht₀ h0
    (by simpa using hi) hχ.1.continuous hχ.2.1
  simp only [one_mul, div_one] at h1
  have e : (fun z => g.Ψ z * rad H z * |χ z|) = fun z => g.Ψ z * |rad H z| * |χ z| := by
    ext z; rw [abs_of_nonneg (show 0 ≤ rad H z from hpos _)]
  rw [e]
  refine h1.trans ?_
  gcongr
  exact integral_sq_le hχ _

/-! ### Additivity in the first argument -/

lemma ip6_add_left {f h χ : E6 → ℝ} (hf : f ∈ D6) (hh : h ∈ D6) (hχ : χ ∈ D6) :
    ip6 (fun z => f z + h z) χ = ip6 f χ + ip6 h χ := by
  have i1 : Integrable (fun z => f z * χ z) :=
    (hf.1.continuous.mul hχ.1.continuous).integrable_of_hasCompactSupport hχ.2.1.mul_left
  have i2 : Integrable (fun z => h z * χ z) :=
    (hh.1.continuous.mul hχ.1.continuous).integrable_of_hasCompactSupport hχ.2.1.mul_left
  unfold ip6
  rw [← integral_add i1 i2]
  refine integral_congr_ae (ae_of_all _ fun z => ?_)
  simp only [add_mul]

lemma en6_integrable (hV : Continuous V) {f χ : E6 → ℝ} (hf : f ∈ D6) (hχ : χ ∈ D6) :
    Integrable (fun z => ⟪∇ f z, ∇ χ z⟫_ℝ + pot6 V z * f z * χ z) := by
  have h1 : (1 : WithTop ℕ∞) ≤ ∞ := by exact_mod_cast le_top
  refine Integrable.add ?_ ?_
  · refine ((grad_continuous (hf.1.of_le h1)).inner
      (grad_continuous (hχ.1.of_le h1))).integrable_of_hasCompactSupport ?_
    refine (grad_compact hχ.2.1).mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]
  · exact (((pot6_continuous hV).mul hf.1.continuous).mul
      hχ.1.continuous).integrable_of_hasCompactSupport hχ.2.1.mul_left

lemma grad_add {f h : E6 → ℝ} {z : E6} (d1 : DifferentiableAt ℝ f z)
    (d2 : DifferentiableAt ℝ h z) : ∇ (fun z => f z + h z) z = ∇ f z + ∇ h z := by
  have e : fderiv ℝ (fun z => f z + h z) z = fderiv ℝ f z + fderiv ℝ h z :=
    fderiv_fun_add d1 d2
  unfold gradient
  rw [e, map_add]

lemma D6_diff {f : E6 → ℝ} (hf : f ∈ D6) (z : E6) : DifferentiableAt ℝ f z :=
  hf.1.differentiable (by simp) z

lemma en6_add_left (hV : Continuous V) {f h χ : E6 → ℝ} (hf : f ∈ D6) (hh : h ∈ D6)
    (hχ : χ ∈ D6) : en6 V (fun z => f z + h z) χ = en6 V f χ + en6 V h χ := by
  have i1 := en6_integrable hV hf hχ
  have i2 := en6_integrable hV hh hχ
  unfold en6
  rw [← integral_add i1 i2]
  refine integral_congr_ae (ae_of_all _ fun z => ?_)
  simp only [grad_add (D6_diff hf z) (D6_diff hh z), inner_add_left]
  ring

/-! ### Smallness of constants -/

lemma exists_small {Q η : ℝ} (hQ : 0 ≤ Q) (hη : 0 < η) :
    ∃ Λ, 0 < Λ ∧ Λ ≤ 1 ∧ ∀ lam, 0 < lam → lam < Λ → Q * √lam ≤ η := by
  have h1 : 0 < η / (Q + 1) := by positivity
  refine ⟨min 1 ((η / (Q + 1)) ^ 2), lt_min one_pos (by positivity), min_le_left _ _,
    fun lam h0 hl => ?_⟩
  have h2 : √lam ≤ η / (Q + 1) :=
    Real.sqrt_le_iff.2 ⟨h1.le, (hl.trans_le (min_le_right _ _)).le⟩
  calc Q * √lam ≤ (Q + 1) * (η / (Q + 1)) := by gcongr; linarith
    _ = η := by field_simp

lemma sqrt_rpow {A Q lam : ℝ} (hlam : 0 < lam) (hAQ : 0 ≤ A * Q) :
    √(A * (Q * lam ^ (3 / 2 : ℝ))) = √(A * Q) * lam ^ (3 / 4 : ℝ) := by
  rw [← mul_assoc, Real.sqrt_mul hAQ, Real.sqrt_eq_rpow (lam ^ (3 / 2 : ℝ)), ← Real.rpow_mul hlam.le]
  norm_num

lemma decay_const (hk : IsRadialSol s k) :
    ∃ K, 0 ≤ K ∧ ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ := by
  obtain ⟨K, hK⟩ := hk.decay
  refine ⟨K, ?_, hK⟩
  have h1 := (abs_nonneg _).trans (hK 0).1
  exact nonneg_of_mul_nonneg_left h1 (Real.exp_pos _)

/-! ### Overlap integrals -/

lemma lam_mul_exp_tl {lam : ℝ} (h : 0 < lam) : lam * Real.exp (tl lam) = √lam := by
  have h1 : lam * Real.exp (tl lam) ^ 2 = 1 := by
    rw [← Real.exp_nat_mul, Nat.cast_ofNat, exp_two_tl h, mul_inv_cancel₀ h.ne']
  symm
  rw [Real.sqrt_eq_iff_mul_self_eq h.le (by positivity)]
  linear_combination -lam * h1

lemma unit_mul_le {a b : ℝ} (h : 0 ≤ b) (h1 : a ≤ 1) (h2 : b ≤ 1) : a * b ≤ 1 :=
  (mul_le_of_le_one_left h h1).trans h2

lemma le_sqrt_self {lam : ℝ} (h : 0 < lam) (h1 : lam ≤ 1) : lam ≤ √lam := by
  have h2 : √lam ≤ 1 := Real.sqrt_le_one.2 h1
  have h3 := Real.mul_self_sqrt h.le
  nlinarith [Real.sqrt_nonneg lam]

lemma integral_le_mom2 {f : ℝ → ℝ} (hf : Continuous f) {a a' c c' u : ℝ} (ha : 0 < a)
    (ha' : 0 < a') (h : ∀ t, |f t| ≤ c * (Real.exp (a * (t - u)) * wt (t - u))
      + c' * (Real.exp (a' * (t - u)) * wt (t - u))) :
    Integrable f ∧ ∫ t, |f t| ≤ c * mom a + c' * mom a' := by
  have hi : Integrable (fun t => c * (Real.exp (a * (t - u)) * wt (t - u))) :=
    ((integrable_exp_wt ha).comp_sub_right u).const_mul c
  have hi' : Integrable (fun t => c' * (Real.exp (a' * (t - u)) * wt (t - u))) :=
    ((integrable_exp_wt ha').comp_sub_right u).const_mul c'
  have h1 : Integrable f := (hi.add hi').mono' hf.aestronglyMeasurable (ae_of_all _ h)
  refine ⟨h1, (integral_mono h1.abs (hi.add hi') h).trans (le_of_eq ?_)⟩
  have e := integral_add hi hi'
  simp only [Pi.add_apply]
  rw [e, integral_const_mul, integral_const_mul,
    integral_sub_right_eq_self (fun τ => Real.exp (a * τ) * wt τ) u,
    integral_sub_right_eq_self (fun τ => Real.exp (a' * τ) * wt τ) u]
  rfl

lemma abs_k_le {K : ℝ} (hK0 : 0 ≤ K) (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ)
    (τ : ℝ) : |k τ| ≤ K ∧ |deriv k τ| ≤ K :=
  ⟨(hK τ).1.trans (mul_le_of_le_one_right hK0 (wt_le_one τ)),
    (hK τ).2.trans (mul_le_of_le_one_right hK0 (wt_le_one τ))⟩

lemma prod_abs_le {K : ℝ} (hK0 : 0 ≤ K) (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ)
    (τ τ' : ℝ) : |k τ * k τ'| ≤ K ^ 2 * wt τ := by
  rw [abs_mul]
  calc |k τ| * |k τ'| ≤ (K * wt τ) * K := by
        gcongr
        · exact mul_nonneg hK0 (wt_pos τ).le
        · exact (hK τ).1
        · exact (abs_k_le hK0 hK τ').1
    _ = _ := by ring

/-- Replacing the profiles by the uncut functions in the overlap integral. -/
lemma overlap_pt {K : ℝ} (hK0 : 0 ≤ K) (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ)
    (T : ℝ) {lam lam' : ℝ} (htl : tl lam ≤ tl lam') (t : ℝ) :
    |prof k T lam t * prof k T lam' t * Real.exp (2 * t)
        - k (t - tl lam) * k (t - tl lam') * Real.exp (2 * t)| ≤
      K ^ 2 * Real.exp (T + 1) * Real.exp (tl lam) *
          (Real.exp (1 * (t - tl lam)) * wt (t - tl lam))
        + K ^ 2 * (Real.exp (3 * (t - tl lam)) * wt (t - tl lam)) := by
  have hw := wt_pos (t - tl lam)
  have hp := prod_abs_le hK0 hK (t - tl lam) (t - tl lam')
  -- the product of the cutoffs
  obtain ⟨c, hc⟩ : ∃ c, c = Real.smoothTransition (t - T) *
    Real.smoothTransition (2 + 3 * tl lam - t) * (Real.smoothTransition (t - T) *
      Real.smoothTransition (2 + 3 * tl lam' - t)) := ⟨_, rfl⟩
  have c0 : 0 ≤ c := by
    rw [hc]
    have := Real.smoothTransition.nonneg
    exact mul_nonneg (mul_nonneg (this _) (this _)) (mul_nonneg (this _) (this _))
  have c1 : c ≤ 1 := by
    rw [hc]
    have h1 := Real.smoothTransition.nonneg
    have h2 := Real.smoothTransition.le_one
    exact unit_mul_le (mul_nonneg (h1 _) (h1 _)) (unit_mul_le (h1 _) (h2 _) (h2 _))
      (unit_mul_le (h1 _) (h2 _) (h2 _))
  have e : prof k T lam t * prof k T lam' t * Real.exp (2 * t)
        - k (t - tl lam) * k (t - tl lam') * Real.exp (2 * t)
      = -(k (t - tl lam) * k (t - tl lam')) * ((1 - c) * Real.exp (2 * t)) := by
    rw [hc, prof, prof]; ring
  have key : (1 - c) * Real.exp (2 * t) ≤ Real.exp (T + 1) * Real.exp (tl lam) *
      Real.exp (1 * (t - tl lam)) + Real.exp (3 * (t - tl lam)) := by
    have g1 : 0 ≤ Real.exp (T + 1) * Real.exp (tl lam) * Real.exp (1 * (t - tl lam)) := by
      positivity
    have g2 : 0 ≤ Real.exp (3 * (t - tl lam)) := by positivity
    have g3 : (1 - c) * Real.exp (2 * t) ≤ Real.exp (2 * t) :=
      mul_le_of_le_one_left (Real.exp_pos _).le (by linarith)
    rcases le_total t (T + 1) with h | h
    · refine g3.trans ?_
      have : Real.exp (2 * t) ≤ Real.exp (T + 1) * Real.exp (tl lam) *
          Real.exp (1 * (t - tl lam)) := by
        rw [← Real.exp_add, ← Real.exp_add]
        exact Real.exp_le_exp.2 (by linarith)
      linarith
    rcases le_total t (3 * tl lam + 1) with h' | h'
    · have : c = 1 := by
        rw [hc, Real.smoothTransition.one_of_one_le (x := t - T) (by linarith),
          Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam - t) (by linarith),
          Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam' - t) (by linarith)]
        norm_num
      rw [this, sub_self, zero_mul]
      linarith
    · refine g3.trans ?_
      have : Real.exp (2 * t) ≤ Real.exp (3 * (t - tl lam)) :=
        Real.exp_le_exp.2 (by linarith)
      linarith
  have key0 : 0 ≤ (1 - c) * Real.exp (2 * t) :=
    mul_nonneg (by linarith) (Real.exp_pos _).le
  rw [e, abs_mul, abs_neg, abs_of_nonneg key0]
  calc _ ≤ (K ^ 2 * wt (t - tl lam)) * (Real.exp (T + 1) * Real.exp (tl lam) *
      Real.exp (1 * (t - tl lam)) + Real.exp (3 * (t - tl lam))) := by gcongr
    _ = _ := by ring

/-! ### Pointwise bounds for the profile -/

lemma exp_eq_inv {lam : ℝ} (h : 0 < lam) (t : ℝ) :
    Real.exp (2 * t) = lam⁻¹ * Real.exp (2 * (t - tl lam)) := by
  rw [← lam_mul_exp h]; field_simp

lemma dprof_continuous (hk : IsRadialSol s k) (T lam : ℝ) :
    Continuous (deriv (prof k T lam)) :=
  (contDiff_infty_iff_deriv.mp (prof_contDiff hk T lam)).2.continuous

lemma prof_bound {K : ℝ} (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ) (T lam t : ℝ) :
    |prof k T lam t| ≤ K * wt (t - tl lam) :=
  (prof_abs_le T lam t).trans (hK _).1

lemma dprof_bound (hk : IsRadialSol s k) {B K : ℝ}
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ) (T lam t : ℝ) :
    |deriv (prof k T lam) t| ≤ (2 * B + 1) * K * wt (t - tl lam) := by
  have hB0 : 0 ≤ B := (abs_nonneg _).trans (hB 0).1
  refine (deriv_prof_abs_le hk hB T lam t).trans ?_
  calc _ ≤ 2 * B * (K * wt (t - tl lam)) + K * wt (t - tl lam) := by
        gcongr
        · exact (hK _).1
        · exact (hK _).2
    _ = _ := by ring

/-! ### Two neighbouring energies -/

lemma tl_mul_exp {lam : ℝ} (h : 0 < lam) (s : ℝ) :
    tl (lam * Real.exp (-(2 * Real.pi / s))) = tl lam + Real.pi / s := by
  rw [tl, tl, Real.log_mul h.ne' (Real.exp_pos _).ne', Real.log_exp]; ring

lemma exp_neg_two_sq (t : ℝ) : Real.exp (-(2 * t)) ^ 2 * Real.exp (2 * t) = Real.exp (-(2 * t)) := by
  rw [sq, mul_assoc, ← Real.exp_add]; simp

/-- The inner defects of two neighbouring profiles almost cancel. -/
lemma near_sum_sq_le {B C : ℝ}
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hC : ∀ τ ≤ 0, |k τ + k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ) ∧
      |deriv k τ + deriv k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ))
    {T lam lam' : ℝ} (h0 : 0 < lam) (hl' : tl lam' = tl lam + Real.pi / s) (hT : T + 1 ≤ tl lam)
    (t : ℝ) :
    (Real.exp (-(2 * t)) * (near k T lam t + near k T lam' t)) ^ 2 * Real.exp (2 * t) ≤
      lam ^ 2 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2)) * Real.exp (1 - |t - T|) := by
  have hB0 : 0 ≤ B := (abs_nonneg _).trans (hB 0).1
  have hR : 0 ≤ lam ^ 2 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2)) * Real.exp (1 - |t - T|) := by
    positivity
  rcases le_total t T with h | h
  · rw [near_zero_left h, near_zero_left h]; simpa using hR
  rcases le_total (T + 1) t with h' | h'
  · rw [near_zero_right h', near_zero_right h']; simpa using hR
  obtain ⟨c1, c2⟩ := hC (t - tl lam) (by linarith)
  obtain ⟨b1, b2⟩ := hB (t - T)
  have e1 : t - tl lam' = t - tl lam - Real.pi / s := by rw [hl']; ring
  have n1 : |near k T lam t + near k T lam' t| ≤ 3 * B * C * (lam * Real.exp (2 * t)) := by
    have e2 : near k T lam t + near k T lam' t =
        deriv (deriv Real.smoothTransition) (t - T)
            * (k (t - tl lam) + k (t - tl lam - Real.pi / s))
          + 2 * deriv Real.smoothTransition (t - T)
            * (deriv k (t - tl lam) + deriv k (t - tl lam - Real.pi / s)) := by
      rw [near, near, e1]; ring
    rw [e2, lam_mul_exp h0]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul, abs_mul, abs_two]
    calc _ ≤ B * (C * Real.exp (2 * (t - tl lam))) + 2 * B * (C * Real.exp (2 * (t - tl lam))) := by
          gcongr
      _ = _ := by ring
  have e3 : 1 ≤ Real.exp (1 - |t - T|) := by
    apply Real.one_le_exp
    rw [abs_of_nonneg (by linarith)]; linarith
  calc (Real.exp (-(2 * t)) * (near k T lam t + near k T lam' t)) ^ 2 * Real.exp (2 * t)
      = |near k T lam t + near k T lam' t| ^ 2 * (Real.exp (-(2 * t)) ^ 2 * Real.exp (2 * t)) := by
        rw [sq_abs]; ring
    _ ≤ (3 * B * C * (lam * Real.exp (2 * t))) ^ 2
          * (Real.exp (-(2 * t)) ^ 2 * Real.exp (2 * t)) := by gcongr
    _ = lam ^ 2 * (3 * B * C) ^ 2 * (Real.exp (2 * t) ^ 2 * Real.exp (-(2 * t))) := by
        rw [exp_neg_two_sq]; ring
    _ = lam ^ 2 * (3 * B * C) ^ 2 * Real.exp (2 * t) := by
        rw [sq (Real.exp (2 * t)), mul_assoc (Real.exp (2 * t)), ← Real.exp_add]; simp
    _ ≤ lam ^ 2 * (3 * B * C) ^ 2 * Real.exp (2 * T + 2) := by
        gcongr; linarith
    _ = lam ^ 2 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2)) * 1 := by ring
    _ ≤ _ := by gcongr

/-- Size of the sum of two neighbouring profiles, in the form needed in the tube. -/
lemma sum_tube_le (hk : IsRadialSol s k) {B C K : ℝ} (hK0 : 0 ≤ K)
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ)
    (hC : ∀ τ ≤ 0, |k τ + k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ) ∧
      |deriv k τ + deriv k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ))
    {T lam lam' : ℝ} (h0 : 0 < lam) (h1 : lam ≤ 1) (hs : 0 < s)
    (hl' : tl lam' = tl lam + Real.pi / s) (t : ℝ) :
    (Real.exp (-(2 * t)) * (|prof k T lam t + prof k T lam' t|
        + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|)) ^ 2 * Real.exp t ≤
      lam ^ (3 / 2 : ℝ) * (((2 * B + 3) * C) ^ 2 + (2 * K + 4 * ((2 * B + 1) * K)) ^ 2)
        * Real.exp (-|t - tl lam|) := by
  have hB0 : 0 ≤ B := (abs_nonneg _).trans (hB 0).1
  have ht0 := tl_nonneg h0 h1
  have hps : 0 < Real.pi / s := div_pos Real.pi_pos hs
  have e0 : lam ^ (3 / 2 : ℝ) = Real.exp (-(3 * tl lam)) := (exp_mul_tl h0 3).symm
  have eL : ∀ X : ℝ, (Real.exp (-(2 * t)) * X) ^ 2 * Real.exp t = Real.exp (-(3 * t)) * X ^ 2 := by
    intro X
    have : Real.exp (-(2 * t)) ^ 2 * Real.exp t = Real.exp (-(3 * t)) := by
      rw [← Real.exp_nat_mul, ← Real.exp_add]; congr 1; push_cast; ring
    rw [← this]; ring
  rw [eL, e0]
  rcases le_total t (tl lam) with h | h
  · -- to the left of the length scale the two profiles almost cancel
    obtain ⟨c1, c2⟩ := hC (t - tl lam) (by linarith)
    have e1 : t - tl lam' = t - tl lam - Real.pi / s := by rw [hl']; ring
    have a0 := Real.smoothTransition.nonneg (t - T)
    have a1 := Real.smoothTransition.le_one (t - T)
    have p1 : prof k T lam t + prof k T lam' t = Real.smoothTransition (t - T)
        * (k (t - tl lam) + k (t - tl lam - Real.pi / s)) := by
      rw [prof, prof, Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam - t) (by linarith),
        Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam' - t) (by linarith), e1]
      ring
    have p2 : deriv (prof k T lam) t + deriv (prof k T lam') t =
        deriv Real.smoothTransition (t - T) * (k (t - tl lam) + k (t - tl lam - Real.pi / s))
        + Real.smoothTransition (t - T)
          * (deriv k (t - tl lam) + deriv k (t - tl lam - Real.pi / s)) := by
      rw [deriv_prof hk, deriv_prof hk,
        Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam - t) (by linarith),
        Real.smoothTransition.one_of_one_le (x := 2 + 3 * tl lam' - t) (by linarith),
        st1_right (x := 2 + 3 * tl lam - t) (by linarith),
        st1_right (x := 2 + 3 * tl lam' - t) (by linarith), e1]
      ring
    have q1 : |prof k T lam t + prof k T lam' t| ≤ C * Real.exp (2 * (t - tl lam)) := by
      rw [p1, abs_mul, abs_of_nonneg a0]
      exact (mul_le_of_le_one_left (abs_nonneg _) a1).trans c1
    have q2 : |deriv (prof k T lam) t + deriv (prof k T lam') t|
        ≤ (B + 1) * C * Real.exp (2 * (t - tl lam)) := by
      rw [p2]
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul, abs_mul, abs_of_nonneg a0]
      calc _ ≤ B * (C * Real.exp (2 * (t - tl lam))) + 1 * (C * Real.exp (2 * (t - tl lam))) := by
            gcongr
            exact (hB _).1
        _ = _ := by ring
    have q3 : |prof k T lam t + prof k T lam' t|
        + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|
        ≤ (2 * B + 3) * C * Real.exp (2 * (t - tl lam)) := by
      calc _ ≤ C * Real.exp (2 * (t - tl lam)) + 2 * ((B + 1) * C * Real.exp (2 * (t - tl lam))) := by
            gcongr
        _ = _ := by ring
    have e2 : Real.exp (-(3 * t)) * Real.exp (2 * (t - tl lam)) ^ 2
        = Real.exp (-(3 * tl lam)) * Real.exp (-|t - tl lam|) := by
      rw [abs_of_nonpos (by linarith), ← Real.exp_nat_mul, ← Real.exp_add, ← Real.exp_add]
      congr 1; push_cast; ring
    calc _ ≤ Real.exp (-(3 * t)) * ((2 * B + 3) * C * Real.exp (2 * (t - tl lam))) ^ 2 := by gcongr
      _ = ((2 * B + 3) * C) ^ 2 * (Real.exp (-(3 * t)) * Real.exp (2 * (t - tl lam)) ^ 2) := by ring
      _ = Real.exp (-(3 * tl lam)) * (((2 * B + 3) * C) ^ 2) * Real.exp (-|t - tl lam|) := by
          rw [e2]; ring
      _ ≤ _ := by
          gcongr
          exact le_add_of_nonneg_right (sq_nonneg _)
  · -- to the right everything is bounded
    have q : ∀ mu, |prof k T mu t| ≤ K ∧ |deriv (prof k T mu) t| ≤ (2 * B + 1) * K := fun mu =>
      ⟨(prof_bound hK T mu t).trans (mul_le_of_le_one_right hK0 (wt_le_one _)),
        (dprof_bound hk hB hK T mu t).trans (mul_le_of_le_one_right (by positivity) (wt_le_one _))⟩
    have q3 : |prof k T lam t + prof k T lam' t|
        + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|
        ≤ 2 * K + 4 * ((2 * B + 1) * K) := by
      have r1 := abs_add_le (prof k T lam t) (prof k T lam' t)
      have r2 := abs_add_le (deriv (prof k T lam) t) (deriv (prof k T lam') t)
      linarith [(q lam).1, (q lam).2, (q lam').1, (q lam').2]
    have e2 : Real.exp (-(3 * t)) ≤ Real.exp (-(3 * tl lam)) * Real.exp (-|t - tl lam|) := by
      rw [abs_of_nonneg (by linarith), ← Real.exp_add]
      exact Real.exp_le_exp.2 (by linarith)
    calc _ ≤ (Real.exp (-(3 * tl lam)) * Real.exp (-|t - tl lam|))
          * (2 * K + 4 * ((2 * B + 1) * K)) ^ 2 := by gcongr
      _ = Real.exp (-(3 * tl lam)) * ((2 * K + 4 * ((2 * B + 1) * K)) ^ 2)
          * Real.exp (-|t - tl lam|) := by ring
      _ ≤ _ := by
          gcongr
          exact le_add_of_nonneg_left (sq_nonneg _)

/-! ### Integrated bounds for two neighbouring energies -/

/-- The defect of the sum of two profiles. -/
noncomputable def dft (k : ℝ → ℝ) (T lam lam' t : ℝ) : ℝ :=
  Real.exp (-(2 * t)) * (near k T lam t + near k T lam' t)
    + Real.exp (-(2 * t)) * far k lam t + Real.exp (-(2 * t)) * far k lam' t

lemma dft_continuous (hk : IsRadialSol s k) (T lam lam' : ℝ) : Continuous (dft k T lam lam') := by
  have h1 := near_continuous hk T lam
  have h2 := near_continuous hk T lam'
  have h3 := far_continuous hk lam
  have h4 := far_continuous hk lam'
  unfold dft
  fun_prop

lemma dft_zero {T lam lam' t : ℝ} (h : T ≤ 3 * tl lam + 1) (h' : T ≤ 3 * tl lam' + 1)
    (ht : t ≤ T) : dft k T lam lam' t = 0 := by
  rw [dft, near_zero_left ht, near_zero_left ht, far_zero_left (ht.trans h),
    far_zero_left (ht.trans h')]
  ring

lemma pow_le_rpow {lam : ℝ} (h0 : 0 < lam) (h1 : lam ≤ 1) {n : ℕ} (hn : 2 ≤ n) :
    lam ^ n ≤ lam ^ (3 / 2 : ℝ) := by
  rw [← Real.rpow_natCast]
  refine Real.rpow_le_rpow_of_exponent_ge h0 h1 ?_
  have : (2 : ℝ) ≤ n := by exact_mod_cast hn
  linarith

lemma dft_int (hk : IsRadialSol s k) {B C K : ℝ}
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ)
    (hC : ∀ τ ≤ 0, |k τ + k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ) ∧
      |deriv k τ + deriv k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ))
    {T lam lam' : ℝ} (h0 : 0 < lam) (h1 : lam ≤ 1) (h0' : 0 < lam') (hle : lam' ≤ lam)
    (hl' : tl lam' = tl lam + Real.pi / s) (hT : T + 1 ≤ tl lam) :
    Integrable (fun t => dft k T lam lam' t ^ 2 * Real.exp (2 * t)) ∧
    ∫ t, dft k T lam lam' t ^ 2 * Real.exp (2 * t) ≤
      3 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2) * (∫ t, Real.exp (1 - |t - T|))
        + 2 * ((3 * B * K) ^ 2 * mom 9)) * lam ^ (3 / 2 : ℝ) := by
  have h1' : lam' ≤ 1 := hle.trans h1
  have m9 := mom_nonneg 9
  have j0 : Integrable fun t : ℝ => Real.exp (1 - |t - T|) := by
    refine ((integrable_exp_neg_abs.comp_sub_right T).const_mul (Real.exp 1)).congr
      (ae_of_all _ fun t => ?_)
    simp only
    rw [← Real.exp_add]; congr 1
  have hJ : 0 ≤ ∫ t, Real.exp (1 - |t - T|) := integral_nonneg fun t => (Real.exp_pos _).le
  have j1 : Integrable fun t => 3 * (lam ^ 2 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2)))
      * Real.exp (1 - |t - T|) := j0.const_mul _
  have j2 : ∀ mu, Integrable fun t => 3 * (mu ^ 9 * (3 * B * K) ^ 2)
      * (Real.exp (9 * (t - tl mu)) * wt (t - tl mu)) := fun mu =>
    ((integrable_exp_wt (a := 9) (by norm_num)).comp_sub_right (tl mu)).const_mul _
  have maj : ∀ t, dft k T lam lam' t ^ 2 * Real.exp (2 * t) ≤
      3 * (lam ^ 2 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2))) * Real.exp (1 - |t - T|)
      + 3 * (lam ^ 9 * (3 * B * K) ^ 2) * (Real.exp (9 * (t - tl lam)) * wt (t - tl lam))
      + 3 * (lam' ^ 9 * (3 * B * K) ^ 2) * (Real.exp (9 * (t - tl lam')) * wt (t - tl lam')) := by
    intro t
    have a1 := near_sum_sq_le hB hC h0 hl' hT t
    have a2 := far_sq_le hB hK h0 h1 t
    have a3 := far_sq_le hB hK h0' h1' t
    have a4 : ∀ x y z : ℝ, (x + y + z) ^ 2 ≤ 3 * x ^ 2 + 3 * y ^ 2 + 3 * z ^ 2 := by
      intro x y z
      nlinarith [sq_nonneg (x - y), sq_nonneg (y - z), sq_nonneg (x - z)]
    calc dft k T lam lam' t ^ 2 * Real.exp (2 * t)
        ≤ (3 * (Real.exp (-(2 * t)) * (near k T lam t + near k T lam' t)) ^ 2
          + 3 * (Real.exp (-(2 * t)) * far k lam t) ^ 2
          + 3 * (Real.exp (-(2 * t)) * far k lam' t) ^ 2) * Real.exp (2 * t) := by
          gcongr
          exact a4 _ _ _
      _ = 3 * ((Real.exp (-(2 * t)) * (near k T lam t + near k T lam' t)) ^ 2 * Real.exp (2 * t))
          + 3 * ((Real.exp (-(2 * t)) * far k lam t) ^ 2 * Real.exp (2 * t))
          + 3 * ((Real.exp (-(2 * t)) * far k lam' t) ^ 2 * Real.exp (2 * t)) := by ring
      _ ≤ _ := by linarith
  have hc : Continuous fun t => dft k T lam lam' t ^ 2 * Real.exp (2 * t) :=
    ((dft_continuous hk T lam lam').pow 2).mul (by fun_prop)
  have hn : ∀ t, 0 ≤ dft k T lam lam' t ^ 2 * Real.exp (2 * t) := fun t => by positivity
  have j12 := j1.add (j2 lam)
  have j3 := j12.add (j2 lam')
  have i1 : Integrable (fun t => dft k T lam lam' t ^ 2 * Real.exp (2 * t)) :=
    j3.mono' hc.aestronglyMeasurable (ae_of_all _ fun t => by
      rw [Real.norm_of_nonneg (hn t)]; exact maj t)
  refine ⟨i1, (integral_mono i1 j3 maj).trans ?_⟩
  have e1 := integral_add j12 (j2 lam')
  have e2 := integral_add j1 (j2 lam)
  have e3 : ∀ mu, ∫ t, 3 * (mu ^ 9 * (3 * B * K) ^ 2)
      * (Real.exp (9 * (t - tl mu)) * wt (t - tl mu)) = 3 * (mu ^ 9 * (3 * B * K) ^ 2) * mom 9 := by
    intro mu
    rw [integral_const_mul, integral_sub_right_eq_self (fun τ => Real.exp (9 * τ) * wt τ) (tl mu)]
    rfl
  simp only [Pi.add_apply] at e1 e2 ⊢
  rw [e1, e2, e3, e3, integral_const_mul]
  have r2 := pow_le_rpow h0 h1 (le_refl 2)
  have r9 := pow_le_rpow h0 h1 (show 2 ≤ 9 by norm_num)
  have r9' : lam' ^ 9 ≤ lam ^ (3 / 2 : ℝ) := (by gcongr : lam' ^ 9 ≤ lam ^ 9).trans r9
  generalize lam ^ (3 / 2 : ℝ) = L at r2 r9 r9' ⊢
  generalize (∫ t, Real.exp (1 - |t - T|)) = J at hJ ⊢
  calc _ ≤ 3 * (L * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2))) * J
        + 3 * (L * (3 * B * K) ^ 2) * mom 9 + 3 * (L * (3 * B * K) ^ 2) * mom 9 := by gcongr
    _ = _ := by ring

lemma sum_tube_int (hk : IsRadialSol s k) {B C K : ℝ} (hK0 : 0 ≤ K)
    (hB : ∀ x, |deriv Real.smoothTransition x| ≤ B ∧ |deriv (deriv Real.smoothTransition) x| ≤ B)
    (hK : ∀ τ, |k τ| ≤ K * wt τ ∧ |deriv k τ| ≤ K * wt τ)
    (hC : ∀ τ ≤ 0, |k τ + k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ) ∧
      |deriv k τ + deriv k (τ - Real.pi / s)| ≤ C * Real.exp (2 * τ))
    {T lam lam' : ℝ} (h0 : 0 < lam) (h1 : lam ≤ 1) (hs : 0 < s)
    (hl' : tl lam' = tl lam + Real.pi / s) :
    Integrable (fun t => (Real.exp (-(2 * t)) * (|prof k T lam t + prof k T lam' t|
        + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|)) ^ 2 * Real.exp t) ∧
    ∫ t, (Real.exp (-(2 * t)) * (|prof k T lam t + prof k T lam' t|
        + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|)) ^ 2 * Real.exp t ≤
      (((2 * B + 3) * C) ^ 2 + (2 * K + 4 * ((2 * B + 1) * K)) ^ 2)
        * (∫ t, Real.exp (-|t|)) * lam ^ (3 / 2 : ℝ) := by
  have c1 := (prof_contDiff hk T lam).continuous
  have c2 := (prof_contDiff hk T lam').continuous
  have c3 := dprof_continuous hk T lam
  have c4 := dprof_continuous hk T lam'
  have maj := sum_tube_le hk (T := T) hK0 hB hK hC h0 h1 hs hl'
  have j : Integrable fun t => lam ^ (3 / 2 : ℝ) * (((2 * B + 3) * C) ^ 2
      + (2 * K + 4 * ((2 * B + 1) * K)) ^ 2) * Real.exp (-|t - tl lam|) :=
    (integrable_exp_neg_abs.comp_sub_right (tl lam)).const_mul _
  have i1 : Integrable (fun t => (Real.exp (-(2 * t)) * (|prof k T lam t + prof k T lam' t|
        + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|)) ^ 2 * Real.exp t) :=
    j.mono' (by fun_prop : Continuous _).aestronglyMeasurable (ae_of_all _ fun t => by
      rw [Real.norm_of_nonneg (by positivity)]; exact maj t)
  refine ⟨i1, (integral_mono i1 j maj).trans (le_of_eq ?_)⟩
  rw [integral_const_mul, integral_sub_right_eq_self (fun t => Real.exp (-|t|)) (tl lam)]
  ring

end ModelFun

/-! ### The main statements -/

section ModelFunMain

open ModelFun

variable {V : Space → ℝ} {s : ℝ}

theorem model_mem (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) {T : ℝ}
    (hT : Real.log g.R₀ ≤ T) (lam : ℝ) : model g k T lam ∈ D6 :=
  g.mul_rad_mem (prof_contDiff hk T lam) (prof_compact k T lam) (g.log_nonneg.trans hT)
    fun _ ht => prof_zero_left ht

/-- Overlaps of the model functions. -/
theorem model_overlap (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) {T : ℝ}
    (hT : Real.log g.R₀ ≤ T) {η : ℝ} (hη : 0 < η) :
    ∃ Λ, 0 < Λ ∧ ∀ lam lam', 0 < lam' → lam' ≤ lam → lam < Λ →
      |lam * ip6 (model g k T lam) (model g k T lam')
        - g.v * ∫ τ, k τ * k (τ - Real.log (lam / lam') / 2) * Real.exp (2 * τ)| ≤ η := by
  obtain ⟨K, hK0, hK⟩ := decay_const hk
  have hC := zero_le_one.trans g.C_ge
  have hv := g.v_pos.le
  have m1 := mom_nonneg 1
  have m3 := mom_nonneg 3
  obtain ⟨Λ, hΛ0, hΛ1, hΛ⟩ := exists_small (Q := g.C * (K ^ 2 * mom 1)
    + g.v * (K ^ 2 * Real.exp (T + 1) * mom 1 + K ^ 2 * mom 3)) (by positivity) hη
  refine ⟨Λ, hΛ0, fun lam lam' h0' hle hlt => le_trans ?_ (hΛ lam (h0'.trans_le hle) hlt)⟩
  have h0 : 0 < lam := h0'.trans_le hle
  have h1 : lam ≤ 1 := (hlt.trans_le hΛ1).le
  have htl := tl_anti h0' hle
  have c1 := (prof_contDiff hk T lam).continuous
  have c2 := (prof_contDiff hk T lam').continuous
  have ck := hk.smooth.continuous
  have cG : Continuous fun t => prof k T lam t * prof k T lam' t := c1.mul c2
  have iG : Integrable fun t => prof k T lam t * prof k T lam' t * Real.exp (2 * t) := by
    refine (cG.mul (by fun_prop)).integrable_of_hasCompactSupport ?_
    exact ((prof_compact k T lam).mul_right).mul_right
  have r := (g.radial_log cG (fun t ht => by rw [prof_zero_left (ht.trans hT), zero_mul]) iG).2
  have e1 : ip6 (model g k T lam) (model g k T lam')
      = ∫ z, rad (fun t => prof k T lam t * prof k T lam' t) z * g.Ψ z ^ 2 := by
    unfold ip6 model rad
    refine integral_congr_ae (ae_of_all _ fun z => ?_)
    simp only; ring
  -- the error of the radial integral
  have b1 : ∫ t, |prof k T lam t * prof k T lam' t| * Real.exp t
      ≤ K ^ 2 * Real.exp (tl lam) * mom 1 := by
    have h := (integral_le_mom (f := fun t => prof k T lam t * prof k T lam' t * Real.exp t)
      (a := 1) (c := K ^ 2 * Real.exp (tl lam)) (u := tl lam) (cG.mul (by fun_prop)) one_pos
      (fun t => ?_)).2
    · simpa only [abs_mul, Real.abs_exp] using h
    · have hp := prod_abs_le hK0 hK (t - tl lam) (t - tl lam')
      have hp' : |prof k T lam t * prof k T lam' t| ≤ K ^ 2 * wt (t - tl lam) := by
        refine le_trans ?_ hp
        rw [abs_mul, abs_mul]
        have := prof_abs_le (k := k) T lam t
        have := prof_abs_le (k := k) T lam' t
        gcongr
      have hx : Real.exp t = Real.exp (tl lam) * Real.exp (1 * (t - tl lam)) := by
        rw [← Real.exp_add]; congr 1; ring
      rw [abs_mul, Real.abs_exp]
      calc _ ≤ K ^ 2 * wt (t - tl lam) * Real.exp t := by gcongr
        _ = _ := by rw [hx]; ring
  -- change of variables in the limit integral
  have e2 : ∫ τ, k τ * k (τ - Real.log (lam / lam') / 2) * Real.exp (2 * τ)
      = lam * ∫ t, k (t - tl lam) * k (t - tl lam') * Real.exp (2 * t) := by
    rw [← integral_sub_right_eq_self _ (tl lam), ← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun t => ?_)
    have : t - tl lam - Real.log (lam / lam') / 2 = t - tl lam' := by
      rw [Real.log_div h0.ne' h0'.ne', tl, tl]; ring
    simp only
    rw [this, ← lam_mul_exp h0]; ring
  have iK : Integrable fun t => k (t - tl lam) * k (t - tl lam') * Real.exp (2 * t) := by
    refine (integral_le_mom (a := 2) (c := K ^ 2 * lam⁻¹) (u := tl lam) (by fun_prop) two_pos
      (fun t => ?_)).1
    have hp := prod_abs_le hK0 hK (t - tl lam) (t - tl lam')
    have hx : Real.exp (2 * t) = lam⁻¹ * Real.exp (2 * (t - tl lam)) := by
      rw [← lam_mul_exp h0]; field_simp
    rw [abs_mul, Real.abs_exp]
    calc _ ≤ K ^ 2 * wt (t - tl lam) * Real.exp (2 * t) := by gcongr
      _ = _ := by rw [hx]; ring
  have b2 : |(∫ t, prof k T lam t * prof k T lam' t * Real.exp (2 * t))
      - ∫ t, k (t - tl lam) * k (t - tl lam') * Real.exp (2 * t)|
      ≤ K ^ 2 * Real.exp (T + 1) * Real.exp (tl lam) * mom 1 + K ^ 2 * mom 3 := by
    rw [← integral_sub iG iK]
    refine abs_integral_le_integral_abs.trans ?_
    exact (integral_le_mom2 (cG.mul (by fun_prop) |>.sub (by fun_prop)) one_pos three_pos
      (overlap_pt hK0 hK T htl)).2
  rw [e1, e2]
  have x1 := lam_mul_exp_tl h0
  have x2 := le_sqrt_self h0 h1
  generalize (∫ z, rad (fun t => prof k T lam t * prof k T lam' t) z * g.Ψ z ^ 2) = I6 at r ⊢
  generalize (∫ t, prof k T lam t * prof k T lam' t * Real.exp (2 * t)) = IG at r b2
  generalize (∫ t, k (t - tl lam) * k (t - tl lam') * Real.exp (2 * t)) = IK at b2 ⊢
  have r' : |I6 - g.v * IG| ≤ g.C * (K ^ 2 * Real.exp (tl lam) * mom 1) := r.trans (by gcongr)
  have e3 : lam * I6 - g.v * (lam * IK) = lam * (I6 - g.v * IG) + g.v * (lam * (IG - IK)) := by
    ring
  rw [e3]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, abs_mul, abs_of_pos h0, abs_of_pos g.v_pos]
  calc _ ≤ lam * (g.C * (K ^ 2 * Real.exp (tl lam) * mom 1)) + g.v * (lam *
        (K ^ 2 * Real.exp (T + 1) * Real.exp (tl lam) * mom 1 + K ^ 2 * mom 3)) := by gcongr
    _ = g.C * (K ^ 2 * mom 1) * (lam * Real.exp (tl lam)) + g.v * (K ^ 2 * Real.exp (T + 1) *
        mom 1 * (lam * Real.exp (tl lam)) + K ^ 2 * mom 3 * lam) := by ring
    _ ≤ g.C * (K ^ 2 * mom 1) * √lam + g.v * (K ^ 2 * Real.exp (T + 1) *
        mom 1 * √lam + K ^ 2 * mom 3 * √lam) := by rw [x1]; gcongr
    _ = _ := by ring

/-- Form norm of the model functions. -/
theorem model_form (hV : IsCritical V) (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) {T : ℝ}
    (hT : Real.log g.R₀ ≤ T) {M : ℝ} (hM : 0 ≤ M) :
    ∃ C₄ Λ, 0 < C₄ ∧ 0 < Λ ∧ ∀ lam, 0 < lam → lam < Λ →
      en6 V (model g k T lam) (model g k T lam) + (M + 1) * ip6 (model g k T lam) (model g k T lam)
        ≤ C₄ / lam := by
  obtain ⟨K, hK0, hK⟩ := decay_const hk
  obtain ⟨B, hB1, hB⟩ := st_bound
  obtain ⟨C', hC', h⟩ := g.form_rad_le hV.smooth.continuous hM
  have m2 := mom_nonneg 2
  have hB0 : 0 ≤ B := zero_le_one.trans hB1
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  refine ⟨C' * ((K ^ 2 + ((2 * B + 1) * K) ^ 2) * mom 2) + 1, 1, by positivity, one_pos,
    fun lam h0 h1 => ?_⟩
  refine (h (prof k T lam) (prof_contDiff hk T lam) (prof_compact k T lam)
    (fun t ht => prof_zero_left (ht.trans hT))).trans ?_
  have c1 := (prof_contDiff hk T lam).continuous
  have c2 := dprof_continuous hk T lam
  have key := (integral_le_mom
    (f := fun t => prof k T lam t ^ 2 * Real.exp (2 * t) + deriv (prof k T lam) t ^ 2)
    (a := 2) (c := lam⁻¹ * (K ^ 2 + ((2 * B + 1) * K) ^ 2)) (u := tl lam)
    (by fun_prop) two_pos (fun t => ?_)).2
  · have key2 : ∫ t, (prof k T lam t ^ 2 * Real.exp (2 * t) + deriv (prof k T lam) t ^ 2)
        ≤ lam⁻¹ * (K ^ 2 + ((2 * B + 1) * K) ^ 2) * mom 2 :=
      ((le_abs_self _).trans abs_integral_le_integral_abs).trans key
    have hl : 0 < lam⁻¹ := inv_pos.2 h0
    calc _ ≤ C' * (lam⁻¹ * (K ^ 2 + ((2 * B + 1) * K) ^ 2) * mom 2) := by gcongr
      _ = C' * ((K ^ 2 + ((2 * B + 1) * K) ^ 2) * mom 2) * lam⁻¹ := by ring
      _ ≤ (C' * ((K ^ 2 + ((2 * B + 1) * K) ^ 2) * mom 2) + 1) * lam⁻¹ := by gcongr; linarith
      _ = _ := by rw [div_eq_mul_inv]
  · have hw := wt_pos (t - tl lam)
    have hl : 0 < lam⁻¹ := inv_pos.2 h0
    have p1 : prof k T lam t ^ 2 ≤ K ^ 2 * wt (t - tl lam) := by
      calc prof k T lam t ^ 2 = |prof k T lam t| ^ 2 := (sq_abs _).symm
        _ ≤ (K * wt (t - tl lam)) ^ 2 := by gcongr; exact prof_bound hK T lam t
        _ = K ^ 2 * wt (t - tl lam) ^ 2 := by ring
        _ ≤ _ := by gcongr; exact wt_sq_le _
    have p2 : deriv (prof k T lam) t ^ 2 ≤
        ((2 * B + 1) * K) ^ 2 * wt (t - tl lam) * Real.exp (2 * t) := by
      rcases le_total t T with ht | ht
      · rw [deriv_prof_zero_left hk ht, zero_pow two_ne_zero]; positivity
      · have e1 : 1 ≤ Real.exp (2 * t) := Real.one_le_exp (by linarith)
        calc deriv (prof k T lam) t ^ 2 = |deriv (prof k T lam) t| ^ 2 := (sq_abs _).symm
          _ ≤ ((2 * B + 1) * K * wt (t - tl lam)) ^ 2 := by
              gcongr; exact dprof_bound hk hB hK T lam t
          _ = ((2 * B + 1) * K) ^ 2 * wt (t - tl lam) ^ 2 := by ring
          _ ≤ ((2 * B + 1) * K) ^ 2 * wt (t - tl lam) := by gcongr; exact wt_sq_le _
          _ ≤ _ := le_mul_of_one_le_right (by positivity) e1
    rw [abs_of_nonneg (by positivity)]
    calc _ ≤ K ^ 2 * wt (t - tl lam) * Real.exp (2 * t)
          + ((2 * B + 1) * K) ^ 2 * wt (t - tl lam) * Real.exp (2 * t) := by gcongr
      _ = _ := by rw [exp_eq_inv h0 t]; ring

/-- The equation satisfied by a model function, tested against functions supported far out: the
defect lives in the tube and has size `Ψ e^{-2t}`, up to a tiny remainder. -/
theorem model_eq (hV : IsCritical V) (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) {T : ℝ}
    (hT : Real.log g.R₀ ≤ T) :
    ∃ C₄ Λ, 0 < C₄ ∧ 0 < Λ ∧ ∀ lam, 0 < lam → lam < Λ → ∀ χ ∈ D6,
      (∀ z, ‖z‖ ≤ Real.exp (T + 1) → χ z = 0) →
      |en6 V (model g k T lam) χ + lam * ip6 (model g k T lam) χ|
        ≤ C₄ * (∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z|) + lam ^ 4 * √(ip6 χ χ) := by
  obtain ⟨K, hK0, hK⟩ := decay_const hk
  obtain ⟨B, hB1, hB⟩ := st_bound
  have hB0 : 0 ≤ B := zero_le_one.trans hB1
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  have hC : 0 < g.C := zero_lt_one.trans_le g.C_ge
  have hvC : 0 < g.v + g.C := add_pos g.v_pos hC
  have m9 := mom_nonneg 9
  obtain ⟨Q, hQ⟩ : ∃ Q, Q = (g.v + g.C) * ((3 * B * K) ^ 2 * mom 9) := ⟨_, rfl⟩
  have hQ0 : 0 ≤ Q := by rw [hQ]; positivity
  obtain ⟨P, hP⟩ : ∃ P, P = K + 2 * ((2 * B + 1) * K) := ⟨_, rfl⟩
  have hP0 : 0 ≤ P := by rw [hP]; positivity
  refine ⟨g.C * P + 1, min (Real.exp (-(2 * T))) (min 1 (1 / (Q + 1))), by positivity,
    lt_min (Real.exp_pos _) (lt_min one_pos (by positivity)), fun lam h0 hl χ hχ hχ0 => ?_⟩
  have h1 : lam ≤ 1 := (hl.trans_le ((min_le_right _ _).trans (min_le_left _ _))).le
  have h2 : lam ≤ 1 / (Q + 1) :=
    (hl.trans_le ((min_le_right _ _).trans (min_le_right _ _))).le
  have h3 : T ≤ tl lam := le_tl h0 (hl.trans_le (min_le_left _ _)).le
  have h4 : T ≤ 3 * tl lam := by linarith
  have w := g.weak_rad hV.smooth.continuous (prof_contDiff hk T lam) (prof_compact k T lam)
    (fun t ht => prof_zero_left (ht.trans hT)) hχ lam
  -- the support of `χ`
  have hsupp : ∀ z, χ z ≠ 0 → T + 1 < Real.log ‖z‖ ∧ 0 < ‖z‖ := fun z hz => by
    have h5 : Real.exp (T + 1) < ‖z‖ := by
      by_contra hcon
      exact hz (hχ0 z (not_lt.1 hcon))
    have h6 : 0 < ‖z‖ := (Real.exp_pos _).trans h5
    exact ⟨(Real.lt_log_iff_exp_lt h6).2 h5, h6⟩
  -- the bulk term
  have cH : Continuous fun t => Real.exp (-(2 * t)) * far k lam t := by
    have := far_continuous hk lam
    fun_prop
  have e1 : ∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) *
        (-deriv (deriv (prof k T lam)) t - s ^ 2 * prof k T lam t
          + lam * Real.exp (2 * t) * prof k T lam t)) z * χ z
      = -∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) * far k lam t) z * χ z := by
    rw [← integral_neg]
    refine integral_congr_ae (ae_of_all _ fun z => ?_)
    by_cases hz : χ z = 0
    · simp only [hz, mul_zero, neg_zero]
    · have h5 := (hsupp z hz).1
      simp only [rad]
      rw [prof_defect hk h0 h4, near_zero_right h5.le]
      ring
  have b1 := integral_le_mom (f := fun t => (Real.exp (-(2 * t)) * far k lam t) ^ 2
    * Real.exp (2 * t)) (a := 9) (c := lam ^ 9 * (3 * B * K) ^ 2) (u := tl lam)
    ((cH.pow 2).mul (by fun_prop)) (by norm_num) (fun t => by
      rw [abs_of_nonneg (by positivity)]
      exact far_sq_le hB hK h0 h1 t)
  have b2 := pair_le g cH hT (fun t ht => by rw [far_zero_left (by linarith), mul_zero]) b1.1
    (((le_abs_self _).trans abs_integral_le_integral_abs).trans b1.2) hχ
  have b3 : √((g.v + g.C) * (lam ^ 9 * (3 * B * K) ^ 2 * mom 9)) ≤ lam ^ 4 := by
    rw [Real.sqrt_le_iff]
    refine ⟨by positivity, ?_⟩
    have e : (g.v + g.C) * (lam ^ 9 * (3 * B * K) ^ 2 * mom 9) = lam ^ 8 * (lam * Q) := by
      rw [hQ]; ring
    have h5 : lam * Q ≤ 1 := by
      calc lam * Q ≤ 1 / (Q + 1) * (Q + 1) := by gcongr; linarith
        _ = 1 := by field_simp
    rw [e]
    calc lam ^ 8 * (lam * Q) ≤ lam ^ 8 * 1 := by gcongr
      _ = _ := by ring
  -- the tube term
  have i2 : Integrable fun z => g.Ψ z / ‖z‖ ^ 2 * |χ z| := by
    have i0 : Integrable fun z => g.Ψ z * |χ z| :=
      (g.smoothΨ.continuous.mul hχ.1.continuous.abs).integrable_of_hasCompactSupport
        (hχ.2.1.norm.mul_left)
    have mm : Measurable fun z => g.Ψ z / ‖z‖ ^ 2 * |χ z| :=
      (g.smoothΨ.continuous.measurable.div (measurable_norm.pow_const 2)).mul
        hχ.1.continuous.abs.measurable
    refine i0.mono' mm.aestronglyMeasurable (ae_of_all _ fun z => ?_)
    have hp := g.posΨ z
    rw [Real.norm_of_nonneg (by positivity)]
    by_cases hz : χ z = 0
    · simp [hz]
    · obtain ⟨h5, h6⟩ := hsupp z hz
      have h7 : 1 ≤ ‖z‖ := by
        rw [← Real.log_nonneg_iff h6]; linarith
      gcongr
      exact div_le_self hp.le (one_le_pow₀ h7)
  have b4 : ∫ z in tube g.a, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) *
        (|prof k T lam t| + 2 * |deriv (prof k T lam) t|)) z * |χ z|
      ≤ P * ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z| := by
    rw [← integral_const_mul]
    refine integral_mono_of_nonneg (ae_of_all _ fun z => ?_) (i2.integrableOn.const_mul P)
      (ae_of_all _ fun z => ?_)
    · have hp := g.posΨ z
      simp only [rad, Pi.zero_apply]
      positivity
    · have hp := g.posΨ z
      by_cases hz : χ z = 0
      · simp [hz]
      · obtain ⟨h5, h6⟩ := hsupp z hz
        have h7 : Real.exp (-(2 * Real.log ‖z‖)) = 1 / ‖z‖ ^ 2 := by
          rw [Real.exp_neg, two_mul, Real.exp_add, Real.exp_log h6, one_div, sq]
        have h8 : |prof k T lam (Real.log ‖z‖)| + 2 * |deriv (prof k T lam) (Real.log ‖z‖)|
            ≤ P := by
          have hw := wt_le_one (Real.log ‖z‖ - tl lam)
          have a1 := prof_bound hK T lam (Real.log ‖z‖)
          have a2 := dprof_bound hk hB hK T lam (Real.log ‖z‖)
          have a3 : K * wt (Real.log ‖z‖ - tl lam) ≤ K := mul_le_of_le_one_right hK0 hw
          have a4 : (2 * B + 1) * K * wt (Real.log ‖z‖ - tl lam) ≤ (2 * B + 1) * K :=
            mul_le_of_le_one_right (by positivity) hw
          rw [hP]; linarith
        simp only [rad]
        rw [h7]
        calc _ ≤ g.Ψ z * (1 / ‖z‖ ^ 2 * P) * |χ z| := by gcongr
          _ = _ := by ring
  have i3 : 0 ≤ ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z| := by
    refine integral_nonneg fun z => ?_
    have hp := g.posΨ z
    simp only [Pi.zero_apply]
    positivity
  rw [e1, sub_neg_eq_add] at w
  have e2 : en6 V (model g k T lam) χ + lam * ip6 (model g k T lam) χ
      = (en6 V (fun z => g.Ψ z * rad (prof k T lam) z) χ
          + lam * ip6 (fun z => g.Ψ z * rad (prof k T lam) z) χ
          + ∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) * far k lam t) z * χ z)
        - ∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) * far k lam t) z * χ z := by
    rw [add_sub_cancel_right]; rfl
  rw [e2]
  refine (abs_sub _ _).trans ?_
  refine (add_le_add w b2).trans ?_
  have hs := Real.sqrt_nonneg (ip6 χ χ)
  calc _ ≤ g.C * (P * ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z|) + lam ^ 4 * √(ip6 χ χ) := by
        gcongr
    _ ≤ _ := by
        have : g.C * (P * ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z|)
          = g.C * P * ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z| := by ring
        rw [this, add_mul, one_mul]
        linarith

/-- The sum of two model functions whose energies differ by the factor `exp (-2π/s)` is a good
quasi-mode at the smaller energy, up to a multiple of the first one. -/
theorem model_quasi (hV : IsCritical V) (hs : 0 < s) (g : Geom V s) {k : ℝ → ℝ}
    (hk : IsRadialSol s k) {T : ℝ} (hT : Real.log g.R₀ ≤ T) :
    ∃ C₄ Λ, 0 < C₄ ∧ 0 < Λ ∧ ∀ lam lam', 0 < lam → lam < Λ →
      lam' = lam * Real.exp (-(2 * Real.pi / s)) → ∀ χ ∈ D6,
      |(en6 V (model g k T lam) χ + en6 V (model g k T lam') χ)
        + lam' * (ip6 (model g k T lam) χ + ip6 (model g k T lam') χ)
        - (lam' - lam) * ip6 (model g k T lam) χ|
        ≤ C₄ * lam ^ (3 / 4 : ℝ) * √(ip6 χ χ) := by
  obtain ⟨K, hK0, hK⟩ := decay_const hk
  obtain ⟨B, hB1, hB⟩ := st_bound
  obtain ⟨C, hC⟩ := hk.shift hs
  have hB0 : 0 ≤ B := zero_le_one.trans hB1
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  have hgC : 0 < g.C := zero_lt_one.trans_le g.C_ge
  have hvC : 0 < g.v + g.C := add_pos g.v_pos hgC
  have hps : 0 < Real.pi / s := div_pos Real.pi_pos hs
  have m9 := mom_nonneg 9
  have hJ₁ : 0 ≤ ∫ t, Real.exp (1 - |t - T|) := integral_nonneg fun t => (Real.exp_pos _).le
  have hJ₂ : 0 ≤ ∫ t : ℝ, Real.exp (-|t|) := integral_nonneg fun t => (Real.exp_pos _).le
  obtain ⟨Q₂, hQ₂⟩ : ∃ Q, Q = 3 * ((3 * B * C) ^ 2 * Real.exp (2 * T + 2)
    * (∫ t, Real.exp (1 - |t - T|)) + 2 * ((3 * B * K) ^ 2 * mom 9)) := ⟨_, rfl⟩
  obtain ⟨Q₃, hQ₃⟩ : ∃ Q, Q = (((2 * B + 3) * C) ^ 2 + (2 * K + 4 * ((2 * B + 1) * K)) ^ 2)
    * (∫ t, Real.exp (-|t|)) := ⟨_, rfl⟩
  have hQ₂0 : 0 ≤ Q₂ := by rw [hQ₂]; positivity
  have hQ₃0 : 0 ≤ Q₃ := by rw [hQ₃]; positivity
  refine ⟨g.C * √(g.C * Q₃) + √((g.v + g.C) * Q₂) + 1, min 1 (Real.exp (-(2 * (T + 1)))),
    by positivity, lt_min one_pos (Real.exp_pos _), fun lam lam' h0 hl hl' χ hχ => ?_⟩
  have h1 : lam ≤ 1 := (hl.trans_le (min_le_left _ _)).le
  have h3 : T + 1 ≤ tl lam := le_tl h0 (hl.trans_le (min_le_right _ _)).le
  have h0' : 0 < lam' := by rw [hl']; positivity
  have hle : lam' ≤ lam := by
    rw [hl']
    refine mul_le_of_le_one_right h0.le (Real.exp_le_one_iff.2 ?_)
    rw [mul_div_assoc]; linarith
  have htl : tl lam' = tl lam + Real.pi / s := by rw [hl']; exact tl_mul_exp h0 s
  have h4 : T ≤ 3 * tl lam := by linarith
  have h4' : T ≤ 3 * tl lam' := by linarith
  -- the two profiles and their sum
  have cp := prof_contDiff hk T lam
  have cp' := prof_contDiff hk T lam'
  have dp : ∀ t, HasDerivAt (prof k T lam) (deriv (prof k T lam) t) t := fun t =>
    (cp.differentiable (by simp) t).hasDerivAt
  have dp' : ∀ t, HasDerivAt (prof k T lam') (deriv (prof k T lam') t) t := fun t =>
    (cp'.differentiable (by simp) t).hasDerivAt
  have ddp : ∀ t, HasDerivAt (deriv (prof k T lam)) (deriv (deriv (prof k T lam)) t) t := fun t =>
    ((contDiff_infty_iff_deriv.mp cp).2.differentiable (by simp) t).hasDerivAt
  have ddp' : ∀ t, HasDerivAt (deriv (prof k T lam')) (deriv (deriv (prof k T lam')) t) t :=
    fun t => ((contDiff_infty_iff_deriv.mp cp').2.differentiable (by simp) t).hasDerivAt
  have e1 : deriv (fun t => prof k T lam t + prof k T lam' t)
      = fun t => deriv (prof k T lam) t + deriv (prof k T lam') t :=
    funext fun t => ((dp t).fun_add (dp' t)).deriv
  have e2 : deriv (fun t => deriv (prof k T lam) t + deriv (prof k T lam') t)
      = fun t => deriv (deriv (prof k T lam)) t + deriv (deriv (prof k T lam')) t :=
    funext fun t => ((ddp t).fun_add (ddp' t)).deriv
  have w := g.weak_rad hV.smooth.continuous (h := fun t => prof k T lam t + prof k T lam' t)
    (cp.add cp') ((prof_compact k T lam).add (prof_compact k T lam'))
    (fun t ht => by rw [prof_zero_left (ht.trans hT), prof_zero_left (ht.trans hT), add_zero])
    hχ lam'
  rw [e1, e2] at w
  -- splitting off the bulk
  have mm := model_mem g hk hT lam
  have mm' := model_mem g hk hT lam'
  have e3 : (fun z => g.Ψ z * rad (fun t => prof k T lam t + prof k T lam' t) z)
      = fun z => model g k T lam z + model g k T lam' z := by
    ext z; simp only [model, rad]; ring
  have D0 : ∀ t ≤ T, dft k T lam lam' t = 0 := fun t ht =>
    dft_zero (by linarith) (by linarith) ht
  have iD := integrable_pair g (dft_continuous hk T lam lam') hT0 D0 hχ
  have iP : Integrable fun z => model g k T lam z * χ z :=
    integrable_pair g cp.continuous hT0 (fun t ht => prof_zero_left ht) hχ
  have e4 : ∫ z, g.Ψ z * rad (fun t => Real.exp (-(2 * t)) *
        (-(deriv (deriv (prof k T lam)) t + deriv (deriv (prof k T lam')) t)
          - s ^ 2 * (prof k T lam t + prof k T lam' t)
          + lam' * Real.exp (2 * t) * (prof k T lam t + prof k T lam' t))) z * χ z
      = (lam' - lam) * ip6 (model g k T lam) χ
        - ∫ z, g.Ψ z * rad (dft k T lam lam') z * χ z := by
    unfold ip6
    rw [← integral_const_mul, ← integral_sub (iP.const_mul _) iD]
    refine integral_congr_ae (ae_of_all _ fun z => ?_)
    simp only [model, rad]
    generalize Real.log ‖z‖ = t
    have a1 := prof_defect hk h0 h4 t
    have a2 := prof_defect hk h0' h4' t
    have a3 : Real.exp (-(2 * t)) * Real.exp (2 * t) = 1 := by rw [← Real.exp_add]; simp
    rw [dft]
    linear_combination (g.Ψ z * χ z * Real.exp (-(2 * t))) * a1
      + (g.Ψ z * χ z * Real.exp (-(2 * t))) * a2
      + (g.Ψ z * χ z * (lam' - lam) * prof k T lam t) * a3
  rw [e3, en6_add_left hV.smooth.continuous mm mm' hχ, ip6_add_left mm mm' hχ, e4] at w
  -- the two estimates
  have bD := dft_int hk hB hK hC h0 h1 h0' hle htl h3
  rw [← hQ₂] at bD
  have b1 := pair_le g (dft_continuous hk T lam lam') hT D0 bD.1 bD.2 hχ
  have bT := sum_tube_int hk (T := T) hK0 hB hK hC h0 h1 hs htl
  rw [← hQ₃] at bT
  have cH : Continuous fun t => Real.exp (-(2 * t)) * (|prof k T lam t + prof k T lam' t|
      + 2 * |deriv (prof k T lam) t + deriv (prof k T lam') t|) := by
    have c1 := cp.continuous
    have c2 := cp'.continuous
    have c3 := dprof_continuous hk T lam
    have c4 := dprof_continuous hk T lam'
    fun_prop
  have b2 := tube_le g cH hT (fun t ht => by
    rw [prof_zero_left ht, prof_zero_left ht, deriv_prof_zero_left hk ht,
      deriv_prof_zero_left hk ht]
    simp) (fun t => by positivity) bT.1 bT.2 hχ
  rw [sqrt_rpow h0 (by positivity)] at b1 b2
  have hL : 0 ≤ lam ^ (3 / 4 : ℝ) := Real.rpow_nonneg h0.le _
  have hS := Real.sqrt_nonneg (ip6 χ χ)
  generalize (∫ z, g.Ψ z * rad (dft k T lam lam') z * χ z) = I at w b1
  have e5 : (en6 V (model g k T lam) χ + en6 V (model g k T lam') χ)
        + lam' * (ip6 (model g k T lam) χ + ip6 (model g k T lam') χ)
        - (lam' - lam) * ip6 (model g k T lam) χ
      = ((en6 V (model g k T lam) χ + en6 V (model g k T lam') χ)
        + lam' * (ip6 (model g k T lam) χ + ip6 (model g k T lam') χ)
        - ((lam' - lam) * ip6 (model g k T lam) χ - I)) - I := by ring
  rw [e5]
  refine (abs_sub _ _).trans ((add_le_add w b1).trans ?_)
  calc _ ≤ g.C * (√(g.C * Q₃) * lam ^ (3 / 4 : ℝ) * √(ip6 χ χ))
        + √((g.v + g.C) * Q₂) * lam ^ (3 / 4 : ℝ) * √(ip6 χ χ) := by gcongr
    _ = (g.C * √(g.C * Q₃) + √((g.v + g.C) * Q₂)) * (lam ^ (3 / 4 : ℝ) * √(ip6 χ χ)) := by ring
    _ ≤ (g.C * √(g.C * Q₃) + √((g.v + g.C) * Q₂) + 1)
        * (lam ^ (3 / 4 : ℝ) * √(ip6 χ χ)) :=
        mul_le_mul_of_nonneg_right (by linarith) (mul_nonneg hL hS)
    _ = _ := by ring

end ModelFunMain

end Efimov

end


section

/-! Every approximate eigenfunction with small eigenvalue is close in `L²` to a multiple of the
model function.

Outline. Let `χ = ψ - c D`, `D` the model function and `c` the constant supplied by `duality`.
With the weight `W = rad (wt T lam)`, `wt T lam t = ζ(t - T - 1) (exp (-2 t) + lam) ^ (-1/2)`, the
function `K = W χ / Ψ` vanishes for `‖z‖ ≤ exp (T + 1)`, and
* `energy_id`, `loc_error`: the form of `K` is `en6 V χ (W² χ)` up to `∫ (W χ)² / ‖z‖²` and the mass
  of `χ` in a fixed ball;
* `resid`: `en6 V χ (W² χ) + lam ∫ (W χ)²` is small, by the equations for `ψ` and for `D`;
* `pair_bound`: the pairing of `K` with a radial function `q` is a small multiple of the norm of `q`;
* `lower`: `∫ χ²` is at most the mass in a fixed ball plus `∫ (W χ)² (1 / ‖z‖² + lam)`.
Together with `coercive` this gives the quantitative estimate `main_bound`, and `vanish` finishes
the proof. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace ThmC

variable {V : Space → ℝ} {s : ℝ}

/-! ### The one-dimensional weight -/

/-- The radial weight `smoothTransition (t - T - 1) / √(exp (-2 t) + lam)`. -/
noncomputable def wt (T lam t : ℝ) : ℝ :=
  Real.smoothTransition (t - T - 1) / √(Real.exp (-(2 * t)) + lam)

theorem wt_smooth {lam : ℝ} (hl : 0 < lam) (T : ℝ) : ContDiff ℝ ∞ (wt T lam) := by
  have h1 : ContDiff ℝ ∞ fun t : ℝ => Real.smoothTransition (t - T - 1) :=
    Real.smoothTransition.contDiff.comp (by fun_prop)
  have h2 : ContDiff ℝ ∞ fun t : ℝ => Real.exp (-(2 * t)) + lam := by fun_prop
  have h3 : ∀ t : ℝ, Real.exp (-(2 * t)) + lam ≠ 0 := fun t => by positivity
  exact h1.div (h2.sqrt h3) (fun t => by positivity)

theorem wt_zero {T lam t : ℝ} (ht : t ≤ T + 1) : wt T lam t = 0 := by
  unfold wt
  rw [Real.smoothTransition.zero_of_nonpos (by linarith), zero_div]

theorem wt_nonneg (T lam t : ℝ) : 0 ≤ wt T lam t :=
  div_nonneg (Real.smoothTransition.nonneg _) (Real.sqrt_nonneg _)

theorem wt_sq {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    wt T lam t ^ 2 * (Real.exp (-(2 * t)) + lam) = Real.smoothTransition (t - T - 1) ^ 2 := by
  have h : 0 < Real.exp (-(2 * t)) + lam := by positivity
  unfold wt
  rw [div_pow, Real.sq_sqrt h.le, div_mul_cancel₀ _ h.ne']

theorem wt_sq_le {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    wt T lam t ^ 2 * (Real.exp (-(2 * t)) + lam) ≤ 1 := by
  rw [wt_sq hl]
  exact pow_le_one₀ (Real.smoothTransition.nonneg _) (Real.smoothTransition.le_one _)

theorem wt_sq_one {lam : ℝ} (hl : 0 < lam) {T t : ℝ} (ht : T + 2 ≤ t) :
    wt T lam t ^ 2 * (Real.exp (-(2 * t)) + lam) = 1 := by
  rw [wt_sq hl, Real.smoothTransition.one_of_one_le (by linarith), one_pow]

theorem wt_sq_mul_exp_le {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    wt T lam t ^ 2 * Real.exp (-(2 * t)) ≤ 1 := by
  have h := wt_sq_le hl T t
  have := mul_nonneg (sq_nonneg (wt T lam t)) hl.le
  linarith [mul_add (wt T lam t ^ 2) (Real.exp (-(2 * t))) lam]

theorem wt_sq_mul_lam_le {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    wt T lam t ^ 2 * lam ≤ 1 := by
  have h := wt_sq_le hl T t
  have := mul_nonneg (sq_nonneg (wt T lam t)) (Real.exp_pos (-(2 * t))).le
  linarith [mul_add (wt T lam t ^ 2) (Real.exp (-(2 * t))) lam]

theorem wt_sq_le_exp {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    wt T lam t ^ 2 ≤ Real.exp (2 * t) := by
  have h := wt_sq_mul_exp_le hl T t
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_one (Real.exp_pos _)] at h
  exact h

theorem wt_sq_le_inv {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    wt T lam t ^ 2 ≤ 1 / lam := by
  rw [le_div_iff₀ hl]; exact wt_sq_mul_lam_le hl T t

theorem deriv_st_zero {x : ℝ} (hx : x < 0 ∨ 1 < x) : deriv Real.smoothTransition x = 0 := by
  rcases hx with hx | hx
  · have : Real.smoothTransition =ᶠ[𝓝 x] fun _ => 0 := by
      filter_upwards [isOpen_Iio.mem_nhds hx] with y hy
      exact Real.smoothTransition.zero_of_nonpos (le_of_lt hy)
    rw [this.deriv_eq]; simp
  · have : Real.smoothTransition =ᶠ[𝓝 x] fun _ => 1 := by
      filter_upwards [isOpen_Ioi.mem_nhds hx] with y hy
      exact Real.smoothTransition.one_of_one_le (le_of_lt hy)
    rw [this.deriv_eq]; simp

theorem deriv_st_bdd : ∃ C, 0 ≤ C ∧ ∀ x, |deriv Real.smoothTransition x| ≤ C := by
  have hc : Continuous (deriv Real.smoothTransition) :=
    (Real.smoothTransition.contDiff (n := 1)).continuous_deriv (by norm_num)
  obtain ⟨C, hC⟩ := isCompact_Icc.exists_bound_of_continuousOn
    (hc.continuousOn (s := Icc (0 : ℝ) 1))
  have h0 : 0 ≤ C := (norm_nonneg _).trans (hC 0 (by simp))
  refine ⟨C, h0, fun x => ?_⟩
  by_cases hx : x ∈ Icc (0 : ℝ) 1
  · exact hC x hx
  · rw [deriv_st_zero, abs_zero]
    · exact h0
    · by_contra h
      push Not at h
      exact hx ⟨h.1, h.2⟩

theorem wt_deriv {lam : ℝ} (hl : 0 < lam) (T t : ℝ) :
    deriv (wt T lam) t = deriv Real.smoothTransition (t - T - 1) / √(Real.exp (-(2 * t)) + lam)
      + wt T lam t * (Real.exp (-(2 * t)) / (Real.exp (-(2 * t)) + lam)) := by
  have h : 0 < Real.exp (-(2 * t)) + lam := by positivity
  have h1 : HasDerivAt (fun t : ℝ => Real.smoothTransition (t - T - 1))
      (deriv Real.smoothTransition (t - T - 1)) t := by
    have a : HasDerivAt Real.smoothTransition (deriv Real.smoothTransition (t - T - 1))
        (t - T - 1) :=
      ((Real.smoothTransition.contDiff (n := 1)).differentiable (by norm_num) _).hasDerivAt
    have b : HasDerivAt (fun t : ℝ => t - T - 1) 1 t :=
      ((hasDerivAt_id t).sub_const T).sub_const 1
    have c := a.comp t b
    rw [mul_one] at c
    exact c
  have h2 : HasDerivAt (fun t : ℝ => Real.exp (-(2 * t)) + lam) (-2 * Real.exp (-(2 * t))) t := by
    have b : HasDerivAt (fun t : ℝ => -(2 * t)) (-2) t :=
      (((hasDerivAt_id t).const_mul 2).neg).congr_deriv (by simp)
    exact ((b.exp).add_const lam).congr_deriv (by ring)
  have h3 := h1.div (h2.sqrt h.ne') (Real.sqrt_pos.2 h).ne'
  have h4 : deriv (wt T lam) t = _ := h3.deriv
  rw [h4]
  have hs : 0 < √(Real.exp (-(2 * t)) + lam) := Real.sqrt_pos.2 h
  have hs2 : √(Real.exp (-(2 * t)) + lam) ^ 2 = Real.exp (-(2 * t)) + lam := Real.sq_sqrt h.le
  unfold wt
  set r := √(Real.exp (-(2 * t)) + lam) with hr
  rw [← hs2]
  field_simp
  ring

theorem wt_deriv_sq : ∃ C, 0 < C ∧ ∀ T lam t, 0 < lam → deriv (wt T lam) t ^ 2 ≤
    wt T lam t ^ 2 + (Icc (T + 1) (T + 2)).indicator (fun t => C * Real.exp (2 * t)) t := by
  obtain ⟨C, hC0, hC⟩ := deriv_st_bdd
  refine ⟨2 * C ^ 2 + 2, by positivity, fun T lam t hl => ?_⟩
  have h : 0 < Real.exp (-(2 * t)) + lam := by positivity
  have hθ0 : 0 ≤ Real.exp (-(2 * t)) / (Real.exp (-(2 * t)) + lam) := by positivity
  have hθ1 : Real.exp (-(2 * t)) / (Real.exp (-(2 * t)) + lam) ≤ 1 := by
    rw [div_le_one h]; linarith
  have hw := wt_nonneg T lam t
  rw [wt_deriv hl]
  set θ := Real.exp (-(2 * t)) / (Real.exp (-(2 * t)) + lam) with hθ
  have hw1 : (wt T lam t * θ) ^ 2 ≤ wt T lam t ^ 2 := by
    rw [mul_pow]
    exact mul_le_of_le_one_right (sq_nonneg _) (pow_le_one₀ hθ0 hθ1)
  by_cases ht : t ∈ Icc (T + 1) (T + 2)
  · rw [indicator_of_mem ht]
    have h1 : (deriv Real.smoothTransition (t - T - 1) / √(Real.exp (-(2 * t)) + lam)) ^ 2
        ≤ C ^ 2 * Real.exp (2 * t) := by
      rw [div_pow, Real.sq_sqrt h.le, div_le_iff₀ h]
      have e1 : deriv Real.smoothTransition (t - T - 1) ^ 2 ≤ C ^ 2 := by
        rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hC _) 2
      have e2 : Real.exp (2 * t) * Real.exp (-(2 * t)) = 1 := by
        rw [← Real.exp_add]; simp
      have e3 : 0 ≤ C ^ 2 * Real.exp (2 * t) * lam := by positivity
      calc deriv Real.smoothTransition (t - T - 1) ^ 2 ≤ C ^ 2 := e1
        _ = C ^ 2 * (Real.exp (2 * t) * Real.exp (-(2 * t))) := by rw [e2, mul_one]
        _ ≤ C ^ 2 * Real.exp (2 * t) * (Real.exp (-(2 * t)) + lam) := by nlinarith
    have h2 := wt_sq_le_exp hl T t
    set p := deriv Real.smoothTransition (t - T - 1) / √(Real.exp (-(2 * t)) + lam)
    set q := wt T lam t * θ
    nlinarith [sq_nonneg (p - q)]
  · rw [indicator_of_notMem ht, deriv_st_zero, zero_div, zero_add, add_zero]
    · exact hw1
    · by_contra hcon
      push Not at hcon
      exact ht ⟨by linarith [hcon.1], by linarith [hcon.2]⟩

theorem exp_tl {lam : ℝ} (hl : 0 < lam) : Real.exp (tl lam) = 1 / √lam := by
  unfold tl
  rw [neg_div, Real.exp_neg, one_div]
  congr 1
  rw [Real.sqrt_eq_rpow, Real.rpow_def_of_pos hl]
  congr 1; ring

theorem wt_int {lam : ℝ} (hl : 0 < lam) (T : ℝ) :
    Integrable (fun t => Real.exp (-t) * wt T lam t ^ 2) ∧
      ∫ t, Real.exp (-t) * wt T lam t ^ 2 ≤ 2 / √lam := by
  set f : ℝ → ℝ := fun t => Real.exp (-t) * wt T lam t ^ 2 with hf
  have hs : 0 < √lam := Real.sqrt_pos.2 hl
  have hs2 : √lam * √lam = lam := Real.mul_self_sqrt hl.le
  have hc : Continuous f := by
    have := (wt_smooth hl T).continuous
    fun_prop
  have h0 : ∀ t, 0 ≤ f t := fun t => by positivity
  have b1 : ∀ t, f t ≤ Real.exp t := fun t => by
    have e : Real.exp (-t) * Real.exp (2 * t) = Real.exp t := by
      rw [← Real.exp_add]; ring_nf
    rw [← e]
    exact mul_le_mul_of_nonneg_left (wt_sq_le_exp hl T t) (Real.exp_pos _).le
  have b2 : ∀ t, f t ≤ 1 / lam * Real.exp (-t) := fun t => by
    rw [hf, mul_comm (1 / lam)]
    exact mul_le_mul_of_nonneg_left (wt_sq_le_inv hl T t) (Real.exp_pos _).le
  have i1 : IntegrableOn f (Iic (tl lam)) := by
    refine Integrable.mono' (integrableOn_exp_Iic (tl lam)) hc.aestronglyMeasurable
      (ae_of_all _ fun t => ?_)
    rw [Real.norm_of_nonneg (h0 t)]; exact b1 t
  have i2 : IntegrableOn f (Ioi (tl lam)) := by
    refine Integrable.mono' ((integrableOn_exp_neg_Ioi (tl lam)).const_mul (1 / lam))
      hc.aestronglyMeasurable (ae_of_all _ fun t => ?_)
    rw [Real.norm_of_nonneg (h0 t)]; exact b2 t
  have hi : Integrable f := by
    rw [← integrableOn_univ, ← Iic_union_Ioi (a := tl lam)]
    exact i1.union i2
  refine ⟨hi, ?_⟩
  rw [← intervalIntegral.integral_Iic_add_Ioi i1 i2]
  have c1 : ∫ t in Iic (tl lam), f t ≤ 1 / √lam := by
    rw [← exp_tl hl, ← integral_exp_Iic (tl lam)]
    exact setIntegral_mono i1 (integrableOn_exp_Iic (tl lam)) b1
  have c2 : ∫ t in Ioi (tl lam), f t ≤ 1 / √lam := by
    calc ∫ t in Ioi (tl lam), f t ≤ ∫ t in Ioi (tl lam), 1 / lam * Real.exp (-t) :=
          setIntegral_mono i2 ((integrableOn_exp_neg_Ioi (tl lam)).const_mul (1 / lam)) b2
      _ = 1 / √lam := by
          rw [integral_const_mul, integral_exp_neg_Ioi, Real.exp_neg, exp_tl hl]
          field_simp
          nlinarith
  calc _ ≤ 1 / √lam + 1 / √lam := add_le_add c1 c2
    _ = 2 / √lam := by ring

/-! ### Functions on the configuration space -/

theorem cont_div_sq {f : E6 → ℝ} (hf : Continuous f) {r : ℝ} (hr : 0 < r)
    (h0 : ∀ z, ‖z‖ ≤ r → f z = 0) : Continuous fun z => f z / ‖z‖ ^ 2 := by
  rw [continuous_iff_continuousAt]
  intro z
  by_cases hz : z = 0
  · have : (fun z => f z / ‖z‖ ^ 2) =ᶠ[𝓝 z] fun _ => 0 := by
      have hU : Metric.ball (0 : E6) r ∈ 𝓝 z := by rw [hz]; exact Metric.ball_mem_nhds _ hr
      filter_upwards [hU] with w hw
      rw [h0 w (mem_ball_zero_iff.1 hw).le, zero_div]
    exact continuousAt_const.congr this.symm
  · exact hf.continuousAt.div (continuous_norm.pow 2).continuousAt
      (pow_ne_zero 2 (norm_ne_zero_iff.2 hz))

theorem exp_log_norm {z : E6} (hz : z ≠ 0) : Real.exp (2 * Real.log ‖z‖) = ‖z‖ ^ 2 := by
  rw [mul_comm, Real.exp_mul, Real.exp_log (norm_pos_iff.2 hz)]; norm_num

theorem exp_neg_log_norm {z : E6} (hz : z ≠ 0) :
    Real.exp (-(2 * Real.log ‖z‖)) = 1 / ‖z‖ ^ 2 := by
  rw [Real.exp_neg, exp_log_norm hz, one_div]

/-- The weight on the configuration space. -/
noncomputable def Wt (T lam : ℝ) : E6 → ℝ := rad (wt T lam)

theorem Wt_smooth {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam) : ContDiff ℝ ∞ (Wt T lam) :=
  rad_contDiff (n := ⊤) (wt_smooth hl T) (by linarith : (0 : ℝ) ≤ T + 1) (fun _ ht => wt_zero ht)

theorem Wt_zero {T lam : ℝ} (hT : 0 ≤ T) {z : E6} (hz : ‖z‖ ≤ Real.exp (T + 1)) :
    Wt T lam z = 0 := by
  apply wt_zero
  rcases eq_or_ne z 0 with rfl | hne
  · simp; linarith
  · rwa [Real.log_le_iff_le_exp (norm_pos_iff.2 hne)]

theorem Wt_inv (T lam : ℝ) : Inv6 (Wt T lam) := rad_inv _

theorem mul_mem {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    (fun z => Wt T lam z * χ z) ∈ D6 := D6_mul hχ (Wt_smooth hT hl) (Wt_inv T lam)

theorem sq_mul_mem {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    (fun z => Wt T lam z ^ 2 * χ z) ∈ D6 := by
  have := mul_mem hT hl (mul_mem hT hl hχ)
  convert this using 2 with z
  ring

/-- The function to which the coercivity estimate is applied. -/
noncomputable def Kf (g : Geom V s) (T lam : ℝ) (χ : E6 → ℝ) (z : E6) : ℝ :=
  Wt T lam z * (χ z / g.Ψ z)

theorem Kf_mem (g : Geom V s) {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam) {χ : E6 → ℝ}
    (hχ : χ ∈ D6) : Kf g T lam χ ∈ D6 := mul_mem hT hl (D6_div g hχ)

theorem Kf_sq (g : Geom V s) (T lam : ℝ) (χ : E6 → ℝ) (z : E6) :
    g.Ψ z ^ 2 * Kf g T lam χ z ^ 2 = (Wt T lam z * χ z) ^ 2 := by
  have := (g.posΨ z).ne'
  unfold Kf
  field_simp

theorem int_cc {f : E6 → ℝ} (hc : Continuous f) (hs : HasCompactSupport f) : Integrable f :=
  hc.integrable_of_hasCompactSupport hs

theorem grad_cont6 {χ : E6 → ℝ} (hχ : ContDiff ℝ ∞ χ) : Continuous (∇ χ) :=
  grad_continuous (hχ.of_le (by exact_mod_cast le_top))

theorem ims_pt {W φ : E6 → ℝ} {z : E6} (hW : DifferentiableAt ℝ W z)
    (hφ : DifferentiableAt ℝ φ z) :
    ⟪∇ φ z, ∇ (fun z => W z ^ 2 * φ z) z⟫_ℝ
      = ‖∇ (fun z => W z * φ z) z‖ ^ 2 - φ z ^ 2 * ‖∇ W z‖ ^ 2 := by
  have e : (fun z => W z ^ 2 * φ z) = fun z => W z * (W z * φ z) := by ext z; ring
  have h2 : DifferentiableAt ℝ (fun z => W z * φ z) z := hW.mul hφ
  rw [e, grad_mul hW h2, grad_mul hW hφ, ← real_inner_self_eq_norm_sq,
    ← real_inner_self_eq_norm_sq]
  simp only [inner_add_left, inner_add_right, inner_smul_left, inner_smul_right, conj_trivial]
  rw [real_inner_comm (∇ W z) (∇ φ z)]
  ring

/-- The localised energy identity. -/
theorem energy_id (hV : Continuous V) (g : Geom V s) {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam)
    {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    ∫ z, (g.Ψ z ^ 2 * ‖∇ (Kf g T lam χ) z‖ ^ 2 + Hop V g.Ψ z * g.Ψ z * Kf g T lam χ z ^ 2)
      = en6 V χ (fun z => Wt T lam z ^ 2 * χ z)
        + ∫ z, χ z ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2 := by
  have hW := Wt_smooth hT hl
  have hφ : (fun z => χ z / g.Ψ z) ∈ D6 := D6_div g hχ
  have hK := Kf_mem g hT hl hχ
  have hη : (fun z => Wt T lam z ^ 2 * (χ z / g.Ψ z)) ∈ D6 := sq_mul_mem hT hl hφ
  have hΨ2 : ContDiff ℝ 2 g.Ψ := g.smoothΨ.of_le (WithTop.coe_le_coe.2 (le_top (a := (2 : ℕ∞))))
  have e1 : (fun z => g.Ψ z * (χ z / g.Ψ z)) = χ := by
    ext z; have := (g.posΨ z).ne'; field_simp
  have e2 : (fun z => g.Ψ z * (Wt T lam z ^ 2 * (χ z / g.Ψ z)))
      = fun z => Wt T lam z ^ 2 * χ z := by
    ext z; have := (g.posΨ z).ne'; field_simp
  have key := en6_mul_mul hV hΨ2 (hφ.1.of_le (by exact_mod_cast le_top))
    (hη.1.of_le (by exact_mod_cast le_top)) hη.2.1
  rw [e1, e2] at key
  have i1 : Integrable fun z => χ z ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2 := by
    refine int_cc ((hχ.1.continuous.pow 2).mul ((grad_cont6 hW).norm.pow 2)) ?_
    refine hχ.2.1.mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]
  have i2 : Integrable fun z => (g.Ψ z ^ 2 * ⟪∇ (fun z => χ z / g.Ψ z) z,
      ∇ (fun z => Wt T lam z ^ 2 * (χ z / g.Ψ z)) z⟫_ℝ
      + Hop V g.Ψ z * g.Ψ z * (χ z / g.Ψ z * (Wt T lam z ^ 2 * (χ z / g.Ψ z)))) := by
    refine int_cc ?_ ?_
    · exact ((g.smoothΨ.continuous.pow 2).mul ((grad_cont6 hφ.1).inner (grad_cont6 hη.1))).add
        (((Hop_continuous hV hΨ2).mul g.smoothΨ.continuous).mul
          (hφ.1.continuous.mul hη.1.continuous))
    · refine HasCompactSupport.add ?_ ?_
      · refine (grad_compact hη.2.1).mono fun z hz => ?_
        simp only [Function.mem_support] at hz ⊢
        contrapose! hz; simp [hz]
      · exact (hη.2.1.mul_left).mul_left
  rw [key, ← integral_add i2 i1]
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  have dW := hW.differentiable (by simp) z
  have dφ := hφ.1.differentiable (by simp) z
  have hp := ims_pt dW dφ
  have hK' : Kf g T lam χ = fun z => Wt T lam z * (χ z / g.Ψ z) := rfl
  simp only
  rw [hp, hK']
  have := (g.posΨ z).ne'
  field_simp
  ring

/-- Bound for the gradient of the weight. -/
theorem grad_Wt : ∃ C, 0 < C ∧ ∀ T lam, 0 ≤ T → 0 < lam → ∀ z,
    ‖∇ (Wt T lam) z‖ ^ 2 ≤ Wt T lam z ^ 2 / ‖z‖ ^ 2
      + (Metric.ball (0 : E6) (Real.exp (T + 3))).indicator (fun _ => C) z ∧
    ‖∇ (Wt T lam) z‖ ^ 2 ≤ 1 + C := by
  obtain ⟨C, hC0, hC⟩ := wt_deriv_sq
  refine ⟨C, hC0, fun T lam hT hl z => ?_⟩
  by_cases hz : z = 0
  · have h0 : ∇ (Wt T lam) z = 0 := by
      have : Wt T lam =ᶠ[𝓝 z] fun _ => 0 := by
        have hU : Metric.ball (0 : E6) (Real.exp (T + 1)) ∈ 𝓝 z := by
          rw [hz]; exact Metric.ball_mem_nhds _ (Real.exp_pos _)
        filter_upwards [hU] with w hw
        exact Wt_zero hT (mem_ball_zero_iff.1 hw).le
      unfold gradient
      rw [this.fderiv_eq]; simp
    rw [h0]
    refine ⟨?_, by simp; positivity⟩
    have : 0 ≤ (Metric.ball (0 : E6) (Real.exp (T + 3))).indicator (fun _ => C) z :=
      indicator_nonneg (fun _ _ => hC0.le) _
    have h2 : 0 ≤ Wt T lam z ^ 2 / ‖z‖ ^ 2 := by positivity
    simpa using add_nonneg h2 this
  · have hn : 0 < ‖z‖ := norm_pos_iff.2 hz
    have h1 : ‖∇ (Wt T lam) z‖ ^ 2 = deriv (wt T lam) (Real.log ‖z‖) ^ 2 / ‖z‖ ^ 2 :=
      norm_grad_rad hz ((wt_smooth hl T).differentiable (by simp) _)
    have h2 := hC T lam (Real.log ‖z‖) hl
    have h3 : ‖∇ (Wt T lam) z‖ ^ 2 ≤ Wt T lam z ^ 2 / ‖z‖ ^ 2
        + (Icc (T + 1) (T + 2)).indicator (fun _ => C) (Real.log ‖z‖) := by
      rw [h1, div_le_iff₀ (by positivity), add_mul, div_mul_cancel₀ _ (by positivity)]
      refine h2.trans (add_le_add le_rfl (le_of_eq ?_))
      by_cases ht : Real.log ‖z‖ ∈ Icc (T + 1) (T + 2)
      · rw [indicator_of_mem ht, indicator_of_mem ht, exp_log_norm hz]
      · rw [indicator_of_notMem ht, indicator_of_notMem ht, zero_mul]
    have h4 : Wt T lam z ^ 2 / ‖z‖ ^ 2 ≤ 1 := by
      have := wt_sq_mul_exp_le hl T (Real.log ‖z‖)
      rw [exp_neg_log_norm hz, mul_one_div] at this
      exact this
    refine ⟨h3.trans (add_le_add le_rfl ?_), h3.trans (add_le_add h4 ?_)⟩
    · by_cases ht : Real.log ‖z‖ ∈ Icc (T + 1) (T + 2)
      · rw [indicator_of_mem ht, indicator_of_mem]
        rw [mem_ball_zero_iff, ← Real.log_lt_iff_lt_exp hn]
        linarith [ht.2]
      · rw [indicator_of_notMem ht]
        exact indicator_nonneg (fun _ _ => hC0.le) _
    · by_cases ht : Real.log ‖z‖ ∈ Icc (T + 1) (T + 2)
      · rw [indicator_of_mem ht]
      · rw [indicator_of_notMem ht]; exact hC0.le

theorem int_sq {χ : E6 → ℝ} (hχ : χ ∈ D6) : Integrable fun z => χ z ^ 2 := by
  refine int_cc (hχ.1.continuous.pow 2) (hχ.2.1.mono fun z hz => ?_)
  simp only [Function.mem_support] at hz ⊢
  contrapose! hz; simp [hz]

theorem int_grad_sq {χ : E6 → ℝ} (hχ : χ ∈ D6) : Integrable fun z => ‖∇ χ z‖ ^ 2 := by
  refine int_cc ((grad_cont6 hχ.1).norm.pow 2) ((grad_compact hχ.2.1).mono fun z hz => ?_)
  simp only [Function.mem_support] at hz ⊢
  contrapose! hz; simp [hz]

theorem ip6_self (χ : E6 → ℝ) : ip6 χ χ = ∫ z, χ z ^ 2 := by
  unfold ip6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only; ring

/-- The weighted function divided by the hyperradius is square integrable. -/
theorem int_hardy {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    Integrable fun z => (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2 := by
  have hm := mul_mem hT hl hχ
  refine int_cc (cont_div_sq (hm.1.continuous.pow 2) (Real.exp_pos (T + 1)) fun z hz => ?_) ?_
  · simp [Wt_zero hT hz]
  · refine hm.2.1.mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]

/-- The localisation error. -/
theorem loc_error : ∃ C, 0 < C ∧ ∀ T lam χ, 0 ≤ T → 0 < lam → χ ∈ D6 →
    ∫ z, χ z ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2 ≤ (∫ z, (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2)
      + C * ∫ z in Metric.ball (0 : E6) (Real.exp (T + 3)), χ z ^ 2 := by
  obtain ⟨C, hC0, hC⟩ := grad_Wt
  refine ⟨C, hC0, fun T lam χ hT hl hχ => ?_⟩
  have i1 : Integrable fun z => χ z ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2 := by
    refine int_cc ((hχ.1.continuous.pow 2).mul
      ((grad_cont6 (Wt_smooth hT hl)).norm.pow 2)) ?_
    refine hχ.2.1.mono fun z hz => ?_
    simp only [Function.mem_support] at hz ⊢
    contrapose! hz; simp [hz]
  have i2 := int_hardy hT hl hχ
  have i3 : Integrable
      ((Metric.ball (0 : E6) (Real.exp (T + 3))).indicator fun z => C * χ z ^ 2) :=
    ((int_sq hχ).const_mul C).indicator measurableSet_ball
  rw [← integral_const_mul, ← integral_indicator measurableSet_ball, ← integral_add i2 i3]
  refine integral_mono i1 (i2.add i3) fun z => ?_
  have h := (hC T lam hT hl z).1
  have h2 := mul_le_mul_of_nonneg_left h (sq_nonneg (χ z))
  refine h2.trans (le_of_eq ?_)
  by_cases hz : z ∈ Metric.ball (0 : E6) (Real.exp (T + 3))
  · simp only [indicator_of_mem hz]; ring
  · simp only [indicator_of_notMem hz]; ring

/-- The weighted quantities control the whole `L²` norm. -/
theorem lower {T lam : ℝ} (hT : 0 ≤ T) (hl : 0 < lam) {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    ∫ z, χ z ^ 2 ≤ (∫ z in Metric.ball (0 : E6) (Real.exp (T + 3)), χ z ^ 2)
      + ((∫ z, (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2) + lam * ∫ z, (Wt T lam z * χ z) ^ 2) := by
  have i1 := int_sq hχ
  have i2 := int_hardy hT hl hχ
  have i3 := (int_sq (mul_mem hT hl hχ)).const_mul lam
  have i4 : Integrable ((Metric.ball (0 : E6) (Real.exp (T + 3))).indicator fun z => χ z ^ 2) :=
    i1.indicator measurableSet_ball
  have i5 : Integrable fun z => (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2
      + lam * (Wt T lam z * χ z) ^ 2 := i2.add i3
  rw [← integral_const_mul, ← integral_indicator measurableSet_ball, ← integral_add i2 i3,
    ← integral_add i4 i5]
  refine integral_mono i1 (i4.add i5) fun z => ?_
  simp only
  by_cases hz : z ∈ Metric.ball (0 : E6) (Real.exp (T + 3))
  · rw [indicator_of_mem hz]
    have : 0 ≤ (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2 := by positivity
    have : 0 ≤ lam * (Wt T lam z * χ z) ^ 2 := by positivity
    linarith
  · rw [indicator_of_notMem hz, zero_add]
    rw [mem_ball_zero_iff, not_lt] at hz
    have hn : 0 < ‖z‖ := (Real.exp_pos _).trans_le hz
    have hz0 : z ≠ 0 := norm_pos_iff.1 hn
    have ht : T + 2 ≤ Real.log ‖z‖ := by
      rw [Real.le_log_iff_exp_le hn]
      exact (Real.exp_le_exp.2 (by linarith)).trans hz
    have h1 := wt_sq_one hl ht
    rw [exp_neg_log_norm hz0] at h1
    have h2 : (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2 + lam * (Wt T lam z * χ z) ^ 2
        = χ z ^ 2 * (wt T lam (Real.log ‖z‖) ^ 2 * (1 / ‖z‖ ^ 2 + lam)) := by
      unfold Wt rad; ring
    rw [h2, h1, mul_one]

/-! ### Size of the test function, and the tube term -/

theorem pot6_nonpos (hV0 : ∀ x, V x ≤ 0) (z : E6) : pot6 V z ≤ 0 := by
  unfold pot6; linarith [hV0 z.fst, hV0 (ex6 z).fst, hV0 (ex6 (flip6 z)).fst]

theorem en6_upper (hV : Continuous V) (hV0 : ∀ x, V x ≤ 0) {ψ : E6 → ℝ} (h : ψ ∈ D6) :
    en6 V ψ ψ ≤ ∫ z, ‖∇ ψ z‖ ^ 2 := by
  unfold en6
  simp only [real_inner_self_eq_norm_sq]
  have i1 : Integrable fun z => pot6 V z * ψ z * ψ z :=
    int_cc (((pot6_continuous hV).mul h.1.continuous).mul h.1.continuous) h.2.1.mul_left
  refine integral_mono ((int_grad_sq h).add i1) (int_grad_sq h) fun z => ?_
  simp only
  have := mul_nonneg (neg_nonneg.2 (pot6_nonpos hV0 z)) (mul_self_nonneg (ψ z))
  linarith

theorem norm_add_sq_le {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (a b : E) :
    ‖a + b‖ ^ 2 ≤ 2 * ‖a‖ ^ 2 + 2 * ‖b‖ ^ 2 := by
  have h := parallelogram_law_with_norm ℝ a b
  nlinarith [sq_nonneg ‖a - b‖]

/-- Size of the test function `W² χ` in the form norm and in `L²`. -/
theorem form_weight (hV : Continuous V) (hV0 : ∀ x, V x ≤ 0) {M : ℝ} (hM : 0 ≤ M) :
    ∃ C, 0 < C ∧ ∀ T lam χ, 0 ≤ T → 0 < lam → lam ≤ 1 → χ ∈ D6 →
      en6 V (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z)
        + (M + 1) * ip6 (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z)
        ≤ C / lam ^ 2 * ((∫ z, ‖∇ χ z‖ ^ 2) + ∫ z, χ z ^ 2) ∧
      ip6 (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z)
        ≤ 1 / lam ^ 2 * ∫ z, χ z ^ 2 := by
  obtain ⟨C, hC0, hC⟩ := grad_Wt
  refine ⟨2 + 8 * (1 + C) + (M + 1), by positivity, fun T lam χ hT hl hl1 hχ => ?_⟩
  have hW := Wt_smooth hT hl
  have hη := sq_mul_mem hT hl hχ
  have hw : ∀ z, Wt T lam z ^ 2 ≤ 1 / lam := fun z => wt_sq_le_inv hl T _
  have hl2 : 1 / lam ≤ 1 / lam ^ 2 := by
    apply one_div_le_one_div_of_le (by positivity)
    nlinarith
  have hw4 : ∀ z, (Wt T lam z ^ 2) ^ 2 ≤ 1 / lam ^ 2 := fun z => by
    have := pow_le_pow_left₀ (sq_nonneg _) (hw z) 2
    rwa [div_pow, one_pow] at this
  have p1 : ∀ z, (Wt T lam z ^ 2 * χ z) ^ 2 ≤ 1 / lam ^ 2 * χ z ^ 2 := fun z => by
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_right (hw4 z) (sq_nonneg _)
  have p2 : ∀ z, ‖∇ (fun z => Wt T lam z ^ 2 * χ z) z‖ ^ 2
      ≤ 1 / lam ^ 2 * (2 * ‖∇ χ z‖ ^ 2 + 8 * (1 + C) * χ z ^ 2) := fun z => by
    have dW := hW.differentiable (by simp) z
    have dχ := hχ.1.differentiable (by simp) z
    have d2 : DifferentiableAt ℝ (fun z => Wt T lam z * χ z) z := dW.mul dχ
    have e : (fun z => Wt T lam z ^ 2 * χ z) = fun z => Wt T lam z * (Wt T lam z * χ z) := by
      ext z; ring
    have e2 : ∇ (fun z => Wt T lam z ^ 2 * χ z) z
        = (Wt T lam z ^ 2) • ∇ χ z + (2 * Wt T lam z * χ z) • ∇ (Wt T lam) z := by
      rw [e, grad_mul dW d2, grad_mul dW dχ]
      module
    rw [e2]
    refine (norm_add_sq_le _ _).trans ?_
    rw [norm_smul, norm_smul, mul_pow, mul_pow, Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, sq_abs]
    have h1 : (Wt T lam z ^ 2) ^ 2 * ‖∇ χ z‖ ^ 2 ≤ 1 / lam ^ 2 * ‖∇ χ z‖ ^ 2 :=
      mul_le_mul_of_nonneg_right (hw4 z) (sq_nonneg _)
    have h2 : Wt T lam z ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2 ≤ 1 / lam ^ 2 * (1 + C) :=
      mul_le_mul ((hw z).trans hl2) (hC T lam hT hl z).2 (sq_nonneg _) (by positivity)
    have h3 := mul_le_mul_of_nonneg_right h2 (sq_nonneg (χ z))
    have e3 : (2 * Wt T lam z * χ z) ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2
        = 4 * (Wt T lam z ^ 2 * ‖∇ (Wt T lam) z‖ ^ 2 * χ z ^ 2) := by ring
    rw [e3]
    calc _ ≤ 2 * (1 / lam ^ 2 * ‖∇ χ z‖ ^ 2) + 2 * (4 * (1 / lam ^ 2 * (1 + C) * χ z ^ 2)) := by
          gcongr
      _ = _ := by ring
  have i1 := int_sq hχ
  have i2 := int_grad_sq hχ
  have q1 : ip6 (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z)
      ≤ 1 / lam ^ 2 * ∫ z, χ z ^ 2 := by
    rw [ip6_self, ← integral_const_mul]
    exact integral_mono (int_sq hη) (i1.const_mul _) p1
  refine ⟨?_, q1⟩
  have q2 : ∫ z, ‖∇ (fun z => Wt T lam z ^ 2 * χ z) z‖ ^ 2
      ≤ 1 / lam ^ 2 * (2 * (∫ z, ‖∇ χ z‖ ^ 2) + 8 * (1 + C) * ∫ z, χ z ^ 2) := by
    rw [← integral_const_mul, ← integral_const_mul,
      ← integral_add (i2.const_mul 2) (i1.const_mul (8 * (1 + C))), ← integral_const_mul]
    exact integral_mono (int_grad_sq hη)
      (((i2.const_mul 2).add (i1.const_mul (8 * (1 + C)))).const_mul _) p2
  have q3 := en6_upper hV hV0 hη
  have n1 : 0 ≤ ∫ z, ‖∇ χ z‖ ^ 2 := integral_nonneg fun z => sq_nonneg _
  have n2 : 0 ≤ ∫ z, χ z ^ 2 := integral_nonneg fun z => sq_nonneg _
  have q4 := mul_le_mul_of_nonneg_left q1 (by linarith : 0 ≤ M + 1)
  have hL : 0 < 1 / lam ^ 2 := by positivity
  calc _ ≤ 1 / lam ^ 2 * (2 * (∫ z, ‖∇ χ z‖ ^ 2) + 8 * (1 + C) * ∫ z, χ z ^ 2)
        + (M + 1) * (1 / lam ^ 2 * ∫ z, χ z ^ 2) := add_le_add (q3.trans q2) q4
    _ = 1 / lam ^ 2 * (2 * (∫ z, ‖∇ χ z‖ ^ 2)
          + (8 * (1 + C) + (M + 1)) * ∫ z, χ z ^ 2) := by ring
    _ ≤ 1 / lam ^ 2 * ((2 + 8 * (1 + C) + (M + 1)) * (∫ z, ‖∇ χ z‖ ^ 2)
          + (2 + 8 * (1 + C) + (M + 1)) * ∫ z, χ z ^ 2) := by
        gcongr
        · nlinarith
        · linarith
    _ = _ := by ring

/-- The tube integral appearing in the equation of the model function. -/
theorem tube_term (g : Geom V s) {T lam : ℝ} (hT : Real.log g.R₀ ≤ T) (hl : 0 < lam)
    {χ : E6 → ℝ} (hχ : χ ∈ D6) :
    ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |Wt T lam z ^ 2 * χ z|
      ≤ √(g.C * (2 / √lam)) * √(∫ z, (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2) := by
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  have hm := mul_mem hT0 hl hχ
  have hwc := (wt_smooth hl T).continuous
  obtain ⟨hi, hi2⟩ := wt_int hl T
  have e : ∀ t, Real.exp (2 * t) * (Real.exp (-(2 * t)) * wt T lam t) ^ 2 * Real.exp t
      = Real.exp (-t) * wt T lam t ^ 2 := by
    intro t
    have : Real.exp (2 * t) * Real.exp (-(2 * t)) ^ 2 * Real.exp t = Real.exp (-t) := by
      rw [← Real.exp_nat_mul, ← Real.exp_add, ← Real.exp_add]; congr 1; push_cast; ring
    calc _ = (Real.exp (2 * t) * Real.exp (-(2 * t)) ^ 2 * Real.exp t) * wt T lam t ^ 2 := by ring
      _ = _ := by rw [this]
  have key := g.tube_cs (H := fun t => Real.exp (-(2 * t)) * wt T lam t)
    (q := fun t => Real.exp (2 * t)) (by fun_prop) (by fun_prop) (fun t => Real.exp_pos _)
    (t₀ := T + 1) (by linarith) (fun t ht => by simp [wt_zero ht])
    (by simpa only [e] using hi) hm.1.continuous hm.2.1
  simp only [e] at key
  have l1 : ∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |Wt T lam z ^ 2 * χ z|
      = ∫ z in tube g.a, g.Ψ z * |rad (fun t => Real.exp (-(2 * t)) * wt T lam t) z|
          * |Wt T lam z * χ z| := by
    refine setIntegral_congr_fun (tube_measurable _) fun z _ => ?_
    by_cases hz : z = 0
    · have h0 : Wt T lam z = 0 := Wt_zero hT0 (by rw [hz, norm_zero]; positivity)
      simp [h0]
    · have h1 : rad (fun t => Real.exp (-(2 * t)) * wt T lam t) z
          = 1 / ‖z‖ ^ 2 * Wt T lam z := by
        unfold Wt rad; simp only; rw [exp_neg_log_norm hz]
      rw [h1, abs_mul, abs_mul, abs_mul, abs_of_nonneg (by positivity : 0 ≤ 1 / ‖z‖ ^ 2),
        abs_pow]
      ring
  rw [l1]
  refine key.trans (mul_le_mul (Real.sqrt_le_sqrt ?_) (Real.sqrt_le_sqrt ?_)
    (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))
  · exact mul_le_mul_of_nonneg_left hi2 (by linarith [g.C_ge])
  · have hS : MeasurableSet {z : E6 | Real.exp (T + 1) ≤ ‖z‖} :=
      measurableSet_le measurable_const measurable_norm
    calc _ = ∫ z in {z : E6 | Real.exp (T + 1) ≤ ‖z‖}, (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2 := by
          refine setIntegral_congr_fun hS fun z hz => ?_
          have hz0 : z ≠ 0 := norm_pos_iff.1 ((Real.exp_pos _).trans_le hz)
          rw [exp_log_norm hz0]
      _ ≤ _ := setIntegral_le_integral (int_hardy hT0 hl hχ)
          (Eventually.of_forall fun z => by positivity)

/-! ### The pairing with radial functions -/

/-- Cauchy-Schwarz for real functions. -/
theorem cs {α : Type*} [MeasurableSpace α] {μ : Measure α} {f h : α → ℝ}
    (hf : Integrable (fun x => f x ^ 2) μ) (hh : Integrable (fun x => h x ^ 2) μ)
    (hfh : Integrable (fun x => f x * h x) μ) :
    ∫ x, f x * h x ∂μ ≤ √(∫ x, f x ^ 2 ∂μ) * √(∫ x, h x ^ 2 ∂μ) := by
  have h1 : ∀ x : ℝ, 0 ≤ (∫ t, h t ^ 2 ∂μ) * (x * x) + (-(2 * ∫ t, f t * h t ∂μ)) * x
      + ∫ t, f t ^ 2 ∂μ := by
    intro x
    have e : ∫ t, (f t - x * h t) ^ 2 ∂μ = (∫ t, h t ^ 2 ∂μ) * (x * x)
        + (-(2 * ∫ t, f t * h t ∂μ)) * x + ∫ t, f t ^ 2 ∂μ := by
      have i1 : Integrable (fun t => (x * x) * h t ^ 2) μ := hh.const_mul _
      have i2 : Integrable (fun t => (-(2 * x)) * (f t * h t)) μ := hfh.const_mul _
      have i3 : Integrable (fun t => (x * x) * h t ^ 2 + (-(2 * x)) * (f t * h t)) μ := i1.add i2
      calc ∫ t, (f t - x * h t) ^ 2 ∂μ
          = ∫ t, (((x * x) * h t ^ 2 + (-(2 * x)) * (f t * h t)) + f t ^ 2) ∂μ := by
            refine integral_congr_ae (Eventually.of_forall fun t => ?_)
            simp only; ring
        _ = _ := by
            rw [integral_add i3 hf, integral_add i1 i2, integral_const_mul, integral_const_mul]
            ring
    rw [← e]
    exact integral_nonneg fun t => sq_nonneg _
  have h2 := discrim_le_zero h1
  rw [discrim] at h2
  rw [← Real.sqrt_mul (integral_nonneg fun t => sq_nonneg _)]
  apply Real.le_sqrt_of_sq_le
  nlinarith

/-- Pointwise bounds for the decaying radial solution. -/
theorem k_bounds {k : ℝ → ℝ} (hk : IsRadialSol s k) : ∃ C, 0 < C ∧ ∀ τ, |k τ| ≤ C ∧
    |k τ| ≤ C * Real.exp (-τ / 2) ∧ |k τ| ≤ C * Real.exp (-(3 * τ) / 2) := by
  obtain ⟨C, hC⟩ := hk.decay
  have hC0 : 0 ≤ C := by
    have h1 := (abs_nonneg _).trans (hC 0).1
    exact nonneg_of_mul_nonneg_left h1 (Real.exp_pos _)
  refine ⟨(C + 1) * Real.exp (3 / 2), by positivity, fun τ => ?_⟩
  have h1 := (hC τ).1
  have h0 : ∀ a, -Real.exp τ / 2 ≤ 3 / 2 + a → |k τ| ≤ (C + 1) * Real.exp (3 / 2) * Real.exp a := by
    intro a ha
    rw [mul_assoc, ← Real.exp_add]
    refine h1.trans (mul_le_mul (by linarith) (Real.exp_le_exp.2 ha) (Real.exp_pos _).le
      (by linarith))
  have p := Real.exp_pos τ
  have p1 := Real.add_one_le_exp τ
  refine ⟨?_, h0 _ (by linarith), h0 _ ?_⟩
  · have := h0 0 (by linarith)
    simpa using this
  · -- `exp τ ≥ 3 τ - 3`
    have h2 : 3 * τ - 3 ≤ Real.exp τ := by
      rcases le_total τ 1 with h | h
      · linarith
      · have q1 := Real.add_one_le_exp (τ - 2)
        have q2 : Real.exp τ = Real.exp 1 * Real.exp 1 * Real.exp (τ - 2) := by
          rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
        have q3 : (2 : ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp (1 : ℝ)]
        have q4 : (4 : ℝ) ≤ Real.exp 1 * Real.exp 1 := by nlinarith
        have q5 : 4 * (τ - 1) ≤ Real.exp 1 * Real.exp 1 * Real.exp (τ - 2) := by
          apply mul_le_mul q4 (by linarith) (by linarith) (by positivity)
        rw [q2]; linarith
    linarith

theorem prof_abs_le (k : ℝ → ℝ) (T lam t : ℝ) : |prof k T lam t| ≤ |k (t - tl lam)| := by
  unfold prof
  rw [abs_mul, abs_mul, abs_of_nonneg (Real.smoothTransition.nonneg _),
    abs_of_nonneg (Real.smoothTransition.nonneg _)]
  have h1 := Real.smoothTransition.le_one (t - T)
  have h2 := Real.smoothTransition.le_one (2 + 3 * tl lam - t)
  have h3 := Real.smoothTransition.nonneg (t - T)
  have h4 := Real.smoothTransition.nonneg (2 + 3 * tl lam - t)
  have h5 := abs_nonneg (k (t - tl lam))
  calc _ ≤ 1 * |k (t - tl lam)| * 1 := by gcongr
    _ = _ := by ring

theorem prof_eq (k : ℝ → ℝ) {T lam t : ℝ} (h1 : T + 1 ≤ t) (h2 : t ≤ 3 * tl lam + 1) :
    prof k T lam t = k (t - tl lam) := by
  unfold prof
  rw [Real.smoothTransition.one_of_one_le (by linarith),
    Real.smoothTransition.one_of_one_le (by linarith)]
  ring

theorem prof_diff_le (k : ℝ → ℝ) (T lam : ℝ) {t : ℝ} (h1 : T + 1 ≤ t) :
    |prof k T lam t - k (t - tl lam)| ≤ |k (t - tl lam)| := by
  unfold prof
  rw [Real.smoothTransition.one_of_one_le (by linarith)]
  have h2 := Real.smoothTransition.le_one (2 + 3 * tl lam - t)
  have h4 := Real.smoothTransition.nonneg (2 + 3 * tl lam - t)
  have e : 1 * k (t - tl lam) * Real.smoothTransition (2 + 3 * tl lam - t) - k (t - tl lam)
      = -((1 - Real.smoothTransition (2 + 3 * tl lam - t)) * k (t - tl lam)) := by ring
  rw [e, abs_neg, abs_mul, abs_of_nonneg (by linarith)]
  exact mul_le_of_le_one_left (abs_nonneg _) (by linarith)

theorem prof_cont {k : ℝ → ℝ} (hk : Continuous k) (T lam : ℝ) : Continuous (prof k T lam) := by
  unfold prof
  have h := Real.smoothTransition.continuous
  exact ((h.comp (by fun_prop)).mul (hk.comp (by fun_prop))).mul (h.comp (by fun_prop))

/-- Cauchy-Schwarz on a half line against `exp (-t / 2)`. -/
theorem half_line {G : ℝ → ℝ} (hG : Continuous G) (hc : HasCompactSupport G) (t₀ : ℝ) :
    ∫ t in Ioi t₀, (|G t| * Real.exp t) * Real.exp (-t / 2)
      ≤ √(∫ t, Real.exp (2 * t) * G t ^ 2) * Real.exp (-t₀ / 2) := by
  have ha : HasCompactSupport fun t => |G t| := hc.comp_left (g := fun x : ℝ => |x|) abs_zero
  have e1 : ∀ t, (|G t| * Real.exp t) ^ 2 = Real.exp (2 * t) * G t ^ 2 := fun t => by
    rw [mul_pow, sq_abs, ← Real.exp_nat_mul]; push_cast; ring
  have e2 : ∀ t : ℝ, Real.exp (-t / 2) ^ 2 = Real.exp (-t) := fun t => by
    rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  have i1 : Integrable fun t => Real.exp (2 * t) * G t ^ 2 := by
    refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
    refine hc.mono fun t ht => ?_
    simp only [Function.mem_support] at ht ⊢
    contrapose! ht; simp [ht]
  have i2 : Integrable fun t => (|G t| * Real.exp t) * Real.exp (-t / 2) :=
    Continuous.integrable_of_hasCompactSupport (by fun_prop) (ha.mul_right.mul_right)
  have h := cs (μ := volume.restrict (Ioi t₀)) (f := fun t => |G t| * Real.exp t)
    (h := fun t => Real.exp (-t / 2)) (by simp only [e1]; exact i1.integrableOn)
    (by simp only [e2]; exact integrableOn_exp_neg_Ioi t₀) i2.integrableOn
  refine h.trans ?_
  simp only [e1, e2]
  refine mul_le_mul (Real.sqrt_le_sqrt ?_) (le_of_eq ?_) (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  · exact setIntegral_le_integral i1 (Eventually.of_forall fun t => by positivity)
  · rw [integral_exp_neg_Ioi, ← e2, Real.sqrt_sq (Real.exp_pos _).le]

/-- The pairing of the model function with a radial function. -/
theorem model_pair (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) : ∃ C, 0 < C ∧
    ∀ T lam G, Real.log g.R₀ ≤ T → ContDiff ℝ ∞ G → HasCompactSupport G →
      (∀ t ≤ T + 1, G t = 0) →
      |(∫ z, model g k T lam z * g.Ψ z * rad G z)
          - g.v * ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)|
        ≤ C * (1 + Real.exp (tl lam / 2)) * √(∫ t, Real.exp (2 * t) * G t ^ 2) := by
  obtain ⟨Ck, hCk, hkb⟩ := k_bounds hk
  have hv := g.v_pos
  have hgC := g.C_ge
  refine ⟨(g.C + g.v) * Ck, by positivity, fun T lam G hT hG hc h0 => ?_⟩
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  have hkc : Continuous k := hk.smooth.continuous
  have hp := prof_cont hkc T lam
  have hGc := hG.continuous
  set S := √(∫ t, Real.exp (2 * t) * G t ^ 2) with hS
  have hS0 : 0 ≤ S := Real.sqrt_nonneg _
  -- the pairing is a radial integral
  have e1 : ∫ z, model g k T lam z * g.Ψ z * rad G z
      = ∫ z, rad (fun t => prof k T lam t * G t) z * g.Ψ z ^ 2 := by
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only [model, rad]; ring
  have hcp : HasCompactSupport fun t => prof k T lam t * G t := hc.mul_left
  have i0 : Integrable fun t => prof k T lam t * G t * Real.exp (2 * t) :=
    Continuous.integrable_of_hasCompactSupport (by fun_prop) hcp.mul_right
  have r1 := (g.radial_log (G := fun t => prof k T lam t * G t) (by fun_prop)
    (fun t ht => by rw [h0 t (by linarith), mul_zero]) i0).2
  rw [← e1] at r1
  -- the error of the radial integration
  have r2 : ∫ t, |prof k T lam t * G t| * Real.exp t ≤ Ck * Real.exp (tl lam / 2) * S := by
    have z1 : ∀ t, t ∉ Ioi (T + 1) → |prof k T lam t * G t| * Real.exp t = 0 := fun t ht => by
      rw [mem_Ioi, not_lt] at ht
      rw [h0 t ht]; simp
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero z1]
    have ha : HasCompactSupport fun t => |G t| := hc.comp_left (g := fun x : ℝ => |x|) abs_zero
    have j1 : Integrable fun t => |prof k T lam t * G t| * Real.exp t := by
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      exact (hcp.comp_left (g := fun x : ℝ => |x|) abs_zero).mul_right
    have j2 : Integrable fun t => Ck * Real.exp (tl lam / 2)
        * ((|G t| * Real.exp t) * Real.exp (-t / 2)) :=
      (Continuous.integrable_of_hasCompactSupport (by fun_prop)
        (ha.mul_right.mul_right)).const_mul _
    calc _ ≤ ∫ t in Ioi (T + 1), Ck * Real.exp (tl lam / 2)
            * ((|G t| * Real.exp t) * Real.exp (-t / 2)) := by
          refine setIntegral_mono j1.integrableOn j2.integrableOn fun t => ?_
          simp only
          have b1 := (prof_abs_le k T lam t).trans (hkb _).2.1
          have b2 : Real.exp (-(t - tl lam) / 2) = Real.exp (tl lam / 2) * Real.exp (-t / 2) := by
            rw [← Real.exp_add]; congr 1; ring
          rw [b2] at b1
          rw [abs_mul]
          calc _ ≤ (Ck * (Real.exp (tl lam / 2) * Real.exp (-t / 2))) * |G t| * Real.exp t := by
                gcongr
            _ = _ := by ring
      _ ≤ Ck * Real.exp (tl lam / 2) * (S * 1) := by
          rw [integral_const_mul]
          refine mul_le_mul_of_nonneg_left ?_ (by positivity)
          refine (half_line hGc hc (T + 1)).trans (mul_le_mul_of_nonneg_left ?_ hS0)
          rw [Real.exp_le_one_iff]; linarith
      _ = _ := by ring
  -- the difference between the profile and `k`
  have r3 : |(∫ t, prof k T lam t * G t * Real.exp (2 * t))
      - ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)| ≤ Ck * S := by
    have j0 : Integrable fun t => Real.exp (2 * t) * G t * k (t - tl lam) :=
      Continuous.integrable_of_hasCompactSupport (by fun_prop) (hc.mul_left.mul_right)
    rw [← integral_sub i0 j0]
    refine (abs_integral_le_integral_abs).trans ?_
    have ha : HasCompactSupport fun t => |G t| := hc.comp_left (g := fun x : ℝ => |x|) abs_zero
    have e2 : ∀ t, |prof k T lam t * G t * Real.exp (2 * t)
        - Real.exp (2 * t) * G t * k (t - tl lam)|
        = |prof k T lam t - k (t - tl lam)| * |G t| * Real.exp (2 * t) := fun t => by
      rw [← abs_of_pos (Real.exp_pos (2 * t)), ← abs_mul, ← abs_mul]
      congr 1
      rw [abs_of_pos (Real.exp_pos (2 * t))]; ring
    simp only [e2]
    have z1 : ∀ t, t ∉ Ioi (3 * tl lam + 1) →
        |prof k T lam t - k (t - tl lam)| * |G t| * Real.exp (2 * t) = 0 := fun t ht => by
      rw [mem_Ioi, not_lt] at ht
      rcases le_total t (T + 1) with h | h
      · rw [h0 t h]; simp
      · rw [prof_eq k h ht]; simp
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero z1]
    have j1 : Integrable fun t => |prof k T lam t - k (t - tl lam)| * |G t| * Real.exp (2 * t) :=
      Continuous.integrable_of_hasCompactSupport (by fun_prop) (ha.mul_left.mul_right)
    have j2 : Integrable fun t => Ck * Real.exp (3 * tl lam / 2)
        * ((|G t| * Real.exp t) * Real.exp (-t / 2)) :=
      (Continuous.integrable_of_hasCompactSupport (by fun_prop)
        (ha.mul_right.mul_right)).const_mul _
    calc _ ≤ ∫ t in Ioi (3 * tl lam + 1), Ck * Real.exp (3 * tl lam / 2)
            * ((|G t| * Real.exp t) * Real.exp (-t / 2)) := by
          refine setIntegral_mono j1.integrableOn j2.integrableOn fun t => ?_
          simp only
          rcases le_total t (T + 1) with h | h
          · rw [h0 t h]; simp
          · have b1 := (prof_diff_le k T lam h).trans (hkb _).2.2
            have b2 : Real.exp (-(3 * (t - tl lam)) / 2) * Real.exp (2 * t)
                = Real.exp (3 * tl lam / 2) * (Real.exp t * Real.exp (-t / 2)) := by
              rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]; congr 1; ring
            calc _ ≤ (Ck * Real.exp (-(3 * (t - tl lam)) / 2)) * |G t| * Real.exp (2 * t) := by
                  gcongr
              _ = Ck * |G t| * (Real.exp (-(3 * (t - tl lam)) / 2) * Real.exp (2 * t)) := by ring
              _ = _ := by rw [b2]; ring
      _ ≤ Ck * Real.exp (3 * tl lam / 2) * (S * Real.exp (-(3 * tl lam + 1) / 2)) := by
          rw [integral_const_mul]
          exact mul_le_mul_of_nonneg_left (half_line hGc hc _) (by positivity)
      _ = Ck * S * (Real.exp (3 * tl lam / 2) * Real.exp (-(3 * tl lam + 1) / 2)) := by ring
      _ ≤ Ck * S * 1 := by
          refine mul_le_mul_of_nonneg_left ?_ (by positivity)
          rw [← Real.exp_add, Real.exp_le_one_iff]; linarith
      _ = Ck * S := mul_one _
  have hE : 0 < Real.exp (tl lam / 2) := Real.exp_pos _
  set I0 := ∫ z, model g k T lam z * g.Ψ z * rad G z
  set I1 := ∫ t, prof k T lam t * G t * Real.exp (2 * t)
  set I2 := ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)
  have t1 : I0 - g.v * I2 = (I0 - g.v * I1) + g.v * (I1 - I2) := by ring
  calc |I0 - g.v * I2| ≤ |I0 - g.v * I1| + g.v * |I1 - I2| := by
        rw [t1]
        refine (abs_add_le _ _).trans ?_
        rw [abs_mul, abs_of_pos hv]
    _ ≤ g.C * (Ck * Real.exp (tl lam / 2) * S) + g.v * (Ck * S) := by
        refine add_le_add (r1.trans (mul_le_mul_of_nonneg_left r2 (by linarith)))
          (mul_le_mul_of_nonneg_left r3 hv.le)
    _ ≤ (g.C + g.v) * Ck * (1 + Real.exp (tl lam / 2)) * S := by
        have a1 : 0 ≤ g.C * Ck * S := by positivity
        have a2 : 0 ≤ g.v * Ck * S * Real.exp (tl lam / 2) := by positivity
        nlinarith

/-! ### The difference `ψ - c D` -/

theorem diff_mem {ψ D : E6 → ℝ} (hψ : ψ ∈ D6) (hD : D ∈ D6) (c : ℝ) :
    (fun z => ψ z - c * D z) ∈ D6 := D6.sub_mem hψ (D6.smul_mem c hD)

theorem grad_sub_mul {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] {f g : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x)
    (hg : DifferentiableAt ℝ g x) (c : ℝ) :
    ∇ (fun z => f z - c * g z) x = ∇ f x + (-c) • ∇ g x := by
  have h : fderiv ℝ (fun z => f z - c * g z) x = fderiv ℝ f x - c • fderiv ℝ g x :=
    (hf.hasFDerivAt.sub (hg.hasFDerivAt.const_mul c)).fderiv
  refine ext_inner_right ℝ fun y => ?_
  rw [inner_gradient_left, h, inner_add_left, real_inner_smul_left, inner_gradient_left,
    inner_gradient_left, sub_apply, smul_apply, smul_eq_mul]
  ring

theorem grad_diff {ψ D : E6 → ℝ} (hψ : ψ ∈ D6) (hD : D ∈ D6) (c : ℝ) (z : E6) :
    ∇ (fun z => ψ z - c * D z) z = ∇ ψ z + (-c) • ∇ D z :=
  grad_sub_mul (hψ.1.differentiable (by simp) z) (hD.1.differentiable (by simp) z) c

theorem c_sq_le {C₃ c lam : ℝ} (hl : 0 < lam) (hc : |c| ≤ C₃ * √lam) : c ^ 2 ≤ C₃ ^ 2 * lam := by
  have := pow_le_pow_left₀ (abs_nonneg c) hc 2
  rwa [sq_abs, mul_pow, Real.sq_sqrt hl.le] at this

/-- Norms of the difference between an approximate eigenfunction and a multiple of `D`. -/
theorem diff_norm (hV : Continuous V) {M : ℝ} (hM : ∀ x, -M ≤ 3 * V x)
    {lam : ℝ} (hl : 0 < lam) {ψ D : E6 → ℝ} (hψ : ApproxEig V M lam ψ) (hD : D ∈ D6)
    {C₃ C₅ c : ℝ} (hc : |c| ≤ C₃ * √lam) (hf : en6 V D D + (M + 1) * ip6 D D ≤ C₅ / lam) :
    (∫ z, ‖∇ (fun z => ψ z - c * D z) z‖ ^ 2) + ∫ z, (ψ z - c * D z) ^ 2
      ≤ 2 * (M + 1) + 2 * C₃ ^ 2 * C₅ := by
  have hψm := hψ.mem
  have hχ := diff_mem hψm hD c
  have p1 : ∀ z, ‖∇ (fun z => ψ z - c * D z) z‖ ^ 2
      ≤ 2 * ‖∇ ψ z‖ ^ 2 + 2 * c ^ 2 * ‖∇ D z‖ ^ 2 := fun z => by
    rw [grad_diff hψm hD]
    refine (norm_add_sq_le _ _).trans (le_of_eq ?_)
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  have p2 : ∀ z, (ψ z - c * D z) ^ 2 ≤ 2 * ψ z ^ 2 + 2 * c ^ 2 * D z ^ 2 := fun z => by
    nlinarith [sq_nonneg (ψ z + c * D z)]
  have i1 := int_grad_sq hψm
  have i2 := int_grad_sq hD
  have i3 := int_sq hψm
  have i4 := int_sq hD
  have q1 : ∫ z, ‖∇ (fun z => ψ z - c * D z) z‖ ^ 2
      ≤ 2 * (∫ z, ‖∇ ψ z‖ ^ 2) + 2 * c ^ 2 * ∫ z, ‖∇ D z‖ ^ 2 := by
    rw [← integral_const_mul, ← integral_const_mul,
      ← integral_add (i1.const_mul _) (i2.const_mul _)]
    exact integral_mono (int_grad_sq hχ) ((i1.const_mul _).add (i2.const_mul _)) p1
  have q2 : ∫ z, (ψ z - c * D z) ^ 2 ≤ 2 * (∫ z, ψ z ^ 2) + 2 * c ^ 2 * ∫ z, D z ^ 2 := by
    rw [← integral_const_mul, ← integral_const_mul,
      ← integral_add (i3.const_mul _) (i4.const_mul _)]
    exact integral_mono (int_sq hχ) ((i3.const_mul _).add (i4.const_mul _)) p2
  have a1 := en6_lower hV hM hψm
  have a2 := en6_lower hV hM hD
  have a3 := hψ.norm
  rw [hψ.self, a3] at a1
  rw [ip6_self] at a3 hf a2
  have a4 : (∫ z, ‖∇ D z‖ ^ 2) + ∫ z, D z ^ 2 ≤ C₅ / lam := by linarith
  have a5 := c_sq_le hl hc
  have a6 : 0 ≤ (∫ z, ‖∇ D z‖ ^ 2) + ∫ z, D z ^ 2 :=
    add_nonneg (integral_nonneg fun z => sq_nonneg _) (integral_nonneg fun z => sq_nonneg _)
  have a7 : c ^ 2 * ((∫ z, ‖∇ D z‖ ^ 2) + ∫ z, D z ^ 2) ≤ C₃ ^ 2 * C₅ := by
    calc _ ≤ C₃ ^ 2 * lam * (C₅ / lam) := mul_le_mul a5 a4 a6 (by positivity)
      _ = C₃ ^ 2 * C₅ := by field_simp
  nlinarith

theorem en6_diff (hV : Continuous V) {ψ D η : E6 → ℝ} (hψ : ψ ∈ D6) (hD : D ∈ D6) (hη : η ∈ D6)
    (c : ℝ) : en6 V (fun z => ψ z - c * D z) η = en6 V ψ η - c * en6 V D η := by
  have h : bF hV ((⟨ψ, hψ⟩ : D6) - c • ⟨D, hD⟩) ⟨η, hη⟩
      = bF hV ⟨ψ, hψ⟩ ⟨η, hη⟩ - c * bF hV ⟨D, hD⟩ ⟨η, hη⟩ := by
    rw [map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul]
  rw [bF_apply, bF_apply, bF_apply] at h
  exact h

theorem ip6_diff {ψ D η : E6 → ℝ} (hψ : ψ ∈ D6) (hD : D ∈ D6) (hη : η ∈ D6)
    (c : ℝ) : ip6 (fun z => ψ z - c * D z) η = ip6 ψ η - c * ip6 D η := by
  have h : sF ((⟨ψ, hψ⟩ : D6) - c • ⟨D, hD⟩) ⟨η, hη⟩
      = sF ⟨ψ, hψ⟩ ⟨η, hη⟩ - c * sF ⟨D, hD⟩ ⟨η, hη⟩ := by
    rw [map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul]
  rw [sF_apply, sF_apply, sF_apply] at h
  exact h

theorem sqrt_div_sq {lam : ℝ} (hl : 0 < lam) (x : ℝ) : √(x / lam ^ 2) = √x / lam := by
  rw [Real.sqrt_div' _ (sq_nonneg _), Real.sqrt_sq hl.le]

theorem le_sqrt_self {lam : ℝ} (hl : 0 < lam) (hl1 : lam ≤ 1) : lam ≤ √lam := by
  apply Real.le_sqrt_of_sq_le; nlinarith

/-- The residual of the difference, tested against `W² χ`. -/
theorem resid (hV : Continuous V) (g : Geom V s) {M T lam C₃ C₄ Cf Cχ c : ℝ}
    (hT : Real.log g.R₀ ≤ T) (hl : 0 < lam) (hl1 : lam ≤ 1) (hC₃ : 0 < C₃) (hC₄ : 0 < C₄)
    {ψ D χ : E6 → ℝ} (hψ : ApproxEig V M lam ψ) (hD : D ∈ D6) (hc : |c| ≤ C₃ * √lam)
    (hχ : χ = fun z => ψ z - c * D z)
    (hDeq : ∀ χ ∈ D6, (∀ z, ‖z‖ ≤ Real.exp (T + 1) → χ z = 0) →
      |en6 V D χ + lam * ip6 D χ|
        ≤ C₄ * (∫ z in tube g.a, g.Ψ z / ‖z‖ ^ 2 * |χ z|) + lam ^ 4 * √(ip6 χ χ))
    (h1 : en6 V (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z)
        + (M + 1) * ip6 (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z)
        ≤ Cf * Cχ / lam ^ 2)
    (h2 : ip6 (fun z => Wt T lam z ^ 2 * χ z) (fun z => Wt T lam z ^ 2 * χ z) ≤ Cχ / lam ^ 2) :
    en6 V χ (fun z => Wt T lam z ^ 2 * χ z) + lam * ∫ z, (Wt T lam z * χ z) ^ 2
      ≤ (√(Cf * Cχ) + C₃ * √Cχ) * √lam
        + C₃ * C₄ * √(2 * g.C) * √√lam * √(∫ z, (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2) := by
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  have hψm := hψ.mem
  have hχm : χ ∈ D6 := by rw [hχ]; exact diff_mem hψm hD c
  have hη := sq_mul_mem hT0 hl hχm
  have hB : ∫ z, (Wt T lam z * χ z) ^ 2 = ip6 χ (fun z => Wt T lam z ^ 2 * χ z) := by
    unfold ip6
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    simp only; ring
  have r1 := hψ.res _ hη
  have r2 := hDeq _ hη (fun z hz => by rw [Wt_zero hT0 hz]; ring)
  have r3 := tube_term g hT hl hχm
  have r4 := (Real.sqrt_le_sqrt h1).trans_eq (sqrt_div_sq hl _)
  have r5 := (Real.sqrt_le_sqrt h2).trans_eq (sqrt_div_sq hl _)
  rw [hB]
  set η : E6 → ℝ := fun z => Wt T lam z ^ 2 * χ z with hηdef
  have e1 : en6 V χ η + lam * ip6 χ η
      = (en6 V ψ η + lam * ip6 ψ η) - c * (en6 V D η + lam * ip6 D η) := by
    rw [hχ, en6_diff hV hψm hD hη, ip6_diff hψm hD hη]; ring
  rw [e1]
  set A := √(∫ z, (Wt T lam z * χ z) ^ 2 / ‖z‖ ^ 2) with hA
  have hA0 : 0 ≤ A := Real.sqrt_nonneg _
  set μ := √√lam with hμ
  have hs : 0 < √lam := Real.sqrt_pos.2 hl
  have hμ0 : 0 < μ := Real.sqrt_pos.2 hs
  have hμ2 : μ * μ = √lam := Real.mul_self_sqrt hs.le
  have hls := le_sqrt_self hl hl1
  have r6 : √(g.C * (2 / √lam)) = √(2 * g.C) / μ := by
    rw [hμ, ← Real.sqrt_div' _ hs.le]; congr 1; ring
  rw [r6] at r3
  -- first part
  have s1 : en6 V ψ η + lam * ip6 ψ η ≤ √(Cf * Cχ) * √lam := by
    refine (le_abs_self _).trans (r1.trans ?_)
    calc _ ≤ lam ^ 10 * (√(Cf * Cχ) / lam) := mul_le_mul_of_nonneg_left r4 (by positivity)
      _ = √(Cf * Cχ) * lam ^ 9 := by field_simp
      _ ≤ √(Cf * Cχ) * √lam := by
        refine mul_le_mul_of_nonneg_left ?_ (Real.sqrt_nonneg _)
        exact (pow_le_of_le_one hl.le hl1 (by norm_num)).trans hls
  -- second part
  have s2 : -(c * (en6 V D η + lam * ip6 D η))
      ≤ C₃ * √lam * (C₄ * (√(2 * g.C) / μ * A) + lam ^ 4 * (√Cχ / lam)) := by
    refine (neg_le_abs _).trans ?_
    rw [abs_mul]
    refine mul_le_mul hc (r2.trans ?_) (abs_nonneg _) (by positivity)
    exact add_le_add (mul_le_mul_of_nonneg_left r3 hC₄.le)
      (mul_le_mul_of_nonneg_left r5 (by positivity))
  have s3 : C₃ * √lam * (C₄ * (√(2 * g.C) / μ * A) + lam ^ 4 * (√Cχ / lam))
      = C₃ * C₄ * √(2 * g.C) * μ * A + C₃ * √Cχ * √lam * lam ^ 3 := by
    rw [← hμ2]; field_simp
  have s4 : C₃ * √Cχ * √lam * lam ^ 3 ≤ C₃ * √Cχ * √lam :=
    mul_le_of_le_one_right (by positivity) (pow_le_one₀ hl.le hl1)
  linarith

/-- The pairing with a radial function, for the difference. -/
theorem pair_bound (g : Geom V s) {T lam c C₃ Cp ε : ℝ} (hT : Real.log g.R₀ ≤ T)
    (hl : 0 < lam) (hl1 : lam ≤ 1) {k : ℝ → ℝ} {ψ D : E6 → ℝ} (hψ : ψ ∈ D6) (hD : D ∈ D6)
    (hc : |c| ≤ C₃ * √lam) (hC₃ : 0 < C₃) (hCp : 0 < Cp) (hε : 0 ≤ ε)
    (h1 : ∀ G : ℝ → ℝ, ContDiff ℝ ∞ G → HasCompactSupport G → (∀ t ≤ T, G t = 0) →
      |(∫ z, ψ z * g.Ψ z * rad G z) - c * g.v * ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)|
        ≤ C₃ * (ε + lam) * √(∫ t, Real.exp (2 * t) * G t ^ 2))
    (h2 : ∀ G : ℝ → ℝ, ContDiff ℝ ∞ G → HasCompactSupport G → (∀ t ≤ T + 1, G t = 0) →
      |(∫ z, D z * g.Ψ z * rad G z) - g.v * ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)|
        ≤ Cp * (1 + Real.exp (tl lam / 2)) * √(∫ t, Real.exp (2 * t) * G t ^ 2))
    {q : ℝ → ℝ} (hq : ContDiff ℝ ∞ q) (hqc : HasCompactSupport q) :
    |∫ z, g.Ψ z ^ 2 * Kf g T lam (fun z => ψ z - c * D z) z * rad q z / ‖z‖ ^ 2|
      ≤ (C₃ * ε + (C₃ + 2 * C₃ * Cp) * √√lam) * √(∫ t, q t ^ 2) := by
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  set G : ℝ → ℝ := fun t => Real.exp (-(2 * t)) * wt T lam t * q t with hG
  have hw := wt_smooth hl T
  have hGs : ContDiff ℝ ∞ G := by
    have h : ContDiff ℝ ∞ fun t : ℝ => Real.exp (-(2 * t)) := by fun_prop
    exact (h.mul hw).mul hq
  have hGc : HasCompactSupport G := hqc.mul_left
  have hG0 : ∀ t ≤ T + 1, G t = 0 := fun t ht => by simp [hG, wt_zero ht]
  have hradG : Continuous (rad G) :=
    (rad_contDiff (n := ⊤) hGs (by linarith : (0 : ℝ) ≤ T + 1) hG0).continuous
  have u1 := h1 G hGs hGc (fun t ht => hG0 t (by linarith))
  have u2 := h2 G hGs hGc hG0
  have i1 : Integrable fun z => ψ z * g.Ψ z * rad G z :=
    int_cc ((hψ.1.continuous.mul g.smoothΨ.continuous).mul hradG) (hψ.2.1.mul_right.mul_right)
  have i2 : Integrable fun z => D z * g.Ψ z * rad G z :=
    int_cc ((hD.1.continuous.mul g.smoothΨ.continuous).mul hradG) (hD.2.1.mul_right.mul_right)
  have e1 : ∫ z, g.Ψ z ^ 2 * Kf g T lam (fun z => ψ z - c * D z) z * rad q z / ‖z‖ ^ 2
      = (∫ z, ψ z * g.Ψ z * rad G z) - c * ∫ z, D z * g.Ψ z * rad G z := by
    rw [← integral_const_mul, ← integral_sub i1 (i2.const_mul c)]
    refine integral_congr_ae (Eventually.of_forall fun z => ?_)
    have hp := (g.posΨ z).ne'
    by_cases hz : z = 0
    · have h0 : Wt T lam z = 0 := Wt_zero hT0 (by rw [hz, norm_zero]; positivity)
      have h0' : rad G z = 0 := by
        have : wt T lam (Real.log ‖z‖) = 0 := h0
        simp [rad, hG, this]
      simp [Kf, h0, h0']
    · have h3 : rad G z = 1 / ‖z‖ ^ 2 * Wt T lam z * rad q z := by
        unfold Wt rad; simp only [hG]; rw [exp_neg_log_norm hz]
      have hn : ‖z‖ ≠ 0 := norm_ne_zero_iff.2 hz
      simp only [Kf]
      rw [h3]
      field_simp
  have e2 : ∫ t, Real.exp (2 * t) * G t ^ 2 ≤ ∫ t, q t ^ 2 := by
    have j1 : Integrable fun t => q t ^ 2 := by
      refine Continuous.integrable_of_hasCompactSupport (hq.continuous.pow 2) ?_
      refine hqc.mono fun t ht => ?_
      simp only [Function.mem_support] at ht ⊢
      contrapose! ht; simp [ht]
    have j2 : Integrable fun t => Real.exp (2 * t) * G t ^ 2 := by
      have := hGs.continuous
      refine Continuous.integrable_of_hasCompactSupport (by fun_prop) ?_
      refine hGc.mono fun t ht => ?_
      simp only [Function.mem_support] at ht ⊢
      contrapose! ht; simp [ht]
    refine integral_mono j2 j1 fun t => ?_
    have h3 := wt_sq_mul_exp_le hl T t
    have h4 : Real.exp (2 * t) * Real.exp (-(2 * t)) = 1 := by rw [← Real.exp_add]; simp
    have h5 : Real.exp (2 * t) * G t ^ 2
        = (Real.exp (2 * t) * Real.exp (-(2 * t)))
          * (wt T lam t ^ 2 * Real.exp (-(2 * t))) * q t ^ 2 := by simp only [hG]; ring
    simp only
    rw [h5, h4, one_mul]
    exact mul_le_of_le_one_left (sq_nonneg _) h3
  have e3 := Real.sqrt_le_sqrt e2
  rw [e1]
  set X := ∫ z, ψ z * g.Ψ z * rad G z
  set Y := ∫ z, D z * g.Ψ z * rad G z
  set Z := ∫ t, Real.exp (2 * t) * G t * k (t - tl lam)
  set S := √(∫ t, Real.exp (2 * t) * G t ^ 2)
  have hS0 : 0 ≤ S := Real.sqrt_nonneg _
  set μ := √√lam with hμ
  have hs : 0 < √lam := Real.sqrt_pos.2 hl
  have hs1 : √lam ≤ 1 := Real.sqrt_le_one.2 hl1
  have hμ0 : 0 < μ := Real.sqrt_pos.2 hs
  have hμ1 : μ ≤ 1 := Real.sqrt_le_one.2 hs1
  have hμ2 : μ * μ = √lam := Real.mul_self_sqrt hs.le
  have hls := le_sqrt_self hl hl1
  have hE : Real.exp (tl lam / 2) = 1 / μ := by
    rw [Real.exp_half, exp_tl hl, Real.sqrt_div zero_le_one, Real.sqrt_one]
  have t1 : X - c * Y = (X - c * g.v * Z) - c * (Y - g.v * Z) := by ring
  have t2 : |X - c * Y| ≤ C₃ * (ε + lam) * S + C₃ * √lam * (Cp * (1 + 1 / μ) * S) := by
    rw [t1]
    refine (abs_sub _ _).trans (add_le_add u1 ?_)
    rw [abs_mul]
    rw [hE] at u2
    exact mul_le_mul hc u2 (abs_nonneg _) (by positivity)
  have t3 : C₃ * √lam * (Cp * (1 + 1 / μ) * S) = C₃ * Cp * (μ * μ + μ) * S := by
    rw [← hμ2]; field_simp
  have hμμ : μ * μ ≤ μ := mul_le_of_le_one_left hμ0.le hμ1
  have t4 : C₃ * Cp * (μ * μ + μ) * S ≤ C₃ * Cp * (2 * μ) * S := by
    gcongr; linarith
  have hlμ : lam ≤ μ := hls.trans (by rw [← hμ2]; exact hμμ)
  have t5 : C₃ * (ε + lam) * S ≤ C₃ * (ε + μ) * S := by gcongr
  calc |X - c * Y| ≤ (C₃ * ε + (C₃ + 2 * C₃ * Cp) * μ) * S := by
        rw [t3] at t2
        calc _ ≤ _ := t2
          _ ≤ C₃ * (ε + μ) * S + C₃ * Cp * (2 * μ) * S := add_le_add t5 t4
          _ = _ := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left e3 (by positivity)

/-- The final absorption. -/
theorem arith {A B Q E P e m X v κ Cw δ r₁ r₂ lam : ℝ} (hA : 0 ≤ A) (hQ : 0 ≤ Q) (hv : 0 < v)
    (hκ : 0 ≤ κ) (h1 : 5 / 2 * A + v * Q ≤ E + 2 * κ * P) (h2 : E ≤ e + (A + Cw * m))
    (h3 : e + lam * B ≤ r₁ + r₂ * √A) (h4 : P ≤ δ * √Q) (h5 : X ≤ m + (A + lam * B)) :
    X ≤ (1 + Cw) * m + r₁ + r₂ ^ 2 / 2 + κ ^ 2 * δ ^ 2 / v := by
  have a1 : √A ^ 2 = A := Real.sq_sqrt hA
  have a2 : √Q ^ 2 = Q := Real.sq_sqrt hQ
  have b1 : r₂ * √A ≤ A / 2 + r₂ ^ 2 / 2 := by nlinarith [sq_nonneg (√A - r₂)]
  have b2 : 2 * κ * P ≤ 2 * κ * (δ * √Q) := mul_le_mul_of_nonneg_left h4 (by positivity)
  have b3 : 2 * κ * (δ * √Q) ≤ v * Q + κ ^ 2 * δ ^ 2 / v := by
    have h : 0 ≤ (v * √Q - κ * δ) ^ 2 / v := by positivity
    have h' : (v * √Q - κ * δ) ^ 2 / v
        = v * √Q ^ 2 - 2 * κ * (δ * √Q) + κ ^ 2 * δ ^ 2 / v := by field_simp; ring
    rw [h', a2] at h
    linarith
  linarith

/-! ### The quantitative estimate -/

/-- Mass of the difference in a fixed ball. -/
theorem ball_bound (g : Geom V s) {k : ℝ → ℝ} {Ck : ℝ} (hk : ∀ τ, |k τ| ≤ Ck)
    {T lam c C₃ R : ℝ} (hl : 0 < lam) (hl1 : lam ≤ 1) (hc : |c| ≤ C₃ * √lam) {ψ : E6 → ℝ}
    (hψ : ψ ∈ D6) (hD : model g k T lam ∈ D6) :
    ∫ z in Metric.ball (0 : E6) R, (ψ z - c * model g k T lam z) ^ 2
      ≤ 2 * (∫ z in Metric.ball (0 : E6) R, ψ z ^ 2)
        + 2 * C₃ ^ 2 * (Ck ^ 2 * ∫ z in Metric.ball (0 : E6) R, g.Ψ z ^ 2) * √lam := by
  have i1 := (int_sq hψ).integrableOn (s := Metric.ball (0 : E6) R)
  have i2 := (int_sq hD).integrableOn (s := Metric.ball (0 : E6) R)
  have i3 : IntegrableOn (fun z => g.Ψ z ^ 2) (Metric.ball (0 : E6) R) :=
    ((g.smoothΨ.continuous.pow 2).continuousOn.integrableOn_compact
      (isCompact_closedBall (0 : E6) R)).mono_set Metric.ball_subset_closedBall
  have i4 := (int_sq (diff_mem hψ hD c)).integrableOn (s := Metric.ball (0 : E6) R)
  have p1 : ∫ z in Metric.ball (0 : E6) R, model g k T lam z ^ 2
      ≤ Ck ^ 2 * ∫ z in Metric.ball (0 : E6) R, g.Ψ z ^ 2 := by
    rw [← integral_const_mul]
    refine setIntegral_mono i2 (i3.const_mul _) fun z => ?_
    simp only [model, rad]
    have h := (prof_abs_le k T lam (Real.log ‖z‖)).trans (hk _)
    have h2 := pow_le_pow_left₀ (abs_nonneg _) h 2
    rw [sq_abs] at h2
    rw [mul_pow, mul_comm]
    exact mul_le_mul_of_nonneg_right h2 (sq_nonneg _)
  have p2 : ∫ z in Metric.ball (0 : E6) R, (ψ z - c * model g k T lam z) ^ 2
      ≤ 2 * (∫ z in Metric.ball (0 : E6) R, ψ z ^ 2)
        + 2 * c ^ 2 * ∫ z in Metric.ball (0 : E6) R, model g k T lam z ^ 2 := by
    rw [← integral_const_mul, ← integral_const_mul,
      ← integral_add (i1.const_mul _) (i2.const_mul _)]
    refine setIntegral_mono i4 ((i1.const_mul _).add (i2.const_mul _)) fun z => ?_
    simp only
    nlinarith [sq_nonneg (ψ z + c * model g k T lam z)]
  have p3 : c ^ 2 ≤ C₃ ^ 2 * √lam :=
    (c_sq_le hl hc).trans (mul_le_mul_of_nonneg_left (le_sqrt_self hl hl1) (sq_nonneg _))
  have p4 : 0 ≤ ∫ z in Metric.ball (0 : E6) R, model g k T lam z ^ 2 :=
    integral_nonneg fun z => sq_nonneg _
  have p5 : c ^ 2 * ∫ z in Metric.ball (0 : E6) R, model g k T lam z ^ 2
      ≤ C₃ ^ 2 * √lam * (Ck ^ 2 * ∫ z in Metric.ball (0 : E6) R, g.Ψ z ^ 2) :=
    mul_le_mul p3 p1 p4 (by positivity)
  linarith

/-- Collecting the error terms. -/
theorem book {m ε2 l mb Cw C₃ DT a₃ a₄ a₅ κ v X : ℝ} (hm : 0 ≤ m) (hε : 0 ≤ ε2) (hl : 0 < l)
    (hCw : 0 < Cw) (hDT : 0 ≤ DT) (ha₃ : 0 ≤ a₃) (hv : 0 < v)
    (hmb : mb ≤ 2 * m + 2 * C₃ ^ 2 * DT * l)
    (h : X ≤ (1 + Cw) * mb + a₃ * l + (a₄ * √l) ^ 2 / 2
      + κ ^ 2 * (C₃ * √ε2 + a₅ * √l) ^ 2 / v) :
    X ≤ (2 * (1 + Cw) + (1 + Cw) * (2 * C₃ ^ 2 * DT) + a₃ + a₄ ^ 2 / 2
      + κ ^ 2 / v * (2 * C₃ ^ 2) + κ ^ 2 / v * (2 * a₅ ^ 2)) * (m + ε2 + l) := by
  have e1 : √ε2 ^ 2 = ε2 := Real.sq_sqrt hε
  have e2 : √l ^ 2 = l := Real.sq_sqrt hl.le
  have b1 : (1 + Cw) * mb ≤ 2 * (1 + Cw) * m + (1 + Cw) * (2 * C₃ ^ 2 * DT) * l := by
    refine (mul_le_mul_of_nonneg_left hmb (by positivity)).trans (le_of_eq ?_)
    ring
  have b2 : (a₄ * √l) ^ 2 / 2 = a₄ ^ 2 / 2 * l := by rw [mul_pow, e2]; ring
  have b3 : κ ^ 2 * (C₃ * √ε2 + a₅ * √l) ^ 2 / v
      ≤ κ ^ 2 / v * (2 * C₃ ^ 2) * ε2 + κ ^ 2 / v * (2 * a₅ ^ 2) * l := by
    have h1 : (C₃ * √ε2 + a₅ * √l) ^ 2 ≤ 2 * C₃ ^ 2 * √ε2 ^ 2 + 2 * a₅ ^ 2 * √l ^ 2 := by
      nlinarith [sq_nonneg (C₃ * √ε2 - a₅ * √l)]
    rw [e1, e2] at h1
    calc _ = κ ^ 2 / v * (C₃ * √ε2 + a₅ * √l) ^ 2 := by ring
      _ ≤ κ ^ 2 / v * (2 * C₃ ^ 2 * ε2 + 2 * a₅ ^ 2 * l) :=
          mul_le_mul_of_nonneg_left h1 (by positivity)
      _ = _ := by ring
  have c1 : 0 ≤ 2 * (1 + Cw) := by positivity
  have c2 : 0 ≤ (1 + Cw) * (2 * C₃ ^ 2 * DT) := by positivity
  have c4 : 0 ≤ a₄ ^ 2 / 2 := by positivity
  have c5 : 0 ≤ κ ^ 2 / v * (2 * C₃ ^ 2) := by positivity
  have c6 : 0 ≤ κ ^ 2 / v * (2 * a₅ ^ 2) := by positivity
  rw [b2] at h
  generalize 2 * (1 + Cw) = b₁ at *
  generalize (1 + Cw) * (2 * C₃ ^ 2 * DT) = b₂ at *
  generalize a₄ ^ 2 / 2 = b₄ at *
  generalize κ ^ 2 / v * (2 * C₃ ^ 2) = b₅ at *
  generalize κ ^ 2 / v * (2 * a₅ ^ 2) = b₆ at *
  have d1 : 0 ≤ (b₂ + a₃ + b₄ + b₅ + b₆) * m := by positivity
  have d2 : 0 ≤ (b₁ + b₂ + a₃ + b₄ + b₆) * ε2 := by positivity
  have d3 : 0 ≤ (b₁ + b₅) * l := by positivity
  linarith

/-- The central quantitative estimate. -/
theorem main_bound (hV : IsCritical V) {M : ℝ} (hM : ∀ x, -M ≤ 3 * V x) (hM0 : 0 ≤ M)
    (hs : 0 < s) (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ T C₃ C₆ Λ, Real.log g.R₀ ≤ T ∧ 0 < C₃ ∧ 0 < C₆ ∧ 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ →
      ApproxEig V M lam ψ → ∃ c : ℝ, |c| ≤ C₃ * √lam ∧
        ∫ z, (ψ z - c * model g k T lam z) ^ 2
          ≤ C₆ * ((∫ z in Metric.ball (0 : E6) (Real.exp (T + 3)), ψ z ^ 2)
            + (∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖) + √lam) := by
  have hVc := hV.smooth.continuous
  obtain ⟨R₃, hR₃, hcoer⟩ := coercive hVc g
  have hR0 := g.R₀_ge
  have hv := g.v_pos
  have hR3pos : 0 < R₃ := by linarith
  obtain ⟨T, hexpT⟩ : ∃ T, Real.exp T = R₃ := ⟨Real.log R₃, Real.exp_log hR3pos⟩
  have hT : Real.log g.R₀ ≤ T := by
    rw [Real.log_le_iff_le_exp (by linarith), hexpT]; linarith
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  have hTR : R₃ ≤ Real.exp (T + 1) := by
    rw [← hexpT]; exact Real.exp_le_exp.2 (by linarith)
  obtain ⟨C₃, hC₃, hdual⟩ := duality hV hM hM0 hs g hk
  obtain ⟨Λ₁, hΛ₁, hdual⟩ := hdual T hT
  obtain ⟨C₄, Λ₂, hC₄, hΛ₂, hmeq⟩ := model_eq hV g hk hT
  obtain ⟨C₅, Λ₃, hC₅, hΛ₃, hmf⟩ := model_form hV g hk hT hM0
  obtain ⟨Cw, hCw, hloc⟩ := loc_error
  obtain ⟨Cf, hCf, hfw⟩ := form_weight hVc hV.nonpos hM0
  obtain ⟨Cp, hCp, hpair⟩ := model_pair g hk
  obtain ⟨Ck, hCk, hkb⟩ := k_bounds hk
  obtain ⟨Cχ, hCχdef⟩ : ∃ Cχ, Cχ = 2 * (M + 1) + 2 * C₃ ^ 2 * C₅ := ⟨_, rfl⟩
  have hCχ : 0 < Cχ := by rw [hCχdef]; positivity
  obtain ⟨DT, hDT⟩ : ∃ DT, DT = Ck ^ 2 * ∫ z in Metric.ball (0 : E6) (Real.exp (T + 3)),
    g.Ψ z ^ 2 := ⟨_, rfl⟩
  have hDT0 : 0 ≤ DT := by
    rw [hDT]; exact mul_nonneg (sq_nonneg _) (integral_nonneg fun z => sq_nonneg _)
  -- the constants of the individual error terms
  obtain ⟨a₃, ha₃⟩ : ∃ a, a = √(Cf * Cχ) + C₃ * √Cχ := ⟨_, rfl⟩
  obtain ⟨a₄, ha₄⟩ : ∃ a, a = C₃ * C₄ * √(2 * g.C) := ⟨_, rfl⟩
  obtain ⟨a₅, ha₅⟩ : ∃ a, a = C₃ + 2 * C₃ * Cp := ⟨_, rfl⟩
  obtain ⟨κ, hκ⟩ : ∃ κ, κ = 3 + s ^ 2 := ⟨_, rfl⟩
  have pa₃ : 0 ≤ a₃ := by rw [ha₃]; positivity
  have pκ : 0 < κ := by rw [hκ]; positivity
  refine ⟨T, C₃, 2 * (1 + Cw) + (1 + Cw) * (2 * C₃ ^ 2 * DT) + a₃ + a₄ ^ 2 / 2
    + κ ^ 2 / g.v * (2 * C₃ ^ 2) + κ ^ 2 / g.v * (2 * a₅ ^ 2), min 1 (min Λ₁ (min Λ₂ Λ₃)), hT, hC₃, by positivity,
    by positivity, fun lam ψ hl hlΛ hψ => ?_⟩
  simp only [lt_min_iff] at hlΛ
  obtain ⟨hl1, hlΛ₁, hlΛ₂, hlΛ₃⟩ := hlΛ
  obtain ⟨c, hc, hdualc⟩ := hdual lam ψ hl hlΛ₁ hψ
  refine ⟨c, hc, ?_⟩
  have hD : model g k T lam ∈ D6 := model_mem g hk hT lam
  have hχ : (fun z => ψ z - c * model g k T lam z) ∈ D6 := diff_mem hψ.mem hD c
  have n1 := diff_norm hVc hM hl hψ hD hc (hmf lam hl hlΛ₃)
  have mb := ball_bound g (fun τ => (hkb τ).1) (R := Real.exp (T + 3)) hl hl1.le hc hψ.mem hD
  obtain ⟨χ, hχdef⟩ : ∃ χ : E6 → ℝ, χ = fun z => ψ z - c * model g k T lam z := ⟨_, rfl⟩
  have hχe : ∀ z, ψ z - c * model g k T lam z = χ z := fun z => by rw [hχdef]
  have pb := fun (q : ℝ → ℝ) (hq : ContDiff ℝ ∞ q) (hqc : HasCompactSupport q) =>
    pair_bound g hT hl hl1.le hψ.mem hD hc hC₃ hCp (Real.sqrt_nonneg _) hdualc
      (fun G hG hGc hG0 => hpair T lam G hT hG hGc hG0) hq hqc
  rw [← hχdef] at hχ pb n1
  simp only [hχe] at n1 mb ⊢
  rw [← hDT] at mb
  rw [← hCχdef] at n1
  -- norms of the test function
  obtain ⟨f1, f2⟩ := hfw T lam χ hT0 hl hl1.le hχ
  have hl2 : 0 < lam ^ 2 := by positivity
  have f1' := f1.trans (mul_le_mul_of_nonneg_left n1 (by positivity : 0 ≤ Cf / lam ^ 2))
  have g0 : 0 ≤ ∫ z, ‖∇ χ z‖ ^ 2 := integral_nonneg fun z => sq_nonneg _
  have f2' := f2.trans (mul_le_mul_of_nonneg_left
    (by linarith : ∫ z, χ z ^ 2 ≤ Cχ) (by positivity : 0 ≤ 1 / lam ^ 2))
  rw [div_mul_eq_mul_div] at f1' f2'
  rw [one_mul] at f2'
  have r := resid hVc g hT hl hl1.le hC₃ hC₄ hψ hD hc hχdef (hmeq lam hl hlΛ₂) f1' f2'
  -- coercivity
  obtain ⟨q, hq, hqc, -, hco⟩ := hcoer (Real.exp (T + 1)) hTR (Kf g T lam χ)
    (Kf_mem g hT0 hl hχ) (fun z hz => by simp [Kf, Wt_zero hT0 hz])
  simp only [Kf_sq] at hco
  have en := energy_id hVc g hT0 hl hχ
  have lo := hloc T lam χ hT0 hl hχ
  have pb' := pb q hq hqc
  have low := lower hT0 hl hχ
  rw [← ha₃, ← ha₄] at r
  rw [← ha₅] at pb'
  rw [← hκ] at hco
  have ar := arith (integral_nonneg fun z => by positivity) (integral_nonneg fun t => sq_nonneg _)
    hv pκ.le hco (en.le.trans (add_le_add le_rfl lo)) r pb' low
  exact book (integral_nonneg fun z => sq_nonneg _) (integral_nonneg fun z => by positivity)
    (Real.sqrt_pos.2 hl) hCw hDT0 pa₃ hv mb ar

/-- The weighted mass far out is small once the mass in a large ball is small. -/
theorem far_mass {ψ : E6 → ℝ} (hψ : ψ ∈ D6) (hn : ip6 ψ ψ = 1) {T R : ℝ} (hT : 0 ≤ T)
    (hR : 0 < R) : ∫ z in {z : E6 | Real.exp T ≤ ‖z‖}, ψ z ^ 2 / ‖z‖
      ≤ (∫ z in Metric.ball (0 : E6) R, ψ z ^ 2) + 1 / R := by
  have i1 := int_sq hψ
  have i2 : Integrable ((Metric.ball (0 : E6) R).indicator fun z => ψ z ^ 2) :=
    i1.indicator measurableSet_ball
  have i3 : Integrable fun z => 1 / R * ψ z ^ 2 := i1.const_mul _
  have hS : MeasurableSet {z : E6 | Real.exp T ≤ ‖z‖} :=
    measurableSet_le measurable_const measurable_norm
  have p : ∀ z, 0 ≤ (Metric.ball (0 : E6) R).indicator (fun z => ψ z ^ 2) z + 1 / R * ψ z ^ 2 :=
    fun z => add_nonneg (indicator_nonneg (fun _ _ => sq_nonneg _) _) (by positivity)
  calc _ ≤ ∫ z in {z : E6 | Real.exp T ≤ ‖z‖},
        ((Metric.ball (0 : E6) R).indicator (fun z => ψ z ^ 2) z + 1 / R * ψ z ^ 2) := by
        refine integral_mono_of_nonneg (Eventually.of_forall fun z => by positivity)
          (i2.add i3).integrableOn ?_
        filter_upwards [ae_restrict_mem hS] with z hz
        have h1 : 1 ≤ ‖z‖ := (Real.one_le_exp hT).trans hz
        by_cases hzR : z ∈ Metric.ball (0 : E6) R
        · rw [indicator_of_mem hzR]
          have e1 : ψ z ^ 2 / ‖z‖ ≤ ψ z ^ 2 := div_le_self (sq_nonneg _) h1
          have e2 : 0 ≤ 1 / R * ψ z ^ 2 := by positivity
          linarith
        · rw [indicator_of_notMem hzR, zero_add]
          rw [mem_ball_zero_iff, not_lt] at hzR
          rw [one_div_mul_eq_div]
          exact div_le_div_of_nonneg_left (sq_nonneg _) hR hzR
    _ ≤ ∫ z, ((Metric.ball (0 : E6) R).indicator (fun z => ψ z ^ 2) z + 1 / R * ψ z ^ 2) :=
        setIntegral_le_integral (i2.add i3) (Eventually.of_forall p)
    _ = _ := by
        rw [integral_add i2 i3, integral_indicator measurableSet_ball, integral_const_mul,
          ← ip6_self, hn, mul_one]

end ThmC

theorem eig_close {V : Space → ℝ} (hV : IsCritical V) {M : ℝ} (hM : ∀ x, -M ≤ 3 * V x) (hM0 : 0 ≤ M)
    {s : ℝ} (hs : 0 < s) (g : Geom V s) {k : ℝ → ℝ} (hk : IsRadialSol s k) :
    ∃ T C₅, Real.log g.R₀ ≤ T ∧ 0 < C₅ ∧ ∀ η, 0 < η → ∃ Λ, 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ →
      ApproxEig V M lam ψ → ∃ c : ℝ, |c| ≤ C₅ * √lam ∧
        ∫ z, (ψ z - c * model g k T lam z) ^ 2 ≤ η := by
  obtain ⟨T, C₃, C₆, Λ₀, hT, hC₃, hC₆, hΛ₀, hmain⟩ := ThmC.main_bound hV hM hM0 hs g hk
  have hT0 : 0 ≤ T := g.log_nonneg.trans hT
  refine ⟨T, C₃, hT, hC₃, fun η hη => ?_⟩
  obtain ⟨R, hR1, hR2⟩ : ∃ R, Real.exp (T + 3) ≤ R ∧ 4 * C₆ / η ≤ R :=
    ⟨max (Real.exp (T + 3)) (4 * C₆ / η), le_max_left _ _, le_max_right _ _⟩
  have hR0 : 0 < R := (Real.exp_pos _).trans_le hR1
  obtain ⟨Λ₁, hΛ₁, hvan⟩ := vanish hV hM hM0 R (η := η / (8 * C₆)) (by positivity)
  refine ⟨min Λ₀ (min Λ₁ ((η / (4 * C₆)) ^ 2)), by positivity, fun lam ψ hl hlΛ hψ => ?_⟩
  simp only [lt_min_iff] at hlΛ
  obtain ⟨hl0, hl1, hl2⟩ := hlΛ
  obtain ⟨c, hc, hb⟩ := hmain lam ψ hl hl0 hψ
  refine ⟨c, hc, hb.trans ?_⟩
  have v1 := hvan lam ψ hl hl1 hψ
  have v2 := ThmC.far_mass hψ.mem hψ.norm hT0 hR0
  have v3 : ∫ z in Metric.ball (0 : E6) (Real.exp (T + 3)), ψ z ^ 2
      ≤ ∫ z in Metric.ball (0 : E6) R, ψ z ^ 2 :=
    setIntegral_mono_set (ThmC.int_sq hψ.mem).integrableOn
      (Eventually.of_forall fun z => sq_nonneg _) (Metric.ball_subset_ball hR1).eventuallyLE
  have v4 : √lam ≤ η / (4 * C₆) := by
    rw [Real.sqrt_le_left (by positivity)]; exact hl2.le
  have v5 : 1 / R ≤ η / (4 * C₆) := by
    rw [div_le_iff₀ hη] at hR2
    rw [div_le_div_iff₀ hR0 (by positivity)]
    linarith
  have e1 : C₆ * (η / (8 * C₆)) = η / 8 := by field_simp
  have e2 : C₆ * (η / (4 * C₆)) = η / 4 := by field_simp
  calc _ ≤ C₆ * (η / (8 * C₆) + (η / (8 * C₆) + η / (4 * C₆)) + η / (4 * C₆)) := by
        refine mul_le_mul_of_nonneg_left ?_ hC₆.le
        linarith
    _ = C₆ * (η / (8 * C₆)) + (C₆ * (η / (8 * C₆)) + C₆ * (η / (4 * C₆)))
        + C₆ * (η / (4 * C₆)) := by ring
    _ ≤ η := by rw [e1, e2]; linarith

end Efimov

end


section

/-! The geometric law, given the geometric data `Geom V s`. -/

open MeasureTheory Filter Topology Set
open scoped ContDiff InnerProductSpace RealInnerProductSpace Laplacian Gradient

namespace Efimov

namespace Final

/-! ### The overlap function of the radial solution -/

/-- `J(u) = ∫ k(τ) k(τ-u) e^{2τ} dτ`. -/
noncomputable def ovl (k : ℝ → ℝ) (u : ℝ) : ℝ := ∫ τ, k τ * k (τ - u) * Real.exp (2 * τ)

theorem ovl_zero_pos {s : ℝ} {k : ℝ → ℝ} (hk : IsRadialSol s k) : 0 < ovl k 0 := by
  obtain ⟨D, hD⟩ := hk.decay
  obtain ⟨τ₀, hτ₀⟩ := hk.nonzero
  have hc : Continuous k := hk.smooth.continuous
  have hD0 : 0 ≤ D := nonneg_of_mul_nonneg_left ((abs_nonneg _).trans (hD 0).1) (Real.exp_pos _)
  have hwt : ∀ τ : ℝ, Real.exp (-Real.exp τ / 2) ≤ 1 := fun τ =>
    Real.exp_le_one_iff.mpr (by have := Real.exp_pos τ; linarith)
  have hcont : Continuous fun τ => k τ * k (τ - 0) * Real.exp (2 * τ) := by fun_prop
  have hint : Integrable fun τ => k τ * k (τ - 0) * Real.exp (2 * τ) := by
    refine RadialODE.integrable_of_bdd_wt (C := D * D) hcont fun τ => ?_
    rw [abs_mul, abs_mul, abs_of_pos (Real.exp_pos (2 * τ))]
    have h1 := (hD τ).1
    have h2 : |k (τ - 0)| ≤ D * 1 := (hD (τ - 0)).1.trans (by gcongr; exact hwt _)
    calc |k τ| * |k (τ - 0)| * Real.exp (2 * τ)
        ≤ (D * Real.exp (-Real.exp τ / 2)) * (D * 1) * Real.exp (2 * τ) := by gcongr
      _ = _ := by ring
  refine integral_pos_of_integrable_nonneg_nonzero (x := τ₀) hcont hint (fun τ => ?_) ?_
  · simp only [sub_zero, Pi.zero_apply]
    exact mul_nonneg (mul_self_nonneg _) (Real.exp_pos _).le
  · simp only [sub_zero]
    exact mul_ne_zero (mul_ne_zero hτ₀ hτ₀) (Real.exp_pos _).ne'

/-- `e^{-u} J(u)` is bounded below by a positive constant on `[0, π/s - θ]`. -/
theorem ovl_lower {s : ℝ} (hs : 0 < s) {k : ℝ → ℝ} (hk : IsRadialSol s k) {θ : ℝ} (hθ : 0 < θ)
    (hθ' : θ < Real.pi / s) :
    ∃ c, 0 < c ∧ ∀ u, 0 ≤ u → u ≤ Real.pi / s - θ → c * Real.exp u ≤ ovl k u := by
  obtain ⟨B, hB, hW⟩ := hk.wronskian hs
  have hJ0 := ovl_zero_pos hk
  have hW' : ∀ u : ℝ, (1 - Real.exp (-(2 * u))) * ovl k u = B * Real.sin (s * u) := hW
  obtain ⟨x, hx⟩ : ∃ x, x = s * (Real.pi / s - θ) := ⟨_, rfl⟩
  have hx1 : x = Real.pi - s * θ := by rw [hx]; field_simp
  have hx0 : 0 < x := by rw [hx]; exact mul_pos hs (by linarith)
  have hxpi : x < Real.pi := by rw [hx1]; linarith [mul_pos hs hθ]
  have hS : 0 < Real.sin x := Real.sin_pos_of_pos_of_lt_pi hx0 hxpi
  obtain ⟨c₁, hc₁⟩ : ∃ c₁, c₁ = B * Real.sin x * s / (2 * x) := ⟨_, rfl⟩
  have hc₁0 : 0 < c₁ := by rw [hc₁]; positivity
  refine ⟨min (ovl k 0) (c₁ * Real.exp (-(Real.pi / s))), lt_min hJ0 (by positivity),
    fun u hu0 hu1 => ?_⟩
  rcases hu0.eq_or_lt with rfl | hu
  · rw [Real.exp_zero, mul_one]
    exact min_le_left _ _
  · have hpos : 0 < 1 - Real.exp (-(2 * u)) := by
      have : Real.exp (-(2 * u)) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
      linarith
    have hle : 1 - Real.exp (-(2 * u)) ≤ 2 * u := by
      have := Real.add_one_le_exp (-(2 * u))
      linarith
    have hsux : s * u ≤ x := by rw [hx]; exact mul_le_mul_of_nonneg_left hu1 hs.le
    have hsu0 : 0 < s * u := mul_pos hs hu
    -- concavity of the sine
    have hsin : s * u / x * Real.sin x ≤ Real.sin (s * u) := by
      have hcv := strictConcaveOn_sin_Icc.concaveOn.2
        (⟨le_rfl, Real.pi_pos.le⟩ : (0 : ℝ) ∈ Icc 0 Real.pi)
        (⟨hx0.le, hxpi.le⟩ : x ∈ Icc 0 Real.pi)
        (by rw [sub_nonneg, div_le_one hx0]; exact hsux : 0 ≤ 1 - s * u / x)
        (by positivity : 0 ≤ s * u / x) (by ring)
      simp only [smul_eq_mul, mul_zero, zero_add, Real.sin_zero] at hcv
      rwa [div_mul_cancel₀ _ hx0.ne'] at hcv
    have hJpos : 0 ≤ ovl k u := by
      have h1 : 0 ≤ B * Real.sin (s * u) :=
        mul_nonneg hB.le ((by positivity : 0 ≤ s * u / x * Real.sin x).trans hsin)
      rw [← hW' u] at h1
      exact nonneg_of_mul_nonneg_right h1 hpos
    have h2 : 2 * u * c₁ ≤ 2 * u * ovl k u := by
      calc 2 * u * c₁ = B * (s * u / x * Real.sin x) := by rw [hc₁]; field_simp
        _ ≤ B * Real.sin (s * u) := mul_le_mul_of_nonneg_left hsin hB.le
        _ = (1 - Real.exp (-(2 * u))) * ovl k u := (hW' u).symm
        _ ≤ 2 * u * ovl k u := mul_le_mul_of_nonneg_right hle hJpos
    have h3 : c₁ ≤ ovl k u := le_of_mul_le_mul_left h2 (by linarith)
    calc min (ovl k 0) (c₁ * Real.exp (-(Real.pi / s))) * Real.exp u
        ≤ c₁ * Real.exp (-(Real.pi / s)) * Real.exp u :=
          mul_le_mul_of_nonneg_right (min_le_right _ _) (Real.exp_pos _).le
      _ = c₁ * Real.exp (u - Real.pi / s) := by
          rw [mul_assoc, ← Real.exp_add]; ring_nf
      _ ≤ c₁ * 1 := by
          refine mul_le_mul_of_nonneg_left (Real.exp_le_one_iff.mpr ?_) hc₁0.le
          linarith
      _ ≤ ovl k u := by rw [mul_one]; exact h3

/-! ### The seminorm of a nonnegative symmetric form -/

section Norms

variable {D : Type*} [AddCommGroup D] [Module ℝ D] (σ : LinearMap.BilinForm ℝ D)
  (hs : ∀ x y, σ x y = σ y x) (h0 : ∀ x, 0 ≤ σ x x)
include hs h0

theorem abs_le_sqrt_mul (x y : D) : |σ x y| ≤ √(σ x x) * √(σ y y) := by
  have hcs := LinearMap.BilinForm.apply_mul_apply_le_of_forall_zero_le σ h0 x y
  rw [hs y x, ← sq] at hcs
  rw [← Real.sqrt_mul (h0 x)]
  exact Real.abs_le_sqrt hcs

theorem sqrt_add_le (x y : D) : √(σ (x + y) (x + y)) ≤ √(σ x x) + √(σ y y) := by
  have h := MinMax.mma_sqrt_sub_le σ hs h0 x (-y)
  simpa using h

omit hs h0 in
theorem sqrt_smul (c : ℝ) (x : D) : √(σ (c • x) (c • x)) = |c| * √(σ x x) := by
  have : σ (c • x) (c • x) = c ^ 2 * σ x x := by
    simp only [map_smul, LinearMap.smul_apply, smul_eq_mul]
    ring
  rw [this, Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq_eq_abs]

/-- If a unit vector is close to `c • d`, then `c` is not small compared with the size of `d`. -/
theorem coeff_sq_ge {ψ d : D} {c e lam P : ℝ} (h1 : σ ψ ψ = 1)
    (he : √(σ (ψ - c • d) (ψ - c • d)) ≤ e) (he1 : e ≤ 1 / 2) (hlam : 0 < lam)
    (hP : lam * σ d d ≤ P) : lam ≤ 4 * P * c ^ 2 := by
  have h2 : √(σ ψ ψ) ≤ √(σ (ψ - c • d) (ψ - c • d)) + √(σ (c • d) (c • d)) := by
    have := sqrt_add_le σ hs h0 (ψ - c • d) (c • d)
    rwa [sub_add_cancel] at this
  rw [h1, Real.sqrt_one, sqrt_smul] at h2
  have h3 : 1 / 2 ≤ |c| * √(σ d d) := by linarith
  have h4 : 1 / 4 ≤ c ^ 2 * σ d d := by
    have h5 := mul_self_le_mul_self (by norm_num) h3
    have h6 : |c| * √(σ d d) * (|c| * √(σ d d)) = c ^ 2 * σ d d := by
      rw [mul_mul_mul_comm, abs_mul_abs_self, Real.mul_self_sqrt (h0 d)]
      ring
    rw [h6] at h5
    linarith
  have h7 : c ^ 2 * (lam * σ d d) ≤ c ^ 2 * P := mul_le_mul_of_nonneg_left hP (sq_nonneg c)
  have h8 := mul_le_mul_of_nonneg_left h4 hlam.le
  nlinarith

/-- The overlap of `d` and `d'` is small if orthogonal unit vectors are close to multiples of `d`
and `d'`. -/
theorem pair_bound {ψ ψ' d d' : D} {c c' e lam lam' P : ℝ} (h1 : σ ψ ψ = 1) (h1' : σ ψ' ψ' = 1)
    (h2 : σ ψ ψ' = 0) (he : √(σ (ψ - c • d) (ψ - c • d)) ≤ e)
    (he' : √(σ (ψ' - c' • d') (ψ' - c' • d')) ≤ e) (he1 : e ≤ 1 / 2) (hlam : 0 < lam)
    (hlam' : 0 < lam') (hP0 : 0 < P) (hP : lam * σ d d ≤ P) (hP' : lam' * σ d' d' ≤ P) :
    lam * |σ d d'| ≤ 12 * e * P * √(lam / lam') := by
  have he0 : 0 ≤ e := (Real.sqrt_nonneg _).trans he
  have hc := coeff_sq_ge σ hs h0 h1 he he1 hlam hP
  have hc' := coeff_sq_ge σ hs h0 h1' he' he1 hlam' hP'
  -- the overlap of the multiples
  have h3 : |c * c' * σ d d'| ≤ 3 * e := by
    have h4 : c * c' * σ d d' = -(σ ψ (ψ' - c' • d')) - σ (ψ - c • d) ψ'
        + σ (ψ - c • d) (ψ' - c' • d') := by
      simp only [map_sub, LinearMap.sub_apply, map_smul, LinearMap.smul_apply, smul_eq_mul, h2]
      ring
    have h5 := abs_le_sqrt_mul σ hs h0 ψ (ψ' - c' • d')
    have h6 := abs_le_sqrt_mul σ hs h0 (ψ - c • d) ψ'
    have h7 := abs_le_sqrt_mul σ hs h0 (ψ - c • d) (ψ' - c' • d')
    rw [h1, Real.sqrt_one, one_mul] at h5
    rw [h1', Real.sqrt_one, mul_one] at h6
    have h8 : √(σ (ψ - c • d) (ψ - c • d)) * √(σ (ψ' - c' • d') (ψ' - c' • d')) ≤ e * 1 :=
      mul_le_mul he (he'.trans (by linarith)) (Real.sqrt_nonneg _) he0
    rw [h4]
    rw [abs_le] at h5 h6 h7 ⊢
    constructor <;> linarith [h5.1, h5.2, h6.1, h6.2, h7.1, h7.2]
  have h9 : √(lam * lam') ≤ 4 * P * |c * c'| := by
    refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
    rw [mul_pow, sq_abs]
    calc lam * lam' ≤ (4 * P * c ^ 2) * (4 * P * c' ^ 2) :=
          mul_le_mul hc hc' hlam'.le (by positivity)
      _ = _ := by ring
  have h10 : √(lam * lam') * √(lam / lam') = lam := by
    rw [← Real.sqrt_mul (by positivity)]
    have : lam * lam' * (lam / lam') = lam ^ 2 := by field_simp
    rw [this, Real.sqrt_sq hlam.le]
  calc lam * |σ d d'| = √(lam / lam') * (√(lam * lam') * |σ d d'|) := by
        conv_lhs => rw [← h10]
        ring
    _ ≤ √(lam / lam') * (4 * P * |c * c'| * |σ d d'|) := by gcongr
    _ = √(lam / lam') * (4 * P * |c * c' * σ d d'|) := by rw [abs_mul (c * c')]; ring
    _ ≤ √(lam / lam') * (4 * P * (3 * e)) := by gcongr
    _ = 12 * e * P * √(lam / lam') := by ring

end Norms

/-! ### Abstract setting -/

section Abstract

variable {D : Type*} [AddCommGroup D] [Module ℝ D]

/-- Approximate eigenvector at energy `-lam`. -/
structure AEig (b σ : LinearMap.BilinForm ℝ D) (M lam : ℝ) (ψ : D) : Prop where
  norm : σ ψ ψ = 1
  self : b ψ ψ = -lam
  res : ∀ χ, |b ψ χ + lam * σ ψ χ| ≤ lam ^ 10 * √(b χ χ + (M + 1) * σ χ χ)

/-- The data entering the geometric law, for abstract forms `b`, `σ` and model vectors `m lam`. -/
structure Dat (b σ : LinearMap.BilinForm ℝ D) (M s v C₅ : ℝ) (J : ℝ → ℝ) (m : ℝ → D) : Prop where
  symm_b : ∀ x y, b x y = b y x
  symm_s : ∀ x y, σ x y = σ y x
  pos : ∀ x, x ≠ 0 → 0 < σ x x
  M0 : 0 ≤ M
  low : ∀ x, -M * σ x x ≤ b x x
  neg : ∀ n, MinMax.absLevel b σ n < 0
  tend : Tendsto (MinMax.absLevel b σ) atTop (𝓝 0)
  s0 : 0 < s
  v0 : 0 < v
  C₅0 : 0 < C₅
  J0 : 0 < J 0
  Jlow : ∀ θ, 0 < θ → θ < Real.pi / s →
    ∃ c, 0 < c ∧ ∀ u, 0 ≤ u → u ≤ Real.pi / s - θ → c * Real.exp u ≤ J u
  close : ∀ η, 0 < η → ∃ Λ, 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ → AEig b σ M lam ψ →
    ∃ c : ℝ, |c| ≤ C₅ * √lam ∧ σ (ψ - c • m lam) (ψ - c • m lam) ≤ η
  overlap : ∀ η, 0 < η → ∃ Λ, 0 < Λ ∧ ∀ lam lam', 0 < lam' → lam' ≤ lam → lam < Λ →
    |lam * σ (m lam) (m lam') - v * J (Real.log (lam / lam') / 2)| ≤ η
  form : ∃ C₄ Λ, 0 < C₄ ∧ 0 < Λ ∧ ∀ lam, 0 < lam → lam < Λ →
    b (m lam) (m lam) + (M + 1) * σ (m lam) (m lam) ≤ C₄ / lam
  quasi : ∃ C₄ Λ, 0 < C₄ ∧ 0 < Λ ∧ ∀ lam lam', 0 < lam → lam < Λ →
    lam' = lam * Real.exp (-(2 * Real.pi / s)) → ∀ χ,
    |(b (m lam) χ + b (m lam') χ) + lam' * (σ (m lam) χ + σ (m lam') χ)
        - (lam' - lam) * σ (m lam) χ| ≤ C₄ * lam ^ (3 / 4 : ℝ) * √(σ χ χ)

theorem aeig_of_res {b σ : LinearMap.BilinForm ℝ D} {ψ : D} {e δ M : ℝ} (h1 : σ ψ ψ = 1)
    (h2 : b ψ ψ = e)
    (h3 : ∀ χ, (b ψ χ - e * σ ψ χ) ^ 2 ≤ δ * (b χ χ + (M + 1) * σ χ χ)) (he : 0 ≤ -e)
    (hδ0 : 0 ≤ δ) (hδ : δ ≤ ((-e) ^ 10) ^ 2) : AEig b σ M (-e) ψ where
  norm := h1
  self := by rw [h2, neg_neg]
  res χ := by
    have h4 : b ψ χ + -e * σ ψ χ = b ψ χ - e * σ ψ χ := by ring
    rw [h4]
    refine (Real.abs_le_sqrt (h3 χ)).trans ?_
    rw [Real.sqrt_mul hδ0]
    exact mul_le_mul_of_nonneg_right (Real.sqrt_le_iff.2 ⟨pow_nonneg he 10, hδ⟩)
      (Real.sqrt_nonneg _)

variable {b σ : LinearMap.BilinForm ℝ D} {M s v C₅ : ℝ} {J : ℝ → ℝ} {m : ℝ → D}

/-! ### Separation of the energies of orthogonal approximate eigenvectors -/

theorem Dat.sep (h : Dat b σ M s v C₅ J m) {θ : ℝ} (hθ : 0 < θ) (hθ' : θ < Real.pi / s) :
    ∃ Λ, 0 < Λ ∧ ∀ lam lam' ψ ψ', 0 < lam' → lam' ≤ lam → lam < Λ → AEig b σ M lam ψ →
      AEig b σ M lam' ψ' → σ ψ ψ' = 0 → lam' ≤ Real.exp (-(2 * (Real.pi / s - θ))) * lam := by
  obtain ⟨c₀, hc₀, hJ⟩ := h.Jlow θ hθ hθ'
  have hnn := MinMax.mma_nonneg σ h.pos
  have hvJ : 0 < v * J 0 := mul_pos h.v0 h.J0
  obtain ⟨P, hPdef⟩ : ∃ P, P = 2 * (v * J 0) := ⟨_, rfl⟩
  have hP0 : 0 < P := by rw [hPdef]; linarith
  have hvc : 0 < v * c₀ := mul_pos h.v0 hc₀
  obtain ⟨e, he⟩ : ∃ e, e = min (1 / 2) (v * c₀ / (48 * P)) := ⟨_, rfl⟩
  have he0 : 0 < e := by rw [he]; exact lt_min (by norm_num) (by positivity)
  have he1 : e ≤ 1 / 2 := he ▸ min_le_left _ _
  have he2 : 12 * e * P ≤ v * c₀ / 4 := by
    have h1 : e ≤ v * c₀ / (48 * P) := he ▸ min_le_right _ _
    rw [le_div_iff₀ (by positivity)] at h1
    linarith
  obtain ⟨Λ₁, hΛ₁, h1⟩ := h.close (e ^ 2) (by positivity)
  obtain ⟨Λ₂, hΛ₂, h2⟩ := h.overlap (v * J 0) hvJ
  obtain ⟨Λ₃, hΛ₃, h3⟩ := h.overlap (v * c₀ / 4) (by positivity)
  refine ⟨min Λ₁ (min Λ₂ Λ₃), lt_min hΛ₁ (lt_min hΛ₂ hΛ₃),
    fun lam lam' ψ ψ' hl' hll hl hψ hψ' horth => ?_⟩
  have hl0 : 0 < lam := hl'.trans_le hll
  have hl1 := hl.trans_le (min_le_left _ _)
  have hl2 := hl.trans_le ((min_le_right _ _).trans (min_le_left _ _))
  have hl3 := hl.trans_le ((min_le_right _ _).trans (min_le_right _ _))
  obtain ⟨c, -, hc⟩ := h1 lam ψ hl0 hl1 hψ
  obtain ⟨c', -, hc'⟩ := h1 lam' ψ' hl' (hll.trans_lt hl1) hψ'
  have hsz : ∀ μ, 0 < μ → μ < Λ₂ → μ * σ (m μ) (m μ) ≤ P := by
    intro μ hμ hμ'
    have h4 := h2 μ μ hμ le_rfl hμ'
    rw [div_self hμ.ne', Real.log_one, zero_div] at h4
    linarith [(abs_le.1 h4).2]
  have hpb := pair_bound σ h.symm_s hnn hψ.norm hψ'.norm horth
    (Real.sqrt_le_iff.2 ⟨he0.le, hc⟩) (Real.sqrt_le_iff.2 ⟨he0.le, hc'⟩) he1 hl0 hl' hP0
    (hsz lam hl0 hl2) (hsz lam' hl' (hll.trans_lt hl2))
  obtain ⟨u, hu⟩ : ∃ u, u = Real.log (lam / lam') / 2 := ⟨_, rfl⟩
  have hr1 : 1 ≤ lam / lam' := (one_le_div hl').2 hll
  have hu0 : 0 ≤ u := by rw [hu]; exact div_nonneg (Real.log_nonneg hr1) zero_le_two
  have hexp : √(lam / lam') = Real.exp u := by
    rw [hu, Real.exp_half, Real.exp_log (by positivity)]
  by_contra hcon
  rw [not_le] at hcon
  have huθ : u ≤ Real.pi / s - θ := by
    have h4 : lam / lam' < Real.exp (2 * (Real.pi / s - θ)) := by
      rw [div_lt_iff₀ hl']
      have h5 := mul_lt_mul_of_pos_left hcon (Real.exp_pos (2 * (Real.pi / s - θ)))
      rwa [← mul_assoc, ← Real.exp_add, add_neg_cancel, Real.exp_zero, one_mul] at h5
    have h5 := Real.log_lt_log (by positivity) h4
    rw [Real.log_exp] at h5
    rw [hu]
    linarith
  have h6 := mul_le_mul_of_nonneg_left (hJ u hu0 huθ) h.v0.le
  have h7 := h3 lam lam' hl' hll hl3
  rw [← hu] at h7
  rw [hexp] at hpb
  have h9 := mul_le_mul_of_nonneg_left (le_abs_self (σ (m lam) (m lam'))) hl0.le
  have h11 := mul_le_mul_of_nonneg_left (Real.one_le_exp hu0) hvc.le
  have h12 := mul_le_mul_of_nonneg_right he2 (Real.exp_pos u).le
  have h13 := (abs_le.1 h7).1
  have h14 := mul_pos hvc (Real.exp_pos u)
  linarith

/-- The ratio of consecutive levels is eventually at most `e^{-2(π/s-θ)}`. -/
theorem Dat.upper (h : Dat b σ M s v C₅ J m) {θ : ℝ} (hθ : 0 < θ) (hθ' : θ < Real.pi / s) :
    ∀ᶠ n in atTop, -MinMax.absLevel b σ (n + 1) ≤
      Real.exp (-(2 * (Real.pi / s - θ))) * -MinMax.absLevel b σ n := by
  obtain ⟨Λ, hΛ, hsep⟩ := h.sep hθ hθ'
  obtain ⟨q, hq⟩ : ∃ q, q = Real.exp (-(2 * (Real.pi / s - θ))) := ⟨_, rfl⟩
  have hq0 : 0 < q := hq ▸ Real.exp_pos _
  have hq1 : q < 1 := hq ▸ Real.exp_lt_one_iff.2 (by linarith)
  have hev : ∀ᶠ n in atTop, -Λ < MinMax.absLevel b σ n :=
    h.tend.eventually (eventually_gt_nhds (by linarith))
  filter_upwards [hev] with n hn
  rw [← hq] at hsep ⊢
  obtain ⟨L, hL⟩ : ∃ L, L = -MinMax.absLevel b σ n := ⟨_, rfl⟩
  obtain ⟨L', hL'⟩ : ∃ L', L' = -MinMax.absLevel b σ (n + 1) := ⟨_, rfl⟩
  rw [← hL, ← hL']
  have hL0 : 0 < L := by rw [hL]; linarith [h.neg n]
  have hL0' : 0 < L' := by rw [hL']; linarith [h.neg (n + 1)]
  have hLL : L' ≤ L := by
    have h1 := MinMax.absLevel_mono b σ h.symm_b h.symm_s h.pos h.M0 h.low h.neg (Nat.le_succ n)
    rw [hL, hL']
    exact neg_le_neg h1
  by_contra hcon
  rw [not_le] at hcon
  have hg1 : 0 < (L' - q * L) / 2 := by linarith
  have hg2 : 0 < (1 - q) * L / 2 := by have := mul_pos (sub_pos.2 hq1) hL0; linarith
  obtain ⟨δ, hδ0, hδ1, hδ2, hδ3, hδ4⟩ : ∃ δ, 0 < δ ∧ δ ≤ (L' - q * L) / 2 ∧
      δ ≤ (1 - q) * L / 2 ∧ δ ≤ L' / 2 ∧ δ ≤ ((L' / 2) ^ 10) ^ 2 := by
    refine ⟨min (min ((L' - q * L) / 2) ((1 - q) * L / 2)) (min (L' / 2) (((L' / 2) ^ 10) ^ 2)),
      lt_min (lt_min hg1 hg2) (lt_min (by linarith) (by positivity)),
      (min_le_left _ _).trans (min_le_left _ _), (min_le_left _ _).trans (min_le_right _ _),
      (min_le_right _ _).trans (min_le_left _ _), (min_le_right _ _).trans (min_le_right _ _)⟩
  obtain ⟨ψ, e, h1, h2, h3, h4⟩ := MinMax.exists_approx_eigen b σ h.symm_b h.symm_s h.pos h.M0
    h.low h.neg (n + 1) hδ0
  obtain ⟨i, hi⟩ : ∃ i : Fin (n + 1 + 1), (i : ℕ) = n := ⟨⟨n, by omega⟩, rfl⟩
  obtain ⟨j, hj⟩ : ∃ j : Fin (n + 1 + 1), (j : ℕ) = n + 1 := ⟨⟨n + 1, by omega⟩, rfl⟩
  have hij : i ≠ j := fun hh => by rw [hh, hj] at hi; omega
  have hA : ∀ l : Fin (n + 1 + 1), L' / 2 ≤ -e l → AEig b σ M (-e l) (ψ l) := by
    intro l hl
    refine aeig_of_res (by rw [h1, ite_eq_left rfl]) (by rw [h2, ite_eq_left rfl]) (h4 l) (by linarith)
      hδ0.le (hδ4.trans ?_)
    gcongr
  have h5 := h3 i
  have h6 := h3 j
  rw [hi] at h5
  rw [hj] at h6
  have h7 : L' / 2 ≤ -e i := by linarith [h5.2]
  have h8 : L' / 2 ≤ -e j := by linarith [h6.2]
  rcases le_total (-e j) (-e i) with hle | hle
  · have h9 := hsep (-e i) (-e j) (ψ i) (ψ j) (by linarith) hle (by linarith [h5.1]) (hA i h7)
      (hA j h8) (by rw [h1, ite_eq_right hij])
    have h10 : q * -e i ≤ q * L := mul_le_mul_of_nonneg_left (by linarith [h5.1]) hq0.le
    linarith [h6.2]
  · have h9 := hsep (-e j) (-e i) (ψ j) (ψ i) (by linarith) hle (by linarith [h6.1]) (hA j h8)
      (hA i h7) (by rw [h1, ite_eq_right hij.symm])
    have h10 : q * -e j ≤ q * L := mul_le_mul_of_nonneg_left (by linarith [h6.1]) hq0.le
    linarith [h5.2]

/-! ### The quasi-mode at the next energy -/

/-- For an approximate eigenvector at energy `-lam` there is a quasi-mode at the energy
`-lam * e^{-2π/s}`. -/
theorem Dat.quasimode (h : Dat b σ M s v C₅ J m) :
    ∃ CN, 0 ≤ CN ∧ ∀ e, 0 < e → e ≤ 1 / 8 → ∃ Λ, 0 < Λ ∧ ∀ lam ψ, 0 < lam → lam < Λ →
      AEig b σ M lam ψ → ∃ φ : D,
        (∀ χ, |b φ χ + lam * Real.exp (-(2 * Real.pi / s)) * σ φ χ| ≤
          2 * e * lam * √(σ χ χ) + lam ^ 10 * √(b χ χ + (M + 1) * σ χ χ)) ∧
        1 / 64 ≤ σ φ φ ∧ √(b φ φ + (M + 1) * σ φ φ) ≤ CN := by
  have hnn := MinMax.mma_nonneg σ h.pos
  have hvJ : 0 < v * J 0 := mul_pos h.v0 h.J0
  have hM1 : 0 < M + 1 := by linarith [h.M0]
  -- the energy norm as a bilinear form
  obtain ⟨Nf, hNf⟩ : ∃ Nf : LinearMap.BilinForm ℝ D, Nf = b + (M + 1) • σ := ⟨_, rfl⟩
  have hNa : ∀ x y, b x y + (M + 1) * σ x y = Nf x y := fun x y => by rw [hNf]; simp
  have hNs : ∀ x y, Nf x y = Nf y x := fun x y => by
    rw [← hNa, ← hNa, h.symm_b, h.symm_s]
  have hN0 : ∀ x, 0 ≤ Nf x x := fun x => by
    rw [← hNa]; linarith [h.low x, hnn x]
  obtain ⟨q, hq⟩ : ∃ q, q = Real.exp (-(2 * Real.pi / s)) := ⟨_, rfl⟩
  have hq0 : 0 < q := hq ▸ Real.exp_pos _
  have hq1 : q < 1 := by
    rw [hq, Real.exp_lt_one_iff]
    have := div_pos (mul_pos two_pos Real.pi_pos) h.s0
    linarith
  obtain ⟨C₄, Λ₄, hC₄, hΛ₄, hform⟩ := h.form
  obtain ⟨C₆, Λ₆, hC₆, hΛ₆, hquasi⟩ := h.quasi
  simp only [hNa] at hform ⊢
  rw [← hq] at hquasi ⊢
  refine ⟨√(M + 1) + C₅ * (√C₄ + √(C₄ / q)), by have := h.C₅0; positivity, fun e he0 he1 => ?_⟩
  obtain ⟨Λ₁, hΛ₁, h1⟩ := h.close (e ^ 2) (by positivity)
  obtain ⟨Λ₂, hΛ₂, h2⟩ := h.overlap (v * J 0 / 2) (by positivity)
  obtain ⟨A, hA⟩ : ∃ A, A = C₅ * C₆ := ⟨_, rfl⟩
  have hA0 : 0 < A := by rw [hA]; exact mul_pos h.C₅0 hC₆
  refine ⟨min (min Λ₄ Λ₆) (min (min Λ₁ Λ₂) ((e / A) ^ 4)),
    lt_min (lt_min hΛ₄ hΛ₆) (lt_min (lt_min hΛ₁ hΛ₂) (by positivity)),
    fun lam ψ hl0 hl hψ => ?_⟩
  have hl4 := hl.trans_le ((min_le_left _ _).trans (min_le_left _ _))
  have hl6 := hl.trans_le ((min_le_left _ _).trans (min_le_right _ _))
  have hl1 := hl.trans_le ((min_le_right _ _).trans ((min_le_left _ _).trans (min_le_left _ _)))
  have hl2 := hl.trans_le ((min_le_right _ _).trans ((min_le_left _ _).trans (min_le_right _ _)))
  have hlA := hl.trans_le ((min_le_right _ _).trans (min_le_right _ _))
  obtain ⟨c, hc1, hc2⟩ := h1 lam ψ hl0 hl1 hψ
  obtain ⟨lam', hlam'⟩ : ∃ lam', lam' = lam * q := ⟨_, rfl⟩
  have hl0' : 0 < lam' := by rw [hlam']; positivity
  have hll : lam' < lam := by
    rw [hlam']
    have := mul_lt_mul_of_pos_left hq1 hl0
    linarith
  rw [← hlam']
  -- sizes of the model vectors
  have hsz : ∀ μ, 0 < μ → μ < Λ₂ → v * J 0 / 2 ≤ μ * σ (m μ) (m μ) ∧
      μ * σ (m μ) (m μ) ≤ 2 * (v * J 0) := by
    intro μ hμ hμ'
    have h4 := h2 μ μ hμ le_rfl hμ'
    rw [div_self hμ.ne', Real.log_one, zero_div] at h4
    have h5 := abs_le.1 h4
    constructor <;> linarith [h5.1, h5.2]
  obtain ⟨r, hr⟩ : ∃ r, r = ψ - c • m lam := ⟨_, rfl⟩
  have hre : √(σ r r) ≤ e := by rw [hr]; exact Real.sqrt_le_iff.2 ⟨he0.le, hc2⟩
  refine ⟨c • m lam' - r, fun χ => ?_, ?_, ?_⟩
  · -- the equation
    have h3 := hquasi lam lam' hl0 hl6 hlam' χ
    have h4 := hψ.res χ
    rw [hNa] at h4
    have h5 := abs_le_sqrt_mul σ h.symm_s hnn r χ
    obtain ⟨Q, hQ⟩ : ∃ Q, Q = (b (m lam) χ + b (m lam') χ)
        + lam' * (σ (m lam) χ + σ (m lam') χ) - (lam' - lam) * σ (m lam) χ := ⟨_, rfl⟩
    rw [← hQ] at h3
    have h6 : b (c • m lam' - r) χ + lam' * σ (c • m lam' - r) χ =
        -(b ψ χ + lam * σ ψ χ) + (lam - lam') * σ r χ + c * Q := by
      rw [hQ, hr]
      simp only [map_sub, LinearMap.sub_apply, map_smul, LinearMap.smul_apply, smul_eq_mul]
      ring
    have h7 : |(lam - lam') * σ r χ| ≤ e * lam * √(σ χ χ) := by
      rw [abs_mul, abs_of_pos (sub_pos.2 hll)]
      calc (lam - lam') * |σ r χ| ≤ lam * (e * √(σ χ χ)) :=
            mul_le_mul (by linarith) (h5.trans (by gcongr)) (abs_nonneg _) hl0.le
        _ = _ := by ring
    have h8 : |c * Q| ≤ e * lam * √(σ χ χ) := by
      have h9 : A * lam ^ (1 / 4 : ℝ) ≤ e := by
        have h10 : lam ^ (1 / 4 : ℝ) ≤ ((e / A) ^ 4) ^ (1 / 4 : ℝ) :=
          Real.rpow_le_rpow hl0.le hlA.le (by norm_num)
        have h11 : ((e / A) ^ 4) ^ (1 / 4 : ℝ) = e / A := by
          rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
          norm_num
        rw [h11, le_div_iff₀ hA0] at h10
        linarith
      have h12 : √lam * lam ^ (3 / 4 : ℝ) = lam * lam ^ (1 / 4 : ℝ) := by
        rw [Real.sqrt_eq_rpow, ← Real.rpow_add hl0]
        conv_rhs => rw [← Real.rpow_one_add' hl0.le (by norm_num)]
        norm_num
      rw [abs_mul]
      calc |c| * |Q| ≤ (C₅ * √lam) * (C₆ * lam ^ (3 / 4 : ℝ) * √(σ χ χ)) :=
            mul_le_mul hc1 h3 (abs_nonneg _) (by have := h.C₅0; positivity)
        _ = A * (√lam * lam ^ (3 / 4 : ℝ)) * √(σ χ χ) := by rw [hA]; ring
        _ = (A * lam ^ (1 / 4 : ℝ)) * lam * √(σ χ χ) := by rw [h12]; ring
        _ ≤ e * lam * √(σ χ χ) := by gcongr
    rw [h6]
    rw [abs_le] at h4 h7 h8 ⊢
    constructor <;> linarith [h4.1, h4.2, h7.1, h7.2, h8.1, h8.2]
  · -- lower bound for the norm
    have h3 := coeff_sq_ge σ h.symm_s hnn hψ.norm (hr ▸ hre) (by linarith) hl0 (hsz lam hl0 hl2).2
    have h4 := (hsz lam' hl0' (hll.trans hl2)).1
    have h5 : 1 / 4 ≤ |c| * √(σ (m lam') (m lam')) := by
      rw [← Real.sqrt_sq_eq_abs, ← Real.sqrt_mul (sq_nonneg c)]
      refine Real.le_sqrt_of_sq_le ?_
      have h6 : lam' * (v * J 0 / 2) ≤ (4 * (2 * (v * J 0)) * c ^ 2) *
          (lam' * σ (m lam') (m lam')) :=
        mul_le_mul (hll.le.trans h3) h4 (by positivity) (by positivity)
      have h7 : lam' * (v * J 0) * (1 / 16) ≤ lam' * (v * J 0) *
          (c ^ 2 * σ (m lam') (m lam')) := by linarith
      have h8 := le_of_mul_le_mul_left h7 (by positivity)
      linarith
    have h6 := sqrt_add_le σ h.symm_s hnn (c • m lam' - r) r
    rw [sub_add_cancel, sqrt_smul] at h6
    have h7 : 1 / 8 ≤ √(σ (c • m lam' - r) (c • m lam' - r)) := by linarith
    rw [Real.le_sqrt' (by norm_num)] at h7
    linarith
  · -- upper bound for the energy norm
    have h3 : c • m lam' - r = c • m lam + c • m lam' - ψ := by rw [hr]; abel
    have h4 := MinMax.mma_sqrt_sub_le Nf hNs hN0 (c • m lam + c • m lam') ψ
    have h5 := sqrt_add_le Nf hNs hN0 (c • m lam) (c • m lam')
    rw [sqrt_smul, sqrt_smul] at h5
    have h6 : √(Nf ψ ψ) ≤ √(M + 1) := by
      refine Real.sqrt_le_sqrt ?_
      rw [← hNa, hψ.self, hψ.norm]
      linarith
    have h7 : |c| * √(Nf (m lam) (m lam)) ≤ C₅ * √C₄ := by
      calc |c| * √(Nf (m lam) (m lam)) ≤ (C₅ * √lam) * √(C₄ / lam) :=
            mul_le_mul hc1 (Real.sqrt_le_sqrt (hform lam hl0 hl4)) (Real.sqrt_nonneg _)
              (by have := h.C₅0; positivity)
        _ = C₅ * √C₄ := by
            rw [mul_assoc, ← Real.sqrt_mul hl0.le, mul_div_cancel₀ _ hl0.ne']
    have h8 : |c| * √(Nf (m lam') (m lam')) ≤ C₅ * √(C₄ / q) := by
      calc |c| * √(Nf (m lam') (m lam')) ≤ (C₅ * √lam) * √(C₄ / lam') :=
            mul_le_mul hc1 (Real.sqrt_le_sqrt (hform lam' hl0' (hll.trans hl4)))
              (Real.sqrt_nonneg _) (by have := h.C₅0; positivity)
        _ = C₅ * √(C₄ / q) := by
            rw [mul_assoc, ← Real.sqrt_mul hl0.le, hlam']
            congr 2
            field_simp
    rw [h3]
    linarith

/-- The ratio of consecutive levels is eventually at least `e^{-2π/s} - ε`. -/
theorem Dat.lower (h : Dat b σ M s v C₅ J m) {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ n in atTop, (Real.exp (-(2 * Real.pi / s)) - ε) * -MinMax.absLevel b σ n ≤
      -MinMax.absLevel b σ (n + 1) := by
  obtain ⟨CN, hCN, hqm⟩ := h.quasimode
  obtain ⟨q, hq⟩ : ∃ q, q = Real.exp (-(2 * Real.pi / s)) := ⟨_, rfl⟩
  have hq0 : 0 < q := hq ▸ Real.exp_pos _
  have hq1 : q < 1 := by
    rw [hq, Real.exp_lt_one_iff]
    have := div_pos (mul_pos two_pos Real.pi_pos) h.s0
    linarith
  rw [← hq] at hqm ⊢
  obtain ⟨g, hg⟩ : ∃ g, g = (1 - q) / 2 := ⟨_, rfl⟩
  have hg0 : 0 < g := by rw [hg]; linarith
  obtain ⟨R, hR⟩ : ∃ R, R = √(M + 1) := ⟨_, rfl⟩
  have hR0 : 0 ≤ R := by rw [hR]; positivity
  obtain ⟨e, he⟩ : ∃ e, e = min (1 / 8) (min (g / 64) (ε / 361)) := ⟨_, rfl⟩
  have he0 : 0 < e := by
    rw [he]; exact lt_min (by norm_num) (lt_min (by positivity) (by positivity))
  have he1 : e ≤ 1 / 8 := he ▸ min_le_left _ _
  have he2 : e ≤ g / 64 := he ▸ (min_le_right _ _).trans (min_le_left _ _)
  have he3 : e ≤ ε / 361 := he ▸ (min_le_right _ _).trans (min_le_right _ _)
  obtain ⟨Λ, hΛ, hφ⟩ := hqm e he0 he1
  have hRC : 0 < R + CN + 1 := by positivity
  have hpos : 0 < min (min Λ 1) (e / (R + CN + 1)) :=
    lt_min (lt_min hΛ one_pos) (by positivity)
  filter_upwards [h.tend.eventually (eventually_gt_nhds (neg_lt_zero.2 hpos))] with n hn
  obtain ⟨L, hL⟩ : ∃ L, L = -MinMax.absLevel b σ n := ⟨_, rfl⟩
  rw [← hL]
  have hL0 : 0 < L := by rw [hL]; linarith [h.neg n]
  have hLm : L < min (min Λ 1) (e / (R + CN + 1)) := by rw [hL]; linarith
  have hL1 : L < Λ := hLm.trans_le ((min_le_left _ _).trans (min_le_left _ _))
  have hL2 : L < 1 := hLm.trans_le ((min_le_left _ _).trans (min_le_right _ _))
  have hL3 : (R + CN) * L ≤ e := by
    have h1 := hLm.trans_le (min_le_right _ _)
    rw [lt_div_iff₀ hRC] at h1
    linarith
  have hn0 : (0 : ℝ) < n + 1 := by positivity
  -- the accuracy of the approximate eigenvectors
  obtain ⟨δ, hδ0, hδ1, hδ3, hδ4⟩ : ∃ δ, 0 < δ ∧ δ ≤ e * L ∧ δ ≤ ((L / 2) ^ 10) ^ 2 ∧
      δ ≤ L ^ 4 / (n + 1) :=
    ⟨min (e * L) (min (((L / 2) ^ 10) ^ 2) (L ^ 4 / (n + 1))),
      lt_min (by positivity) (lt_min (by positivity) (by positivity)),
      min_le_left _ _, (min_le_right _ _).trans (min_le_left _ _),
      (min_le_right _ _).trans (min_le_right _ _)⟩
  have heL : e * L ≤ 1 / 8 * L := mul_le_mul_of_nonneg_right he1 hL0.le
  have hegL : e * L ≤ g / 64 * L := mul_le_mul_of_nonneg_right he2 hL0.le
  have hgL : 0 < g * L := mul_pos hg0 hL0
  have heL0 : 0 < e * L := mul_pos he0 hL0
  obtain ⟨ψ, E, h1, h2, h3, h4⟩ := MinMax.exists_approx_eigen b σ h.symm_b h.symm_s h.pos h.M0
    h.low h.neg n hδ0
  have h5 := h3 (Fin.last n)
  rw [Fin.val_last] at h5
  obtain ⟨lam, hlam⟩ : ∃ lam, lam = -E (Fin.last n) := ⟨_, rfl⟩
  have hl1 : L - δ ≤ lam := by rw [hlam]; linarith [h5.2]
  have hl2 : lam ≤ L := by rw [hlam]; linarith [h5.1]
  have hl3 : L / 2 ≤ lam := by linarith
  have hl0 : 0 < lam := by linarith
  have hae : AEig b σ M lam (ψ (Fin.last n)) := by
    rw [hlam]
    refine aeig_of_res (by rw [h1, ite_eq_left rfl]) (by rw [h2, ite_eq_left rfl]) (h4 _)
      (by linarith) hδ0.le (hδ3.trans ?_)
    rw [← hlam]
    gcongr
  obtain ⟨φ, hφ1, hφ2, hφ3⟩ := hφ lam _ hl0 (by linarith) hae
  have hEi : ∀ i, E i ≤ -(L - δ) := fun i => by
    have h6 := MinMax.absLevel_mono b σ h.symm_b h.symm_s h.pos h.M0 h.low h.neg
      (Nat.lt_succ_iff.1 i.2)
    linarith [(h3 i).2]
  have hl10 : lam ^ 10 ≤ L * L := by
    calc lam ^ 10 ≤ L ^ 10 := by gcongr
      _ = L * L * L ^ 8 := by ring
      _ ≤ L * L * 1 := by
          gcongr
          exact pow_le_one₀ hL0.le hL2.le
      _ = _ := mul_one _
  -- the error terms
  obtain ⟨K, hK⟩ : ∃ K, K = 2 * e * lam + lam ^ 10 * √(M + 1)
      + √((n + 1) * δ * (b φ φ + (M + 1) * σ φ φ)) := ⟨_, rfl⟩
  have hK0 : 0 ≤ K := by rw [hK]; positivity
  have hsq : √((n + 1) * δ * (b φ φ + (M + 1) * σ φ φ)) ≤ L * L * CN := by
    rw [Real.sqrt_mul (by positivity)]
    refine mul_le_mul (Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩) hφ3 (Real.sqrt_nonneg _)
      (by positivity)
    rw [le_div_iff₀ hn0] at hδ4
    linarith
  have hLRC : L * ((R + CN) * L) ≤ L * e := mul_le_mul_of_nonneg_left hL3 hL0.le
  have hLR0 : 0 ≤ L * L * R := by positivity
  have hLC0 : 0 ≤ L * L * CN := by positivity
  have helam : e * lam ≤ e * L := mul_le_mul_of_nonneg_left hl2 he0.le
  have hKle : K ≤ 3 * (e * L) := by
    have h6 : lam ^ 10 * R ≤ L * L * R := mul_le_mul_of_nonneg_right hl10 hR0
    rw [hK, ← hR]
    linarith
  obtain ⟨G, hG⟩ : ∃ G, G = L - δ - lam * q := ⟨_, rfl⟩
  have hlq : lam * q ≤ L * q := mul_le_mul_of_nonneg_right hl2 hq0.le
  have hGge : g * L ≤ G := by
    have h6 : g * L * 2 = L - L * q := by rw [hg]; ring
    rw [hG]
    linarith
  have hG0 : 0 < G := hgL.trans_le hGge
  have hKG : K ≤ 3 / 64 * G := by linarith
  obtain ⟨S, hS⟩ : ∃ S, S = σ φ φ := ⟨_, rfl⟩
  rw [← hS] at hφ2
  have hS0 : 0 < S := by linarith
  have hsmall : K ^ 2 / G ^ 2 ≤ S / 2 := by
    rw [div_le_iff₀ (by positivity)]
    have h6 : K ^ 2 ≤ (3 / 64 * G) ^ 2 := pow_le_pow_left₀ hK0 hKG 2
    have h7 : 1 / 64 / 2 * G ^ 2 ≤ S / 2 * G ^ 2 := by gcongr
    have h8 : 0 < G ^ 2 := by positivity
    linarith
  have key := MinMax.absLevel_le_of_quasimode b σ h.symm_b h.symm_s h.pos h.M0 h.low ψ E h1 h2
    (δ := δ) (lam := L - δ) (lam' := lam * q) (ε := 2 * e * lam) (ε' := lam ^ 10) hδ0.le
    (by positivity) (by linarith) (by positivity) (by positivity) hEi h4 φ hφ1
    (by rw [← hK, ← hG, ← hS]; exact hsmall) (by rw [← hS]; exact hS0)
  rw [← hK, ← hG, ← hS] at key
  -- the three contributions
  have t1 : 2 * e * lam * √S ≤ 16 * (e * L) * S := by
    have h6 : 1 / 8 ≤ √S := Real.le_sqrt_of_sq_le (by linarith)
    have h7 : √S * √S = S := Real.mul_self_sqrt hS0.le
    have h8 : √S * (1 / 8) ≤ √S * √S := mul_le_mul_of_nonneg_left h6 (Real.sqrt_nonneg _)
    have h9 : √S ≤ 8 * S := by linarith
    calc 2 * e * lam * √S = 2 * (e * lam) * √S := by ring
      _ ≤ 2 * (e * L) * (8 * S) := by gcongr
      _ = _ := by ring
  have hSe : e * L * (1 / 64) ≤ e * L * S := mul_le_mul_of_nonneg_left hφ2 heL0.le
  have t2 : 2 * lam ^ 10 * √(b φ φ + (M + 1) * S) ≤ 128 * (e * L) * S := by
    have h6 : lam ^ 10 * √(b φ φ + (M + 1) * S) ≤ L * L * CN :=
      mul_le_mul hl10 (hS ▸ hφ3) (Real.sqrt_nonneg _) (by positivity)
    linarith
  have t3 : 4 * K ^ 2 / G ≤ 36 * (e * L) * S := by
    rw [div_le_iff₀ hG0]
    have h6 : K * K ≤ 3 * (e * L) * (3 / 64 * G) := mul_le_mul hKle hKG hK0 (by positivity)
    have h7 : e * L * (1 / 64) * G ≤ e * L * S * G := mul_le_mul_of_nonneg_right hSe hG0.le
    linarith
  have t4 : 2 / S * (2 * e * lam * √S + 2 * lam ^ 10 * √(b φ φ + (M + 1) * S)
      + 4 * K ^ 2 / G) ≤ 360 * (e * L) := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hS0]
    linarith
  have t5 : (L - δ) * q ≤ lam * q := mul_le_mul_of_nonneg_right hl1 hq0.le
  have t6 : δ * q ≤ δ * 1 := mul_le_mul_of_nonneg_left hq1.le hδ0.le
  have t7 : e * L ≤ ε / 361 * L := mul_le_mul_of_nonneg_right he3 hL0.le
  linarith

/-- The geometric law in the abstract setting. -/
theorem Dat.ratio (h : Dat b σ M s v C₅ J m) :
    Tendsto (fun n => MinMax.absLevel b σ (n + 1) / MinMax.absLevel b σ n) atTop
      (𝓝 (Real.exp (-(2 * Real.pi / s)))) := by
  rw [tendsto_order]
  constructor
  · intro a ha
    obtain ⟨ε, hε⟩ : ∃ ε, ε = (Real.exp (-(2 * Real.pi / s)) - a) / 2 := ⟨_, rfl⟩
    have hε0 : 0 < ε := by rw [hε]; linarith
    filter_upwards [h.lower hε0] with n hn
    have hL := h.neg n
    rw [lt_div_iff_of_neg hL]
    have h1 : 0 < ε * -MinMax.absLevel b σ n := mul_pos hε0 (by linarith)
    have h2 : Real.exp (-(2 * Real.pi / s)) = a + 2 * ε := by rw [hε]; ring
    rw [h2] at hn
    linarith
  · intro a ha
    have hps : 0 < Real.pi / s := div_pos Real.pi_pos h.s0
    have ht : Tendsto (fun θ => Real.exp (-(2 * (Real.pi / s - θ)))) (𝓝[>] 0)
        (𝓝 (Real.exp (-(2 * Real.pi / s)))) := by
      have h1 : ContinuousAt (fun θ => Real.exp (-(2 * (Real.pi / s - θ)))) 0 := by fun_prop
      have h2 := h1.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
      have h3 : -(2 * (Real.pi / s - 0)) = -(2 * Real.pi / s) := by ring
      rwa [h3] at h2
    have e1 : ∀ᶠ θ in 𝓝[>] (0 : ℝ), Real.exp (-(2 * (Real.pi / s - θ))) < a :=
      ht.eventually (eventually_lt_nhds ha)
    have e2 : ∀ᶠ θ in 𝓝[>] (0 : ℝ), 0 < θ := eventually_mem_nhdsWithin
    have e3 : ∀ᶠ θ in 𝓝[>] (0 : ℝ), θ < Real.pi / s :=
      nhdsWithin_le_nhds (eventually_lt_nhds hps)
    obtain ⟨θ, h1, h2, h3⟩ := (e1.and (e2.and e3)).exists
    filter_upwards [h.upper h2 h3] with n hn
    have hL := h.neg n
    rw [div_lt_iff_of_neg hL]
    have h4 := mul_lt_mul_of_pos_right h1 (neg_pos.2 hL)
    linarith

end Abstract

/-! ### Symmetry of the two forms -/

theorem en6_symm (V : Space → ℝ) (ψ χ : E6 → ℝ) : en6 V ψ χ = en6 V χ ψ := by
  unfold en6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only
  rw [real_inner_comm]
  ring

theorem ip6_symm (ψ χ : E6 → ℝ) : ip6 ψ χ = ip6 χ ψ := by
  unfold ip6
  refine integral_congr_ae (Eventually.of_forall fun z => ?_)
  simp only
  ring

end Final

/-! ### The levels of the Schrödinger form -/

theorem lev6_ratio {V : Space → ℝ} (hV : IsCritical V) {s : ℝ} (hs : 0 < s) (g : Geom V s) :
    Tendsto (fun n => lev6 V (n + 1) / lev6 V n) atTop (𝓝 (Real.exp (-(2 * Real.pi / s)))) := by
  have hVc : Continuous V := hV.smooth.continuous
  obtain ⟨M, hM0, hM⟩ : ∃ M : ℝ, 0 ≤ M ∧ ∀ x, -M ≤ 3 * V x := by
    obtain ⟨C, hC⟩ := hV.compact.exists_bound_of_continuous hVc
    refine ⟨3 * |C|, by positivity, fun x => ?_⟩
    have h1 := hC x
    rw [Real.norm_eq_abs] at h1
    linarith [neg_le_of_abs_le h1, le_abs_self C]
  obtain ⟨k, hk⟩ := exists_isRadialSol hs
  obtain ⟨T, C₅, hT, hC₅, hclose⟩ := eig_close hV hM hM0 hs g hk
  have hlev : lev6 V = MinMax.absLevel (bF hVc) sF := funext (lev6_eq_absLevel hVc)
  have hneg := lev6_neg hV hs g
  have hdat : Final.Dat (bF hVc) sF M s g.v C₅ (Final.ovl k)
      (fun lam => (⟨model g k T lam, model_mem g hk hT lam⟩ : D6)) :=
    { symm_b := fun x y => by
        rw [bF_apply, bF_apply]
        exact Final.en6_symm _ _ _
      symm_s := fun x y => by
        rw [sF_apply, sF_apply]
        exact Final.ip6_symm _ _
      pos := fun x hx => by
        rw [sF_apply]
        exact ip6_self_pos x.2 fun h => hx (Subtype.ext h)
      M0 := hM0
      low := fun x => by
        rw [bF_apply, sF_apply]
        have h1 := en6_lower hVc hM x.2
        have h2 : 0 ≤ ∫ z, ‖∇ (x : E6 → ℝ) z‖ ^ 2 := integral_nonneg fun z => sq_nonneg _
        linarith
      neg := fun n => by
        rw [← hlev]
        exact hneg n
      tend := by
        rw [← hlev]
        exact lev6_tendsto hV g hneg
      s0 := hs
      v0 := g.v_pos
      C₅0 := hC₅
      J0 := Final.ovl_zero_pos hk
      Jlow := fun θ h1 h2 => Final.ovl_lower hs hk h1 h2
      close := by
        intro η hη
        obtain ⟨Λ, hΛ, h1⟩ := hclose η hη
        refine ⟨Λ, hΛ, fun lam ψ hl0 hl hψ => ?_⟩
        obtain ⟨c, hc, h2⟩ := h1 lam ψ hl0 hl
          { mem := ψ.2
            norm := by have h3 := hψ.norm; rwa [sF_apply] at h3
            self := by have h3 := hψ.self; rwa [bF_apply] at h3
            res := fun χ hχ => by
              have h3 := hψ.res ⟨χ, hχ⟩
              rwa [bF_apply, sF_apply, bF_apply, sF_apply] at h3 }
        refine ⟨c, hc, le_trans (le_of_eq ?_) h2⟩
        rw [sF_apply]
        unfold ip6
        refine integral_congr_ae (Eventually.of_forall fun z => ?_)
        simp only [Submodule.coe_sub, Submodule.coe_smul, Pi.sub_apply, Pi.smul_apply,
          smul_eq_mul]
        ring
      overlap := by
        intro η hη
        obtain ⟨Λ, hΛ, h1⟩ := model_overlap g hk hT hη
        exact ⟨Λ, hΛ, fun lam lam' h2 h3 h4 => h1 lam lam' h2 h3 h4⟩
      form := by
        obtain ⟨C₄, Λ, hC₄, hΛ, h1⟩ := model_form hV g hk hT hM0
        exact ⟨C₄, Λ, hC₄, hΛ, fun lam h2 h3 => h1 lam h2 h3⟩
      quasi := by
        obtain ⟨C₄, Λ, hC₄, hΛ, h1⟩ := model_quasi hV hs g hk hT
        exact ⟨C₄, Λ, hC₄, hΛ, fun lam lam' h2 h3 h4 χ => h1 lam lam' h2 h3 h4 χ χ.2⟩ }
  rw [hlev]
  exact hdat.ratio

end Efimov

end


theorem efimov_law : Efimov.GeometricLawForAll := by
  intro V hV
  obtain ⟨s, hs⟩ := Efimov.exponent_exists
  obtain ⟨g⟩ := Efimov.exists_geom hV hs
  have e : Efimov.bosonLevel V = Efimov.lev6 V := funext (Efimov.bosonLevel_eq_lev6 V)
  refine ⟨fun n => ?_, s, hs, ?_⟩
  · rw [e]; exact Efimov.lev6_neg hV hs.1 g n
  · rw [e]; exact Efimov.lev6_ratio hV hs.1 g
