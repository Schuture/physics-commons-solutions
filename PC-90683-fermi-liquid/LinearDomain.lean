import FermiLiquid
import Mathlib

/-! ### Part Defs -/

/-!
Common definitions for the proof of the linear domain.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- A finite family of operators satisfying the canonical anticommutation relations. -/
structure IsCAR {κ : Type} [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] (c : κ → H →L[ℂ] H) : Prop where
  anti : ∀ k l, c k * c l + c l * c k = 0
  car : ∀ k l, c k * star (c l) + star (c l) * c k = if k = l then 1 else 0

/-- A linear combination of the members of a family. -/
def fld {κ : Type} [Fintype κ] {A : Type} [AddCommMonoid A] [Module ℂ A]
    (c : κ → A) (a : κ → ℂ) : A := ∑ k, a k • c k

/-- The quantitative hypotheses on the covariance `C`, the weights and the field coefficients. -/
structure ChainHyp {X κ : Type} [Fintype X] [Fintype κ] (B T : ℝ) (m : ℕ)
    (ε : X → ℝ) (C : X → X → ℂ) (w : X → X → ℝ) (U V : ℕ → X → κ → ℂ) : Prop where
  eps_nonneg : ∀ x, 0 ≤ ε x
  U_norm : ∀ j x, ∑ k, ‖U j x k‖ ^ 2 ≤ B
  V_norm : ∀ j x, ∑ k, ‖V j x k‖ ^ 2 ≤ B
  U_op : ∀ j (f : κ → ℂ), ∑ z, ε z * ‖∑ k, U j z k * f k‖ ^ 2 ≤ B / T * ∑ k, ‖f k‖ ^ 2
  V_op : ∀ j (f : κ → ℂ), ∑ z, ε z * ‖∑ k, V j z k * f k‖ ^ 2 ≤ B / T * ∑ k, ‖f k‖ ^ 2
  C_op : ∀ f : X → ℂ, ∑ x, ε x * ‖∑ z, (ε z : ℂ) * C x z * f z‖ ^ 2 ≤
    (B / T) ^ 2 * ∑ z, ε z * ‖f z‖ ^ 2
  C_row : ∀ x, ∑ z, ε z * ‖C x z‖ ^ 2 ≤ B / √T
  w_pos : ∀ x z, 0 < w x z
  w_op : ∀ x₀, ∀ f : X → ℂ, ∑ x, ε x * w x₀ x ^ 2 * ‖∑ z, (ε z : ℂ) * C x z * f z‖ ^ 2 ≤
    (B / T) ^ 2 * ∑ z, ε z * w x₀ z ^ 2 * ‖f z‖ ^ 2
  w_row : ∀ x₀, ∑ z, ε z * ‖C x₀ z‖ ^ 2 / w x₀ z ^ 2 ≤ B / T ^ m
  w_sum : ∀ x₀, ∑ z, ε z * w x₀ z ^ 2 ≤ B / T ^ m

/-- The heat-bath chain with vertex weights `s z`:
`Y (j+1) = ψ (j+1) - ∑ z, s z C(·,z) Y j(z) ψ̄ j(z) Y (j+1)(z)`, with `ψ j x = fld c (U j x)` and
`ψ̄ j x = fld c (V j x)`. All `Y j x` are odd: they anticommute with the `c k`. -/
structure IsChain {X κ : Type} [Fintype X] [Fintype κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] (c : κ → H →L[ℂ] H) (C : X → X → ℂ) (s : X → ℂ)
    (U V : ℕ → X → κ → ℂ) (Y : ℕ → X → H →L[ℂ] H) : Prop where
  step : ∀ j x, Y (j + 1) x = fld c (U (j + 1) x) -
    ∑ z, (s z * C x z) • (Y j z * fld c (V j z) * Y (j + 1) z)
  anti : ∀ j x k, Y j x * c k + c k * Y j x = 0

/-- The finite model: the unnormalized correlation function as a series of determinants. -/
def Udet {X : Type} [Fintype X] (C : X → X → ℂ) (s : X → ℂ) {a b : ℕ}
    (P : Fin a → X × X) (Q : Fin b → X × X) : ℂ :=
  ∑' n : ℕ, (1 / (n ! : ℂ)) * ∑ z : Fin n → X, (∏ i, s (z i)) *
    (Matrix.det (Matrix.of fun i j =>
      C (Sum.elim (fun i => (P i).1) z i) (Sum.elim (fun i => (P i).2) z j)) *
    Matrix.det (Matrix.of fun i j =>
      C (Sum.elim (fun i => (Q i).1) z i) (Sum.elim (fun i => (Q i).2) z j)))

/-- The ordered product `∏ i, Y (P i).1 * ψ̄ (P i).2`. -/
def pairProd {X κ : Type} [Fintype κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] (c : κ → H →L[ℂ] H) (V : X → κ → ℂ) (Y : X → H →L[ℂ] H)
    {a : ℕ} (P : Fin a → X × X) : H →L[ℂ] H :=
  (List.ofFn fun i => Y (P i).1 * fld c (V (P i).2)).prod

/-- The spatial weight. -/
def wt (T : ℝ) (z : FermiLiquid.Point) : ℝ := 1 / (1 + T ^ 2 * ‖z.2‖ ^ 2)

/-- The strip `[0, 1/T) × ℝ³`. -/
def strip (T : ℝ) : Set FermiLiquid.Point := Set.Ico 0 (1 / T) ×ˢ Set.univ

/-- All facts about the free propagator which enter the proof. -/
structure ContHyp (B T : ℝ) (m : ℕ) {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] (u v : FermiLiquid.Point → h) : Prop where
  cont_u : Continuous u
  cont_v : Continuous v
  inner_eq : ∀ x y, ⟪v y, u x⟫ = FermiLiquid.propagator T (x - y)
  norm_u : ∀ x, ‖u x‖ ^ 2 ≤ B
  norm_v : ∀ x, ‖v x‖ ^ 2 ≤ B
  op_u : ∀ (L : ℝ) (F : FermiLiquid.Point → ℂ), Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
    ‖∫ z in FermiLiquid.box T L, F z • u z‖ ^ 2 ≤
      B / T * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2
  op_v : ∀ (L : ℝ) (F : FermiLiquid.Point → ℂ), Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
    ‖∫ z in FermiLiquid.box T L, F z • v z‖ ^ 2 ≤
      B / T * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2
  op_w : ∀ (L : ℝ) (ζ : FermiLiquid.Point) (F : FermiLiquid.Point → ℂ), Measurable F →
    (∃ K, ∀ z, ‖F z‖ ≤ K) →
    ∫ x in FermiLiquid.box T L, wt T (x - ζ) ^ 2 *
        ‖∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ^ 2 ≤
      (B / T) ^ 2 * ∫ z in FermiLiquid.box T L, wt T (z - ζ) ^ 2 * ‖F z‖ ^ 2
  row : ∀ (L : ℝ) (x : FermiLiquid.Point),
    ∫ z in FermiLiquid.box T L, ‖FermiLiquid.propagator T (x - z)‖ ^ 2 ≤ B / √T
  row_w : ∀ (L : ℝ) (x : FermiLiquid.Point),
    ∫ z in FermiLiquid.box T L, ‖FermiLiquid.propagator T (x - z)‖ ^ 2 / wt T (z - x) ^ 2 ≤
      B / T ^ m
  wt_int : ∀ ζ : FermiLiquid.Point, IntegrableOn (fun z => wt T (z - ζ) ^ 2) (strip T)
  wt_sum : ∀ ζ : FermiLiquid.Point, ∫ z in strip T, wt T (z - ζ) ^ 2 ≤ B / T ^ m

end

end FLP

/-! ### Part DefsC -/

/-! The momentum-space measure. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- Momentum space: Matsubara index and spatial momentum. -/
abbrev Mom := ℤ × FermiLiquid.Space

/-- The measure `T ∑ₙ ∫ d³k / (2π)³`. -/
def muT (T : ℝ) : Measure Mom :=
  ENNReal.ofReal (T / (2 * Real.pi) ^ 3) • ((Measure.count : Measure ℤ).prod volume)

/-- The position-space kernel of a multiplier. -/
def ker (T : ℝ) (m : Mom → ℂ) (z : FermiLiquid.Point) : ℂ :=
  FermiLiquid.fromMomentum T (fun n k => m (n, k)) z

/-- The free propagator as a multiplier. -/
def mC (T : ℝ) (p : Mom) : ℂ := FermiLiquid.freeHat T p.1 p.2

end

end FLP

/-! ### Part Prop1 -/

/-!
The multiplier package. A multiplier `m` on momentum space (Matsubara index and spatial momentum)
defines the position-space kernel `ker T m`. This file proves that the synthesis operator
`G ↦ ∫ G(p) wave(p, z) dμ(p)` is isometric from `L²` of momentum space to `L²` of the strip,
factorizes the kernel through `L²` of momentum space and derives the operator bounds on the box.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-! ### Plancherel in space and orthogonality in imaginary time -/

/-- The square of the `L²` seminorm as a Lebesgue integral. -/
theorem pk_eLpNorm_sq {α E : Type*} [MeasurableSpace α] [NormedAddCommGroup E] {μ : Measure α}
    {f : α → E} (hf : AEStronglyMeasurable f μ) :
    eLpNorm f 2 μ ^ 2 = ∫⁻ x, ‖f x‖ₑ ^ 2 ∂μ := by
  have h := eLpNorm_nnreal_pow_eq_lintegral (μ := μ) (f := f) (p := 2) (by norm_num) hf
  simpa using h

open FourierTransform SchwartzMap in
/-- On `L¹ ∩ L²` the Fourier integral agrees with the `L²` Fourier transform. -/
theorem pk_fourier_ae {f : FermiLiquid.Space → ℂ} (hf : Integrable f) (hf2 : MemLp f 2 volume) :
    ∀ᵐ x, (𝓕 f : FermiLiquid.Space → ℂ) x =
      (𝓕 (hf2.toLp f) : Lp ℂ 2 (volume : Measure FermiLiquid.Space)) x := by
  apply ae_eq_of_integral_contDiff_smul_eq
  · have hc : Continuous (𝓕 f : FermiLiquid.Space → ℂ) :=
      VectorFourier.fourierIntegral_continuous Real.continuous_fourierChar
        (innerSL ℝ).continuous₂ hf
    exact hc.locallyIntegrable
  · exact (Lp.memLp _).locallyIntegrable (by norm_num)
  · intro g g_smooth g_cpt
    have hg₁ : HasCompactSupport (Complex.ofRealCLM ∘ g) := g_cpt.comp_left rfl
    have hg₂ : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (Complex.ofRealCLM ∘ g) := by fun_prop
    set s : 𝓢(FermiLiquid.Space, ℂ) := hg₁.toSchwartzMap hg₂ with hs
    have hsg : ∀ x, s x = (g x : ℂ) := fun x => rfl
    have h1 : ∫ x, (𝓕 (s : FermiLiquid.Space → ℂ)) x • f x = ∫ x, s x • (𝓕 f) x := by
      simpa using! VectorFourier.integral_fourierIntegral_smul_eq_flip (L := innerₗ FermiLiquid.Space)
        Real.continuous_fourierChar continuous_inner s.integrable hf
    have h2 := congrArg (fun D : 𝓢'(FermiLiquid.Space, ℂ) => D s)
      (Lp.fourier_toTemperedDistribution_eq (hf2.toLp f))
    simp only [TemperedDistribution.fourier_apply, Lp.toTemperedDistribution_apply] at h2
    have h3 : ∫ x, (𝓕 s) x • (hf2.toLp f) x = ∫ x, (𝓕 (s : FermiLiquid.Space → ℂ)) x • f x := by
      apply integral_congr_ae
      filter_upwards [hf2.coeFn_toLp] with x hx
      rw [hx]
      rfl
    have e1 : ∀ x, g x • (𝓕 f) x = s x • (𝓕 f) x := fun x => by
      rw [hsg]; simp
    have e2 : ∀ x, g x • ((𝓕 (hf2.toLp f) : Lp ℂ 2 (volume : Measure FermiLiquid.Space)) x) =
        s x • ((𝓕 (hf2.toLp f) : Lp ℂ 2 (volume : Measure FermiLiquid.Space)) x) := fun x => by
      rw [hsg]; simp
    simp_rw [e1, e2]
    rw [← h1, ← h3, h2]

open FourierTransform in
/-- Plancherel for `L¹ ∩ L²`. -/
theorem pk_plancherel {f : FermiLiquid.Space → ℂ} (hf : Integrable f) (hf2 : MemLp f 2 volume) :
    ∫⁻ x, ‖(𝓕 f : FermiLiquid.Space → ℂ) x‖ₑ ^ 2 = ∫⁻ x, ‖f x‖ₑ ^ 2 := by
  have h1 : ∫⁻ x, ‖(𝓕 f : FermiLiquid.Space → ℂ) x‖ₑ ^ 2 =
      ∫⁻ x, ‖(𝓕 (hf2.toLp f) : Lp ℂ 2 (volume : Measure FermiLiquid.Space)) x‖ₑ ^ 2 := by
    apply lintegral_congr_ae
    filter_upwards [pk_fourier_ae hf hf2] with x hx
    rw [hx]
  rw [h1, ← pk_eLpNorm_sq (Lp.aestronglyMeasurable _), ← Lp.enorm_def, ← pk_eLpNorm_sq hf.1,
    ← Lp.enorm_toLp hf2]
  have h2 := Lp.norm_fourier_eq (hf2.toLp f)
  rw [← ofReal_norm, h2, ofReal_norm]

open FourierTransform in
/-- Plancherel for the angular-frequency normalization of the Fourier integral. -/
theorem pk_plancherel' {f : FermiLiquid.Space → ℂ} (hf : Integrable f) (hf2 : MemLp f 2 volume) :
    ∫⁻ x : FermiLiquid.Space,
        ‖∫ k : FermiLiquid.Space, Complex.exp (Complex.I * ((inner ℝ k x : ℝ) : ℂ)) * f k‖ₑ ^ 2 =
      ENNReal.ofReal ((2 * Real.pi) ^ 3) * ∫⁻ x, ‖f x‖ₑ ^ 2 := by
  have hpi : (2 * Real.pi) ≠ 0 := by positivity
  have hc : Continuous (𝓕 f : FermiLiquid.Space → ℂ) :=
    VectorFourier.fourierIntegral_continuous Real.continuous_fourierChar
      (innerSL ℝ).continuous₂ hf
  have h1 : ∀ x : FermiLiquid.Space,
      ∫ k : FermiLiquid.Space, Complex.exp (Complex.I * ((inner ℝ k x : ℝ) : ℂ)) * f k =
        (𝓕 f : FermiLiquid.Space → ℂ) ((-(2 * Real.pi)⁻¹ : ℝ) • x) := by
    intro x
    rw [Real.fourier_eq']
    apply integral_congr_ae
    refine Filter.Eventually.of_forall fun k => ?_
    simp only [smul_eq_mul, inner_smul_right]
    congr 2
    rw [mul_comm]
    congr 2
    field_simp
  simp_rw [h1]
  have h2 := Measure.map_addHaar_smul (volume : Measure FermiLiquid.Space)
    (r := (-(2 * Real.pi)⁻¹ : ℝ)) (by simp)
  have h3 : ∫⁻ x : FermiLiquid.Space,
      ‖(𝓕 f : FermiLiquid.Space → ℂ) ((-(2 * Real.pi)⁻¹ : ℝ) • x)‖ₑ ^ 2 =
      ∫⁻ y, ‖(𝓕 f : FermiLiquid.Space → ℂ) y‖ₑ ^ 2
        ∂(Measure.map (fun x : FermiLiquid.Space => (-(2 * Real.pi)⁻¹ : ℝ) • x) volume) := by
    rw [lintegral_map]
    · exact hc.measurable.enorm.pow_const 2
    · exact measurable_const_smul _
  rw [h3, h2, lintegral_smul_measure, pk_plancherel hf hf2, smul_eq_mul]
  congr 2
  rw [finrank_euclideanSpace_fin, abs_inv, abs_pow, abs_neg, abs_inv, inv_pow, inv_inv,
    abs_of_pos (by positivity)]

/-- The time exponential `exp (-i k₀ t)`. -/
def pk_e (T : ℝ) (n : ℤ) (t : ℝ) : ℂ :=
  Complex.exp (Complex.I * ((-(FermiLiquid.freq T n * t) : ℝ) : ℂ))

theorem pk_e_norm (T : ℝ) (n : ℤ) (t : ℝ) : ‖pk_e T n t‖ = 1 := by
  unfold pk_e
  rw [mul_comm]
  exact Complex.norm_exp_ofReal_mul_I _

theorem pk_e_cont (T : ℝ) (n : ℤ) : Continuous (pk_e T n) := by
  unfold pk_e
  fun_prop

/-- Orthogonality of the time exponentials on `[0, 1/T)`. -/
theorem pk_e_orth (T : ℝ) (hT : 0 < T) (n m : ℤ) :
    ∫ t in Set.Ico 0 (1 / T), pk_e T n t * (starRingEnd ℂ) (pk_e T m t) =
      if n = m then ((1 / T : ℝ) : ℂ) else 0 := by
  have hT' : (0 : ℝ) ≤ 1 / T := by positivity
  split_ifs with h
  · subst h
    have h1 : ∀ t, pk_e T n t * (starRingEnd ℂ) (pk_e T n t) = 1 := by
      intro t
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, pk_e_norm]
      simp
    simp_rw [h1]
    rw [setIntegral_const, Measure.real, Real.volume_Ico, sub_zero, ENNReal.toReal_ofReal hT']
    simp
  · have hc : (Complex.I * ((-(2 * Real.pi * T * ((n : ℝ) - m)) : ℝ) : ℂ)) ≠ 0 := by
      refine mul_ne_zero Complex.I_ne_zero ?_
      rw [Complex.ofReal_ne_zero, neg_ne_zero]
      have : ((n : ℝ) - m) ≠ 0 := by
        rw [sub_ne_zero]
        exact_mod_cast h
      positivity
    have h1 : ∀ t, pk_e T n t * (starRingEnd ℂ) (pk_e T m t) =
        Complex.exp ((Complex.I * ((-(2 * Real.pi * T * ((n : ℝ) - m)) : ℝ) : ℂ)) * (t : ℂ)) := by
      intro t
      unfold pk_e
      rw [← Complex.exp_conj, ← Complex.exp_add]
      congr 1
      simp only [map_mul, Complex.conj_I, Complex.conj_ofReal, FermiLiquid.freq]
      push_cast
      ring
    simp_rw [h1]
    rw [integral_Ico_eq_integral_Ioc, ← intervalIntegral.integral_of_le hT',
      integral_exp_mul_complex hc]
    have h2 : Complex.exp ((Complex.I * ((-(2 * Real.pi * T * ((n : ℝ) - m)) : ℝ) : ℂ)) *
        ((1 / T : ℝ) : ℂ)) = 1 := by
      have : (Complex.I * ((-(2 * Real.pi * T * ((n : ℝ) - m)) : ℝ) : ℂ)) * ((1 / T : ℝ) : ℂ) =
          ((m - n : ℤ) : ℂ) * (2 * Real.pi * Complex.I) := by
        have hTc : (T : ℂ) ≠ 0 := by exact_mod_cast hT.ne'
        push_cast
        field_simp
        ring
      rw [this]
      exact Complex.exp_int_mul_two_pi_mul_I _
    rw [h2]
    simp

/-- Parseval for absolutely convergent series of time exponentials. -/
theorem pk_time_real (T : ℝ) (hT : 0 < T) (a : ℤ → ℂ) (ha : Summable fun n => ‖a n‖) :
    ∫ t in Set.Ico 0 (1 / T), ‖∑' n, a n * pk_e T n t‖ ^ 2 =
      (1 / T) * ∑' n, ‖a n‖ ^ 2 := by
  have hsum : ∀ t, Summable fun n => ‖a n * pk_e T n t‖ := by
    intro t
    refine ha.congr fun n => ?_
    rw [norm_mul, pk_e_norm, mul_one]
  have hsumc : ∀ t, Summable fun n => ‖(starRingEnd ℂ) (a n * pk_e T n t)‖ := by
    intro t
    refine (hsum t).congr fun n => ?_
    rw [RCLike.norm_conj]
  have hprod : Summable fun p : ℤ × ℤ => ‖a p.1‖ * ‖a p.2‖ :=
    ha.mul_of_nonneg ha (fun _ => norm_nonneg _) (fun _ => norm_nonneg _)
  have h1 : ∀ t, ((‖∑' n, a n * pk_e T n t‖ ^ 2 : ℝ) : ℂ) =
      ∑' p : ℤ × ℤ, (a p.1 * pk_e T p.1 t) * (starRingEnd ℂ) (a p.2 * pk_e T p.2 t) := by
    intro t
    rw [← tsum_mul_tsum_of_summable_norm (hsum t) (hsumc t), ← Complex.conj_tsum,
      Complex.mul_conj, Complex.normSq_eq_norm_sq]
  have hint : ∀ p : ℤ × ℤ, ∫ t in Set.Ico 0 (1 / T),
      (a p.1 * pk_e T p.1 t) * (starRingEnd ℂ) (a p.2 * pk_e T p.2 t) =
      a p.1 * (starRingEnd ℂ) (a p.2) * if p.1 = p.2 then ((1 / T : ℝ) : ℂ) else 0 := by
    intro p
    rw [← pk_e_orth T hT, ← integral_const_mul]
    congr 1
    ext t
    rw [map_mul]
    ring
  have hintg : ∀ p : ℤ × ℤ, IntegrableOn (fun t =>
      (a p.1 * pk_e T p.1 t) * (starRingEnd ℂ) (a p.2 * pk_e T p.2 t)) (Set.Ico 0 (1 / T)) := by
    intro p
    have hc : Continuous (fun t =>
        (a p.1 * pk_e T p.1 t) * (starRingEnd ℂ) (a p.2 * pk_e T p.2 t)) :=
      (continuous_const.mul (pk_e_cont T p.1)).mul
        (Complex.continuous_conj.comp (continuous_const.mul (pk_e_cont T p.2)))
    exact (hc.integrableOn_Icc (a := 0) (b := 1 / T)).mono_set Set.Ico_subset_Icc_self
  have hnorm : ∀ (p : ℤ × ℤ) (t : ℝ),
      ‖(a p.1 * pk_e T p.1 t) * (starRingEnd ℂ) (a p.2 * pk_e T p.2 t)‖ = ‖a p.1‖ * ‖a p.2‖ := by
    intro p t
    rw [norm_mul, RCLike.norm_conj, norm_mul, norm_mul, pk_e_norm, pk_e_norm, mul_one, mul_one]
  have hsn : Summable fun p : ℤ × ℤ => ∫ t in Set.Ico 0 (1 / T),
      ‖(a p.1 * pk_e T p.1 t) * (starRingEnd ℂ) (a p.2 * pk_e T p.2 t)‖ := by
    simp_rw [hnorm]
    simp_rw [setIntegral_const, smul_eq_mul]
    exact hprod.mul_left _
  have h2 := integral_tsum_of_summable_integral_norm hintg hsn
  simp_rw [hint, ← h1] at h2
  have h3 : ∑' p : ℤ × ℤ, a p.1 * (starRingEnd ℂ) (a p.2) *
      (if p.1 = p.2 then ((1 / T : ℝ) : ℂ) else 0) =
      ((1 / T * ∑' n, ‖a n‖ ^ 2 : ℝ) : ℂ) := by
    have hs : Summable fun p : ℤ × ℤ => a p.1 * (starRingEnd ℂ) (a p.2) *
        (if p.1 = p.2 then ((1 / T : ℝ) : ℂ) else 0) := by
      refine Summable.of_norm_bounded (hprod.mul_right (1 / T)) fun p => ?_
      rw [norm_mul, norm_mul, RCLike.norm_conj]
      refine mul_le_mul_of_nonneg_left ?_ (by positivity)
      split_ifs
      · rw [Complex.norm_real, Real.norm_of_nonneg (by positivity)]
      · rw [norm_zero]; positivity
    rw [hs.tsum_prod]
    have : ∀ n : ℤ, ∑' m : ℤ, a n * (starRingEnd ℂ) (a m) *
        (if n = m then ((1 / T : ℝ) : ℂ) else 0) = ((1 / T * ‖a n‖ ^ 2 : ℝ) : ℂ) := by
      intro n
      rw [tsum_eq_single n]
      · rw [ite_eq_left rfl, Complex.mul_conj, Complex.normSq_eq_norm_sq, ← Complex.ofReal_mul,
          mul_comm]
      · intro m hm
        rw [ite_eq_right (Ne.symm hm), mul_zero]
    simp_rw [this]
    rw [← Complex.ofReal_tsum, tsum_mul_left]
  rw [h3, integral_complex_ofReal] at h2
  exact_mod_cast h2.symm

/-- Parseval for absolutely convergent series of time exponentials, with Lebesgue integrals. -/
theorem pk_time (T : ℝ) (hT : 0 < T) (a : ℤ → ℂ) (ha : Summable fun n => ‖a n‖) :
    ∫⁻ t in Set.Ico 0 (1 / T), ‖∑' n, a n * pk_e T n t‖ₑ ^ 2 =
      ENNReal.ofReal (1 / T) * ∑' n, ‖a n‖ₑ ^ 2 := by
  have hsum : ∀ t, Summable fun n => ‖a n * pk_e T n t‖ := by
    intro t
    refine ha.congr fun n => ?_
    rw [norm_mul, pk_e_norm, mul_one]
  have hc : Continuous fun t => ∑' n, a n * pk_e T n t := by
    refine continuous_tsum (fun n => continuous_const.mul (pk_e_cont T n)) ha fun n t => ?_
    rw [norm_mul, pk_e_norm, mul_one]
  have h1 : IntegrableOn (fun t => ‖∑' n, a n * pk_e T n t‖ ^ 2) (Set.Ico 0 (1 / T)) :=
    ((hc.norm.pow 2).integrableOn_Icc (a := 0) (b := 1 / T)).mono_set Set.Ico_subset_Icc_self
  have h2 := ofReal_integral_eq_lintegral_ofReal h1
    (Filter.Eventually.of_forall fun t => by positivity)
  have h3 : ∀ z : ℂ, ENNReal.ofReal (‖z‖ ^ 2) = ‖z‖ₑ ^ 2 := by
    intro z
    rw [ENNReal.ofReal_pow (norm_nonneg _), ofReal_norm]
  simp_rw [h3] at h2
  rw [← h2, pk_time_real T hT a ha, ENNReal.ofReal_mul (by positivity)]
  congr 1
  have hs2 : Summable fun n => ‖a n‖ ^ 2 := by
    refine Summable.of_norm_bounded_eventually ha ?_
    have := ha.tendsto_cofinite_zero
    filter_upwards [this.eventually (gt_mem_nhds one_pos)] with n hn
    rw [Real.norm_of_nonneg (by positivity), pow_two]
    exact mul_le_of_le_one_left (norm_nonneg _) hn.le
  rw [ENNReal.ofReal_tsum_of_nonneg (fun n => by positivity) hs2]
  simp_rw [h3]

theorem pk_cT_pos {T : ℝ} (hT : 0 < T) : 0 < T / (2 * Real.pi) ^ 3 := by positivity

theorem pk_integrable_prod {E : Type*} [NormedAddCommGroup E] {T : ℝ} (hT : 0 < T) {G : Mom → E} :
    Integrable G (muT T) ↔
      Integrable G ((Measure.count : Measure ℤ).prod (volume : Measure FermiLiquid.Space)) := by
  unfold muT
  exact integrable_smul_measure (by simpa using pk_cT_pos hT) ENNReal.ofReal_ne_top

/-- Integrals over momentum space as iterated sums and integrals. -/
theorem pk_integral_muT {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    {T : ℝ} (hT : 0 < T) {G : Mom → E} (hG : Integrable G (muT T)) :
    ∫ p, G p ∂(muT T) = (T / (2 * Real.pi) ^ 3) • ∑' n : ℤ, ∫ k, G (n, k) := by
  have hG' := (pk_integrable_prod hT).1 hG
  unfold muT
  rw [integral_smul_measure, ENNReal.toReal_ofReal (pk_cT_pos hT).le, integral_prod _ hG',
    integral_countable hG'.integral_prod_left]
  simp

theorem pk_lintegral_muT {T : ℝ} {G : Mom → ENNReal} (hG : AEMeasurable G
      ((Measure.count : Measure ℤ).prod (volume : Measure FermiLiquid.Space))) :
    ∫⁻ p, G p ∂(muT T) = ENNReal.ofReal (T / (2 * Real.pi) ^ 3) * ∑' n : ℤ, ∫⁻ k, G (n, k) := by
  unfold muT
  rw [lintegral_smul_measure, lintegral_prod _ hG, lintegral_count, smul_eq_mul]

theorem pk_wave_norm (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) (z : FermiLiquid.Point) :
    ‖FermiLiquid.wave T n k z‖ = 1 := by
  unfold FermiLiquid.wave
  rw [mul_comm]
  exact Complex.norm_exp_ofReal_mul_I _

theorem pk_wave_meas (T : ℝ) (z : FermiLiquid.Point) :
    Measurable fun p : Mom => FermiLiquid.wave T p.1 p.2 z := by
  unfold FermiLiquid.wave FermiLiquid.freq
  have : Measurable fun p : Mom => ((p.1 : ℤ) : ℝ) :=
    (measurable_from_top (f := fun n : ℤ => (n : ℝ))).comp measurable_fst
  have h2 : Measurable fun p : Mom => (inner ℝ p.2 z.2 : ℝ) :=
    (continuous_id.inner continuous_const).measurable.comp measurable_snd
  fun_prop

theorem pk_wave_cont (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) :
    Continuous fun z : FermiLiquid.Point => FermiLiquid.wave T n k z := by
  unfold FermiLiquid.wave
  fun_prop

theorem pk_mul_wave_int {T : ℝ} {G : Mom → ℂ} (hG : Integrable G (muT T))
    (z : FermiLiquid.Point) :
    Integrable (fun p : Mom => G p * FermiLiquid.wave T p.1 p.2 z) (muT T) := by
  refine hG.mul_bdd (c := 1) (pk_wave_meas T z).aestronglyMeasurable ?_
  exact Filter.Eventually.of_forall fun p => (pk_wave_norm _ _ _ _).le

/-- The synthesis operator. -/
def pk_syn (T : ℝ) (G : Mom → ℂ) (z : FermiLiquid.Point) : ℂ :=
  ∫ p, G p * FermiLiquid.wave T p.1 p.2 z ∂(muT T)

theorem pk_syn_cont {T : ℝ} {G : Mom → ℂ} (hG : Integrable G (muT T)) :
    Continuous (pk_syn T G) := by
  unfold pk_syn
  refine continuous_of_dominated (bound := fun p => ‖G p‖) ?_ ?_ hG.norm ?_
  · exact fun z => (pk_mul_wave_int hG z).aestronglyMeasurable
  · intro z
    refine Filter.Eventually.of_forall fun p => ?_
    rw [norm_mul, pk_wave_norm, mul_one]
  · exact Filter.Eventually.of_forall fun p => continuous_const.mul (pk_wave_cont _ _ _)

theorem pk_syn_norm_le {T : ℝ} (G : Mom → ℂ) (z : FermiLiquid.Point) :
    ‖pk_syn T G z‖ ≤ ∫ p, ‖G p‖ ∂(muT T) := by
  unfold pk_syn
  refine (norm_integral_le_integral_norm _).trans (le_of_eq ?_)
  congr 1
  ext p
  rw [norm_mul, pk_wave_norm, mul_one]

/-! ### The synthesis operator is isometric -/

/-- The coefficients of the synthesis operator in the time exponentials. -/
def pk_coef (T : ℝ) (G : Mom → ℂ) (n : ℤ) (x : FermiLiquid.Space) : ℂ :=
  ((T / (2 * Real.pi) ^ 3 : ℝ) : ℂ) *
    ∫ k : FermiLiquid.Space, Complex.exp (Complex.I * ((inner ℝ k x : ℝ) : ℂ)) * G (n, k)

theorem pk_wave_split (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) (t : ℝ) (x : FermiLiquid.Space) :
    FermiLiquid.wave T n k (t, x) =
      Complex.exp (Complex.I * ((inner ℝ k x : ℝ) : ℂ)) * pk_e T n t := by
  unfold FermiLiquid.wave pk_e
  rw [← Complex.exp_add]
  congr 1
  push_cast
  ring

theorem pk_slice_int {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T)) (n : ℤ) :
    Integrable (fun k : FermiLiquid.Space => G (n, k)) := by
  have h := ((pk_integrable_prod hT).1 hG).prod_right_ae
  rw [Measure.ae_count_iff] at h
  exact h n

theorem pk_slice_sum {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T)) :
    Summable fun n : ℤ => ∫ k : FermiLiquid.Space, ‖G (n, k)‖ := by
  have h := ((pk_integrable_prod hT).1 hG).integral_norm_prod_left
  rw [integrable_count_iff] at h
  exact h.of_norm

theorem pk_coef_norm_le {T : ℝ} (hT : 0 < T) (G : Mom → ℂ) (n : ℤ) (x : FermiLiquid.Space) :
    ‖pk_coef T G n x‖ ≤ T / (2 * Real.pi) ^ 3 * ∫ k : FermiLiquid.Space, ‖G (n, k)‖ := by
  unfold pk_coef
  rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (pk_cT_pos hT).le]
  refine mul_le_mul_of_nonneg_left ?_ (pk_cT_pos hT).le
  refine (norm_integral_le_integral_norm _).trans (le_of_eq ?_)
  congr 1
  ext k
  rw [norm_mul, mul_comm Complex.I, Complex.norm_exp_ofReal_mul_I, one_mul]

theorem pk_coef_sum {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T))
    (x : FermiLiquid.Space) : Summable fun n => ‖pk_coef T G n x‖ :=
  Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun n => pk_coef_norm_le hT G n x)
    ((pk_slice_sum hT hG).mul_left _)

theorem pk_syn_eq_tsum {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T)) (t : ℝ)
    (x : FermiLiquid.Space) :
    pk_syn T G (t, x) = ∑' n : ℤ, pk_coef T G n x * pk_e T n t := by
  unfold pk_syn
  rw [pk_integral_muT hT (pk_mul_wave_int hG _), Complex.real_smul, ← tsum_mul_left]
  congr 1
  ext n
  unfold pk_coef
  rw [mul_assoc, ← integral_mul_const]
  congr 2
  ext k
  rw [pk_wave_split]
  ring

theorem pk_coef_cont {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T)) (n : ℤ) :
    Continuous (pk_coef T G n) := by
  unfold pk_coef
  refine continuous_const.mul ?_
  have hs := pk_slice_int hT hG n
  refine continuous_of_dominated (bound := fun k => ‖G (n, k)‖) ?_ ?_ hs.norm ?_
  · intro x
    exact (Continuous.aestronglyMeasurable (by fun_prop)).mul hs.aestronglyMeasurable
  · intro x
    refine Filter.Eventually.of_forall fun k => ?_
    rw [norm_mul, mul_comm Complex.I, Complex.norm_exp_ofReal_mul_I, one_mul]
  · refine Filter.Eventually.of_forall fun k => ?_
    fun_prop

/-- The synthesis operator is isometric from `L²` of momentum space to `L²` of the strip. -/
theorem pk_syn_isometry {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T))
    (hG2 : MemLp G 2 (muT T)) :
    ∫⁻ z in strip T, ‖pk_syn T G z‖ₑ ^ 2 = ∫⁻ p, ‖G p‖ₑ ^ 2 ∂(muT T) := by
  have hGp := (pk_integrable_prod hT).1 hG
  have hmeas : AEMeasurable (fun p => ‖G p‖ₑ ^ 2)
      ((Measure.count : Measure ℤ).prod (volume : Measure FermiLiquid.Space)) :=
    hGp.aestronglyMeasurable.enorm.pow_const 2
  -- the slices are square integrable
  have hfin : ∑' n : ℤ, ∫⁻ k : FermiLiquid.Space, ‖G (n, k)‖ₑ ^ 2 ≠ ⊤ := by
    have h1 : ∫⁻ p, ‖G p‖ₑ ^ 2 ∂(muT T) ≠ ⊤ := by
      rw [← pk_eLpNorm_sq hG.aestronglyMeasurable]
      exact ENNReal.pow_ne_top hG2.ne
    rw [pk_lintegral_muT hmeas] at h1
    intro h2
    rw [h2, ENNReal.mul_top (by simpa using pk_cT_pos hT)] at h1
    exact h1 rfl
  have hslice : ∀ n : ℤ, MemLp (fun k : FermiLiquid.Space => G (n, k)) 2 volume := by
    intro n
    have h1 : ∫⁻ k : FermiLiquid.Space, ‖G (n, k)‖ₑ ^ 2 ≠ ⊤ := ENNReal.ne_top_of_tsum_ne_top hfin n
    rw [← pk_eLpNorm_sq (pk_slice_int hT hG n).aestronglyMeasurable] at h1
    rw [memLp_iff, lt_top_iff_ne_top]
    intro h2
    rw [h2] at h1
    simp at h1
  unfold strip
  rw [Measure.volume_eq_prod, setLIntegral_prod_symm _
    (((pk_syn_cont hG).measurable.enorm.pow_const 2).aemeasurable), Measure.restrict_univ]
  simp_rw [pk_syn_eq_tsum hT hG]
  have h1 : ∀ x : FermiLiquid.Space,
      ∫⁻ t in Set.Ico 0 (1 / T), ‖∑' n, pk_coef T G n x * pk_e T n t‖ₑ ^ 2 =
        ENNReal.ofReal (1 / T) * ∑' n, ‖pk_coef T G n x‖ₑ ^ 2 :=
    fun x => pk_time T hT _ (pk_coef_sum hT hG x)
  simp_rw [h1]
  rw [lintegral_const_mul _ (Measurable.tsum fun n =>
      (pk_coef_cont hT hG n).measurable.enorm.pow_const 2),
    lintegral_tsum fun n => ((pk_coef_cont hT hG n).measurable.enorm.pow_const 2).aemeasurable]
  have h2 : ∀ n : ℤ, ∫⁻ x, ‖pk_coef T G n x‖ₑ ^ 2 =
      ENNReal.ofReal (T / (2 * Real.pi) ^ 3) ^ 2 * (ENNReal.ofReal ((2 * Real.pi) ^ 3) *
        ∫⁻ k : FermiLiquid.Space, ‖G (n, k)‖ₑ ^ 2) := by
    intro n
    rw [← pk_plancherel' (pk_slice_int hT hG n) (hslice n), ← lintegral_const_mul']
    · congr 1
      ext x
      unfold pk_coef
      rw [enorm_mul, mul_pow]
      congr 2
      rw [← ofReal_norm, Complex.norm_real, Real.norm_of_nonneg (pk_cT_pos hT).le]
    · exact ENNReal.pow_ne_top ENNReal.ofReal_ne_top
  simp_rw [h2]
  rw [ENNReal.tsum_mul_left, ENNReal.tsum_mul_left, pk_lintegral_muT hmeas, ← mul_assoc,
    ← mul_assoc]
  congr 1
  rw [← ENNReal.ofReal_pow (pk_cT_pos hT).le, ← ENNReal.ofReal_mul (by positivity),
    ← ENNReal.ofReal_mul (by positivity)]
  congr 1
  field_simp

/-! ### Kernels of multipliers -/

theorem pk_ofReal_norm_sq {E : Type*} [NormedAddCommGroup E] (z : E) :
    ENNReal.ofReal (‖z‖ ^ 2) = ‖z‖ₑ ^ 2 := by
  rw [ENNReal.ofReal_pow (norm_nonneg _), ofReal_norm]

/-- Real-valued form of the isometry property. -/
theorem pk_syn_strip {T : ℝ} (hT : 0 < T) {G : Mom → ℂ} (hG : Integrable G (muT T))
    (hG2 : MemLp G 2 (muT T)) :
    IntegrableOn (fun z => ‖pk_syn T G z‖ ^ 2) (strip T) ∧
      ∫ z in strip T, ‖pk_syn T G z‖ ^ 2 = ∫ p, ‖G p‖ ^ 2 ∂(muT T) := by
  have h := pk_syn_isometry hT hG hG2
  have hc : AEStronglyMeasurable (fun z => ‖pk_syn T G z‖ ^ 2) (volume.restrict (strip T)) :=
    ((pk_syn_cont hG).norm.pow 2).aestronglyMeasurable
  have hI : Integrable (fun p => ‖G p‖ ^ 2) (muT T) :=
    (memLp_two_iff_integrable_sq_norm hG.aestronglyMeasurable).1 hG2
  constructor
  · refine ⟨hc, ?_⟩
    rw [hasFiniteIntegral_iff_ofReal (Filter.Eventually.of_forall fun z => by positivity)]
    simp_rw [pk_ofReal_norm_sq]
    rw [h, ← pk_eLpNorm_sq hG.aestronglyMeasurable]
    exact ENNReal.pow_lt_top hG2
  · rw [integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall fun z => by positivity) hc,
      integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall fun z => by positivity)
        hI.aestronglyMeasurable]
    simp_rw [pk_ofReal_norm_sq]
    rw [h]

/-- The kernel of a multiplier is its synthesis. -/
theorem pk_ker_eq {T : ℝ} (hT : 0 < T) {m : Mom → ℂ} (hm : Integrable m (muT T))
    (z : FermiLiquid.Point) : ker T m z = pk_syn T m z := by
  unfold ker FermiLiquid.fromMomentum pk_syn
  rw [pk_integral_muT hT (pk_mul_wave_int hm _), Complex.real_smul, ← tsum_mul_left,
    ← tsum_mul_left]
  congr 1
  ext n
  rw [← integral_const_mul, ← integral_const_mul]
  congr 1
  ext k
  push_cast
  ring

theorem pk_wave_sub (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) (x z : FermiLiquid.Point) :
    FermiLiquid.wave T n k (x - z) =
      FermiLiquid.wave T n k x * (starRingEnd ℂ) (FermiLiquid.wave T n k z) := by
  unfold FermiLiquid.wave
  rw [← Complex.exp_conj, ← Complex.exp_add]
  congr 1
  simp only [map_mul, Complex.conj_I, Complex.conj_ofReal, Prod.snd_sub, Prod.fst_sub,
    inner_sub_right]
  push_cast
  ring

/-- Continuity and boundedness of a multiplier kernel. -/
theorem kernel_cont (T : ℝ) (hT : 0 < T) (m : Mom → ℂ) (hm : Integrable m (muT T)) :
    Continuous (ker T m) ∧ ∀ z, ‖ker T m z‖ ≤ ∫ p, ‖m p‖ ∂(muT T) := by
  have h : ker T m = pk_syn T m := funext fun z => pk_ker_eq hT hm z
  rw [h]
  exact ⟨pk_syn_cont hm, fun z => pk_syn_norm_le m z⟩

/-- Square integrability of a multiplier kernel. -/
theorem kernel_L2 (T : ℝ) (hT : 0 < T) (m : Mom → ℂ) (hm : Integrable m (muT T))
    (hm2 : MemLp m 2 (muT T)) (x : FermiLiquid.Point) :
    IntegrableOn (fun z => ‖ker T m (x - z)‖ ^ 2) (strip T) ∧
      ∫ z in strip T, ‖ker T m (x - z)‖ ^ 2 ≤ ∫ p, ‖m p‖ ^ 2 ∂(muT T) := by
  set G : Mom → ℂ := fun p => (starRingEnd ℂ) (m p * FermiLiquid.wave T p.1 p.2 x) with hGdef
  have hnG : ∀ p, ‖G p‖ = ‖m p‖ := by
    intro p
    rw [hGdef]
    simp only [RCLike.norm_conj, norm_mul, pk_wave_norm, mul_one]
  have hGm : AEStronglyMeasurable G (muT T) :=
    Complex.continuous_conj.comp_aestronglyMeasurable (pk_mul_wave_int hm x).aestronglyMeasurable
  have hG : Integrable G (muT T) :=
    hm.congr' hGm (Filter.Eventually.of_forall fun p => (hnG p).symm)
  have hG2 : MemLp G 2 (muT T) :=
    hm2.of_le hGm (Filter.Eventually.of_forall fun p => (hnG p).le)
  have hk : ∀ z, ‖ker T m (x - z)‖ = ‖pk_syn T G z‖ := by
    intro z
    rw [pk_ker_eq hT hm, ← RCLike.norm_conj]
    unfold pk_syn
    rw [← integral_conj]
    congr 2
    ext p
    rw [pk_wave_sub, hGdef]
    simp only [map_mul, Complex.conj_conj]
    ring
  simp_rw [hk]
  obtain ⟨h1, h2⟩ := pk_syn_strip hT hG hG2
  refine ⟨h1, h2.le.trans (le_of_eq ?_)⟩
  simp_rw [hnG]

/-! ### The vectors `α · wave(·, z)` in `L²` of momentum space -/

theorem pk_twist_mem {T : ℝ} {α : Mom → ℂ} (hα : MemLp α 2 (muT T)) (z : FermiLiquid.Point) :
    MemLp (fun p : Mom => α p * FermiLiquid.wave T p.1 p.2 z) 2 (muT T) := by
  refine hα.of_le (hα.aestronglyMeasurable.mul (pk_wave_meas T z).aestronglyMeasurable) ?_
  refine Filter.Eventually.of_forall fun p => ?_
  rw [norm_mul, pk_wave_norm, mul_one]

/-- The vector `α · wave(·, z)` in `L²` of momentum space. -/
def pk_U {T : ℝ} {α : Mom → ℂ} (hα : MemLp α 2 (muT T)) (z : FermiLiquid.Point) :
    Lp ℂ 2 (muT T) := (pk_twist_mem hα z).toLp _

theorem pk_L2_norm_sq {α : Type*} [MeasurableSpace α] {μ : Measure α} {f : α → ℂ}
    (hf : MemLp f 2 μ) : ‖hf.toLp f‖ ^ 2 = ∫ p, ‖f p‖ ^ 2 ∂μ := by
  have hI : Integrable (fun p => ‖f p‖ ^ 2) μ :=
    (memLp_two_iff_integrable_sq_norm hf.aestronglyMeasurable).1 hf
  rw [Lp.norm_toLp, ← ENNReal.toReal_pow, pk_eLpNorm_sq hf.aestronglyMeasurable,
    integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall fun z => by positivity)
      hI.aestronglyMeasurable]
  simp_rw [pk_ofReal_norm_sq]

theorem pk_U_norm {T : ℝ} {α : Mom → ℂ} (hα : MemLp α 2 (muT T)) (z : FermiLiquid.Point) :
    ‖pk_U hα z‖ ^ 2 = ∫ p, ‖α p‖ ^ 2 ∂(muT T) := by
  unfold pk_U
  rw [pk_L2_norm_sq]
  congr 1
  ext p
  rw [norm_mul, pk_wave_norm, mul_one]

theorem pk_U_cont {T : ℝ} {α : Mom → ℂ} (hα : MemLp α 2 (muT T)) : Continuous (pk_U hα) := by
  rw [continuous_iff_continuousAt]
  intro y
  have hI : Integrable (fun p => ‖α p‖ ^ 2) (muT T) :=
    (memLp_two_iff_integrable_sq_norm hα.aestronglyMeasurable).1 hα
  have h1 : ∀ x, ‖pk_U hα x - pk_U hα y‖ ^ 2 =
      ∫ p, ‖α p * FermiLiquid.wave T p.1 p.2 x - α p * FermiLiquid.wave T p.1 p.2 y‖ ^ 2
        ∂(muT T) := by
    intro x
    unfold pk_U
    rw [← MemLp.toLp_sub, pk_L2_norm_sq]
    rfl
  have h2 : Continuous fun x => ∫ p, ‖α p * FermiLiquid.wave T p.1 p.2 x -
      α p * FermiLiquid.wave T p.1 p.2 y‖ ^ 2 ∂(muT T) := by
    refine continuous_of_dominated (bound := fun p => 4 * ‖α p‖ ^ 2) ?_ ?_ (hI.const_mul 4) ?_
    · intro x
      exact (((pk_twist_mem hα x).aestronglyMeasurable.sub
        (pk_twist_mem hα y).aestronglyMeasurable).norm.pow 2)
    · intro x
      refine Filter.Eventually.of_forall fun p => ?_
      rw [Real.norm_of_nonneg (by positivity)]
      have h3 : ‖α p * FermiLiquid.wave T p.1 p.2 x - α p * FermiLiquid.wave T p.1 p.2 y‖ ≤
          2 * ‖α p‖ := by
        refine (norm_sub_le _ _).trans (le_of_eq ?_)
        rw [norm_mul, norm_mul, pk_wave_norm, pk_wave_norm]
        ring
      calc _ ≤ (2 * ‖α p‖) ^ 2 := by gcongr
        _ = 4 * ‖α p‖ ^ 2 := by ring
    · refine Filter.Eventually.of_forall fun p => ?_
      exact (((continuous_const.mul (pk_wave_cont T p.1 p.2)).sub continuous_const).norm.pow 2)
  have h4 : Filter.Tendsto (fun x => ‖pk_U hα x - pk_U hα y‖ ^ 2) (nhds y) (nhds 0) := by
    simp_rw [h1]
    have := h2.tendsto y
    simpa using this
  have h5 : Filter.Tendsto (fun x => ‖pk_U hα x - pk_U hα y‖) (nhds y) (nhds 0) := by
    have := (Real.continuous_sqrt.tendsto 0).comp h4
    rw [Real.sqrt_zero] at this
    refine this.congr fun x => ?_
    simp only [Function.comp_apply]
    exact Real.sqrt_sq (norm_nonneg _)
  exact tendsto_iff_norm_sub_tendsto_zero.2 h5

/-- Inner products with the vectors `α · wave(·, z)` are given by the synthesis operator. -/
theorem pk_U_inner {T : ℝ} {α : Mom → ℂ} (hα : MemLp α 2 (muT T)) (g : Lp ℂ 2 (muT T))
    (z : FermiLiquid.Point) :
    (⟪g, pk_U hα z⟫ : ℂ) = pk_syn T (fun p => (starRingEnd ℂ) (g p) * α p) z := by
  rw [L2.inner_def]
  unfold pk_syn pk_U
  apply integral_congr_ae
  filter_upwards [(pk_twist_mem hα z).coeFn_toLp] with p hp
  rw [hp, RCLike.inner_apply]
  ring

/-- The frame bound for the vectors `α · wave(·, z)` on the strip. -/
theorem pk_U_strip {T : ℝ} (hT : 0 < T) {α : Mom → ℂ} (hα : MemLp α 2 (muT T)) (S : ℝ)
    (hS : ∀ p, ‖α p‖ ^ 2 ≤ S) (g : Lp ℂ 2 (muT T)) :
    IntegrableOn (fun z => ‖(⟪g, pk_U hα z⟫ : ℂ)‖ ^ 2) (strip T) ∧
      ∫ z in strip T, ‖(⟪g, pk_U hα z⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2 := by
  have hgm : MemLp (fun p => (starRingEnd ℂ) (g p)) 2 (muT T) :=
    (Lp.memLp g).of_le (Complex.continuous_conj.comp_aestronglyMeasurable
      (Lp.aestronglyMeasurable g))
      (Filter.Eventually.of_forall fun p => (RCLike.norm_conj _).le)
  have hG : Integrable (fun p => (starRingEnd ℂ) (g p) * α p) (muT T) := hgm.integrable_mul hα
  have hle : ∀ p, ‖(starRingEnd ℂ) (g p) * α p‖ ^ 2 ≤ S * ‖g p‖ ^ 2 := by
    intro p
    rw [norm_mul, mul_pow, RCLike.norm_conj, mul_comm]
    exact mul_le_mul_of_nonneg_right (hS p) (by positivity)
  have hgI : Integrable (fun p => ‖g p‖ ^ 2) (muT T) :=
    (memLp_two_iff_integrable_sq_norm (Lp.aestronglyMeasurable g)).1 (Lp.memLp g)
  have hG2I : Integrable (fun p => ‖(starRingEnd ℂ) (g p) * α p‖ ^ 2) (muT T) := by
    refine (hgI.const_mul S).mono' (hG.aestronglyMeasurable.norm.pow 2) ?_
    refine Filter.Eventually.of_forall fun p => ?_
    rw [Real.norm_of_nonneg (by positivity)]
    exact hle p
  have hG2 : MemLp (fun p => (starRingEnd ℂ) (g p) * α p) 2 (muT T) :=
    (memLp_two_iff_integrable_sq_norm hG.aestronglyMeasurable).2 hG2I
  simp_rw [pk_U_inner]
  obtain ⟨h1, h2⟩ := pk_syn_strip hT hG hG2
  refine ⟨h1, h2.le.trans ?_⟩
  have hgn : ‖g‖ ^ 2 = ∫ p, ‖g p‖ ^ 2 ∂(muT T) := by
    have h := pk_L2_norm_sq (Lp.memLp g)
    rwa [Lp.toLp_coeFn] at h
  rw [hgn, ← integral_const_mul]
  exact integral_mono hG2I (hgI.const_mul S) hle

/-! ### Factorization and operator bounds on the box -/

/-- Factorization of a multiplier kernel through `L²` of momentum space. -/
theorem multiplier_package (T : ℝ) (hT : 0 < T) (m : Mom → ℂ) (hm : Integrable m (muT T))
    (S : ℝ) (hS0 : 0 ≤ S) (hS : ∀ p, ‖m p‖ ≤ S) :
    ∃ u v : FermiLiquid.Point → Lp ℂ 2 (muT T), Continuous u ∧ Continuous v ∧
      (∀ x y, ⟪v y, u x⟫ = ker T m (x - y)) ∧
      (∀ x, ‖u x‖ ^ 2 = ∫ p, ‖m p‖ ∂(muT T)) ∧ (∀ x, ‖v x‖ ^ 2 = ∫ p, ‖m p‖ ∂(muT T)) ∧
      (∀ g : Lp ℂ 2 (muT T), IntegrableOn (fun z => ‖(⟪g, u z⟫ : ℂ)‖ ^ 2) (strip T) ∧
        ∫ z in strip T, ‖(⟪g, u z⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2) ∧
      (∀ g : Lp ℂ 2 (muT T), IntegrableOn (fun z => ‖(⟪g, v z⟫ : ℂ)‖ ^ 2) (strip T) ∧
        ∫ z in strip T, ‖(⟪g, v z⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2) := by
  set β : Mom → ℂ := fun p => ((√‖m p‖ : ℝ) : ℂ) with hβdef
  set α : Mom → ℂ := fun p => m p / ((√‖m p‖ : ℝ) : ℂ) with hαdef
  have hβn : ∀ p, ‖β p‖ ^ 2 = ‖m p‖ := by
    intro p
    rw [hβdef]
    simp only [Complex.norm_real, Real.norm_of_nonneg (Real.sqrt_nonneg _)]
    exact Real.sq_sqrt (norm_nonneg _)
  have hαn : ∀ p, ‖α p‖ ^ 2 = ‖m p‖ := by
    intro p
    rw [hαdef]
    simp only [norm_div, Complex.norm_real, Real.norm_of_nonneg (Real.sqrt_nonneg _), div_pow,
      Real.sq_sqrt (norm_nonneg _)]
    by_cases h : ‖m p‖ = 0
    · rw [h]; simp
    · field_simp
  have hβαm : ∀ p, (starRingEnd ℂ) (β p) * α p = m p := by
    intro p
    rw [hβdef, hαdef]
    simp only [Complex.conj_ofReal]
    by_cases h : ‖m p‖ = 0
    · rw [norm_eq_zero.1 h]; simp
    · refine mul_div_cancel₀ _ ?_
      rw [Complex.ofReal_ne_zero]
      exact (Real.sqrt_pos.2 (lt_of_le_of_ne (norm_nonneg _) (Ne.symm h))).ne'
  have hβm : AEStronglyMeasurable β (muT T) :=
    (Complex.continuous_ofReal.comp Real.continuous_sqrt).comp_aestronglyMeasurable
      hm.aestronglyMeasurable.norm
  have hαm : AEStronglyMeasurable α (muT T) :=
    (hm.aestronglyMeasurable.aemeasurable.div hβm.aemeasurable).aestronglyMeasurable
  have hβ : MemLp β 2 (muT T) := by
    rw [memLp_two_iff_integrable_sq_norm hβm]
    simp_rw [hβn]
    exact hm.norm
  have hα : MemLp α 2 (muT T) := by
    rw [memLp_two_iff_integrable_sq_norm hαm]
    simp_rw [hαn]
    exact hm.norm
  refine ⟨pk_U hα, pk_U hβ, pk_U_cont hα, pk_U_cont hβ, ?_, ?_, ?_, ?_, ?_⟩
  · intro x y
    rw [pk_ker_eq hT hm, pk_U_inner]
    unfold pk_syn pk_U
    apply integral_congr_ae
    filter_upwards [(pk_twist_mem hβ y).coeFn_toLp] with p hp
    rw [hp, pk_wave_sub, ← hβαm p, map_mul]
    ring
  · intro x
    rw [pk_U_norm]
    simp_rw [hαn]
  · intro x
    rw [pk_U_norm]
    simp_rw [hβn]
  · exact pk_U_strip hT hα S fun p => (hαn p).le.trans (hS p)
  · exact pk_U_strip hT hβ S fun p => (hβn p).le.trans (hS p)

theorem pk_box_sub (T L : ℝ) : FermiLiquid.box T L ⊆ strip T := by
  intro z hz
  exact ⟨hz.1, Set.mem_univ _⟩

theorem pk_box_le_strip (T L : ℝ) {f : FermiLiquid.Point → ℝ} (hf : ∀ z, 0 ≤ f z)
    (hfi : IntegrableOn f (strip T)) :
    ∫ z in FermiLiquid.box T L, f z ≤ ∫ z in strip T, f z :=
  integral_mono_measure (Measure.restrict_mono_set volume (pk_box_sub T L))
    (Filter.Eventually.of_forall hf) hfi

theorem pk_box_meas (T L : ℝ) : MeasurableSet (FermiLiquid.box T L) := by
  unfold FermiLiquid.box
  refine measurableSet_Ico.prod ?_
  have h : {x : FermiLiquid.Space | ∀ i, |x i| ≤ L} = ⋂ i, {x : FermiLiquid.Space | |x i| ≤ L} := by
    ext x; simp
  rw [h]
  refine MeasurableSet.iInter fun i => ?_
  exact measurableSet_le (by fun_prop) measurable_const

theorem pk_box_compact (T L : ℝ) : ∃ K : Set FermiLiquid.Point, IsCompact K ∧
    FermiLiquid.box T L ⊆ K := by
  refine ⟨Set.Icc 0 (1 / T) ×ˢ Metric.closedBall 0 (3 * |L|), isCompact_Icc.prod
    (isCompact_closedBall _ _), ?_⟩
  intro z hz
  refine ⟨Set.Ico_subset_Icc_self hz.1, ?_⟩
  rw [mem_closedBall_zero_iff]
  have h : ∀ i, |z.2 i| ≤ L := hz.2
  have h1 : ‖z.2‖ ^ 2 ≤ (3 * |L|) ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq]
    calc ∑ i, ‖z.2 i‖ ^ 2 ≤ ∑ _i : Fin 3, |L| ^ 2 := by
          refine Finset.sum_le_sum fun i _ => ?_
          rw [Real.norm_eq_abs]
          exact pow_le_pow_left₀ (abs_nonneg _) ((h i).trans (le_abs_self L)) 2
      _ = 3 * |L| ^ 2 := by simp
      _ ≤ (3 * |L|) ^ 2 := by nlinarith [sq_nonneg |L|]
  exact (sq_le_sq₀ (norm_nonneg _) (by positivity)).1 h1

/-- Bounded measurable functions times continuous vectors are integrable on the box. -/
theorem pk_box_int {h : Type*} [NormedAddCommGroup h] [NormedSpace ℂ h]
    {u : FermiLiquid.Point → h} (hu : Continuous u) (T L : ℝ) {F : FermiLiquid.Point → ℂ}
    (hF : Measurable F) (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) :
    IntegrableOn (fun z => F z • u z) (FermiLiquid.box T L) := by
  obtain ⟨K, hK⟩ := hFb
  obtain ⟨C, hC, hsub⟩ := pk_box_compact T L
  have h1 : IntegrableOn u C := hu.continuousOn.integrableOn_compact hC
  refine IntegrableOn.mono_set ?_ hsub
  exact Integrable.bdd_smul h1 K hF.aestronglyMeasurable (Filter.Eventually.of_forall hK)

theorem pk_box_sq_int (T L : ℝ) {F : FermiLiquid.Point → ℂ}
    (hF : Measurable F) (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) :
    IntegrableOn (fun z => ‖F z‖ ^ 2) (FermiLiquid.box T L) := by
  obtain ⟨K, hK⟩ := hFb
  obtain ⟨C, hC, hsub⟩ := pk_box_compact T L
  refine Measure.integrableOn_of_bounded (M := K ^ 2)
    ((measure_mono hsub).trans_lt hC.measure_lt_top).ne
    (hF.norm.pow_const 2).aestronglyMeasurable ?_
  refine Filter.Eventually.of_forall fun z => ?_
  rw [Real.norm_of_nonneg (by positivity)]
  exact pow_le_pow_left₀ (norm_nonneg _) (hK z) 2

/-- Synthesis on the box. -/
theorem synth_op (T : ℝ) (hT : 0 < T) {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] (u : FermiLiquid.Point → h) (hu : Continuous u) (S : ℝ) (hS0 : 0 ≤ S)
    (hS : ∀ g : h, IntegrableOn (fun z => ‖(⟪g, u z⟫ : ℂ)‖ ^ 2) (strip T) ∧
        ∫ z in strip T, ‖(⟪g, u z⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2) (L : ℝ) (F : FermiLiquid.Point → ℂ)
    (hF : Measurable F) (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) :
    ‖∫ z in FermiLiquid.box T L, F z • u z‖ ^ 2 ≤
      S * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 := by
  set g := ∫ z in FermiLiquid.box T L, F z • u z with hg
  obtain ⟨hw1, hw2⟩ := hS g
  have hFu := pk_box_int hu T L hF hFb
  have hF2 := pk_box_sq_int T L hF hFb
  have hw1' : IntegrableOn (fun z => ‖(⟪g, u z⟫ : ℂ)‖ ^ 2) (FermiLiquid.box T L) :=
    hw1.mono_set (pk_box_sub T L)
  have hw3 : ∫ z in FermiLiquid.box T L, ‖(⟪g, u z⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2 :=
    (pk_box_le_strip T L (fun z => by positivity) hw1).trans hw2
  have h1 : ‖g‖ ^ 2 ≤ ∫ z in FermiLiquid.box T L, ‖F z‖ * ‖(⟪g, u z⟫ : ℂ)‖ := by
    have h2 : (⟪g, g⟫ : ℂ) = ∫ z in FermiLiquid.box T L, F z * ⟪g, u z⟫ := by
      have h4 := integral_inner (𝕜 := ℂ) hFu g
      rw [← hg] at h4
      rw [← h4]
      simp_rw [inner_smul_right]
    have h3 : ‖(⟪g, g⟫ : ℂ)‖ = ‖g‖ ^ 2 := by
      rw [inner_self_eq_norm_sq_to_K]
      simp
    rw [← h3, h2]
    refine (norm_integral_le_integral_norm _).trans (le_of_eq ?_)
    simp_rw [norm_mul]
  have hprod : IntegrableOn (fun z => ‖F z‖ * ‖(⟪g, u z⟫ : ℂ)‖) (FermiLiquid.box T L) := by
    have h2 := (pk_box_int (u := fun z => (⟪g, u z⟫ : ℂ)) (continuous_const.inner hu) T L
      hF hFb).norm
    simp only [smul_eq_mul, norm_mul] at h2
    exact h2
  have hA : 0 ≤ ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 := integral_nonneg fun z => by positivity
  set A := ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 with hAdef
  have key : ∀ S' : ℝ, 0 < S' → S ≤ S' → ‖g‖ ^ 2 ≤ S' * A := by
    intro S' hS' hSS'
    have h2 : ∫ z in FermiLiquid.box T L, ‖F z‖ * ‖(⟪g, u z⟫ : ℂ)‖ ≤
        ∫ z in FermiLiquid.box T L, (S' / 2 * ‖F z‖ ^ 2 + 1 / (2 * S') * ‖(⟪g, u z⟫ : ℂ)‖ ^ 2) := by
      refine integral_mono hprod ((hF2.const_mul _).add (hw1'.const_mul _)) fun z => ?_
      have h3 : S' / 2 * ‖F z‖ ^ 2 + 1 / (2 * S') * ‖(⟪g, u z⟫ : ℂ)‖ ^ 2 -
          ‖F z‖ * ‖(⟪g, u z⟫ : ℂ)‖ =
          1 / (2 * S') * (S' * ‖F z‖ - ‖(⟪g, u z⟫ : ℂ)‖) ^ 2 := by
        field_simp
        ring
      have h4 : 0 ≤ 1 / (2 * S') * (S' * ‖F z‖ - ‖(⟪g, u z⟫ : ℂ)‖) ^ 2 := by positivity
      simp only
      linarith
    rw [integral_add (hF2.const_mul _) (hw1'.const_mul _), integral_const_mul,
      integral_const_mul] at h2
    have h5 : 1 / (2 * S') * ∫ z in FermiLiquid.box T L, ‖(⟪g, u z⟫ : ℂ)‖ ^ 2 ≤
        1 / 2 * ‖g‖ ^ 2 := by
      calc 1 / (2 * S') * ∫ z in FermiLiquid.box T L, ‖(⟪g, u z⟫ : ℂ)‖ ^ 2
          ≤ 1 / (2 * S') * (S * ‖g‖ ^ 2) := by gcongr
        _ ≤ 1 / (2 * S') * (S' * ‖g‖ ^ 2) := by gcongr
        _ = 1 / 2 * ‖g‖ ^ 2 := by field_simp
    linarith
  refine le_of_forall_pos_le_add fun δ hδ => ?_
  have h2 := key (S + δ / (A + 1)) (by positivity) (by linarith [div_pos hδ (by linarith : 0 < A + 1)])
  refine h2.trans ?_
  rw [add_mul]
  have h3 : δ / (A + 1) * A ≤ δ := by
    rw [div_mul_eq_mul_div, div_le_iff₀ (by linarith)]
    nlinarith
  linarith

/-- Convolution with a multiplier kernel on the box. -/
theorem kernel_op (T : ℝ) (hT : 0 < T) (m : Mom → ℂ) (hm : Integrable m (muT T))
    (S : ℝ) (hS0 : 0 ≤ S) (hS : ∀ p, ‖m p‖ ≤ S) (L : ℝ) (F : FermiLiquid.Point → ℂ)
    (hF : Measurable F) (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) :
    ∫ x in FermiLiquid.box T L, ‖∫ z in FermiLiquid.box T L, ker T m (x - z) * F z‖ ^ 2 ≤
      S ^ 2 * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 := by
  obtain ⟨u, v, hu, hv, huv, -, -, hSu, hSv⟩ := multiplier_package T hT m hm S hS0 hS
  have hF' : Measurable fun z => (starRingEnd ℂ) (F z) := Complex.continuous_conj.measurable.comp hF
  have hFb' : ∃ K, ∀ z, ‖(starRingEnd ℂ) (F z)‖ ≤ K := by
    obtain ⟨K, hK⟩ := hFb
    exact ⟨K, fun z => by rw [RCLike.norm_conj]; exact hK z⟩
  set g := ∫ z in FermiLiquid.box T L, (starRingEnd ℂ) (F z) • v z with hg
  have hFv := pk_box_int hv T L hF' hFb'
  have h1 : ∀ x, ∫ z in FermiLiquid.box T L, ker T m (x - z) * F z = ⟪g, u x⟫ := by
    intro x
    rw [← inner_conj_symm, hg, ← integral_inner hFv, ← integral_conj]
    congr 1
    ext z
    rw [inner_smul_right, map_mul, Complex.conj_conj, inner_conj_symm, huv, mul_comm]
  simp_rw [h1]
  have h2 := synth_op T hT v hv S hS0 hSv L _ hF' hFb'
  simp_rw [RCLike.norm_conj] at h2
  have h3 : ‖g‖ ^ 2 ≤ S * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 := h2
  obtain ⟨hw1, hw2⟩ := hSu g
  calc ∫ x in FermiLiquid.box T L, ‖(⟪g, u x⟫ : ℂ)‖ ^ 2
      ≤ ∫ x in strip T, ‖(⟪g, u x⟫ : ℂ)‖ ^ 2 :=
        pk_box_le_strip T L (fun z => by positivity) hw1
    _ ≤ S * ‖g‖ ^ 2 := hw2
    _ ≤ S * (S * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2) := by gcongr
    _ = S ^ 2 * ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 := by ring

end

end FLP

/-! ### Part Prop2 -/

/-!
Momentum-space estimates for the free propagator, uniform in the temperature `0 < T ≤ 1`:
`mC_bounds` (sup, `L¹` and `L²` bounds) and `mC_derivs` (first and second momentum derivatives
and the corresponding position-space kernels).
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-! ### Frequency sums -/

/-- The weight function for the frequency sums. -/
def pe_g (y : ℝ) : ℝ := 1 / (√y * (1 + √y) ^ 2)

lemma pe_g_nonneg (y : ℝ) : 0 ≤ pe_g y := by unfold pe_g; positivity

/-- One telescoping step. -/
lemma pe_g_step {a b : ℝ} (ha : 0 ≤ a) (hab : a < b) :
    (b - a) * pe_g b ≤ 2 * (1 / (1 + √a) - 1 / (1 + √b)) := by
  have hb : 0 < b := lt_of_le_of_lt ha hab
  have hs : 0 ≤ √a := Real.sqrt_nonneg a
  have ht : 0 < √b := Real.sqrt_pos.2 hb
  have hst : √a ≤ √b := Real.sqrt_le_sqrt hab.le
  have e1 : b - a = (√b - √a) * (√b + √a) := by
    have h1 := Real.sq_sqrt ha
    have h2 := Real.sq_sqrt hb.le
    nlinarith
  have e2 : 2 * (1 / (1 + √a) - 1 / (1 + √b))
      = 2 * (√b - √a) / ((1 + √a) * (1 + √b)) := by
    field_simp
    ring
  rw [e1, e2, pe_g, mul_one_div, div_le_div_iff₀ (by positivity) (by positivity)]
  have h3 : 0 ≤ √b - √a := by linarith
  have h4 : (√b + √a) * (1 + √a) ≤ 2 * √b * (1 + √b) := by nlinarith
  have h5 : 0 ≤ (√b - √a) * (1 + √b) := by positivity
  nlinarith [mul_le_mul_of_nonneg_left h4 h5]

lemma pe_sum_g_range {h : ℝ} (hh : 0 < h) (N : ℕ) :
    ∑ i ∈ Finset.range N, h * pe_g (h * (2 * i + 1)) ≤
      2 * (1 - 1 / (1 + √(h * (2 * N)))) := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ]
    have h1 := pe_g_step (a := h * (2 * N)) (b := h * (2 * N + 1)) (by positivity)
      (by nlinarith)
    have h2 : √(h * (2 * N + 1)) ≤ √(h * (2 * ((N + 1 : ℕ) : ℝ))) :=
      Real.sqrt_le_sqrt (by push_cast; nlinarith)
    have h3 : 1 / (1 + √(h * (2 * ((N + 1 : ℕ) : ℝ)))) ≤ 1 / (1 + √(h * (2 * N + 1))) := by
      apply one_div_le_one_div_of_le (by positivity)
      linarith
    have h4 : h * (2 * N + 1) - h * (2 * N) = h := by ring
    rw [h4] at h1
    linarith

/-- Reduction of a sum over all odd multiples of `h` to the positive ones. -/
lemma pe_sum_int {f : ℝ → ℝ} (hf : ∀ y, 0 ≤ f y) {c h : ℝ} (hh : 0 < h)
    (hb : ∀ N : ℕ, ∑ i ∈ Finset.range N, f (h * (2 * i + 1)) ≤ c) :
    Summable (fun n : ℤ => f |h * (2 * n + 1)|) ∧
      ∑' n : ℤ, f |h * (2 * n + 1)| ≤ 2 * c := by
  have hs : Summable (fun n : ℕ => f (h * (2 * n + 1))) :=
    summable_of_sum_range_le (fun n => hf _) hb
  have ht : ∑' n : ℕ, f (h * (2 * n + 1)) ≤ c :=
    Real.tsum_le_of_sum_range_le (fun n => hf _) hb
  have e1 : (fun n : ℕ => f |h * (2 * ((n : ℤ) : ℝ) + 1)|) = fun n : ℕ => f (h * (2 * n + 1)) := by
    funext n
    rw [abs_of_nonneg (by push_cast; positivity)]
    push_cast
    rfl
  have e2 : (fun n : ℕ => f |h * (2 * ((-((n : ℤ) + 1) : ℤ) : ℝ) + 1)|) =
      fun n : ℕ => f (h * (2 * n + 1)) := by
    funext n
    have : h * (2 * ((-((n : ℤ) + 1) : ℤ) : ℝ) + 1) = -(h * (2 * n + 1)) := by
      push_cast; ring
    rw [this, abs_neg, abs_of_nonneg (by positivity)]
  have s1 : Summable (fun n : ℕ => f |h * (2 * ((n : ℤ) : ℝ) + 1)|) := by rw [e1]; exact hs
  have s2 : Summable (fun n : ℕ => f |h * (2 * ((-((n : ℤ) + 1) : ℤ) : ℝ) + 1)|) := by
    rw [e2]; exact hs
  refine ⟨Summable.of_nat_of_neg_add_one (f := fun n : ℤ => f |h * (2 * n + 1)|) s1 s2, ?_⟩
  rw [tsum_of_nat_of_neg_add_one (f := fun n : ℤ => f |h * (2 * n + 1)|) s1 s2, e1, e2]
  linarith

/-- The frequency sum of `pe_g`, uniformly in the temperature. -/
lemma pe_sum_g {T : ℝ} (hT : 0 < T) :
    Summable (fun n : ℤ => T * pe_g |FermiLiquid.freq T n|) ∧
      ∑' n : ℤ, T * pe_g |FermiLiquid.freq T n| ≤ 2 := by
  have hh : 0 < Real.pi * T := by positivity
  have key : ∀ N : ℕ, ∑ i ∈ Finset.range N,
      (fun y => T * pe_g y) (Real.pi * T * (2 * i + 1)) ≤ 1 := by
    intro N
    have h1 := pe_sum_g_range hh N
    have h2 : (0 : ℝ) ≤ 1 / (1 + √(Real.pi * T * (2 * N))) := by positivity
    have h3 : ∑ i ∈ Finset.range N, Real.pi * T * pe_g (Real.pi * T * (2 * i + 1)) =
        Real.pi * ∑ i ∈ Finset.range N, T * pe_g (Real.pi * T * (2 * i + 1)) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => by ring
    rw [h3] at h1
    have h4 := Real.pi_gt_three
    have h5 : 0 ≤ ∑ i ∈ Finset.range N, T * pe_g (Real.pi * T * (2 * i + 1)) :=
      Finset.sum_nonneg fun i _ => mul_nonneg hT.le (pe_g_nonneg _)
    show ∑ i ∈ Finset.range N, T * pe_g (Real.pi * T * (2 * i + 1)) ≤ 1
    nlinarith
  have := pe_sum_int (f := fun y => T * pe_g y) (fun y => mul_nonneg hT.le (pe_g_nonneg _))
    hh key
  simpa [FermiLiquid.freq] using this

/-- Telescoping step for the power `-3/2`. -/
lemma pe_q_step {a b : ℝ} (ha : 0 < a) (hab : a < b) :
    (b - a) / (2 * (b * √b)) ≤ 1 / √a - 1 / √b := by
  have hb : 0 < b := ha.trans hab
  have hs : 0 < √a := Real.sqrt_pos.2 ha
  have ht : 0 < √b := Real.sqrt_pos.2 hb
  have hst : √a ≤ √b := Real.sqrt_le_sqrt hab.le
  have h2 : √b ^ 2 = b := Real.sq_sqrt hb.le
  have e1 : b - a = (√b - √a) * (√b + √a) := by
    have h1 := Real.sq_sqrt ha.le
    nlinarith
  have e2 : 1 / √a - 1 / √b = (√b - √a) / (√a * √b) := by
    field_simp
  have e3 : 2 * (b * √b) = 2 * √b ^ 3 := by
    rw [pow_succ, h2]
  rw [e1, e2, e3, div_le_div_iff₀ (by positivity) (by positivity)]
  have h3 : 0 ≤ √b - √a := by linarith
  have h4 : (√b + √a) * (√a * √b) ≤ 2 * √b ^ 3 := by
    have h5 : (√b + √a) * √a ≤ 2 * √b ^ 2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right h5 ht.le]
  nlinarith [mul_le_mul_of_nonneg_left h4 h3]

lemma pe_sum_q_range (N : ℕ) :
    ∑ i ∈ Finset.range (N + 1), 1 / ((2 * (i : ℝ) + 1) * √(2 * i + 1)) ≤
      2 - 1 / √(2 * N + 1) := by
  induction N with
  | zero => norm_num
  | succ N ih =>
    rw [Finset.sum_range_succ]
    have h1 := pe_q_step (a := 2 * (N : ℝ) + 1) (b := 2 * ((N + 1 : ℕ) : ℝ) + 1)
      (by positivity) (by push_cast; linarith)
    have h2 : (2 * ((N + 1 : ℕ) : ℝ) + 1 - (2 * (N : ℝ) + 1)) /
        (2 * ((2 * ((N + 1 : ℕ) : ℝ) + 1) * √(2 * ((N + 1 : ℕ) : ℝ) + 1))) =
        1 / ((2 * ((N + 1 : ℕ) : ℝ) + 1) * √(2 * ((N + 1 : ℕ) : ℝ) + 1)) := by
      have : (2 * ((N + 1 : ℕ) : ℝ) + 1 - (2 * (N : ℝ) + 1)) = 2 := by push_cast; ring
      rw [this, div_mul_eq_div_div, div_self (by norm_num : (2 : ℝ) ≠ 0)]
    rw [h2] at h1
    linarith

lemma pe_sum_q_le (N : ℕ) :
    ∑ i ∈ Finset.range N, 1 / ((2 * (i : ℝ) + 1) * √(2 * i + 1)) ≤ 2 := by
  cases N with
  | zero => simp
  | succ N =>
    have h1 := pe_sum_q_range N
    have h2 : 0 ≤ 1 / √(2 * (N : ℝ) + 1) := by positivity
    linarith

/-- The frequency sum of the power `-3/2`. -/
lemma pe_sum_q {T : ℝ} (hT : 0 < T) :
    Summable (fun n : ℤ => T * (|FermiLiquid.freq T n| * √|FermiLiquid.freq T n|)⁻¹) ∧
      ∑' n : ℤ, T * (|FermiLiquid.freq T n| * √|FermiLiquid.freq T n|)⁻¹ ≤ 2 / √T := by
  have hh : 0 < Real.pi * T := by positivity
  have hsT : 0 < √T := Real.sqrt_pos.2 hT
  have hsh : 0 < √(Real.pi * T) := Real.sqrt_pos.2 hh
  have hle : √T ≤ √(Real.pi * T) :=
    Real.sqrt_le_sqrt (by nlinarith [Real.pi_gt_three])
  have key : ∀ N : ℕ, ∑ i ∈ Finset.range N,
      (fun y => T * (y * √y)⁻¹) (Real.pi * T * (2 * i + 1)) ≤ 1 / √T := by
    intro N
    have h1 : ∀ i : ℕ, (fun y => T * (y * √y)⁻¹) (Real.pi * T * (2 * i + 1)) =
        T / (Real.pi * T * √(Real.pi * T)) * (1 / ((2 * (i : ℝ) + 1) * √(2 * i + 1))) := by
      intro i
      show T * (Real.pi * T * (2 * i + 1) * √(Real.pi * T * (2 * i + 1)))⁻¹ = _
      rw [Real.sqrt_mul hh.le]
      have h2 : 0 < √(2 * (i : ℝ) + 1) := Real.sqrt_pos.2 (by positivity)
      field_simp
    rw [Finset.sum_congr rfl fun i _ => h1 i, ← Finset.mul_sum]
    have h3 : T / (Real.pi * T * √(Real.pi * T)) ≤ 1 / (3 * √T) := by
      have : T / (Real.pi * T * √(Real.pi * T)) = 1 / (Real.pi * √(Real.pi * T)) := by
        field_simp
      rw [this]
      apply one_div_le_one_div_of_le (by positivity)
      have := Real.pi_gt_three
      nlinarith
    calc T / (Real.pi * T * √(Real.pi * T)) *
          ∑ i ∈ Finset.range N, 1 / ((2 * (i : ℝ) + 1) * √(2 * i + 1))
        ≤ 1 / (3 * √T) * 2 :=
          mul_le_mul h3 (pe_sum_q_le N) (Finset.sum_nonneg fun i _ => by positivity)
            (by positivity)
      _ ≤ 1 / √T := by
          rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) hsT]
          nlinarith
  have := pe_sum_int (f := fun y => T * (|y| * √|y|)⁻¹) (fun y => by positivity) hh
    (c := 1 / √T) (by
      intro N
      refine le_trans (le_of_eq (Finset.sum_congr rfl fun i _ => ?_)) (key N)
      show T * (|Real.pi * T * (2 * i + 1)| * √|Real.pi * T * (2 * i + 1)|)⁻¹ =
        T * (Real.pi * T * (2 * i + 1) * √(Real.pi * T * (2 * i + 1)))⁻¹
      rw [abs_of_nonneg (by positivity)])
  have e : 2 * (1 / √T) = 2 / √T := by ring
  rw [e] at this
  simpa [FermiLiquid.freq] using this

/-- Comparison of `y^{-1/2} exp (-y²)` with the weight. -/
lemma pe_exp_le_g {y : ℝ} (hy : 0 < y) : (√y)⁻¹ * Real.exp (-y ^ 2) ≤ 4 * pe_g y := by
  have hs : 0 < √y := Real.sqrt_pos.2 hy
  have h0 : √y ^ 2 = y := Real.sq_sqrt hy.le
  have h1 : (1 + √y) ^ 2 ≤ 4 * Real.exp (y ^ 2) := by
    have h2 : y ^ 2 + 1 ≤ Real.exp (y ^ 2) := Real.add_one_le_exp _
    nlinarith [sq_nonneg (√y - 1), sq_nonneg (y - 1)]
  rw [Real.exp_neg, pe_g, ← mul_inv, mul_one_div, inv_eq_one_div,
    div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left h1 hs.le]

/-- Comparison of `exp (-y²/2)` with the weight. -/
lemma pe_exp_half_le_g {y : ℝ} (hy : 0 < y) : Real.exp (-(y ^ 2 / 2)) ≤ 4 * pe_g y := by
  have hs : 0 < √y := Real.sqrt_pos.2 hy
  have h0 : √y ^ 2 = y := Real.sq_sqrt hy.le
  have h1 : √y * (1 + √y) ^ 2 ≤ 4 * Real.exp (y ^ 2 / 2) := by
    have h2 : y ^ 2 / 2 + 1 ≤ Real.exp (y ^ 2 / 2) := Real.add_one_le_exp _
    have h3 : (1 + √y) ^ 2 ≤ 2 * (1 + y) := by nlinarith [sq_nonneg (√y - 1)]
    have h4 : 2 * √y ≤ 1 + y := by nlinarith [sq_nonneg (√y - 1)]
    have h5 : √y * (1 + √y) ^ 2 ≤ √y * (2 * (1 + y)) := mul_le_mul_of_nonneg_left h3 hs.le
    have h6 : 2 * √y * (1 + y) ≤ (1 + y) * (1 + y) :=
      mul_le_mul_of_nonneg_right h4 (by positivity)
    nlinarith [sq_nonneg (y - 1)]
  rw [Real.exp_neg, pe_g, mul_one_div, inv_eq_one_div,
    div_le_div_iff₀ (by positivity) (by positivity)]
  linarith

lemma pe_freq_abs {T : ℝ} (hT : 0 < T) (n : ℤ) : Real.pi * T ≤ |FermiLiquid.freq T n| := by
  have hh : 0 < Real.pi * T := by positivity
  rw [FermiLiquid.freq, abs_mul, abs_of_pos hh]
  have h1 : (1 : ℝ) ≤ |2 * (n : ℝ) + 1| := by
    have h2 : (1 : ℤ) ≤ |2 * n + 1| := Int.one_le_abs (by omega)
    have h3 : ((|2 * n + 1| : ℤ) : ℝ) = |2 * (n : ℝ) + 1| := by push_cast; rfl
    rw [← h3]
    exact_mod_cast h2
  nlinarith

lemma pe_freq_abs_pos {T : ℝ} (hT : 0 < T) (n : ℤ) : 0 < |FermiLiquid.freq T n| :=
  lt_of_lt_of_le (by positivity) (pe_freq_abs hT n)

/-- The frequency sum in the `L¹` bound. -/
lemma pe_sum_1 {T : ℝ} (hT : 0 < T) :
    Summable (fun n : ℤ => T * ((√|FermiLiquid.freq T n|)⁻¹ *
        Real.exp (-FermiLiquid.freq T n ^ 2))) ∧
      ∑' n : ℤ, T * ((√|FermiLiquid.freq T n|)⁻¹ *
        Real.exp (-FermiLiquid.freq T n ^ 2)) ≤ 8 := by
  obtain ⟨h1, h2⟩ := pe_sum_g hT
  have h3 : ∀ n : ℤ, T * ((√|FermiLiquid.freq T n|)⁻¹ *
      Real.exp (-FermiLiquid.freq T n ^ 2)) ≤ 4 * (T * pe_g |FermiLiquid.freq T n|) := by
    intro n
    have h4 := pe_exp_le_g (pe_freq_abs_pos hT n)
    rw [sq_abs] at h4
    nlinarith [mul_le_mul_of_nonneg_left h4 hT.le]
  have h5 : Summable (fun n : ℤ => T * ((√|FermiLiquid.freq T n|)⁻¹ *
      Real.exp (-FermiLiquid.freq T n ^ 2))) :=
    Summable.of_nonneg_of_le (fun n => by positivity) h3 (h1.mul_left 4)
  refine ⟨h5, (h5.tsum_le_tsum h3 (h1.mul_left 4)).trans ?_⟩
  rw [tsum_mul_left]
  linarith

/-- The frequency sum in the bounds on the derivatives. -/
lemma pe_sum_3 {T : ℝ} (hT : 0 < T) :
    Summable (fun n : ℤ => T * Real.exp (-(FermiLiquid.freq T n ^ 2 / 2))) ∧
      ∑' n : ℤ, T * Real.exp (-(FermiLiquid.freq T n ^ 2 / 2)) ≤ 8 := by
  obtain ⟨h1, h2⟩ := pe_sum_g hT
  have h3 : ∀ n : ℤ, T * Real.exp (-(FermiLiquid.freq T n ^ 2 / 2)) ≤
      4 * (T * pe_g |FermiLiquid.freq T n|) := by
    intro n
    have h4 := pe_exp_half_le_g (pe_freq_abs_pos hT n)
    rw [sq_abs] at h4
    nlinarith [mul_le_mul_of_nonneg_left h4 hT.le]
  have h5 : Summable (fun n : ℤ => T * Real.exp (-(FermiLiquid.freq T n ^ 2 / 2))) :=
    Summable.of_nonneg_of_le (fun n => by positivity) h3 (h1.mul_left 4)
  refine ⟨h5, (h5.tsum_le_tsum h3 (h1.mul_left 4)).trans ?_⟩
  rw [tsum_mul_left]
  linarith

/-! ### Energy integrals and pointwise bounds -/

/-- An integrable inverse square root singularity on the line. -/
lemma pe_int_line : Integrable (fun x : ℝ => (√|x|)⁻¹ * Real.exp (-(1 / 2) * x ^ 2)) := by
  have h0 : Integrable fun x : ℝ => x ^ (-(1 / 2) : ℝ) * Real.exp (-(1 / 2) * x ^ 2) :=
    integrable_rpow_mul_exp_neg_mul_sq (by norm_num) (by norm_num)
  have h1 := h0.comp_neg
  have h2 := h0.norm.add h1.norm
  refine h2.mono' (by fun_prop) (Filter.Eventually.of_forall fun x => ?_)
  have key : ∀ y : ℝ, 0 ≤ y → (√|y|)⁻¹ = y ^ (-(1 / 2) : ℝ) := by
    intro y hy
    rw [abs_of_nonneg hy, Real.rpow_neg hy, ← Real.sqrt_eq_rpow]
  simp only [Pi.add_apply]
  rcases le_total 0 x with hx | hx
  · rw [key x hx]
    exact le_add_of_nonneg_right (norm_nonneg _)
  · have h3 : (√|x|)⁻¹ = (-x) ^ (-(1 / 2) : ℝ) := by
      rw [← key (-x) (by linarith), abs_neg]
    rw [h3]
    have h4 : (-x) ^ 2 = x ^ 2 := by ring
    rw [h4]
    exact le_add_of_nonneg_left (norm_nonneg _)

lemma pe_finrank : Module.finrank ℝ FermiLiquid.Space - 1 = 2 := by simp

/-- The energy integral in the `L¹` bound. -/
lemma pe_int_e : Integrable (fun k : FermiLiquid.Space =>
    (√|FermiLiquid.disp k|)⁻¹ * Real.exp (-FermiLiquid.disp k ^ 2)) := by
  have h0 := integrable_fun_norm_addHaar (E := FermiLiquid.Space) (F := ℝ) volume
    (f := fun r : ℝ => (√|r ^ 2 - 1|)⁻¹ * Real.exp (-(r ^ 2 - 1) ^ 2))
  refine h0.2 ?_
  rw [pe_finrank]
  have h1 : Integrable (fun r : ℝ => 2 * ((√|r - 1|)⁻¹ * Real.exp (-(1 / 2) * (r - 1) ^ 2))) :=
    (pe_int_line.comp_sub_right 1).const_mul 2
  refine h1.integrableOn.mono' (by fun_prop) ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun r hr => ?_)
  have hr0 : 0 < r := hr
  have hfac : |r ^ 2 - 1| = |r - 1| * (r + 1) := by
    have : r ^ 2 - 1 = (r - 1) * (r + 1) := by ring
    rw [this, abs_mul, abs_of_pos (by linarith : 0 < r + 1)]
  have h2 : (√|r ^ 2 - 1|)⁻¹ ≤ (√|r - 1|)⁻¹ := by
    rcases eq_or_ne r 1 with rfl | hne
    · simp
    · have h3 : 0 < |r - 1| := abs_pos.2 (sub_ne_zero.2 hne)
      apply inv_anti₀ (Real.sqrt_pos.2 h3)
      apply Real.sqrt_le_sqrt
      rw [hfac]
      nlinarith
  have h4 : r ^ 2 * Real.exp (-(r ^ 2 - 1) ^ 2) ≤ 2 * Real.exp (-(1 / 2) * (r - 1) ^ 2) := by
    have h5 : Real.exp (-(r ^ 2 - 1) ^ 2) =
        Real.exp (-((r ^ 2 - 1) ^ 2 / 2)) * Real.exp (-((r ^ 2 - 1) ^ 2 / 2)) := by
      rw [← Real.exp_add]; congr 1; ring
    have h6 : r ^ 2 * Real.exp (-((r ^ 2 - 1) ^ 2 / 2)) ≤ 2 := by
      rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)]
      have h7 := Real.add_one_le_exp ((r ^ 2 - 1) ^ 2 / 2)
      nlinarith [sq_nonneg (r ^ 2 - 1 - 1)]
    have h8 : Real.exp (-((r ^ 2 - 1) ^ 2 / 2)) ≤ Real.exp (-(1 / 2) * (r - 1) ^ 2) := by
      apply Real.exp_le_exp.2
      have h9 : (r ^ 2 - 1) ^ 2 = (r - 1) ^ 2 * (r + 1) ^ 2 := by ring
      have h10 : 1 ≤ (r + 1) ^ 2 := by nlinarith
      have h11 := mul_le_mul_of_nonneg_left h10 (sq_nonneg (r - 1))
      rw [h9]
      linarith
    rw [h5, ← mul_assoc]
    exact mul_le_mul h6 h8 (Real.exp_pos _).le (by norm_num)
  rw [Real.norm_of_nonneg (by positivity), smul_eq_mul]
  calc r ^ 2 * ((√|r ^ 2 - 1|)⁻¹ * Real.exp (-(r ^ 2 - 1) ^ 2))
      = (√|r ^ 2 - 1|)⁻¹ * (r ^ 2 * Real.exp (-(r ^ 2 - 1) ^ 2)) := by ring
    _ ≤ (√|r - 1|)⁻¹ * (2 * Real.exp (-(1 / 2) * (r - 1) ^ 2)) :=
        mul_le_mul h2 h4 (by positivity) (by positivity)
    _ = 2 * ((√|r - 1|)⁻¹ * Real.exp (-(1 / 2) * (r - 1) ^ 2)) := by ring

/-- The energy integral in the bounds on the derivatives. -/
lemma pe_int_e3 : Integrable (fun k : FermiLiquid.Space =>
    Real.exp (-(FermiLiquid.disp k ^ 2 / 2))) := by
  have h0 := GaussianFourier.integrable_cexp_neg_mul_sq_norm_add (V := FermiLiquid.Space)
    (b := 1) (by simp) 0 0
  have h1 := h0.norm.const_mul (Real.exp (3 / 2))
  refine h1.mono' ?_ (Filter.Eventually.of_forall fun k => ?_)
  · unfold FermiLiquid.disp
    fun_prop
  · rw [Real.norm_of_nonneg (Real.exp_pos _).le, Complex.norm_exp, ← Real.exp_add]
    apply Real.exp_le_exp.2
    have h2 : (-1 * ((‖k‖ : ℝ) : ℂ) ^ 2 + 0 * ((inner ℝ (0 : FermiLiquid.Space) k : ℝ) : ℂ)).re =
        -‖k‖ ^ 2 := by
      rw [zero_mul, add_zero, ← Complex.ofReal_pow, neg_one_mul, Complex.neg_re,
        Complex.ofReal_re]
    rw [h2, FermiLiquid.disp]
    nlinarith [sq_nonneg (‖k‖ ^ 2 - 1 - 1)]

/-- The Fermi surface is a null set. -/
lemma pe_disp_ae : ∀ᵐ k : FermiLiquid.Space, FermiLiquid.disp k ≠ 0 := by
  have h0 : volume (Metric.sphere (0 : FermiLiquid.Space) 1) = 0 :=
    Measure.addHaar_sphere volume 0 1
  rw [ae_iff]
  refine measure_mono_null (fun k hk => ?_) h0
  have h1 : FermiLiquid.disp k = 0 := not_not.1 hk
  rw [FermiLiquid.disp] at h1
  rw [mem_sphere_zero_iff_norm]
  nlinarith [norm_nonneg k]

/-- Domination by a product of a summable and an integrable function. -/
lemma pe_prod {E : Type*} [NormedAddCommGroup E] {T : ℝ} (hT : 0 < T) {f : Mom → E}
    (hf : AEStronglyMeasurable f (muT T)) {a : ℤ → ℝ} {b : FermiLiquid.Space → ℝ}
    (ha : Summable a) (hb : Integrable b)
    (hab : ∀ n k, FermiLiquid.disp k ≠ 0 → ‖f (n, k)‖ ≤ a n * b k) :
    Integrable f (muT T) ∧
      ∫ p, ‖f p‖ ∂(muT T) ≤ T / (2 * Real.pi) ^ 3 * ((∑' n, a n) * ∫ k, b k) := by
  have hc : 0 ≤ T / (2 * Real.pi) ^ 3 := by positivity
  have ha1 : Integrable a (Measure.count : Measure ℤ) := by
    rw [integrable_count_iff]
    exact ha.norm
  have h1 : Integrable (fun p : Mom => a p.1 * b p.2)
      ((Measure.count : Measure ℤ).prod volume) := ha1.mul_prod hb
  have h2 : Integrable (fun p : Mom => a p.1 * b p.2) (muT T) :=
    h1.smul_measure ENNReal.ofReal_ne_top
  have h3 : ∀ᵐ p : Mom ∂((Measure.count : Measure ℤ).prod volume),
      ‖f p‖ ≤ a p.1 * b p.2 := by
    have h4 := (Measure.quasiMeasurePreserving_snd (μ := (Measure.count : Measure ℤ))
      (ν := (volume : Measure FermiLiquid.Space))).ae pe_disp_ae
    filter_upwards [h4] with p hp
    exact hab p.1 p.2 hp
  have h5 : ∀ᵐ p : Mom ∂(muT T), ‖f p‖ ≤ a p.1 * b p.2 :=
    Measure.ae_smul_measure h3 _
  refine ⟨h2.mono' hf h5, ?_⟩
  have h6 := integral_mono_ae (h2.mono' hf h5).norm h2 h5
  refine h6.trans (le_of_eq ?_)
  rw [muT, integral_smul_measure, integral_prod_mul, ENNReal.toReal_ofReal hc, smul_eq_mul,
    integral_countable ha1]
  congr 2
  refine tsum_congr fun n => ?_
  simp

/-- The same, with a uniform bound on the frequency sum. -/
lemma pe_prod' {E : Type*} [NormedAddCommGroup E] {T : ℝ} (hT : 0 < T) {f : Mom → E}
    (hf : AEStronglyMeasurable f (muT T)) {a : ℤ → ℝ} {b : FermiLiquid.Space → ℝ} {S : ℝ}
    (ha : Summable fun n => T * a n) (hS0 : 0 ≤ S) (hS : ∑' n, T * a n ≤ S)
    (hb : Integrable b) (hb0 : ∀ k, 0 ≤ b k)
    (hab : ∀ n k, FermiLiquid.disp k ≠ 0 → ‖f (n, k)‖ ≤ a n * b k) :
    Integrable f (muT T) ∧ ∫ p, ‖f p‖ ∂(muT T) ≤ S * ∫ k, b k := by
  obtain ⟨h1, h2⟩ := pe_prod hT hf ((summable_mul_left_iff hT.ne').1 ha) hb hab
  refine ⟨h1, h2.trans ?_⟩
  have h3 : 0 ≤ ∫ k, b k := integral_nonneg hb0
  have h4 : (1 : ℝ) ≤ (2 * Real.pi) ^ 3 := one_le_pow₀ (by linarith [Real.pi_gt_three])
  rw [tsum_mul_left] at hS
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity), ← mul_assoc]
  calc T * (∑' n, a n) * ∫ k, b k ≤ S * ∫ k, b k := mul_le_mul_of_nonneg_right hS h3
    _ ≤ S * (∫ k, b k) * (2 * Real.pi) ^ 3 := le_mul_of_one_le_right (mul_nonneg hS0 h3) h4

lemma pe_den_ge_w (w e : ℝ) : |w| ≤ ‖Complex.I * (w : ℂ) - (e : ℂ)‖ := by
  simpa using Complex.abs_im_le_norm (Complex.I * (w : ℂ) - (e : ℂ))

lemma pe_den_ge_e (w e : ℝ) : |e| ≤ ‖Complex.I * (w : ℂ) - (e : ℂ)‖ := by
  simpa using Complex.abs_re_le_norm (Complex.I * (w : ℂ) - (e : ℂ))

lemma pe_den_ne {w : ℝ} (hw : w ≠ 0) (e : ℝ) : Complex.I * (w : ℂ) - (e : ℂ) ≠ 0 :=
  norm_pos_iff.1 (lt_of_lt_of_le (abs_pos.2 hw) (pe_den_ge_w w e))

lemma pe_freq_ne {T : ℝ} (hT : 0 < T) (n : ℤ) : FermiLiquid.freq T n ≠ 0 :=
  abs_pos.1 (pe_freq_abs_pos hT n)

lemma pe_cont_freq (T : ℝ) : Continuous (fun p : Mom => FermiLiquid.freq T p.1) :=
  (continuous_of_discreteTopology (f := fun n : ℤ => FermiLiquid.freq T n)).comp continuous_fst

lemma pe_cont_disp : Continuous (fun p : Mom => FermiLiquid.disp p.2) := by
  unfold FermiLiquid.disp
  fun_prop

lemma pe_cont_mC {T : ℝ} (hT : 0 < T) : Continuous (mC T) := by
  have h1 := pe_cont_freq T
  have h2 := pe_cont_disp
  unfold mC FermiLiquid.freeHat
  refine Continuous.div (by fun_prop) (by fun_prop) fun p => pe_den_ne (pe_freq_ne hT _) _

lemma pe_norm_mC (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) : ‖mC T (n, k)‖ =
    Real.exp (-(FermiLiquid.freq T n ^ 2 + FermiLiquid.disp k ^ 2)) /
      ‖Complex.I * (FermiLiquid.freq T n : ℂ) - (FermiLiquid.disp k : ℂ)‖ := by
  rw [mC, FermiLiquid.freeHat, norm_div, Complex.norm_real,
    Real.norm_of_nonneg (Real.exp_pos _).le]

/-- The sup bound. -/
lemma pe_mC_sup {T : ℝ} (hT : 0 < T) (p : Mom) : ‖mC T p‖ ≤ 1 / T := by
  obtain ⟨n, k⟩ := p
  have h1 := pe_den_ge_w (FermiLiquid.freq T n) (FermiLiquid.disp k)
  have h2 := pe_freq_abs hT n
  have h3 : T ≤ Real.pi * T := by nlinarith [Real.pi_gt_three]
  rw [pe_norm_mC]
  apply div_le_div₀ zero_le_one _ hT (h3.trans (h2.trans h1))
  apply Real.exp_le_one_iff.2
  nlinarith [sq_nonneg (FermiLiquid.freq T n), sq_nonneg (FermiLiquid.disp k)]

/-- The pointwise bound for the `L¹` norm. -/
lemma pe_mC_le1 {T : ℝ} (hT : 0 < T) (n : ℤ) (k : FermiLiquid.Space)
    (hk : FermiLiquid.disp k ≠ 0) : ‖mC T (n, k)‖ ≤
      ((√|FermiLiquid.freq T n|)⁻¹ * Real.exp (-FermiLiquid.freq T n ^ 2)) *
        ((√|FermiLiquid.disp k|)⁻¹ * Real.exp (-FermiLiquid.disp k ^ 2)) := by
  have h1 := pe_den_ge_w (FermiLiquid.freq T n) (FermiLiquid.disp k)
  have h2 := pe_den_ge_e (FermiLiquid.freq T n) (FermiLiquid.disp k)
  have h3 := pe_freq_abs_pos hT n
  have h4 : 0 < |FermiLiquid.disp k| := abs_pos.2 hk
  rw [pe_norm_mC]
  set w := FermiLiquid.freq T n
  set e := FermiLiquid.disp k
  set D := ‖Complex.I * (w : ℂ) - (e : ℂ)‖
  have h5 : √|w| * √|e| ≤ D := by
    have h6 : √|w| ≤ √D := Real.sqrt_le_sqrt h1
    have h7 : √|e| ≤ √D := Real.sqrt_le_sqrt h2
    calc √|w| * √|e| ≤ √D * √D := mul_le_mul h6 h7 (by positivity) (by positivity)
      _ = D := Real.mul_self_sqrt (h3.le.trans h1)
  have h8 : 0 < √|w| := Real.sqrt_pos.2 h3
  have h9 : 0 < √|e| := Real.sqrt_pos.2 h4
  have h10 : Real.exp (-(w ^ 2 + e ^ 2)) = Real.exp (-w ^ 2) * Real.exp (-e ^ 2) := by
    rw [← Real.exp_add]; congr 1; ring
  rw [h10, div_eq_mul_inv]
  calc Real.exp (-w ^ 2) * Real.exp (-e ^ 2) * D⁻¹
      ≤ Real.exp (-w ^ 2) * Real.exp (-e ^ 2) * (√|w| * √|e|)⁻¹ :=
        mul_le_mul_of_nonneg_left (inv_anti₀ (by positivity) h5) (by positivity)
    _ = _ := by rw [mul_inv]; ring

/-- The pointwise bound for the `L²` norm. -/
lemma pe_mC_le2 {T : ℝ} (hT : 0 < T) (n : ℤ) (k : FermiLiquid.Space)
    (hk : FermiLiquid.disp k ≠ 0) : ‖mC T (n, k)‖ ^ 2 ≤
      (|FermiLiquid.freq T n| * √|FermiLiquid.freq T n|)⁻¹ *
        ((√|FermiLiquid.disp k|)⁻¹ * Real.exp (-FermiLiquid.disp k ^ 2)) := by
  have h1 := pe_den_ge_w (FermiLiquid.freq T n) (FermiLiquid.disp k)
  have h2 := pe_mC_le1 hT n k hk
  have h3 := pe_freq_abs_pos hT n
  have h4 : ‖mC T (n, k)‖ ≤ |FermiLiquid.freq T n|⁻¹ := by
    rw [pe_norm_mC, inv_eq_one_div]
    apply div_le_div₀ zero_le_one _ h3 h1
    apply Real.exp_le_one_iff.2
    nlinarith [sq_nonneg (FermiLiquid.freq T n), sq_nonneg (FermiLiquid.disp k)]
  have h5 : Real.exp (-FermiLiquid.freq T n ^ 2) ≤ 1 := by
    apply Real.exp_le_one_iff.2
    nlinarith [sq_nonneg (FermiLiquid.freq T n)]
  have h6 : ‖mC T (n, k)‖ ≤ (√|FermiLiquid.freq T n|)⁻¹ *
      ((√|FermiLiquid.disp k|)⁻¹ * Real.exp (-FermiLiquid.disp k ^ 2)) := by
    refine h2.trans (mul_le_mul_of_nonneg_right ?_ (by positivity))
    exact mul_le_of_le_one_right (by positivity) h5
  rw [pow_two, mul_inv, mul_assoc]
  exact mul_le_mul h4 h6 (norm_nonneg _) (by positivity)

/-! ### The first theorem -/

/-- Bounds on the free propagator in momentum space, uniform in the temperature. -/
theorem mC_bounds : ∃ B₀ : ℝ, 1 ≤ B₀ ∧ ∀ T ∈ Set.Ioc (0 : ℝ) 1,
    Integrable (mC T) (muT T) ∧ MemLp (mC T) 2 (muT T) ∧ (∀ p, ‖mC T p‖ ≤ B₀ / T) ∧
    ∫ p, ‖mC T p‖ ∂(muT T) ≤ B₀ ∧ ∫ p, ‖mC T p‖ ^ 2 ∂(muT T) ≤ B₀ / √T := by
  set J : ℝ := ∫ k : FermiLiquid.Space,
    (√|FermiLiquid.disp k|)⁻¹ * Real.exp (-FermiLiquid.disp k ^ 2) with hJ
  have hJ0 : 0 ≤ J := integral_nonneg fun k => by positivity
  refine ⟨1 + 8 * J, by linarith, fun T hT => ?_⟩
  have hT0 : 0 < T := hT.1
  have hsT : 0 < √T := Real.sqrt_pos.2 hT0
  have hc := pe_cont_mC hT0
  obtain ⟨s1, s2⟩ := pe_sum_1 hT0
  obtain ⟨q1, q2⟩ := pe_sum_q hT0
  obtain ⟨h1, h2⟩ := pe_prod' hT0 hc.aestronglyMeasurable s1 (by norm_num) s2 pe_int_e
    (fun k => by positivity) (pe_mC_le1 hT0)
  obtain ⟨h3, h4⟩ := pe_prod' (f := fun p => ‖mC T p‖ ^ 2) hT0
    (hc.norm.pow 2).aestronglyMeasurable q1 (by positivity) q2 pe_int_e
    (fun k => by positivity) (fun n k hk => by
      rw [Real.norm_of_nonneg (by positivity)]
      exact pe_mC_le2 hT0 n k hk)
  refine ⟨h1, (memLp_two_iff_integrable_sq_norm hc.aestronglyMeasurable).2 h3,
    fun p => (pe_mC_sup hT0 p).trans ?_, h2.trans (by linarith), ?_⟩
  · exact div_le_div_of_nonneg_right (by linarith) hT0.le
  · simp only [norm_pow, norm_norm] at h4
    refine h4.trans ?_
    rw [div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (by linarith) hsT.le

/-! ### Energy derivatives and integration by parts -/

/-- The propagator as a function of the energy, for a fixed frequency. -/
def pe_h0 (w e : ℝ) : ℂ :=
  ((Real.exp (-(w ^ 2 + e ^ 2)) : ℝ) : ℂ) / (Complex.I * (w : ℂ) - (e : ℂ))

/-- The first derivative of `pe_h0` in the energy. -/
def pe_h1 (w e : ℝ) : ℂ :=
  ((Real.exp (-(w ^ 2 + e ^ 2)) : ℝ) : ℂ) *
    (-2 * (e : ℂ) / (Complex.I * (w : ℂ) - (e : ℂ)) + 1 / (Complex.I * (w : ℂ) - (e : ℂ)) ^ 2)

/-- The second derivative of `pe_h0` in the energy. -/
def pe_h2 (w e : ℝ) : ℂ :=
  ((Real.exp (-(w ^ 2 + e ^ 2)) : ℝ) : ℂ) *
    ((4 * (e : ℂ) ^ 2 - 2) / (Complex.I * (w : ℂ) - (e : ℂ)) -
      4 * (e : ℂ) / (Complex.I * (w : ℂ) - (e : ℂ)) ^ 2 +
      2 / (Complex.I * (w : ℂ) - (e : ℂ)) ^ 3)

lemma pe_deriv_G (w e : ℝ) :
    HasDerivAt (fun e : ℝ => ((Real.exp (-(w ^ 2 + e ^ 2)) : ℝ) : ℂ))
      (((Real.exp (-(w ^ 2 + e ^ 2)) : ℝ) : ℂ) * (-2 * (e : ℂ))) e := by
  have h1 : HasDerivAt (fun e : ℝ => Real.exp (-(w ^ 2 + e ^ 2)))
      (Real.exp (-(w ^ 2 + e ^ 2)) * (-(2 * e))) e := by
    have h2 : HasDerivAt (fun e : ℝ => -(w ^ 2 + e ^ 2)) (-(2 * e)) e := by
      have h : HasDerivAt (fun e : ℝ => -(w ^ 2 + e ^ 2)) (-(((2 : ℕ) : ℝ) * e ^ (2 - 1))) e :=
        ((hasDerivAt_pow 2 e).const_add (w ^ 2)).neg
      simpa using h
    exact h2.exp
  have h3 := h1.ofReal_comp
  convert! h3 using 1
  push_cast
  ring

lemma pe_deriv_D (w e : ℝ) :
    HasDerivAt (fun e : ℝ => Complex.I * (w : ℂ) - (e : ℂ)) (-1) e := by
  have h1 : HasDerivAt (fun e : ℝ => (e : ℂ)) 1 e := by
    simpa using (hasDerivAt_id e).ofReal_comp
  exact h1.const_sub _

lemma pe_deriv_h0 {w : ℝ} (hw : w ≠ 0) (e : ℝ) :
    HasDerivAt (fun e : ℝ => pe_h0 w e) (pe_h1 w e) e := by
  have hD := pe_den_ne hw e
  have h1 := (pe_deriv_G w e).div (pe_deriv_D w e) hD
  convert! h1 using 1
  rw [pe_h1]
  field_simp
  ring

lemma pe_deriv_h1 {w : ℝ} (hw : w ≠ 0) (e : ℝ) :
    HasDerivAt (fun e : ℝ => pe_h1 w e) (pe_h2 w e) e := by
  have hD := pe_den_ne hw e
  have h0 : HasDerivAt (fun e : ℝ => -2 * (e : ℂ)) (-2) e := by
    simpa using ((hasDerivAt_id e).ofReal_comp).const_mul (-2 : ℂ)
  have h1 := h0.div (pe_deriv_D w e) hD
  have h2 := (hasDerivAt_const e (1 : ℂ)).div ((pe_deriv_D w e).pow 2) (pow_ne_zero 2 hD)
  have h3 := (pe_deriv_G w e).mul (h1.add h2)
  convert! h3 using 1
  rw [pe_h2]
  simp only [Pi.add_apply, Pi.div_apply, Pi.pow_apply]
  field_simp
  ring

/-- The line derivative of the dispersion relation. -/
lemma pe_deriv_disp (j : Fin 3) (k : FermiLiquid.Space) :
    HasDerivAt (fun t : ℝ => FermiLiquid.disp (k + t • EuclideanSpace.single j (1 : ℝ)))
      (2 * k j) 0 := by
  have h1 : (fun t : ℝ => FermiLiquid.disp (k + t • EuclideanSpace.single j (1 : ℝ))) =
      fun t : ℝ => ‖k‖ ^ 2 + 2 * k j * t + t ^ 2 - 1 := by
    funext t
    rw [FermiLiquid.disp, norm_add_sq_real, norm_smul, inner_smul_right,
      EuclideanSpace.inner_single_right]
    simp
    ring
  rw [h1]
  have h2 : HasDerivAt (fun t : ℝ => 2 * k j * t) (2 * k j) 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).const_mul (2 * k j)
  have h3 : HasDerivAt (fun t : ℝ => t ^ 2) 0 (0 : ℝ) := by
    simpa using hasDerivAt_pow 2 (0 : ℝ)
  simpa using ((h2.const_add (‖k‖ ^ 2)).add h3).sub_const 1

/-- The first momentum derivative of the propagator in direction `j`. -/
def pe_d1 (w : ℝ) (j : Fin 3) (k : FermiLiquid.Space) : ℂ :=
  2 * ((k j : ℝ) : ℂ) * pe_h1 w (FermiLiquid.disp k)

/-- The second momentum derivative of the propagator in direction `j`. -/
def pe_d2 (w : ℝ) (j : Fin 3) (k : FermiLiquid.Space) : ℂ :=
  2 * pe_h1 w (FermiLiquid.disp k) +
    4 * ((k j : ℝ) : ℂ) ^ 2 * pe_h2 w (FermiLiquid.disp k)

lemma pe_line_h0 {w : ℝ} (hw : w ≠ 0) (j : Fin 3) (k : FermiLiquid.Space) :
    HasLineDerivAt ℝ (fun k => pe_h0 w (FermiLiquid.disp k)) (pe_d1 w j k) k
      (EuclideanSpace.single j (1 : ℝ)) := by
  have h1 := pe_deriv_disp j k
  have h2 : HasDerivAt (fun e : ℝ => pe_h0 w e) (pe_h1 w (FermiLiquid.disp k))
      (FermiLiquid.disp (k + (0 : ℝ) • EuclideanSpace.single j (1 : ℝ))) := by
    rw [zero_smul, add_zero]
    exact pe_deriv_h0 hw _
  have h3 := h2.scomp (0 : ℝ) h1
  unfold HasLineDerivAt
  convert! h3 using 1
  rw [pe_d1, Complex.real_smul]
  push_cast
  ring

lemma pe_line_d1 {w : ℝ} (hw : w ≠ 0) (j : Fin 3) (k : FermiLiquid.Space) :
    HasLineDerivAt ℝ (pe_d1 w j) (pe_d2 w j k) k (EuclideanSpace.single j (1 : ℝ)) := by
  have h1 := pe_deriv_disp j k
  have h2 : HasDerivAt (fun e : ℝ => pe_h1 w e) (pe_h2 w (FermiLiquid.disp k))
      (FermiLiquid.disp (k + (0 : ℝ) • EuclideanSpace.single j (1 : ℝ))) := by
    rw [zero_smul, add_zero]
    exact pe_deriv_h1 hw _
  have h3 := h2.scomp (0 : ℝ) h1
  have h4 : HasDerivAt (fun t : ℝ => (((k + t • EuclideanSpace.single j (1 : ℝ)) j : ℝ) : ℂ))
      1 0 := by
    have h5 : HasDerivAt (fun t : ℝ => (k + t • EuclideanSpace.single j (1 : ℝ)) j) 1 0 := by
      have h6 : (fun t : ℝ => (k + t • EuclideanSpace.single j (1 : ℝ)) j) =
          fun t : ℝ => k j + t := by
        funext t
        simp
      rw [h6]
      simpa using (hasDerivAt_id (0 : ℝ)).const_add (k j)
    simpa using h5.ofReal_comp
  have h7 := (h4.const_mul (2 : ℂ)).mul h3
  unfold HasLineDerivAt pe_d1
  convert! h7 using 1
  rw [pe_d2, Complex.real_smul]
  simp only [Function.comp_apply, zero_smul, add_zero]
  push_cast
  ring

/-- Integration by parts against a plane wave. -/
lemma pe_ibp (j : Fin 3) (x : FermiLiquid.Space) (c : ℝ) {f f' : FermiLiquid.Space → ℂ}
    (hf : Integrable f) (hf' : Integrable f')
    (hd : ∀ k, HasLineDerivAt ℝ f (f' k) k (EuclideanSpace.single j (1 : ℝ))) :
    ((x j : ℝ) : ℂ) * ∫ k, Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)) * f k =
      Complex.I * ∫ k, Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)) * f' k := by
  have hnorm : ∀ k : FermiLiquid.Space,
      ‖Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ))‖ = 1 := by
    intro k
    rw [mul_comm]
    exact Complex.norm_exp_ofReal_mul_I _
  have hcont : Continuous fun k : FermiLiquid.Space =>
      Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)) := by fun_prop
  have hint : ∀ {g : FermiLiquid.Space → ℂ}, Integrable g →
      Integrable fun k => Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)) * g k := by
    intro g hg
    refine hg.mono (hcont.aestronglyMeasurable.mul hg.aestronglyMeasurable)
      (Filter.Eventually.of_forall fun k => ?_)
    rw [norm_mul, hnorm, one_mul]
  have hw : ∀ k : FermiLiquid.Space, HasLineDerivAt ℝ
      (fun k => Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)))
      (Complex.I * ((x j : ℝ) : ℂ) * Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ))) k
      (EuclideanSpace.single j (1 : ℝ)) := by
    intro k
    have h1 : (fun t : ℝ => (inner ℝ (k + t • EuclideanSpace.single j (1 : ℝ)) x - c : ℝ)) =
        fun t : ℝ => (inner ℝ k x - c : ℝ) + t * x j := by
      funext t
      rw [inner_add_left, inner_smul_left, EuclideanSpace.inner_single_left]
      simp
      ring
    have h2 : HasDerivAt
        (fun t : ℝ => (inner ℝ (k + t • EuclideanSpace.single j (1 : ℝ)) x - c : ℝ)) (x j) 0 := by
      rw [h1]
      simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (x j)).const_add (inner ℝ k x - c : ℝ)
    have h3 := (h2.ofReal_comp.const_mul Complex.I).cexp
    unfold HasLineDerivAt
    convert! h3 using 1
    rw [zero_smul, add_zero]
    ring
  have key := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable
    (μ := (volume : Measure FermiLiquid.Space)) (B := ContinuousLinearMap.mul ℝ ℂ)
    (f := fun k => Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)))
    (f' := fun k => Complex.I * ((x j : ℝ) : ℂ) *
      Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)))
    (g := f) (g' := f') (v := EuclideanSpace.single j (1 : ℝ))
    (by
      have := (hint hf).const_mul (Complex.I * ((x j : ℝ) : ℂ))
      simpa [mul_assoc] using this)
    (by simpa using hint hf') (by simpa using hint hf)
    (fun k _ => hw k) (fun k _ => hd k)
  simp only [ContinuousLinearMap.mul_apply', mul_assoc] at key
  rw [key, integral_const_mul, integral_const_mul]
  have hI : Complex.I * Complex.I = -1 := Complex.I_mul_I
  linear_combination (((x j : ℝ) : ℂ) *
    ∫ k, Complex.exp (Complex.I * ((inner ℝ k x - c : ℝ) : ℂ)) * f k) * hI

/-- Transfer of a multiplication from position space to momentum space. -/
lemma pe_ker_mul {T : ℝ} {z : FermiLiquid.Point} {c : ℂ} {m m' : Mom → ℂ}
    (h : ∀ n : ℤ, c * ∫ k, FermiLiquid.wave T n k z * m (n, k) =
      ∫ k, FermiLiquid.wave T n k z * m' (n, k)) : c * ker T m z = ker T m' z := by
  unfold ker FermiLiquid.fromMomentum
  rw [← mul_assoc, mul_comm c, mul_assoc, ← tsum_mul_left]
  congr 1
  refine tsum_congr fun n => ?_
  rw [integral_div, integral_div, ← mul_div_assoc, h n]

/-! ### Bounds on the derivatives -/

lemma pe_h1_bound {T w : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (hw : T ≤ |w|) (e : ℝ) :
    ‖pe_h1 w e‖ ≤ (2 * |e| + 1) / T ^ 2 * Real.exp (-(w ^ 2 + e ^ 2)) := by
  have hD := hw.trans (pe_den_ge_w w e)
  rw [pe_h1, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le, mul_comm]
  refine mul_le_mul_of_nonneg_right ?_ (Real.exp_pos _).le
  set D := Complex.I * (w : ℂ) - (e : ℂ)
  have hD0 : 0 < ‖D‖ := hT.trans_le hD
  have h1 : ‖-2 * (e : ℂ) / D‖ ≤ 2 * |e| / T ^ 2 := by
    rw [norm_div, norm_mul, norm_neg, Complex.norm_two, Complex.norm_real, Real.norm_eq_abs]
    refine div_le_div_of_nonneg_left (by positivity) (by positivity) ?_
    nlinarith
  have h2 : ‖1 / D ^ 2‖ ≤ 1 / T ^ 2 := by
    rw [norm_div, norm_one, norm_pow]
    exact div_le_div_of_nonneg_left zero_le_one (by positivity) (pow_le_pow_left₀ hT.le hD 2)
  calc ‖-2 * (e : ℂ) / D + 1 / D ^ 2‖ ≤ ‖-2 * (e : ℂ) / D‖ + ‖1 / D ^ 2‖ := norm_add_le _ _
    _ ≤ 2 * |e| / T ^ 2 + 1 / T ^ 2 := add_le_add h1 h2
    _ = (2 * |e| + 1) / T ^ 2 := by ring

lemma pe_h2_bound {T w : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (hw : T ≤ |w|) (e : ℝ) :
    ‖pe_h2 w e‖ ≤ (4 * |e| ^ 2 + 4 * |e| + 4) / T ^ 3 * Real.exp (-(w ^ 2 + e ^ 2)) := by
  have hD := hw.trans (pe_den_ge_w w e)
  rw [pe_h2, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le, mul_comm]
  refine mul_le_mul_of_nonneg_right ?_ (Real.exp_pos _).le
  set D := Complex.I * (w : ℂ) - (e : ℂ)
  have hD0 : 0 < ‖D‖ := hT.trans_le hD
  have hT3 : T ^ 3 ≤ T := by
    have : T ^ 2 ≤ 1 := pow_le_one₀ hT.le hT1
    nlinarith
  have hT32 : T ^ 3 ≤ T ^ 2 := by
    have : 0 ≤ T ^ 2 := by positivity
    nlinarith
  have h1 : ‖(4 * (e : ℂ) ^ 2 - 2) / D‖ ≤ (4 * |e| ^ 2 + 2) / T ^ 3 := by
    rw [norm_div]
    refine div_le_div₀ (by positivity) ?_ (by positivity) (hT3.trans hD)
    refine (norm_sub_le _ _).trans (le_of_eq ?_)
    rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs, Complex.norm_two]
    norm_num
  have h2 : ‖4 * (e : ℂ) / D ^ 2‖ ≤ 4 * |e| / T ^ 3 := by
    rw [norm_div, norm_mul, Complex.norm_real, Real.norm_eq_abs, norm_pow]
    refine div_le_div₀ (by positivity) (le_of_eq (by norm_num)) (by positivity) ?_
    exact hT32.trans (pow_le_pow_left₀ hT.le hD 2)
  have h3 : ‖2 / D ^ 3‖ ≤ 2 / T ^ 3 := by
    rw [norm_div, Complex.norm_two, norm_pow]
    exact div_le_div_of_nonneg_left zero_le_two (by positivity) (pow_le_pow_left₀ hT.le hD 3)
  calc ‖(4 * (e : ℂ) ^ 2 - 2) / D - 4 * (e : ℂ) / D ^ 2 + 2 / D ^ 3‖
      ≤ ‖(4 * (e : ℂ) ^ 2 - 2) / D - 4 * (e : ℂ) / D ^ 2‖ + ‖2 / D ^ 3‖ := norm_add_le _ _
    _ ≤ ‖(4 * (e : ℂ) ^ 2 - 2) / D‖ + ‖4 * (e : ℂ) / D ^ 2‖ + ‖2 / D ^ 3‖ :=
        add_le_add_left (norm_sub_le _ _) _
    _ ≤ (4 * |e| ^ 2 + 2) / T ^ 3 + 4 * |e| / T ^ 3 + 2 / T ^ 3 :=
        add_le_add (add_le_add h1 h2) h3
    _ = (4 * |e| ^ 2 + 4 * |e| + 4) / T ^ 3 := by ring

/-- Half of the Gaussian controls polynomials. -/
lemma pe_exp_split (w e : ℝ) {P C : ℝ} (hC : 0 ≤ C)
    (hP : P ≤ C * (1 + |e| ^ 2 / 2 + |e| ^ 4 / 8)) :
    P * Real.exp (-(w ^ 2 + e ^ 2)) ≤
      C * (Real.exp (-(w ^ 2 / 2)) * Real.exp (-(e ^ 2 / 2))) := by
  have h1 : 1 + |e| ^ 2 / 2 + |e| ^ 4 / 8 ≤ Real.exp (e ^ 2 / 2) := by
    have h2 := Real.quadratic_le_exp_of_nonneg (x := e ^ 2 / 2) (by positivity)
    have h3 : |e| ^ 2 = e ^ 2 := sq_abs e
    have h4 : |e| ^ 4 = (e ^ 2) ^ 2 := by rw [← h3]; ring
    rw [h3, h4]
    linarith
  have h5 : P ≤ C * Real.exp (e ^ 2 / 2) := hP.trans (mul_le_mul_of_nonneg_left h1 hC)
  have h6 : Real.exp (e ^ 2 / 2) * Real.exp (-(w ^ 2 + e ^ 2)) =
      Real.exp (-w ^ 2) * Real.exp (-(e ^ 2 / 2)) := by
    rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have h7 : Real.exp (-w ^ 2) ≤ Real.exp (-(w ^ 2 / 2)) :=
    Real.exp_le_exp.2 (by nlinarith [sq_nonneg w])
  calc P * Real.exp (-(w ^ 2 + e ^ 2))
      ≤ C * Real.exp (e ^ 2 / 2) * Real.exp (-(w ^ 2 + e ^ 2)) :=
        mul_le_mul_of_nonneg_right h5 (Real.exp_pos _).le
    _ = C * (Real.exp (-w ^ 2) * Real.exp (-(e ^ 2 / 2))) := by rw [mul_assoc, h6]
    _ ≤ C * (Real.exp (-(w ^ 2 / 2)) * Real.exp (-(e ^ 2 / 2))) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h7 (Real.exp_pos _).le) hC

lemma pe_coord (j : Fin 3) (k : FermiLiquid.Space) : |k j| ^ 2 ≤ 1 + |FermiLiquid.disp k| := by
  have h1 : ‖k j‖ ≤ ‖k‖ := PiLp.norm_apply_le k j
  rw [Real.norm_eq_abs] at h1
  have h2 : |k j| ^ 2 ≤ ‖k‖ ^ 2 := pow_le_pow_left₀ (abs_nonneg _) h1 2
  have h3 : ‖k‖ ^ 2 = 1 + FermiLiquid.disp k := by rw [FermiLiquid.disp]; ring
  rw [h3] at h2
  exact h2.trans (add_le_add_right (le_abs_self _) 1)

/-- Bound on the first derivative. -/
lemma pe_d1_bound {T w : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (hw : T ≤ |w|) (j : Fin 3)
    (k : FermiLiquid.Space) : ‖pe_d1 w j k‖ ≤ 14 / T ^ 2 *
      (Real.exp (-(w ^ 2 / 2)) * Real.exp (-(FermiLiquid.disp k ^ 2 / 2))) := by
  have h1 := pe_h1_bound hT hT1 hw (FermiLiquid.disp k)
  have h2 := pe_coord j k
  rw [pe_d1, norm_mul, norm_mul, Complex.norm_two, Complex.norm_real, Real.norm_eq_abs]
  set e := FermiLiquid.disp k
  have h3 : |k j| ≤ 1 + |e| := by nlinarith [sq_nonneg (|k j| - 1), abs_nonneg e]
  have h4 : 2 * |k j| * (2 * |e| + 1) ≤ 14 * (1 + |e| ^ 2 / 2 + |e| ^ 4 / 8) := by
    have h5 : 2 * |k j| * (2 * |e| + 1) ≤ 2 * (1 + |e|) * (2 * |e| + 1) := by
      have := abs_nonneg e
      gcongr
    have h6 : 0 ≤ |e| ^ 4 := by positivity
    nlinarith [sq_nonneg (|e| - 1)]
  calc 2 * |k j| * ‖pe_h1 w e‖
      ≤ 2 * |k j| * ((2 * |e| + 1) / T ^ 2 * Real.exp (-(w ^ 2 + e ^ 2))) :=
        mul_le_mul_of_nonneg_left h1 (by positivity)
    _ = 1 / T ^ 2 * (2 * |k j| * (2 * |e| + 1) * Real.exp (-(w ^ 2 + e ^ 2))) := by ring
    _ ≤ 1 / T ^ 2 * (14 * (Real.exp (-(w ^ 2 / 2)) * Real.exp (-(e ^ 2 / 2)))) :=
        mul_le_mul_of_nonneg_left (pe_exp_split w e (by norm_num) h4) (by positivity)
    _ = _ := by ring

/-- Bound on the second derivative. -/
lemma pe_d2_bound {T w : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (hw : T ≤ |w|) (j : Fin 3)
    (k : FermiLiquid.Space) : ‖pe_d2 w j k‖ ≤ 116 / T ^ 3 *
      (Real.exp (-(w ^ 2 / 2)) * Real.exp (-(FermiLiquid.disp k ^ 2 / 2))) := by
  have h1 := pe_h1_bound hT hT1 hw (FermiLiquid.disp k)
  have h1' := pe_h2_bound hT hT1 hw (FermiLiquid.disp k)
  have h2 := pe_coord j k
  have h0 : ‖pe_d2 w j k‖ ≤ 2 * ‖pe_h1 w (FermiLiquid.disp k)‖ +
      4 * |k j| ^ 2 * ‖pe_h2 w (FermiLiquid.disp k)‖ := by
    rw [pe_d2]
    refine (norm_add_le _ _).trans (le_of_eq ?_)
    rw [norm_mul, norm_mul, norm_mul, Complex.norm_two, norm_pow, Complex.norm_real,
      Real.norm_eq_abs]
    norm_num
  set e := FermiLiquid.disp k
  have hT32 : 1 / T ^ 2 ≤ 1 / T ^ 3 := by
    apply one_div_le_one_div_of_le (by positivity)
    have : 0 ≤ T ^ 2 := by positivity
    nlinarith
  have hE := (Real.exp_pos (-(w ^ 2 + e ^ 2))).le
  have ha := abs_nonneg e
  have h3 : 2 * ‖pe_h1 w e‖ ≤
      1 / T ^ 3 * (2 * (2 * |e| + 1) * Real.exp (-(w ^ 2 + e ^ 2))) := by
    calc 2 * ‖pe_h1 w e‖ ≤ 2 * ((2 * |e| + 1) / T ^ 2 * Real.exp (-(w ^ 2 + e ^ 2))) :=
          mul_le_mul_of_nonneg_left h1 zero_le_two
      _ = 1 / T ^ 2 * (2 * (2 * |e| + 1) * Real.exp (-(w ^ 2 + e ^ 2))) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right hT32 (by positivity)
  have h4 : 4 * |k j| ^ 2 * ‖pe_h2 w e‖ ≤ 1 / T ^ 3 *
      (4 * (1 + |e|) * (4 * |e| ^ 2 + 4 * |e| + 4) * Real.exp (-(w ^ 2 + e ^ 2))) := by
    calc 4 * |k j| ^ 2 * ‖pe_h2 w e‖
        ≤ 4 * (1 + |e|) *
          ((4 * |e| ^ 2 + 4 * |e| + 4) / T ^ 3 * Real.exp (-(w ^ 2 + e ^ 2))) := by
          refine mul_le_mul ?_ h1' (norm_nonneg _) (by positivity)
          linarith
      _ = _ := by ring
  have h5 : 2 * (2 * |e| + 1) + 4 * (1 + |e|) * (4 * |e| ^ 2 + 4 * |e| + 4) ≤
      116 * (1 + |e| ^ 2 / 2 + |e| ^ 4 / 8) := by
    nlinarith [sq_nonneg (|e| - 1), sq_nonneg (|e| ^ 2 - |e|), sq_nonneg (|e| ^ 2)]
  calc ‖pe_d2 w j k‖ ≤ 2 * ‖pe_h1 w e‖ + 4 * |k j| ^ 2 * ‖pe_h2 w e‖ := h0
    _ ≤ 1 / T ^ 3 * (2 * (2 * |e| + 1) * Real.exp (-(w ^ 2 + e ^ 2))) + 1 / T ^ 3 *
      (4 * (1 + |e|) * (4 * |e| ^ 2 + 4 * |e| + 4) * Real.exp (-(w ^ 2 + e ^ 2))) :=
        add_le_add h3 h4
    _ = 1 / T ^ 3 * ((2 * (2 * |e| + 1) + 4 * (1 + |e|) * (4 * |e| ^ 2 + 4 * |e| + 4)) *
        Real.exp (-(w ^ 2 + e ^ 2))) := by ring
    _ ≤ 1 / T ^ 3 * (116 * (Real.exp (-(w ^ 2 / 2)) * Real.exp (-(e ^ 2 / 2)))) :=
        mul_le_mul_of_nonneg_left (pe_exp_split w e (by norm_num) h5) (by positivity)
    _ = _ := by ring

/-! ### The second theorem -/

/-- The multiplier of `y_j C(t, y)`. -/
def pe_m1 (T : ℝ) (j : Fin 3) (p : Mom) : ℂ :=
  Complex.I * pe_d1 (FermiLiquid.freq T p.1) j p.2

/-- The multiplier of `|y|² C(t, y)`. -/
def pe_m2 (T : ℝ) (p : Mom) : ℂ := -∑ j, pe_d2 (FermiLiquid.freq T p.1) j p.2

lemma pe_T_le_freq {T : ℝ} (hT : 0 < T) (n : ℤ) : T ≤ |FermiLiquid.freq T n| :=
  le_trans (by nlinarith [Real.pi_gt_three]) (pe_freq_abs hT n)

lemma pe_cont_den (T : ℝ) : Continuous fun p : Mom =>
    Complex.I * (FermiLiquid.freq T p.1 : ℂ) - (FermiLiquid.disp p.2 : ℂ) := by
  have h1 := pe_cont_freq T
  have h2 := pe_cont_disp
  fun_prop

lemma pe_cont_h1 {T : ℝ} (hT : 0 < T) : Continuous fun p : Mom =>
    pe_h1 (FermiLiquid.freq T p.1) (FermiLiquid.disp p.2) := by
  have h1 := pe_cont_freq T
  have h2 := pe_cont_disp
  have h3 := pe_cont_den T
  have h4 : ∀ p : Mom,
      Complex.I * (FermiLiquid.freq T p.1 : ℂ) - (FermiLiquid.disp p.2 : ℂ) ≠ 0 :=
    fun p => pe_den_ne (pe_freq_ne hT _) _
  unfold pe_h1
  refine Continuous.mul (by fun_prop) (Continuous.add ?_ ?_)
  · exact Continuous.div (by fun_prop) h3 h4
  · exact Continuous.div (by fun_prop) (h3.pow 2) fun p => pow_ne_zero 2 (h4 p)

lemma pe_cont_h2 {T : ℝ} (hT : 0 < T) : Continuous fun p : Mom =>
    pe_h2 (FermiLiquid.freq T p.1) (FermiLiquid.disp p.2) := by
  have h1 := pe_cont_freq T
  have h2 := pe_cont_disp
  have h3 := pe_cont_den T
  have h4 : ∀ p : Mom,
      Complex.I * (FermiLiquid.freq T p.1 : ℂ) - (FermiLiquid.disp p.2 : ℂ) ≠ 0 :=
    fun p => pe_den_ne (pe_freq_ne hT _) _
  unfold pe_h2
  refine Continuous.mul (by fun_prop) (Continuous.add (Continuous.sub ?_ ?_) ?_)
  · exact Continuous.div (by fun_prop) h3 h4
  · exact Continuous.div (by fun_prop) (h3.pow 2) fun p => pow_ne_zero 2 (h4 p)
  · exact Continuous.div (by fun_prop) (h3.pow 3) fun p => pow_ne_zero 3 (h4 p)

lemma pe_cont_d1 {T : ℝ} (hT : 0 < T) (j : Fin 3) : Continuous fun p : Mom =>
    pe_d1 (FermiLiquid.freq T p.1) j p.2 := by
  have h1 := pe_cont_h1 hT
  unfold pe_d1
  fun_prop

lemma pe_cont_d2 {T : ℝ} (hT : 0 < T) (j : Fin 3) : Continuous fun p : Mom =>
    pe_d2 (FermiLiquid.freq T p.1) j p.2 := by
  have h1 := pe_cont_h1 hT
  have h2 := pe_cont_h2 hT
  unfold pe_d2
  fun_prop

lemma pe_cont_m1 {T : ℝ} (hT : 0 < T) (j : Fin 3) : Continuous (pe_m1 T j) :=
  continuous_const.mul (pe_cont_d1 hT j)

lemma pe_cont_m2 {T : ℝ} (hT : 0 < T) : Continuous (pe_m2 T) :=
  (continuous_finsetSum _ fun j _ => pe_cont_d2 hT j).neg

/-- Integrability at a fixed frequency from a Gaussian bound. -/
lemma pe_int_fix {f : Mom → ℂ} (hf : Continuous f) (n : ℤ) {C : ℝ}
    (hC : ∀ k, ‖f (n, k)‖ ≤ C * Real.exp (-(FermiLiquid.disp k ^ 2 / 2))) :
    Integrable fun k => f (n, k) :=
  (pe_int_e3.const_mul C).mono'
    (hf.comp (Continuous.prodMk_right n)).aestronglyMeasurable (Filter.Eventually.of_forall hC)

lemma pe_mC_gauss {T : ℝ} (hT : 0 < T) (n : ℤ) (k : FermiLiquid.Space) :
    ‖mC T (n, k)‖ ≤ 1 / T * Real.exp (-(FermiLiquid.disp k ^ 2 / 2)) := by
  have h1 := (pe_T_le_freq hT n).trans
    (pe_den_ge_w (FermiLiquid.freq T n) (FermiLiquid.disp k))
  rw [pe_norm_mC, div_eq_mul_one_div, mul_comm]
  refine mul_le_mul (one_div_le_one_div_of_le hT h1) (Real.exp_le_exp.2 ?_)
    (Real.exp_pos _).le (by positivity)
  nlinarith [sq_nonneg (FermiLiquid.freq T n), sq_nonneg (FermiLiquid.disp k)]

lemma pe_int_mC {T : ℝ} (hT : 0 < T) (n : ℤ) : Integrable fun k => mC T (n, k) :=
  pe_int_fix (pe_cont_mC hT) n (pe_mC_gauss hT n)

lemma pe_int_d1 {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (n : ℤ) (j : Fin 3) :
    Integrable (pe_d1 (FermiLiquid.freq T n) j) := by
  refine pe_int_fix (pe_cont_d1 hT j) n
    (C := 14 / T ^ 2 * Real.exp (-(FermiLiquid.freq T n ^ 2 / 2))) fun k => ?_
  rw [mul_assoc]
  exact pe_d1_bound hT hT1 (pe_T_le_freq hT n) j k

lemma pe_int_d2 {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (n : ℤ) (j : Fin 3) :
    Integrable (pe_d2 (FermiLiquid.freq T n) j) := by
  refine pe_int_fix (pe_cont_d2 hT j) n
    (C := 116 / T ^ 3 * Real.exp (-(FermiLiquid.freq T n ^ 2 / 2))) fun k => ?_
  rw [mul_assoc]
  exact pe_d2_bound hT hT1 (pe_T_le_freq hT n) j k

/-- First integration by parts. -/
lemma pe_wave_1 {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (n : ℤ) (j : Fin 3)
    (z : FermiLiquid.Point) :
    ((z.2 j : ℝ) : ℂ) * ∫ k, FermiLiquid.wave T n k z * mC T (n, k) =
      Complex.I * ∫ k, FermiLiquid.wave T n k z * pe_d1 (FermiLiquid.freq T n) j k :=
  pe_ibp j z.2 (FermiLiquid.freq T n * z.1) (pe_int_mC hT n) (pe_int_d1 hT hT1 n j)
    (pe_line_h0 (pe_freq_ne hT n) j)

/-- Second integration by parts. -/
lemma pe_wave_2 {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (n : ℤ) (j : Fin 3)
    (z : FermiLiquid.Point) :
    ((z.2 j : ℝ) : ℂ) * ∫ k, FermiLiquid.wave T n k z * pe_d1 (FermiLiquid.freq T n) j k =
      Complex.I * ∫ k, FermiLiquid.wave T n k z * pe_d2 (FermiLiquid.freq T n) j k :=
  pe_ibp j z.2 (FermiLiquid.freq T n * z.1) (pe_int_d1 hT hT1 n j) (pe_int_d2 hT hT1 n j)
    (pe_line_d1 (pe_freq_ne hT n) j)

lemma pe_ker_m1 {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (j : Fin 3) (z : FermiLiquid.Point) :
    ((z.2 j : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T (pe_m1 T j) z := by
  refine pe_ker_mul (m := mC T) fun n => ?_
  rw [pe_wave_1 hT hT1 n j z, ← integral_const_mul]
  refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
  show Complex.I * (FermiLiquid.wave T n k z * pe_d1 (FermiLiquid.freq T n) j k) =
    FermiLiquid.wave T n k z * (Complex.I * pe_d1 (FermiLiquid.freq T n) j k)
  ring

lemma pe_int_wave {T : ℝ} (n : ℤ) (z : FermiLiquid.Point) {g : FermiLiquid.Space → ℂ}
    (hg : Integrable g) : Integrable fun k => FermiLiquid.wave T n k z * g k := by
  have hc : Continuous fun k => FermiLiquid.wave T n k z := by
    unfold FermiLiquid.wave
    fun_prop
  refine hg.mono (hc.aestronglyMeasurable.mul hg.aestronglyMeasurable)
    (Filter.Eventually.of_forall fun k => ?_)
  have h1 : ‖FermiLiquid.wave T n k z‖ = 1 := by
    rw [FermiLiquid.wave, mul_comm]
    exact Complex.norm_exp_ofReal_mul_I _
  rw [norm_mul, h1, one_mul]

lemma pe_ker_m2 {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (z : FermiLiquid.Point) :
    ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T (pe_m2 T) z := by
  refine pe_ker_mul (m := mC T) fun n => ?_
  have h1 : ((‖z.2‖ ^ 2 : ℝ) : ℂ) = ∑ j, ((z.2 j : ℝ) : ℂ) * ((z.2 j : ℝ) : ℂ) := by
    rw [EuclideanSpace.norm_sq_eq]
    push_cast
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [← Complex.ofReal_pow, Real.norm_eq_abs, sq_abs]
    push_cast
    ring
  have h2 : ∀ j : Fin 3, ((z.2 j : ℝ) : ℂ) * ((z.2 j : ℝ) : ℂ) *
      ∫ k, FermiLiquid.wave T n k z * mC T (n, k) =
      -∫ k, FermiLiquid.wave T n k z * pe_d2 (FermiLiquid.freq T n) j k := by
    intro j
    rw [mul_assoc, pe_wave_1 hT hT1 n j z, mul_left_comm, pe_wave_2 hT hT1 n j z, ← mul_assoc,
      Complex.I_mul_I, neg_one_mul]
  rw [h1, Finset.sum_mul, Finset.sum_congr rfl fun j _ => h2 j, Finset.sum_neg_distrib,
    ← integral_finsetSum _ fun j _ => pe_int_wave n z (pe_int_d2 hT hT1 n j), ← integral_neg]
  refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
  show -∑ j, FermiLiquid.wave T n k z * pe_d2 (FermiLiquid.freq T n) j k =
    FermiLiquid.wave T n k z * -∑ j, pe_d2 (FermiLiquid.freq T n) j k
  rw [← Finset.mul_sum, mul_neg]

/-- The product of the frequency and energy Gaussians. -/
def pe_E (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) : ℝ :=
  Real.exp (-(FermiLiquid.freq T n ^ 2 / 2)) * Real.exp (-(FermiLiquid.disp k ^ 2 / 2))

lemma pe_E_nonneg (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) : 0 ≤ pe_E T n k := by
  unfold pe_E; positivity

lemma pe_E_le_one (T : ℝ) (n : ℤ) (k : FermiLiquid.Space) : pe_E T n k ≤ 1 := by
  have h1 : Real.exp (-(FermiLiquid.freq T n ^ 2 / 2)) ≤ 1 :=
    Real.exp_le_one_iff.2 (by nlinarith [sq_nonneg (FermiLiquid.freq T n)])
  have h2 : Real.exp (-(FermiLiquid.disp k ^ 2 / 2)) ≤ 1 :=
    Real.exp_le_one_iff.2 (by nlinarith [sq_nonneg (FermiLiquid.disp k)])
  calc pe_E T n k ≤ 1 * 1 := mul_le_mul h1 h2 (Real.exp_pos _).le zero_le_one
    _ = 1 := one_mul 1

lemma pe_m1_bound {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (j : Fin 3) (n : ℤ)
    (k : FermiLiquid.Space) : ‖pe_m1 T j (n, k)‖ ≤ 14 / T ^ 2 * pe_E T n k := by
  rw [pe_m1, norm_mul, Complex.norm_I, one_mul]
  exact pe_d1_bound hT hT1 (pe_T_le_freq hT n) j k

lemma pe_m2_bound {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (n : ℤ)
    (k : FermiLiquid.Space) : ‖pe_m2 T (n, k)‖ ≤ 348 / T ^ 3 * pe_E T n k := by
  rw [pe_m2, norm_neg]
  calc ‖∑ j, pe_d2 (FermiLiquid.freq T n) j k‖ ≤ ∑ j : Fin 3, 116 / T ^ 3 * pe_E T n k :=
        norm_sum_le_of_le _ fun j _ => pe_d2_bound hT hT1 (pe_T_le_freq hT n) j k
    _ = 348 / T ^ 3 * pe_E T n k := by
        rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
        push_cast
        ring

/-- Integrals of functions with a Gaussian bound. -/
lemma pe_int_E {E : Type*} [NormedAddCommGroup E] {T : ℝ} (hT : 0 < T) {f : Mom → E}
    (hf : AEStronglyMeasurable f (muT T)) {C : ℝ} (hC : 0 ≤ C)
    (hb : ∀ n k, ‖f (n, k)‖ ≤ C * pe_E T n k) :
    Integrable f (muT T) ∧ ∫ p, ‖f p‖ ∂(muT T) ≤
      C * (8 * ∫ k : FermiLiquid.Space, Real.exp (-(FermiLiquid.disp k ^ 2 / 2))) := by
  obtain ⟨s1, s2⟩ := pe_sum_3 hT
  obtain ⟨h1, h2⟩ := pe_prod' hT hf s1 (by norm_num) s2 (pe_int_e3.const_mul C)
    (fun k => by positivity) (fun n k _ => (hb n k).trans (le_of_eq (by rw [pe_E]; ring)))
  refine ⟨h1, h2.trans (le_of_eq ?_)⟩
  rw [integral_const_mul]
  ring

/-- The multipliers `m₁ j`, `m₂` of the kernels `y_j C(t,y)` and `|y|² C(t,y)`. -/
theorem mC_derivs : ∃ B₀ : ℝ, 1 ≤ B₀ ∧ ∃ q : ℕ, ∀ T ∈ Set.Ioc (0 : ℝ) 1,
    ∃ (m₁ : Fin 3 → Mom → ℂ) (m₂ : Mom → ℂ),
      (∀ j, Integrable (m₁ j) (muT T)) ∧ (∀ j p, ‖m₁ j p‖ ≤ B₀ / T ^ 2) ∧
      Integrable m₂ (muT T) ∧ MemLp m₂ 2 (muT T) ∧ (∀ p, ‖m₂ p‖ ≤ B₀ / T ^ 3) ∧
      ∫ p, ‖m₂ p‖ ^ 2 ∂(muT T) ≤ B₀ / T ^ q ∧
      (∀ j (z : FermiLiquid.Point),
        ((z.2 j : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T (m₁ j) z) ∧
      (∀ z : FermiLiquid.Point,
        ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T m₂ z) := by
  set J : ℝ := 8 * ∫ k : FermiLiquid.Space, Real.exp (-(FermiLiquid.disp k ^ 2 / 2)) with hJ
  have hJ0 : 0 ≤ J := mul_nonneg (by norm_num) (integral_nonneg fun k => (Real.exp_pos _).le)
  refine ⟨348 + 348 ^ 2 * J, by nlinarith, 6, fun T hT => ?_⟩
  have hT0 : 0 < T := hT.1
  have hT1 : T ≤ 1 := hT.2
  have hc := pe_cont_m2 hT0
  have hB : (348 : ℝ) ≤ 348 + 348 ^ 2 * J := by nlinarith
  obtain ⟨h1, -⟩ := pe_int_E hT0 hc.aestronglyMeasurable (by positivity)
    (pe_m2_bound hT0 hT1)
  have hsq : ∀ n k, ‖‖pe_m2 T (n, k)‖ ^ 2‖ ≤ 348 ^ 2 / T ^ 6 * pe_E T n k := by
    intro n k
    have h2 := pe_m2_bound hT0 hT1 n k
    have h3 := pe_E_nonneg T n k
    have h4 := pe_E_le_one T n k
    rw [Real.norm_of_nonneg (by positivity)]
    calc ‖pe_m2 T (n, k)‖ ^ 2 ≤ (348 / T ^ 3 * pe_E T n k) ^ 2 :=
          pow_le_pow_left₀ (norm_nonneg _) h2 2
      _ = 348 ^ 2 / T ^ 6 * (pe_E T n k * pe_E T n k) := by
          rw [mul_pow, div_pow, ← pow_mul, pow_two (pe_E T n k)]
      _ ≤ 348 ^ 2 / T ^ 6 * pe_E T n k :=
          mul_le_mul_of_nonneg_left (mul_le_of_le_one_left h3 h4) (by positivity)
  obtain ⟨h5, h6⟩ := pe_int_E (f := fun p => ‖pe_m2 T p‖ ^ 2) hT0
    (hc.norm.pow 2).aestronglyMeasurable (by positivity) hsq
  refine ⟨pe_m1 T, pe_m2 T, fun j => ?_, fun j p => ?_, h1,
    (memLp_two_iff_integrable_sq_norm hc.aestronglyMeasurable).2 h5, fun p => ?_, ?_,
    fun j z => pe_ker_m1 hT0 hT1 j z, fun z => pe_ker_m2 hT0 hT1 z⟩
  · exact (pe_int_E hT0 (pe_cont_m1 hT0 j).aestronglyMeasurable (by positivity)
      (pe_m1_bound hT0 hT1 j)).1
  · obtain ⟨n, k⟩ := p
    calc ‖pe_m1 T j (n, k)‖ ≤ 14 / T ^ 2 * pe_E T n k := pe_m1_bound hT0 hT1 j n k
      _ ≤ 14 / T ^ 2 := mul_le_of_le_one_right (by positivity) (pe_E_le_one T n k)
      _ ≤ _ := div_le_div_of_nonneg_right (by linarith) (by positivity)
  · obtain ⟨n, k⟩ := p
    calc ‖pe_m2 T (n, k)‖ ≤ 348 / T ^ 3 * pe_E T n k := pe_m2_bound hT0 hT1 n k
      _ ≤ 348 / T ^ 3 := mul_le_of_le_one_right (by positivity) (pe_E_le_one T n k)
      _ ≤ _ := div_le_div_of_nonneg_right hB (by positivity)
  · simp only [norm_pow, norm_norm] at h6
    refine h6.trans ?_
    rw [div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (by linarith) (by positivity)

end

end FLP

/-! ### Part Prop3 -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-! ### The box and the strip -/

lemma pa_box_subset (T L : ℝ) : FermiLiquid.box T L ⊆ strip T :=
  Set.prod_mono_right (Set.subset_univ _)

lemma pa_strip_meas (T : ℝ) : MeasurableSet (strip T) :=
  measurableSet_Ico.prod MeasurableSet.univ

lemma pa_cube_meas (L : ℝ) : MeasurableSet {x : FermiLiquid.Space | ∀ i, |x i| ≤ L} := by
  have : {x : FermiLiquid.Space | ∀ i, |x i| ≤ L} = ⋂ i, {x : FermiLiquid.Space | |x i| ≤ L} := by
    ext x
    simp
  rw [this]
  refine MeasurableSet.iInter fun i => ?_
  exact measurableSet_le (by fun_prop) measurable_const

lemma pa_box_meas (T L : ℝ) : MeasurableSet (FermiLiquid.box T L) :=
  measurableSet_Ico.prod (pa_cube_meas L)

lemma pa_cube_bdd (L : ℝ) : Bornology.IsBounded {x : FermiLiquid.Space | ∀ i, |x i| ≤ L} := by
  rw [isBounded_iff_forall_norm_le]
  refine ⟨√(∑ _i : Fin 3, L ^ 2), fun x hx => ?_⟩
  rw [EuclideanSpace.norm_eq]
  refine Real.sqrt_le_sqrt (Finset.sum_le_sum fun i _ => ?_)
  rw [Real.norm_eq_abs]
  exact pow_le_pow_left₀ (abs_nonneg _) (hx i) 2

lemma pa_box_vol (T L : ℝ) : volume (FermiLiquid.box T L) < ⊤ := by
  have h : Bornology.IsBounded (FermiLiquid.box T L) :=
    (Metric.isBounded_Ico 0 (1 / T)).prod (pa_cube_bdd L)
  exact h.measure_lt_top

/-- A bounded measurable function is integrable on the box. -/
lemma pa_integrableOn_box {E : Type*} [NormedAddCommGroup E] (T L : ℝ)
    {f : FermiLiquid.Point → E} (hf : AEStronglyMeasurable f volume)
    {K : ℝ} (hK : ∀ z, ‖f z‖ ≤ K) : IntegrableOn f (FermiLiquid.box T L) :=
  Measure.integrableOn_of_bounded (pa_box_vol T L).ne hf (Filter.Eventually.of_forall hK)

/-! ### The weight -/

lemma pa_den_pos (T : ℝ) (z : FermiLiquid.Point) : 0 < 1 + T ^ 2 * ‖z.2‖ ^ 2 := by positivity

lemma pa_wt_pos (T : ℝ) (z : FermiLiquid.Point) : 0 < wt T z :=
  one_div_pos.2 (pa_den_pos T z)

lemma pa_wt_le_one (T : ℝ) (z : FermiLiquid.Point) : wt T z ≤ 1 := by
  unfold wt
  rw [div_le_one (pa_den_pos T z)]
  have : 0 ≤ T ^ 2 * ‖z.2‖ ^ 2 := by positivity
  linarith

lemma pa_wt_cont (T : ℝ) : Continuous (wt T) := by
  unfold wt
  exact continuous_const.div (by fun_prop) fun z => (pa_den_pos T z).ne'

lemma pa_wt_mul (T : ℝ) (z : FermiLiquid.Point) : wt T z * (1 + T ^ 2 * ‖z.2‖ ^ 2) = 1 :=
  one_div_mul_cancel (pa_den_pos T z).ne'

/-- The profile `(1 + |y|²)⁻²`. -/
def pa_prof (y : FermiLiquid.Space) : ℝ := (1 / (1 + ‖y‖ ^ 2)) ^ 2

lemma pa_prof_nonneg (y : FermiLiquid.Space) : 0 ≤ pa_prof y := sq_nonneg _

lemma pa_prof_int : Integrable pa_prof := by
  have h := integrable_rpow_neg_one_add_norm_sq (E := FermiLiquid.Space) (μ := volume) (r := 4)
    (by simp; norm_num)
  refine h.congr (Filter.Eventually.of_forall fun y => ?_)
  have hy : 0 < 1 + ‖y‖ ^ 2 := by positivity
  simp only [pa_prof]
  rw [show (-(4 : ℝ) / 2) = -((2 : ℕ) : ℝ) by norm_num, Real.rpow_neg hy.le, Real.rpow_natCast,
    one_div, inv_pow]

lemma pa_wt_sq_eq (T : ℝ) (ζ z : FermiLiquid.Point) :
    wt T (z - ζ) ^ 2 = 1 * pa_prof (T • (z.2 - ζ.2)) := by
  simp only [wt, pa_prof, one_mul, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, Prod.snd_sub]

lemma pa_prof_shift_int {T : ℝ} (hT : 0 < T) (a : FermiLiquid.Space) :
    Integrable fun x : FermiLiquid.Space => pa_prof (T • (x - a)) :=
  (pa_prof_int.comp_smul hT.ne').comp_sub_right a

lemma pa_prof_shift_integral {T : ℝ} (hT : 0 < T) (a : FermiLiquid.Space) :
    ∫ x : FermiLiquid.Space, pa_prof (T • (x - a)) = (T ^ 3)⁻¹ * ∫ y, pa_prof y := by
  rw [integral_sub_right_eq_self (fun x : FermiLiquid.Space => pa_prof (T • x)) a,
    Measure.integral_comp_smul_of_nonneg volume pa_prof T (hR := hT.le)]
  simp

lemma pa_wt_int {T : ℝ} (hT : 0 < T) (ζ : FermiLiquid.Point) :
    IntegrableOn (fun z => wt T (z - ζ) ^ 2) (strip T) := by
  have h1 : Integrable (fun _ : ℝ => (1 : ℝ)) (volume.restrict (Set.Ico 0 (1 / T))) :=
    integrableOn_const (by simp)
  have h2 : Integrable (fun x : FermiLiquid.Space => pa_prof (T • (x - ζ.2)))
      (volume.restrict Set.univ) := (pa_prof_shift_int hT ζ.2).integrableOn
  have h := h1.mul_prod h2
  rw [Measure.prod_restrict] at h
  exact h.congr (Filter.Eventually.of_forall fun z => (pa_wt_sq_eq T ζ z).symm)

lemma pa_wt_sum {T : ℝ} (hT : 0 < T) (ζ : FermiLiquid.Point) :
    ∫ z in strip T, wt T (z - ζ) ^ 2 = (∫ y, pa_prof y) / T ^ 4 := by
  have h := setIntegral_prod_mul (μ := (volume : Measure ℝ))
    (ν := (volume : Measure FermiLiquid.Space)) (fun _ : ℝ => (1 : ℝ))
    (fun x : FermiLiquid.Space => pa_prof (T • (x - ζ.2))) (Set.Ico 0 (1 / T)) Set.univ
  have h' : ∫ z in strip T, wt T (z - ζ) ^ 2 =
      ∫ z in Set.Ico (0 : ℝ) (1 / T) ×ˢ (Set.univ : Set FermiLiquid.Space),
        (1 : ℝ) * pa_prof (T • (z.2 - ζ.2)) ∂(volume.prod volume) := by
    simp_rw [pa_wt_sq_eq]
    rfl
  rw [h', h, Measure.restrict_univ, pa_prof_shift_integral hT]
  have h0 : (0 : ℝ) ≤ 1 / T := by positivity
  simp only [setIntegral_const, smul_eq_mul, mul_one, Measure.real, Real.volume_Ico, sub_zero]
  rw [ENNReal.toReal_ofReal h0]
  field_simp

/-! ### The row estimates -/

lemma pa_ker_mC (T : ℝ) : ker T (mC T) = FermiLiquid.propagator T := rfl

/-- Restriction of the kernel bound from the strip to the box. -/
lemma pa_row {T : ℝ} (hT : 0 < T) {m : Mom → ℂ} (hm : Integrable m (muT T))
    (hm2 : MemLp m 2 (muT T)) (L : ℝ) (x : FermiLiquid.Point) :
    IntegrableOn (fun z => ‖ker T m (x - z)‖ ^ 2) (FermiLiquid.box T L) ∧
      ∫ z in FermiLiquid.box T L, ‖ker T m (x - z)‖ ^ 2 ≤ ∫ p, ‖m p‖ ^ 2 ∂(muT T) := by
  obtain ⟨h1, h2⟩ := kernel_L2 T hT m hm hm2 x
  refine ⟨h1.mono_set (pa_box_subset T L), le_trans ?_ h2⟩
  exact setIntegral_mono_set h1 (Filter.Eventually.of_forall fun z => sq_nonneg _)
    (pa_box_subset T L).eventuallyLE

/-- Pointwise bound for the weighted kernel. -/
lemma pa_row_w_pt (T : ℝ) {m₂ : Mom → ℂ}
    (h₂ : ∀ z : FermiLiquid.Point,
      ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T m₂ z)
    (x z : FermiLiquid.Point) :
    ‖FermiLiquid.propagator T (x - z)‖ ^ 2 / wt T (z - x) ^ 2 ≤
      2 * ‖ker T (mC T) (x - z)‖ ^ 2 + 2 * T ^ 4 * ‖ker T m₂ (x - z)‖ ^ 2 := by
  have hn : ‖(z - x).2‖ = ‖(x - z).2‖ := by
    rw [Prod.snd_sub, Prod.snd_sub, norm_sub_rev]
  have hd := pa_den_pos T (x - z)
  have e1 : ‖FermiLiquid.propagator T (x - z)‖ ^ 2 / wt T (z - x) ^ 2 =
      ((1 + T ^ 2 * ‖(x - z).2‖ ^ 2) * ‖FermiLiquid.propagator T (x - z)‖) ^ 2 := by
    unfold wt
    rw [hn]
    field_simp
  have e2 : (1 + T ^ 2 * ‖(x - z).2‖ ^ 2) * ‖FermiLiquid.propagator T (x - z)‖ =
      ‖ker T (mC T) (x - z)‖ + T ^ 2 * ‖ker T m₂ (x - z)‖ := by
    rw [← h₂ (x - z), pa_ker_mC, norm_mul, Complex.norm_real, Real.norm_eq_abs,
      abs_of_nonneg (sq_nonneg _)]
    ring
  rw [e1, e2]
  nlinarith [sq_nonneg (‖ker T (mC T) (x - z)‖ - T ^ 2 * ‖ker T m₂ (x - z)‖)]

lemma pa_row_w {T : ℝ} (hT : 0 < T) (hm : Integrable (mC T) (muT T))
    (hm2 : MemLp (mC T) 2 (muT T)) {m₂ : Mom → ℂ} (hk : Integrable m₂ (muT T))
    (hk2 : MemLp m₂ 2 (muT T))
    (h₂ : ∀ z : FermiLiquid.Point,
      ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T m₂ z)
    (L : ℝ) (x : FermiLiquid.Point) :
    ∫ z in FermiLiquid.box T L, ‖FermiLiquid.propagator T (x - z)‖ ^ 2 / wt T (z - x) ^ 2 ≤
      2 * ∫ p, ‖mC T p‖ ^ 2 ∂(muT T) + 2 * T ^ 4 * ∫ p, ‖m₂ p‖ ^ 2 ∂(muT T) := by
  obtain ⟨i1, b1⟩ := pa_row hT hm hm2 L x
  obtain ⟨i2, b2⟩ := pa_row hT hk hk2 L x
  have hT4 : 0 ≤ 2 * T ^ 4 := by positivity
  calc ∫ z in FermiLiquid.box T L, ‖FermiLiquid.propagator T (x - z)‖ ^ 2 / wt T (z - x) ^ 2
      ≤ ∫ z in FermiLiquid.box T L,
          (2 * ‖ker T (mC T) (x - z)‖ ^ 2 + 2 * T ^ 4 * ‖ker T m₂ (x - z)‖ ^ 2) := by
        refine integral_mono_of_nonneg (Filter.Eventually.of_forall fun z => ?_)
          ((i1.const_mul 2).add (i2.const_mul (2 * T ^ 4)))
          (Filter.Eventually.of_forall fun z => pa_row_w_pt T h₂ x z)
        exact div_nonneg (sq_nonneg _) (sq_nonneg _)
    _ = 2 * (∫ z in FermiLiquid.box T L, ‖ker T (mC T) (x - z)‖ ^ 2) +
          2 * T ^ 4 * ∫ z in FermiLiquid.box T L, ‖ker T m₂ (x - z)‖ ^ 2 := by
        rw [integral_add (i1.const_mul 2) (i2.const_mul (2 * T ^ 4)), integral_const_mul,
          integral_const_mul]
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_left b1 zero_le_two)
          (mul_le_mul_of_nonneg_left b2 hT4)

/-! ### The weighted operator bound -/

/-- Convolution with a multiplier kernel on the box. -/
def pa_conv (T L : ℝ) (m : Mom → ℂ) (G : FermiLiquid.Point → ℂ) (x : FermiLiquid.Point) : ℂ :=
  ∫ z in FermiLiquid.box T L, ker T m (x - z) * G z

lemma pa_conv_integrand {T : ℝ} (hT : 0 < T) (L : ℝ) {m : Mom → ℂ} (hm : Integrable m (muT T))
    {G : FermiLiquid.Point → ℂ} (hG : Measurable G) (hGb : ∃ K, ∀ z, ‖G z‖ ≤ K)
    (x : FermiLiquid.Point) :
    IntegrableOn (fun z => ker T m (x - z) * G z) (FermiLiquid.box T L) := by
  obtain ⟨K, hK⟩ := hGb
  obtain ⟨hc, hb⟩ := kernel_cont T hT m hm
  have h1 : Measurable fun z => ker T m (x - z) * G z :=
    (hc.comp (continuous_const.sub continuous_id)).measurable.mul hG
  refine pa_integrableOn_box T L h1.aestronglyMeasurable
    (K := (∫ p, ‖m p‖ ∂(muT T)) * K) fun z => ?_
  rw [norm_mul]
  exact mul_le_mul (hb _) (hK z) (norm_nonneg _) (integral_nonneg fun _ => norm_nonneg _)

lemma pa_conv_sq_int {T : ℝ} (hT : 0 < T) (L : ℝ) {m : Mom → ℂ} (hm : Integrable m (muT T))
    {G : FermiLiquid.Point → ℂ} (hG : Measurable G) (hGb : ∃ K, ∀ z, ‖G z‖ ≤ K) :
    IntegrableOn (fun x => ‖pa_conv T L m G x‖ ^ 2) (FermiLiquid.box T L) := by
  obtain ⟨K, hK⟩ := hGb
  obtain ⟨hc, hb⟩ := kernel_cont T hT m hm
  have h1 : Measurable fun p : FermiLiquid.Point × FermiLiquid.Point =>
      ker T m (p.1 - p.2) * G p.2 :=
    (hc.comp (continuous_fst.sub continuous_snd)).measurable.mul (hG.comp measurable_snd)
  have h2 : StronglyMeasurable (pa_conv T L m G) :=
    h1.stronglyMeasurable.integral_prod_right' (ν := volume.restrict (FermiLiquid.box T L))
  have hM : 0 ≤ ∫ p, ‖m p‖ ∂(muT T) := integral_nonneg fun _ => norm_nonneg _
  have h3 : ∀ x, ‖pa_conv T L m G x‖ ≤
      ((∫ p, ‖m p‖ ∂(muT T)) * K) * volume.real (FermiLiquid.box T L) := by
    intro x
    refine norm_setIntegral_le_of_norm_le_const (pa_box_vol T L) fun z _ => ?_
    rw [norm_mul]
    exact mul_le_mul (hb _) (hK z) (norm_nonneg _) hM
  refine pa_integrableOn_box T L (h2.norm.pow 2).aestronglyMeasurable
    (K := (((∫ p, ‖m p‖ ∂(muT T)) * K) * volume.real (FermiLiquid.box T L)) ^ 2) fun x => ?_
  rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
  exact pow_le_pow_left₀ (norm_nonneg _) (h3 x) 2

/-- The algebraic identity behind the commutator expansion. -/
lemma pa_expand (T : ℝ) (x z ζ : FermiLiquid.Point) :
    1 + T ^ 2 * ‖(z - ζ).2‖ ^ 2 = (1 + T ^ 2 * ‖(x - ζ).2‖ ^ 2) -
      ∑ j, 2 * T ^ 2 * (x - ζ).2 j * (x - z).2 j + T ^ 2 * ‖(x - z).2‖ ^ 2 := by
  simp only [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three, Real.norm_eq_abs, sq_abs,
    Prod.snd_sub, PiLp.sub_apply]
  ring

/-- The coefficient of the first-order commutator term. -/
def pa_coef (T : ℝ) (y : FermiLiquid.Point) (j : Fin 3) : ℝ := 2 * T ^ 2 * y.2 j * wt T y

lemma pa_coef_le {T : ℝ} (hT : 0 < T) (y : FermiLiquid.Point) (j : Fin 3) :
    |pa_coef T y j| ≤ T := by
  have hd := pa_den_pos T y
  have hj : |y.2 j| ≤ ‖y.2‖ := by
    have := EuclideanSpace.norm_eq y.2
    rw [this, ← Real.sqrt_sq (abs_nonneg (y.2 j))]
    refine Real.sqrt_le_sqrt ?_
    have h := Finset.single_le_sum (f := fun i => ‖y.2 i‖ ^ 2) (fun i _ => sq_nonneg _)
      (Finset.mem_univ j)
    simpa using h
  unfold pa_coef wt
  rw [abs_mul, abs_mul, abs_of_pos (by positivity : 0 < 2 * T ^ 2),
    abs_of_pos (one_div_pos.2 hd), mul_one_div, div_le_iff₀ hd]
  have h1 : 2 * T ^ 2 * |y.2 j| ≤ 2 * T ^ 2 * ‖y.2‖ :=
    mul_le_mul_of_nonneg_left hj (by positivity)
  nlinarith [mul_nonneg hT.le (sq_nonneg (T * ‖y.2‖ - 1))]

/-- The weighted source. -/
def pa_src (T : ℝ) (ζ : FermiLiquid.Point) (F : FermiLiquid.Point → ℂ) (z : FermiLiquid.Point) :
    ℂ := (wt T (z - ζ) : ℂ) * F z

lemma pa_src_meas (T : ℝ) (ζ : FermiLiquid.Point) {F : FermiLiquid.Point → ℂ}
    (hF : Measurable F) : Measurable (pa_src T ζ F) := by
  have h : Measurable fun z => wt T (z - ζ) :=
    ((pa_wt_cont T).comp (continuous_id.sub continuous_const)).measurable
  exact (Complex.measurable_ofReal.comp h).mul hF

lemma pa_src_norm (T : ℝ) (ζ : FermiLiquid.Point) (F : FermiLiquid.Point → ℂ)
    (z : FermiLiquid.Point) : ‖pa_src T ζ F z‖ = wt T (z - ζ) * ‖F z‖ := by
  rw [pa_src, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (pa_wt_pos T _)]

lemma pa_src_bdd (T : ℝ) (ζ : FermiLiquid.Point) {F : FermiLiquid.Point → ℂ}
    (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) : ∃ K, ∀ z, ‖pa_src T ζ F z‖ ≤ K := by
  obtain ⟨K, hK⟩ := hFb
  refine ⟨K, fun z => ?_⟩
  rw [pa_src_norm]
  exact (mul_le_of_le_one_left (norm_nonneg _) (pa_wt_le_one T _)).trans (hK z)

/-- The scalar identity behind the commutator expansion. -/
lemma pa_scalar (T : ℝ) (x z ζ : FermiLiquid.Point) :
    wt T (x - ζ) = wt T (z - ζ) * (1 - ∑ j, pa_coef T (x - ζ) j * (x - z).2 j +
      T ^ 2 * wt T (x - ζ) * ‖(x - z).2‖ ^ 2) := by
  have h1 := pa_wt_mul T (x - ζ)
  have h2 := pa_wt_mul T (z - ζ)
  have h3 := pa_expand T x z ζ
  have h4 : 1 - ∑ j, pa_coef T (x - ζ) j * (x - z).2 j +
      T ^ 2 * wt T (x - ζ) * ‖(x - z).2‖ ^ 2 =
      wt T (x - ζ) * (1 + T ^ 2 * ‖(z - ζ).2‖ ^ 2) := by
    rw [h3, mul_add, mul_sub, h1, Finset.mul_sum]
    congr 1
    · congr 1
      refine Finset.sum_congr rfl fun j _ => ?_
      unfold pa_coef
      ring
    · ring
  rw [h4]
  calc wt T (x - ζ) = wt T (x - ζ) * 1 := (mul_one _).symm
    _ = wt T (x - ζ) * (wt T (z - ζ) * (1 + T ^ 2 * ‖(z - ζ).2‖ ^ 2)) := by rw [h2]
    _ = _ := by ring

/-- Commutator expansion of the weighted convolution. -/
lemma pa_conv_identity {T : ℝ} (hT : 0 < T) (L : ℝ) (i₀ : Integrable (mC T) (muT T))
    {m₁ : Fin 3 → Mom → ℂ} {m₂ : Mom → ℂ}
    (i₁ : ∀ j, Integrable (m₁ j) (muT T)) (i₂ : Integrable m₂ (muT T))
    (h₁ : ∀ j (z : FermiLiquid.Point),
      ((z.2 j : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T (m₁ j) z)
    (h₂ : ∀ z : FermiLiquid.Point,
      ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T m₂ z)
    (ζ : FermiLiquid.Point) {F : FermiLiquid.Point → ℂ} (hF : Measurable F)
    (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) (x : FermiLiquid.Point) :
    (wt T (x - ζ) : ℂ) * ∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z =
      pa_conv T L (mC T) (pa_src T ζ F) x -
        ∑ j, (pa_coef T (x - ζ) j : ℂ) * pa_conv T L (m₁ j) (pa_src T ζ F) x +
        ((T ^ 2 * wt T (x - ζ) : ℝ) : ℂ) * pa_conv T L m₂ (pa_src T ζ F) x := by
  have hG := pa_src_meas T ζ hF
  have hGb := pa_src_bdd T ζ hFb
  have I₀ := pa_conv_integrand hT L i₀ hG hGb x
  have I₁ := fun j => (pa_conv_integrand hT L (i₁ j) hG hGb x).const_mul (pa_coef T (x - ζ) j : ℂ)
  have I₂ := (pa_conv_integrand hT L i₂ hG hGb x).const_mul ((T ^ 2 * wt T (x - ζ) : ℝ) : ℂ)
  have Is := integrable_finsetSum Finset.univ fun j _ => I₁ j
  have Id : Integrable (fun z => ker T (mC T) (x - z) * pa_src T ζ F z -
      ∑ j, (pa_coef T (x - ζ) j : ℂ) * (ker T (m₁ j) (x - z) * pa_src T ζ F z))
      (volume.restrict (FermiLiquid.box T L)) := I₀.sub Is
  unfold pa_conv
  simp_rw [← integral_const_mul]
  rw [← integral_finsetSum _ fun j _ => I₁ j, ← integral_sub I₀ Is, ← integral_add Id I₂]
  refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
  have hs : (wt T (x - ζ) : ℂ) = (wt T (z - ζ) : ℂ) *
      (1 - ∑ j, (pa_coef T (x - ζ) j : ℂ) * ((x - z).2 j : ℂ) +
        ((T ^ 2 * wt T (x - ζ) : ℝ) : ℂ) * ((‖(x - z).2‖ ^ 2 : ℝ) : ℂ)) := by
    have := congrArg (fun r : ℝ => (r : ℂ)) (pa_scalar T x z ζ)
    push_cast at this ⊢
    exact this
  simp only [← h₁, ← h₂, pa_ker_mC, pa_src]
  rw [hs]
  simp only [Fin.sum_univ_three]
  ring

lemma pa_five_sq (a b c d e : ℝ) :
    (a + (b + c + d) + e) ^ 2 ≤ 5 * (a ^ 2 + (b ^ 2 + c ^ 2 + d ^ 2) + e ^ 2) := by
  nlinarith [sq_nonneg (a - b), sq_nonneg (a - c), sq_nonneg (a - d), sq_nonneg (a - e),
    sq_nonneg (b - c), sq_nonneg (b - d), sq_nonneg (b - e), sq_nonneg (c - d),
    sq_nonneg (c - e), sq_nonneg (d - e)]

/-- Pointwise bound for the weighted convolution. -/
lemma pa_conv_pt {T : ℝ} (hT : 0 < T) (L : ℝ) (i₀ : Integrable (mC T) (muT T))
    {m₁ : Fin 3 → Mom → ℂ} {m₂ : Mom → ℂ}
    (i₁ : ∀ j, Integrable (m₁ j) (muT T)) (i₂ : Integrable m₂ (muT T))
    (h₁ : ∀ j (z : FermiLiquid.Point),
      ((z.2 j : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T (m₁ j) z)
    (h₂ : ∀ z : FermiLiquid.Point,
      ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T m₂ z)
    (ζ : FermiLiquid.Point) {F : FermiLiquid.Point → ℂ} (hF : Measurable F)
    (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) (x : FermiLiquid.Point) :
    wt T (x - ζ) ^ 2 *
        ‖∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ^ 2 ≤
      5 * (‖pa_conv T L (mC T) (pa_src T ζ F) x‖ ^ 2 +
        ∑ j, T ^ 2 * ‖pa_conv T L (m₁ j) (pa_src T ζ F) x‖ ^ 2 +
        T ^ 4 * ‖pa_conv T L m₂ (pa_src T ζ F) x‖ ^ 2) := by
  have hid := pa_conv_identity hT L i₀ i₁ i₂ h₁ h₂ ζ hF hFb x
  have hw := pa_wt_pos T (x - ζ)
  have hw1 := pa_wt_le_one T (x - ζ)
  have hc : ∀ j, ‖(pa_coef T (x - ζ) j : ℂ) * pa_conv T L (m₁ j) (pa_src T ζ F) x‖ ≤
      T * ‖pa_conv T L (m₁ j) (pa_src T ζ F) x‖ := fun j => by
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_right (pa_coef_le hT _ j) (norm_nonneg _)
  have hd : ‖((T ^ 2 * wt T (x - ζ) : ℝ) : ℂ) * pa_conv T L m₂ (pa_src T ζ F) x‖ ≤
      T ^ 2 * ‖pa_conv T L m₂ (pa_src T ζ F) x‖ := by
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (sq_nonneg _) hw1) (norm_nonneg _)
  have hn : ‖(wt T (x - ζ) : ℂ) *
      ∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ≤
      ‖pa_conv T L (mC T) (pa_src T ζ F) x‖ +
        ∑ j, T * ‖pa_conv T L (m₁ j) (pa_src T ζ F) x‖ +
        T ^ 2 * ‖pa_conv T L m₂ (pa_src T ζ F) x‖ := by
    rw [hid]
    refine (norm_add_le _ _).trans (add_le_add ((norm_sub_le _ _).trans ?_) hd)
    exact add_le_add le_rfl ((norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => hc j))
  have hl : wt T (x - ζ) ^ 2 *
      ‖∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ^ 2 =
      ‖(wt T (x - ζ) : ℂ) *
        ∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ^ 2 := by
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hw, mul_pow]
  rw [hl]
  refine (pow_le_pow_left₀ (norm_nonneg _) hn 2).trans ?_
  simp only [Fin.sum_univ_three]
  refine (pa_five_sq _ _ _ _ _).trans (le_of_eq ?_)
  ring

/-- The weighted operator bound for the propagator. -/
lemma pa_op_w {T : ℝ} (hT : 0 < T) (L : ℝ) (i₀ : Integrable (mC T) (muT T))
    {m₁ : Fin 3 → Mom → ℂ} {m₂ : Mom → ℂ}
    (i₁ : ∀ j, Integrable (m₁ j) (muT T)) (i₂ : Integrable m₂ (muT T))
    (h₁ : ∀ j (z : FermiLiquid.Point),
      ((z.2 j : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T (m₁ j) z)
    (h₂ : ∀ z : FermiLiquid.Point,
      ((‖z.2‖ ^ 2 : ℝ) : ℂ) * FermiLiquid.propagator T z = ker T m₂ z)
    {S₀ S₁ S₂ : ℝ} (hS₀ : 0 ≤ S₀) (hS₁ : 0 ≤ S₁) (hS₂ : 0 ≤ S₂)
    (b₀ : ∀ p, ‖mC T p‖ ≤ S₀) (b₁ : ∀ j p, ‖m₁ j p‖ ≤ S₁) (b₂ : ∀ p, ‖m₂ p‖ ≤ S₂)
    (ζ : FermiLiquid.Point) {F : FermiLiquid.Point → ℂ} (hF : Measurable F)
    (hFb : ∃ K, ∀ z, ‖F z‖ ≤ K) :
    ∫ x in FermiLiquid.box T L, wt T (x - ζ) ^ 2 *
        ‖∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ^ 2 ≤
      5 * (S₀ ^ 2 + 3 * T ^ 2 * S₁ ^ 2 + T ^ 4 * S₂ ^ 2) *
        ∫ z in FermiLiquid.box T L, wt T (z - ζ) ^ 2 * ‖F z‖ ^ 2 := by
  have hG := pa_src_meas T ζ hF
  have hGb := pa_src_bdd T ζ hFb
  have J₀ := pa_conv_sq_int hT L i₀ hG hGb
  have J₁ := fun j => (pa_conv_sq_int hT L (i₁ j) hG hGb).const_mul (T ^ 2)
  have J₂ := (pa_conv_sq_int hT L i₂ hG hGb).const_mul (T ^ 4)
  have Js := integrable_finsetSum Finset.univ fun j _ => J₁ j
  have Jd : Integrable (fun x => ‖pa_conv T L (mC T) (pa_src T ζ F) x‖ ^ 2 +
      ∑ j, T ^ 2 * ‖pa_conv T L (m₁ j) (pa_src T ζ F) x‖ ^ 2)
      (volume.restrict (FermiLiquid.box T L)) := J₀.add Js
  have K₀ := kernel_op T hT (mC T) i₀ S₀ hS₀ b₀ L (pa_src T ζ F) hG hGb
  have K₁ := fun j => kernel_op T hT (m₁ j) (i₁ j) S₁ hS₁ (b₁ j) L (pa_src T ζ F) hG hGb
  have K₂ := kernel_op T hT m₂ i₂ S₂ hS₂ b₂ L (pa_src T ζ F) hG hGb
  have hN : ∫ z in FermiLiquid.box T L, ‖pa_src T ζ F z‖ ^ 2 =
      ∫ z in FermiLiquid.box T L, wt T (z - ζ) ^ 2 * ‖F z‖ ^ 2 := by
    refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
    simp only [pa_src_norm, mul_pow]
  rw [hN] at K₀ K₂
  simp only [hN] at K₁
  set N := ∫ z in FermiLiquid.box T L, wt T (z - ζ) ^ 2 * ‖F z‖ ^ 2 with hNdef
  have hT2 : 0 ≤ T ^ 2 := sq_nonneg _
  have hT4 : 0 ≤ T ^ 4 := by positivity
  calc ∫ x in FermiLiquid.box T L, wt T (x - ζ) ^ 2 *
        ‖∫ z in FermiLiquid.box T L, FermiLiquid.propagator T (x - z) * F z‖ ^ 2
      ≤ ∫ x in FermiLiquid.box T L, 5 * (‖pa_conv T L (mC T) (pa_src T ζ F) x‖ ^ 2 +
          ∑ j, T ^ 2 * ‖pa_conv T L (m₁ j) (pa_src T ζ F) x‖ ^ 2 +
          T ^ 4 * ‖pa_conv T L m₂ (pa_src T ζ F) x‖ ^ 2) := by
        refine integral_mono_of_nonneg (Filter.Eventually.of_forall fun x => ?_)
          ((Jd.add J₂).const_mul 5)
          (Filter.Eventually.of_forall fun x => pa_conv_pt hT L i₀ i₁ i₂ h₁ h₂ ζ hF hFb x)
        exact mul_nonneg (sq_nonneg _) (sq_nonneg _)
    _ = 5 * ((∫ x in FermiLiquid.box T L, ‖pa_conv T L (mC T) (pa_src T ζ F) x‖ ^ 2) +
          ∑ j, T ^ 2 * (∫ x in FermiLiquid.box T L, ‖pa_conv T L (m₁ j) (pa_src T ζ F) x‖ ^ 2) +
          T ^ 4 * ∫ x in FermiLiquid.box T L, ‖pa_conv T L m₂ (pa_src T ζ F) x‖ ^ 2) := by
        rw [integral_const_mul, integral_add Jd J₂, integral_add J₀ Js,
          integral_finsetSum _ fun j _ => J₁ j]
        simp only [integral_const_mul]
    _ ≤ 5 * (S₀ ^ 2 * N + ∑ _j : Fin 3, T ^ 2 * (S₁ ^ 2 * N) + T ^ 4 * (S₂ ^ 2 * N)) := by
        refine mul_le_mul_of_nonneg_left ?_ (by norm_num)
        exact add_le_add (add_le_add K₀ (Finset.sum_le_sum fun j _ =>
          mul_le_mul_of_nonneg_left (K₁ j) hT2)) (mul_le_mul_of_nonneg_left K₂ hT4)
    _ = 5 * (S₀ ^ 2 + 3 * T ^ 2 * S₁ ^ 2 + T ^ 4 * S₂ ^ 2) * N := by
        simp only [Fin.sum_univ_three]
        ring

/-! ### Assembly -/

lemma pa_const_op {T B₀ B₁ W : ℝ} (hT : 0 < T) (h₀ : 1 ≤ B₀) (h₁ : 1 ≤ B₁) (hW : 0 ≤ W) :
    5 * ((B₀ / T) ^ 2 + 3 * T ^ 2 * (B₁ / T ^ 2) ^ 2 + T ^ 4 * (B₁ / T ^ 3) ^ 2) ≤
      ((5 * (B₀ + B₁) + W) / T) ^ 2 := by
  have e : 5 * ((B₀ / T) ^ 2 + 3 * T ^ 2 * (B₁ / T ^ 2) ^ 2 + T ^ 4 * (B₁ / T ^ 3) ^ 2) =
      (5 * B₀ ^ 2 + 20 * B₁ ^ 2) / T ^ 2 := by
    field_simp
    ring
  rw [e, div_pow]
  refine div_le_div_of_nonneg_right ?_ (sq_nonneg T)
  have h2 : (5 * (B₀ + B₁)) ^ 2 ≤ (5 * (B₀ + B₁) + W) ^ 2 :=
    pow_le_pow_left₀ (by linarith) (by linarith) 2
  nlinarith [mul_nonneg (zero_le_one.trans h₀) (zero_le_one.trans h₁), sq_nonneg B₀, sq_nonneg B₁]

lemma pa_pow_le_sqrt {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) (q : ℕ) : T ^ (q + 4) ≤ √T := by
  calc T ^ (q + 4) ≤ T ^ 1 := pow_le_pow_of_le_one hT.le hT1 (by omega)
    _ = T := pow_one T
    _ ≤ √T := Real.le_sqrt_of_sq_le (by nlinarith)

lemma pa_const_row {T B₀ B₁ W s₀ s₂ : ℝ} {q : ℕ} (hT : 0 < T) (hT1 : T ≤ 1) (h₀ : 1 ≤ B₀)
    (h₁ : 1 ≤ B₁) (hW : 0 ≤ W) (hs₀ : s₀ ≤ B₀ / √T) (hs₂ : s₂ ≤ B₁ / T ^ q) :
    2 * s₀ + 2 * T ^ 4 * s₂ ≤ (5 * (B₀ + B₁) + W) / T ^ (q + 4) := by
  have hp : 0 < T ^ (q + 4) := by positivity
  have hq : 0 < T ^ q := by positivity
  have hT4 : T ^ 4 ≤ 1 := pow_le_one₀ hT.le hT1
  have a₀ : s₀ ≤ B₀ / T ^ (q + 4) :=
    hs₀.trans (div_le_div_of_nonneg_left (by linarith) hp (pa_pow_le_sqrt hT hT1 q))
  have a₂ : s₂ ≤ B₁ / T ^ (q + 4) :=
    hs₂.trans (div_le_div_of_nonneg_left (by linarith) hp
      (pow_le_pow_of_le_one hT.le hT1 (by omega)))
  have a₃ : 0 ≤ B₁ / T ^ (q + 4) := by positivity
  have a₄ : T ^ 4 * s₂ ≤ B₁ / T ^ (q + 4) :=
    (mul_le_mul_of_nonneg_left a₂ (by positivity)).trans (mul_le_of_le_one_left a₃ hT4)
  calc 2 * s₀ + 2 * T ^ 4 * s₂ ≤ 2 * (B₀ / T ^ (q + 4)) + 2 * (B₁ / T ^ (q + 4)) := by linarith
    _ = (2 * B₀ + 2 * B₁) / T ^ (q + 4) := by ring
    _ ≤ _ := div_le_div_of_nonneg_right (by linarith) hp.le

/-- Part C, the propagator. -/
theorem cont_hyp : ∃ (B : ℝ) (m : ℕ), 1 ≤ B ∧ ∀ T ∈ Set.Ioc (0 : ℝ) 1,
    ∃ (h : Type) (_ : NormedAddCommGroup h) (_ : InnerProductSpace ℂ h) (_ : CompleteSpace h)
      (u v : FermiLiquid.Point → h), ContHyp B T m u v := by
  obtain ⟨B₀, hB₀, H₀⟩ := mC_bounds
  obtain ⟨B₁, hB₁, q, H₁⟩ := mC_derivs
  have hW : 0 ≤ ∫ y, pa_prof y := integral_nonneg pa_prof_nonneg
  refine ⟨5 * (B₀ + B₁) + ∫ y, pa_prof y, q + 4, by linarith, fun T hT => ?_⟩
  have hT0 : 0 < T := hT.1
  have hT1 : T ≤ 1 := hT.2
  obtain ⟨i₀, l₀, b₀, n₀, s₀⟩ := H₀ T hT
  obtain ⟨m₁, m₂, i₁, b₁, i₂, l₂, b₂, s₂, h₁, h₂⟩ := H₁ T hT
  have hST : 0 ≤ B₀ / T := by positivity
  have hBT : B₀ / T ≤ (5 * (B₀ + B₁) + ∫ y, pa_prof y) / T :=
    div_le_div_of_nonneg_right (by linarith) hT0.le
  have hsq : ∀ (L : ℝ) (F : FermiLiquid.Point → ℂ),
      0 ≤ ∫ z in FermiLiquid.box T L, ‖F z‖ ^ 2 := fun L F =>
    integral_nonneg fun z => sq_nonneg _
  obtain ⟨u, v, cu, cv, hin, nu, nv, ou, ov⟩ :=
    multiplier_package T hT0 (mC T) i₀ (B₀ / T) hST b₀
  refine ⟨Lp ℂ 2 (muT T), inferInstance, inferInstance, inferInstance, u, v, ?_⟩
  exact
    { cont_u := cu
      cont_v := cv
      inner_eq := fun x y => hin x y
      norm_u := fun x => by
        rw [nu x]
        linarith
      norm_v := fun x => by
        rw [nv x]
        linarith
      op_u := fun L F hF hFb => (synth_op T hT0 u cu (B₀ / T) hST ou L F hF hFb).trans
        (mul_le_mul_of_nonneg_right hBT (hsq L F))
      op_v := fun L F hF hFb => (synth_op T hT0 v cv (B₀ / T) hST ov L F hF hFb).trans
        (mul_le_mul_of_nonneg_right hBT (hsq L F))
      op_w := fun L ζ F hF hFb =>
        (pa_op_w hT0 L i₀ i₁ i₂ h₁ h₂ hST (by positivity) (by positivity) b₀ b₁ b₂ ζ hF hFb).trans
          (mul_le_mul_of_nonneg_right (pa_const_op hT0 hB₀ hB₁ hW)
            (integral_nonneg fun z => mul_nonneg (sq_nonneg _) (sq_nonneg _)))
      row := fun L x => ((pa_row hT0 i₀ l₀ L x).2.trans s₀).trans
        (div_le_div_of_nonneg_right (by linarith) (Real.sqrt_nonneg T))
      row_w := fun L x => (pa_row_w hT0 i₀ l₀ i₂ l₂ h₂ L x).trans
        (pa_const_row hT0 hT1 hB₀ hB₁ hW s₀ s₂)
      wt_int := fun ζ => pa_wt_int hT0 ζ
      wt_sum := fun ζ => by
        rw [pa_wt_sum hT0 ζ]
        exact div_le_div₀ (by linarith) (by linarith) (by positivity)
          (pow_le_pow_of_le_one hT0.le hT1 (by omega)) }

end

end FLP

/-! ### Part DefsD -/

/-! Cell discretisation of the box. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- A finite measurable partition of the box into nonempty cells of diameter at most `δ`. -/
structure Cells (T L δ : ℝ) {n : ℕ} (E : Fin n → Set FermiLiquid.Point) : Prop where
  meas : ∀ i, MeasurableSet (E i)
  disj : ∀ i j, i ≠ j → Disjoint (E i) (E j)
  union : ⋃ i, E i = FermiLiquid.box T L
  nonempty : ∀ i, (E i).Nonempty
  small : ∀ i, ∀ z ∈ E i, ∀ z' ∈ E i, ‖z - z'‖ ≤ δ

/-- Vectors attached to cells (averages) and to external points (values). -/
def cellVec {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]
    (u : FermiLiquid.Point → h) {n r : ℕ} (E : Fin n → Set FermiLiquid.Point)
    (ext : Fin r → FermiLiquid.Point) : Fin n ⊕ Fin r → h :=
  Sum.elim (fun i => ⨍ z in E i, u z) (fun i => u (ext i))

/-- The covariance between cells and external points. -/
def cellC {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]
    (u v : FermiLiquid.Point → h) {n r : ℕ} (E : Fin n → Set FermiLiquid.Point)
    (ext : Fin r → FermiLiquid.Point) (x y : Fin n ⊕ Fin r) : ℂ :=
  ⟪cellVec v E ext y, cellVec u E ext x⟫

/-- The vertex weights for the interaction in the box of size `L`. -/
def cellS (T L : ℝ) (g : ℂ) {n : ℕ} (r : ℕ) (E : Fin n → Set FermiLiquid.Point) :
    Fin n ⊕ Fin r → ℂ :=
  Sum.elim (fun i => g * ((volume (E i ∩ FermiLiquid.box T L)).toReal : ℂ)) (fun _ => 0)

end

end FLP

/-! ### Part Fock -/

/-!
Fock doubling: a finite family of new annihilators is added to a given CAR family, one mode at a
time, by passing from `H` to `H ⊕ H`.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

section fk_blocks

lemma fk_ext {H : Type} {x y : WithLp 2 (H × H)} (h1 : x.fst = y.fst) (h2 : x.snd = y.snd) :
    x = y := by
  apply WithLp.ofLp_injective
  exact Prod.ext h1 h2

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- The operator on the doubled space with prescribed components. -/
def fk_mk (f g : WithLp 2 (H × H) →L[ℂ] H) : WithLp 2 (H × H) →L[ℂ] WithLp 2 (H × H) :=
  ((WithLp.prodContinuousLinearEquiv 2 ℂ H H).symm : (H × H) →L[ℂ] WithLp 2 (H × H)) ∘L (f.prod g)

/-- Block diagonal operators on the doubled space. -/
def fk_diag (A B : H →L[ℂ] H) : WithLp 2 (H × H) →L[ℂ] WithLp 2 (H × H) :=
  fk_mk (A ∘L WithLp.fstL 2 ℂ H H) (B ∘L WithLp.sndL 2 ℂ H H)

variable (H) in
/-- The new annihilator `(a, b) ↦ (b, 0)`. -/
def fk_an : WithLp 2 (H × H) →L[ℂ] WithLp 2 (H × H) := fk_mk (WithLp.sndL 2 ℂ H H) 0

variable (H) in
/-- The new creator `(a, b) ↦ (0, a)`. -/
def fk_cr : WithLp 2 (H × H) →L[ℂ] WithLp 2 (H × H) := fk_mk 0 (WithLp.fstL 2 ℂ H H)

variable (H) in
/-- The embedding `ξ ↦ (ξ, 0)`. -/
def fk_inl : H →ₗᵢ[ℂ] WithLp 2 (H × H) where
  toFun ξ := WithLp.toLp 2 (ξ, 0)
  map_add' x y := fk_ext (by simp) (by simp)
  map_smul' a x := fk_ext (by simp) (by simp)
  norm_map' x := WithLp.norm_toLp_fst 2 H H x

@[simp] lemma fk_diag_fst (A B : H →L[ℂ] H) (x : WithLp 2 (H × H)) :
    (fk_diag A B x).fst = A x.fst := rfl
@[simp] lemma fk_diag_snd (A B : H →L[ℂ] H) (x : WithLp 2 (H × H)) :
    (fk_diag A B x).snd = B x.snd := rfl
@[simp] lemma fk_an_fst (x : WithLp 2 (H × H)) : (fk_an H x).fst = x.snd := rfl
@[simp] lemma fk_an_snd (x : WithLp 2 (H × H)) : (fk_an H x).snd = 0 := rfl
@[simp] lemma fk_cr_fst (x : WithLp 2 (H × H)) : (fk_cr H x).fst = 0 := rfl
@[simp] lemma fk_cr_snd (x : WithLp 2 (H × H)) : (fk_cr H x).snd = x.fst := rfl
@[simp] lemma fk_inl_fst (x : H) : (fk_inl H x).fst = x := rfl
@[simp] lemma fk_inl_snd (x : H) : (fk_inl H x).snd = 0 := rfl

lemma fk_diag_mul (A B C D : H →L[ℂ] H) : fk_diag A B * fk_diag C D = fk_diag (A * C) (B * D) := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_diag_add (A B C D : H →L[ℂ] H) : fk_diag A B + fk_diag C D = fk_diag (A + C) (B + D) := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_diag_neg (A B : H →L[ℂ] H) : -fk_diag A B = fk_diag (-A) (-B) := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_diag_one : fk_diag (1 : H →L[ℂ] H) 1 = 1 := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_diag_zero : fk_diag (0 : H →L[ℂ] H) 0 = 0 := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_an_cr : fk_an H * fk_cr H + fk_cr H * fk_an H = 1 := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_an_an : fk_an H * fk_an H + fk_an H * fk_an H = 0 := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_an_diag (A : H →L[ℂ] H) : fk_an H * fk_diag A (-A) + fk_diag A (-A) * fk_an H = 0 := by
  ext x
  exact fk_ext (by simp) (by simp)

lemma fk_cr_diag (A : H →L[ℂ] H) : fk_cr H * fk_diag A (-A) + fk_diag A (-A) * fk_cr H = 0 := by
  ext x
  exact fk_ext (by simp) (by simp)

/-- A pair of old operators with a scalar anticommutator, extended to the doubled space. -/
lemma fk_diag_anti {A B : H →L[ℂ] H} {C : H →L[ℂ] H} (h : A * B + B * A = C) :
    fk_diag A (-A) * fk_diag B (-B) + fk_diag B (-B) * fk_diag A (-A) = fk_diag C C := by
  rw [fk_diag_mul, fk_diag_mul, fk_diag_add, ← h]
  simp

variable [CompleteSpace H]

lemma fk_star_diag (A B : H →L[ℂ] H) : star (fk_diag A B) = fk_diag (star A) (star B) := by
  rw [ContinuousLinearMap.star_eq_adjoint, eq_comm, ContinuousLinearMap.eq_adjoint_iff]
  intro x y
  simp [WithLp.prod_inner_apply, ContinuousLinearMap.star_eq_adjoint,
    ContinuousLinearMap.adjoint_inner_left]

lemma fk_star_an : star (fk_an H) = fk_cr H := by
  rw [ContinuousLinearMap.star_eq_adjoint, eq_comm, ContinuousLinearMap.eq_adjoint_iff]
  intro x y
  simp [WithLp.prod_inner_apply]

end fk_blocks

/-- The doubling statement with an arbitrary finite set `κ'` of new modes. -/
def fk_Dbl {κ H : Type} [DecidableEq κ] [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] (c : κ → H →L[ℂ] H)
    (κ' : Type) [Fintype κ'] [DecidableEq κ'] : Prop :=
  ∃ (H' : Type) (_ : NormedAddCommGroup H') (_ : InnerProductSpace ℂ H') (_ : CompleteSpace H')
    (c' : κ → H' →L[ℂ] H') (e : κ' → H' →L[ℂ] H') (ι : H →ₗᵢ[ℂ] H') (Γ : H' →L[ℂ] H'),
    IsCAR c' ∧ IsCAR e ∧
    (∀ k l, c' k * e l + e l * c' k = 0) ∧
    (∀ k l, c' k * star (e l) + star (e l) * c' k = 0) ∧
    (∀ k ξ, e k (ι ξ) = 0) ∧ (∀ k ξ, c' k (ι ξ) = ι (c k ξ)) ∧
    (∀ ξ, Γ (ι ξ) = ι ξ) ∧ Γ * Γ = 1 ∧ star Γ = Γ ∧
    (∀ k, Γ * c' k = c' k * Γ) ∧ (∀ k, Γ * e k = -(e k * Γ)) ∧
    (∀ v, Γ v = -v → ‖v‖ ^ 2 ≤ ∑ k, ‖e k v‖ ^ 2)

section fk_induction

variable {κ H : Type} [DecidableEq κ] [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] (c : κ → H →L[ℂ] H)

/-- No new modes. -/
lemma fk_Dbl_empty (hc : IsCAR c) (κ' : Type) [Fintype κ'] [DecidableEq κ'] [IsEmpty κ'] :
    fk_Dbl c κ' := by
  refine ⟨H, inferInstance, inferInstance, inferInstance, c, fun k => isEmptyElim k,
    LinearIsometry.id, 1, hc, ⟨fun k => isEmptyElim k, fun k => isEmptyElim k⟩,
    fun _ k => isEmptyElim k, fun _ k => isEmptyElim k, fun k => isEmptyElim k, fun _ _ => rfl,
    fun _ => rfl, one_mul 1, star_one _, fun _ => by rw [one_mul, mul_one],
    fun k => isEmptyElim k, ?_⟩
  intro v hv
  have h1 : (2 : ℂ) • v = 0 := by
    rw [two_smul]
    exact add_eq_zero_iff_eq_neg.mpr hv
  have h0 : v = 0 := (smul_eq_zero.mp h1).resolve_left two_ne_zero
  simp [h0]

/-- Renaming of the new modes. -/
lemma fk_Dbl_equiv {κ₁ κ₂ : Type} [Fintype κ₁] [DecidableEq κ₁] [Fintype κ₂] [DecidableEq κ₂]
    (f : κ₁ ≃ κ₂) (h : fk_Dbl c κ₁) : fk_Dbl c κ₂ := by
  obtain ⟨H', i1, i2, i3, c', e, ι, Γ, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12⟩ := h
  refine ⟨H', i1, i2, i3, c', fun k => e (f.symm k), ι, Γ, h1, ⟨fun k l => h2.anti _ _, ?_⟩,
    fun k l => h3 _ _, fun k l => h4 _ _, fun k => h5 _, h6, h7, h8, h9, h10, fun k => h11 _, ?_⟩
  · intro k l
    simp [h2.car]
  · intro v hv
    refine (h12 v hv).trans (le_of_eq ?_)
    exact (Equiv.sum_comp f.symm (fun k => ‖e k v‖ ^ 2)).symm

/-- One more mode. -/
lemma fk_Dbl_option {κ' : Type} [Fintype κ'] [DecidableEq κ'] [DecidableEq (Option κ')]
    (h : fk_Dbl c κ') : fk_Dbl c (Option κ') := by
  obtain ⟨H', i1, i2, i3, c', e, ι, Γ, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12⟩ := h
  refine ⟨WithLp 2 (H' × H'), inferInstance, inferInstance, inferInstance,
    fun k => fk_diag (c' k) (-c' k),
    fun k => k.elim (fk_an H') (fun k => fk_diag (e k) (-e k)),
    (fk_inl H').comp ι, fk_diag Γ (-Γ), ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · refine ⟨fun k l => ?_, fun k l => ?_⟩
    · rw [fk_diag_anti (h1.anti k l), fk_diag_zero]
    · rw [fk_star_diag, star_neg, fk_diag_anti (h1.car k l)]
      split_ifs
      · exact fk_diag_one
      · exact fk_diag_zero
  · refine ⟨fun k l => ?_, fun k l => ?_⟩
    · rcases k with _ | k <;> rcases l with _ | l
      · exact fk_an_an
      · exact fk_an_diag _
      · exact (add_comm _ _).trans (fk_an_diag _)
      · exact (fk_diag_anti (h2.anti k l)).trans fk_diag_zero
    · rcases k with _ | k <;> rcases l with _ | l
      · simp only [Option.elim, fk_star_an, ite_true]
        exact fk_an_cr
      · simp only [Option.elim, fk_star_diag, star_neg, reduceCtorEq, ite_false]
        exact fk_an_diag _
      · simp only [Option.elim, fk_star_an, reduceCtorEq, ite_false]
        exact (add_comm _ _).trans (fk_cr_diag _)
      · simp only [Option.elim, fk_star_diag, star_neg, Option.some.injEq]
        rw [fk_diag_anti (h2.car k l)]
        split_ifs
        · exact fk_diag_one
        · exact fk_diag_zero
  · intro k l
    rcases l with _ | l
    · exact (add_comm _ _).trans (fk_an_diag _)
    · exact (fk_diag_anti (h3 k l)).trans fk_diag_zero
  · intro k l
    rcases l with _ | l
    · simp only [Option.elim, fk_star_an]
      exact (add_comm _ _).trans (fk_cr_diag _)
    · simp only [Option.elim, fk_star_diag, star_neg]
      exact (fk_diag_anti (h4 k l)).trans fk_diag_zero
  · intro k ξ
    rcases k with _ | k
    · exact fk_ext (by simp) (by simp)
    · exact fk_ext (by simp [h5]) (by simp)
  · intro k ξ
    exact fk_ext (by simp [h6]) (by simp)
  · intro ξ
    exact fk_ext (by simp [h7]) (by simp)
  · rw [fk_diag_mul, neg_mul_neg, h8, fk_diag_one]
  · rw [fk_star_diag, star_neg, h9]
  · intro k
    simp only [fk_diag_mul, neg_mul_neg, h10]
  · intro k
    rcases k with _ | k
    · ext x
      exact fk_ext (by simp) (by simp)
    · simp only [Option.elim, fk_diag_mul, neg_mul_neg, h11, fk_diag_neg]
  · intro v hv
    have e1 : Γ v.fst = -v.fst := congrArg WithLp.fst hv
    have e2 : Γ v.snd = v.snd := by
      have : -(Γ v.snd) = -v.snd := congrArg WithLp.snd hv
      exact neg_injective this
    rw [Fintype.sum_option, WithLp.prod_norm_sq_eq_of_L2]
    have k1 := h12 _ e1
    have k2 : ‖(fk_an H') v‖ ^ 2 = ‖v.snd‖ ^ 2 := by
      rw [WithLp.prod_norm_sq_eq_of_L2]; simp
    have k3 : ∀ k, ‖e k v.fst‖ ^ 2 ≤ ‖fk_diag (e k) (-e k) v‖ ^ 2 := by
      intro k
      rw [WithLp.prod_norm_sq_eq_of_L2]
      simp only [fk_diag_fst]
      nlinarith [sq_nonneg ‖((fk_diag (e k) (-e k)) v).snd‖]
    have k4 := Finset.sum_le_sum (fun k (_ : k ∈ Finset.univ) => k3 k)
    simp only [Option.elim]
    linarith

/-- The doubling statement holds for every finite set of new modes. -/
theorem fk_doubling (hc : IsCAR c) (κ' : Type) [i : Fintype κ'] [d : DecidableEq κ'] :
    fk_Dbl c κ' := by
  suffices h : ∀ d : DecidableEq κ', @fk_Dbl κ H _ _ _ _ c κ' i d from h d
  refine Fintype.induction_empty_option
    (P := fun α _ => ∀ d : DecidableEq α, @fk_Dbl κ H _ _ _ _ c α _ d) ?_ ?_ ?_ κ'
  · intro α β _ f h d
    exact @fk_Dbl_equiv κ H _ _ _ _ c α β (Fintype.ofEquiv β f.symm) f.decidableEq _ d f
      (h f.decidableEq)
  · intro d
    exact fk_Dbl_empty c hc PEmpty
  · intro α _ h d
    classical
    exact fk_Dbl_option c (h _)

end fk_induction

/-- Doubling: a second, independent family `e` with a vacuum. -/
theorem exists_doubling {κ H : Type} [Fintype κ] [DecidableEq κ] [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] (c : κ → H →L[ℂ] H) (hc : IsCAR c) :
    ∃ (H' : Type) (_ : NormedAddCommGroup H') (_ : InnerProductSpace ℂ H') (_ : CompleteSpace H')
      (c' e : κ → H' →L[ℂ] H') (ι : H →ₗᵢ[ℂ] H') (Γ : H' →L[ℂ] H'),
      IsCAR c' ∧ IsCAR e ∧
      (∀ k l, c' k * e l + e l * c' k = 0) ∧
      (∀ k l, c' k * star (e l) + star (e l) * c' k = 0) ∧
      (∀ k ξ, e k (ι ξ) = 0) ∧ (∀ k ξ, c' k (ι ξ) = ι (c k ξ)) ∧
      (∀ ξ, Γ (ι ξ) = ι ξ) ∧ Γ * Γ = 1 ∧ star Γ = Γ ∧
      (∀ k, Γ * c' k = c' k * Γ) ∧ (∀ k, Γ * e k = -(e k * Γ)) ∧
      (∀ v, Γ v = -v → ‖v‖ ^ 2 ≤ ∑ k, ‖e k v‖ ^ 2) :=
  fk_doubling c hc κ

/-- Fock space with vacuum. -/
theorem exists_fock (κ : Type) [Fintype κ] [DecidableEq κ] :
    ∃ (H : Type) (_ : NormedAddCommGroup H) (_ : InnerProductSpace ℂ H) (_ : CompleteSpace H)
      (e : κ → H →L[ℂ] H) (Ω : H), IsCAR e ∧ ‖Ω‖ = 1 ∧ ∀ k, e k Ω = 0 := by
  have hc : IsCAR (fun k : Empty => (isEmptyElim k : ℂ →L[ℂ] ℂ)) :=
    ⟨fun k => isEmptyElim k, fun k => isEmptyElim k⟩
  obtain ⟨H', i1, i2, i3, c', e, ι, Γ, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12⟩ :=
    fk_doubling _ hc κ
  exact ⟨H', i1, i2, i3, e, ι 1, h2, by rw [ι.norm_map, norm_one], fun k => h5 k 1⟩

end

end FLP

/-! ### Part GI -/

/-!
Gradient inequality for odd homogeneous polynomials in a CAR family.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- Evaluation of a noncommutative polynomial at a family of elements of an algebra. -/
abbrev ev {κ A : Type} [Ring A] [Algebra ℂ A] (c : κ → A) : FreeAlgebra ℂ κ →ₐ[ℂ] A :=
  FreeAlgebra.lift ℂ c

/-- Homogeneous noncommutative polynomials of degree one. -/
abbrev genSpan (κ : Type) : Submodule ℂ (FreeAlgebra ℂ κ) :=
  Submodule.span ℂ (Set.range (FreeAlgebra.ι ℂ : κ → FreeAlgebra ℂ κ))

/-- The derivative of a polynomial with respect to the mode `k`, as an operator:
the anticommutator with `star (c k)`. -/
abbrev dv {κ H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (c : κ → H →L[ℂ] H) (k : κ) (F : H →L[ℂ] H) : H →L[ℂ] H := star (c k) * F + F * star (c k)

section gi_algebra

variable {κ A : Type} [Ring A] [Algebra ℂ A]

/-- An element anticommuting with all generators anticommutes with all linear forms. -/
lemma gi_anti_one (c : κ → A) (d : A) (hd : ∀ k, d * c k = -(c k * d))
    (m : FreeAlgebra ℂ κ) (hm : m ∈ genSpan κ) : d * ev c m = -(ev c m * d) := by
  induction hm using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨k, rfl⟩ := hx
    simpa using hd k
  | zero => simp
  | add x y _ _ hx hy => rw [map_add, mul_add, add_mul, hx, hy, neg_add]
  | smul a x _ hx => rw [map_smul, mul_smul_comm, smul_mul_assoc, hx, smul_neg]

/-- An element anticommuting with all generators passes a polynomial of degree `N` with the
sign `(-1) ^ N`. -/
lemma gi_anti_pow (c : κ → A) (d : A) (hd : ∀ k, d * c k = -(c k * d)) (N : ℕ)
    (P : FreeAlgebra ℂ κ) (hP : P ∈ genSpan κ ^ N) :
    d * ev c P = (-1 : ℂ) ^ N • (ev c P * d) := by
  induction hP using Submodule.pow_induction_on_left' with
  | algebraMap r => simp [Algebra.commutes]
  | add x y i _ _ hx hy => rw [map_add, mul_add, add_mul, hx, hy, smul_add]
  | mem_mul m hm i x _ hx =>
    rw [map_mul, ← mul_assoc, gi_anti_one c d hd m hm, neg_mul, mul_assoc, hx, pow_succ,
      mul_smul_comm, mul_neg_one, neg_smul, mul_assoc]

lemma gi_anti_odd (c : κ → A) (d : A) (hd : ∀ k, d * c k = -(c k * d)) (N : ℕ) (hN : Odd N)
    (P : FreeAlgebra ℂ κ) (hP : P ∈ genSpan κ ^ N) : d * ev c P = -(ev c P * d) := by
  rw [gi_anti_pow c d hd N P hP, hN.neg_one_pow, neg_one_smul]

lemma gi_smul_one (c : κ → A) (a : ℂ) (m : FreeAlgebra ℂ κ) (hm : m ∈ genSpan κ) :
    ev (fun k => a • c k) m = a • ev c m := by
  induction hm using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨k, rfl⟩ := hx
    simp
  | zero => simp
  | add x y _ _ hx hy => rw [map_add, map_add, hx, hy, smul_add]
  | smul b x _ hx => rw [map_smul, map_smul, hx, smul_comm]

/-- Homogeneity. -/
lemma gi_smul_pow (c : κ → A) (a : ℂ) (N : ℕ) (P : FreeAlgebra ℂ κ) (hP : P ∈ genSpan κ ^ N) :
    ev (fun k => a • c k) P = a ^ N • ev c P := by
  induction hP using Submodule.pow_induction_on_left' with
  | algebraMap r => simp
  | add x y i _ _ hx hy => rw [map_add, map_add, hx, hy, smul_add]
  | mem_mul m hm i x _ hx =>
    rw [map_mul, map_mul, gi_smul_one c a m hm, hx, smul_mul_smul_comm, pow_succ']

/-- Intertwining by an element of the algebra. -/
lemma gi_intertwine (c c₂ : κ → A) (g : A) (hg : ∀ k, g * c k = c₂ k * g)
    (P : FreeAlgebra ℂ κ) : g * ev c P = ev c₂ P * g := by
  induction P using FreeAlgebra.induction with
  | grade0 r => simp [Algebra.commutes]
  | grade1 k => simpa using hg k
  | mul a b ha hb => rw [map_mul, map_mul, ← mul_assoc, ha, mul_assoc, hb, mul_assoc]
  | add a b ha hb => rw [map_add, map_add, mul_add, add_mul, ha, hb]

end gi_algebra

/-- Intertwining by a map between two spaces. -/
lemma gi_embed {κ H H' : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    [NormedAddCommGroup H'] [InnerProductSpace ℂ H'] (c : κ → H →L[ℂ] H) (c' : κ → H' →L[ℂ] H')
    (ι : H →ₗᵢ[ℂ] H') (hι : ∀ k ξ, c' k (ι ξ) = ι (c k ξ)) (P : FreeAlgebra ℂ κ) (ξ : H) :
    ev c' P (ι ξ) = ι (ev c P ξ) := by
  induction P using FreeAlgebra.induction generalizing ξ with
  | grade0 r => simp [Algebra.algebraMap_eq_smul_one]
  | grade1 k => simpa using hι k ξ
  | mul a b ha hb => simp [ha, hb]
  | add a b ha hb => simp [ha, hb]

/-- The normalisation of the two rotated families. -/
def gi_s : ℂ := ((√2 : ℝ) : ℂ)⁻¹

lemma gi_s_mul : gi_s * gi_s = 1 / 2 := by
  rw [gi_s, ← mul_inv, ← Complex.ofReal_mul, Real.mul_self_sqrt (by norm_num)]
  norm_num

lemma gi_s_star : star gi_s = gi_s := by
  rw [gi_s, star_inv₀]
  simp [Complex.conj_ofReal]

lemma gi_s_norm : ‖gi_s‖ ^ 2 = 1 / 2 := by
  rw [pow_two, ← norm_mul, gi_s_mul]
  norm_num

section gi_hilbert

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

/-- Adjoint of an anticommutation relation. -/
lemma gi_star_anti {A B : H →L[ℂ] H} (h : A * B = -(B * A)) :
    star A * star B = -(star B * star A) := by
  have := congrArg star h
  rw [star_mul, star_neg, star_mul] at this
  rw [this, neg_neg]

/-- A self-adjoint involution is isometric. -/
lemma gi_inv_norm (Γ : H →L[ℂ] H) (h1 : Γ * Γ = 1) (h2 : star Γ = Γ) (v : H) : ‖Γ v‖ = ‖v‖ := by
  have h3 : ⟪Γ v, Γ v⟫ = ⟪v, v⟫ := by
    rw [← ContinuousLinearMap.adjoint_inner_left, ← ContinuousLinearMap.star_eq_adjoint, h2,
      ← mul_apply_eq_comp, h1, one_apply_eq_self]
  have h4 : ‖Γ v‖ ^ 2 = ‖v‖ ^ 2 := by
    rw [← inner_self_eq_norm_sq (𝕜 := ℂ), ← inner_self_eq_norm_sq (𝕜 := ℂ), h3]
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp h4

/-- The form `-⟪v, Γ v⟫` is bounded by the square of the odd part of `v`. -/
lemma gi_odd_part (Γ : H →L[ℂ] H) (h1 : Γ * Γ = 1) (h2 : star Γ = Γ) (v : H) :
    -(⟪v, Γ v⟫).re ≤ ‖(1 / 2 : ℂ) • (v - Γ v)‖ ^ 2 := by
  have h3 := gi_inv_norm Γ h1 h2 v
  have h4 : ‖v - Γ v‖ ^ 2 = ‖v‖ ^ 2 - 2 * (⟪v, Γ v⟫).re + ‖Γ v‖ ^ 2 := by
    have := norm_sub_sq (𝕜 := ℂ) v (Γ v)
    simpa using this
  have h5 : -(⟪v, Γ v⟫).re ≤ ‖v‖ * ‖Γ v‖ := by
    have := Complex.abs_re_le_norm ⟪v, Γ v⟫
    have h6 := norm_inner_le_norm (𝕜 := ℂ) v (Γ v)
    exact (neg_le_abs _).trans (this.trans h6)
  rw [norm_smul, mul_pow, h4, h3]
  rw [h3] at h5
  norm_num
  nlinarith

/-- Rotated families: the sum is again a CAR family. -/
lemma gi_ct_car {κ : Type} [DecidableEq κ] {c' e : κ → H →L[ℂ] H} (h1 : IsCAR c') (h2 : IsCAR e)
    (h3 : ∀ k l, c' k * e l + e l * c' k = 0)
    (h4 : ∀ k l, c' k * star (e l) + star (e l) * c' k = 0) :
    IsCAR (fun k => gi_s • (c' k + e k)) := by
  have h4' : ∀ k l, e k * star (c' l) + star (c' l) * e k = 0 := by
    intro k l
    have := congrArg star (h4 l k)
    rw [star_add, star_mul, star_mul, star_star, star_zero] at this
    exact this
  refine ⟨fun k l => ?_, fun k l => ?_⟩
  · have : (gi_s • (c' k + e k)) * (gi_s • (c' l + e l)) +
        (gi_s • (c' l + e l)) * (gi_s • (c' k + e k)) =
        (gi_s * gi_s) • ((c' k * c' l + c' l * c' k) + (c' k * e l + e l * c' k) +
          (c' l * e k + e k * c' l) + (e k * e l + e l * e k)) := by
      rw [smul_mul_smul_comm, smul_mul_smul_comm, ← smul_add]
      congr 1
      noncomm_ring
    rw [this, h1.anti, h2.anti, h3, h3]
    simp
  · have : (gi_s • (c' k + e k)) * star (gi_s • (c' l + e l)) +
        star (gi_s • (c' l + e l)) * (gi_s • (c' k + e k)) =
        (gi_s * gi_s) • ((c' k * star (c' l) + star (c' l) * c' k) +
          (c' k * star (e l) + star (e l) * c' k) +
          (e k * star (c' l) + star (c' l) * e k) + (e k * star (e l) + star (e l) * e k)) := by
      rw [star_smul, gi_s_star, star_add, smul_mul_smul_comm, smul_mul_smul_comm, ← smul_add]
      congr 1
      noncomm_ring
    rw [this, h1.car, h2.car, h4, h4', gi_s_mul]
    split_ifs
    · rw [add_zero, add_zero, ← two_smul ℂ (1 : H →L[ℂ] H), smul_smul]
      norm_num
    · simp

/-- The adjoint of the difference family anticommutes with the sum family. -/
lemma gi_cross {κ : Type} [DecidableEq κ] {c' e : κ → H →L[ℂ] H} (h1 : IsCAR c') (h2 : IsCAR e)
    (h4 : ∀ k l, c' k * star (e l) + star (e l) * c' k = 0) (k l : κ) :
    star (gi_s • (c' l - e l)) * (gi_s • (c' k + e k)) =
      -((gi_s • (c' k + e k)) * star (gi_s • (c' l - e l))) := by
  have h4' : ∀ k l, e k * star (c' l) + star (c' l) * e k = 0 := by
    intro k l
    have := congrArg star (h4 l k)
    rw [star_add, star_mul, star_mul, star_star, star_zero] at this
    exact this
  rw [eq_neg_iff_add_eq_zero]
  have : star (gi_s • (c' l - e l)) * (gi_s • (c' k + e k)) +
        (gi_s • (c' k + e k)) * star (gi_s • (c' l - e l)) =
        (gi_s * gi_s) • ((c' k * star (c' l) + star (c' l) * c' k) -
          (c' k * star (e l) + star (e l) * c' k) +
          (e k * star (c' l) + star (c' l) * e k) - (e k * star (e l) + star (e l) * e k)) := by
      rw [star_smul, gi_s_star, star_sub, smul_mul_smul_comm, smul_mul_smul_comm, ← smul_add]
      congr 1
      noncomm_ring
  rw [this, h1.car, h2.car, h4, h4']
  simp

/-- The square of the norm of a common value of two operators whose adjoint pair anticommutes. -/
lemma gi_norm_sq {F G Γ : H →L[ℂ] H} (h1 : Γ * Γ = 1) (h2 : star Γ = Γ)
    (h3 : star G * F = -(F * star G)) (h4 : Γ * F = G * Γ) {x y : H} (hx : Γ x = x)
    (hF : F x = y) (hG : G x = y) :
    ‖y‖ ^ 2 = -(⟪star F x, Γ (star F x)⟫).re := by
  have h5 : star F * Γ = Γ * star G := by
    have := congrArg star h4
    rwa [star_mul, star_mul, h2] at this
  have h6 : star G x = Γ (star F x) := by
    have e1 : Γ (star G x) = star F x := by
      rw [← mul_apply_eq_comp, ← h5, mul_apply_eq_comp, hx]
    rw [← e1, ← mul_apply_eq_comp, h1, one_apply_eq_self]
  have h7 : ⟪y, y⟫ = -⟪star F x, Γ (star F x)⟫ := by
    calc ⟪y, y⟫ = ⟪G x, F x⟫ := by rw [hF, hG]
      _ = ⟪x, (star G * F) x⟫ := by
        rw [mul_apply_eq_comp, ContinuousLinearMap.star_eq_adjoint,
          ContinuousLinearMap.adjoint_inner_right]
      _ = -⟪x, F (star G x)⟫ := by
        rw [h3, neg_apply, inner_neg_right, mul_apply_eq_comp]
      _ = -⟪star F x, Γ (star F x)⟫ := by
        rw [h6, ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_left]
  have h8 : (⟪y, y⟫).re = ‖y‖ ^ 2 := inner_self_eq_norm_sq (𝕜 := ℂ) y
  rw [← h8, h7, Complex.neg_re]

/-- The lower bound for the odd part of a vector, in terms of the vector itself. -/
lemma gi_odd_le {κ : Type} [Fintype κ] {e : κ → H →L[ℂ] H} {Γ : H →L[ℂ] H} (h1 : Γ * Γ = 1)
    (h2 : star Γ = Γ) (h3 : ∀ k, Γ * e k = -(e k * Γ))
    (h4 : ∀ v, Γ v = -v → ‖v‖ ^ 2 ≤ ∑ k, ‖e k v‖ ^ 2) (v : H) :
    -(⟪v, Γ v⟫).re ≤ ∑ k, ‖e k v‖ ^ 2 := by
  refine (gi_odd_part Γ h1 h2 v).trans ((h4 _ ?_).trans (Finset.sum_le_sum fun k _ => ?_))
  · rw [map_smul, map_sub, ← mul_apply_eq_comp, h1, one_apply_eq_self, ← smul_neg, neg_sub]
  · have e1 : e k (Γ v) = -(Γ (e k v)) := by
      have := congrArg (fun T : H →L[ℂ] H => T v) (h3 k)
      simp only [mul_apply_eq_comp, neg_apply] at this
      rw [this, neg_neg]
    have e2 : ‖e k ((1 / 2 : ℂ) • (v - Γ v))‖ ≤ ‖e k v‖ := by
      rw [map_smul, map_sub, e1, sub_neg_eq_add, norm_smul]
      have := norm_add_le (e k v) (Γ (e k v))
      rw [gi_inv_norm Γ h1 h2] at this
      norm_num
      linarith
    exact pow_le_pow_left₀ (norm_nonneg _) e2 2

/-- The gradient inequality applied to a vector. -/
theorem gi_point {κ : Type} [Fintype κ] [DecidableEq κ] (N : ℕ) (hN : Odd N)
    (P : FreeAlgebra ℂ κ) (hP : P ∈ (genSpan κ) ^ N) (K : ℝ)
    (h : ∀ (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
      (c : κ → H →L[ℂ] H), IsCAR c → ∀ ξ : H,
        ∑ k, ‖star (dv c k (ev c P)) ξ‖ ^ 2 ≤ K ^ 2 * ‖ξ‖ ^ 2)
    (c : κ → H →L[ℂ] H) (hc : IsCAR c) (ξ : H) :
    ‖ev c P ξ‖ ^ 2 ≤ 2 ^ (N - 1) * K ^ 2 * ‖ξ‖ ^ 2 := by
  obtain ⟨H', i1, i2, i3, c', e, ι, Γ, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12⟩ :=
    exists_doubling c hc
  set ct : κ → H' →L[ℂ] H' := fun k => gi_s • (c' k + e k) with hct
  set cp : κ → H' →L[ℂ] H' := fun k => gi_s • (c' k - e k) with hcp
  have k1 : IsCAR ct := gi_ct_car h1 h2 h3 h4
  have k2 : ∀ k l, star (cp l) * ct k = -(ct k * star (cp l)) := gi_cross h1 h2 h4
  set F := ev ct P with hF
  set G := ev cp P with hG
  have a1 : ∀ l, star (cp l) * F = -(F * star (cp l)) := fun l =>
    gi_anti_odd ct _ (fun k => k2 k l) N hN P hP
  have a2 : ∀ l, star F * cp l = -(cp l * star F) := by
    intro l
    have := gi_star_anti (a1 l)
    rw [star_star] at this
    rw [this, neg_neg]
  have a3 : star F * G = -(G * star F) := gi_anti_odd cp _ a2 N hN P hP
  have a4 : star G * F = -(F * star G) := by
    have := gi_star_anti a3
    rw [star_star] at this
    rw [this, neg_neg]
  have b1 : F (ι ξ) = ι (gi_s ^ N • ev c P ξ) := by
    rw [hF, gi_embed (fun k => gi_s • c k) ct ι _ P ξ, gi_smul_pow c gi_s N P hP, smul_apply]
    intro k η
    simp [hct, h5, h6]
  have b2 : G (ι ξ) = ι (gi_s ^ N • ev c P ξ) := by
    rw [hG, gi_embed (fun k => gi_s • c k) cp ι _ P ξ, gi_smul_pow c gi_s N P hP, smul_apply]
    intro k η
    simp [hcp, h5, h6]
  have b3 : Γ * F = G * Γ := by
    refine gi_intertwine ct cp Γ (fun k => ?_) P
    simp only [hct, hcp]
    rw [mul_smul_comm, smul_mul_assoc, mul_add, sub_mul, h10, h11, sub_eq_add_neg]
  have c1 := gi_norm_sq h8 h9 a4 b3 (h7 ξ) b1 b2
  have c2 := gi_odd_le h8 h9 h11 h12 (star F (ι ξ))
  have c3 : ∀ k, e k (star F (ι ξ)) = gi_s • star (dv ct k F) (ι ξ) := by
    intro k
    have d1 : e k = gi_s • (ct k - cp k) := by
      simp only [hct, hcp]
      rw [← smul_sub, smul_smul, gi_s_mul, add_sub_sub_cancel, ← two_smul ℂ (e k), smul_smul]
      norm_num
    have d2 : e k * star F + star F * e k = gi_s • star (dv ct k F) := by
      rw [star_add, star_mul, star_mul, star_star, d1, smul_mul_assoc, mul_smul_comm,
        ← smul_add, sub_mul, mul_sub, a2 k]
      congr 1
      abel
    have d3 := congrArg (fun T : H' →L[ℂ] H' => T (ι ξ)) d2
    simp only [add_apply, mul_apply_eq_comp, h5, map_zero, add_zero, smul_apply] at d3
    exact d3
  have c4 : ∑ k, ‖e k (star F (ι ξ))‖ ^ 2 ≤ 1 / 2 * (K ^ 2 * ‖ξ‖ ^ 2) := by
    have := h H' ct k1 (ι ξ)
    rw [ι.norm_map] at this
    simp only [c3, norm_smul, mul_pow, gi_s_norm]
    rw [← Finset.mul_sum]
    linarith
  have c5 : ‖ι (gi_s ^ N • ev c P ξ)‖ ^ 2 = (1 / 2) ^ N * ‖ev c P ξ‖ ^ 2 := by
    rw [ι.norm_map, norm_smul, mul_pow, norm_pow, ← pow_mul, mul_comm N 2, pow_mul, gi_s_norm]
  have c6 : (1 / 2 : ℝ) ^ N * ‖ev c P ξ‖ ^ 2 ≤ 1 / 2 * (K ^ 2 * ‖ξ‖ ^ 2) := by
    rw [← c5, c1]
    exact c2.trans c4
  obtain ⟨m, rfl⟩ : ∃ m, N = m + 1 := ⟨N - 1, by have := hN.pos; omega⟩
  have c7 : (2 : ℝ) ^ (m + 1) * (1 / 2) ^ (m + 1) = 1 := by
    rw [← mul_pow]
    norm_num
  have c8 := mul_le_mul_of_nonneg_left c6 (by positivity : (0 : ℝ) ≤ 2 ^ (m + 1))
  rw [← mul_assoc, c7, one_mul] at c8
  refine c8.trans (le_of_eq ?_)
  rw [Nat.add_sub_cancel, pow_succ]
  ring

end gi_hilbert

/-- Gradient inequality for odd homogeneous polynomials in a family of annihilators. -/
theorem gradient_bound {κ : Type} [Fintype κ] [DecidableEq κ] (N : ℕ) (hN : Odd N)
    (P : FreeAlgebra ℂ κ) (hP : P ∈ (genSpan κ) ^ N) (K : ℝ) (hK : 0 ≤ K)
    (h : ∀ (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
      (c : κ → H →L[ℂ] H), IsCAR c → ∀ ξ : H,
        ∑ k, ‖star (dv c k (ev c P)) ξ‖ ^ 2 ≤ K ^ 2 * ‖ξ‖ ^ 2)
    (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (c : κ → H →L[ℂ] H) (hc : IsCAR c) :
    ‖ev c P‖ ^ 2 ≤ 2 ^ (N - 1) * K ^ 2 := by
  have _ := hK
  have h0 : (0 : ℝ) ≤ 2 ^ (N - 1) * K ^ 2 := by positivity
  have h1 : ‖ev c P‖ ≤ √(2 ^ (N - 1) * K ^ 2) := by
    refine ContinuousLinearMap.opNorm_le_bound _ (Real.sqrt_nonneg _) fun ξ => ?_
    refine (sq_le_sq₀ (norm_nonneg _) (by positivity)).mp ?_
    rw [mul_pow, Real.sq_sqrt h0]
    exact gi_point N hN P hP K h c hc ξ
  calc ‖ev c P‖ ^ 2 ≤ √(2 ^ (N - 1) * K ^ 2) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
    _ = 2 ^ (N - 1) * K ^ 2 := Real.sq_sqrt h0

end

end FLP

/-! ### Part Chain1 -/

/-!
Heat-bath chain, part 1: norms of fields, vector-valued extensions, weighted norms, odd operators
and their gradients.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

section general
variable {κ : Type} [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] [CompleteSpace H]

/-- `A A* + A* A = ∑ |a k|²` for a field `A`. -/
theorem ch_fld_car {c : κ → H →L[ℂ] H} (hc : IsCAR c) (a : κ → ℂ) :
    fld c a * star (fld c a) + star (fld c a) * fld c a =
      ((∑ k, ‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H) := by
  unfold fld
  rw [star_sum, Finset.sum_mul_sum, Finset.sum_mul_sum]
  rw [Finset.sum_comm (f := fun l k => star (a l • c l) * (a k • c k)), ← Finset.sum_add_distrib]
  have h : ∀ k, (∑ l, a k • c k * star (a l • c l)) + ∑ l, star (a l • c l) * a k • c k =
      ((‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H) := by
    intro k
    rw [← Finset.sum_add_distrib]
    have h2 : ∀ l, a k • c k * star (a l • c l) + star (a l • c l) * a k • c k =
        if k = l then ((‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H) else 0 := by
      intro l
      rw [star_smul, smul_mul_smul_comm, smul_mul_smul_comm, mul_comm (star (a l)) (a k), ← smul_add,
        hc.car k l]
      by_cases hkl : k = l
      · subst hkl
        simp only [ite_true]
        congr 1
        rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]
      · simp [hkl]
    simp_rw [h2]
    simp
  simp_rw [h]
  rw [← Finset.sum_smul]
  congr 1
  push_cast
  rfl

omit [Fintype κ] [DecidableEq κ] in
theorem ch_inner_star (A : H →L[ℂ] H) (x y : H) : ⟪star A x, y⟫ = ⟪x, A y⟫ := by
  rw [ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_left]

omit [Fintype κ] [DecidableEq κ] in
theorem ch_inner_star' (A : H →L[ℂ] H) (x y : H) : ⟪x, star A y⟫ = ⟪A x, y⟫ := by
  rw [ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_right]

theorem ch_fld_norm_sq_add {c : κ → H →L[ℂ] H} (hc : IsCAR c) (a : κ → ℂ) (ξ : H) :
    ‖star (fld c a) ξ‖ ^ 2 + ‖fld c a ξ‖ ^ 2 = (∑ k, ‖a k‖ ^ 2) * ‖ξ‖ ^ 2 := by
  have h := ch_fld_car hc a
  set A := fld c a with hA
  have h1 : (⟪ξ, (A * star A + star A * A) ξ⟫ : ℂ) = ((‖star A ξ‖ ^ 2 + ‖A ξ‖ ^ 2 : ℝ) : ℂ) := by
    rw [add_apply, inner_add_right, mul_apply_eq_comp, mul_apply_eq_comp,
      ← ch_inner_star A ξ (star A ξ), ch_inner_star' A ξ (A ξ), inner_self_eq_norm_sq_to_K,
      inner_self_eq_norm_sq_to_K]
    push_cast
    rfl
  rw [h] at h1
  have h2 : (⟪ξ, (((∑ k, ‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H)) ξ⟫ : ℂ) =
      (((∑ k, ‖a k‖ ^ 2) * ‖ξ‖ ^ 2 : ℝ) : ℂ) := by
    rw [smul_apply, one_apply_eq_self, inner_smul_right, inner_self_eq_norm_sq_to_K]
    push_cast
    rfl
  rw [h2] at h1
  exact_mod_cast h1.symm

/-- The CAR bound for fields. -/
theorem ch_norm_fld {c : κ → H →L[ℂ] H} (hc : IsCAR c) (a : κ → ℂ) {B : ℝ}
    (ha : ∑ k, ‖a k‖ ^ 2 ≤ B) : ‖fld c a‖ ≤ √B := by
  refine ContinuousLinearMap.opNorm_le_bound _ (Real.sqrt_nonneg _) fun ξ => ?_
  have h := ch_fld_norm_sq_add hc a ξ
  have hB : 0 ≤ B := (Finset.sum_nonneg fun k _ => by positivity).trans ha
  refine (abs_le_of_sq_le_sq' ?_ (by positivity)).2
  rw [mul_pow, Real.sq_sqrt hB]
  nlinarith [sq_nonneg ‖star (fld c a) ξ‖, sq_nonneg ‖ξ‖, mul_le_mul_of_nonneg_right ha (sq_nonneg ‖ξ‖)]

end general

section vec
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- Scalar weighted `L²` bounds extend to vector-valued functions. -/
theorem ch_vec {Z K : Type} [Fintype Z] [Fintype K] (p : Z → ℝ) (a : Z → K → ℂ) (r : K → ℝ)
    (S : ℝ)
    (h : ∀ f : K → ℂ, ∑ z, p z * ‖∑ k, a z k * f k‖ ^ 2 ≤ S * ∑ k, r k * ‖f k‖ ^ 2)
    (Φ : K → H) :
    ∑ z, p z * ‖∑ k, a z k • Φ k‖ ^ 2 ≤ S * ∑ k, r k * ‖Φ k‖ ^ 2 := by
  classical
  let W : Submodule ℂ H := Submodule.span ℂ (Set.range Φ)
  have : FiniteDimensional ℂ W := FiniteDimensional.span_of_finite ℂ (Set.finite_range Φ)
  let b := stdOrthonormalBasis ℂ W
  let Φ' : K → W := fun k => ⟨Φ k, Submodule.subset_span ⟨k, rfl⟩⟩
  have hn : ∀ v : W, ‖(v : H)‖ ^ 2 = ∑ i, ‖(⟪b i, v⟫ : ℂ)‖ ^ 2 := fun v => by
    rw [b.sum_sq_norm_inner_right]; rfl
  have h1 : ∀ z, ∑ k, a z k • Φ k = ((∑ k, a z k • Φ' k : W) : H) := fun z => by
    rw [Submodule.coe_sum]; rfl
  have h2 : ∀ z i, (⟪b i, ∑ k, a z k • Φ' k⟫ : ℂ) = ∑ k, a z k * ⟪b i, Φ' k⟫ := fun z i => by
    rw [inner_sum]
    exact Finset.sum_congr rfl fun k _ => inner_smul_right _ _ _
  have h3 : ∀ k, ‖Φ k‖ ^ 2 = ∑ i, ‖(⟪b i, Φ' k⟫ : ℂ)‖ ^ 2 := fun k => hn (Φ' k)
  calc ∑ z, p z * ‖∑ k, a z k • Φ k‖ ^ 2
      = ∑ i, ∑ z, p z * ‖∑ k, a z k * (⟪b i, Φ' k⟫ : ℂ)‖ ^ 2 := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun z _ => ?_
        rw [h1, hn, Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by rw [h2]
    _ ≤ ∑ i, S * ∑ k, r k * ‖(⟪b i, Φ' k⟫ : ℂ)‖ ^ 2 := Finset.sum_le_sum fun i _ => h _
    _ = S * ∑ k, r k * ‖Φ k‖ ^ 2 := by
        rw [← Finset.mul_sum, Finset.sum_comm]
        congr 1
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [h3, Finset.mul_sum]

variable {X : Type} [Fintype X]

/-- Weighted `L²` norm of a finite family of vectors. -/
def ch_N (p : X → ℝ) (Φ : X → H) : ℝ :=
  ‖(WithLp.toLp 2 (fun z => ((√(p z) : ℝ) : ℂ) • Φ z) : PiLp 2 (fun _ : X => H))‖

theorem ch_N_nonneg (p : X → ℝ) (Φ : X → H) : 0 ≤ ch_N p Φ := norm_nonneg _

theorem ch_N_sq {p : X → ℝ} (hp : ∀ z, 0 ≤ p z) (Φ : X → H) :
    ch_N p Φ ^ 2 = ∑ z, p z * ‖Φ z‖ ^ 2 := by
  rw [ch_N, PiLp.norm_sq_eq_of_L2]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [norm_smul, mul_pow, Complex.norm_real, Real.norm_of_nonneg (Real.sqrt_nonneg _),
    Real.sq_sqrt (hp z)]

theorem ch_N_le_of_sq {p : X → ℝ} (hp : ∀ z, 0 ≤ p z) (Φ : X → H) {a : ℝ} (ha : 0 ≤ a)
    (h : ∑ z, p z * ‖Φ z‖ ^ 2 ≤ a ^ 2) : ch_N p Φ ≤ a := by
  rw [← ch_N_sq hp] at h
  exact (abs_le_of_sq_le_sq' h ha).2

theorem ch_N_add (p : X → ℝ) (Φ Ψ : X → H) :
    ch_N p (fun z => Φ z + Ψ z) ≤ ch_N p Φ + ch_N p Ψ := by
  unfold ch_N
  refine le_trans (le_of_eq ?_) (norm_add_le _ _)
  congr 1
  ext z
  simp [smul_add]

theorem ch_N_neg (p : X → ℝ) (Φ : X → H) : ch_N p (fun z => -Φ z) = ch_N p Φ := by
  unfold ch_N
  rw [← norm_neg]
  congr 1
  ext z
  simp

theorem ch_N_sub (p : X → ℝ) (Φ Ψ : X → H) :
    ch_N p (fun z => Φ z - Ψ z) ≤ ch_N p Φ + ch_N p Ψ := by
  have h := ch_N_add p Φ (fun z => -Ψ z)
  rw [ch_N_neg] at h
  simpa [sub_eq_add_neg] using h

theorem ch_N_zero (p : X → ℝ) : ch_N p (fun _ => (0 : H)) = 0 := by
  unfold ch_N
  have : (WithLp.toLp 2 (fun z => ((√(p z) : ℝ) : ℂ) • (0 : H)) : PiLp 2 (fun _ : X => H)) = 0 := by
    ext z; simp
  rw [this, norm_zero]

theorem ch_N_sum {ι : Type} (s : Finset ι) (p : X → ℝ) (Φ : ι → X → H) :
    ch_N p (fun z => ∑ i ∈ s, Φ i z) ≤ ∑ i ∈ s, ch_N p (Φ i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [ch_N_zero]
  | insert i s hi ih =>
    simp only [Finset.sum_insert hi]
    exact (ch_N_add p (Φ i) (fun z => ∑ i ∈ s, Φ i z)).trans (by linarith)

theorem ch_N_mono {p : X → ℝ} (hp : ∀ z, 0 ≤ p z) (Φ Ψ : X → H) {a : ℝ} (ha : 0 ≤ a)
    (h : ∀ z, ‖Φ z‖ ≤ a * ‖Ψ z‖) : ch_N p Φ ≤ a * ch_N p Ψ := by
  refine ch_N_le_of_sq hp _ (mul_nonneg ha (ch_N_nonneg _ _)) ?_
  rw [mul_pow, ch_N_sq hp, Finset.mul_sum]
  refine Finset.sum_le_sum fun z _ => ?_
  have h1 : ‖Φ z‖ ^ 2 ≤ (a * ‖Ψ z‖) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) (h z) 2
  calc p z * ‖Φ z‖ ^ 2 ≤ p z * (a * ‖Ψ z‖) ^ 2 := mul_le_mul_of_nonneg_left h1 (hp z)
    _ = a ^ 2 * (p z * ‖Ψ z‖ ^ 2) := by ring

theorem ch_N_const {p : X → ℝ} (hp : ∀ z, 0 ≤ p z) (Φ : X → H) {a S : ℝ} (ha : 0 ≤ a)
    (h : ∀ z, ‖Φ z‖ ≤ a) (hS : ∑ z, p z ≤ S) : ch_N p Φ ≤ a * √S := by
  have hS0 : 0 ≤ S := (Finset.sum_nonneg fun z _ => hp z).trans hS
  refine ch_N_le_of_sq hp _ (mul_nonneg ha (Real.sqrt_nonneg _)) ?_
  rw [mul_pow, Real.sq_sqrt hS0]
  calc ∑ z, p z * ‖Φ z‖ ^ 2 ≤ ∑ z, p z * a ^ 2 := Finset.sum_le_sum fun z _ =>
        mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) (h z) 2) (hp z)
    _ = a ^ 2 * ∑ z, p z := by rw [← Finset.sum_mul, mul_comm]
    _ ≤ a ^ 2 * S := mul_le_mul_of_nonneg_left hS (sq_nonneg a)

/-- Pointwise Cauchy-Schwarz estimate with a weight. -/
theorem ch_cs (ε : X → ℝ) (hε : ∀ z, 0 ≤ ε z) (v : X → ℝ) (hv : ∀ z, 0 < v z) (k : X → ℂ)
    (Φ : X → H) {S : ℝ} (hS : ∑ z, ε z * ‖k z‖ ^ 2 / v z ^ 2 ≤ S) :
    ‖∑ z, ((ε z : ℂ) * k z) • Φ z‖ ≤ √S * ch_N (fun z => ε z * v z ^ 2) Φ := by
  have hS0 : 0 ≤ S := (Finset.sum_nonneg fun z _ => by have := hε z; positivity).trans hS
  have hp : ∀ z, 0 ≤ ε z * v z ^ 2 := fun z => mul_nonneg (hε z) (sq_nonneg _)
  have h1 : ‖∑ z, ((ε z : ℂ) * k z) • Φ z‖ ≤
      ∑ z, (√(ε z) * ‖k z‖ / v z) * (√(ε z) * v z * ‖Φ z‖) := by
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun z _ => le_of_eq ?_)
    rw [norm_smul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (hε z)]
    have hvz := (hv z).ne'
    field_simp
    rw [Real.sq_sqrt (hε z)]
    ring
  have h2 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun z => √(ε z) * ‖k z‖ / v z)
    (fun z => √(ε z) * v z * ‖Φ z‖)
  have h3 : ∑ z, (√(ε z) * ‖k z‖ / v z) ^ 2 ≤ S := by
    refine le_trans (le_of_eq (Finset.sum_congr rfl fun z _ => ?_)) hS
    rw [div_pow, mul_pow, Real.sq_sqrt (hε z)]
  have h4 : ∑ z, (√(ε z) * v z * ‖Φ z‖) ^ 2 = ch_N (fun z => ε z * v z ^ 2) Φ ^ 2 := by
    rw [ch_N_sq hp]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [mul_pow, mul_pow, Real.sq_sqrt (hε z)]
  rw [h4] at h2
  refine h1.trans ((abs_le_of_sq_le_sq' ?_ (mul_nonneg (Real.sqrt_nonneg _) (ch_N_nonneg _ _))).2)
  rw [mul_pow, Real.sq_sqrt hS0]
  exact h2.trans (mul_le_mul_of_nonneg_right h3 (sq_nonneg _))

end vec

section odd

theorem ch_anti3 {R : Type} [Ring R] {E a b c : R} (h1 : E * a + a * E = 0)
    (h2 : E * b + b * E = 0) (h3 : E * c + c * E = 0) :
    E * (a * b * c) + a * b * c * E = 0 := by
  have h : E * (a * b * c) + a * b * c * E =
      (E * a + a * E) * b * c - a * (E * b + b * E) * c + a * b * (E * c + c * E) := by
    noncomm_ring
  rw [h, h1, h2, h3]
  simp

theorem ch_comm3 {R : Type} [Ring R] {E a b c : R} (h1 : E * a = a * E)
    (h2 : E * b = b * E) (h3 : E * c = c * E) : E * (a * b * c) = a * b * c * E := by
  rw [mul_assoc (a * b) c E, ← h3, ← mul_assoc, ← mul_assoc, h1, mul_assoc a E b, h2]
  noncomm_ring

variable {κ : Type} {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- `F` behaves like an odd polynomial in the family `c`. -/
structure ch_Inner (c : κ → H →L[ℂ] H) (F : H →L[ℂ] H) : Prop where
  anti : ∀ E : H →L[ℂ] H, (∀ l, E * c l + c l * E = 0) → E * F + F * E = 0
  comm : ∀ E : H →L[ℂ] H, (∀ l, E * c l = c l * E) → E * F = F * E

variable {c : κ → H →L[ℂ] H}

theorem ch_Inner.zero : ch_Inner c 0 := ⟨fun E _ => by simp, fun E _ => by simp⟩

theorem ch_Inner.add {F G : H →L[ℂ] H} (hF : ch_Inner c F) (hG : ch_Inner c G) :
    ch_Inner c (F + G) := by
  refine ⟨fun E hE => ?_, fun E hE => ?_⟩
  · have h : E * (F + G) + (F + G) * E = (E * F + F * E) + (E * G + G * E) := by noncomm_ring
    rw [h, hF.anti E hE, hG.anti E hE, add_zero]
  · rw [mul_add, add_mul, hF.comm E hE, hG.comm E hE]

theorem ch_Inner.smul {F : H →L[ℂ] H} (hF : ch_Inner c F) (a : ℂ) : ch_Inner c (a • F) := by
  refine ⟨fun E hE => ?_, fun E hE => ?_⟩
  · rw [mul_smul_comm, smul_mul_assoc, ← smul_add, hF.anti E hE, smul_zero]
  · rw [mul_smul_comm, smul_mul_assoc, hF.comm E hE]

theorem ch_Inner.neg {F : H →L[ℂ] H} (hF : ch_Inner c F) : ch_Inner c (-F) := by
  have h := hF.smul (-1)
  rwa [neg_one_smul] at h

theorem ch_Inner.sum {ι : Type} (s : Finset ι) (F : ι → H →L[ℂ] H)
    (hF : ∀ i ∈ s, ch_Inner c (F i)) : ch_Inner c (∑ i ∈ s, F i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using ch_Inner.zero
  | insert i s hi ih =>
    rw [Finset.sum_insert hi]
    exact (hF i (Finset.mem_insert_self i s)).add
      (ih fun j hj => hF j (Finset.mem_insert_of_mem hj))

theorem ch_Inner.mul3 {F₁ F₂ F₃ : H →L[ℂ] H} (h₁ : ch_Inner c F₁) (h₂ : ch_Inner c F₂)
    (h₃ : ch_Inner c F₃) : ch_Inner c (F₁ * F₂ * F₃) :=
  ⟨fun E hE => ch_anti3 (h₁.anti E hE) (h₂.anti E hE) (h₃.anti E hE),
    fun E hE => ch_comm3 (h₁.comm E hE) (h₂.comm E hE) (h₃.comm E hE)⟩

theorem ch_Inner.gen (k : κ) : ch_Inner c (c k) := ⟨fun _ hE => hE k, fun _ hE => hE k⟩

theorem ch_Inner.fld [Fintype κ] (a : κ → ℂ) : ch_Inner c (fld c a) :=
  ch_Inner.sum _ _ fun k _ => (ch_Inner.gen k).smul (a k)

theorem ch_Inner.anti_gen [Fintype κ] [DecidableEq κ] [CompleteSpace H] (hc : IsCAR c)
    {F : H →L[ℂ] H} (hF : ch_Inner c F) (l : κ) : F * c l + c l * F = 0 := by
  rw [add_comm]
  exact hF.anti (c l) (fun k => hc.anti l k)

variable [CompleteSpace H]

theorem ch_dv_comm [DecidableEq κ] (hc : IsCAR c) {F : H →L[ℂ] H}
    (hF : ∀ l, F * c l + c l * F = 0) (k l : κ) : dv c k F * c l = c l * dv c k F := by
  have h1 := hF l
  have h2 := hc.car l k
  have h3 : dv c k F * c l - c l * dv c k F = star (c k) * (F * c l + c l * F)
      - (F * c l + c l * F) * star (c k) - (c l * star (c k) + star (c k) * c l) * F
      + F * (c l * star (c k) + star (c k) * c l) := by
    unfold dv
    noncomm_ring
  rw [h1, h2] at h3
  rw [← sub_eq_zero, h3]
  split_ifs <;> simp

theorem ch_dv_mul3 [Fintype κ] [DecidableEq κ] (hc : IsCAR c) {F₁ F₂ F₃ : H →L[ℂ] H}
    (h₁ : ch_Inner c F₁) (h₂ : ch_Inner c F₂) (h₃ : ch_Inner c F₃) (k : κ) :
    dv c k (F₁ * F₂ * F₃) = F₂ * F₃ * dv c k F₁ - F₁ * F₃ * dv c k F₂ + F₁ * F₂ * dv c k F₃ := by
  have e1 := h₂.comm _ (ch_dv_comm hc (h₁.anti_gen hc) k)
  have e2 := h₃.comm _ (ch_dv_comm hc (h₁.anti_gen hc) k)
  have e3 := h₃.comm _ (ch_dv_comm hc (h₂.anti_gen hc) k)
  have e4 : dv c k (F₁ * F₂ * F₃) =
      dv c k F₁ * F₂ * F₃ - F₁ * (dv c k F₂ * F₃) + F₁ * F₂ * dv c k F₃ := by
    unfold dv
    noncomm_ring
  rw [e4, e3, e1, mul_assoc F₂, e2]
  noncomm_ring

variable [Fintype κ]

/-- The gradient of `F`, applied to a family of vectors. -/
def ch_grad (c : κ → H →L[ℂ] H) (F : H →L[ℂ] H) (Φ : κ → H) : H := ∑ k, dv c k F (Φ k)

theorem ch_grad_add (F G : H →L[ℂ] H) (Φ : κ → H) :
    ch_grad c (F + G) Φ = ch_grad c F Φ + ch_grad c G Φ := by
  unfold ch_grad
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← add_apply]
  congr 1
  unfold dv
  noncomm_ring

theorem ch_grad_smul (a : ℂ) (F : H →L[ℂ] H) (Φ : κ → H) :
    ch_grad c (a • F) Φ = a • ch_grad c F Φ := by
  unfold ch_grad
  rw [Finset.smul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← smul_apply]
  congr 1
  unfold dv
  rw [mul_smul_comm, smul_mul_assoc, smul_add]

theorem ch_grad_zero (Φ : κ → H) : ch_grad c 0 Φ = 0 := by
  unfold ch_grad dv
  simp

theorem ch_grad_neg (F : H →L[ℂ] H) (Φ : κ → H) : ch_grad c (-F) Φ = -ch_grad c F Φ := by
  have h := ch_grad_smul (c := c) (-1) F Φ
  rwa [neg_one_smul, neg_one_smul] at h

theorem ch_grad_sum {ι : Type} (s : Finset ι) (F : ι → H →L[ℂ] H) (Φ : κ → H) :
    ch_grad c (∑ i ∈ s, F i) Φ = ∑ i ∈ s, ch_grad c (F i) Φ := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [ch_grad_zero]
  | insert i s hi ih => rw [Finset.sum_insert hi, Finset.sum_insert hi, ch_grad_add, ih]

theorem ch_grad_fld [DecidableEq κ] (hc : IsCAR c) (a : κ → ℂ) (Φ : κ → H) :
    ch_grad c (fld c a) Φ = ∑ k, a k • Φ k := by
  have h : ∀ l k, dv c k (c l) = if l = k then 1 else 0 := fun l k => by
    rw [← hc.car l k, add_comm]
  unfold fld
  rw [ch_grad_sum]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [ch_grad_smul]
  congr 1
  unfold ch_grad
  simp_rw [h]
  rw [Finset.sum_eq_single l]
  · simp
  · intro k _ hk
    simp [Ne.symm hk]
  · intro h; exact absurd (Finset.mem_univ l) h

theorem ch_grad_mul3 [DecidableEq κ] (hc : IsCAR c) {F₁ F₂ F₃ : H →L[ℂ] H}
    (h₁ : ch_Inner c F₁) (h₂ : ch_Inner c F₂) (h₃ : ch_Inner c F₃) (Φ : κ → H) :
    ch_grad c (F₁ * F₂ * F₃) Φ = (F₂ * F₃) (ch_grad c F₁ Φ) - (F₁ * F₃) (ch_grad c F₂ Φ)
      + (F₁ * F₂) (ch_grad c F₃ Φ) := by
  unfold ch_grad
  rw [map_sum, map_sum, map_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [ch_dv_mul3 hc h₁ h₂ h₃]
  rfl

theorem ch_dual (D : κ → H →L[ℂ] H) {K : ℝ}
    (h : ∀ Φ : κ → H, ‖∑ k, D k (Φ k)‖ ^ 2 ≤ K ^ 2 * ∑ k, ‖Φ k‖ ^ 2) (ξ : H) :
    ∑ k, ‖star (D k) ξ‖ ^ 2 ≤ K ^ 2 * ‖ξ‖ ^ 2 := by
  set S := ∑ k, ‖star (D k) ξ‖ ^ 2 with hS
  have hS0 : 0 ≤ S := Finset.sum_nonneg fun k _ => sq_nonneg _
  have h1 : (S : ℂ) = ⟪ξ, ∑ k, D k (star (D k) ξ)⟫ := by
    rw [inner_sum, hS]
    push_cast
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← ch_inner_star, inner_self_eq_norm_sq_to_K]
    rfl
  have h2 : S ≤ ‖ξ‖ * ‖∑ k, D k (star (D k) ξ)‖ := by
    have h3 := norm_inner_le_norm (𝕜 := ℂ) ξ (∑ k, D k (star (D k) ξ))
    rw [← h1, Complex.norm_real, Real.norm_of_nonneg hS0] at h3
    exact h3
  have h4 := h (fun k => star (D k) ξ)
  have h5 : S ^ 2 ≤ ‖ξ‖ ^ 2 * (K ^ 2 * S) := by
    calc S ^ 2 ≤ (‖ξ‖ * ‖∑ k, D k (star (D k) ξ)‖) ^ 2 := pow_le_pow_left₀ hS0 h2 2
      _ = ‖ξ‖ ^ 2 * ‖∑ k, D k (star (D k) ξ)‖ ^ 2 := mul_pow _ _ _
      _ ≤ _ := mul_le_mul_of_nonneg_left h4 (sq_nonneg _)
  rcases hS0.eq_or_lt with h0 | h0
  · rw [← h0]; positivity
  · have h6 : S * S ≤ (K ^ 2 * ‖ξ‖ ^ 2) * S := by nlinarith
    exact le_of_mul_le_mul_right h6 h0

end odd

end

end FLP

/-! ### Part Chain2 -/

/-!
Heat-bath chain, part 2: the orders of the chain as noncommutative polynomials, and their bounds.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

section poly

/-- The numbers bounding the orders of the chain. -/
def ch_cat (θ : ℝ) (e : ℕ) : ℝ := θ ^ e * catalan e

theorem ch_cat_nonneg {θ : ℝ} (hθ : 0 ≤ θ) (e : ℕ) : 0 ≤ ch_cat θ e := by
  unfold ch_cat; positivity

theorem ch_cat_zero (θ : ℝ) : ch_cat θ 0 = 1 := by simp [ch_cat]

theorem ch_cat_succ (θ : ℝ) (e : ℕ) :
    ch_cat θ (e + 1) = θ * ∑ p ∈ Finset.HasAntidiagonal.antidiagonal e, ch_cat θ p.1 * ch_cat θ p.2 := by
  unfold ch_cat
  rw [catalan_succ', Finset.mul_sum]
  push_cast
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun p hp => ?_
  rw [← Finset.HasAntidiagonal.mem_antidiagonal.1 hp]
  ring

variable {X κ : Type} [Fintype X] [Fintype κ]

/-- The part of order `e` of the chain, as a noncommutative polynomial of degree `2 * e + 1`. -/
def ch_XF (C : X → X → ℂ) (s : X → ℂ) (U V : ℕ → X → κ → ℂ) : ℕ → ℕ → X → FreeAlgebra ℂ κ
  | 0, j, x => fld (FreeAlgebra.ι ℂ) (U j x)
  | _ + 1, 0, _ => 0
  | e + 1, j + 1, x => -∑ z, (s z * C x z) • ∑ p ∈ (Finset.HasAntidiagonal.antidiagonal e).attach,
      ch_XF C s U V p.1.1 j z * fld (FreeAlgebra.ι ℂ) (V j z) * ch_XF C s U V p.1.2 (j + 1) z
termination_by e => e
decreasing_by
  · have := Finset.HasAntidiagonal.mem_antidiagonal.1 p.2; omega
  · have := Finset.HasAntidiagonal.mem_antidiagonal.1 p.2; omega

variable (C : X → X → ℂ) (s : X → ℂ) (U V : ℕ → X → κ → ℂ)

theorem ch_XF_zero (j : ℕ) (x : X) :
    ch_XF C s U V 0 j x = fld (FreeAlgebra.ι ℂ) (U j x) := by rw [ch_XF]

theorem ch_XF_succ_zero (e : ℕ) (x : X) : ch_XF C s U V (e + 1) 0 x = 0 := by rw [ch_XF]

theorem ch_XF_succ (e j : ℕ) (x : X) : ch_XF C s U V (e + 1) (j + 1) x =
    -∑ z, (s z * C x z) • ∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
      ch_XF C s U V p.1 j z * fld (FreeAlgebra.ι ℂ) (V j z) * ch_XF C s U V p.2 (j + 1) z := by
  rw [ch_XF]
  congr 1
  refine Finset.sum_congr rfl fun z _ => ?_
  congr 1
  exact Finset.sum_attach (Finset.HasAntidiagonal.antidiagonal e) (fun p =>
    ch_XF C s U V p.1 j z * fld (FreeAlgebra.ι ℂ) (V j z) * ch_XF C s U V p.2 (j + 1) z)

theorem ch_fld_mem (a : κ → ℂ) : fld (FreeAlgebra.ι ℂ) a ∈ genSpan κ :=
  Submodule.sum_mem _ fun k _ => Submodule.smul_mem _ _ (Submodule.subset_span ⟨k, rfl⟩)

theorem ch_XF_mem (e j : ℕ) (x : X) : ch_XF C s U V e j x ∈ genSpan κ ^ (2 * e + 1) := by
  induction e using Nat.strong_induction_on generalizing j x with
  | _ e ih =>
    rcases e with _ | e
    · rw [ch_XF_zero]
      simpa using ch_fld_mem (U j x)
    · rcases j with _ | j
      · rw [ch_XF_succ_zero]; exact Submodule.zero_mem _
      · rw [ch_XF_succ]
        refine Submodule.neg_mem _ (Submodule.sum_mem _ fun z _ => Submodule.smul_mem _ _
          (Submodule.sum_mem _ fun p hp => ?_))
        have hp' := Finset.HasAntidiagonal.mem_antidiagonal.1 hp
        have h1 := ih p.1 (by omega) j z
        have h2 := ih p.2 (by omega) (j + 1) z
        have h3 := Submodule.mul_mem_mul (Submodule.mul_mem_mul h1 (ch_fld_mem (V j z))) h2
        have h4 : 2 * (e + 1) + 1 = 2 * p.1 + 1 + 1 + (2 * p.2 + 1) := by omega
        rw [h4, pow_add, pow_succ (genSpan κ) (2 * p.1 + 1)]
        exact h3

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (c : κ → H →L[ℂ] H)

theorem ch_ev_fld (a : κ → ℂ) : ev c (fld (FreeAlgebra.ι ℂ) a) = fld c a := by
  unfold fld ev
  rw [map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [map_smul, FreeAlgebra.lift_ι_apply]

theorem ch_ev_zero (j : ℕ) (x : X) : ev c (ch_XF C s U V 0 j x) = fld c (U j x) := by
  rw [ch_XF_zero, ch_ev_fld]

theorem ch_ev_succ_zero (e : ℕ) (x : X) : ev c (ch_XF C s U V (e + 1) 0 x) = 0 := by
  rw [ch_XF_succ_zero, map_zero]

theorem ch_ev_succ (e j : ℕ) (x : X) : ev c (ch_XF C s U V (e + 1) (j + 1) x) =
    -∑ z, (s z * C x z) • ∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
      ev c (ch_XF C s U V p.1 j z) * fld c (V j z) * ev c (ch_XF C s U V p.2 (j + 1) z) := by
  rw [ch_XF_succ, map_neg, map_sum]
  congr 1
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [map_smul, map_sum]
  congr 1
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [map_mul, map_mul, ch_ev_fld]

theorem ch_ev_inner (e j : ℕ) (x : X) : ch_Inner c (ev c (ch_XF C s U V e j x)) := by
  induction e using Nat.strong_induction_on generalizing j x with
  | _ e ih =>
    rcases e with _ | e
    · rw [ch_ev_zero]; exact ch_Inner.fld _
    · rcases j with _ | j
      · rw [ch_ev_succ_zero]; exact ch_Inner.zero
      · rw [ch_ev_succ]
        refine (ch_Inner.sum _ _ fun z _ => (ch_Inner.sum _ _ fun p hp => ?_).smul _).neg
        have hp' := Finset.HasAntidiagonal.mem_antidiagonal.1 hp
        exact (ih p.1 (by omega) j z).mul3 (ch_Inner.fld _) (ih p.2 (by omega) (j + 1) z)

end poly

section hyp
variable {X κ : Type} [Fintype X] [Fintype κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ} {w : X → X → ℝ}
  {U V : ℕ → X → κ → ℂ}

theorem ch_hyp_C (hB : 0 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) (f : X → H) :
    ch_N ε (fun x => ∑ z, ((ε z : ℂ) * C x z) • f z) ≤ B / T * ch_N ε f := by
  refine ch_N_le_of_sq h.eps_nonneg _ (mul_nonneg (div_nonneg hB hT.le) (ch_N_nonneg _ _)) ?_
  rw [mul_pow, ch_N_sq h.eps_nonneg]
  exact ch_vec ε (fun x z => (ε z : ℂ) * C x z) ε ((B / T) ^ 2) h.C_op f

theorem ch_hyp_w (hB : 0 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) (x₀ : X) (f : X → H) :
    ch_N (fun z => ε z * w x₀ z ^ 2) (fun x => ∑ z, ((ε z : ℂ) * C x z) • f z) ≤
      B / T * ch_N (fun z => ε z * w x₀ z ^ 2) f := by
  have hp : ∀ z, 0 ≤ ε z * w x₀ z ^ 2 := fun z => mul_nonneg (h.eps_nonneg z) (sq_nonneg _)
  refine ch_N_le_of_sq hp _ (mul_nonneg (div_nonneg hB hT.le) (ch_N_nonneg _ _)) ?_
  rw [mul_pow, ch_N_sq hp]
  exact ch_vec (fun x => ε x * w x₀ x ^ 2) (fun x z => (ε z : ℂ) * C x z)
    (fun z => ε z * w x₀ z ^ 2) ((B / T) ^ 2) (h.w_op x₀) f

theorem ch_hyp_field {p : X → ℝ} (hp : ∀ z, 0 ≤ p z) {S : ℝ} (hS : 0 ≤ S) {a : X → κ → ℂ}
    (h : ∀ f : κ → ℂ, ∑ z, p z * ‖∑ k, a z k * f k‖ ^ 2 ≤ S * ∑ k, ‖f k‖ ^ 2) (Φ : κ → H) :
    ch_N p (fun z => ∑ k, a z k • Φ k) ≤ √S * √(∑ k, ‖Φ k‖ ^ 2) := by
  refine ch_N_le_of_sq hp _ (by positivity) ?_
  rw [mul_pow, Real.sq_sqrt hS, Real.sq_sqrt (Finset.sum_nonneg fun k _ => sq_nonneg _)]
  have h1 := ch_vec p a (fun _ => 1) S (by simpa using h) Φ
  simpa using h1

theorem ch_hyp_row (h : ChainHyp B T m ε C w U V) (x : X) (f : X → H) :
    ‖∑ z, ((ε z : ℂ) * C x z) • f z‖ ≤ √(B / √T) * ch_N ε f := by
  have h1 := ch_cs ε h.eps_nonneg (fun _ => 1) (fun _ => one_pos) (C x) f (S := B / √T)
    (by simpa using h.C_row x)
  simpa using h1

theorem ch_hyp_row_w (h : ChainHyp B T m ε C w U V) (x₀ : X) (f : X → H) :
    ‖∑ z, ((ε z : ℂ) * C x₀ z) • f z‖ ≤ √(B / T ^ m) * ch_N (fun z => ε z * w x₀ z ^ 2) f :=
  ch_cs ε h.eps_nonneg (w x₀) (h.w_pos x₀) (C x₀) f (h.w_row x₀)

end hyp

section step

theorem ch_norm_mul {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    {F G : H →L[ℂ] H} {a b : ℝ} (ha : ‖F‖ ≤ a) (hb : ‖G‖ ≤ b) : ‖F * G‖ ≤ a * b :=
  (norm_mul_le F G).trans
    (mul_le_mul ha hb (norm_nonneg _) ((norm_nonneg _).trans ha))

theorem ch_norm_mul_apply {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    {F G : H →L[ℂ] H} {a b : ℝ} (ha : ‖F‖ ≤ a) (hb : ‖G‖ ≤ b) (v : H) :
    ‖(F * G) v‖ ≤ a * b * ‖v‖ :=
  ((F * G).le_opNorm v).trans (mul_le_mul_of_nonneg_right (ch_norm_mul ha hb) (norm_nonneg _))

variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] [CompleteSpace H]

/-- Gradient bound for a sum of products of three odd operators. -/
theorem ch_step_grad {c : κ → H →L[ℂ] H} (hc : IsCAR c) {ε : X → ℝ} (hε : ∀ z, 0 ≤ ε z)
    {B G : ℝ} (hB : 0 ≤ B) {ι : Type} (I : Finset ι) (F₁ F₃ : ι → X → H →L[ℂ] H)
    (F₂ : X → H →L[ℂ] H) (a₁ a₃ : ι → ℝ) (ha₁ : ∀ i, 0 ≤ a₁ i) (ha₃ : ∀ i, 0 ≤ a₃ i)
    (hF₁ : ∀ i ∈ I, ∀ z, ch_Inner c (F₁ i z)) (hF₂ : ∀ z, ch_Inner c (F₂ z))
    (hF₃ : ∀ i ∈ I, ∀ z, ch_Inner c (F₃ i z))
    (n₁ : ∀ i ∈ I, ∀ z, ‖F₁ i z‖ ≤ √B * a₁ i) (n₂ : ∀ z, ‖F₂ z‖ ≤ √B)
    (n₃ : ∀ i ∈ I, ∀ z, ‖F₃ i z‖ ≤ √B * a₃ i) (Φ : κ → H)
    (g₁ : ∀ i ∈ I, ch_N ε (fun z => ch_grad c (F₁ i z) Φ) ≤ G * a₁ i)
    (g₂ : ch_N ε (fun z => ch_grad c (F₂ z) Φ) ≤ G)
    (g₃ : ∀ i ∈ I, ch_N ε (fun z => ch_grad c (F₃ i z) Φ) ≤ G * a₃ i) :
    ch_N ε (fun z => ch_grad c (∑ i ∈ I, F₁ i z * F₂ z * F₃ i z) Φ) ≤
      3 * B * G * ∑ i ∈ I, a₁ i * a₃ i := by
  simp_rw [ch_grad_sum]
  refine (ch_N_sum I ε (fun i z => ch_grad c (F₁ i z * F₂ z * F₃ i z) Φ)).trans ?_
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  have hsq : √B * √B = B := Real.mul_self_sqrt hB
  have e : (fun z => ch_grad c (F₁ i z * F₂ z * F₃ i z) Φ) = fun z =>
      ((F₂ z * F₃ i z) (ch_grad c (F₁ i z) Φ) - (F₁ i z * F₃ i z) (ch_grad c (F₂ z) Φ))
        + (F₁ i z * F₂ z) (ch_grad c (F₃ i z) Φ) := by
    funext z
    exact ch_grad_mul3 hc (hF₁ i hi z) (hF₂ z) (hF₃ i hi z) Φ
  rw [e]
  have b1 : ch_N ε (fun z => (F₂ z * F₃ i z) (ch_grad c (F₁ i z) Φ)) ≤ B * a₃ i * (G * a₁ i) := by
    refine (ch_N_mono hε _ (fun z => ch_grad c (F₁ i z) Φ) (mul_nonneg hB (ha₃ i))
      fun z => ?_).trans (mul_le_mul_of_nonneg_left (g₁ i hi) (mul_nonneg hB (ha₃ i)))
    refine (ch_norm_mul_apply (n₂ z) (n₃ i hi z) _).trans (le_of_eq ?_)
    rw [← mul_assoc, hsq]
  have b2 : ch_N ε (fun z => (F₁ i z * F₃ i z) (ch_grad c (F₂ z) Φ)) ≤ B * (a₁ i * a₃ i) * G := by
    refine (ch_N_mono hε _ (fun z => ch_grad c (F₂ z) Φ)
      (mul_nonneg hB (mul_nonneg (ha₁ i) (ha₃ i))) fun z => ?_).trans
      (mul_le_mul_of_nonneg_left g₂ (mul_nonneg hB (mul_nonneg (ha₁ i) (ha₃ i))))
    refine (ch_norm_mul_apply (n₁ i hi z) (n₃ i hi z) _).trans (le_of_eq ?_)
    rw [mul_mul_mul_comm, hsq]
  have b3 : ch_N ε (fun z => (F₁ i z * F₂ z) (ch_grad c (F₃ i z) Φ)) ≤ B * a₁ i * (G * a₃ i) := by
    refine (ch_N_mono hε _ (fun z => ch_grad c (F₃ i z) Φ) (mul_nonneg hB (ha₁ i))
      fun z => ?_).trans (mul_le_mul_of_nonneg_left (g₃ i hi) (mul_nonneg hB (ha₁ i)))
    refine (ch_norm_mul_apply (n₁ i hi z) (n₂ z) _).trans (le_of_eq ?_)
    rw [mul_right_comm (√B) (a₁ i) (√B), hsq]
  have h1 := ch_N_add ε (fun z => (F₂ z * F₃ i z) (ch_grad c (F₁ i z) Φ)
    - (F₁ i z * F₃ i z) (ch_grad c (F₂ z) Φ)) (fun z => (F₁ i z * F₂ z) (ch_grad c (F₃ i z) Φ))
  have h2 := ch_N_sub ε (fun z => (F₂ z * F₃ i z) (ch_grad c (F₁ i z) Φ))
    (fun z => (F₁ i z * F₃ i z) (ch_grad c (F₂ z) Φ))
  refine h1.trans ?_
  calc _ ≤ B * a₃ i * (G * a₁ i) + B * (a₁ i * a₃ i) * G + B * a₁ i * (G * a₃ i) := by
        linarith
    _ = 3 * B * G * (a₁ i * a₃ i) := by ring

end step

section orders
variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ]

/-- The two bounds on the part of order `e`: operator norm and gradient norm. -/
structure ch_Bd (B T θ : ℝ) (ε : X → ℝ) (C : X → X → ℂ) (s : X → ℂ) (U V : ℕ → X → κ → ℂ)
    (e : ℕ) {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (c : κ → H →L[ℂ] H) : Prop where
  norm : ∀ j x, ‖ev c (ch_XF C s U V e j x)‖ ≤ √B * ch_cat θ e
  grad : ∀ j (Φ : κ → H), ch_N ε (fun z => ch_grad c (ev c (ch_XF C s U V e j z)) Φ) ≤
    √(B / T) * √(∑ k, ‖Φ k‖ ^ 2) * ch_cat θ e

variable {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ} {w : X → X → ℝ}
  {U V : ℕ → X → κ → ℂ}

theorem ch_bd_zero (hB : 0 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) (θ : ℝ) (s : X → ℂ)
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    {c : κ → H →L[ℂ] H} (hc : IsCAR c) : ch_Bd B T θ ε C s U V 0 c := by
  refine ⟨fun j x => ?_, fun j Φ => ?_⟩
  · rw [ch_ev_zero, ch_cat_zero, mul_one]
    exact ch_norm_fld hc _ (h.U_norm j x)
  · rw [ch_cat_zero, mul_one]
    simp_rw [ch_ev_zero, ch_grad_fld hc]
    exact ch_hyp_field h.eps_nonneg (div_nonneg hB hT.le) (h.U_op j) Φ

/-- Gradient of the nonlinearity of order `e + 1`, including the coupling. -/
theorem ch_nonlin_grad (hB : 0 < B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) {ϑ : ℝ}
    (hϑ : 0 ≤ ϑ) {q : X → ℂ} (hq : ∀ z, ‖q z‖ ≤ ϑ * T) (s : X → ℂ) {e : ℕ}
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    {c : κ → H →L[ℂ] H} (hc : IsCAR c)
    (ih : ∀ e' ≤ e, ch_Bd B T (3 * B ^ 2 * ϑ) ε C s U V e' c) (j : ℕ) (Φ : κ → H) :
    ch_N ε (fun z => q z • ch_grad c (∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
      ev c (ch_XF C s U V p.1 j z) * fld c (V j z) * ev c (ch_XF C s U V p.2 (j + 1) z)) Φ) ≤
      T / B * (√(B / T) * √(∑ k, ‖Φ k‖ ^ 2) * ch_cat (3 * B ^ 2 * ϑ) (e + 1)) := by
  have hθ : 0 ≤ 3 * B ^ 2 * ϑ := by positivity
  have hle1 : ∀ p ∈ Finset.HasAntidiagonal.antidiagonal e, p.1 ≤ e := fun p hp => by
    have := Finset.HasAntidiagonal.mem_antidiagonal.1 hp; omega
  have hle2 : ∀ p ∈ Finset.HasAntidiagonal.antidiagonal e, p.2 ≤ e := fun p hp => by
    have := Finset.HasAntidiagonal.mem_antidiagonal.1 hp; omega
  have h1 := ch_step_grad hc h.eps_nonneg hB.le (Finset.HasAntidiagonal.antidiagonal e)
    (fun p z => ev c (ch_XF C s U V p.1 j z)) (fun p z => ev c (ch_XF C s U V p.2 (j + 1) z))
    (fun z => fld c (V j z)) (fun p => ch_cat (3 * B ^ 2 * ϑ) p.1)
    (fun p => ch_cat (3 * B ^ 2 * ϑ) p.2) (fun p => ch_cat_nonneg hθ _)
    (fun p => ch_cat_nonneg hθ _) (fun p _ z => ch_ev_inner C s U V c _ _ _)
    (fun z => ch_Inner.fld _) (fun p _ z => ch_ev_inner C s U V c _ _ _)
    (fun p hp z => (ih p.1 (hle1 p hp)).norm j z) (fun z => ch_norm_fld hc _ (h.V_norm j z))
    (fun p hp z => (ih p.2 (hle2 p hp)).norm (j + 1) z) Φ
    (G := √(B / T) * √(∑ k, ‖Φ k‖ ^ 2))
    (fun p hp => (ih p.1 (hle1 p hp)).grad j Φ)
    (by
      simp_rw [ch_grad_fld hc]
      exact ch_hyp_field h.eps_nonneg (div_nonneg hB.le hT.le) (h.V_op j) Φ)
    (fun p hp => (ih p.2 (hle2 p hp)).grad (j + 1) Φ)
  have h2 := ch_N_mono h.eps_nonneg (fun z => q z • ch_grad c
    (∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
      ev c (ch_XF C s U V p.1 j z) * fld c (V j z) * ev c (ch_XF C s U V p.2 (j + 1) z)) Φ)
    (fun z => ch_grad c (∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
      ev c (ch_XF C s U V p.1 j z) * fld c (V j z) * ev c (ch_XF C s U V p.2 (j + 1) z)) Φ)
    (mul_nonneg hϑ hT.le) (fun z => by
      rw [norm_smul]
      exact mul_le_mul_of_nonneg_right (hq z) (norm_nonneg _))
  refine h2.trans ((mul_le_mul_of_nonneg_left h1 (mul_nonneg hϑ hT.le)).trans (le_of_eq ?_))
  rw [ch_cat_succ]
  field_simp

end orders

section orders2
variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ] {B T : ℝ} {m : ℕ} {ε : X → ℝ}
  {C : X → X → ℂ} {w : X → X → ℝ} {U V : ℕ → X → κ → ℂ}

omit [DecidableEq κ] in
theorem ch_grad_ev_succ (q : X → ℂ) (e j : ℕ) (x : X)
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (c : κ → H →L[ℂ] H) (Φ : κ → H) :
    ch_grad c (ev c (ch_XF C (fun z => (ε z : ℂ) * q z) U V (e + 1) (j + 1) x)) Φ =
      -∑ z, ((ε z : ℂ) * C x z) • (q z • ch_grad c (∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
        ev c (ch_XF C (fun z => (ε z : ℂ) * q z) U V p.1 j z) * fld c (V j z) *
          ev c (ch_XF C (fun z => (ε z : ℂ) * q z) U V p.2 (j + 1) z)) Φ) := by
  rw [ch_ev_succ, ch_grad_neg, ch_grad_sum]
  congr 1
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [ch_grad_smul, smul_smul]
  congr 1
  ring

theorem ch_four_pow {T : ℝ} (hT : 0 < T) {d e : ℕ} (hd : 16 ^ d * T ≤ 1) (he : e ≤ d) :
    (2 : ℝ) ^ (2 * e) * √T ≤ 1 := by
  have h1 : (16 : ℝ) ^ e * T ≤ 1 :=
    (mul_le_mul_of_nonneg_right (pow_le_pow_right₀ (by norm_num) he) hT.le).trans hd
  have h2 : ((2 : ℝ) ^ (2 * e) * √T) ^ 2 ≤ 1 ^ 2 := by
    rw [mul_pow, Real.sq_sqrt hT.le, one_pow, ← pow_mul, mul_right_comm 2 e 2, pow_mul]
    norm_num
    exact h1
  exact (abs_le_of_sq_le_sq' h2 zero_le_one).2

/-- Bounds on all orders up to `d`, as long as `16 ^ d * T ≤ 1`. -/
theorem ch_orders (hB : 1 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) {ϑ : ℝ}
    (hϑ : 0 ≤ ϑ) {q : X → ℂ} (hq : ∀ z, ‖q z‖ ≤ ϑ * T) {d : ℕ} (hd : 16 ^ d * T ≤ 1) :
    ∀ e ≤ d, ∀ (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
      (c : κ → H →L[ℂ] H), IsCAR c →
      ch_Bd B T (3 * B ^ 2 * ϑ) ε C (fun z => (ε z : ℂ) * q z) U V e c := by
  have hB0 : 0 < B := by linarith
  have hθ : 0 ≤ 3 * B ^ 2 * ϑ := by positivity
  intro e
  induction e using Nat.strong_induction_on with
  | _ e ih =>
    intro hed
    rcases e with _ | e
    · intro H _ _ _ c hc
      exact ch_bd_zero hB0.le hT h _ _ hc
    · have ih' : ∀ (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
          (c : κ → H →L[ℂ] H), IsCAR c → ∀ e' ≤ e,
          ch_Bd B T (3 * B ^ 2 * ϑ) ε C (fun z => (ε z : ℂ) * q z) U V e' c :=
        fun H _ _ _ c hc e' he' => ih e' (by omega) (by omega) H c hc
      have hcat := ch_cat_nonneg hθ (e + 1)
      -- pointwise bound on the gradient, for every CAR family
      have key : ∀ (j : ℕ) (x : X) (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H]
          [CompleteSpace H] (c : κ → H →L[ℂ] H), IsCAR c → ∀ ξ : H,
          ∑ k, ‖star (dv c k (ev c
            (ch_XF C (fun z => (ε z : ℂ) * q z) U V (e + 1) (j + 1) x))) ξ‖ ^ 2 ≤
            (√(√T) * ch_cat (3 * B ^ 2 * ϑ) (e + 1)) ^ 2 * ‖ξ‖ ^ 2 := by
        intro j x H _ _ _ c hc ξ
        refine ch_dual _ (fun Φ => ?_) ξ
        change ‖ch_grad c _ Φ‖ ^ 2 ≤ _
        rw [ch_grad_ev_succ, norm_neg]
        have h1 := (ch_hyp_row h x _).trans (mul_le_mul_of_nonneg_left
          (ch_nonlin_grad hB0 hT h hϑ hq (fun z => (ε z : ℂ) * q z) hc (ih' H c hc) j Φ)
          (Real.sqrt_nonneg _))
        refine (pow_le_pow_left₀ (norm_nonneg _) h1 2).trans (le_of_eq ?_)
        have hS : 0 ≤ ∑ k, ‖Φ k‖ ^ 2 := Finset.sum_nonneg fun k _ => sq_nonneg _
        have hsT : 0 < √T := Real.sqrt_pos.2 hT
        have hsT2 : √T ^ 2 = T := Real.sq_sqrt hT.le
        rw [mul_pow, mul_pow, mul_pow, mul_pow, mul_pow, Real.sq_sqrt (by positivity),
          Real.sq_sqrt (by positivity), Real.sq_sqrt hS, Real.sq_sqrt hsT.le]
        field_simp
        rw [hsT2]
      intro H _ _ _ c hc
      refine ⟨fun j x => ?_, fun j Φ => ?_⟩
      · rcases j with _ | j
        · rw [ch_ev_succ_zero, norm_zero]; positivity
        · have h1 := gradient_bound (2 * (e + 1) + 1) ⟨e + 1, rfl⟩ _
            (ch_XF_mem C (fun z => (ε z : ℂ) * q z) U V (e + 1) (j + 1) x)
            (√(√T) * ch_cat (3 * B ^ 2 * ϑ) (e + 1)) (by positivity) (key j x) H c hc
          rw [Nat.add_sub_cancel, mul_pow, Real.sq_sqrt (Real.sqrt_nonneg _), ← mul_assoc] at h1
          have h2 : ‖ev c (ch_XF C (fun z => (ε z : ℂ) * q z) U V (e + 1) (j + 1) x)‖ ^ 2 ≤
              ch_cat (3 * B ^ 2 * ϑ) (e + 1) ^ 2 :=
            h1.trans (mul_le_of_le_one_left (sq_nonneg _) (ch_four_pow hT hd hed))
          have h3 := (abs_le_of_sq_le_sq' h2 hcat).2
          exact h3.trans (le_mul_of_one_le_left hcat (Real.one_le_sqrt.2 hB))
      · rcases j with _ | j
        · simp_rw [ch_ev_succ_zero, ch_grad_zero, ch_N_zero]; positivity
        · simp_rw [ch_grad_ev_succ]
          rw [ch_N_neg]
          refine (ch_hyp_C hB0.le hT h _).trans ((mul_le_mul_of_nonneg_left
            (ch_nonlin_grad hB0 hT h hϑ hq (fun z => (ε z : ℂ) * q z) hc (ih' H c hc) j Φ)
            (div_nonneg hB0.le hT.le)).trans (le_of_eq ?_))
          rw [← mul_assoc, div_mul_div_cancel₀ hT.ne', div_self hB0.ne', one_mul]

end orders2

end

end FLP

/-! ### Part Chain3 -/

/-!
Heat-bath chain, part 3: the truncated chain, the contraction estimate and the uniform bound.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

section catalan

/-- Splitting a double sum according to the total order. -/
theorem ch_split {M : Type} [AddCommMonoid M] {d N : ℕ} (hd : d ≤ N) (f : ℕ → ℕ → M) :
    ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range N, f i j =
      (∑ e ∈ Finset.range d, ∑ p ∈ Finset.HasAntidiagonal.antidiagonal e, f p.1 p.2) +
        ∑ p ∈ (Finset.range N ×ˢ Finset.range N) with d ≤ p.1 + p.2, f p.1 p.2 := by
  rw [← Finset.sum_product', ← Finset.sum_filter_add_sum_filter_not
    (Finset.range N ×ˢ Finset.range N) (fun p => p.1 + p.2 < d)]
  congr 1
  · rw [← Finset.sum_fiberwise_of_maps_to (s := (Finset.range N ×ˢ Finset.range N).filter
      (fun p => p.1 + p.2 < d)) (t := Finset.range d) (g := fun p => p.1 + p.2)
      (fun p hp => Finset.mem_range.2 (Finset.mem_filter.1 hp).2)]
    refine Finset.sum_congr rfl fun e he => ?_
    refine Finset.sum_congr ?_ fun _ _ => rfl
    ext p
    have he' := Finset.mem_range.1 he
    simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_range,
      Finset.HasAntidiagonal.mem_antidiagonal]
    omega
  · refine Finset.sum_congr ?_ fun _ _ => rfl
    ext p
    simp only [Finset.mem_filter, not_lt]

theorem ch_cat_scale (θ : ℝ) (e : ℕ) : ch_cat θ e = (4 * θ) ^ e * ch_cat (1 / 4) e := by
  unfold ch_cat
  rw [← mul_assoc, ← mul_pow]
  congr 2
  ring

theorem ch_cat_sum_two (n : ℕ) : ∑ e ∈ Finset.range (n + 1), ch_cat (1 / 4) e ≤ 2 := by
  have hnn : ∀ e, 0 ≤ ch_cat (1 / 4) e := fun e => ch_cat_nonneg (by norm_num) e
  induction n with
  | zero => simp [ch_cat_zero]
  | succ n ih =>
    rw [Finset.sum_range_succ', ch_cat_zero]
    simp_rw [ch_cat_succ]
    rw [← Finset.mul_sum]
    have h1 := ch_split (le_refl (n + 1)) (fun i j => ch_cat (1 / 4) i * ch_cat (1 / 4) j)
    rw [← Finset.sum_mul_sum] at h1
    have h2 : 0 ≤ ∑ p ∈ (Finset.range (n + 1) ×ˢ Finset.range (n + 1)) with n + 1 ≤ p.1 + p.2,
        ch_cat (1 / 4) p.1 * ch_cat (1 / 4) p.2 :=
      Finset.sum_nonneg fun p _ => mul_nonneg (hnn _) (hnn _)
    have h3 : 0 ≤ ∑ e ∈ Finset.range (n + 1), ch_cat (1 / 4) e := Finset.sum_nonneg fun e _ => hnn e
    nlinarith

theorem ch_cat_sum_le {θ : ℝ} (hθ : 0 ≤ θ) (hθ1 : 4 * θ ≤ 1 / 4) (d : ℕ) :
    ∑ e ∈ Finset.range (d + 1), ch_cat θ e ≤ 5 / 4 := by
  have hnn : ∀ e, 0 ≤ ch_cat (1 / 4) e := fun e => ch_cat_nonneg (by norm_num) e
  have h1 := ch_cat_sum_two d
  rw [Finset.sum_range_succ', ch_cat_zero] at h1 ⊢
  have h2 : ∑ e ∈ Finset.range d, ch_cat θ (e + 1) ≤
      1 / 4 * ∑ e ∈ Finset.range d, ch_cat (1 / 4) (e + 1) := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun e _ => ?_
    rw [ch_cat_scale]
    refine mul_le_mul_of_nonneg_right ?_ (hnn _)
    calc (4 * θ) ^ (e + 1) ≤ (4 * θ) ^ 1 :=
          pow_le_pow_of_le_one (by positivity) (by linarith) (by omega)
      _ ≤ 1 / 4 := by rw [pow_one]; exact hθ1
  linarith

theorem ch_cat_tail {θ : ℝ} (hθ : 0 ≤ θ) (hθ1 : 4 * θ ≤ 1) (d : ℕ) :
    ∑ p ∈ (Finset.range (d + 1) ×ˢ Finset.range (d + 1)) with d ≤ p.1 + p.2,
      ch_cat θ p.1 * ch_cat θ p.2 ≤ 4 * (4 * θ) ^ d := by
  have hnn : ∀ e, 0 ≤ ch_cat (1 / 4) e := fun e => ch_cat_nonneg (by norm_num) e
  have h1 := ch_cat_sum_two d
  have h0 : 0 ≤ ∑ e ∈ Finset.range (d + 1), ch_cat (1 / 4) e := Finset.sum_nonneg fun e _ => hnn e
  calc _ ≤ ∑ p ∈ (Finset.range (d + 1) ×ˢ Finset.range (d + 1)) with d ≤ p.1 + p.2,
        (4 * θ) ^ d * (ch_cat (1 / 4) p.1 * ch_cat (1 / 4) p.2) := by
        refine Finset.sum_le_sum fun p hp => ?_
        rw [ch_cat_scale θ p.1, ch_cat_scale θ p.2, mul_mul_mul_comm, ← pow_add]
        exact mul_le_mul_of_nonneg_right (pow_le_pow_of_le_one (by positivity) hθ1
          (Finset.mem_filter.1 hp).2) (mul_nonneg (hnn _) (hnn _))
    _ ≤ ∑ p ∈ Finset.range (d + 1) ×ˢ Finset.range (d + 1),
        (4 * θ) ^ d * (ch_cat (1 / 4) p.1 * ch_cat (1 / 4) p.2) :=
        Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) fun p _ _ =>
          mul_nonneg (by positivity) (mul_nonneg (hnn _) (hnn _))
    _ = (4 * θ) ^ d * ((∑ e ∈ Finset.range (d + 1), ch_cat (1 / 4) e) *
          ∑ e ∈ Finset.range (d + 1), ch_cat (1 / 4) e) := by
        rw [← Finset.mul_sum, Finset.sum_mul_sum, ← Finset.sum_product']
    _ ≤ (4 * θ) ^ d * 4 := mul_le_mul_of_nonneg_left (by nlinarith) (by positivity)
    _ = 4 * (4 * θ) ^ d := mul_comm _ _

end catalan

section trunc
variable {X κ : Type} [Fintype X] [Fintype κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H]

/-- The chain truncated at order `d`. -/
def ch_Yd (C : X → X → ℂ) (s : X → ℂ) (U V : ℕ → X → κ → ℂ) (c : κ → H →L[ℂ] H) (d j : ℕ) (x : X) :
    H →L[ℂ] H := ∑ e ∈ Finset.range (d + 1), ev c (ch_XF C s U V e j x)

/-- The error made by the truncated chain. -/
def ch_Rd (C : X → X → ℂ) (s : X → ℂ) (U V : ℕ → X → κ → ℂ) (c : κ → H →L[ℂ] H) (d j : ℕ) (z : X) :
    H →L[ℂ] H := ∑ p ∈ (Finset.range (d + 1) ×ˢ Finset.range (d + 1)) with d ≤ p.1 + p.2,
      ev c (ch_XF C s U V p.1 j z) * fld c (V j z) * ev c (ch_XF C s U V p.2 (j + 1) z)

variable (C : X → X → ℂ) (s : X → ℂ) (U V : ℕ → X → κ → ℂ) (c : κ → H →L[ℂ] H) (d : ℕ)

theorem ch_Yd_inner (j : ℕ) (x : X) : ch_Inner c (ch_Yd C s U V c d j x) :=
  ch_Inner.sum _ _ fun e _ => ch_ev_inner C s U V c e j x

theorem ch_Yd_zero (x : X) : ch_Yd C s U V c d 0 x = fld c (U 0 x) := by
  unfold ch_Yd
  rw [Finset.sum_range_succ', ch_ev_zero]
  simp_rw [ch_ev_succ_zero]
  simp

theorem ch_Yd_succ (j : ℕ) (x : X) : ch_Yd C s U V c d (j + 1) x = fld c (U (j + 1) x) -
    ∑ z, (s z * C x z) • (ch_Yd C s U V c d j z * fld c (V j z) * ch_Yd C s U V c d (j + 1) z
      - ch_Rd C s U V c d j z) := by
  have h1 : ∀ z, ch_Yd C s U V c d j z * fld c (V j z) * ch_Yd C s U V c d (j + 1) z
      - ch_Rd C s U V c d j z = ∑ e ∈ Finset.range d, ∑ p ∈ Finset.HasAntidiagonal.antidiagonal e,
        ev c (ch_XF C s U V p.1 j z) * fld c (V j z) * ev c (ch_XF C s U V p.2 (j + 1) z) := by
    intro z
    rw [sub_eq_iff_eq_add]
    unfold ch_Yd ch_Rd
    rw [← ch_split (Nat.le_succ d) (fun i k => ev c (ch_XF C s U V i j z) * fld c (V j z) *
      ev c (ch_XF C s U V k (j + 1) z)), Finset.sum_mul, Finset.sum_mul_sum]
  simp_rw [h1]
  conv_lhs => unfold ch_Yd
  rw [Finset.sum_range_succ', ch_ev_zero]
  simp_rw [ch_ev_succ]
  rw [Finset.sum_neg_distrib, Finset.sum_comm, add_comm, ← sub_eq_add_neg]
  congr 1
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [Finset.smul_sum]

end trunc

section truncbound
variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ] {B T θ : ℝ} {ε : X → ℝ}
  {C : X → X → ℂ} {s : X → ℂ} {U V : ℕ → X → κ → ℂ} {d : ℕ} {H : Type}
  [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H] {c : κ → H →L[ℂ] H}

omit [DecidableEq κ] in
theorem ch_Yd_norm (hθ : 0 ≤ θ) (hθ1 : 4 * θ ≤ 1 / 4)
    (hb : ∀ e ≤ d, ch_Bd B T θ ε C s U V e c) (j : ℕ) (x : X) :
    ‖ch_Yd C s U V c d j x‖ ≤ √B * (5 / 4) := by
  unfold ch_Yd
  refine (norm_sum_le _ _).trans ?_
  calc _ ≤ ∑ e ∈ Finset.range (d + 1), √B * ch_cat θ e := Finset.sum_le_sum fun e he =>
        (hb e (Nat.lt_succ_iff.1 (Finset.mem_range.1 he))).norm j x
    _ = √B * ∑ e ∈ Finset.range (d + 1), ch_cat θ e := by rw [Finset.mul_sum]
    _ ≤ _ := mul_le_mul_of_nonneg_left (ch_cat_sum_le hθ hθ1 d) (Real.sqrt_nonneg _)

theorem ch_Rd_norm (hθ : 0 ≤ θ) (hθ1 : 4 * θ ≤ 1) (hc : IsCAR c)
    (hV : ∀ j x, ∑ k, ‖V j x k‖ ^ 2 ≤ B)
    (hb : ∀ e ≤ d, ch_Bd B T θ ε C s U V e c) (j : ℕ) (z : X) :
    ‖ch_Rd C s U V c d j z‖ ≤ √B * √B * √B * (4 * (4 * θ) ^ d) := by
  unfold ch_Rd
  refine (norm_sum_le _ _).trans ?_
  calc _ ≤ ∑ p ∈ (Finset.range (d + 1) ×ˢ Finset.range (d + 1)) with d ≤ p.1 + p.2,
        √B * √B * √B * (ch_cat θ p.1 * ch_cat θ p.2) := by
        refine Finset.sum_le_sum fun p hp => ?_
        have hp' := Finset.mem_product.1 (Finset.mem_filter.1 hp).1
        have h1 := (hb p.1 (Nat.lt_succ_iff.1 (Finset.mem_range.1 hp'.1))).norm j z
        have h2 := (hb p.2 (Nat.lt_succ_iff.1 (Finset.mem_range.1 hp'.2))).norm (j + 1) z
        refine (ch_norm_mul (ch_norm_mul h1 (ch_norm_fld hc _ (hV j z))) h2).trans (le_of_eq ?_)
        ring
    _ = √B * √B * √B * ∑ p ∈ (Finset.range (d + 1) ×ˢ Finset.range (d + 1)) with d ≤ p.1 + p.2,
        ch_cat θ p.1 * ch_cat θ p.2 := by rw [Finset.mul_sum]
    _ ≤ _ := mul_le_mul_of_nonneg_left (ch_cat_tail hθ hθ1 d) (by positivity)

end truncbound

section contr
variable {X κ : Type} [Fintype X] [Fintype κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ} {w : X → X → ℝ}
  {U V : ℕ → X → κ → ℂ}

/-- The contraction estimate in weighted `L²`, and the resulting pointwise estimate. -/
theorem ch_contr (hB : 0 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) {a : ℝ} (ha : 0 ≤ a)
    (hs : B / T * a ≤ 1 / 4) {D D' A E R : X → H →L[ℂ] H} (hA : ∀ z, ‖A z‖ ≤ a)
    (hE : ∀ z, ‖E z‖ ≤ a)
    (hD : ∀ x, D' x = -∑ z, ((ε z : ℂ) * C x z) • (A z * D' z + E z * D z + R z))
    (x₀ : X) (ξ : H) :
    ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => D' z ξ) ≤
      1 / 3 * ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => D z ξ) +
        4 / 3 * (B / T * ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => R z ξ)) ∧
    ‖D' x₀ ξ‖ ≤ √(B / T ^ m) * (a * (ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => D' z ξ) +
      ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => D z ξ)) +
        ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => R z ξ)) := by
  have hp : ∀ z, 0 ≤ ε z * w x₀ z ^ 2 := fun z => mul_nonneg (h.eps_nonneg z) (sq_nonneg _)
  have e : ∀ x, D' x ξ =
      -∑ z, ((ε z : ℂ) * C x z) • (A z (D' z ξ) + E z (D z ξ) + R z ξ) := by
    intro x
    conv_lhs => rw [hD x]
    rw [neg_apply, sum_apply]
    rfl
  set p : X → ℝ := fun z => ε z * w x₀ z ^ 2 with hpdef
  have hf : ch_N p (fun z => A z (D' z ξ) + E z (D z ξ) + R z ξ) ≤
      a * (ch_N p (fun z => D' z ξ) + ch_N p (fun z => D z ξ)) + ch_N p (fun z => R z ξ) := by
    have h1 := ch_N_add p (fun z => A z (D' z ξ) + E z (D z ξ)) (fun z => R z ξ)
    have h2 := ch_N_add p (fun z => A z (D' z ξ)) (fun z => E z (D z ξ))
    have h3 := ch_N_mono hp (fun z => A z (D' z ξ)) (fun z => D' z ξ) ha fun z =>
      ((A z).le_opNorm _).trans (mul_le_mul_of_nonneg_right (hA z) (norm_nonneg _))
    have h4 := ch_N_mono hp (fun z => E z (D z ξ)) (fun z => D z ξ) ha fun z =>
      ((E z).le_opNorm _).trans (mul_le_mul_of_nonneg_right (hE z) (norm_nonneg _))
    linarith
  have hBT : 0 ≤ B / T := div_nonneg hB hT.le
  constructor
  · have h1 : ch_N p (fun z => D' z ξ) ≤
        B / T * ch_N p (fun z => A z (D' z ξ) + E z (D z ξ) + R z ξ) := by
      conv_lhs => enter [2, z]; rw [e z]
      rw [ch_N_neg]
      exact ch_hyp_w hB hT h x₀ _
    have h2 := h1.trans (mul_le_mul_of_nonneg_left hf hBT)
    have h3 : 0 ≤ ch_N p (fun z => D' z ξ) + ch_N p (fun z => D z ξ) :=
      add_nonneg (ch_N_nonneg _ _) (ch_N_nonneg _ _)
    have h4 := mul_le_mul_of_nonneg_right hs h3
    rw [mul_add, ← mul_assoc] at h2
    linarith
  · rw [e x₀, norm_neg]
    exact (ch_hyp_row_w h x₀ _).trans (mul_le_mul_of_nonneg_left hf (Real.sqrt_nonneg _))

theorem ch_odd_comm {R : Type} [Ring R] {E a b : R} (h1 : E * a + a * E = 0)
    (h2 : E * b + b * E = 0) : E * (a * b) = a * b * E := by
  have h : E * (a * b) - a * b * E = (E * a + a * E) * b - a * (E * b + b * E) := by noncomm_ring
  rw [h1, h2, zero_mul, mul_zero, sub_zero] at h
  exact sub_eq_zero.1 h

omit [Fintype κ] in
/-- The difference of two chains. -/
theorem ch_compare {ψ ψb Y Y' Z Z' R₀ : X → H →L[ℂ] H} {q q₁ : X → ℂ}
    (hY : ∀ x, Y' x = ψ x - ∑ z, ((ε z : ℂ) * q₁ z * C x z) • (Y z * ψb z * Y' z))
    (hZ : ∀ x, Z' x = ψ x - ∑ z, ((ε z : ℂ) * q z * C x z) • (Z z * ψb z * Z' z - R₀ z))
    (hc : ∀ z, (Y z - Z z) * (ψb z * Z' z) = ψb z * Z' z * (Y z - Z z)) (x : X) :
    Y' x - Z' x = -∑ z, ((ε z : ℂ) * C x z) • ((q₁ z • (Y z * ψb z)) * (Y' z - Z' z) +
      (q₁ z • (ψb z * Z' z)) * (Y z - Z z) +
        ((q₁ z - q z) • (Z z * ψb z * Z' z) + q z • R₀ z)) := by
  rw [hY x, hZ x, sub_sub_sub_cancel_left, ← neg_sub, ← Finset.sum_sub_distrib]
  congr 1
  refine Finset.sum_congr rfl fun z _ => ?_
  have h1 : (q₁ z • (ψb z * Z' z)) * (Y z - Z z) = q₁ z • (Y z * ψb z * Z' z)
      - q₁ z • (Z z * ψb z * Z' z) := by
    rw [smul_mul_assoc, ← hc z, sub_mul, smul_sub, mul_assoc, mul_assoc]
  have h2 : (q₁ z • (Y z * ψb z)) * (Y' z - Z' z) = q₁ z • (Y z * ψb z * Y' z)
      - q₁ z • (Y z * ψb z * Z' z) := by
    rw [smul_mul_assoc, mul_sub, smul_sub]
  rw [h1, h2, mul_right_comm, mul_right_comm (ε z : ℂ) (q z), mul_smul _ (q₁ z), mul_smul _ (q z),
    ← smul_sub]
  congr 1
  module

end contr

section const

/-- The admissible size of the coupling, in units of the temperature. -/
def ch_th (B : ℝ) (m : ℕ) : ℝ := 1 / (12 * B ^ 2 * 16 ^ (m + 1))

theorem ch_th_pos {B : ℝ} (hB : 1 ≤ B) (m : ℕ) : 0 < ch_th B m := by
  unfold ch_th
  have : 0 < B := by linarith
  positivity

theorem ch_th_four {B : ℝ} (hB : 1 ≤ B) (m : ℕ) :
    4 * (3 * B ^ 2 * ch_th B m) = (1 / 16) ^ (m + 1) := by
  have h0 : 0 < B := by linarith
  unfold ch_th
  rw [one_div_pow]
  field_simp
  norm_num

theorem ch_sixteenth (m : ℕ) : (1 / 16 : ℝ) ^ (m + 1) ≤ 1 / 16 := by
  calc (1 / 16 : ℝ) ^ (m + 1) ≤ (1 / 16) ^ 1 :=
        pow_le_pow_of_le_one (by norm_num) (by norm_num) (by omega)
    _ = 1 / 16 := pow_one _

theorem ch_th_small {B T : ℝ} (hB : 1 ≤ B) (hT : 0 < T) (m : ℕ) :
    B / T * (2 * B * (ch_th B m * T)) ≤ 1 / 4 := by
  have h1 := ch_th_four hB m
  have h2 := ch_sixteenth m
  have h3 : B / T * (2 * B * (ch_th B m * T)) = 2 * (B ^ 2 * ch_th B m) := by
    field_simp
  rw [h3]
  linarith

/-- Choice of the order of truncation. -/
theorem ch_exists_d {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) :
    ∃ d : ℕ, 16 ^ d * T ≤ 1 ∧ 1 < 16 ^ (d + 1) * T := by
  obtain ⟨d, h1, h2⟩ := exists_nat_pow_near (x := 1 / T) (y := (16 : ℝ))
    (by rw [le_div_iff₀ hT]; linarith) (by norm_num)
  exact ⟨d, (le_div_iff₀ hT).1 h1, (div_lt_iff₀ hT).1 h2⟩

theorem ch_tail_small {B T : ℝ} (hB : 1 ≤ B) (hT : 0 < T) (hT1 : T ≤ 1) (m : ℕ) {d : ℕ}
    (hd : 1 < 16 ^ (d + 1) * T) :
    √(B / T ^ m) * (2 * (ch_th B m * T * (√B * √B * √B *
      (4 * (4 * (3 * B ^ 2 * ch_th B m)) ^ d)) * √(B / T ^ m))) ≤ √B * (3 / 4) := by
  have hB0 : 0 < B := by linarith
  have h1 : √B * √B = B := Real.mul_self_sqrt hB0.le
  have h2 : √(B / T ^ m) * √(B / T ^ m) = B / T ^ m := Real.mul_self_sqrt (by positivity)
  have h4 := ch_th_four hB m
  have h5 : (4 * (3 * B ^ 2 * ch_th B m)) ^ d ≤ 16 ^ (m + 1) * T ^ (m + 1) := by
    rw [h4, ← pow_mul, mul_comm (m + 1) d, pow_mul, ← mul_pow]
    refine pow_le_pow_left₀ (by positivity) ?_ _
    rw [one_div_pow, div_le_iff₀ (by positivity)]
    calc (1 : ℝ) ≤ 16 ^ (d + 1) * T := hd.le
      _ = 16 * T * 16 ^ d := by ring
  have h6 : B ^ 2 * ch_th B m * 16 ^ (m + 1) = 1 / 12 := by
    unfold ch_th
    field_simp
  have h7 : √(B / T ^ m) * (2 * (ch_th B m * T * (√B * √B * √B *
      (4 * (4 * (3 * B ^ 2 * ch_th B m)) ^ d)) * √(B / T ^ m))) =
      √B * (8 * (B ^ 2 * ch_th B m) * (T / T ^ m) * (4 * (3 * B ^ 2 * ch_th B m)) ^ d) := by
    calc _ = (√(B / T ^ m) * √(B / T ^ m)) * (√B * √B) * √B * (8 * ch_th B m * T *
          (4 * (3 * B ^ 2 * ch_th B m)) ^ d) := by ring
      _ = _ := by rw [h1, h2]; ring
  rw [h7]
  refine mul_le_mul_of_nonneg_left ?_ (Real.sqrt_nonneg _)
  have hth := ch_th_pos hB m
  have h8 : 0 ≤ 8 * (B ^ 2 * ch_th B m) * (T / T ^ m) := by positivity
  refine (mul_le_mul_of_nonneg_left h5 h8).trans ?_
  have h9 : 8 * (B ^ 2 * ch_th B m) * (T / T ^ m) * (16 ^ (m + 1) * T ^ (m + 1)) =
      8 * (B ^ 2 * ch_th B m * 16 ^ (m + 1)) * T ^ 2 := by
    field_simp
    ring
  rw [h9, h6]
  have h10 : T ^ 2 ≤ 1 := pow_le_one₀ hT.le hT1
  linarith

end const

section bound
variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] [CompleteSpace H] {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ}
  {w : X → X → ℝ} {U V : ℕ → X → κ → ℂ}

/-- The uniform bound for a chain which is only defined up to level `J`. -/
theorem ch_bound_upto (hB : 1 ≤ B) (hT : 0 < T) (hT1 : T ≤ 1) (h : ChainHyp B T m ε C w U V)
    {q : X → ℂ} (hq : ∀ z, ‖q z‖ ≤ ch_th B m * T) {c : κ → H →L[ℂ] H} (hc : IsCAR c)
    {Y : ℕ → X → H →L[ℂ] H} {J : ℕ} (h0 : ∀ x, Y 0 x = fld c (U 0 x))
    (step : ∀ j < J, ∀ x, Y (j + 1) x = fld c (U (j + 1) x) -
      ∑ z, ((ε z : ℂ) * q z * C x z) • (Y j z * fld c (V j z) * Y (j + 1) z))
    (anti : ∀ j ≤ J, ∀ x k, Y j x * c k + c k * Y j x = 0) :
    ∀ j ≤ J, ∀ x, ‖Y j x‖ ≤ 2 * √B := by
  have hB0 : 0 < B := by linarith
  have hsB : 0 ≤ √B := Real.sqrt_nonneg _
  have hsB2 : √B * √B = B := Real.mul_self_sqrt hB0.le
  have hth := ch_th_pos hB m
  have hthT : 0 ≤ ch_th B m * T := by positivity
  obtain ⟨d, hd1, hd2⟩ := ch_exists_d hT hT1
  have hb := ch_orders hB hT h hth.le hq hd1
  have h4 := ch_th_four hB m
  have h16 := ch_sixteenth m
  have hθ : 0 ≤ 3 * B ^ 2 * ch_th B m := by positivity
  set θ := 3 * B ^ 2 * ch_th B m with hθdef
  set s : X → ℂ := fun z => (ε z : ℂ) * q z with hs
  set Z := ch_Yd C s U V c d with hZ
  have hZn : ∀ j x, ‖Z j x‖ ≤ √B * (5 / 4) := fun j x =>
    ch_Yd_norm hθ (by linarith) (fun e he => hb e he H c hc) j x
  have hRn : ∀ j x, ‖ch_Rd C s U V c d j x‖ ≤ √B * √B * √B * (4 * (4 * θ) ^ d) := fun j x =>
    ch_Rd_norm hθ (by linarith) hc h.V_norm (fun e he => hb e he H c hc) j x
  set r : ℝ := √B * √B * √B * (4 * (4 * θ) ^ d) with hr
  have hr0 : 0 ≤ r := by positivity
  set ρ : ℝ := ch_th B m * T * r * √(B / T ^ m) with hρ
  have hρ0 : 0 ≤ ρ := by positivity
  have hsmall := ch_th_small hB hT m
  set a : ℝ := 2 * B * (ch_th B m * T) with ha
  have ha0 : 0 ≤ a := by positivity
  have hBT : 0 ≤ B / T := by positivity
  have main : ∀ j ≤ J, (∀ x, ‖Y j x‖ ≤ 2 * √B) ∧ ∀ x₀ ξ,
      ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => (Y j z - Z j z) ξ) ≤
        2 * (B / T * ρ) * ‖ξ‖ := by
    intro j
    induction j with
    | zero =>
      intro _
      refine ⟨fun x => ?_, fun x₀ ξ => ?_⟩
      · rw [h0]
        exact (ch_norm_fld hc _ (h.U_norm 0 x)).trans (by linarith)
      · have h1 : ∀ z, (Y 0 z - Z 0 z) ξ = 0 := fun z => by
          rw [h0, hZ, ch_Yd_zero, sub_self]; rfl
        simp_rw [h1, ch_N_zero]
        positivity
    | succ j ih =>
      intro hj
      obtain ⟨ih1, ih2⟩ := ih (by omega)
      have hodd : ∀ z l, (Y j z - Z j z) * c l + c l * (Y j z - Z j z) = 0 := fun z l => by
        have e1 := anti j (by omega) z l
        have e2 := (ch_Yd_inner C s U V c d j z).anti_gen hc l
        rw [sub_mul, mul_sub, sub_add_sub_comm, e1, e2, sub_zero]
      have hD := ch_compare (ε := ε) (C := C) (ψ := fun x => fld c (U (j + 1) x))
        (ψb := fun z => fld c (V j z)) (Y := Y j) (Y' := Y (j + 1)) (Z := Z j) (Z' := Z (j + 1))
        (R₀ := ch_Rd C s U V c d j) (q := q) (q₁ := q) (step j (by omega))
        (ch_Yd_succ C s U V c d j)
        (fun z => ch_odd_comm ((ch_Inner.fld (V j z)).anti _ (hodd z))
          ((ch_Yd_inner C s U V c d (j + 1) z).anti _ (hodd z)))
      have hcontr := fun x₀ ξ => ch_contr hB0.le hT h ha0 hsmall
        (D := fun z => Y j z - Z j z) (D' := fun z => Y (j + 1) z - Z (j + 1) z)
        (A := fun z => q z • (Y j z * fld c (V j z)))
        (E := fun z => q z • (fld c (V j z) * Z (j + 1) z))
        (R := fun z => (q z - q z) • (Z j z * fld c (V j z) * Z (j + 1) z) +
          q z • ch_Rd C s U V c d j z)
        (fun z => by
          rw [norm_smul]
          refine (mul_le_mul (hq z) (ch_norm_mul (ih1 z) (ch_norm_fld hc _ (h.V_norm j z)))
            (norm_nonneg _) hthT).trans (le_of_eq ?_)
          rw [mul_assoc 2, hsB2, ha]
          ring)
        (fun z => by
          rw [norm_smul]
          refine (mul_le_mul (hq z) (ch_norm_mul (ch_norm_fld hc _ (h.V_norm j z)) (hZn (j + 1) z))
            (norm_nonneg _) hthT).trans ?_
          rw [← mul_assoc (√B), hsB2, ha]
          nlinarith [mul_nonneg hthT hB0.le])
        hD x₀ ξ
      have hR : ∀ x₀ ξ, ch_N (fun z => ε z * w x₀ z ^ 2) (fun z =>
          ((q z - q z) • (Z j z * fld c (V j z) * Z (j + 1) z) + q z • ch_Rd C s U V c d j z) ξ) ≤
            ρ * ‖ξ‖ := by
        intro x₀ ξ
        have h1 : ∀ z, ‖((q z - q z) • (Z j z * fld c (V j z) * Z (j + 1) z) +
            q z • ch_Rd C s U V c d j z) ξ‖ ≤ ch_th B m * T * r * ‖ξ‖ := fun z => by
          rw [sub_self, zero_smul, zero_add]
          refine (ContinuousLinearMap.le_opNorm _ _).trans
            (mul_le_mul_of_nonneg_right ?_ (norm_nonneg _))
          rw [norm_smul]
          exact mul_le_mul (hq z) (hRn j z) (norm_nonneg _) hthT
        refine (ch_N_const (fun z => mul_nonneg (h.eps_nonneg z) (sq_nonneg _)) _
          (by positivity) h1 (h.w_sum x₀)).trans (le_of_eq ?_)
        rw [hρ]; ring
      have hN : ∀ x₀ ξ, ch_N (fun z => ε z * w x₀ z ^ 2)
          (fun z => (Y (j + 1) z - Z (j + 1) z) ξ) ≤ 2 * (B / T * ρ) * ‖ξ‖ := by
        intro x₀ ξ
        have h1 := (hcontr x₀ ξ).1
        have h2 := ih2 x₀ ξ
        have h3 := mul_le_mul_of_nonneg_left (hR x₀ ξ) hBT
        linarith
      refine ⟨fun x₀ => ?_, hN⟩
      have hDn : ‖Y (j + 1) x₀ - Z (j + 1) x₀‖ ≤ √B * (3 / 4) := by
        refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun ξ => ?_
        refine (hcontr x₀ ξ).2.trans ?_
        have h1 : a * (ch_N (fun z => ε z * w x₀ z ^ 2)
            (fun z => (Y (j + 1) z - Z (j + 1) z) ξ) +
            ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => (Y j z - Z j z) ξ)) ≤
            a * (4 * (B / T * ρ) * ‖ξ‖) :=
          mul_le_mul_of_nonneg_left (by linarith [hN x₀ ξ, ih2 x₀ ξ]) ha0
        have h2 : a * (4 * (B / T * ρ) * ‖ξ‖) ≤ ρ * ‖ξ‖ := by
          have h3 : a * (4 * (B / T * ρ) * ‖ξ‖) = 4 * (B / T * a) * (ρ * ‖ξ‖) := by ring
          rw [h3]
          exact mul_le_of_le_one_left (by positivity) (by linarith)
        have h5 := ch_tail_small hB hT hT1 m hd2
        calc _ ≤ √(B / T ^ m) * (2 * ρ * ‖ξ‖) :=
              mul_le_mul_of_nonneg_left (by linarith [hR x₀ ξ]) (Real.sqrt_nonneg _)
          _ = √(B / T ^ m) * (2 * ρ) * ‖ξ‖ := by ring
          _ ≤ √B * (3 / 4) * ‖ξ‖ := mul_le_mul_of_nonneg_right h5 (norm_nonneg _)
      calc ‖Y (j + 1) x₀‖ = ‖(Y (j + 1) x₀ - Z (j + 1) x₀) + Z (j + 1) x₀‖ := by
            rw [sub_add_cancel]
        _ ≤ √B * (3 / 4) + √B * (5 / 4) := (norm_add_le _ _).trans (add_le_add hDn (hZn _ _))
        _ = 2 * √B := by ring
  exact fun j hj => (main j hj).1

end bound

end

end FLP

/-! ### Part Chain -/

/-!
Heat-bath chain, part 4: the uniform bound and the dependence on the coupling and on the start.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- Part A, uniform bound on the chain. -/
theorem chain_bound (B : ℝ) (hB : 1 ≤ B) (m : ℕ) :
    ∃ ϑ T₀ : ℝ, 0 < ϑ ∧ 0 < T₀ ∧ T₀ ≤ 1 ∧
    ∀ {X κ H : Type} [Fintype X] [DecidableEq X] [Fintype κ] [DecidableEq κ]
      [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
      (T : ℝ), T ∈ Set.Ioc 0 T₀ → ∀ (c : κ → H →L[ℂ] H), IsCAR c →
      ∀ (ε : X → ℝ) (C : X → X → ℂ) (w : X → X → ℝ) (U V : ℕ → X → κ → ℂ),
      ChainHyp B T m ε C w U V → ∀ q : X → ℂ, (∀ z, ‖q z‖ ≤ ϑ * T) →
      ∀ Y : ℕ → X → H →L[ℂ] H, IsChain c C (fun z => ε z * q z) U V Y →
      (∀ x, Y 0 x = fld c (U 0 x)) → ∀ j x, ‖Y j x‖ ≤ 2 * √B := by
  refine ⟨ch_th B m, 1, ch_th_pos hB m, one_pos, le_rfl, ?_⟩
  intro X κ H _ _ _ _ _ _ _ T hT c hc ε C w U V h q hq Y hY h0 j x
  exact ch_bound_upto hB hT.1 hT.2 h hq hc h0 (J := j) (fun i _ x => hY.step i x)
    (fun i _ x k => hY.anti i x k) j le_rfl x

section solve
variable {X κ : Type} [Fintype X] [Fintype κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ} {w : X → X → ℝ}
  {U V : ℕ → X → κ → ℂ}

/-- Uniqueness for the linear equation of one step of the chain. -/
theorem ch_unique (hB : 0 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) {a : ℝ} (ha : 0 ≤ a)
    (hs : B / T * a ≤ 1 / 4) {A W : X → H →L[ℂ] H} (hA : ∀ z, ‖A z‖ ≤ a)
    (hW : ∀ x, W x = -∑ z, ((ε z : ℂ) * C x z) • (A z * W z)) (x : X) : W x = 0 := by
  have h1 := fun ξ => ch_contr hB hT h ha hs (D := fun _ => 0) (D' := W) (A := A)
    (E := fun _ => 0) (R := fun _ => 0) hA (fun _ => by simpa using ha)
    (by simpa using hW) x ξ
  ext ξ
  obtain ⟨h2, h3⟩ := h1 ξ
  simp only [zero_apply, ch_N_zero, mul_zero, add_zero] at h2 h3
  have h4 : ch_N (fun z => ε z * w x z ^ 2) (fun z => W z ξ) = 0 :=
    le_antisymm h2 (ch_N_nonneg _ _)
  rw [h4, mul_zero, mul_zero] at h3
  simpa using h3

/-- Existence for the linear equation of one step of the chain. -/
theorem ch_solve [CompleteSpace H] (hB : 0 ≤ B) (hT : 0 < T) (h : ChainHyp B T m ε C w U V) {a : ℝ}
    (ha : 0 ≤ a) (hs : B / T * a ≤ 1 / 4) {A : X → H →L[ℂ] H} (hA : ∀ z, ‖A z‖ ≤ a)
    (ψ : X → H →L[ℂ] H) {b : ℝ} (hb : 0 ≤ b) (hψ : ∀ z, ‖ψ z‖ ≤ b) :
    ∃ W : X → H →L[ℂ] H, ∀ x, W x = ψ x - ∑ z, ((ε z : ℂ) * C x z) • (A z * W z) := by
  let f : (X → H →L[ℂ] H) → X → H →L[ℂ] H := fun W x =>
    ψ x - ∑ z, ((ε z : ℂ) * C x z) • (A z * W z)
  have hf : Continuous f := by
    refine continuous_pi fun x => continuous_const.sub (continuous_finsetSum _ fun z _ => ?_)
    have h1 : Continuous fun W : X → H →L[ℂ] H => W z := continuous_apply z
    have h2 : Continuous fun W : X → H →L[ℂ] H => A z * W z := continuous_const.mul h1
    exact h2.const_smul ((ε z : ℂ) * C x z)
  let W : ℕ → X → H →L[ℂ] H := fun n => f^[n] 0
  have hWs : ∀ n, W (n + 1) = f (W n) := fun n => Function.iterate_succ_apply' f n 0
  have hcontr : ∀ n x₀ ξ, _ := fun n x₀ ξ => ch_contr hB hT h ha hs
    (D := fun z => W (n + 1) z - W n z) (D' := fun z => W (n + 2) z - W (n + 1) z)
    (A := fun _ => 0) (E := A) (R := fun _ => 0) (fun _ => by simpa using ha) hA
    (fun x => by
      rw [hWs (n + 1), hWs n]
      simp only [f, zero_mul, zero_add, add_zero]
      rw [sub_sub_sub_cancel_left, ← neg_sub, ← Finset.sum_sub_distrib]
      congr 1
      refine Finset.sum_congr rfl fun z _ => ?_
      rw [← smul_sub, ← mul_sub]) x₀ ξ
  simp only [zero_apply, ch_N_zero, mul_zero, add_zero] at hcontr
  have hN : ∀ n x₀ ξ, ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => (W (n + 1) z - W n z) ξ) ≤
      (1 / 3) ^ n * (b * √(B / T ^ m) * ‖ξ‖) := by
    intro n x₀ ξ
    induction n with
    | zero =>
      have h1 : ∀ z, ‖(W (0 + 1) z - W 0 z) ξ‖ ≤ b * ‖ξ‖ := fun z => by
        rw [hWs 0]
        simp only [W, f, Function.iterate_zero, id, Pi.zero_apply, mul_zero, smul_zero,
          Finset.sum_const_zero, sub_zero]
        exact ((ψ z).le_opNorm ξ).trans (mul_le_mul_of_nonneg_right (hψ z) (norm_nonneg _))
      refine (ch_N_const (fun z => mul_nonneg (h.eps_nonneg z) (sq_nonneg _)) _
        (by positivity) h1 (h.w_sum x₀)).trans (le_of_eq ?_)
      ring
    | succ n ih =>
      refine (hcontr n x₀ ξ).1.trans ((mul_le_mul_of_nonneg_left ih (by norm_num)).trans
        (le_of_eq ?_))
      ring
  have hd : ∀ n, dist (W (n + 1)) (W (n + 1 + 1)) ≤
      (√(B / T ^ m) * (a * (2 * (b * √(B / T ^ m))))) * (1 / 3) ^ n := by
    intro n
    rw [dist_comm, dist_eq_norm]
    refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun x₀ => ?_
    refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun ξ => ?_
    refine (hcontr n x₀ ξ).2.trans ?_
    have h1 := hN (n + 1) x₀ ξ
    have h2 := hN n x₀ ξ
    have h3 : (1 / 3 : ℝ) ^ (n + 1) * (b * √(B / T ^ m) * ‖ξ‖) ≤
        (1 / 3) ^ n * (b * √(B / T ^ m) * ‖ξ‖) :=
      mul_le_mul_of_nonneg_right (pow_le_pow_of_le_one (by norm_num) (by norm_num) (by omega))
        (by positivity)
    calc _ ≤ √(B / T ^ m) * (a * (2 * ((1 / 3) ^ n * (b * √(B / T ^ m) * ‖ξ‖)))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (by linarith) ha)
            (Real.sqrt_nonneg _)
      _ = _ := by ring
  have hC : CauchySeq fun n => W (n + 1) :=
    cauchySeq_of_le_geometric (1 / 3) _ (by norm_num) hd
  obtain ⟨L, hL⟩ := cauchySeq_tendsto_of_complete hC
  have hL2 : Filter.Tendsto (fun n => W (n + 1 + 1)) Filter.atTop (nhds (f L)) := by
    have h1 := (hf.tendsto L).comp hL
    refine h1.congr fun n => ?_
    rw [Function.comp_apply, ← hWs]
  have hL3 : Filter.Tendsto (fun n => W (n + 1 + 1)) Filter.atTop (nhds L) :=
    hL.comp (Filter.tendsto_add_atTop_nat 1)
  exact ⟨L, fun x => congrFun (tendsto_nhds_unique hL3 hL2) x⟩

end solve

section innerchain
variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] [CompleteSpace H] {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ}
  {w : X → X → ℝ} {U V : ℕ → X → κ → ℂ}

/-- Existence of a chain (up to level `J`) all of whose members anticommute with every operator
which anticommutes with the `c k`. -/
theorem ch_exists_inner (hB : 1 ≤ B) (hT : 0 < T) (hT1 : T ≤ 1) (h : ChainHyp B T m ε C w U V)
    {q : X → ℂ} (hq : ∀ z, ‖q z‖ ≤ ch_th B m * T) {c : κ → H →L[ℂ] H} (hc : IsCAR c) (J : ℕ) :
    ∃ Z : ℕ → X → H →L[ℂ] H, (∀ x, Z 0 x = fld c (U 0 x)) ∧
      (∀ j < J, ∀ x, Z (j + 1) x = fld c (U (j + 1) x) -
        ∑ z, ((ε z : ℂ) * q z * C x z) • (Z j z * fld c (V j z) * Z (j + 1) z)) ∧
      ∀ j ≤ J, ∀ (x : X) (E : H →L[ℂ] H), (∀ l, E * c l + c l * E = 0) →
        E * Z j x + Z j x * E = 0 := by
  have hB0 : 0 < B := by linarith
  have hsB2 : √B * √B = B := Real.mul_self_sqrt hB0.le
  have hth := ch_th_pos hB m
  have hthT : 0 ≤ ch_th B m * T := by positivity
  induction J with
  | zero =>
    exact ⟨fun _ x => fld c (U 0 x), fun _ => rfl, fun j hj => absurd hj (Nat.not_lt_zero _),
      fun j _ x E hE => (ch_Inner.fld (U 0 x)).anti E hE⟩
  | succ J ih =>
    obtain ⟨Z, h0, h1, h2⟩ := ih
    have hZn := ch_bound_upto hB hT hT1 h hq hc h0 h1 (fun j hj x k => by
      rw [add_comm]; exact h2 j hj x (c k) (fun l => hc.anti k l)) J le_rfl
    have ha0 : 0 ≤ 2 * B * (ch_th B m * T) := by positivity
    have hs := ch_th_small hB hT m
    have hA : ∀ z, ‖q z • (Z J z * fld c (V J z))‖ ≤ 2 * B * (ch_th B m * T) := fun z => by
      rw [norm_smul]
      refine (mul_le_mul (hq z) (ch_norm_mul (hZn z) (ch_norm_fld hc _ (h.V_norm J z)))
        (norm_nonneg _) hthT).trans (le_of_eq ?_)
      rw [mul_assoc 2, hsB2]
      ring
    obtain ⟨W, hW⟩ := ch_solve hB0.le hT h ha0 hs hA (fun x => fld c (U (J + 1) x))
      (Real.sqrt_nonneg B) (fun x => ch_norm_fld hc _ (h.U_norm (J + 1) x))
    refine ⟨fun j => if j ≤ J then Z j else W, fun x => ?_, fun j hj x => ?_, fun j hj x E hE => ?_⟩
    · simp [h0]
    · rcases Nat.lt_succ_iff_lt_or_eq.1 hj with hj' | rfl
      · have e1 : j ≤ J := hj'.le
        have e2 : j + 1 ≤ J := hj'
        simp only [ite_eq_left e1, ite_eq_left e2]
        exact h1 j hj' x
      · have e2 : ¬ j + 1 ≤ j := by omega
        simp only [ite_eq_left (le_refl j), ite_eq_right e2]
        rw [hW x]
        congr 1
        refine Finset.sum_congr rfl fun z _ => ?_
        rw [smul_mul_assoc, smul_smul]
        congr 1
        ring
    · by_cases hj' : j ≤ J
      · simp only [ite_eq_left hj']
        exact h2 j hj' x E hE
      · simp only [ite_eq_right hj']
        refine ch_unique hB0.le hT h ha0 hs (W := fun x => E * W x + W x * E) hA (fun x => ?_) x
        have hEA : ∀ z, E * (q z • (Z J z * fld c (V J z))) =
            q z • (Z J z * fld c (V J z)) * E := fun z => by
          rw [mul_smul_comm, smul_mul_assoc,
            ch_odd_comm (h2 J le_rfl z E hE) ((ch_Inner.fld (V J z)).anti E hE)]
        have hψ := (ch_Inner.fld (U (J + 1) x)).anti E hE
        have e1 : E * W x + W x * E = (E * fld c (U (J + 1) x) + fld c (U (J + 1) x) * E) -
            (E * (∑ z, ((ε z : ℂ) * C x z) • (q z • (Z J z * fld c (V J z)) * W z)) +
              (∑ z, ((ε z : ℂ) * C x z) • (q z • (Z J z * fld c (V J z)) * W z)) * E) := by
          conv_lhs => rw [hW x]
          noncomm_ring
        rw [e1, hψ, zero_sub, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_add_distrib]
        congr 1
        refine Finset.sum_congr rfl fun z _ => ?_
        have hz := hEA z
        generalize q z • (Z J z * fld c (V J z)) = A at hz ⊢
        rw [mul_smul_comm, smul_mul_assoc, ← smul_add, ← mul_assoc, hz, mul_add, mul_assoc,
          mul_assoc]

end innerchain

section diff
variable {X κ : Type} [Fintype X] [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
  [InnerProductSpace ℂ H] [CompleteSpace H] {B T : ℝ} {m : ℕ} {ε : X → ℝ} {C : X → X → ℂ}
  {w : X → X → ℝ} {U V : ℕ → X → κ → ℂ}

/-- The constant in the comparison of two chains. -/
def ch_K (B T : ℝ) (m : ℕ) : ℝ :=
  √(B / T ^ m) * (4 * √B * √(B / T ^ m) + 8 * (√B * √B * √B))

/-- Comparison of a chain with an inner chain. -/
theorem ch_diff_inner (hB : 1 ≤ B) (hT : 0 < T) (hT1 : T ≤ 1) (h : ChainHyp B T m ε C w U V)
    {q q₁ : X → ℂ} (hq₁ : ∀ z, ‖q₁ z‖ ≤ ch_th B m * T) {c : κ → H →L[ℂ] H} (hc : IsCAR c)
    {Y Z : ℕ → X → H →L[ℂ] H} {J : ℕ}
    (hY : ∀ j < J, ∀ x, Y (j + 1) x = fld c (U (j + 1) x) -
      ∑ z, ((ε z : ℂ) * q₁ z * C x z) • (Y j z * fld c (V j z) * Y (j + 1) z))
    (hZ : ∀ j < J, ∀ x, Z (j + 1) x = fld c (U (j + 1) x) -
      ∑ z, ((ε z : ℂ) * q z * C x z) • (Z j z * fld c (V j z) * Z (j + 1) z))
    (hYa : ∀ j ≤ J, ∀ x k, Y j x * c k + c k * Y j x = 0)
    (hZa : ∀ j ≤ J, ∀ (x : X) (E : H →L[ℂ] H), (∀ l, E * c l + c l * E = 0) →
      E * Z j x + Z j x * E = 0)
    (hYn : ∀ j ≤ J, ∀ x, ‖Y j x‖ ≤ 2 * √B) (hZn : ∀ j ≤ J, ∀ x, ‖Z j x‖ ≤ 2 * √B)
    {j : ℕ} (hj1 : 1 ≤ j) (hj : j ≤ J) (x₀ : X) :
    ‖Y j x₀ - Z j x₀‖ ≤
      ch_K B T m * ((1 / 3) ^ j + √(∑ z, ε z * w x₀ z ^ 2 * ‖q₁ z - q z‖ ^ 2)) := by
  have hB0 : 0 < B := by linarith
  have hsB : 0 ≤ √B := Real.sqrt_nonneg _
  have hsB2 : √B * √B = B := Real.mul_self_sqrt hB0.le
  have hth := ch_th_pos hB m
  have hthT : 0 ≤ ch_th B m * T := by positivity
  have hp : ∀ z, 0 ≤ ε z * w x₀ z ^ 2 := fun z => mul_nonneg (h.eps_nonneg z) (sq_nonneg _)
  have hsmall := ch_th_small hB hT m
  set a : ℝ := 2 * B * (ch_th B m * T) with ha
  have ha0 : 0 ≤ a := by positivity
  have hBT : 0 ≤ B / T := by positivity
  have hBT1 : 1 ≤ B / T := by rw [le_div_iff₀ hT]; linarith
  have ha1 : a ≤ 1 / 4 := (le_mul_of_one_le_left ha0 hBT1).trans hsmall
  set δ : ℝ := √(∑ z, ε z * w x₀ z ^ 2 * ‖q₁ z - q z‖ ^ 2) with hδ
  have hδ0 : 0 ≤ δ := Real.sqrt_nonneg _
  have hδ2 : δ ^ 2 = ∑ z, ε z * w x₀ z ^ 2 * ‖q₁ z - q z‖ ^ 2 :=
    Real.sq_sqrt (Finset.sum_nonneg fun z _ => mul_nonneg (hp z) (sq_nonneg _))
  set r : ℝ := 4 * (√B * √B * √B) * δ with hr
  have hr0 : 0 ≤ r := by positivity
  set n₀ : ℝ := 4 * √B * √(B / T ^ m) with hn₀
  have hn₀0 : 0 ≤ n₀ := by positivity
  -- one step
  have hcontr : ∀ i < J, ∀ ξ, _ := fun i hi ξ =>
    ch_contr hB0.le hT h ha0 hsmall
      (D := fun z => Y i z - Z i z) (D' := fun z => Y (i + 1) z - Z (i + 1) z)
      (A := fun z => q₁ z • (Y i z * fld c (V i z)))
      (E := fun z => q₁ z • (fld c (V i z) * Z (i + 1) z))
      (R := fun z => (q₁ z - q z) • (Z i z * fld c (V i z) * Z (i + 1) z) + q z • (0 : H →L[ℂ] H))
      (fun z => by
        rw [norm_smul]
        refine (mul_le_mul (hq₁ z) (ch_norm_mul (hYn i hi.le z) (ch_norm_fld hc _ (h.V_norm i z)))
          (norm_nonneg _) hthT).trans (le_of_eq ?_)
        rw [mul_assoc 2, hsB2, ha]
        ring)
      (fun z => by
        rw [norm_smul]
        refine (mul_le_mul (hq₁ z) (ch_norm_mul (ch_norm_fld hc _ (h.V_norm i z))
          (hZn (i + 1) hi z)) (norm_nonneg _) hthT).trans (le_of_eq ?_)
        rw [mul_left_comm (√B), hsB2, ha]
        ring)
      (ch_compare (ε := ε) (C := C) (ψ := fun x => fld c (U (i + 1) x))
        (ψb := fun z => fld c (V i z)) (Y := Y i) (Y' := Y (i + 1)) (Z := Z i) (Z' := Z (i + 1))
        (R₀ := fun _ => 0) (q := q) (q₁ := q₁) (hY i hi) (by simpa using hZ i hi)
        (fun z => by
          have hodd : ∀ l, (Y i z - Z i z) * c l + c l * (Y i z - Z i z) = 0 := fun l => by
            have e1 := hYa i hi.le z l
            have e2 := hZa i hi.le z (c l) (fun k => hc.anti l k)
            rw [add_comm] at e2
            rw [sub_mul, mul_sub, sub_add_sub_comm, e1, e2, sub_zero]
          exact ch_odd_comm ((ch_Inner.fld (V i z)).anti _ hodd) (hZa (i + 1) hi z _ hodd)))
      x₀ ξ
  have hR : ∀ i < J, ∀ ξ, ch_N (fun z => ε z * w x₀ z ^ 2) (fun z =>
      ((q₁ z - q z) • (Z i z * fld c (V i z) * Z (i + 1) z) + q z • (0 : H →L[ℂ] H)) ξ) ≤
        r * ‖ξ‖ := by
    intro i hi ξ
    refine ch_N_le_of_sq hp _ (by positivity) ?_
    have h1 : ∀ z, ‖((q₁ z - q z) • (Z i z * fld c (V i z) * Z (i + 1) z) +
        q z • (0 : H →L[ℂ] H)) ξ‖ ≤ ‖q₁ z - q z‖ * (4 * (√B * √B * √B)) * ‖ξ‖ := fun z => by
      rw [smul_zero, add_zero]
      refine (ContinuousLinearMap.le_opNorm _ _).trans
        (mul_le_mul_of_nonneg_right ?_ (norm_nonneg _))
      rw [norm_smul]
      refine mul_le_mul_of_nonneg_left ((ch_norm_mul (ch_norm_mul (hZn i hi.le z)
        (ch_norm_fld hc _ (h.V_norm i z))) (hZn (i + 1) hi z)).trans (le_of_eq ?_)) (norm_nonneg _)
      ring
    calc _ ≤ ∑ z, ε z * w x₀ z ^ 2 * (‖q₁ z - q z‖ * (4 * (√B * √B * √B)) * ‖ξ‖) ^ 2 :=
          Finset.sum_le_sum fun z _ => mul_le_mul_of_nonneg_left
            (pow_le_pow_left₀ (norm_nonneg _) (h1 z) 2) (hp z)
      _ = (∑ z, ε z * w x₀ z ^ 2 * ‖q₁ z - q z‖ ^ 2) * (4 * (√B * √B * √B) * ‖ξ‖) ^ 2 := by
          rw [Finset.sum_mul]
          exact Finset.sum_congr rfl fun z _ => by ring
      _ = (r * ‖ξ‖) ^ 2 := by rw [← hδ2, hr]; ring
  have hN : ∀ i ≤ J, ∀ ξ, ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => (Y i z - Z i z) ξ) ≤
      ((1 / 3) ^ i * n₀ + 2 * (B / T * r)) * ‖ξ‖ := by
    intro i
    induction i with
    | zero =>
      intro _ ξ
      have h1 : ∀ z, ‖(Y 0 z - Z 0 z) ξ‖ ≤ 4 * √B * ‖ξ‖ := fun z => by
        refine (ContinuousLinearMap.le_opNorm _ _).trans
          (mul_le_mul_of_nonneg_right ?_ (norm_nonneg _))
        refine (norm_sub_le _ _).trans ?_
        linarith [hYn 0 (Nat.zero_le _) z, hZn 0 (Nat.zero_le _) z]
      refine (ch_N_const hp _ (by positivity) h1 (h.w_sum x₀)).trans ?_
      have h2 : 0 ≤ 2 * (B / T * r) * ‖ξ‖ := by positivity
      calc _ = n₀ * ‖ξ‖ := by rw [hn₀]; ring
        _ ≤ _ := by rw [pow_zero, one_mul, add_mul]; linarith
    | succ i ih =>
      intro hi ξ
      have h1 := (hcontr i hi ξ).1
      have h2 := ih (by omega) ξ
      have h3 := mul_le_mul_of_nonneg_left (hR i hi ξ) hBT
      refine h1.trans ?_
      calc _ ≤ 1 / 3 * (((1 / 3) ^ i * n₀ + 2 * (B / T * r)) * ‖ξ‖) +
            4 / 3 * (B / T * (r * ‖ξ‖)) := by linarith
        _ = _ := by ring
  obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
  have hK0 : 0 ≤ ch_K B T m := by unfold ch_K; positivity
  refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun ξ => ?_
  refine (hcontr i hj ξ).2.trans ?_
  have h1 := hN i (by omega) ξ
  have h2 := hN (i + 1) hj ξ
  have h3 := hR i hj ξ
  have h4 : ((1 / 3 : ℝ) ^ i * n₀ + 2 * (B / T * r)) * ‖ξ‖ +
      ((1 / 3) ^ (i + 1) * n₀ + 2 * (B / T * r)) * ‖ξ‖ =
        4 * ((1 / 3) ^ (i + 1) * n₀ * ‖ξ‖) + 4 * (B / T * (r * ‖ξ‖)) := by ring
  have h5 : a * (4 * ((1 / 3) ^ (i + 1) * n₀ * ‖ξ‖) + 4 * (B / T * (r * ‖ξ‖))) ≤
      (1 / 3) ^ (i + 1) * n₀ * ‖ξ‖ + r * ‖ξ‖ := by
    have e1 : a * (4 * ((1 / 3) ^ (i + 1) * n₀ * ‖ξ‖)) ≤ (1 / 3) ^ (i + 1) * n₀ * ‖ξ‖ := by
      have : a * (4 * ((1 / 3) ^ (i + 1) * n₀ * ‖ξ‖)) =
          4 * a * ((1 / 3) ^ (i + 1) * n₀ * ‖ξ‖) := by ring
      rw [this]
      exact mul_le_of_le_one_left (by positivity) (by linarith)
    have e2 : a * (4 * (B / T * (r * ‖ξ‖))) ≤ r * ‖ξ‖ := by
      have : a * (4 * (B / T * (r * ‖ξ‖))) = 4 * (B / T * a) * (r * ‖ξ‖) := by ring
      rw [this]
      exact mul_le_of_le_one_left (by positivity) (by linarith)
    rw [mul_add]
    exact add_le_add e1 e2
  have h6 : a * (ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => (Y (i + 1) z - Z (i + 1) z) ξ) +
      ch_N (fun z => ε z * w x₀ z ^ 2) (fun z => (Y i z - Z i z) ξ)) ≤
      (1 / 3) ^ (i + 1) * n₀ * ‖ξ‖ + r * ‖ξ‖ :=
    (mul_le_mul_of_nonneg_left (by linarith) ha0).trans h5
  refine (mul_le_mul_of_nonneg_left (add_le_add h6 h3) (Real.sqrt_nonneg _)).trans ?_
  have h7 : ch_K B T m * ((1 / 3) ^ (i + 1) + δ) * ‖ξ‖ =
      √(B / T ^ m) * ((1 / 3) ^ (i + 1) * n₀ * ‖ξ‖ + r * ‖ξ‖ + r * ‖ξ‖) +
        √(B / T ^ m) * (n₀ * δ + 8 * (√B * √B * √B) * (1 / 3) ^ (i + 1)) * ‖ξ‖ := by
    unfold ch_K
    rw [hr, hn₀]
    ring
  rw [h7]
  have h8 : 0 ≤ √(B / T ^ m) * (n₀ * δ + 8 * (√B * √B * √B) * (1 / 3) ^ (i + 1)) * ‖ξ‖ := by
    positivity
  linarith

end diff

/-- Part A, dependence of the chain on the coupling and on the start. -/
theorem chain_diff (B : ℝ) (hB : 1 ≤ B) (m : ℕ) :
    ∃ ϑ : ℝ, 0 < ϑ ∧ ∀ T ∈ Set.Ioc (0 : ℝ) 1, ∃ K : ℝ, 0 ≤ K ∧
    ∀ {X κ H : Type} [Fintype X] [DecidableEq X] [Fintype κ] [DecidableEq κ]
      [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
      (c : κ → H →L[ℂ] H), IsCAR c →
      ∀ (ε : X → ℝ) (C : X → X → ℂ) (w : X → X → ℝ) (U V : ℕ → X → κ → ℂ),
      ChainHyp B T m ε C w U V → ∀ q q' : X → ℂ, (∀ z, ‖q z‖ ≤ ϑ * T) → (∀ z, ‖q' z‖ ≤ ϑ * T) →
      ∀ Y Y' : ℕ → X → H →L[ℂ] H, IsChain c C (fun z => ε z * q z) U V Y →
      IsChain c C (fun z => ε z * q' z) U V Y' →
      (∀ j x, ‖Y j x‖ ≤ 2 * √B) → (∀ j x, ‖Y' j x‖ ≤ 2 * √B) →
      ∀ j x₀, 1 ≤ j → ‖Y j x₀ - Y' j x₀‖ ≤
        K * ((1 / 3) ^ j + √(∑ z, ε z * w x₀ z ^ 2 * ‖q z - q' z‖ ^ 2)) := by
  refine ⟨ch_th B m, ch_th_pos hB m, fun T hT => ⟨2 * ch_K B T m, ?_, ?_⟩⟩
  · unfold ch_K; positivity
  intro X κ H _ _ _ _ _ _ _ c hc ε C w U V h q q' hq hq' Y Y' hY hY' hYn hYn' j x₀ hj
  obtain ⟨Z, h0, h1, h2⟩ := ch_exists_inner hB hT.1 hT.2 h hq hc j
  have hZn := ch_bound_upto hB hT.1 hT.2 h hq hc h0 h1 (fun i hi x k => by
    rw [add_comm]; exact h2 i hi x (c k) (fun l => hc.anti k l))
  have e1 := ch_diff_inner hB hT.1 hT.2 h hq hc (fun i _ x => hY.step i x) h1
    (fun i _ x k => hY.anti i x k) h2 (fun i _ x => hYn i x) hZn hj le_rfl x₀
  have e2 := ch_diff_inner hB hT.1 hT.2 h hq' hc (fun i _ x => hY'.step i x) h1
    (fun i _ x k => hY'.anti i x k) h2 (fun i _ x => hYn' i x) hZn hj le_rfl x₀
  have e3 : ∑ z, ε z * w x₀ z ^ 2 * ‖q z - q z‖ ^ 2 = 0 := by simp
  have e4 : ∑ z, ε z * w x₀ z ^ 2 * ‖q' z - q z‖ ^ 2 = ∑ z, ε z * w x₀ z ^ 2 * ‖q z - q' z‖ ^ 2 :=
    Finset.sum_congr rfl fun z _ => by rw [norm_sub_rev]
  rw [e3, Real.sqrt_zero, add_zero] at e1
  rw [e4] at e2
  have hK0 : 0 ≤ ch_K B T m := by unfold ch_K; positivity
  have e5 : 0 ≤ ch_K B T m * √(∑ z, ε z * w x₀ z ^ 2 * ‖q z - q' z‖ ^ 2) := by positivity
  calc ‖Y j x₀ - Y' j x₀‖ = ‖(Y j x₀ - Z j x₀) - (Y' j x₀ - Z j x₀)‖ := by
        rw [sub_sub_sub_cancel_right]
    _ ≤ ‖Y j x₀ - Z j x₀‖ + ‖Y' j x₀ - Z j x₀‖ := norm_sub_le _ _
    _ ≤ ch_K B T m * (1 / 3) ^ j + ch_K B T m *
          ((1 / 3) ^ j + √(∑ z, ε z * w x₀ z ^ 2 * ‖q z - q' z‖ ^ 2)) := add_le_add e1 e2
    _ ≤ _ := by linarith

end

end FLP

/-! ### Part DefsB -/

/-! Commuting variables for the algebraic part of the heat-bath representation. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace

noncomputable section

/-- Polynomials in the commuting variables `b ℓ x y` standing for `ψ ℓ x * ψ̄ ℓ y`; `ℓ` is the
level: `0` and `1` are the two spin species, the levels from `2` on are fresh copies. -/
abbrev Rg (X : Type) := MvPolynomial (ℕ × X × X) ℂ

/-- The matrix of variables of level `ℓ`. -/
def Bm (X : Type) (ℓ : ℕ) : Matrix X X (Rg X) := Matrix.of fun x y => MvPolynomial.X (ℓ, x, y)

variable {X : Type} [Fintype X] [DecidableEq X]

/-- The truncated Neumann series of `(1 + K)⁻¹` for `K x z = s z * C x z * n z`. -/
def Rv (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) : Matrix X X (Rg X) :=
  ∑ i ∈ Finset.range (Fintype.card X + 1),
    (-(Matrix.of fun x z => MvPolynomial.C (s z * C x z) * n z)) ^ i

/-- The chain: level `j + 1` uses the fresh variables of level `j + 2`. -/
def chainP (C : X → X → ℂ) (s : X → ℂ) (base : Matrix X X (Rg X)) : ℕ → Matrix X X (Rg X)
  | 0 => base
  | j + 1 => Rv C s (fun z => chainP C s base j z z) * Bm X (j + 2)

/-- The Schwinger-Dyson equations of the functional `U P = ⟨exp (∑ z, s z b₀ z z b₁ z z) P⟩` for the
levels below `N`, and the nilpotency of the densities of the two base species. -/
structure WickU (C : X → X → ℂ) (s : X → ℂ) (N : ℕ) (U : Rg X →ₗ[ℂ] ℂ) : Prop where
  wick : ∀ ℓ < N, ∀ (x y : X) (P : Rg X), U (MvPolynomial.X (ℓ, x, y) * P) = C x y * U P
    - ∑ x' : X, ∑ y' : X, C x y' *
        U (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P)
    - (if ℓ = 1 then ∑ z, s z * C x z *
          U (MvPolynomial.X (1, z, y) * MvPolynomial.X (0, z, z) * P)
        else if ℓ = 0 then ∑ z, s z * C x z *
          U (MvPolynomial.X (0, z, y) * MvPolynomial.X (1, z, z) * P)
        else 0)
  nil : ∀ ℓ < 2, ∀ (z : X) (P : Rg X),
    U (MvPolynomial.X (ℓ, z, z) * MvPolynomial.X (ℓ, z, z) * P) = 0

end

end FLP

/-! ### Part Model1 -/

/-! Operator model of the finite system, first part: fields, evaluation, Wick rule. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace

noncomputable section

/-- Evaluation of polynomials at pairwise commuting elements of a noncommutative algebra. -/
theorem mo_exists_ev {ι A : Type} [Ring A] [Algebra ℂ A] (b : ι → A)
    (hb : ∀ i j, b i * b j = b j * b i) :
    ∃ ev : MvPolynomial ι ℂ →ₐ[ℂ] A, ∀ i, ev (MvPolynomial.X i) = b i := by
  have hcomm : (Set.range b).Pairwise Commute := by
    rintro _ ⟨i, rfl⟩ _ ⟨j, rfl⟩ _
    exact hb i j
  have h := Algebra.isMulCommutative_adjoin ℂ hcomm
  let _ : CommRing (Algebra.adjoin ℂ (Set.range b)) :=
    { (inferInstance : Ring (Algebra.adjoin ℂ (Set.range b))) with
      mul_comm := fun x y => h.is_comm.comm x y }
  refine ⟨(Subalgebra.val _).comp (MvPolynomial.aeval fun i =>
    (⟨b i, Algebra.subset_adjoin ⟨i, rfl⟩⟩ : Algebra.adjoin ℂ (Set.range b))), fun i => ?_⟩
  simp

section ac

variable {κ H : Type} [Fintype κ] [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- The anticommutator. -/
def mo_ac (A B : H →L[ℂ] H) : H →L[ℂ] H := A * B + B * A

theorem mo_ac_add_left (A B D : H →L[ℂ] H) : mo_ac (A + B) D = mo_ac A D + mo_ac B D := by
  simp only [mo_ac]; noncomm_ring

theorem mo_ac_add_right (A B D : H →L[ℂ] H) : mo_ac D (A + B) = mo_ac D A + mo_ac D B := by
  simp only [mo_ac]; noncomm_ring

theorem mo_ac_sub_left (A B D : H →L[ℂ] H) : mo_ac (A - B) D = mo_ac A D - mo_ac B D := by
  simp only [mo_ac]; noncomm_ring

theorem mo_ac_sub_right (A B D : H →L[ℂ] H) : mo_ac D (A - B) = mo_ac D A - mo_ac D B := by
  simp only [mo_ac]; noncomm_ring

theorem mo_ac_smul_left (r : ℂ) (A D : H →L[ℂ] H) : mo_ac (r • A) D = r • mo_ac A D := by
  simp only [mo_ac, smul_mul_assoc, mul_smul_comm, smul_add]

theorem mo_ac_smul_right (r : ℂ) (A D : H →L[ℂ] H) : mo_ac D (r • A) = r • mo_ac D A := by
  simp only [mo_ac, smul_mul_assoc, mul_smul_comm, smul_add]

theorem mo_ac_comm (A D : H →L[ℂ] H) : mo_ac D A = mo_ac A D := by
  simp only [mo_ac, add_comm]

theorem mo_ac_sum_left {ι : Type} (S : Finset ι) (f : ι → H →L[ℂ] H) (D : H →L[ℂ] H) :
    mo_ac (∑ i ∈ S, f i) D = ∑ i ∈ S, mo_ac (f i) D := by
  simp only [mo_ac, Finset.sum_mul, Finset.mul_sum, Finset.sum_add_distrib]

theorem mo_ac_sum_right {ι : Type} (S : Finset ι) (f : ι → H →L[ℂ] H) (D : H →L[ℂ] H) :
    mo_ac D (∑ i ∈ S, f i) = ∑ i ∈ S, mo_ac D (f i) := by
  simp only [mo_ac, Finset.sum_mul, Finset.mul_sum, Finset.sum_add_distrib]

theorem mo_ac_fld_left (c : κ → H →L[ℂ] H) (a : κ → ℂ) (D : H →L[ℂ] H) :
    mo_ac (fld c a) D = ∑ k, a k • mo_ac (c k) D := by
  simp only [fld, mo_ac_sum_left, mo_ac_smul_left]

theorem mo_ac_fld_right (c : κ → H →L[ℂ] H) (a : κ → ℂ) (D : H →L[ℂ] H) :
    mo_ac D (fld c a) = ∑ k, a k • mo_ac D (c k) := by
  simp only [fld, mo_ac_sum_right, mo_ac_smul_right]

theorem mo_ac_star [CompleteSpace H] (A D : H →L[ℂ] H) :
    mo_ac (star A) (star D) = star (mo_ac A D) := by
  simp only [mo_ac, star_add, star_mul, add_comm]

end ac

section car

variable {κ H : Type} [Fintype κ] [DecidableEq κ] [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [CompleteSpace H]

/-- The operator bound for smeared fields. -/
theorem mo_fld_norm (c : κ → H →L[ℂ] H) (hc : IsCAR c) (a : κ → ℂ) :
    ‖fld c a‖ ≤ √(∑ k, ‖a k‖ ^ 2) := by
  have h1 : fld c a * star (fld c a) + star (fld c a) * fld c a =
      ((∑ k, ‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H) := by
    have h2 : star (fld c a) = ∑ k, star (a k) • star (c k) := by
      simp only [fld, star_sum, star_smul]
    change mo_ac (fld c a) (star (fld c a)) = _
    rw [h2, mo_ac_fld_left]
    simp only [mo_ac_sum_right, mo_ac_smul_right]
    have h3 : ∀ k l, mo_ac (c k) (star (c l)) = if k = l then 1 else 0 := hc.car
    simp only [h3, smul_ite, smul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true, smul_smul]
    rw [Complex.ofReal_sum, Finset.sum_smul]
    refine Finset.sum_congr rfl fun k _ => ?_
    congr 1
    rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]
  refine ContinuousLinearMap.opNorm_le_bound _ (Real.sqrt_nonneg _) fun v => ?_
  have h4 : ‖star (fld c a) v‖ ^ 2 + ‖fld c a v‖ ^ 2 = (∑ k, ‖a k‖ ^ 2) * ‖v‖ ^ 2 := by
    have h5 := congrArg (fun A : H →L[ℂ] H => ⟪v, A v⟫) h1
    simp only [add_apply, mul_apply_eq_comp, inner_add_right,
      ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_right,
      smul_apply, one_apply_eq_self, inner_smul_right] at h5
    rw [← ContinuousLinearMap.adjoint_inner_left] at h5
    simp only [inner_self_eq_norm_sq_to_K] at h5
    rw [ContinuousLinearMap.star_eq_adjoint]
    apply Complex.ofReal_injective
    push_cast at h5 ⊢
    exact h5
  rw [← Real.sqrt_sq (norm_nonneg v), ← Real.sqrt_mul (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
  refine Real.le_sqrt_of_sq_le ?_
  nlinarith [sq_nonneg ‖star (fld c a) v‖]

end car

section field

variable {X H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

theorem mo_comm_mul {D A B : H →L[ℂ] H} (hA : mo_ac D A = 0) (hB : mo_ac D B = 0) :
    D * (A * B) = A * B * D := by
  have h1 : D * A = -(A * D) := eq_neg_of_add_eq_zero_left hA
  have h2 : D * B = -(B * D) := eq_neg_of_add_eq_zero_left hB
  rw [← mul_assoc, h1, neg_mul, mul_assoc, h2, mul_neg, neg_neg, mul_assoc]

/-- The square of a bilinear vanishes. -/
theorem mo_sq_mul {A B : H →L[ℂ] H} (hAB : mo_ac A B = 0) (hB : mo_ac B B = 0) :
    A * B * (A * B) = 0 := by
  have h1 : A * B = -(B * A) := eq_neg_of_add_eq_zero_left hAB
  have h2 : B * B = 0 := by
    have h3 : (2 : ℂ) • (B * B) = 0 := by rw [two_smul]; exact hB
    exact (smul_eq_zero.mp h3).resolve_left two_ne_zero
  calc A * B * (A * B) = A * B * (-(B * A)) := by rw [← h1]
    _ = -(A * (B * B) * A) := by noncomm_ring
    _ = 0 := by rw [h2]; simp

/-- The functional `P ↦ ⟪Ω, W (ev P) Ω⟫`. -/
def mo_U (Ω : H) (W : H →L[ℂ] H) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H)) : Rg X →ₗ[ℂ] ℂ where
  toFun P := ⟪Ω, W (ev P Ω)⟫
  map_add' P Q := by simp
  map_smul' r P := by simp

theorem mo_U_apply (Ω : H) (W : H →L[ℂ] H) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H)) (P : Rg X) :
    mo_U Ω W ev P = ⟪Ω, W (ev P Ω)⟫ := rfl

/-- The relations of the fields `p ℓ x` (for `ψ`) and `q ℓ x` (for `ψ̄`) which are used below.
The operator `α` in `ann` is the annihilation part of `p ℓ x`. -/
structure mo_Field (C : X → X → ℂ) (N : ℕ) (Ω : H) (p q : ℕ → X → H →L[ℂ] H) : Prop where
  pp : ∀ ℓ ℓ' x x', mo_ac (p ℓ x) (p ℓ' x') = 0
  qq : ∀ ℓ ℓ' x x', mo_ac (q ℓ x) (q ℓ' x') = 0
  pq : ∀ ℓ ℓ' x x', mo_ac (p ℓ x) (q ℓ' x') = 0
  ann : ∀ ℓ < N, ∀ x, ∃ α : H →L[ℂ] H, (∀ v, ⟪Ω, p ℓ x v⟫ = ⟪Ω, α v⟫) ∧ α Ω = 0 ∧
    (∀ ℓ' x', mo_ac α (p ℓ' x') = 0) ∧
    (∀ ℓ' y, mo_ac α (q ℓ' y) = if ℓ' = ℓ then C x y • 1 else 0)

variable {C : X → X → ℂ} {N : ℕ} {Ω : H} {p q : ℕ → X → H →L[ℂ] H}

theorem mo_Field.qp (h : mo_Field C N Ω p q) (ℓ ℓ' : ℕ) (x x' : X) :
    mo_ac (q ℓ x) (p ℓ' x') = 0 := by
  rw [mo_ac_comm]; exact h.pq _ _ _ _

/-- Evaluation of the commuting variables at the bilinears. -/
theorem mo_Field.exists_ev (h : mo_Field C N Ω p q) :
    ∃ ev : Rg X →ₐ[ℂ] (H →L[ℂ] H),
      ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y := by
  obtain ⟨ev, hev⟩ := mo_exists_ev (A := H →L[ℂ] H)
    (fun i : ℕ × X × X => p i.1 i.2.1 * q i.1 i.2.2) (fun i j => by
      have h1 := mo_comm_mul (h.pp i.1 j.1 i.2.1 j.2.1) (h.pq i.1 j.1 i.2.1 j.2.2)
      have h2 := mo_comm_mul (h.qp i.1 j.1 i.2.2 j.2.1) (h.qq i.1 j.1 i.2.2 j.2.2)
      rw [mul_assoc, h2, ← mul_assoc, h1, mul_assoc])
  exact ⟨ev, fun ℓ x y => hev (ℓ, x, y)⟩

/-- An operator which commutes with all bilinears commutes with the image of `ev`. -/
theorem mo_ev_comm (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (D : H →L[ℂ] H)
    (hD : ∀ ℓ x y, D * (p ℓ x * q ℓ y) = p ℓ x * q ℓ y * D) (P : Rg X) :
    D * ev P = ev P * D := by
  induction P using MvPolynomial.induction_on with
  | C a =>
    rw [MvPolynomial.algHom_C]
    exact (Algebra.commutes a D).symm
  | add P Q hP hQ => rw [map_add, mul_add, add_mul, hP, hQ]
  | mul_X P i hP =>
    obtain ⟨ℓ, x, y⟩ := i
    rw [map_mul, hev, ← mul_assoc, hP, mul_assoc, hD, ← mul_assoc]

theorem mo_Field.p_ev (h : mo_Field C N Ω p q) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (ℓ : ℕ) (x : X) (P : Rg X) :
    p ℓ x * ev P = ev P * p ℓ x :=
  mo_ev_comm ev hev _ (fun _ _ _ => mo_comm_mul (h.pp _ _ _ _) (h.pq _ _ _ _)) P

theorem mo_Field.q_ev (h : mo_Field C N Ω p q) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (ℓ : ℕ) (x : X) (P : Rg X) :
    q ℓ x * ev P = ev P * q ℓ x :=
  mo_ev_comm ev hev _ (fun _ _ _ => mo_comm_mul (h.qp _ _ _ _) (h.qq _ _ _ _)) P

variable [Fintype X] [DecidableEq X]

/-- The commutator of an annihilation operator with a polynomial in the bilinears. -/
theorem mo_Field.deriv (h : mo_Field C N Ω p q) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (ℓ : ℕ) (x : X)
    (α : H →L[ℂ] H) (hp : ∀ ℓ' x', mo_ac α (p ℓ' x') = 0)
    (hq : ∀ ℓ' y, mo_ac α (q ℓ' y) = if ℓ' = ℓ then C x y • 1 else 0) (P : Rg X) :
    α * ev P = ev P * α -
      ∑ x' : X, ∑ y' : X, C x y' • (p ℓ x' * ev (MvPolynomial.pderiv (ℓ, x', y') P)) := by
  induction P using MvPolynomial.induction_on with
  | C a =>
    rw [MvPolynomial.algHom_C]
    simp only [MvPolynomial.pderiv_C, map_zero, mul_zero, smul_zero, Finset.sum_const_zero,
      sub_zero]
    exact (Algebra.commutes a α).symm
  | add P Q hP hQ =>
    simp only [map_add, mul_add, add_mul, hP, hQ, smul_add, Finset.sum_add_distrib]
    abel
  | mul_X P i hP =>
    obtain ⟨ℓ', x₁, y₁⟩ := i
    have h1 : α * p ℓ' x₁ = -(p ℓ' x₁ * α) := eq_neg_of_add_eq_zero_left (hp ℓ' x₁)
    have h2 : α * q ℓ' y₁ = (if ℓ' = ℓ then C x y₁ • 1 else 0) - q ℓ' y₁ * α :=
      eq_sub_of_add_eq (hq ℓ' y₁)
    have h3 : α * (p ℓ' x₁ * q ℓ' y₁) = p ℓ' x₁ * q ℓ' y₁ * α -
        (if ℓ' = ℓ then C x y₁ • p ℓ' x₁ else 0) := by
      rw [← mul_assoc, h1, neg_mul, mul_assoc, h2, mul_sub]
      split_ifs <;> simp [mul_assoc]
    have h4 : ∀ x' y' : X, p ℓ x' * ev (MvPolynomial.pderiv (ℓ, x', y')
        (P * MvPolynomial.X (ℓ', x₁, y₁))) =
        p ℓ x' * ev (MvPolynomial.pderiv (ℓ, x', y') P) * (p ℓ' x₁ * q ℓ' y₁) +
        if ℓ' = ℓ ∧ x' = x₁ ∧ y' = y₁ then ev P * p ℓ' x₁ else 0 := by
      intro x' y'
      rw [MvPolynomial.pderiv_mul, map_add, map_mul, map_mul, hev, mul_add, ← mul_assoc]
      congr 1
      rw [MvPolynomial.pderiv_X, Pi.single_apply]
      by_cases h5 : ℓ' = ℓ ∧ x' = x₁ ∧ y' = y₁
      · obtain ⟨rfl, rfl, rfl⟩ := h5
        simp [h.p_ev ev hev]
      · have h6 : ¬ (ℓ', x₁, y₁) = (ℓ, x', y') := by
          intro h7
          simp only [Prod.mk.injEq] at h7
          exact h5 ⟨h7.1, h7.2.1.symm, h7.2.2.symm⟩
        simp [h5, h6]
    rw [map_mul, hev, ← mul_assoc, hP, sub_mul, mul_assoc (ev P), h3, mul_sub, ← mul_assoc]
    simp only [h4, smul_add, Finset.sum_add_distrib, Finset.sum_mul, smul_mul_assoc]
    have h8 : ∑ x' : X, ∑ y' : X, C x y' •
        (if ℓ' = ℓ ∧ x' = x₁ ∧ y' = y₁ then ev P * p ℓ' x₁ else 0) =
        ev P * (if ℓ' = ℓ then C x y₁ • p ℓ' x₁ else 0) := by
      by_cases h9 : ℓ' = ℓ
      · subst h9
        rw [Finset.sum_eq_single x₁, Finset.sum_eq_single y₁]
        · simp
        · intro b _ hb; simp [hb]
        · simp
        · intro b _ hb; simp [hb]
        · simp
      · simp [h9]
    rw [h8]
    abel

/-- Wick rule for the free functional. -/
theorem mo_Field.wickE (h : mo_Field C N Ω p q) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (ℓ : ℕ) (hℓ : ℓ < N)
    (x y : X) (P : Rg X) :
    mo_U Ω 1 ev (MvPolynomial.X (ℓ, x, y) * P) = C x y * mo_U Ω 1 ev P -
      ∑ x' : X, ∑ y' : X, C x y' *
        mo_U Ω 1 ev (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P) := by
  obtain ⟨α, hα1, hα2, hα3, hα4⟩ := h.ann ℓ hℓ x
  have h1 : α * (q ℓ y * ev P) = C x y • ev P - q ℓ y * ev P * α -
      ∑ x' : X, ∑ y' : X, C x y' • (p ℓ x' * q ℓ y * ev (MvPolynomial.pderiv (ℓ, x', y') P)) := by
    have h2 : α * q ℓ y = C x y • 1 - q ℓ y * α := by
      have := hα4 ℓ y
      rw [ite_eq_left rfl] at this
      exact eq_sub_of_add_eq this
    rw [← mul_assoc, h2, sub_mul, mul_assoc, h.deriv ev hev ℓ x α hα3 hα4 P, mul_sub]
    have h3 : ∀ x', q ℓ y * p ℓ x' = -(p ℓ x' * q ℓ y) := fun x' =>
      eq_neg_of_add_eq_zero_left (h.qp ℓ ℓ y x')
    simp only [Finset.mul_sum, mul_smul_comm, ← mul_assoc, h3, neg_mul, smul_neg,
      Finset.sum_neg_distrib, smul_mul_assoc, one_mul]
    abel
  have h4 : ∀ Z : H, ⟪Ω, p ℓ x Z⟫ = ⟪Ω, α Z⟫ := hα1
  have h5 := congrArg (fun A : H →L[ℂ] H => ⟪Ω, A Ω⟫) h1
  simp only [mo_U_apply, map_mul, hev, one_apply_eq_self, mul_apply_eq_comp, sub_apply, sum_apply,
    smul_apply, inner_sub_right, inner_sum, inner_smul_right, hα2, map_zero, sub_zero] at h5 ⊢
  rw [h4, h5]

/-- The interaction `∑ z, s z ψ₀ ψ̄₀ ψ₁ ψ̄₁` as a polynomial. -/
def mo_act (s : X → ℂ) : Rg X :=
  ∑ z, MvPolynomial.C (s z) * (MvPolynomial.X (0, z, z) * MvPolynomial.X (1, z, z))

omit [Fintype X] [DecidableEq X] in
/-- Expansion of the exponential. -/
theorem mo_U_hasSum [CompleteSpace H] (Ω : H) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H)) (a P : Rg X) :
    HasSum (fun n : ℕ => (1 / (n ! : ℂ)) * mo_U Ω 1 ev (a ^ n * P))
      (mo_U Ω (NormedSpace.exp (ev a)) ev P) := by
  have h1 := NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) (ev a)
  have h2 := h1.mapL ((innerSL ℂ Ω).comp (ContinuousLinearMap.apply ℂ H (ev P Ω)))
  simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.apply_apply, innerSL_apply_apply,
    smul_apply, inner_smul_right] at h2
  simp only [mo_U_apply, map_mul, map_pow, one_apply_eq_self, mul_apply_eq_comp, one_div]
  exact h2

/-- Shift of the exponential series. -/
theorem mo_shift (f : ℕ → ℂ) (S : ℂ) (h : HasSum (fun n : ℕ => (1 / (n ! : ℂ)) * f n) S) :
    HasSum (fun n : ℕ => (1 / (n ! : ℂ)) * (n * f (n - 1))) S := by
  rw [← hasSum_nat_add_iff' 1]
  simp only [Finset.range_one, Finset.sum_singleton, Nat.cast_zero, zero_mul, mul_zero, sub_zero,
    Nat.add_sub_cancel]
  convert h using 2 with n
  rw [Nat.factorial_succ]
  have h1 : (n ! : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have h2 : ((n + 1 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast n.succ_ne_zero
  push_cast at h2 ⊢
  field_simp

theorem mo_pderiv_act (s : X → ℂ) (ℓ : ℕ) (x' y' : X) :
    MvPolynomial.pderiv (ℓ, x', y') (mo_act s) = if x' = y' then
      (if ℓ = 1 then MvPolynomial.C (s x') * MvPolynomial.X (0, x', x')
        else if ℓ = 0 then MvPolynomial.C (s x') * MvPolynomial.X (1, x', x') else 0) else 0 := by
  have h0 : ∀ z : X, MvPolynomial.pderiv (ℓ, x', y')
      (MvPolynomial.C (s z) * (MvPolynomial.X (0, z, z) * MvPolynomial.X (1, z, z)) : Rg X) =
      if z = x' then (if x' = y' then
        (if ℓ = 1 then MvPolynomial.C (s x') * MvPolynomial.X (0, x', x')
        else if ℓ = 0 then MvPolynomial.C (s x') * MvPolynomial.X (1, x', x') else 0) else 0)
      else 0 := by
    intro z
    rw [MvPolynomial.pderiv_C_mul, MvPolynomial.pderiv_mul, MvPolynomial.pderiv_X,
      MvPolynomial.pderiv_X, Pi.single_apply, Pi.single_apply]
    simp only [Prod.mk.injEq]
    by_cases h1 : z = x'
    · subst h1
      by_cases h2 : z = y'
      · subst h2
        by_cases h3 : ℓ = 1
        · subst h3; simp
        · by_cases h4 : ℓ = 0
          · subst h4; simp
          · simp [h3, h4, Ne.symm h3, Ne.symm h4]
      · simp [h2]
    · simp [h1]
  rw [mo_act, map_sum]
  simp only [h0, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

/-- The Schwinger-Dyson equations of the interacting functional. -/
theorem mo_Field.wickU [CompleteSpace H] (h : mo_Field C N Ω p q)
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (s : X → ℂ) :
    WickU C s N (mo_U Ω (NormedSpace.exp (ev (mo_act s))) ev) := by
  set a : Rg X := mo_act s with ha
  set U := mo_U Ω (NormedSpace.exp (ev a)) ev with hU
  set E := mo_U Ω 1 ev with hE
  have hS : ∀ R : Rg X, HasSum (fun n : ℕ => (1 / (n ! : ℂ)) * E (a ^ n * R)) (U R) :=
    fun R => mo_U_hasSum Ω ev a R
  refine ⟨fun ℓ hℓ x y P => ?_, fun ℓ _ z P => ?_⟩
  · set Z : Rg X := ∑ x' : X, ∑ y' : X, MvPolynomial.C (C x y') *
      (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') a * P) with hZ
    have h1 : ∀ n : ℕ, E (a ^ n * (MvPolynomial.X (ℓ, x, y) * P)) = C x y * E (a ^ n * P) -
        ∑ x' : X, ∑ y' : X, C x y' *
          E (a ^ n * (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P)) -
        n * E (a ^ (n - 1) * Z) := by
      intro n
      have h2 := h.wickE ev hev ℓ hℓ x y (a ^ n * P)
      rw [← hE] at h2
      rw [show a ^ n * (MvPolynomial.X (ℓ, x, y) * P) = MvPolynomial.X (ℓ, x, y) * (a ^ n * P) by
        ring, h2, sub_sub]
      congr 1
      have h3 : ∀ x' y' : X, C x y' * E (MvPolynomial.X (ℓ, x', y) *
          MvPolynomial.pderiv (ℓ, x', y') (a ^ n * P)) =
          C x y' * E (a ^ n * (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P)) +
          n * E (a ^ (n - 1) * (MvPolynomial.C (C x y') *
            (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') a * P))) := by
        intro x' y'
        have h4 : (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') (a ^ n * P) : Rg X) =
            a ^ n * (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P) +
            (n : ℂ) • (a ^ (n - 1) *
              (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') a * P)) := by
          rw [MvPolynomial.pderiv_mul, MvPolynomial.pderiv_pow, Algebra.smul_def, map_natCast]
          ring
        have h5 : (a ^ (n - 1) * (MvPolynomial.C (C x y') *
            (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') a * P)) : Rg X) =
            (C x y') • (a ^ (n - 1) *
              (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') a * P)) := by
          rw [← MvPolynomial.C_mul']
          ring
        rw [h4, h5, map_add, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
        ring
      rw [hZ]
      simp only [h3, Finset.mul_sum, map_sum, Finset.sum_add_distrib]
    have h6 : U (MvPolynomial.X (ℓ, x, y) * P) = C x y * U P -
        ∑ x' : X, ∑ y' : X, C x y' *
          U (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P) - U Z := by
      refine (hS _).unique ?_
      have h7 := (((hS P).mul_left (C x y)).sub (hasSum_sum (s := Finset.univ) fun x' _ =>
        hasSum_sum (s := Finset.univ) fun y' _ =>
          (hS (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P)).mul_left
            (C x y'))).sub (mo_shift _ _ (hS Z))
      refine h7.congr_fun fun n => ?_
      have h8 : ∑ x' : X, ∑ y' : X, C x y' * (1 / (n ! : ℂ) *
          E (a ^ n * (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P))) =
          1 / (n ! : ℂ) * ∑ x' : X, ∑ y' : X, C x y' *
          E (a ^ n * (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P)) := by
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => ?_
        ring
      rw [h1, h8]
      ring
    rw [h6]
    congr 1
    have h9 : Z = ∑ z : X, MvPolynomial.C (C x z) * (MvPolynomial.X (ℓ, z, y) *
        (if ℓ = 1 then MvPolynomial.C (s z) * MvPolynomial.X (0, z, z)
        else if ℓ = 0 then MvPolynomial.C (s z) * MvPolynomial.X (1, z, z) else 0) * P) := by
      rw [hZ]
      refine Finset.sum_congr rfl fun x' _ => ?_
      rw [Finset.sum_eq_single x']
      · rw [ha, mo_pderiv_act, ite_eq_left rfl]
      · intro y' _ hy
        rw [ha, mo_pderiv_act, ite_eq_right (Ne.symm hy)]
        simp
      · simp
    have h12 : ∀ (r : ℂ) (R : Rg X), r * U R = U (r • R) := fun r R => (map_smul U r R).symm
    rw [h9, map_sum]
    by_cases h10 : ℓ = 1
    · subst h10
      simp only [ite_true]
      refine Finset.sum_congr rfl fun z _ => ?_
      rw [h12]
      congr 1
      rw [← MvPolynomial.C_mul', map_mul]
      ring
    · by_cases h11 : ℓ = 0
      · subst h11
        simp only [zero_ne_one, ite_true, ite_false]
        refine Finset.sum_congr rfl fun z _ => ?_
        rw [h12]
        congr 1
        rw [← MvPolynomial.C_mul', map_mul]
        ring
      · simp [h10, h11]
  · rw [hU, mo_U_apply, map_mul, map_mul, hev,
      mo_sq_mul (h.pq ℓ ℓ z z) (h.qq ℓ ℓ z z)]
    simp

theorem mo_Field.wickU_one [CompleteSpace H] (h : mo_Field C N Ω p q)
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) :
    WickU C 0 N (mo_U Ω 1 ev) := by
  have h1 := h.wickU ev hev 0
  have h2 : mo_act (0 : X → ℂ) = 0 := by simp [mo_act]
  rwa [h2, map_zero, NormedSpace.exp_zero] at h1

end field

section setup

variable {M : Type} [Fintype M] {N : ℕ}

/-- Coefficients of the level `ℓ`, species `σ`. -/
def mo_coef (N : ℕ) (ℓ : ℕ) (σ : Bool) (w : M → ℂ) : Fin N × M × Bool → ℂ :=
  fun k => if (k.1 : ℕ) = ℓ ∧ k.2.2 = σ then ((√2 : ℝ) : ℂ) * w k.2.1 else 0

theorem mo_sum_lev {E : Type} [AddCommMonoid E] (g : Fin N × M × Bool → E) (ℓ : ℕ) (σ : Bool) :
    ∑ k : Fin N × M × Bool, (if (k.1 : ℕ) = ℓ ∧ k.2.2 = σ then g k else 0) =
      if h : ℓ < N then ∑ i, g (⟨ℓ, h⟩, i, σ) else 0 := by
  rw [Fintype.sum_prod_type]
  simp only [Fintype.sum_prod_type]
  by_cases h : ℓ < N
  · rw [dite_eq_left h, Finset.sum_eq_single ⟨ℓ, h⟩]
    · refine Finset.sum_congr rfl fun i _ => ?_
      cases σ <;> simp
    · intro b _ hb
      have : ¬ (b : ℕ) = ℓ := fun h1 => hb (Fin.ext h1)
      simp [this]
    · simp
  · rw [dite_eq_right h]
    refine Finset.sum_eq_zero fun b _ => ?_
    have : ¬ (b : ℕ) = ℓ := fun h1 => h (h1 ▸ b.2)
    simp [this]

theorem mo_coef_norm (ℓ : ℕ) (σ : Bool) (w : M → ℂ) :
    ∑ k, ‖mo_coef N ℓ σ w k‖ ^ 2 ≤ 2 * ∑ i, ‖w i‖ ^ 2 := by
  have h1 : ∀ k : Fin N × M × Bool, ‖mo_coef N ℓ σ w k‖ ^ 2 =
      if (k.1 : ℕ) = ℓ ∧ k.2.2 = σ then 2 * ‖w k.2.1‖ ^ 2 else 0 := by
    intro k
    rw [mo_coef]
    split_ifs
    · rw [norm_mul, mul_pow, Complex.norm_real, Real.norm_of_nonneg (Real.sqrt_nonneg _),
        Real.sq_sqrt (by norm_num)]
    · simp
  simp only [h1]
  rw [mo_sum_lev (fun k => 2 * ‖w k.2.1‖ ^ 2)]
  split_ifs
  · rw [Finset.mul_sum]
  · positivity

theorem mo_coef_sum {E : Type} [AddCommGroup E] [Module ℂ E] (ℓ : ℕ) (σ : Bool) (w : M → ℂ)
    (g : Fin N × M × Bool → E) :
    ∑ k, mo_coef N ℓ σ w k • g k =
      if h : ℓ < N then ∑ i, (((√2 : ℝ) : ℂ) * w i) • g (⟨ℓ, h⟩, i, σ) else 0 := by
  rw [← mo_sum_lev (fun k => (((√2 : ℝ) : ℂ) * w k.2.1) • g k)]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [mo_coef]
  split_ifs <;> simp

theorem mo_coef_op {X : Type} [Fintype X] (u : X → M → ℂ) (S : ℝ) (ε : X → ℝ) (hS : 0 ≤ S)
    (hu : ∀ f : M → ℂ, ∑ z, ε z * ‖∑ i, u z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2)
    (ℓ : ℕ) (σ : Bool) (f : Fin N × M × Bool → ℂ) :
    ∑ z, ε z * ‖∑ k, mo_coef N ℓ σ (u z) k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2 := by
  have h0 : 0 ≤ ∑ k, ‖f k‖ ^ 2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have h1 : ∀ z, ∑ k, mo_coef N ℓ σ (u z) k * f k =
      if h : ℓ < N then ∑ i, (((√2 : ℝ) : ℂ) * u z i) * f (⟨ℓ, h⟩, i, σ) else 0 := fun z => by
    have := mo_coef_sum (N := N) ℓ σ (u z) f
    simpa only [smul_eq_mul] using this
  simp only [h1]
  by_cases h : ℓ < N
  · simp only [h, dite_true]
    have h2 : ∀ z, ‖∑ i, (((√2 : ℝ) : ℂ) * u z i) * f (⟨ℓ, h⟩, i, σ)‖ ^ 2 =
        2 * ‖∑ i, u z i * f (⟨ℓ, h⟩, i, σ)‖ ^ 2 := by
      intro z
      simp only [mul_assoc]
      rw [← Finset.mul_sum, norm_mul, mul_pow, Complex.norm_real,
        Real.norm_of_nonneg (Real.sqrt_nonneg _), Real.sq_sqrt (by norm_num)]
    have h3 : ∑ i, ‖f (⟨ℓ, h⟩, i, σ)‖ ^ 2 ≤ ∑ k, ‖f k‖ ^ 2 := by
      have h4 := mo_sum_lev (fun k => ‖f k‖ ^ 2) ℓ σ
      rw [dite_eq_left h] at h4
      rw [← h4]
      refine Finset.sum_le_sum fun k _ => ?_
      split_ifs
      · exact le_rfl
      · positivity
    calc ∑ z, ε z * ‖∑ i, (((√2 : ℝ) : ℂ) * u z i) * f (⟨ℓ, h⟩, i, σ)‖ ^ 2
        = 2 * ∑ z, ε z * ‖∑ i, u z i * f (⟨ℓ, h⟩, i, σ)‖ ^ 2 := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun z _ => ?_
          rw [h2]; ring
      _ ≤ 2 * (S * ∑ i, ‖f (⟨ℓ, h⟩, i, σ)‖ ^ 2) :=
          mul_le_mul_of_nonneg_left (hu fun i => f (⟨ℓ, h⟩, i, σ)) (by norm_num)
      _ ≤ 2 * (S * ∑ k, ‖f k‖ ^ 2) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h3 hS) (by norm_num)
      _ = 2 * S * ∑ k, ‖f k‖ ^ 2 := by ring
  · simp only [h, dite_false, norm_zero]
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero,
      Finset.sum_const_zero]
    positivity

variable [DecidableEq M] {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [CompleteSpace H]

/-- The rotated family: `(a + b*) / √2` and `(a* - b) / √2`. -/
def mo_c (e : Fin N × M × Bool → H →L[ℂ] H) : Fin N × M × Bool → H →L[ℂ] H :=
  fun k => if k.2.2 then
      (((√2)⁻¹ : ℝ) : ℂ) • (star (e (k.1, k.2.1, false)) - e (k.1, k.2.1, true))
    else (((√2)⁻¹ : ℝ) : ℂ) • (e (k.1, k.2.1, false) + star (e (k.1, k.2.1, true)))

omit [Fintype M] [DecidableEq M] in
theorem mo_c_false (e : Fin N × M × Bool → H →L[ℂ] H) (ℓ : Fin N) (i : M) :
    mo_c e (ℓ, i, false) =
      (((√2)⁻¹ : ℝ) : ℂ) • (e (ℓ, i, false) + star (e (ℓ, i, true))) := by simp [mo_c]

omit [Fintype M] [DecidableEq M] in
theorem mo_c_true (e : Fin N × M × Bool → H →L[ℂ] H) (ℓ : Fin N) (i : M) :
    mo_c e (ℓ, i, true) =
      (((√2)⁻¹ : ℝ) : ℂ) • (star (e (ℓ, i, false)) - e (ℓ, i, true)) := by simp [mo_c]

theorem mo_sqrt_two : (((√2)⁻¹ : ℝ) : ℂ) * (((√2)⁻¹ : ℝ) : ℂ) * 2 = 1 := by
  have h : (√2)⁻¹ * (√2)⁻¹ * 2 = 1 := by
    rw [← mul_inv, Real.mul_self_sqrt (by norm_num)]; norm_num
  exact_mod_cast h

theorem mo_sqrt_two' : ((√2 : ℝ) : ℂ) * (((√2)⁻¹ : ℝ) : ℂ) = 1 := by
  have h : √2 * (√2)⁻¹ = 1 := mul_inv_cancel₀ (by positivity)
  exact_mod_cast h

omit [Fintype M] in
theorem mo_c_car (e : Fin N × M × Bool → H →L[ℂ] H) (he : IsCAR e) : IsCAR (mo_c e) := by
  have hA : ∀ k l, mo_ac (e k) (e l) = 0 := he.anti
  have hB : ∀ k l, mo_ac (e k) (star (e l)) = if k = l then 1 else 0 := he.car
  have hB' : ∀ k l, mo_ac (star (e k)) (e l) = if k = l then 1 else 0 := fun k l => by
    rw [mo_ac_comm, hB]
    simp only [eq_comm]
  have hA' : ∀ k l, mo_ac (star (e k)) (star (e l)) = 0 := fun k l => by
    rw [mo_ac_star, hA, star_zero]
  have hr : star (((√2)⁻¹ : ℝ) : ℂ) = (((√2)⁻¹ : ℝ) : ℂ) := Complex.conj_ofReal _
  have hone : ∀ T : H →L[ℂ] H, star (((√2)⁻¹ : ℝ) : ℂ) •
      ((((√2)⁻¹ : ℝ) : ℂ) • T + (((√2)⁻¹ : ℝ) : ℂ) • T) = T := fun T => by
    have h1 : ∀ r : ℂ, r • (r • T + r • T) = (r * r * 2) • T := fun r => by module
    rw [hr, h1, mo_sqrt_two, one_smul]
  constructor
  · rintro ⟨ℓ, i, σ⟩ ⟨ℓ', i', σ'⟩
    change mo_ac _ _ = 0
    cases σ <;> cases σ' <;>
      simp only [mo_c_false, mo_c_true, mo_ac_smul_left, mo_ac_smul_right, mo_ac_add_left,
        mo_ac_add_right, mo_ac_sub_left, mo_ac_sub_right, hA, hB, hA', hB'] <;> simp
  · rintro ⟨ℓ, i, σ⟩ ⟨ℓ', i', σ'⟩
    change mo_ac _ _ = _
    cases σ <;> cases σ' <;>
      simp only [mo_c_false, mo_c_true, star_smul, star_add, star_sub, star_star,
        mo_ac_smul_left, mo_ac_smul_right, mo_ac_add_left,
        mo_ac_add_right, mo_ac_sub_left, mo_ac_sub_right, hA, hB, hA', hB']
    · by_cases h : ℓ = ℓ' ∧ i = i'
      · simpa [h] using hone 1
      · simp [h]
    · simp
    · simp
    · by_cases h : ℓ = ℓ' ∧ i = i'
      · simpa [h] using hone 1
      · simp [h]

omit [DecidableEq M] in
theorem mo_fld_coef (e : Fin N × M × Bool → H →L[ℂ] H) (ℓ : ℕ) (σ : Bool) (w : M → ℂ) :
    fld (mo_c e) (mo_coef N ℓ σ w) = if h : ℓ < N then ∑ i, w i •
      (if σ then star (e (⟨ℓ, h⟩, i, false)) - e (⟨ℓ, h⟩, i, true)
        else e (⟨ℓ, h⟩, i, false) + star (e (⟨ℓ, h⟩, i, true))) else 0 := by
  rw [fld, mo_coef_sum]
  split_ifs with h h1
  · refine Finset.sum_congr rfl fun i _ => ?_
    subst h1
    rw [mo_c_true, smul_smul, mul_right_comm, mo_sqrt_two', one_mul]
  · refine Finset.sum_congr rfl fun i _ => ?_
    rw [Bool.eq_false_of_not_eq_true h1, mo_c_false, smul_smul, mul_right_comm, mo_sqrt_two',
      one_mul]
  · rfl

/-- The fields built from the rotated family satisfy all relations. -/
theorem mo_field {X : Type} (e : Fin N × M × Bool → H →L[ℂ] H) (he : IsCAR e) (Ω : H)
    (hΩ : ∀ k, e k Ω = 0) (u v : X → M → ℂ) :
    mo_Field (fun x y => ∑ i, u x i * v y i) N Ω
      (fun ℓ x => fld (mo_c e) (mo_coef N ℓ false (u x)))
      (fun ℓ x => fld (mo_c e) (mo_coef N ℓ true (v x))) := by
  have hc := mo_c_car e he
  have hac : ∀ f g : Fin N × M × Bool → ℂ, mo_ac (fld (mo_c e) f) (fld (mo_c e) g) = 0 := by
    intro f g
    have h1 : ∀ k l, mo_ac (mo_c e k) (mo_c e l) = 0 := hc.anti
    simp [mo_ac_fld_left, mo_ac_fld_right, h1]
  refine ⟨fun _ _ _ _ => hac _ _, fun _ _ _ _ => hac _ _, fun _ _ _ _ => hac _ _,
    fun ℓ hℓ x => ⟨∑ i, u x i • e (⟨ℓ, hℓ⟩, i, false), fun w => ?_, ?_, fun ℓ' x' => ?_,
      fun ℓ' y => ?_⟩⟩
  · have h1 : ∀ k, ⟪Ω, star (e k) w⟫ = 0 := fun k => by
      rw [ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_right, hΩ,
        inner_zero_left]
    rw [mo_fld_coef, dite_eq_left hℓ]
    simp [sum_apply, h1]
  · simp [sum_apply, hΩ]
  · rw [mo_fld_coef]
    split_ifs with h1 h2
    · simp at h2
    · have hA : ∀ k l, mo_ac (e k) (e l) = 0 := he.anti
      have hB : ∀ k l, mo_ac (e k) (star (e l)) = if k = l then 1 else 0 := he.car
      simp [mo_ac_sum_left, mo_ac_sum_right, mo_ac_smul_left, mo_ac_smul_right, mo_ac_add_right,
        hA, hB]
    · simp [mo_ac]
  · rw [mo_fld_coef]
    have hA : ∀ k l, mo_ac (e k) (e l) = 0 := he.anti
    have hB : ∀ k l, mo_ac (e k) (star (e l)) = if k = l then 1 else 0 := he.car
    by_cases h1 : ℓ' < N
    · rw [dite_eq_left h1]
      simp only [ite_true, mo_ac_sum_left, mo_ac_sum_right, mo_ac_smul_left, mo_ac_smul_right,
        mo_ac_sub_right, hA, hB]
      by_cases h2 : ℓ' = ℓ
      · subst h2
        simp only [Prod.mk.injEq, true_and, and_true, smul_ite, smul_zero,
          Finset.sum_ite_eq', Finset.mem_univ, ite_true, smul_smul, Finset.sum_smul,
          Finset.sum_const_zero, sub_zero]
        exact Finset.sum_congr rfl fun i _ => by rw [mul_comm]
      · simp [h2, Ne.symm h2]
    · have h2 : ¬ ℓ' = ℓ := fun h3 => h1 (h3 ▸ hℓ)
      rw [dite_eq_right h1, ite_eq_right h2]
      simp [mo_ac]

/-- Fock space, a family of canonical operators, and the fields of all levels. -/
theorem mo_setup {X M : Type} [Fintype X] [Fintype M] [DecidableEq M] (u v : X → M → ℂ) (N : ℕ) :
    ∃ (κ : Type) (_ : Fintype κ) (_ : DecidableEq κ) (H : Type) (_ : NormedAddCommGroup H)
      (_ : InnerProductSpace ℂ H) (_ : CompleteSpace H) (c : κ → H →L[ℂ] H) (Ω : H)
      (U V : ℕ → X → κ → ℂ),
      IsCAR c ∧ ‖Ω‖ = 1 ∧
      (∀ ℓ x, ∑ k, ‖U ℓ x k‖ ^ 2 ≤ 2 * ∑ i, ‖u x i‖ ^ 2) ∧
      (∀ ℓ x, ∑ k, ‖V ℓ x k‖ ^ 2 ≤ 2 * ∑ i, ‖v x i‖ ^ 2) ∧
      (∀ (S : ℝ) (ε : X → ℝ), 0 ≤ S →
        (∀ f : M → ℂ, ∑ z, ε z * ‖∑ i, u z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2) →
        ∀ ℓ (f : κ → ℂ), ∑ z, ε z * ‖∑ k, U ℓ z k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2) ∧
      (∀ (S : ℝ) (ε : X → ℝ), 0 ≤ S →
        (∀ f : M → ℂ, ∑ z, ε z * ‖∑ i, v z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2) →
        ∀ ℓ (f : κ → ℂ), ∑ z, ε z * ‖∑ k, V ℓ z k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2) ∧
      mo_Field (fun x y => ∑ i, u x i * v y i) N Ω (fun ℓ x => fld c (U ℓ x))
        (fun ℓ x => fld c (V ℓ x)) := by
  obtain ⟨H, i1, i2, i3, e, Ω, he, hΩ, hΩ'⟩ := exists_fock (Fin N × M × Bool)
  exact ⟨Fin N × M × Bool, inferInstance, inferInstance, H, i1, i2, i3, mo_c e, Ω,
    fun ℓ x => mo_coef N ℓ false (u x), fun ℓ x => mo_coef N ℓ true (v x),
    mo_c_car e he, hΩ, fun ℓ x => mo_coef_norm ℓ false (u x), fun ℓ x => mo_coef_norm ℓ true (v x),
    fun S ε hS hu ℓ f => mo_coef_op u S ε hS hu ℓ false f,
    fun S ε hS hu ℓ f => mo_coef_op v S ε hS hu ℓ true f, mo_field e he Ω hΩ' u v⟩

end setup

end

end FLP

/-! ### Part Balg -/

/-!
# Commutative algebra of the heat-bath representation

The functional `U` satisfies the Schwinger-Dyson equations `WickU`. All statements below follow
from one uniqueness principle (`ba_uniq`): a linear functional which vanishes on the polynomials
without the variables of a set `A` and satisfies a homogeneous integration by parts recursion in the
variables from `A` vanishes.

* `alg_fact`, `alg_supp`: factorization on the fresh levels, and the support of the chain.
* `ba_HB`: one heat-bath step, `U P = U (ba_th C s p f P)`.
* `alg_rep`: the iteration of the heat-bath step.
* `alg_det`: the determinant formula for the Gaussian functional.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace

noncomputable section

/-! ### General lemmas on polynomials supported on a set of variables -/

/-- Derivatives with respect to variables outside the support vanish. -/
theorem ba_pderiv_supp {σ : Type} {B : Set σ} {Q : MvPolynomial σ ℂ}
    (hQ : Q ∈ MvPolynomial.supported ℂ B) {i : σ} (hi : i ∉ B) :
    MvPolynomial.pderiv i Q = 0 :=
  MvPolynomial.pderiv_eq_zero_of_notMem_vars fun h => hi (MvPolynomial.mem_supported.1 hQ h)

/-- Two algebra maps which agree on the variables in `B` agree on `supported B`. -/
theorem ba_hom_congr {σ A : Type} [CommSemiring A] [Algebra ℂ A] {B : Set σ}
    (F G : MvPolynomial σ ℂ →ₐ[ℂ] A)
    (h : ∀ i ∈ B, F (MvPolynomial.X i) = G (MvPolynomial.X i)) {Q : MvPolynomial σ ℂ}
    (hQ : Q ∈ MvPolynomial.supported ℂ B) : F Q = G Q := by
  induction hQ using Algebra.adjoin_induction with
  | mem x hx =>
    obtain ⟨i, hi, rfl⟩ := hx
    exact h i hi
  | algebraMap r => simp
  | add x y _ _ hx hy => simp [hx, hy]
  | mul x y _ _ hx hy => simp [hx, hy]

/-- An algebra map which sends the variables in `B` to `supported B'` does the same for all
polynomials supported on `B`. -/
theorem ba_hom_supp {σ τ : Type} {B : Set σ} {B' : Set τ}
    (F : MvPolynomial σ ℂ →ₐ[ℂ] MvPolynomial τ ℂ)
    (h : ∀ i ∈ B, F (MvPolynomial.X i) ∈ MvPolynomial.supported ℂ B') {Q : MvPolynomial σ ℂ}
    (hQ : Q ∈ MvPolynomial.supported ℂ B) : F Q ∈ MvPolynomial.supported ℂ B' := by
  induction hQ using Algebra.adjoin_induction with
  | mem x hx =>
    obtain ⟨i, hi, rfl⟩ := hx
    exact h i hi
  | algebraMap r => rw [AlgHom.commutes]; exact Subalgebra.algebraMap_mem _ r
  | add x y _ _ hx hy => rw [map_add]; exact Subalgebra.add_mem _ hx hy
  | mul x y _ _ hx hy => rw [map_mul]; exact Subalgebra.mul_mem _ hx hy

/-- The polynomials of degree at most `n` in the variables from `A`, with coefficients supported
on `B`. -/
def ba_W {σ : Type} (A B : Set σ) : ℕ → Submodule ℂ (MvPolynomial σ ℂ)
  | 0 => Subalgebra.toSubmodule (MvPolynomial.supported ℂ B)
  | n + 1 => ba_W A B n ⊔
      Submodule.span ℂ {P | ∃ i ∈ A, ∃ P' ∈ ba_W A B n, P = MvPolynomial.X i * P'}

theorem ba_W_succ {σ : Type} {A B : Set σ} {n : ℕ} {P : MvPolynomial σ ℂ}
    (hP : P ∈ ba_W A B n) : P ∈ ba_W A B (n + 1) :=
  Submodule.mem_sup_left hP

theorem ba_W_X {σ : Type} {A B : Set σ} {n : ℕ} {P : MvPolynomial σ ℂ} {i : σ} (hi : i ∈ A)
    (hP : P ∈ ba_W A B n) : MvPolynomial.X i * P ∈ ba_W A B (n + 1) :=
  Submodule.mem_sup_right (Submodule.subset_span ⟨i, hi, P, hP, rfl⟩)

theorem ba_W_mono {σ : Type} {A B : Set σ} {n m : ℕ} (h : n ≤ m) {P : MvPolynomial σ ℂ}
    (hP : P ∈ ba_W A B n) : P ∈ ba_W A B m := by
  induction h with
  | refl => exact hP
  | step _ ih => exact ba_W_succ ih

/-- Induction principle for `ba_W`: to show that a submodule contains `ba_W (n + 1)`. -/
theorem ba_W_succ_le {σ : Type} {A B : Set σ} {n : ℕ} {V : Submodule ℂ (MvPolynomial σ ℂ)}
    (h0 : ∀ P ∈ ba_W A B n, P ∈ V)
    (h1 : ∀ i ∈ A, ∀ P ∈ ba_W A B n, MvPolynomial.X i * P ∈ V) {P : MvPolynomial σ ℂ}
    (hP : P ∈ ba_W A B (n + 1)) : P ∈ V := by
  have hle : ba_W A B (n + 1) ≤ V := by
    refine sup_le h0 (Submodule.span_le.2 ?_)
    rintro _ ⟨i, hi, P', hP', rfl⟩
    exact h1 i hi P' hP'
  exact hle hP

theorem ba_W_mul {σ : Type} {A B : Set σ} {Q : MvPolynomial σ ℂ}
    (hQ : Q ∈ MvPolynomial.supported ℂ B) (n : ℕ) :
    ∀ P ∈ ba_W A B n, Q * P ∈ ba_W A B n := by
  induction n with
  | zero =>
    intro P hP
    exact Subalgebra.mul_mem _ hQ hP
  | succ n ih =>
    intro P hP
    refine ba_W_succ_le (V := (ba_W A B (n + 1)).comap (LinearMap.mulLeft ℂ Q)) ?_ ?_ hP
    · intro P hP
      exact ba_W_succ (ih P hP)
    · intro i hi P hP
      have : Q * (MvPolynomial.X i * P) = MvPolynomial.X i * (Q * P) := by ring
      change Q * (MvPolynomial.X i * P) ∈ ba_W A B (n + 1)
      rw [this]
      exact ba_W_X hi (ih P hP)

theorem ba_W_supp {σ : Type} {A B : Set σ} (n : ℕ) :
    ∀ P ∈ ba_W A B n, P ∈ MvPolynomial.supported ℂ (A ∪ B) := by
  induction n with
  | zero =>
    intro P hP
    exact MvPolynomial.supported_mono Set.subset_union_right hP
  | succ n ih =>
    intro P hP
    refine ba_W_succ_le
      (V := Subalgebra.toSubmodule (MvPolynomial.supported ℂ (A ∪ B))) ih ?_ hP
    intro i hi P hP
    exact Subalgebra.mul_mem _ (MvPolynomial.X_mem_supported.2 (Or.inl hi)) (ih P hP)

theorem ba_W_pderiv {σ : Type} {A B : Set σ} (hAB : Disjoint A B) {i j : σ} (hi : i ∈ A)
    (hj : j ∈ A) (n : ℕ) :
    ∀ P ∈ ba_W A B n, MvPolynomial.X i * MvPolynomial.pderiv j P ∈ ba_W A B n := by
  classical
  induction n with
  | zero =>
    intro P hP
    rw [ba_pderiv_supp hP (Set.disjoint_left.1 hAB hj), mul_zero]
    exact Submodule.zero_mem _
  | succ n ih =>
    intro P hP
    refine ba_W_succ_le (V := (ba_W A B (n + 1)).comap
      ((LinearMap.mulLeft ℂ (MvPolynomial.X i)).comp
        (MvPolynomial.pderiv j).toLinearMap)) ?_ ?_ hP
    · intro P hP
      exact ba_W_succ (ih P hP)
    · intro k hk P hP
      change MvPolynomial.X i * MvPolynomial.pderiv j (MvPolynomial.X k * P) ∈ ba_W A B (n + 1)
      rw [MvPolynomial.pderiv_mul]
      by_cases hkj : k = j
      · subst hkj
        rw [MvPolynomial.pderiv_X_self, one_mul, mul_add]
        refine Submodule.add_mem _ (ba_W_X hi hP) ?_
        have : MvPolynomial.X i * (MvPolynomial.X k * MvPolynomial.pderiv k P) =
          MvPolynomial.X k * (MvPolynomial.X i * MvPolynomial.pderiv k P) := by ring
        rw [this]
        exact ba_W_X hk (ih P hP)
      · rw [MvPolynomial.pderiv_X_of_ne hkj, zero_mul, zero_add]
        have : MvPolynomial.X i * (MvPolynomial.X k * MvPolynomial.pderiv j P) =
          MvPolynomial.X k * (MvPolynomial.X i * MvPolynomial.pderiv j P) := by ring
        rw [this]
        exact ba_W_X hk (ih P hP)

/-- Every polynomial supported on `A ∪ B` lies in some `ba_W A B n`. -/
theorem ba_W_exhaust {σ : Type} {A B : Set σ} {P : MvPolynomial σ ℂ}
    (hP : P ∈ MvPolynomial.supported ℂ (A ∪ B)) : ∃ n, P ∈ ba_W A B n := by
  have key : ∀ P : MvPolynomial σ ℂ, P ∈ MvPolynomial.supported ℂ (A ∪ B) →
      ∀ n, ∀ R ∈ ba_W A B n, ∃ m, P * R ∈ ba_W A B m := by
    intro P hP
    induction hP using Algebra.adjoin_induction with
    | mem x hx =>
      obtain ⟨i, hi, rfl⟩ := hx
      intro n R hR
      rcases hi with hi | hi
      · exact ⟨n + 1, ba_W_X hi hR⟩
      · exact ⟨n, ba_W_mul (MvPolynomial.X_mem_supported.2 hi) n R hR⟩
    | algebraMap r =>
      intro n R hR
      exact ⟨n, ba_W_mul (Subalgebra.algebraMap_mem _ r) n R hR⟩
    | add x y _ _ hx hy =>
      intro n R hR
      obtain ⟨m, hm⟩ := hx n R hR
      obtain ⟨k, hk⟩ := hy n R hR
      refine ⟨max m k, ?_⟩
      rw [add_mul]
      exact Submodule.add_mem _ (ba_W_mono (le_max_left _ _) hm) (ba_W_mono (le_max_right _ _) hk)
    | mul x y _ _ hx hy =>
      intro n R hR
      obtain ⟨m, hm⟩ := hy n R hR
      obtain ⟨k, hk⟩ := hx m _ hm
      exact ⟨k, by rw [mul_assoc]; exact hk⟩
  obtain ⟨m, hm⟩ := key P hP 0 1 (Subalgebra.one_mem _)
  exact ⟨m, by simpa using hm⟩

/-- Uniqueness of the solution of a triangular recursion: a functional which vanishes on
`supported B` and satisfies a homogeneous integration by parts recursion in the variables from
`A` vanishes on `supported (A ∪ B)`. -/
theorem ba_uniq {σ : Type} {A B : Set σ} (hAB : Disjoint A B) (D : MvPolynomial σ ℂ →ₗ[ℂ] ℂ)
    (h0 : ∀ Q ∈ MvPolynomial.supported ℂ B, D Q = 0)
    (h1 : ∀ i ∈ A, ∀ P ∈ MvPolynomial.supported ℂ (A ∪ B),
      (∀ Q ∈ MvPolynomial.supported ℂ B, D (Q * P) = 0) →
      (∀ Q ∈ MvPolynomial.supported ℂ B, ∀ j ∈ A, ∀ k ∈ A,
        D (Q * (MvPolynomial.X j * MvPolynomial.pderiv k P)) = 0) →
      D (MvPolynomial.X i * P) = 0) {P : MvPolynomial σ ℂ}
    (hP : P ∈ MvPolynomial.supported ℂ (A ∪ B)) : D P = 0 := by
  have key : ∀ n, ∀ P ∈ ba_W A B n, D P = 0 := by
    intro n
    induction n with
    | zero => exact fun P hP => h0 P hP
    | succ n ih =>
      intro P hP
      refine ba_W_succ_le (V := LinearMap.ker D) ih ?_ hP
      intro i hi P hP
      refine h1 i hi P (ba_W_supp n P hP) ?_ ?_
      · intro Q hQ
        exact ih _ (ba_W_mul hQ n P hP)
      · intro Q hQ j hj k hk
        exact ih _ (ba_W_mul hQ n _ (ba_W_pderiv hAB hj hk n P hP))
  obtain ⟨n, hn⟩ := ba_W_exhaust hP
  exact key n P hn

variable {X : Type} [Fintype X] [DecidableEq X]

/-! ### Factorization and support -/

/-- Factorization on polynomials in the fresh variables. -/
theorem alg_fact (C : X → X → ℂ) (s : X → ℂ) (N : ℕ) (U E : Rg X →ₗ[ℂ] ℂ)
    (hU : WickU C s N U) (hE : WickU C 0 N E) (hE1 : E 1 = 1) (P : Rg X)
    (hP : P ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | 2 ≤ i.1 ∧ i.1 < N}) :
    U P = U 1 * E P := by
  have key : (U - U 1 • E) P = 0 := by
    refine ba_uniq (A := {i : ℕ × X × X | 2 ≤ i.1 ∧ i.1 < N}) (B := ∅) (Set.disjoint_empty _)
      (U - U 1 • E) ?_ ?_ (by rwa [Set.union_empty])
    · intro Q hQ
      rw [MvPolynomial.supported_empty] at hQ
      obtain ⟨r, rfl⟩ := Algebra.mem_bot.1 hQ
      rw [Algebra.algebraMap_eq_smul_one]
      simp [hE1]
    · rintro ⟨ℓ, x, y⟩ ⟨h2, hN⟩ P _ hD hD'
      have e1 := hU.wick ℓ hN x y P
      have e2 := hE.wick ℓ hN x y P
      have n1 : ℓ ≠ 1 := by simp only at h2; omega
      have n0 : ℓ ≠ 0 := by simp only at h2; omega
      rw [ite_eq_right n1, ite_eq_right n0, sub_zero] at e1 e2
      have d0 := hD 1 (Subalgebra.one_mem _)
      have d1 : ∀ x' y', (U - U 1 • E)
          (MvPolynomial.X (ℓ, x', y) * MvPolynomial.pderiv (ℓ, x', y') P) = 0 := by
        intro x' y'
        have := hD' 1 (Subalgebra.one_mem _) (ℓ, x', y) ⟨h2, hN⟩ (ℓ, x', y') ⟨h2, hN⟩
        rwa [one_mul] at this
      simp only [one_mul, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul, sub_eq_zero]
        at d0 d1 ⊢
      rw [e1, e2, d0]
      simp only [d1]
      rw [mul_sub, Finset.mul_sum]
      congr 1
      · ring
      · refine Finset.sum_congr rfl fun x' _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun y' _ => ?_
        ring
  rw [LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul, sub_eq_zero] at key
  exact key

/-- The entries of a power of a matrix with entries in a subalgebra are in the subalgebra. -/
theorem ba_pow_mem {R : Type} [CommRing R] [Algebra ℂ R] (S : Subalgebra ℂ R) (M : Matrix X X R)
    (hM : ∀ x y, M x y ∈ S) (n : ℕ) : ∀ x y, (M ^ n) x y ∈ S := by
  induction n with
  | zero =>
    intro x y
    rw [pow_zero, Matrix.one_apply]
    split_ifs
    · exact Subalgebra.one_mem _
    · exact Subalgebra.zero_mem _
  | succ n ih =>
    intro x y
    rw [pow_succ, Matrix.mul_apply]
    exact Subalgebra.sum_mem _ fun z _ => Subalgebra.mul_mem _ (ih x z) (hM z y)

/-- The entries of `Rv C s n` are polynomials in the `n z`. -/
theorem ba_Rv_mem (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) (S : Subalgebra ℂ (Rg X))
    (hn : ∀ z, n z ∈ S) (x y : X) : Rv C s n x y ∈ S := by
  unfold Rv
  rw [Matrix.sum_apply]
  refine Subalgebra.sum_mem _ fun i _ => ba_pow_mem S _ ?_ i x y
  intro x y
  rw [Matrix.neg_apply, Matrix.of_apply]
  exact Subalgebra.neg_mem _ (Subalgebra.mul_mem _ (Subalgebra.algebraMap_mem S _) (hn y))

/-- The chain without base only contains fresh variables. -/
theorem alg_supp (C : X → X → ℂ) (s : X → ℂ) (N j : ℕ) (hj : j + 2 ≤ N) (x y : X) :
    chainP C s 0 j x y ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | 2 ≤ i.1 ∧ i.1 < N} := by
  induction j generalizing x y with
  | zero => exact Subalgebra.zero_mem _
  | succ j ih =>
    rw [chainP, Matrix.mul_apply]
    refine Subalgebra.sum_mem _ fun z _ => Subalgebra.mul_mem _ ?_ ?_
    · exact ba_Rv_mem C s _ _ (fun z => ih (by omega) z z) x z
    · exact MvPolynomial.X_mem_supported.2 ⟨by simp, by simp only; omega⟩

/-! ### Nilpotency and the matrix `Rv` -/

/-- If the squares of the `n z` lie in an ideal, then the powers beyond `card X` of a matrix
`c x z * n z` have entries in this ideal. -/
theorem ba_nil_pow {R : Type} [CommRing R] (I : Ideal R) (n : X → R) (hn : ∀ z, n z * n z ∈ I)
    (c M : Matrix X X R) (hM : ∀ x z, M x z = c x z * n z) (x y : X) :
    (M ^ (Fintype.card X + 1)) x y ∈ I := by
  have key : ∀ k, ∀ x y, (M ^ k) x y ∈
      I ⊔ Ideal.span {r | ∃ S : Finset X, S.card = k ∧ r = ∏ z ∈ S, n z} := by
    intro k
    induction k with
    | zero =>
      intro x y
      have h1 : (1 : R) ∈ I ⊔ Ideal.span {r | ∃ S : Finset X, S.card = 0 ∧ r = ∏ z ∈ S, n z} :=
        Submodule.mem_sup_right (Ideal.subset_span ⟨∅, by simp, by simp⟩)
      rw [(Ideal.eq_top_iff_one _).2 h1]
      exact Submodule.mem_top
    | succ k ih =>
      intro x y
      have hle : I ⊔ Ideal.span {r | ∃ S : Finset X, S.card = k ∧ r = ∏ z ∈ S, n z} ≤
          Submodule.comap (LinearMap.mulRight R (n y))
            (I ⊔ Ideal.span {r | ∃ S : Finset X, S.card = k + 1 ∧ r = ∏ z ∈ S, n z}) := by
        refine sup_le ?_ (Submodule.span_le.2 ?_)
        · intro r hr
          exact Submodule.mem_sup_left (Ideal.mul_mem_right _ _ hr)
        · rintro _ ⟨S, hS, rfl⟩
          change (∏ z ∈ S, n z) * n y ∈
            (I ⊔ Ideal.span {r | ∃ S : Finset X, S.card = k + 1 ∧ r = ∏ z ∈ S, n z})
          by_cases hy : y ∈ S
          · refine Submodule.mem_sup_left ?_
            rw [← Finset.mul_prod_erase S n hy]
            have : n y * (∏ z ∈ S.erase y, n z) * n y =
              (∏ z ∈ S.erase y, n z) * (n y * n y) := by ring
            rw [this]
            exact Ideal.mul_mem_left _ _ (hn y)
          · refine Submodule.mem_sup_right (Ideal.subset_span ⟨insert y S, ?_, ?_⟩)
            · rw [Finset.card_insert_of_notMem hy, hS]
            · rw [Finset.prod_insert hy, mul_comm]
      rw [pow_succ, Matrix.mul_apply]
      refine Ideal.sum_mem _ fun z _ => ?_
      rw [hM]
      have : (M ^ k) x z * (c z y * n y) = c z y * ((M ^ k) x z * n y) := by ring
      rw [this]
      exact Ideal.mul_mem_left _ _ (hle (ih x z))
  have h := key (Fintype.card X + 1) x y
  have hempty : {r : R | ∃ S : Finset X, S.card = Fintype.card X + 1 ∧ r = ∏ z ∈ S, n z} = ∅ := by
    refine Set.eq_empty_of_forall_notMem ?_
    rintro r ⟨S, hS, -⟩
    have := Finset.card_le_univ S
    omega
  rwa [hempty, Ideal.span_empty, sup_bot_eq] at h

/-- The largest ideal on which the functional `U` vanishes. -/
def ba_ker (U : Rg X →ₗ[ℂ] ℂ) : Ideal (Rg X) where
  carrier := {P | ∀ Q, U (P * Q) = 0}
  zero_mem' := by intro Q; rw [zero_mul, map_zero]
  add_mem' := by
    intro P P' h h' Q
    rw [add_mul, map_add, h Q, h' Q, add_zero]
  smul_mem' := by
    intro R P h Q
    have : R • P * Q = P * (R * Q) := by rw [smul_eq_mul]; ring
    rw [this]
    exact h _

/-- The matrix `K x z = s z * C x z * n z`. -/
def ba_K (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) : Matrix X X (Rg X) :=
  Matrix.of fun x z => MvPolynomial.C (s z * C x z) * n z

omit [Fintype X] [DecidableEq X] in
theorem ba_K_apply (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) (x z : X) :
    ba_K C s n x z = MvPolynomial.C (s z * C x z) * n z := rfl

theorem ba_Rv_eq (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) :
    Rv C s n = ∑ i ∈ Finset.range (Fintype.card X + 1), (-(ba_K C s n)) ^ i := rfl

/-- `Rv` is a left inverse of `1 + K` up to a power of `K`. -/
theorem ba_Rv_mul (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) :
    Rv C s n * (1 + ba_K C s n) = 1 - (-(ba_K C s n)) ^ (Fintype.card X + 1) := by
  have h := geom_sum_mul_neg (-(ba_K C s n)) (Fintype.card X + 1)
  rw [sub_neg_eq_add] at h
  rw [ba_Rv_eq, h]

/-- The remainder in `ba_Rv_mul` is invisible for a functional which kills the squares. -/
theorem ba_Rv_mul_ker (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) (U : Rg X →ₗ[ℂ] ℂ)
    (hn : ∀ z, n z * n z ∈ ba_ker U) (x y : X) :
    ((-(ba_K C s n)) ^ (Fintype.card X + 1)) x y ∈ ba_ker U := by
  refine ba_nil_pow (ba_ker U) n hn (Matrix.of fun x z => -MvPolynomial.C (s z * C x z)) _ ?_ x y
  intro x z
  rw [Matrix.neg_apply, ba_K_apply, Matrix.of_apply, neg_mul]

/-! ### The heat-bath step -/

/-- The densities of the base species `1 - p`. -/
def ba_n (X : Type) (p : ℕ) : X → Rg X := fun z => MvPolynomial.X (1 - p, z, z)

omit [DecidableEq X] in
theorem ba_n_ker {C : X → X → ℂ} {s : X → ℂ} {N : ℕ} {U : Rg X →ₗ[ℂ] ℂ} (hU : WickU C s N U)
    (p : ℕ) (z : X) : ba_n X p z * ba_n X p z ∈ ba_ker U := by
  intro Q
  exact hU.nil (1 - p) (by omega) z Q

/-- The Schwinger-Dyson equation for a base species, in matrix form. -/
theorem ba_wick_base {C : X → X → ℂ} {s : X → ℂ} {N : ℕ} {U : Rg X →ₗ[ℂ] ℂ}
    (hU : WickU C s N U) (hN : 2 ≤ N) {p : ℕ} (hp : p < 2) (x y : X) (P : Rg X) :
    U (((1 + ba_K C s (ba_n X p)) * Bm X p) x y * P) = C x y * U P
      - ∑ x' : X, ∑ y' : X, C x y' *
        U (MvPolynomial.X (p, x', y) * MvPolynomial.pderiv (p, x', y') P) := by
  have h := hU.wick p (by omega) x y P
  have e : ((1 + ba_K C s (ba_n X p)) * Bm X p) x y * P =
      MvPolynomial.X (p, x, y) * P + ∑ z, (s z * C x z) •
        (MvPolynomial.X (p, z, y) * MvPolynomial.X (1 - p, z, z) * P) := by
    rw [add_mul, one_mul, Matrix.add_apply, add_mul, Matrix.mul_apply, Finset.sum_mul]
    congr 1
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [ba_K_apply, MvPolynomial.smul_eq_C_mul]
    change MvPolynomial.C (s z * C x z) * MvPolynomial.X (1 - p, z, z) *
      MvPolynomial.X (p, z, y) * P = _
    ring
  rw [e, map_add, map_sum, h]
  simp only [map_smul, smul_eq_mul]
  interval_cases p
  · simp
  · simp

omit [Fintype X] [DecidableEq X] in
theorem ba_n_mem (p : ℕ) (z : X) :
    ba_n X p z ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 = 1 - p} := by
  unfold ba_n
  exact MvPolynomial.X_mem_supported.2 rfl

theorem ba_Rn_mem (C : X → X → ℂ) (s : X → ℂ) (p : ℕ) (x z : X) :
    Rv C s (ba_n X p) x z ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 = 1 - p} :=
  ba_Rv_mem C s (ba_n X p) (MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 = 1 - p})
    (ba_n_mem p) x z

omit [Fintype X] [DecidableEq X] in
theorem ba_Bm_apply (ℓ : ℕ) (x y : X) : Bm X ℓ x y = MvPolynomial.X (ℓ, x, y) := rfl

/-- The variable `X (p, x, y)` in terms of the matrix `(1 + K) * Bm p`. -/
theorem ba_X_resolve (C : X → X → ℂ) (s : X → ℂ) (p : ℕ) (x y : X) (P : Rg X) :
    MvPolynomial.X (p, x, y) * P =
      ∑ z, ((1 + ba_K C s (ba_n X p)) * Bm X p) z y * (Rv C s (ba_n X p) x z * P) +
      ∑ z, ((-(ba_K C s (ba_n X p))) ^ (Fintype.card X + 1)) x z *
        (MvPolynomial.X (p, z, y) * P) := by
  have h1 : Bm X p = Rv C s (ba_n X p) * ((1 + ba_K C s (ba_n X p)) * Bm X p) +
      (-(ba_K C s (ba_n X p))) ^ (Fintype.card X + 1) * Bm X p := by
    rw [← mul_assoc, ba_Rv_mul, sub_mul, one_mul, sub_add_cancel]
  have h2 := congrFun (congrFun h1 x) y
  rw [Matrix.add_apply, Matrix.mul_apply, Matrix.mul_apply, ba_Bm_apply] at h2
  rw [h2, add_mul, Finset.sum_mul, Finset.sum_mul]
  refine congrArg₂ (· + ·) ?_ ?_
  · refine Finset.sum_congr rfl fun z _ => ?_
    ring
  · refine Finset.sum_congr rfl fun z _ => ?_
    rw [mul_assoc, ba_Bm_apply]

/-- `Rv C s (ba_n X p)` only contains the level `1 - p`, so it is a constant for the derivatives with
respect to the other levels. -/
theorem ba_pderiv_Rn (C : X → X → ℂ) (s : X → ℂ) {p ℓ : ℕ} (hp : ℓ ≠ 1 - p) (x z x' y' : X)
    (P : Rg X) : MvPolynomial.pderiv (ℓ, x', y') (Rv C s (ba_n X p) x z * P) =
      Rv C s (ba_n X p) x z * MvPolynomial.pderiv (ℓ, x', y') P := by
  rw [MvPolynomial.pderiv_mul, ba_pderiv_supp (ba_Rn_mem C s p x z) (i := (ℓ, x', y')) hp,
    zero_mul, zero_add]

/-- Resolving the Schwinger-Dyson equation for a base species with the matrix `Rv`. -/
theorem ba_step_U {C : X → X → ℂ} {s : X → ℂ} {N : ℕ} {U : Rg X →ₗ[ℂ] ℂ}
    (hU : WickU C s N U) (hN : 2 ≤ N) {p : ℕ} (hp : p < 2) (x y : X) (P : Rg X) :
    U (MvPolynomial.X (p, x, y) * P) = ∑ z, (C z y * U (Rv C s (ba_n X p) x z * P)
      - ∑ x' : X, ∑ y' : X, C z y' * U (Rv C s (ba_n X p) x z *
        (MvPolynomial.X (p, x', y) * MvPolynomial.pderiv (p, x', y') P))) := by
  have h0 : ∑ z, U (((-(ba_K C s (ba_n X p))) ^ (Fintype.card X + 1)) x z *
        (MvPolynomial.X (p, z, y) * P)) = 0 :=
    Finset.sum_eq_zero fun z _ => ba_Rv_mul_ker C s _ U (ba_n_ker hU p) x z _
  rw [ba_X_resolve C s p x y P, map_add, map_sum, map_sum, h0, add_zero]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [ba_wick_base hU hN hp]
  refine congrArg₂ (· - ·) rfl ?_
  refine Finset.sum_congr rfl fun x' _ => Finset.sum_congr rfl fun y' _ => ?_
  rw [ba_pderiv_Rn C s (by omega), mul_left_comm]

/-- The heat-bath substitution: level `p` is replaced by `Rv` times the fresh level `f`. -/
def ba_th (C : X → X → ℂ) (s : X → ℂ) (p f : ℕ) : Rg X →ₐ[ℂ] Rg X :=
  MvPolynomial.aeval fun i : ℕ × X × X =>
    if i.1 = p then (Rv C s (ba_n X p) * Bm X f) i.2.1 i.2.2
    else if i.1 = f then 0 else MvPolynomial.X i

theorem ba_th_p (C : X → X → ℂ) (s : X → ℂ) (p f : ℕ) (x y : X) :
    ba_th C s p f (MvPolynomial.X (p, x, y)) = (Rv C s (ba_n X p) * Bm X f) x y := by
  simp [ba_th]

theorem ba_th_f (C : X → X → ℂ) (s : X → ℂ) {p f : ℕ} (hpf : f ≠ p) (x y : X) :
    ba_th C s p f (MvPolynomial.X (f, x, y)) = 0 := by
  simp [ba_th, hpf]

theorem ba_th_other (C : X → X → ℂ) (s : X → ℂ) {p f : ℕ} {i : ℕ × X × X} (hp : i.1 ≠ p)
    (hf : i.1 ≠ f) : ba_th C s p f (MvPolynomial.X i) = MvPolynomial.X i := by
  simp [ba_th, hp, hf]

theorem ba_th_supp (C : X → X → ℂ) (s : X → ℂ) {p f : ℕ} {Q : Rg X}
    (hQ : Q ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 ≠ p ∧ i.1 ≠ f}) :
    ba_th C s p f Q = Q :=
  ba_hom_congr (ba_th C s p f) (AlgHom.id ℂ _) (fun _ hi => ba_th_other C s hi.1 hi.2) hQ

/-- The derivative of the heat-bath substitution on a variable. -/
theorem ba_chain_X (C : X → X → ℂ) (s : X → ℂ) {p f : ℕ} (hf : 2 ≤ f) (hp : p < 2) (x' y' : X)
    (i : ℕ × X × X) :
    MvPolynomial.pderiv (f, x', y') (ba_th C s p f (MvPolynomial.X i)) =
      ∑ a : X, Rv C s (ba_n X p) a x' *
        ba_th C s p f (MvPolynomial.pderiv (p, a, y') (MvPolynomial.X i)) := by
  obtain ⟨ℓ, x, y⟩ := i
  by_cases h1 : ℓ = p
  · subst h1
    rw [ba_th_p, Matrix.mul_apply, map_sum]
    have e1 : ∀ z, MvPolynomial.pderiv (f, x', y') (Rv C s (ba_n X ℓ) x z * Bm X f z y) =
        if z = x' ∧ y = y' then Rv C s (ba_n X ℓ) x z else 0 := by
      intro z
      rw [ba_pderiv_Rn C s (by omega), ba_Bm_apply, MvPolynomial.pderiv_X, Pi.single_apply]
      simp only [Prod.mk.injEq, true_and, mul_ite, mul_one, mul_zero]
    have e2 : ∀ a, Rv C s (ba_n X ℓ) a x' *
        ba_th C s ℓ f (MvPolynomial.pderiv (ℓ, a, y') (MvPolynomial.X (ℓ, x, y))) =
        if x = a ∧ y = y' then Rv C s (ba_n X ℓ) a x' else 0 := by
      intro a
      rw [MvPolynomial.pderiv_X, Pi.single_apply]
      simp only [Prod.mk.injEq, true_and]
      split_ifs
      · rw [map_one, mul_one]
      · rw [map_zero, mul_zero]
    simp only [e1, e2]
    by_cases hy : y = y'
    · simp [hy]
    · simp [hy]
  · have e2 : ∀ a, MvPolynomial.pderiv (p, a, y') (MvPolynomial.X (ℓ, x, y) : Rg X) = 0 := by
      intro a
      refine MvPolynomial.pderiv_X_of_ne ?_
      simp [h1]
    simp only [e2, map_zero, mul_zero, Finset.sum_const_zero]
    by_cases h2 : ℓ = f
    · subst h2
      rw [ba_th_f C s h1, map_zero]
    · rw [ba_th_other C s h1 h2]
      refine MvPolynomial.pderiv_X_of_ne ?_
      simp [h2]

/-- The chain rule for the heat-bath substitution. -/
theorem ba_chain (C : X → X → ℂ) (s : X → ℂ) {p f : ℕ} (hf : 2 ≤ f) (hp : p < 2) (x' y' : X)
    (P : Rg X) :
    MvPolynomial.pderiv (f, x', y') (ba_th C s p f P) =
      ∑ a : X, Rv C s (ba_n X p) a x' * ba_th C s p f (MvPolynomial.pderiv (p, a, y') P) := by
  induction P using MvPolynomial.induction_on with
  | C r =>
    have : ba_th C s p f (MvPolynomial.C r) = MvPolynomial.C r := (ba_th C s p f).commutes r
    simp [this]
  | add P Q hP hQ =>
    simp only [map_add, hP, hQ, mul_add, Finset.sum_add_distrib]
  | mul_X P i hP =>
    rw [map_mul, MvPolynomial.pderiv_mul, hP, ba_chain_X C s hf hp, Finset.sum_mul,
      Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [MvPolynomial.pderiv_mul, map_add, map_mul, map_mul]
    ring

/-- The recursion satisfied by `U` composed with the heat-bath substitution. -/
theorem ba_step_th {C : X → X → ℂ} {s : X → ℂ} {N : ℕ} {U : Rg X →ₗ[ℂ] ℂ}
    (hU : WickU C s N U) {p f : ℕ} (hp : p < 2) (hf : 2 ≤ f) (hfN : f < N) (x y : X) (P : Rg X) :
    U (ba_th C s p f (MvPolynomial.X (p, x, y) * P)) =
      ∑ z, (C z y * U (ba_th C s p f (Rv C s (ba_n X p) x z * P))
        - ∑ x' : X, ∑ y' : X, C z y' * U (ba_th C s p f (Rv C s (ba_n X p) x z *
          (MvPolynomial.X (p, x', y) * MvPolynomial.pderiv (p, x', y') P)))) := by
  have hR : ∀ z, ba_th C s p f (Rv C s (ba_n X p) x z) = Rv C s (ba_n X p) x z := fun z =>
    ba_th_supp C s (MvPolynomial.supported_mono
      (fun i hi => by simp only [Set.mem_ofPred_eq] at hi ⊢; omega) (ba_Rn_mem C s p x z))
  have e : ba_th C s p f (MvPolynomial.X (p, x, y) * P) =
      ∑ z, MvPolynomial.X (f, z, y) * (Rv C s (ba_n X p) x z * ba_th C s p f P) := by
    rw [map_mul, ba_th_p, Matrix.mul_apply, Finset.sum_mul]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [ba_Bm_apply]
    ring
  rw [e, map_sum]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [hU.wick f hfN, ite_eq_right (by omega), ite_eq_right (by omega), sub_zero,
    map_mul (ba_th C s p f) (Rv C s (ba_n X p) x z) P, hR]
  refine congrArg₂ (· - ·) rfl ?_
  refine Finset.sum_comm.trans (Eq.trans ?_ Finset.sum_comm)
  refine Finset.sum_congr rfl fun y' _ => ?_
  rw [← Finset.mul_sum, ← Finset.mul_sum, ← map_sum, ← map_sum]
  refine congrArg (fun t => C z y' * U t) ?_
  have e3 : ∀ x' : X, MvPolynomial.X (f, x', y) * MvPolynomial.pderiv (f, x', y')
      (Rv C s (ba_n X p) x z * ba_th C s p f P) =
      ∑ a : X, Rv C s (ba_n X p) x z * ((Rv C s (ba_n X p) a x' * MvPolynomial.X (f, x', y)) *
        ba_th C s p f (MvPolynomial.pderiv (p, a, y') P)) := by
    intro x'
    rw [ba_pderiv_Rn C s (by omega), ba_chain C s hf hp, Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    ring
  simp only [e3]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [map_mul, map_mul, hR, ba_th_p, Matrix.mul_apply, Finset.sum_mul, Finset.mul_sum]
  rfl

/-- The heat-bath step. -/
theorem ba_HB {C : X → X → ℂ} {s : X → ℂ} {N : ℕ} {U : Rg X →ₗ[ℂ] ℂ}
    (hU : WickU C s N U) {p f : ℕ} (hp : p < 2) (hf : 2 ≤ f) (hfN : f < N) {P : Rg X}
    (hP : P ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 ≠ f}) :
    U P = U (ba_th C s p f P) := by
  have key : (U - U.comp (ba_th C s p f).toLinearMap) P = 0 := by
    refine ba_uniq (A := {i : ℕ × X × X | i.1 = p}) (B := {i : ℕ × X × X | i.1 ≠ p ∧ i.1 ≠ f})
      (Set.disjoint_left.2 fun i hi hi' => hi'.1 hi) _ ?_ ?_
      (MvPolynomial.supported_mono ?_ hP)
    · intro Q hQ
      rw [LinearMap.sub_apply, LinearMap.comp_apply, AlgHom.toLinearMap_apply,
        ba_th_supp C s hQ, sub_self]
    · rintro ⟨ℓ, x, y⟩ hℓ P _ hD hD'
      obtain rfl : ℓ = p := hℓ
      have hR : ∀ z, Rv C s (ba_n X ℓ) x z ∈
          MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 ≠ ℓ ∧ i.1 ≠ f} := fun z =>
        MvPolynomial.supported_mono
          (fun i hi => by simp only [Set.mem_ofPred_eq] at hi ⊢; omega) (ba_Rn_mem C s ℓ x z)
      have d0 := fun z => hD _ (hR z)
      have d1 := fun z x' y' => hD' _ (hR z) (ℓ, x', y) rfl (ℓ, x', y') rfl
      simp only [LinearMap.sub_apply, LinearMap.comp_apply, AlgHom.toLinearMap_apply, sub_eq_zero]
        at d0 d1 ⊢
      rw [ba_step_U hU (by omega) hp, ba_step_th hU hp hf hfN]
      simp only [d0, d1]
    · intro i hi
      by_cases h : i.1 = p
      · exact Or.inl h
      · exact Or.inr ⟨h, hi⟩
  rw [LinearMap.sub_apply, LinearMap.comp_apply, AlgHom.toLinearMap_apply, sub_eq_zero] at key
  exact key

/-! ### Iteration of the heat-bath step -/

/-- An algebra map acts on `Rv` through its argument. -/
theorem ba_Rv_map (C : X → X → ℂ) (s : X → ℂ) (n : X → Rg X) (F : Rg X →ₐ[ℂ] Rg X) (x y : X) :
    F (Rv C s n x y) = Rv C s (fun z => F (n z)) x y := by
  have h : F.mapMatrix (Rv C s n) = Rv C s (fun z => F (n z)) := by
    rw [ba_Rv_eq, ba_Rv_eq, map_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_pow, map_neg]
    refine congrArg (fun M => (-M) ^ i) ?_
    ext1 x z
    rw [AlgHom.mapMatrix_apply, Matrix.map_apply, ba_K_apply, ba_K_apply, map_mul]
    congr 1
    exact F.commutes _
  have h' := congrFun (congrFun h x) y
  rwa [AlgHom.mapMatrix_apply, Matrix.map_apply] at h'

/-- `J` heat-bath substitutions, the first one acts on level `p`. -/
def ba_Phi (C : X → X → ℂ) (s : X → ℂ) : ℕ → ℕ → (Rg X →ₐ[ℂ] Rg X)
  | 0, _ => AlgHom.id ℂ _
  | J + 1, p => (ba_Phi C s J (1 - p)).comp (ba_th C s p (J + 2))

theorem ba_Phi_succ (C : X → X → ℂ) (s : X → ℂ) (J p : ℕ) (P : Rg X) :
    ba_Phi C s (J + 1) p P = ba_Phi C s J (1 - p) (ba_th C s p (J + 2) P) := rfl

/-- The functional `U` does not see the substitutions. -/
theorem ba_Phi_U {C : X → X → ℂ} {s : X → ℂ} {N : ℕ} {U : Rg X →ₗ[ℂ] ℂ} (hU : WickU C s N U)
    (J : ℕ) (hJ : J + 2 ≤ N) (p : ℕ) (hp : p < 2) (P : Rg X)
    (hP : P ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 < 2 ∨ J + 2 ≤ i.1}) :
    U P = U (ba_Phi C s J p P) := by
  induction J generalizing p P with
  | zero => rfl
  | succ J ih =>
    rw [ba_Phi_succ, ba_HB hU hp (f := J + 2) (by omega) (by omega)
      (MvPolynomial.supported_mono (fun i hi => ?_) hP)]
    · refine ih (by omega) (1 - p) (by omega) _ ?_
      refine ba_hom_supp (ba_th C s p (J + 2)) ?_ hP
      rintro ⟨ℓ, x, y⟩ hi
      simp only [Set.mem_ofPred_eq] at hi
      by_cases h1 : ℓ = p
      · subst h1
        rw [ba_th_p, Matrix.mul_apply]
        refine Subalgebra.sum_mem _ fun z _ => Subalgebra.mul_mem _ ?_ ?_
        · exact MvPolynomial.supported_mono
            (fun i hi => by simp only [Set.mem_ofPred_eq] at hi ⊢; omega) (ba_Rn_mem C s ℓ x z)
        · rw [ba_Bm_apply]
          exact MvPolynomial.X_mem_supported.2 (Or.inr le_rfl)
      · rw [ba_th_other C s h1 (by simp only; omega)]
        exact MvPolynomial.X_mem_supported.2 (by simp only [Set.mem_ofPred_eq]; omega)
    · simp only [Set.mem_ofPred_eq] at hi ⊢
      omega

/-- The substitutions fix the variables of high levels. -/
theorem ba_Phi_fix (C : X → X → ℂ) (s : X → ℂ) (J p : ℕ) (hp : p < 2) (ℓ : ℕ) (hℓ : J + 2 ≤ ℓ)
    (x y : X) : ba_Phi C s J p (MvPolynomial.X (ℓ, x, y)) = MvPolynomial.X (ℓ, x, y) := by
  induction J generalizing p with
  | zero => rfl
  | succ J ih =>
    rw [ba_Phi_succ, ba_th_other C s (by simp only; omega) (by simp only; omega)]
    exact ih (1 - p) (by omega) (by omega)

/-- The substitutions map level `p` to the top of the chain. -/
theorem ba_Phi_p (C : X → X → ℂ) (s : X → ℂ) (J p : ℕ) (hp : p < 2) (x y : X) :
    ba_Phi C s J p (MvPolynomial.X (p, x, y)) =
      chainP C s (Bm X (if Even J then p else 1 - p)) J x y := by
  induction J generalizing p x y with
  | zero => simp [ba_Phi, chainP, ba_Bm_apply]
  | succ J ih =>
    rw [ba_Phi_succ, ba_th_p, Matrix.mul_apply, map_sum, chainP, Matrix.mul_apply]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [map_mul, ba_Bm_apply, ba_Phi_fix C s J (1 - p) (by omega) (J + 2) le_rfl, ba_Rv_map]
    congr 3
    funext w
    rw [ba_n, ih (1 - p) (by omega)]
    have hb : (if Even J then 1 - p else 1 - (1 - p)) = if Even (J + 1) then p else 1 - p := by
      by_cases h : Even J
      · have h' : ¬ Even (J + 1) := by rw [Nat.even_add_one]; exact not_not.2 h
        simp [h, h']
      · have h' : Even (J + 1) := by rw [Nat.even_add_one]; exact h
        simp only [h, h', ite_true, ite_false]
        omega
    rw [hb]

/-- Heat-bath representation: `J` steps replace the two base species by the top of the chain. -/
theorem alg_rep (C : X → X → ℂ) (s : X → ℂ) (N J : ℕ) (hJ : 1 ≤ J) (hN : J + 2 ≤ N)
    (U : Rg X →ₗ[ℂ] ℂ) (hU : WickU C s N U) {a b : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X) :
    U ((∏ i, Bm X 1 (P i).1 (P i).2) * ∏ i, Bm X 0 (Q i).1 (Q i).2) =
      U ((∏ i, chainP C s (Bm X (if Even J then 1 else 0)) J (P i).1 (P i).2) *
        ∏ i, chainP C s (Bm X (if Even J then 1 else 0)) (J - 1) (Q i).1 (Q i).2) := by
  obtain ⟨J, rfl⟩ : ∃ J', J = J' + 1 := ⟨J - 1, by omega⟩
  rw [ba_Phi_U hU (J + 1) hN 1 (by omega), map_mul, map_prod, map_prod]
  · congr 2
    · refine Finset.prod_congr rfl fun i _ => ?_
      rw [ba_Bm_apply, ba_Phi_p C s (J + 1) 1 (by omega)]
    · refine Finset.prod_congr rfl fun i _ => ?_
      rw [ba_Bm_apply, ba_Phi_succ, ba_th_other C s (by simp) (by simp),
        ba_Phi_p C s J 0 (by omega)]
      have hb : (if Even J then 0 else 1 - 0) = if Even (J + 1) then 1 else 0 := by
        by_cases h : Even J
        · have h' : ¬ Even (J + 1) := by rw [Nat.even_add_one]; exact not_not.2 h
          simp [h, h']
        · have h' : Even (J + 1) := by rw [Nat.even_add_one]; exact h
          simp [h, h']
      rw [hb, Nat.add_sub_cancel]
  · refine Subalgebra.mul_mem _ (Subalgebra.prod_mem _ fun i _ => ?_)
      (Subalgebra.prod_mem _ fun i _ => ?_)
    · rw [ba_Bm_apply]
      exact MvPolynomial.X_mem_supported.2 (Or.inl (by simp))
    · rw [ba_Bm_apply]
      exact MvPolynomial.X_mem_supported.2 (Or.inl (by simp))

/-! ### Wick's theorem -/

/-- Laplace expansion along the first row, with the first column moved to the place of the
removed one. -/
theorem ba_det_rec {n : ℕ} (M : Matrix (Fin (n + 1)) (Fin (n + 1)) ℂ) :
    M.det = M 0 0 * (Matrix.of fun i j : Fin n => M i.succ j.succ).det
      - ∑ k : Fin n, M 0 k.succ *
          (Matrix.of fun i j : Fin n => M i.succ (if j = k then 0 else j.succ)).det := by
  rw [Matrix.det_succ_row_zero, Fin.sum_univ_succ, sub_eq_add_neg, ← Finset.sum_neg_distrib]
  refine congrArg₂ (· + ·) ?_ ?_
  · rw [Fin.succAbove_zero]
    simp only [Fin.val_zero, pow_zero, one_mul]
    rfl
  · refine Finset.sum_congr rfl fun k _ => ?_
    have h : (Matrix.of fun i j : Fin n => M i.succ (if j = k then 0 else j.succ)) =
        (M.submatrix Fin.succ k.succ.succAbove).submatrix id k.cycleRange := by
      ext i j
      rw [Matrix.of_apply, Matrix.submatrix_apply, Matrix.submatrix_apply,
        Fin.succAbove_cycleRange]
      by_cases hj : j = k
      · subst hj
        rw [Equiv.swap_apply_right]
        simp
      · rw [Equiv.swap_apply_of_ne_of_ne (Fin.succ_ne_zero j)
          (fun h => hj (Fin.succ_injective _ h))]
        simp [hj]
    rw [h, Matrix.det_permute', Fin.sign_cycleRange, Fin.val_succ, pow_succ]
    have h2 : ((-1 : ℂ) ^ (k : ℕ)) * (-1) ^ (k : ℕ) = 1 := by
      rw [← mul_pow]
      norm_num
    push_cast
    ring

/-- The derivation `∑ x' y', c y' • X (ℓ, x', w) * ∂ (ℓ, x', y')`. -/
def ba_T (ℓ : ℕ) (w : X) (c : X → ℂ) (P : Rg X) : Rg X :=
  ∑ x' : X, ∑ y' : X,
    c y' • (MvPolynomial.X (ℓ, x', w) * MvPolynomial.pderiv (ℓ, x', y') P)

omit [DecidableEq X] in
theorem ba_T_mul (ℓ : ℕ) (w : X) (c : X → ℂ) (P Q : Rg X) :
    ba_T ℓ w c (P * Q) = ba_T ℓ w c P * Q + P * ba_T ℓ w c Q := by
  unfold ba_T
  rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun x' _ => ?_
  rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun y' _ => ?_
  rw [MvPolynomial.pderiv_mul, smul_mul_assoc, mul_smul_comm, ← smul_add]
  congr 1
  ring

theorem ba_T_X (ℓ : ℕ) (w : X) (c : X → ℂ) (a b : X) :
    ba_T ℓ w c (MvPolynomial.X (ℓ, a, b)) = c b • MvPolynomial.X (ℓ, a, w) := by
  unfold ba_T
  have e : ∀ x' y', c y' • (MvPolynomial.X (ℓ, x', w) *
      MvPolynomial.pderiv (ℓ, x', y') (MvPolynomial.X (ℓ, a, b) : Rg X)) =
      if a = x' then (if b = y' then c y' • MvPolynomial.X (ℓ, x', w) else 0) else 0 := by
    intro x' y'
    rw [MvPolynomial.pderiv_X, Pi.single_apply]
    simp only [Prod.mk.injEq, true_and]
    by_cases h1 : a = x'
    · by_cases h2 : b = y'
      · simp [h1, h2]
      · simp [h1, h2]
    · simp [h1]
  simp only [e]
  simp

omit [DecidableEq X] in
theorem ba_T_supp (ℓ : ℕ) (w : X) (c : X → ℂ) {Q : Rg X}
    (hQ : Q ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 ≠ ℓ}) : ba_T ℓ w c Q = 0 := by
  unfold ba_T
  refine Finset.sum_eq_zero fun x' _ => Finset.sum_eq_zero fun y' _ => ?_
  rw [ba_pderiv_supp hQ (i := (ℓ, x', y')) (fun h => h rfl), mul_zero, smul_zero]

theorem ba_T_prod (ℓ : ℕ) (w : X) (c : X → ℂ) (n : ℕ) (q : Fin n → X × X) :
    ba_T ℓ w c (∏ i, MvPolynomial.X (ℓ, (q i).1, (q i).2)) =
      ∑ k, c (q k).2 • ∏ i, MvPolynomial.X (ℓ, (q i).1, if i = k then w else (q i).2) := by
  induction n with
  | zero =>
    simp only [Finset.univ_eq_empty, Finset.prod_empty, Finset.sum_empty]
    exact ba_T_supp ℓ w c (Subalgebra.one_mem _)
  | succ n ih =>
    rw [Fin.prod_univ_succ, ba_T_mul, ba_T_X, ih fun i => q i.succ, Fin.sum_univ_succ]
    refine congrArg₂ (· + ·) ?_ ?_
    · rw [Fin.prod_univ_succ, smul_mul_assoc]
      simp [Fin.succ_ne_zero]
    · rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [Fin.prod_univ_succ, mul_smul_comm]
      simp [(Fin.succ_ne_zero k).symm]

omit [DecidableEq X] in
/-- The Schwinger-Dyson equation of the Gaussian functional. -/
theorem ba_wick0 {C : X → X → ℂ} {N : ℕ} {E : Rg X →ₗ[ℂ] ℂ} (hE : WickU C 0 N E) {ℓ : ℕ}
    (hℓ : ℓ < N) (x y : X) (P : Rg X) :
    E (MvPolynomial.X (ℓ, x, y) * P) = C x y * E P - E (ba_T ℓ y (C x) P) := by
  rw [hE.wick ℓ hℓ x y P]
  simp [ba_T, map_sum]

/-- Wick's theorem for one species and finitely many ordered pairs. -/
theorem ba_det_fin {C : X → X → ℂ} {N : ℕ} {E : Rg X →ₗ[ℂ] ℂ} (hE : WickU C 0 N E) {ℓ : ℕ}
    (hℓ : ℓ < N) {Q : Rg X} (hQ : Q ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 ≠ ℓ})
    (n : ℕ) (q : Fin n → X × X) :
    E ((∏ i, MvPolynomial.X (ℓ, (q i).1, (q i).2)) * Q) =
      Matrix.det (Matrix.of fun i j => C (q i).1 (q j).2) * E Q := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Fin.prod_univ_succ, mul_assoc, ba_wick0 hE hℓ, ba_T_mul, ba_T_supp ℓ _ _ hQ, mul_zero,
      add_zero, ba_T_prod, Finset.sum_mul, map_sum, ih fun i => q i.succ, ba_det_rec, sub_mul,
      Finset.sum_mul]
    refine congrArg₂ (· - ·) ?_ ?_
    · rw [mul_assoc]
      rfl
    · refine Finset.sum_congr rfl fun k _ => ?_
      rw [smul_mul_assoc, map_smul, smul_eq_mul,
        ih fun i => ((q i.succ).1, if i = k then (q 0).2 else (q i.succ).2), mul_assoc]
      refine congrArg₂ (· * ·) rfl (congrArg₂ (· * ·) (congrArg Matrix.det ?_) rfl)
      ext i j
      simp only [Matrix.of_apply]
      by_cases hj : j = k
      · simp [hj]
      · simp [hj]

/-- Wick's theorem for one species. -/
theorem ba_det_gen {C : X → X → ℂ} {N : ℕ} {E : Rg X →ₗ[ℂ] ℂ} (hE : WickU C 0 N E) {ℓ : ℕ}
    (hℓ : ℓ < N) {Q : Rg X} (hQ : Q ∈ MvPolynomial.supported ℂ {i : ℕ × X × X | i.1 ≠ ℓ})
    {α : Type} [Fintype α] [DecidableEq α] (q : α → X × X) :
    E ((∏ i, Bm X ℓ (q i).1 (q i).2) * Q) =
      Matrix.det (Matrix.of fun i j => C (q i).1 (q j).2) * E Q := by
  have e := (Fintype.equivFin α).symm
  have h := ba_det_fin hE hℓ hQ (Fintype.card α) (fun i => q (e i))
  have h1 : (∏ i, MvPolynomial.X (ℓ, (q (e i)).1, (q (e i)).2) : Rg X) =
      ∏ i, Bm X ℓ (q i).1 (q i).2 :=
    Equiv.prod_comp e fun i => (Bm X ℓ (q i).1 (q i).2 : Rg X)
  have h2 : Matrix.det (Matrix.of fun i j => C (q (e i)).1 (q (e j)).2) =
      Matrix.det (Matrix.of fun i j => C (q i).1 (q j).2) :=
    Matrix.det_submatrix_equiv_self e (Matrix.of fun i j => C (q i).1 (q j).2)
  rw [h1, h2] at h
  exact h

/-- Wick's theorem for the two base species. -/
theorem alg_det (C : X → X → ℂ) (N : ℕ) (hN : 2 ≤ N) (E : Rg X →ₗ[ℂ] ℂ) (hE : WickU C 0 N E)
    (hE1 : E 1 = 1) {α β : Type} [Fintype α] [DecidableEq α] [Fintype β] [DecidableEq β]
    (P : α → X × X) (Q : β → X × X) :
    E ((∏ i, Bm X 1 (P i).1 (P i).2) * ∏ i, Bm X 0 (Q i).1 (Q i).2) =
      Matrix.det (Matrix.of fun i j => C (P i).1 (P j).2) *
        Matrix.det (Matrix.of fun i j => C (Q i).1 (Q j).2) := by
  rw [ba_det_gen hE (ℓ := 1) (by omega)]
  · have h := ba_det_gen hE (ℓ := 0) (by omega) (Q := 1) (Subalgebra.one_mem _) Q
    rw [mul_one, hE1, mul_one] at h
    rw [h]
  · refine Subalgebra.prod_mem _ fun i _ => ?_
    rw [ba_Bm_apply]
    exact MvPolynomial.X_mem_supported.2 (by simp)

end

end FLP

/-! ### Part Model2 -/

/-! Operator model of the finite system, second part: chain operators and final theorem. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace

noncomputable section

section chain

variable {X : Type} [Fintype X] [DecidableEq X]

/-- Products of more than `card X` factors `K` contain a repeated density. -/
theorem mo_nilp {A : Type} [Ring A] [Algebra ℂ A] (ev : Rg X →ₐ[ℂ] A) (g : X → X → Rg X)
    (n : X → Rg X) (hn : ∀ z, ev (n z * n z) = 0) (m : ℕ) :
    ∀ S : Finset X, Fintype.card X < S.card + m → ∀ x y,
      ev ((∏ z ∈ S, n z) *
        ((Matrix.of fun x z => g x z * n z : Matrix X X (Rg X)) ^ m) x y) = 0 := by
  induction m with
  | zero =>
    intro S hS
    exact absurd (Finset.card_le_univ S) (by simpa using hS)
  | succ m ih =>
    intro S hS x y
    rw [pow_succ', Matrix.mul_apply, Finset.mul_sum, map_sum]
    refine Finset.sum_eq_zero fun z _ => ?_
    rw [Matrix.of_apply]
    by_cases hz : z ∈ S
    · rw [← Finset.mul_prod_erase S n hz]
      rw [show ∀ a b c d e : Rg X, a * b * (c * d * e) = (a * d) * (b * c * e) from
        fun a b c d e => by ring, map_mul, hn, zero_mul]
    · have h1 := ih (insert z S) (by rw [Finset.card_insert_of_notMem hz]; omega) z y
      rw [Finset.prod_insert hz] at h1
      rw [show ∀ b c d e : Rg X, b * (c * d * e) = c * (d * b * e) from
        fun b c d e => by ring, map_mul, h1, mul_zero]

/-- The resolvent identity after evaluation. -/
theorem mo_resolvent {A : Type} [Ring A] [Algebra ℂ A] (ev : Rg X →ₐ[ℂ] A) (C : X → X → ℂ)
    (s : X → ℂ) (n : X → Rg X) (hn : ∀ z, ev (n z * n z) = 0) (x w : X) :
    ev (Rv C s n x w) + ∑ z, (s z * C x z) • (ev (n z) * ev (Rv C s n z w)) =
      if x = w then 1 else 0 := by
  set K : Matrix X X (Rg X) := Matrix.of fun x z => MvPolynomial.C (s z * C x z) * n z with hK
  have h1 : Rv C s n = ∑ i ∈ Finset.range (Fintype.card X + 1), (-K) ^ i := rfl
  have h2 : (1 + K) * Rv C s n = 1 - (-K) ^ (Fintype.card X + 1) := by
    have h3 := mul_geom_sum (-K) (Fintype.card X + 1)
    rw [← h1] at h3
    calc (1 + K) * Rv C s n = -((-K - 1) * Rv C s n) := by noncomm_ring
      _ = 1 - (-K) ^ (Fintype.card X + 1) := by rw [h3]; noncomm_ring
  have h4 : ev (((-K) ^ (Fintype.card X + 1)) x w) = 0 := by
    have h5 : -K = Matrix.of fun x z => -MvPolynomial.C (s z * C x z) * n z := by
      ext1 a b
      simp [hK]
    have h6 := mo_nilp ev (fun x z => -MvPolynomial.C (s z * C x z)) n hn (Fintype.card X + 1) ∅
      (by simp) x w
    rw [Finset.prod_empty, one_mul] at h6
    rw [h5]
    exact h6
  rw [add_mul, one_mul] at h2
  have h7 := congrArg (fun T : Matrix X X (Rg X) => ev (T x w)) h2
  simp only [Matrix.sub_apply, map_sub, h4, sub_zero, Matrix.add_apply, map_add,
    Matrix.mul_apply, map_sum] at h7
  rw [Matrix.one_apply] at h7
  have h8 : ∀ z, ev (K x z * Rv C s n z w) = (s z * C x z) • (ev (n z) * ev (Rv C s n z w)) := by
    intro z
    rw [hK, Matrix.of_apply, mul_assoc, MvPolynomial.C_mul', map_smul, map_mul]
  simp only [h8] at h7
  rw [h7]
  split_ifs <;> simp

end chain

section ops

variable {X H : Type} [Fintype X] [DecidableEq X] [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- The level of the variables used at step `j` of the chain. -/
def mo_lev (J : ℕ) : ℕ → ℕ
  | 0 => if Even J then 1 else 0
  | j + 1 => j + 2

/-- The chain operators. -/
def mo_Y (C : X → X → ℂ) (s : X → ℂ) (base : Matrix X X (Rg X))
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H)) (p : ℕ → X → H →L[ℂ] H) (Y0 : X → H →L[ℂ] H) :
    ℕ → X → H →L[ℂ] H
  | 0 => Y0
  | j + 1 => fun x => ∑ z, ev (Rv C s (fun z => chainP C s base j z z) x z) * p (j + 2) z

variable {C : X → X → ℂ} {N : ℕ} {Ω : H} {p q : ℕ → X → H →L[ℂ] H}

theorem mo_ev_chain (J : ℕ) (s : X → ℂ) (base : Matrix X X (Rg X))
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (Y0 : X → H →L[ℂ] H)
    (h0 : ∀ x y, ev (base x y) = Y0 x * q (mo_lev J 0) y) (j : ℕ) (x y : X) :
    ev (chainP C s base j x y) = mo_Y C s base ev p Y0 j x * q (mo_lev J j) y := by
  cases j with
  | zero => exact h0 x y
  | succ j =>
    rw [chainP, Matrix.mul_apply, map_sum, mo_Y, Finset.sum_mul]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [map_mul, Bm, Matrix.of_apply, hev, mul_assoc]
    rfl

/-- The chain operators anticommute with everything which anticommutes with the fields. -/
theorem mo_Y_anti (s : X → ℂ) (base : Matrix X X (Rg X))
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (Y0 : X → H →L[ℂ] H)
    (D : H →L[ℂ] H) (hp : ∀ ℓ x, mo_ac (p ℓ x) D = 0) (hq : ∀ ℓ x, mo_ac (q ℓ x) D = 0)
    (h0 : ∀ x, mo_ac (Y0 x) D = 0) (j : ℕ) (x : X) :
    mo_ac (mo_Y C s base ev p Y0 j x) D = 0 := by
  cases j with
  | zero => exact h0 x
  | succ j =>
    rw [mo_Y, mo_ac_sum_left]
    refine Finset.sum_eq_zero fun z _ => ?_
    have h1 := mo_ev_comm ev hev D (fun ℓ x y => mo_comm_mul
      (by rw [mo_ac_comm]; exact hp ℓ x) (by rw [mo_ac_comm]; exact hq ℓ y))
      (Rv C s (fun z => chainP C s base j z z) x z)
    have h2 := hp (j + 2) z
    rw [mo_ac] at h2 ⊢
    rw [← mul_assoc, h1, mul_assoc, mul_assoc, ← mul_add, h2, mul_zero]

/-- The recursion of the chain. -/
theorem mo_Y_step (h : mo_Field C N Ω p q) (J : ℕ) (s : X → ℂ) (base : Matrix X X (Rg X))
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = p ℓ x * q ℓ y) (Y0 : X → H →L[ℂ] H)
    (h0 : ∀ x y, ev (base x y) = Y0 x * q (mo_lev J 0) y)
    (h0' : ∀ x ℓ y, mo_ac (Y0 x) (q ℓ y) = 0) (j : ℕ) (x : X) :
    mo_Y C s base ev p Y0 (j + 1) x = p (j + 2) x - ∑ z, (s z * C x z) •
      (mo_Y C s base ev p Y0 j z * q (mo_lev J j) z * mo_Y C s base ev p Y0 (j + 1) z) := by
  have hsq : ∀ z, ev (chainP C s base j z z * chainP C s base j z z) = 0 := by
    intro z
    rw [map_mul, mo_ev_chain J s base ev hev Y0 h0]
    exact mo_sq_mul (mo_Y_anti s base ev hev Y0 _ (fun ℓ x => h.pq _ _ _ _)
      (fun ℓ x => h.qq _ _ _ _) (fun x => h0' x _ _) j z) (h.qq _ _ _ _)
  have h1 := mo_resolvent ev C s (fun z => chainP C s base j z z) hsq x
  refine eq_sub_of_add_eq ?_
  have h2 : p (j + 2) x = ∑ w, (if x = w then (1 : H →L[ℂ] H) else 0) * p (j + 2) w := by
    simp
  rw [h2]
  simp only [← h1, add_mul, Finset.sum_add_distrib, Finset.sum_mul]
  congr 1
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [mo_Y, Finset.mul_sum, Finset.smul_sum]
  refine Finset.sum_congr rfl fun w _ => ?_
  rw [mo_ev_chain J s base ev hev Y0 h0, smul_mul_assoc]
  simp only [mul_assoc]

end ops

section det

variable {X : Type} [Fintype X] [DecidableEq X]

/-- Expansion of the exponential into determinants. -/
theorem mo_Udet (C : X → X → ℂ) (s : X → ℂ) (N : ℕ) (hN : 2 ≤ N) (E : Rg X →ₗ[ℂ] ℂ)
    (hE : WickU C 0 N E) (hE1 : E 1 = 1) {a b : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X)
    (S : ℂ) (hS : HasSum (fun n : ℕ => (1 / (n ! : ℂ)) * E (mo_act s ^ n *
      ((∏ i, Bm X 1 (P i).1 (P i).2) * ∏ i, Bm X 0 (Q i).1 (Q i).2))) S) :
    Udet C s P Q = S := by
  rw [← hS.tsum_eq, Udet]
  refine tsum_congr fun n => ?_
  congr 1
  rw [mo_act, Fintype.sum_pow, Finset.sum_mul, map_sum]
  refine Finset.sum_congr rfl fun z _ => ?_
  have h1 := alg_det C N hN E hE hE1 (Sum.elim P fun i : Fin n => (z i, z i))
    (Sum.elim Q fun i : Fin n => (z i, z i))
  have h2 : ∀ {m : ℕ} (R : Fin m → X × X) (i : Fin m ⊕ Fin n),
      (Sum.elim R (fun i : Fin n => (z i, z i)) i).1 = Sum.elim (fun i => (R i).1) z i := by
    rintro m R (i | i) <;> rfl
  have h3 : ∀ {m : ℕ} (R : Fin m → X × X) (i : Fin m ⊕ Fin n),
      (Sum.elim R (fun i : Fin n => (z i, z i)) i).2 = Sum.elim (fun i => (R i).2) z i := by
    rintro m R (i | i) <;> rfl
  simp only [h2, h3] at h1
  rw [← h1, ← smul_eq_mul, ← map_smul]
  congr 1
  rw [Fintype.prod_sum_type, Fintype.prod_sum_type]
  simp only [Finset.prod_mul_distrib, Sum.elim_inl, Sum.elim_inr, Bm, Matrix.of_apply]
  rw [← map_prod, ← MvPolynomial.C_mul']
  ring

end det

section norm

variable {X κ H : Type} [Fintype X] [Fintype κ] [DecidableEq κ]
  [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

theorem mo_norm_exp [Nontrivial H] (A : H →L[ℂ] H) :
    ‖NormedSpace.exp A‖ ≤ Real.exp ‖A‖ := by
  have h1 := NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) A
  have h2 := NormedSpace.expSeries_div_hasSum_exp (‖A‖ : ℝ)
  rw [← Real.exp_eq_exp_ℝ] at h2
  rw [← h1.tsum_eq]
  refine tsum_of_norm_bounded h2 fun n => ?_
  rw [norm_smul, norm_inv, Complex.norm_natCast, div_eq_inv_mul]
  exact mul_le_mul_of_nonneg_left (norm_pow_le A n) (by positivity)

theorem mo_W_norm (c : κ → H →L[ℂ] H) (hc : IsCAR c) (Ω : H) (hΩ : ‖Ω‖ = 1)
    (U V : ℕ → X → κ → ℂ) (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H))
    (hev : ∀ ℓ x y, ev (MvPolynomial.X (ℓ, x, y)) = fld c (U ℓ x) * fld c (V ℓ y)) (s : X → ℂ)
    (b : ℝ) (hb : 0 ≤ b) (hU : ∀ ℓ x, ∑ k, ‖U ℓ x k‖ ^ 2 ≤ b)
    (hV : ∀ ℓ x, ∑ k, ‖V ℓ x k‖ ^ 2 ≤ b) :
    ‖NormedSpace.exp (ev (mo_act s))‖ ≤ Real.exp (b ^ 2 * ∑ z, ‖s z‖) := by
  have : Nontrivial H := ⟨Ω, 0, fun h => by simp [h] at hΩ⟩
  refine (mo_norm_exp _).trans (Real.exp_le_exp.mpr ?_)
  have h1 : ev (mo_act s) = ∑ z, s z • (fld c (U 0 z) * fld c (V 0 z) *
      (fld c (U 1 z) * fld c (V 1 z))) := by
    rw [mo_act, map_sum]
    refine Finset.sum_congr rfl fun z _ => ?_
    rw [MvPolynomial.C_mul', map_smul, map_mul, hev, hev]
  have h2 : ∀ ℓ x, ‖fld c (U ℓ x)‖ ≤ √b := fun ℓ x =>
    (mo_fld_norm c hc _).trans (Real.sqrt_le_sqrt (hU ℓ x))
  have h3 : ∀ ℓ x, ‖fld c (V ℓ x)‖ ≤ √b := fun ℓ x =>
    (mo_fld_norm c hc _).trans (Real.sqrt_le_sqrt (hV ℓ x))
  have h4 : ∀ ℓ z, ‖fld c (U ℓ z) * fld c (V ℓ z)‖ ≤ b := fun ℓ z =>
    calc ‖fld c (U ℓ z) * fld c (V ℓ z)‖ ≤ ‖fld c (U ℓ z)‖ * ‖fld c (V ℓ z)‖ := norm_mul_le _ _
      _ ≤ √b * √b := mul_le_mul (h2 _ _) (h3 _ _) (norm_nonneg _) (Real.sqrt_nonneg _)
      _ = b := Real.mul_self_sqrt hb
  rw [h1, Finset.mul_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun z _ => ?_)
  rw [norm_smul, mul_comm, sq]
  refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
  exact (norm_mul_le _ _).trans (mul_le_mul (h4 _ _) (h4 _ _) (norm_nonneg _) hb)

omit [Fintype X] [DecidableEq κ] [CompleteSpace H] in
/-- The ordered product is the image of a product of commuting variables. -/
theorem mo_pairProd (c : κ → H →L[ℂ] H) (V : X → κ → ℂ) (Y : X → H →L[ℂ] H)
    (ev : Rg X →ₐ[ℂ] (H →L[ℂ] H)) (T : Matrix X X (Rg X))
    (hT : ∀ x y, ev (T x y) = Y x * fld c (V y)) {a : ℕ} (P : Fin a → X × X) :
    pairProd c V Y P = ev (∏ i, T (P i).1 (P i).2) := by
  rw [pairProd, ← List.prod_ofFn, map_list_prod, List.map_ofFn]
  congr 2
  funext i
  exact (hT _ _).symm

end norm

end

end FLP

/-! ### Part Model -/

/-! Operator model of the finite system: the theorem used by the other parts. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- Part B, the operator model of the finite system together with the heat-bath chains. -/
theorem model_exists {X M : Type} [Fintype X] [DecidableEq X] [Fintype M] [DecidableEq M]
    (u v : X → M → ℂ) (J : ℕ) (hJ : 1 ≤ J) :
    ∃ (κ : Type) (_ : Fintype κ) (_ : DecidableEq κ) (H : Type) (_ : NormedAddCommGroup H)
      (_ : InnerProductSpace ℂ H) (_ : CompleteSpace H) (c : κ → H →L[ℂ] H) (Ω : H)
      (U V : ℕ → X → κ → ℂ),
      IsCAR c ∧ ‖Ω‖ = 1 ∧
      (∀ j x, ∑ k, ‖U j x k‖ ^ 2 ≤ 2 * ∑ i, ‖u x i‖ ^ 2) ∧
      (∀ j x, ∑ k, ‖V j x k‖ ^ 2 ≤ 2 * ∑ i, ‖v x i‖ ^ 2) ∧
      (∀ (S : ℝ) (ε : X → ℝ), 0 ≤ S →
        (∀ f : M → ℂ, ∑ z, ε z * ‖∑ i, u z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2) →
        ∀ j (f : κ → ℂ), ∑ z, ε z * ‖∑ k, U j z k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2) ∧
      (∀ (S : ℝ) (ε : X → ℝ), 0 ≤ S →
        (∀ f : M → ℂ, ∑ z, ε z * ‖∑ i, v z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2) →
        ∀ j (f : κ → ℂ), ∑ z, ε z * ‖∑ k, V j z k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2) ∧
      ∀ s : X → ℂ, ∃ (W : H →L[ℂ] H) (Y Y' : ℕ → X → H →L[ℂ] H),
        (∀ β : ℝ, 0 ≤ β → (∀ x, ∑ i, ‖u x i‖ ^ 2 ≤ β) → (∀ x, ∑ i, ‖v x i‖ ^ 2 ≤ β) →
          ‖W‖ ≤ Real.exp ((2 * β) ^ 2 * ∑ z, ‖s z‖)) ∧
        IsChain c (fun x y => ∑ i, u x i * v y i) s U V Y ∧ (∀ x, Y 0 x = fld c (U 0 x)) ∧
        IsChain c (fun x y => ∑ i, u x i * v y i) s U V Y' ∧ (∀ x, Y' 0 x = 0) ∧
        ∀ (a b : ℕ) (P : Fin a → X × X) (Q : Fin b → X × X),
          Udet (fun x y => ∑ i, u x i * v y i) s P Q =
            ⟪Ω, W (pairProd c (V J) (Y J) P (pairProd c (V (J - 1)) (Y (J - 1)) Q Ω))⟫ ∧
          ⟪Ω, W (pairProd c (V J) (Y' J) P (pairProd c (V (J - 1)) (Y' (J - 1)) Q Ω))⟫ =
            Udet (fun x y => ∑ i, u x i * v y i) s (Fin.elim0 : Fin 0 → X × X)
              (Fin.elim0 : Fin 0 → X × X) *
            ⟪Ω, pairProd c (V J) (Y' J) P (pairProd c (V (J - 1)) (Y' (J - 1)) Q Ω)⟫ := by
  obtain ⟨κ, i1, i2, H, i3, i4, i5, c, Ω, U, V, hc, hΩ, hU1, hV1, hU2, hV2, hF⟩ :=
    mo_setup u v (J + 2)
  obtain ⟨ev, hev⟩ := hF.exists_ev
  refine ⟨κ, i1, i2, H, i3, i4, i5, c, Ω, fun j => U (mo_lev J j), fun j => V (mo_lev J j),
    hc, hΩ, fun j => hU1 _, fun j => hV1 _, fun S ε hS hu j f => hU2 S ε hS hu _ f,
    fun S ε hS hu j f => hV2 S ε hS hu _ f, fun s => ?_⟩
  set C : X → X → ℂ := fun x y => ∑ i, u x i * v y i with hC
  set p : ℕ → X → H →L[ℂ] H := fun ℓ x => fld c (U ℓ x) with hp
  set q : ℕ → X → H →L[ℂ] H := fun ℓ x => fld c (V ℓ x) with hq
  -- anticommutators with the basic family
  have hcc : ∀ f k, mo_ac (fld c f) (c k) = 0 := by
    intro f k
    have h1 : ∀ k l, mo_ac (c k) (c l) = 0 := hc.anti
    simp [mo_ac_fld_left, h1]
  have hpc : ∀ k ℓ x, mo_ac (p ℓ x) (c k) = 0 := fun k ℓ x => hcc _ k
  have hqc : ∀ k ℓ x, mo_ac (q ℓ x) (c k) = 0 := fun k ℓ x => hcc _ k
  -- the two chains
  have h0 : ∀ x y, ev (Bm X (mo_lev J 0) x y) = p (mo_lev J 0) x * q (mo_lev J 0) y :=
    fun x y => hev _ x y
  have h0' : ∀ x y, ev ((0 : Matrix X X (Rg X)) x y) = (0 : H →L[ℂ] H) * q (mo_lev J 0) y :=
    fun x y => by simp
  have hz : ∀ D : H →L[ℂ] H, mo_ac 0 D = 0 := fun D => by simp [mo_ac]
  have hch : IsChain c C s (fun j => U (mo_lev J j)) (fun j => V (mo_lev J j))
      (mo_Y C s (Bm X (mo_lev J 0)) ev p (p (mo_lev J 0))) :=
    ⟨fun j x => mo_Y_step hF J s _ ev hev _ h0 (fun x ℓ y => hF.pq _ _ _ _) j x,
      fun j x k => mo_Y_anti s _ ev hev _ (c k) (hpc k) (hqc k) (fun x => hpc k _ x) j x⟩
  have hch' : IsChain c C s (fun j => U (mo_lev J j)) (fun j => V (mo_lev J j))
      (mo_Y C s 0 ev p (fun _ => 0)) :=
    ⟨fun j x => mo_Y_step hF J s _ ev hev _ h0' (fun x ℓ y => hz _) j x,
      fun j x k => mo_Y_anti s _ ev hev _ (c k) (hpc k) (hqc k) (fun x => hz _) j x⟩
  have hWU := hF.wickU ev hev s
  have hWE := hF.wickU_one ev hev
  have hE1 : mo_U Ω 1 ev 1 = 1 := by
    rw [mo_U_apply, map_one]
    simp [inner_self_eq_norm_sq_to_K, hΩ]
  have hdet : ∀ (a b : ℕ) (P : Fin a → X × X) (Q : Fin b → X × X), Udet C s P Q =
      mo_U Ω (NormedSpace.exp (ev (mo_act s))) ev
        ((∏ i, Bm X 1 (P i).1 (P i).2) * ∏ i, Bm X 0 (Q i).1 (Q i).2) := fun a b P Q =>
    mo_Udet C s (J + 2) (by omega) _ hWE hE1 P Q _ (mo_U_hasSum Ω ev (mo_act s) _)
  refine ⟨NormedSpace.exp (ev (mo_act s)), mo_Y C s (Bm X (mo_lev J 0)) ev p (p (mo_lev J 0)),
    mo_Y C s 0 ev p (fun _ => 0), fun β hβ hu hv => ?_, hch, fun x => rfl, hch', fun x => rfl,
    fun a b P Q => ⟨?_, ?_⟩⟩
  · exact mo_W_norm c hc Ω hΩ U V ev hev s (2 * β) (by positivity)
      (fun ℓ x => (hU1 ℓ x).trans (by linarith [hu x]))
      (fun ℓ x => (hV1 ℓ x).trans (by linarith [hv x]))
  · rw [hdet, alg_rep C s (J + 2) J hJ le_rfl _ hWU P Q, mo_U_apply, map_mul]
    rw [mo_pairProd c (V (mo_lev J J)) _ ev _ (mo_ev_chain J s _ ev hev _ h0 J) P,
      mo_pairProd c (V (mo_lev J (J - 1))) _ ev _ (mo_ev_chain J s _ ev hev _ h0 (J - 1)) Q]
    rfl
  · rw [mo_pairProd c (V (mo_lev J J)) _ ev _ (mo_ev_chain J s _ ev hev _ h0' J) P,
      mo_pairProd c (V (mo_lev J (J - 1))) _ ev _ (mo_ev_chain J s _ ev hev _ h0' (J - 1)) Q]
    have h1 := alg_fact C s (J + 2) _ _ hWU hWE hE1
      ((∏ i, chainP C s 0 J (P i).1 (P i).2) * ∏ i, chainP C s 0 (J - 1) (Q i).1 (Q i).2)
      (Subalgebra.mul_mem _
        (Subalgebra.prod_mem _ fun i _ => alg_supp C s (J + 2) J le_rfl _ _)
        (Subalgebra.prod_mem _ fun i _ => alg_supp C s (J + 2) (J - 1) (by omega) _ _))
    have h2 := hdet 0 0 Fin.elim0 Fin.elim0
    simp only [Finset.univ_eq_empty, Finset.prod_empty, mul_one] at h2
    rw [h2]
    simp only [mo_U_apply, map_mul, mul_apply_eq_comp, one_apply_eq_self] at h1 ⊢
    exact h1

end

end FLP

/-! ### Part Cell1 -/

/-! Operator lemmas: bounds on fields and on products of pairs; coordinates. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-- Norm bound for a linear combination of a CAR family. -/
theorem ce_fld_norm_sq {κ : Type} [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] {c : κ → H →L[ℂ] H} (hc : IsCAR c) (a : κ → ℂ)
    (ξ : H) : ‖fld c a ξ‖ ^ 2 ≤ (∑ k, ‖a k‖ ^ 2) * ‖ξ‖ ^ 2 := by
  have hstar : star (fld c a) = ∑ k, (starRingEnd ℂ (a k)) • star (c k) := by
    unfold fld
    rw [star_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [star_smul]
    rfl
  have key : fld c a * star (fld c a) + star (fld c a) * fld c a =
      ((∑ k, ‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H) := by
    rw [hstar]
    unfold fld
    rw [Finset.sum_mul_sum, Finset.sum_mul_sum]
    rw [Finset.sum_comm (s := (Finset.univ : Finset κ)) (t := Finset.univ)
      (f := fun i j => (starRingEnd ℂ) (a i) • star (c i) * a j • c j)]
    rw [← Finset.sum_add_distrib]
    have : ∀ k, (∑ l, a k • c k * (starRingEnd ℂ) (a l) • star (c l)) +
        (∑ l, (starRingEnd ℂ) (a l) • star (c l) * a k • c k) =
        ((‖a k‖ ^ 2 : ℝ) : ℂ) • (1 : H →L[ℂ] H) := by
      intro k
      rw [← Finset.sum_add_distrib]
      have h1 : ∀ l, a k • c k * (starRingEnd ℂ) (a l) • star (c l) +
          (starRingEnd ℂ) (a l) • star (c l) * a k • c k =
          if k = l then (a k * (starRingEnd ℂ) (a l)) • (1 : H →L[ℂ] H) else 0 := by
        intro l
        have := hc.car k l
        rw [smul_mul_smul_comm, smul_mul_smul_comm, mul_comm ((starRingEnd ℂ) (a l)) (a k),
          ← smul_add, this]
        split_ifs <;> simp
      rw [Finset.sum_congr rfl fun l _ => h1 l]
      rw [Finset.sum_ite_eq Finset.univ k]
      simp only [Finset.mem_univ, ite_true]
      congr 1
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [Finset.sum_congr rfl fun k _ => this k, ← Finset.sum_smul]
    push_cast
    rfl
  have h2 : ‖star (fld c a) ξ‖ ^ 2 + ‖fld c a ξ‖ ^ 2 = (∑ k, ‖a k‖ ^ 2) * ‖ξ‖ ^ 2 := by
    have h3 : (⟪ξ, (fld c a * star (fld c a) + star (fld c a) * fld c a) ξ⟫ : ℂ) =
        ((∑ k, ‖a k‖ ^ 2 : ℝ) : ℂ) * ⟪ξ, ξ⟫ := by
      rw [key]
      exact inner_smul_right _ _ _
    have h3' : (⟪ξ, fld c a (star (fld c a) ξ)⟫ : ℂ) + ⟪ξ, star (fld c a) (fld c a ξ)⟫ =
        ((∑ k, ‖a k‖ ^ 2 : ℝ) : ℂ) * ⟪ξ, ξ⟫ := by
      rw [← h3, ← inner_add_right]
      rfl
    have h4 : (⟪ξ, (fld c a) ((star (fld c a)) ξ)⟫ : ℂ) = ⟪star (fld c a) ξ, star (fld c a) ξ⟫ := by
      rw [ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_left]
    have h5 : (⟪ξ, (star (fld c a)) (fld c a ξ)⟫ : ℂ) = ⟪fld c a ξ, fld c a ξ⟫ := by
      rw [ContinuousLinearMap.star_eq_adjoint, ContinuousLinearMap.adjoint_inner_right]
    rw [h4, h5, inner_self_eq_norm_sq_to_K, inner_self_eq_norm_sq_to_K,
      inner_self_eq_norm_sq_to_K] at h3'
    have h6 : ((‖star (fld c a) ξ‖ ^ 2 + ‖fld c a ξ‖ ^ 2 : ℝ) : ℂ) =
        (((∑ k, ‖a k‖ ^ 2) * ‖ξ‖ ^ 2 : ℝ) : ℂ) := by
      rw [Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_pow, Complex.ofReal_pow,
        Complex.ofReal_pow]
      exact h3'
    exact Complex.ofReal_injective h6
  nlinarith [sq_nonneg ‖star (fld c a) ξ‖]

theorem ce_fld_norm {κ : Type} [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] {c : κ → H →L[ℂ] H} (hc : IsCAR c) (a : κ → ℂ)
    {β : ℝ} (hβ : ∑ k, ‖a k‖ ^ 2 ≤ β) : ‖fld c a‖ ≤ √β := by
  refine ContinuousLinearMap.opNorm_le_bound _ (Real.sqrt_nonneg _) fun ξ => ?_
  have h0 : 0 ≤ β := le_trans (Finset.sum_nonneg fun k _ => sq_nonneg _) hβ
  refine abs_le_of_sq_le_sq' ?_ (by positivity) |>.2
  rw [mul_pow, Real.sq_sqrt h0]
  exact (ce_fld_norm_sq hc a ξ).trans (mul_le_mul_of_nonneg_right hβ (sq_nonneg _))

section lists

variable {A : Type} [NormedRing A]

theorem ce_prod_norm (h1 : ‖(1 : A)‖ ≤ 1) {R : ℝ} (hR : 0 ≤ R) : ∀ {a : ℕ} (F : Fin a → A),
    (∀ i, ‖F i‖ ≤ R) → ‖(List.ofFn F).prod‖ ≤ R ^ a := by
  intro a
  induction a with
  | zero => intro F _; simpa using h1
  | succ a ih =>
    intro F hF
    rw [List.ofFn_succ, List.prod_cons, pow_succ']
    exact (norm_mul_le _ _).trans (mul_le_mul (hF 0) (ih _ fun i => hF _) (norm_nonneg _) hR)

theorem ce_prod_diff (h1 : ‖(1 : A)‖ ≤ 1) {R : ℝ} (hR : 1 ≤ R) : ∀ {a : ℕ} (F G : Fin a → A)
    (δ : Fin a → ℝ), (∀ i, ‖F i‖ ≤ R) → (∀ i, ‖G i‖ ≤ R) → (∀ i, ‖F i - G i‖ ≤ δ i) →
    ‖(List.ofFn F).prod - (List.ofFn G).prod‖ ≤ R ^ a * ∑ i, δ i := by
  intro a
  induction a with
  | zero => intro F G δ _ _ _; simp
  | succ a ih =>
    intro F G δ hF hG hFG
    have hR0 : 0 ≤ R := le_trans zero_le_one hR
    rw [List.ofFn_succ, List.prod_cons, List.ofFn_succ, List.prod_cons, Fin.sum_univ_succ]
    have e : F 0 * (List.ofFn fun i => F (Fin.succ i)).prod -
        G 0 * (List.ofFn fun i => G (Fin.succ i)).prod =
        (F 0 - G 0) * (List.ofFn fun i => F (Fin.succ i)).prod +
        G 0 * ((List.ofFn fun i => F (Fin.succ i)).prod -
          (List.ofFn fun i => G (Fin.succ i)).prod) := by noncomm_ring
    rw [e]
    have hδ0 : 0 ≤ δ 0 := (norm_nonneg _).trans (hFG 0)
    have b1 : ‖(F 0 - G 0) * (List.ofFn fun i => F (Fin.succ i)).prod‖ ≤ δ 0 * R ^ a :=
      (norm_mul_le _ _).trans (mul_le_mul (hFG 0) (ce_prod_norm h1 hR0 _ fun i => hF _)
        (norm_nonneg _) hδ0)
    have b2 : ‖G 0 * ((List.ofFn fun i => F (Fin.succ i)).prod -
          (List.ofFn fun i => G (Fin.succ i)).prod)‖ ≤ R * (R ^ a * ∑ i, δ (Fin.succ i)) :=
      (norm_mul_le _ _).trans (mul_le_mul (hG 0) (ih _ _ (fun i => δ (Fin.succ i))
        (fun i => hF _) (fun i => hG _) fun i => hFG _) (norm_nonneg _) hR0)
    have b3 : δ 0 * R ^ a ≤ R ^ (a + 1) * δ 0 := by
      rw [mul_comm]
      exact mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hR (Nat.le_succ a)) hδ0
    calc _ ≤ _ := norm_add_le _ _
      _ ≤ R ^ (a + 1) * δ 0 + R * (R ^ a * ∑ i, δ (Fin.succ i)) := add_le_add (b1.trans b3) b2
      _ = _ := by ring

end lists

section pairs

variable {X κ : Type} [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H]

omit [CompleteSpace H] in
theorem ce_norm_one_le : ‖(1 : H →L[ℂ] H)‖ ≤ 1 := ContinuousLinearMap.norm_id_le

theorem ce_pair_norm {c : κ → H →L[ℂ] H} (hc : IsCAR c) {V : X → κ → ℂ} {Y : X → H →L[ℂ] H}
    {B R : ℝ} (hR : 0 ≤ R) (hV : ∀ x, ∑ k, ‖V x k‖ ^ 2 ≤ B) (hY : ∀ x, ‖Y x‖ ≤ R) {a : ℕ}
    (P : Fin a → X × X) : ‖pairProd c V Y P‖ ≤ (R * √B) ^ a := by
  refine ce_prod_norm ce_norm_one_le (by positivity) _ fun i => ?_
  exact (norm_mul_le _ _).trans (mul_le_mul (hY _) (ce_fld_norm hc _ (hV _)) (norm_nonneg _) hR)

theorem ce_pair_diff {c : κ → H →L[ℂ] H} (hc : IsCAR c) {V : X → κ → ℂ} {Y Y' : X → H →L[ℂ] H}
    {B R : ℝ} (hR : 0 ≤ R) (hRB : 1 ≤ R * √B) (hV : ∀ x, ∑ k, ‖V x k‖ ^ 2 ≤ B)
    (hY : ∀ x, ‖Y x‖ ≤ R) (hY' : ∀ x, ‖Y' x‖ ≤ R) {a : ℕ}
    (P : Fin a → X × X) (δ : Fin a → ℝ) (hδ : ∀ i, ‖Y (P i).1 - Y' (P i).1‖ ≤ δ i) :
    ‖pairProd c V Y P - pairProd c V Y' P‖ ≤ (R * √B) ^ a * (√B * ∑ i, δ i) := by
  rw [Finset.mul_sum]
  refine ce_prod_diff ce_norm_one_le hRB _ _ _ (fun i => ?_) (fun i => ?_) fun i => ?_
  · exact (norm_mul_le _ _).trans (mul_le_mul (hY _) (ce_fld_norm hc _ (hV _)) (norm_nonneg _) hR)
  · exact (norm_mul_le _ _).trans (mul_le_mul (hY' _) (ce_fld_norm hc _ (hV _)) (norm_nonneg _) hR)
  · rw [← sub_mul, mul_comm √B]
    exact (norm_mul_le _ _).trans (mul_le_mul (hδ i) (ce_fld_norm hc _ (hV _)) (norm_nonneg _)
      ((norm_nonneg _).trans (hδ i)))

end pairs

/-- Coordinates of two finite families of vectors in an orthonormal basis of their span. -/
theorem ce_coords {X h : Type} [Finite X] [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    (uh vh : X → h) : ∃ (d : ℕ) (uu vv : X → Fin d → ℂ),
    (∀ x y, ∑ i, uu x i * vv y i = ⟪vh y, uh x⟫) ∧
    (∀ x, ∑ i, ‖uu x i‖ ^ 2 = ‖uh x‖ ^ 2) ∧ (∀ x, ∑ i, ‖vv x i‖ ^ 2 = ‖vh x‖ ^ 2) ∧
    (∀ f : Fin d → ℂ, ∃ g : h, ‖g‖ ^ 2 = ∑ i, ‖f i‖ ^ 2 ∧
      ∀ z, ∑ i, uu z i * f i = ⟪g, uh z⟫) ∧
    (∀ f : Fin d → ℂ, ∃ g : h, ‖g‖ ^ 2 = ∑ i, ‖f i‖ ^ 2 ∧
      ∀ z, ∑ i, vv z i * f i = ⟪vh z, g⟫) := by
  classical
  let S : Submodule ℂ h := Submodule.span ℂ (Set.range uh ∪ Set.range vh)
  have : FiniteDimensional ℂ S :=
    FiniteDimensional.span_of_finite ℂ ((Set.finite_range uh).union (Set.finite_range vh))
  let b := stdOrthonormalBasis ℂ S
  have hu : ∀ x, uh x ∈ S := fun x => Submodule.subset_span (Or.inl ⟨x, rfl⟩)
  have hv : ∀ x, vh x ∈ S := fun x => Submodule.subset_span (Or.inr ⟨x, rfl⟩)
  let u' : X → S := fun x => ⟨uh x, hu x⟩
  let v' : X → S := fun x => ⟨vh x, hv x⟩
  have hg : ∀ f : Fin (Module.finrank ℂ S) → ℂ, ‖∑ i, f i • b i‖ ^ 2 = ∑ i, ‖f i‖ ^ 2 := by
    intro f
    rw [← b.sum_sq_norm_inner_right]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [b.orthonormal.inner_right_fintype]
  refine ⟨Module.finrank ℂ S, fun x i => ⟪b i, u' x⟫, fun y i => ⟪v' y, b i⟫, ?_, ?_, ?_, ?_, ?_⟩
  · intro x y
    have := b.sum_inner_mul_inner (v' y) (u' x)
    rw [Submodule.coe_inner] at this
    rw [← this]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  · intro x
    exact b.sum_sq_norm_inner_right (u' x)
  · intro x
    exact b.sum_sq_norm_inner_left (v' x)
  · intro f
    refine ⟨((∑ i, (starRingEnd ℂ (f i)) • b i : S) : h), ?_, fun z => ?_⟩
    · rw [Submodule.norm_coe, hg]
      simp
    · have : (⟪((∑ i, (starRingEnd ℂ (f i)) • b i : S) : h), uh z⟫ : ℂ) =
        ⟪(∑ i, (starRingEnd ℂ (f i)) • b i : S), u' z⟫ := rfl
      rw [this, sum_inner]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [inner_smul_left, Complex.conj_conj, mul_comm]
  · intro f
    refine ⟨((∑ i, f i • b i : S) : h), ?_, fun z => ?_⟩
    · rw [Submodule.norm_coe, hg]
    · have : (⟪vh z, ((∑ i, f i • b i : S) : h)⟫ : ℂ) =
        ⟪v' z, (∑ i, f i • b i : S)⟫ := rfl
      rw [this, inner_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [inner_smul_right, mul_comm]

/-- A determinant over a sum type with an empty second component. -/
theorem ce_det_elim0 {X : Type} (C : X → X → ℂ) {a : ℕ} (P : Fin a → X × X) (z : Fin 0 → X) :
    Matrix.det (Matrix.of fun i j =>
      C (Sum.elim (fun i => (P i).1) z i) (Sum.elim (fun i => (P i).2) z j)) =
    Matrix.det (Matrix.of fun i j => C (P i).1 (P j).2) := by
  rw [← Matrix.det_submatrix_equiv_self (Equiv.sumEmpty (Fin a) (Fin 0)).symm]
  rfl

theorem ce_Udet_zero {X : Type} [Fintype X] (C : X → X → ℂ) {a b : ℕ}
    (P : Fin a → X × X) (Q : Fin b → X × X) :
    Udet C 0 P Q = Matrix.det (Matrix.of fun i j => C (P i).1 (P j).2) *
      Matrix.det (Matrix.of fun i j => C (Q i).1 (Q j).2) := by
  unfold Udet
  rw [tsum_eq_single 0]
  · rw [Fintype.sum_unique]
    simp only [Finset.univ_eq_empty, Finset.prod_empty, one_mul, Nat.factorial_zero, Nat.cast_one,
      div_one]
    rw [ce_det_elim0, ce_det_elim0]
  · intro n hn
    rw [Finset.sum_eq_zero, mul_zero]
    intro z _
    obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hn
    rw [Finset.prod_eq_zero (Finset.mem_univ 0) rfl, zero_mul]

/-- Gram bound for determinants. -/
theorem gram_bound {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]
    (β : ℝ) (hβ : 0 ≤ β) {ι : Type} [Fintype ι] [DecidableEq ι] (u v : ι → h)
    (hu : ∀ i, ‖u i‖ ^ 2 ≤ β) (hv : ∀ i, ‖v i‖ ^ 2 ≤ β) :
    ‖Matrix.det (Matrix.of fun i j => (⟪v j, u i⟫ : ℂ))‖ ≤ (2 * β) ^ Fintype.card ι := by
  obtain ⟨d, uu, vv, hC, hnu, hnv, -, -⟩ := ce_coords u v
  obtain ⟨κ, _, _, H, _, _, _, c, Ω, U, V, hc, hΩ, hU, hV, -, -, hs⟩ := model_exists uu vv 1 le_rfl
  obtain ⟨W, Y, Y', hW, hY, hY0, -, -, hUd⟩ := hs 0
  have hW1 : ‖W‖ ≤ 1 := by
    have := hW β hβ (fun x => (hnu x).trans_le (hu x)) (fun x => (hnv x).trans_le (hv x))
    simpa using this
  have hY1 : ∀ x, ‖Y 1 x‖ ≤ √(2 * β) := by
    intro x
    have h1 : Y 1 x = fld c (U 1 x) := by
      rw [hY.step 0 x]
      simp
    rw [h1]
    refine ce_fld_norm hc _ ((hU 1 x).trans ?_)
    rw [hnu]
    linarith [hu x]
  have hV1 : ∀ x, ∑ k, ‖V 1 x k‖ ^ 2 ≤ 2 * β := by
    intro x
    refine (hV 1 x).trans ?_
    rw [hnv]
    linarith [hv x]
  let e := Fintype.equivFin ι
  have h2 := (hUd (Fintype.card ι) 0 (fun i => (e.symm i, e.symm i)) Fin.elim0).1
  have h3 : pairProd c (V (1 - 1)) (Y (1 - 1)) (Fin.elim0 : Fin 0 → ι × ι) = 1 := by
    simp [pairProd]
  rw [ce_Udet_zero, h3] at h2
  have h4 : Matrix.det (Matrix.of fun i j : Fin (Fintype.card ι) =>
      (∑ k, uu (e.symm i) k * vv (e.symm j) k)) =
      Matrix.det (Matrix.of fun i j => (⟪v j, u i⟫ : ℂ)) := by
    rw [← Matrix.det_submatrix_equiv_self e.symm]
    congr 1
    ext i j
    simp only [Matrix.of_apply, Matrix.submatrix_apply]
    exact hC _ _
  rw [Matrix.det_fin_zero, mul_one] at h2
  rw [← h4, h2]
  have h5 : ‖W (pairProd c (V 1) (Y 1) (fun i => (e.symm i, e.symm i))
      ((1 : H →L[ℂ] H) Ω))‖ ≤ (2 * β) ^ Fintype.card ι := by
    have h6 := ce_pair_norm hc (Real.sqrt_nonneg _) hV1 hY1 (fun i => (e.symm i, e.symm i))
    rw [Real.mul_self_sqrt (by linarith)] at h6
    calc _ ≤ ‖W‖ * ‖pairProd c (V 1) (Y 1) (fun i => (e.symm i, e.symm i))
          ((1 : H →L[ℂ] H) Ω)‖ := W.le_opNorm _
      _ ≤ 1 * ((2 * β) ^ Fintype.card ι * ‖(1 : H →L[ℂ] H) Ω‖) := by
          refine mul_le_mul hW1 ?_ (norm_nonneg _) zero_le_one
          exact (ContinuousLinearMap.le_opNorm _ _).trans
            (mul_le_mul_of_nonneg_right h6 (norm_nonneg _))
      _ = _ := by
          have : (1 : H →L[ℂ] H) Ω = Ω := rfl
          rw [this, hΩ]
          ring
  refine (norm_inner_le_norm _ _).trans ?_
  rw [hΩ, one_mul]
  exact h5

end

end FLP

/-! ### Part Cell2 -/

/-! The combinatorial identity behind the lower bound on the partition function. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

section comb

variable {X : Type} (C : X → X → ℂ) (s : X → ℂ)

/-- The determinant of the covariance on a tuple of points. -/
def ce_D {N : ℕ} (y : Fin N → X) : ℂ := Matrix.det (Matrix.of fun i j => C (y i) (y j))

theorem ce_D_zero [Fintype X] {N : ℕ} (hN : Fintype.card X < N) (y : Fin N → X) :
    ce_D C y = 0 := by
  obtain ⟨i, j, hij, h⟩ := Fintype.exists_ne_map_eq_of_card_lt y (by simpa using hN)
  refine Matrix.det_zero_of_row_eq hij ?_
  ext k
  simp [h]

theorem ce_D_append {n k : ℕ} (z : Fin n → X) (z' : Fin k → X) :
    Matrix.det (Matrix.of fun i j => C (Sum.elim z z' i) (Sum.elim z z' j)) =
      ce_D C (Fin.append z z') := by
  unfold ce_D
  rw [← Matrix.det_submatrix_equiv_self (finSumFinEquiv (m := n) (n := k))]
  congr 1
  ext i j
  rw [Matrix.submatrix_apply, Matrix.of_apply, Matrix.of_apply, ← Fin.append_comp_sumElim]
  have h : ∀ i : Fin n ⊕ Fin k, finSumFinEquiv i = Sum.elim (Fin.castAdd k) (Fin.natAdd n) i := by
    rintro (i | i) <;> simp
  rw [h, h]
  rfl

variable [Fintype X]

/-- The sum of all contributions with `N` vertices. -/
def ce_A (N : ℕ) : ℂ := ∑ y : Fin N → X, (∏ i, s (y i)) * (ce_D C y * ce_D C y)

theorem ce_A_zero {N : ℕ} (hN : Fintype.card X < N) : ce_A C s N = 0 := by
  unfold ce_A
  refine Finset.sum_eq_zero fun y _ => ?_
  rw [ce_D_zero C hN]
  simp

theorem ce_A_nil : ce_A C s 0 = 1 := by
  unfold ce_A ce_D
  simp

theorem ce_Udet_diag {n : ℕ} (z : Fin n → X) :
    Udet C s (fun i => (z i, z i)) (fun i => (z i, z i)) =
      ∑ k ∈ Finset.range (Fintype.card X + 1), (1 / (k ! : ℂ)) * ∑ z' : Fin k → X,
        (∏ i, s (z' i)) * (ce_D C (Fin.append z z') * ce_D C (Fin.append z z')) := by
  unfold Udet
  rw [tsum_eq_sum (s := Finset.range (Fintype.card X + 1))]
  · refine Finset.sum_congr rfl fun k _ => ?_
    congr 1
    refine Finset.sum_congr rfl fun z' _ => ?_
    rw [← ce_D_append]
  · intro k hk
    rw [Finset.mem_range, not_lt] at hk
    rw [Finset.sum_eq_zero, mul_zero]
    intro z' _
    have := ce_D_append C z z'
    rw [ce_D_zero C (by omega)] at this
    simp only [this, mul_zero]

theorem ce_A_add (n k : ℕ) :
    ∑ z : Fin n → X, (∏ i, s (z i)) * ∑ z' : Fin k → X,
        (∏ i, s (z' i)) * (ce_D C (Fin.append z z') * ce_D C (Fin.append z z')) =
      ce_A C s (n + k) := by
  unfold ce_A
  rw [← (Fin.appendEquiv (α := X) n k).sum_comp, Fintype.sum_prod_type]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun z' _ => ?_
  have h : (Fin.appendEquiv (α := X) n k) (z, z') = Fin.append z z' := rfl
  rw [h, Fin.prod_univ_add]
  simp only [Fin.append_left, Fin.append_right]
  ring

theorem ce_exp_cancel {N : ℕ} (hN : N ≠ 0) :
    ∑ k ∈ Finset.range (N + 1), ((-1 : ℂ) ^ k / (k ! : ℂ)) * (1 / ((N - k)! : ℂ)) = 0 := by
  have h1 := Int.alternating_sum_range_choose_of_ne hN
  have h2 : (∑ m ∈ Finset.range (N + 1), ((-1 : ℂ) ^ m * (N.choose m : ℂ))) = 0 := by
    exact_mod_cast h1
  have h3 : ∑ k ∈ Finset.range (N + 1), ((-1 : ℂ) ^ k / (k ! : ℂ)) * (1 / ((N - k)! : ℂ)) =
      (1 / (N ! : ℂ)) * ∑ m ∈ Finset.range (N + 1), ((-1 : ℂ) ^ m * (N.choose m : ℂ)) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [Nat.cast_choose ℂ (by simpa [Nat.lt_succ_iff] using hk)]
    have a1 : (N ! : ℂ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero N
    have a2 : (k ! : ℂ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero k
    have a3 : ((N - k)! : ℂ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero (N - k)
    field_simp
  rw [h3, h2, mul_zero]

theorem ce_double_sum (f : ℕ → ℂ) (M : ℕ) (hf : ∀ N, M < N → f N = 0) :
    ∑ n ∈ Finset.range (M + 1), ∑ k ∈ Finset.range (M + 1),
      ((-1 : ℂ) ^ n / (n ! : ℂ)) * (1 / (k ! : ℂ)) * f (n + k) = f 0 := by
  have h1 : ∀ n ∈ Finset.range (M + 1), ∑ k ∈ Finset.range (M + 1),
      ((-1 : ℂ) ^ n / (n ! : ℂ)) * (1 / (k ! : ℂ)) * f (n + k) =
      ∑ k ∈ Finset.range (M + 1 - n),
      ((-1 : ℂ) ^ n / (n ! : ℂ)) * (1 / (k ! : ℂ)) * f (n + k) := by
    intro n _
    symm
    refine Finset.sum_subset (Finset.range_mono (Nat.sub_le _ _)) fun k _ hk => ?_
    rw [Finset.mem_range, not_lt] at hk
    rw [hf (n + k) (by omega), mul_zero]
  rw [Finset.sum_congr rfl h1]
  rw [← Finset.sum_range_diag_flip (M + 1)
    (fun n k => ((-1 : ℂ) ^ n / (n ! : ℂ)) * (1 / (k ! : ℂ)) * f (n + k))]
  rw [Finset.sum_eq_single 0]
  · simp
  · intro N _ hN
    have : ∀ k ∈ Finset.range (N + 1), ((-1 : ℂ) ^ k / (k ! : ℂ)) * (1 / ((N - k)! : ℂ)) *
        f (k + (N - k)) = ((-1 : ℂ) ^ k / (k ! : ℂ)) * (1 / ((N - k)! : ℂ)) * f N := by
      intro k hk
      rw [Finset.mem_range] at hk
      rw [show k + (N - k) = N by omega]
    rw [Finset.sum_congr rfl this, ← Finset.sum_mul, ce_exp_cancel hN, zero_mul]
  · intro h
    exact absurd (Finset.mem_range.2 (Nat.succ_pos M)) h

/-- The identity `∑ n, (-1)^n / n! ∑ z, ∏ s (z i) ⟨∏ densities at z⟩ = 1`. -/
theorem ce_unit :
    ∑ n ∈ Finset.range (Fintype.card X + 1), ((-1 : ℂ) ^ n / (n ! : ℂ)) *
      ∑ z : Fin n → X, (∏ i, s (z i)) *
        Udet C s (fun i => (z i, z i)) (fun i => (z i, z i)) = 1 := by
  refine Eq.trans ?_ (ce_A_nil C s)
  refine Eq.trans ?_ (ce_double_sum (ce_A C s) (Fintype.card X) fun N hN => ce_A_zero C s hN)
  refine Finset.sum_congr rfl fun n _ => ?_
  have h1 : ∑ z : Fin n → X, (∏ i, s (z i)) *
        Udet C s (fun i => (z i, z i)) (fun i => (z i, z i)) =
      ∑ k ∈ Finset.range (Fintype.card X + 1), (1 / (k ! : ℂ)) * ce_A C s (n + k) := by
    have : ∀ z : Fin n → X, (∏ i, s (z i)) *
        Udet C s (fun i => (z i, z i)) (fun i => (z i, z i)) =
        ∑ k ∈ Finset.range (Fintype.card X + 1), (1 / (k ! : ℂ)) * ((∏ i, s (z i)) *
          ∑ z' : Fin k → X,
          (∏ i, s (z' i)) * (ce_D C (Fin.append z z') * ce_D C (Fin.append z z'))) := by
      intro z
      rw [ce_Udet_diag, Finset.mul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      ring
    rw [Finset.sum_congr rfl fun z _ => this z, Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← Finset.mul_sum, ce_A_add]
  rw [h1, Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  ring

/-- Lower bound on the partition function from an upper bound on normalized expectations. -/
theorem ce_lower {R : ℝ} (Z : ℂ)
    (h : ∀ (n : ℕ) (z : Fin n → X),
      ‖Udet C s (fun i => (z i, z i)) (fun i => (z i, z i))‖ ≤ R ^ (n + n) * ‖Z‖) :
    1 ≤ Real.exp (R ^ 2 * ∑ x, ‖s x‖) * ‖Z‖ := by
  have h1 : ‖∑ n ∈ Finset.range (Fintype.card X + 1), ((-1 : ℂ) ^ n / (n ! : ℂ)) *
      ∑ z : Fin n → X, (∏ i, s (z i)) *
        Udet C s (fun i => (z i, z i)) (fun i => (z i, z i))‖ = 1 := by
    rw [ce_unit, norm_one]
  rw [← h1]
  have h2 : ∀ n ∈ Finset.range (Fintype.card X + 1), ‖((-1 : ℂ) ^ n / (n ! : ℂ)) *
      ∑ z : Fin n → X, (∏ i, s (z i)) *
        Udet C s (fun i => (z i, z i)) (fun i => (z i, z i))‖ ≤
      (R ^ 2 * ∑ x, ‖s x‖) ^ n / (n ! : ℝ) * ‖Z‖ := by
    intro n _
    have h3 : ‖∑ z : Fin n → X, (∏ i, s (z i)) *
        Udet C s (fun i => (z i, z i)) (fun i => (z i, z i))‖ ≤
        (∑ x, ‖s x‖) ^ n * (R ^ (n + n) * ‖Z‖) := by
      rw [Fintype.sum_pow, Finset.sum_mul]
      refine norm_sum_le_of_le _ fun z _ => ?_
      rw [norm_mul, norm_prod]
      exact mul_le_mul_of_nonneg_left (h n z) (Finset.prod_nonneg fun i _ => norm_nonneg _)
    have h4 : ‖((-1 : ℂ) ^ n / (n ! : ℂ))‖ = 1 / (n ! : ℝ) := by
      rw [norm_div, norm_pow, norm_neg, norm_one, one_pow]
      simp
    rw [norm_mul, h4]
    calc _ ≤ 1 / (n ! : ℝ) * ((∑ x, ‖s x‖) ^ n * (R ^ (n + n) * ‖Z‖)) :=
          mul_le_mul_of_nonneg_left h3 (by positivity)
      _ = _ := by
          rw [mul_pow, ← pow_mul, two_mul]
          ring
  refine (norm_sum_le_of_le _ h2).trans ?_
  rw [← Finset.sum_mul]
  refine mul_le_mul_of_nonneg_right (Real.sum_le_exp_of_nonneg ?_ _) (norm_nonneg _)
  exact mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun x _ => norm_nonneg _)

end comb

end

end FLP

/-! ### Part Cell3 -/

/-! Consequences of the operator model for the finite system. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

section ops

variable {X κ : Type} [Fintype κ] [DecidableEq κ] {H : Type} [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H]

theorem ce_two_sqrt {B : ℝ} (hB : 1 ≤ B) : 2 * √B * √B = 2 * B := by
  rw [mul_assoc, Real.mul_self_sqrt (by linarith)]

/-- Norm of a product of two pair products applied to a vector. -/
theorem ce_two_norm {c : κ → H →L[ℂ] H} (hc : IsCAR c) {V V₁ : X → κ → ℂ}
    {Y Y₁ : X → H →L[ℂ] H} {B : ℝ} (hB : 1 ≤ B) (hV : ∀ x, ∑ k, ‖V x k‖ ^ 2 ≤ B)
    (hV₁ : ∀ x, ∑ k, ‖V₁ x k‖ ^ 2 ≤ B) (hY : ∀ x, ‖Y x‖ ≤ 2 * √B) (hY₁ : ∀ x, ‖Y₁ x‖ ≤ 2 * √B)
    {a b : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X) (η : H) :
    ‖pairProd c V Y P (pairProd c V₁ Y₁ Q η)‖ ≤ (2 * B) ^ (a + b) * ‖η‖ := by
  have h1 := ce_pair_norm hc (R := 2 * √B) (by positivity) hV hY P
  have h2 := ce_pair_norm hc (R := 2 * √B) (by positivity) hV₁ hY₁ Q
  rw [ce_two_sqrt hB] at h1 h2
  calc _ ≤ ‖pairProd c V Y P‖ * (‖pairProd c V₁ Y₁ Q‖ * ‖η‖) :=
        (ContinuousLinearMap.le_opNorm _ _).trans
          (mul_le_mul_of_nonneg_left (ContinuousLinearMap.le_opNorm _ _) (norm_nonneg _))
    _ ≤ (2 * B) ^ a * ((2 * B) ^ b * ‖η‖) := by
        refine mul_le_mul h1 (mul_le_mul_of_nonneg_right h2 (norm_nonneg _)) (by positivity)
          (by positivity)
    _ = _ := by rw [pow_add]; ring

/-- Difference of two such expressions. -/
theorem ce_two_diff {c : κ → H →L[ℂ] H} (hc : IsCAR c) {V V₁ : X → κ → ℂ}
    {Y Y₁ Y' Y₁' : X → H →L[ℂ] H} {B : ℝ} (hB : 1 ≤ B) (hV : ∀ x, ∑ k, ‖V x k‖ ^ 2 ≤ B)
    (hV₁ : ∀ x, ∑ k, ‖V₁ x k‖ ^ 2 ≤ B) (hY : ∀ x, ‖Y x‖ ≤ 2 * √B) (hY₁ : ∀ x, ‖Y₁ x‖ ≤ 2 * √B)
    (hY' : ∀ x, ‖Y' x‖ ≤ 2 * √B) (hY₁' : ∀ x, ‖Y₁' x‖ ≤ 2 * √B) (δ : X → ℝ)
    (hδ : ∀ x, ‖Y x - Y' x‖ ≤ δ x) (hδ₁ : ∀ x, ‖Y₁ x - Y₁' x‖ ≤ δ x)
    {a b : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X) (η : H) :
    ‖pairProd c V Y P (pairProd c V₁ Y₁ Q η) - pairProd c V Y' P (pairProd c V₁ Y₁' Q η)‖ ≤
      (2 * B) ^ (a + b) * (√B * (∑ i, δ (P i).1 + ∑ i, δ (Q i).1)) * ‖η‖ := by
  have hB1 : 1 ≤ 2 * √B * √B := by rw [ce_two_sqrt hB]; linarith
  have h1 := ce_pair_norm hc (R := 2 * √B) (by positivity) hV hY' P
  have h2 := ce_pair_norm hc (R := 2 * √B) (by positivity) hV₁ hY₁ Q
  have h3 := ce_pair_diff hc (R := 2 * √B) (by positivity) hB1 hV hY hY' P (fun i => δ (P i).1)
    fun i => hδ _
  have h4 := ce_pair_diff hc (R := 2 * √B) (by positivity) hB1 hV₁ hY₁ hY₁' Q
    (fun i => δ (Q i).1) fun i => hδ₁ _
  rw [ce_two_sqrt hB] at h1 h2 h3 h4
  have hδ0 : ∀ x, 0 ≤ δ x := fun x => (norm_nonneg _).trans (hδ x)
  have hs1 : 0 ≤ ∑ i, δ (P i).1 := Finset.sum_nonneg fun i _ => hδ0 _
  have hs2 : 0 ≤ ∑ i, δ (Q i).1 := Finset.sum_nonneg fun i _ => hδ0 _
  have e : pairProd c V Y P (pairProd c V₁ Y₁ Q η) - pairProd c V Y' P (pairProd c V₁ Y₁' Q η) =
      (pairProd c V Y P - pairProd c V Y' P) (pairProd c V₁ Y₁ Q η) +
      pairProd c V Y' P ((pairProd c V₁ Y₁ Q - pairProd c V₁ Y₁' Q) η) := by
    simp only [sub_apply, map_sub]
    abel
  rw [e]
  have b1 : ‖(pairProd c V Y P - pairProd c V Y' P) (pairProd c V₁ Y₁ Q η)‖ ≤
      ((2 * B) ^ a * (√B * ∑ i, δ (P i).1)) * ((2 * B) ^ b * ‖η‖) := by
    refine (ContinuousLinearMap.le_opNorm _ _).trans (mul_le_mul h3 ?_ (norm_nonneg _)
      (by positivity))
    exact (ContinuousLinearMap.le_opNorm _ _).trans
      (mul_le_mul_of_nonneg_right h2 (norm_nonneg _))
  have b2 : ‖pairProd c V Y' P ((pairProd c V₁ Y₁ Q - pairProd c V₁ Y₁' Q) η)‖ ≤
      (2 * B) ^ a * (((2 * B) ^ b * (√B * ∑ i, δ (Q i).1)) * ‖η‖) := by
    refine (ContinuousLinearMap.le_opNorm _ _).trans (mul_le_mul h1 ?_ (norm_nonneg _)
      (by positivity))
    exact (ContinuousLinearMap.le_opNorm _ _).trans
      (mul_le_mul_of_nonneg_right h4 (norm_nonneg _))
  calc _ ≤ _ := norm_add_le _ _
    _ ≤ _ := add_le_add b1 b2
    _ = _ := by rw [pow_add]; ring

end ops

/-- Hypotheses on two finite families of vectors, weights and covariance. -/
structure ce_Hyp {X h : Type} [Fintype X] [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    (B T : ℝ) (m : ℕ) (ε : X → ℝ) (u v : X → h) (w : X → X → ℝ) : Prop where
  eps_nonneg : ∀ x, 0 ≤ ε x
  norm_u : ∀ x, 2 * ‖u x‖ ^ 2 ≤ B
  norm_v : ∀ x, 2 * ‖v x‖ ^ 2 ≤ B
  dual_u : ∀ g : h, ∑ z, ε z * ‖(⟪g, u z⟫ : ℂ)‖ ^ 2 ≤ B / (2 * T) * ‖g‖ ^ 2
  dual_v : ∀ g : h, ∑ z, ε z * ‖(⟪v z, g⟫ : ℂ)‖ ^ 2 ≤ B / (2 * T) * ‖g‖ ^ 2
  C_op : ∀ f : X → ℂ, ∑ x, ε x * ‖∑ z, (ε z : ℂ) * ⟪v z, u x⟫ * f z‖ ^ 2 ≤
    (B / T) ^ 2 * ∑ z, ε z * ‖f z‖ ^ 2
  C_row : ∀ x, ∑ z, ε z * ‖(⟪v z, u x⟫ : ℂ)‖ ^ 2 ≤ B / √T
  w_pos : ∀ x z, 0 < w x z
  w_op : ∀ x₀, ∀ f : X → ℂ, ∑ x, ε x * w x₀ x ^ 2 * ‖∑ z, (ε z : ℂ) * ⟪v z, u x⟫ * f z‖ ^ 2 ≤
    (B / T) ^ 2 * ∑ z, ε z * w x₀ z ^ 2 * ‖f z‖ ^ 2
  w_row : ∀ x₀, ∑ z, ε z * ‖(⟪v z, u x₀⟫ : ℂ)‖ ^ 2 / w x₀ z ^ 2 ≤ B / T ^ m
  w_sum : ∀ x₀, ∑ z, ε z * w x₀ z ^ 2 ≤ B / T ^ m

/-- The covariance of two families of vectors. -/
def ce_C {X h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] (u v : X → h) (x y : X) : ℂ :=
  ⟪v y, u x⟫

section model

variable {X h : Type} [Fintype X] [NormedAddCommGroup h] [InnerProductSpace ℂ h]
  {B T : ℝ} {m : ℕ} {ε : X → ℝ} {u v : X → h} {w : X → X → ℝ}

theorem ce_chainHyp (hy : ce_Hyp B T m ε u v w) (hT : 0 < T) (hB : 0 ≤ B) {d : ℕ}
    {uu vv : X → Fin d → ℂ}
    (hnu : ∀ x, ∑ i, ‖uu x i‖ ^ 2 = ‖u x‖ ^ 2) (hnv : ∀ x, ∑ i, ‖vv x i‖ ^ 2 = ‖v x‖ ^ 2)
    (hfu : ∀ f : Fin d → ℂ, ∃ g : h, ‖g‖ ^ 2 = ∑ i, ‖f i‖ ^ 2 ∧
      ∀ z, ∑ i, uu z i * f i = ⟪g, u z⟫)
    (hfv : ∀ f : Fin d → ℂ, ∃ g : h, ‖g‖ ^ 2 = ∑ i, ‖f i‖ ^ 2 ∧
      ∀ z, ∑ i, vv z i * f i = ⟪v z, g⟫)
    {κ : Type} [Fintype κ] {U V : ℕ → X → κ → ℂ}
    (hU : ∀ j x, ∑ k, ‖U j x k‖ ^ 2 ≤ 2 * ∑ i, ‖uu x i‖ ^ 2)
    (hV : ∀ j x, ∑ k, ‖V j x k‖ ^ 2 ≤ 2 * ∑ i, ‖vv x i‖ ^ 2)
    (hUop : ∀ (S : ℝ) (ε : X → ℝ), 0 ≤ S →
        (∀ f : Fin d → ℂ, ∑ z, ε z * ‖∑ i, uu z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2) →
        ∀ j (f : κ → ℂ), ∑ z, ε z * ‖∑ k, U j z k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2)
    (hVop : ∀ (S : ℝ) (ε : X → ℝ), 0 ≤ S →
        (∀ f : Fin d → ℂ, ∑ z, ε z * ‖∑ i, vv z i * f i‖ ^ 2 ≤ S * ∑ i, ‖f i‖ ^ 2) →
        ∀ j (f : κ → ℂ), ∑ z, ε z * ‖∑ k, V j z k * f k‖ ^ 2 ≤ 2 * S * ∑ k, ‖f k‖ ^ 2) :
    ChainHyp B T m ε (ce_C u v) w U V where
  eps_nonneg := hy.eps_nonneg
  U_norm j x := by
    refine (hU j x).trans ?_
    rw [hnu]
    exact hy.norm_u x
  V_norm j x := by
    refine (hV j x).trans ?_
    rw [hnv]
    exact hy.norm_v x
  U_op j f := by
    have h1 : B / T = 2 * (B / (2 * T)) := by field_simp
    rw [h1]
    refine hUop _ _ (by positivity) (fun f => ?_) j f
    obtain ⟨g, hg, hz⟩ := hfu f
    rw [← hg]
    simp only [hz]
    exact hy.dual_u g
  V_op j f := by
    have h1 : B / T = 2 * (B / (2 * T)) := by field_simp
    rw [h1]
    refine hVop _ _ (by positivity) (fun f => ?_) j f
    obtain ⟨g, hg, hz⟩ := hfv f
    rw [← hg]
    simp only [hz]
    exact hy.dual_v g
  C_op := hy.C_op
  C_row := hy.C_row
  w_pos := hy.w_pos
  w_op := hy.w_op
  w_row := hy.w_row
  w_sum := hy.w_sum

/-- The start of the chain may be replaced by zero. -/
theorem ce_chainHyp_update {κ : Type} [Fintype κ] {C : X → X → ℂ} {U V : ℕ → X → κ → ℂ}
    (hB : 0 ≤ B) (hT : 0 < T)
    (hy : ChainHyp B T m ε C w U V) : ChainHyp B T m ε C w (Function.update U 0 0) V where
  eps_nonneg := hy.eps_nonneg
  U_norm j x := by
    rcases Nat.eq_zero_or_pos j with rfl | hj
    · simpa using hB
    · rw [Function.update_of_ne hj.ne']
      exact hy.U_norm j x
  V_norm := hy.V_norm
  U_op j f := by
    rcases Nat.eq_zero_or_pos j with rfl | hj
    · simp only [Function.update_self, Pi.zero_apply, zero_mul, Finset.sum_const_zero, norm_zero]
      have : 0 ≤ B / T * ∑ k, ‖f k‖ ^ 2 := by positivity
      simpa using this
    · rw [Function.update_of_ne hj.ne']
      exact hy.U_op j f
  V_op := hy.V_op
  C_op := hy.C_op
  C_row := hy.C_row
  w_pos := hy.w_pos
  w_op := hy.w_op
  w_row := hy.w_row
  w_sum := hy.w_sum

theorem ce_isChain_update {κ H : Type} [Fintype κ] [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    {c : κ → H →L[ℂ] H} {C : X → X → ℂ} {s : X → ℂ} {U V : ℕ → X → κ → ℂ}
    {Y : ℕ → X → H →L[ℂ] H} (hY : IsChain c C s U V Y) :
    IsChain c C s (Function.update U 0 0) V Y where
  step j x := by
    rw [Function.update_of_ne (Nat.succ_ne_zero j)]
    exact hY.step j x
  anti := hY.anti

end model

/-- The weighted distance of two couplings, seen from the point `x₀`. -/
def ce_E {X : Type} [Fintype X] (ε : X → ℝ) (w : X → X → ℝ) (q q' : X → ℂ) (x₀ : X) : ℝ :=
  √(∑ z, ε z * w x₀ z ^ 2 * ‖q z - q' z‖ ^ 2)

/-- The comparison of the full expectation with the factorized one. -/
theorem ce_factor {X κ H : Type} [Fintype X] [Fintype κ] [DecidableEq κ] [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] [CompleteSpace H] {c : κ → H →L[ℂ] H} (hc : IsCAR c) {Ω : H}
    (hΩ : ‖Ω‖ = 1) {V : ℕ → X → κ → ℂ} {B : ℝ} (hB : 1 ≤ B)
    (hV : ∀ j x, ∑ k, ‖V j x k‖ ^ 2 ≤ B) {Y Y' : ℕ → X → H →L[ℂ] H}
    (hY : ∀ j x, ‖Y j x‖ ≤ 2 * √B) (hY' : ∀ j x, ‖Y' j x‖ ≤ 2 * √B) {K : ℝ} (hK : 0 ≤ K)
    (hd : ∀ j x, 1 ≤ j → ‖Y j x - Y' j x‖ ≤ K * (1 / 3) ^ j) (W : H →L[ℂ] H) {M : ℝ}
    (hW : ‖W‖ ≤ M) {J : ℕ} (hJ : 2 ≤ J) {a b : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X)
    {D Z : ℂ}
    (h1 : D = ⟪Ω, W (pairProd c (V J) (Y J) P (pairProd c (V (J - 1)) (Y (J - 1)) Q Ω))⟫)
    (h2 : ⟪Ω, W (pairProd c (V J) (Y' J) P (pairProd c (V (J - 1)) (Y' (J - 1)) Q Ω))⟫ =
      Z * ⟪Ω, pairProd c (V J) (Y' J) P (pairProd c (V (J - 1)) (Y' (J - 1)) Q Ω)⟫) :
    ‖D - Z * ⟪Ω, pairProd c (V J) (Y' J) P (pairProd c (V (J - 1)) (Y' (J - 1)) Q Ω)⟫‖ ≤
      (M * ((2 * B) ^ (a + b) * (√B * ((a + b) * K)))) * (1 / 3) ^ (J - 1) := by
  rw [← h2, h1, ← inner_sub_right, ← map_sub]
  refine (norm_inner_le_norm _ _).trans ?_
  rw [hΩ, one_mul]
  have hM : 0 ≤ M := (norm_nonneg _).trans hW
  have h3 := ce_two_diff hc hB (hV J) (hV (J - 1)) (hY J) (hY (J - 1)) (hY' J) (hY' (J - 1))
    (fun _ => K * (1 / 3) ^ (J - 1)) (fun x => (hd J x (by omega)).trans
      (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (by norm_num) (by norm_num) (Nat.sub_le J 1))
        hK)) (fun x => hd (J - 1) x (by omega)) P Q Ω
  refine (W.le_opNorm _).trans ((mul_le_mul hW h3 (norm_nonneg _) hM).trans (le_of_eq ?_))
  rw [hΩ]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  ring

theorem ce_model (B : ℝ) (hB : 1 ≤ B) (m : ℕ) :
    ∃ ϑ T₀ : ℝ, 0 < ϑ ∧ 0 < T₀ ∧ T₀ ≤ 1 ∧ ∀ T ∈ Set.Ioc 0 T₀, ∃ K : ℝ, 0 ≤ K ∧
    ∀ {X h : Type} [Fintype X] [DecidableEq X] [NormedAddCommGroup h] [InnerProductSpace ℂ h]
      (ε : X → ℝ) (u v : X → h) (w : X → X → ℝ), ce_Hyp B T m ε u v w →
      ∀ q q' : X → ℂ, (∀ z, ‖q z‖ ≤ ϑ * T) → (∀ z, ‖q' z‖ ≤ ϑ * T) →
      ∀ (a b : ℕ) (P : Fin a → X × X) (Q : Fin b → X × X), ∃ M : ℝ, ∀ J : ℕ, 2 ≤ J →
        ∃ σ σ' : ℂ, ‖σ‖ ≤ (2 * B) ^ (a + b) ∧
        ‖Udet (ce_C u v) (fun z => ε z * q z) P Q -
          Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
            (Fin.elim0 : Fin 0 → X × X) * σ‖ ≤ M * (1 / 3) ^ (J - 1) ∧
        ‖Udet (ce_C u v) (fun z => ε z * q' z) P Q -
          Udet (ce_C u v) (fun z => ε z * q' z) (Fin.elim0 : Fin 0 → X × X)
            (Fin.elim0 : Fin 0 → X × X) * σ'‖ ≤ M * (1 / 3) ^ (J - 1) ∧
        ‖σ - σ'‖ ≤ (2 * B) ^ (a + b) * (√B *
          (∑ i, K * ((1 / 3) ^ (J - 1) + ce_E ε w q q' (P i).1) +
            ∑ i, K * ((1 / 3) ^ (J - 1) + ce_E ε w q q' (Q i).1))) := by
  obtain ⟨ϑ₁, T₀, hϑ₁, hT₀, hT₁, hcb⟩ := chain_bound B hB m
  obtain ⟨ϑ₂, hϑ₂, hcd⟩ := chain_diff B hB m
  have hB0 : 0 ≤ B := by linarith
  refine ⟨min ϑ₁ ϑ₂, T₀, lt_min hϑ₁ hϑ₂, hT₀, hT₁, fun T hT => ?_⟩
  obtain ⟨K, hK, hcd⟩ := hcd T ⟨hT.1, hT.2.trans hT₁⟩
  refine ⟨K, hK, ?_⟩
  intro X h _ _ _ _ ε u v w hy q q' hq hq' a b P Q
  have hq1 : ∀ z, ‖q z‖ ≤ ϑ₁ * T := fun z =>
    (hq z).trans (mul_le_mul_of_nonneg_right (min_le_left _ _) hT.1.le)
  have hq2 : ∀ z, ‖q z‖ ≤ ϑ₂ * T := fun z =>
    (hq z).trans (mul_le_mul_of_nonneg_right (min_le_right _ _) hT.1.le)
  have hq1' : ∀ z, ‖q' z‖ ≤ ϑ₁ * T := fun z =>
    (hq' z).trans (mul_le_mul_of_nonneg_right (min_le_left _ _) hT.1.le)
  have hq2' : ∀ z, ‖q' z‖ ≤ ϑ₂ * T := fun z =>
    (hq' z).trans (mul_le_mul_of_nonneg_right (min_le_right _ _) hT.1.le)
  let s : X → ℂ := fun z => ε z * q z
  let s' : X → ℂ := fun z => ε z * q' z
  let M := Real.exp ((2 * B) ^ 2 * ∑ z, ‖s z‖)
  let M' := Real.exp ((2 * B) ^ 2 * ∑ z, ‖s' z‖)
  refine ⟨(M + M') * ((2 * B) ^ (a + b) * (√B * ((a + b) * K))), fun J hJ => ?_⟩
  obtain ⟨d, uu, vv, hC, hnu, hnv, hfu, hfv⟩ := ce_coords u v
  obtain ⟨κ, _, _, H, _, _, _, c, Ω, U, V, hc, hΩ, hU, hV, hUop, hVop, hs⟩ :=
    model_exists uu vv J (by omega)
  have hCH := ce_chainHyp hy hT.1 hB0 hnu hnv hfu hfv hU hV hUop hVop
  have hCH0 := ce_chainHyp_update hB0 hT.1 hCH
  have hCe : (fun x y => ∑ i, uu x i * vv y i) = ce_C u v := by
    funext x y
    exact hC x y
  rw [hCe] at hs
  obtain ⟨W, Y, Y', hW, hY, hY0, hY', hY0', hUd⟩ := hs s
  obtain ⟨W₂, Y₂, Y₂', hW₂, hY₂, hY₂0, hY₂', hY₂0', hUd₂⟩ := hs s'
  have hβu : ∀ x, ∑ i, ‖uu x i‖ ^ 2 ≤ B := fun x => by
    rw [hnu]
    linarith [hy.norm_u x, sq_nonneg ‖u x‖]
  have hβv : ∀ x, ∑ i, ‖vv x i‖ ^ 2 ≤ B := fun x => by
    rw [hnv]
    linarith [hy.norm_v x, sq_nonneg ‖v x‖]
  have bY : ∀ j x, ‖Y j x‖ ≤ 2 * √B := hcb T hT c hc ε (ce_C u v) w U V hCH q hq1 Y hY hY0
  have bY₂ : ∀ j x, ‖Y₂ j x‖ ≤ 2 * √B := hcb T hT c hc ε (ce_C u v) w U V hCH q' hq1' Y₂ hY₂ hY₂0
  have bY' : ∀ j x, ‖Y' j x‖ ≤ 2 * √B :=
    hcb T hT c hc ε (ce_C u v) w _ V hCH0 q hq1 Y' (ce_isChain_update hY') fun x => by
      rw [hY0' x]
      simp [fld]
  have bY₂' : ∀ j x, ‖Y₂' j x‖ ≤ 2 * √B :=
    hcb T hT c hc ε (ce_C u v) w _ V hCH0 q' hq1' Y₂' (ce_isChain_update hY₂') fun x => by
      rw [hY₂0' x]
      simp [fld]
  have dY : ∀ j x, 1 ≤ j → ‖Y j x - Y' j x‖ ≤ K * (1 / 3) ^ j := fun j x hj => by
    have := hcd c hc ε (ce_C u v) w U V hCH q q hq2 hq2 Y Y' hY hY' bY bY' j x hj
    simpa using this
  have dY₂ : ∀ j x, 1 ≤ j → ‖Y₂ j x - Y₂' j x‖ ≤ K * (1 / 3) ^ j := fun j x hj => by
    have := hcd c hc ε (ce_C u v) w U V hCH q' q' hq2' hq2' Y₂ Y₂' hY₂ hY₂' bY₂ bY₂' j x hj
    simpa using this
  have dd : ∀ j x, 1 ≤ j → ‖Y' j x - Y₂' j x‖ ≤ K * ((1 / 3) ^ j + ce_E ε w q q' x) :=
    fun j x hj => hcd c hc ε (ce_C u v) w U V hCH q q' hq2 hq2' Y' Y₂' hY' hY₂' bY' bY₂' j x hj
  have hVB : ∀ j x, ∑ k, ‖V j x k‖ ^ 2 ≤ B := hCH.V_norm
  have hM : 0 ≤ M := (Real.exp_pos _).le
  have hM' : 0 ≤ M' := (Real.exp_pos _).le
  refine ⟨⟪Ω, pairProd c (V J) (Y' J) P (pairProd c (V (J - 1)) (Y' (J - 1)) Q Ω)⟫,
    ⟪Ω, pairProd c (V J) (Y₂' J) P (pairProd c (V (J - 1)) (Y₂' (J - 1)) Q Ω)⟫, ?_, ?_, ?_, ?_⟩
  · refine (norm_inner_le_norm _ _).trans ?_
    rw [hΩ, one_mul]
    have := ce_two_norm hc hB (hVB J) (hVB (J - 1)) (bY' J) (bY' (J - 1)) P Q Ω
    rwa [hΩ, mul_one] at this
  · obtain ⟨h1, h2⟩ := hUd a b P Q
    exact ce_factor hc hΩ hB hVB bY bY' hK dY W ((hW B hB0 hβu hβv).trans
      (le_add_of_nonneg_right hM')) hJ P Q h1 h2
  · obtain ⟨h1, h2⟩ := hUd₂ a b P Q
    exact ce_factor hc hΩ hB hVB bY₂ bY₂' hK dY₂ W₂ ((hW₂ B hB0 hβu hβv).trans
      (le_add_of_nonneg_left hM)) hJ P Q h1 h2
  · rw [← inner_sub_right]
    refine (norm_inner_le_norm _ _).trans ?_
    rw [hΩ, one_mul]
    have h3 := ce_two_diff hc hB (hVB J) (hVB (J - 1)) (bY' J) (bY' (J - 1)) (bY₂' J)
      (bY₂' (J - 1)) (fun x => K * ((1 / 3) ^ (J - 1) + ce_E ε w q q' x))
      (fun x => (dd J x (by omega)).trans (mul_le_mul_of_nonneg_left (add_le_add_left
        (pow_le_pow_of_le_one (by norm_num) (by norm_num) (Nat.sub_le J 1)) _) hK))
      (fun x => dd (J - 1) x (by omega)) P Q Ω
    rwa [hΩ, mul_one] at h3

theorem ce_lim {x y M : ℝ} (h : ∀ J : ℕ, 2 ≤ J → x ≤ y + M * (1 / 3) ^ (J - 1)) : x ≤ y := by
  have h1 : Filter.Tendsto (fun n : ℕ => y + M * (1 / 3 : ℝ) ^ (n + 2 - 1)) Filter.atTop
      (nhds (y + M * 0)) := by
    refine Filter.Tendsto.const_add _ (Filter.Tendsto.const_mul _ ?_)
    exact (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)).comp
      (Filter.tendsto_add_atTop_nat 1)
  have h2 := ge_of_tendsto' h1 fun n => h (n + 2) (by omega)
  simpa using h2

/-- The finite system: lower bound on the partition function and dependence on the coupling. -/
theorem ce_finite (B : ℝ) (hB : 1 ≤ B) (m : ℕ) :
    ∃ ϑ T₀ : ℝ, 0 < ϑ ∧ 0 < T₀ ∧ T₀ ≤ 1 ∧ ∀ T ∈ Set.Ioc 0 T₀, ∃ K : ℝ, 0 ≤ K ∧
    ∀ {X h : Type} [Fintype X] [DecidableEq X] [NormedAddCommGroup h] [InnerProductSpace ℂ h]
      (ε : X → ℝ) (u v : X → h) (w : X → X → ℝ), ce_Hyp B T m ε u v w →
      ∀ q q' : X → ℂ, (∀ z, ‖q z‖ ≤ ϑ * T) → (∀ z, ‖q' z‖ ≤ ϑ * T) →
      1 ≤ Real.exp ((2 * B) ^ 2 * ∑ x, ‖(ε x : ℂ) * q x‖) *
        ‖Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
          (Fin.elim0 : Fin 0 → X × X)‖ ∧
      ∀ (a b : ℕ) (P : Fin a → X × X) (Q : Fin b → X × X),
        ‖Udet (ce_C u v) (fun z => ε z * q z) P Q /
            Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
              (Fin.elim0 : Fin 0 → X × X) -
          Udet (ce_C u v) (fun z => ε z * q' z) P Q /
            Udet (ce_C u v) (fun z => ε z * q' z) (Fin.elim0 : Fin 0 → X × X)
              (Fin.elim0 : Fin 0 → X × X)‖ ≤
        (2 * B) ^ (a + b) * (√B * (∑ i, K * ce_E ε w q q' (P i).1 +
          ∑ i, K * ce_E ε w q q' (Q i).1)) := by
  obtain ⟨ϑ, T₀, hϑ, hT₀, hT₁, hmod⟩ := ce_model B hB m
  refine ⟨ϑ, T₀, hϑ, hT₀, hT₁, fun T hT => ?_⟩
  obtain ⟨K, hK, hmod⟩ := hmod T hT
  refine ⟨K, hK, ?_⟩
  intro X h _ _ _ _ ε u v w hy q q' hq hq'
  have hZ : ∀ q : X → ℂ, (∀ z, ‖q z‖ ≤ ϑ * T) →
      1 ≤ Real.exp ((2 * B) ^ 2 * ∑ x, ‖(ε x : ℂ) * q x‖) *
        ‖Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
          (Fin.elim0 : Fin 0 → X × X)‖ := by
    intro q hq
    refine ce_lower (ce_C u v) (fun z => ε z * q z) (R := 2 * B) _ fun n z => ?_
    obtain ⟨M, hM⟩ := hmod ε u v w hy q q hq hq n n (fun i => (z i, z i)) (fun i => (z i, z i))
    refine ce_lim (M := M) fun J hJ => ?_
    obtain ⟨σ, σ', h1, h2, -, -⟩ := hM J hJ
    have h3 := norm_le_norm_add_norm_sub' (Udet (ce_C u v) (fun z => ε z * q z)
      (fun i => (z i, z i)) (fun i => (z i, z i)))
      (Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
            (Fin.elim0 : Fin 0 → X × X) * σ)
    refine h3.trans (add_le_add ?_ h2)
    rw [norm_mul, mul_comm]
    exact mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
  refine ⟨hZ q hq, fun a b P Q => ?_⟩
  have hne : ∀ q : X → ℂ, (∀ z, ‖q z‖ ≤ ϑ * T) →
      Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
          (Fin.elim0 : Fin 0 → X × X) ≠ 0 := by
    intro q hq h0
    have := hZ q hq
    rw [h0, norm_zero, mul_zero] at this
    linarith
  obtain ⟨M, hM⟩ := hmod ε u v w hy q q' hq hq' a b P Q
  have hZ1 := hne q hq
  have hZ2 := hne q' hq'
  set D := Udet (ce_C u v) (fun z => ε z * q z) P Q
  set D' := Udet (ce_C u v) (fun z => ε z * q' z) P Q
  set Z := Udet (ce_C u v) (fun z => ε z * q z) (Fin.elim0 : Fin 0 → X × X)
              (Fin.elim0 : Fin 0 → X × X)
  set Z' := Udet (ce_C u v) (fun z => ε z * q' z) (Fin.elim0 : Fin 0 → X × X)
              (Fin.elim0 : Fin 0 → X × X)
  refine ce_lim (M := M / ‖Z‖ + M / ‖Z'‖ + (2 * B) ^ (a + b) * (√B * (∑ _i : Fin a, K +
    ∑ _i : Fin b, K))) fun J hJ => ?_
  obtain ⟨σ, σ', -, h2, h3, h4⟩ := hM J hJ
  have e : D / Z - D' / Z' = (D - Z * σ) / Z + (σ - σ') - (D' - Z' * σ') / Z' := by
    field_simp
    ring
  have b1 : ‖(D - Z * σ) / Z‖ ≤ M / ‖Z‖ * (1 / 3) ^ (J - 1) := by
    rw [norm_div, div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right h2 (norm_nonneg _)
  have b2 : ‖(D' - Z' * σ') / Z'‖ ≤ M / ‖Z'‖ * (1 / 3) ^ (J - 1) := by
    rw [norm_div, div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right h3 (norm_nonneg _)
  rw [e]
  refine (norm_sub_le _ _).trans ((add_le_add ((norm_add_le _ _).trans (add_le_add b1 h4))
    b2).trans (le_of_eq ?_))
  simp only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul]
  ring

end

end FLP

/-! ### Part Cell4 -/

/-! Averages over cells: from the propagator bounds to the hypotheses of the finite system. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory FermiLiquid

noncomputable section

/-! ### The box -/

theorem ce_box_meas (T L : ℝ) : MeasurableSet (box T L) := by
  refine measurableSet_Ico.prod ?_
  have : {x : Space | ∀ i, |x i| ≤ L} = ⋂ i, {x : Space | |x i| ≤ L} := by
    ext x; simp
  rw [this]
  refine MeasurableSet.iInter fun i => ?_
  exact (isClosed_le (by fun_prop) continuous_const).measurableSet

theorem ce_box_bdd (T L : ℝ) : Bornology.IsBounded (box T L) := by
  refine (Metric.isBounded_Ico 0 (1 / T)).prod ?_
  refine (Metric.isBounded_closedBall (x := (0 : Space)) (r := √(3 * L ^ 2))).subset fun x hx => ?_
  rw [mem_closedBall_zero_iff, EuclideanSpace.norm_eq]
  refine Real.sqrt_le_sqrt ?_
  have h1 : ∀ i, ‖x i‖ ^ 2 ≤ L ^ 2 := fun i => by
    rw [Real.norm_eq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) (hx i) 2
  calc ∑ i, ‖x i‖ ^ 2 ≤ ∑ _i : Fin 3, L ^ 2 := Finset.sum_le_sum fun i _ => h1 i
    _ = 3 * L ^ 2 := by simp

theorem ce_box_fin (T L : ℝ) : volume (box T L) ≠ ⊤ :=
  (ce_box_bdd T L).measure_lt_top.ne

theorem ce_cont_int {G : Type} [NormedAddCommGroup G] {f : Point → G} (hf : Continuous f) (T L : ℝ) :
    IntegrableOn f (box T L) :=
  (hf.continuousOn.integrableOn_compact (ce_box_bdd T L).isCompact_closure).mono_set subset_closure

theorem ce_box_mono (T : ℝ) {L L' : ℝ} (h : L ≤ L') : box T L ⊆ box T L' :=
  Set.prod_mono le_rfl fun _ hx i => (hx i).trans h

theorem ce_box_strip (T L : ℝ) : box T L ⊆ strip T :=
  Set.prod_mono le_rfl (Set.subset_univ _)

theorem ce_strip_meas (T : ℝ) : MeasurableSet (strip T) :=
  measurableSet_Ico.prod MeasurableSet.univ

/-! ### The weight -/

theorem ce_wt_pos (T : ℝ) (z : Point) : 0 < wt T z := by
  unfold wt; positivity

theorem ce_wt_cont (T : ℝ) : Continuous (wt T) := by
  unfold wt
  refine continuous_const.div (by fun_prop) fun z => ?_
  positivity

theorem ce_wt_shift {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) {a b : Point} (h : ‖a - b‖ ≤ 1) :
    wt T a ≤ 3 * wt T b := by
  unfold wt
  have h1 : ‖b.2‖ ≤ ‖a.2‖ + 1 := by
    have h2 : ‖b.2 - a.2‖ ≤ 1 := by
      rw [norm_sub_rev]
      exact (norm_snd_le (a - b)).trans h
    have := norm_le_norm_add_norm_sub' b.2 a.2
    linarith
  rw [mul_one_div, div_le_div_iff₀ (by positivity) (by positivity), one_mul]
  have h3 : ‖b.2‖ ^ 2 ≤ (‖a.2‖ + 1) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
  have h4 : T ^ 2 * ‖b.2‖ ^ 2 ≤ T ^ 2 * (‖a.2‖ + 1) ^ 2 :=
    mul_le_mul_of_nonneg_left h3 (sq_nonneg _)
  have h5 : T ^ 2 ≤ 1 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg T) (sq_nonneg (‖a.2‖ - 1)), norm_nonneg a.2,
    mul_nonneg (sq_nonneg T) (sq_nonneg ‖a.2‖)]

/-! ### Cells -/

section cells

variable {T L' : ℝ} {n : ℕ} {E : Fin n → Set Point}

theorem ce_cell_sub (hE : Cells T L' 1 E) (i : Fin n) : E i ⊆ box T L' :=
  hE.union ▸ Set.subset_iUnion E i

theorem ce_cell_fin (hE : Cells T L' 1 E) (i : Fin n) : volume (E i) ≠ ⊤ :=
  ((measure_mono (ce_cell_sub hE i)).trans_lt (ce_box_fin T L').lt_top).ne

theorem ce_cell_int {G : Type} [NormedAddCommGroup G] (hE : Cells T L' 1 E) {f : Point → G}
    (hf : Continuous f) (i : Fin n) : IntegrableOn f (E i) :=
  (ce_cont_int hf T L').mono_set (ce_cell_sub hE i)

/-- The step function with value `f i` on the cell `i`. -/
def ce_Step (E : Fin n → Set Point) (f : Fin n → ℂ) (z : Point) : ℂ :=
  ∑ i, (E i).indicator (fun _ => f i) z

theorem ce_step_mem (hE : Cells T L' 1 E) (f : Fin n → ℂ) {i : Fin n} {z : Point}
    (hz : z ∈ E i) : ce_Step E f z = f i := by
  unfold ce_Step
  rw [Finset.sum_eq_single i]
  · rw [Set.indicator_of_mem hz]
  · intro j _ hj
    exact Set.indicator_of_notMem (fun hzj => (Set.disjoint_left.1 (hE.disj j i hj) hzj hz)) _
  · intro h
    exact absurd (Finset.mem_univ i) h

theorem ce_step_meas (hE : Cells T L' 1 E) (f : Fin n → ℂ) : Measurable (ce_Step E f) := by
  unfold ce_Step
  exact Finset.measurable_fun_sum _ fun i _ => measurable_const.indicator (hE.meas i)

theorem ce_step_bdd (E : Fin n → Set Point) (f : Fin n → ℂ) : ∃ K, ∀ z, ‖ce_Step E f z‖ ≤ K := by
  refine ⟨∑ i, ‖f i‖, fun z => norm_sum_le_of_le _ fun i _ => ?_⟩
  exact norm_indicator_le_norm_self (fun _ => f i) z

theorem ce_int_box {G : Type} [NormedAddCommGroup G] [NormedSpace ℝ G] (hE : Cells T L' 1 E)
    {f : Point → G} (hf : ∀ i, IntegrableOn f (E i)) :
    ∫ z in box T L', f z = ∑ i, ∫ z in E i, f z := by
  rw [← hE.union]
  exact integral_iUnion_fintype hE.meas (fun i j hij => hE.disj i j hij) hf

theorem ce_smul_avg {G : Type} [NormedAddCommGroup G] [NormedSpace ℝ G] (hE : Cells T L' 1 E)
    (f : Point → G) (i : Fin n) :
    (volume (E i)).toReal • ⨍ z in E i, f z = ∫ z in E i, f z :=
  measure_smul_setAverage f (ce_cell_fin hE i)

theorem ce_avg_mem {G : Type} [NormedAddCommGroup G] [NormedSpace ℝ G] [CompleteSpace G]
    (hE : Cells T L' 1 E) {f : Point → G} (hf : Continuous f) {S : Set G} (hS : Convex ℝ S)
    (hSc : IsClosed S) (h0 : 0 ∈ S) (i : Fin n) (hmem : ∀ z ∈ E i, f z ∈ S) :
    ⨍ z in E i, f z ∈ S := by
  by_cases hv : volume (E i) = 0
  · rw [setAverage_eq, Measure.restrict_eq_zero.2 hv]
    simpa using h0
  · exact hS.set_average_mem hSc hv (ce_cell_fin hE i)
      ((ae_restrict_iff' (hE.meas i)).2 (Filter.Eventually.of_forall hmem)) (ce_cell_int hE hf i)

/-- Jensen's inequality for the square of the norm. -/
theorem ce_avg_sq (hE : Cells T L' 1 E) {f : Point → ℂ} (hf : Continuous f) (i : Fin n) :
    (volume (E i)).toReal * ‖⨍ z in E i, f z‖ ^ 2 ≤ ∫ z in E i, ‖f z‖ ^ 2 := by
  by_cases hv : volume (E i) = 0
  · rw [hv]
    simp only [ENNReal.toReal_zero, zero_mul]
    exact integral_nonneg fun z => sq_nonneg _
  · have h1 : ConvexOn ℝ Set.univ (fun y : ℂ => ‖y‖ ^ 2) :=
      convexOn_univ_norm.pow (fun _ _ => norm_nonneg _) 2
    have h2 := h1.map_set_average_le (μ := volume) (t := E i) (f := f)
      (by fun_prop) isClosed_univ hv (ce_cell_fin hE i) (Filter.Eventually.of_forall fun _ => trivial)
      (ce_cell_int hE hf i) (ce_cell_int hE (f := fun z => ‖f z‖ ^ 2) (by fun_prop) i)
    rw [← ce_smul_avg hE (fun z => ‖f z‖ ^ 2) i, smul_eq_mul]
    exact mul_le_mul_of_nonneg_left h2 ENNReal.toReal_nonneg

variable {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]

theorem ce_inner_avg (hE : Cells T L' 1 E) {u : Point → h} (hu : Continuous u) (g : h)
    (i : Fin n) : (⟪g, ⨍ z in E i, u z⟫ : ℂ) = ⨍ z in E i, ⟪g, u z⟫ := by
  rw [setAverage_eq, setAverage_eq, inner_smul_right_eq_smul,
    integral_inner (ce_cell_int hE hu i)]

omit [CompleteSpace h] in
/-- Integration against a step function. -/
theorem ce_step_int (hE : Cells T L' 1 E) {u : Point → h} (hu : Continuous u) (f : Fin n → ℂ) :
    ∫ z in box T L', ce_Step E f z • u z =
      ∑ i, (((volume (E i)).toReal : ℂ) * f i) • ⨍ z in E i, u z := by
  have h1 : ∀ i, Set.EqOn (fun z => f i • u z) (fun z => ce_Step E f z • u z) (E i) := by
    intro i z hz
    simp only [ce_step_mem hE f hz]
  have h2 : ∀ i, IntegrableOn (fun z => ce_Step E f z • u z) (E i) := fun i =>
    IntegrableOn.congr_fun ((ce_cell_int hE hu i).smul (f i)) (h1 i) (hE.meas i)
  rw [ce_int_box hE h2]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← setIntegral_congr_fun (hE.meas i) (h1 i), integral_smul, ← ce_smul_avg hE, mul_comm,
    mul_smul]
  rfl

theorem ce_step_sq (hE : Cells T L' 1 E) (f : Fin n → ℂ) {p : Point → ℝ} (hp : Continuous p) :
    ∫ z in box T L', p z * ‖ce_Step E f z‖ ^ 2 =
      ∑ i, (∫ z in E i, p z) * ‖f i‖ ^ 2 := by
  have h1 : ∀ i, Set.EqOn (fun z => p z * ‖f i‖ ^ 2) (fun z => p z * ‖ce_Step E f z‖ ^ 2) (E i) := by
    intro i z hz
    simp only [ce_step_mem hE f hz]
  have h2 : ∀ i, IntegrableOn (fun z => p z * ‖ce_Step E f z‖ ^ 2) (E i) := fun i =>
    IntegrableOn.congr_fun ((ce_cell_int hE hp i).mul_const (‖f i‖ ^ 2)) (h1 i) (hE.meas i)
  rw [ce_int_box hE h2]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← setIntegral_congr_fun (hE.meas i) (h1 i), integral_mul_const]

omit [CompleteSpace h] in
/-- The bound for sums over cells of vectors `(ε i * f i) • û i`. -/
theorem ce_op_cells (hE : Cells T L' 1 E) {u : Point → h} (hu : Continuous u) {S : ℝ}
    (hop : ∀ F : Point → ℂ, Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
      ‖∫ z in box T L', F z • u z‖ ^ 2 ≤ S * ∫ z in box T L', ‖F z‖ ^ 2) (f : Fin n → ℂ) :
    ‖∑ i, (((volume (E i)).toReal : ℂ) * f i) • ⨍ z in E i, u z‖ ^ 2 ≤
      S * ∑ i, (volume (E i)).toReal * ‖f i‖ ^ 2 := by
  have h1 := hop (ce_Step E f) (ce_step_meas hE f) (ce_step_bdd E f)
  have h2 := ce_step_sq hE f (p := fun _ => 1) continuous_const
  simp only [one_mul] at h2
  rw [ce_step_int hE hu, h2] at h1
  refine h1.trans (le_of_eq ?_)
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [setIntegral_const]
  simp [Measure.real]

end cells

/-- Duality for a synthesis operator with values in a Hilbert space. -/
theorem ce_dual {ι h : Type} [Fintype ι] [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    (ε : ι → ℝ) (hε : ∀ i, 0 ≤ ε i) (x : ι → h) {S : ℝ} (hS : 0 ≤ S)
    (hop : ∀ f : ι → ℂ, ‖∑ i, ((ε i : ℂ) * f i) • x i‖ ^ 2 ≤ S * ∑ i, ε i * ‖f i‖ ^ 2) (g : h) :
    ∑ i, ε i * ‖(⟪g, x i⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2 := by
  set A := ∑ i, ε i * ‖(⟪g, x i⟫ : ℂ)‖ ^ 2 with hA
  have hA0 : 0 ≤ A := Finset.sum_nonneg fun i _ => mul_nonneg (hε i) (sq_nonneg _)
  have h1 := hop fun i => (starRingEnd ℂ) ⟪g, x i⟫
  simp only [RCLike.norm_conj] at h1
  rw [← hA] at h1
  have h2 : (⟪g, ∑ i, ((ε i : ℂ) * (starRingEnd ℂ) ⟪g, x i⟫) • x i⟫ : ℂ) = (A : ℂ) := by
    rw [inner_sum, hA]
    push_cast
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [inner_smul_right, mul_assoc, mul_comm ((starRingEnd ℂ) _), Complex.mul_conj,
      Complex.normSq_eq_norm_sq]
    push_cast
    rfl
  have h3 : A ≤ ‖g‖ * ‖∑ i, ((ε i : ℂ) * (starRingEnd ℂ) ⟪g, x i⟫) • x i‖ := by
    have := norm_inner_le_norm (𝕜 := ℂ) g (∑ i, ((ε i : ℂ) * (starRingEnd ℂ) ⟪g, x i⟫) • x i)
    rw [h2, Complex.norm_real, Real.norm_of_nonneg hA0] at this
    exact this
  have h4 : A ^ 2 ≤ ‖g‖ ^ 2 * (S * A) := by
    refine (pow_le_pow_left₀ hA0 h3 2).trans ?_
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_left h1 (sq_nonneg _)
  rcases hA0.eq_or_lt with h0 | h0
  · rw [← h0]; positivity
  · have : A * A ≤ (S * ‖g‖ ^ 2) * A := by nlinarith
    exact le_of_mul_le_mul_right this h0

section weights

variable {T L' : ℝ} {n r : ℕ} {E : Fin n → Set Point}

theorem ce_const_le (hE : Cells T L' 1 E) {p : Point → ℝ} (hp : Continuous p) (i : Fin n) {c : ℝ}
    (hc : ∀ z ∈ E i, c ≤ p z) : (volume (E i)).toReal * c ≤ ∫ z in E i, p z := by
  have h1 : ∫ _z in E i, c = (volume (E i)).toReal * c := by
    rw [setIntegral_const]; rfl
  rw [← h1]
  exact setIntegral_mono_on (ce_cell_int hE continuous_const i) (ce_cell_int hE hp i) (hE.meas i) hc

theorem ce_le_const (hE : Cells T L' 1 E) {p : Point → ℝ} (hp : Continuous p) (i : Fin n) {c : ℝ}
    (hc : ∀ z ∈ E i, p z ≤ c) : ∫ z in E i, p z ≤ (volume (E i)).toReal * c := by
  have h1 : ∫ _z in E i, c = (volume (E i)).toReal * c := by
    rw [setIntegral_const]; rfl
  rw [← h1]
  exact setIntegral_mono_on (ce_cell_int hE hp i) (ce_cell_int hE continuous_const i) (hE.meas i) hc

/-- The volume weights; external points have weight zero. -/
def ce_Eps (E : Fin n → Set Point) (r : ℕ) : Fin n ⊕ Fin r → ℝ :=
  Sum.elim (fun i => (volume (E i)).toReal) (fun _ => 0)

theorem ce_eps_nonneg (x : Fin n ⊕ Fin r) : 0 ≤ ce_Eps E r x := by
  rcases x with i | i
  · exact ENNReal.toReal_nonneg
  · exact le_rfl

theorem ce_eps_sum {G : Type} [AddCommMonoid G] (p : Fin n ⊕ Fin r → G)
    (hp : ∀ i, p (Sum.inr i) = 0) : ∑ z, p z = ∑ i, p (Sum.inl i) := by
  rw [Fintype.sum_sum_type, Finset.sum_eq_zero (s := Finset.univ) (f := fun i => p (Sum.inr i))
    fun i _ => hp i, add_zero]

/-- A base point for each cell and each external point. -/
def ce_Pos (hne : ∀ i, (E i).Nonempty) (ext : Fin r → Point) : Fin n ⊕ Fin r → Point :=
  Sum.elim (fun i => (hne i).some) ext

/-- The points represented by a cell or an external point. -/
def ce_Near (E : Fin n → Set Point) (ext : Fin r → Point) : Fin n ⊕ Fin r → Set Point :=
  Sum.elim E fun i => {ext i}

theorem ce_near_pos (hE : Cells T L' 1 E) (ext : Fin r → Point) (x₀ : Fin n ⊕ Fin r) {x : Point}
    (hx : x ∈ ce_Near E ext x₀) : ‖x - ce_Pos hE.nonempty ext x₀‖ ≤ 1 := by
  rcases x₀ with i | i
  · exact hE.small i x hx _ (hE.nonempty i).some_mem
  · have : x = ext i := hx
    rw [this]
    simp [ce_Pos]

variable {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]

theorem ce_vec_mem (hE : Cells T L' 1 E) (ext : Fin r → Point) {u : Point → h} (hu : Continuous u)
    {S : Set h} (hS : Convex ℝ S) (hSc : IsClosed S) (h0 : 0 ∈ S) (x₀ : Fin n ⊕ Fin r)
    (hmem : ∀ x ∈ ce_Near E ext x₀, u x ∈ S) : cellVec u E ext x₀ ∈ S := by
  rcases x₀ with i | i
  · exact ce_avg_mem hE hu hS hSc h0 i hmem
  · exact hmem (ext i) rfl

omit [CompleteSpace h] in
theorem ce_convex_sq (B : ℝ) : Convex ℝ {y : h | ‖y‖ ^ 2 ≤ B} := by
  have h1 : ConvexOn ℝ Set.univ (fun y : h => ‖y‖ ^ 2) :=
    convexOn_univ_norm.pow (fun _ _ => norm_nonneg _) 2
  simpa using h1.convex_le B

omit [CompleteSpace h] in
theorem ce_convex_form {ι : Type} [Fintype ι] (p : ι → ℝ) (hp : ∀ i, 0 ≤ p i) (a : ι → h) (R : ℝ) :
    Convex ℝ {y : h | ∑ i, p i * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2 ≤ R} := by
  intro y hy z hz α β hα hβ hαβ
  change ∑ i, p i * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2 ≤ R at hy
  change ∑ i, p i * ‖(⟪a i, z⟫ : ℂ)‖ ^ 2 ≤ R at hz
  change ∑ i, p i * ‖(⟪a i, α • y + β • z⟫ : ℂ)‖ ^ 2 ≤ R
  have h1 : ∀ i, p i * ‖(⟪a i, α • y + β • z⟫ : ℂ)‖ ^ 2 ≤
      α * (p i * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2) + β * (p i * ‖(⟪a i, z⟫ : ℂ)‖ ^ 2) := by
    intro i
    have h2 : ‖(⟪a i, α • y + β • z⟫ : ℂ)‖ ≤ α * ‖(⟪a i, y⟫ : ℂ)‖ + β * ‖(⟪a i, z⟫ : ℂ)‖ := by
      rw [inner_add_right, inner_smul_right_eq_smul, inner_smul_right_eq_smul]
      refine (norm_add_le _ _).trans ?_
      rw [norm_smul, norm_smul, Real.norm_of_nonneg hα, Real.norm_of_nonneg hβ]
    have h3 : ‖(⟪a i, α • y + β • z⟫ : ℂ)‖ ^ 2 ≤
        α * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2 + β * ‖(⟪a i, z⟫ : ℂ)‖ ^ 2 := by
      refine (pow_le_pow_left₀ (norm_nonneg _) h2 2).trans ?_
      have hβ' : β = 1 - α := by linarith
      subst hβ'
      nlinarith [mul_nonneg hα hβ, sq_nonneg (‖(⟪a i, y⟫ : ℂ)‖ - ‖(⟪a i, z⟫ : ℂ)‖),
        mul_nonneg (mul_nonneg hα hβ) (sq_nonneg (‖(⟪a i, y⟫ : ℂ)‖ - ‖(⟪a i, z⟫ : ℂ)‖))]
    calc _ ≤ p i * (α * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2 + β * ‖(⟪a i, z⟫ : ℂ)‖ ^ 2) :=
          mul_le_mul_of_nonneg_left h3 (hp i)
      _ = _ := by ring
  calc _ ≤ ∑ i, (α * (p i * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2) + β * (p i * ‖(⟪a i, z⟫ : ℂ)‖ ^ 2)) :=
        Finset.sum_le_sum fun i _ => h1 i
    _ = α * ∑ i, p i * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2 + β * ∑ i, p i * ‖(⟪a i, z⟫ : ℂ)‖ ^ 2 := by
        rw [Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum]
    _ ≤ α * R + β * R := add_le_add (mul_le_mul_of_nonneg_left hy hα)
        (mul_le_mul_of_nonneg_left hz hβ)
    _ = R := by rw [← add_mul, hαβ, one_mul]

omit [CompleteSpace h] in
theorem ce_closed_form {ι : Type} [Fintype ι] (p : ι → ℝ) (a : ι → h) (R : ℝ) :
    IsClosed {y : h | ∑ i, p i * ‖(⟪a i, y⟫ : ℂ)‖ ^ 2 ≤ R} :=
  isClosed_le (by fun_prop) continuous_const

end weights

end

end FLP

/-! ### Part Cell5 -/

/-! Verification of the hypotheses of the finite system for cell averages. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory FermiLiquid

noncomputable section

section hyp

variable {T L' : ℝ} {n r : ℕ} {E : Fin n → Set Point} {h : Type} [NormedAddCommGroup h]
  [InnerProductSpace ℂ h] [CompleteSpace h] {u v : Point → h}

theorem ce_h_norm (hE : Cells T L' 1 E) (ext : Fin r → Point) (hu : Continuous u) {B : ℝ}
    (hB : 0 ≤ B) (hb : ∀ x, ‖u x‖ ^ 2 ≤ B) (x : Fin n ⊕ Fin r) :
    ‖cellVec u E ext x‖ ^ 2 ≤ B := by
  refine ce_vec_mem hE ext hu (S := {y : h | ‖y‖ ^ 2 ≤ B}) (ce_convex_sq B)
    (isClosed_le (by fun_prop) continuous_const) ?_ x fun x _ => hb x
  change ‖(0 : h)‖ ^ 2 ≤ B
  simpa using hB

theorem ce_h_op (hE : Cells T L' 1 E) (ext : Fin r → Point) (hu : Continuous u) {S : ℝ}
    (hop : ∀ F : Point → ℂ, Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
      ‖∫ z in box T L', F z • u z‖ ^ 2 ≤ S * ∫ z in box T L', ‖F z‖ ^ 2)
    (f : Fin n ⊕ Fin r → ℂ) :
    ‖∑ z, ((ce_Eps E r z : ℂ) * f z) • cellVec u E ext z‖ ^ 2 ≤
      S * ∑ z, ce_Eps E r z * ‖f z‖ ^ 2 := by
  rw [ce_eps_sum _ fun i => by simp [ce_Eps], ce_eps_sum _ fun i => by simp [ce_Eps]]
  exact ce_op_cells hE hu hop fun i => f (Sum.inl i)

theorem ce_h_dual (hE : Cells T L' 1 E) (ext : Fin r → Point) (hu : Continuous u) {S : ℝ}
    (hS : 0 ≤ S) (hop : ∀ F : Point → ℂ, Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
      ‖∫ z in box T L', F z • u z‖ ^ 2 ≤ S * ∫ z in box T L', ‖F z‖ ^ 2) (g : h) :
    ∑ z, ce_Eps E r z * ‖(⟪g, cellVec u E ext z⟫ : ℂ)‖ ^ 2 ≤ S * ‖g‖ ^ 2 :=
  ce_dual _ ce_eps_nonneg _ hS (ce_h_op hE ext hu hop) g

omit [CompleteSpace h] in
/-- The sum over the covariance is a scalar product. -/
theorem ce_h_inner {X : Type} [Fintype X] (ε : X → ℝ) (v' : X → h) (y : h) (f : X → ℂ) :
    ∑ z, (ε z : ℂ) * ⟪v' z, y⟫ * f z =
      ⟪∑ z, ((ε z : ℂ) * (starRingEnd ℂ) (f z)) • v' z, y⟫ := by
  rw [sum_inner]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [inner_smul_left, map_mul, Complex.conj_conj, Complex.conj_ofReal]
  ring

theorem ce_h_Cop (hE : Cells T L' 1 E) (ext : Fin r → Point) (hu : Continuous u)
    (hv : Continuous v) {S : ℝ}
    (hS : 0 ≤ S) (hop : ∀ F : Point → ℂ, Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
      ‖∫ z in box T L', F z • u z‖ ^ 2 ≤ S * ∫ z in box T L', ‖F z‖ ^ 2)
    (hop' : ∀ F : Point → ℂ, Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
      ‖∫ z in box T L', F z • v z‖ ^ 2 ≤ S * ∫ z in box T L', ‖F z‖ ^ 2)
    (f : Fin n ⊕ Fin r → ℂ) :
    ∑ x, ce_Eps E r x * ‖∑ z, (ce_Eps E r z : ℂ) * ⟪cellVec v E ext z, cellVec u E ext x⟫ * f z‖ ^ 2 ≤
      S ^ 2 * ∑ z, ce_Eps E r z * ‖f z‖ ^ 2 := by
  simp only [ce_h_inner]
  refine (ce_h_dual hE ext hu hS hop _).trans ?_
  have h1 := ce_h_op hE ext hv hop' fun z => (starRingEnd ℂ) (f z)
  simp only [RCLike.norm_conj] at h1
  calc _ ≤ S * (S * ∑ z, ce_Eps E r z * ‖f z‖ ^ 2) := mul_le_mul_of_nonneg_left h1 hS
    _ = _ := by ring

theorem ce_left_avg (hE : Cells T L' 1 E) (hv : Continuous v) (y : h) (i : Fin n) :
    (⟪⨍ z in E i, v z, y⟫ : ℂ) = ⨍ z in E i, ⟪v z, y⟫ := by
  rw [← inner_conj_symm, ce_inner_avg hE hv, setAverage_eq, setAverage_eq]
  rw [Complex.real_smul, Complex.real_smul, map_mul, Complex.conj_ofReal, ← integral_conj]
  simp only [inner_conj_symm]

theorem ce_h_row (hE : Cells T L' 1 E) (hv : Continuous v) {p : Point → ℝ} (hp : Continuous p)
    (c : Fin n → ℝ) (hc : ∀ i, 0 ≤ c i) (hcp : ∀ i, ∀ z ∈ E i, c i ≤ p z) (y : h) :
    ∑ i, (volume (E i)).toReal * c i * ‖(⟪⨍ z in E i, v z, y⟫ : ℂ)‖ ^ 2 ≤
      ∫ z in box T L', ‖(⟪v z, y⟫ : ℂ)‖ ^ 2 * p z := by
  have hc1 : Continuous fun z => (⟪v z, y⟫ : ℂ) := by fun_prop
  rw [ce_int_box hE fun i => ce_cell_int hE (by fun_prop) i]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [ce_left_avg hE hv]
  calc _ = c i * ((volume (E i)).toReal * ‖⨍ z in E i, (⟪v z, y⟫ : ℂ)‖ ^ 2) := by ring
    _ ≤ c i * ∫ z in E i, ‖(⟪v z, y⟫ : ℂ)‖ ^ 2 :=
        mul_le_mul_of_nonneg_left (ce_avg_sq hE hc1 i) (hc i)
    _ = ∫ z in E i, c i * ‖(⟪v z, y⟫ : ℂ)‖ ^ 2 := by rw [integral_const_mul]
    _ ≤ _ := by
        refine setIntegral_mono_on (ce_cell_int hE (by fun_prop) i) (ce_cell_int hE (by fun_prop) i)
          (hE.meas i) fun z hz => ?_
        rw [mul_comm]
        exact mul_le_mul_of_nonneg_left (hcp i z hz) (sq_nonneg _)

/-- Weighted row sums of the covariance; the estimate passes to averages in the first variable. -/
theorem ce_h_row' (hE : Cells T L' 1 E) (ext : Fin r → Point) (hu : Continuous u)
    (hv : Continuous v) (x₀ : Fin n ⊕ Fin r) (c : Fin n → ℝ) (hc : ∀ i, 0 ≤ c i) {R : ℝ}
    (hR : 0 ≤ R)
    (hx : ∀ x ∈ ce_Near E ext x₀, ∃ p : Point → ℝ, Continuous p ∧ (∀ i, ∀ z ∈ E i, c i ≤ p z) ∧
      ∫ z in box T L', ‖(⟪v z, u x⟫ : ℂ)‖ ^ 2 * p z ≤ R) :
    ∑ i, (volume (E i)).toReal * c i *
      ‖(⟪⨍ z in E i, v z, cellVec u E ext x₀⟫ : ℂ)‖ ^ 2 ≤ R := by
  refine ce_vec_mem hE ext hu (S := {y : h | ∑ i, (volume (E i)).toReal * c i *
      ‖(⟪⨍ z in E i, v z, y⟫ : ℂ)‖ ^ 2 ≤ R}) (ce_convex_form _
        (fun i => mul_nonneg ENNReal.toReal_nonneg (hc i)) _ R) (ce_closed_form _ _ R) ?_ x₀ ?_
  · change ∑ i, (volume (E i)).toReal * c i *
      ‖(⟪⨍ z in E i, v z, (0 : h)⟫ : ℂ)‖ ^ 2 ≤ R
    simpa using hR
  · intro x hx0
    obtain ⟨p, hp, hcp, hpR⟩ := hx x hx0
    exact (ce_h_row hE hv hp c hc hcp (u x)).trans hpR

end hyp

section final

variable {T L' : ℝ} {n r : ℕ} {E : Fin n → Set Point} {h : Type} [NormedAddCommGroup h]
  [InnerProductSpace ℂ h] [CompleteSpace h] {u v : Point → h}

theorem ce_wt_sq {T : ℝ} (hT : 0 < T) (hT1 : T ≤ 1) {a b : Point} (hab : ‖a - b‖ ≤ 1) :
    wt T a ^ 2 ≤ 9 * wt T b ^ 2 := by
  have h1 := pow_le_pow_left₀ (ce_wt_pos T a).le (ce_wt_shift hT hT1 hab) 2
  calc _ ≤ _ := h1
    _ = _ := by ring

theorem ce_wt_cont_sub (T : ℝ) (ζ : Point) : Continuous fun z : Point => wt T (z - ζ) ^ 2 :=
  ((ce_wt_cont T).comp (continuous_id.sub continuous_const)).pow 2

theorem ce_h_wop (hE : Cells T L' 1 E) (ext : Fin r → Point) (hT : 0 < T) (hT1 : T ≤ 1)
    (hu : Continuous u) (hv : Continuous v) {C : Point → ℂ} (hC : ∀ x y, ⟪v y, u x⟫ = C (x - y))
    {S : ℝ} (ζ : Point) (hopw : ∀ F : Point → ℂ, Measurable F → (∃ K, ∀ z, ‖F z‖ ≤ K) →
      ∫ x in box T L', wt T (x - ζ) ^ 2 * ‖∫ z in box T L', C (x - z) * F z‖ ^ 2 ≤
        S ^ 2 * ∫ z in box T L', wt T (z - ζ) ^ 2 * ‖F z‖ ^ 2)
    (f : Fin n ⊕ Fin r → ℂ) :
    ∑ x, ce_Eps E r x * wt T (ce_Pos hE.nonempty ext x - ζ) ^ 2 *
        ‖∑ z, (ce_Eps E r z : ℂ) * ⟪cellVec v E ext z, cellVec u E ext x⟫ * f z‖ ^ 2 ≤
      81 * S ^ 2 * ∑ z, ce_Eps E r z * wt T (ce_Pos hE.nonempty ext z - ζ) ^ 2 * ‖f z‖ ^ 2 := by
  let F := ce_Step E fun i => f (Sum.inl i)
  let g₀ := ∑ z, ((ce_Eps E r z : ℂ) * (starRingEnd ℂ) (f z)) • cellVec v E ext z
  have hpos : ∀ i, ∀ z ∈ E i, ‖ce_Pos hE.nonempty ext (Sum.inl i) - z‖ ≤ 1 := fun i z hz =>
    hE.small i _ (hE.nonempty i).some_mem z hz
  have hw : Continuous fun z : Point => wt T (z - ζ) ^ 2 := ce_wt_cont_sub T ζ
  have hG : ∀ x, (⟪g₀, u x⟫ : ℂ) = ∫ z in box T L', C (x - z) * F z := by
    intro x
    have h1 : (⟪g₀, u x⟫ : ℂ) = ∑ z, (ce_Eps E r z : ℂ) * ⟪cellVec v E ext z, u x⟫ * f z :=
      (ce_h_inner _ _ _ _).symm
    have h2 : ∫ z in box T L', C (x - z) * F z = ∫ z in box T L', F z • (⟪v z, u x⟫ : ℂ) := by
      congr 1
      funext z
      rw [hC, smul_eq_mul, mul_comm]
    rw [h1, h2, ce_step_int hE (u := fun z => (⟪v z, u x⟫ : ℂ)) (by fun_prop),
      ce_eps_sum _ fun i => by simp [ce_Eps]]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← ce_left_avg hE hv, smul_eq_mul]
    change ((volume (E i)).toReal : ℂ) * ⟪⨍ z in E i, v z, u x⟫ * f (Sum.inl i) = _
    ring
  have hcG : Continuous fun x => (⟪g₀, u x⟫ : ℂ) := by fun_prop
  have hlhs : ∑ x, ce_Eps E r x * wt T (ce_Pos hE.nonempty ext x - ζ) ^ 2 *
        ‖∑ z, (ce_Eps E r z : ℂ) * ⟪cellVec v E ext z, cellVec u E ext x⟫ * f z‖ ^ 2 ≤
      9 * ∫ x in box T L', wt T (x - ζ) ^ 2 * ‖∫ z in box T L', C (x - z) * F z‖ ^ 2 := by
    simp only [ce_h_inner, ← hG]
    have hcw : Continuous fun x => wt T (x - ζ) ^ 2 * ‖(⟪g₀, u x⟫ : ℂ)‖ ^ 2 :=
      hw.mul (by fun_prop)
    rw [ce_eps_sum _ fun i => by simp [ce_Eps], ce_int_box hE fun i => ce_cell_int hE hcw i,
      Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    change (volume (E i)).toReal * wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ζ) ^ 2 *
      ‖(⟪g₀, ⨍ z in E i, u z⟫ : ℂ)‖ ^ 2 ≤ _
    rw [ce_inner_avg hE hu]
    calc _ = wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ζ) ^ 2 *
          ((volume (E i)).toReal * ‖⨍ z in E i, (⟪g₀, u z⟫ : ℂ)‖ ^ 2) := by ring
      _ ≤ wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ζ) ^ 2 * ∫ z in E i, ‖(⟪g₀, u z⟫ : ℂ)‖ ^ 2 :=
          mul_le_mul_of_nonneg_left (ce_avg_sq hE hcG i) (sq_nonneg _)
      _ = ∫ z in E i, wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ζ) ^ 2 * ‖(⟪g₀, u z⟫ : ℂ)‖ ^ 2 := by
          rw [integral_const_mul]
      _ ≤ ∫ z in E i, 9 * (wt T (z - ζ) ^ 2 * ‖(⟪g₀, u z⟫ : ℂ)‖ ^ 2) := by
          refine setIntegral_mono_on (ce_cell_int hE (by fun_prop) i)
            (ce_cell_int hE (continuous_const.mul (hw.mul (by fun_prop))) i)
            (hE.meas i) fun z hz => ?_
          rw [← mul_assoc]
          refine mul_le_mul_of_nonneg_right (ce_wt_sq hT hT1 ?_) (sq_nonneg _)
          rw [sub_sub_sub_cancel_right]
          exact hpos i z hz
      _ = _ := by rw [integral_const_mul]
  refine hlhs.trans ?_
  have h3 := hopw F (ce_step_meas hE _) (ce_step_bdd E _)
  have h4 : ∫ z in box T L', wt T (z - ζ) ^ 2 * ‖F z‖ ^ 2 ≤
      9 * ∑ z, ce_Eps E r z * wt T (ce_Pos hE.nonempty ext z - ζ) ^ 2 * ‖f z‖ ^ 2 := by
    rw [ce_step_sq hE _ hw, ce_eps_sum _ fun i => by simp [ce_Eps], Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    have h5 : ∫ z in E i, wt T (z - ζ) ^ 2 ≤
        (volume (E i)).toReal * (9 * wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ζ) ^ 2) := by
      refine ce_le_const hE hw i fun z hz => ce_wt_sq hT hT1 ?_
      rw [sub_sub_sub_cancel_right, norm_sub_rev]
      exact hpos i z hz
    refine (mul_le_mul_of_nonneg_right h5 (sq_nonneg _)).trans (le_of_eq ?_)
    change _ = 9 * ((volume (E i)).toReal * _ * _)
    ring
  calc _ ≤ 9 * (S ^ 2 * (9 * ∑ z, ce_Eps E r z * wt T (ce_Pos hE.nonempty ext z - ζ) ^ 2 *
        ‖f z‖ ^ 2)) := by
        refine mul_le_mul_of_nonneg_left (h3.trans ?_) (by norm_num)
        exact mul_le_mul_of_nonneg_left h4 (sq_nonneg _)
    _ = _ := by ring

theorem ce_h_wsum (hE : Cells T L' 1 E) (ext : Fin r → Point) (hT : 0 < T) (hT1 : T ≤ 1)
    (ζ : Point) {R : ℝ} (hint : IntegrableOn (fun z => wt T (z - ζ) ^ 2) (strip T))
    (hsum : ∫ z in strip T, wt T (z - ζ) ^ 2 ≤ R) :
    ∑ z, ce_Eps E r z * wt T (ce_Pos hE.nonempty ext z - ζ) ^ 2 ≤ 9 * R := by
  have hw : Continuous fun z : Point => wt T (z - ζ) ^ 2 := ce_wt_cont_sub T ζ
  rw [ce_eps_sum _ fun i => by simp [ce_Eps]]
  calc _ ≤ ∑ i, 9 * ∫ z in E i, wt T (z - ζ) ^ 2 := by
        refine Finset.sum_le_sum fun i _ => ?_
        have h1 := ce_const_le hE (p := fun z => 9 * wt T (z - ζ) ^ 2) (continuous_const.mul hw) i
          (c := wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ζ) ^ 2) fun z hz => ce_wt_sq hT hT1 (by
            rw [sub_sub_sub_cancel_right]
            exact hE.small i _ (hE.nonempty i).some_mem z hz)
        rw [integral_const_mul] at h1
        exact h1
    _ = 9 * ∫ z in box T L', wt T (z - ζ) ^ 2 := by
        rw [← Finset.mul_sum, ce_int_box hE fun i => ce_cell_int hE hw i]
    _ ≤ 9 * ∫ z in strip T, wt T (z - ζ) ^ 2 := by
        refine mul_le_mul_of_nonneg_left ?_ (by norm_num)
        exact setIntegral_mono_set hint (Filter.Eventually.of_forall fun z => sq_nonneg _)
          (Filter.Eventually.of_forall (ce_box_strip T L'))
    _ ≤ 9 * R := mul_le_mul_of_nonneg_left hsum (by norm_num)

/-- Cell averages satisfy the hypotheses of the finite system. -/
theorem ce_cellHyp {B : ℝ} {m : ℕ} (hB : 0 ≤ B) (hT : 0 < T) (hT1 : T ≤ 1)
    (hy : ContHyp B T m u v) (hE : Cells T L' 1 E) (ext : Fin r → Point) :
    ce_Hyp (256 * B) T m (ce_Eps E r) (cellVec u E ext) (cellVec v E ext)
      (fun x₀ x => wt T (ce_Pos hE.nonempty ext x - ce_Pos hE.nonempty ext x₀)) where
  eps_nonneg := ce_eps_nonneg
  norm_u x := by
    have := ce_h_norm hE ext hy.cont_u hB hy.norm_u x
    linarith
  norm_v x := by
    have := ce_h_norm hE ext hy.cont_v hB hy.norm_v x
    linarith
  dual_u g := by
    refine (ce_h_dual hE ext hy.cont_u (div_nonneg hB hT.le) (hy.op_u L') g).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
    rw [div_le_div_iff₀ hT (by positivity)]
    nlinarith [mul_nonneg hB hT.le]
  dual_v g := by
    simp only [norm_inner_symm _ g]
    refine (ce_h_dual hE ext hy.cont_v (div_nonneg hB hT.le) (hy.op_v L') g).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
    rw [div_le_div_iff₀ hT (by positivity)]
    nlinarith [mul_nonneg hB hT.le]
  C_op f := by
    refine (ce_h_Cop hE ext hy.cont_u hy.cont_v (div_nonneg hB hT.le) (hy.op_u L')
      (hy.op_v L') f).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (Finset.sum_nonneg fun z _ =>
      mul_nonneg (ce_eps_nonneg z) (sq_nonneg _))
    refine pow_le_pow_left₀ (div_nonneg hB hT.le) ?_ 2
    exact div_le_div_of_nonneg_right (by linarith) hT.le
  C_row x := by
    rw [ce_eps_sum _ fun i => by simp [ce_Eps]]
    have h0 : 0 ≤ B / √T := div_nonneg hB (Real.sqrt_nonneg _)
    have h1 := ce_h_row' hE ext hy.cont_u hy.cont_v x (fun _ => 1) (fun _ => zero_le_one) h0
      fun x _ => ⟨fun _ => 1, continuous_const, fun _ _ _ => le_rfl, by
        simp only [mul_one, hy.inner_eq]
        exact hy.row L' x⟩
    simp only [mul_one] at h1
    refine h1.trans ?_
    exact div_le_div_of_nonneg_right (by linarith) (Real.sqrt_nonneg _)
  w_pos x z := ce_wt_pos T _
  w_op x₀ f := by
    refine (ce_h_wop hE ext hT hT1 hy.cont_u hy.cont_v hy.inner_eq _ (hy.op_w L' _) f).trans ?_
    refine mul_le_mul_of_nonneg_right ?_ (Finset.sum_nonneg fun z _ =>
      mul_nonneg (mul_nonneg (ce_eps_nonneg z) (sq_nonneg _)) (sq_nonneg _))
    have : (256 * B / T) ^ 2 = 65536 * (B / T) ^ 2 := by ring
    rw [this]
    exact mul_le_mul_of_nonneg_right (by norm_num) (sq_nonneg _)
  w_row x₀ := by
    rw [ce_eps_sum _ fun i => by simp [ce_Eps]]
    have hTm : 0 < T ^ m := pow_pos hT m
    have h0 : 0 ≤ 81 * (B / T ^ m) := by positivity
    have h1 := ce_h_row' hE ext hy.cont_u hy.cont_v x₀
      (fun i => 1 / wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ce_Pos hE.nonempty ext x₀) ^ 2)
      (fun i => by positivity) h0 fun x hx => ⟨fun z => 81 / wt T (z - x) ^ 2,
        continuous_const.div (ce_wt_cont_sub T x) fun z => (pow_pos (ce_wt_pos T _) 2).ne',
        fun i z hz => by
          rw [div_le_div_iff₀ (pow_pos (ce_wt_pos T _) 2) (pow_pos (ce_wt_pos T _) 2), one_mul]
          have a1 : wt T (z - x) ^ 2 ≤ 9 * wt T (ce_Pos hE.nonempty ext (Sum.inl i) - x) ^ 2 :=
            ce_wt_sq hT hT1 (by
              rw [sub_sub_sub_cancel_right]
              exact hE.small i z hz _ (hE.nonempty i).some_mem)
          have a2 : wt T (ce_Pos hE.nonempty ext (Sum.inl i) - x) ^ 2 ≤
              9 * wt T (ce_Pos hE.nonempty ext (Sum.inl i) - ce_Pos hE.nonempty ext x₀) ^ 2 :=
            ce_wt_sq hT hT1 (by
              rw [sub_sub_sub_cancel_left, norm_sub_rev]
              exact ce_near_pos hE ext x₀ hx)
          linarith, by
        have a3 := hy.row_w L' x
        have a4 : ∀ z, ‖(⟪v z, u x⟫ : ℂ)‖ ^ 2 * (81 / wt T (z - x) ^ 2) =
            81 * (‖propagator T (x - z)‖ ^ 2 / wt T (z - x) ^ 2) := fun z => by
          rw [hy.inner_eq]; ring
        simp only [a4]
        rw [integral_const_mul]
        exact mul_le_mul_of_nonneg_left a3 (by norm_num)⟩
    refine (le_of_eq ?_).trans (h1.trans ?_)
    · refine Finset.sum_congr rfl fun i _ => ?_
      change (volume (E i)).toReal * ‖(⟪⨍ z in E i, v z, cellVec u E ext x₀⟫ : ℂ)‖ ^ 2 / _ = _
      ring
    · rw [← mul_div_assoc]
      exact div_le_div_of_nonneg_right (by linarith) hTm.le
  w_sum x₀ := by
    refine (ce_h_wsum hE ext hT hT1 _ (hy.wt_int _) (hy.wt_sum _)).trans ?_
    rw [← mul_div_assoc]
    exact div_le_div_of_nonneg_right (by linarith) (pow_pos hT m).le

end final

end

end FLP

/-! ### Part Cell -/

/-! The finite system attached to a cell partition: `gram_bound` is in `FL.Cell1`, `cell_core` is
proved here. -/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory FermiLiquid

noncomputable section

section couplings

variable {T L L' : ℝ} {n r : ℕ} {E : Fin n → Set Point}

/-- The local coupling: the fraction of the cell inside the box of size `L`, times `g`. -/
def ce_Q (T L : ℝ) (g : ℂ) (r : ℕ) (E : Fin n → Set Point) : Fin n ⊕ Fin r → ℂ :=
  Sum.elim (fun i => g * (((volume (E i ∩ box T L)).toReal / (volume (E i)).toReal : ℝ) : ℂ))
    fun _ => 0

theorem ce_Q_norm (hE : Cells T L' 1 E) (g : ℂ) (z : Fin n ⊕ Fin r) :
    ‖ce_Q T L g r E z‖ ≤ ‖g‖ := by
  rcases z with i | i
  · change ‖g * (((volume (E i ∩ box T L)).toReal / (volume (E i)).toReal : ℝ) : ℂ)‖ ≤ ‖g‖
    have h1 : (volume (E i ∩ box T L)).toReal / (volume (E i)).toReal ≤ 1 :=
      div_le_one_of_le₀ (ENNReal.toReal_mono (ce_cell_fin hE i)
        (measure_mono Set.inter_subset_left)) ENNReal.toReal_nonneg
    have h0 : 0 ≤ (volume (E i ∩ box T L)).toReal / (volume (E i)).toReal := by positivity
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg h0]
    exact mul_le_of_le_one_right (norm_nonneg _) h1
  · change ‖(0 : ℂ)‖ ≤ ‖g‖
    rw [norm_zero]
    exact norm_nonneg _

theorem ce_Q_S (hE : Cells T L' 1 E) (g : ℂ) :
    (fun z => (ce_Eps E r z : ℂ) * ce_Q T L g r E z) = cellS T L g r E := by
  funext z
  rcases z with i | i
  · change ((volume (E i)).toReal : ℂ) *
      (g * (((volume (E i ∩ box T L)).toReal / (volume (E i)).toReal : ℝ) : ℂ)) =
      g * ((volume (E i ∩ box T L)).toReal : ℂ)
    by_cases h0 : (volume (E i)).toReal = 0
    · have h1 : (volume (E i ∩ box T L)).toReal = 0 := by
        refine le_antisymm ?_ ENNReal.toReal_nonneg
        rw [← h0]
        exact ENNReal.toReal_mono (ce_cell_fin hE i) (measure_mono Set.inter_subset_left)
      rw [h0, h1]
      simp
    · have h2 : ((volume (E i)).toReal : ℂ) ≠ 0 := by exact_mod_cast h0
      push_cast
      field_simp
  · change ((0 : ℝ) : ℂ) * 0 = 0
    simp

theorem ce_vol_sum (hE : Cells T L' 1 E) :
    ∑ i, (volume (E i ∩ box T L)).toReal ≤ (volume (box T L)).toReal := by
  have h1 : volume (⋃ i, E i ∩ box T L) = ∑ i, volume (E i ∩ box T L) := by
    rw [measure_iUnion, tsum_fintype]
    · intro i j hij
      exact (hE.disj i j hij).mono Set.inter_subset_left Set.inter_subset_left
    · exact fun i => (hE.meas i).inter (ce_box_meas T L)
  rw [← ENNReal.toReal_sum fun i _ => ((measure_mono Set.inter_subset_left).trans_lt
    (ce_cell_fin hE i).lt_top).ne, ← h1]
  exact ENNReal.toReal_mono (ce_box_fin T L) (measure_mono (Set.iUnion_subset fun i =>
    Set.inter_subset_right))

theorem ce_S_sum (hE : Cells T L' 1 E) (g : ℂ) :
    ∑ z, ‖(ce_Eps E r z : ℂ) * ce_Q T L g r E z‖ ≤ ‖g‖ * (volume (box T L)).toReal := by
  have h1 : ∀ z, (ce_Eps E r z : ℂ) * ce_Q T L g r E z = cellS T L g r E z := fun z =>
    congrFun (ce_Q_S hE g) z
  simp only [h1]
  rw [ce_eps_sum _ fun i => by simp [cellS]]
  have h2 : ∀ i, ‖cellS T L g r E (Sum.inl i)‖ = ‖g‖ * (volume (E i ∩ box T L)).toReal := by
    intro i
    change ‖g * ((volume (E i ∩ box T L)).toReal : ℂ)‖ = _
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg ENNReal.toReal_nonneg]
  simp only [h2]
  rw [← Finset.mul_sum]
  exact mul_le_mul_of_nonneg_left (ce_vol_sum hE) (norm_nonneg _)

/-- One cell in the weighted distance of the couplings for two boxes. -/
theorem ce_E_cell (hE : Cells T L' 1 E) (hT : 0 < T) (hT1 : T ≤ 1) (g : ℂ) (ζ : Point)
    (i : Fin n) {p : Point} (hp : p ∈ E i) :
    (volume (E i)).toReal * wt T (p - ζ) ^ 2 *
        ‖ce_Q T L g r E (Sum.inl i) - ce_Q T L' g r E (Sum.inl i)‖ ^ 2 ≤
      9 * ‖g‖ ^ 2 * ∫ z in E i \ box T L, wt T (z - ζ) ^ 2 := by
  have hI : 0 ≤ ∫ z in E i \ box T L, wt T (z - ζ) ^ 2 := integral_nonneg fun z => sq_nonneg _
  rcases (ENNReal.toReal_nonneg (a := volume (E i))).eq_or_lt with h0 | h0
  · rw [← h0]
    have : 0 ≤ 9 * ‖g‖ ^ 2 * ∫ z in E i \ box T L, wt T (z - ζ) ^ 2 := by positivity
    simpa using this
  · set e := (volume (E i)).toReal with he
    set a := (volume (E i ∩ box T L)).toReal with ha
    set d := (volume (E i \ box T L)).toReal with hd
    have hfin : ∀ s ⊆ E i, volume s ≠ ⊤ := fun s hs =>
      ((measure_mono hs).trans_lt (ce_cell_fin hE i).lt_top).ne
    have h1 : d + a = e := by
      rw [hd, ha, he, ← ENNReal.toReal_add (hfin _ Set.sdiff_subset) (hfin _ Set.inter_subset_left),
        measure_sdiff_add_inter _ (ce_box_meas T L)]
    have ha0 : 0 ≤ a := ENNReal.toReal_nonneg
    have hd0 : 0 ≤ d := ENNReal.toReal_nonneg
    have h2 : E i ∩ box T L' = E i := Set.inter_eq_left.2 (ce_cell_sub hE i)
    have h3 : ce_Q T L g r E (Sum.inl i) - ce_Q T L' g r E (Sum.inl i) = -(g * ((d / e : ℝ) : ℂ)) := by
      change g * ((a / e : ℝ) : ℂ) -
        g * (((volume (E i ∩ box T L')).toReal / e : ℝ) : ℂ) = _
      rw [h2, ← he, div_self h0.ne']
      have : a / e = 1 - d / e := by
        rw [← h1]
        have : d + a ≠ 0 := by rw [h1]; exact h0.ne'
        field_simp
        ring
      rw [this]
      push_cast
      ring
    have h4 : ‖ce_Q T L g r E (Sum.inl i) - ce_Q T L' g r E (Sum.inl i)‖ = ‖g‖ * (d / e) := by
      rw [h3, norm_neg, norm_mul, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
    have h5 : e * (d / e) ^ 2 ≤ d := by
      have : e * (d / e) ^ 2 = d * (d / e) := by field_simp
      rw [this]
      exact mul_le_of_le_one_right hd0 (div_le_one_of_le₀ (by linarith) h0.le)
    have hw : Continuous fun z : Point => wt T (z - ζ) ^ 2 := ce_wt_cont_sub T ζ
    have h6 : d * wt T (p - ζ) ^ 2 ≤ 9 * ∫ z in E i \ box T L, wt T (z - ζ) ^ 2 := by
      have h7 : ∫ _z in E i \ box T L, wt T (p - ζ) ^ 2 = d * wt T (p - ζ) ^ 2 := by
        rw [setIntegral_const]; rfl
      rw [← h7, ← integral_const_mul]
      refine setIntegral_mono_on ((ce_cell_int hE continuous_const i).mono_set Set.sdiff_subset)
        ((ce_cell_int hE (continuous_const.mul hw) i).mono_set Set.sdiff_subset)
        ((hE.meas i).diff (ce_box_meas T L)) fun z hz => ce_wt_sq hT hT1 ?_
      rw [sub_sub_sub_cancel_right]
      exact hE.small i p hp z hz.1
    rw [h4]
    calc _ = ‖g‖ ^ 2 * wt T (p - ζ) ^ 2 * (e * (d / e) ^ 2) := by ring
      _ ≤ ‖g‖ ^ 2 * wt T (p - ζ) ^ 2 * d := mul_le_mul_of_nonneg_left h5 (by positivity)
      _ = ‖g‖ ^ 2 * (d * wt T (p - ζ) ^ 2) := by ring
      _ ≤ ‖g‖ ^ 2 * (9 * ∫ z in E i \ box T L, wt T (z - ζ) ^ 2) :=
          mul_le_mul_of_nonneg_left h6 (sq_nonneg _)
      _ = _ := by ring

theorem ce_E_bound (hE : Cells T L' 1 E) (ext : Fin r → Point) (hT : 0 < T) (hT1 : T ≤ 1) (g : ℂ)
    (x₀ : Fin n ⊕ Fin r) :
    ce_E (ce_Eps E r) (fun x₀ x => wt T (ce_Pos hE.nonempty ext x - ce_Pos hE.nonempty ext x₀))
      (ce_Q T L g r E) (ce_Q T L' g r E) x₀ ≤
      3 * ‖g‖ * √(∫ z in box T L' \ box T L, wt T (z - ce_Pos hE.nonempty ext x₀) ^ 2) := by
  set ζ := ce_Pos hE.nonempty ext x₀
  have hw : Continuous fun z : Point => wt T (z - ζ) ^ 2 := ce_wt_cont_sub T ζ
  have h1 : ∑ z, ce_Eps E r z * wt T (ce_Pos hE.nonempty ext z - ζ) ^ 2 *
      ‖ce_Q T L g r E z - ce_Q T L' g r E z‖ ^ 2 ≤
      (3 * ‖g‖) ^ 2 * ∫ z in box T L' \ box T L, wt T (z - ζ) ^ 2 := by
    rw [ce_eps_sum _ fun i => by simp [ce_Eps]]
    have h2 : ∫ z in box T L' \ box T L, wt T (z - ζ) ^ 2 =
        ∑ i, ∫ z in E i \ box T L, wt T (z - ζ) ^ 2 := by
      rw [← hE.union, Set.iUnion_sdiff]
      exact integral_iUnion_fintype (fun i => (hE.meas i).diff (ce_box_meas T L))
        (fun i j hij => (hE.disj i j hij).mono Set.sdiff_subset Set.sdiff_subset)
        fun i => (ce_cell_int hE hw i).mono_set Set.sdiff_subset
    rw [h2, Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    refine (ce_E_cell hE hT hT1 g ζ i (hE.nonempty i).some_mem).trans (le_of_eq ?_)
    ring
  unfold ce_E
  refine (Real.sqrt_le_sqrt h1).trans (le_of_eq ?_)
  rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by positivity)]

end couplings

/-- The finite model attached to a cell partition: lower bound on the partition function, and
dependence of the correlation functions on the size of the box. -/
theorem cell_core (B : ℝ) (hB : 1 ≤ B) (m : ℕ) :
    ∃ ϑ T₀ : ℝ, 0 < ϑ ∧ 0 < T₀ ∧ T₀ ≤ 1 ∧ ∀ T ∈ Set.Ioc 0 T₀, ∀ a b : ℕ,
    ∃ K : ℝ, 0 ≤ K ∧
    ∀ {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]
      (u v : FermiLiquid.Point → h), ContHyp B T m u v →
      ∀ (L' : ℝ) (n r : ℕ) (E : Fin n → Set FermiLiquid.Point), Cells T L' 1 E →
      ∀ (ext : Fin r → FermiLiquid.Point) (L : ℝ), L ≤ L' → ∀ g : ℂ, ‖g‖ ≤ ϑ * T →
      Real.exp (-(K * (volume (FermiLiquid.box T L)).toReal)) ≤
        ‖Udet (cellC u v E ext) (cellS T L g r E) (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _)‖ ∧
      ∀ (P : Fin a → Fin r × Fin r) (Q : Fin b → Fin r × Fin r),
        ‖Udet (cellC u v E ext) (cellS T L g r E)
              (fun i => (Sum.inr (P i).1, Sum.inr (P i).2))
              (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)) /
            Udet (cellC u v E ext) (cellS T L g r E)
              (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _) -
          Udet (cellC u v E ext) (cellS T L' g r E)
              (fun i => (Sum.inr (P i).1, Sum.inr (P i).2))
              (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)) /
            Udet (cellC u v E ext) (cellS T L' g r E)
              (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _)‖ ≤
        K * ∑ i, √(∫ z in FermiLiquid.box T L' \ FermiLiquid.box T L, wt T (z - ext i) ^ 2) := by
  have hB' : 1 ≤ 256 * B := by linarith
  obtain ⟨ϑ, T₀, hϑ, hT₀, hT₁, hfin⟩ := ce_finite (256 * B) hB' m
  refine ⟨ϑ, T₀, hϑ, hT₀, hT₁, fun T hT a b => ?_⟩
  obtain ⟨K₀, hK₀, hfin⟩ := hfin T hT
  have hT0 : 0 < T := hT.1
  have hT1 : T ≤ 1 := hT.2.trans hT₁
  have hB0 : 0 ≤ B := by linarith
  set K₁ := (2 * (256 * B)) ^ 2 * (ϑ * T) with hK₁
  set K₂ := (2 * (256 * B)) ^ (a + b) * (√(256 * B) * ((a + b) * (K₀ * (3 * (ϑ * T))))) with hK₂
  have hK₁0 : 0 ≤ K₁ := by positivity
  have hK₂0 : 0 ≤ K₂ := by positivity
  refine ⟨K₁ + K₂, by positivity, ?_⟩
  intro h _ _ _ u v hy L' n r E hE ext L hL g hg
  have hyp := ce_cellHyp hB0 hT0 hT1 hy hE ext
  have hq : ∀ L z, ‖ce_Q T L g r E z‖ ≤ ϑ * T := fun L z => (ce_Q_norm hE g z).trans hg
  obtain ⟨h1, h2⟩ := hfin _ _ _ _ hyp (ce_Q T L g r E) (ce_Q T L' g r E) (hq L) (hq L')
  have hC : ce_C (cellVec u E ext) (cellVec v E ext) = cellC u v E ext := rfl
  rw [hC, ce_Q_S hE] at h1
  rw [hC, ce_Q_S hE, ce_Q_S hE] at h2
  constructor
  · set Z := Udet (cellC u v E ext) (cellS T L g r E) (Fin.elim0 : Fin 0 → _)
      (Fin.elim0 : Fin 0 → _)
    have hV : 0 ≤ (volume (box T L)).toReal := ENNReal.toReal_nonneg
    have h3 : (2 * (256 * B)) ^ 2 * ∑ z, ‖(ce_Eps E r z : ℂ) * ce_Q T L g r E z‖ ≤
        (K₁ + K₂) * (volume (box T L)).toReal := by
      calc _ ≤ (2 * (256 * B)) ^ 2 * (ϑ * T * (volume (box T L)).toReal) := by
            refine mul_le_mul_of_nonneg_left ((ce_S_sum hE g).trans ?_) (sq_nonneg _)
            exact mul_le_mul_of_nonneg_right hg hV
        _ = K₁ * (volume (box T L)).toReal := by rw [hK₁]; ring
        _ ≤ _ := mul_le_mul_of_nonneg_right (by linarith) hV
    have h4 : 1 ≤ Real.exp ((K₁ + K₂) * (volume (box T L)).toReal) * ‖Z‖ :=
      h1.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 h3) (norm_nonneg _))
    calc _ ≤ Real.exp (-((K₁ + K₂) * (volume (box T L)).toReal)) *
          (Real.exp ((K₁ + K₂) * (volume (box T L)).toReal) * ‖Z‖) :=
          le_mul_of_one_le_right (Real.exp_pos _).le h4
      _ = ‖Z‖ := by rw [← mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero, one_mul]
  · intro P Q
    refine (h2 a b (fun i => (Sum.inr (P i).1, Sum.inr (P i).2))
      (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2))).trans ?_
    set I : Fin r → ℝ := fun i => √(∫ z in box T L' \ box T L, wt T (z - ext i) ^ 2) with hI
    have hI0 : ∀ i, 0 ≤ I i := fun i => Real.sqrt_nonneg _
    have hS0 : 0 ≤ ∑ i, I i := Finset.sum_nonneg fun i _ => hI0 i
    have h5 : ∀ i : Fin r, K₀ * ce_E (ce_Eps E r)
        (fun x₀ x => wt T (ce_Pos hE.nonempty ext x - ce_Pos hE.nonempty ext x₀))
        (ce_Q T L g r E) (ce_Q T L' g r E) (Sum.inr i) ≤ K₀ * (3 * (ϑ * T)) * ∑ i, I i := by
      intro i
      rw [mul_assoc]
      refine mul_le_mul_of_nonneg_left ((ce_E_bound hE ext hT0 hT1 g (Sum.inr i)).trans ?_) hK₀
      refine mul_le_mul (mul_le_mul_of_nonneg_left hg (by norm_num)) ?_ (Real.sqrt_nonneg _)
        (by positivity)
      exact Finset.single_le_sum (f := I) (fun i _ => hI0 i) (Finset.mem_univ i)
    have h6 : ∀ {c : ℕ} (R : Fin c → Fin r), ∑ i, K₀ * ce_E (ce_Eps E r)
        (fun x₀ x => wt T (ce_Pos hE.nonempty ext x - ce_Pos hE.nonempty ext x₀))
        (ce_Q T L g r E) (ce_Q T L' g r E) (Sum.inr (R i)) ≤
        c * (K₀ * (3 * (ϑ * T)) * ∑ i, I i) := by
      intro c R
      refine (Finset.sum_le_sum fun i _ => h5 (R i)).trans (le_of_eq ?_)
      simp
    calc _ ≤ (2 * (256 * B)) ^ (a + b) * (√(256 * B) * (a * (K₀ * (3 * (ϑ * T)) * ∑ i, I i) +
          b * (K₀ * (3 * (ϑ * T)) * ∑ i, I i))) := by
          refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (add_le_add ?_ ?_)
            (Real.sqrt_nonneg _)) (by positivity)
          · exact h6 fun i => (P i).1
          · exact h6 fun i => (Q i).1
      _ = K₂ * ∑ i, I i := by rw [hK₂]; ring
      _ ≤ (K₁ + K₂) * ∑ i, I i := mul_le_mul_of_nonneg_right (by linarith) hS0

end

end FLP

/-! ### Part Limit -/

/-!
From the finite model to the infinite-volume limit: the series of determinants for the finite
model attached to a partition of the box into small cells converges to the interacting
correlation functions, and the bounds for the finite model pass to the limit.
-/

namespace FLP

open scoped BigOperators Nat ComplexInnerProductSpace
open MeasureTheory

noncomputable section

/-! ### The box and its partitions -/

theorem li_cube_closed (L : ℝ) : IsClosed {x : FermiLiquid.Space | ∀ i, |x i| ≤ L} := by
  simp only [Set.ofPred_forall]
  refine isClosed_iInter fun i => ?_
  exact isClosed_le (by fun_prop) continuous_const

theorem li_box_meas (T L : ℝ) : MeasurableSet (FermiLiquid.box T L) :=
  measurableSet_Ico.prod (li_cube_closed L).measurableSet

theorem li_box_bounded (T L : ℝ) : Bornology.IsBounded (FermiLiquid.box T L) := by
  refine (Metric.isBounded_Ico 0 (1 / T)).prod ?_
  have h : {x : FermiLiquid.Space | ∀ i, |x i| ≤ L} ⊆ Metric.closedBall 0 (√3 * |L|) := by
    intro x hx
    rw [mem_closedBall_zero_iff, EuclideanSpace.norm_eq]
    have : ∑ i, ‖x i‖ ^ 2 ≤ 3 * |L| ^ 2 := by
      calc ∑ i, ‖x i‖ ^ 2 ≤ ∑ i : Fin 3, |L| ^ 2 := by
            refine Finset.sum_le_sum fun i _ => ?_
            exact pow_le_pow_left₀ (norm_nonneg _) ((hx i).trans (le_abs_self L)) 2
        _ = 3 * |L| ^ 2 := by simp
    calc √(∑ i, ‖x i‖ ^ 2) ≤ √(3 * |L| ^ 2) := Real.sqrt_le_sqrt this
      _ = √3 * |L| := by
        rw [Real.sqrt_mul (by norm_num), Real.sqrt_sq (abs_nonneg L)]
  exact Metric.isBounded_closedBall.subset h

theorem li_box_lt_top (T L : ℝ) : volume (FermiLiquid.box T L) < ⊤ :=
  (li_box_bounded T L).measure_lt_top

theorem li_box_mono (T : ℝ) : Monotone (FermiLiquid.box T) := by
  intro L L' h
  exact Set.prod_mono le_rfl fun x hx i => (hx i).trans h

theorem li_box_sub_strip (T L : ℝ) : FermiLiquid.box T L ⊆ strip T :=
  Set.prod_mono le_rfl (Set.subset_univ _)

theorem li_strip_meas (T : ℝ) : MeasurableSet (strip T) :=
  measurableSet_Ico.prod MeasurableSet.univ

theorem li_box_nonempty {T L : ℝ} (hT : 0 < T) (hL : 0 ≤ L) : (FermiLiquid.box T L).Nonempty := by
  refine ⟨(0, 0), ⟨le_rfl, by positivity⟩, fun i => ?_⟩
  simpa using hL

/-- The box has finite partitions into arbitrarily small measurable cells. -/
theorem li_cells_exist (T L : ℝ) {δ : ℝ} (hδ : 0 < δ) :
    ∃ (n : ℕ) (E : Fin n → Set FermiLiquid.Point), Cells T L δ E := by
  classical
  obtain ⟨t, ht, hcov⟩ := Metric.totallyBounded_iff.1
    ((Bornology.IsBounded.isCompact_closure (li_box_bounded T L)).totallyBounded.subset
      subset_closure) (δ / 2) (half_pos hδ)
  let N := ht.toFinset.card
  let x : Fin N → FermiLiquid.Point := fun k => (ht.toFinset.equivFin.symm k : FermiLiquid.Point)
  have hx : ∀ y ∈ t, ∃ k, x k = y := by
    intro y hy
    refine ⟨ht.toFinset.equivFin ⟨y, ht.mem_toFinset.2 hy⟩, ?_⟩
    simp [x]
  let f : Fin N → Set FermiLiquid.Point :=
    fun k => Metric.ball (x k) (δ / 2) ∩ FermiLiquid.box T L
  have hfm : ∀ k, MeasurableSet (f k) := fun k => measurableSet_ball.inter (li_box_meas T L)
  have hFm : ∀ k, MeasurableSet (disjointed f k) := fun k =>
    disjointedRec (fun _ _ ht => MeasurableSet.diff ht <| hfm _) (hfm k)
  have hFu : ⋃ k, disjointed f k = FermiLiquid.box T L := by
    rw [iUnion_disjointed]
    apply Set.Subset.antisymm
    · exact Set.iUnion_subset fun k => Set.inter_subset_right
    · intro z hz
      obtain ⟨y, hy, hzy⟩ := Set.mem_iUnion₂.1 (hcov hz)
      obtain ⟨k, rfl⟩ := hx y hy
      exact Set.mem_iUnion.2 ⟨k, hzy, hz⟩
  let e := (Fintype.equivFin {k : Fin N // (disjointed f k).Nonempty})
  refine ⟨_, fun i => disjointed f (e.symm i), ?_, ?_, ?_, ?_, ?_⟩
  · exact fun i => hFm _
  · intro i j hij
    refine disjoint_disjointed f fun h => hij ?_
    exact e.symm.injective (Subtype.ext h)
  · rw [← hFu]
    apply Set.Subset.antisymm
    · exact Set.iUnion_subset fun i => Set.subset_iUnion (disjointed f) _
    · intro z hz
      obtain ⟨k, hk⟩ := Set.mem_iUnion.1 hz
      refine Set.mem_iUnion.2 ⟨e ⟨k, ⟨z, hk⟩⟩, ?_⟩
      simpa using hk
  · exact fun i => (e.symm i).2
  · intro i z hz z' hz'
    have h1 := (disjointed_subset f _ hz).1
    have h2 := (disjointed_subset f _ hz').1
    rw [← dist_eq_norm]
    have h3 := dist_triangle_right z z' (x (e.symm i))
    rw [Metric.mem_ball] at h1 h2
    linarith

/-! ### The correlation functions as a single series of determinants -/

/-- The product of the two determinants with external pairs `P`, `Q` and vertices `z`. -/
def li_dd {X : Type} (C : X → X → ℂ) {a b n : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X)
    (z : Fin n → X) : ℂ :=
  Matrix.det (Matrix.of fun i j =>
      C (Sum.elim (fun i => (P i).1) z i) (Sum.elim (fun i => (P i).2) z j)) *
    Matrix.det (Matrix.of fun i j =>
      C (Sum.elim (fun i => (Q i).1) z i) (Sum.elim (fun i => (Q i).2) z j))

theorem li_udet_def {X : Type} [Fintype X] (C : X → X → ℂ) (s : X → ℂ) {a b : ℕ}
    (P : Fin a → X × X) (Q : Fin b → X × X) :
    Udet C s P Q = ∑' n : ℕ, (1 / (n ! : ℂ)) * ∑ z : Fin n → X, (∏ i, s (z i)) * li_dd C P Q z :=
  rfl

theorem li_integral_pi_zero (S : Set FermiLiquid.Point) (f : (Fin 0 → FermiLiquid.Point) → ℂ)
    (w : Fin 0 → FermiLiquid.Point) :
    ∫ u in Set.univ.pi (fun _ : Fin 0 => S), f u = f w := by
  have h1 : Set.univ.pi (fun _ : Fin 0 => S) = Set.univ := by
    ext z; simp
  rw [h1, Measure.restrict_univ, Measure.volume_pi_eq_dirac w, integral_dirac]

theorem li_wick_zero (T : ℝ) {a n : ℕ} (x y : Fin a → FermiLiquid.Point)
    (z : Fin n → FermiLiquid.Point) (u : Fin 0 → FermiLiquid.Point) :
    FermiLiquid.wick T (Sum.elim x (Sum.elim z u)) (Sum.elim y (Sum.elim z u)) =
      Matrix.det (Matrix.of fun i j =>
        FermiLiquid.propagator T (Sum.elim x z i - Sum.elim y z j)) := by
  let e : Fin a ⊕ (Fin n ⊕ Fin 0) ≃ Fin a ⊕ Fin n :=
    Equiv.sumCongr (Equiv.refl _) (Equiv.sumEmpty _ _)
  rw [← Matrix.det_submatrix_equiv_self e]
  unfold FermiLiquid.wick
  congr 1
  ext i j
  rcases i with i | i | i
  · rcases j with j | j | j
    · rfl
    · rfl
    · exact j.elim0
  · rcases j with j | j | j
    · rfl
    · rfl
    · exact j.elim0
  · exact i.elim0

theorem li_vertex (T L : ℝ) {a b : ℕ} (X : FermiLiquid.External a) (Y : FermiLiquid.External b)
    (n : ℕ) :
    FermiLiquid.vertexIntegral T L X Y n 0 0 =
      ∫ z in Set.univ.pi (fun _ : Fin n => FermiLiquid.box T L),
        li_dd (fun x y => FermiLiquid.propagator T (x - y)) X Y z := by
  unfold FermiLiquid.vertexIntegral
  refine integral_congr_ae (Filter.Eventually.of_forall fun z => ?_)
  simp only
  rw [li_integral_pi_zero _ _ Fin.elim0, li_integral_pi_zero _ _ Fin.elim0, li_wick_zero,
    li_wick_zero]
  rfl

/-- Without a counterterm only the quartic vertices contribute. -/
theorem li_unnorm (T L : ℝ) (g : ℂ) {a b : ℕ} (X : FermiLiquid.External a)
    (Y : FermiLiquid.External b) :
    FermiLiquid.unnormalized T L 0 g X Y = ∑' n : ℕ, (1 / (n ! : ℂ)) * (g ^ n *
      ∫ z in Set.univ.pi (fun _ : Fin n => FermiLiquid.box T L),
        li_dd (fun x y => FermiLiquid.propagator T (x - y)) X Y z) := by
  unfold FermiLiquid.unnormalized
  have hinj : Function.Injective (fun n : ℕ => ((n, 0, 0) : ℕ × ℕ × ℕ)) := by
    intro n n' h
    exact (Prod.ext_iff.1 h).1
  rw [← hinj.tsum_eq]
  · refine tsum_congr fun n => ?_
    rw [li_vertex]
    simp only [neg_zero, pow_zero, Nat.factorial_zero, Nat.cast_one]
    ring
  · intro m hm
    rw [Function.mem_support] at hm
    obtain ⟨n, p, q⟩ := m
    have hp : p = 0 := by
      by_contra h
      apply hm
      simp [h]
    have hq : q = 0 := by
      by_contra h
      apply hm
      simp [h]
    subst hp hq
    exact ⟨n, rfl⟩

/-! ### The finite model as an integral over step functions -/

theorem li_index_meas {α X : Type} [MeasurableSpace α] [Fintype X]
    (c : α → X) (hc : ∀ x, MeasurableSet (c ⁻¹' {x})) (n : ℕ) (F : (Fin n → X) → ℂ) :
    Measurable (fun z : Fin n → α => F (fun i => c (z i))) := by
  classical
  let _ : MeasurableSpace X := ⊤
  have _ : MeasurableSingletonClass X := ⟨fun _ => trivial⟩
  have hcm : Measurable c := measurable_to_countable' hc
  have h3 : Measurable (fun (x : Fin n → α) i => c (x i)) :=
    Measurable.of_eval fun i => hcm.comp (measurable_pi_apply i)
  exact (measurable_of_finite F).comp h3

/-- The integral of a function of the cell indices is a finite sum. -/
theorem li_sum_eq_integral {α X : Type} [MeasurableSpace α] [Fintype X]
    (μ : Measure α) [IsFiniteMeasure μ]
    (c : α → X) (hc : ∀ x, MeasurableSet (c ⁻¹' {x})) (n : ℕ) (F : (Fin n → X) → ℂ) :
    ∫ z : Fin n → α, F (fun i => c (z i)) ∂(Measure.pi fun _ => μ) =
      ∑ x : Fin n → X, (∏ i, ((μ (c ⁻¹' {x i})).toReal : ℂ)) * F x := by
  classical
  let _ : MeasurableSpace X := ⊤
  have _ : MeasurableSingletonClass X := ⟨fun _ => trivial⟩
  have hcm : Measurable c := measurable_to_countable' hc
  have h1 := Measure.pi_map_pi (μ := fun _ : Fin n => μ) (f := fun _ => c)
    (fun _ => hcm.aemeasurable)
  have h3 : Measurable (fun (x : Fin n → α) i => c (x i)) :=
    Measurable.of_eval fun i => hcm.comp (measurable_pi_apply i)
  have h2 : ∫ z : Fin n → α, F (fun i => c (z i)) ∂(Measure.pi fun _ => μ) =
      ∫ x, F x ∂((Measure.pi fun _ => μ).map (fun (x : Fin n → α) i => c (x i))) := by
    rw [integral_map h3.aemeasurable (measurable_of_finite F).aestronglyMeasurable]
  rw [h2, h1, integral_fintype (Integrable.of_finite)]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [measureReal_def, Measure.pi_singleton, ENNReal.toReal_prod, Complex.real_smul,
    Complex.ofReal_prod]
  congr 1
  refine Finset.prod_congr rfl fun i _ => ?_
  rw [Measure.map_apply hcm (measurableSet_singleton _)]

open Classical in
/-- The index of the cell which contains a given point (with a default value). -/
def li_cell {n r : ℕ} (E : Fin n → Set FermiLiquid.Point) (i₀ : Fin n ⊕ Fin r)
    (z : FermiLiquid.Point) : Fin n ⊕ Fin r :=
  if h : ∃ i, z ∈ E i then Sum.inl h.choose else i₀

theorem li_cell_of_mem {T L δ : ℝ} {n r : ℕ} {E : Fin n → Set FermiLiquid.Point}
    (hE : Cells T L δ E) (i₀ : Fin n ⊕ Fin r) {z : FermiLiquid.Point} {i : Fin n}
    (hz : z ∈ E i) : li_cell E i₀ z = Sum.inl i := by
  have h : ∃ i, z ∈ E i := ⟨i, hz⟩
  rw [li_cell, dite_eq_left h]
  congr 1
  by_contra hne
  exact Set.disjoint_left.1 (hE.disj _ _ hne) h.choose_spec hz

theorem li_cell_of_notMem {n r : ℕ} {E : Fin n → Set FermiLiquid.Point}
    (i₀ : Fin n ⊕ Fin r) {z : FermiLiquid.Point} (hz : ¬ ∃ i, z ∈ E i) :
    li_cell E i₀ z = i₀ := by
  rw [li_cell, dite_eq_right hz]

theorem li_cell_meas {T L δ : ℝ} {n r : ℕ} {E : Fin n → Set FermiLiquid.Point}
    (hE : Cells T L δ E) (i₀ x : Fin n ⊕ Fin r) : MeasurableSet (li_cell E i₀ ⁻¹' {x}) := by
  classical
  have h : li_cell E i₀ ⁻¹' {x} = (⋃ i, if Sum.inl i = x then E i else ∅) ∪
      (if i₀ = x then (⋃ i, E i)ᶜ else ∅) := by
    ext z
    by_cases hz : ∃ i, z ∈ E i
    · obtain ⟨i, hi⟩ := hz
      have hz : z ∈ ⋃ i, E i := Set.mem_iUnion.2 ⟨i, hi⟩
      rw [Set.mem_preimage, li_cell_of_mem hE i₀ hi, Set.mem_singleton_iff, Set.mem_union]
      constructor
      · intro h
        left
        exact Set.mem_iUnion.2 ⟨i, by rwa [ite_eq_left h]⟩
      · rintro (h | h)
        · obtain ⟨j, hj⟩ := Set.mem_iUnion.1 h
          split_ifs at hj with hjx
          · rw [← hjx]
            congr 1
            by_contra hne
            exact Set.disjoint_left.1 (hE.disj _ _ hne) hi hj
          · exact hj.elim
        · split_ifs at h with hjx
          · exact absurd hz h
          · exact h.elim
    · have hz' : z ∉ ⋃ i, E i := fun h => hz (Set.mem_iUnion.1 h)
      rw [Set.mem_preimage, li_cell_of_notMem i₀ hz, Set.mem_singleton_iff, Set.mem_union]
      constructor
      · intro h
        right
        rw [ite_eq_left h]
        exact hz'
      · rintro (h | h)
        · obtain ⟨j, hj⟩ := Set.mem_iUnion.1 h
          split_ifs at hj with hjx
          · exact absurd ⟨j, hj⟩ hz
          · exact hj.elim
        · split_ifs at h with hjx
          · exact hjx
          · exact h.elim
  rw [h]
  refine (MeasurableSet.iUnion fun i => ?_).union ?_
  · split_ifs
    · exact hE.meas i
    · exact MeasurableSet.empty
  · split_ifs
    · exact (MeasurableSet.iUnion hE.meas).compl
    · exact MeasurableSet.empty

theorem li_cellS_eq {T L L' δ : ℝ} (hL : L ≤ L') {n r : ℕ} {E : Fin n → Set FermiLiquid.Point}
    (hE : Cells T L' δ E) (i₀ : Fin n ⊕ Fin r) (g : ℂ) (x : Fin n ⊕ Fin r) :
    cellS T L g r E x =
      g * (((volume.restrict (FermiLiquid.box T L)) (li_cell E i₀ ⁻¹' {x})).toReal : ℂ) := by
  have hsub : FermiLiquid.box T L ⊆ ⋃ i, E i := by
    rw [hE.union]; exact li_box_mono T hL
  rw [Measure.restrict_apply (li_cell_meas hE i₀ x)]
  rcases x with i | j
  · have h : li_cell E i₀ ⁻¹' {Sum.inl i} ∩ FermiLiquid.box T L = E i ∩ FermiLiquid.box T L := by
      ext z
      refine and_congr_left fun hz => ?_
      obtain ⟨j, hj⟩ := Set.mem_iUnion.1 (hsub hz)
      rw [Set.mem_preimage, li_cell_of_mem hE i₀ hj, Set.mem_singleton_iff, Sum.inl.injEq]
      constructor
      · rintro rfl; exact hj
      · intro hi
        by_contra hne
        exact Set.disjoint_left.1 (hE.disj _ _ hne) hj hi
    rw [h]
    rfl
  · have h : li_cell E i₀ ⁻¹' {Sum.inr j} ∩ FermiLiquid.box T L = ∅ := by
      ext z
      simp only [Set.mem_inter_iff, Set.mem_empty_iff_false, iff_false, not_and]
      intro h1 hz
      obtain ⟨j, hj⟩ := Set.mem_iUnion.1 (hsub hz)
      rw [Set.mem_preimage, li_cell_of_mem hE i₀ hj, Set.mem_singleton_iff] at h1
      cases h1
    rw [h]
    simp [cellS]

theorem li_box_finite (T L : ℝ) : IsFiniteMeasure (volume.restrict (FermiLiquid.box T L)) :=
  ⟨by rw [Measure.restrict_apply_univ]; exact li_box_lt_top T L⟩

theorem li_udet_cell {T L L' δ : ℝ} (hL : L ≤ L') {n r : ℕ} {E : Fin n → Set FermiLiquid.Point}
    (hE : Cells T L' δ E) (i₀ : Fin n ⊕ Fin r) (g : ℂ)
    (C : Fin n ⊕ Fin r → Fin n ⊕ Fin r → ℂ) {a b : ℕ}
    (P : Fin a → (Fin n ⊕ Fin r) × (Fin n ⊕ Fin r))
    (Q : Fin b → (Fin n ⊕ Fin r) × (Fin n ⊕ Fin r)) :
    Udet C (cellS T L g r E) P Q = ∑' k : ℕ, (1 / (k ! : ℂ)) * (g ^ k *
      ∫ z in Set.univ.pi (fun _ : Fin k => FermiLiquid.box T L),
        li_dd C P Q (fun i => li_cell E i₀ (z i))) := by
  rw [li_udet_def]
  refine tsum_congr fun k => ?_
  congr 1
  have := li_box_finite T L
  rw [volume_pi, Measure.restrict_pi_pi,
    li_sum_eq_integral _ (li_cell E i₀) (li_cell_meas hE i₀) k (li_dd C P Q), Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [← mul_assoc]
  congr 1
  simp_rw [li_cellS_eq hL hE i₀ g]
  rw [Finset.prod_mul_distrib]
  simp

/-! ### Bounds and pointwise convergence -/

theorem li_dd_bound {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]
    {B : ℝ} (hB : 0 ≤ B) {X : Type} (u v : X → h) (hu : ∀ x, ‖u x‖ ^ 2 ≤ B)
    (hv : ∀ x, ‖v x‖ ^ 2 ≤ B) {a b n : ℕ} (P : Fin a → X × X) (Q : Fin b → X × X)
    (z : Fin n → X) :
    ‖li_dd (fun x y => (⟪v y, u x⟫ : ℂ)) P Q z‖ ≤ (2 * B) ^ (a + n) * (2 * B) ^ (b + n) := by
  have h1 := gram_bound B hB (fun i => u (Sum.elim (fun i => (P i).1) z i))
    (fun j => v (Sum.elim (fun i => (P i).2) z j)) (fun _ => hu _) (fun _ => hv _)
  have h2 := gram_bound B hB (fun i => u (Sum.elim (fun i => (Q i).1) z i))
    (fun j => v (Sum.elim (fun i => (Q i).2) z j)) (fun _ => hu _) (fun _ => hv _)
  rw [Fintype.card_sum, Fintype.card_fin, Fintype.card_fin] at h1 h2
  rw [li_dd, norm_mul]
  exact mul_le_mul h1 h2 (norm_nonneg _) (by positivity)

theorem li_cellVec_bound {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B : ℝ} (hB : 0 ≤ B) (u : FermiLiquid.Point → h) (hu : ∀ x, ‖u x‖ ^ 2 ≤ B)
    {T L δ : ℝ} {n r : ℕ} {E : Fin n → Set FermiLiquid.Point} (hE : Cells T L δ E)
    (ext : Fin r → FermiLiquid.Point) (x : Fin n ⊕ Fin r) : ‖cellVec u E ext x‖ ^ 2 ≤ B := by
  rcases x with i | j
  · have h1 : ∀ z, ‖u z‖ ≤ √B := fun z => Real.le_sqrt_of_sq_le (hu z)
    have hfin : volume (E i) < ⊤ := by
      refine lt_of_le_of_lt (measure_mono ?_) (li_box_lt_top T L)
      rw [← hE.union]
      exact Set.subset_iUnion E i
    have : IsFiniteMeasure (volume.restrict (E i)) :=
      ⟨by rw [Measure.restrict_apply_univ]; exact hfin⟩
    have h2 : ‖⨍ z in E i, u z‖ ≤ √B := by
      rw [average_eq, norm_smul, norm_inv, Real.norm_of_nonneg measureReal_nonneg]
      have h3 := norm_integral_le_of_norm_le_const (μ := volume.restrict (E i)) (f := u)
        (Filter.Eventually.of_forall h1)
      rcases eq_or_lt_of_le (measureReal_nonneg (μ := volume.restrict (E i)) (s := Set.univ))
        with h0 | h0
      · rw [← h0]; simp
      · rw [inv_mul_le_iff₀ h0, mul_comm]
        exact h3
    calc ‖cellVec u E ext (Sum.inl i)‖ ^ 2 = ‖⨍ z in E i, u z‖ ^ 2 := rfl
      _ ≤ (√B) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h2 2
      _ = B := Real.sq_sqrt hB
  · exact hu _

/-- The averages over the cells containing `z` converge to the value at `z`, for almost all `z`. -/
theorem li_cell_tendsto {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B : ℝ} (u : FermiLiquid.Point → h) (huc : Continuous u)
    (hu : ∀ x, ‖u x‖ ^ 2 ≤ B) {T L : ℝ} {r : ℕ} (ext : Fin r → FermiLiquid.Point)
    (n : ℕ → ℕ) (E : ∀ N, Fin (n N) → Set FermiLiquid.Point)
    (hE : ∀ N : ℕ, Cells T L (1 / ((N : ℝ) + 1)) (E N)) (i₀ : ∀ N, Fin (n N) ⊕ Fin r) :
    ∀ᵐ z ∂(volume.restrict (FermiLiquid.box T L)),
      Filter.Tendsto (fun N => cellVec u (E N) ext (li_cell (E N) (i₀ N) z)) Filter.atTop
        (nhds (u z)) := by
  have h1 : ∀ᵐ z ∂(volume.restrict (FermiLiquid.box T L)),
      ∀ N i, volume (E N i) = 0 → z ∉ E N i := by
    rw [ae_all_iff]
    intro N
    rw [ae_all_iff]
    intro i
    by_cases h0 : volume (E N i) = 0
    · filter_upwards [ae_restrict_of_ae (measure_eq_zero_iff_ae_notMem.1 h0)] with z hz _
      exact hz
    · exact Filter.Eventually.of_forall fun z h => absurd h h0
  filter_upwards [h1, ae_restrict_mem (li_box_meas T L)] with z hz hzb
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨δ, hδ, hδu⟩ := Metric.continuous_iff.1 huc z (ε / 2) (half_pos hε)
  obtain ⟨N₀, hN₀⟩ := exists_nat_one_div_lt hδ
  refine ⟨N₀, fun N hN => ?_⟩
  obtain ⟨i, hi⟩ := Set.mem_iUnion.1 ((hE N).union.symm ▸ hzb)
  rw [li_cell_of_mem (hE N) _ hi]
  have hpos : volume (E N i) ≠ 0 := fun h0 => hz N i h0 hi
  have hfin : volume (E N i) ≠ ⊤ := by
    refine (lt_of_le_of_lt (measure_mono ?_) (li_box_lt_top T L)).ne
    rw [← (hE N).union]
    exact Set.subset_iUnion (E N) i
  have hint : IntegrableOn u (E N i) := by
    refine Measure.integrableOn_of_bounded (M := √B) hfin huc.aestronglyMeasurable ?_
    exact Filter.Eventually.of_forall fun z => Real.le_sqrt_of_sq_le (hu z)
  have hsmall : ∀ᵐ w ∂(volume.restrict (E N i)), u w ∈ Metric.closedBall (u z) (ε / 2) := by
    filter_upwards [ae_restrict_mem ((hE N).meas i)] with w hw
    have h2 : dist w z < δ := by
      rw [dist_eq_norm]
      calc ‖w - z‖ ≤ 1 / ((N : ℝ) + 1) := (hE N).small i w hw z hi
        _ ≤ 1 / ((N₀ : ℝ) + 1) := by
          apply one_div_le_one_div_of_le
          · positivity
          · have : (N₀ : ℝ) ≤ N := by exact_mod_cast hN
            linarith
        _ < δ := hN₀
    exact (hδu w h2).le
  have hmem := Convex.set_average_mem (convex_closedBall (u z) (ε / 2))
    Metric.isClosed_closedBall hpos hfin hsmall hint
  exact lt_of_le_of_lt (Metric.mem_closedBall.1 hmem) (half_lt_self hε)

theorem li_det_tendsto {ι : Type} [Fintype ι] [DecidableEq ι] {M : ℕ → ι → ι → ℂ}
    {M' : ι → ι → ℂ}
    (hM : ∀ i j, Filter.Tendsto (fun N => M N i j) Filter.atTop (nhds (M' i j))) :
    Filter.Tendsto (fun N => Matrix.det (Matrix.of fun i j => M N i j)) Filter.atTop
      (nhds (Matrix.det (Matrix.of fun i j => M' i j))) := by
  have h1 : Continuous (fun A : ι → ι → ℂ => Matrix.det (Matrix.of fun i j => A i j)) := by
    refine Continuous.matrix_det ?_
    exact continuous_id
  have h2 : Filter.Tendsto M Filter.atTop (nhds M') := by
    rw [tendsto_pi_nhds]
    intro i
    rw [tendsto_pi_nhds]
    exact hM i
  exact (h1.tendsto M').comp h2

theorem li_dd_tendsto {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B T : ℝ} {m : ℕ} {u v : FermiLiquid.Point → h} (hyp : ContHyp B T m u v)
    {L L' : ℝ} (hL : L ≤ L') {r : ℕ} (ext : Fin r → FermiLiquid.Point)
    (n : ℕ → ℕ) (E : ∀ N, Fin (n N) → Set FermiLiquid.Point)
    (hE : ∀ N : ℕ, Cells T L' (1 / ((N : ℝ) + 1)) (E N)) (i₀ : ∀ N, Fin (n N) ⊕ Fin r)
    {a b : ℕ} (P : Fin a → Fin r × Fin r) (Q : Fin b → Fin r × Fin r) (k : ℕ) :
    ∀ᵐ z ∂(Measure.pi fun _ : Fin k => volume.restrict (FermiLiquid.box T L)),
      Filter.Tendsto (fun N => li_dd (cellC u v (E N) ext)
          (fun i => (Sum.inr (P i).1, Sum.inr (P i).2)) (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2))
          (fun i => li_cell (E N) (i₀ N) (z i))) Filter.atTop
        (nhds (li_dd (fun x y => FermiLiquid.propagator T (x - y))
          (fun i => (ext (P i).1, ext (P i).2)) (fun i => (ext (Q i).1, ext (Q i).2)) z)) := by
  have h1 : ∀ᵐ z ∂(volume.restrict (FermiLiquid.box T L)),
      Filter.Tendsto (fun N => cellVec u (E N) ext (li_cell (E N) (i₀ N) z)) Filter.atTop
        (nhds (u z)) ∧
      Filter.Tendsto (fun N => cellVec v (E N) ext (li_cell (E N) (i₀ N) z)) Filter.atTop
        (nhds (v z)) :=
    ae_mono (Measure.restrict_mono (li_box_mono T hL) le_rfl)
      ((li_cell_tendsto u hyp.cont_u hyp.norm_u ext n E hE i₀).and
        (li_cell_tendsto v hyp.cont_v hyp.norm_v ext n E hE i₀))
  have := li_box_finite T L
  have h2 : ∀ᵐ z ∂(Measure.pi fun _ : Fin k => volume.restrict (FermiLiquid.box T L)), ∀ i,
      Filter.Tendsto (fun N => cellVec u (E N) ext (li_cell (E N) (i₀ N) (z i))) Filter.atTop
        (nhds (u (z i))) ∧
      Filter.Tendsto (fun N => cellVec v (E N) ext (li_cell (E N) (i₀ N) (z i))) Filter.atTop
        (nhds (v (z i))) :=
    ae_all_iff.2 fun i => (Measure.tendsto_eval_ae_ae
      (μ := fun _ : Fin k => volume.restrict (FermiLiquid.box T L)) (i := i)).eventually h1
  filter_upwards [h2] with z hz
  have key : ∀ {c : ℕ} (R : Fin c → Fin r × Fin r), Filter.Tendsto (fun N => Matrix.det
      (Matrix.of fun i j => cellC u v (E N) ext
        (Sum.elim (fun i => (Sum.inr (R i).1 : Fin (n N) ⊕ Fin r))
          (fun i => li_cell (E N) (i₀ N) (z i)) i)
        (Sum.elim (fun i => (Sum.inr (R i).2 : Fin (n N) ⊕ Fin r))
          (fun i => li_cell (E N) (i₀ N) (z i)) j))) Filter.atTop
      (nhds (Matrix.det (Matrix.of fun i j => FermiLiquid.propagator T
        (Sum.elim (fun i => ext (R i).1) z i - Sum.elim (fun i => ext (R i).2) z j)))) := by
    intro c R
    refine li_det_tendsto (M := fun N i j => cellC u v (E N) ext
        (Sum.elim (fun i => (Sum.inr (R i).1 : Fin (n N) ⊕ Fin r))
          (fun i => li_cell (E N) (i₀ N) (z i)) i)
        (Sum.elim (fun i => (Sum.inr (R i).2 : Fin (n N) ⊕ Fin r))
          (fun i => li_cell (E N) (i₀ N) (z i)) j)) fun i j => ?_
    rw [← hyp.inner_eq]
    unfold cellC
    refine Filter.Tendsto.inner ?_ ?_
    · rcases j with j | j
      · exact tendsto_const_nhds
      · exact (hz j).2
    · rcases i with i | i
      · exact tendsto_const_nhds
      · exact (hz i).1
  exact (key P).mul (key Q)

/-- The majorant of the series of determinants. -/
def li_bd (B V γ : ℝ) (a b k : ℕ) : ℝ :=
  1 / (k ! : ℝ) * (γ ^ k * ((2 * B) ^ (a + k) * (2 * B) ^ (b + k) * V ^ k))

theorem li_bd_summable (B V γ : ℝ) (a b : ℕ) : Summable (li_bd B V γ a b) := by
  have h1 := (Real.summable_pow_div_factorial (γ * (2 * B) ^ 2 * V)).mul_left ((2 * B) ^ (a + b))
  refine h1.congr fun k => ?_
  rw [li_bd]
  generalize 2 * B = x
  ring

theorem li_term_bound {T L : ℝ} {k : ℕ} (D : (Fin k → FermiLiquid.Point) → ℂ) {M : ℝ}
    (hD : ∀ z, ‖D z‖ ≤ M) :
    ‖∫ z in Set.univ.pi (fun _ : Fin k => FermiLiquid.box T L), D z‖ ≤
      M * (volume (FermiLiquid.box T L)).toReal ^ k := by
  have := li_box_finite T L
  rw [volume_pi, Measure.restrict_pi_pi]
  refine (norm_integral_le_of_norm_le_const (C := M)
    (Filter.Eventually.of_forall hD)).trans (le_of_eq ?_)
  congr 1
  rw [measureReal_def, Measure.pi_univ, ENNReal.toReal_prod]
  simp

theorem li_series_bound {B γ T L : ℝ} {g : ℂ} (hg : ‖g‖ ≤ γ) {a b k : ℕ} (D : (Fin k → FermiLiquid.Point) → ℂ)
    (hD : ∀ z, ‖D z‖ ≤ (2 * B) ^ (a + k) * (2 * B) ^ (b + k)) :
    ‖(1 / (k ! : ℂ)) * (g ^ k *
      ∫ z in Set.univ.pi (fun _ : Fin k => FermiLiquid.box T L), D z)‖ ≤
      li_bd B (volume (FermiLiquid.box T L)).toReal γ a b k := by
  rw [norm_mul, norm_mul, li_bd, norm_pow]
  have h1 : ‖(1 / (k ! : ℂ))‖ = 1 / (k ! : ℝ) := by simp
  rw [h1]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  have h2 := li_term_bound (T := T) (L := L) D hD
  exact mul_le_mul (pow_le_pow_left₀ (norm_nonneg _) hg _) h2 (norm_nonneg _)
    (pow_nonneg ((norm_nonneg _).trans hg) _)

/-! ### Convergence of the finite model, and analyticity in the coupling -/

theorem li_udet_tendsto {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B T : ℝ} (hB : 0 ≤ B) (hT : 0 < T) {m : ℕ} {u v : FermiLiquid.Point → h}
    (hyp : ContHyp B T m u v) {L L' : ℝ} (hL : L ≤ L') (hL' : 0 ≤ L') {r : ℕ}
    (ext : Fin r → FermiLiquid.Point) (n : ℕ → ℕ) (E : ∀ N, Fin (n N) → Set FermiLiquid.Point)
    (hE : ∀ N : ℕ, Cells T L' (1 / ((N : ℝ) + 1)) (E N)) (g : ℂ)
    {a b : ℕ} (P : Fin a → Fin r × Fin r) (Q : Fin b → Fin r × Fin r) :
    Filter.Tendsto (fun N => Udet (cellC u v (E N) ext) (cellS T L g r (E N))
          (fun i => (Sum.inr (P i).1, Sum.inr (P i).2)) (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)))
      Filter.atTop
      (nhds (FermiLiquid.unnormalized T L 0 g
          (fun i => (ext (P i).1, ext (P i).2)) (fun i => (ext (Q i).1, ext (Q i).2)))) := by
  have hne : ∀ N, Nonempty (Fin (n N) ⊕ Fin r) := by
    intro N
    obtain ⟨z, hz⟩ := li_box_nonempty hT hL'
    rw [← (hE N).union] at hz
    obtain ⟨i, _⟩ := Set.mem_iUnion.1 hz
    exact ⟨Sum.inl i⟩
  let i₀ : ∀ N, Fin (n N) ⊕ Fin r := fun N => (hne N).some
  rw [li_unnorm]
  have h1 : ∀ N, Udet (cellC u v (E N) ext) (cellS T L g r (E N))
      (fun i => (Sum.inr (P i).1, Sum.inr (P i).2)) (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)) =
      _ := fun N => li_udet_cell hL (hE N) (i₀ N) g _ _ _
  simp only [h1]
  refine tendsto_tsum_of_dominated_convergence
    (li_bd_summable B (volume (FermiLiquid.box T L)).toReal ‖g‖ a b) ?_ ?_
  · intro k
    refine Filter.Tendsto.const_mul _ (Filter.Tendsto.const_mul _ ?_)
    rw [volume_pi, Measure.restrict_pi_pi]
    have := li_box_finite T L
    refine tendsto_integral_of_dominated_convergence
      (fun _ => (2 * B) ^ (a + k) * (2 * B) ^ (b + k)) ?_ (integrable_const _) ?_ ?_
    · intro N
      exact (li_index_meas (li_cell (E N) (i₀ N)) (li_cell_meas (hE N) (i₀ N)) k
        (li_dd (cellC u v (E N) ext) (fun i => (Sum.inr (P i).1, Sum.inr (P i).2))
          (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)))).aestronglyMeasurable
    · intro N
      exact Filter.Eventually.of_forall fun z => li_dd_bound hB _ _
        (li_cellVec_bound hB u hyp.norm_u (hE N) ext)
        (li_cellVec_bound hB v hyp.norm_v (hE N) ext) _ _ _
    · exact li_dd_tendsto hyp hL ext n E hE i₀ P Q k
  · refine Filter.Eventually.of_forall fun N k => ?_
    refine li_series_bound le_rfl _ fun z => ?_
    exact li_dd_bound hB _ _
        (li_cellVec_bound hB u hyp.norm_u (hE N) ext)
        (li_cellVec_bound hB v hyp.norm_v (hE N) ext) _ _ _

theorem li_unnorm_diff {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B T : ℝ} (hB : 0 ≤ B) {m : ℕ} {u v : FermiLiquid.Point → h}
    (hyp : ContHyp B T m u v) (L : ℝ) {a b : ℕ} (X : FermiLiquid.External a)
    (Y : FermiLiquid.External b) :
    Differentiable ℂ (fun g => FermiLiquid.unnormalized T L 0 g X Y) := by
  intro g₀
  have hD : ∀ k : ℕ, ∀ z : Fin k → FermiLiquid.Point,
      ‖li_dd (fun x y => FermiLiquid.propagator T (x - y)) X Y z‖ ≤
        (2 * B) ^ (a + k) * (2 * B) ^ (b + k) := by
    intro k z
    simp only [← hyp.inner_eq]
    exact li_dd_bound hB u v hyp.norm_u hyp.norm_v X Y z
  have h1 : DifferentiableOn ℂ (fun g : ℂ => ∑' n : ℕ, (1 / (n ! : ℂ)) * (g ^ n *
      ∫ z in Set.univ.pi (fun _ : Fin n => FermiLiquid.box T L),
        li_dd (fun x y => FermiLiquid.propagator T (x - y)) X Y z)) (Metric.ball 0 (‖g₀‖ + 1)) := by
    refine Complex.differentiableOn_tsum_of_summable_norm
      (li_bd_summable B (volume (FermiLiquid.box T L)).toReal (‖g₀‖ + 1) a b) ?_
      Metric.isOpen_ball ?_
    · intro k
      exact (((differentiable_id.pow k).mul_const _).const_mul _).differentiableOn
    · intro k g hg
      exact li_series_bound (mem_ball_zero_iff.1 hg).le _ (hD k)
  have h2 := h1.differentiableAt (Metric.isOpen_ball.mem_nhds (x := g₀) (by simp))
  simpa only [← li_unnorm] using h2

/-! ### The infinite-volume limit -/

theorem li_tail {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B T : ℝ} {m : ℕ} {u v : FermiLiquid.Point → h} (hyp : ContHyp B T m u v)
    (ζ : FermiLiquid.Point) :
    Filter.Tendsto (fun L : ℝ => ∫ z in strip T \ FermiLiquid.box T L, wt T (z - ζ) ^ 2)
      Filter.atTop (nhds 0) := by
  have h1 := tendsto_setIntegral_of_antitone (μ := volume) (f := fun z => wt T (z - ζ) ^ 2)
    (s := fun L : ℝ => strip T \ FermiLiquid.box T L)
    (fun L => (li_strip_meas T).diff (li_box_meas T L))
    (fun L L' h => Set.sdiff_subset_sdiff_right (li_box_mono T h))
    ⟨0, (hyp.wt_int ζ).mono_set Set.sdiff_subset⟩
  have h2 : ⋂ L : ℝ, strip T \ FermiLiquid.box T L = ∅ := by
    ext z
    simp only [Set.mem_iInter, Set.mem_empty_iff_false, iff_false, not_forall]
    refine ⟨‖z.2‖, fun h => h.2 ⟨h.1.1, fun i => ?_⟩⟩
    exact PiLp.norm_apply_le z.2 i
  simpa only [h2, Measure.restrict_empty, integral_zero_measure] using h1

theorem li_tail_le {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B T : ℝ} {m : ℕ} {u v : FermiLiquid.Point → h} (hyp : ContHyp B T m u v)
    (ζ : FermiLiquid.Point) (L L' : ℝ) :
    ∫ z in FermiLiquid.box T L' \ FermiLiquid.box T L, wt T (z - ζ) ^ 2 ≤
      ∫ z in strip T \ FermiLiquid.box T L, wt T (z - ζ) ^ 2 := by
  refine setIntegral_mono_set ((hyp.wt_int ζ).mono_set Set.sdiff_subset) ?_ ?_
  · exact Filter.Eventually.of_forall fun z => sq_nonneg _
  · exact Filter.Eventually.of_forall (Set.sdiff_subset_sdiff_left (li_box_sub_strip T L'))

/-- The bounds for the finite model pass to the limit of vanishing cell size. -/
theorem li_limit_core {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h]
    [CompleteSpace h] {B T : ℝ} (hB : 0 ≤ B) (hT : 0 < T) {m : ℕ} {u v : FermiLiquid.Point → h}
    (hyp : ContHyp B T m u v) {K ρ : ℝ} {a b : ℕ}
    (hcore : ∀ (L' : ℝ) (n r : ℕ) (E : Fin n → Set FermiLiquid.Point), Cells T L' 1 E →
      ∀ (ext : Fin r → FermiLiquid.Point) (L : ℝ), L ≤ L' → ∀ g : ℂ, ‖g‖ ≤ ρ →
      Real.exp (-(K * (volume (FermiLiquid.box T L)).toReal)) ≤
        ‖Udet (cellC u v E ext) (cellS T L g r E) (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _)‖ ∧
      ∀ (P : Fin a → Fin r × Fin r) (Q : Fin b → Fin r × Fin r),
        ‖Udet (cellC u v E ext) (cellS T L g r E)
              (fun i => (Sum.inr (P i).1, Sum.inr (P i).2))
              (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)) /
            Udet (cellC u v E ext) (cellS T L g r E)
              (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _) -
          Udet (cellC u v E ext) (cellS T L' g r E)
              (fun i => (Sum.inr (P i).1, Sum.inr (P i).2))
              (fun i => (Sum.inr (Q i).1, Sum.inr (Q i).2)) /
            Udet (cellC u v E ext) (cellS T L' g r E)
              (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _)‖ ≤
        K * ∑ i, √(∫ z in FermiLiquid.box T L' \ FermiLiquid.box T L, wt T (z - ext i) ^ 2))
    {L L' : ℝ} (hL : 0 ≤ L) (hLL : L ≤ L') {g : ℂ} (hg : ‖g‖ ≤ ρ) :
    FermiLiquid.partition T L 0 g ≠ 0 ∧
    ∀ (r : ℕ) (ext : Fin r → FermiLiquid.Point) (P : Fin a → Fin r × Fin r)
      (Q : Fin b → Fin r × Fin r),
      ‖FermiLiquid.correlation T L 0 g (fun i => (ext (P i).1, ext (P i).2))
            (fun i => (ext (Q i).1, ext (Q i).2)) -
          FermiLiquid.correlation T L' 0 g (fun i => (ext (P i).1, ext (P i).2))
            (fun i => (ext (Q i).1, ext (Q i).2))‖ ≤
        K * ∑ i, √(∫ z in FermiLiquid.box T L' \ FermiLiquid.box T L, wt T (z - ext i) ^ 2) := by
  have hL' : 0 ≤ L' := hL.trans hLL
  have hex : ∀ N : ℕ, ∃ (n : ℕ) (E : Fin n → Set FermiLiquid.Point),
      Cells T L' (1 / ((N : ℝ) + 1)) E := fun N => li_cells_exist T L' (by positivity)
  choose n E hE using hex
  have hE1 : ∀ N, Cells T L' 1 (E N) := by
    intro N
    refine ⟨(hE N).meas, (hE N).disj, (hE N).union, (hE N).nonempty, fun i z hz z' hz' => ?_⟩
    refine ((hE N).small i z hz z' hz').trans ?_
    rw [div_le_one (by positivity)]
    have : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    linarith
  have hZ : ∀ L₁, L₁ ≤ L' → ∀ (r : ℕ) (ext : Fin r → FermiLiquid.Point),
      Filter.Tendsto (fun N => Udet (cellC u v (E N) ext) (cellS T L₁ g r (E N))
        (Fin.elim0 : Fin 0 → _) (Fin.elim0 : Fin 0 → _)) Filter.atTop
        (nhds (FermiLiquid.partition T L₁ 0 g)) := by
    intro L₁ hL₁ r ext
    have h1 := li_udet_tendsto hB hT hyp hL₁ hL' ext n E hE g
      (Fin.elim0 : Fin 0 → Fin r × Fin r) (Fin.elim0 : Fin 0 → Fin r × Fin r)
    have h2 : ∀ {α β : Type} (f : Fin 0 → α × β), f = Fin.elim0 :=
      fun f => Subsingleton.elim _ _
    simp only [h2 (fun i : Fin 0 => _)] at h1
    exact h1
  have hne : ∀ L₁, L₁ ≤ L' → FermiLiquid.partition T L₁ 0 g ≠ 0 := by
    intro L₁ hL₁ h0
    have h1 := (hZ L₁ hL₁ 0 Fin.elim0).norm
    have h2 := ge_of_tendsto' h1 fun N => (hcore L' (n N) 0 (E N) (hE1 N) Fin.elim0 L₁ hL₁ g hg).1
    rw [h0, norm_zero] at h2
    exact absurd h2 (not_le.2 (Real.exp_pos _))
  refine ⟨hne L hLL, fun r ext P Q => ?_⟩
  have h1 := (li_udet_tendsto hB hT hyp hLL hL' ext n E hE g P Q).div (hZ L hLL r ext) (hne L hLL)
  have h2 := (li_udet_tendsto hB hT hyp le_rfl hL' ext n E hE g P Q).div (hZ L' le_rfl r ext)
    (hne L' le_rfl)
  exact le_of_tendsto' (h1.sub h2).norm fun N =>
    (hcore L' (n N) r (E N) (hE1 N) ext L hLL g hg).2 P Q

theorem li_exists_ext {a b : ℕ} (X : FermiLiquid.External a) (Y : FermiLiquid.External b) :
    ∃ (r : ℕ) (ext : Fin r → FermiLiquid.Point) (P : Fin a → Fin r × Fin r)
      (Q : Fin b → Fin r × Fin r), X = (fun i => (ext (P i).1, ext (P i).2)) ∧
        Y = (fun i => (ext (Q i).1, ext (Q i).2)) := by
  let e := Fintype.equivFin ((Fin a ⊕ Fin a) ⊕ (Fin b ⊕ Fin b))
  refine ⟨_, fun j => Sum.elim (Sum.elim (fun i => (X i).1) (fun i => (X i).2))
    (Sum.elim (fun i => (Y i).1) (fun i => (Y i).2)) (e.symm j),
    fun i => (e (Sum.inl (Sum.inl i)), e (Sum.inl (Sum.inr i))),
    fun i => (e (Sum.inr (Sum.inl i)), e (Sum.inr (Sum.inr i))), ?_, ?_⟩
  · funext i; simp
  · funext i; simp

/-- A family of holomorphic functions which is uniformly Cauchy has a holomorphic limit. -/
theorem li_abstract {F : ℝ → ℂ → ℂ} {ρ : ℝ} {η : ℝ → ℝ} (hη : Filter.Tendsto η Filter.atTop (nhds 0))
    (hF : ∀ L L', 0 ≤ L → L ≤ L' → ∀ g ∈ Metric.ball (0 : ℂ) ρ, ‖F L g - F L' g‖ ≤ η L)
    (hd : ∀ L, 0 ≤ L → DifferentiableOn ℂ (F L) (Metric.ball 0 ρ)) :
    ∃ S : ℂ → ℂ, AnalyticOnNhd ℂ S (Metric.ball 0 ρ) ∧
      TendstoLocallyUniformlyOn F S Filter.atTop (Metric.ball 0 ρ) := by
  have h1 : UniformCauchySeqOn F Filter.atTop (Metric.ball 0 ρ) := by
    rw [Metric.uniformCauchySeqOn_iff]
    intro ε hε
    obtain ⟨L₀, hL₀⟩ := Filter.eventually_atTop.1 (hη.eventually (gt_mem_nhds (half_pos hε)))
    refine ⟨max L₀ 0, fun L hL L' hL' g hg => ?_⟩
    have a1 := hF (max L₀ 0) L (le_max_right _ _) hL g hg
    have a2 := hF (max L₀ 0) L' (le_max_right _ _) hL' g hg
    have a3 := hL₀ (max L₀ 0) (le_max_left _ _)
    calc dist (F L g) (F L' g) ≤ dist (F (max L₀ 0) g) (F L g) + dist (F (max L₀ 0) g) (F L' g) :=
          dist_triangle_left _ _ _
      _ < ε := by
        rw [dist_eq_norm, dist_eq_norm]
        linarith
  have h2 : ∀ g ∈ Metric.ball (0 : ℂ) ρ, ∃ s, Filter.Tendsto (fun L => F L g) Filter.atTop
      (nhds s) := fun g hg => cauchySeq_tendsto_of_complete (h1.cauchySeq hg)
  choose! S hS using h2
  have h3 := (h1.tendstoUniformlyOn_of_tendsto hS).tendstoLocallyUniformlyOn
  refine ⟨S, ?_, h3⟩
  refine DifferentiableOn.analyticOnNhd (h3.differentiableOn ?_ Metric.isOpen_ball)
    Metric.isOpen_ball
  filter_upwards [Filter.eventually_ge_atTop 0] with L hL using hd L hL

/-- Part D, from the finite model to the infinite-volume limit. -/
theorem domain_of_contHyp (B : ℝ) (hB : 1 ≤ B) (m : ℕ) :
    ∃ ϑ T₀ : ℝ, 0 < ϑ ∧ 0 < T₀ ∧ T₀ ≤ 1 ∧ ∀ T ∈ Set.Ioc 0 T₀,
    ∀ {h : Type} [NormedAddCommGroup h] [InnerProductSpace ℂ h] [CompleteSpace h]
      (u v : FermiLiquid.Point → h), ContHyp B T m u v →
      FermiLiquid.HasAnalyticLimit T (ϑ * T) (fun _ => 0) := by
  obtain ⟨ϑ, T₀, hϑ, hT₀, hT₁, hcore⟩ := cell_core B hB m
  refine ⟨ϑ, T₀, hϑ, hT₀, hT₁, fun T hT h _ _ _ u v hyp => ?_⟩
  have hB0 : 0 ≤ B := zero_le_one.trans hB
  constructor
  · intro s hs _
    obtain ⟨K, _, hK⟩ := hcore T hT 0 0
    filter_upwards [Filter.eventually_ge_atTop 0] with L hL g hg
    exact (li_limit_core hB0 hT.1 hyp (hK u v hyp) hL le_rfl (mem_ball_zero_iff.1 (hs hg)).le).1
  · intro a b X Y
    obtain ⟨K, hK0, hK⟩ := hcore T hT a b
    obtain ⟨r, ext, P, Q, hX, hY⟩ := li_exists_ext X Y
    refine li_abstract (η := fun L => K * ∑ i, √(∫ z in strip T \ FermiLiquid.box T L,
      wt T (z - ext i) ^ 2)) ?_ ?_ ?_
    · have h1 : ∀ i ∈ Finset.univ, Filter.Tendsto (fun L : ℝ =>
          √(∫ z in strip T \ FermiLiquid.box T L, wt T (z - ext i) ^ 2)) Filter.atTop (nhds 0) := by
        intro i _
        have h2 := (Real.continuous_sqrt.tendsto 0).comp (li_tail hyp (ext i))
        rwa [Real.sqrt_zero] at h2
      have h3 := (tendsto_finsetSum Finset.univ h1).const_mul K
      simpa using h3
    · intro L L' hL hLL g hg
      have h1 := (li_limit_core hB0 hT.1 hyp (hK u v hyp) hL hLL
        (mem_ball_zero_iff.1 hg).le).2 r ext P Q
      rw [← hX, ← hY] at h1
      refine h1.trans (mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun i _ => ?_) hK0)
      exact Real.sqrt_le_sqrt (li_tail_le hyp (ext i) L L')
    · intro L hL g hg
      have hne := (li_limit_core hB0 hT.1 hyp (hK u v hyp) hL le_rfl
        (mem_ball_zero_iff.1 hg).le).1
      exact ((li_unnorm_diff hB0 hyp L X Y g).div (li_unnorm_diff hB0 hyp L _ _ g)
        hne).differentiableWithinAt

end

end FLP

/-! ### The milestone -/

/-- Without a counterterm the theory is analytic for `‖g‖ < c T`. -/
theorem fl_domain_linear : FermiLiquid.UnrenormalizedDomain 1 := by
  obtain ⟨B, m, hB, hC⟩ := FLP.cont_hyp
  obtain ⟨θ, T₀, hθ, hT₀, hT₁, hD⟩ := FLP.domain_of_contHyp B hB m
  refine ⟨T₀, θ, hT₀, hθ, fun T hT => ?_⟩
  obtain ⟨h, i1, i2, i3, u, v, huv⟩ := hC T ⟨hT.1, hT.2.trans hT₁⟩
  rw [Real.rpow_one]
  exact hD T hT u v huv
