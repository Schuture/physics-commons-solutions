import MixedTrace
import FourierCut
import Mathlib.Analysis.Normed.Lp.MeasurableSpace
open Matrix MeasureTheory Finset Pressure
open scoped Matrix ComplexConjugate Real RealInnerProductSpace
namespace SpinCut
noncomputable section
set_option maxHeartbeats 700000
variable {n m : ℕ} {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [BorelSpace E] [SecondCountableTopology E]
    {μ : Measure E} [IsProbabilityMeasure μ] {T : E → Mat n}

abbrev Field (E : Type*) (m : ℕ) := PiLp 2 (fun _ : Fin m => E)
def stack (μ : Measure E) (m : ℕ) : Measure (Field E m) :=
  Measure.map (WithLp.toLp 2) (Measure.pi fun _ : Fin m => μ)
def density (T : E → Mat n) (m : ℕ) (x : Field E m) :=
  (sequenceMat (fun i => T (x i))).trace
def weighted (T : E → Mat n) (h b x : E) : Mat n :=
  ((Real.exp ⟪h,x⟫ : ℂ) * cis ⟪b,x⟫) • T x
def transfer (μ : Measure E) (T : E → Mat n) (h b : E) :=
  meanMat μ (weighted T h b)

def finiteSteps (μ : Measure E) (T : E → Mat n) :=
  ∀ h b i j, Integrable (fun x => weighted T h b x i j) μ
def finiteTilt (μ : Measure E) (T : E → Mat n) (m : ℕ) :=
  ∀ h, Integrable (tilt (density T m) h) (stack μ m)

lemma toLp_meas (m : ℕ) :
    Measurable (WithLp.toLp 2 : (Fin m → E) → Field E m) :=
  (PiLp.continuous_toLp 2 (fun _ : Fin m => E)).measurable

instance stack_prob (μ : Measure E) [IsProbabilityMeasure μ] (m : ℕ) :
    IsProbabilityMeasure (stack μ m) :=
  (Measure.isProbabilityMeasure_map_iff (toLp_meas m).aemeasurable).mpr inferInstance

lemma weight_product (h b : Field E m) (x : Fin m → E) :
   tilt (density T m) h (WithLp.toLp 2 x) * cis ⟪b,WithLp.toLp 2 x⟫ =
      (sequenceMat (fun i => weighted T (h i) (b i) (x i))).trace := by
  simp only [weighted]
  rw [sc_sequence,trace_smul,smul_eq_mul]
  unfold tilt density cis
  simp only [PiLp.inner_apply,PiLp.toLp_apply,Real.exp_sum,Complex.ofReal_sum,
      Complex.ofReal_prod,Finset.sum_mul,Complex.exp_sum,prod_mul_distrib]
  ring

theorem transform_eq (hI : finiteSteps μ T) (hT : finiteTilt μ T m)
    (h b : Field E m) :
    hat (stack μ m) (tilt (density T m) h) b =
    (sequenceMat (fun i => transfer μ T (h i) (b i))).trace := by
  have hmeas := (int_phase (hT h) b).aestronglyMeasurable
  unfold hat stack
  rw [integral_map (toLp_meas m).aemeasurable hmeas]
  simp_rw [weight_product]
  exact avg_trace μ (fun i => weighted T (h i) (b i)) (fun _ => hI _ _)

theorem common_transform (hI : finiteSteps μ T) (hT : finiteTilt μ T m) (b : E) :
    hat (stack μ m) (density T m) (WithLp.toLp 2 (fun _ => b)) =
      ((transfer μ T 0 b)^m).trace := by
  have h0 := transform_eq hI hT 0 (WithLp.toLp 2 (fun _ => b))
  have he : tilt (density T m) 0 = density T m := by funext x; simp [tilt]
  simpa only [he,PiLp.zero_apply,PiLp.toLp_apply,uniform_sequence] using h0



theorem finite_all (hI : finiteSteps μ T) (m : ℕ) : finiteTilt μ T m := by
  intro h
  apply (integrable_map_equiv (MeasurableEquiv.toLp 2 (Fin m → E)) _).mpr
  have hw (x : Fin m → E) :
      (tilt (density T m) h ∘ MeasurableEquiv.toLp 2 (Fin m → E)) x =
      (sequenceMat (fun i => weighted T (h i) 0 (x i))).trace := by
    have := weight_product (T:=T) h 0 x
    simp only [inner_zero_left,cis,Complex.ofReal_zero,zero_mul,Complex.exp_zero,mul_one,
      PiLp.zero_apply] at this
    exact this
  simp only [show (tilt (density T m) h ∘ MeasurableEquiv.toLp 2 (Fin m → E)) =
    (fun x => (sequenceMat (fun i => weighted T (h i) 0 (x i))).trace) from funext hw,
    Matrix.trace,diag_apply]
  exact integrable_finsetSum _ (fun j _ =>
    integrable_path μ (fun i => weighted T (h i) 0) (fun _ => hI _ _) j j)

/-- Each complex tilt of one slice, after scalar normalization,
    is sandwiched by a square root of a real Fourier transfer. -/
def stepSandwich (μ : Measure E) (T : E → Mat n) : Prop :=
  ∀ h b : E, ∃ r : E, ∃ D C : Mat n,
    Dᴴ=D ∧ D*D=transfer μ T 0 r ∧ contraction C ∧
    normalizeStep (transfer μ T h b,‖h‖^2)=D*C*D

theorem transform_strip (hI : finiteSteps μ T) (hs : stepSandwich μ T)
    (hm : Even m) (hp : 0<m) {M : ℝ}
    (hM : ∀ b, ‖hat (stack μ m) (density T m) b‖ ≤ M) :
    strip (stack μ m) (density T m) M := by
  have hT := finite_all hI m
  intro h
  refine ⟨hT h,fun b => ?_⟩
  rw [transform_eq hI hT,mul_comm M,PiLp.norm_sq_eq_of_L2]
  apply mixed_trace _ _ hm hp
  intro i
  obtain ⟨r,D,C,hD,he,hc,hx⟩ := hs (h i) (b i)
  refine ⟨D,C,hD,hx,hc,?_⟩
  rw [he,← common_transform hI hT]
  exact hM _

lemma hat_lub {γ : Measure E} {D : E → ℂ} (hD : Integrable D γ) :
    ∃ M, IsLUB (Set.range (fun b => ‖hat γ D b‖)) M := by
  have hb : BddAbove (Set.range (fun b => ‖hat γ D b‖)) := by
    refine ⟨∫ x, ‖D x‖ ∂γ,?_⟩
    rintro _ ⟨b,rfl⟩
    apply norm_integral_le_of_norm_le hD.norm
    filter_upwards with x
    rw [norm_mul,norm_cis,mul_one]
  exact ⟨_,isLUB_csSup (Set.range_nonempty _) hb⟩

theorem spin_cut {ι : Type*} {s : Finset ι} {u : ι → Field E m} {K L B : ℝ}
    (hI : finiteSteps μ T) (hs : stepSandwich μ T) (hm : Even m) (hp : 0<m)
    (hB : 0 ≤ B) (hf : frame s u B)
    (hsmall : (1+Real.exp (B*L^2-L*K))^s.card-1 ≤ 1/2) :
    ‖∫ x, density T m x ∂stack μ m‖ ≤
      2 * ∫ x, ‖density T m x‖ * gate s u K L x ∂stack μ m := by
  have he : tilt (density T m) 0 = density T m := by funext x; simp [tilt]
  have hD := finite_all hI m 0
  rw [he] at hD
  obtain ⟨M,hM⟩ := hat_lub hD
  have hv := transform_strip hI hs hm hp (M:=M) (fun _ => hM.1 (Set.mem_range_self _))
  have hh := simultaneous hv hM hB hf hsmall
  exact hh.1.trans hh.2

end
end SpinCut
#print axioms SpinCut.transform_strip
#print axioms SpinCut.spin_cut
