import CutTail
open MeasureTheory Finset
open scoped FourierTransform Real RealInnerProductSpace
noncomputable section
namespace SpinCut
set_option maxHeartbeats 1200000
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [BorelSpace E] [SecondCountableTopology E]
    {γ : Measure E} [SigmaFinite γ] {D : E → ℂ} {M : ℝ}

variable {ι : Type*} {u : ι → E} {s t : Finset ι} {K T B : ℝ}
def kept (D : E → ℂ) (s : Finset ι) (u : ι → E) (K T : ℝ) (x : E) :=
  D x * (gate s u K T x : ℂ)

lemma gate_hat (h : strip γ D M) (hM : 0 ≤ M) (hB : 0 ≤ B) (hf : frame s u B)
    (K T : ℝ) (b : E) :
    hat γ (kept D s u K T) b =
      ∑ t ∈ s.powerset, (-1:ℂ)^t.card * hat γ (clipped D u K T t) b := by
  classical
  let f (t : Finset ι) (x : E) :=
      (-1:ℂ)^t.card * (clipped D u K T t x * cis ⟪b,x⟫)
  have hI (t : Finset ι) (ht : t ∈ s.powerset) : Integrable (f t) γ :=
    (int_phase (clipped_hat h hM hB hf (mem_powerset.mp ht) K T).1 b).const_mul _
  have he (x : E) :
      kept D s u K T x * cis ⟪b,x⟫ = ∑ t ∈ s.powerset, f t x := by
    simp only [kept,gate,Complex.ofReal_prod,Complex.ofReal_sub,Complex.ofReal_one]
    rw [prod_sub (fun _ => (1:ℂ)) (fun i => (tail K T ⟪u i,x⟫:ℂ))]
    rw [Finset.mul_sum,Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro t ht
    simp only [f,clipped,Finset.prod_const_one,mul_one]
    ring
  unfold hat
  simp_rw [he]
  rw [integral_finsetSum _ hI]
  simp only [f,integral_const_mul]

lemma powerset_err (s : Finset ι) [DecidableEq ι] (q : ℝ) :
    ∑ t ∈ s.powerset.erase ∅, q^t.card = (1+q)^s.card - 1 := by
  have he := s.prod_one_add (f:=fun _ => q)
  simp only [prod_const] at he
  rw [← sum_erase_add _ _ (s.empty_mem_powerset)] at he
  simpa using eq_sub_of_add_eq he.symm


theorem gate_error (h : strip γ D M) (hM : 0 ≤ M) (hB : 0 ≤ B) (hf : frame s u B)
    (K T : ℝ) (b : E) :
    ‖hat γ (kept D s u K T) b - hat γ D b‖ ≤
      M*((1+Real.exp (B*T^2-T*K))^s.card-1) := by
  classical
  let q := Real.exp (B*T^2-T*K)
  rw [gate_hat h hM hB hf,← sum_erase_add _ _ (s.empty_mem_powerset)]
  have he : clipped D u K T ∅ = D := by funext x; simp [clipped]
  simp only [card_empty,pow_zero,one_mul,he,add_sub_cancel_right]
  rw [← powerset_err,Finset.mul_sum]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro t ht
  rw [norm_mul,norm_pow,norm_neg,norm_one,one_pow,one_mul]
  exact (clipped_hat h hM hB hf (mem_powerset.mp (mem_of_mem_erase ht)) K T).2 b

lemma gate_major (hD : Integrable D γ) (s : Finset ι) (u : ι → E) (K T : ℝ) (b : E) :
    ‖hat γ (kept D s u K T) b‖ ≤ ∫ x, ‖D x‖ * gate s u K T x ∂γ := by
  apply norm_integral_le_of_norm_le
  · refine hD.norm.mul_bdd (c:=1) (gate_cont _ _ _ _).aestronglyMeasurable ?_
    filter_upwards with x
    rw [Real.norm_eq_abs,abs_of_nonneg (gate_bounds _ _ _ _ x).1]
    exact (gate_bounds _ _ _ _ x).2
  · filter_upwards with x
    exact le_of_eq (by rw [kept,norm_mul,norm_cis,mul_one,norm_mul,Complex.norm_real,
        Real.norm_eq_abs,abs_of_nonneg (gate_bounds _ _ _ _ x).1])

/-- Simultaneous scalar truncation (V8), in a quantitative finite formulation.
    The norm M of the real Fourier transform controls the imaginary shifts. -/
theorem simultaneous (h : strip γ D M)
    (hM : IsLUB (Set.range (fun b => ‖hat γ D b‖)) M) (hB : 0 ≤ B)
    (hf : frame s u B) (hsmall : (1+Real.exp (B*T^2-T*K))^s.card - 1 ≤ 1/2) :
    ‖∫ x, D x ∂γ‖ ≤ M ∧ M ≤ 2 * ∫ x, ‖D x‖ * gate s u K T x ∂γ := by
  have hz : ‖hat γ D 0‖ ≤ M := hM.1 (Set.mem_range_self _)
  have hn := (norm_nonneg _).trans hz
  have he : tilt D 0 = D := by funext x; simp [tilt]
  have hD : Integrable D γ := by simpa only [he] using (h 0).1
  refine ⟨by simpa [hat,cis] using hz,?_⟩
  have ht : M ≤ M*(1/2) + ∫ x, ‖D x‖ * gate s u K T x ∂γ := by
    apply hM.2
    rintro _ ⟨b,rfl⟩
    have he := (gate_error h hn hB hf K T b).trans (mul_le_mul_of_nonneg_left hsmall hn)
    have hj := gate_major hD s u K T b
    rw [norm_sub_rev] at he
    exact (norm_le_norm_sub_add (hat γ D b) (hat γ (kept D s u K T) b)).trans (add_le_add he hj)
  linarith

end SpinCut
end
#print axioms SpinCut.gate_error
#print axioms SpinCut.simultaneous
