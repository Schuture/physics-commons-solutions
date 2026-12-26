import DampTransform
open MeasureTheory Finset
open scoped FourierTransform Real RealInnerProductSpace
noncomputable section
namespace SpinCut
set_option maxHeartbeats 1200000
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [BorelSpace E] [SecondCountableTopology E]
    {γ : Measure E} [SigmaFinite γ] {D : E → ℂ} {M : ℝ}

/- Each selected subfamily of one-sided tails admits a Fourier bound.
   Use the doubled family to constrain absolute values. -/
variable {ι : Type*} {u : ι → E} {s t : Finset ι} {K T B : ℝ}

def frame (s : Finset ι) (u : ι → E) (B : ℝ) : Prop :=
  ∀ x, (∑ i ∈ s, ⟪u i,x⟫^2) ≤ B * ‖x‖^2

theorem frame_sum (hB : 0 ≤ B) (hf : frame s u B) (ht : t ⊆ s) :
    ‖∑ i ∈ t, u i‖ ^ 2 ≤ (t.card : ℝ)*B := by
  let x := ∑ i ∈ t, u i
  have hx : (∑ i ∈ t, ⟪u i,x⟫) = ‖x‖^2 := by rw [← sum_inner]; exact real_inner_self_eq_norm_sq _
  have h1 := Finset.sum_mul_sq_le_sq_mul_sq t (fun _ => (1:ℝ)) (fun i => ⟪u i,x⟫)
  simp only [one_mul,one_pow,sum_const,nsmul_eq_mul,mul_one,hx] at h1
  have h2 : (∑ i ∈ t, ⟪u i,x⟫^2) ≤ B * ‖x‖^2 :=
    (Finset.sum_le_sum_of_subset_of_nonneg ht (fun _ _ _ => sq_nonneg _)).trans (hf x)
  have h3 := h1.trans (mul_le_mul_of_nonneg_left h2 (Nat.cast_nonneg _))
  by_cases he : x=0
  · change ‖x‖^2 ≤ _
    rw [he,norm_zero,zero_pow (by decide : 2≠0)]
    exact mul_nonneg (Nat.cast_nonneg _) hB
  · apply le_of_mul_le_mul_right _ (sq_pos_of_ne_zero (norm_ne_zero_iff.mpr he))
    rw [← sq,mul_assoc]
    exact h3

def tilt (D : E → ℂ) (h x : E) := D x * (Real.exp ⟪h,x⟫ : ℂ)
def strip (γ : Measure E) (D : E → ℂ) (M : ℝ) : Prop :=
  ∀ h : E, Integrable (tilt D h) γ ∧ ∀ b, ‖hat γ (tilt D h) b‖ ≤ M * Real.exp (‖h‖^2)

def tail (K T y : ℝ) := Real.exp (T*y - T*K - |T*y - T*K|)
def gate (s : Finset ι) (u : ι → E) (K T : ℝ) (x : E) :=
  ∏ i ∈ s, (1-tail K T ⟪u i,x⟫)

theorem tail_min (hT : 0 ≤ T) (K y : ℝ) :
    tail K T y = min 1 (Real.exp (2*T*(y-K))) := by
  rw [tail]
  rcases le_total K y with h|h
  · have hh : 0 ≤ T*y-T*K := sub_nonneg.mpr (mul_le_mul_of_nonneg_left h hT)
    rw [abs_of_nonneg hh,sub_self,Real.exp_zero,min_eq_left]
    exact Real.one_le_exp_iff.mpr (by nlinarith)
  · have hh : T*y-T*K ≤ 0 := sub_nonpos.mpr (mul_le_mul_of_nonneg_left h hT)
    rw [abs_of_nonpos hh,min_eq_right]
    · congr 1; ring
    · exact Real.exp_le_one_iff.mpr (by nlinarith)


lemma tail_factor (K T y : ℝ) :
    (tail K T y:ℂ) =
      (Real.exp (-(T*K)) : ℂ) * (Real.exp (T*y) : ℂ) * damp (T*y-T*K) := by
  unfold tail damp
  rw [← Complex.ofReal_mul,← Complex.ofReal_mul,← Real.exp_add,← Real.exp_add]
  congr 2
  ring

def clipped (D : E → ℂ) (u : ι → E) (K T : ℝ) (t : Finset ι) (x : E) :=
  D x * ∏ i ∈ t, (tail K T ⟪u i,x⟫:ℂ)

theorem clipped_eq (D : E → ℂ) (u : ι → E) (K T : ℝ) (t : Finset ι) :
    clipped D u K T t = fun x =>
      (Real.exp (t.card * -(T*K)) : ℂ) *
       (tilt D (T • ∑ i ∈ t, u i) x * ∏ i ∈ t, damp (⟪T • u i,x⟫-T*K)) := by
  funext x
  simp only [clipped,tail_factor,prod_mul_distrib,prod_const,tilt,
      real_inner_smul_left,sum_inner,Finset.mul_sum]
  rw [Real.exp_nat_mul,Real.exp_sum,Complex.ofReal_pow,Complex.ofReal_prod]
  ring

theorem clipped_hat (h : strip γ D M) (hM : 0 ≤ M) (hB : 0 ≤ B)
    (hf : frame s u B) (ht : t ⊆ s) (K T : ℝ) :
    Integrable (clipped D u K T t) γ ∧
      ∀ b, ‖hat γ (clipped D u K T t) b‖ ≤ M * Real.exp (B*T^2-T*K)^t.card := by
  let v := ∑ i ∈ t, u i
  have hI := damp_family (h (T • v)).1 (h (T • v)).2 (fun i => T • u i) (T*K) t
  rw [clipped_eq]
  refine ⟨hI.1.const_mul _,fun b => ?_⟩
  unfold hat
  simp only [mul_assoc]
  rw [integral_const_mul,norm_mul,Complex.norm_real,
      Real.norm_eq_abs,abs_of_pos (Real.exp_pos _)]
  have hne := hI.2 b
  unfold hat at hne
  simp only [mul_assoc] at hne
  apply (mul_le_mul_of_nonneg_left hne (Real.exp_pos _).le).trans
  rw [mul_left_comm _ M,← Real.exp_add,← Real.exp_nat_mul]
  apply mul_le_mul_of_nonneg_left _ hM
  rw [Real.exp_le_exp,norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
  have h2 : ‖v‖^2 ≤ (t.card:ℝ)*B := frame_sum hB hf ht
  nlinarith [mul_le_mul_of_nonneg_left h2 (sq_nonneg T)]


lemma gate_bounds (s : Finset ι) (u : ι → E) (K T : ℝ) (x : E) :
    0 ≤ gate s u K T x ∧ gate s u K T x ≤ 1 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [gate]
  | @insert i s hi ih =>
    have h0 : 0 ≤ tail K T ⟪u i,x⟫ := (Real.exp_pos _).le
    have h1 : tail K T ⟪u i,x⟫ ≤ 1 :=
      Real.exp_le_one_iff.mpr (sub_nonpos.mpr (le_abs_self _))
    unfold gate at *
    rw [prod_insert hi]
    exact ⟨mul_nonneg (sub_nonneg.mpr h1) ih.1,
      mul_le_one₀ (sub_le_self _ h0) ih.1 ih.2⟩

lemma gate_zero (hT : 0 ≤ T) {x : E} {i : ι} (hi : i ∈ s) (hx : K ≤ ⟪u i,x⟫) :
    gate s u K T x = 0 := by
  classical
  apply Finset.prod_eq_zero hi
  rw [tail_min hT,min_eq_left,sub_self]
  exact Real.one_le_exp_iff.mpr (mul_nonneg (by positivity) (sub_nonneg.mpr hx))

lemma gate_pos (hT : 0 < T) {x : E} (hx : ∀ i ∈ s, ⟪u i,x⟫ < K) :
    0 < gate s u K T x := by
  apply Finset.prod_pos
  intro i hi
  rw [sub_pos,tail_min hT.le]
  apply (min_le_right _ _).trans_lt
  exact Real.exp_lt_one_iff.mpr (mul_neg_of_pos_of_neg (by positivity) (sub_neg.mpr (hx i hi)))

lemma gate_cont (s : Finset ι) (u : ι → E) (K T : ℝ) :
    Continuous (gate s u K T) := by
  unfold gate tail
  fun_prop

end SpinCut
end
#print axioms SpinCut.frame_sum
#print axioms SpinCut.clipped_hat
#print axioms SpinCut.gate_zero
#print axioms SpinCut.gate_pos
