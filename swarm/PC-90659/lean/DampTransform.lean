import LaplaceKernel
open MeasureTheory Finset
open scoped FourierTransform Real RealInnerProductSpace
noncomputable section
namespace SpinCut
set_option maxHeartbeats 220000
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [BorelSpace E] [SecondCountableTopology E]
    {γ : Measure E} [SigmaFinite γ] {D : E → ℂ} {M : ℝ}

/- Multiplying a signed density by exp(-|<u,x>-a|) can only decrease
   the supremum of its Fourier transform. -/

def hat (γ : Measure E) (D : E → ℂ) (b : E) : ℂ :=
  ∫ x, D x * cis ⟪b,x⟫ ∂γ

lemma cis_cont : Continuous cis := by unfold cis; fun_prop
lemma damp_cont : Continuous damp := by unfold damp; fun_prop

lemma int_phase (hD : Integrable D γ) (b : E) :
    Integrable (fun x => D x * cis ⟪b,x⟫) γ := by
  refine hD.mul_bdd (c:=1) (Continuous.aestronglyMeasurable ?_) ?_
  · unfold cis; fun_prop
  · exact Filter.Eventually.of_forall fun x => le_of_eq (norm_cis _)

lemma int_damp (hD : Integrable D γ) (u : E) (a : ℝ) :
    Integrable (fun x => D x * damp (⟪u,x⟫-a)) γ := by
  refine hD.mul_bdd (c:=1) (Continuous.aestronglyMeasurable ?_) ?_
  · unfold damp; fun_prop
  · exact Filter.Eventually.of_forall fun x => damp_norm _

lemma phase_shift (x b u : E) (a y : ℝ) :
    cis ⟪b,x⟫ * cis (2*π*y*(⟪u,x⟫-a)) =
      cis ⟪b+(2*π*y) • u,x⟫ * cis (-(2*π*y*a)) := by
  rw [← cis_add,← cis_add,inner_add_left,real_inner_smul_left]
  congr 1
  ring

lemma int_prod_cis {f : E → ℂ} {g : ℝ → ℂ} (hf : Integrable f γ) (hg : Integrable g)
    (l : E × ℝ → ℝ) (hl : Continuous l) :
    Integrable (fun z => f z.1 * g z.2 * cis (l z)) (γ.prod volume) := by
  have hc : Continuous (fun z => cis (l z)) := cis_cont.comp hl
  have hr := (hf.mul_prod hg).mul_bdd hc.aestronglyMeasurable (c:=1)
    (Filter.Eventually.of_forall fun z => le_of_eq (norm_cis (l z)))
  exact hr

theorem damp_one (hD : Integrable D γ) (h : ∀ b, ‖hat γ D b‖ ≤ M)
    (u : E) (a : ℝ) (b : E) :
    ‖hat γ (fun x => D x * damp (⟪u,x⟫-a)) b‖ ≤ M := by
  let F (x : E) (y : ℝ) := (D x * cis ⟪b,x⟫) * (ink y:ℂ) * cis (2*π*y*(⟪u,x⟫-a))
  have hI : Integrable (Function.uncurry F) (γ.prod volume) := by
    exact int_prod_cis (int_phase hD b) (ink_int.ofReal (𝕜:=ℂ))
      (fun z => 2*π*z.2*(⟪u,z.1⟫-a)) (by fun_prop)
  have hL (x : E) : ∫ y, F x y = D x * damp (⟪u,x⟫-a) * cis ⟪b,x⟫ := by
    rw [← cauchy_average]
    conv_rhs => rw [mul_right_comm,← integral_const_mul]
    apply integral_congr_ae
    exact Filter.Eventually.of_forall fun y => by dsimp [F]; ring
  have hR (y : ℝ) : (∫ x, F x y ∂γ) =
      hat γ D (b+(2*π*y) • u) * cis (-(2*π*y*a)) * (ink y:ℂ) := by
    unfold hat
    conv_rhs => rw [← integral_mul_const,← integral_mul_const]
    apply integral_congr_ae
    filter_upwards with x
    dsimp [F]
    rw [mul_right_comm _ (ink y:ℂ),mul_assoc (D x) (cis ⟪b,x⟫),phase_shift]
    ring
  calc
    _ = ‖∫ x, ∫ y, F x y ∂volume ∂γ‖ := by simp_rw [hL]; rfl
    _ = ‖∫ y, ∫ x, F x y ∂γ‖ := by rw [integral_integral_swap (f:=F) hI]
    _ ≤ ∫ y, M*ink y := by
      apply norm_integral_le_of_norm_le (ink_int.const_mul M)
      filter_upwards with y
      rw [hR,norm_mul,norm_mul,norm_cis,mul_one,Complex.norm_real,
          Real.norm_eq_abs,abs_of_pos (ink_pos _)]
      exact mul_le_mul_of_nonneg_right (h _) (ink_pos _).le
    _ = M := by rw [integral_const_mul,ink_mass,mul_one]

variable {ι : Type*}
theorem damp_family (hD : Integrable D γ) (h : ∀ b, ‖hat γ D b‖ ≤ M)
    (u : ι → E) (a : ℝ) (s : Finset ι) :
    Integrable (fun x => D x * ∏ i ∈ s, damp (⟪u i,x⟫-a)) γ ∧
    ∀ b, ‖hat γ (fun x => D x * ∏ i ∈ s, damp (⟪u i,x⟫-a)) b‖ ≤ M := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using And.intro hD h
  | @insert i s hi ih =>
    have hfun : (fun x => D x * ∏ j ∈ insert i s, damp (⟪u j,x⟫-a)) =
        (fun x => (D x * ∏ j ∈ s, damp (⟪u j,x⟫-a)) * damp (⟪u i,x⟫-a)) := by
      funext x
      rw [prod_insert hi,mul_comm (damp _),mul_assoc]
    rw [hfun]
    exact ⟨int_damp ih.1 _ _,damp_one ih.1 ih.2 _ _⟩

end SpinCut
end
#print axioms SpinCut.damp_family
