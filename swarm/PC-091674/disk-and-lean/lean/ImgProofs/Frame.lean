import ImgDefs.Labels

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {U X : Type} [MeasurableSpace U] {m : ℕ} {μ : Measure U}
  [IsProbabilityMeasure μ] [Fintype X]

theorem annihilator {J : Type} [Fintype J] (T : X → J → ℝ) (h : Fintype.card X < Fintype.card J) :
    ∃ c : J → ℝ, c ≠ 0 ∧ ∀ x, ∑ j, c j * T x j = 0 := by
  let L : (J → ℝ) →ₗ[ℝ] (X → ℝ) :=
    { toFun := fun c x => ∑ j, c j * T x j
      map_add' := by intros; ext; simp [add_mul, Finset.sum_add_distrib]
      map_smul' := by intros; ext; simp [Finset.mul_sum, mul_assoc] }
  have hdim : Module.finrank ℝ (X → ℝ) < Module.finrank ℝ (J → ℝ) := by
    simpa only [Module.finrank_pi]
  obtain ⟨c,hc,hne⟩ := Submodule.exists_mem_ne_zero_of_ne_bot
    (LinearMap.ker_ne_bot_of_finrank_lt (f := L) hdim)
  exact ⟨c,hne, fun x => congrFun (LinearMap.mem_ker.mp hc) x⟩

theorem frame_L2 (A : Frame μ m) (i : Option (Fin m)) : MemLp (A.a i) 2 μ := by
  obtain ⟨B,hB⟩ := A.bound i
  exact memLp_of_bounded (a := -B) (b := B) (ae_of_all μ (fun u => abs_le.mp (hB u)))
    (A.meas i).aestronglyMeasurable _

theorem expand_L2 (A : Frame μ m) (c : Option (Fin m) → ℝ) : MemLp (A.expand c) 2 μ :=
  memLp_finsetSum _ (f := fun j u => c j * A.a j u) (fun j _ => (frame_L2 A j).const_mul _)

theorem expand_integral (A : Frame μ m) (c : Option (Fin m) → ℝ) {g : U → ℝ}
    (hg : MemLp g 2 μ) :
    ∫ u, A.expand c u * g u ∂μ = ∑ i, c i * ∫ u, A.a i u * g u ∂μ := by
  simp only [Frame.expand, Finset.sum_mul, mul_assoc]
  rw [integral_finsetSum]
  · simp only [integral_const_mul]
  · intro i _
    exact ((frame_L2 A i).integrable_mul hg).const_mul (c i)

theorem frame_coord (A : Frame μ m) (c : Option (Fin m) → ℝ) (j : Option (Fin m)) :
    ∫ u, A.expand c u * A.a j u ∂μ = c j := by
  rw [expand_integral A c (frame_L2 A j)]
  simp [A.orth, mul_ite]

theorem parseval (A : Frame μ m) (c : Option (Fin m) → ℝ) :
    ∫ u, (A.expand c u)^2 ∂μ = ∑ j, c j^2 := by
  simp_rw [sq]
  rw [expand_integral A c (expand_L2 A c)]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp_rw [mul_comm (A.a j _)]
  rw [frame_coord]

omit [IsProbabilityMeasure μ] in
theorem label_mul (L : Labels U X) (x : X) {f : U → ℝ} (hf : Integrable f μ) :
    Integrable (fun u => f u * L.p x u) μ := by
  refine hf.mul_bdd (L.meas x).aestronglyMeasurable (c := 1) (ae_of_all μ ?_)
  intro u
  rw [Real.norm_eq_abs, abs_of_nonneg ((L.valid u).nonneg x)]
  exact (Finset.single_le_sum (f := fun i => L.p i u) (fun i _ => (L.valid u).nonneg i)
    (Finset.mem_univ x)).trans_eq (L.valid u).mass

theorem label_L2 (L : Labels U X) (x : X) : MemLp (L.p x) 2 μ := by
  refine memLp_of_bounded (a := 0) (b := 1) (ae_of_all μ ?_)
    (L.meas x).aestronglyMeasurable _
  intro u
  exact ⟨(L.valid u).nonneg _, (Finset.single_le_sum (f := fun i => L.p i u)
    (fun i _ => (L.valid u).nonneg i) (Finset.mem_univ x)).trans_eq (L.valid u).mass⟩

omit [IsProbabilityMeasure μ] in
theorem label_mass (L : Labels U X) {f : U → ℝ} (hf : Integrable f μ) :
    (∑ x, ∫ u, f u * L.p x u ∂μ) = ∫ u, f u ∂μ := by
  rw [← integral_finsetSum _ (fun x _ => label_mul L x hf)]
  simp only [← Finset.mul_sum, (L.valid _).mass, mul_one]

omit [IsProbabilityMeasure μ] in
theorem label_valid (L : Labels U X) : (L.channel μ).Valid := by
  intro b
  exact ⟨fun x => integral_nonneg fun u => mul_nonneg (b.nonneg u) ((L.valid u).nonneg x),
    (label_mass L b.integrable).trans b.mass⟩

/-- Nonzero coefficient vector, zero constant term and zero label moments. -/
theorem label_kernel (L : Labels U X) (A : Frame μ m) (h : Fintype.card X ≤ m) :
    ∃ c : Option (Fin m) → ℝ, c ≠ 0 ∧ c none = 0 ∧ (∫ u, A.expand c u ∂μ) = 0 ∧
      ∀ x, ∫ u, A.expand c u * L.p x u ∂μ = 0 := by
  obtain ⟨c,hc,hc'⟩ := annihilator (L.matrix A) (by simpa using Nat.lt_succ_of_le h)
  have hor (x : X) : ∫ u, A.expand c u * L.p x u ∂μ = 0 :=
    (expand_integral A c (label_L2 L x)).trans (hc' x)
  have hzero : ∫ u, A.expand c u ∂μ = 0 := by
    rw [← label_mass L ((expand_L2 A c).integrable (by norm_num))]
    simp only [hor, Finset.sum_const_zero]
  have hc0 := frame_coord A c none
  rw [A.constant] at hc0
  exact ⟨c,hc,by simpa [hzero] using hc0.symm,hzero,hor⟩

end Img.Proofs
