import SignedPair
import Mathlib.Tactic
open MeasureTheory Filter Set Metric
open scoped Topology ComplexConjugate
namespace Jellium.Insertion
noncomputable section
set_option maxHeartbeats 2500000
set_option maxRecDepth 5000

/- Formula (F) before any angular integrations. For each of the two
   momenta the real coordinate is longitudinal and the complex coordinate
   is the Euclidean transverse plane. -/
abbrev pairSpace := (ℝ × ℝ) × (ℂ × ℂ)
abbrev pairMeasure := plane.prod crossPlane

def exchangeW (u s t : ℝ) : ℂ :=
  (gap u s)⁻¹ ^ 2 + (gap u t)⁻¹ ^ 2 - 2 * (gap u s)⁻¹ * (gap u t)⁻¹

def exchangeRow (q u : ℝ) (v : pairSpace) : ℂ :=
  ↑(luneSign q v.1.1 v.2.1 * luneSign q v.1.2 v.2.2 /
    ((v.1.1-v.1.2)^2 + ‖v.2.1-v.2.2‖^2) : ℝ) * exchangeW u v.1.1 v.1.2

def momentumP (p : ℝ × ℝ) : ℝ :=
  (∫ x, exchangeRow p.1 p.2 x ∂pairMeasure).re / (16*Real.pi^2*p.1^2)

lemma exchangeW_eq {u : ℝ} (hu : 0 < u) (s t : ℝ) :
    exchangeW u s t = (↑(s-t : ℝ) : ℂ)^2 * ((gap u s)⁻¹^2 * (gap u t)⁻¹^2) := by
  have he : (↑(s-t : ℝ) : ℂ) = gap u t - gap u s := by
    rw [Complex.ofReal_sub, gap,gap]
    ring
  have hs := gap_ne hu s
  have ht := gap_ne hu t
  rw [exchangeW,he]
  field_simp
  ring

lemma exchangeRow_eq {u : ℝ} (hu : 0 < u) (q s t : ℝ) (x : ℂ × ℂ) :
    exchangeRow q u ((s,t),x) =
    (crossWeight q s t x : ℂ) * ((gap u s)⁻¹^2 * (gap u t)⁻¹^2) := by
  simp only [exchangeRow,exchangeW_eq hu,crossWeight,az,Complex.ofReal_mul,
    Complex.ofReal_div,Complex.ofReal_pow,Complex.ofReal_add,Complex.ofReal_sub,div_eq_mul_inv]
  rw [norm_sub_rev]
  ring

lemma lune_measurable {α : Type*} [MeasurableSpace α] {q s : α → ℝ} {z : α → ℂ}
    (hq : Measurable q) (hs : Measurable s) (hz : Measurable z) :
    Measurable (fun a => luneSign (q a) (s a) (z a)) := by
  unfold luneSign diskCut
  apply Measurable.sub <;> exact Measurable.ite (measurableSet_le (by fun_prop)
    (by fun_prop)) measurable_const measurable_const

lemma row_meas {α : Type*} [MeasurableSpace α] {q u : α → ℝ} {v : α → pairSpace}
    (hq : Measurable q) (hu : Measurable u) (hv : Measurable v) :
    Measurable (fun a => exchangeRow (q a) (u a) (v a)) := by
  unfold exchangeRow exchangeW gap center
  have h1 := lune_measurable hq hv.fst.fst hv.snd.fst
  have h2 := lune_measurable hq hv.fst.snd hv.snd.snd
  fun_prop

lemma momentumP_meas : Measurable momentumP := by
  unfold momentumP
  refine Measurable.div ?_ (by fun_prop)
  apply Complex.measurable_re.comp
  apply StronglyMeasurable.measurable
  apply StronglyMeasurable.integral_prod_right
  apply Measurable.stronglyMeasurable
  unfold Function.uncurry
  apply row_meas <;> fun_prop

lemma lune_support {q s : ℝ} {x : ℂ} (h : luneSign q s x ≠ 0) :
    s ∈ Icc (-(1+|q|)) (1+|q|) ∧ x ∈ closedBall (0:ℂ) 1 := by
  have h1 : ‖x‖^2 ≤ 1-(s-q/2)^2 ∨ ‖x‖^2 ≤ 1-(s+q/2)^2 := by
    by_contra! hie
    exact h (by simp [luneSign,diskCut,not_le.mpr hie.1,not_le.mpr hie.2])
  rw [mem_Icc,mem_closedBall_zero_iff]
  have hq := le_abs_self q
  have hq' := neg_le_abs q
  rcases h1 with h|h
  · have ha : |s-q/2|≤1 := le_of_sq_le_sq (by rw [sq_abs]; nlinarith [sq_nonneg ‖x‖]) zero_le_one
    obtain ⟨h₁,h₂⟩ := abs_le.mp ha
    exact ⟨⟨by linarith,by linarith⟩,by nlinarith [sq_nonneg (s-q/2)]⟩
  · have ha : |s+q/2|≤1 := le_of_sq_le_sq (by rw [sq_abs]; nlinarith [sq_nonneg ‖x‖]) zero_le_one
    obtain ⟨h₁,h₂⟩ := abs_le.mp ha
    exact ⟨⟨by linarith,by linarith⟩,by nlinarith [sq_nonneg (s+q/2)]⟩

lemma gap_inv_bound {u : ℝ} (hu : 0 < u) (s : ℝ) : ‖(gap u s)⁻¹‖ ≤ u⁻¹ := by
  have h : u ≤ ‖gap u s‖ := by
    apply le_trans _ (Complex.abs_im_le_norm (gap u s))
    simp [gap,center,abs_of_pos hu]
  rw [norm_inv]
  simpa only [one_div] using one_div_le_one_div_of_le hu h

lemma lune_norm (q s : ℝ) (x : ℂ) : ‖luneSign q s x‖ ≤ 2 := by
  apply le_trans (norm_sub_le _ _) _
  linarith [disk_bd (1-(s-q/2)^2) x, disk_bd (1-(s+q/2)^2) x]


lemma row_bound {u : ℝ} (hu : 0 < u) (q : ℝ) (x : pairSpace) :
    ‖exchangeRow q u x‖ ≤ 2*(2*1)*(u⁻¹^2*u⁻¹^2) := by
  rcases x with ⟨⟨s,t⟩,x⟩
  rw [exchangeRow_eq hu,norm_mul,Complex.norm_real,crossWeight,norm_mul,norm_mul,norm_mul,
    norm_pow,norm_pow]
  have hs := gap_inv_bound hu s
  have ht := gap_inv_bound hu t
  have h1 := lune_norm q s x.1
  have h2 := lune_norm q t x.2
  have h3 := az_bound (s-t) x.1 x.2
  gcongr

theorem row_integrable {u : ℝ} (hu : 0 < u) (q : ℝ) :
    Integrable (exchangeRow q u) pairMeasure := by
  let A := Icc (-(1+|q|)) (1+|q|)
  let B := closedBall (0:ℂ) 1
  let S := (A ×ˢ A) ×ˢ (B ×ˢ B)
  have hS : IsCompact S := (isCompact_Icc.prod isCompact_Icc).prod
    ((isCompact_closedBall _ _).prod (isCompact_closedBall _ _))
  have hm : Measurable (exchangeRow q u) :=
    row_meas measurable_const measurable_const measurable_id
  have hi : IntegrableOn (exchangeRow q u) S pairMeasure :=
    IntegrableOn.of_bound hS.measure_lt_top hm.aestronglyMeasurable _
      (Eventually.of_forall (row_bound hu q))
  apply hi.integrable_of_forall_notMem_eq_zero
  intro v hv
  by_cases hs : luneSign q v.1.1 v.2.1 = 0
  · simp [exchangeRow,hs]
  by_cases ht : luneSign q v.1.2 v.2.2 = 0
  · simp [exchangeRow,ht]
  obtain ⟨hs₁,hs₂⟩ := lune_support hs
  obtain ⟨ht₁,ht₂⟩ := lune_support ht
  exact False.elim (hv ⟨⟨hs₁,ht₁⟩,⟨hs₂,ht₂⟩⟩)

lemma integrated_row {u : ℝ} (hu : 0 < u) (q : ℝ) (p : ℝ × ℝ) :
    (∫ x, exchangeRow q u (p,x) ∂crossPlane) =
      (↑(4*Real.pi^2*q^2 : ℝ) : ℂ) * sliceExpr u (angAvg q) p := by
  rcases p with ⟨s,t⟩
  simp_rw [exchangeRow_eq hu]
  rw [integral_mul_const,integral_complex_ofReal, cross_eq]
  simp only [sliceExpr,Fs,Complex.ofReal_mul,div_eq_mul_inv,inv_pow]
  ring

theorem momentum_eq {q u : ℝ} (hq : 0 < q) (hu : 0 < u) :
    momentumP (q,u) = polarization (q,u) := by
  simp only [momentumP,polarization]
  rw [integral_prod _ (row_integrable hu q)]
  simp_rw [integrated_row hu]
  rw [integral_const_mul,Complex.re_ofReal_mul]
  field_simp
  <;> ring

#print axioms Jellium.Insertion.row_integrable
#print axioms Jellium.Insertion.momentum_eq
end
end Jellium.Insertion

