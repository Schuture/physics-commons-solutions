import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.Algebra.Ring.Periodic
import Mathlib.Topology.Sequences
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Tactic.Linarith

/-!
Coordinates are in turns. A positive period along an irrational winding
gives infinitely many distinct periods in the unit square. Normalize
differences of nearby periods and pass to the limit. Integer multiples
converge to all multiples of the limiting direction.
-/
open Filter Topology Set Function
noncomputable section
namespace Directions

abbrev Plane := ℝ × ℝ
def e₁ : Plane := (1,0)
def e₂ : Plane := (0,1)
def rem (w : Plane) : Plane := (Int.fract w.1, Int.fract w.2)
def UnitPeriod (f : Plane → ℝ) := ∃ w : Plane, ‖w‖ = 1 ∧ ∀ t : ℝ, Periodic f (t • w)
def IrrationalWinding (X : Plane) : Prop :=
  ∀ t : ℝ, 0 < t → ∀ a b : ℤ, t • X ≠ ((a:ℝ),(b:ℝ))

variable {f : Plane → ℝ} {X : Plane}

theorem periodic_rem (h1 : Periodic f e₁) (h2 : Periodic f e₂)
    {w : Plane} (h : Periodic f w) : Periodic f (rem w) := by
  have eq : rem w = w - ⌊w.1⌋ • e₁ - ⌊w.2⌋ • e₂ := by
    ext <;> simp [rem, e₁, e₂, zsmul_eq_mul]
  rw [eq]
  exact (h.sub_period (h1.zsmul _)).sub_period (h2.zsmul _)

theorem different (hx : IrrationalWinding X) {t : ℝ} (ht : 0 < t)
    {i j : ℕ} (lt : i < j) : rem (j • t • X) ≠ rem (i • t • X) := by
  intro eq
  let u := i • t • X
  let v := j • t • X
  have h : v-u = (((⌊v.1⌋ - ⌊u.1⌋ : ℤ):ℝ), ((⌊v.2⌋ - ⌊u.2⌋ : ℤ):ℝ)) := by
    have a : v.1 - ⌊v.1⌋ = u.1 - ⌊u.1⌋ := congrArg Prod.fst eq
    have b : v.2 - ⌊v.2⌋ = u.2 - ⌊u.2⌋ := congrArg Prod.snd eq
    ext <;> simp only [Prod.fst_sub,Prod.snd_sub,Int.cast_sub] <;> linarith
  have pos : 0 < ((j:ℝ)-i)*t := mul_pos (sub_pos.mpr (Nat.cast_lt.mpr lt)) ht
  apply hx _ pos (⌊v.1⌋ - ⌊u.1⌋) (⌊v.2⌋ - ⌊u.2⌋)
  rw [mul_smul, sub_smul, Nat.cast_smul_eq_nsmul, Nat.cast_smul_eq_nsmul]
  exact h

theorem small (hx : IrrationalWinding X) (h1 : Periodic f e₁) (h2 : Periodic f e₂)
    {t : ℝ} (ht : 0 < t) (h : Periodic f (t • X)) :
    ∃ p : ℕ → Plane, Tendsto p atTop (𝓝 0) ∧ (∀ i, p i ≠ 0) ∧ ∀ i, Periodic f (p i) := by
  let v (i : ℕ) := rem (i • t • X)
  have bounded (i) : v i ∈ Icc (0:ℝ) 1 ×ˢ Icc (0:ℝ) 1 :=
    ⟨⟨Int.fract_nonneg _,(Int.fract_lt_one _).le⟩,⟨Int.fract_nonneg _,(Int.fract_lt_one _).le⟩⟩
  obtain ⟨w, _, a, inc, lim⟩ := (isCompact_Icc.prod isCompact_Icc).tendsto_subseq bounded
  refine ⟨fun n => v (a (n+1)) - v (a n), ?_, ?_, ?_⟩
  · simpa only [comp_def,sub_self] using (lim.comp (tendsto_add_atTop_nat 1)).sub lim
  · exact fun n => sub_ne_zero.mpr (different hx ht (inc (Nat.lt_succ_self n)))
  · exact fun n => (periodic_rem h1 h2 (h.nsmul (a (n+1)))).sub_period
      (periodic_rem h1 h2 (h.nsmul (a n)))

theorem floor_limit (t : ℝ) {u : ℕ → ℝ} (hp : ∀ i, 0 < u i) (hz : Tendsto u atTop (𝓝 0)) :
    Tendsto (fun i => (⌊t / u i⌋:ℝ) * u i) atTop (𝓝 t) := by
  have low : Tendsto (fun i => t - u i) atTop (𝓝 t) := by
    simpa only [sub_zero] using (tendsto_const_nhds (x := t)).sub hz
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le low tendsto_const_nhds
  · intro i
    have h := (div_lt_iff₀ (hp i)).mp (Int.lt_floor_add_one (t / u i))
    linarith
  · exact fun i => (le_div_iff₀ (hp i)).mp (Int.floor_le _)

theorem direction (ct : Continuous f) {p : ℕ → Plane}
    (lim : Tendsto p atTop (𝓝 0)) (nz : ∀ i, p i ≠ 0) (per : ∀ i, Periodic f (p i)) :
    UnitPeriod f := by
  let v (i : ℕ) := ‖p i‖⁻¹ • p i
  have unit (i) : v i ∈ Metric.sphere (0:Plane) 1 := by
    rw [Metric.mem_sphere,dist_zero_right]
    exact norm_smul_inv_norm (nz i)
  obtain ⟨w, hw, a, inc, lv⟩ := (isCompact_sphere (0:Plane) 1).tendsto_subseq unit
  rw [Metric.mem_sphere, dist_zero_right] at hw
  refine ⟨w, hw, ?_⟩
  intro t z
  let m (i) := ⌊t / ‖p (a i)‖⌋
  have pos (i) : 0 < ‖p (a i)‖ := norm_pos_iff.mpr (nz _)
  have zu : Tendsto (fun i => ‖p (a i)‖) atTop (𝓝 0) := by
    simpa only [norm_zero] using! (lim.comp inc.tendsto_atTop).norm
  have approach : Tendsto (fun i => m i • p (a i)) atTop (𝓝 (t • w)) := by
    have iden (i) : m i • p (a i) = ((m i:ℝ) * ‖p (a i)‖) • v (a i) := by
      unfold v
      rw [smul_smul, mul_assoc, mul_inv_cancel₀ (pos i).ne', mul_one, Int.cast_smul_eq_zsmul]
    simp_rw [iden]
    exact (floor_limit t pos zu).smul lv
  have tt := (ct.tendsto _).comp ((tendsto_const_nhds (x := z)).add approach)
  have same (i) := ((per (a i)).zsmul (m i)) z
  simp only [comp_def, same] at tt
  exact tendsto_nhds_unique tt tendsto_const_nhds

theorem of_period (ct : Continuous f) (hx : IrrationalWinding X)
    (h1 : Periodic f e₁) (h2 : Periodic f e₂) {t : ℝ} (ht : 0 < t)
    (h : Periodic f (t • X)) : UnitPeriod f := by
  obtain ⟨p, lim, nz, per⟩ := small hx h1 h2 ht h
  exact direction ct lim nz per

#print axioms Directions.of_period
#check Directions.of_period

end Directions
end
