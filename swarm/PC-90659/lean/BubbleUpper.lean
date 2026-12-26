import Matsubara
open Finset
open scoped BigOperators
namespace Pressure.Time
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {n m : ℕ} [NeZero n]

/- A uniform, one-sided finite-time bubble bound, including the contact. -/

def occupation (n : ℕ) (a : ℝ) := a^n/(1+a^n)

lemma occ_real (n : ℕ) (a : ℝ) : occ n a = (occupation n a : ℂ) := by
  simp [occupation, occ]

lemma occupation_mem {a : ℝ} (n : ℕ) (ha : 0 ≤ a) : 0 ≤ occupation n a ∧
    occupation n a ≤ 1 := by
  unfold occupation
  exact ⟨by positivity, (div_le_iff₀ (by positivity)).mpr (by linarith)⟩

lemma occupation_mono {a b : ℝ} (n : ℕ) (ha : 0 ≤ a) (hb : a ≤ b) :
    occupation n a ≤ occupation n b := by
  have hb0 := ha.trans hb
  unfold occupation
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [pow_le_pow_left₀ ha hb n]

lemma re_weight {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (k : Fin n)
    (hk : rot k * a - b ≠ 0) :
    occupation n b + (occupation n b - occupation n a) *
      ((b : ℂ) / (rot k * a - b)).re ≤ max (occupation n a) (occupation n b) := by
  let z := rot k * a
  have hz : ‖z‖ = a := by rw [show z = _ from rfl, norm_mul, norm_rot,
    Complex.norm_of_nonneg ha, one_mul]
  have hz' : z.re ≤ a := hz ▸ Complex.re_le_norm z
  have hq : 0 < Complex.normSq (z - b) := Complex.normSq_pos.mpr hk
  have he : ((b : ℂ) / (rot k * a - b)).re =
      b * (z.re - b) / Complex.normSq (z - b) := by
    simp [Complex.div_re, z]
  rw [he]
  rcases le_total a b with hab|hab
  · have hm := occupation_mono n ha hab
    have hw : b * (z.re - b) / Complex.normSq (z - b) ≤ 0 :=
      div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hb (by linarith)) hq.le
    exact (add_le_of_nonpos_right (mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hm) hw)).trans
      (le_max_right _ _)
  · have hm := occupation_mono n hb hab
    have hw : -1 ≤ b * (z.re - b) / Complex.normSq (z - b) := by
      rw [le_div_iff₀ hq, Complex.normSq_sub, Complex.normSq_eq_norm_sq z, hz]
      have hz2 : z.re * b ≤ a * a := (mul_le_mul_of_nonneg_right hz' hb).trans
        (mul_le_mul_of_nonneg_left hab ha)
      simp [Complex.normSq_apply, Complex.mul_re]
      nlinarith
    refine le_trans ?_ (le_max_left _ _)
    nlinarith [mul_le_mul_of_nonpos_left hw (sub_nonpos.mpr hm)]

lemma static_real_bound {a Δ : ℝ} (ha : 0 < a) (hΔ : 0 < Δ) :
    (((∑ j : Fin n, prop Δ a j ^ 2) / ((n : ℂ) * Δ)).re) ≤
      Δ / (a * a) * occupation n a := by
  rw [bubble_static (admissible ha.le) (Complex.ofReal_ne_zero.mpr ha.ne')
    (Complex.ofReal_ne_zero.mpr hΔ.ne'), occ_real]
  have he : (Δ : ℂ) * ((occupation n a : ℂ) -
      n * occupation n a * (1 - occupation n a)) / (a : ℂ)^2 =
      ↑(Δ * (occupation n a - n * occupation n a * (1 - occupation n a)) / a^2 : ℝ) := by
    push_cast; rfl
  rw [he, Complex.ofReal_re]
  obtain ⟨hu,hv⟩ := occupation_mem n ha.le
  have hw : 0 ≤ (n : ℝ) * occupation n a * (1 - occupation n a) :=
    mul_nonneg (by positivity) (by linarith)
  field_simp
  linarith

lemma bubble_factored {a b Δ : ℝ} (ha : 0 < a) (hb : 0 < b) (hΔ : 0 < Δ)
    (k : Fin n) (hk : rot k * a - b ≠ 0) :
    (∑ j : Fin n, prop Δ a j * prop Δ b (j+k)) / ((n : ℂ) * Δ) =
    ↑(Δ/(a*b) : ℝ) * ((occupation n b : ℂ) +
      ↑(occupation n b - occupation n a : ℝ) * ((b : ℂ) / (rot k * a - b))) := by
  have ha' := Complex.ofReal_ne_zero.mpr ha.ne'
  have hb' := Complex.ofReal_ne_zero.mpr hb.ne'
  have hΔ' := Complex.ofReal_ne_zero.mpr hΔ.ne'
  rw [bubble (admissible ha.le) (admissible hb.le) ha' hb' hΔ' k hk,
    occ_real, occ_real]
  push_cast
  field_simp
  ring


theorem bubble_upper {a b Δ : ℝ} (ha : 0 < a) (hb : 0 < b) (hΔ : 0 < Δ)
    (k : Fin n) :
    ((∑ j : Fin n, prop Δ a j * prop Δ b (j+k)) / ((n : ℂ) * Δ)).re ≤
    Δ / (a*b) * max (occupation n a) (occupation n b) := by
  by_cases hk : rot k * a - b = 0
  · have hab := congrArg norm (sub_eq_zero.mp hk)
    rw [norm_mul, norm_rot, Complex.norm_of_nonneg ha.le, Complex.norm_of_nonneg hb.le,
      one_mul] at hab
    subst b
    have hk' : rot k = 1 := (mul_eq_right₀ (Complex.ofReal_ne_zero.mpr ha.ne')).mp
      (sub_eq_zero.mp hk)
    have he (j : Fin n) : prop Δ a j * prop Δ a (j+k) = prop Δ a j ^ 2 := by
      rw [prop, prop, freq_add, hk', mul_one, sq]
    simp_rw [he, max_self]
    exact static_real_bound ha hΔ
  · rw [bubble_factored ha hb hΔ k hk]
    simp only [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, Complex.add_re, zero_mul,
      sub_zero]
    exact mul_le_mul_of_nonneg_left (re_weight ha.le hb.le k hk) (by positivity)

#print axioms Pressure.Time.bubble_upper
end
end Pressure.Time

