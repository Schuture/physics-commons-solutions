import ImgDefs.Band
import ImgProofs.Transform
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

noncomputable section
namespace Img.Proofs
open Real
variable {t s δ u : ℝ} {m : ℕ}

theorem tri_pos (t : ℝ) : 0 ≤ triangleBand t := le_max_right _ _

theorem tri_le (t : ℝ) : triangleBand t ≤ 1 :=
  max_le (by linarith [abs_nonneg t]) (by norm_num)

theorem tri_on (h : |t| ≤ 2) : triangleBand t = 1 - |t|/2 :=
  max_eq_left (by linarith)

theorem tri_lip (t s : ℝ) :
    |triangleBand t - triangleBand s| ≤ |t-s|/2 := by
  have h := abs_le.mp (abs_abs_sub_abs_le_abs_sub t s)
  unfold triangleBand
  rw [abs_le]
  rcases le_total 0 (1-|t|/2) with ht|ht <;>
    rcases le_total 0 (1-|s|/2) with hs|hs <;>
    simp only [max_eq_left, max_eq_right, ht,hs] <;>
    constructor <;> linarith [abs_nonneg (t-s)]

theorem phase_lip (hd : Width δ) (hu : |u| ≤ 1) (t s : ℝ) :
    ‖phaseWave t (δ*u) - phaseWave s (δ*u)‖ ≤ |t-s|/2 := by
  have he : phaseWave t (δ*u) - phaseWave s (δ*u) =
      (phaseWave (t-s) (δ*u) - 1) * phaseWave s (δ*u) := by
    rw [sub_mul,one_mul,phaseWave,phaseWave,phaseWave, ← Complex.exp_add]
    congr 2
    push_cast
    ring
  have hdu : |δ*u| ≤ 1/2 := by
    rw [abs_mul,abs_of_pos hd.1]
    exact (mul_le_of_le_one_right hd.1.le hu).trans (by linarith [hd.2])
  rw [he,norm_mul,phaseWave_norm,mul_one,phaseWave,mul_comm _ Complex.I]
  apply Real.norm_exp_I_mul_ofReal_sub_one_le.trans
  rw [norm_eq_abs,abs_mul,abs_neg]
  linarith [mul_le_mul_of_nonneg_left hdu (abs_nonneg (t-s))]

theorem half_abs (ht : |t| ≤ 2) : |t/2| ≤ 1 := by
  rw [abs_div,abs_of_pos (by norm_num : (0:ℝ)<2)]
  linarith

theorem power_lip (ht : |t| ≤ 2) (hs : |s| ≤ 2) (m : ℕ) :
    |(t/2)^m - (s/2)^m| ≤ m*(|t-s|/2) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [show (t/2)^(m+1) - (s/2)^(m+1) =
      (t/2)^m*((t-s)/2) + ((t/2)^m-(s/2)^m)*(s/2) by ring]
    apply (abs_add_le _ _).trans
    rw [abs_mul,abs_mul,abs_div (t-s),abs_of_pos (by norm_num : (0:ℝ)<2),
      Nat.cast_succ,add_mul,one_mul,add_comm ((m:ℝ) * (|t-s|/2))]
    refine add_le_add ?_ ((mul_le_of_le_one_right (abs_nonneg _) (half_abs hs)).trans ih)
    rw [abs_pow]
    exact mul_le_of_le_one_left (by positivity) (pow_le_one₀ (abs_nonneg _) (half_abs ht))

theorem jet_norm (m : ℕ) (δ t u : ℝ) :
    ‖bandJet m δ t u‖ = triangleBand t * |t/2|^m := by
  rw [bandJet,norm_mul,phaseWave_norm,mul_one,Complex.norm_real,norm_eq_abs,
    abs_mul,abs_of_nonneg (tri_pos t),abs_pow]

theorem jet_size (m : ℕ) (δ t u : ℝ) : ‖bandJet m δ t u‖ ≤ triangleBand t := by
  rw [jet_norm]
  rcases le_total |t| 2 with ht|ht
  · exact mul_le_of_le_one_right (tri_pos _) (pow_le_one₀ (abs_nonneg _) (half_abs ht))
  · rw [tri_zero ht,zero_mul]

theorem jet_diff_on (hm : 0 < m) (hd : Width δ) (hu : |u| ≤ 1) (ht : |t| ≤ 2)
    (hs : |s| ≤ 2) : ‖bandJet m δ t u - bandJet m δ s u‖ ≤ (m+1:ℝ) * (|t-s|/2) := by
  let a := phaseWave t (δ*u)
  let b := phaseWave s (δ*u)
  have he : bandJet m δ t u - bandJet m δ s u =
      ↑((triangleBand t-triangleBand s)*(t/2)^m)*a +
      ↑(triangleBand s*((t/2)^m-(s/2)^m))*a +
      ↑(triangleBand s*(s/2)^m)*(a-b) := by
    unfold a b bandJet
    push_cast
    ring
  rw [he]
  apply (norm_add_le _ _).trans
  apply (add_le_add_left (norm_add_le _ _) _).trans
  simp only [a,b,norm_mul,phaseWave_norm,mul_one,Complex.norm_real,norm_eq_abs]
  simp only [abs_of_nonneg (tri_pos s),abs_pow]
  have h1 := mul_le_of_le_one_right (abs_nonneg (triangleBand t - triangleBand s))
    (pow_le_one₀ (abs_nonneg _) (half_abs ht) (n:=m))
  have h2 := mul_le_mul_of_nonneg_left (power_lip ht hs m) (tri_pos s)
  have h3 : |s/2|^m ≤ |s|/2 := by
    have hh := pow_le_pow_of_le_one (abs_nonneg _) (half_abs hs) hm
    simpa only [pow_one,abs_div,abs_of_pos (by norm_num : (0:ℝ)<2)] using hh
  have h4 := mul_le_mul ( (mul_le_of_le_one_left (by positivity : 0 ≤ |s/2|^m)
    (tri_le s)).trans h3) (phase_lip hd hu t s) (norm_nonneg _) (by positivity)
  have h5 := mul_le_mul_of_nonneg_right (show (1:ℝ) ≤ m by exact_mod_cast hm)
    (by positivity : 0 ≤ |s|/2*(|t-s|/2))
  rw [tri_on hs] at h2
  rw [tri_on hs] at h4
  have h6 := h1.trans (tri_lip t s)
  rw [tri_on hs] at h6 ⊢
  linarith only [h2,h4,h5,h6]

theorem jet_diff (hm : 0 < m) (hd : Width δ) (hu : |u| ≤ 1) (t s : ℝ) :
    ‖bandJet m δ t u - bandJet m δ s u‖ ≤ (m+1:ℝ) * (|t-s|/2) := by
  have h := le_mul_of_one_le_left (by positivity : 0 ≤ |t-s|/2)
    (by simp : (1:ℝ) ≤ m+1)
  rcases le_total 2 |t| with ht|ht
  · refine (norm_sub_le _ _).trans ((add_le_add (jet_size ..) (jet_size ..)).trans ?_)
    apply le_trans _ ((tri_lip t s).trans h)
    rw [tri_zero ht,zero_sub,abs_neg,abs_of_nonneg (tri_pos _),zero_add]
  rcases le_total 2 |s| with hs|hs
  · refine (norm_sub_le _ _).trans ((add_le_add (jet_size ..) (jet_size ..)).trans ?_)
    apply le_trans _ ((tri_lip t s).trans h)
    rw [tri_zero hs,sub_zero,abs_of_nonneg (tri_pos _),add_zero]
  exact jet_diff_on hm hd hu ht hs

end Img.Proofs
