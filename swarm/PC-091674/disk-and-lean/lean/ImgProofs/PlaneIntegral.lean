import ImgProofs.Projection

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ} {h : ℝ}

theorem wave_integral (a r : ℝ) :
    (∫ t in -r..r, phaseWave a t) = 2*(r:ℂ)*sinc (a*r) := by
  by_cases ha : a=0
  · simp [ha,phaseWave,intervalIntegral.integral_const,Complex.real_smul]
    ring
  unfold phaseWave
  rw [intervalIntegral.integral_comp_mul_left (fun x => Complex.exp (↑x*Complex.I))
    (neg_ne_zero.mpr ha),mul_neg,integral_exp_mul_I_eq_sinc]
  rw [neg_mul,sinc_neg,Complex.real_smul]
  push_cast
  field_simp [Complex.ofReal_ne_zero.mpr ha]

theorem wave_add (a b t : ℝ) : phaseWave a (b+t) = phaseWave a b * phaseWave a t := by
  rw [phaseWave,phaseWave,phaseWave, ← Complex.exp_add]
  congr 1
  push_cast
  ring

theorem translated_wave (a b r : ℝ) :
    (∫ t in (b + -r)..(b+r), phaseWave a t) = phaseWave a b * (2*(r:ℂ)*sinc (a*r)) := by
  rw [← intervalIntegral.integral_comp_add_left]
  simp only [wave_add,intervalIntegral.integral_const_mul,wave_integral]

theorem cell_plane (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ u : ℝ) (j : Cell m) :
    cellIntegral m h j (plane δ u) =
      gridPhase j (h*δ*u) * (↑h * ↑(sinc (h*δ*u/2))) := by
  have he : cellIntegral m h j (plane δ u) =
      ∫ t in edge m h j..edge m h (j.val+1), phaseWave (δ*u) t := by
    apply intervalIntegral.integral_congr
    intro t ht
    rw [Set.uIcc_of_le (edge_order m hh (Nat.le_succ _))] at ht
    obtain ⟨hl,_,hr⟩ := edge_range hm hh hmh
    have ht' : t ∈ Set.Icc (-1:ℝ) 1 :=
      ⟨hl.trans ((edge_order m hh (Nat.zero_le _)).trans ht.1),
        ht.2.trans ((edge_order m hh j.isLt).trans hr)⟩
    simp only [plane,clipPoint,Set.projIcc_of_mem _ ht',ContinuousMap.coe_mk,phaseWave]
    congr 3
    ring
  let b := ((j.val:ℝ) - halfUp m) * h
  rw [he,show edge m h j = b + -(h/2) by unfold b edge; ring,
    show edge m h (j.val+1) = b + h/2 by unfold b edge; push_cast; ring,
    translated_wave,show δ*u*(h/2) = h*δ*u/2 by ring]
  have hp : phaseWave (δ*u) b = gridPhase j (h*δ*u) := by
    unfold phaseWave gridPhase b
    congr 3
    ring
  rw [hp]
  push_cast
  ring

theorem projection_plane (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ u : ℝ) :
    projectGrid m h (plane δ u) = gridState m h (h*δ) u := by
  ext j
  simp only [projectGrid,gridState,WithLp.ofLp_toLp,cell_plane hm hh hmh]
  push_cast
  field_simp [Complex.ofReal_ne_zero.mpr hh.ne']

end Img.Proofs
