import ImgProofs.DiskPrecision
import ImgProofs.Exposure

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {Q D : Cost}

theorem disk_log_transfer (h : DiskPrecision Q D) : PreciseLog Q 1 ∧ PreciseLog D 2 := by
  obtain ⟨K,hK,M,hM⟩ := h
  obtain ⟨N,hN⟩ := log_eventually 2
  have hn (m : ℕ) (hm : max M N ≤ m) (δ : ℝ) (hd : Width δ) :
      0 < Q m δ ∧ 0 < D m δ ∧
      |log (Q m δ) - 1*leading m δ| ≤ (K+6)*logScale m δ ∧
      |log (D m δ) - 2*leading m δ| ≤ (K+6)*logScale m δ := by
    obtain ⟨hq,hd',hl,hr,hr'⟩ := hM m (by omega) δ hd
    obtain ⟨hm',hs⟩ := hN m (by omega) δ hd
    have hp : (0:ℝ) < m := by positivity
    have h0 := log_nonneg (show 1 ≤ (m:ℝ) by exact_mod_cast hm')
    have h1 := log_width hd hp
    have h2 : -log δ ≤ logScale m δ := by
      rw [logScale, log_div hp.ne' hd.1.ne']
      linarith
    have h3 := mul_le_mul_of_nonneg_left hs (by linarith : 0 ≤ K)
    obtain ⟨hk,hk',he,he'⟩ := half_bounds hm'
    have hu := leading_step hd hp he
    have h4 : logScale (2*halfUp m) δ ≤ logScale m δ + 1 := by
      rw [log_double hd hk]
      linarith [log_mono hd hk hk',log_two_range.2]
    have h5 := log_mono hd hp he
    have h6 := mul_nonneg (sub_nonneg.mpr he)
      (show 0 ≤ logScale (2*halfUp m) δ - 1 by linarith)
    have h7 := mul_le_mul_of_nonneg_right
      (show 2 * (halfUp m:ℝ) - m ≤ 1 by linarith)
      (show 0 ≤ logScale (2*halfUp m) δ + 1 by linarith)
    rw [abs_le] at hl
    refine ⟨hq,hd',abs_le.mpr ?_,abs_le.mpr ?_⟩
    · constructor <;> linarith [hu.1,hu.2]
    · constructor <;> linarith
  exact ⟨⟨K+6,by linarith,max M N,fun m h δ hd =>
      ⟨(hn m h δ hd).1,(hn m h δ hd).2.2.1⟩⟩,
    ⟨K+6,by linarith,max M N,fun m h δ hd =>
      ⟨(hn m h δ hd).2.1,(hn m h δ hd).2.2.2⟩⟩⟩

theorem dim_real (q : ℕ) : (diskDim q:ℝ) = q*(q+3)/2 := by
  have h : 2*(diskDim q:ℝ) = q*(q+3) := by exact_mod_cast (disk_dimension q).2
  linarith

theorem dim_ratio {q d : ℕ} (hd : 0 < d) :
    (diskDim q:ℝ)/diskDim d =
    ((q:ℝ)/d)^2 + (3*((q:ℝ)/d)*(1-(q:ℝ)/d))/(d+3) := by
  rw [dim_real,dim_real]
  field_simp
  ring

theorem dim_error {q d : ℕ} (hd : 0 < d) (h : |(q:ℝ)/d - 2| ≤ 1) :
    |(diskDim q:ℝ)/diskDim d - 4| ≤ 5*|(q:ℝ)/d - 2| + 18/(d+3) := by
  let x := (q:ℝ)/d
  have hx : |x-2| ≤ 1 := h
  rw [abs_le] at hx
  have h1 : |x+2| ≤ 5 := abs_le.mpr (by constructor <;> linarith)
  have h2 : |3*x*(1-x)| ≤ 18 := by
    rw [abs_mul,abs_mul]
    have hx1 : |x| ≤ 3 := abs_le.mpr (by constructor <;> linarith)
    have hx2 : |1-x| ≤ 2 := abs_le.mpr (by constructor <;> linarith)
    exact (mul_le_mul (mul_le_mul_of_nonneg_left hx1 (abs_nonneg _)) hx2
      (abs_nonneg _) (by positivity)).trans_eq (by norm_num)
  rw [dim_ratio hd]
  change |x^2+3*x*(1-x)/(d+3)-4| ≤ 5*|x-2| + 18/(d+3)
  rw [show x^2+3*x*(1-x)/(d+3)-4 = (x+2)*(x-2) + 3*x*(1-x)/(d+3) by ring]
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_div,abs_of_pos (show (0:ℝ) < d+3 by positivity)]
  exact add_le_add (mul_le_mul_of_nonneg_right h1 (abs_nonneg _))
    (div_le_div_of_nonneg_right h2 (by positivity))

theorem disk_coordinate_ratio (hQ : PreciseLog Q 1) (hD : PreciseLog D 2) :
    CoordinateRatio Q D := by
  intro ε hε
  obtain ⟨M,hM⟩ := exposure_ratio hQ hD (min 1 (ε/10)) (by positivity)
  obtain ⟨k,hk⟩ := exists_nat_gt (36/ε)
  obtain ⟨N,hN⟩ := orders_together hQ hD k
  refine ⟨max M N,fun δ hd n q d hq hD' h => ?_⟩
  have h1 := lt_min_iff.mp (hM δ hd n q d hq hD' (by omega))
  have h2 := (hN δ hd n q d hq hD' (by omega)).2
  have h3 := hk.trans_le (Nat.cast_le.mpr h2)
  have hp := (show 0 < d from hD'.1.1)
  have h4 : (18:ℝ)/(d+3) ≤ ε/2 := by
    rw [div_le_iff₀ (by positivity)]
    rw [div_lt_iff₀ hε] at h3
    linarith
  exact (dim_error hp h1.1.le).trans_lt (by linarith [h1.2])

theorem disk_logs {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {F : DiskFamily μ} {τ : ℝ} (ht : Tolerance τ) (h : DiskHyp F) :
    DiskPrecision (diskQuantum F τ) (diskCamera F τ) ∧
    DiskCoarse (diskQuantum F τ) (diskCamera F τ) ∧
    LogLaw (diskQuantum F τ) 1 ∧ LogLaw (diskCamera F τ) 2 ∧
    LogLaw (fun m δ => diskCamera F τ m δ / diskQuantum F τ m δ) 1 ∧
    HasOrders (diskQuantum F τ) ∧ HasOrders (diskCamera F τ) ∧
    InverseLaw (diskQuantum F τ) 1 ∧ InverseLaw (diskCamera F τ) 2 ∧
    ExposureRatio (diskQuantum F τ) (diskCamera F τ) 2 ∧
    CoordinateRatio (diskQuantum F τ) (diskCamera F τ) := by
  have hp := disk_precision (disk_law ht h)
  obtain ⟨hq,hd⟩ := disk_log_transfer hp
  exact ⟨hp,disk_coarse hp,precise_limit le_rfl hq,precise_limit (by norm_num) hd,
    precise_limit le_rfl (ratio_precision hq hd),has_orders le_rfl (by norm_num) hq,
    has_orders (by norm_num) le_rfl hd,inverse_law le_rfl (by norm_num) hq,
    inverse_law (by norm_num) le_rfl hd,exposure_ratio hq hd,disk_coordinate_ratio hq hd⟩

end Img.Proofs
