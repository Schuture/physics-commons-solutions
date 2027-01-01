import ImgProofs.ProductLimit

noncomputable section
namespace Img.Proofs
open Real Filter Topology
variable {m : ℕ} {δ C : ℝ}

theorem product_rows (hd : Width δ) (H : RotatedModes m δ C) (i : Fin m) :
    ∑ j, |productMatrix m δ H.ell H.h i j - (if i=j then 1 else 0)| ≤ 7/10 := by
  apply le_of_tendsto' (tendsto_finsetSum _ (fun j _ =>
    ((product_limits hd H i j).sub_const (if i=j then 1 else 0)).abs))
  exact fun N => (tight_rows N hd (i:=i) (H.coeff _ ((lower_mode i).trans (mode_le i)))
    (H.coeff _ (mode_le i))).le

theorem product_residual (hd : Width δ) (H : RotatedModes m δ C) (u : Point) (i : Fin m) :
    |idealPort δ H.ell (H.h u) i - productOffset m δ H.ell H.h i -
      act (productMatrix m δ H.ell H.h) (scaled δ (fun j => chebT (degree j) u.val)) i|
        ≤ 3*omitted δ i := by
  have ha := (lower_mode i).trans (mode_le i)
  have hb := mode_le i
  have h (l) (hl : l ≤ halfUp m) :
      Tendsto (fun N => cutWave N δ l (H.e l) u.val) atTop (𝓝 (H.ell l * H.h u l)) :=
    (H.expansion l hl u).tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)
  have ht : Tendsto (fun N => partialResponse H i N u.val)
      atTop (𝓝 (idealPort δ H.ell (H.h u) i)) := by
    rw [show idealPort δ H.ell (H.h u) i = scale δ (mode i) * gamma i *
      ((H.ell (degree i/2) * H.h u (degree i/2))*(H.ell (mode i) * H.h u (mode i))) by
        unfold idealPort gain; ring]
    exact tendsto_const_nhds.mul ((h _ ha).mul (h _ hb))
  let z := scaled (m:=m) δ (fun j => chebT (degree j) u.val)
  have hz := tendsto_finsetSum Finset.univ (fun j _ =>
    (product_limits hd H i j).mul_const (z j))
  apply le_of_tendsto' (((ht.sub (offset_limit hd H i)).sub hz).abs)
  exact fun N => finite_row_approx N hd (i:=i) (H.coeff _ ha) (H.coeff _ hb) u.val

def exactElectronics (hd : Width δ) (H : RotatedModes m δ C) : Electronics m where
  G := productMatrix m δ H.ell H.h
  baseline := productOffset m δ H.ell H.h
  rows i := (product_rows hd H i).trans_lt (by norm_num)
  parity i j h := tendsto_nhds_unique (product_limits hd H i j)
    (tendsto_const_nhds.congr' (Eventually.of_forall fun N =>
      (harmonic_parity N δ i j _ _ h).symm))

def exactNetwork (hd : Width δ) (H : RotatedModes m δ C) (hC : 3 ≤ C) :
    SlitNetwork m δ C where
  A := H.A
  pass := H.pass
  h := H.h
  realResponse := H.realResponse
  amplitude := H.amplitude
  ell := H.ell
  normalizer := H.normalizer
  net := exactElectronics hd H
  truncation u i := (product_residual hd H u i).trans
    (mul_le_mul_of_nonneg_right hC (scale_pos hd.1 _).le)

/-- Exact moments of the ideal products, including the constant term.
The response of the actual port statistics may also contain the odd-order
missing-beam error, which is included separately in receiver_calibrated. -/
theorem exact_calibration (hd : Width δ) (m : ℕ) :
    ∃ N : SlitNetwork m δ 90, N.channel = rotatedChannel m δ ∧
      N.h = rotatedResponse m δ ∧ N.net.G = productMatrix m δ N.ell N.h ∧
      N.net.baseline = productOffset m δ N.ell N.h ∧
      (∀ i, ∑ j, |N.net.G i j - (if i=j then 1 else 0)| ≤ 7/10) ∧
      ∃ A, inversePair N.net.G A ∧ rowBound A (1/(1-71/100)) ∧ IsParity A := by
  obtain ⟨H⟩ := mode_series hd m
  let T := specifiedModes H hd le_rfl
  let N := exactNetwork hd T (by norm_num)
  obtain ⟨A,hA,hb⟩ := stable_inverse N.net.rows
  rw [show (90:ℝ) = 3*30 by norm_num]
  exact ⟨N,rfl,rfl,rfl,rfl,product_rows hd T,A,hA,hb,inverse_parity N.net.parity hA⟩

theorem exact_port_risk (hm : 0 < m) (hd : Width δ) :
    ∃ H : ModeSeries m δ 30,
      let G := productMatrix m δ H.ell (rotatedResponse m δ)
      (∀ i, ∑ j, |G i j - (if i=j then 1 else 0)| < 71/100) ∧
      ∃ A, inversePair G A ∧ rowBound A (1/(1-71/100)) ∧
        ∀ a n, 0 < n →
        risk (tensor ((rotatedChannel m δ).p a) n)
          (average (calibratedScore m δ H.ell A) n) (slitBeta m a) ≤
          (259840*90*(2*90^4+90)*(δ/m))^2 + (16*(128*90^6)*(64960*90)^2)*qRate δ m / n := by
  obtain ⟨H⟩ := mode_series hd m
  let N := exactNetwork hd (specifiedModes H hd le_rfl) (by norm_num)
  let R := realize_receiver N hm (by norm_num)
  let C : ℝ := 3*30
  let K : Calibrated (slitBeta m) (rotatedChannel m δ) (yPort δ H.ell)
      δ C (2*C^4+C) (128*C^6) :=
    ⟨R.conv,R.net,fun a => intVec (R.μ a) R.T,R.target,receiver_residual R hm hd (by norm_num),
      receiver_second R hm hd (by norm_num)⟩
  have hc : 0 < C := by unfold C; norm_num
  obtain ⟨A,ha,hr,h⟩ := calibrated_risk K (receiver_valid R hm) hc hd (by positivity)
    (by positivity)
  refine ⟨H,N.net.rows,A,ha,hr,fun a n hn => ?_⟩
  have he : C = 90 := by unfold C; norm_num
  apply (h a n hn).trans
  exact le_of_eq (by rw [he])

end Img.Proofs
