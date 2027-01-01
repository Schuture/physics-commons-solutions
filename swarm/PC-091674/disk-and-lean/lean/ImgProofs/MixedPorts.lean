import ImgDefs.Receiver
import ImgProofs.Calibration

/-! Integrate the one-point identities over any probability measure of
object positions. -/
noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {m : ℕ} {δ C : ℝ} {D : Slit m}

theorem port_meas (H : Receiver D δ C) (x : Port m) : Measurable (fun u => port m (H.h u) x) := by
  have hp : Measurable (fun u => power m (H.h u)) :=
    Finset.measurable_fun_sum _ (f := fun i u => H.h u i ^ 2)
      (fun i _ => (H.meas i).pow_const _)
  rcases x with (⟨i,b⟩|s)
  · have he : Measurable (fun u => if i.val=0 then 1 - power m (H.h u) else 0) := by
      by_cases hi : i.val=0
      · simp only [hi, ite_true]
        exact measurable_const.sub hp
      · simp only [ite_eq_right hi]; exact measurable_const
    simp only [port, pairProb]
    exact (((((H.meas i).const_mul _).add
      (((H.meas (i.val+1)).const_mul _).const_mul _)).pow_const _).add he).div_const _
  · exact ((H.meas _).pow_const 2).const_mul _

theorem port_integrable (H : Receiver D δ C) (hm : 0 < m) (a : D.Obj) (x : Port m) :
    Integrable (fun u => port m (H.h u) x) (H.μ a) := by
  let _ := H.prob a
  refine (integrable_const (1:ℝ)).mono' (port_meas H x).aestronglyMeasurable (ae_of_all _ ?_)
  intro u
  have hp := port_law hm (H.bessel u)
  rw [Real.norm_eq_abs, abs_of_nonneg (hp.nonneg _)]
  exact (Finset.single_le_sum (f := port m (H.h u)) (fun i _ => hp.nonneg i)
    (Finset.mem_univ x)).trans_eq hp.mass

theorem receiver_valid (H : Receiver D δ C) (hm : 0 < m) :
    (portChannel m H.μ H.h).Valid := by
  intro a
  let _ := H.prob a
  constructor
  · exact fun x => integral_nonneg (fun u => (port_law hm (H.bessel u)).nonneg x)
  · unfold portChannel
    rw [← integral_finsetSum _ (fun x _ => port_integrable H hm a x)]
    simp [port_sum hm]

theorem port_expectation (H : Receiver D δ C) (hm : 0 < m) (a : D.Obj) (f : Port m → ℝ) :
    ev ((portChannel m H.μ H.h).p a) f = ∫ u, ev (port m (H.h u)) f ∂H.μ a := by
  simp only [ev, portChannel]
  rw [integral_finsetSum _ (fun x _ => (port_integrable H hm a x).mul_const (f x))]
  simp only [integral_mul_const]

theorem receiver_second (H : Receiver D δ C) (hm : 0 < m) (hd : Width δ) (hC : 1 ≤ C)
    (a : D.Obj) (i : Fin m) :
    ev ((portChannel m H.μ H.h).p a) (fun x => yPort δ H.ell x i ^ 2) ≤ 128*C^6 := by
  let _ := H.prob a
  rw [port_expectation H hm]
  have hb : ∀ u, ev (port m (H.h u)) (fun x => yPort δ H.ell x i ^ 2) ≤ 128*C^6 :=
    fun u => port_second hd hC (H.bessel u) (H.amplitude u) H.normalizer i
  have hz (u : Point) : 0 ≤ ev (port m (H.h u)) (fun x => yPort δ H.ell x i ^ 2) :=
    Finset.sum_nonneg fun x _ => mul_nonneg ((port_law hm (H.bessel u)).nonneg x) (sq_nonneg _)
  exact (integral_mono_of_nonneg (ae_of_all (H.μ a) hz)
    (integrable_const _) (ae_of_all _ hb)).trans_eq (by simp)

theorem port_point_error (H : Receiver D δ C) (hd : Width δ) (hC : 1 ≤ C)
    (u : Point) (i : Fin m) :
    |mean (port m (H.h u)) (yPort δ H.ell) i - H.net.baseline i -
      act H.net.G (scaled δ (H.T u)) i| ≤ (2*C^4+C)*omitted δ i := by
  have h₁ := port_error hd hC (H.amplitude u) H.normalizer i
  have h₂ := H.truncation u i
  rw [Pi.sub_apply] at h₂
  rw [show mean (port m (H.h u)) (yPort δ H.ell) i - H.net.baseline i -
    act H.net.G (scaled δ (H.T u)) i =
    (mean (port m (H.h u)) (yPort δ H.ell) i - idealPort (m := m) δ H.ell (H.h u) i) +
    (idealPort (m := m) δ H.ell (H.h u) i - H.net.baseline i -
    act H.net.G (scaled δ (H.T u)) i) by ring, add_mul]
  exact (abs_add_le _ _).trans (add_le_add h₁ h₂)

theorem receiver_residual (H : Receiver D δ C) (hm : 0 < m) (hd : Width δ) (hC : 1 ≤ C)
    (a : D.Obj) (i : Fin m) :
    |(mean ((portChannel m H.μ H.h).p a) (yPort δ H.ell) - H.net.baseline) i -
      act H.net.G (scaled δ (intVec (H.μ a) H.T)) i| ≤ (2*C^4+C)*omitted δ i := by
  let _ := H.prob a
  let y (u : Point) := mean (port m (H.h u)) (yPort δ H.ell) i
  let z (u : Point) := act H.net.G (scaled δ (H.T u)) i
  have hy : Integrable y (H.μ a) := integrable_finsetSum Finset.univ
    (f := fun x u => port m (H.h u) x * yPort δ H.ell x i)
    (fun x _ => (port_integrable H hm a x).mul_const _)
  have ht (j : Fin m) : Integrable (fun u => H.net.G i j * (scale δ (mode j) * H.T u j)) (H.μ a) := by
    have hi : Integrable (fun u => H.T u j) (H.μ a) :=
      (integrable_const (1:ℝ)).mono' (H.Tmeas j).aestronglyMeasurable
        (ae_of_all _ fun u => by rw [Real.norm_eq_abs]; exact H.Tmax u j)
    exact (hi.const_mul _).const_mul _
  have hz : Integrable z (H.μ a) := integrable_finsetSum Finset.univ (fun j _ => ht j)
  have he : (∫ u, z u ∂H.μ a) = act H.net.G (scaled δ (intVec (H.μ a) H.T)) i := by
    unfold z act dot scaled intVec
    rw [integral_finsetSum _ (fun j _ => ht j)]
    simp only [integral_const_mul]
  have hbound := norm_integral_le_of_norm_le_const (μ := H.μ a)
    (f := fun u => y u - H.net.baseline i - z u)
    (C := (2*C^4+C)*omitted δ i) (ae_of_all _ fun u => by
      rw [Real.norm_eq_abs]
      exact port_point_error H hd hC u i)
  have hi : Integrable (fun u => y u - H.net.baseline i) (H.μ a) :=
    hy.sub (integrable_const _)
  rw [integral_sub hi hz, integral_sub hy (integrable_const _), he, Real.norm_eq_abs,
    integral_const, probReal_univ, one_smul, mul_one] at hbound
  rw [Pi.sub_apply]
  unfold mean
  rw [port_expectation H hm]
  exact hbound

theorem receiver_calibrated (H : Receiver D δ C) (hm : 0 < m) (hd : Width δ) (hC : 1 ≤ C) :
    Nonempty (Calibrated D.beta (portChannel m H.μ H.h) (yPort δ H.ell)
      δ C (2*C^4+C) (128*C^6)) :=
  ⟨⟨H.conv,H.net,fun a => intVec (H.μ a) H.T,H.target,receiver_residual H hm hd hC,
    receiver_second H hm hd hC⟩⟩

end Img.Proofs
