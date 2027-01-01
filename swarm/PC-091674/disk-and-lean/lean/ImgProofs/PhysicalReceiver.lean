import ImgProofs.Taps
import ImgProofs.ChebTargets
import ImgProofs.Receiver
import ImgProofs.Plane

noncomputable section
namespace Img.Proofs
open MeasureTheory Real
variable {m : ℕ} {δ C τ : ℝ}

theorem plane_energy (δ u : ℝ) : (∫ t, ‖plane δ u t‖^2 ∂uniformSlit) = 1 := by
  have := slit_probability
  have he (t : Point) : ‖plane δ u t‖ = 1 := Complex.norm_exp_ofReal_mul_I _
  simp [he]

theorem port_plane (H : SlitNetwork m δ C) (u : Point) (y : Port m) :
    portEffects m H.A y (plane δ u.val) (plane δ u.val) = port m (H.h u) y := by
  rcases y with (⟨i,b⟩|x)
  · have eq : tapMix m H.A i b (plane δ u.val) =
        ↑(√(up m i) * H.h u i + (if b then (1:ℝ) else -1) *
          (√(down m (i.val+1)) * H.h u (i.val+1))) := by
      simp only [tapMix,H.realResponse,Complex.ofReal_add,Complex.ofReal_mul,mul_assoc]
    simp only [portEffects,port,eq,pairProb,tapWasted_self,plane_energy,power,H.realResponse,
      real_inner_self_eq_norm_sq,Complex.norm_real,Real.norm_eq_abs,sq_abs]
  · simp only [portEffects,port,H.realResponse,real_inner_self_eq_norm_sq,Complex.norm_real,
      Real.norm_eq_abs,sq_abs]

theorem network_born (hm : 0 < m) (H : SlitNetwork m δ C) : BornSingle δ H.channel := by
  refine ⟨portEffects m H.A,passive_povm hm H.pass,?_⟩
  intro a y
  exact integral_congr_ae (ae_of_all _ fun u => (port_plane H u y).symm)

def exactConversion (m : ℕ) (hC : 3 ≤ C) : Conversion m C where
  T i j := thetaT m j i
  b := thetaOffset m
  columns i := by
    apply (theta_column i).trans
    exact mul_le_mul hC (by nlinarith [Nat.cast_nonneg (α:=ℝ) (gap i)]) (by positivity)
      (by linarith)

def realize_receiver (H : SlitNetwork m δ C) (hm : 0 < m) (hC : 3 ≤ C) :
    Receiver H.system δ C where
  μ := allObjects.μ
  prob := allObjects.prob
  h := H.h
  meas j := by
    have he : (fun u => H.h u j) =
        fun u : Point => (H.A j (plane δ u.val)).re := by
      funext u
      simp [H.realResponse]
    rw [he]
    exact (Complex.continuous_re.comp ((H.A j).continuous.comp
      ((plane_continuous δ).comp continuous_subtype_val))).measurable
  bessel u := by
    have hp := H.pass (plane δ u.val)
    simp only [plane_energy,H.realResponse,Complex.norm_real,Real.norm_eq_abs,sq_abs] at hp
    exact hp
  amplitude := H.amplitude
  ell := H.ell
  normalizer := H.normalizer
  conv := exactConversion m hC
  net := H.net
  T u i := chebT (degree i) u.val
  Tmeas i := ((cheb_cont _).comp continuous_subtype_val).measurable
  Tmax u i := cheb_abs _ _
  target a := target_chebT m a
  truncation := H.truncation
  available _ := Or.inr ⟨_,network_born hm H,rfl⟩

theorem network_cost (H : SlitNetwork m δ C) (hm : 0 < m) (hd : Width δ)
    (ht : 0 < τ) (hC : 3 ≤ C) (hb : (259840*C*(2*C^4+C))^2 / m ≤ τ^2 / 2) :
    ∃ n, succeeds (slitBeta m) (repeated H.channel) τ n ∧
      (n:ℝ) ≤ (2*(16*(128*C^6)*(64960*C)^2)/τ^2+1)*qRate δ m := by
  obtain ⟨K⟩ := receiver_readout (realize_receiver H hm hC) hm hd (by linarith)
  have hc : 0 < C := by linarith
  have hq := q_pos hd m
  exact readout_count K ht (by positivity) (by unfold qRate; positivity) (q_rate_large hd m) hb

end Img.Proofs
