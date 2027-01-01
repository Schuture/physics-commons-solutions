import ImgProofs.WaveTail
import ImgProofs.OpticalCounts

noncomputable section
namespace Img.Proofs
variable {m : ℕ} {δ C τ : ℝ}

def harmonic_net (H : RotatedModes m δ C) (hd : Width δ) : Electronics m where
  G i := rowMatrix (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))
  baseline i := rowOffset (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))
  rows i := harmonic_rows _ hd (H.coeff _ (by unfold halfUp degree; omega))
    (H.coeff _ (mode_le i))
  parity i j := harmonic_parity _ _ i j _ _

def harmonic_network (H : RotatedModes m δ C) (hd : Width δ) (hC : 30 ≤ C) :
    SlitNetwork m δ C where
  A := H.A
  pass := H.pass
  h := H.h
  realResponse := H.realResponse
  amplitude := H.amplitude
  ell := H.ell
  normalizer := H.normalizer
  net := harmonic_net H hd
  truncation u i := by
    have hr := row_trunc H hd u i
    have hc := finite_row_approx (halfUp m) hd (i:=i)
      (H.coeff _ (by unfold halfUp degree; omega)) (H.coeff _ (mode_le i)) u.val
    have ho : 0 ≤ omitted δ i := (scale_pos hd.1 _).le
    simp only [Pi.sub_apply,harmonic_net,act]
    rw [abs_le] at hr hc ⊢
    constructor <;> linarith only [ho,hr,hc,mul_le_mul_of_nonneg_right hC ho]

theorem harmonic_calibration (H : RotatedModes m δ C) (hd : Width δ) (hC : 30 ≤ C) :
    ∃ R : SlitNetwork m δ C, R.A = H.A ∧ R.h = H.h ∧ R.ell = H.ell ∧
      (∀ i, R.net.G i = rowMatrix (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))) ∧
      (∀ i, R.net.baseline i = rowOffset (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))) := by
  exact ⟨harmonic_network H hd hC,rfl,rfl,rfl,fun _ => rfl,fun _ => rfl⟩

theorem harmonic_inputs (H : HarmonicInputs) : NetworkInputs := by
  obtain ⟨C,hC,k,hk⟩ := H
  refine ⟨C,by linarith,k,fun m hm δ hd => ?_⟩
  obtain ⟨⟨R⟩,P⟩ := hk m hm δ hd
  exact ⟨⟨harmonic_network R hd hC⟩,P⟩

theorem harmonic_receiver (ht : Tolerance τ) (H : HarmonicInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ NetworkLaw τ := by
  exact slit_receiver ht (harmonic_inputs H)

theorem harmonic_counts (ht : Tolerance τ) (Q : HarmonicInputs) (D : SharpCameraInputs) :
    SlitCounts τ ∧ NetworkLaw τ := by
  exact ⟨optical_counts ht (harmonic_inputs Q) D,(harmonic_receiver ht Q).2⟩

end Img.Proofs
