import ImgProofs.ModeSpace
import ImgProofs.HarmonicNetwork

noncomputable section
namespace Img.Proofs
variable {m j : ℕ} {δ C τ : ℝ}

theorem rotation_expansion (H : ModeSeries m δ C) (hj : j ≤ halfUp m) (u : Point) :
    HasSum (fun r => waveTerm δ j (H.e j) r u.val) (H.ell j * rotatedResponse m δ u j) := by
  simpa [Complex.mul_re,rotatedResponse] using (H.expansion j hj u).mapL Complex.reCLM

theorem rotation_real (H : ModeSeries m δ C) (u : Point) (j : ℕ) :
    modeTap (halfUp m) δ j (plane δ u.val) = ↑(rotatedResponse m δ u j) := by
  rw [mode_tap_apply]
  by_cases hj : j ≤ halfUp m
  · have he := (H.expansion j hj u).unique (Complex.hasSum_ofReal.mpr (rotation_expansion H hj u))
    rw [Complex.ofReal_mul] at he
    have hn : H.ell j ≠ 0 := fun hz => by have h := H.lower j hj; norm_num [hz] at h
    exact mul_left_cancel₀ (Complex.ofReal_ne_zero.mpr hn) he
  · simp [rotatedResponse,rotatedAmp,show ¬ j < halfUp m+1 by omega]

theorem rotation_bound (H : ModeSeries m δ C) (hd : Width δ) (hC : 30 ≤ C)
    (u : Point) (hj : j ≤ halfUp m) :
    rotatedResponse m δ u j ^ 2 ≤ (3*C)^2 * scale δ j ^ 2 := by
  have h := (wave_series_bound hd (H.coeff _ hj) (rotation_expansion H hj u) 0).1
  have hp := scale_pos hd.1 j
  have hc : 0 < C := by linarith
  have he : 0 < H.ell j := pos_of_mul_pos_right (by linarith [H.lower j hj] :
    0 < C * scale δ j * H.ell j) (by positivity)
  rw [abs_mul,abs_of_pos he] at h
  rw [← mul_pow,← sq_abs (rotatedResponse m δ u j)]
  apply pow_le_pow_left₀ (abs_nonneg _)
  apply le_of_mul_le_mul_left _ he
  linarith only [H.lower _ hj,h]

def specifiedModes (H : ModeSeries m δ C) (hd : Width δ) (hC : 30 ≤ C) :
    RotatedModes m δ (3*C) where
  A := modeTap (halfUp m) δ
  pass := modes_passive m δ
  h := rotatedResponse m δ
  realResponse := rotation_real H
  amplitude u _ hj := rotation_bound H hd hC u hj
  ell := H.ell
  normalizer j hj := (H.norm j hj).trans
    (div_le_div_of_nonneg_right (by linarith) (scale_pos hd.1 _).le)
  e := H.e
  coeff := H.coeff
  expansion _ hj := rotation_expansion H hj

theorem specified_network (H : ModeSeries m δ C) (hd : Width δ) (hC : 30 ≤ C) :
    ∃ N : SlitNetwork m δ (3*C), N.channel = rotatedChannel m δ ∧
      N.h = rotatedResponse m δ ∧ N.ell = H.ell ∧
      (∀ i, N.net.G i = rowMatrix (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))) := by
  exact ⟨harmonic_network (specifiedModes H hd hC) hd (by linarith),rfl,rfl,rfl,fun _ => rfl⟩

def enlarge_control (P : CholeskyControl m δ C) (hC : 30 ≤ C) :
    CholeskyControl m δ (3*C) where
  d := P.d
  early h hh := (P.early h hh).trans (by
    have hle : C ≤ 3*C := by linarith
    have hp : 0 < C := by linarith
    gcongr)
  late h hh := (P.late h hh).trans (by linarith)
  total := P.total
  series := P.series
  overlap := P.overlap
  range := P.range
  energy := by
    have he : 0 ≤ C * P.total := le_trans (by nlinarith [P.range.1,P.range.2]) P.energy
    linarith [P.energy]
  measurement := P.measurement

theorem specified_receiver (ht : Tolerance τ) (H : ModeInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ SpecifiedReceiver τ := by
  obtain ⟨C,hC,l,hl⟩ := H
  let B := 3*C
  have hB : 3 ≤ B := by unfold B; linarith
  have hp : 0 < B := by linarith
  constructor
  · apply (slit_receiver ht _).1
    refine ⟨B,hB,l,?_⟩
    intro m hm δ hd
    obtain ⟨⟨R⟩,⟨P⟩⟩ := hl m hm δ hd
    obtain ⟨N,_⟩ := specified_network R hd hC
    exact ⟨⟨N⟩,⟨enlarge_control P hC⟩⟩
  · have ht' := ht.1
    obtain ⟨k,hk⟩ := bias_cutoff ((259840*B*(2*B^4+B))^2) ht'
    let K := (2*(16*(128*B^6)*(64960*B)^2)/τ^2+1)
    have hk' : 0 < K := by unfold K; positivity
    refine ⟨K*(16*B^2),by positivity,max l k,?_⟩
    intro m hm δ hd
    obtain ⟨hm₁,hm₂⟩ := max_le_iff.mp hm
    obtain ⟨⟨R⟩,⟨P⟩⟩ := hl m hm₁ δ hd
    obtain ⟨N,he,_⟩ := specified_network R hd hC
    obtain ⟨hs,hq,hn,hu⟩ := network_comparison N (enlarge_control P hC)
      (hk m hm₂).1 hd ht hB (hk m hm₂).2
    rw [← he]
    refine ⟨ports_card _,network_born (hk m hm₂).1 N,hs,hn,hu.trans ?_⟩
    rw [mul_assoc K]
    apply mul_le_mul_of_nonneg_left _ hk'.le
    rw [one_div,inv_mul_eq_div,div_le_iff₀ (by positivity),mul_comm _ (16*(3*C)^2)] at hq
    exact hq

theorem specified_counts (ht : Tolerance τ) (Q : ModeInputs) (D : SharpCameraInputs) :
    SlitCounts τ ∧ SpecifiedReceiver τ := by
  obtain ⟨hq,hn⟩ := specified_receiver ht Q
  exact ⟨⟨hq,slit_camera ht D⟩,hn⟩

end Img.Proofs
