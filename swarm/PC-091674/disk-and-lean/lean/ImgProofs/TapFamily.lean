import ImgProofs.ScoreCompression

noncomputable section
namespace Img.Proofs
open MeasureTheory Real Filter
open scoped Topology InnerProductSpace
variable {k : ℕ} {Y : Type} [Fintype Y] {B : Effects Point Y} {δ : ℝ}

theorem effect_spectrum (h : POVM uniformSlit B) (y : Y) (k : ℕ) :
    ∃ (E : ModeBasis k) (f : Fin (k+1) → ℝ), (∀ i, 0 ≤ f i) ∧
      ∀ x, B y (legSynth x) (legSynth x) = ∑ i, f i * ‖⟪E i,x⟫_ℂ‖^2 := by
  classical
  obtain ⟨K,hK,he⟩ := score_hermitian h (fun a => if a=y then 1 else 0) k
  obtain ⟨E,g,hg⟩ := spectral_basis K hK finrank_euclideanSpace_fin
  have h0 : g none = 0 := by
    have hs := (hg 0).1
    simpa [ev,born,Fintype.sum_option] using hs
  have hh (x) : B y (legSynth x) (legSynth x) = ∑ i, g (some i)*‖⟪E i,x⟫_ℂ‖^2 := by
    have hl := he x x
    simp only [mul_ite,mul_one,mul_zero,Finset.sum_ite_eq',Finset.mem_univ,ite_true] at hl
    rw [hK x x,← (hg x).1,Complex.ofReal_re,ev,Fintype.sum_option,h0,mul_zero,zero_add] at hl
    exact hl.symm.trans (Finset.sum_congr rfl fun i _ => mul_comm _ _)
  refine ⟨E,fun i => g (some i),fun i => ?_,hh⟩
  have hp := h.pos y (legSynth (E i))
  rw [hh] at hp
  simpa [orthonormal_iff_ite.mp E.orthonormal,apply_ite norm,ite_pow] using hp

theorem effect_taps (h : POVM uniformSlit B) (k : ℕ) :
    ∃ F : Y → Fin (k+1) → Tap, ∀ v : Beam Point, ∀ y,
      ∑ i, ‖F y i v‖^2 = B y (legSynth (legProject k v)) (legSynth (legProject k v)) := by
  choose E f hp hf using fun y => effect_spectrum h y k
  let F (y : Y) (i) : Tap :=
    (↑(√(f y i)) : ℂ) • (innerSL ℂ (E y i)).comp (legMap k)
  refine ⟨F,fun v y => ?_⟩
  rw [hf]
  refine Finset.sum_congr rfl fun i _ => ?_
  change ‖(↑(√(f y i)) : ℂ)*⟪E y i,legProject k v⟫_ℂ‖^2 = _
  rw [norm_mul,Complex.norm_real,norm_eq_abs,abs_of_nonneg (sqrt_nonneg _),mul_pow,sq_sqrt (hp y i)]

theorem tap_energy (k : ℕ) (v : Beam Point) :
    (∫ t, ‖legSynth (legProject k v) t‖^2 ∂uniformSlit) ≤ ∫ t, ‖v t‖^2 ∂uniformSlit := by
  rw [synth_energy,← PiLp.norm_sq_eq_of_L2]
  exact leg_bessel k _

theorem tap_convergence (h : POVM uniformSlit B) (hd : Width δ) (u : Point) (y : Y) :
    Tendsto (fun k => B y (legSynth (projected k δ u.val)) (legSynth (projected k δ u.val)))
      atTop (𝓝 (B y (plane δ u.val) (plane δ u.val))) := by
  classical
  let v := plane δ u.val
  let w (k) := legSynth (projected k δ u.val)
  have ht : Tendsto (fun k : ℕ => (1/4:ℝ)^(k+1)) atTop (𝓝 0) :=
    (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)).comp
      (tendsto_add_atTop_nat 1)
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [ht.eventually (gt_mem_nhds (show 0 < ε/8 by positivity))] with k hk
  have hh := score_difference h (fun a => if a=y then 1 else 0)
    (by intro a; split <;> norm_num) v (w k)
  simp only [mul_ite,mul_one,mul_zero,Finset.sum_ite_eq',Finset.mem_univ,ite_true] at hh
  have hv : ‖fieldL2 v‖ = 1 :=
    (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp (by rw [field_energy,plane_energy,one_pow])
  have hw : ‖fieldL2 (w k)‖ ≤ 1 := by
    apply le_of_sq_le_sq _ zero_le_one
    rw [one_pow,field_energy]
    exact (tap_energy k v).trans_eq (plane_energy _ _)
  have hp : ‖fieldL2 v - fieldL2 (w k)‖ ≤ 4*(1/4)^(k+1) :=
    (projection_error k hd u).trans (mul_le_mul_of_nonneg_left ((div_le_self (pow_nonneg hd.1.le _)
      (by exact_mod_cast Nat.factorial_pos _)).trans (pow_le_pow_left₀ hd.1.le hd.2 _)) (by norm_num))
  rw [Real.dist_eq,abs_sub_comm]
  apply hh.trans_lt
  exact (mul_le_mul hp (show ‖fieldL2 v‖+‖fieldL2 (w k)‖ ≤ 2 by linarith)
    (by positivity) (by positivity)).trans_lt (by linarith only [hk])

end Img.Proofs
