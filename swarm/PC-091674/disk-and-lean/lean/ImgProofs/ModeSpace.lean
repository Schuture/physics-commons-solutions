import ImgDefs.Rotation
import ImgProofs.LegendreOrtho

noncomputable section
namespace Img.Proofs
open MeasureTheory
open scoped InnerProductSpace ComplexConjugate
attribute [local instance] slit_probability

def legField (i : ℕ) : Beam Point :=
  ⟨phasedLeg i,(Complex.continuous_ofReal.comp
    ((legCoord_cont i).comp continuous_subtype_val)).mul continuous_const⟩

def fieldL2 := ContinuousMap.toLp (E:=ℂ) 2 uniformSlit ℂ

theorem field_inner (v w : Beam Point) :
    ⟪fieldL2 v, fieldL2 w⟫_ℂ = ∫ t, ⟪v t,w t⟫_ℂ ∂uniformSlit := by
  have he (u : Beam Point) : fieldL2 u =ᵐ[uniformSlit] ⇑u :=
    ContinuousMap.coeFn_toLp uniformSlit u
  rw [L2.inner_def]
  apply integral_congr_ae
  filter_upwards [he v,he w] with t hv hw
  rw [hv,hw]

theorem field_energy (v : Beam Point) :
    ‖fieldL2 v‖ ^ 2 = ∫ t, ‖v t‖^2 ∂uniformSlit := by
  have h := field_inner v v
  simp only [inner_self_eq_norm_sq_to_K] at h
  apply Complex.ofReal_injective
  rw [← integral_complex_ofReal]
  simpa only [Complex.ofReal_pow] using! h

theorem phased_orth (k : ℕ) : Orthonormal ℂ
    (fun i : Fin (k+1) => fieldL2 (legField i)) := by
  rw [orthonormal_iff_ite]
  intro i j
  have he (t : Point) : ⟪legField i t,legField j t⟫_ℂ =
      (↑(legCoord i t.val * legCoord j t.val):ℂ) *
        ⟪(-Complex.I)^i.val,(-Complex.I)^j.val⟫_ℂ := by
    change ⟪(legCoord i t.val:ℂ) • (-Complex.I)^i.val,
      (legCoord j t.val:ℂ) • (-Complex.I)^j.val⟫_ℂ = _
    rw [inner_smul_left,inner_smul_right,Complex.conj_ofReal,Complex.ofReal_mul,mul_assoc]
  rw [field_inner]
  simp only [he,integral_mul_const,integral_complex_ofReal,uniform_pair]
  by_cases h : i=j
  · subst j
    simp [inner_self_eq_norm_sq_to_K,norm_pow]
  · simp [Ne.symm,show i.val ≠ j.val from fun he => h (Fin.ext he),h]

theorem proj_leg_inner (k : ℕ) (v : Beam Point) (i : Fin (k+1)) :
    legProject k v i = ⟪fieldL2 (legField i),fieldL2 v⟫_ℂ :=
  (field_inner (legField i) v).symm

theorem leg_bessel (k : ℕ) (v : Beam Point) :
    ‖legProject k v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit := by
  rw [← field_energy,PiLp.norm_sq_eq_of_L2]
  simp only [proj_leg_inner]
  exact (phased_orth k).sum_inner_products_le _

def legMap (k : ℕ) : Beam Point →L[ℂ] ModeSpace k :=
  let L : Beam Point →ₗ[ℂ] ModeSpace k :=
    { toFun := legProject k
      map_add' := by
        intro v w
        ext i
        simp only [PiLp.add_apply,proj_leg_inner,map_add,inner_add_right]
      map_smul' := by
        intro c v
        ext i
        simp only [PiLp.smul_apply,proj_leg_inner,map_smul,inner_smul_right,
          RingHom.id_apply,smul_eq_mul] }
  L.mkContinuous 1 fun v => by
    rw [one_mul]
    exact le_of_sq_le_sq ((leg_bessel k v).trans (energy_bound v)) (norm_nonneg _)

theorem leg_proj_cont (k : ℕ) : Continuous (legProject k) := (legMap k).continuous

theorem rotation_orth (k : ℕ) (δ : ℝ) {i j : Fin (k+1)} (h : i < j) :
    ⟪rotatedBasis k δ j,slitColumn k δ i⟫_ℂ = 0 :=
  InnerProductSpace.gramSchmidtOrthonormalBasis_inv_triangular _ _ h

def modeTap (k : ℕ) (δ : ℝ) (j : ℕ) : Tap :=
  if hj : j < k+1 then
    (innerSL ℂ (rotatedBasis k δ ⟨j,hj⟩)).comp (legMap k)
  else 0

theorem mode_tap_apply (k : ℕ) (δ : ℝ) (j : ℕ) (v : Beam Point) :
    modeTap k δ j v = rotatedAmp k δ j v := by
  unfold modeTap rotatedAmp
  split <;> rfl

theorem modes_passive (m : ℕ) (δ : ℝ) : Passive m (modeTap (halfUp m) δ) := by
  intro v
  let k := halfUp m
  rw [← Fin.sum_univ_eq_sum_range (fun i => ‖modeTap k δ i v‖^2) (k+1)]
  have he (i : Fin (k+1)) :
      modeTap k δ i v = ⟪rotatedBasis k δ i,legProject k v⟫_ℂ := by
    rw [mode_tap_apply,rotatedAmp,dite_eq_left i.isLt]
  simp only [he,(rotatedBasis k δ).sum_sq_norm_inner_right]
  exact leg_bessel k v

end Img.Proofs
