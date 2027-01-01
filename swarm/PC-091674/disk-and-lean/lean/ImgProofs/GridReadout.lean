import ImgProofs.Grid
import ImgProofs.Spectrum
import ImgProofs.Warp
import ImgProofs.Objects

noncomputable section
namespace Img.Proofs
open scoped InnerProductSpace
open MeasureTheory Real
variable {m : ℕ} {h q : ℝ} {Θ : Type} {M : Model Θ} {L : Mixtures Θ}

theorem born_cont (B : GridBasis m) (x : Option (Cell m)) (h q : ℝ) :
    Continuous (fun u => born B (gridState m h q u) x) := by
  have hc := grid_cont m h q
  cases x <;> simp only [born] <;> fun_prop

theorem grid_law (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (L : Mixtures Θ) (q : ℝ)
    (B : Fin (m+1) → GridBasis m) (a : Θ) (i : Fin (m+1)) :
    IsLaw (gridExperiment L h q B a i) := by
  let _ := L.prob a
  have hb (u : ℝ) := born_law (B i) (grid_norm hm hh hmh q u)
  constructor
  · intro x
    exact integral_nonneg (fun u => (hb u.val).nonneg x)
  · unfold gridExperiment
    rw [← object_sum L a _ (fun x u => born (B i) (gridState m h q u) x)
      (fun x => born_cont _ _ _ _)]
    simp only [fun u => (hb u).mass, Mixtures.integral,integral_const]
    simp

theorem grid_ev (L : Mixtures Θ) (h q : ℝ) (B : Fin (m+1) → GridBasis m)
    (a : Θ) (i : Fin (m+1)) (f : Option (Cell m) → ℝ) :
    ev (gridExperiment L h q B a i) f =
      L.integral a (fun u => ev (born (B i) (gridState m h q u)) f) := by
  simp only [ev, gridExperiment]
  rw [object_sum L a _ (fun x u => born (B i) (gridState m h q u) x * f x)
      (fun x => (born_cont (B i) x h q).mul continuous_const)]
  simp only [Mixtures.integral,integral_mul_const]

theorem grid_amp (hh : 0 < h) (hq : 0 < q) (hq' : q ≤ 1/4) {a : ℕ}
    (ha : a ≤ halfUp m) {u : ℝ} (hu : |u| ≤ 1) :
    ‖⟪gridMode m h q a,gridState m h q u⟫_ℂ‖ ≤ 1 := by
  rw [grid_overlap hh ha,Complex.norm_real,Real.norm_eq_abs,abs_mul,abs_pow]
  exact (mul_le_of_le_one_left (by positivity) (abs_sinc_le_one _)).trans
    (pow_le_one₀ (abs_nonneg _) (warp_unit hq hq' hu))

theorem spectral_grid (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (hq : 0 < q) (hq' : q ≤ 1/4) (ha : GridAccess M L m h q) :
    Nonempty (SpectralData M L h q m) := by
  let v := gridMode m h q
  let T := fun (i : Fin (m+1)) => pairOperator (v (i.val/2)) (v (halfUp i))
  have hd : Module.finrank ℂ (Pupil m) = gridSize m := finrank_euclideanSpace_fin
  choose B Y hY using fun i => spectral_basis (T i) (pair_symmetric _ _) hd
  refine ⟨⟨Option (Cell m), gridExperiment L h q B,grid_law hm hh hmh L q B,ha B,
    Y,fun j => ‖v j‖^2,fun j hj => (grid_mode_norm hh q hj).le,?_,?_⟩⟩
  · intro a i
    rw [grid_ev]
    apply congrArg (L.integral a)
    funext u
    apply Complex.ofReal_injective
    rw [(hY i (gridState m h q u)).1]
    have hl : i.val/2 ≤ halfUp m := by unfold halfUp; omega
    have hr : halfUp i ≤ halfUp m := by unfold halfUp; omega
    unfold T v
    rw [pair_mean _ _ _ (grid_overlap hh hl q u) (grid_overlap hh hr q u)]
    unfold aperture
    push_cast
    ring
  · intro a i
    let _ := L.prob a
    let c := (‖v (i.val/2)‖^2 + ‖v (halfUp i)‖^2)/2
    rw [grid_ev]
    unfold Mixtures.integral
    apply le_trans _ (show (∫ _ : Point, c ∂L.μ a) ≤ c by simp)
    refine integral_mono_of_nonneg (ae_of_all _ (fun u => ?_))
      (integrable_const c) (ae_of_all _ (fun u => ?_))
    · dsimp only [Pi.zero_apply]
      rw [(hY i _).2]
      exact sq_nonneg _
    · dsimp only [Pi.zero_apply]
      rw [(hY i _).2]
      exact pair_power (grid_amp hh hq hq' (by unfold halfUp; omega) (point_abs u))
        (grid_amp hh hq hq' (by unfold halfUp; omega) (point_abs u))

end Img.Proofs
