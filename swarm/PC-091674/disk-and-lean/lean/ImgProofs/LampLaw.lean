import ImgProofs.BrightMove
import ImgProofs.SpinScores

noncomputable section
namespace Img.Proofs
open Real
variable {k : ℕ} {I : Type} [Fintype I] {w : I → ℝ} {z : ℝ}

def twice (w : I → ℝ) (i : I × Bool) := w i.1 / 2

theorem twice_ev (w : I → ℝ) (f : I × Bool → ℝ) :
    ev (twice w) f = ∑ i, w i * ((f (i,true)+f (i,false))/2) := by
  rw [ev,Fintype.sum_prod_type]
  apply Finset.sum_congr rfl
  intro i _
  rw [Fintype.sum_bool]; unfold twice; ring

theorem twice_law (hw : IsLaw w) : IsLaw (twice w) := by
  refine ⟨fun i => div_nonneg (hw.nonneg _) (by norm_num),?_⟩
  rw [Fintype.sum_prod_type]
  apply Eq.trans _ hw.mass
  exact Finset.sum_congr rfl fun i _ => by rw [Fintype.sum_bool]; unfold twice; ring

def mixKicks (A : I → Spin k) (i : I × Bool) := if i.2 then A i.1 else idle k

def centerSpot : Source := spot ⟨0,by norm_num⟩

theorem spun_spot (w : I → ℝ) (U : I → Spin k) (δ : ℝ) :
    spun w U δ centerSpot = ∑ i, w i • brightInput ((U i).U (lamp k)) := by
  unfold spun
  refine Finset.sum_congr rfl fun i _ => congrArg (w i • ·) ?_
  funext B t
  simp only [pullSpin,centerSpot,spot,scene,Mixtures.integral,allObjects,MeasureTheory.integral_dirac,
    brightInput,bare,← lamp_center δ k,spin_synth]

theorem trio_average (hw : IsLaw w) (A : I → Spin k) (δ : ℝ) :
    ∑ i, w i • ∑ j, twice w j • trio ((A i).U (lamp k)) ((A j.1).U (lamp k)) =
      spun (twice w) (mixKicks A) δ centerSpot := by
  rw [spun_spot]
  let f (i) := brightInput ((A i).U (lamp k))
  let b := brightInput (lamp k)
  funext B t
  have he (i) :
      ev (twice w) (fun j => trio ((A i).U (lamp k)) ((A j.1).U (lamp k)) B t) =
        1/4*f i B t + 1/4*ev w (fun j => f j B t) + 1/2*b B t := by
    change ev (twice w) (fun j => 1/4*f i B t + 1/4*f j.1 B t + 1/2*b B t) = _
    rw [twice_ev]
    have hs (a b c : ℝ) : (a + b + c + (a + b + c))/2 = a+b+c := by ring
    simp only [hs]
    change ev w _ = _
    rw [ev_add,ev_add,ev_const hw,ev_const hw,ev_mul]
  simp only [Finset.sum_apply,Pi.smul_apply,smul_eq_mul]
  change ev w (fun i => ev (twice w) (fun j => trio ((A i).U _) ((A j.1).U _) B t)) =
    ev (twice w) (fun j => brightInput ((mixKicks A j).U (lamp k)) B t)
  simp_rw [he]
  rw [ev_add,ev_add,ev_mul,ev_const hw,ev_const hw,twice_ev]
  change _ = ev w (fun j => (f j B t + b B t)/2)
  rw [ev_div,ev_add,ev_const hw]; ring

theorem lamp_law (hw : IsLaw w) (v u : I → ModeSpace k) (hv : ∀ i, ‖v i‖ = 1)
    (hu : ∀ i, ‖u i‖ ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1/64) :
    ∃ U : I × Bool → Spin k, (∀ j, spinSize (U j)^2 ≤ z) ∧
      ∀ δ r : ℝ, Movement (spun (twice w) U δ centerSpot) 1 0 (lampCost r)
        (fun K => 2*r*√z * ∑ i, w i * evalOp (u i) (v i) (spinAverage (twice w) U K)) := by
  choose A hA hb ha using fun i => bright_kick (v i) (hv i) hz hz'
  let U := mixKicks A
  have H (i : I) (j : I × Bool) (r : ℝ) :
      Movement (trio ((A i).U (lamp k)) ((A j.1).U (lamp k))) 1 0 (lampCost r)
        (fun K => 2*r*√z * evalOp ((U j).U (u i)) ((U j).U (v i)) K) := by
    obtain ⟨b,hb,he⟩ := hb i
    have hd : ∃ d : ℂ, ‖d‖ ≤ 3 ∧ (U j).U (v i) =
        v i + d • ((A j.1).U (lamp k) - lamp k) := by
      unfold U mixKicks
      split
      · exact ha _ _ (hv i)
      exact ⟨0,by norm_num,by rw [zero_smul,add_zero]; rfl⟩
    obtain ⟨d,hd,hj⟩ := hd
    let s := (√z:ℂ)
    have hsd : ‖s*d‖ ≤ 3 := by
      rw [norm_mul]
      exact (mul_le_of_le_one_left (norm_nonneg _) (by unfold s; rw [Complex.norm_real,
        Real.norm_eq_abs,abs_of_nonneg (sqrt_nonneg _),sqrt_le_iff]; constructor <;> linarith)).trans hd
    have h1 : √z • (U j).U (v i) = b • (A i).U (lamp k) + (s*d) • (A j.1).U (lamp k) +
        (-(b+2*s+s*d)) • lamp k := by
      rw [← Complex.coe_smul,hj,smul_add,he,smul_smul,smul_sub,neg_smul,add_smul (b+_)]
      unfold s lamp
      abel
    have h2 : ‖(U j).U (u i)‖ ≤ 1 := ((U j).U.norm_map _).trans_le (hu i)
    have hl := trio_shift (x:=(A i).U (lamp k)) (y:=(A j.1).U (lamp k))
      (((A i).U.norm_map _).trans (axis_norm _))
      (((A j.1).U.norm_map _).trans (axis_norm _)) h2 hb hsd hz' r
    have heq (K : ModeOp k) : 2*r*√z * evalOp ((U j).U (u i)) ((U j).U (v i)) K =
        2*r * evalOp ((U j).U (u i)) (√z • (U j).U (v i)) K := by rw [eval_scale,mul_assoc]
    simp_rw [heq,h1]
    exact hl
  refine ⟨U,fun j => ?_,fun δ r => ?_⟩
  · unfold U mixKicks; split
    · exact hA _
    rw [idle_size]; simpa
  have he (K : ModeOp k) :
      2*r*√z * (∑ i, w i * evalOp (u i) (v i) (spinAverage (twice w) U K)) =
        ∑ i, w i * ∑ j, twice w j * (2*r*√z * evalOp ((U j).U (u i)) ((U j).U (v i)) K) := by
    simp only [spin_pair,Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  simp_rw [he]
  unfold U
  rw [← trio_average hw A]
  exact move_sum hw (fun i => move_sum (twice_law hw) (fun j => H i j r))

end Img.Proofs
