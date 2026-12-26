import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic
open Finset
open scoped BigOperators
namespace Pressure.Paths
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {ι G : Type*} [Fintype ι] [AddCommGroup G]

/- Short path estimates for (P10), (P11). No probabilistic hypotheses.
   The weights include a measure factor for each independent transfer. -/
def E (w f : ι → ℝ) := ∑ i, w i * f i

lemma E_le {w f g : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (h : ∀ i, f i ≤ g i) :
    E w f ≤ E w g :=
  sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (h i) (hw i))

lemma E_nonneg {w f : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (h : ∀ i, 0 ≤ f i) :
    0 ≤ E w f :=
  sum_nonneg (fun i _ => mul_nonneg (hw i) (h i))

lemma E_swap (w v : ι → ℝ) (f : ι → ι → ℝ) :
    E w (fun i => E v (fun j => f i j)) = E v (fun j => E w (fun i => f i j)) := by
  simp only [E, Finset.mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => mul_left_comm _ _ _

lemma E_const_mul (w : ι → ℝ) (c : ℝ) (f : ι → ℝ) :
    E w (fun i => c * f i) = c * E w f := by
  rw [E, E, Finset.mul_sum]
  exact sum_congr rfl (fun i _ => mul_left_comm _ _ _)

lemma E_mul_const (w : ι → ℝ) (c : ℝ) (f : ι → ℝ) :
    E w (fun i => f i * c) = E w f * c := by
  rw [E, E, Finset.sum_mul]
  exact sum_congr rfl (fun i _ => (mul_assoc _ _ _).symm)

lemma E_step {w f g : ι → ℝ} {c t : ℝ} (hw : ∀ i, 0 ≤ w i)
    (h : ∀ i, f i ≤ g i * c) (hg : E w g ≤ t) (hc : 0 ≤ c) :
    E w f ≤ t * c :=
  (E_le hw h).trans (by rw [E_mul_const]; exact mul_le_mul_of_nonneg_right hg hc)

structure Row (q : ι → G) (w : ι → ℝ) (F : G → ℝ) (s l : ℝ) : Prop where
  pos : ∀ x, 0 ≤ F x
  bound : ∀ x, F x ≤ s
  posL : 0 ≤ l
  plus : ∀ x, E w (fun i => F (x + q i)) ≤ l
  minus : ∀ x, E w (fun i => F (x - q i)) ≤ l

lemma Row.posS {q : ι → G} {w : ι → ℝ} {F : G → ℝ} {s l : ℝ}
    (h : Row q w F s l) : 0 ≤ s :=
  (h.pos 0).trans (h.bound 0)

def leftShift (a : Bool) (x : G) := if a then x else 0
def rightShift (a : Bool) (x : G) := if a then 0 else -x

def path2 (q : ι → G) (w v : ι → ℝ) (F H J : G → ℝ) (a b : Bool) (x : G) :=
  E w fun i => E v fun j =>
    F (x + leftShift a (q i) + leftShift b (q j)) *
    H (x + rightShift a (q i) + leftShift b (q j)) *
    J (x + rightShift a (q i) + rightShift b (q j))

variable {q : ι → G} {w v : ι → ℝ} {F H J : G → ℝ} {s t u f h j h' j' f' : ℝ}

lemma add_comm_sub_helper (x z y : G) : x - y + z = x + z - y := by abel

/-- Four exact choices of rows for the mixed transfer estimate (P11). -/
theorem path2_mixed (hw : ∀ i, 0 ≤ w i) (hv : ∀ i, 0 ≤ v i)
    (hF : Row q w F s f) (hH : Row q w H t h) (hJ : Row q w J u j)
    (hF' : Row q v F s f') (hH' : Row q v H t h') (hJ' : Row q v J u j')
    (x : G) (a b : Bool) :
    path2 q w v F H J a b x ≤
    match a,b with
    | false,false => s * h * j'
    | false,true => f' * h * u
    | true,false => f * t * j'
    | true,true => f * h' * u := by
  have ht := hF.posS
  have ht' := hH.posS
  have hu := hJ.posS
  have hp := hF.posL
  have hp' := hH.posL
  have hu' := hJ'.posL
  cases a <;> cases b <;>
    simp only [path2, leftShift, rightShift, Bool.false_eq_true, if_false, if_true, add_zero,
      ← sub_eq_add_neg]
  · refine le_trans ?_ (show h * (s * j') ≤ s * h * j' by exact le_of_eq (by ring))
    refine E_step hw ?_ (hH.minus x) (by positivity)
    intro i
    rw [E_const_mul]
    have hi := mul_le_mul (hF.bound x) (hJ'.minus (x - q i))
      (E_nonneg hv fun _ => hJ.pos _) ht
    exact (show F x * H (x - q i) * E v (fun k => J (x - q i - q k)) =
      H (x - q i) * (F x * E v (fun k => J (x - q i - q k))) by ring).le.trans
      (mul_le_mul_of_nonneg_left hi (hH.pos _))
  · rw [E_swap]
    refine le_trans ?_ (show f' * (h * u) ≤ f' * h * u by exact le_of_eq (by ring))
    refine E_step hv ?_ (hF'.plus x) (by positivity)
    intro k
    simp_rw [add_comm_sub_helper x (q k), mul_assoc]
    rw [E_const_mul]
    exact mul_le_mul_of_nonneg_left
      (E_step hw (fun i => mul_le_mul_of_nonneg_left (hJ.bound _) (hH.pos _))
        (hH.minus (x+q k)) hu) (hF.pos _)
  · refine le_trans ?_ (show f * (t * j') ≤ f * t * j' by exact le_of_eq (by ring))
    refine E_step hw ?_ (hF.plus x) (by positivity)
    intro i
    simp_rw [mul_assoc]
    rw [E_const_mul, E_const_mul]
    exact mul_le_mul_of_nonneg_left
      (mul_le_mul (hH.bound _) (hJ'.minus x) (E_nonneg hv fun _ => hJ.pos _) ht')
      (hF.pos _)
  · rw [E_swap]
    refine le_trans ?_ (show h' * (f * u) ≤ f * h' * u by exact le_of_eq (by ring))
    refine E_step hv ?_ (hH'.plus x) (by positivity)
    intro k
    simp_rw [add_right_comm x _ (q k)]
    rw [E_mul_const, E_mul_const]
    have hi := mul_le_mul (hF.plus (x + q k)) (hJ.bound x) (hJ.pos _) hp
    have hj := mul_le_mul_of_nonneg_left hi (hH.pos (x + q k))
    exact le_trans (le_of_eq (by ring)) hj


/-- Use one transfer measure and dominate all three suprema by the same
    multiple of the corresponding convolution bounds. -/
theorem path2_bound {B : ℝ} (hw : ∀ i, 0 ≤ w i)
    (hF : Row q w F (B*f) f) (hH : Row q w H (B*h) h)
    (hJ : Row q w J (B*j) j) (x : G) (a b : Bool) :
    path2 q w w F H J a b x ≤ B * f * h * j := by
  refine (path2_mixed hw hw hF hH hJ hF hH hJ x a b).trans ?_
  cases a <;> cases b <;> exact le_of_eq (by simp only <;> ring)

#print axioms Pressure.Paths.path2_mixed
#print axioms Pressure.Paths.path2_bound

end
end Pressure.Paths

