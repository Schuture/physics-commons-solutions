import PathTwo
open Finset
open scoped BigOperators
namespace Pressure.Paths
noncomputable section
set_option maxHeartbeats 1600000
set_option maxRecDepth 5000
variable {ι G : Type*} [Fintype ι] [AddCommGroup G]

/- The length three case of (P10) for every grouping of tensor indices. -/
def path3 (q : ι → G) (w : ι → ℝ) (F H J P : G → ℝ) (a b c : Bool) (x : G) :=
  E w fun i => E w fun j => E w fun k =>
    F (x + leftShift a (q i) + leftShift b (q j) + leftShift c (q k)) *
    H (x + rightShift a (q i) + leftShift b (q j) + leftShift c (q k)) *
    J (x + rightShift a (q i) + rightShift b (q j) + leftShift c (q k)) *
    P (x + rightShift a (q i) + rightShift b (q j) + rightShift c (q k))

variable {q : ι → G} {w : ι → ℝ} {F H J P : G → ℝ} {B f h t p : ℝ}

lemma E_last (w : ι → ℝ) (U : ι → ι → ι → ℝ) :
    E w (fun i => E w (fun j => E w (fun k => U i j k))) =
      E w (fun k => E w (fun i => E w (fun j => U i j k))) := by
  symm
  rw [E_swap]
  congr 1
  funext i
  rw [E_swap]

theorem path3_bound (hw : ∀ i, 0 ≤ w i)
    (hF : Row q w F (B*f) f) (hH : Row q w H (B*h) h)
    (hJ : Row q w J (B*t) t) (hP : Row q w P (B*p) p)
    (x : G) (a b c : Bool) :
    path3 q w F H J P a b c x ≤ B * f * h * t * p := by
  have h₁ := hF.posL
  have h₂ := hH.posL
  have h₃ := hJ.posL
  have h₄ := hP.posL
  have ht := hJ.posS
  have hh := hH.posS
  by_cases ha : a = true
  · subst a
    refine le_trans ?_ (le_trans
      (mul_le_mul_of_nonneg_left (path2_bound hw hH hJ hP x b c) h₁) (le_of_eq (by ring)))
    rw [path3, E_swap, path2, ← E_const_mul]
    apply E_le hw
    intro i
    rw [E_swap, ← E_const_mul]
    apply E_le hw
    intro j
    refine E_step hw ?_ (hF.plus (x+leftShift b (q i)+leftShift c (q j))) ?_
    · intro k
      simp only [leftShift, rightShift, if_true, add_zero]
      rw [show x+q k+(if b then q i else 0)+(if c then q j else 0) =
        x+(if b then q i else 0)+(if c then q j else 0)+q k by abel]
      exact le_of_eq (by ring)
    · exact mul_nonneg (mul_nonneg (hH.pos _) (hJ.pos _)) (hP.pos _)
  by_cases hc : c = false
  · subst c
    refine le_trans ?_ (mul_le_mul_of_nonneg_right (path2_bound hw hF hH hJ x a b) h₄)
    rw [path2, ← E_mul_const]
    apply E_le hw
    intro i
    rw [← E_mul_const]
    apply E_le hw
    intro j
    simp only [leftShift, rightShift, Bool.false_eq_true, if_false, add_zero, E_const_mul]
    apply mul_le_mul_of_nonneg_left _ (mul_nonneg (mul_nonneg (hF.pos _) (hH.pos _)) (hJ.pos _))
    simp_rw [← sub_eq_add_neg]
    exact hP.minus _
  have ha' : a = false := by cases a <;> simp_all
  have hc' : c = true := by cases c <;> simp_all
  subst a c
  cases b <;> simp only [path3, leftShift, rightShift, Bool.false_eq_true,
    if_false, if_true, add_zero, ← sub_eq_add_neg]
  · -- 001. Omit J and integrate the middle transfer against P.
    rw [E_last]
    refine le_trans ?_ (show f * (h * (B*t*p)) ≤ _ by exact le_of_eq (by ring))
    refine E_step hw ?_ (hF.plus x) (by positivity)
    intro k
    let fk := F (x + q k)
    have hf : 0 ≤ fk := hF.pos _
    refine le_trans ?_ (show h * (fk * (B*t*p)) ≤ _ by unfold fk; exact le_of_eq (by ring))
    refine E_step hw ?_ (hH.minus (x+q k)) (by positivity)
    intro i
    rw [add_comm_sub_helper x (q k) (q i)]
    let hi := H (x+q k-q i)
    have hi0 : 0 ≤ hi := hH.pos _
    refine le_trans ?_ (show p * (fk*hi*(B*t)) ≤ _ by unfold fk hi; exact le_of_eq (by ring))
    refine E_step hw ?_ (hP.minus (x-q i)) (by positivity)
    intro j
    rw [mul_comm _ (P _)]
    exact mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_left (hJ.bound _) (mul_nonneg hf hi0)) (hP.pos _)
  · -- 011. Omit H and integrate the middle transfer against F.
    refine le_trans ?_ (show p * (t * (B*h*f)) ≤ _ by exact le_of_eq (by ring))
    refine E_step hw ?_ (hP.minus x) (by positivity)
    intro i
    rw [E_swap]
    let pi := P (x-q i)
    have hpi : 0 ≤ pi := hP.pos _
    refine le_trans ?_ (show t * (pi * (B*h*f)) ≤ _ by unfold pi; exact le_of_eq (by ring))
    refine E_step hw ?_ (hJ.plus (x-q i)) (by positivity)
    intro k
    let jk := J (x-q i+q k)
    have hjk : 0 ≤ jk := hJ.pos _
    refine le_trans ?_ (show f * (pi*jk*(B*h)) ≤ _ by unfold pi jk; exact le_of_eq (by ring))
    refine E_step hw ?_ (hF.plus (x+q k)) (by positivity)
    intro j
    rw [add_right_comm x (q j) (q k)]
    have hle := mul_le_mul_of_nonneg_left (hH.bound (x-q i+q j+q k))
      (mul_nonneg (hF.pos (x+q k+q j)) (mul_nonneg hpi hjk))
    unfold pi jk at hle
    linarith

#print axioms Pressure.Paths.path3_bound
end
end Pressure.Paths

