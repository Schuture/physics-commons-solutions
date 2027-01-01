import ImgDefs.Schedule
import ImgProofs.Born
import ImgProofs.LeakageDevice
import ImgProofs.Dark

noncomputable section
namespace Img.Proofs
open Real
variable {δ z N e : ℝ} {a b : Source} {B : Batch} {S : Schedule}

def recordProb (r : Rates) (B : Batch) (x : B.Record) := ∏ y, poisson (r B y) (x y)
def midRate (a b : Source) (z : ℝ) : Rates :=
  fun B y => √(Batch.rate a z B y) * √(Batch.rate b z B y)
def batchDiff (a b : Source) (z : ℝ) (B : Batch) :=
  ∑ y, (√(Batch.rate a z B y)-√(Batch.rate b z B y))^2

theorem batch_nn (h : B.Ready δ) (hz : 0 ≤ z) (a : Source) (y : B.Index) :
    0 ≤ Batch.rate a z B y := by
  exact mul_nonneg (h y.1).1 (add_nonneg ((single_valid (h y.1).2 a).nonneg _) hz)

theorem batch_law {r : Rates} (hr : ∀ y, 0 ≤ r B y) : DiscreteLaw (recordProb r B) :=
  (centered_family B.Index _ _ _ (fun y => poisson_centered (hr y) 0)).law

theorem schedule_law (h : S.Permitted δ N) {r : Rates} (hr : ∀ B : Batch, B.Ready δ →
    ∀ y, 0 ≤ r B y) : DiscreteLaw (S.weight r) := by
  induction S generalizing N with
  | stop =>
    change DiscreteLaw (fun _ : Unit => (1:ℝ))
    exact ⟨fun _ => by norm_num,by simp⟩
  | run B go ih =>
    rw [Schedule.Permitted] at h
    exact discrete_branch (batch_law (r:=r) (hr _ h.1)) (fun x => ih x (h.2.2 x))

theorem batch_root (h : B.Ready δ) (hz : 0 ≤ z) (a b : Source) (x : B.Record) :
    √(recordProb (Batch.rate a z) B x) * √(recordProb (Batch.rate b z) B x) =
      exp (-batchDiff a b z B / 2) * recordProb (midRate a b z) B x := by
  simp only [recordProb,Real.sqrt_prod _ (fun y _ =>
      (poisson_law (batch_nn h hz _ y)).nonneg (x y)),← Finset.prod_mul_distrib,
    poisson_root (batch_nn h hz _ _) (batch_nn h hz _ _)]
  rw [Finset.prod_mul_distrib,← Real.exp_sum]
  simp only [batchDiff,midRate,← Finset.sum_div,Finset.sum_neg_distrib]

def SingleDark (δ z e : ℝ) (a b : Source) :=
  ∀ F : Experiment Source, BornSingle δ F → darkDistance (F.p a) (F.p b) z ≤ e

theorem batch_bound (h : B.Ready δ) (H : SingleDark δ z e a b) :
    batchDiff a b z B ≤ e * B.cost := by
  rw [batchDiff,Fintype.sum_sigma,Batch.cost,Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  simp only [Batch.rate]
  rw [poisson_array _ _ (h i).1 z,mul_comm (e)]
  exact mul_le_mul_of_nonneg_left (H _ (h i).2) (h i).1

end Img.Proofs
