import ImgProofs.MomentLimit
import ImgProofs.SignalSums

noncomputable section
namespace Img.Proofs
open Real
variable {m k : ℕ} {δ : ℝ} {A : Square m}

theorem reflect_sum (F : Fin m → ModeSpace k) :
    reflectMode (∑ j, F j) = ∑ j, reflectMode (F j) := by
  suffices ∀ s : Finset (Fin m), reflectMode (∑ j ∈ s, F j) = ∑ j ∈ s, reflectMode (F j) from
    this _
  intro s
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    ext i
    simp [reflectMode]
  | @insert a s ha ih =>
    rw [Finset.sum_insert ha,Finset.sum_insert ha,reflect_add,ih]

theorem assembly_parity (S : BalancedSignals m δ) (hp : IsParity A) (i : Fin m) (c : ℝ) :
    modeParity (assembly S A i c) (degree i) := by
  intro x
  simp only [assembly,LinearMap.smul_apply,LinearMap.sum_apply,reflect_smul,reflect_sum]
  rw [smul_comm ((-1:ℂ)^degree i)]
  apply congrArg ((c:ℂ) • ·)
  rw [Finset.smul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  by_cases h : i.val%2 = j.val%2
  · rw [S.parity j x,sign_parity (a:=degree i) (b:=degree j) (by unfold degree; omega),
      smul_comm]
  simp [hp i j h]

theorem inverse_entry {G : Square m} (hA : inversePair G A) (i j : Fin m) :
    ∑ l, A i l * G l j = if i=j then 1 else 0 := by
  let v : Vec m := fun l => if l=j then 1 else 0
  have h (l : Fin m) : act G v l = G l j := by simp [act,dot,v]
  have he := congrFun (hA.1 v) i
  change (∑ l, A i l * act G v l) = _ at he
  simp only [h] at he
  exact he

theorem extract_assembly (S : BalancedSignals m δ) (hA : inversePair (exactRows S) A)
    (i j : Fin m) (c : ℝ) :
    extractSlot δ j (signal (assembly S A i c) δ) = c * (if i=j then 1 else 0) := by
  have he : signal (assembly S A i c) δ =
      fun u => c * ∑ l, A i l * signal (S.L l) δ u := funext (assembly_signal S A i c)
  rw [he,extract_mul δ j c (fun u => ∑ l, A i l * signal (S.L l) δ u),
    extract_sum δ j _ (fun l u => A i l * signal (S.L l) δ u)
      (fun l => continuous_const.mul (signal_cont _ _)),← inverse_entry hA i j]
  exact congrArg (c * ·) (Finset.sum_congr rfl (fun l _ =>
    extract_mul δ j (A i l) (signal (S.L l) δ)))

theorem assembly_feasible (hd : Width δ) (S : BalancedSignals m δ)
    (hA : inversePair (exactRows S) A) (hp : IsParity A) (i : Fin m) (hi : degree i = m) :
    feasible m δ (assembly S A i (√2/qScale δ m)) := by
  refine ⟨assembly_symm _ _ _ _,by simpa only [hi] using assembly_parity S hp i (√2/qScale δ m),fun j hj hj' => ?_⟩
  let l : Fin m := ⟨j-1,by omega⟩
  have hl : degree l = j := by unfold degree l; simp; omega
  have he := extract_assembly S hA i l (√2/qScale δ m)
  unfold extractSlot at he
  rw [hl] at he
  have hu : 0 < √2/scale δ (mode l) := div_pos (by norm_num) (scale_pos hd.1 _)
  apply mul_left_cancel₀ hu.ne'
  apply he.trans
  by_cases h : i=l
  · have he' : j=m := hl.symm.trans (h ▸ hi)
    rw [ite_eq_left h,ite_eq_left he',mode,hl,he']
    rfl
  have hm : j ≠ m := by
    intro hjm
    apply h
    exact Fin.ext (by unfold degree at hi hl; omega)
  rw [ite_eq_right h,ite_eq_right hm,mul_zero,mul_zero]

theorem balanced_feasible (hm : 0 < m) (hd : Width δ) :
    ∃ K, feasible m δ K ∧ shotNorm K δ ≤ √2/qScale δ m * (8*90^3) ∧
      opNorm K ≤ √2/qScale δ m * (8*90^2 / scale δ (m/2)) := by
  obtain ⟨S⟩ := balanced_signals hd m
  obtain ⟨A,hA,hr,hp⟩ := exact_stable hd S
  let i : Fin m := ⟨m-1,by omega⟩
  have hi : degree i = m := by unfold degree i; simp; omega
  have hc : 0 ≤ √2/qScale δ m := div_nonneg (sqrt_nonneg _) (q_pos hd m).le
  exact ⟨_,assembly_feasible hd S hA hp i hi,assembly_shot S hr i hc,assembly_op S hd hr i hc⟩

end Img.Proofs
