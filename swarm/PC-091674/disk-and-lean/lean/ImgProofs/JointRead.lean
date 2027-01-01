import ImgProofs.Paired
import ImgProofs.EffectPairs

noncomputable section
namespace Img.Proofs
open Real
variable {n : ℕ} {P Q : Fin n → Incident} {c : Fin n → ℝ} {X : Type} [Fintype X]

theorem joint_affine (J : JointReadout n X) (hp : ∀ i, ∃ d, Mass (P i) d) (i : Fin n) :
    AffineRead (fun A => J.prob (Function.update P i A)) := by
  choose d hd using hp
  obtain ⟨B,t,hB,ht,h⟩ := J.slice P d hd i
  exact ⟨B,t,_,hB,ht,Finset.prod_nonneg (fun j _ => (hd j).1),h⟩

theorem joint_pos (J : JointReadout n X) (hp : ∀ i, ∃ d, Mass (P i) d) (x : X) :
    0 ≤ J.prob P x := by
  choose d hd using hp
  exact (J.total _ _ hd).1 x

theorem joint_paired (J : JointReadout n X) (h : ∀ i, Paired (P i) (Q i) (c i)) :
    |∏ i, c i| ≤ finiteAffinity (J.prob P) (J.prob Q) := by
  suffices hs : ∀ S : Finset (Fin n), ∀ (p q : Fin n → Incident) (w : Fin n → ℝ),
      (∀ i, Paired (p i) (q i) (w i)) → (∀ i ∉ S, BasicPair (p i) (q i) (w i)) →
      |∏ i, w i| ≤ finiteAffinity (J.prob p) (J.prob q) by
    exact hs Finset.univ P Q c h (by simp)
  intro S
  induction S using Finset.induction_on with
  | empty =>
    intro p q w hw hb
    obtain ⟨z,he,hz⟩ := J.cross p q w (fun i => hb i (Finset.notMem_empty _))
    rw [← he]
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    refine Finset.sum_le_sum fun x _ => ?_
    have hp := joint_pos J (P:=p) (fun i => (hw i).1) x
    have hq := joint_pos J (P:=q) (fun i => (hw i).2.1) x
    apply le_of_sq_le_sq _ (by positivity)
    rw [sq_abs,mul_pow,sq_sqrt hp,sq_sqrt hq]
    exact hz x
  | @insert i S hi ih =>
    intro p q w hw hb
    have ep := joint_affine J (P:=p) (fun j => (hw j).1) i
    have eq := joint_affine J (P:=q) (fun j => (hw j).2.1) i
    let r := ∏ j ∈ Finset.univ.erase i, w j
    have ht := (hw i).2.2 _ _ ep eq r
    simp only [Function.update_eq_self] at ht
    rw [← Finset.prod_erase_mul _ w (Finset.mem_univ i)]
    apply ht
    intro A B x hx
    have hu (j : Fin n) : Paired ((Function.update p i A) j)
        ((Function.update q i B) j) ((Function.update w i x) j) := by
      by_cases e : j=i
      · subst j; simp only [Function.update_self]; exact paired_basic hx
      simp only [Function.update_of_ne e]; exact hw j
    have hv := ih _ _ _ hu (by
      intro j hj
      by_cases he : j=i
      · subst j; simp only [Function.update_self]; exact hx
      simp only [Function.update_of_ne he]
      exact hb _ (by simp [he,hj]))
    rw [← Finset.prod_erase_mul _ _ (Finset.mem_univ i),Function.update_self] at hv
    have he : ∏ j ∈ Finset.univ.erase i, Function.update w i x j = r :=
      Finset.prod_congr rfl fun j hj => Function.update_of_ne (Finset.mem_erase.mp hj).1 _ _
    rw [he] at hv
    exact hv

theorem effect_real (B : Effects Point X) (h : POVM uniformSlit B) (v w : Beam Point) :
    ∑ x, B x v w = beamPair v w := by
  have ht := h.total (v+w)
  have he (x) : B x (v+w) (v+w) = B x v v + 2*B x v w + B x w w := by
    rw [h.add,h.symm x v,h.symm x w,h.add,h.add,h.symm x w v]
    ring
  simp only [he,Finset.sum_add_distrib,← Finset.mul_sum,h.total,← beamPair_self] at ht
  rw [beamPair_add,beamPair_symm v (v+w),beamPair_symm w (v+w),beamPair_add,beamPair_add,beamPair_symm w v] at ht
  linarith

theorem single_paired {p q : Incident} {a : ℝ} (hp : Paired p q a)
    {B : Effects Point X} (hB : POVM uniformSlit B) {t : X → ℝ} (ht : IsLaw t) :
    |a| ≤ finiteAffinity (fun x => p (B x) (t x)) (fun x => q (B x) (t x)) := by
  let F (u : Incident) (x : X) := u (B x) (t x)
  have hF : AffineRead F := ⟨B,t,1,hB,ht,zero_le_one,fun _ _ _ _ => (one_mul _).symm⟩
  rw [← one_mul a]
  apply hp.2.2 _ _ hF hF
  intro u v b hh
  rw [one_mul]
  rcases hh with ⟨rfl,h⟩|⟨v,w,rfl,rfl,rfl⟩
  · obtain ⟨hu,he⟩ := h.2 B hB t ht
    simp only [finiteAffinity,F,mul_self_sqrt (hu _),he,abs_of_nonneg h.1,le_refl]
  rw [← effect_real B hB v w]
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun x _ =>
    effect_pair_bound hB x _ _)

end Img.Proofs
