import ImgProofs.JointRead
import ImgProofs.OpticalAffinity

noncomputable section
namespace Img.Proofs
open Real
variable {X : Type} [Fintype X] {n : ℕ} {c e : ℝ} {P Q R : Incident}

def SingleTV (P Q : Incident) (e : ℝ) :=
  ∀ {Y : Type} [Fintype Y] (B : Effects Point Y), POVM uniformSlit B →
    ∀ t : Y → ℝ, IsLaw t → tv (fun y => P (B y) (t y)) (fun y => Q (B y) (t y)) ≤ e

theorem joint_increment (J : JointReadout n X) (hP : Mass P 1) (hQ : Mass Q 1)
    (h : SingleTV P Q e) :
    tv (J.prob (fun _ => P)) (J.prob (fun _ => Q)) ≤ n*e := by
  let u (k : ℕ) (i : Fin n) := if i.val < k then P else Q
  have hu (k i) : Mass (u k i) 1 := by unfold u; split <;> assumption
  have hs (k : ℕ) (hk : k ≤ n) : tv (J.prob (u k)) (J.prob (u 0)) ≤ k*e := by
    induction k with
    | zero => simp [tv]
    | succ k ih =>
      let i : Fin n := ⟨k,hk⟩
      obtain ⟨B,t,hB,ht,hr⟩ := J.slice (u k) (fun _ => 1) (hu k) i
      have h1 : Function.update (u k) i P = u (k+1) := by
        funext j
        by_cases he : j=i
        · subst j; simp [u,i]
        have hn : j.val ≠ k := fun h => he (Fin.ext h)
        simp only [Function.update_of_ne he,u,show j.val < k+1 ↔ j.val < k by omega]
      have h2 : Function.update (u k) i Q = u k := by
        have he : u k i = Q := by simp [u,i]
        rw [← he,Function.update_eq_self]
      have ha := funext (hr P 1 hP)
      have hb := funext (hr Q 1 hQ)
      simp only [h1,h2,Finset.prod_const_one,one_mul] at ha hb
      apply (tv_triangle _ _ (J.prob (u k))).trans
      rw [show tv (J.prob (u 0)) (J.prob (u k)) = tv (J.prob (u k)) (J.prob (u 0)) by
        unfold tv; simp only [abs_sub_comm (J.prob (u 0) _) (J.prob (u k) _)]]
      rw [Nat.cast_succ,add_mul,one_mul,add_comm (_ * e)]
      refine add_le_add ?_ (ih (by omega))
      rw [ha,hb]
      exact h _ hB _ ht
  have h1 : u n = fun _ => P := by funext i; simp [u,i.isLt]
  have h2 : u 0 = fun _ => Q := by funext i; simp [u]
  simpa only [h1,h2] using hs n le_rfl

theorem incident_compare {A : Source → Incident} {a b : Source} {E : Experiment Source}
    (hp : Mass (A a) 1) (hq : Mass (A b) 1) (hr : Mass R 1)
    (h : Paired (A a) R c) (hv : SingleTV (A b) R e)
    (hE : E ∈ incidentModel A n) :
    ∃ r : E.X → ℝ, IsLaw r ∧ |c|^n ≤ finiteAffinity (E.p a) r ∧ tv (E.p b) r ≤ n*e := by
  rcases hE with ⟨J,hJ⟩|⟨F,⟨B,t,hB,ht,hF⟩,rfl⟩
  · obtain ⟨hn,hs⟩ := J.total (fun _ => R) (fun _ => 1) (fun _ => hr)
    rw [hJ,hJ]
    refine ⟨_,⟨hn,hs.trans (Finset.prod_const_one)⟩,?_,joint_increment J hq hr hv⟩
    simpa only [Finset.prod_const,Finset.card_univ,Fintype.card_fin,abs_pow] using
      joint_paired (P:=fun _ => A a) (Q:=fun _ => R) (c:=fun _ => c) J (fun _ => h)
  let r (x) := R (B x) (t x)
  have hh {V : Incident} (h : Mass V 1) : IsLaw (fun x => V (B x) (t x)) :=
    ⟨(h.2 B hB t ht).1,(h.2 B hB t ht).2⟩
  refine ⟨_,tensor_law (hh hr) n,?_,?_⟩
  · change _ ≤ finiteAffinity (tensor (F.p a) n) (tensor r n)
    rw [funext (hF a),affinity_power (hh hp) (hh hr)]
    exact pow_le_pow_left₀ (abs_nonneg _) (single_paired h hB ht) _
  change tv (tensor (F.p b) n) (tensor r n) ≤ _
  rw [funext (hF b)]
  exact (tv_tensor (hh hq) (hh hr) _).trans (mul_le_mul_of_nonneg_left (hv _ hB _ ht) (Nat.cast_nonneg _))

theorem incident_test {A : Source → Incident} {a b : Source} {E : Experiment Source}
    (hp : Mass (A a) 1) (hq : Mass (A b) 1) (hr : Mass R 1)
    (h : Paired (A a) R c) (he : 1-c^2 ≤ 2*e) (hv : SingleTV (A b) R e)
    (hE : E ∈ incidentModel A n) (hvalid : E.Valid) :
    tv (E.p a) (E.p b) ≤ √(n*(2*e)) + n*e := by
  obtain ⟨r,h1,h2,h3⟩ := incident_compare hp hq hr h hv hE
  apply (tv_triangle _ _ r).trans
  refine add_le_add (le_sqrt_of_sq_le ?_) h3
  apply (tv_affinity (hvalid a) h1).trans
  apply (sub_le_sub_left (pow_le_pow_left₀ (by positivity) h2 2) 1).trans
  rw [← pow_mul,mul_comm,pow_mul,sq_abs]
  by_cases hl : c^2 ≤ 1
  · exact (fidelity_power ⟨sq_nonneg _,hl⟩ n).trans (mul_le_mul_of_nonneg_left he (Nat.cast_nonneg _))
  have hh := one_le_pow₀ (le_of_not_ge hl) (n:=n)
  have ht := Finset.sum_nonneg (s:=Finset.univ) (fun x _ => abs_nonneg (E.p b x-r x))
  have : 0 ≤ (n:ℝ)*e := (show 0 ≤ tv (E.p b) r by unfold tv; positivity).trans h3
  linarith

end Img.Proofs
