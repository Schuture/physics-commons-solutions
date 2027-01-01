import ImgDefs.Stray
import ImgProofs.ModePOVM
import ImgProofs.Compatible

noncomputable section
namespace Img.Proofs
open Real
variable {P Q : Incident} {d e r : ℝ} {X : Type} [Fintype X]

theorem mass_bare (v : Beam Point) : Mass (bare v) (beamPair v v) := by
  rw [beamPair_self,← field_energy]
  exact ⟨sq_nonneg _,fun B h _ _ => ⟨fun x => h.pos x _,(h.total v).trans (field_energy v).symm⟩⟩

theorem mass_vacuum : Mass vacuum 1 := ⟨zero_le_one,fun _ _ _ h => ⟨h.nonneg,h.mass⟩⟩

theorem mass_scene (δ : ℝ) (a : Source) : Mass (scene δ a) 1 := by
  refine ⟨zero_le_one,fun {Y} [_] B h _ _ => ?_⟩
  let F : Experiment Source := ⟨Y,fun a y => scene δ a (B y) 0⟩
  have hF : BornSingle δ F := ⟨B,h,fun _ _ => rfl⟩
  exact ⟨(single_valid hF a).nonneg,(single_valid hF a).mass⟩

theorem mass_add (hp : Mass P d) (hq : Mass Q e) : Mass (P+Q) (d+e) := by
  refine ⟨add_nonneg hp.1 hq.1,fun {Y} [_] B h t ht => ?_⟩
  obtain ⟨hu,hv⟩ := hp.2 B h t ht
  obtain ⟨hw,hx⟩ := hq.2 B h t ht
  exact ⟨fun i => add_nonneg (hu i) (hw i),by simp only [Pi.add_apply,Finset.sum_add_distrib,hv,hx]⟩

theorem mass_smul (hr : 0 ≤ r) (hp : Mass P d) : Mass (r • P) (r*d) := by
  refine ⟨mul_nonneg hr hp.1,fun {Y} [_] B h t ht => ?_⟩
  obtain ⟨hu,hv⟩ := hp.2 B h t ht
  exact ⟨fun i => mul_nonneg hr (hu i),by simp only [Pi.smul_apply,smul_eq_mul,← Finset.mul_sum,hv]⟩

theorem mass_sum {I : Type} [Fintype I] {f : I → Incident} {g : I → ℝ}
    (hf : ∀ i, Mass (f i) (g i)) : Mass (∑ i, f i) (∑ i, g i) := by
  refine ⟨Finset.sum_nonneg (fun i _ => (hf i).1),fun {Y} [_] B h t ht => ?_⟩
  simp only [Finset.sum_apply]
  refine ⟨fun y => Finset.sum_nonneg (fun i _ => ((hf i).2 B h t ht).1 y),?_⟩
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => ((hf i).2 B h t ht).2

theorem mass_replaced {δ η z : ℝ} (he : 0 < η) (he' : η ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1)
    (s : StrayState) (a : Source) : Mass (replaced δ η z s a) 1 := by
  have h := mass_add (mass_smul (sub_nonneg.mpr he') mass_vacuum)
    (mass_smul he.le (mass_add (mass_smul (sub_nonneg.mpr hz') (mass_scene δ a))
      (mass_smul hz s.valid)))
  rw [show (1-η)*1+η*((1-z)*1+z*1)=1 by ring] at h
  exact h

theorem basic_mass {c : ℝ} (h : BasicPair P Q c) : (∃ d, Mass P d) ∧ ∃ e, Mass Q e := by
  rcases h with ⟨rfl,h⟩|⟨v,w,rfl,rfl,rfl⟩
  · exact ⟨⟨_,h⟩,_,h⟩
  exact ⟨⟨_,mass_bare v⟩,_,mass_bare w⟩

def AffineRead (F : Incident → X → ℝ) :=
  ∃ (B : Effects Point X) (t : X → ℝ) (u : ℝ), POVM uniformSlit B ∧ IsLaw t ∧ 0 ≤ u ∧
    ∀ P d, Mass P d → ∀ x, F P x = u * P (B x) (t x)

def Paired (P Q : Incident) (c : ℝ) :=
  (∃ d, Mass P d) ∧ (∃ e, Mass Q e) ∧
  ∀ {Y : Type} [Fintype Y] (F G : Incident → Y → ℝ), AffineRead F → AffineRead G →
    ∀ r : ℝ, (∀ A B x, BasicPair A B x → |r*x| ≤ finiteAffinity (F A) (G B)) →
      |r*c| ≤ finiteAffinity (F P) (G Q)

theorem paired_basic {c : ℝ} (h : BasicPair P Q c) : Paired P Q c :=
  ⟨(basic_mass h).1,(basic_mass h).2,fun _ _ _ _ _ hx => hx _ _ _ h⟩

theorem paired_common (hp : Mass P d) : Paired P P d :=
  paired_basic (Or.inl ⟨rfl,hp⟩)

theorem affine_positive {F : Incident → X → ℝ} (h : AffineRead F)
    (hp : Mass P d) (x : X) : 0 ≤ F P x := by
  obtain ⟨B,t,u,hB,ht,hu,h⟩ := h
  rw [h _ _ hp]
  exact mul_nonneg hu ((hp.2 B hB t ht).1 x)

theorem affine_add {F : Incident → X → ℝ} (h : AffineRead F)
    (hp : Mass P d) (hq : Mass Q e) (x : X) : F (P+Q) x = F P x + F Q x := by
  obtain ⟨B,t,u,hB,ht,hu,h⟩ := h
  rw [h _ _ (mass_add hp hq),h _ _ hp,h _ _ hq]
  exact mul_add _ _ _

theorem affine_smul {F : Incident → X → ℝ} (h : AffineRead F) (hr : 0 ≤ r)
    (hp : Mass P d) (x : X) : F (r • P) x = r * F P x := by
  obtain ⟨B,t,u,hB,ht,hu,h⟩ := h
  rw [h _ _ (mass_smul hr hp),h _ _ hp]
  exact mul_left_comm _ _ _

end Img.Proofs
