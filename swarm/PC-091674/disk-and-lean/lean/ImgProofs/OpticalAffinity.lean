import ImgProofs.CutLimit
import ImgProofs.PupilPair
import ImgProofs.Purification

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter Real
open scoped Topology
variable {m n : ℕ} {δ C e : ℝ} {Y : Type} [Fintype Y]

def pooledLower (N m : ℕ) (δ e : ℝ) :=
  max 0 ((cutLaw N m δ pool true () + cutLaw N m δ pool false () - e)/2)

theorem pooled_le (hm : 0 < m) {N : ℕ} (V : PupilPair N m δ e) :
    pooledLower N m δ e ≤ |matPair (V.V true) (V.V false)| := by
  unfold pooledLower
  apply max_le (abs_nonneg _)
  rw [cut_mass hm V true,cut_mass hm V false]
  have he := V.distance
  rw [pair_polar] at he
  linarith [le_abs_self (matPair (V.V true) (V.V false))]

theorem pooled_limit (h : UniformPupil δ) (hm : 0 < m) (e : ℝ) :
    Tendsto (fun N => pooledLower N m δ e) atTop (𝓝 (max 0 (1-e/2))) := by
  rw [show 1-e/2 = (1+1-e)/2 by ring]
  exact tendsto_const_nhds.max (((cut_norm_limit h hm true).add
    (cut_norm_limit h hm false)).sub_const e |>.div_const 2)

theorem affinity_lim {p : ℕ → Bool → Y → ℝ} {q : Bool → Y → ℝ}
    (hp : ∀ s y, Tendsto (fun N => p N s y) atTop (𝓝 (q s y))) :
    Tendsto (fun N => finiteAffinity (p N true) (p N false)) atTop
      (𝓝 (finiteAffinity (q true) (q false))) :=
  tendsto_finsetSum _ (fun y _ => (hp true y).sqrt.mul (hp false y).sqrt)

theorem affinity_power {p q : Y → ℝ} (hp : IsLaw p) (hq : IsLaw q) (n : ℕ) :
    finiteAffinity (tensor p n) (tensor q n) = finiteAffinity p q ^ n := by
  rw [finiteAffinity,finiteAffinity,← tensor_sum (fun y => √(p y)*√(q y))]
  apply Finset.sum_congr rfl
  intro y _
  rw [tensor,tensor,tensor,sqrt_prod _ (fun _ _ => hp.nonneg _),
    sqrt_prod _ (fun _ _ => hq.nonneg _),Finset.prod_mul_distrib]

theorem optical_affinity (hm : 0 < m) (h : UniformPupil δ)
    (V : ∀ᶠ N in atTop, Nonempty (PupilPair N m δ e))
    (a : Bool → Source) (ha : ∀ s, (a s).val = arcMeasure m s)
    (n : ℕ) (E : Experiment Source) (he : E ∈ slitJoint δ n) :
    (max 0 (1-e/2))^n ≤ finiteAffinity (E.p (a true)) (E.p (a false)) := by
  rcases he with ⟨B,H,hB⟩ | ⟨F,hF,rfl⟩
  · have hs (s : Bool) (y : E.X) :
        Tendsto (fun N => jointCutLaw N m δ B s y) atTop (𝓝 (E.p (a s) y)) := by
      rw [hB,ha]
      exact joint_law_limit h hm H s y
    apply le_of_tendsto_of_tendsto ((pooled_limit h hm e).pow n)
      (affinity_lim (p:=fun N => jointCutLaw N m δ B) (q:=fun s => E.p (a s)) hs)
    filter_upwards [V] with N hN
    obtain ⟨W⟩ := hN
    exact (pow_le_pow_left₀ (le_max_left _ _) (pooled_le hm W) n).trans (joint_overlap hm W H)
  · have hv := single_valid hF
    obtain ⟨B,H,hB⟩ := hF
    change _ ≤ finiteAffinity (tensor (F.p (a true)) n) (tensor (F.p (a false)) n)
    rw [affinity_power (hv _) (hv _)]
    apply pow_le_pow_left₀ (le_max_left _ _)
    have hs (s : Bool) (y : F.X) :
        Tendsto (fun N => cutLaw N m δ B s y) atTop (𝓝 (F.p (a s) y)) := by
      rw [hB,Mixtures.integral]
      change Tendsto _ _ (𝓝 (∫ u, B y (plane δ u.val) (plane δ u.val) ∂(a s).val))
      rw [ha]
      exact cut_law_limit h hm H s y
    apply le_of_tendsto_of_tendsto (pooled_limit h hm e)
      (affinity_lim (p:=fun N => cutLaw N m δ B) (q:=fun s => F.p (a s)) hs)
    filter_upwards [V] with N hN
    obtain ⟨W⟩ := hN
    exact (pooled_le hm W).trans (cut_overlap hm W H)

theorem pupil_pair_test (hm : 0 < m) (hd : Width δ) (hc : 0 < C) (h : UniformPupil δ)
    (P : ∀ N, Nonempty (PupilLU N δ C)) :
    Nonempty (PurifiedPair (slitBeta m) (slitJoint δ) (purCost C * qScale δ m ^ 2)) := by
  let e := purCost C * qScale δ m ^ 2
  let z := max 0 (1-e/2)
  have he : 0 ≤ e := mul_nonneg (pur_cost_pos hc).le (sq_nonneg _)
  have hz : 0 ≤ z := le_max_left _ _
  have hz' : z ≤ 1 := max_le zero_le_one (by linarith)
  obtain ⟨a,ha,_,j,_,hj⟩ := hard_sources hm
  have hw : ∀ᶠ N in atTop, Nonempty (PupilPair N m δ e) := by
    filter_upwards [eventually_ge_atTop (halfUp m)] with N hN
    obtain ⟨M⟩ := P N
    exact finite_purification M hm hd hc hN
  refine ⟨⟨a true,a false,?_,z^2,⟨sq_nonneg _,pow_le_one₀ hz hz'⟩,?_,?_⟩⟩
  · apply le_trans _ (Finset.single_le_sum (f:=fun i => (slitBeta m (a true) i -
      slitBeta m (a false) i)^2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j))
    rw [hj]
    linarith [sep_sq hm]
  · have ht : 1-e/2 ≤ z := le_max_right _ _
    change 1 - z^2 ≤ e
    linarith only [ht,sq_nonneg (z-1)]
  · intro n E hE hv
    rw [← pow_mul,mul_comm, pow_mul]
    exact (tv_affinity (hv _) (hv _)).trans (sub_le_sub_left
      (pow_le_pow_left₀ (pow_nonneg hz n) (optical_affinity hm h hw a ha n E hE) 2) _)

end Img.Proofs
