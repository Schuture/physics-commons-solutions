import ImgProofs.SmoothLimit
import ImgProofs.IncidentTest

noncomputable section
namespace Img.Proofs
open Filter
open scoped Topology
variable {δ η z ε τ : ℝ} {m k n : ℕ} {a b : Source} {A : Source → Incident}
  {E : Experiment Source} {I : Type} [Fintype I] {w : I → ℝ}

theorem score_tv {P Q : Incident} (h : ScoresClose P Q ε) : SingleTV P Q ε := by
  intro Y _ B hB t ht
  obtain ⟨g,hg,he⟩ := sign_test (fun i => P (B i) (t i)) (fun i => Q (B i) (t i))
  linarith only [he,(abs_le.mp (h B hB t ht g hg)).2]

theorem close_replaced (h : ScoresClose (scene δ a) (scene δ b) ε)
    (he : 0 < η) (he' : η ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1) (s : StrayState) :
    SingleTV (replaced δ η z s a) (replaced δ η z s b) ε := by
  intro Y _ B hB t ht
  apply le_trans _ (score_tv h B hB t ht)
  unfold tv
  refine div_le_div_of_nonneg_right (Finset.sum_le_sum fun i _ => ?_) (by norm_num)
  unfold replaced
  rw [add_sub_add_left_eq_sub,← mul_sub,add_sub_add_right_eq_sub,← mul_sub,
      abs_mul,abs_mul,abs_of_pos he,abs_of_nonneg (sub_nonneg.mpr hz')]
  exact (mul_le_of_le_one_left (by have := sub_nonneg.mpr hz'; positivity) he').trans
    (mul_le_of_le_one_left (abs_nonneg _) (by linarith))

theorem close_spin (h : ScoresClose (scene δ a) (scene δ b) ε)
    (he : 0 < η) (he' : η ≤ 1) (hw : IsLaw w) (U : I → Spin k) :
    SingleTV (spinInput δ η w U a) (spinInput δ η w U b) ε := by
  intro Y _ B hB t ht
  let F (i : I) (x : Y) := fun v u => B x ((U i).W v) ((U i).W u)
  let d (i : I) (x : Y) := scene δ a (F i x) (t x) - scene δ b (F i x) (t x)
  have hv (x : Y) : |spinInput δ η w U a (B x) (t x) - spinInput δ η w U b (B x) (t x)| ≤
      ∑ i, w i*|d i x| := by
    simp only [spinInput, Pi.add_apply,Pi.smul_apply,Finset.sum_apply,smul_eq_mul,
      add_sub_add_left_eq_sub,← mul_sub,← Finset.sum_sub_distrib,abs_mul,abs_of_pos he]
    apply (mul_le_of_le_one_left (abs_nonneg _) he').trans
    apply (Finset.abs_sum_le_sum_abs _ _).trans
    exact Finset.sum_le_sum fun i _ => by rw [abs_mul,abs_of_nonneg (hw.nonneg i)]; exact le_rfl
  unfold tv
  apply (div_le_iff₀ (by norm_num : (0:ℝ)<2)).mpr
  refine (Finset.sum_le_sum fun i _ => hv i).trans ?_
  rw [Finset.sum_comm]
  calc
    _ ≤ ∑ i, w i*(ε*2) := Finset.sum_le_sum fun i _ => by
      rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left
        ((div_le_iff₀ (by norm_num : (0:ℝ)<2)).mp (score_tv h _ (spin_povm (U i) hB) t ht)) (hw.nonneg i)
    _ = _ := by rw [← Finset.sum_mul,hw.mass,one_mul]

theorem close_experiment (hA : ∀ a, Mass (A a) 1) (h : SingleTV (A a) (A b) ε)
    (hE : E ∈ incidentModel A n) :
    tv (E.p a) (E.p b) ≤ n*ε := by
  rcases hE with ⟨J,hJ⟩|⟨F,⟨B,t,hB,ht,hF⟩,rfl⟩
  · rw [hJ,hJ]; exact joint_increment J (hA a) (hA b) h
  have hh (c : Source) : IsLaw (fun x => A c (B x) (t x)) :=
    ⟨((hA c).2 B hB t ht).1,((hA c).2 B hB t ht).2⟩
  change tv (tensor (F.p a) n) (tensor (F.p b) n) ≤ _
  rw [funext (hF a),funext (hF b)]
  exact (tv_tensor (hh a) (hh b) _).trans (mul_le_mul_of_nonneg_left (h _ hB _ ht) (Nat.cast_nonneg _))

theorem smooth_dist (a : Source) (v : Vec m) :
    Tendsto (fun j => sqDist v (slitBeta m (smoothed a j))) atTop (𝓝 (sqDist v (slitBeta m a))) :=
  tendsto_finsetSum _ fun i _ =>
    (tendsto_const_nhds.sub (tendsto_pi_nhds.mp (smooth_beta a m) i)).pow 2

theorem incident_density (hA : ∀ a, Mass (A a) 1)
    (h : ∀ a ε, 0 < ε → ∀ᶠ j in atTop, SingleTV (A (smoothed a j)) (A a) ε)
    (hE : E ∈ incidentModel A n) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, risk (E.p a) g (slitBeta m a) ≤ τ^2) ↔
      worst (slitBeta m) E g ≤ ENNReal.ofReal (τ^2) := by
  rw [worst_le (sq_nonneg τ)]
  refine ⟨fun hg a => ?_,fun hg a _ => hg a⟩
  have ht (x : E.X) : Tendsto (fun j => E.p (smoothed a j) x) atTop (𝓝 (E.p a x)) := by
    apply Metric.tendsto_nhds.mpr
    intro r hr
    filter_upwards [h a (r/(2*(n+1))) (by positivity)] with j hj
    have he := close_experiment hA hj hE
    unfold tv at he
    rw [Real.dist_eq]
    have hh := Finset.single_le_sum (s:=Finset.univ)
      (f:=fun y => |E.p (smoothed a j) y - E.p a y|) (fun i _ => abs_nonneg _) (Finset.mem_univ x)
    have hr' : (n:ℝ)+1 > 0 := by positivity
    have he' : 2*n*(r/(2*(n+1))) < r := by field_simp; linarith
    linarith only [hh,he,he']
  exact le_of_tendsto' (tendsto_finsetSum _ (fun x _ => (ht x).mul (smooth_dist a (g x))))
    fun j => hg _ (smooth_density a j)

theorem stray_density (he : 0 < η) (he' : η ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1)
    (s : StrayState) (hE : E ∈ strayModel δ η z s n) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, risk (E.p a) g (slitBeta m a) ≤ τ^2) ↔
      worst (slitBeta m) E g ≤ ENNReal.ofReal (τ^2) := by
  apply incident_density (mass_replaced he he' hz hz' s) _ hE
  intro a ε hε
  exact (scene_close a δ hε).mono fun _ h => close_replaced h he he' hz hz' s

theorem spin_density (he : 0 < η) (he' : η ≤ 1) (hw : IsLaw w) (U : I → Spin k)
    (hE : E ∈ incidentModel (spinInput δ η w U) n) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, risk (E.p a) g (slitBeta m a) ≤ τ^2) ↔
      worst (slitBeta m) E g ≤ ENNReal.ofReal (τ^2) := by
  apply incident_density (mass_spinInput he he' hw U δ) _ hE
  intro a ε hε
  exact (scene_close a δ hε).mono fun _ h => close_spin h he he' hw U

end Img.Proofs
