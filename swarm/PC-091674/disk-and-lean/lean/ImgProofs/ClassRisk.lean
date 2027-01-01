import ImgProofs.RiskLimit
import ImgProofs.FiniteEstimate
import ImgProofs.FullExplicit

noncomputable section
namespace Img.Proofs
open MeasureTheory Filter
open scoped Topology
variable {m n : ℕ} {δ τ : ℝ} {A : Set Source}

theorem smooth_copies (a : Source) {f : ArrayPoint n → ℝ} (hf : Continuous f) :
    Tendsto (fun j => ∫ u, f u ∂copies (smoothed a j).val n) atTop
      (𝓝 (∫ u, f u ∂copies a.val n)) := by
  have := a.property
  cases n with
  | zero =>
    have he (b : Source) : (∫ u, f u ∂copies b.val 0) = f default := by
      have := copies_probability 0 b.property
      rw [show f = fun _ => f default from funext fun _ => congrArg f (Subsingleton.elim _ _)]
      simp
    simp only [he]
    exact tendsto_const_nhds
  | succ n =>
    apply Metric.tendsto_nhds.mpr
    intro ε hε
    let C := ε/(2*((n+1:ℕ):ℝ))
    have hc : 0 < C := by unfold C; positivity
    obtain ⟨r,hr,hd⟩ := Metric.uniformContinuous_iff.mp
      (CompactSpace.uniformContinuous_of_continuous hf) C hc
    filter_upwards [smooth_uniform continuous_id' hr] with j hj
    have := (smoothed a j).property
    rw [Real.dist_eq]
    apply lt_of_le_of_lt (hybrid (C:=C) hf ?_)
    · unfold C; field_simp; linarith
    intro i u
    let g (x : Point) : ArrayPoint (n+1) := Fin.insertNth i x u
    have hg : Continuous g := Continuous.finInsertNth (A:=fun _ => Point) i continuous_id' continuous_const
    refine smooth_bound a j (hf.comp hg) (fun v => ?_)
    rw [← Real.dist_eq]
    apply (hd ?_).le
    have hs : dist (smoothMap j v) v.1 < r := hj v
    apply lt_of_le_of_lt _ hs
    refine (dist_pi_le_iff dist_nonneg).mpr (fun l => ?_)
    by_cases h : l = i
    · subst l; rw [Fin.insertNth_apply_same,Fin.insertNth_apply_same]
    obtain ⟨l,rfl⟩ := Fin.exists_succAbove_eq h
    rw [Fin.insertNth_apply_succAbove,Fin.insertNth_apply_succAbove,dist_self]
    exact dist_nonneg

theorem estimate_density (E : JointEstimate m n δ)
    (h : ∀ a ∈ densityClass, Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧
      fullRisk E a ≤ τ^2) (a : Source) :
    Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧ fullRisk E a ≤ τ^2 := by
  have hq := E.prob a
  have hp (j) : IsProbabilityMeasure (E.law (smoothed a j)) := E.prob _
  apply risk_moving_target (P:=fun j => E.law (smoothed a j))
    (b:=fun j => slitBeta m (smoothed a j)) _ _ (sq_nonneg τ)
    (fun j => h _ (smooth_density a j))
  · intro s hs
    obtain ⟨B,hB,he⟩ := E.binary s hs
    have := copies_probability n slit_probability
    simp only [E.born _ _ hs,fun v => (he v).1]
    exact smooth_copies a ((effect_continuous hB true).comp (tensorPlane_continuous δ n))
  · have hd := smooth_dist a (slitBeta m a)
    have he (v w : Vec m) : sqDist v w = sqDist w v :=
      Finset.sum_congr rfl (fun i _ => by ring)
    simp only [show sqDist (slitBeta m a) (slitBeta m a) = 0 by simp [sqDist]] at hd
    exact hd.congr' (Eventually.of_forall fun j => he _ _)

theorem full_density (hd : Width δ) (hA : densityClass ⊆ A) :
    fullSuccess A m δ τ n ↔ fullSuccess Set.univ m δ τ n := by
  rw [full_iff hd,full_iff hd]
  constructor
  · rintro ⟨E,h⟩
    exact ⟨E,fun a _ => estimate_density E (fun b hb => h b (hA hb)) a⟩
  rintro ⟨E,h⟩
  exact ⟨E,fun a _ => h a (Set.mem_univ _)⟩

theorem camera_density (hA : densityClass ⊆ A) :
    densitySuccess (fun a : A => slitBeta m a.val) (fun a => lineImage δ a.val) τ n ↔
      densitySuccess (slitBeta m) (lineImage δ) τ n := by
  refine ⟨?_,class_of_line A⟩
  rintro ⟨g,hg,h⟩
  refine ⟨g,hg,fun a => ?_⟩
  let f (b : Source) (x : Fin n → ℝ) := tensor (lineImage δ b) n x * sqDist (g x) (slitBeta m b)
  have hp (b : Source) (x) : 0 ≤ f b x := mul_nonneg
    (Finset.prod_nonneg (fun i _ => (line_density (line_transfer δ) b).nonneg _)) (sqDist_nn _ _)
  have hc : Continuous (tensor (lineImage δ a) n) :=
    continuous_finsetProd _ fun i _ => (image_cont δ a).comp (continuous_apply _)
  have hm : Measurable (f a) := hc.measurable.mul (by unfold sqDist; fun_prop)
  refine risk_fatou hm (hp a) (sq_nonneg τ) (g:=fun j => f (smoothed a j)) (fun j => hp _)
    (fun x => ?_) (fun j => h ⟨_,hA (smooth_density a j)⟩)
  apply Tendsto.mul _ (smooth_dist a (g x))
  exact tendsto_finsetProd _ fun i _ =>
    smooth_weak a ((psf_cont δ (x i)).comp continuous_subtype_val)

theorem class_counts_equal (hd : Width δ) (hA : densityClass ⊆ A) (m : ℕ) (τ : ℝ) :
    fullCount A m δ τ = fullCount Set.univ m δ τ ∧ classCount A m δ τ = lineCount m δ τ := by
  constructor
  · exact congrArg sInf (Set.ext fun _ => full_density hd hA)
  exact congrArg sInf (Set.ext fun _ => camera_density hA)

end Img.Proofs
