import ImgDefs.Packet
import ImgProofs.Cube
import ImgProofs.Frame

noncomputable section
namespace Img.Proofs
open MeasureTheory
variable {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
  {d p : ℕ} {A : Frame μ d} {H : Packet A p} {D : Cube p → Density μ}

theorem wave_zero (A : Frame μ d) (c : Vec d) : ∫ u, wave A c u ∂μ = 0 := by
  let v : Option (Fin d) → ℝ := fun j => match j with | none => 0 | some i => c i
  have hc := frame_coord A v none
  rw [A.constant] at hc
  simpa [wave,v] using! hc

theorem wave_coord (A : Frame μ d) (c : Vec d) (j : Fin d) :
    ∫ u, wave A c u * A.a (some j) u ∂μ = c j :=
  frame_coord A (fun k => match k with | none => 0 | some i => c i) (some j)

omit [IsProbabilityMeasure μ] in
theorem packet_floor (H : Packet A p) (x : Cube p) (u : U) :
    1 - packetMass A H.c / 3 ≤ packetF H x u := by
  apply le_add_of_nonneg_right
  apply div_nonneg _ (by norm_num)
  refine Finset.sum_nonneg fun i _ => ?_
  unfold bitSign
  split <;> linarith [le_abs_self (wave A (H.c i) u),neg_le_abs (wave A (H.c i) u)]

theorem packet_density (H : Packet A p) :
    ∃ D : Cube p → Density μ, ∀ x, (D x).f = packetF H x := by
  suffices ∀ x, ∃ b : Density μ, b.f = packetF H x by
    choose D hD using this
    exact ⟨D,hD⟩
  intro x
  let f := fun i => wave A (H.c i)
  let g := fun i u => |f i u| + bitSign (x i) * f i u
  have hi (i) : Integrable (f i) μ := (expand_L2 A _).integrable (by norm_num)
  have hg (i) : Integrable (g i) μ := (hi i).abs.add ((hi i).const_mul _)
  have hs : Integrable (fun u => ∑ i, g i u) μ := integrable_finsetSum _ (fun i _ => hg i)
  have hm (i) : (∫ u, g i u ∂μ) = ∫ u, |f i u| ∂μ := by
    unfold g
    rw [integral_add (hi i).abs ((hi i).const_mul _), integral_const_mul,
      show ∫ u, f i u ∂μ = 0 from wave_zero _ _, mul_zero,add_zero]
  refine ⟨⟨packetF H x, fun u => le_trans (by linarith [H.small]) (packet_floor H x u),
    (integrable_const _).add (hs.div_const 3),?_⟩,rfl⟩
  unfold packetF
  rw [integral_add (integrable_const _) (hs.div_const 3),integral_const,integral_div,
    integral_finsetSum _ (fun i _ => hg i)]
  change _ + (∑ i, ∫ u, g i u ∂μ)/3 = _
  simp only [hm,Measure.real,measure_univ,ENNReal.toReal_one,one_smul]
  unfold packetMass f
  ring

omit [IsProbabilityMeasure μ] in
theorem packet_difference (H : Packet A p) (x : Cube p) (i : Fin p) (u : U) :
    packetF H x u - packetF H (flipBit i x) u =
    (2/3*bitSign (x i))*wave A (H.c i) u := by
  unfold packetF
  rw [add_sub_add_left_eq_sub,← sub_div,← Finset.sum_sub_distrib,Finset.sum_eq_single i]
  · simp only [flipBit,↓reduceIte]
    cases x i <;> norm_num [bitSign] <;> ring
  · intro j _ h
    simp [flipBit,Ne.symm h]
  · simp

omit [IsProbabilityMeasure μ] in
theorem packet_projection (hD : ∀ x, (D x).f = packetF H x)
    (x : Cube p) (i : Fin p) (g : U → ℝ)
    (h : ∀ b : Density μ, Integrable (fun u => b.f u*g u) μ) :
    (∫ u, (D x).f u*g u ∂μ) - (∫ u, (D (flipBit i x)).f u*g u ∂μ) =
      (2/3*bitSign (x i)) * ∫ u, wave A (H.c i) u*g u ∂μ := by
  rw [← integral_sub (h _) (h _)]
  simp only [← sub_mul,hD,packet_difference,mul_assoc,integral_const_mul]

theorem packet_gap (hD : ∀ x, (D x).f = packetF H x) (x : Cube p) (i : Fin p) :
    (dot (H.dirs i) (A.target (D x)) - dot (H.dirs i) (A.target (D (flipBit i x))))^2 =
      4 / (9*p) := by
  have h (j : Fin d) : A.target (D x) j - A.target (D (flipBit i x)) j =
      (2/3*bitSign (x i))*H.c i j := by
    have hI (b : Density μ) : Integrable (fun u => b.f u*A.a (some j) u) μ := by
      obtain ⟨B,hB⟩ := A.bound (some j)
      exact b.integrable.mul_bdd (A.meas _).aestronglyMeasurable (c := B)
        (ae_of_all μ (fun u => by rw [Real.norm_eq_abs]; exact hB u))
    exact (packet_projection hD x i _ hI).trans (by rw [wave_coord])
  have hs : dot (H.dirs i) (A.target (D x)) - dot (H.dirs i) (A.target (D (flipBit i x))) =
      (2/3*bitSign (x i))*dot (H.dirs i) (H.c i) := by
    simp only [dot,← Finset.sum_sub_distrib,← mul_sub,h,Finset.mul_sum,mul_left_comm (2/3*bitSign (x i))]
  rw [hs,H.projection,mul_pow,mul_pow,div_pow (1:ℝ),Real.sq_sqrt (by positivity)]
  cases x i <;> norm_num [bitSign] <;> ring

variable {X : Type} [Fintype X]
theorem packet_prob_floor (hD : ∀ x, (D x).f = packetF H x) (L : Labels U X)
    (x : Cube p) (y : X) :
    (1/12)*floorMass L μ y ≤ (L.channel μ).p (D x) y := by
  have hi := (label_L2 (μ := μ) L y).integrable (by norm_num)
  rw [floorMass,← integral_const_mul]
  apply integral_mono (hi.const_mul _) (label_mul L y (D x).integrable)
  intro u
  apply mul_le_mul_of_nonneg_right _ ((L.valid u).nonneg _)
  rw [hD]
  linarith [packet_floor H x u,H.small]

theorem floor_zero (L : Labels U X) (y : X) (h : floorMass L μ y = 0)
    (b : Density μ) : (L.channel μ).p b y = 0 := by
  have hi := (label_L2 (μ := μ) L y).integrable (by norm_num)
  have hz := (integral_eq_zero_iff_of_nonneg (fun u => (L.valid u).nonneg y) hi).mp h
  have he : (fun u => b.f u * L.p y u) =ᵐ[μ] 0 := by
    filter_upwards [hz] with u hu
    simp [show L.p y u = 0 from hu]
  exact (integral_congr_ae he).trans (by simp)

theorem packet_chi (hD : ∀ x, (D x).f = packetF H x) (L : Labels U X)
    (x : Cube p) (i : Fin p) :
    Dominated ((L.channel μ).p (D x)) ((L.channel μ).p (D (flipBit i x))) ∧
    chiSq ((L.channel μ).p (D x)) ((L.channel μ).p (D (flipBit i x))) ≤
      16/3 * ∑ y, packetImage L H i y ^ 2 / floorMass L μ y := by
  have h0 (y) : 0 ≤ floorMass L μ y := integral_nonneg fun u => (L.valid u).nonneg y
  have hf := packet_prob_floor hD L (flipBit i x)
  constructor
  · intro y hy
    exact floor_zero L y (by linarith [h0 y,hf y]) _
  rw [chiSq,Finset.mul_sum]
  refine Finset.sum_le_sum fun y _ => ?_
  have hx : (L.channel μ).p (D x) y - (L.channel μ).p (D (flipBit i x)) y =
      (2/3*bitSign (x i)) * packetImage L H i y :=
    packet_projection hD x i (L.p y) (fun b => label_mul L y b.integrable)
  rcases eq_or_lt_of_le (h0 y) with hy|hy
  · rw [floor_zero L y hy.symm (D (flipBit i x)),← hy,div_zero,div_zero,mul_zero]
  rw [hx]
  apply (div_le_div_of_nonneg_left (sq_nonneg _) (by positivity) (hf y)).trans_eq
  rw [mul_pow,mul_pow,show bitSign (x i)^2 = 1 by cases x i <;> norm_num [bitSign]]
  field_simp
  ring

end Img.Proofs
