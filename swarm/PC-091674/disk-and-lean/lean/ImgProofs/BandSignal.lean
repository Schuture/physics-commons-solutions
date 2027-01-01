import ImgProofs.PassSeries

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {δ c : ℝ} {p q : ℝ → ℝ} {x y : ℕ → ℝ}

def fastCoeffs (x : ℕ → ℝ) := ∃ L : ℝ, 0 ≤ L ∧ ∀ i : ℕ, |x i| ≤ L*(1/2:ℝ)^i

def realFT (p : ℝ → ℝ) (z : ℝ) := angularFT (fun t => (p t:ℂ)) (2*z)

def centerWave (x : ℕ → ℝ) (z : ℝ) (i : ℕ) := color i * ↑(x i * centeredC i z)
def bandSignal (x : ℕ → ℝ) (z : ℝ) :=
  (triangleBand (2*z):ℂ) * ∑' i, centerWave x z i

structure BandSignal (δ : ℝ) (p : ℝ → ℝ) (x : ℕ → ℝ) : Prop where
  reg : Regular δ p
  decay : fastCoeffs x
  rep : ∀ z, realFT p z = bandSignal x z

theorem fastCoeffs.sub (hx : fastCoeffs x) (hy : fastCoeffs y) : fastCoeffs (x-y) := by
  obtain ⟨A,ha,hx⟩ := hx
  obtain ⟨B,hb,hy⟩ := hy
  exact ⟨A+B,by positivity,fun i => (abs_sub _ _).trans
    ((add_le_add (hx i) (hy i)).trans_eq (add_mul _ _ _).symm)⟩

theorem fastCoeffs.mul (hx : fastCoeffs x) (c : ℝ) : fastCoeffs (fun i => c*x i) := by
  obtain ⟨A,ha,hx⟩ := hx
  refine ⟨|c| * A,by positivity,fun i => ?_⟩
  rw [abs_mul,mul_assoc]
  exact mul_le_mul_of_nonneg_left (hx i) (abs_nonneg _)

theorem fastCoeffs.wave (hx : fastCoeffs x) (z : ℝ) : Summable (passWave x z) := by
  obtain ⟨A,ha,hr⟩ := hx
  refine (geom_dom (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num) (C:=2*A)
    (f:=fun i => ‖passWave x z i‖) ?_).1.of_norm
  intro i
  rw [abs_of_nonneg (norm_nonneg _),passWave,norm_mul,color_norm,one_mul,Complex.norm_real,
    Real.norm_eq_abs,abs_mul]
  exact (mul_le_mul (hr i) ((chebC_abs i z).trans (by norm_num : (3:ℝ)/2 ≤ 2))
    (abs_nonneg _) (by positivity)).trans_eq (by ring)

theorem center_diff (x : ℕ → ℝ) (z : ℝ) :
    centerWave x z = fun i => passWave x z i - passWave x 0 i := by
  ext1 i
  simp only [centerWave,passWave,centeredC,mul_sub,Complex.ofReal_sub]

theorem fastCoeffs.center (hx : fastCoeffs x) (z : ℝ) : Summable (centerWave x z) := by
  rw [center_diff]; exact (hx.wave z).sub (hx.wave 0)

theorem ft_sub (hp : Integrable p) (hq : Integrable q) (z : ℝ) :
    realFT (fun t => p t - q t) z = realFT p z - realFT q z := by
  simp only [realFT,angularFT,Complex.ofReal_sub,mul_sub]
  exact integral_sub (wave_integrable hp.ofReal _) (wave_integrable hq.ofReal _)

theorem BandSignal.sub (hp : BandSignal δ p x) (hq : BandSignal δ q y) :
    BandSignal δ (fun t => p t-q t) (x-y) := by
  refine ⟨hp.reg.sub hq.reg,hp.decay.sub hq.decay,fun z => ?_⟩
  rw [ft_sub hp.reg.int hq.reg.int,hp.rep,hq.rep,bandSignal,bandSignal,bandSignal,
    ← mul_sub,← (hp.decay.center z).tsum_sub (hq.decay.center z)]
  simp only [centerWave,Pi.sub_apply,sub_mul,Complex.ofReal_sub,mul_sub]

theorem BandSignal.mul (hp : BandSignal δ p x) (c : ℝ) :
    BandSignal δ (fun t => c*p t) (fun i => c*x i) := by
  refine ⟨hp.reg.mul c,hp.decay.mul c,fun z => ?_⟩
  have he : realFT (fun t => c*p t) z = c * realFT p z := by
    simp only [realFT,angularFT,Complex.ofReal_mul,mul_left_comm _ (c:ℂ),integral_const_mul]
  rw [he,hp.rep,bandSignal,bandSignal,mul_left_comm,← tsum_mul_left]
  congr 1
  apply tsum_congr
  intro i
  simp only [centerWave,Complex.ofReal_mul]
  ring

theorem passCoord_fast (hd : Width δ) (a : Source) : fastCoeffs (passCoord δ a) :=
  ⟨20,by norm_num,fun _ => (passCoord_bound hd a _).2⟩

theorem source_center (hd : Width δ) (a : Source) (z : Point) :
    bandSignal (passCoord δ a) z.val = realFT (lineImage δ a) z.val - ↑(triangleBand (2*z.val)) := by
  have := a.property
  let o : Point := ⟨0,by norm_num⟩
  have hz : ∑' i, passWave (passCoord δ a) 0 i = 1 := by
    simpa [o,phaseWave] using source_wave_sum hd a o
  have hf := passCoord_fast hd a
  rw [bandSignal,center_diff,(hf.wave _).tsum_sub (hf.wave _),hz,source_wave_sum hd a z,
    realFT,image_transform,mul_sub,mul_one]

theorem source_difference (hd : Width δ) (a b : Source) :
    BandSignal δ (fun t => lineImage δ a t-lineImage δ b t) (passCoord δ a-passCoord δ b) := by
  have ha := passCoord_fast hd a
  have hb := passCoord_fast hd b
  refine ⟨(regular_image hd a).sub (regular_image hd b),ha.sub hb,fun z => ?_⟩
  rw [ft_sub (image_int _ _) (image_int _ _)]
  by_cases h : z ∈ Point
  · let u : Point := ⟨z,h⟩
    have he : bandSignal (passCoord δ a) z - bandSignal (passCoord δ b) z =
        bandSignal (passCoord δ a-passCoord δ b) z := by
      rw [bandSignal,bandSignal,bandSignal,← mul_sub,← (ha.center z).tsum_sub (hb.center z)]
      simp only [centerWave,Pi.sub_apply,sub_mul,Complex.ofReal_sub,mul_sub]
    rw [← he]
    have hu (c : Source) := source_center hd c u
    change realFT (lineImage δ a) u.val - realFT (lineImage δ b) u.val =
      bandSignal _ u.val - bandSignal _ u.val
    rw [hu,hu]
    abel
  · have hz : 1 < |z| := lt_of_not_ge (fun he => h (abs_le.mp he))
    have he : 2 ≤ |2*z| := by rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)]; linarith
    simp only [realFT,image_transform,bandSignal,tri_zero he,Complex.ofReal_zero,zero_mul,sub_zero]

end Img.Proofs
