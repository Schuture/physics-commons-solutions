import ImgDefs

noncomputable section
namespace Img
open MeasureTheory

open scoped InnerProductSpace
open scoped ContDiff
open scoped Matrix
open scoped Topology

theorem minimum {Θ : Type} {m : ℕ} {β : Θ → Vec m} {M : Model Θ} {τ : ℝ}
    (h : ∃ n, succeeds β M τ n) :
    IsLeast {n | succeeds β M τ n} (photons β M τ) :=
  by sorry

theorem le_cam {X : Type} [Fintype X] {m : ℕ} {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (g : X → Vec m) (a b : Vec m) :
    (1 - tv p q) * sqDist a b ≤ 2 * (risk p g a + risk q g b) :=
  by sorry

theorem testing {X : Type} [Fintype X] {m : ℕ} {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (g : X → Vec m) (a b : Vec m)
    (h : tv p q ≤ 1/2) : sqDist a b / 16 ≤ max (risk p g a) (risk q g b) :=
  by sorry

theorem tv_tensor {X : Type} [Fintype X] {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (n : ℕ) :
    tv (tensor p n) (tensor q n) ≤ n * tv p q :=
  by sorry

theorem chi_tensor {X : Type} [Fintype X] {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (hac : Dominated p q) (n : ℕ) :
    1 + chiSq (tensor p n) (tensor q n) = (1 + chiSq p q)^n :=
  by sorry

theorem tv_chi {X : Type} [Fintype X] {p q : X → ℝ}
    (hq : IsLaw q) (hac : Dominated p q) :
    tv p q ≤ Real.sqrt (chiSq p q) / 2 :=
  by sorry

theorem chi_test {X : Type} [Fintype X] {p q : X → ℝ} {n : ℕ}
    (hp : IsLaw p) (hq : IsLaw q) (hac : Dominated p q)
    (h : n * chiSq p q ≤ Real.log 2) : tv (tensor p n) (tensor q n) ≤ 1/2 :=
  by sorry

theorem bias_variance {X : Type} [Fintype X] {p : X → ℝ} {m n : ℕ}
    (hp : IsLaw p) (f : X → Vec m) (b : Vec m) (hn : 0 < n) :
    risk (tensor p n) (average f n) b = sqDist (mean p f) b + variance p f / n :=
  by sorry

theorem ceiling_sufficient {Θ : Type} {m : ℕ} {E : Experiment Θ} (hv : E.Valid)
    {β : Θ → Vec m} {M : Model Θ} (ha : Accessible M E)
    {τ B V : ℝ} (f : E.X → Vec m)
    (hb : ∀ a, sqDist (mean (E.p a) f) (β a) ≤ B)
    (hV : ∀ a, variance (E.p a) f ≤ V) (hv' : 0 < V) (h : B < τ^2) :
    succeeds β M τ ⌈V / (τ^2 - B)⌉₊ :=
  by sorry

theorem sep_sq {m : ℕ} (hm : 0 < m) : 1/2 ≤ sep m ^ 2 :=
  by sorry

theorem binomial (q u : ℝ) (a : ℕ) :
    (↑(warp q u) : ℂ)^a =
      ∑ r ∈ Finset.range (a+1), coeff q a r * phase a r (q*u) :=
  by sorry

theorem binomial_norm {q : ℝ} (hs : 0 < Real.sin q) (a : ℕ) :
    ∑ r ∈ Finset.range (a+1), ‖coeff q a r‖ = (Real.sin q)⁻¹ ^ a :=
  by sorry

theorem cam_bound {q h : ℝ} {m a : ℕ} (hs : 0 < Real.sin q)
    (hh : 0 < h) (hmh : m*h ≤ 1/3) (ha : a ≤ m) (x : ℝ) :
    |camValue h q a x| ≤ 2 * (Real.sin q)⁻¹ ^ m :=
  by sorry

theorem explicit_counts {m : ℕ} {δ τ : ℝ} {D : Slit m}
    (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (H : ExplicitInputs D δ τ) :
    (qLower δ m < nQ D τ ∧ nQ D τ ≤ qUpper δ τ m) ∧
    (dLower δ m < nD D τ ∧ nD D τ ≤ dUpper δ τ m) :=
  by sorry

theorem qRate_eq {δ : ℝ} (hd : Width δ) (m : ℕ) :
    qRate δ m = ((Nat.factorial (halfUp m):ℝ) * (4/δ)^halfUp m)^2 :=
  by sorry

theorem dRate_eq {δ : ℝ} (hd : Width δ) (r : ℝ) (m : ℕ) :
    dRate δ r m = 1/r^2 * ((Nat.factorial m:ℝ) * (2/δ)^m)^2 :=
  by sorry

theorem radius_bounds {m : ℕ} {δ C : ℝ} (g : GramData m δ C) (hC : 0 < C)
    (hd : Width δ) : (m:ℝ) / C ≤ g.r ∧ g.r ≤ C * m / Real.sqrt δ :=
  by sorry

theorem allocated_variance {m : ℕ} {X Θ : Type} [Fintype X]
    {w : Fin m → Vec m} {d : Vec m} {p : Θ → Fin m → X → ℝ}
    (hm : 0 < m) (hw : ∀ i, 0 < len (w i)) (hd : ∀ i, 0 < d i)
    (hp : ∀ a i, IsLaw (p a i)) (a : Θ) (b : Vec m) (Y : Fin m → X → ℝ)
    {V : ℝ} (hY : ∀ i, ev (p a i) (fun x => Y i x ^ 2) ≤ V * d i ^ 2) :
    variance ((mixture p (allocation w d)).p a) (allocated w b (allocation w d) Y) ≤
      V * (∑ i, len (w i) * d i)^2 :=
  by sorry

theorem quantum_readout {m : ℕ} {δ C : ℝ} {D : Slit m}
    (H : QuantumBank D δ C) (hm : 0 < m) (hd : Width δ) (hC : 0 < C) :
    Nonempty (Readout D.beta D.joint ((64960*C^2)^2 / m) ((C * (32480*C)^2) * qRate δ m)) :=
  by sorry

theorem purified_necessary {Θ : Type} {m : ℕ} {β : Θ → Vec m}
    {M : Model Θ} {τ e : ℝ} {n : ℕ}
    (P : PurifiedPair β M e) (ht : Tolerance τ) (hs : succeeds β M τ n) :
    1/4 < n * e :=
  by sorry

theorem camera_readout {m : ℕ} {δ C : ℝ} {D : Slit m}
    {g : GramData m δ C} (H : CameraFit D g) (hd : Width δ) (hC : 0 < C) :
    Nonempty (Readout D.beta (repeated D.camera) ((2*C + 2*C^4) / m) (C^2 * dRate δ g.r m)) :=
  by sorry

theorem camera_chi {m : ℕ} {δ C : ℝ} {D : Slit m} {g : GramData m δ C}
    (P : CameraPair D g) (hv : D.camera.Valid) (hC : 0 < C) :
    chiSq (D.camera.p P.plus) (D.camera.p P.minus) ≤ C^4 * (g.r * bigS δ m)^2 :=
  by sorry

theorem sharp_counts {m : ℕ} {δ C r τ : ℝ} {D : Slit m}
    (H : SharpInputs D δ r C) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 0 < C)
    (hbq : (64960*C^2)^2 / m ≤ τ^2/2) (hbd : (2*C + 2*C^4) / m ≤ τ^2/2) :
    Between (1/(4*C)) (2*(C*(32480*C)^2)/τ^2 + 1) (nQ D τ) (qRate δ m) ∧
    Between (Real.log 2/C^4) (2*C^2/τ^2 + C^2) (nD D τ) (dRate δ r m) ∧
    (m:ℝ)/C ≤ r ∧ r ≤ C*m/Real.sqrt δ :=
  by sorry

theorem photon_counts {F : (m : ℕ) → ℝ → Slit m} {R : ℕ → ℝ → ℝ} {τ : ℝ}
    (ht : Tolerance τ) (H : SlitHyp F R) : SharpLaw F R τ :=
  by sorry

theorem affinity_tensor {X : Type} [Fintype X] {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (n : ℕ) :
    tv (tensor p n) (tensor q n) ^ 2 ≤ 1 - ((∑ i, Real.sqrt (p i * q i))^2)^n :=
  by sorry

theorem toy_hyp : SlitHyp Toy.slit (fun m _ => m) :=
  by sorry

theorem ports_card (m : ℕ) : Fintype.card (Port m) = m+1 :=
  by sorry

theorem port_law {m : ℕ} {h : ℕ → ℝ} (hm : 0 < m) (hc : power m h ≤ 1) :
    IsLaw (port m h) :=
  by sorry

theorem diff_mean {m j : ℕ} (h : ℕ → ℝ) (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (diffStat m j) = h (j-1) * h j :=
  by sorry

theorem sq_even {m j : ℕ} (h : ℕ → ℝ) (he : m%2=0) (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (sqStat m j) = h j^2 :=
  by sorry

theorem sq_odd {m j : ℕ} (h : ℕ → ℝ) (ho : m%2=1) (hj : 0 < j) (hk : j ≤ halfUp m) :
    |ev (port m h) (sqStat m j) - h j^2| ≤ 2^(halfUp m-j) * h (halfUp m)^2 :=
  by sorry

theorem diff_second {m j : ℕ} {h : ℕ → ℝ} {δ C : ℝ}
    (hd : Width δ) (hC : 1 ≤ C) (hc : power m h ≤ 1)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (fun x => diffStat m j x ^ 2) ≤ 2*C^2 * scale δ (j-1)^2 :=
  by sorry

theorem sq_second {m j : ℕ} {h : ℕ → ℝ} {δ C : ℝ}
    (hd : Width δ) (hc : power m h ≤ 1)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (hj : 0 < j) (hk : j ≤ halfUp m) :
    ev (port m h) (fun x => sqStat m j x ^ 2) ≤ 32*C^2 * scale δ j^2 :=
  by sorry

theorem port_second {m : ℕ} {δ C : ℝ} {h ell : ℕ → ℝ}
    (hd : Width δ) (hC : 1 ≤ C) (hc : power m h ≤ 1)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (he : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j) (i : Fin m) :
    ev (port m h) (fun x => yPort δ ell x i ^ 2) ≤ 128*C^6 :=
  by sorry

theorem port_error {m : ℕ} {δ C : ℝ} {h ell : ℕ → ℝ}
    (hd : Width δ) (hC : 1 ≤ C)
    (hs : ∀ t ≤ halfUp m, h t ^ 2 ≤ C^2 * scale δ t ^ 2)
    (he : ∀ j ≤ halfUp m, |ell j| ≤ C / scale δ j) (i : Fin m) :
    |mean (port m h) (yPort δ ell) i - idealPort δ ell h i| ≤ 2*C^4 * omitted δ i :=
  by sorry

theorem stable_inverse {m : ℕ} {G : Square m}
    (h : ∀ i, ∑ j, |G i j - (if i=j then 1 else 0)| < 71/100) :
    ∃ A, inversePair G A ∧ rowBound A (1/(1-71/100)) :=
  by sorry

theorem inverse_parity {m : ℕ} {G A : Square m}
    (hg : IsParity G) (ha : inversePair G A) : IsParity A :=
  by sorry

theorem calibrated_risk {m : ℕ} {Θ : Type} {E : Experiment Θ}
    {Y : E.X → Vec m} {β : Θ → Vec m} {δ C B V : ℝ}
    (H : Calibrated β E Y δ C B V) (hv : E.Valid)
    (hC : 0 < C) (hd : Width δ) (hB : 0 ≤ B) (hV : 0 ≤ V) :
    ∃ A, inversePair H.net.G A ∧ rowBound A (1/(1-71/100)) ∧
      ∀ a n, 0 < n →
      risk (tensor (E.p a) n) (average (portEstimate δ H.conv H.net A Y) n) (β a) ≤
        (259840*C*B*(δ/m))^2 + (16*V*(64960*C)^2) * qRate δ m / n :=
  by sorry

theorem receiver_calibrated {m : ℕ} {δ C : ℝ} {D : Slit m}
    (H : Receiver D δ C) (hm : 0 < m) (hd : Width δ) (hC : 1 ≤ C) :
    Nonempty (Calibrated D.beta (portChannel m H.μ H.h) (yPort δ H.ell)
      δ C (2*C^4+C) (128*C^6)) :=
  by sorry

theorem fixed_receiver {F : (m : ℕ) → ℝ → Slit m} {τ : ℝ}
    (ht : Tolerance τ) (H : ReceiverHyp F) : ReceiverLaw F τ :=
  by sorry

theorem label_pair {U X : Type} [MeasurableSpace U] {μ : Measure U}
    [IsProbabilityMeasure μ] [Fintype X] {m : ℕ}
    (L : Labels U X) (A : Frame μ m) (h : Fintype.card X ≤ m) :
    ∃ b c : Density μ, (L.channel μ).p b = (L.channel μ).p c ∧
      4 ≤ sqDist (A.target b) (A.target c) :=
  by sorry

theorem minimum_labels {U X : Type} [MeasurableSpace U] {μ : Measure U}
    [IsProbabilityMeasure μ] [Fintype X] {m : ℕ}
    (L : Labels U X) (A : Frame μ m) (h : Fintype.card X ≤ m)
    (n : ℕ) (est : (Fin n → X) → Vec m) :
    1 ≤ worst A.target (repeatExp (L.channel μ) n) est :=
  by sorry

theorem factorial_log {m : ℕ} (hm : 0 < m) :
    1 ≤ Real.log (Nat.factorial m) - m*Real.log m + m ∧
    Real.log (Nat.factorial m) - m*Real.log m + m ≤ 1 + Real.log m :=
  by sorry

theorem sharp_precision {D : Family} {r : Cost} {τ : ℝ} (h : SharpLaw D r τ) :
    PreciseLog (quantumCost D τ) 1 ∧ PreciseLog (cameraCost D τ) 2 :=
  by sorry

theorem log_laws {D : Family} {r : Cost} {τ : ℝ} (ht : Tolerance τ) (h : SlitHyp D r) :
    LogLaws D τ :=
  by sorry

theorem lambert_spec {z : ℝ} (hz : 0 ≤ z) :
    0 ≤ lambert z ∧ lambert z * Real.exp (lambert z) = z :=
  by sorry

theorem lambert_unique {x z : ℝ} (hx : 0 ≤ x) (he : x*Real.exp x = z) :
    x = lambert z :=
  by sorry

theorem inverse_law {N : Cost} {a : ℝ} (ha : 1 ≤ a)
    (ha' : a ≤ 2) (hp : PreciseLog N a) : InverseLaw N a :=
  by sorry

theorem exposure_ratio {Q D : Cost} (hq : PreciseLog Q 1)
    (hd : PreciseLog D 2) : ExposureRatio Q D 2 :=
  by sorry

theorem inverse_slit {F : Family} {r : Cost} {τ : ℝ}
    (ht : Tolerance τ) (h : SlitHyp F r) :
    HasOrders (quantumCost F τ) ∧ HasOrders (cameraCost F τ) ∧
    InverseLaw (quantumCost F τ) 1 ∧ InverseLaw (cameraCost F τ) 2 ∧
    ExposureRatio (quantumCost F τ) (cameraCost F τ) 2 :=
  by sorry

theorem tilt_pos (m : ℕ) (b : Bool) (θ : ℝ) :
    0 < tilt m b θ :=
  by sorry

theorem tilt_mass {m : ℕ} (hm : 0 < m) (b : Bool) :
    ∫ θ in (0:ℝ)..Real.pi, tilt m b θ = 1 :=
  by sorry

theorem tilt_diff_bound (m : ℕ) (θ : ℝ) :
    |tilt m true θ - tilt m false θ| ≤ 1/Real.pi :=
  by sorry

theorem arc_cancel {m j : ℕ} (hj : j < m) :
    arc m true (fun u => u^j) = arc m false (fun u => u^j) :=
  by sorry

theorem arc_separation (m : ℕ) :
    arc m true (legCoord m) - arc m false (legCoord m) = sep m :=
  by sorry

theorem finite_log_errors {m : ℕ} {D : Slit m} {δ τ : ℝ}
    (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (H : ExplicitInputs D δ τ) :
    (0 < (nQ D τ:ℝ) ∧ |Real.log (nQ D τ) - growth m δ| ≤ logConstant τ*(m+logScale m δ)) ∧
    (0 < (nD D τ:ℝ) ∧ |Real.log (nD D τ) - 2*growth m δ| ≤ logConstant τ*(m+logScale m δ)) :=
  by sorry

theorem explicit_log_laws {D : Family} {τ : ℝ} (ht : Tolerance τ)
    (h : ExplicitHyp D τ) : LogLaws D τ :=
  by sorry

theorem depth_characterization (δ z : ℝ) (m : ℕ) :
    depth δ z m ≤ m/2 ∧
    (depth δ z m ≠ 0 → scale δ (m/2-depth δ z m)^2 ≤ z) ∧
    ∀ j, depth δ z m < j → j ≤ m/2 → z < scale δ (m/2-j)^2 :=
  by sorry

theorem penalty_bounds {δ z : ℝ} (hd : Width δ) (hz : 0 ≤ z) (m : ℕ) :
    penalty δ z m ≤ z / scale δ (m/2)^2 ∧
    z / scale δ (m/2)^2 ≤ penalty δ z m + penalty δ z m ^ 2 :=
  by sorry

theorem programScale_sq {m : ℕ} {δ z : ℝ} (hd : Width δ) (hz : 0 ≤ z) (hm : 0 < m) :
    Between (1/4) 2 (programScale δ z m ^ 2) (noiseRate δ z m) :=
  by sorry

theorem stray_moments {X : Type} [Fintype X] {p q : X → ℝ} {η z M : ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (he : 0 < η) (he' : η ≤ 1)
    (hz : 0 ≤ z) (hz' : z ≤ 1/4) (f : X → ℝ) (hf : ∀ x, |f x| ≤ M) :
    IsLaw (stray p q η z) ∧
    ev (stray p q η z) (corrected f η z) - z * ev q f / (1-z) = ev p f ∧
    ev (stray p q η z) (fun x => corrected f η z x ^ 2) ≤
      2 / η * (ev p (fun x => f x^2) + z * M^2) :=
  by sorry

theorem geometric_power (M : ℝ) (n : ℕ) :
    ∑ y : Levels n, level M y ^ 2 ≤ 8/3 * M^2 :=
  by sorry

theorem dark_routing {X : Type} [Fintype X] {M : ℝ} (hM : 0 < M) (f : X → ℝ) (hf : ∀ x, |f x| ≤ M) :
    ∃ n : ℕ, ∃ K : X → Levels n → ℝ,
      (∀ x, IsLaw (K x) ∧ ev (K x) (level M) = f x ∧
        ev (K x) (fun y => level M y ^ 2) ≤ 4 * f x^2) ∧
      ∀ p : X → ℝ, IsLaw p → IsLaw (route p K) ∧ ev (route p K) (level M) = ev p f ∧
        ∀ z, 0 ≤ z → detectorPower (route p K) (level M) z ≤
          4*ev p (fun x => f x^2) + (8/3)*z*M^2 :=
  by sorry

theorem poisson_power {X : Type} {p : X → ℝ} [Fintype X] (hp : IsLaw p) (f : X → ℝ) {N z : ℝ}
    (hN : 0 < N) (hz : 0 ≤ z) :
    Centered (arrayLaw p N z) (fun k => arrayStat f N z k - ev p f) (detectorPower p f z / N) :=
  by sorry

theorem sqrt_residual {u v a b : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (he : u-v = a+b)
    (hz : v = 0 → a = 0) :
    (Real.sqrt u - Real.sqrt v)^2 ≤ 4*a^2/v + 2*|b| :=
  by sorry

theorem dark_bound {X : Type} [Fintype X] {p q a b e : X → ℝ} {z A B E : ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (hz : 0 ≤ z)
    (he : ∀ x, p x - q x = a x + b x + e x)
    (hac : ∀ x, q x = 0 → a x = 0)
    (ha : ∑ x, a x ^ 2 / q x ≤ A)
    (hb : (∑ x, |b x|)^2 ≤ z*B)
    (hr : ∑ x, |e x| ≤ E) (hB : 0 ≤ B) :
    darkDistance p q z ≤ 8*(A+B) + 2*E :=
  by sorry

theorem poisson_affinity {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    affinity (poisson u) (poisson v) =
    Real.exp (-((Real.sqrt u - Real.sqrt v)^2) / 2) :=
  by sorry

theorem poisson_array {X : Type} [Fintype X] (p q : X → ℝ) {N : ℝ} (hN : 0 ≤ N) (z : ℝ) :
    ∑ x, (Real.sqrt (N*(p x+z)) - Real.sqrt (N*(q x+z)))^2 =
    N * darkDistance p q z :=
  by sorry

theorem adaptive_affinity {T : CounterTree} {B : ℝ} (h : T.Budget B) :
    DiscreteLaw T.left ∧ DiscreteLaw T.right ∧
    Real.exp (-B/2) ≤ affinity T.left T.right ∧
    totalVar T.left T.right ^ 2 ≤ 1 - Real.exp (-B) :=
  by sorry

theorem adaptive_necessary {T : CounterTree} {B : ℝ} {m : ℕ} {a b : Vec m} {τ : ℝ} {g : T.Hist → Vec m}
    (h : T.Budget B) (hs : 8*τ^2 < sqDist a b)
    (hl : uniformRisk T.left g a (τ^2)) (hr : uniformRisk T.right g b (τ^2)) :
    1/4 < B :=
  by sorry

theorem program_bounds {P : Program} {m : ℕ} {δ z C : ℝ}
    (h : ProgramBounds P m δ z C) (hd : Width δ) (hC : 0 < C) :
    1 ≤ C * optimum P z ∧ Between (1/(2*C)) C (optimum P z) (programScale δ z m) :=
  by sorry

theorem known_noise {P : Program} {Θ Λ : Type} {m : ℕ} {δ C τ z η : ℝ}
    {β : Θ → Vec m} {M : Λ → Model Θ}
    (H : KnownInputs β M C (optimum P z) η) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    robust β M τ (knownCount β M τ) ∧ NoisyLaw (knownCount β M τ) P m δ z η C τ :=
  by sorry

theorem dark_noise {P : Program} {Θ : Type} {m : ℕ} {δ C τ z η : ℝ}
    {β : Θ → Vec m} {M : CountModel Θ}
    (H : DarkInputs β M C (optimum P z) z η) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    countSuccess β M τ (darkCount β M τ) ∧ NoisyLaw (darkCount β M τ) P m δ z η C τ :=
  by sorry

theorem bessel_finite {p d : ℕ} {u : Fin p → Vec d} (h : OrthogonalRows u) (x : Vec d) :
    ∑ i, dot (u i) x ^ 2 ≤ lenSq x :=
  by sorry

theorem assouad {p d : ℕ} {u : Fin p → Vec d} {Θ : Type}
    {E : Experiment Θ} {β : Θ → Vec d} {A : Cube p → Θ}
    (hp : 0 < p) (h : OrthogonalRows u) (hv : E.Valid)
    (gap : ∀ x i, (dot (u i) (β (A x)) - dot (u i) (β (A (flipBit i x))))^2 = 4 / (9*p))
    (near : ∀ x i, tv (E.p (A x)) (E.p (A (flipBit i x))) ≤ 1/2)
    (g : E.X → Vec d) :
    (Fintype.card (Cube p):ℝ)/18 ≤ ∑ x, risk (E.p (A x)) g (β (A x)) :=
  by sorry

theorem packet_density {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {d p : ℕ} {A : Frame μ d} (H : Packet A p) :
    ∃ D : Cube p → Density μ, ∀ x, (D x).f = packetF H x :=
  by sorry

theorem packet_gap {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {d p : ℕ} {A : Frame μ d} {H : Packet A p} {D : Cube p → Density μ}
    (hD : ∀ x, (D x).f = packetF H x) (x : Cube p) (i : Fin p) :
    (dot (H.dirs i) (A.target (D x)) - dot (H.dirs i) (A.target (D (flipBit i x))))^2 =
      4 / (9*p) :=
  by sorry

theorem packet_chi {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {d p : ℕ} {A : Frame μ d} {H : Packet A p} {D : Cube p → Density μ}
    {X : Type} [Fintype X] (hD : ∀ x, (D x).f = packetF H x) (L : Labels U X)
    (x : Cube p) (i : Fin p) :
    Dominated ((L.channel μ).p (D x)) ((L.channel μ).p (D (flipBit i x))) ∧
    chiSq ((L.channel μ).p (D x)) ((L.channel μ).p (D (flipBit i x))) ≤
      16/3 * ∑ y, packetImage L H i y ^ 2 / floorMass L μ y :=
  by sorry

theorem disk_dimension (m : ℕ) :
    diskDim m + 1 = (m+2).choose 2 ∧ 2 * diskDim m = m * (m+3) :=
  by sorry

theorem band_choose {m p j : ℕ} (hm : 0 < m) (hb : band m p) (hj : j ≤ m/2) (hj' : m/2 ≤ j+p) :
    (m.choose (m/2):ℝ) ≤ 2*m.choose j :=
  by sorry

theorem disk_total_upper {m : ℕ} {δ C : ℝ} {r : Vec (m+1)}
    (hm : 0 < m) (hd : Width δ) (h : DiskRadii δ C r) :
    diskTotal δ r ≤ 48*C^2*diskDRate δ m :=
  by sorry

theorem band_E_lower {m p : ℕ} {δ C : ℝ} {r : Vec (m+1)}
    (hm : 0 < m) (hd : Width δ) (h : DiskRadii δ C r)
    (hb : band m p) (i : Fin (m+1)) (hi : m/2 ≤ shortIndex i + p) :
    δ * diskDRate δ m ≤ 6400*C^2*p*diskE δ r i :=
  by sorry

theorem point_score_readout {U X : Type} [MeasurableSpace U] {μ : Measure U} [Fintype X]
    {m : ℕ} {L : Labels U X} {A : Frame μ m} {B V : ℝ} (H : PointScore A L B V) :
    Nonempty (Readout A.target (repeated (L.channel μ)) B V) :=
  by sorry

theorem disk_labels {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {X : Type} {m : ℕ} [Fintype X] (L : Labels U X) (A : Frame μ (diskDim m))
    (h : Fintype.card X < (m+2).choose 2) (n : ℕ)
    (g : (Fin n → X) → Vec (diskDim m)) :
    1 ≤ worst A.target (repeatExp (L.channel μ) n) g :=
  by sorry

theorem disk_counts {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {m : ℕ} {δ C B τ : ℝ} {D : Disk μ m}
    (H : DiskInputs D δ C B) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 1 ≤ C) (hb : B ≤ τ^2/2) :
    DiskCounts D δ C τ H.r H.ports :=
  by sorry

theorem disk_law {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {τ : ℝ} {F : DiskFamily μ} (ht : Tolerance τ) (h : DiskHyp F) : DiskLaw F τ :=
  by sorry

theorem factorial_fine {m : ℕ} (hm : 0 < m) :
    3/4 + 1/(4*(m:ℝ)) ≤ Real.log m.factorial - (m+1/2)*Real.log m + m ∧
    Real.log m.factorial - (m+1/2)*Real.log m + m ≤ 1 :=
  by sorry

theorem disk_coarse {Q D : Cost} (h : DiskPrecision Q D) : DiskCoarse Q D :=
  by sorry

theorem disk_coordinate_ratio {Q D : Cost} (hQ : PreciseLog Q 1) (hD : PreciseLog D 2) :
    CoordinateRatio Q D :=
  by sorry

theorem disk_logs {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {F : DiskFamily μ} {τ : ℝ} (ht : Tolerance τ) (h : DiskHyp F) :
    DiskPrecision (diskQuantum F τ) (diskCamera F τ) ∧
    DiskCoarse (diskQuantum F τ) (diskCamera F τ) ∧
    LogLaw (diskQuantum F τ) 1 ∧ LogLaw (diskCamera F τ) 2 ∧
    LogLaw (fun m δ => diskCamera F τ m δ / diskQuantum F τ m δ) 1 ∧
    HasOrders (diskQuantum F τ) ∧ HasOrders (diskCamera F τ) ∧
    InverseLaw (diskQuantum F τ) 1 ∧ InverseLaw (diskCamera F τ) 2 ∧
    ExposureRatio (diskQuantum F τ) (diskCamera F τ) 2 ∧
    CoordinateRatio (diskQuantum F τ) (diskCamera F τ) :=
  by sorry

theorem poly_legendre {m : ℕ} (i : Fin m) (x : ℝ) :
    poly (legMatrix m) i x = legCoord (i.val+1) x :=
  by sorry

theorem coeff_legendre {m : ℕ} (i : Fin m) :
    ∑ j, |legMatrix m i j| ≤ Real.sqrt (multiplicity i) * 4^(i.val+1) :=
  by sorry

theorem legendre_abs {x : ℝ} (hx : |x| ≤ 1) (n : ℕ) : |legendre n x| ≤ 1 :=
  by sorry

theorem legendre_lip {x y : ℝ} (hx : |x| ≤ 1) (hy : |y| ≤ 1) (n : ℕ) :
    |legendre n y - legendre n x| ≤ n * ‖arcPoint y - arcPoint x‖ :=
  by sorry

theorem warp_arc {q u : ℝ} (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) :
    ‖arcPoint (warp q u) - arcPoint u‖ ≤ q^2 :=
  by sorry

theorem aperture_error {q u : ℝ} (hq : 0 < q) (hq' : q ≤ 1/4) (hu : |u| ≤ 1) :
    |aperture q u - 1| ≤ q^2 :=
  by sorry

theorem explicit_approx {m : ℕ} {q : ℝ} {Θ : Type} (L : Mixtures Θ) (β : Θ → Vec m)
    (ht : ∀ a j, β a j = L.integral a (legCoord (j.val+1))) (hq : 0 < q) (hq' : q ≤ 1/4) :
    Approximation L β (legMatrix m) q (aperture q) ∧
    Approximation L β (legMatrix m) q (fun _ => 1) :=
  by sorry

theorem pair_symmetric {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (v w : E) : (pairOperator v w).IsSymmetric :=
  by sorry

theorem pair_power {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {v w x : E} (ha : ‖⟪v,x⟫_ℂ‖ ≤ 1) (hb : ‖⟪w,x⟫_ℂ‖ ≤ 1) :
    ‖pairOperator v w x‖^2 ≤ (‖v‖^2 + ‖w‖^2)/2 :=
  by sorry

theorem spectral_basis {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {d : ℕ} [FiniteDimensional ℂ E] (T : E →ₗ[ℂ] E) (hT : T.IsSymmetric)
    (hd : Module.finrank ℂ E = d) :
    ∃ B : OrthonormalBasis (Fin d) ℂ E, ∃ f : Option (Fin d) → ℝ, ∀ x : E,
      (ev (born B x) f : ℂ) = ⟪x,T x⟫_ℂ ∧
      ev (born B x) (fun i => f i ^ 2) = ‖T x‖^2 :=
  by sorry

theorem grid_mode_norm {m a : ℕ} {h : ℝ} (hh : 0 < h) (q : ℝ) (ha : a ≤ halfUp m) :
    ‖gridMode m h q a‖^2 = 2/h * ∑ r ∈ Finset.range (a+1), ‖coeff q a r‖^2 :=
  by sorry

theorem grid_overlap {m a : ℕ} {h : ℝ} (hh : 0 < h) (ha : a ≤ halfUp m) (q u : ℝ) :
    ⟪gridMode m h q a,gridState m h q u⟫_ℂ = ↑(Real.sinc (q*u/2) * warp q u ^ a) :=
  by sorry

theorem spectral_grid {m : ℕ} {h q : ℝ} {Θ : Type} {M : Model Θ} {L : Mixtures Θ}
    (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (hq : 0 < q) (hq' : q ≤ 1/4) (ha : GridAccess M L m h q) :
    Nonempty (SpectralData M L h q m) :=
  by sorry

theorem density_le_cam {X : Type} [MeasureSpace X] {p q : X → ℝ} {m : ℕ} (hp : IsPDF p) (hq : IsPDF q)
    {g : X → Vec m} {a b : Vec m}
    (ha : Integrable (fun x => p x * sqDist (g x) a))
    (hb : Integrable (fun x => q x * sqDist (g x) b)) :
    (1 - densityTV p q) * sqDist a b ≤ 2 * (densityRisk p g a + densityRisk q g b) :=
  by sorry

theorem density_tv_chi {X : Type} [MeasureSpace X] {p q : X → ℝ} (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => (p x - q x)^2 / q x)) :
    densityTV p q ≤ Real.sqrt (chiInt p q) / 2 :=
  by sorry

theorem density_chi_tensor {X : Type} [MeasureSpace X] [SigmaFinite (volume : Measure X)] {p q : X → ℝ} (hp : IsPDF p) (hq : IsPDF q) (hpos : ∀ x, 0 < q x)
    (hi : Integrable (fun x => (p x - q x)^2 / q x)) (n : ℕ) :
    Integrable (fun x => (tensor p n x - tensor q n x)^2 / tensor q n x) ∧
    1 + chiInt (tensor p n) (tensor q n) = (1 + chiInt p q)^n :=
  by sorry

theorem density_necessary {X : Type} [MeasureSpace X] [SigmaFinite (volume : Measure X)] {Θ : Type} {m n : ℕ} {β : Θ → Vec m} {τ : ℝ} {a b : Θ} {P : Θ → X → ℝ}
    (hsep : 16 * τ^2 < sqDist (β a) (β b)) (hp : IsPDF (P a)) (hq : IsPDF (P b))
    (hpos : ∀ x, 0 < P b x) (hi : Integrable (fun x => (P a x-P b x)^2/P b x))
    (hs : densitySuccess β P τ n) : Real.log 2 < n * chiInt (P a) (P b) :=
  by sorry

theorem density_average {X : Type} [MeasureSpace X] [SigmaFinite (volume : Measure X)] {p : X → ℝ} {m n : ℕ} (hp : IsPDF p) {g : X → Vec m} {u v : Vec m}
    (hf : ∀ j, Expect p (fun x => g x j) (u j))
    (hg : ∀ j, Expect p (fun x => g x j ^ 2) (v j)) (hn : 0 < n) (c : Vec m) :
    Expect (tensor p n) (fun x => sqDist (average g n x) c)
      (sqDist u c + (∑ j, (v j-u j^2))/n) :=
  by sorry

theorem arc_integral (m : ℕ) (b : Bool) {f : ℝ → ℝ} (hf : Continuous f) :
    (∫ u, f u.val ∂arcMeasure m b) = arc m b f :=
  by sorry

theorem hard_sources {m : ℕ} (hm : 0 < m) :
    ∃ a : Bool → Source, (∀ b, (a b).val = arcMeasure m b) ∧
    (∀ δ b, lineImage δ (a b) = slitImage m b δ) ∧
    ∃ j : Fin m, j.val + 1 = m ∧
      slitBeta m (a true) j - slitBeta m (a false) j = sep m :=
  by sorry

theorem camera_floor {δ : ℝ} (hd : Width δ) (m : ℕ) (b : Bool) (x : ℝ) :
    25*δ^2/(288*Real.pi*(1+x^2)) ≤ slitImage m b δ x :=
  by sorry

theorem tilted_chi {m : ℕ} {δ : ℝ} (hd : Width δ) (hm : 0 < m) :
    Integrable (fun x => (slitImage m true δ x - slitImage m false δ x)^2 /
      slitImage m false δ x) ∧
    chiInt (slitImage m true δ) (slitImage m false δ) ≤
      576/25*(1+(m+1:ℝ)^2/4)*taylorE δ m^2/δ^2 :=
  by sorry

theorem line_monomial {m : ℕ} {δ h : ℝ} (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (a : Source) (i : Fin (m+1)) :
    Expect (lineImage δ a) (camValue h (h*δ) i)
      (allObjects.integral a (fun u => warp (h*δ) u ^ (i:ℕ))) :=
  by sorry

theorem line_sufficient {m : ℕ} {δ τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    :
    densitySuccess (slitBeta m) (lineImage δ) τ (dUpper δ τ m) :=
  by sorry

theorem taylor_cancel {m : ℕ} {f : ℝ → ℝ} {c : ℝ} (hm : 0 < m) (hf : ContDiff ℝ ∞ f)
    (hc : ∀ x, |iteratedDeriv m f x| ≤ c) :
    |arc m true f - arc m false f| ≤ c / (Nat.factorial m : ℝ) :=
  by sorry

theorem form_derivative {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {δ a b : ℝ} {f g : ℝ → E} (B : E →L[ℝ] E →L[ℝ] ℝ)
    (hB : ∀ v w, |B v w| ≤ ‖v‖ * ‖w‖)
    (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g)
    (hu : ∀ k x, ‖iteratedDeriv k f x‖ ≤ a*δ^k)
    (hv : ∀ k x, ‖iteratedDeriv k g x‖ ≤ b*δ^k) (m : ℕ) (x : ℝ) :
    |iteratedDeriv m (fun y => B (f y) (g y)) x| ≤ a*b*(2*δ)^m :=
  by sorry

theorem povm_contraction {T Y : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
    [Fintype Y] {ν : Measure T} [IsProbabilityMeasure ν] {B : Effects T Y}
    (H : POVM ν B) (v w : Beam T) :
    ∑ y, |B y v w| ≤ ‖v‖ * ‖w‖ :=
  by sorry

theorem hybrid {n : ℕ} {p q : Measure Point} [IsProbabilityMeasure p] [IsProbabilityMeasure q]
    {f : ArrayPoint (n+1) → ℝ} {C : ℝ} (hf : Continuous f)
    (h : ∀ i : Fin (n+1), ∀ u : ArrayPoint n,
      |(∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂p) -
       (∫ x, f (Fin.insertNth (α:=fun _ => Point) i x u) ∂q)| ≤ C) :
    |(∫ u, f u ∂copies p (n+1)) - (∫ u, f u ∂copies q (n+1))| ≤ (↑(n+1):ℝ)*C :=
  by sorry

theorem slit_tv {m n : ℕ} {δ : ℝ} {E : Experiment Source} {a : Bool → Source}
    (hm : 0 < m) (hd : 0 < δ) (H : E ∈ slitJoint δ n)
    (ha : ∀ b, (a b).val = arcMeasure m b) :
    2 * tv (E.p (a true)) (E.p (a false)) ≤ n*taylorE δ m :=
  by sorry

theorem slit_valid {n : ℕ} {δ : ℝ} {E : Experiment Source} (H : E ∈ slitJoint δ n) : E.Valid :=
  by sorry

theorem grid_bessel {m : ℕ} {h : ℝ} (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (v : Beam Point) :
    ‖projectGrid m h v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit :=
  by sorry

theorem projection_plane {m : ℕ} {h : ℝ} (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ u : ℝ) :
    projectGrid m h (plane δ u) = gridState m h (h*δ) u :=
  by sorry

theorem grid_povm {m : ℕ} {h : ℝ} (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3)
    (B : Fin (m+1) → GridBasis m) : POVM uniformSlit (gridPOVM h B) :=
  by sorry

theorem grid_single {m : ℕ} {h : ℝ} (hm : 0 < m) (hh : 0 < h) (hmh : m*h ≤ 1/3) (δ : ℝ)
    (B : Fin (m+1) → GridBasis m) :
    BornSingle δ (randomized (gridExperiment allObjects h (h*δ) B)) :=
  by sorry

theorem joint_sufficient {m : ℕ} {δ τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    succeeds (slitBeta m) (slitJoint δ) τ (qUpper δ τ m) :=
  by sorry

theorem joint_explicit {m : ℕ} {δ τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    qLower δ m < jointCount m δ τ ∧ jointCount m δ τ ≤ qUpper δ τ m :=
  by sorry

theorem base_transform (t : ℝ) :
    angularFT (fun x => ↑(baseImage x)) t = ↑(triangleBand t) :=
  by sorry

theorem image_transform (δ : ℝ) (a : Source) (t : ℝ) :
    angularFT (fun x => ↑(lineImage δ a x)) t =
      ↑(triangleBand t) * ∫ u, phaseWave t (δ*u.val) ∂a.val :=
  by sorry

theorem line_transfer (δ : ℝ) : LineTransfer δ :=
  by sorry

theorem slit_band_size {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) (t : ℝ) :
    ‖bandContrast m δ t‖ ≤ triangleBand t * taylorE δ m :=
  by sorry

theorem band_lipschitz {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) (t s : ℝ) :
    ‖bandContrast m δ t - bandContrast m δ s‖ ≤
      ((m+1:ℝ)/2 * taylorE δ m) * |t-s| :=
  by sorry

theorem band_energy {f : ℝ → ℂ} {R M : ℝ} (hf : Continuous f) (hi : Integrable f) (hr : 0 < R)
    (hb : ∀ t, ‖angularFT f t‖ ≤ M) (hs : ∀ t, R ≤ |t| → angularFT f t = 0) :
    (∫ x, ‖f x‖^2) ≤ R/Real.pi*M^2 :=
  by sorry

theorem energy_weight {f : ℝ → ℂ} {L : ℝ} (hf : Continuous f) (hi : Integrable f)
    (hs : ∀ t, 2 ≤ |t| → angularFT f t = 0)
    (hl : ∀ t s, ‖angularFT f t - angularFT f s‖ ≤ L*|t-s|)
    (hw : Integrable (fun x => x^2 * ‖f x‖^2)) :
    (∫ x, x^2 * ‖f x‖^2) ≤ 2/Real.pi * L^2 :=
  by sorry

theorem line_power {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) : LinePower m δ :=
  by sorry

theorem camera_explicit {m : ℕ} {δ τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    dLower δ m < lineCount m δ τ ∧ lineCount m δ τ ≤ dUpper δ τ m :=
  by sorry

theorem optical_errors {m : ℕ} {δ τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    (0 < slitQ τ m δ ∧ |Real.log (slitQ τ m δ) - growth m δ| ≤ logConstant τ*(m+logScale m δ)) ∧
    (0 < slitD τ m δ ∧ |Real.log (slitD τ m δ) - 2*growth m δ| ≤ logConstant τ*(m+logScale m δ)) :=
  by sorry

theorem optical_log_laws {τ : ℝ} (ht : Tolerance τ) :
    LogLaw (slitQ τ) 1 ∧ LogLaw (slitD τ) 2 ∧ LogLaw (slitRatio τ) 1 :=
  by sorry

theorem legendre_series (n : ℕ) (θ : ℝ) : legendre n (Real.cos θ) = legSeries n θ :=
  by sorry

theorem cheb_conversion {m n : ℕ} {u : ℝ} (hn : n ≤ m) (hu : |u| ≤ 1) :
    legCoord n u = ∑ j ∈ Finset.range (m+1), chebCoeff n j * chebT j u :=
  by sorry

theorem chebCoeff_size (n j : ℕ) : chebCoeff n j ≤ 2*Real.sqrt 2 :=
  by sorry

theorem chebCoeff_diag {n : ℕ} (hn : 0 < n) :
    chebCoeff n n = 2*sep n :=
  by sorry

theorem target_chebT (m : ℕ) (a : Source) :
    slitBeta m a = combine (fun i j => thetaT m j i) (thetaOffset m) (tMoment m a) :=
  by sorry

theorem target_chebC (m : ℕ) (a : Source) (j : Fin m) :
    slitBeta m a j = thetaOffset m j + dot (thetaC m j) (cMoment m a) :=
  by sorry

theorem passive_povm {m : ℕ} {A : ℕ → Tap} (hm : 0 < m) (hA : Passive m A) : POVM uniformSlit (portEffects m A) :=
  by sorry

theorem port_plane {m : ℕ} {δ C : ℝ} (H : SlitNetwork m δ C) (u : Point) (y : Port m) :
    portEffects m H.A y (plane δ u.val) (plane δ u.val) = port m (H.h u) y :=
  by sorry

theorem network_born {m : ℕ} {δ C : ℝ} (hm : 0 < m) (H : SlitNetwork m δ C) : BornSingle δ H.channel :=
  by sorry

theorem network_cost {m : ℕ} {δ C τ : ℝ} (H : SlitNetwork m δ C) (hm : 0 < m) (hd : Width δ)
    (ht : 0 < τ) (hC : 3 ≤ C) (hb : (259840*C*(2*C^4+C))^2 / m ≤ τ^2 / 2) :
    ∃ n, succeeds (slitBeta m) (repeated H.channel) τ n ∧
      (n:ℝ) ≤ (2*(16*(128*C^6)*(64960*C)^2)/τ^2+1)*qRate δ m :=
  by sorry

theorem tv_affinity {X : Type} [Fintype X] {p q : X → ℝ} (hp : IsLaw p) (hq : IsLaw q) :
    tv p q ^ 2 ≤ 1 - finiteAffinity p q ^ 2 :=
  by sorry

theorem cholesky_total {m : ℕ} {δ C : ℝ} (H : CholeskyControl m δ C) (hd : Width δ) (hC : 0 ≤ C) :
    H.total ≤ 4 * (C * qScale δ m ^ 2) :=
  by sorry

theorem sharp_test {m : ℕ} {δ C : ℝ} (H : CholeskyControl m δ C) (hm : 0 < m) (hd : Width δ) (hC : 0 ≤ C) :
    Nonempty (PurifiedPair (slitBeta m) (slitJoint δ) (4*C^2*qScale δ m^2)) :=
  by sorry

theorem slit_receiver {τ : ℝ} (ht : Tolerance τ) (H : NetworkInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ NetworkLaw τ :=
  by sorry

theorem arc_ortho {m : ℕ} (i j : Fin m) :
    arcMean (fun u => chebC (degree i) u * chebC (degree j) u) = if i=j then 1 else 0 :=
  by sorry

theorem packet_moment {m : ℕ} (v : Vec m) (j : Fin m) :
    arcMean (fun u => packetC v u * chebC (degree j) u) = v j :=
  by sorry

theorem line_weight {δ : ℝ} (hd : Width δ) (a : Source) (x : ℝ) :
    noiseWeight δ x * lineImage δ a x ≤ 8 :=
  by sorry

theorem base_floor {δ : ℝ} (hd : Width δ) (x : ℝ) :
    1/(256*Real.pi) ≤ (1+noiseWeight δ x) * baseLine δ x :=
  by sorry

theorem line_diff_point (δ : ℝ) (a b : Source) (x : ℝ) :
    (lineImage δ a x-lineImage δ b x)^2 ≤ ∫ u, (lineImage δ a u-lineImage δ b u)^2 :=
  by sorry

theorem mass_weight {δ : ℝ} (hd : Width δ) {p : ℝ → ℝ}
    (hp : Integrable (fun x => p x ^ 2)) (hw : Integrable (fun x => noiseWeight δ x * p x ^ 2))
    (hb : ∀ x, p x ^ 2 ≤ ∫ y, p y ^ 2) :
    (∫ x, (1+noiseWeight δ x)*p x^2) ≤ 65 * wEnergy δ p :=
  by sorry

theorem camera_weighted_chi {δ : ℝ} (hd : Width δ) (a b : Source)
    (hf : ∀ x, baseLine δ x / 8 ≤ lineImage δ b x) :
    (∀ x, 0 < lineImage δ b x) ∧
    Integrable (fun x => (lineImage δ a x - lineImage δ b x)^2 / lineImage δ b x) ∧
    chiInt (lineImage δ a) (lineImage δ b) ≤ 133120*Real.pi *
      wEnergy δ (fun x => lineImage δ a x - lineImage δ b x) :=
  by sorry

theorem tilted_sources {m : ℕ} {v : Vec m} (hv : ∑ j, |v j| ≤ 11/10) (δ : ℝ) :
    ∃ a : Bool → Source, (∀ b, (a b).val = tiltedArc (packetC v) b) ∧
    (∀ x, baseLine δ x / 8 ≤ lineImage δ (a false) x) ∧
    (∀ x, lineImage δ (a true) x - lineImage δ (a false) x = synthesis δ v x) ∧
    (∀ j, slitBeta m (a true) j - slitBeta m (a false) j = dot (thetaC m j) v) :=
  by sorry

theorem wPair_gram {m : ℕ} {δ : ℝ} (hd : Width δ) (v y : Vec m) :
    wPair δ (synthesis δ v) (synthesis δ y) = dot (act (wGram m δ) v) y :=
  by sorry

theorem wGram_duals {m : ℕ} {δ : ℝ} (hd : Width δ) {D : ℝ} (hD : 0 ≤ D)
    (h : ∀ v : Vec m, wEnergy δ (synthesis δ v) = 0 → v = 0)
    (hl : ∀ (j : Fin m) (v : Vec m), dot (thetaC m j) v ^ 2 ≤
      (1/2:ℝ)^gap j * D * wEnergy δ (synthesis δ v)) :
    ∃ A : Square m, (∀ j, act (wGram m δ) (A j) = thetaC m j) ∧
      (∑ j, wEnergy δ (synthesis δ (A j))) ≤ 2 * D :=
  by sorry

theorem cam_bias_identity {m : ℕ} {δ : ℝ} {A : Square m} (hd : Width δ) (ha : ∀ j, act (wGram m δ) (A j) = thetaC m j)
    (a : Source) (v : Vec m) (j : Fin m) :
    densityMean (lineImage δ a) (wReadout δ A) j - slitBeta m a j =
      dot (thetaC m j) v + wPair δ (synthesis δ (A j)) (remainder δ a v) :=
  by sorry

theorem weighted_readout {m n : ℕ} {δ τ : ℝ} {A : Square m} (hd : Width δ) (ha : ∀ j, act (wGram m δ) (A j) = thetaC m j)
    {R B T : ℝ} (hs : (∑ j, wEnergy δ (synthesis δ (A j))) ≤ R)
    (ht : ∀ a, ∃ v : Vec m, lenSq (act (thetaC m) v) ≤ B ∧ wEnergy δ (remainder δ a v) ≤ T)
    (hn : 0 < n) (h : 8 * R ≤ (τ^2-2*(B+R*T))*n) :
    densitySuccess (slitBeta m) (lineImage δ) τ n :=
  by sorry

theorem df_strict {m : ℕ} {δ : ℝ} (hd : Width δ) (i : Fin m) (hi : degree i < m) :
    dFrac δ i ≤ 2*Real.sqrt (δ/m)*(1/2:ℝ)^gap i :=
  by sorry

theorem thetaC_diag {m : ℕ} (j : Fin m) : 1 ≤ thetaC m j j :=
  by sorry

theorem theta_tail {m : ℕ} {δ C : ℝ} (hd : Width δ) (hC : 0 < C) {v : Vec m}
    (hv : ∀ i, |v i| ≤ C * Real.sqrt (δ/m) * dFrac δ i) :
    lenSq (act (thetaC m) v) ≤ 128 * C^2 / m :=
  by sorry

theorem radius_attained {m : ℕ} {G : Square m} (hs : ∀ i j, G i j = G j i) (hn : ∀ x, 0 ≤ quad G x)
    (hz : ∀ x, quad G x = 0 → x = 0) (t : Fin m) :
    ∃ v x : Vec m, act G v = (fun i => if i=t then 1 else 0) ∧
    0 < v t ∧ x t = 1 ∧ quad G x = 1/v t ∧ radius G t ^ 2 = quad G x :=
  by sorry

theorem band_direct {m : ℕ} {δ : ℝ} (hd : Width δ) (i : Fin m) :
    aGram m δ i i ≤ (12*degree i)^2 / δ :=
  by sorry

theorem band_coordinate {m : ℕ} {δ : ℝ} (hd : 0 < δ) (x : Vec m) (i : Fin m) :
    |x i| ≤ 24 * ((gap i:ℝ)+1)^2 / degree i * aNorm δ x :=
  by sorry

theorem band_definite {m : ℕ} {δ : ℝ} (hd : Width δ) (x : Vec m) (hx : quad (aGram m δ) x = 0) : x = 0 :=
  by sorry

theorem last_minimizer {m : ℕ} {δ : ℝ} (hd : Width δ) (t : Fin m) (htop : degree t = m) :
    ∃ x : Vec m, x t = 1 ∧ aNorm δ x = slitRadius m δ :=
  by sorry

theorem last_coord {m : ℕ} {δ : ℝ} (hd : Width δ) (t : Fin m) (htop : degree t = m) (x : Vec m) :
    slitRadius m δ * |x t| ≤ aNorm δ x :=
  by sorry

theorem slit_radius_bounds {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) :
    0 < slitRadius m δ ∧ m/24 ≤ slitRadius m δ ∧ slitRadius m δ ≤ 24*m/Real.sqrt δ :=
  by sorry

theorem section_sums {m : ℕ} {δ C : ℝ} (t : Fin m) (ht : degree t = m) (hd : Width δ) (hc₀ : 24 ≤ C) (x : Vec m) :
    (∑ i ∈ Finset.univ.erase t, dFrac δ i * |x i|) ≤
      32480 * C * Real.sqrt (δ/m) * aNorm δ x / m :=
  by sorry

theorem section_dual {m : ℕ} {δ C : ℝ} (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C) :
    ∃ A : Square m, (∀ j, act (wGram m δ) (A j) = thetaC m j) ∧
      (∑ j, wEnergy δ (synthesis δ (A j))) ≤ dualFactor C * dRate δ (slitRadius m δ) m :=
  by sorry

theorem last_ratio {m : ℕ} {δ C : ℝ} (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    {x : Vec m} (hx : x S.t = 1) (hr : aNorm δ x = slitRadius m δ)
    (hm : sectionThreshold C ≤ Real.sqrt m) :
    1 ≤ 2*C * (bigS δ m * |act S.H x S.t|) :=
  by sorry

theorem section_chi {m : ℕ} {δ C : ℝ} (S : CameraSection m δ C) (hd : Width δ) (hC : 0 < C)
    (hm : sectionThreshold C ≤ Real.sqrt m) :
    ∃ a b : Source, (9/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      (∀ x, 0 < lineImage δ b x) ∧
      Integrable (fun x => (lineImage δ a x - lineImage δ b x)^2 / lineImage δ b x) ∧
      chiInt (lineImage δ a) (lineImage δ b) ≤ chiFactor C * (slitRadius m δ * bigS δ m)^2 :=
  by sorry

theorem section_sufficient {m n : ℕ} {δ C τ : ℝ} (S : CameraSection m δ C) (hd : Width δ) (hC : 1 ≤ C)
    (ht : CameraRemainder m δ C) (hn : 0 < n)
    (h : 8*dualFactor C*dRate δ (slitRadius m δ) m ≤ (τ^2 - sectionBias C/m)*n) :
    densitySuccess (slitBeta m) (lineImage δ) τ n :=
  by sorry

theorem sharp_position {m : ℕ} {δ C τ : ℝ} (S : CameraSection m δ C) (hd : Width δ) (hC : 1 ≤ C)
    (H : CameraRemainder m δ C) (ht : Tolerance τ)
    (hm : sectionThreshold C ≤ Real.sqrt m) (hb : sectionBias C / m ≤ τ^2/2) :
    Between (Real.log 2 / chiFactor C) (16*dualFactor C/τ^2 + C^2)
      (slitD τ m δ) (dRate δ (slitRadius m δ) m) :=
  by sorry

theorem optical_counts {τ : ℝ} (ht : Tolerance τ) (Q : NetworkInputs) (D : SharpCameraInputs) :
    SlitCounts τ :=
  by sorry

theorem optical_precision {τ : ℝ} (H : SlitCounts τ) :
    PreciseLog (slitQ τ) 1 ∧ PreciseLog (slitD τ) 2 ∧ PreciseLog (slitRatio τ) 1 :=
  by sorry

theorem optical_inverse {τ : ℝ} (ht : Tolerance τ) (Q : NetworkInputs) (D : SharpCameraInputs) :
    HasOrders (slitQ τ) ∧ HasOrders (slitD τ) ∧
    InverseLaw (slitQ τ) 1 ∧ InverseLaw (slitD τ) 2 ∧
    ExposureRatio (slitQ τ) (slitD τ) 2 :=
  by sorry

theorem exposure_log {Q D : Cost} (hq : LogLaw Q 1) (hd : LogLaw D 2) : ExposureRatio Q D 2 :=
  by sorry

theorem optical_exposure {τ : ℝ} (ht : Tolerance τ) :
    HasOrders (slitQ τ) ∧ HasOrders (slitD τ) ∧ ExposureRatio (slitQ τ) (slitD τ) 2 :=
  by sorry

theorem uniform_pair (i j : ℕ) :
    (∫ u, legCoord i u.val * legCoord j u.val ∂uniformSlit) = if i=j then 1 else 0 :=
  by sorry

theorem slit_labels {m : ℕ} {δ : ℝ} {E : Experiment Source} (H : BornSingle δ E) (h : Fintype.card E.X ≤ m)
    (n : ℕ) (est : (Fin n → E.X) → Vec m) :
    1 ≤ worst (slitBeta m) (repeatExp E n) est :=
  by sorry

theorem slit_lower_labels {m n : ℕ} {δ τ : ℝ} {E : Experiment Source} (H : BornSingle δ E) (ht : Tolerance τ)
    (hs : succeeds (slitBeta m) (repeated E) τ n) : m+1 ≤ Fintype.card E.X :=
  by sorry

theorem jump_product {a b : ℕ} {δ : ℝ} (hd : Width δ) (ha : a ≤ b) (hb : b ≤ a+1) (r s : ℕ) :
    scale δ b * (dJump δ a r * dJump δ b s) ≤
      (1+((r:ℝ)+s)/2)*scale δ (b+(r+s)) :=
  by sorry

theorem mix_tail {m : ℕ} {i : Fin m} {e f : ℕ → ℝ} (N : ℕ) (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) :
    ∑ p ∈ (combo N).erase (0,0), mixBound i e f p ≤ 3332/10000 :=
  by sorry

theorem harmonic_rows {m : ℕ} {δ : ℝ} {i : Fin m} {e f : ℕ → ℝ} (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) :
    ∑ j, |rowMatrix N δ i e f j - (if i=j then 1 else 0)| < 71/100 :=
  by sorry

theorem harmonic_parity {m : ℕ} (N : ℕ) (δ : ℝ) (i j : Fin m) (e f : ℕ → ℝ)
    (h : i.val%2 ≠ j.val%2) : rowMatrix N δ i e f j = 0 :=
  by sorry

theorem finite_row_approx {m : ℕ} {δ : ℝ} {i : Fin m} {e f : ℕ → ℝ} (N : ℕ) (hd : Width δ)
    (ha : Corrections (degree i/2) e) (hb : Corrections (mode i) f) (u : ℝ) :
    |scale δ (mode i) * gamma i *
      (cutWave N δ (degree i/2) e u * cutWave N δ (mode i) f u) -
      rowOffset N δ i e f - dot (rowMatrix N δ i e f)
        (scaled δ (fun j => chebT (degree j) u))| ≤ 3*omitted δ i :=
  by sorry

theorem harmonic_calibration {m : ℕ} {δ C : ℝ} (H : RotatedModes m δ C) (hd : Width δ) (hC : 30 ≤ C) :
    ∃ R : SlitNetwork m δ C, R.A = H.A ∧ R.h = H.h ∧ R.ell = H.ell ∧
      (∀ i, R.net.G i = rowMatrix (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))) ∧
      (∀ i, R.net.baseline i = rowOffset (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))) :=
  by sorry

theorem harmonic_receiver {τ : ℝ} (ht : Tolerance τ) (H : HarmonicInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ NetworkLaw τ :=
  by sorry

theorem harmonic_counts {τ : ℝ} (ht : Tolerance τ) (Q : HarmonicInputs) (D : SharpCameraInputs) :
    SlitCounts τ ∧ NetworkLaw τ :=
  by sorry

theorem leg_bessel (k : ℕ) (v : Beam Point) :
    ‖legProject k v‖^2 ≤ ∫ t, ‖v t‖^2 ∂uniformSlit :=
  by sorry

theorem rotation_orth (k : ℕ) (δ : ℝ) {i j : Fin (k+1)} (h : i < j) :
    ⟪rotatedBasis k δ j,slitColumn k δ i⟫_ℂ = 0 :=
  by sorry

theorem specified_network {m : ℕ} {δ C : ℝ} (H : ModeSeries m δ C) (hd : Width δ) (hC : 30 ≤ C) :
    ∃ N : SlitNetwork m δ (3*C), N.channel = rotatedChannel m δ ∧
      N.h = rotatedResponse m δ ∧ N.ell = H.ell ∧
      (∀ i, N.net.G i = rowMatrix (halfUp m) δ i (H.e (degree i/2)) (H.e (mode i))) :=
  by sorry

theorem specified_receiver {τ : ℝ} (ht : Tolerance τ) (H : ModeInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ SpecifiedReceiver τ :=
  by sorry

theorem specified_counts {τ : ℝ} (ht : Tolerance τ) (Q : ModeInputs) (D : SharpCameraInputs) :
    SlitCounts τ ∧ SpecifiedReceiver τ :=
  by sorry

theorem factor_exists {m : ℕ} (A : Mat m) (hs : ∀ i j, A i j = A j i)
    (hp : ∀ v ≠ (0 : Vec m), 0 < formVal A v) :
    ∃ X : Mat m, PositiveLower X ∧ X*Xᵀ = A :=
  by sorry

theorem cholesky_lipschitz {m : ℕ} {C : ℝ} {X Y : Mat m} (hc : 0 ≤ C) (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) C) (hY : conditioned (Y*Yᵀ) C) :
    hsSq (Y-X) ≤ C^3 * hsSq (Y*Yᵀ - X*Xᵀ) :=
  by sorry

theorem cholesky_row {m : ℕ} {C : ℝ} {X Y : Mat m} (hc : 0 ≤ C) (hx : PositiveLower X) (hy : PositiveLower Y)
    (hX : conditioned (X*Xᵀ) C) (hY : conditioned (Y*Yᵀ) C) (i : Fin m) :
    lenSq ((Y-X) i) ≤ C^3 * hsSq (firstBlock (i.val+1) i.isLt (Y*Yᵀ-X*Xᵀ)) :=
  by sorry

theorem contrast_matrix (n m : ℕ) :
    tiltGram n m true - tiltGram n m false = contrastH n m :=
  by sorry

theorem contrast_support (n m : ℕ) : supportH m (contrastH n m) :=
  by sorry

theorem tilt_condition {m : ℕ} (n : ℕ) (hm : 0 < m) (s : Bool) :
    conditioned (tiltGram n m s) 2 :=
  by sorry

theorem compressed_ratio {m h i j a b : ℕ} {δ : ℝ} (hd : Width δ) (hh : h < halfUp m)
    (hi : i ≤ h) (hj : j ≤ h) (hpar : (i+j)%2=m%2) (hab : m ≤ a+b) :
    shiftedD δ i a * shiftedD δ j b ≤ compressScale m h δ :=
  by sorry

theorem compress_hs {n m h : ℕ} {δ C : ℝ} {U H : Mat n} (hd : Width δ) (hc : 0 ≤ C) (hu : FastUpper δ C U) (he : supportH m H)
    (hh : h < halfUp m) (hn : h < n) :
    hsSq (firstBlock (h+1) hn (U * H * Uᵀ)) ≤
      (42336*C^2*compressScale m h δ*(1/2:ℝ)^(halfUp m-h))^2 :=
  by sorry

theorem finite_purification {n m : ℕ} {δ C : ℝ} (P : PupilLU n δ C) (hm : 0 < m) (hd : Width δ)
    (hc : 0 < C) (hn : halfUp m ≤ n) :
    Nonempty (PupilPair n m δ (purCost C * qScale δ m ^ 2)) :=
  by sorry

theorem effect_pair_bound {T Y : Type} [TopologicalSpace T] [MeasurableSpace T] [Fintype Y]
    {ν : Measure T} {B : Effects T Y} (H : POVM ν B) (y : Y) (v w : Beam T) :
    |B y v w| ≤ Real.sqrt (B y v v) * Real.sqrt (B y w w) :=
  by sorry

theorem measure_gram {T Y I J : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
    [BorelSpace T] [T2Space T] [Fintype Y] [Fintype I] [Fintype J] {ν μ : Measure T} {B : Effects T Y} [IsProbabilityMeasure μ] (H : POVM ν B) (F : I → Beam T)
    {a : T → I → ℝ} (ha : ∀ i, Continuous (fun t => a t i)) (V : I → J → ℝ)
    (hV : ∀ i j, (∫ t, a t i * a t j ∂μ) = ∑ k, V i k * V j k) (y : Y) :
    (∫ t, B y (fieldCombination F (a t)) (fieldCombination F (a t)) ∂μ) =
      ∑ k, B y (fieldCombination F (fun i => V i k)) (fieldCombination F (fun i => V i k)) :=
  by sorry

theorem measure_overlap {T Y I J : Type} [TopologicalSpace T] [CompactSpace T] [MeasurableSpace T]
    [BorelSpace T] [T2Space T] [Fintype Y] [Fintype I] [Fintype J] {ν : Measure T} {B : Effects T Y} [IsProbabilityMeasure ν] [DecidableEq I] (H : POVM ν B) (F : I → Beam T) (hf : orthoFields ν F)
    (V : Bool → I → J → ℝ) (p : Bool → Y → ℝ)
    (he : ∀ s y, p s y = ∑ k, B y (fieldCombination F (fun i => V s i k))
      (fieldCombination F (fun i => V s i k))) :
    |∑ i, ∑ k, V true i k * V false i k| ≤ finiteAffinity (p true) (p false) :=
  by sorry

theorem many_ortho (N n : ℕ) : orthoFields (copies uniformSlit n) (manyBasis N n) :=
  by sorry

theorem many_cut {n : ℕ} (N : ℕ) (δ : ℝ) (u : ArrayPoint n) :
    jointCut N δ u = fieldCombination (manyBasis N n) (manyCoeff N δ u) :=
  by sorry

theorem pupil_error {δ : ℝ} (hd : Width δ) (N : ℕ) (u : Point) :
    ‖pupilCut N δ u - plane δ u.val‖ ≤ (8*N^3+1)*(1/4:ℝ)^N * 2 :=
  by sorry

theorem uniform_pupil {δ : ℝ} (hd : Width δ) : UniformPupil δ :=
  by sorry

theorem lu_test {m : ℕ} {δ C : ℝ} (hm : 0 < m) (hd : Width δ) (hc : 0 < C)
    (P : ∀ N, Nonempty (PupilLU N δ C)) :
    Nonempty (PurifiedPair (slitBeta m) (slitJoint δ) (purCost C * qScale δ m ^ 2)) :=
  by sorry

theorem lu_necessary {m : ℕ} {δ C τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hc : 0 < C)
    (P : ∀ N, Nonempty (PupilLU N δ C)) :
    1/(4*purCost C)*qRate δ m < slitQ τ m δ :=
  by sorry

theorem mode_budget {τ : ℝ} (ht : Tolerance τ) (H : PupilModeInputs) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      jointCount m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * qRate δ m :=
  by sorry

theorem lu_receiver {τ : ℝ} (ht : Tolerance τ) (L : PupilInputs) (H : PupilModeInputs) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ SpecifiedReceiver τ :=
  by sorry

theorem slit_counts {τ : ℝ} (ht : Tolerance τ) (L : PupilInputs) (H : PupilModeInputs)
    (D : SharpCameraInputs) : SlitCounts τ ∧ SpecifiedReceiver τ :=
  by sorry

theorem pupil_lu {δ : ℝ} (hd : Width δ) (n : ℕ) : Nonempty (PupilLU n δ 64) :=
  by sorry

theorem pupil_inputs : PupilInputs :=
  by sorry

theorem sharp_quantum_lower {m : ℕ} {δ τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    1/(4*purCost 64)*qRate δ m < slitQ τ m δ :=
  by sorry

theorem mode_series {δ : ℝ} (hd : Width δ) (m : ℕ) : Nonempty (ModeSeries m δ 30) :=
  by sorry

theorem pupil_mode_inputs : PupilModeInputs :=
  by sorry

theorem rotated_network {δ : ℝ} (hd : Width δ) (m : ℕ) :
    ∃ N : SlitNetwork m δ 90, N.channel = rotatedChannel m δ ∧ N.h = rotatedResponse m δ :=
  by sorry

theorem slit_quantum {τ : ℝ} (ht : Tolerance τ) :
    UniformOrder (slitQ τ) (fun m δ => qRate δ m) ∧ SpecifiedReceiver τ :=
  by sorry

theorem sharp_receiver {τ : ℝ} (ht : Tolerance τ) : SpecifiedReceiver τ :=
  by sorry

theorem sharp_via_camera {τ : ℝ} (ht : Tolerance τ) (D : SharpCameraInputs) :
    SlitCounts τ ∧ SpecifiedReceiver τ :=
  by sorry

theorem pass_entry_bound {δ : ℝ} (hd : Width δ) (i j : ℕ) :
    |passEntry δ i j| ≤ 5 * Real.sqrt (bigS δ i) * Real.sqrt (bigS δ j) :=
  by sorry

theorem cam_tail_sum {m : ℕ} {δ : ℝ} (hd : Width δ) (hm : 0 < m) (n : ℕ) :
    ∑ i ∈ Finset.univ.filter (fun i : Fin n => m < degree i),
      (degree i : ℝ)*Real.sqrt (bigS δ (degree i)) ≤ 16*m*Real.sqrt (bigS δ (m+1)) :=
  by sorry

theorem pass_section {m : ℕ} {δ : ℝ} (P : PassbandBounds δ) (hd : Width δ) (hm : 3000000000 ≤ Real.sqrt (m:ℝ)) :
    Nonempty (CameraSection m δ 1000000000000) :=
  by sorry

theorem pass_remainder {m : ℕ} {δ : ℝ} (P : PassbandBounds δ) (hd : Width δ) (hm : 0 < m) :
    CameraRemainder m δ 1000000000000 :=
  by sorry

theorem camera_inputs (P : ∀ δ, Width δ → PassbandBounds δ) : SharpCameraInputs :=
  by sorry

theorem counts_passband {τ : ℝ} (ht : Tolerance τ) (P : ∀ δ, Width δ → PassbandBounds δ) :
    SlitCounts τ ∧ SpecifiedReceiver τ :=
  by sorry

theorem weighted_parseval {δ : ℝ} {p : ℝ → ℝ} {d : ℝ → ℂ} (hd : Width δ) (hc : Continuous p) (hi : Integrable p)
    (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (S : Slopes p d) :
    wEnergy δ p = ((1-fringe δ)*baseEnergy d + fringe δ*foldEnergy d) /
      (4*Real.pi*δ*Real.sqrt (1+δ^2)) :=
  by sorry

theorem weighted_compare {δ : ℝ} {p : ℝ → ℝ} {d : ℝ → ℂ} (hd : Width δ) (hc : Continuous p) (hi : Integrable p)
    (hw : Integrable (fun x => noiseWeight δ x * p x^2)) (S : Slopes p d) :
    baseEnergy d + 1/δ*foldEnergy d ≤ 64*wEnergy δ p ∧
    wEnergy δ p ≤ 64*(baseEnergy d + 1/δ*foldEnergy d) :=
  by sorry

theorem passband_bounds {δ : ℝ} (hd : Width δ) : PassbandBounds δ :=
  by sorry

theorem sharp_camera_inputs : SharpCameraInputs :=
  by sorry

theorem sharp_camera {τ : ℝ} (ht : Tolerance τ) :
    UniformOrder (slitD τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius :=
  by sorry

theorem sharp {τ : ℝ} (ht : Tolerance τ) : SlitCounts τ ∧ SpecifiedReceiver τ :=
  by sorry

theorem counts_precision {τ : ℝ} (ht : Tolerance τ) :
    PreciseLog (slitQ τ) 1 ∧ PreciseLog (slitD τ) 2 ∧ PreciseLog (slitRatio τ) 1 :=
  by sorry

theorem sharp_inverse {τ : ℝ} (ht : Tolerance τ) :
    HasOrders (slitQ τ) ∧ HasOrders (slitD τ) ∧
    InverseLaw (slitQ τ) 1 ∧ InverseLaw (slitD τ) 2 ∧
    ExposureRatio (slitQ τ) (slitD τ) 2 :=
  by sorry

theorem arc_measure_ac (m : ℕ) (b : Bool) : arcMeasure m b ≪ uniformSlit :=
  by sorry

theorem tilted_ac (h : ℝ → ℝ) (b : Bool) : tiltedArc h b ≪ uniformSlit :=
  by sorry

theorem full_test {m n : ℕ} {δ τ : ℝ} {A : Set Source} (hs : fullSuccess A m δ τ n) {a b : Source} (ha : a ∈ A) (hb : b ∈ A)
    (hg : 16*τ^2 < sqDist (slitBeta m a) (slitBeta m b)) :
    ∃ F ∈ slitJoint δ n, 1/2 < tv (F.p a) (F.p b) :=
  by sorry

theorem full_minimum {m : ℕ} {δ τ : ℝ} (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | fullSuccess A m δ τ n} (fullCount A m δ τ) :=
  by sorry

theorem class_minimum {m : ℕ} {δ τ : ℝ} (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | densitySuccess (fun a : A => slitBeta m a.val) (fun a => lineImage δ a.val) τ n}
      (classCount A m δ τ) :=
  by sorry

theorem full_explicit {m : ℕ} {δ τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    qLower δ m < fullCount A m δ τ ∧ fullCount A m δ τ ≤ qUpper δ τ m :=
  by sorry

theorem class_explicit {m : ℕ} {δ τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    dLower δ m < classCount A m δ τ ∧ classCount A m δ τ ≤ dUpper δ τ m :=
  by sorry

theorem full_lower {m : ℕ} {δ τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    1/(4*purCost 64)*qRate δ m < fullQ A τ m δ :=
  by sorry

theorem full_sharp {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    UniformOrder (fullQ A τ) (fun m δ => qRate δ m) ∧
    UniformOrder (classD A τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius :=
  by sorry

theorem full_receiver {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      fullCount A m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * fullQ A τ m δ :=
  by sorry

theorem full_precision {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    PreciseLog (fullQ A τ) 1 ∧ PreciseLog (classD A τ) 2 ∧ PreciseLog (classRatio A τ) 1 :=
  by sorry

theorem full_log {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    LogLaw (fullQ A τ) 1 ∧ LogLaw (classD A τ) 2 ∧ LogLaw (classRatio A τ) 1 :=
  by sorry

theorem full_inverse {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    HasOrders (fullQ A τ) ∧ HasOrders (classD A τ) ∧
    InverseLaw (fullQ A τ) 1 ∧ InverseLaw (classD A τ) 2 ∧
    ExposureRatio (fullQ A τ) (classD A τ) 2 :=
  by sorry

theorem onesided_test {I J K L R X U : Type} [Fintype I] [Fintype J] [Fintype K] [Fintype L] [Fintype R]
    [Fintype X] [Fintype U] [DecidableEq I] {A : Columns I J} {V Y : Columns I K}
    {P : Columns I L} {Q : Columns I R} {n : ℕ} {e : ℝ} (ha : energy A = 1) (hv : energy V = 1) (hs : OneSided A V Y P Q)
    (he : energy Y + energy P + energy Q ≤ e)
    {D : Device (Fin n → I) X U} (hD : IsDevice D) :
    tv (output D (tensorColumns n A)) (output D (tensorColumns n V)) ≤ n*e + Real.sqrt (n*e) :=
  by sorry

theorem factor_limit {X : Type} [Fintype X] {p q : X → ℝ} {n : ℕ} {e : ℝ} (H : FactorLimit p q n e) :
    tv p q ≤ n*e + Real.sqrt (n*e) :=
  by sorry

theorem known_factored {P : Program} {Θ Λ : Type} {m : ℕ} {δ C τ z η : ℝ} {β : Θ → Vec m} {M : Λ → Model Θ}
    (H : KnownFactors β M C (optimum P z) η) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    robust β M τ (knownCount β M τ) ∧ NoisyLaw (knownCount β M τ) P m δ z η C τ :=
  by sorry

theorem disk_factored {U : Type} [MeasurableSpace U] {μ : Measure U} [IsProbabilityMeasure μ]
    {m : ℕ} {δ C B τ : ℝ} {D : Disk μ m}
    (H : DiskFactors D δ C B) (hm : 0 < m) (hd : Width δ)
    (ht : Tolerance τ) (hC : 1 ≤ C) (hb : B ≤ τ^2/2) :
    DiskCounts D δ C τ H.r H.ports :=
  by sorry

theorem leakage_device {X : Type} [Fintype X] {p q : X → ℝ} {z e : ℝ} (hz : 0 ≤ z) (H : LeakTest p q z e) :
    darkDistance p q z ≤ 40*e :=
  by sorry

theorem leakage_limit {X : Type} [Fintype X] {p q : X → ℝ} {z e : ℝ} (hz : 0 ≤ z) (H : LeakLimit p q z e) :
    darkDistance p q z ≤ 40*e :=
  by sorry

theorem schedule_test {δ z N e : ℝ} {a b : Source} {S : Schedule} (h : S.Permitted δ N) (hz : 0 ≤ z) (he : 0 ≤ e)
    (H : SingleLeakage δ z e a b) :
    DiscreteLaw (S.law z a) ∧ DiscreteLaw (S.law z b) ∧
    Real.exp (-(40*e*N)/2) ≤ Img.affinity (S.law z a) (S.law z b) ∧
    totalVar (S.law z a) (S.law z b)^2 ≤ 1-Real.exp (-(40*e*N)) :=
  by sorry

theorem route_povm {δ : ℝ} {F : Experiment Source} (H : BornSingle δ F)
    {X : Type} [Fintype X] (K : F.X → X → ℝ) (hK : ∀ i, IsLaw (K i)) :
    BornSingle δ ⟨X,fun a => route (F.p a) K⟩ :=
  by sorry

theorem protocol_noise {m : ℕ} {δ τ η z C : ℝ} {P : Program} (H : DarkOptics m δ C (optimum P z) z) (h : ProgramBounds P m δ z C)
    (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (ht : Tolerance τ)
    (hC : 1 ≤ C) (he : 0 < η) (he' : η ≤ 1) (hb : C/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    NoisyLaw (protocolCount m δ η z τ) P m δ z η C τ :=
  by sorry

theorem observe {k : ℕ} (δ : ℝ) (K : ModeOp k) (h : K.IsSymmetric) :
    ∃ (B : ModeBasis k) (f : Option (Fin (k+1)) → ℝ),
      (∀ i, |f i| ≤ opNorm K) ∧ ∀ a : Source,
      ev ((modeLaw δ B).p a) f = allObjects.integral a (signal K δ) ∧
      ev ((modeLaw δ B).p a) (fun i => f i^2) ≤ shotNorm K δ ^ 2 :=
  by sorry

theorem shot_lower {m k : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) {K : ModeOp k} (h : K.IsSymmetric)
    (ht : noiseMoment K δ m = 1) : 1 ≤ shotConstant*qScale δ m*shotNorm K δ :=
  by sorry

theorem protocol_floor {m n : ℕ} {δ τ z η : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (hs : countSuccess (slitBeta m) (protocolModel δ η z) τ n) :
    1/(4*purCost 64)*qRate δ m < η*n :=
  by sorry

theorem balanced_bank {m : ℕ} {δ z : ℝ} (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    Nonempty (ObservableBank m δ z (balancedScale δ z m) balanceCost) :=
  by sorry

theorem dark_observable {m n : ℕ} {δ τ C T z η : ℝ} (A : ObservableBank m δ z T C) (hm : 0 < m) (hz : 0 ≤ z)
    (he : 0 < η) (hb : C/m ≤ τ^2/2) (hn : 0 < n)
    (hl : 8*C^2 * T^2 ≤ τ^2*(η*n)) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ n :=
  by sorry

theorem dark_balance {m : ℕ} {δ z η τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : balanceCost/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    1/(4*purCost 64)*qRate δ m < η*protocolCount m δ η z τ ∧
    η*protocolCount m δ η z τ ≤ noisyUpper balanceCost τ * balancedScale δ z m ^ 2 :=
  by sorry

theorem dark_small {m : ℕ} {δ z η τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (hz : 0 ≤ z) (hl : z ≤ scale δ (m/2)^2)
    (he : 0 < η) (he' : η ≤ 1) (hb : balanceCost/m ≤ τ^2/2) :
    Between (1/(4*purCost 64)) (4*noisyUpper balanceCost τ)
      (η*protocolCount m δ η z τ) (qRate δ m) :=
  by sorry

theorem slit_dark {m : ℕ} {δ τ z η C : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hC : 1 ≤ C) (hf : shotConstant ≤ C) (hb : C/m ≤ τ^2/2)
    (B : BandDesign m δ z C)
    (A : ObservableBank m δ z (optimum (slitProgram m δ) z) C)
    {a b : Source} (hg : (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b))
    (hl : SingleLeakage δ z (C/(40*optimum (slitProgram m δ) z^2)) a b) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    NoisyLaw (protocolCount m δ η z τ) (slitProgram m δ) m δ z η C τ :=
  by sorry

theorem balanced_feasible {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) :
    ∃ K, feasible m δ K ∧ shotNorm K δ ≤ Real.sqrt 2/qScale δ m * (8*90^3) ∧
      opNorm K ≤ Real.sqrt 2/qScale δ m * (8*90^2 / scale δ (m/2)) :=
  by sorry

theorem program_sandwich {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    1 / qScale δ m ≤ balanceCost * optimum (slitProgram m δ) z ∧
    optimum (slitProgram m δ) z ≤ balanceCost * balancedScale δ z m :=
  by sorry

theorem cutoff_program {m : ℕ} {δ z : ℝ} (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) (hl : z ≤ scale δ (m/2)^2) :
    Between (1/(2*balanceCost)) (2*balanceCost) (optimum (slitProgram m δ) z)
      (programScale δ z m) ∧
    Between (1/(2*balanceCost^2)) (4*balanceCost^2) (optimum (slitProgram m δ) z^2)
      (noiseRate δ z m) :=
  by sorry

theorem dark_cutoff {m : ℕ} {δ z η τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ)
    (hz : 0 ≤ z) (hl : z ≤ scale δ (m/2)^2)
    (he : 0 < η) (he' : η ≤ 1) (hb : balanceCost/m ≤ τ^2/2) :
    NoisyLaw (protocolCount m δ η z τ) (slitProgram m δ) m δ z η (10^50) τ :=
  by sorry

theorem camera_observable {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) {K : ModeOp (6*m)}
    (h : feasible m δ K) : 1 ≤ 14000 * Real.sqrt m * bigS δ m * opNorm K :=
  by sorry

theorem moment_bias {m : ℕ} {δ : ℝ} {K : ModeOp (6*m)} (hm : 0 < m) (hd : Width δ) (h : feasible m δ K) (a : Source) :
    |allObjects.integral a (signal K δ) - arcMean (signal K δ) - sourceC a m| ≤
      40*(δ/m) + Real.sqrt ((6*m:ℕ)+1:ℝ) * opNorm K * (840*bigS δ (m+2)) :=
  by sorry

theorem optimal_bank {m : ℕ} {δ z : ℝ} (hm : 0 < m) (hd : Width δ) (hz : 0 ≤ z) :
    Nonempty (ObservableBank m δ z (optimum (slitProgram m δ) z) (10^80)) :=
  by sorry

theorem optimal_dark_upper {m : ℕ} {δ z η τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    η*protocolCount m δ η z τ ≤ noisyUpper (10^80) τ * optimum (slitProgram m δ) z ^ 2 :=
  by sorry

theorem small_dual {m : ℕ} {δ z : ℝ} (hm : 0 < m) (hd : Width δ) (hz : 0 < z) :
    ∃ D : DualContrast m δ z, ∀ t : Fin m, degree t = m →
      ∑ i ∈ Finset.univ.erase t, |D.h i| ≤ 10^31/m :=
  by sorry

theorem scale_dark_distance {z : ℝ} {X : Type} [Fintype X] {p q : X → ℝ}
    (hp : IsLaw p) (hq : IsLaw q) (hz : 1 ≤ z) :
    z * darkDistance p q z ≤ 8 * darkDistance p q 1 :=
  by sorry

theorem scale_program {m : ℕ} {δ z : ℝ} (hm : 0 < m) (hd : Width δ) (hz : 1 ≤ z) :
    optimum (slitProgram m δ) z ^ 2 ≤ z * optimum (slitProgram m δ) 1 ^ 2 :=
  by sorry

theorem detector_converse {m : ℕ} {δ z : ℝ} (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 < z) :
    ∃ a b : Source, (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      ∀ F : Experiment Source, BornSingle δ F →
        darkDistance (F.p a) (F.p b) z ≤ 10^44 / optimum (slitProgram m δ) z^2 :=
  by sorry

theorem dark_program {m : ℕ} {δ z η τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2) :
    countSuccess (slitBeta m) (protocolModel δ η z) τ (protocolCount m δ η z τ) ∧
    Between (1/10^80) (noisyUpper (10^80) τ) (η*protocolCount m δ η z τ)
      (optimum (slitProgram m δ) z ^ 2) :=
  by sorry

theorem dark_law {m : ℕ} {δ τ z η C : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2)
    (hc : 10^80 ≤ C) (B : BandDesign m δ z C) :
    NoisyLaw (protocolCount m δ η z τ) (slitProgram m δ) m δ z η C τ :=
  by sorry

theorem program_minimum {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) (z : ℝ) :
    ∃ K, feasible m δ K ∧ max (shotNorm K δ) (Real.sqrt z * opNorm K) =
      optimum (slitProgram m δ) z :=
  by sorry

theorem stray_bank {m n : ℕ} {δ η z τ C T : ℝ} (A : ObservableBank m δ z T C)
    (hm : 0 < m) (he : 0 < η) (he' : η ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (hb : C/m ≤ τ^2/2) (hn : 0 < n) (hl : 8*C^2*T^2 ≤ τ^2*(η*n)) :
    robust (slitBeta m) (strayModel δ η z) τ n :=
  by sorry

theorem stray_converse {m : ℕ} {δ η z : ℝ} (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (he : 0 < η) (he' : η ≤ 1) :
    ∃ (s : StrayState) (p q : Source), (7/10:ℝ)^2 ≤ sqDist (slitBeta m p) (slitBeta m q) ∧
      ∀ (n : ℕ) (E : Experiment Source), E ∈ strayModel δ η z s n → E.Valid →
        tv (E.p p) (E.p q) ≤
          Real.sqrt (n*(2*(10^44*η/optimum (slitProgram m δ) z^2))) + n*(10^44*η/optimum (slitProgram m δ) z^2) :=
  by sorry

theorem stray_program {m : ℕ} {δ η z τ : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (hz' : z ≤ 1/4) (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2) :
    robust (slitBeta m) (strayModel δ η z) τ (strayCount m δ η z τ) ∧
    Between (1/10^80) (noisyUpper (10^80) τ) (η*strayCount m δ η z τ)
      (optimum (slitProgram m δ) z ^ 2) :=
  by sorry

theorem stray_law {m : ℕ} {δ η z τ C : ℝ} (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z) (hz' : z ≤ 1/4)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^80/m ≤ τ^2/2)
    (hc : 10^80 ≤ C) (B : BandDesign m δ z C) :
    NoisyLaw (strayCount m δ η z τ) (slitProgram m δ) m δ z η C τ :=
  by sorry

theorem spin_inverse {k : ℕ} {I : Type} [Fintype I] {w : I → ℝ} {U : I → Spin k} {z : ℝ} (hw : IsLaw w) (hu : ev w (fun i => spinSize (U i)^2) ≤ z)
    (hz : z ≤ 1/64) {K : ModeOp k} (h : K.IsSymmetric) :
    ∃ L : ModeOp k, L.IsSymmetric ∧ (∑ i, w i • ((U i).U.symm.toLinearEquiv.toLinearMap.comp (L.comp (U i).U.toLinearEquiv.toLinearMap))) = K ∧ opNorm L ≤ 2*opNorm K :=
  by sorry

theorem spin_converse {m : ℕ} {δ η z : ℝ} (hm : (10:ℝ)^33 ≤ m) (hd : Width δ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) :
    ∃ (J : Type) (_ : Fintype J) (p : J → ℝ) (U : J → Spin (6*m)) (a b : Source),
      IsLaw p ∧ (∀ j, spinSize (U j)^2 ≤ z) ∧
      (7/10:ℝ)^2 ≤ sqDist (slitBeta m a) (slitBeta m b) ∧
      ∀ (n : ℕ) (E : Experiment Source), E ∈ incidentModel (spinInput δ η p U) n → E.Valid →
        tv (E.p a) (E.p b) ≤
          Real.sqrt (n*(2*(10^44*η/optimum (slitProgram m δ) z^2))) + n*(10^44*η/optimum (slitProgram m δ) z^2) :=
  by sorry

theorem spin_program {m : ℕ} {δ η z τ : ℝ} (sure : Bool) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z)
    (hz' : z ≤ 1/64) (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^81/m ≤ τ^2/2) :
    spinSuccess m δ η z τ sure (spinCount m δ η z τ sure) ∧
    Between (1/10^80) (noisyUpper (10^81) τ) (η*spinCount m δ η z τ sure)
      (optimum (slitProgram m δ) z ^ 2) :=
  by sorry

theorem spin_law {m : ℕ} {δ η z τ C : ℝ} (sure : Bool) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) (hz : 0 ≤ z) (hz' : z ≤ 1/64)
    (he : 0 < η) (he' : η ≤ 1) (hb : (10:ℝ)^81/m ≤ τ^2/2)
    (hc : 10^81 ≤ C) (B : BandDesign m δ z C) :
    NoisyLaw (spinCount m δ η z τ sure) (slitProgram m δ) m δ z η C τ :=
  by sorry

theorem spin_density {m n k : ℕ} {δ η τ : ℝ} {E : Experiment Source} {I : Type} [Fintype I] {w : I → ℝ} (he : 0 < η) (he' : η ≤ 1) (hw : IsLaw w) (U : I → Spin k)
    (hE : E ∈ incidentModel (spinInput δ η w U) n) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, risk (E.p a) g (slitBeta m a) ≤ τ^2) ↔
      worst (slitBeta m) E g ≤ ENNReal.ofReal (τ^2) :=
  by sorry

theorem stray_density {m n : ℕ} {δ η z τ : ℝ} {E : Experiment Source} (he : 0 < η) (he' : η ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1)
    (s : StrayState) (hE : E ∈ strayModel δ η z s n) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, risk (E.p a) g (slitBeta m a) ≤ τ^2) ↔
      worst (slitBeta m) E g ≤ ENNReal.ofReal (τ^2) :=
  by sorry

theorem dark_density {m n : ℕ} {δ η z τ : ℝ} {E : CountExp Source} (hE : E ∈ protocolModel δ η z n)
    (hv : E.Valid) (g : E.X → Vec m) :
    (∀ a ∈ densityClass, uniformRisk (E.p a) g (slitBeta m a) (τ^2)) ↔
      ∀ a, uniformRisk (E.p a) g (slitBeta m a) (τ^2) :=
  by sorry

theorem noise_window {m : ℕ} {δ η z τ : ℝ} {p : NoiseKind} (hm : 0 < m) (h : Operating p δ η z) (ht : Tolerance τ)
    (hb : (10:ℝ)^81/m ≤ τ^2/2) :
    Between (1/(10^120 * (m:ℝ)^2)) (4*10^40*noisyUpper (10^81) τ)
      (detected p m δ η z τ) (qRate δ m * excess m δ z) :=
  by sorry

theorem noise_precision {τ : ℝ} (ht : Tolerance τ) :
    ∃ K : ℝ, 1 ≤ K ∧ ∃ M : ℕ, ∀ m ≥ M, ∀ p δ η z, Operating p δ η z →
      0 < detected p m δ η z τ ∧
      |Real.log (detected p m δ η z τ) - Real.log (excess m δ z) - leading m δ| ≤ K * logScale m δ :=
  by sorry

theorem noise_ideal_iff {τ : ℝ} {p : ℕ → NoiseKind} {δ η z : ℕ → ℝ} (ht : Tolerance τ)
    (h : ∀ᶠ m in Filter.atTop, Operating (p m) (δ m) (η m) (z m)) :
    Filter.Tendsto (fun m => Real.log (detected (p m) m (δ m) (η m) (z m) τ) / growth m (δ m)) Filter.atTop (𝓝 1) ↔
    Filter.Tendsto (fun m => Real.log (excess m (δ m) (z m)) / growth m (δ m)) Filter.atTop (𝓝 0) :=
  by sorry

theorem noise_exponent {τ : ℝ} {p : ℕ → NoiseKind} {δ η z : ℕ → ℝ} (ht : Tolerance τ)
    (h : ∀ᶠ m in Filter.atTop, Operating (p m) (δ m) (η m) (z m))
    (hz : ∀ᶠ m in Filter.atTop, 0 < z m) {c : ℝ}
    (hc : Filter.Tendsto (fun m => Real.log (z m) / growth m (δ m)) Filter.atTop (𝓝 (-c))) :
    Filter.Tendsto (fun m => Real.log (detected (p m) m (δ m) (η m) (z m) τ) / growth m (δ m))
      Filter.atTop (𝓝 (max 1 (2-c))) :=
  by sorry

theorem product_measurement {Y : Type} [Fintype Y] {δ : ℝ} {B : Effects Point Y} (hB : POVM uniformSlit B) (hd : Width δ) (n : ℕ) :
    ∃ D : Effects (ArrayPoint n) (Fin n → Y), POVM (copies uniformSlit n) D ∧
      ∀ (u : ArrayPoint n) y, D y (tensorPlane δ u) (tensorPlane δ u) = ∏ i, B (y i) (plane δ (u i).val) (plane δ (u i).val) :=
  by sorry

theorem joint_repeat {δ : ℝ} {F : Experiment Source} (hd : Width δ) (h : BornSingle δ F) (n : ℕ) :
    BornJoint δ n (repeatExp F n) :=
  by sorry

theorem joint_iff {n : ℕ} {δ : ℝ} {E : Experiment Source} (hd : Width δ) :
    E ∈ slitJoint δ n ↔ BornJoint δ n E :=
  by sorry

theorem joint_estimate {m n : ℕ} {δ : ℝ} {E : Experiment Source} (h : BornJoint δ n E) (g : E.X → Vec m) :
    ∃ D : JointEstimate m n δ, ∀ a, Integrable (fun z => sqDist z (slitBeta m a)) (D.law a) ∧
      fullRisk D a = risk (E.p a) g (slitBeta m a) :=
  by sorry

theorem full_iff {m n : ℕ} {δ τ : ℝ} {A : Set Source} (hd : Width δ) :
    fullSuccess A m δ τ n ↔ ∃ D : JointEstimate m n δ, ∀ a ∈ A,
      Integrable (fun z => sqDist z (slitBeta m a)) (D.law a) ∧ fullRisk D a ≤ τ^2 :=
  by sorry

theorem estimate_density {m n : ℕ} {δ τ : ℝ} (E : JointEstimate m n δ)
    (h : ∀ a ∈ densityClass, Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧
      fullRisk E a ≤ τ^2) (a : Source) :
    Integrable (fun z => sqDist z (slitBeta m a)) (E.law a) ∧ fullRisk E a ≤ τ^2 :=
  by sorry

theorem full_density {m n : ℕ} {δ τ : ℝ} {A : Set Source} (hd : Width δ) (hA : densityClass ⊆ A) :
    fullSuccess A m δ τ n ↔ fullSuccess Set.univ m δ τ n :=
  by sorry

theorem camera_density {m n : ℕ} {δ τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) :
    densitySuccess (fun a : A => slitBeta m a.val) (fun a => lineImage δ a.val) τ n ↔
      densitySuccess (slitBeta m) (lineImage δ) τ n :=
  by sorry

theorem class_counts_equal {δ : ℝ} {A : Set Source} (hd : Width δ) (hA : densityClass ⊆ A) (m : ℕ) (τ : ℝ) :
    fullCount A m δ τ = fullCount Set.univ m δ τ ∧ classCount A m δ τ = lineCount m δ τ :=
  by sorry

theorem extend_joint {m n : ℕ} {δ : ℝ} (E : JointEstimate m n δ) :
    ∃ D : HilbertEstimate m n δ, D.law = E.law ∧
      ∀ v, D.weight (pupilVector v) = E.effect v :=
  by sorry

theorem restrict_joint {m n : ℕ} {δ : ℝ} (D : HilbertEstimate m n δ) :
    ∃ E : JointEstimate m n δ, E.law = D.law ∧
      ∀ v, E.effect v = D.weight (pupilVector v) :=
  by sorry

theorem hilbert_iff {m n : ℕ} {δ τ : ℝ} {A : Set Source} (hd : Width δ) :
    hilbertSuccess A m δ τ n ↔ fullSuccess A m δ τ n :=
  by sorry

theorem observation_event {n : ℕ} {X : Type} [MeasurableSpace X] (R : OperatorMeasurement n X) (δ : ℝ) (a : Source)
    {s : Set X} (hs : MeasurableSet s) :
    (observation R δ a).real s =
      ∫ u, (R.weight (pupilVector (tensorPlane δ u))).real s ∂copies a.val n :=
  by sorry

theorem observation_prob {n : ℕ} {X : Type} [MeasurableSpace X] (R : OperatorMeasurement n X) (δ : ℝ) (a : Source) :
    IsProbabilityMeasure (observation R δ a) :=
  by sorry

theorem measure_estimate {m n : ℕ} {X : Type} [MeasurableSpace X] (R : OperatorMeasurement n X) (δ : ℝ) {g : X → Vec m} (hg : Measurable g) :
    ∃ D : HilbertEstimate m n δ, ∀ a, D.law a = (observation R δ a).map g :=
  by sorry

theorem quantum_iff {m n : ℕ} {δ τ : ℝ} {A : Set Source} : quantumSuccess A m δ τ n ↔ hilbertSuccess A m δ τ n :=
  by sorry

theorem quantum_minimum {m : ℕ} {δ τ : ℝ} (A : Set Source) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    IsLeast {n | quantumSuccess A m δ τ n} (quantumCount A m δ τ) :=
  by sorry

theorem quantum_density {δ : ℝ} {A : Set Source} (hd : Width δ) (hA : densityClass ⊆ A) (m : ℕ) (τ : ℝ) :
    quantumCount A m δ τ = quantumCount Set.univ m δ τ ∧ classCount A m δ τ = lineCount m δ τ :=
  by sorry

theorem slit_explicit {m : ℕ} {δ τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (hm : 0 < m) (hd : Width δ) (ht : Tolerance τ) :
    (qLower δ m < quantumCount A m δ τ ∧ quantumCount A m δ τ ≤ qUpper δ τ m) ∧
    (dLower δ m < classCount A m δ τ ∧ classCount A m δ τ ≤ dUpper δ τ m) :=
  by sorry

theorem slit_photon_counts {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    UniformOrder (quantumQ A τ) (fun m δ => qRate δ m) ∧
    UniformOrder (classD A τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧ RadiusRange slitRadius :=
  by sorry

theorem slit_precision {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    PreciseLog (quantumQ A τ) 1 ∧ PreciseLog (classD A τ) 2 ∧
    PreciseLog (fun m δ => classD A τ m δ / quantumQ A τ m δ) 1 :=
  by sorry

theorem slit_log {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    LogLaw (quantumQ A τ) 1 ∧ LogLaw (classD A τ) 2 ∧
    LogLaw (fun m δ => classD A τ m δ / quantumQ A τ m δ) 1 :=
  by sorry

theorem slit_inverse {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    HasOrders (quantumQ A τ) ∧ HasOrders (classD A τ) ∧
    InverseLaw (quantumQ A τ) 1 ∧ InverseLaw (classD A τ) 2 ∧
    ExposureRatio (quantumQ A τ) (classD A τ) 2 :=
  by sorry

theorem quantum_receiver {τ : ℝ} {A : Set Source} (hA : densityClass ⊆ A) (ht : Tolerance τ) :
    ∃ K : ℝ, 0 < K ∧ ∃ m₀ : ℕ, ∀ m ≥ m₀, ∀ δ, Width δ →
      Fintype.card (Port m) = m+1 ∧ BornSingle δ (rotatedChannel m δ) ∧
      (∃ n, succeeds (slitBeta m) (repeated (rotatedChannel m δ)) τ n) ∧
      quantumCount A m δ τ ≤ photons (slitBeta m) (repeated (rotatedChannel m δ)) τ ∧
      (photons (slitBeta m) (repeated (rotatedChannel m δ)) τ:ℝ) ≤ K * quantumQ A τ m δ :=
  by sorry

theorem operator_label_pair {m : ℕ} {X : Type} [MeasurableSpace X] [Fintype X] [MeasurableSingletonClass X] (R : OperatorMeasurement 1 X) (δ : ℝ) (h : Fintype.card X ≤ m) :
    ∃ a ∈ densityClass, ∃ b ∈ densityClass, (fun x => (observation R δ a).real {x}) = (fun x => (observation R δ b).real {x}) ∧
      4 ≤ sqDist (slitBeta m a) (slitBeta m b) :=
  by sorry

theorem operator_labels {m : ℕ} {X : Type} [MeasurableSpace X] [Fintype X] [MeasurableSingletonClass X] (R : OperatorMeasurement 1 X) (δ : ℝ) (h : Fintype.card X ≤ m)
    (n : ℕ) (g : (Fin n → X) → Vec m) :
    ∃ a ∈ densityClass, 1 ≤ risk (tensor ((fun x => (observation R δ a).real {x})) n) g (slitBeta m a) :=
  by sorry

theorem operator_single {δ : ℝ} {F : Experiment Source} [MeasurableSpace F.X] [MeasurableSingletonClass F.X]
    (hd : Width δ) (h : BornSingle δ F) :
    ∃ R : OperatorMeasurement 1 F.X, ∀ a y, (observation R δ a).real {y} = F.p a y :=
  by sorry

theorem operator_ports {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) :
    Fintype.card (Port m) = m+1 ∧
      ∃ (_ : MeasurableSpace (Port m)) (_ : MeasurableSingletonClass (Port m))
        (R : OperatorMeasurement 1 (Port m)), ∀ a x,
          (observation R δ a).real {x} = (rotatedChannel m δ).p a x :=
  by sorry

theorem main_slit {τ : ℝ} (ht : Tolerance τ) :
    UniformOrder (quantumQ Set.univ τ) (fun m δ => qRate δ m) ∧
    UniformOrder (slitD τ) (fun m δ => dRate δ (slitRadius m δ) m) ∧
    RadiusRange slitRadius ∧ LogLaw (quantumQ Set.univ τ) 1 ∧ LogLaw (slitD τ) 2 ∧
    LogLaw (fun m δ => slitD τ m δ / quantumQ Set.univ τ m δ) 1 ∧
    ExposureRatio (quantumQ Set.univ τ) (slitD τ) 2 :=
  by sorry

theorem exact_calibration {δ : ℝ} (hd : Width δ) (m : ℕ) :
    ∃ N : SlitNetwork m δ 90, N.channel = rotatedChannel m δ ∧
      N.h = rotatedResponse m δ ∧ N.net.G = productMatrix m δ N.ell N.h ∧
      N.net.baseline = productOffset m δ N.ell N.h ∧
      (∀ i, ∑ j, |N.net.G i j - (if i=j then 1 else 0)| ≤ 7/10) ∧
      ∃ A, inversePair N.net.G A ∧ rowBound A (1/(1-71/100)) ∧ IsParity A :=
  by sorry

theorem exact_port_risk {m : ℕ} {δ : ℝ} (hm : 0 < m) (hd : Width δ) :
    ∃ H : ModeSeries m δ 30,
      let G := productMatrix m δ H.ell (rotatedResponse m δ)
      (∀ i, ∑ j, |G i j - (if i=j then 1 else 0)| < 71/100) ∧
      ∃ A, inversePair G A ∧ rowBound A (1/(1-71/100)) ∧
        ∀ a n, 0 < n →
        risk (tensor ((rotatedChannel m δ).p a) n)
          (average (calibratedScore m δ H.ell A) n) (slitBeta m a) ≤
          (259840*90*(2*90^4+90)*(δ/m))^2 + (16*(128*90^6)*(64960*90)^2)*qRate δ m / n :=
  by sorry

theorem noise_small {p : NoiseKind} {m : ℕ} {δ η z τ D : ℝ} (hm : 0 < m) (h : Operating p δ η z) (ht : Tolerance τ)
    (hb : (10:ℝ)^81/m ≤ τ^2/2) (hD : 1 ≤ D) (hz : z ≤ D * scale δ (m/2)^2) :
    Between (1/10^120) (4*10^40*noisyUpper (10^81) τ * D)
      (detected p m δ η z τ) (qRate δ m) :=
  by sorry

end Img
