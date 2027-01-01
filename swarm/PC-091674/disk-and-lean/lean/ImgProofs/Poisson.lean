import ImgDefs.Poisson

noncomputable section
namespace Img.Proofs

theorem poisson_law {r : ℝ} (hr : 0 ≤ r) : DiscreteLaw (poisson r) := by
  refine ⟨fun n => by unfold poisson; positivity,?_⟩
  have h := (NormedSpace.expSeries_div_hasSum_exp r).mul_left (Real.exp (-r))
  rw [← Real.exp_eq_exp_ℝ, ← Real.exp_add, neg_add_cancel, Real.exp_zero] at h
  exact h

theorem poisson_root {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (i : ℕ) :
    Real.sqrt (poisson u i) * Real.sqrt (poisson v i) =
    Real.exp (-((Real.sqrt u - Real.sqrt v)^2) / 2) *
      poisson (Real.sqrt u * Real.sqrt v) i := by
  apply (sq_eq_sq₀ (by positivity)
    (by have := (poisson_law (show 0 ≤ Real.sqrt u * Real.sqrt v by positivity)).nonneg i
        positivity)).mp
  rw [mul_pow,Real.sq_sqrt ((poisson_law hu).nonneg i),
      Real.sq_sqrt ((poisson_law hv).nonneg i)]
  unfold poisson
  rw [mul_mul_mul_comm (Real.exp (-u)), ← Real.exp_add, ← mul_assoc (Real.exp (-((Real.sqrt u - Real.sqrt v)^2) / 2)), ← Real.exp_add,
    mul_pow, ← Real.exp_nat_mul, div_pow, pow_right_comm, mul_pow (Real.sqrt u),
    Real.sq_sqrt hu, Real.sq_sqrt hv, mul_pow, div_mul_div_comm, sq (i.factorial:ℝ)]
  push_cast
  congr 2
  nlinarith [Real.sq_sqrt hu, Real.sq_sqrt hv]

theorem poisson_affinity {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    affinity (poisson u) (poisson v) =
    Real.exp (-((Real.sqrt u - Real.sqrt v)^2) / 2) := by
  unfold affinity
  simp_rw [poisson_root hu hv]
  have h := ((poisson_law (show 0 ≤ Real.sqrt u * Real.sqrt v by positivity)).mass).mul_left
    (Real.exp (-((Real.sqrt u - Real.sqrt v)^2) / 2))
  rw [mul_one] at h
  exact h.tsum_eq

theorem discrete_branch {X : Type} {Y : X → Type} {p : X → ℝ} {q : (x : X) → Y x → ℝ}
    (hp : DiscreteLaw p) (hq : ∀ x, DiscreteLaw (q x)) :
    DiscreteLaw (fun a : Σ x, Y x => p a.1 * q a.1 a.2) := by
  let w := fun a : Σ x, Y x => p a.1 * q a.1 a.2
  have h (x : X) : HasSum (fun y => w ⟨x,y⟩) (p x) := by
    simpa only [mul_one] using (hq x).mass.mul_left (p x)
  have hn (a : Σ x, Y x) : 0 ≤ w a :=
    mul_nonneg (hp.nonneg _) ((hq _).nonneg _)
  have hs : Summable w := by
    refine (summable_sigma_of_nonneg hn).mpr ⟨fun x => (h x).summable, ?_⟩
    simp_rw [fun x => (h x).tsum_eq]
    exact hp.mass.summable
  refine ⟨hn,?_⟩
  have hf := hs.hasSum
  rw [hs.tsum_sigma] at hf
  simp_rw [fun x => (h x).tsum_eq,hp.mass.tsum_eq] at hf
  exact hf

open CounterTree
theorem path_law {T : CounterTree} {B : ℝ} (h : T.Budget B)
    {r : ℝ → ℝ → ℝ} (hr : ∀ u v, 0 ≤ u → 0 ≤ v → 0 ≤ r u v) :
    DiscreteLaw (T.path r) := by
  induction T generalizing B with
  | stop =>
    change DiscreteLaw (fun _ : Unit => (1:ℝ))
    exact ⟨fun _ => by norm_num, by simp⟩
  | fire u v go ih =>
    rw [Budget] at h
    exact discrete_branch (poisson_law (hr u v h.1 h.2.1)) (fun i => ih i (h.2.2 i))

theorem path_root {T : CounterTree} {B : ℝ} (h : T.Budget B) (a : T.Hist) :
    Real.exp (-B/2) * T.tiltPath a ≤
      Real.sqrt (T.left a) * Real.sqrt (T.right a) := by
  induction T generalizing B with
  | stop =>
    change Real.exp (-B/2)*1 ≤ Real.sqrt 1 * Real.sqrt 1
    rw [mul_one,Real.sqrt_one,one_mul, Real.exp_le_one_iff]
    rw [Budget] at h
    linarith
  | fire u v go ih =>
    rw [Budget] at h
    change Σ i, (go i).Hist at a
    obtain ⟨i,w⟩ := a
    let d := (Real.sqrt u - Real.sqrt v)^2
    change Real.exp (-B/2) * (poisson (Real.sqrt u * Real.sqrt v) i * (go i).tiltPath w) ≤
      Real.sqrt (poisson u i * (go i).left w) * Real.sqrt (poisson v i * (go i).right w)
    rw [Real.sqrt_mul ((poisson_law h.1).nonneg i), Real.sqrt_mul ((poisson_law h.2.1).nonneg i),
        mul_mul_mul_comm (Real.sqrt _),poisson_root h.1 h.2.1]
    have he : Real.exp (-B/2) = Real.exp (-d/2)*Real.exp (-(B-d)/2) := by
      rw [← Real.exp_add]
      congr 1
      ring
    rw [he,mul_mul_mul_comm (Real.exp (-d/2))]
    exact mul_le_mul_of_nonneg_left (ih i (h.2.2 i) w)
      (mul_nonneg (Real.exp_pos _).le
        ((poisson_law (show 0 ≤ Real.sqrt u * Real.sqrt v by positivity)).nonneg _))

end Img.Proofs
