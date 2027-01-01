import TimeDomain
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
import Mathlib.Algebra.Order.ToIntervalMod

/-! An all-time formulation. Extend the two matched legs periodically,
check the ODE at both joins, and take the subsequence of whole periods. -/
noncomputable section
open QS Set MeasureTheory Drift Filter Topology
namespace Verification
namespace Orbit

variable {T P : ℝ}
section
variable {E : Type*}
    {f g d : ℝ → E}

def loop (pos : 0 < T) (f g : ℝ → E) (t : ℝ) : E :=
  let u := toIcoMod (show 0 < 2*T by positivity) 0 t
  if u ≤ T then f u else g (u-T)

theorem periods (pos : 0 < T) (f g : ℝ → E) : Function.Periodic (loop pos f g) (2*T) := by
  intro t
  simp only [loop, toIcoMod_add_right]

theorem left (pos : 0 < T) (f g : ℝ → E) {t : ℝ} (ht : t ∈ Icc 0 T) :
    loop pos f g t = f t := by
  have h : t ∈ Ico 0 (0 + 2*T) := ⟨ht.1,by linarith [ht.2]⟩
  simp only [loop, (toIcoMod_eq_self _).mpr h, ite_eq_left ht.2]

theorem right (pos : 0 < T) (mid : f T = g 0) (endpt : g T = f 0)
    {t : ℝ} (ht : t ∈ Icc 0 T) : loop pos f g (t+T) = g t := by
  rcases ht.2.eq_or_lt with eq | le
  · rw [eq, ← two_mul, ← zero_add (2*T), periods pos f g 0,
        left pos _ _ (left_mem_Icc.mpr pos.le),endpt]
  rcases ht.1.eq_or_lt with eq | lt
  · rw [← eq, zero_add, left pos _ _ (right_mem_Icc.mpr pos.le),mid]
  have h : t+T ∈ Ico 0 (0 + 2*T) := ⟨by linarith,by linarith⟩
  simp only [loop,(toIcoMod_eq_self _).mpr h,ite_eq_right (show ¬t+T ≤ T by linarith),
    add_sub_cancel_right]

variable [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem extend (pos : 0 < P) (fc : Function.Periodic f P) (dc : Function.Periodic d P)
    (der : ∀ t ∈ Icc 0 P, HasDerivWithinAt f (d t) (Icc 0 P) t) (x : ℝ) :
    HasDerivAt f (d x) x := by
  have onRange (u) (hu : u ∈ Ico 0 P) : HasDerivAt f (d u) u := by
    rcases hu.1.eq_or_lt with e | lt
    · subst u
      have endd : HasDerivWithinAt f (d 0) (Icc 0 P) (0+P) := by
        rw [← dc 0]
        exact der _ (by simpa using right_mem_Icc.mpr pos.le)
      have maps : MapsTo (fun t => t+P) (Icc (-P) 0) (Icc 0 P) := fun t ht =>
        ⟨by linarith [ht.1],by linarith [ht.2]⟩
      have minus : HasDerivWithinAt f (d 0) (Icc (-P) 0) 0 := by
        simpa only [Function.comp_def, fc _, one_smul] using
          endd.scomp (h := fun t : ℝ => t+P) (s := Icc (-P) 0) 0 ((hasDerivAt_id' (0:ℝ)).add_const P).hasDerivWithinAt maps
      apply (minus.union (der 0 (left_mem_Icc.mpr pos.le))).hasDerivAt
      rw [Icc_union_Icc_eq_Icc (show -P ≤ 0 by linarith) pos.le]
      exact Icc_mem_nhds (by linarith) pos
    exact (der _ ⟨lt.le,hu.2.le⟩).hasDerivAt (Icc_mem_nhds lt hu.2)
  let n := toIcoDiv pos 0 x
  have eq : toIcoMod pos 0 x = x - n • P := eq_sub_iff_add_eq.mpr
    (toIcoMod_add_toIcoDiv_zsmul pos 0 x)
  have mem := toIcoMod_mem_Ico' pos x
  rw [eq] at mem
  have h := onRange _ mem
  rw [dc.sub_zsmul_eq n] at h
  simpa only [Function.comp_def, fc.sub_zsmul_eq n, one_smul] using
    h.scomp (h := fun t : ℝ => t - n • P) x ((hasDerivAt_id' x).sub_const (n • P))

theorem assemble (pos : 0 < T) (mid : f T = g 0) (endpt : g T = f 0)
    (dp : Function.Periodic d (2*T))
    (df : ∀ t ∈ Icc 0 T, HasDerivWithinAt f (d t) (Icc 0 T) t)
    (dg : ∀ t ∈ Icc 0 T, HasDerivWithinAt g (d (t+T)) (Icc 0 T) t)
    (x : ℝ) : HasDerivAt (loop pos f g) (d x) x := by
  refine extend (by positivity) (periods pos f g) dp ?_ x
  have first (t) (ht : t ∈ Icc 0 T) : HasDerivWithinAt (loop pos f g) (d t) (Icc 0 T) t :=
    (df _ ht).congr (fun _ h => left pos f g h) (left pos f g ht)
  have second (t) (ht : t ∈ Icc T (2*T)) :
      HasDerivWithinAt (loop pos f g) (d t) (Icc T (2*T)) t := by
    have maps : MapsTo (fun u => u-T) (Icc T (2*T)) (Icc 0 T) := fun u hu =>
      ⟨by linarith [hu.1],by linarith [hu.2]⟩
    have der := dg _ (maps ht)
    simp only [sub_add_cancel] at der
    have same (u) (hu : u ∈ Icc T (2*T)) : loop pos f g u = g (u-T) := by
      simpa only [sub_add_cancel] using right pos mid endpt (maps hu)
    have aux : HasDerivWithinAt (fun u => g (u-T)) (d t) (Icc T (2*T)) t := by
      simpa only [Function.comp_def,one_smul] using
        der.scomp (h := fun u : ℝ => u - T) (s := Icc T (2*T)) t ((hasDerivAt_id' t).sub_const T).hasDerivWithinAt maps
    exact aux.congr same (same t ht)
  intro t ht
  rcases lt_trichotomy t T with lt | eq | gt
  · exact ((hasDerivWithinAt_inter (s := Icc 0 (2*T)) (Iic_mem_nhds lt)).mp
      ((first _ ⟨ht.1,lt.le⟩).mono (fun _ h => ⟨h.1.1,h.2⟩)))
  · subst t
    rw [← Icc_union_Icc_eq_Icc pos.le (show T ≤ 2*T by linarith)]
    exact (first _ (right_mem_Icc.mpr pos.le)).union (second _ (left_mem_Icc.mpr (by linarith)))
  · exact ((hasDerivWithinAt_inter (s := Icc 0 (2*T)) (Ici_mem_nhds gt)).mp
      ((second _ ⟨gt.le,ht.2⟩).mono (fun _ h => ⟨h.2,h.1.2⟩)))
end

theorem vanishes {r : ℝ → ℝ} (pos : 0 < P) (per : Function.Periodic r P)
    (ok : ∀ a b, IntervalIntegrable r volume a b)
    (limit : Tendsto (fun u => (∫ x in (0:ℝ)..u, r x) / u) atTop (𝓝 0)) :
    (∫ x in (0:ℝ)..P, r x) / P = 0 := by
  have seq : Tendsto (fun n : ℕ => (n:ℝ)*P) atTop atTop :=
    tendsto_natCast_atTop_atTop.atTop_mul_const pos
  apply tendsto_nhds_unique_of_eventuallyEq tendsto_const_nhds (limit.comp seq)
  filter_upwards [eventually_gt_atTop (0:ℕ)] with n hn
  have calcN := per.intervalIntegral_add_zsmul_eq (n : ℤ) 0 ok
  simp only [zero_add, zsmul_eq_mul, Int.cast_natCast] at calcN
  simp only [Function.comp_apply, calcN]
  exact (mul_div_mul_left _ _ (show (n:ℝ) ≠ 0 by positivity)).symm

end Orbit
end Verification
