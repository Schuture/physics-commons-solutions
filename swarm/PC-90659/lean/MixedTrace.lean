import MaxWord
open Matrix Finset
open scoped Matrix ComplexConjugate Matrix.Norms.Frobenius
namespace Pressure
noncomputable section
set_option maxHeartbeats 1100000
variable {n m : ℕ}
/- The sandwich matrices may be different for each time slice.
   This deduction uses only reflections, with no infinite-dimensional
   operator statements. -/
lemma alt_contractions (C : Mat n) (hc : contraction C) (k : ℕ) :
    ∀ A ∈ alt C k, contraction A := by
  induction k generalizing C with
  | zero => simp [alt]
  | succ k ih =>
    rw [alt]
    intro A h
    obtain rfl|h := List.mem_cons.mp h
    · exact hc
    · exact ih Cᴴ (contraction_adj hc) A h

lemma alt_map (D C : Mat n) (hD : Dᴴ = D) (k : ℕ) :
    (alt C k).map (fun X => D*X*D) = alt (D*C*D) k := by
  induction k generalizing C with
  | zero => rfl
  | succ k ih =>
    rw [alt,List.map_cons,ih,alt,conjTranspose_mul,conjTranspose_mul,hD,mul_assoc D Cᴴ D]

lemma alt_trace (D C : Mat n) (hD : Dᴴ=D) (hc : contraction C) (k : ℕ) :
    ‖(((D*C*D)*(D*C*D)ᴴ)^k).trace‖ ≤ ‖((D*D)^(2*k)).trace‖ := by
  have h := cyclic_contractions (D*D) (by simp [hD]) (alt C (2*k))
    (alt_contractions C hc _) (alt_length C (2*k))
  rw [← cyclic_sandwich] at h
  unfold sandwich at h
  rwa [alt_map D C hD,alt_prod] at h

def dominatedStep (A : Mat n) (m : ℕ) (M : ℝ) : Prop :=
  ∃ D C : Mat n, Dᴴ=D ∧ A=D*C*D ∧ contraction C ∧ ‖((D*D)^m).trace‖ ≤ M

theorem mixed_trace {M : ℝ} (A : Fin m → Mat n) (t : Fin m → ℝ)
    (hm : Even m) (hp : 0<m) (hd : ∀ i, dominatedStep (normalizeStep (A i,t i)) m M) :
    ‖(sequenceMat A).trace‖ ≤ Real.exp (∑ i, t i) * M := by
  let w := List.ofFn (fun i => normalizeStep (A i,t i))
  obtain ⟨k,hk⟩ := hm
  rw [← two_mul] at hk
  have hw : w.length=2*k := by simpa [w] using hk
  have ha (B : Mat n) (hb : B ∈ w) : ‖((B*Bᴴ)^k).trace‖ ≤ M := by
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hb
    obtain ⟨D,C,hD,he,hc,hd⟩ := hd i
    rw [he]
    rw [hk] at hd
    exact (alt_trace D C hD hc k).trans hd
  have ht := max_word w hw (by omega) ha
  change ‖(sequenceMat (fun i => (Real.exp (-t i):ℂ) • A i)).trace‖ ≤ M at ht
  rw [sc_sequence,trace_smul,norm_smul,← Complex.ofReal_prod,← Real.exp_sum,
      sum_neg_distrib,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (Real.exp_pos _),
      Real.exp_neg,inv_mul_le_iff₀ (Real.exp_pos _)] at ht
  exact ht

end
end Pressure
#print axioms Pressure.alt_trace
#print axioms Pressure.mixed_trace
