import IndependentTrace
open Matrix Finset
open scoped Matrix ComplexConjugate Matrix.Norms.Frobenius
namespace Pressure
noncomputable section
set_option maxHeartbeats 1100000
variable {n m : ℕ}

/- Reflection for a word of different complex (non-normal) matrices.
   For an even number of factors the maximum is attained on an alternating
   word in some letter and its adjoint. No singular-value inequality is used. -/
def alt (A : Mat n) : ℕ → List (Mat n)
  | 0 => []
  | k+1 => A :: alt Aᴴ k

lemma alt_length (A : Mat n) (k : ℕ) : (alt A k).length = k := by
  induction k generalizing A with
  | zero => rfl
  | succ k ih => simp only [alt,List.length_cons,ih]

lemma alt_two (A : Mat n) (k : ℕ) : alt A (2*(k+1)) = A :: Aᴴ :: alt A (2*k) := by
  simp only [Nat.mul_succ, alt,conjTranspose_conjTranspose]

lemma alt_last (A : Mat n) (k : ℕ) : alt A (2*k+1) = alt A (2*k) ++ [A] := by
  induction k with
  | zero => simp [alt]
  | succ k ih =>
    rw [alt,alt_two,alt_two]
    simp only [List.cons_append,conjTranspose_conjTranspose]
    exact congrArg (fun z => A::Aᴴ::z) ih

lemma alt_double (A : Mat n) (k : ℕ) :
    alt A k ++ revAdj (alt A k) = alt A (2*k) := by
  induction k generalizing A with
  | zero => simp [alt]
  | succ k ih =>
    rw [alt,adj_cons,List.cons_append,← List.append_assoc,ih,← alt_last,alt_two,alt]
    simp

lemma alt_prod (A : Mat n) (k : ℕ) :
    (alt A (2*k)).prod = (A*Aᴴ)^k := by
  induction k with
  | zero => simp [alt]
  | succ k ih =>
    rw [alt_two,List.prod_cons,List.prod_cons,ih,pow_succ',mul_assoc]

lemma alt_split (A : Mat n) (k l : ℕ) (hle : k≤l) :
    ∃ t, alt A l = alt A k ++ t := by
  induction k generalizing A l with
  | zero => exact ⟨alt A l,rfl⟩
  | succ k ih =>
    obtain _|l := l
    · omega
    obtain ⟨t,ht⟩ := ih Aᴴ l (by omega)
    exact ⟨t,by rw [alt,alt,ht,List.cons_append]⟩

def vword (w : List (Mat n)) := ‖w.prod.trace‖

lemma vword_comm (w t : List (Mat n)) : vword (w++t) = vword (t++w) := by
  rw [vword,vword,List.prod_append,List.prod_append,trace_mul_comm]

lemma vword_value (w : List (Mat n)) : vword w = value 1 w := by
  simp [vword,value,chain]

lemma vword_fold (w : List (Mat n)) : vword (w++revAdj w) = ‖w.prod‖^2 := by
  have ha : (revAdj w).prod = w.prodᴴ := by
    induction w with
    | nil => simp
    | cons x w ih =>
      rw [adj_cons,List.prod_append,ih]
      simp
  rw [vword,List.prod_append,ha,trace_mul_comm,frob_trace]
  simp [Complex.norm_real,abs_of_nonneg]

lemma vword_cs (w t : List (Mat n)) :
    vword (w++t)^2 ≤ vword (w++revAdj w)*vword (t++revAdj t) := by
  rw [vword_fold,vword_fold,← mul_pow]
  apply pow_le_pow_left₀ (norm_nonneg _) _ 2
  rw [List.prod_append,Matrix.trace]
  exact (norm_sum_le _ _).trans (frob_prod _ _)

variable {S : Set (Mat n)} {N : ℝ}

def optimal (S : Set (Mat n)) (m : ℕ) (N : ℝ) (w : List (Mat n)) :=
  w ∈ words S (2*m) ∧ vword w = N

lemma optimal_cyclic (w t : List (Mat n)) (h : optimal S m N (w++t)) :
    optimal S m N (t++w) := by
  obtain ⟨⟨hl,hb⟩,he⟩ := h
  refine ⟨⟨?_,?_⟩,(vword_comm _ _).trans he⟩
  · rw [List.length_append,add_comm,← List.length_append,hl]
  · intro a ha
    exact hb a (by simp only [List.mem_append] at *; tauto)

lemma optimal_reflect (hs : ∀ A∈S,Aᴴ∈S)
    (hN : ∀ w∈words S (2*m),vword w ≤ N)
    (w t : List (Mat n)) (h : optimal S m N (w++t)) (hw : w.length=m) :
    optimal S m N (w++revAdj w) := by
  have ht : t.length=m := by
    have := h.1.1
    rw [List.length_append] at this
    omega
  have mem (p : List (Mat n)) (hp : p.length=m) (hq : ∀ A∈p,A∈w++t) :
      p++revAdj p ∈ words S (2*m) := by
    refine ⟨by simp [revAdj,hp,two_mul],?_⟩
    simp only [List.mem_append,revAdj,List.mem_map,List.mem_reverse]
    rintro A (ha|⟨B,hb,rfl⟩)
    · exact h.1.2 A (hq A ha)
    · exact hs B (h.1.2 B (hq B hb))
  have hw' := mem w hw (fun A ha => List.mem_append.mpr (Or.inl ha))
  have ht' := mem t ht (fun A ha => List.mem_append.mpr (Or.inr ha))
  have hc := vword_cs w t
  rw [h.2] at hc
  have ha := hN _ hw'
  exact ⟨hw',le_antisymm ha (same_value (norm_nonneg _) (norm_nonneg _) hc ha (hN _ ht')).1⟩


lemma optimal_double (hs : ∀ A∈S,Aᴴ∈S)
    (hN : ∀ w∈words S (2*m),vword w ≤ N)
    {A : Mat n} {k : ℕ} (hk : k≤m) {t : List (Mat n)}
    (h : optimal S m N (alt A k++t)) :
    ∃ y, optimal S m N (alt A (2*k)++y) := by
  have hl := h.1.1
  rw [List.length_append,alt_length] at hl
  let p := t.take m
  let q := t.drop m
  have hp : p.length=m := List.length_take_of_le (by omega)
  have hq : q.length=m-k := by rw [List.length_drop]; omega
  have h0 : t=p++q := (List.take_append_drop _ _).symm
  rw [h0,← List.append_assoc] at h
  have h' := optimal_cyclic _ _ h
  rw [← List.append_assoc] at h'
  have h'' := optimal_reflect hs hN _ _ h' (by rw [List.length_append,alt_length,hq]; omega)
  have had : revAdj (q++alt A k) = revAdj (alt A k)++revAdj q := by simp [revAdj]
  rw [had,List.append_assoc] at h''
  have he := optimal_cyclic _ _ h''
  rw [← List.append_assoc,alt_double,List.append_assoc] at he
  exact ⟨_,he⟩

lemma optimal_all (hs : ∀ A∈S,Aᴴ∈S)
    (hN : ∀ w∈words S (2*m),vword w ≤ N)
    {A : Mat n} {t : List (Mat n)} (h : optimal S m N (A::t)) :
    optimal S m N (alt A (2*m)) := by
  have hp := h.1.1
  rw [List.length_cons] at hp
  have hold : ∀ k : ℕ, k+1≤m → ∃ t', optimal S m N (alt A (k+1)++t') := by
    intro k
    induction k with
    | zero => exact fun _ => ⟨t,h⟩
    | succ k ih =>
      intro hle
      obtain ⟨t',ht'⟩ := ih (by omega)
      obtain ⟨y,hy⟩ := optimal_double hs hN (by omega : k+1≤m) ht'
      obtain ⟨z,hz⟩ := alt_split A (k+1+1) (2*(k+1)) (by omega)
      rw [hz,List.append_assoc] at hy
      exact ⟨_,hy⟩
  obtain ⟨t',ht'⟩ := hold (m-1) (by omega)
  rw [show m-1+1=m by omega] at ht'
  obtain ⟨y,hy⟩ := optimal_double hs hN le_rfl ht'
  have hy' := hy.1.1
  rw [List.length_append,alt_length] at hy'
  rwa [List.length_eq_zero_iff.mp (by omega : y.length=0),List.append_nil] at hy


theorem max_word (w : List (Mat n)) (hl : w.length=2*m) (hm : 0<m)
    (h : ∀ A∈w, ‖((A*Aᴴ)^m).trace‖ ≤ N) : ‖w.prod.trace‖ ≤ N := by
  classical
  let S : Set (Mat n) := {A | A∈w} ∪ {A | Aᴴ∈w}
  have hS : S.Finite := by
    have h₁ : ({A | A∈w} : Set (Mat n)).Finite := by
      simpa using w.toFinset.finite_toSet
    refine (h₁.union (h₁.image Matrix.conjTranspose)).subset ?_
    rintro A (ha|ha)
    · exact Or.inl ha
    · exact Or.inr ⟨Aᴴ,ha,conjTranspose_conjTranspose _⟩
  have hs : ∀ A∈S,Aᴴ∈S := by
    simp only [S,Set.mem_union,Set.mem_setOf_eq,conjTranspose_conjTranspose]
    tauto
  let W := (finite_words hS (2*m)).toFinset
  have mem (l : List (Mat n)) : l∈W ↔ l∈words S (2*m) := Set.Finite.mem_toFinset _
  have hw : w ∈ W := (mem w).mpr ⟨hl, fun A ha => Or.inl ha⟩
  obtain ⟨x,hx,hmx⟩ := W.exists_max_image vword ⟨w,hw⟩
  have hm' (t : List (Mat n)) (ht : t ∈ words S (2*m)) : vword t ≤ vword x :=
    hmx t ((mem _).mpr ht)
  apply (hmx w hw).trans
  have hx' := (mem _).mp hx
  obtain ⟨A,t,rfl⟩ := List.exists_cons_of_ne_nil (l:=x) (by
    intro he
    have hp := hx'.1
    rw [he,List.length_nil] at hp
    omega)
  have he := optimal_all hs hm' (A:=A) (t:=t) ⟨hx',rfl⟩
  rw [← he.2,vword,alt_prod]
  rcases hx'.2 A (by simp) with ha|ha
  · exact h A ha
  have hA := h Aᴴ ha
  rw [conjTranspose_conjTranspose] at hA
  have ho : ∀ k : ℕ, (A*Aᴴ)^k*A = A*(Aᴴ*A)^k := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [pow_succ',mul_assoc,ih,pow_succ']
      simp only [mul_assoc]
  obtain _|m := m
  · omega
  rw [pow_succ,← mul_assoc,ho,Matrix.trace_mul_comm]
  rw [pow_succ'] at hA
  simpa [mul_assoc] using hA

end
end Pressure
#print axioms Pressure.max_word
