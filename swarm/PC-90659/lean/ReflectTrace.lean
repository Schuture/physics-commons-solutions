import LogDet
/- Trace comparison by Cauchy--Schwarz reflection on a cyclic product.
   This proof uses the Frobenius norm of matrices. -/
open Matrix Finset
open scoped Matrix ComplexConjugate Matrix.Norms.Frobenius
namespace Pressure
noncomputable section
set_option maxHeartbeats 1400000
variable {n : ℕ}

def contraction (C : Mat n) :=
  (∀ X : Mat n, ‖X*C‖ ≤ ‖X‖) ∧ (∀ X : Mat n, ‖X*Cᴴ‖ ≤ ‖X‖)

theorem contraction_one : contraction (1:Mat n) := by simp [contraction]

theorem contraction_adj {C : Mat n} (h : contraction C) : contraction Cᴴ := by
  exact ⟨h.2, by simpa only [conjTranspose_conjTranspose] using h.1⟩

def chain (B : Mat n) (w : List (Mat n)) : Mat n :=
  (w.map (fun C => B*C)).prod

def value (B : Mat n) (w : List (Mat n)) := ‖(chain B w).trace‖

def weight (w : List (Mat n)) := by
  classical
  exact (w.map (fun C => if C=1 then 0 else 1 : Mat n → ℕ)).sum

def revAdj (w : List (Mat n)) := w.reverse.map Matrix.conjTranspose

def foldAt (w : List (Mat n)) :=
  w ++ [1] ++ revAdj w ++ [1]

@[simp] theorem chain_nil (B : Mat n) : chain B []=1 := by simp [chain]
@[simp] theorem chain_cons (B C : Mat n) (w : List (Mat n)) :
    chain B (C::w)=B*C*chain B w := by simp [chain]
@[simp] theorem chain_append (B : Mat n) (w t : List (Mat n)) :
    chain B (w++t)=chain B w*chain B t := by simp [chain]
@[simp] theorem chain_last (B C : Mat n) (w : List (Mat n)) :
    chain B (w++[C])=chain B w*B*C := by simp [mul_assoc]
theorem cyclic (B : Mat n) (w t : List (Mat n)) :
    value B (w++t)=value B (t++w) := by
  unfold value
  rw [chain_append,chain_append,Matrix.trace_mul_comm]
@[simp] theorem adj_nil : revAdj ([]:List (Mat n))=[] := rfl
@[simp] theorem adj_cons (C : Mat n) (w : List (Mat n)) :
    revAdj (C::w)=revAdj w++[Cᴴ] := by simp [revAdj]

open Classical in
@[simp] theorem weight_cons (C : Mat n) (w : List (Mat n)) :
    weight (C::w)=(if C=1 then 0 else 1)+weight w := by simp [weight]
@[simp] theorem weight_nil : weight ([]:List (Mat n))=0 := rfl
@[simp] theorem weight_append (w t : List (Mat n)) :
    weight (w++t)=weight w+weight t := by simp [weight]

@[simp] theorem weight_adj (w : List (Mat n)) : weight (revAdj w)=weight w := by
  classical
  induction w with
  | nil => simp
  | cons C w ih =>
    have h : Cᴴ=1 ↔ C=1 := by
      constructor
      · intro h
        simpa using congrArg Matrix.conjTranspose h
      · simp_all
    simp only [adj_cons,weight_append,ih,weight_cons,weight_nil,add_zero,zero_add,h,add_comm]

@[simp] theorem fold_weight (w : List (Mat n)) :
    weight (foldAt w)=2*weight w := by
  simp [foldAt,two_mul]
@[simp] theorem fold_length (w : List (Mat n)) :
    (foldAt w).length=2*w.length+2 := by
  simp [foldAt,revAdj]
  omega

theorem reverse_half (B : Mat n) (hB : Bᴴ=B) (w : List (Mat n)) :
    chain B (revAdj w)*B = (chain B w * B)ᴴ := by
  induction w with
  | nil => simp [hB]
  | cons C w ih =>
    rw [adj_cons,chain_last,ih,chain_cons]
    simp [hB,mul_assoc]

theorem fold_value (B : Mat n) (hB : Bᴴ=B) (w : List (Mat n)) :
    value B (foldAt w) = ‖chain B w * B‖^2 := by
  unfold value foldAt
  rw [chain_last,mul_one,chain_append,chain_last,mul_one,
    mul_assoc,reverse_half B hB,trace_mul_comm,frob_trace]
  simp [Complex.norm_real,abs_of_nonneg]

theorem fold_cs (B C D : Mat n) (hB : Bᴴ=B) (hC : contraction C) (hD : contraction D)
    (u v : List (Mat n)) :
    value B ((u++[C])++(v++[D])) ^ 2 ≤ value B (foldAt u) * value B (foldAt v) := by
  rw [fold_value B hB,fold_value B hB,← mul_pow]
  apply pow_le_pow_left₀ (norm_nonneg _) _ 2
  rw [chain_append,chain_last,chain_last]
  rw [Matrix.trace]
  exact le_trans (norm_sum_le _ _) ((frob_prod _ _).trans (mul_le_mul (hC.1 _) (hD.1 _)
    (norm_nonneg _) (norm_nonneg _)))

def words (S : Set (Mat n)) (l : ℕ) :=
  {w : List (Mat n) | w.length = l ∧ ∀ A ∈ w, A∈S}

theorem finite_words {S : Set (Mat n)} (hS : S.Finite) (l : ℕ) :
    (words S l).Finite := by
  induction l with
  | zero =>
    apply (Set.finite_singleton ([]:List (Mat n))).subset
    intro w hw
    exact List.length_eq_zero_iff.mp hw.1
  | succ l ih =>
    apply (hS.image2 List.cons ih).subset
    rintro (_|⟨A,w⟩) ⟨hl,h⟩
    · simp at hl
    refine ⟨A,h A (by simp),w,⟨by simpa using hl,?_⟩,rfl⟩
    exact fun C hc => h C (List.mem_cons_of_mem _ hc)

theorem folded_mem {S : Set (Mat n)} (h1 : (1:Mat n)∈S)
    (hs : ∀ C∈S, Cᴴ∈S) {w : List (Mat n)} (hw : ∀ C∈w,C∈S) :
    ∀ C∈foldAt w, C∈S := by
  simp only [foldAt, List.mem_append,List.mem_singleton,revAdj,
    List.mem_map,List.mem_reverse]
  rintro C (((h|rfl)|⟨A,h,rfl⟩)|rfl)
  · exact hw _ h
  · exact h1
  · exact hs _ (hw A h)
  · exact h1

theorem split_bad {w : List (Mat n)} {m : ℕ} (hl : w.length=2*m)
    (h : ∃ C∈w, C≠1) (B : Mat n) :
    ∃ (u v : List (Mat n)) (C D : Mat n),
     (∀ A, A∈u ∨ A∈v ∨ A=C ∨ A=D → A∈w) ∧
     2*u.length+2=2*m ∧ 2*v.length+2=2*m ∧
     value B w = value B ((u++[C])++(v++[D])) ∧
     weight (foldAt u)+weight (foldAt v) < 2*weight w := by
  classical
  obtain ⟨D,hD,hne⟩ := h
  obtain ⟨s,t,rfl⟩ := List.append_of_mem hD
  let l := t++s
  have hl' : l.length+1=2*m := by
    simp only [l,List.length_append,List.length_cons] at *
    omega
  have hpos : m>0 := by omega
  let u := l.take (m-1)
  have hu : u.length=m-1 := List.length_take_of_le (by omega)
  have hx : (l.drop (m-1)).length=m := by rw [List.length_drop]; omega
  obtain ⟨C,v,hv⟩ := List.exists_cons_of_ne_nil (l:=l.drop (m-1))
    (by intro h0; rw [h0,List.length_nil] at hx; omega)
  rw [hv,List.length_cons] at hx
  have he : u++C::v=t++s := by
    change u++C::v=l
    rw [← hv]
    exact List.take_append_drop _ _
  refine ⟨u,v,C,D,?_,by omega,by omega,?_,?_⟩
  · intro A ha
    have : A∈u++C::v++[D] := by simp; tauto
    rw [he] at this
    simp at this ⊢
    tauto
  · have ht : s++D::t=(s++[D])++t := by simp
    have hc : u++[C]++(v++[D])=(u++C::v)++[D] := by simp
    rw [ht,cyclic,hc,he,List.append_assoc]
  · have ha := congrArg weight he
    simp only [weight_append,weight_cons] at ha
    simp only [weight_append,weight_cons,fold_weight,if_neg hne]
    omega

theorem same_value {x a b : ℝ} (ha : 0≤a) (hb : 0≤b)
    (h : x^2≤a*b) (hx : a≤x) (hy : b≤x) :
    x ≤ a ∧ x ≤ b := by
  rcases lt_or_eq_of_le (ha.trans hx) with hp|hp
  · rw [sq] at h
    exact ⟨le_of_mul_le_mul_left (h.trans ((mul_le_mul_of_nonneg_left hy ha).trans_eq (mul_comm a x))) hp,
      le_of_mul_le_mul_left (h.trans (mul_le_mul_of_nonneg_right hx hb)) hp⟩
  exact ⟨hp ▸ ha,hp ▸ hb⟩


theorem chain_ones (B : Mat n) (w : List (Mat n)) (h : ∀ A∈w,A=1) :
    chain B w=B^w.length := by
  induction w with
  | nil => simp
  | cons a w ih =>
    rw [chain_cons,h a (by simp),mul_one,ih (fun C hC => h C (by simp [hC]))]
    simp [pow_succ']

theorem cyclic_contractions (B : Mat n) (hB : Bᴴ=B) (w : List (Mat n))
    (hc : ∀ A∈w,contraction A) {m : ℕ} (hl : w.length=2*m) :
    ‖(chain B w).trace‖ ≤ ‖(B^(2*m)).trace‖ := by
  classical
  let S : Set (Mat n) := insert 1 ({A | A ∈ w} ∪ {A | Aᴴ ∈ w})
  have hS : S.Finite := by
    have h : ({A | A∈w} : Set (Mat n)).Finite := by
      simpa using w.toFinset.finite_toSet
    apply (h.union (h.image Matrix.conjTranspose)).insert (1:Mat n) |>.subset
    simp only [S,Set.insert_subset_iff,Set.mem_insert_iff]
    refine ⟨Or.inl trivial,?_⟩
    intro A ha
    rcases ha with (ha|ha)
    · exact Or.inr (Or.inl ha)
    · exact Or.inr (Or.inr ⟨Aᴴ,ha,conjTranspose_conjTranspose _⟩)
  have hw : ∀ A∈S,contraction A := by
    rintro A (rfl|h|h)
    · exact contraction_one
    · exact hc A h
    · simpa using contraction_adj (hc Aᴴ h)
  have he : ∀ A∈S,Aᴴ∈S := by
    simp only [S,Set.mem_insert_iff,Set.mem_union,Set.mem_setOf_eq,conjTranspose_conjTranspose]
    rintro A (rfl|h|h)
    · simp
    · tauto
    · tauto
  let W := (finite_words hS (2*m)).toFinset
  have mem (l : List (Mat n)) :
      l∈W ↔ l.length=2*m ∧ ∀ A∈l,A∈S := Set.Finite.mem_toFinset _
  have hw0 : w∈W := (mem w).mpr ⟨hl,fun A ha => Or.inr (Or.inl ha)⟩
  obtain ⟨x,hx,hm⟩ := W.exists_max_image (value B) ⟨w,hw0⟩
  let F := W.filter fun y => value B x ≤ value B y
  have hx' : x∈F := mem_filter.mpr ⟨hx,le_rfl⟩
  obtain ⟨y,hy,hy'⟩ := F.exists_min_image weight ⟨x,hx'⟩
  obtain ⟨hyw,hxy⟩ := mem_filter.mp hy
  obtain ⟨hylen,hyletters⟩ := (mem y).mp hyw
  have hones : ∀ A∈y,A=1 := by
    by_contra! hbad
    obtain ⟨u,v,C,D,hsub,hu,hv,heq,hsmall⟩ := split_bad hylen hbad B
    have hfw : foldAt u∈W := (mem _).mpr
      ⟨(fold_length _).trans hu,
       folded_mem (show (1:Mat n)∈S from Or.inl rfl) he
         (fun A h => hyletters A (hsub A (Or.inl h)))⟩
    have hgw : foldAt v∈W := (mem _).mpr
      ⟨(fold_length _).trans hv,
       folded_mem (show (1:Mat n)∈S from Or.inl rfl) he
         (fun A h => hyletters A (hsub A (Or.inr (Or.inl h))))⟩
    have ht := fold_cs B C D hB
      (hw C (hyletters _ (hsub _ (by tauto))))
      (hw D (hyletters _ (hsub _ (by tauto)))) u v
    rw [← heq] at ht
    have hp := same_value (norm_nonneg _) (norm_nonneg _) ht
      ((hm _ hfw).trans hxy) ((hm _ hgw).trans hxy)
    have hf := hy' _ (mem_filter.mpr ⟨hfw,hxy.trans hp.1⟩)
    have hg := hy' _ (mem_filter.mpr ⟨hgw,hxy.trans hp.2⟩)
    omega
  have result := (hm w hw0).trans hxy
  unfold value at result
  rwa [chain_ones B y hones,hylen] at result

end
end Pressure

#print axioms Pressure.cyclic_contractions

