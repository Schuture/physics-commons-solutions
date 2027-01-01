import Exact
import QS.Lib.Vector3

/-! Compare the input of the pinned theorem with the two pulled-back
one-forms of Rudolph, definitions 1 and 2. No overlap or regularity
condition across labels is introduced. -/
open QS Set
open scoped ContDiff
noncomputable section
namespace Verification.Paper

abbrev Plane := ℝ × ℝ
def angles (S : Set E3) (B : E3 → E3) (s : E3 → ℝ) (X : Plane → E3) : Prop :=
  ContDiff ℝ 1 X ∧ Set.range X = S ∧
  (∀ u v, X u = X v ↔ ∃ m n : ℤ, u - v = (2*Real.pi*m, 2*Real.pi*n)) ∧
  (∀ u, Function.Injective (fderiv ℝ X u)) ∧
  ∃ I G O R : ℝ, ∀ u v : Plane,
    let x := X u
    let w := fderiv ℝ X u v
    inner ℝ (B x) w = I * v.1 + G * v.2 ∧
    inner ℝ (cross (gradient s x) (B x)) w / ‖gradient s x‖ ^ 2 =
      O * v.2 - R * v.1

def strength (S : Set E3) (B : E3 → E3) (s : E3 → ℝ) : Prop :=
  ∃ (X : Plane → E3) (M N : ℤ) (b : ℝ → ℝ),
    angles S B s X ∧ Nat.Coprime M.natAbs N.natAbs ∧ ContDiff ℝ ∞ b ∧
    (∀ w, b (w + 2*Real.pi) = b w) ∧
    ∀ θ φ : ℝ, ‖B (X (θ,φ))‖ = b (M * θ - N * φ)

variable {U Γ S : Set E3} {B : E3 → E3} {s p : E3 → ℝ} {X : Plane → E3}

theorem same (u v : Plane) :
    (SameAngle u.1 v.1 ∧ SameAngle u.2 v.2) ↔
      ∃ m n : ℤ, u - v = (2*Real.pi*m, 2*Real.pi*n) := by
  constructor
  · rintro ⟨⟨m,hm⟩,n,hn⟩
    exact ⟨m,n,Prod.ext (hm.trans (mul_comm _ _)) (hn.trans (mul_comm _ _))⟩
  · rintro ⟨m,n,h⟩
    exact ⟨⟨m,(congrArg Prod.fst h).trans (mul_comm _ _)⟩,
      ⟨n,(congrArg Prod.snd h).trans (mul_comm _ _)⟩⟩

theorem angle_iff : IsJointChart S B s X ↔ angles S B s X := by
  constructor
  · intro h
    obtain ⟨I,G,c,O,h₁,h₂⟩ := h.coefficients
    refine ⟨h.contDiff,h.range_eq,fun u v => (h.fibers u v).trans (same u v),
      h.immersion,I,G,O,-c,?_⟩
    intro u v
    dsimp only
    obtain ⟨b₁,c₁⟩ := h₁ u
    obtain ⟨b₂,c₂⟩ := h₂ u
    have linear : fderiv ℝ X u v =
        v.1 • fderiv ℝ X u (1,0) + v.2 • fderiv ℝ X u (0,1) := by
      rw [← map_smul, ← map_smul, ← map_add]
      congr 1
      ext <;> simp
    rw [linear, inner_add_right, real_inner_smul_right, real_inner_smul_right, b₁,b₂,
      inner_add_right, real_inner_smul_right, real_inner_smul_right,
      inner_cross_eq,inner_cross_eq,add_div,mul_div_assoc,mul_div_assoc,c₁,c₂]
    constructor <;> ring
  · rintro ⟨smooth,surj,periodic,rank,I,G,O,R,h⟩
    refine ⟨smooth,surj,fun u v => (periodic u v).trans (same u v).symm,rank,I,G,-R,O,?_,?_⟩
    · intro u
      simpa only [inner_cross_eq,mul_one,mul_zero,add_zero,zero_sub] using h u (1,0)
    · intro u
      simpa only [inner_cross_eq,mul_one,mul_zero,zero_add,sub_zero] using h u (0,1)

theorem strength_iff : IsQuasisymmetricOn S B s ↔ strength S B s := by
  constructor
  · rintro ⟨X,M,N,b,A,c,d,f,g⟩
    exact ⟨X,M,N,b,angle_iff.mp A,c,d,f,fun θ φ => g (θ,φ)⟩
  · rintro ⟨X,M,N,b,A,c,d,f,g⟩
    exact ⟨X,M,N,b,angle_iff.mpr A,c,d,f,fun u => g u.1 u.2⟩

theorem filling_iff : IsQuasisymmetricFilling U Γ B p s ↔
    IsNestedEquilibrium U Γ B p s ∧ ∀ t ∈ s '' (U \ Γ), strength (leaf (U \ Γ) s t) B s := by
  constructor
  · intro h
    exact ⟨⟨h.solid,h.equilibrium,h.nonzero,h.axis,h.label⟩,
      fun t ht => strength_iff.mp (h.quasisymmetric t ht)⟩
  · rintro ⟨h,a⟩
    exact ⟨h.solid,h.equilibrium,h.nonzero,h.axis,h.label,
      fun t ht => strength_iff.mpr (a t ht)⟩

#print angles
#print strength
#check angle_iff
#check strength_iff
#check filling_iff
#print axioms angle_iff
#print axioms strength_iff
#print axioms filling_iff
end Verification.Paper
