import ImgProofs.RealColumns

noncomputable section
namespace Img.Proofs
open Matrix InnerProductSpace
open scoped InnerProductSpace
variable {k : ℕ} {δ : ℝ}

def complexify (k : ℕ) : Vec (k+1) →ₗ[ℝ] ModeSpace k where
  toFun v := WithLp.toLp 2 (fun i => (v i : ℂ))
  map_add' := by intros; ext i; simp
  map_smul' := by intros; ext i; simp [Complex.real_smul]

theorem complexify_eval (v : Vec (k+1)) (i : Fin (k+1)) :
    complexify k v i = ↑(v i) := rfl

theorem complexify_inner (v w : Vec (k+1)) :
    ⟪complexify k v,complexify k w⟫_ℂ = ↑(v ⬝ᵥ w) := by
  simp only [PiLp.inner_apply,complexify_eval,RCLike.inner_apply,Complex.conj_ofReal,
    dotProduct,Complex.ofReal_sum,Complex.ofReal_mul]
  apply Finset.sum_congr rfl
  intros; ring

theorem complexify_sq (v : Vec (k+1)) : ‖complexify k v‖^2 = lenSq v := by
  rw [PiLp.norm_sq_eq_of_L2]
  simp only [complexify_eval,Complex.norm_real,Real.norm_eq_abs,sq_abs,lenSq]

theorem complexify_injective (k : ℕ) : Function.Injective (complexify k) := by
  intro v w he
  funext i
  exact Complex.ofReal_injective (congrArg (fun z : ModeSpace k => z i) he)

theorem column_complexify (hd : Width δ) (j : Fin (k+1)) :
    slitColumn k δ j = complexify k ((pupilB (k+1) δ).col j) := by
  ext i
  rw [slit_column hd,complexify_eval]
  rfl

theorem column_inner (hd : Width δ) (v : Vec (k+1)) (j : Fin (k+1)) :
    ⟪complexify k v,slitColumn k δ j⟫_ℂ = ↑((v ᵥ* pupilB (k+1) δ) j) := by
  rw [column_complexify hd,complexify_inner]
  rfl

def projectColumns (k : ℕ) (δ : ℝ) : Vec (k+1) →ₗ[ℝ] ModeSpace k :=
  (complexify k).comp (pupilB (k+1) δ).mulVecLin

theorem project_single (hd : Width δ) (j : Fin (k+1)) :
    projectColumns k δ (Pi.single j 1) = slitColumn k δ j := by
  rw [column_complexify hd]
  change complexify k (pupilB (k+1) δ *ᵥ Pi.single j 1) = _
  simp [mulVec_single]

def GS (k : ℕ) (δ : ℝ) := gramSchmidt ℂ (slitColumn k δ)

def onlyParity {n : ℕ} (v : Vec n) (j : Fin n) :=
  ∀ i : Fin n, i.val%2 ≠ j.val%2 → v i = 0

theorem onlyParity.mul {n : ℕ} {j : Fin n} {v : Vec n} {B : Mat n}
    (h : onlyParity v j) (hb : IsParity B) : onlyParity (B *ᵥ v) j := by
  intro i hi
  rw [mulVec,dotProduct]
  apply Finset.sum_eq_zero
  intro r _
  by_cases he : r.val%2=j.val%2
  · rw [hb i r (by omega),zero_mul]
  · rw [h r he,mul_zero]

theorem onlyParity.vec {n : ℕ} {j : Fin n} {v : Vec n} {B : Mat n}
    (h : onlyParity v j) (hb : IsParity B) : onlyParity (v ᵥ* B) j := by
  rw [← mulVec_transpose]
  exact h.mul (fun i l he => hb l i (Ne.symm he))

theorem gs_real (hd : Width δ) (j : Fin (k+1)) :
    ∃ z : Vec (k+1), z j = 1 ∧ (∀ i > j, z i = 0) ∧ onlyParity z j ∧
      GS k δ j = projectColumns k δ z := by
  induction j using WellFoundedLT.induction with
  | ind j ih =>
    classical
    let I := Finset.Iio j
    have hv (i : Fin (k+1)) : ∃ z : Vec (k+1), i ∈ I →
        (∀ l > i, z l = 0) ∧ onlyParity z i ∧ GS k δ i = projectColumns k δ z := by
      by_cases h : i ∈ I
      · obtain ⟨z,_,ha,hb,hc⟩ := ih i (Finset.mem_Iio.mp h)
        exact ⟨z,fun _ => ⟨ha,hb,hc⟩⟩
      exact ⟨0,fun hi => False.elim (h hi)⟩
    choose z hz using hv
    let B := pupilB (k+1) δ
    let a (i : Fin (k+1)) := ((B *ᵥ z i) ᵥ* B) j / ‖GS k δ i‖ ^ 2
    let y := ∑ i ∈ I, a i • z i
    have hy (l : Fin (k+1)) (hl : j ≤ l) : y l = 0 := by
      simp only [y,Finset.sum_apply]
      apply Finset.sum_eq_zero
      intro i hi
      simp [(hz i hi).1 l ((Finset.mem_Iio.mp hi).trans_le hl)]
    refine ⟨Pi.single j 1 - y,by simp [hy j le_rfl],
      fun i hi => by simp [hy i hi.le,hi.ne'],?_,?_⟩
    · intro l hl
      have he : l ≠ j := by omega
      have hy' : y l = 0 := by
        simp only [y,Finset.sum_apply,Pi.smul_apply,smul_eq_mul]
        apply Finset.sum_eq_zero
        intro i hi
        by_cases hp : l.val%2=i.val%2
        · have hb : IsParity B := pupil_parity hd _
          have ha := (((hz i hi).2.1.mul hb).vec hb) j (by omega)
          simp [a,ha]
        · rw [(hz i hi).2.1 l hp,mul_zero]
      simp [he,hy']
    · rw [map_sub,project_single hd,eq_sub_iff_add_eq]
      unfold y
      rw [map_sum]
      refine Eq.trans ?_ (gramSchmidt_def'' ℂ (slitColumn k δ) j).symm
      congr 1
      apply Finset.sum_congr rfl
      intro i hi
      have hgi := (hz i hi).2.2
      have he : ⟪GS k δ i,slitColumn k δ j⟫_ℂ = ↑(((B *ᵥ z i) ᵥ* B) j) := by
        rw [hgi]; exact column_inner hd _ _
      rw [map_smul,← hgi]
      change a i • GS k δ i =
        (⟪GS k δ i,slitColumn k δ j⟫_ℂ / (↑‖GS k δ i‖:ℂ)^2) • GS k δ i
      rw [he,← Complex.ofReal_pow,← Complex.ofReal_div,Complex.coe_smul]

end Img.Proofs
