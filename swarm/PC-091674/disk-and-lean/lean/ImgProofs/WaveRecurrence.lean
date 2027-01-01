import ImgProofs.PupilProject

noncomputable section
namespace Img.Proofs
open Real Complex
variable {i j r N : ℕ}

def bareLeg (i : ℕ) (t : ℝ) := (-I)^i * (legendre i t:ℂ)

theorem raise_pupil (i : ℕ) :
    ∃ a b : ℝ, ∀ t : ℝ, -I*t*bareLeg i t =
      (a:ℂ)*bareLeg (i+1) t + (b:ℂ)*bareLeg (i-1) t := by
  cases i with
  | zero => exact ⟨1,0,fun t => by simp [bareLeg,legendre]⟩
  | succ i =>
    refine ⟨((i:ℝ)+2)/(2*i+3), -((i:ℝ)+1)/(2*i+3),fun t => ?_⟩
    have he : t*legendre (i+1) t =
        ((i:ℝ)+2)/(2*i+3)*legendre (i+2) t +
          ((i:ℝ)+1)/(2*i+3)*legendre i t := by
      simp only [legendre]
      field_simp
      ring
    have hw : (-I)^(i+2) = -(-I)^i := by rw [pow_add,neg_sq,I_sq]; ring
    have hm : -I*t*bareLeg (i+1) t =
        -(-I)^i * ↑(t * legendre (i+1) t) := by
      unfold bareLeg
      rw [pow_succ,ofReal_mul]
      linear_combination (-I)^i * (t:ℂ) * ↑(legendre (i+1) t) * I_sq
    rw [hm,he,Nat.succ_sub_one]
    unfold bareLeg
    rw [hw]
    push_cast
    ring

theorem raise_object (j : ℕ) :
    ∃ a b : ℝ, ∀ u : Point, u.val*chebT j u.val =
      a*chebT (j+1) u.val + b*chebT (j-1) u.val := by
  have he (u : Point) : chebT 1 u.val = u.val := by
    simp [chebT,Real.cos_arccos u.property.1 u.property.2]
  cases j with
  | zero => exact ⟨1,0,fun u => by simp [he,cheb_zero]⟩
  | succ j =>
    refine ⟨1/2,1/2,fun u => ?_⟩
    have hh := cheb_product 1 (j+1) (by omega) u.val
    rw [he,Nat.add_comm 1] at hh
    linarith

def powerWave (r i j : ℕ) : Response :=
  ⟨fun u => ⟨fun t => (-I*(t.val:ℂ)*u.val)^r * bareLeg i t.val * chebT j u.val, by
    have hc := leg_cont i
    unfold bareLeg
    fun_prop⟩, by
    apply ContinuousMap.continuous_of_continuous_uncurry
    simp only [ContinuousMap.coe_mk]
    have hc := leg_cont i
    have ht := cheb_cont j
    unfold bareLeg
    fun_prop⟩

theorem mode_to_power (i j : ℕ) :
    modeWave i j = (Real.sqrt (2*i+1:ℝ) * (if j=0 then (1:ℝ) else Real.sqrt 2)) •
      powerWave 0 i j := by
  ext u t
  simp only [modeWave,powerWave,pupilBasis,phasedLeg,legCoord,bareLeg,c_weight,
    ContinuousMap.coe_mk,ContinuousMap.smul_apply,Complex.real_smul,pow_zero]
  push_cast
  ring

theorem power_zero (hi : i < N) (hj : j < N) :
    projectResponse N (powerWave 0 i j) = powerWave 0 i j := by
  have h := project_basis hi hj
  rw [mode_to_power,map_smul] at h
  have hh : Real.sqrt (2*i+1:ℝ) * (if j=0 then (1:ℝ) else Real.sqrt 2) ≠ 0 := by
    split <;> positivity
  exact smul_right_injective _ hh h

theorem power_step (r i j : ℕ) : ∃ a b c d : ℝ,
    powerWave (r+1) i j =
      a • powerWave r (i+1) (j+1) + b • powerWave r (i+1) (j-1) +
      c • powerWave r (i-1) (j+1) + d • powerWave r (i-1) (j-1) := by
  obtain ⟨a,b,ha⟩ := raise_pupil i
  obtain ⟨c,d,hc⟩ := raise_object j
  refine ⟨a*c,a*d,b*c,b*d,?_⟩
  ext u t
  have hh := congrArg Complex.ofReal (hc u)
  push_cast at hh
  simp only [powerWave,ContinuousMap.coe_mk,ContinuousMap.smul_apply,
    ContinuousMap.add_apply,Complex.real_smul,pow_succ,Complex.ofReal_mul]
  conv_lhs =>
    rw [show ∀ z y w x v : ℂ, z*(y*w)*x*v=z*(y*x)*(w*v) by intros; ring,ha,hh]
  ring

theorem power_project (r : ℕ) (hi : i+r < N) (hj : j+r < N) :
    projectResponse N (powerWave r i j) = powerWave r i j := by
  induction r generalizing i j with
  | zero => exact power_zero hi hj
  | succ r ih =>
    obtain ⟨a,b,c,d,h⟩ := power_step r i j
    rw [h]
    simp only [map_add,map_smul,ih (i:=i+1) (j:=j+1) (by omega) (by omega),
      ih (i:=i+1) (j:=j-1) (by omega) (by omega),ih (i:=i-1) (j:=j+1) (by omega) (by omega),
      ih (i:=i-1) (j:=j-1) (by omega) (by omega)]

end Img.Proofs
