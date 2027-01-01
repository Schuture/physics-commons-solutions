import ImgProofs.BandGram

noncomputable section
namespace Img.Proofs
open Real MeasureTheory
variable {m n : ℕ} {f g : ℝ → ℝ}

def rawCoeff (x : Vec m) (n : ℕ) :=
  arcMean (fun z => bandSum x cPoly z * chebC n z)

theorem arc_minus (hf : Continuous f) (hg : Continuous g) :
    arcMean (fun z => f z - g z) = arcMean f - arcMean g :=
  integral_sub (arc_int hf) (arc_int hg)

theorem arc_recover (x : Vec m) (hn : 0 < n) :
    rawCoeff x n = arcMean (fun z => packetC x z * chebC n z) := by
  have he : rawCoeff x n = arcMean (fun z => packetC x z * chebC n z -
      packetC x 0 * chebC n z) := by
    unfold rawCoeff arcMean
    apply integral_congr_ae
    filter_upwards with z
    simp only [bandSum,fun i : Fin m => cPoly_eq (n:=degree i) (Nat.succ_pos _) z.property,
      centeredC,mul_sub,Finset.sum_sub_distrib,sub_mul,packetC]
  rw [he,arc_minus (show Continuous (fun z => packetC x z * chebC n z)
    from (packet_cont x).mul (chebC_cont n)) (show Continuous (fun z => packetC x 0 * chebC n z)
    from continuous_const.mul (chebC_cont n)),arc_mul,arc_C hn,mul_zero,sub_zero]

theorem raw_degree (x : Vec m) (i : Fin m) : rawCoeff x (degree i) = x i :=
  (arc_recover x (Nat.succ_pos _)).trans (packet_moment x i)

theorem raw_vanish (x : Vec m) (hn : m < n) : rawCoeff x n = 0 := by
  rw [arc_recover x (by omega), packet_mean x (chebC_cont _)]
  exact Finset.sum_eq_zero fun i _ => by
    rw [arc_ortho_lt (show degree i < n by unfold degree; omega),mul_zero]

theorem band_recur_point (hn : 0 < n) {z : ℝ} (hz : z ∈ Set.Icc (-1:ℝ) 1) :
    4 * (1-z^2) * chebC (n+2) z =
      2 * chebC (n+2) z - chebC n z - chebC (n+4) z := by
  have he : chebT 1 z = z := by simp [chebT,cos_arccos hz.1 hz.2]
  have ht := cheb_product 1 1 le_rfl z
  rw [he,show 1+1=2 by decide,show (1:ℕ)-1=0 by decide,cheb_zero] at ht
  have hs := cheb_product 2 (n+2) (by omega) z
  rw [show 2+(n+2)=n+4 by omega,show n+2-2=n by omega] at hs
  simp only [chebC,hn.ne',Nat.add_eq_zero_iff,OfNat.ofNat_ne_zero,and_false,ite_false]
  linear_combination -2 * √2 * chebT (n+2) z * ht - √2 * hs

end Img.Proofs
