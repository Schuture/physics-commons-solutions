"""Regenerate the altered schedule proofs from the supplied, unmodified Lean file.

Only copies finite arithmetic / positivity, uniformity and transfer proofs from
the two indicated sections. In particular there is no edit of the operator
inequalities, the Hamiltonian, or the rate comparison lemmas.
"""
from rates import *
check()
OUT=Path(".tmp/lean")
OUT.mkdir(parents=True,exist_ok=True)
HEADER="""import Solution

/- Derived from the schedule portions of the supplied CMZ Solution.lean by
   submission/lean/generate.py. See rates.py for the new cutoffs. -/
set_option maxHeartbeats 4000000
set_option linter.all false

"""
def rng(a,b):return list(range(a,b+1))
def sub(s,r):
    for k,v in r.items():s=s.replace(k,v)
    return s
# Rewrite numerical rate annotations in the statements and in 'change'.
def tag(line,rate):
    P=r'(?:\(\-?\(?\d+(?:/\d+)?\)?\)|\d+)'
    return re.sub(' '+P+' '+P+'(?= :=|$| from Rate)'," "+bounds(rate),line)
def lower_module():
    labels=Lrates.copy()
    labels.update(ratio_minus_one=labels["ratio_residual"],trace_minus_one=labels["trace_residual"],
        total_inflation=worst(labels["ratio_residual"],labels["trace_residual"]))
    out=[HEADER]
    for line in rng(44729,44874)+rng(44907,45260)+rng(45348,45354)+rng(45372,45549)+rng(45575,45600):
        text=proof_lines.get(line,L[line])
        if text.startswith("theorem "):
            name=text.split()[1]
        if line not in proof_lines:
            if ": Bound " in text or "change Bound " in text:
                if name in labels:text=tag(text,labels[name])
            text=re.sub(r'\b(factor|Rate.inverseFactor grows|exactRate z regime|hv.divFactor grows) (\(?-?\d+(?:/\d+)?\)?) (\(-?\d+\)|-?\d+)',
                lambda t:t[1]+' '+num(powlabel(t[2],t[3]))+' 0',text)
            if 44778<=line<=44791 or 45220<=line<=45227 or 45415<=line<=45430:
                text=re.sub(r'\(([ab]) := (-?[\d/]+)\) \(([ijk]) := (-?\d+)\)',
                    lambda t:f"({t[1]} := {powlabel(t[2],t[4])}) ({t[3]} := 0)",text)
        text=text.replace("Jellium.Scaling","Jellium.Scaling.PowerLower")
        text=text.replace("(Or.inr ⟨rfl,by norm_num⟩)","(Or.inl (by norm_num))")
        if line==44917:
            text=f"  have H := Rate.inverseAt grows {num(-W)} 0 (A := {W}) (K := 0) (by norm_num) (by norm_num)"
        if line==44918:text=""
        if "have hrate : Bound" in text:
            text=text.split(":= by")[0]+":= by\n    unfold step; convert hi using 1 <;> norm_num"
        if "have hone :=" in text:text=text.replace("(b := 0) (j := 3)",f"(b := {-D}) (j := 1)")
        if line in (44952,44956):
            q=labels[name];text=re.sub(r'\(A := 0\) \(K := \d+\)',f'(A := {q[0]}) (K := {q[1]})',text)
        if line==45231:text=f"  · have hh := factor_mul ({D}) ({vexp}) 0 0 h.ne'"
        if line==45232:text=f"    rw [show ({D}:ℝ)+({vexp})={vexp+D} by norm_num,zero_add] at hh"
        if "have he : Real.log (p.D.m^2)" in text:text=f"  have he : Real.log (p.D.m^2)=2*((-({mexp}):ℝ)*p.z) := by"
        if "change _≤5*p.z" in text:text=text.replace("[hneg,hl]","[hneg,h]")
        if line==45480:
            text=f"  have H := (Rate.inverseAt grows ({qexp}) 0 (A := {-qexp}) (K := 0) (by norm_num) (by norm_num)).smul 2"
        if line==45575:
            text=f"""
theorem scalar_power : Bound scalarRemainder ({D}) 1 := by
  have ht : Tendsto inflation regime (𝓝 1) := by
    have h := (total_inflation.zeroLimit grows (by norm_num)).add_const 1
    change Tendsto (fun p : DensityGrid => p.G.traceFactor p.X+p.G.ratio p.X.g-1) _ _
    simpa only [sub_add_cancel,zero_add] using h
  have hm := ((Rate.byLimit ht).mul grows matching_rate).weaken grows (b := {D}) (j := 1) (by norm_num)
  have hr := total_inflation.prodAt grows ring_energy_rate (A := {D}) (K := 1) (by norm_num) (by norm_num)
  have hd := bulk_error_scaled.weaken grows (b := {D}) (j := 1) (by norm_num)
  have hu := ultraviolet_rate.weaken grows (b := {D}) (j := 1) (by norm_num)
  have hs := gaussian_exchange_rate.weaken grows (b := {D}) (j := 1) (by norm_num)
  exact ((((Asymptotics.IsBigO.sub hr hm).sub hd).sub hu).sub hs)

"""+text
        out.append(text)
    out.extend(["","end",""])
    return "\n".join(out)

def upper_module():
    assert e==u and not limit
    out=[HEADER]
    name=""
    for line in rng(57424,57822)+rng(57992,58428):
        if line in rng(57430,57433)+[57545,57546]+rng(58150,58154):continue
        text=proof_lines.get(line,L[line])
        if text.startswith("theorem "):name=text.split()[1]
        if (": Bound " in text or "change Bound " in text or "show Bound " in text) and name in Urates:
            text=tag(text,Urates[name])
        if 57580<=line<=57675 and text.startswith("  have h :"):
            text=text.split(":ℝ)=")[0]+":ℝ)="+num(Urates[name][0])+" := by norm_num"
        if line==57459:text=f"noncomputable def R := factor {num(-r)} 0 p.z+8"
        if text.startswith("theorem Rlarge"):
            text=f"theorem Rlarge : 8≤p.R := by unfold R; linarith only [factor_positive ({-r}) 0 p.pos]"
        if line==57544:
            text=f"""theorem R_rate : Bound R ({-r}) 0 :=
  (exactRate z regime ({-r}) 0).add ((constRate z regime 8).weaken grows (b := {-r}) (j := 0) (by norm_num))

theorem log_R_shift (n t : ℝ) (hn : 1≤n) (ht : 0≤t) :
    Bound (fun p => Real.log (n*(p.R+t))) 0 1 := by
  have C := (constRate z regime (Real.log (n*(9+t)))).weaken grows (b := 0) (j := 1) (by norm_num)
  apply (C.add ((coordinateRate grows).smul ({r}:ℝ))).boundBy
  filter_upwards with p
  have hn' : 0<n := by linarith
  have h1 : 1≤factor ({-r}) 0 p.z := by
    unfold factor; rw [zpow_zero,mul_one]; apply Real.one_le_exp
    exact mul_nonneg (by norm_num) p.pos.le
  have h2 : 1≤n*(p.R+t) := one_le_mul_of_one_le_of_one_le hn (by linarith only [ht,p.Rlarge])
  have h3 : n*(p.R+t)≤n*(9+t)*factor ({-r}) 0 p.z := by
    rw [mul_assoc]; apply mul_le_mul_of_nonneg_left _ hn'.le
    unfold R; nlinarith only [h1,ht]
  refine ⟨Real.log_nonneg h2,(Real.log_le_log (zero_lt_one.trans_le h2) h3).trans_eq ?_⟩
  rw [Real.log_mul (by positivity) (factor_positive _ _ p.pos).ne',factor_log _ _ p.pos]
  push_cast; ring
theorem log_R : Bound (fun p => Real.log p.R) 0 1 := by
  simpa only [add_zero,one_mul] using log_R_shift 1 0 le_rfl le_rfl"""
        if line==57553:text=text.replace("hF : Bound F","hF : Bound (fun p => Real.log (F p))")
        if line==57560:text="  exact le_of_eq (by ring)"
        if line in (57561,57562):text=text.replace(" R_rate "," log_R ")
        if line==57564:text="  apply log_poly_ratio (by norm_num : (0:ℝ)<1/2-bandPower) (log_R_shift n 2 hn (by norm_num))"
        if line==57806:text="""  have hs : Bound (fun p => 2 * Real.log (p.R+7)) 0 1 := by
    simpa only [one_mul] using (log_R_shift 1 7 le_rfl (by norm_num)).smul 2"""
        if line==57819:text="  exact le_of_eq (by ring)"
        if line==58149:text=f"""theorem inverse_R : Bound (fun p => p.R⁻¹) ({r}) 0 := by
  apply (Rate.inverseAt grows ({-r}) 0 (A := {r}) (K := 0) (by norm_num) (by norm_num)).boundBy
  filter_upwards with p
  have h : factor ({-r}) 0 p.z≤p.R := by unfold R; linarith
  have hf := factor_positive ({-r}) 0 p.pos
  exact ⟨inv_nonneg.mpr (hf.le.trans h),inv_anti₀ hf h⟩"""
        if line in [58139,58142]:
            text=text.split("⁻¹)")[0]+"⁻¹) "+bounds(Urates[name])+" := by"
        if line==58140:text=f"  have h := Rate.invProdAt grows inv_d_bound side_inv_rate (A := {Urates[name][0]}) (K := 0) (by norm_num) (by norm_num)"
        if line==58143:text=f"  apply (Rate.inverseAt grows (1/2-bandPower) 0 (A := {Urates[name][0]}) (K := 0) (by norm_num) (by norm_num)|>.smul 2).boundBy"
        text=text.replace("Jellium.UpperScaling","Jellium.PowerUpper")
        text=re.sub(r"norm_num \[(?:edgePower|bandPower|normalPower|meshPower)[^\]]*\]", "norm_num",text)
        text=text.replace("dsimp [b,edgePower]","dsimp [b]")
        text=sub(text,{"meshPower/2":num(m),"meshPower/4":num(w),"6*meshPower":num(j),
                       "4*meshPower":num(i),"2*meshPower":num(j-i),
                       "3*edgePower":num(f),"1/2+edgePower":"1/2+"+num(a),
                       "edgePower+bandPower":num(a)+"+bandPower",
                       "edgePower":num(s),"meshPower":num(x),"normalPower":num(u),"bandPower":num(b)})
        if line==57469 or 57661<=line<=57667:
            text=text.replace("(3/4)",f"({n}:ℝ)")
        if line==57464:text+=f"\nnoncomputable def logStep := factor ({step}) 0 p.z"
        if line in (57479,57566,57569,57762,57763,58000,58167):
            text=text.replace("slope","logStep")
        if line==57568:text=text.replace(f"({s})",f"({step})")
        if line==57620:text=f"""
theorem logStep_bound : Bound (fun p => p.logStep) ({step}) 0 :=
  exactRate z regime _ _
theorem inv_logStep_bound : Bound (fun p => p.logStep⁻¹) (-{step}) 0 := by
  exact Rate.inverseAt grows ({step}) 0 (by norm_num) (by norm_num)
"""
        if line==57796:text=text.replace(":= p.V.hθ;",":= factor_positive _ _ p.pos;")
        if line in (57529,58125):text=text.replace(": 0≤",": (0:ℝ)≤")
        if line==57536:text=text.replace(f"=({m}))", f"=({m}:ℝ))")
        if line==58127:text=text.replace("norm_num","norm_num <;> ring_nf")
        if line in (57561,57562):
            text=text.replace("log_poly_ratio (by norm_num)","log_poly_ratio (b := 1/2"+("-"+num(b) if line==57561 else "+"+num(a))+") (by norm_num)")
        out.append(text)
    return "\n".join(out)+"\n"

if __name__=="__main__":
    (OUT/"PowerLower.lean").write_text(lower_module())
    (OUT/"PowerUpper.lean").write_text(upper_module())
