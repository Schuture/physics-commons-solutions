"""Reprice the expression trees proved in files/gmb/Solution.lean using exact
Fractions. These trees are proof terms, not fitted numerical exponents.
The Lean encoder and this inspection script use the same routine.
Run from task root with python3 submission/lean/rates.py.
"""
import re
from fractions import Fraction as F
from pathlib import Path
from math import ceil
SEED = Path("files/gmb/Solution.lean")
L = [""] + SEED.read_text().splitlines()
import sys
old = "--first" in sys.argv
tied = "--tied" in sys.argv
limit = "--limit" in sys.argv or tied
assert not (old and limit)
target = F(1,10000 if old else 8804 if tied else 6652 if limit else 6653)
D = F(19,1000) # lower bin and reserve exponent
W = F(45,1000)
qexp = F(825,2000) # Q = g^(1/2 - .0875)
mexp = F(1019,2000)
vexp = F(1)
units = dict(x="14.2", a="0.55", b="920", f="4.8", s="2.05", u="5", e="5",
             i="47.4", j="48", w="6.2", n="10000", m="8.3", r="1")
if not old:
    units = dict(x="10.5006", a="0.5", b="649.55", f="3.5002", s="1.0001", u="4", e="4",
                 i="34.0021", j="34.0022", w="4.0003", n="6677.75", m="6.0004", r="1")
if limit:
    units = dict(x="10.5", a="0.5", b="649.5", f="3.5", s="1", u="4", e="4",
                 i="34", j="34", w="4", n="6677", m="6", r="1")
if tied:
    units = dict(x="13.5", a="0.5", b="860.5", f="4.5", s="2", u="5", e="5",
                 i="45", j="45", w="6", n="8838", m="8", r="1")
x,a,b,f,s,u,e,i,j,w,n,m,r = [F(v)*target for v in units.values()]
step = s if old else F("2" if limit else "2.0001")*target
H=F(1,2)
def powlabel(q,k):
    """Exponents (in units 1/2000) of the *lower inputs*, keyed by the
    old auxiliary power (q,k) of g^q z^k. Actual logarithms stay logarithms."""
    q=F(str(q).strip("()"))
    k=int(str(k).strip("()"))
    if k==0:return q
    table={
       H:{-2:1019,-4:1019,256:825}, 1:{-1:2000,-3:2038},
       0:{-2:38,-4:40,-5:40,4:-22,10:-26,20:-90,-512:660,
          -768:240,-100:540,-12:120}}
    return F(table[q][k],2000)
def num(v):
    return str(v) if v>=0 and v.denominator==1 else "("+str(v)+")"
def mult(rate,b):
    return rate[0]*b,rate[1]*b
def plus(rate,other):
    return rate[0]+other[0],rate[1]+other[1]
def worst(*rates):
    return min(rates,key=lambda z:(z[0],-z[1]))
def bounds(*rates):
    return " ".join(num(a)+" "+num(k) for a,k in rates)
def parts(text):
    count=0; pos=0
    for t,ch in enumerate(text):
        if ch=='(': count+=1
        if ch==')': count-=1
        if ch==' ' and count==0:
            if t>pos: yield text[pos:t]
            pos=t+1
    assert count==0,text
    if pos<len(text): yield text[pos:]
U0=dict(d=H+x,a=H+a,Q=H-b,fee=H+f,slope=s,logStep=step,U=H-u,ε=e,θ=i,N=-j,width=-w,ν=-n)
upper={p+k+"_bound": (v*h,0) for k,v in U0.items() for p,h in (("",1),("inv_",-1))}
upper.update(sides=(-m,0),inv_sides=(m,0),R_rate=(-r,0),log_side=(0,1),
             exp_step=(0,0),cap_log=(0,1),log_aQ=(0,1),log_RQ=(0,1),log_Ra=(0,1),
             pauli_growth=(0,0),step_diff=(step,0),truncation_rate=(8,0),
             seam_inverse=(b-H,0),width_inverse=(m-x-H,0),half_R_inv=(r,0),
             physical_scale=(-2,0))
lower=dict(widthBound=(-W,0),invWidthBound=(W,0),
           factorReserve=(0,0),baseReserve=(0,0),exponentialStep=(0,0),
           level_count=(-D,1),class_count=(-D,1),gap_count=(-2*D,2),
           four_class_count=(-4*D,4),exp_difference=(D,0),logarithm_cost=(0,1),
           half_radius_inverse=(-qexp,0))
alias=dict(regular_mass_rate="regular_envelope",high_mass_rate="high_envelope",
           pauli_rate="pauli_exponent",bin_rate="bin_majorant",modes_rate="countBudget_rate")
def reprice(rates,tree):
    wrapped=tree.startswith("(")
    if wrapped:
        assert tree.endswith(")")
        inner,rate=reprice(rates,tree[1:-1])
        return "("+inner+")",rate
    t=list(parts(tree))
    name=t[0]
    if name=="constRate":return tree,(0,0)
    if name in ("band_count_rate","log_qa"):return tree,(0,1)
    if name=="exactRate":
        v=powlabel(t[3],t[4])
        return "exactRate z regime "+num(v)+" 0",(v,0)
    if name=="by" and t[1]=="convert":
        return t[2],rates[t[2]]
    if name=="Rate.inverseAt":
        v=powlabel(t[2],t[3])
        return f"Rate.inverseAt grows {num(v)} 0 (A := {num(-v)}) (K := 0) (by norm_num) (by norm_num)",(-v,0)
    if name.startswith("Rate."):
        op=name.split(".")[1]
        assert t[3]=="grows",tree
        t[4],v=reprice(rates,t[4])
        if op in ("prodAt","overAt","addAt","invProdAt"):
            t[5],v2=reprice(rates,t[5])
            out=worst(v,v2) if op=="addAt" else plus(v,v2)
        elif op in ("powAt","invPowAt"):
            out=mult(v,int(t[5]))
        elif op=="weaken":
            out=(v[0],v[1]+v[1]%2)
        elif op=="sqrtAt":
            if v[1]%2:
                t[4]=f"(Rate.weaken (b := {num(v[0])}) (j := {v[1]+1}) grows {t[4]} (by norm_num))"
            out=(F(v[0])/2,(v[1]+1)//2)
        else: raise ValueError(op)
        A,K=("b","j") if op=="weaken" else ("A","K")
        t[1]=f"({A} := {num(out[0])})"; t[2]=f"({K} := {out[1]})"
        return " ".join(t),out
    assert len(t)==1,(t[:2],tree)
    return tree,rates[name]
rate_lines={}
proof_lines={}
def collect(initial,ranges):
    vals=initial.copy()
    for start,end in ranges:
        for ln in range(start,end+1):
            line=L[ln]
            if ln==58001:line=line.replace("inv_slope_bound","inv_logStep_bound")
            if line.startswith("theorem "):
                name=line.split()[1]
                if name in alias:vals[name]=vals[alias[name]]
                if ": Bound " in line:rate_lines[ln]=name
            if "exact Rate." in line and "(A := " in line:
                a1,tail=line.split("exact Rate.",1)
                proof,rate=reprice(vals,"Rate."+tail)
                vals[name]=rate
                proof_lines[ln]=a1+"exact "+proof
            elif "from Rate.prodAt" in line:
                a1,tail=line.split("from Rate.",1)
                proof,rate=reprice(vals,"Rate."+tail[:-1])
                vals[name]=rate
                proof_lines[ln]=a1+"from "+proof+")"
    return vals
Lrates=collect(lower,[(44970,45165),(45445,45517)])
Urates=collect(upper,[(57676,57749),(57999,58101),(58166,58247),(58264,58416)])
def overview():
    for title,rates in [("Lower",Lrates),("Upper",Urates)]:
        print(title)
        print(f'{"name":34s}{"power of g":>24s}{str("x"+str(target.denominator)):>21s}{"power of z":>14s}')
        for k,(v,t) in rates.items():
            print(f'{k:34s}{str(v):>24s}{str(v/target):>21s}{t:14d}')
    print("Covered",len(proof_lines),"auto-generated proof terms")
def check():
    for key in ("screen_price_rate","kinetic_budget_rate","regular_kinetic_rate","shell_charge_rate","bulk_error_scaled","matching_rate","ultraviolet_rate","gaussian_exchange_rate","ratio_residual","trace_residual"):
        bar={"screen_price_rate":0,"kinetic_budget_rate":D,"regular_kinetic_rate":D,"shell_charge_rate":vexp+D}.get(key,D)
        if key in ("ratio_residual","trace_residual","bulk_error_scaled","matching_rate","ultraviolet_rate","gaussian_exchange_rate"):
            assert worst(Lrates[key],(bar,1))==(bar,1),(key,Lrates[key])
        else:
            assert Lrates[key][0]>bar,(key,Lrates[key],bar)
    for k in ("d_bound","delta_bound","padding_bound","cell_relative","block_relative","soft_and_cell","slope_bound","shift_bound","trim_bound","fee_bound","U_bound","θ_bound","pauli_exponent","profile_bound","tilted_mean","tail_mass_rate","probe_rate","price_slack","weight_error_rate","price_error_rate"):
        if limit:assert Urates[k][0]>=0,(k,Urates[k])
        else:assert Urates[k][0]>0,(k,Urates[k])
    assert Urates["gap_bound"][0]>H+a and Urates["guard_slope_bound"][0]>H+a+s
    if limit:assert j==i and i==3*x+2*s+a
    else:assert j>i and i>3*x+2*s+a
    assert w<m<x and U0["Q"]>0 and U0["U"]>0
    for k in ("scaled_trial_remainder_rate","continuum_cost_rate","rho_rate","tolerance_bound","slope_bound"):
        if limit: assert Urates[k][0]>=target,(k,Urates[k])
        else: assert worst(Urates[k],(target,0))==(target,0),(k,Urates[k])
if __name__=="__main__":
    overview();check();print("Non-strict endpoint power comparisons passed." if limit else "All strict comparisons and requested rates passed.")
