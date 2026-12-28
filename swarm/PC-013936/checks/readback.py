#!/usr/bin/env python3
"""Check rounding of quoted claims using the printed outward enclosures.

No dependencies outside Python's standard library.  This does not rerun
the integral proofs. Run 'bash checks/reproduce.sh' for that step.
"""
from fractions import Fraction as F
from pathlib import Path
import re
import sys

source=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent

def check(test,message):
    if not test:
        raise ValueError(message)

def lines(name,prefix):
    return [s for s in (source/name).read_text().splitlines() if s.startswith(prefix)]

def interval(s):
    point,r=re.search(r"\[([^ ]+) \+/- ([^\]]+)\]$",s).groups()
    x,y=F(point),F(r)
    check(y>0,'expected a nonzero enclosure radius')
    return x-y,x+y

def inside(I,m,r):
    return F(m)-F(r)<=I[0]<=I[1]<=F(m)+F(r)

def shifted(I,J,a):
    # I - a * J
    return I[0]-a*J[1], I[1]-a*J[0]

cases={
    "1/4":("-.000164466","2e-10"),
    "1/2":("-.007068334","1e-9"),
    "1":("-.06700679","7e-9"),
    "2":("-.19114099","5e-9"),
    "3":("-.222354903","1e-9"),
    "4":("-.208526697","7e-10"),
    "5":("-.182390564","7e-10"),
    "10":("-.082527402","3e-10"),
}
coeff={s.split()[1]:interval(s) for s in lines("certified.txt","RESULT")}
check(coeff.keys()==cases.keys(),"coefficient cases")
for g,I in coeff.items():
    check(inside(I,*cases[g]),"difference at "+g)
check(-coeff["3"][1]>-30*coeff["1/2"][0],"30x comparison")
print("eight sixth-cumulant differences and coupling comparison OK")
ab={int(s.split()[1]):interval(s) for s in lines("absolute.txt","ABSOLUTE")}
for j,x in enumerate(["-1.76252367","-3.96679352","-7.0422495","-11.596822"],2):
    check(inside(ab[j],x,"4e-6"),f"order {j}")
A=ab[6]
D=coeff["3"]
B=shifted(A,D,1)
J=shifted(A,D,F(6,5))
for I,x in zip([A,B,J],["-18.46269","-18.24034","-18.19587"]):
    check(inside(I,x,"8e-5"),"absolute sixth")
check(A[1]<B[0]<B[1]<J[0],"order six separation")
check(D[1]/B[0]>F("0.0121") and D[0]/B[1]<F("0.0123"),"relative gap")
# Use 3.14 < pi < 22/7 for this scale comparison.
check(46**2*(-D[0])*F(22,7)<1488<47**2*(-D[1])*F(314,100),"length correction")
print("absolute orders 2-6, relative gap and leading length correction OK")
fc=lines("finite.txt","c/d")
check([(r.split()[1],r.split()[3]) for r in fc]==[("3","2"),("3","3"),("4","3"),("6","3")],"field cases")
ff=[interval(s) for s in lines("finite.txt","RESULT")]
lo=[interval(s) for s in lines("finite.txt","LOWER BOUND")]
check(len(ff)==len(lo)==4 and all(u[0]>0 for u in lo),"finite field bounds")
check(inside(ff[1],"-2.5813524","9e-8") and lo[1][0]>F("0.0006285"),"log 3 bounds")
print("four finite-field cases and log 3 bounds OK")
z=[interval(s) for s in lines("variance.txt","kappa/c")]
base=[interval(s) for s in lines("variance.txt","VARIANCE BFT")]
pair=[interval(s) for s in lines("variance.txt","VARIANCE paired")]
bare=[interval(s) for s in lines("variance.txt","VARIANCE fixed")]
P=[interval(s) for s in lines("variance.txt","GAP paired")]
Q=[interval(s) for s in lines("variance.txt","GAP BFT")]
check(all(len(s)==2 for s in [z,base,pair,bare,P,Q]),"junction cases")
for i in range(2):
    check(P[i][0]>Q[i][1]>0,"gap order")
    check(base[i][1]<pair[i][0] and bare[i][1]<base[i][0],"variance order")
    for I in [P[i],Q[i]]:
        check(I[1]-I[0]<F("4e-11"),"gap width")
for I,m in zip([base[0],pair[0],bare[0]],["0.5471062","0.5471113","0.5471011"]):
    check(inside(I,m,"6e-7"),"junction table")
check(z[1][0]>F(1,4),"vacuum zero bound")
print("junction variance enclosures and vacuum zero OK")
