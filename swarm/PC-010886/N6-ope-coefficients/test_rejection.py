"""Exact explanation of a numerical false positive. No search is required."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,prod
from radial import block_jets, require
from paving import rectangle,within
from positive import make_legs, lows, highs, UNIT
from known import stress_identity
import json

def check(filename,point,lower,upper):
    f=Path(__file__).resolve().parent/'diagnostics'/filename
    box,mode,limits,row=json.loads(f.read_text())
    L,ke,ko,He,Ho,J=row[4]
    x,y=map(F,point)
    require(row[:4]==box and within((x,x,y,y),rectangle(box)),'diagnostic box')
    ev,od=make_legs(L,row[-1])
    I,(A,B)=stress_identity(L,ev,ke,False)
    S,fac,_=block_jets(L,2,ke,False)
    # The normalization is as in the search, with max absolute component one.
    scale=2**L*factorial(L)*S*prod(6+j for j in fac)*max(abs(q) for r in row[-1] for q in r)
    def at(M):
        return sum(v*x**i*y**j for i,r in enumerate(M) for j,v in enumerate(r) if v)
    a,b=at(A),at(B)
    lo=lows(a,b)/(UNIT*scale)
    hi=highs(a,b)/(UNIT*scale)
    require(F(lower)<lo<=hi<F(upper),'negative Ward value')
    print('PASS rejected L='+str(L),'candidate at',*point)
    print('Normalized finite stress polynomial is strictly between',lower,'and',upper)


if __name__=='__main__':
    check('rejected25.json',('.518148806','1.41262528'),'-1e-12','-9e-13')
    check('rejected35.json',('.51817','1.41289'),'-3e-18','-9e-19')
