"""Rejected order-47 vector. Direct PDE samples and exact finite-sum signs."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,prod,isqrt
import json
from radial import block_jets,require
from positive import make_legs,UNIT,lows,highs
from audit_pde import block
from sample import dec

cases=[(16,F(27,4),'-6.04e-13','-6.03e-13'),
       (20,F(1),'-1.062e-8','-1.061e-8'),
       (24,F(0),'-2.681e-6','-2.680e-6')]


def enclose(L,K,ell,legs,x,y,ratio,scale):
    D=ell+1
    s,fac,jets=block_jets(L,ell,K,False)
    # Evaluate first at D, then at x, h, y. Only sqrt(2) needs bracketing.
    den=scale*factorial(L)*s*prod(2*D+c for c in fac)
    require(den>0,'scale')
    def value(M):
        V=[sum(z*D**i for i,z in enumerate(p)) for p in M]
        return sum(f*sum(t**j*sum(r*v for r,v in zip(p,V))
                    for j,p in enumerate(G))
                   for G,t,f in zip(legs,[x,(x+y)/2,y],[1,ratio,ratio**2]))
    a,b=map(value,jets)
    coarse=(lows(a,b)/(UNIT*den),highs(a,b)/(UNIT*den))
    u=1<<640
    v=isqrt(2*u*u)
    l=(a*u+b*v+min(b,0))/(u*den)
    h=(a*u+b*v+max(b,0))/(u*den)
    require(coarse[0]<=l<=h<=coarse[1],'nesting')
    print('widths with 320 and 640 bits',float(coarse[1]-coarse[0]),float(h-l),flush=True)
    return l,h


def main():
    file=Path(__file__).resolve().parent/'diagnostics'/'rejected47.json'
    b,mode,o,row=json.loads(file.read_text())
    L,K=row[4][:2]
    require(b==row[:4] and (L,K)==(47,52) and mode=='box','candidate')
    x,y=F(b[0]),F(b[2])
    require((x,y)==(F('.518144'),F('1.41257')),'corner')
    scale=max(abs(t) for r in row[-1] for t in r)
    cols=[[dec(F(v,scale)) for v in u] for u in row[-1]]
    ev,_=make_legs(L,row[-1])
    for ell,w,lo,hi in cases:
        a,c,d,_=block(L,cols,dec(x),dec(y),ell+1,ell,K)
        u=a+c*dec(w)+d*dec(w)**2
        print('PDE sample, ell',ell,'direction (1,',str(w),')',u,flush=True)
        l,r=enclose(L,K,ell,ev,x,y,w,scale)
        require(F(lo)<l<=r<F(hi)<0,'rejection missed')
        require(max(abs(l-F(u)),abs(r-F(u)))<F('1e-30'),'diagnostic agreement')
        print('PASS negative finite sum in',lo,hi,flush=True)

if __name__=='__main__':main()
