"""Independent checks of the normalizations in margins.py at rational points."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json
from margins import margin,q
from audit_exact import low,add,dot,scale,jet,times
from sample import block,dec
from decimal import Decimal as D

def main():
    p=json.loads(Path(__file__).with_name('level2.json').read_text())
    L=q.L
    number=measure=0
    for name in ('slo','sup','elo','eup'):
        cols=p[name]
        row=[*p['box'],[L,2,2,0,0,4],cols]
        v,t=margin(cols,name)
        m=max(abs(x) for c in cols for x in c)
        A,B,C,z=cols
        for x,y in list(product(q.BOX[:2],q.BOX[2:]))+[(F('.51815'),F('1.412625'))]:
            I,X,Y,Z,W=low(row,x,y)
            H=(x+y)/2
            ward=add(*(scale(w,dot(f,jet(L,h,F(3),2,0,F(0)))) for f,h,w in (
                (A,x,x*x),(B,y,y*y),(C,H,x*y))))
            q.need(ward[0]>=m*t>0,'stress')
            if name=='slo':pairs=[(r,F(0)) for r in (F(0),F('.963'))]
            elif name=='sup':pairs=[(F('1.197'),F(0)),(F(2),F(0))]
            else:
                points=[F('.395'),F(0),F(-5)] if name=='elo' else [F('2.82'),F(5)]
                pairs=list(product((F('.963'),F(1),F('1.197')),points))
            for r,s in pairs:
                W=add(I,scale(r*r,X),times((r*s,r*s),Y),scale(s*s,Z))
                q.need(W[0]>=m*v>0,'scalar sum')
            number+=1+len(pairs)
            p1,p2,p3,_=block(L,[[dec(F(a,m)) for a in c] for c in cols],dec(x),dec(y),3,2,0)
            numerical=p1*dec(x)**2+p2*dec(x*y)+p3*dec(y)**2
            # A corner can attain the minimum to more than 70 digits. Use
            # exact intervals for the sign, and compare decimals only at
            # their working precision against the rounded reported bound.
            rounded=D(t*10**20//1)/D(10**20)
            q.need(numerical>=rounded and abs(numerical-dec(ward[0]/m))<D('1e-55'),'numerical Ward check')
            measure+=1
    print('PASS',number,'interval point checks and',measure,'numerical stress comparisons')
if __name__=='__main__':main()
