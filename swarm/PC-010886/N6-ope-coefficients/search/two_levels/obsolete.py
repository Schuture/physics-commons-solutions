"""Numerical checks of the extra signs on the old witnesses."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from paving import read,rectangle
from audit_pde import block
from sample import dec
from decimal import Decimal as D
from fractions import Fraction as F

def check(r):
    x,_,y,_=rectangle(r[:4]);x,y=map(dec,(x,y))
    L,ke,ko,*_=r[4]
    scale=max(abs(x) for v in r[5] for x in v)
    cols=[[D(v)/scale for v in t] for t in r[5]]
    for j,odd,Q in [(0,True,['.501','.752','1','2','2.25','2.5','2.75','2.9','3']),
                    (0,False,['.501','1','1.37','1.75','2','2.5','2.75','3']),
                    (2,False,['3','4','5','5.5'])]:
        for q in Q:
            h=block(L,cols,x,y,F(q),j,ko if odd else ke,odd)[3 if odd else 2]
            print('odd' if odd else 'epsilon',j,q,format(h,'.6E'),flush=True)
if __name__=='__main__':
    for mode,r in read('base_e.json').items():
        print(mode)
        check(r)
