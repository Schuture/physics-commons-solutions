"""Independent numerical diagnostics for the weaker scalar assumptions.

The exact proof is relaxed.py. Here a two-variable Casimir recursion tests
the extra scalar and spin sectors in the mixed witnesses, including points
very close to the scalar unitarity bound.
"""
from fractions import Fraction as F
from decimal import Decimal as D
from pathlib import Path
from unittest.mock import patch
import contextlib,io,json
import audit_pde
import sample
import relaxed as ex
from radial import require
from paving import rectangle


def cases():
    jobs=[]
    def collect(items,*args):
        jobs.extend(items)
    with patch.object(ex,'replay',collect),patch.object(ex,'supplement',lambda *a:None),contextlib.redirect_stdout(io.StringIO()):
        ex.run(1,'quick')
        ex.run(1,'both')
    for label,(row,mode,bounds,threshold) in jobs:
        if not row[4][2]:continue
        require(type(label[-1])==bool,'branch marker')
        yield label,row,mode,bounds,threshold


def audit(item):
    label,row,mode,bounds,threshold=item
    ward=label[-1]
    a,b,c,d=box=rectangle(row[:4])
    params,coeff=row[4:]
    L,ke,ko,*_=params
    scale=max(abs(v) for column in coeff for v in column)
    cols=[[D(v)/scale for v in column] for column in coeff]
    points=[(a,c),(b,d),((a+b)/2,(c+d)/2)]
    sample.block=audit_pde.block
    f=io.StringIO()
    with contextlib.redirect_stdout(f):
        sample.check_sign(mode,params,box,bounds,coeff,points,threshold)
    low=[]
    edge=F(1,2)+F(1,10**15)
    for i,(x,y) in enumerate(points):
        x,y=sample.dec(x),sample.dec(y)
        def calc(q,ell=0,odd=False):
            return audit_pde.block(L,cols,x,y,q,ell,ko if odd else ke,odd)
        for q in (edge,F('1.37'),F('2.431')):
            low.append(calc(q,0,True)[3])
            if ward or q>=F('1.37'):
                low.append(calc(q)[2])
        for q in (F(5) if ward else F(3),F('5.375')):
            low.append(calc(q,2)[2])
        if not ward:low.append(sample.mineig(*calc(F(3),2)[:3]))
    require(min(low)>0,('extra signs',label))
    print(' '.join(map(str,label)),f.getvalue().strip(),'extra',len(low),format(min(low),'.5E'),flush=True)
    return len(low)


if __name__=='__main__':
    print('Fourier Casimir numerical study of additional mixed rows, 3 points per row')
    data=list(cases())
    n=sum(map(audit,data))
    print('PASS',len(data),'mixed rows and',n,'extra block checks')
