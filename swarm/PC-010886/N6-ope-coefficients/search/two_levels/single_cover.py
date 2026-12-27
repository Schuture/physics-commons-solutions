"""Use only one-correlator exclusions. Bound the rectangular hull of what is left."""
from pathlib import Path
from fractions import Fraction as F
import sys,contextlib,io
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from verify import original, no_gap, show
from paving import rectangle,cover
def exclusions(stress=True):
    with contextlib.redirect_stdout(io.StringIO()):
        jobs=[]
        if stress:original(jobs)
        no_gap(jobs)
    return [(key,rectangle(row[:4])) for key,(row,m,_,gap) in jobs if m=='exclude' and not row[4][2]]
def holes(rows,domain):
    x0,x1,y0,y1=domain
    X=sorted({x0,x1}|{c for k,box in rows for c in box[:2] if x0<=c<=x1})
    for a,b in zip(X,X[1:]):
        q=y0
        for y,z in sorted((y,z) for _,(l,r,y,z) in rows if l<=a and b<=r):
            if q<y and q<y1:yield a,b,q,min(y,y1)
            q=max(q,z)
        if q<y1:yield a,b,q,y1
def analyze(stress):
    rows=exclusions(stress)
    domain=tuple(map(F,('.5005','1.1' if stress else '.58','.5','3')))
    hw=list(holes(rows,domain))
    box=tuple((max if i%2 else min)(z[i] for z in hw) for i in range(4))
    n=cover(domain,[r for k,r in rows]+[box])
    print('with gap' if stress else 'unitarity','rows',len(rows),'strips',n,'box',*map(show,box))
    for a in hw:print('open tile',*map(show,a))
if __name__=='__main__':
    analyze(True)
    analyze(False)
