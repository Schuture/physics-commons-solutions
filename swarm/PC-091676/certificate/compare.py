"""Exact comparison of two independent enclosures. Verify both sets of
inputs first. No PDE or statistical inference enters these inequalities."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json,re

HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'results'
R=F(4,10**10)       # four terms with 1e-10 maximum error apiece
P=10**12

def check(ok):
    if not ok:raise ValueError("inconclusive comparison")
def low(x,d=P):
    return x.numerator*d//x.denominator
def high(x,d=P):
    return -low(-x,d)
def edges(pair):
    return [low(pair[0]),high(pair[1])]
def continuum():
    text=(HERE/'precise_bounds.txt').read_text()
    check(text.startswith('Grid 256, endpoints in units of 1/4398046511104\n'))
    check(text.endswith('PASS\n'))
    def read(name):
        m=re.findall('^'+name+r' (\d+) (\d+)$',text,re.MULTILINE)
        check(len(m)==1)
        a,b=(F(int(t),2**42) for t in m[0])
        check(0<a<b)
        return a,b
    return dict(C=read('contrast'),S=read('population contrast'))
def statistic(row,k):
    y=row['charges']
    def arm(i):
        x=y[i][1]
        return F(x[0][3 if k=='C' else 2])-F(x[1][3 if k=='C' else 0])
    return arm(0)-arm(1)
def compare(numbers,ab):
    n=len(numbers)
    m=sum(numbers)/n
    t2=sum((x-m)**2 for x in numbers)/(n*(n-1))
    root=isqrt(low(t2,P**2))
    # Orthogonal projection to remove the mean has operator norm one.
    # The norm of the vector of errors is <= sqrt(n) R.
    dr=R/isqrt(n-1)
    se=(F(root,P)-dr,F(root+1,P)+dr)
    check(se[0]>0)
    error=m-R-ab[1],m+R-ab[0]
    hi=max(abs(x) for x in error)
    lo=max(F(0),error[0],-error[1])
    return dict(mean=edges((m-R,m+R)),standard_error=edges(se),
                mean_minus_target=edges(error),
                distance_in_standard_errors=edges((lo/se[1],hi/se[0])),
                lower_distance_from_free_in_standard_errors=low((m-R)/se[1],1))
def run():
    target=continuum()
    stats={}
    for n in (128,512,2048,4096):
        rows=json.loads((OUT/f'certified_{n}.json').read_text())
        check(sorted(r['i'] for r in rows)==list(range(256)))
        check(all(r['n']==n for r in rows))
        stats[n]={k:compare([statistic(row,k) for row in rows],target[k])
                  for k in target}
    result=dict(endpoint_denominator=P,
                continuum={k:edges(v) for k,v in target.items()},
                finite=stats)
    print(json.dumps(result,indent=1))
if __name__=='__main__':run()

