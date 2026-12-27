"""Supplementary proof of the first three stages with full polynomial arithmetic.

Run as a separate process. The script shares basic algebra and signs with verify.py.
It does not use the short recurrence, reduced tables, approximate local control
transforms, packed multiplication, sharing between orders or adaptive level cuts.
"""
from fractions import Fraction as F
from functools import lru_cache
import argparse
import multiprocessing as mp
import time

import radial
if __name__=='__main__':
    # Select the original formulas *before* importing their users. The cache
    # contains only exact values computed in this run.
    radial.angular=radial.slow_angular
    radial.levels=lru_cache(None)(radial.direct_levels)
    radial.block_jets=lru_cache(None)(radial.direct_jets)
    import compact
    compact.packed=radial.mul

from radial import require,block_jets,mul
from positive import (common_bern,bern,check_curve,make_legs,state_check,
                      merge,screen,screen_one,contract,externalize)
from known import low_values
from targets import low_signs
from paving import rectangle,inflate,read,WIDE,R1,R2
from atlas import GAP,Proof
from coarse import RECT

BASE=rectangle(['1.05','1.064','1.4','1.58'])
R3=rectangle(['.5174','.518225','1.3987','1.415'])
O3=rectangle(['1.0514','1.057','1.49','1.545'])


def tasks():
    jobs=[]
    p=Proof(jobs,(F(1,2),*WIDE[1:]),GAP)
    p.shrink('from_free.json',WIDE)
    p.shrink('outer.json',RECT)
    p.need_scalar()
    p.shrink('frame1.json',R1)
    p.shrink('strips.json',R2)
    rows=read('base_e.json')
    for j,(k,v) in enumerate(read('base_s.json')):
        require(j<2 and F(k)==BASE[j],'limits')
        rows[('slo','sup')[j]]=v
    p.ope('base',BASE,rows)
    p.shrink('reduce3.json',R3,True)
    p.ope('r3opes.json',O3)
    return jobs


def curve(P,a,b,test,label):
    B,_=bern(len(P)-1,a,b)
    return check_curve(mul(B,P),test,label)


def even(ev,L,K,ell,X,a,b,single):
    S,f,R=block_jets(L,ell,K,False)
    require(S>0 and all(2*a+c>0 or (ell==0 and a==F(1,2) and 2*a+c==0)
                        for c in f),'denominator')
    A=contract(R,ev[:1] if single else ev)
    P=merge(externalize(A,X))
    return curve(P,a,b,screen_one if single else screen,('even',ell))


def odd(od,L,K,ell,box,a,b):
    x0,x1,y0,y1=box
    require(y0>x1,'unequal dimensions')
    S,f,R=block_jets(L,ell,K,True)
    U,g,Q=block_jets(L,ell,K,True,True)
    require(S==U and S>0 and f==g,'alternating series')
    require(all(2*a+c>0 or (ell and a==ell+1 and 2*a+c==0) for c in f),
            'denominator')
    H,_=bern(L,(x0+y0)/2,(x1+y1)/2)
    Z,_=bern(K,(y0-x1)**2,(y1-x0)**2)
    n=1+L+len(f)
    out=[]
    for ordinary,alternating in zip(R,Q):
        # Sum even and odd angular states separately, both scaled by two.
        E=mul(od[0],[[v+w for v,w in zip(p,q)] for p,q in zip(ordinary,alternating)])
        O=mul(od[1],[[v-w for v,w in zip(p,q)] for p,q in zip(ordinary,alternating)])
        M=mul(H,[[v+w for v,w in zip(p,q)] for p,q in zip(E,O)])
        rows=[]
        for row in M:
            require(len(row)==(K+1)*n,'mixed jet size')
            rows.extend(mul(Z,[row[k*n:(k+1)*n] for k in range(K+1)]))
        out.append(rows)
    return curve(merge([out]),a,b,screen_one,('odd',ell))


def evaluate(job):
    row,mode,limits,gap=job
    box=rectangle(row[:4])
    x0,x1,y0,y1=box
    require(F(1,2)<=x0<=x1<3 and F(1,2)<=y0<=y1<=3,'external domain')
    L,K,Q,H,R,J=row[4]
    require(gap==GAP and all(type(i)==int and i>=0 for i in row[4]),'parameters')
    require(K>=H-1 and H>=4 and J>=max(H,R,4),'energy cutoff')
    single=Q==0
    require((single and R==0) or (Q>0 and R>0 and Q>=R-1),'odd cutoff')
    cols=inflate(L,row[5]) if single else row[5]
    require(len(cols)==4 and all(type(i)==int for v in cols for i in v),'integer vector')
    ev,od=make_legs(L,cols)
    stats=[0,0,0,0]
    state_check(L,box,ev,od,(H,R),J,stats,single)
    X=common_bern(L,box)
    for ell in range(0,H-1,2):
        a=F(3) if ell==0 else GAP if ell==2 else F(ell+1)
        if a<H:stats[3]+=even(ev,L,K,ell,X,a,H,single)
    if not single:
        for ell in range(R-1):
            a=F(3 if ell==0 else ell+1)
            if a<R:stats[3]+=odd(od,L,Q,ell,box,a,R)
    if mode=='exclude' and single:
        I=mul(X[0],[[v[0]] for v in ev[0]])
        require(min(t[0] for t in I)>0,'identity')
        stats[3]+=even(ev,L,K,0,X,y0,y1,True)
        stats[3]+=even(ev,L,K,2,X,3,3,True)
    else:
        I,E=low_values(L,box,ev,od,K,Q,single,stats)
        low_signs(mode,limits,I,E)
    return stats


def run(task):
    label,job=task
    start=time.monotonic()
    try:stats=evaluate(job)
    except Exception as e:raise ArithmeticError(label) from e
    return label,stats,round(time.monotonic()-start,2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8)
    n=parser.parse_args().workers
    require(1<=n<=8,'worker count')
    start=time.monotonic()
    jobs=tasks()
    # Spread the longer mixed rows out over the workers.
    order=sorted(jobs,key=lambda v:(v[1][0][4][2],v[1][0][4][0]),reverse=True)
    with mp.get_context('fork').Pool(n) as p:
        rows=list(p.imap_unordered(run,order))
    info={k:(v,t) for k,v,t in rows}
    for label,_ in jobs:
        v,t=info[label]
        print('PASS',*label,v,'seconds',t,flush=True)
    print('PASS full external polynomials, rows',len(jobs),'seconds',round(time.monotonic()-start,2))
    print('  [0.5174,0.518225] x [1.3987,1.415]')
    print('  1.0514 < lambda_sse < 1.057     1.49 < lambda_eee < 1.545')


if __name__=='__main__':main()
