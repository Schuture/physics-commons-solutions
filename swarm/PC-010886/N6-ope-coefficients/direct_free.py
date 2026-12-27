"""Full polynomial check without the stress tensor for the N1 starting window.

This supplement uses from_free + ngframe + ngopes, so it also works from
x=1/2 all the way to 0.5405. No order above 19. Run on its own in a new
process. All block and external degrees and levels are retained.
"""
from fractions import Fraction as F
from functools import lru_cache
import argparse
import multiprocessing as mp
import time

import radial
if __name__=='__main__':
    radial.angular=radial.slow_angular
    radial.levels=lru_cache(None)(radial.direct_levels)
    radial.block_jets=lru_cache(None)(radial.direct_jets)
    import compact
    compact.packed=radial.mul

from positive import Reject,common_bern,make_legs,state_check
from radial import require,mul
from direct import even,odd
from atlas import FREE,Proof
from targets import low_signs
from paving import inflate,rectangle
from known import low_values

START=tuple(map(F,('.5','.5405','.5','3')))
MIDDLE=tuple(map(F,('.5005','.5405','.5','3')))
END=tuple(map(F,('.517','.520','1.39','1.427')))
LIMITS=tuple(map(F,('1.047','1.07','1.45','1.58')))


def tasks():
    jobs=[]
    p=Proof(jobs,START,FREE)
    p.shrink('from_free.json',MIDDLE)
    p.shrink('ngframe.json',END)
    p.need_scalar()
    p.ope('ngopes.json',LIMITS)
    require(p.box==END and p.bounds==LIMITS,'wrong targets')
    return jobs


def restricted(test,box,depth=0):
    """If independent external intervals are too loose, split a dimension."""
    try:return test(box)
    except Reject:
        if depth>=6:raise
    a,b,c,d=box
    if depth%3==2:
        m=(a+b)/2
        left,right=(a,m,c,d),(m,b,c,d)
    else:
        m=(c+d)/2
        left,right=(a,b,c,m),(a,b,m,d)
    return restricted(test,left,depth+1)+restricted(test,right,depth+1)


def check(job):
    row,mode,limits,gap=job
    a,b,c,d=box=rectangle(row[:4])
    require(F('0.5')<=a<=b<3 and F('0.5')<=c<=d<=3,'external range')
    L,K,Q,H,R,J=row[4]
    require(gap==FREE==3 and all(type(i)==int and i>=0 for i in row[4]),'parameters')
    require(K>=H-1 and H>=4 and J>=max(H,R,4),'even or spin cutoff')
    single=Q==0
    require((single and R==0) or (Q>0 and R>=2 and Q>=R-1 and c>b),'mixed cutoff')
    cols=inflate(L,row[5]) if single else row[5]
    require(len(cols)==4 and all(type(i)==int for v in cols for i in v),'integer vector')
    ev,od=make_legs(L,cols)
    stats=[0]*4
    state_check(L,box,ev,od,(H,R),J,stats,single)
    for ell in range(0,H-1,2):
        start=F(max(3,ell+1))
        # In particular this includes every spin two exchange from 3.
        if start<H:
            def test(z):return even(ev,L,K,ell,common_bern(L,z),start,H,single)
            stats[3]+=restricted(test,box)
    if not single:
        for ell in range(R-1):
            start=F(3 if ell==0 else ell+1)
            if start<R:
                def test(z):return odd(od,L,Q,ell,z,start,R)
                stats[3]+=restricted(test,box)
    if mode=='exclude' and single:
        ext=common_bern(L,box)
        I=mul(ext[0],[[v[0]] for v in ev[0]])
        require(min(t[0] for t in I)>0,'identity')
        stats[3]+=even(ev,L,K,0,ext,c,d,True)
    else:
        # Here T nonnegativity in low_values is redundant, as spin two
        # has already been checked with the entire coupling matrix.
        I,E=low_values(L,box,ev,od,K,Q,single,stats)
        low_signs(mode,limits,I,E)
    return stats


def one(task):
    name,job=task
    t=time.monotonic()
    try:ans=check(job)
    except Exception as exc:return name,None,repr(exc)
    return name,ans,round(time.monotonic()-t,2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=4)
    w=parser.parse_args().workers
    require(1<=w<=8,'workers')
    start=time.monotonic()
    jobs=tasks()
    ordered=sorted(jobs,key=lambda k:(k[1][0][4][2],k[1][0][4][0]),reverse=True)
    failures=[]
    seen=set()
    with mp.get_context('fork').Pool(w) as pool:
        for name,result,t in pool.imap_unordered(one,ordered):
            require(name not in seen,'duplicate identifier')
            seen.add(name)
            if result is None:
                failures.append((name,t))
                print('FAIL',*name,t,flush=True)
            else:print('PASS',*name,result,'seconds',t,flush=True)
    require(not failures and len(seen)==len(jobs),('incomplete proof',failures))
    print('PASS full polynomials from spin-two dimension 3, rows',len(jobs),'seconds',round(time.monotonic()-start,2))
    print('  [0.517,0.52] x [1.39,1.427]')
    print('  1.047 < lambda_sse < 1.07    1.45 < lambda_eee < 1.58')
if __name__=='__main__':main()
