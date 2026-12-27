#!/usr/bin/env python3
"""Strengthen the unweighted sufficient condition using the same 139 rows.

Use after enclose.py. This checks only the new sign tests. It recomputes
all scalar tables and never reads a prior output, search file or cache.
"""
import argparse
from collections import defaultdict
from multiprocessing import get_context
from time import perf_counter
import enclose
from primaries import compact
from flint import ctx,fmpq as Q,arb_mat as Mat
from certify import Proof, Model
from tiles import Box
from radial import require
import verify as v

FE=Q(1,800)
FO=Q(1,100)
C=1205
model=None


def one(task):
    tag,r=task
    m=model
    require((m.L,m.K)==(r['L'],r['K']))
    box=Box(*(Q(t,v.D) for t in r['box']),r['t'])
    p=Proof(m,box,r['alpha'],factored=False)
    I=sum(p.even(m.unit),Mat(1,box.length))
    n=m.den.degree()+m.L
    require(m.den[0]==0 and m.den[1]>0 and min(m.den.coeffs())>=0)
    shift=(Mat(n+1,1,[m.den[i] for i in range(n+1)])*I)*C
    E=p.even(m.epsilon)
    require(len(E)==1+2*p.mixed)
    p.pos.check([compact(n,FE)*(x if j==1 else x+shift) for j,x in enumerate(E)],
                'unweighted even above floor')
    if p.mixed:
        O=p.odd(m.sigma,0)
        p.pos.check([compact(n,FO)*(O+shift)],'unweighted odd above floor')
    require(p.pos.groups==1+int(p.mixed))
    return tag,p.pos.groups,p.pos.splits,p.pos.full


def run(workers):
    global model
    t=perf_counter()
    ctx.threads=1
    ctx.prec=192
    # C sqrt(4R) < 1000, where 4R=12-8 sqrt(2).
    u=Q(1000,C)**2
    require(0<u<1 and (12-u)**2<128<12**2)
    print('Even floor',Q(1,2)+FE,'odd floor',Q(1,2)+FO,'multiplier',C,flush=True)
    rows=enclose.read()
    groups=defaultdict(list)
    for k,r in rows:groups[r['L'],r['K']].append((k,r))
    seen=set()
    count=0
    for (L,K),g in sorted(groups.items()):
        model=Model(L,K,[0])
        with get_context('fork').Pool(workers) as pool:
            for tag,tests,splits,ref in pool.imap_unordered(one,g):
                require(tag not in seen)
                seen.add(tag)
                print('PASS',tag,'tests',tests,'splits',splits,'refinements',ref,flush=True)
                count+=tests
    require(seen=={k for k,_ in rows} and len(rows)==len(seen)==139 and count==258)
    print('FLOOR BOUNDS VERIFIED',len(rows),'rows',count,'groups in',round(perf_counter()-t,3),'s')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,choices=range(1,9),default=4)
    run(parser.parse_args().workers)
