#!/usr/bin/env python3
"""Certified enclosure with a bound on primary couplings alone.

Only odd scalars in the small open interval between 1/2 and the
minimum of s and 0.501 can carry any additional weight. There are
no such scalars if sigma is the lightest odd primary.
"""
import argparse
from collections import defaultdict,Counter
from functools import lru_cache
from math import comb
import json
import multiprocessing as mp
from pathlib import Path
import sys
import time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from flint import ctx, fmpq as Q, arb_mat as Mat
from certify import Proof,Model
from radial import require
from tiles import Box
import verify as v
import quick

OUTER=(500000000,540000000,500000000,3000000000)
DELTA=Q(1,1000)
PRICE=Q(1,200)
M=None


@lru_cache(None)
def compact(n,lo,hi=Q(5,2)):
    """Return the matrix of (1+t)^n f((lo+hi*t)/(1+t))."""
    require(0<=lo<hi<=Q(5,2))
    # Shift by lo, then use (hi-lo)t/(1+t) as the residual argument.
    a=Mat([[Q(comb(j,i))*lo**(j-i) if i<=j else 0 for j in range(n+1)] for i in range(n+1)])
    b=Mat([[Q(comb(n-j,i-j))*(hi-lo)**j if j<=i else 0 for j in range(n+1)] for i in range(n+1)])
    return b*a


def self_test():
    require(0<Q(25,36)<1 and (12-Q(25,36))**2<128<12**2)
    require(Q(5,6)*1200==1000)
    n=9
    for z,high in [(Q(0),Q(5,2)),(DELTA,Q(5,2)),(Q(0),DELTA)]:
        m=compact(n,z,high)
        for t in [Q(0),Q(1,4),Q(1),Q(12),Q(50)]:
            h=(z+high*t)/(1+t)
            for j in range(n+1):
                x=sum(t**i*m[i,j] for i in range(n+1))
                require(x.contains((1+t)**n*h**j))
    # Check the bound multiplying the pole contribution at rational samples.
    g=Q(1,2)+DELTA
    for k in range(50):
        q0=Q(k,50)
        b=PRICE*max(Q(0),2*q0-g)**2/(6*g)
        for i in range(1,11):
            z=DELTA*Q(i,10)
            a=Q(1,2)+z
            for q in (q0,q0+Q(1,20)):
                require(b<=PRICE*(a-2*q)**2/(6*a))
    print('Exponential factor, 150 compactifications and 1000 pole tests passed',flush=True)


def guards(p):
    """Regular part and residue, or the entire polynomial on z>=DELTA."""
    r=p.mod
    box=p.box
    I=p.identity
    require(not p.factored and I.nrows()==1 and I.ncols()==box.length)
    d=r.den
    require(not d[0] and d[1]>0 and all(c>=0 for c in d.coeffs()))
    n=d.degree()+r.L
    H=(Mat(n+1,1,[d[i] for i in range(n+1)])*I)*1200
    # N+1200 D I = N(0) + z(A+1200 d I). No change to off-diagonals.
    def guard(name,Y):
        require(len(Y) in [1,3] and all(v.nrows()==n+1 for v in Y))
        V=[(v if j==1 else v+H).tolist() for j,v in enumerate(Y)]
        p.pos.check([compact(n-1,Q(0))*Mat(a[1:]) for a in V],name+' regular')
    even=p.even(r.epsilon)
    require(len(even)==(3 if p.mixed else 1))
    guard('even',even)
    p.pos.check([Mat([a.tolist()[0]]) for a in even],'even constant')
    if not p.mixed:return 0
    odd=p.odd(r.sigma,0)
    require(odd.nrows()==n+1 and odd.ncols()==box.length)
    # On these tiles Delta=1/2 cannot couple since e-s>1/2.
    # For the small interval the extra weight is at most max(1,B_20/200),
    # B_20=(Delta-2q)^2/[6 Delta (Delta-1/2)]. No price is needed on
    # any other tile or for Delta>=0.501.
    if box.sc-box.sw>=Q(1,2)+DELTA and box.ec-box.ew-box.sc-box.sw>Q(1,2):
        p.pos.check([compact(n,DELTA)*(odd+H)],'odd compact')
        g=Q(1,2)+DELTA
        qmin=(box.ec-box.ew-box.sc-box.sw)**2
        # For Delta<=g and q>=qmin, cost <= (Delta-1/2)*B_20/200.
        cost=PRICE*max(Q(0),2*qmin-g)**2/(6*g)
        # d(z)=D(z)/z. The unshifted odd numerator already contains D.
        low=(Mat(n+1,1,[d[j+1] for j in range(n+1)])*I)*(1200*cost)
        p.pos.check([compact(n,Q(0),DELTA)*(odd+low)],'odd low interval')
        return 1
    guard('odd',[odd])
    p.pos.check([p.odd(r.residue(),0)],'odd residue')
    return 2


def read():
    keep=json.loads((HERE/'primary-reuse.json').read_text())
    require(len(keep)==len(set(keep)))
    old=dict(quick.data()[0])
    out=[(k,old[k]) for k in keep]
    out.extend(('primary#'+str(i),json.loads(line))
               for i,line in enumerate((HERE/'primary.jsonl').read_text().splitlines(),1))
    for k,r in out:
        v.validate(r)
        require('ope' not in r and 'ends' not in r and r['L']<=27 and 23<=r['K']<=44,k)
    return out


def one(task):
    tag,r=task
    require((M.L,M.K)==(r['L'],r['K']))
    b=Box(*(Q(x,v.D) for x in r['box']),r['t'])
    wedge=list(map(Q,r['wedge'])) if 'wedge' in r else None
    p=Proof(M,b,r['alpha'],wedge,factored=False)
    try:
        p.check()
        require(p.pos.groups==v.expected_groups(r))
        code=guards(p)
        require(p.pos.groups==v.expected_groups(r)+2+2*bool(code))
        return tag,p.pos.groups,p.pos.splits,p.pos.full,code
    except Exception as exc:
        raise ValueError(tag,r['box'],str(exc)) from exc


def run(workers):
    global M
    t0=time.perf_counter()
    ctx.threads=1
    ctx.prec=180
    self_test()
    tasks=read()
    rows=[r for tag,r in tasks]
    plain=[r for r in rows if 'wedge' not in r]
    v.reference(quick.PLAIN,quick.RATIO,False)
    v.reference(quick.INNER,quick.RATIO,False)
    print('Input',OUTER,'scale',v.D,'odd threshold',Q(1,2)+DELTA,'price',PRICE)
    print('Without scan',quick.PLAIN,'cells',v.frame_coverage(plain,OUTER,quick.PLAIN))
    print('With scan',quick.INNER,'cells',v.frame_coverage(rows,OUTER,quick.INNER))
    print('Ratio',quick.RATIO,'cells',v.cover(rows,quick.INNER,lambda g:v.covers_angle(g,quick.RATIO)),flush=True)
    groups=defaultdict(list)
    for tag,r in tasks:groups[r['L'],r['K']].append((tag,r))
    total=0
    count=Counter()
    for (L,K),group in sorted(groups.items()):
        print('Checking L',L,'K',K,'rows',len(group),flush=True)
        M=Model(L,K)
        require(set(M.odd)==set(range(K-1)) and set(M.even)==set(range(0,K-1,2)))
        if workers==1:result=list(map(one,group))
        else:
            with mp.get_context('fork').Pool(min(workers,len(group))) as pool:
                result=pool.map(one,group,chunksize=1)
        require(len(result)==len(group))
        for (name,r),(tag,g,s,h,c) in zip(group,result):
            require(tag==name and g==v.expected_groups(r)+2+2*bool(c))
            require(c in (0,1,2) and (c==0)==(len(r['alpha'])==M.n))
            count[c]+=1
            print('PASS',tag,'groups',g,'splits',s,'refinements',h,'odd checks',c,flush=True)
            total+=g
        M=None
    require(sum(count.values())==len(tasks))
    print('Pure',count[0],'mixed with two intervals',count[1],'mixed with separate residue',count[2])
    print('PRIMARY WEIGHT VERIFIED',len(tasks),'rows',total,'groups, weight at most 1/1000 in',
          v.perf_counter_ms(t0),'ms',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=6)
    run(ap.parse_args().workers)
