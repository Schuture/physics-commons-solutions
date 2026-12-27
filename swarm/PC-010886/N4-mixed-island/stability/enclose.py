#!/usr/bin/env python3
"""Mixed-correlator bound allowing small weight at all scalar dimensions.

Verify all functionals, the two scalar inequalities per sector, and
continuous coverage. This calculation is independent of the stronger
result for the exact spectrum. It uses no prior verification outputs.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
from math import comb
import json
import multiprocessing as mp
from pathlib import Path
import sys
import time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from flint import ctx, fmpq as Q, fmpq_poly as Poly, arb_mat as Mat
from certify import Proof,Model
from radial import require
from tiles import Box
import verify as v
import quick
from weight import test as price_bounds

C=1000
M=None


@lru_cache(None)
def compact(n):
    """z=(5/2)t/(1+t), clearing by (1+t)^n."""
    return Mat([[comb(n-j,i-j)*Q(5,2)**j if j<=i else 0
                 for j in range(n+1)] for i in range(n+1)])


def scalar_bounds(p,multiplier):
    """All finite parts, before the factor (4R)^Delta.

    D=z d, z=Delta-1/2. Prove Nreg + 5 C d I/6 positive, and
    Nres + 2 C d(0) I/3 positive. Nres is the constant coefficient
    divided by (q-1/4)^2, including the convention q=0 in the even sector.
    """
    require(multiplier>0 and p.ope is None and p.ends is None and not p.factored)
    model=p.mod
    den=model.den
    d=den.right_shift(1)
    require(not den[0] and d[0]>0 and d[1]>=2*d[0] and all(y>=0 for y in d.coeffs()))
    n=d.degree()+model.L
    S=compact(n)
    I=p.identity
    require(I.nrows()==1 and I.ncols()==p.box.length)
    shifts=[S*(Mat(n+1,1,[d[i] for i in range(n+1)])*I)*Q(5*multiplier,6),
            I*d[0]*Q(2*multiplier,3)]
    initial=p.pos.groups

    def guard(name,values,res):
        X=shifts[res]
        require(len(values) in [1,3])
        for a in values:
            require(a.ncols()==I.ncols() and a.nrows()==(1 if res else n+1))
        F=values if res else [S*a for a in values]
        # The off-diagonal entry is doubled and remains unshifted.
        p.pos.check([f if j==1 else f+X for j,f in enumerate(F)],name)

    even=[a.tolist() for a in p.even(model.epsilon)]
    require(len(even)==(3 if p.mixed else 1))
    guard('even regular part',[Mat(a[1:]) for a in even],0)
    guard('even pole',[Mat([a[0]])*16 for a in even],1)
    if p.mixed:
        odd=p.odd(model.sigma,0)
        guard('odd regular part',[Mat(odd.tolist()[1:])],0)
        guard('odd pole',[p.odd(model.residue(),0)],1)
    require(p.pos.groups==initial+2+2*p.mixed)


def one(task):
    tag,r=task
    require((M.L,M.K)==(r['L'],r['K']))
    b=Box(*(Q(x,v.D) for x in r['box']),r['t'])
    direction=list(map(Q,r['wedge'])) if 'wedge' in r else None
    p=Proof(M,b,r['alpha'],direction,factored=False)
    p.check()
    require(p.pos.groups==v.expected_groups(r))
    scalar_bounds(p,C)
    return tag,p.pos.groups,p.pos.splits,p.pos.full


def read():
    keep=json.loads((HERE/'reuse.json').read_text())
    require(len(set(keep))==len(keep))
    old=dict(quick.data()[0])
    out=[(tag,old[tag]) for tag in keep]
    for i,line in enumerate((HERE/'additional.jsonl').read_text().splitlines(),1):
        out.append(('additional#'+str(i),json.loads(line)))
    for k,r in out:
        v.validate(r)
        require('ope' not in r and 'ends' not in r and r['L']<=23 and 23<=r['K']<=38,k)
        if len(r['alpha'])==5*(r['L']+1)*(r['L']+3)//8:
            require(4*(r['box'][3]-r['box'][0])**2<=5*v.D**2,'q bound',k)
    return out


def run(workers):
    global M
    ctx.prec=180
    ctx.threads=1
    start=time.perf_counter()
    price_bounds(C)
    tasks=read()
    rows=[r for _,r in tasks]
    plain=[r for r in rows if 'wedge' not in r]
    outer,inner,ratio=quick.OUTER,quick.INNER,quick.RATIO
    v.reference(inner,ratio,False)
    v.reference(quick.PLAIN,ratio,False)
    print('Input',outer,'scale',v.D)
    print('Without scan',quick.PLAIN,'cells',v.frame_coverage(plain,outer,quick.PLAIN))
    print('With scan',inner,'cells',v.frame_coverage(rows,outer,inner))
    print('Ratio',ratio,'cells',v.cover(rows,inner,lambda g:v.covers_angle(g,ratio)),flush=True)
    groups=defaultdict(list)
    for k,r in tasks:
        groups[r['L'],r['K']].append((k,r))
    total=0
    count=0
    for (L,K),group in sorted(groups.items()):
        print('Checking L',L,'K',K,'rows',len(group),flush=True)
        M=Model(L,K)
        # Check the product representation of d/d(0). The first 22
        # levels give H in the weight formula. All later factors are >=1.
        f=Poly([1])
        for i in range(K-1):
            f*=Poly([1,Q(2,2*i+1)])
        for i in range(1,(K-1)//2):
            f*=Poly([1,Q(1,i)])
        require(M.den[1]>0 and M.den==Poly([0,M.den[1]])*f)
        require(set(M.odd)==set(range(K-1)) and set(M.even)==set(range(0,K-1,2)))
        if workers==1:
            results=list(map(one,group))
        else:
            with mp.get_context('fork').Pool(min(workers,len(group))) as pool:
                results=pool.map(one,group,chunksize=1)
        require(len(results)==len(group))
        for (name,r),(tag,g,s,h) in zip(group,results):
            mixed=len(r['alpha'])==5*M.n
            require(tag==name and g==v.expected_groups(r)+2+2*mixed)
            print('PASS',tag,'groups',g,'splits',s,'refinements',h,flush=True)
            total+=g
            count+=1
        M=None
    require(count==len(tasks))
    print('STABILITY VERIFIED',count,'rows',total,'groups, weight at most',Q(1,C),
          'in',v.perf_counter_ms(start),'ms',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=8)
    run(ap.parse_args().workers)
