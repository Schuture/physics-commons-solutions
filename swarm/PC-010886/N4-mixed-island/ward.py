#!/usr/bin/env python3
"""Separate consequence with the stress tensor Ward normalization.

Use after verify.py. This tests the entire remaining parameter box
and needs only the submitted integer rows plus python-flint.
"""
from fractions import Fraction
import json
from math import prod
from pathlib import Path
import time
import argparse
import multiprocessing as mp
from basis import kernels
from flint import ctx, fmpq as Q, arb_mat as Mat
from basis import radius
from certify import Box, Model, Proof
from radial import require
import verify as v

BOUND=Fraction('0.946537')
PATH=Path(__file__).resolve().parent/'certificates'/'ward.jsonl'


def denominator(K):
    """D_N'(0) for ell=2, Delta=3+x."""
    N=K-4
    require(N>=2)
    return prod(k+4 for k in range(1,N+1))*prod(k+3 for k in range(2,N+1,2))


def projected(p):
    """(s,e) U_3,2 (s,e)^t in physical units through level K-4."""
    M=p.mod
    box=p.box
    G=M.even[2]
    Y=Mat([[G[0,i] for i in range(G.ncols())]])
    a,b,c=[x.entries() for x in p.even(Y)]
    def coordinate(j):
        X=box.axes(1,j)
        return [X[1,i] for i in range(box.length)]
    s,e=coordinate('s'),coordinate('e')
    out=[sum(t) for t in zip(box.mul(a,box.mul(s,s)),box.mul(b,box.mul(s,e)),box.mul(c,box.mul(e,e)))]
    return Mat([out])*((4*radius())**3/denominator(M.K))


class Ward(Proof):
    def check_identity(self):
        require(self.mixed and self.ope is None and self.minC>0,'Ward domain')
        self.pos.check([self.identity*self.minC+projected(self)],'identity plus stress tensor')


def rows():
    data=[]
    for line in PATH.read_text().splitlines():
        r=json.loads(line)
        s=r.pop('ward')
        require(type(s) is str and Fraction(s)==BOUND and BOUND>0,'Ward threshold')
        v.validate(r)
        require('ope' not in r and 'ends' not in r and r['box'][0]>v.D//2 and
                len(r['alpha'])==5*(r['L']+1)*(r['L']+3)//8,'Ward system')
        data.append(r)
    return data


def functional(r,M):
    box=Box(*[Q(n,v.D) for n in r['box']],r['t'])
    direction=list(map(Q,r['wedge'])) if 'wedge' in r else None
    p=Ward(M,box,r['alpha'],direction)
    p.minC=Q(str(BOUND))
    return p


def chunk(data):
    r,spins=data
    M=Model(r['L'],r['K'],spins)
    require(set(M.odd)==set(spins) and set(M.even)=={x for x in spins if x%2==0},'spin lists')
    z=functional(r,M).check()
    return spins,z.groups,z.splits,z.full


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=4,choices=range(1,9))
    n=parser.parse_args().workers
    ctx.prec=160
    ctx.threads=1
    t=time.perf_counter()
    R=rows()
    cells=v.cover(R,v.INNER,lambda tiles:v.covers_angle(tiles,v.RATIO,inside=True))
    require(BOUND < Fraction('0.946538675'),'reference c_T/c_B')
    print('Supplement to the island check, cells',cells,'box',v.INNER,'ratio',v.RATIO,flush=True)
    for i,r in enumerate(R,1):
        L,K=r['L'],r['K']
        kernels(L)
        # Charge the subtracted spin-two Gram matrix to this first job.
        jobs=[(r,[0,2])]
        others=[j for j in range(1,K-1) if j!=2]
        jobs.extend((r,others[k:k+3]) for k in range(0,len(others),3))
        if n==1:
            z=list(map(chunk,jobs))
        else:
            with mp.get_context('fork').Pool(n) as pool:
                z=pool.map(chunk,jobs,chunksize=1)
        require(sorted(j for spins,*_ in z for j in spins)==list(range(K-1)),'spins')
        counts=[sum(v) for v in list(zip(*z))[1:]]
        require(counts[0]==v.expected_groups(r),'sign count')
        print('PASS',i,'L',L,'K',K,'groups',counts[0],'splits',counts[1],'refined',counts[2],flush=True)
    print('WARD VERIFIED c_T/c_B >',str(BOUND),'in',round(1000*(time.perf_counter()-t)),'ms')


if __name__=='__main__':main()
