#!/usr/bin/env python3
"""Independent fixed-point version of the 258 extra polynomial tests.

Run with the independent main Section 16 calculation alternate/stability.py.
"""
import argparse
from collections import defaultdict
from multiprocessing import get_context
from pathlib import Path
import sys,time
from types import SimpleNamespace
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'alternate'))
from row import prepare,weights,between,GRID,monomials,table
from dyadic import Forms,Q,constant,linear
from equations import ensure
from control import Check
from stability import read

M=None


def setup(L,K):
    den,even,odd=prepare(0,L,K)
    n,X,Y=odd
    ensure(n==den.degree()+L+1)
    ensure(den[0]==0 and den[1]>0 and min(den.coeffs())>=0)
    return SimpleNamespace(L=L,K=K,terms=monomials(L),n=len(table(L,1)),
        N=n,X=X,Y=Y,E=even,D=den,
        He=between(n-1,501250000,3*GRID),Ho=between(n-1,510000000,3*GRID))


def one(pair):
    tag,r=pair
    L,K,t=M.L,M.K,r['t']+1
    ensure((L,K)==(r['L'],r['K']))
    a,b,c,d=(Q(i,GRID) for i in r['box'])
    s=linear(t,(a+b)/2,(b-a)/2,0)
    e=linear(t,(c+d)/2,0,(d-c)/2)
    h=linear(t,(a+b+c+d)/4,(b-a)/4,(d-c)/4)
    q=(e-s)*(e-s)
    alpha=r['alpha']
    m,rem=divmod(len(alpha),M.n)
    ensure(rem==0 and m in (1,5))
    W=[weights(M,i,alpha) for i in range(m)]
    f=[W[0]]
    v=[Forms(s.power_list(L))]
    if m==5:
        f.extend([W[2]+W[4],W[1]])
        v.extend([Forms(h.power_list(L)),Forms(e.power_list(L))])
    identity=sum(g.only(0).apply(x)[0] for g,x in zip(f,v))
    test=Check(t)
    H=[identity*constant(t,1205*M.D[i]) for i in range(M.N)]
    def add(X):
        ensure(len(X)==M.N)
        return [x+y for x,y in zip(X,H)]
    A=[(M.E@g).apply(x) for g,x in zip(f,v)]
    test.sign([x if j==1 else add(x) for j,x in enumerate(A)],'even floor',change=M.He)
    if m==5:
        hp=h.power_list(L)
        QH=Forms([u*w for u in q.power_list(K-1) for w in hp])
        block=((M.X@(W[2]-W[4]))+(M.Y@W[3])).repack(M.N)
        test.sign([add(block.apply(QH))],'odd floor',change=M.Ho)
    ensure(test.count==1+(m==5))
    return tag,test.count,test.splits,test.deepest


def run(n):
    global M
    t=time.perf_counter()
    ensure(GRID==10**9 and Q(501250000,GRID)==Q(401,800) and Q(510000000,GRID)==Q(51,100))
    # sqrt(4R) = 2 sqrt(2) - 2
    ensure(2*2410**2<3410**2)
    groups=defaultdict(list)
    data=read(False)
    for key,r in data.items():groups[r['L'],r['K']].append((key,r))
    seen=set()
    total=0
    for (L,K),batch in sorted(groups.items()):
        M=setup(L,K)
        with get_context('fork').Pool(n) as p:
            for tag,c,s,d in p.imap_unordered(one,batch):
                ensure(tag not in seen)
                total+=c
                seen.add(tag)
                print('PASS',tag,'tests',c,'splits',s,'depth',d,flush=True)
        M=None
    ensure(seen==set(data) and len(data)==139 and total==258)
    print('INTEGER FLOOR BOUNDS VERIFIED',len(seen),'rows',total,'groups',round(time.perf_counter()-t,3),'s')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=6)
    run(ap.parse_args().workers)
