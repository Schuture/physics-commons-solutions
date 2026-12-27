#!/usr/bin/env python3
"""Standalone second implementation of the shorter island proof.
Only Python and FLINT integer/rational types are needed. No Arb calls.
From submission, run python3 alternate/recheck.py --workers 8.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
import multiprocessing as mp
from pathlib import Path
import time

from equations import ensure
from dyadic import BITS
from row import run,Model,GRID


FILES=('outer','edge','wide','inner','directions','ratio')
DATA=Path(__file__).resolve().parents[1]/'certificates'
OUTER=(500000000,570000000,500000000,3000000000)
UNSCANNED=(517840000,518810000,1406000000,1421000000)
RESULT=(518000000,518450000,1410500000,1415200000)
DIRECTION=(F(1437,1000),F(1477,1000))
TIGHTER=(518110000,518208000,1412230000,1413160000)
SLOPES=(F(1445,1000),F(1469,1000))
MAGNITUDES={(0,1):F(21017,20000),(0,-1):F(1053,1000),
            (1,1):F(38,25),(1,-1):F(309,200)}
model=None


def read(refined=False):
    tasks={}
    pairs={(11,23),(15,28),(17,32)}
    if refined:pairs.update({(19,32),(21,38),(23,38)})
    names=FILES+('mid','close','magnitudes') if refined else FILES
    for name in names:
        ope=name=='magnitudes'
        directory=Path(__file__).resolve().parent if ope else DATA
        lines=(directory/(name+'.jsonl')).read_text().splitlines()
        for i,text in enumerate(lines,1):
            w=json.loads(text)
            fields={'L','K','box','alpha','t'}
            if ope:
                ensure(set(w)==fields|{'wedge','ope'},'magnitude row fields')
                u,sign,value=w['ope']
                ensure(type(u) is type(sign) is int and type(value) is str and
                       str(MAGNITUDES[u,sign])==value,'magnitude target')
            else:ensure(set(w)==fields or set(w)==fields|{'wedge'},'row fields')
            L,K,t=(w[x] for x in ('L','K','t'))
            a,b,c,d=w['box']
            alpha=w['alpha']
            ensure(all(type(v) is int for v in [L,K,t,a,b,c,d]+alpha))
            ensure((L,K) in pairs and 1<=t<=10,'order')
            ensure(GRID//2<=a<b<3*GRID and GRID//2<=c<d<=3*GRID,'window')
            n=(L+1)*(L+3)//8
            ensure(len(alpha) in (n,5*n))
            if len(alpha)>n:ensure(b<c,'difference sign')
            if 'wedge' in w:
                ensure(len(alpha)==5*n and len(w['wedge'])==4)
                for r in w['wedge']:ensure(type(r) is str and str(F(r))==r)
                interval(w)
            key=name+'#'+str(i)
            ensure(key not in tasks)
            tasks[key]=w
    return tasks


def interval(r):
    # These certificates use only three standard orientations.
    # None denotes minus infinity on the left, plus infinity on the right.
    if 'wedge' not in r:return (None,None)
    a,b,c,d=map(F,r['wedge'])
    if (a,b,c)==(0,-1,1):return (None,d)
    if (a,c,d)==(1,0,1):return (b,None)
    ensure(a==c==1 and b<d,'non-standard projective arc')
    return (b,d)


def ray(segments,bound):
    """Full left ray through bound, or through +infinity if bound=None."""
    ends=[y for x,y in segments if x is None]
    if not ends:return False
    if None in ends:return True
    right=max(ends)
    while bound is None or right<bound:
        ys=[y for x,y in segments if x is not None and x<=right]
        if None in ys:return True
        if not ys or max(ys)<=right:return False
        right=max(ys)
    return True


def reverse(segments):
    return [(None if b is None else -b,None if a is None else -a) for a,b in segments]


def coverage(tasks,result=RESULT,direction=DIRECTION):
    # One global rectangular grid and an interval union at each cell.
    # Cells in the closed output still need exclusion of both outside
    # rays. Every point of its boundary is in a full-exclusion cell too.
    rows=[r for r in tasks.values() if 'ope' not in r]
    x0,x1,y0,y1=OUTER
    def mesh(i,a,b):
        u=sorted({a,b}|{z for box in [UNSCANNED,result]+[r['box'] for r in rows]
                         for z in box[i:i+2] if a<z<b})
        return list(zip(u,u[1:]))
    def in_box(X,Y,box):
        a,b,c,d=box
        return a<=X[0] and X[1]<=b and c<=Y[0] and Y[1]<=d
    for b in (UNSCANNED,result):
        ensure(b[0]<518148806<b[1] and b[2]<1412625280<b[3])
        ensure(x0<b[0]<b[1]<x1 and y0<b[2]<b[3]<y1)
    ensure(direction[0]<F(153244304,105185373)<direction[1])
    X=mesh(0,x0,x1)
    Y=mesh(2,y0,y1)
    for s,S in X:
        ensure(any(r['box'][0]<=s and S<=r['box'][1] and
                   8*len(r['alpha'])==(r['L']+1)*(r['L']+3) for r in rows),'pure sigma')
    tallies=[0,0,0]
    for U,V in product(X,Y):
        spans=[interval(r) for r in rows if in_box(U,V,r['box'])]
        if not in_box(U,V,UNSCANNED):
            ensure((None,None) in spans,'gap without scan',U,V)
            tallies[0]+=1
        if not in_box(U,V,result):
            ensure(ray(spans,None),'gap in frame',U,V)
            tallies[1]+=1
        else:
            ensure(ray(spans,direction[0]) and ray(reverse(spans),-direction[1]),'angle gap',U,V)
            tallies[2]+=1
    return len(X),len(Y),tallies


def magnitude_cover(tasks):
    # For each endpoint require a single row covering the original
    # scanned rectangle and slope interval. No dependence on tighter data.
    seen=set()
    for r in tasks.values():
        if 'ope' not in r:continue
        i,sgn,z=r['ope']
        ensure(str(MAGNITUDES[i,sgn])==z and (i,sgn) not in seen)
        ensure(tuple(r['box'])==RESULT and interval(r)==DIRECTION)
        seen.add((i,sgn))
    ensure(seen==set(MAGNITUDES),'missing magnitude')
    for k,y in enumerate([F(105185373,10**8),F(153244304,10**8)]):
        ensure(MAGNITUDES[k,1]<y<MAGNITUDES[k,-1])
    return MAGNITUDES


def attempt(task):
    tag,r=task
    ensure((r['L'],r['K'])==(model.L,model.K))
    start=time.perf_counter()
    try:
        counts=run(model,r)
    except Exception as exc:
        raise ArithmeticError(('failed',tag,str(exc))) from exc
    return tag,counts,round(1000*(time.perf_counter()-start))


def main():
    global model
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8,choices=range(1,9))
    parser.add_argument('--refined',action='store_true',help='also check orders 19,21,23 and magnitude bounds')
    args=parser.parse_args()
    start=time.perf_counter()
    tasks=read(args.refined)
    print('Integer/rational check, scale 2^'+str(BITS),flush=True)
    basic={k:v for k,v in tasks.items() if k.split('#')[0] in FILES}
    print('Closed grid, counts outside plain, outside scanned, inside scanned',coverage(basic),flush=True)
    result,direction=RESULT,DIRECTION
    if args.refined:
        result,direction=TIGHTER,SLOPES
        print('Tighter grid',coverage(tasks,result,direction),flush=True)
        print('Magnitude targets',magnitude_cover(tasks),flush=True)
    buckets=defaultdict(list)
    for tag,r in tasks.items():buckets[r['L'],r['K']].append((tag,r))
    seen=set()
    total=0
    for L,K in sorted(buckets):
        sub=buckets[L,K]
        t=time.perf_counter()
        print('Ordinary angular-power calculation',L,K,len(sub),'rows',flush=True)
        model=Model(L,K)
        print('Table built, ms',round(1000*(time.perf_counter()-t)),flush=True)
        with mp.get_context('fork').Pool(min(args.workers,len(sub))) as pool:
            for tag,(groups,splits,depth),ms in pool.imap_unordered(attempt,sub):
                ensure(tag in tasks and tag not in seen)
                seen.add(tag)
                total+=groups
                print('PASS',tag,'groups',groups,'splits',splits,'depth',depth,'ms',ms,flush=True)
        model=None
    ensure(seen==set(tasks))
    print('From',OUTER,'to',result,'in units of 1/',GRID,'ratio',*direction)
    print('ALTERNATE VERIFIED',len(seen),'integer functionals',total,'groups',
          round(1000*(time.perf_counter()-start)),'ms',flush=True)


if __name__=='__main__':main()
