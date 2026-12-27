#!/usr/bin/env python3
"""Check the printed Section 15 weights directly at physical sample points.

This is an optional independent finite test. It does not give the
all-parameter sign checks of windows.py. The input log supplies only the
rational numbers to challenge. Reconstruct all target and light terms from
the original z recursion, with no clearing of physical block denominators.
"""
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from time import perf_counter
from multiprocessing import get_context
import argparse
import json
from audit_physical import Q, I, Row, dot, ensure, moments, positive, power, HERE, ctx, tests


@lru_cache(None)
def amplitude(x):
    """Physical (4R)^x in rational intervals."""
    ensure(x>0)
    if x<=2:return power(x)
    v=amplitude(x/2)
    return v*v


def read(path):
    data=list(map(json.loads,(HERE/'certificates/windows.jsonl').read_text().splitlines()))
    rows={}
    for line in path.read_text().splitlines():
        if not line.startswith('PASS window#'):continue
        tag,k,sector,spin,low,high,unit,sense,limit,groups,n,typ=line.split()
        i=int(k.split('#')[1])
        ensure(i not in rows and 1<=i<=len(data))
        r=data[i-1]
        ensure(r['window']==[sector,int(spin),low,high])
        ensure(tag=='PASS' and unit=='squared-weight' and groups=='groups' and int(n)>0)
        ensure(typ==r.get('mode','open') and typ in ('open','initial','cap','orth'))
        ensure(sense==('<=' if typ in ('cap','orth') else '>='))
        ensure(Fraction(limit)>0 and Fraction(low)<Fraction(high))
        rows[i]=(r,limit)
    ensure(len(data)==len(rows)==56)
    return sorted([(k,*t) for k,t in rows.items()],key=lambda v:-v[1]['L'])


def at(row,s,e,S):
    """For a unit coupling at target energy d, test
         S * target(d) + light * P > 0
    where light includes the identity and P is the identity or rank-one
    perpendicular projector. In the odd case all entries are scalars.
    """
    r=row.row
    L,K=row.L,row.K
    mode=r.get('mode','open')
    sector,l,low,high=r['window']
    a,b=Q(low),Q(high)
    even=sector=='even'
    ensure(even or sector=='odd')
    lower=mode in ('open','initial')
    orth=mode=='orth'
    ensure(not orth or even and l==2)
    F=[[p(t) for p in v] for v,t in zip(row.F,[s,e]+[(s+e)/2]*3)]

    def apply(j,m):return dot(row.terms,F[j],m)

    def ev(x,l,N):
        m=moments(L,x,l,Q(0),N)[0]
        return apply(0,m),apply(2,m)+apply(4,m),apply(1,m)

    def od(x,l,N):
        m,w=moments(L,x,l,e-s,N)
        return apply(2,m)+apply(4,m)*(-1)+apply(3,w)*((-1)**l)

    identity=sum((I(F[j][0]) for j in (0,1,2,4)),I(0))
    x,h,y=ev(e,0,K-1)
    z=od(s,0,K-1)
    u,p,v,q=map(Q,r['wedge'])
    ensure(u==v==1 and p<q)
    lights=[]
    for ratio in (p,(p+q)/2,q):
        total=(x+h*ratio+y*(ratio*ratio))*amplitude(e)+z*amplitude(s)
        for A in map(Q,r['ends']):
            margin=identity+total*(A*A)
            if lower:margin.strict('light')
            lights.append(margin)
    ensure(len(lights)==6)
    P=(Q(1),Q(0),Q(1))
    if orth:
        norm=s*s+e*e
        P=e*e/norm,-2*s*e/norm,s*s/norm
        ensure(P[0]+P[2]==1 and P[0]*s*s+P[1]*s*e+P[2]*e*e==0)
    N=max(1,K-2-l) if l else K-1
    tests=checks=0
    for D in (a,(a+b)/2,b):
        scale=amplitude(D)*S
        # Outside the removed interval, including its two endpoints
        # for open and the upper endpoint for initial, positivity
        # is required even without the compensating light term.
        ordinary=not lower or D==b or (D==a and mode=='open')
        if even:
            block=ev(D,l,N)
            if ordinary:positive(block,'ordinary',D)
            for J in lights:
                positive([X*scale+J*p for X,p in zip(block,P)],'bound',D)
        else:
            block=od(D,l,N)
            if ordinary:block.strict('ordinary',D)
            for J in lights:(block*scale+J).strict('bound',D)
        tests+=len(lights)
        checks+=int(ordinary)
    return tests,checks


def one(item):
    t=perf_counter()
    k,r,limit=item
    row=Row(r)
    v=Fraction(limit)
    S=Q(v.numerator,v.denominator)
    a,b,c,d=[Q(n,10**9) for n in r['box']]
    total=extra=0
    pts=[((a+b)/2,(c+d)/2)]+[(s,e) for s in (a,b) for e in (c,d)]
    for s,e in pts:
        try:n,m=at(row,s,e,S)
        except Exception as exc:raise ArithmeticError((k,s,e)) from exc
        total+=n
        extra+=m
    ensure(total==90)
    return k,total,extra,limit,round(perf_counter()-t,3)


def run(opts):
    t=perf_counter()
    ctx.threads=1
    tests()
    for p in (Q(3),Q(6),Q(12)):
        f=amplitude(p)
        ensure(0<f.a<=f.b and (amplitude(p/2)*amplitude(p/2)).a==f.a)
    rows=read(opts.log)
    if opts.rows:
        rows=[r for r in rows if r[0] in opts.rows]
        ensure(len(set(opts.rows))==len(rows))
    expect={i for i,*_ in rows}
    n=m=0
    with get_context('fork').Pool(opts.workers) as pool:
        for i,u,v,limit,dt in pool.imap_unordered(one,rows):
            expect.remove(i)
            n+=u
            m+=v
            print('PASS',i,'limit',limit,'combined',u,'regular',v,'seconds',dt,flush=True)
    ensure(not expect and n==90*len(rows))
    print('DIRECT SPECTRAL TESTS PASSED',len(rows),'rows',n,'combined',m,'regular',
          round(perf_counter()-t,3),'s')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--log',type=Path,default=HERE/'logs/full.log')
    parser.add_argument('--workers',type=int,default=4,choices=range(1,9))
    parser.add_argument('rows',nargs='*',type=int,help='optional subset, numbered from 1')
    run(parser.parse_args())
