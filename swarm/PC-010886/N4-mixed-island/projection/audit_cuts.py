#!/usr/bin/env python3
"""Check implications of the joint constraints directly in physical units.

The interval proof of the whole polytope comes from verify.py --extras.
This additional audit uses a separate z-series reconstruction and rational
intervals at many individual test points. Input is the verifier's polygon
file together with the integer rows. Neither a search nor Arb is used.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sys
from time import perf_counter

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from audit_physical import Row, I, Q, ctx, dot, moments, power, ensure, tests


def coefficients(row,s,e):
    """Evaluate I,H in I*u + H00 + 2r*H01 + r^2*H11 in (4)."""
    z=[s,e]+[(s+e)/2]*3
    forms=[[p(t) for p in polynomials] for t,polynomials in zip(z,row.F)]
    def apply(i,M):return dot(row.terms,forms[i],M)
    light=moments(row.L,e,0,Q(0),row.K-1)[0]
    m,n=moments(row.L,s,0,e-s,row.K-1)
    odd=apply(2,m)+apply(4,m)*(-1)+apply(3,n)
    a=power(e)
    return (sum((I(forms[j][0]) for j in (0,1,2,4)),I(0)),
            a*apply(0,light)+power(s)*odd,
            a*(apply(2,light)+apply(4,light)),a*apply(1,light))


def check(data,equation,box):
    c,*g=equation
    def affine(x):return c+sum(v*t for v,t in zip(g,x))
    def physical(x):return [(a+b+u*(b-a))/2 for (a,b),u in zip(box,x)]
    row=Row(data)
    cache={}
    def evaluate(x):
        s,e,r,u=physical(x)
        key=s,e
        if key not in cache:cache[key]=coefficients(row,s,e)
        i,a,b,h=cache[key]
        (i*u+a+b*r+h*(r*r)).strict('physical exclusion',x)

    # An exact boundary point of the cut inside the cube, if there is
    # one, found without using any vertices of the projected polytope.
    size=sum(map(abs,g))
    ensure(size>0 and -size<=c<size,'missing intersection')
    w=[Q(-c*((t>0)-(t<0)),size) for t in g]
    ensure(all(abs(t)<=1 for t in w) and affine(w)==0)
    evaluate(w)
    total=0
    for x in product([-1,0,1],repeat=4):
        if affine(x)<0:continue
        evaluate(x)
        total+=1
    ensure(total>=1)
    return total


def main(args):
    ctx.threads=1
    tests()
    clock=perf_counter()
    name='quick' if args.quick else 'full'
    path=args.polygon or HERE/('quick-polygon.json' if args.quick else 'polygon.json')
    poly=json.loads(path.read_text())
    ensure(poly['axes']==['s','e','b/a','1/a^2'])
    box=[tuple(map(Q,a)) for a in poly['box']]
    ensure(all(0<l<h for l,h in box))
    eq=poly['constraints'][8:-2]
    rows=[json.loads(s) for s in (HERE/(name+'.jsonl')).read_text().splitlines()]
    ensure(len(rows)==len(eq)>0)
    total=0
    for i,(r,plane) in enumerate(zip(rows,eq),1):
        n=check(r,plane,box)
        print('PASS',i,'order',r['L'],'boundary and',n,'grid tests',round(perf_counter()-clock,3),'s',flush=True)
        total+=n
    print('PHYSICAL CUT AUDIT PASSED',len(rows),'boundary tests and',total,'grid tests')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--quick',action='store_true')
    p.add_argument('--polygon',type=Path)
    main(p.parse_args())
