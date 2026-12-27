#!/usr/bin/env python3
"""Checks the projection consequences on independent rational examples.

The continuum proof is in corollaries.py. This program exercises the
geometry, tries to damage the inputs and evaluates the actual nonlinear
OPE quantities at vertices using integer square-root enclosures.
"""
from fractions import Fraction as Q
from contextlib import redirect_stdout
import io,json,argparse
from pathlib import Path
from itertools import product
from math import isqrt
from corollaries import from_polygon,check,sources,need,BOX,FINE_A,FINE_B
import volume


def tests(obj):
    cuts,area=from_polygon(obj)
    D=sources(cuts)
    T=list(D.values())
    V=volume.vertices(T)
    F=[tuple((l+h+(h-l)*q)/2 for (l,h),q in zip(BOX,v)) for v in V]
    saved=[tuple(map(Q,r)) for r in obj['vertices']]
    need(set(F)==set(saved))
    need(volume.projection(V)==4*area)
    print(len(F),'vertices agree, fraction agrees exactly')
    # Check the separate real-coordinate upper bounds before imposing
    # the original nonlinear restriction b > 1.53239.
    for s,e,r,u in F:
        N=10**20
        k=isqrt((N*N*u.denominator)//u.numerator)
        lo,hi=Q(k,N),Q(k+1,N)
        need(lo**2*u<=1<=hi**2*u)
        need(FINE_A[0]<lo<=hi<FINE_A[1] and r*hi<FINE_B[1])
        need(Q('12.08647986')<r+Q('35.7')*s-Q('5.57')*e<Q('12.08649599'))
        for a in [lo,hi]:
            b=a*r
            need(Q('.91547676')<a-Q('1.55')*s+Q('.472')*e<Q('.91548396'))
            need(Q('12.50120078')<b+Q('35.26')*s-Q('5.1685')*e<Q('12.50122808'))
            need(Q('11.18121339')<b-Q('1.457')*a+Q('37.55')*s-Q('5.858')*e<Q('11.18123036'))
    print('Nonlinear values via direct integer square roots OK')
    # Compare a grid of normalized and physical points without reusing
    # the affine unit conversion of corollaries.py.
    n=0
    for x in product([Q(-1),Q(-1,7),Q(0),Q(1,4),Q(1)],repeat=4):
        a=[sum(w*z for w,z in zip([1,*x],p)) for p in obj['constraints']]
        b=[volume.dot(t,x) for t in T]
        need(len(a)==len(b))
        need(all(q==t*max(map(abs,p)) for q,t,p in zip(a,b,obj['constraints'])))
        n+=1
    print(n,'normalized evaluations agree')
    # Weaken each cut to a tautology in turn. At least one certificate
    # (possibly the area or volume calculation) should then fail.
    caught=[]
    for j in range(len(cuts)):
        rows=list(cuts)
        rows[j]=[-1,0,0,0,0]
        try:
            with redirect_stdout(io.StringIO()):
                check(rows,area)
        except ValueError:
            caught.append(j+1)
    print('Detected deleted cuts',caught)
    need(len(caught)==len(cuts))
    print('COROLLARY TESTS PASSED')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('polygon',nargs='?',type=Path,default=Path(__file__).with_name('polygon.json'))
    args=ap.parse_args()
    tests(json.loads(args.polygon.read_text()))
