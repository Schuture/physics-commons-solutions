#!/usr/bin/env python3
"""Exact sections of the joint outer polytope in NOTES.md, Section 9.

Example: python3 projection/section.py --s .518148806 --e 1.41262528
Use one value to fix a coordinate, or two for a closed interval.
The input inequalities are consequences of the main verifier.
A nonempty section does not establish feasibility in crossing.
"""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import isqrt, lcm
from pathlib import Path
from corollaries import BOX, from_polygon, from_log, need, sources
from volume import det, dot


def vertices(planes):
    """Integer Cramer enumeration, allowing the intersection to be empty."""
    rows=[]
    for row in planes:
        scale=lcm(*(x.denominator for x in row))
        rows.append([int(x*scale) for x in row])
    d=len(rows[0])-1
    points=set()
    for active in combinations(rows,d):
        m=[row[1:] for row in active]
        h=det(m)
        if h==0:
            continue
        y=[det([r[:k]+[-a[0]]+r[k+1:] for r,a in zip(m,active)])
           for k in range(d)]
        if h<0:
            h,y=-h,[-v for v in y]
        if any(r[0]*h+sum(a*b for a,b in zip(r[1:],y))>0 for r in rows):
            continue
        v=tuple(Q(x,h) for x in y)
        need(all(dot(r,v)==0 for r in active))
        points.add(v)
    return points


def bounds(values):
    v=list(values)
    return min(v),max(v)


def section(rows,s=None,e=None,ratio=None,a=None):
    """Return the vertices in physical (s,e,r,u) units. Use exact fractions."""
    if a is not None:
        need(0<a[0]<=a[1])
        a=Q(1,a[1]**2),Q(1,a[0]**2)
    fixed={}
    free=[]
    planes=list(rows)
    for i,limits in enumerate((s,e,ratio,a)):
        if limits is None:
            free.append(i)
            continue
        l,h=limits
        need(l<=h)
        m,n=BOX[i]
        # Intersect the original normalized coordinate interval with this one.
        x,y=max(-1,(2*l-m-n)/(n-m)),min(1,(2*h-m-n)/(n-m))
        if x>y:
            return []
        if x==y:
            fixed[i]=Q(x)
        else:
            free.append(i)
            for c,w in ((x,-1),(-y,1)):
                planes.append([c]+[w*int(i==j) for j in range(4)])
    smaller=[[r[0]+sum(r[i+1]*v for i,v in fixed.items())]+[r[i+1] for i in free]
             for r in planes]
    points=[]
    for v in vertices(smaller):
        full=fixed|dict(zip(free,v))
        z=[full[i] for i in range(4)]
        need(all(dot(r,z)<=0 for r in planes))
        points.append(tuple((l+h+t*(h-l))/2 for t,(l,h) in zip(z,BOX)))
    return sorted(points)


def b_squared(v):
    """Min and max of r^2/u over the convex hull of the listed pairs."""
    need(v and all(r>0 and u>0 for r,u in v))
    candidates=set(v)
    for (r,u),(s,w) in combinations(v,2):
        d,g=s-r,w-u
        if d*g:
            t=Q(r*g-2*u*d,d*g)
            if 0<t<1:
                candidates.add((r+t*d,u+t*g))
    def f(p):
        return Q(p[0]**2,p[1])
    argmin=min(candidates,key=f)
    low=f(argmin)
    high=max(map(f,candidates))
    # A separate proof valid on all convex combinations. At the lower end
    # bound r^2 by its tangent from below. At the upper end use convexity.
    r0=argmin[0]
    need(all(2*r0*r-r0**2>=low*u and r*r<=high*u for r,u in v))
    return low,high


def extrema(V):
    s,e,r,u=zip(*V)
    return {'s':bounds(s),'e':bounds(e),'b/a':bounds(r),
            'a^2':bounds(Q(1,t) for t in u),'b^2':b_squared(set(zip(r,u)))}


def show(values,digits=11):
    k=10**digits
    def fmt(i):
        return f'{i//k}.{i%k:0{digits}d}'
    for label,(l,h) in values.items():
        need(0<l<=h)
        if label.endswith('^2'):
            label=label[:-2]
            n=isqrt(l*k*k//1)
            m=isqrt(h*k*k//1)
            m+=int(m*m<h*k*k)
            need(n*n<=l*k*k<(n+1)**2 and (m-1)**2<h*k*k<=m*m)
        else:
            n,m=l*k//1,-(-h*k//1)
            need(n<=l*k<n+1 and m-1<h*k<=m)
        print(f'{fmt(n)} <= {label} <= {fmt(m)}')


def limits(args):
    if args is None:
        return None
    need(len(args) in (1,2) and args[0]<=args[-1],'use a value or two ordered endpoints')
    return args[0],args[-1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('s','e','ratio','a'):
        p.add_argument('--'+name,nargs='+',type=Q,metavar='NUMBER')
    p.add_argument('--digits',type=int,default=11)
    p.add_argument('--exact',action='store_true',help='print rational extrema, using squares for a,b')
    group=p.add_mutually_exclusive_group()
    group.add_argument('--polygon',type=Path,default=Path(__file__).with_name('polygon.json'))
    group.add_argument('--log',type=Path,help='use output of verify.py --workers 8')
    args=p.parse_args()
    need(1<=args.digits<=1000)
    if args.log:
        cuts,_=from_log(args.log.read_text())
    else:
        cuts,_=from_polygon(json.loads(args.polygon.read_text()))
    planes=list(sources(cuts).values())
    V=section(planes,*(limits(getattr(args,k)) for k in ('s','e','ratio','a')))
    if not V:
        print('Empty intersection with the closed joint polytope of Section 9.')
        return
    print('Closed linear relaxation of Section 9 with',len(V),'vertex.' if len(V)==1 else 'vertices.')
    vals=extrema(V)
    if args.exact:
        for k,(l,h) in vals.items():
            print(l,'<=',k,'<=',h)
    else:
        show(vals,args.digits)
    print('Intersect also with the strict bounds in NOTES.md, including (J).')


if __name__=='__main__':
    main()
