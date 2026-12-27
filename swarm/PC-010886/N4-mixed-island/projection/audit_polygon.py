#!/usr/bin/env python3
"""Check the projection and band witnesses with plain Python fractions.

Only checks the linear algebra. The source inequalities must still
come from verify.py --extras or the order-15 projection verifier.
"""
from fractions import Fraction as F
import argparse,json
from pathlib import Path
from math import gcd,lcm,isqrt


def need(test,*detail):
    if not test:
        raise ArithmeticError(detail)


def dot(x,y):
    need(len(x)==len(y))
    return sum(a*b for a,b in zip(x,y))


def check(rec):
    Q=rec['constraints']
    V=[tuple(map(F,v)) for v in rec['vertices']]
    P=[tuple(map(F,v)) for v in rec['polygon']]
    X=[tuple(map(F,p)) for p in rec['box']]
    p,q=map(F,rec['b_interval'])
    need(len(X)==4 and all(0<l<h for l,h in X) and 0<p<q)
    need(rec['axes']==['s','e','b/a','1/a^2'])
    need(len(Q)>10 and all(len(row)==5 and all(type(y) is int for y in row) for row in Q))
    need(Q[:8]==[[-1]+[s*int(i==j) for j in range(4)] for i in range(4) for s in [-1,1]])
    center=[(a+b)/2 for a,b in X]
    width=[(b-a)/2 for a,b in X]

    def scaled(v):
        need(len(v)==4)
        return [F(1)]+[(a-b)/w for a,b,w in zip(v,center,width)]

    def affine(c,g):
        return [c+dot(g,center)]+[a*w for a,w in zip(g,width)]

    def integer(row):
        n=lcm(*(x.denominator for x in row))
        nums=[int(n*x) for x in row]
        k=gcd(*nums)
        return [v//k for v in nums]

    def weights(data):
        terms=[(int(k),F(t)) for k,t in data['weights'].items()]
        need(terms and all(0<=i<len(Q) and val>0 for i,val in terms))
        return [sum(val*Q[i][j] for i,val in terms) for j in range(5)]

    r,R=X[2]
    m=center[2]
    need(Q[-2]==integer(affine(r*R,[0,0,-r-R,p*p])))
    need(Q[-1]==integer(affine(-m*m,[0,0,2*m,-q*q])))
    a,b=F('1.05185373'),F('1.53244304')
    ref=scaled([F('0.518148806'),F('1.41262528'),b/a,1/(a*a)])
    need(all(dot(row,ref)<0 for row in Q),'reference')
    YY=[scaled(v) for v in V]
    need(V and len(set(V))==len(V) and all(dot(row,y)<=0 for row in Q for y in YY))
    n=len(P)
    need(n>=3 and len(set(P))==n==len(rec['edge_proofs']))
    need(set(P)<={v[:2] for v in V},'nonliftable vertex')
    twice=F(0)
    for i,(A,B,proof) in enumerate(zip(P,P[1:]+P[:1],rec['edge_proofs'])):
        need(proof['from_vertex']==i)
        line=weights(proof)
        need(line==proof['edge']+[0,0])
        # Each nonzero edge form is a positive sum of valid constraints,
        # so all projected points must be on its inner side.
        need(any(line[1:]) and dot(line,ref)<0)
        for x,y in [A,B]:
            need(dot(line,scaled([x,y,1,1]))==0)
        for C in P:
            if C in (A,B):continue
            need((B[0]-A[0])*(C[1]-A[1])>(B[1]-A[1])*(C[0]-A[0]),'orientation')
        twice+=A[0]*B[1]-B[0]*A[1]
    area=twice/2
    fraction=area/(4*width[0]*width[1])
    need(0<fraction<=1 and F(rec['relative_area'])==fraction)
    print('Polygon verified',n,'edges, relative area at most',-(-fraction*10**8//1),'/ 100000000')

    seen=set()
    for entry in rec['bands']:
        g=tuple(map(F,entry['direction']))
        need(len(g)==4 and any(g) and g not in seen)
        seen.add(g)
        limits=[]
        for key,s in [('negative',-1),('positive',1)]:
            proof=entry[key]
            z=F(proof['upper_bound'])
            need(0<=proof['vertex']<len(V) and s*dot(g,V[proof['vertex']])==z)
            need(weights(proof)==affine(-z,[s*t for t in g]),'wrong dual')
            limits.append(s*z)
        l,h=limits
        if g==(0,0,0,1):
            N=10**11
            need(0<l<=h)
            lower=isqrt((h.denominator*N*N)//h.numerator)
            upper=isqrt((l.denominator*N*N-1)//l.numerator)+1
            need(lower**2*h<=N*N<(lower+1)**2*h)
            need((upper-1)**2*l<N*N<=upper**2*l)
            print('a in',lower,upper,'times 10^-11')
        print('Band',*map(str,g),'in',l*10**11//1,-(-h*10**11//1),'times 10^-11')
    expected={tuple(int(i==j) for i in range(4)) for j in range(4)}
    need(expected|{(-9,1,0,0),(1,F('-0.156'),F('0.028'),0)}<=seen)
    print('POLYGON AUDIT PASSED',len(V),'feasible lifts and',2*len(seen),'linear bounds')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('data',type=Path)
    args=ap.parse_args()
    check(json.loads(args.data.read_text()))
