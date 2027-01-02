"""Construct integer witnesses for four small-grid contrasts of Section 14.
The checker check_diagram.py uses just the resulting list, with no solver.
All calculations here use integers or fractions.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, combinations, combinations_with_replacement
import json
from math import prod, gcd, lcm

# (q,k), and the controlling vertices in (log_d r,log_d v).
vertices={
    (3,4): [(2,1)],
    (3,5): [(3,1)],
    (4,4): [(0,0),(1,F(1,3)),(F(3,2),F(1,2)),(2,1)],
    (4,5): [(0,0),(F(3,2),F(1,2)),(2,1)]
}

def sorted_powers(n,q,limit):
    if not q:
        if n==0:
            yield ()
        return
    for i in range(min(n,limit)+1):
        for w in sorted_powers(n-i,q-1,i):
            yield (i,)+w

def monomials(n,q):
    for i in range(1,n+1):
        for j in range(min(n-i,i-1)+1):
            for w in sorted_powers(n-i-j,q-2,n):
                yield (i,j)+w

def eliminate(d,B):
    """Integer row echelon step. Divide only by common factors."""
    while d:
        i=max(d)
        if i not in B:break
        z=B[i]
        f=z[i]
        g=d[i]
        h=gcd(f,g)
        f//=h
        g//=h
        if f!=1:d={j:t*f for j,t in d.items()}
        for j,v in z.items():
            t=d.get(j,0)-g*v
            if t:d[j]=t
            else:d.pop(j,None)
        if d:
            h=gcd(*d.values())
            if h>1:d={j:t//h for j,t in d.items()}
    return d

def solve(q,k):
    m=k+1
    pts=[(b,a)+w for a,b in combinations(range(m),2)
         for w in combinations_with_replacement(range(m),q-2)]
    counts=[Counter(x) for x in pts]
    @cache
    def charges(i,j):
        """Products of falling factorials of station counts.
        Lower orders are included as well. Pair counts are 0 or 1."""
        result=[]
        for u in combinations_with_replacement(range(m),i):
            for v in combinations(range(m),j):
                row={}
                h=Counter(u)
                for s,x in enumerate(pts):
                    if not set(x[:2]).issuperset(v):continue
                    val=prod(counts[s][w]-l for w,y in h.items() for l in range(y))
                    if val:row[s]=val
                if row:result.append(row)
        return result

    @cache
    def monomial_rows(n):
        result=[]
        for i,j,*w in monomials(n,q):
            points={}
            for l,(a,b,*z) in enumerate(pts):
                val=(a**i*b**j-a**j*b**i)*sum(
                    prod(t**p for t,p in zip(z,ww)) for ww in permutations(w))
                if val:points[l]=val
            if points:result.append(points)
        return result

    B={}
    count=0
    for i in range(q+1):
        for j in range(3):
            for n in range(1,k):
                if not any(n+i*c+j*z<min(k,(k+1)//2+z,1+2*z)
                           for z,c in vertices[q,k]):continue
                for h in charges(i,j):
                    for f in monomial_rows(n):
                        d=eliminate({x:w*f[x] for x,w in h.items() if x in f},B)
                        count+=1
                        if d:B[max(d)]=d
    pure={l:a**k-b**k for l,(a,b,*_) in enumerate(pts)}
    # Express this linear form in the free coordinates by triangular substitution.
    free={i:F(v) for i,v in pure.items()}
    for i in sorted(B,reverse=True):
        factor=free[i]/B[i][i]
        for j,v in B[i].items():free[j]-=factor*v
    options=[]
    for u in free:
        if not free[u]:continue
        sol={u:F(1)}
        for i in sorted(B):
            sol[i]=-sum((v*sol.get(j,0) for j,v in B[i].items() if j!=i),F(0))/B[i][i]
        den=lcm(*(v.denominator for v in sol.values()))
        vals=sorted([*pts[i],int(v*den)] for i,v in sol.items() if v)
        options.append(vals)
    assert options
    return min(options,key=lambda s:(len(s),sum(abs(x[-1]) for x in s),s))

if __name__=='__main__':
    print(json.dumps([dict(q=q,k=k,rows=solve(q,k)) for q,k in vertices],separators=(',',':')))
