"""Independent homogeneous-polynomial test of the charge calculation.

Work in the polynomial ring BEFORE grid evaluation, with exact integer rows.
Project by exchange antisymmetry on slots 1,2 and symmetry on the others.
The column of a monomial is its signed orbit, with the two leading powers
strictly descending and the other powers sorted. A repeated leading power
vanishes. Multiply by powers sums before reducing a new row. For fixed
costs the first time the pure orbit enters the span is an independent
upper certificate of the tested degree expenditure, not a proof of the
grid or adaptive converses. No numerical tolerance is used.
"""
from functools import cache
from fractions import Fraction as F
from math import gcd
import argparse
from split_law import E

@cache
def parts(n,r,lower):
    if r==0:return [()] if n==0 else []
    if r*lower>n:return []
    return [(j,)+x for j in range(lower,n//r+1) for x in parts(n-j,r-1,j)]

def base(k,q):
    for a in range(1,k+1):
        for b in range(min(a-1,k-a)+1):
            for w in parts(k-a-b,q-2,0):
                yield (a,b)+w

def add(d,i,a):
    t=d.get(i,0)+a
    if t:d[i]=t
    else:d.pop(i,None)

def reduce_row(d,B):
    while d:
        i=max(d)
        if i not in B:break
        z=B[i]
        f,g=z[i],d[i]
        h=gcd(f,g)
        f//=h
        g//=h
        if f!=1:d={j:t*f for j,t in d.items()}
        for j,v in z.items():add(d,j,-g*v)
        if d:
            h=gcd(*d.values())
            if h>1:d={j:t//h for j,t in d.items()}
    return d

def multiply(row,p,n):
    result={}
    for vec,t in row.items():
        for i in range(n):
            w=list(vec)
            w[i]+=p
            if w[0]==w[1]:continue
            u=t
            if w[0]<w[1]:w[0],w[1],u=w[1],w[0],-u
            key=tuple(w[:2]+sorted(w[2:]))
            add(result,key,u)
    return result

def generator(k,q,r,a,b):
    # r free degrees, a common and b pair power sums.
    for j in range(a,k-r-b+1):
        for U in parts(j,a,1):
            for V in parts(k-r-j,b,1):
                for start in base(r,q):
                    val={start:1}
                    for u in U:val=multiply(val,u,q)
                    for v in V:val=multiply(val,v,2)
                    if val:yield val

def level_test(q,k,x,z,den,cache_rows):
    keys=[(r,a,b) for r in range(1,k+1) for a in range(min(q,k-r)+1)
          for b in range(min(2,k-r-a)+1)]
    def cost(v):
        r,a,b=v
        return r*den+a*x+b*z
    target={(k,)+(0,)*(q-1):1}
    B={}
    for key in sorted(keys,key=cost):
        if key not in cache_rows:
            cache_rows[key]=list(generator(k,q,*key))
        for row in cache_rows[key]:
            w=reduce_row(dict(row),B)
            if w:
                i=max(w)
                B[i]=w
                if not reduce_row(dict(target),B):
                    return cost(key)
    raise ValueError('pure orbit missing')

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('--max-k',type=int,default=12)
    arg.add_argument('--q',type=int,nargs='+',default=[3,4,5])
    a=arg.parse_args()
    total=0
    for q in a.q:
        for k in range(1,a.max_k+1):
            rows={}
            count=0
            for t in range(1,2*k+1):
                # alpha 5/3, zeta= t/2
                hit=level_test(q,k,3*t,8*t,16,rows)
                expect=16*E(k,q,F(3*t,16),F(8*t,16))
                assert hit==expect,(q,k,t,hit,expect)
                count+=1
            total+=count
            print('q',q,'k',k,'orbits',len(list(base(k,q))),'bands',count,
                  'last exponent',F(hit,16),flush=True)
    print('Exact homogeneous filtration checks',total)
if __name__=='__main__':
    main()
