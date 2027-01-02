#!/usr/bin/env python3
"""Exact finite checks of the projected score and fallback.

Use Gaussian dyadic unitaries and entrywise perturbations. Compare the
trace-log determinant against direct occupation coefficients, and certify
the TV of a finite mesh draw with a common positive radical. All pass/fail
decisions are rational.
"""
from complex_exact import K, ZERO, ONE, II, dot, trans, bar, coordinates, fraction
from check_identities import solve, dim, fact, occ
from fractions import Fraction as Q
from math import comb, prod, factorial
from random import Random
from time import perf_counter
import argparse


def physical(m, k, v, tau):
    # A unitary Walsh product with complex phases at dyadic entries.
    rng=Random(m*100+k)
    d=ONE/K(2) if m==4 else K(1,1)/K(4)
    assert m in (4,8)
    def phase():
        return II**rng.randrange(4)
    W=[[d*(-1)**((i&j).bit_count()) for j in range(m)] for i in range(m)]
    # Walsh basis with a common phase on each row.
    X=[]
    for row in W:
        h=phase()
        X.append([h*x for x in row])
    U=dot(W,X)
    assert dot([[bar(z) for z in row] for row in U], trans(U)) == [
           [K(int(i==j)) for j in range(m)] for i in range(m)]
    u=1+Q(1,2)/v
    Nmax=0
    while u**(2*Nmax)<2**k/tau**2:
        Nmax+=1
    bits=0
    while Q(2*m,2**bits)>tau/(32*(1+2*Nmax)):
        bits+=1
    near=[[z+phase()/K(2**bits) for z in row] for row in U]
    assert all(c.denominator<=2**bits for row in near for z in row for c in coordinates(z))
    assert all(max(map(abs,coordinates(a-b)))<=Q(1,2**bits)
               for x,y in zip(near,U) for a,b in zip(x,y))
    def pair(V):
        R=[row[:k] for row in V]
        return dot(R,trans(R))
    return pair(U),pair(near),bits,Nmax


def series(mat,Nmax):
    m=len(mat)
    scale=max(q.denominator for row in mat for v in row for q in coordinates(v))
    assert (scale&(scale-1))==0
    shifts=[]
    for i in range(m):
        for j in range(i,m):
            z=mat[i][j]*scale*(1+int(i!=j))
            x,y=coordinates(z)
            assert x.denominator==y.denominator==1
            if x or y:
                shifts.append((i,j,x.numerator,y.numerator))
    amplitude={(0,)*m:(1,0)}
    sectors=[]
    high=1
    for n in range(Nmax+1):
        den=(2*scale)**n*factorial(n)
        weights={x:Q(fact(x)*(a*a+b*b),den*den) for x,(a,b) in amplitude.items()}
        sectors.append(weights)
        if n==Nmax:
            break
        nxt={}
        for x,(a,b) in amplitude.items():
            y=list(x)
            for i,j,u,v in shifts:
                y[i]+=1
                y[j]+=1
                key=tuple(y)
                c,d=nxt.get(key,(0,0))
                nxt[key]=c+a*u-b*v,d+a*v+b*u
                y[i]-=1
                y[j]-=1
        high=max(high,max(max(x.bit_length(),y.bit_length()) for x,y in nxt.values()))
        amplitude=nxt
    return sectors,high


def plus(poly,key,val):
    if val:
        z=poly.get(key,0)+val
        if z:
            poly[key]=z
        else:
            poly.pop(key,None)


def convolution(out,A,B,degree,scale=1):
    for x,a in A.items():
        for y,b in B.items():
            z=tuple(i+j for i,j in zip(x,y))
            if sum(z)<=degree:
                plus(out,z,a*b*scale)


def marked(D,N,degree):
    h=len(D)
    z=(0,)*(h-1)
    def linear(i):
        poly={z:ONE}
        if i<h-1:
            q=list(z)
            q[i]=1
            poly[tuple(q)]=ONE
        return poly
    M=[[{} for _ in D] for _ in D]
    for i in range(h):
        for j in range(h):
            for l in range(h):
                convolution(M[i][j],linear(l),linear(j),degree,bar(D[l][i])*D[l][j])
    P=[[{z:ONE} if i==j else {} for j in range(h)] for i in range(h)]
    # Euler recurrence n Z_n = sum_l trace(M^l) Z_(n-l) / 2.
    Z=[{z:Q(1)}]
    traces=[]
    for n in range(1,N+1):
        new=[[{} for _ in D] for _ in D]
        for i in range(h):
            for j in range(h):
                for l in range(h):
                    convolution(new[i][j],P[i][l],M[l][j],degree)
        P=new
        tr={}
        for i in range(h):
            for key,c in P[i][i].items():
                plus(tr,key,c)
        assert all(not z.y for z in tr.values())
        traces.append({key:fraction(c.x) for key,c in tr.items()})
        p={}
        for l in range(n):
            convolution(p,traces[l],Z[n-1-l],degree,Q(1,2*n))
        Z.append(p)
    return Z[-1]


def gram_column(h,n,first,second=None):
    # Multiplication of site series through degree n.
    t=[1]+[0]*n
    for i in range(h):
        u=first[i] if i<h-1 else 0
        v=second[i] if second is not None and i<h-1 else 0
        minimum=int(second is None)
        s=[comb(a,u)*comb(a,v) if a>=minimum else 0 for a in range(n+1)]
        t=[sum(s[q]*t[a-q] for q in range(a+1)) for a in range(n+1)]
    return Q(t[n],comb(n-1,h-1) if second is None else dim(h,n))


def aN(k,N):
    return prod(Q(k+2*i,2*(i+1)) for i in range(N))


def projected(m,k,S,n,D,full):
    h=len(S)
    N=n//2
    G=aN(k,N)*dim(h,n)/dim(m,n)
    D0=[[D[i][j] for j in S] for i in S]
    subset={tuple(x[i] for i in S):v for x,v in full[N].items()
            if sum(x[i] for i in S)==n}
    exact=sum(v for x,v in subset.items() if min(x))
    values=[]
    for j in range(n+1):
        labels=[a[:-1] for a in occ(h,j)]
        y=marked(D0,N,j)
        def count(a,t):
            return prod(comb(x,z) for x,z in zip(a,t))
        for t in labels:
            expected=sum((v*count(x,t) for x,v in subset.items()),Q(0))
            assert y.get(t,0)==expected
        gram=[[gram_column(h,n,u,t) for t in labels] for u in labels]
        c=solve(gram,[gram_column(h,n,t) for t in labels])
        val=sum(f*y.get(t,0) for f,t in zip(c,labels))/G
        values.append(val)
        assert val==sum(v*sum(f*count(x,t) for f,t in zip(c,labels))
                        for x,v in subset.items())/G
    assert values[0]==values[1]==sum(subset.values())/G
    assert values[-1]==exact*dim(m,n)/comb(n-1,h-1)/aN(k,N)
    return len(values),len(y),values[-1]


def radical_sign(a,b,r):
    # sign(a + b sqrt(r)) with r positive, including exact ties.
    if a<0:
        return -radical_sign(-a,-b,r)
    if b>=0:
        return int(a!=0 or b!=0)
    v=a*a-b*b*r
    return int(v>0)-int(v<0)


def plus2(A,B):
    return A[0]+B[0],A[1]+B[1]


def minus2(A,B):
    return A[0]-B[0],A[1]-B[1]


def times(q,A):
    return q*A[0],q*A[1]


def total(vectors):
    ans=(Q(0),Q(0))
    for v in vectors:
        ans=plus2(ans,v)
    return ans


def ceil_mass(A,T,r,scale):
    # Number of indices i=0,...,scale-1 for which i/scale < A/T.
    lo,hi=-1,scale
    while hi-lo>1:
        i=(lo+hi)//2
        a,b=minus2(times(scale,A),times(i,T))
        if radical_sign(a,b,r)>0:
            lo=i
        else:
            hi=i
    return hi


def draw_check(m,k,v,tau,ideal,pert):
    # Entries have the form a+b sqrt(r). Add the known exact tail to vacuum.
    ratio=v/(1+v)
    r=(1+v)**(-k)
    t=(Q(1),-sum(aN(k,n)*ratio**n for n in range(len(ideal))))
    assert radical_sign(*t,r)>=0 and radical_sign(*minus2((tau,0),t),r)>=0
    def assemble(sectors):
        out={(0,0):t}
        for n,weights in enumerate(sectors):
            if sectors is ideal:
                assert sum(weights.values())==aN(k,n)
            for x,w in weights.items():
                S=sum(1<<i for i,p in enumerate(x) if p)
                key=(2*n,S)
                out[key]=plus2(out.get(key,(0,0)),(Q(0),w*ratio**n))
        return out
    exact=assemble(ideal)
    raw=assemble(pert)
    assert total(exact.values())==(Q(1),Q(0))
    norm=total(raw.values())
    assert radical_sign(*norm,r)>0
    labels=sorted(set(raw)|set(exact))
    bits=0
    while tau*2**bits<4*len(labels):
        bits+=1
    scale=2**bits
    prev=0
    run=(Q(0),Q(0))
    errors=[]
    for key in labels:
        run=plus2(run,raw.get(key,(0,0)))
        end=ceil_mass(run,norm,r,scale)
        assert end>=prev
        err=minus2((Q(end-prev,scale),0),exact.get(key,(0,0)))
        errors.append(times(radical_sign(*err,r),err))
        prev=end
    assert prev==scale
    tv=times(Q(1,2),total(errors))
    # TV to original law <= charged error to the truncated exact law + tail.
    assert radical_sign(*minus2((2*tau,0),tv),r)>=0
    assert radical_sign(*minus2((3*tau,0),plus2(tv,t)),r)>=0
    # Give rational upper enclosures in grid units of 2^-80.
    return (len(labels),bits,ceil_mass(tv,(Q(1),0),r,2**80),
            ceil_mass(t,(Q(1),0),r,2**80))


def run(m,k,v,n,h):
    tau=Q(1,512)
    start=perf_counter()
    D,D1,b,Nmax=physical(m,k,v,tau)
    ideal,_=series(D,Nmax)
    pert,high=series(D1,Nmax)
    best,sel=Q(-1),None
    from itertools import combinations
    for S in combinations(range(m),h):
        val=sum(vv for x,vv in ideal[n//2].items()
                if sum(x[i] for i in S)==n and all(x[i] for i in S))
        if val>best:
            best,sel=val,S
    assert best>0
    Nout,coeff,score=projected(m,k,sel,n,D,ideal)
    projected(m,k,sel,n,D1,pert)
    symbols,draw,above,tail=draw_check(m,k,v,tau,ideal,pert)
    print(m,k,v,Nmax,b,high,n,sel,Nout,coeff,score,symbols,draw,above,tail,
          f'{perf_counter()-start:.4f}',sep=' | ',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    args=ap.parse_args()
    print('All comparisons exact. TV and tail columns in units of 2^-80, rounded up.')
    print('m | k | mean | Nmax | bU | high_bits | score_n | support | degrees | nonzero | final_score | joint_entries | draw_bits | TV | tail | seconds')
    for t in [(4,3,Q(1,4),6,3),(4,4,Q(1,4),6,3)]+(
            [(8,5,Q(1,8),8,3),(8,6,Q(1,8),8,3)] if args.full else []):
        run(*t)

