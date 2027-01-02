"""Exact finite tests of the six-input polynomial, using integer arithmetic.

Variables t and u stand for field size delta and common error amplitude.
Witness-slot differential errors are introduced at u^3, testing the
limiting exponent alpha=2 in the *local polynomial calculation only*.
First two slots have equal times. No property of a path process at alpha=2
is assumed. We test all forbidden coefficients on the displayed fixed
samples, not a polynomial identity from randomly drawn evaluations.
"""
from itertools import combinations
from math import comb,factorial
from functools import cache
from random import Random
import argparse
import numpy as np

@cache
def grid(m):
    # Coordinates are integers. Integer arithmetic on this grid is enough
    # for the cancellation tests (the change of units preserves degree).
    V=np.array([[a**p for p in range(m)] for a in range(m)],dtype=object)
    D=factorial(m-1)
    # (m-1)! times the inverse Vandermonde by Lagrange polynomials.
    W=np.zeros((m,m),dtype=object)
    for i in range(m):
        P=[(-1)**(m-1-i)*comb(m-1,i)]
        for j in range(m):
            if i!=j:
                P=[a-j*b for a,b in zip([0]+P,P+[0])]
        W[:,i]=P
    assert (W@V==D*np.eye(m,dtype=object)).all()
    return V,W,D

def mul(P,Q):
    # Truncate to u^0...u^5, t^0...t^p. Last axis is pointwise.
    u,t,_=P.shape
    prod=np.zeros_like(P)
    for i,j in zip(*np.any(P!=0,axis=2).nonzero()):
        prod[i:,j:,:]+=P[i,j,:]*Q[:u-i,:t-j,:]
    return prod

def test(m,p,rng):
    V,W,D=grid(m)
    b=(p+5)//6
    h=(p+1)//2
    R=V[:,:b]@W[:b,:]
    L=V[:,:h]@W[:h,:]
    X=W[p,:].reshape(-1,1)*L
    C=X-X.T
    assert C.sum()==0 and V[:,p]@C@V[:,0]==D**2
    F=[]
    values=lambda n: [rng.randint(-7,7) for _ in range(n)]
    common=np.array(values(m),dtype=object)
    for k in range(6):
        f=np.zeros((6,p+1,m),dtype=object)
        f[0,0,:]=1
        for t in range(1,p+1):
            f[0,t,:]=V[:,:t+1]@np.array(values(t+1),dtype=object)
        f[1]=common*f[0]
        if k>=2:
            # Higher coefficients can also be arbitrary grid functions.
            for i in range(3,6):
                for t in range(p+1):
                    f[i,t,:]=values(m)
        F.append(f)
    # Independent polarization by assigning two distinct witnesses to
    # each station, using the mixed quadratic form in each pair.
    B={}
    for i,j in combinations(range(2,6),2):
        rx,ry=F[i]@R.T,F[j]@R.T
        B[i,j]=6*mul(rx,ry)-3*D*(mul(rx,F[j])+mul(ry,F[i]))+2*D**2*mul(F[i],F[j])
    S=np.zeros((6,p+1),dtype=object)
    for key,P in B.items():
        Q=B[tuple(i for i in range(2,6) if i not in key)]
        left=mul(F[0],P)
        right=mul(F[1],Q)
        S+=mul(left@C,right).sum(axis=2)
    # Lower convex boundary of t^p + t^ceil(p/2) u^3 + t u^6.
    lower=[]
    for z in range(6):
        num=max(3*p-(p-h)*z,3*h-(h-1)*(z-3))
        cut=(num+2)//3
        nz=next((i for i,x in enumerate(S[z,:]) if x),p+1)
        assert nz>=cut,(m,p,z,nz,cut)
        lower.append(nz if nz<=p else '-')
    return lower

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--max-m',type=int,default=18)
    ap.add_argument('--reps',type=int,default=2)
    args=ap.parse_args()
    rng=Random(1219)
    print("m, cases, sample top-degree minimum t exponents at common-error orders 0..5")
    for m in range(3,args.max_m+1):
        for p in range(1,m):
            for _ in range(args.reps):
                row=test(m,p,rng)
        print(m,args.reps*(m-1),row,flush=True)

