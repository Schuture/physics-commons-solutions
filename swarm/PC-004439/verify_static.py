#!/usr/bin/env python3
"""Exact fractions for the counterexamples in STATIC, plus floating checks."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
from fractions import Fraction as F
from itertools import combinations
from math import comb
import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigh
def mats(n,r):
    S=list(combinations(range(1,n+1),r))
    # M=4 sum S_j . S_{j+1}
    M=np.zeros((len(S),len(S)),int)
    for i,X in enumerate(S):
        for a in range(1,n):
            if (a in X)==(a+1 in X):
                M[i,i]+=1
            else:
                M[i,i]-=1
                Y=tuple(sorted(set(X)^{a,a+1}))
                M[S.index(Y),i]+=2
    return S,M
def clean(n):
    r=n//2+1
    S,M=mats(n,r)
    T,N=mats(n,r-1)
    v=np.ones(len(S),int)
    u=np.ones(len(T),int)
    assert (M@v==(n-1)*v).all() and (N@u==(n-1)*u).all()
    w=np.zeros(len(T),int)
    for X in S:
        if n in X:
            w[T.index(X[:-1])]+=1
    exact=F(int((w@u)**2),len(S)*len(T))
    bound=F(r*r,len(S))
    assert exact==F(r*(n-r+1),n*n)
    print("n,r",n,r,"Dicke transition squared in (J/2)^2",exact,
          "proposed squared bound",bound,"ratio",exact/bound)
    if n==3:
        assert (w==np.array([1,1,0])).all()
        U=np.array([[1,1,1],[1,0,-1],[1,-2,1]])
        assert np.array_equal(U@N,np.diag([2,0,-4])@U)
        print("one-particle 4H/J eigenvalues",np.diag([2,0,-4]).diagonal(),
              "unnormalized overlaps",U@w)
        assert np.all((U@w)!=0)
    if n==9:
        assert exact>bound
    # Independent dense check with normalized eigenvectors.
    _,A=eigh(M)
    _,B=eigh(N)
    x=np.zeros(len(T))
    for i,X in enumerate(S):
        if n in X: x[T.index(X[:-1])]+=A[i,-1]
    error=abs(float(exact)-(B[:,-1]@x)**2)
    print("Dicke check error",error)
    assert error<1.e-11

def C1(h):
    gaps=[]
    for i in range(len(h)):
        for j in range(i+1,len(h)+1):
            v=abs(sum(z*(-1)**k for k,z in enumerate(h[i:j])))
            assert v>j-i-1
            gaps.append(v-(j-i-1))
    print("all alternating intervals",len(gaps),"minimum margin",min(gaps))

def paths(h):
    n=len(h)
    S,M=mats(n,n//2)
    A=tuple(range(1,n+1,2))
    B=(3,4)+tuple(range(5,n+1,2))
    y=[sum(h[i-1] for i in st) for st in S]
    gap=min(abs(a-b) for a,b in combinations(y,2))
    assert gap==F(1,1000)
    out=[]
    for a,b in ((S.index(A),S.index(B)),(S.index(B),S.index(A))):
        paths=[([a],F(1))]
        for k in (1,2,3):
            nxt=[]
            for p,w in paths:
                for q in range(len(S)):
                    if q!=a and M[q,p[-1]]==2:
                        nxt.append((p+[q],w/(y[a]-y[q])))
            paths=nxt
            z=[w for p,w in paths if p[-1]==b]
            if k<3: assert not z
            else:
                print("source",S[a],"target",S[b],"weights",*(str(w) for w in z))
                out.append(sum(z))
                assert len(z)==2 and abs(out[-1])>1
    print("cubic coefficients in (J/2)^3",*map(str,out),"gap",gap)
    assert out==[1/(3*(9-delta)*delta),-(6+delta)/(54*(3-delta)*delta)]
    J=F(1,10**20)
    ratio=2*J*(n-1)*F(3,4)/gap
    tail=ratio**4/(1-ratio)/(J/2)**3
    print("projector tail divided by (J/2)^3",float(tail))
    assert tail<1 and min(map(abs,out))-tail>1
    # Use a resolvable J for the numerical test of the series.
    for x in (1.e-4,1.e-5):
        e,V=eigh(np.diag(list(map(float,y)))+x*M/4)
        z=[]
        for a,b in ((S.index(A),S.index(B)),(S.index(B),S.index(A))):
            j=np.argmin(abs(e-float(y[a])))
            z.append(V[a,j]*V[b,j]/(x/2)**3)
        print("floating J",x,"projector coefficients",np.array(z))
        if n==4 and x==1.e-4:
            assert min(abs(y) for y in z)>30
if __name__=="__main__":
    clean(3)
    clean(9)
    delta=F(1,1000)
    h=list(map(F,[1,4,20,7,10+delta]))
    C1(h)
    a=h[0]-h[1]
    b=h[4]-h[3]
    print("disjoint swaps, ordered weight",abs(1/(a*(a+b))),
          "both orders",abs(1/(a*b)))
    assert abs(1/(a*(a+b)))>F(1,2)>abs(1/(a*b))
    for tail in ([],[50,90]):
        h=list(map(F,[1,4,10,1+delta]+tail))
        C1(h)
        paths(h)
