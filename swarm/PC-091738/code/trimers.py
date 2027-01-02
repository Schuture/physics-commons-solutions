"""Numerical diagnostics for the fixed-threshold proof.
Diagonalize two physical trimers in a global occupation basis, including every
virtual state, and compare one-link coefficients for different endpoint choices.
This file is separate from the analytic proof.
"""
from functools import lru_cache
from itertools import combinations,product
import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq


@lru_cache(maxsize=None)
def states(n,u,d):
    b=list(product(combinations(range(n),u),combinations(range(n),d)))
    return b,{v:i for i,v in enumerate(b)}


@lru_cache(maxsize=None)
def matrix(n,u,d,links):
    basis,index=states(n,u,d)
    A=np.zeros((len(basis),len(basis)))
    E=np.zeros_like(A)
    for k,pair in enumerate(basis):
        E[k,k]=len(set(pair[0])&set(pair[1]))+n/4-(u+d)/2
        for i,j in links:
            for spin,occ in enumerate(pair):
                if (i in occ)==(j in occ):
                    continue
                parity=sum(min(i,j)<x<max(i,j) for x in occ)%2
                image=list(pair)
                image[spin]=tuple(sorted(set(occ)^{i,j}))
                A[index[tuple(image)],k]-=(-1)**parity
    assert np.all(A.T==A)
    return A,E


internal=((0,1),(1,2))
@lru_cache(maxsize=None)
def trimer(u,d,s):
    A,D=matrix(3,u,d,internal)
    val,vec=la.eigh(D+s*A)
    v=vec[:,0]*np.sign(vec[0,0])
    assert np.min(v)>0 and val[1]-val[0]>1e-6
    return val[0],v


def charge(s):
    return trimer(1,1,s)[0]-trimer(2,1,s)[0]


def combine(L,R,s):
    u,d=L
    v,e=R
    A,a=trimer(u,d,s)
    B,b=trimer(v,e,s)
    full,ix=states(6,u+v,d+e)
    out=np.zeros(len(full))
    for k,(i,j) in enumerate(states(3,u,d)[0]):
        for h,(x,y) in enumerate(states(3,v,e)[0]):
            new=(i+tuple(c+3 for c in x),j+tuple(c+3 for c in y))
            out[ix[new]]=a[k]*b[h]*(-1)**(d*v)
    return A+B,out


up,down,hole=(2,1),(1,2),(1,1)
def effective(s,pairs,link):
    Es,W=zip(*(combine(L,R,s) for L,R in pairs))
    U=np.column_stack(W)
    L,R=pairs[0]
    u,d=L[0]+R[0],L[1]+R[1]
    A,D=matrix(6,u,d,internal+((3,4),(4,5)))
    M=D+s*A-np.eye(len(A))*Es[0]
    V,_=matrix(6,u,d,(link,))
    assert np.linalg.norm(M@U)<1e-10 and np.linalg.norm(U.T@U-np.eye(2))<1e-10
    l=U.T@V@U
    G=V@U-U@l
    X=la.solve(M+U@U.T,G,assume_a='pos')
    K=-G.T@X
    assert np.linalg.norm(M@X-G)<1e-9 and np.linalg.norm(U.T@X)<1e-9
    return l,K


def end_amplitude(s):
    a=trimer(2,1,s)[1]
    b=trimer(1,1,s)[1]
    index=states(3,1,1)[1]
    return sum(a[k]*b[index[(u[1:],d)]] for k,(u,d) in
               enumerate(states(3,2,1)[0]) if u[0]==0)


def test(s):
    coef=None
    alpha=end_amplitude(s)
    for link in ((2,3),(0,3),(0,5),(2,5)):
        L,K=effective(s,[(up,down),(down,up)],link)
        l,k=effective(s,[(up,hole),(hole,up)],link)
        assert np.linalg.norm(L)==0 and abs(K[0,0]-K[1,1])<1e-10
        assert abs(abs(l[1,0])-alpha**2)<1e-10
        assert np.linalg.norm(k-k[0,0]*np.eye(2))<1e-8
        J=2*K[0,1]
        c=K[0,0]+J/4
        assert J>0
        row=np.array([alpha,J,c,k[0,0],J/(4*alpha**4)])
        if coef is not None:
            assert np.max(abs(coef-row))<1e-8
        coef=row
    print(' '.join(f'{v:.10g}' for v in [s,charge(s),*coef]))


if __name__=='__main__':
    target=29/64
    lo,hi=1/64,1/16
    assert charge(lo)>target and charge(hi)<9/20
    x=brentq(lambda s:charge(s)-target,lo,hi,xtol=1e-15)
    print('s Delta alpha J_c c c23 gamma')
    for s in [lo,1/32,1/24,x,hi]:
        test(s)
    print('All four orientations checked at each s.')
