"""Matching and probability identities in the singlet eigenvector."""
from triplet_checks import low
import numpy as np
from itertools import combinations
from math import comb

def calc(b,n):
    N=b*n//2
    if b==1 and n==4:
        h=np.kron([0,1,-1,0],[0,1,-1,0])
        # 0101 to 1010 in physical order
        assert h[5]==h[10]==1
        print("two singlets: coefficients before normalization",h[5],h[10],"ratio and printed negative",h[10]/h[5],-h[10]/h[5])
    E,p,r,i,w=low(b,n,0)
    A=np.repeat(np.arange(0,n,2),b);B=A+1
    label=(b*(np.arange(n)%2))@w
    P=p[np.searchsorted(i,label+w[A,None]-w[B])]
    C=(np.minimum((A[:,None]-B)%n,(B-A[:,None])%n)==1).astype(float)
    R=np.empty((N,N,N,N))
    for j in range(N):
        for k in range(N):
            X=label+w[A,None]+w[A]-w[B[j]]-w[B[k]]
            np.fill_diagonal(X,label)
            Q=p[np.searchsorted(i,X)] if j!=k else np.zeros((N,N))
            np.fill_diagonal(Q,0)
            Z=P[:,j,None]*P[:,k]
            R[:,:,j,k]=(Z+Z.T-Q)/2
    eig=np.linalg.eigvalsh(R)
    assert eig.min()>-1.e-9
    assert np.linalg.eigvalsh(np.transpose(R,(2,3,0,1))).min()>-1.e-9
    assert abs(R.sum(axis=0)-P[:,:,None]*np.eye(N)).max()<1.e-9
    W=P@C.T@P+C-2*(2*b-C)*P
    assert abs(W-2*np.einsum("ikjl,kl->ij",R,C)).max()<1.e-9
    print("b,n, P, W",b,n,np.round(P[0,::b],7),np.round(W[0,::b],7))
    a=b*n//2
    inside=np.arange(n)<n//2
    U=[a for a in A if inside[a]]
    V=[a for a in B if inside[a]]
    K=min(len(U),len(V))
    h=[]
    for k in range(K+1):
        t=0.
        for L in combinations(U,k):
            for D in combinations(V,k):
                H=label+sum(w[l] for l in L)-sum(w[l] for l in D)
                t+=p[np.searchsorted(i,H)]
        h.append(t)
    # polynomial for internal count K: sum of h[k](t-1)^k.
    coef=np.polynomial.Polynomial(h)(np.polynomial.Polynomial([-1.,1.])).coef
    assert min(coef)>-1.e-9
    z=np.array(np.roots(h[::-1]))
    prop=-1/z
    err=max(abs(prop.imag))
    print("  subset",n//2,"count law",np.round(coef,7),"Bernoulli",np.round(prop,7))
    assert err<1.e-5 and min(prop.real)>0 and max(prop.real)<=1.00001
    assert abs(np.sum(prop)-h[1])<1.e-7
    assert abs(len(U)+len(V)-2*np.sum(prop) - P[inside[A,None]!=inside[B]].sum())<1.e-7
    # smallest winding
    q=2*np.pi/n
    x=np.sum(np.cos(q*(A[0]-B))*P[0,:])
    r0=np.sum(np.cos(q*(A[0]-B))*W[0,:])
    assert abs(r0-2*b*(np.cos(q)*(1+x*x+2*P[0,0])-2*x))<1.e-9
    print("  x, 1-x over q, difference",x,(1-x)/q,r0-W[0].sum()*np.cos(q))
if __name__=="__main__":
    for b,n in [(1,4),(1,6),(1,8),(1,12),(1,16),(1,18),(2,6),(2,8),(2,10),(2,12),(3,6),(3,8),(4,4),(4,6)]:
        calc(b,n)

