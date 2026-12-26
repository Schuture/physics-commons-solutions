"""Comparisons for correlations, complex winding and the two-current formula."""
from checkerboard_checks import spatial
from uv_checks import heisenberg
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import matrix_power
from math import log

def marks(b,J,T,n):
    K,z=spatial(b,J,T/J)
    m=2*b*J
    w,v=eigh(K)
    K/=w[-1]
    w=w/w[-1]
    r=np.sqrt(w[-2])
    v0=v[:,-1]
    u=z==1
    v1=np.zeros(len(w))
    v1[u]=eigh(K[np.ix_(u,u)])[1][:,-1]
    weights=[]
    for i in range(m):
        X=np.kron(np.eye(2**(m-i-1)),np.kron([[0,0],[1.,0]],np.eye(2**i)))
        if i==0 and abs(v1@(X@v0))<1.e-10: v1=v1[::-1]
        weights.append(abs(v1@(X@v0)))
        for a in range(2,2+n//2,2):
            val=(X.T@matrix_power(K,a//2)@X@matrix_power(K,(n-a)//2)).trace()
            assert val>=r**a*weights[-1]**2-1.e-10
    assert m*np.dot(weights,weights)>1-1.e-10
    t=matrix_power(K,n//2).diagonal()
    Z=t.sum()
    eps=t[z!=0].sum()/Z
    c1=t[z==1].sum()/Z
    assert r**n<=Z*c1+1.e-10 and c1>=eps/(2*m)-1.e-11
    for l in range(2,n,2):
        assert c1<=r**(n-l)*(sum(w**(l//2))-1)+1.e-10
    print('marks b,J,T,n',b,J,T,n,'min weight, 1/m, c1, eps',min(weights),1/m,c1,eps)

def ring(b,n):
    S=b/2
    H=heisenberg(S,n).real.toarray()
    E,V=eigh(H)
    E-=E[0]
    d=b+1
    v=V[:,0]
    k=np.arange(d)
    M=np.diag(S-k)
    U=np.diag(np.sqrt(k[1:]*(d-k[1:])),1)
    at=lambda i,Q:np.kron(np.eye(d**i),np.kron(Q,np.eye(d**(n-1-i))))
    z=[at(i,M).diagonal() for i in range(n)]
    a=[V.T@(at(i,U)@v) for i in range(n)]
    C=abs(np.array([np.dot(v*v,z[0]*zz) for zz in z]))
    for ix,x in enumerate(C):
        if ix>0: assert abs(2*x-abs(a[0]@a[ix]))<1.e-10
        if ix>0 and ix%2==1 and ix<n//2:assert C[ix]>C[ix+2]-1.e-10
    for i in range(1,n):
        for r in (0.,.001,.25,1.,2.,5.,10.):
            val=abs((a[0]*np.exp(-r*E))@a[i])
            x=i if i%2 else i-1
            y=i if i%2 else i+1
            assert val<=2*(C[x]*C[y])**.5+1.e-11
        if i>=2: assert max(C[i],C[i-1])<=4*n*(1+S)**2*min(C[i],C[i-1])
    # A rotation of the second endpoint around x. Current equals i times real skew matrix.
    def curr(i):
        j=i+1
        return z[i][:,None]*at(j,(U-U.T)/2)-at(i,(U-U.T)/2)*z[j][:,None]
    x=V.T@curr(0)@V
    y=V.T@(curr(n//2)@v)
    q=at(0,(U-U.T)/2)@at(1,(U-U.T)/2)-np.diag(z[0]*z[1])
    qd=np.diag(V.T@q@V)
    Y=-2*x[1:,0]@(y[1:]/E[1:])
    assert abs(Y-(qd[0]-2*(x[1:,0]**2/E[1:]).sum()))<2.e-10 and Y>0
    assert Y<2*n**2*16*(1+S)**2*np.max(C[n//2-1:n//2+2])+n*(1+S)**4*np.exp(-2*n)
    for T in (1.,4.,float(n)):
        g=np.exp(-T*E)
        def diff(g,E):
            d=E[None,:]-E[:,None]
            m=(g[:,None]+g[None,:])/2
            return np.divide(g[:,None]-g[None,:],d,out=T*m,where=abs(d)>1.e-8)
        YT=(g@qd-(diff(g,E)*x**2).sum())/g.sum()
        assert YT>0 and abs(YT-Y)<(1+S)**4*30*(T+n)*g[1:].sum()
        assert T*YT<=T*4*S*(S+1)
    print("ring b,n",b,n,"curvature, estimate at T=n, diameter",Y,YT,C[n//2])

if __name__=='__main__':
    for b,J in [(1,1),(1,2),(1,3),(1,4),(2,1),(2,2),(3,1)]:
        for T in [.9,1.9]:marks(b,J,T,12)
    for b,n in [(1,4),(1,6),(1,8),(2,4),(2,6),(3,4)]:ring(b,n)

