"""Local lower bound at a thermal time cut, and mass extraction tests."""
from uv_checks import heisenberg
from scipy.linalg import eigvalsh,expm
from scipy.sparse import kron,eye
from doubling_checks import basis
import numpy as np
from functools import reduce
from math import log,exp,pi,ceil
from itertools import product

def cut(b,n):
    S=b/2
    d=b+1
    M=basis(S)
    def spins(a):
        return [reduce(kron,[x if j==a else eye(d) for j in range(n)]) / 1j for x in M[1:]]
    s=[spins(j) for j in range(n)]
    bonds=[sum(x@y for x,y in zip(s[j],s[(j+1)%n])) for j in range(n)]
    H=sum(bonds).toarray().real
    G=H-(bonds[3]+bonds[-1]).toarray().real
    L=G[::d**(n-4),::d**(n-4)]
    L=L-L[0,0]*np.eye(len(L))
    O=-((s[0][0]+1j*s[0][1])@(s[3][0]-1j*s[3][1])).toarray().real
    Q=O[::d**(n-4),::d**(n-4)]
    z=np.arange(len(L))[:,None]//d**np.arange(4)%d
    x=(-1.)**z[:,::2].sum(1)
    X=np.outer(x,x)
    U=expm(-.5*L)
    R=(U@Q@U)*X
    D=(U@U)*X
    ce=z.sum(1)
    sel=(ce[None,:]==ce[:,None])&((0<ce)&(ce<4*b))
    assert min(D[sel])>0 and min(R[sel])>0
    eta=min(R[sel]/D[sel])
    assert eta>0
    for T in [1.,1.2,1.7,2.]:
        Z=expm(-T*H)
        V=expm(-(T-1)*H)
        e=expm(-.5*G)
        ref=np.trace(V@e@e)
        p=np.trace(O@Z)
        q=np.trace(V@e@O@e)
        assert p>=q-1.e-9 and q>=eta*(1-2/(4*b+1))*ref-1.e-9
        assert ref>=np.trace(Z)*exp(-2*S*(S+1))-1.e-9
        R=np.array([-np.trace(s[0][2]@s[j][2]@Z).real/Z.trace() for j in range(n)])
        J=n//2
        W=R[np.arange(J)[:,None]+np.arange(J)+1]
        assert min(eigvalsh(W))>=-1.e-10
        assert abs(p/Z.trace()-2*R[3])<1.e-8
        print("b,n,T eta, ordered ratios, Gram min",b,n,T,eta,p/Z.trace(),q/Z.trace(),ref/Z.trace(),min(eigvalsh(W)))

def scan():
    rng=np.random.default_rng(2291)
    for k in range(17,27):
        R=2.**k
        u=2**ceil(log(8*(k+1),2))
        L=R/128
        for j in range(50):
            g=rng.uniform(.08,9)
            logq=-L*g+rng.uniform(-log(2),u*g+log(2))
            assert logq>-R*log(2)/4
            logq2=logq+rng.uniform(-log(3),log(3))
            upper=(-logq2+log(2))/(L-u)
            lower=(-logq2-log(2))/L
            assert max(abs(g-upper),abs(g-lower))<=(u*g+log(12))/(L-u)
    print("envelope comparison verified")
def angle():
    for n in [6,8]:
        H=heisenberg(.5,n).toarray()
        i=np.arange(2**n)
        x=i%2
        D=np.where(abs(i[:,None]-i[None,:])==2**(n-1)-1,H,0)
        T=4.
        ph=np.arange(48)*2*pi/48
        A=np.array([eigvalsh(H+D*(np.exp(1j*q*(x[:,None]-x))-1)) for q in ph])
        Z=np.exp(-T*A).sum(1)
        w=Z/Z[0]
        c=np.fft.fft(w).real/len(ph)
        assert min(c)>-1.e-8 and c[1]>0
        assert np.max(w+2*(1-np.cos(ph))*c[1])<1+1.e-8
        print("n, charge, max energy shift, min trace ratio",n,c[1],np.max(A[:,0]-A[0,0]),min(w))
if __name__=="__main__":
    cut(1,6)
    cut(1,8)
    cut(2,6)
    angle()
    scan()

