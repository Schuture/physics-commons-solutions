"""Small tests for the gap-free estimate and a local perturbation of the pencil."""
import numpy as np
import scipy.linalg as la
from fractions import Fraction as Q
import math
rng=np.random.default_rng(3361589)
# Real self-adjoint pencil with a null space and two local parameters per site.
def toy(L,n):
    N=3*L
    G=rng.normal(size=(N,N))*.01
    C=la.block_diag(*[np.diag([-1.,1.,0.]) for j in range(L)])
    u=la.qr(np.eye(N)+G)[0]
    C=u@C@u.T
    f=1.005
    cells=np.arange(L)
    Xtot=[]
    err=0.
    changes=0
    for j in range(n):
        x,y=rng.random((2,L))
        t=1+.04*np.sin(2*np.pi*x)+.03*(y-.5)
        mu=.0007*(2*rng.random(L)-1)
        ia,ib=rng.choice(L,size=2,replace=False)
        sep=np.minimum(abs(cells-ia),abs(cells-ib))
        q=np.exp(-.25*sep)
        B=np.repeat(q*q,3)
        W=np.repeat(t+mu,3)
        G=la.inv(C-f*np.diag(W))
        X=np.sqrt(B)[:,None]*G*np.sqrt(B)[None,:]
        A=abs(la.eigvalsh(X)).max()
        shifts,V=la.eigh(C/f-np.diag(W),np.diag(B))
        k=np.argmin(abs(shifts))
        s=shifts[k]
        err=max(err,abs(f*s*A)-1,1-abs(f*s*A))
        assert abs(f*s*A)>1-1.e-9
        assert la.norm(G[3*ia:3*ia+3,3*ib:3*ib+3],2)<=A+1e-9
        if abs(s)<.005:
            changes+=1
        Xtot.append(A)
        v=V[:,k]
        dx=-.08*np.pi*np.cos(2*np.pi*x)
        dy=-.03
        perf=np.sum(v.reshape(L,3)**2,axis=1)
        assert abs(np.dot(perf,q*q)-1)<2.e-13
        assert np.dot(perf*(abs(dx)+abs(dy)),q*q)>.02999999
        # Check scalar response on a local root among nearby generalized roots
        i=np.argmax(perf)
        eps=1e-7
        delta=np.zeros_like(W)
        delta[3*i:3*i+3]=eps
        a=la.eigvalsh(C/f-np.diag(W+delta),np.diag(B))[k]
        b=la.eigvalsh(C/f-np.diag(W-delta),np.diag(B))[k]
        assert abs((a-b)/(2*eps)+perf[i])<1e-4*(1+perf[i])
    print('L, trials, roots close to zero, max reciprocal error, half moment',L,n,changes,err,np.mean(np.sqrt(Xtot)))
for L in [3,8,13]:
    toy(L,110)
# The lower exponent in the analytic crossing estimate and recurrence
for n in [10000,100000,2**20]:
    for ell in range(30):
        assert (1/8-3/64)*n>300
        # Cumulative bound b <= 3000+ell/n+bnext/4 in base U
        assert 3001+ell/n+.25*(5000+(ell+1)*2/n)<5000+ell*2/n
        # Tilt radius and interpolation tail
        assert 4000+ell/n>.5*(4+ell/n+1)
    assert 6000+6*4<9000
    assert 7010+3*5<10000
for a in np.linspace(0.,.5,31):
    i=np.arange(140,dtype=float)
    assert abs(np.sum((3000+a*i)*4.**(-i))-(4000+4*a/9))<2.e-11
# cell weights vs smooth weights, including cyclic seams
for L in [3,8,27]:
    d=.9
    for _ in range(400):
        y=rng.integers(L,size=(2,3))
        r=rng.integers(L,size=3)
        rr=r+rng.uniform(-.5,.5,size=3)
        def cell_dist(x):
            return np.max(np.abs((x-y+L/2)%L-L/2),axis=1).min()
        def a(x):return np.exp(-d/16*cell_dist(x))
        assert .9<(a(r)/a(rr))**2<1.1
    m=np.arange(L)
    assert sum(np.exp(-d/8*np.minimum(m,L-m)/3))<=1+48/d
print('recurrence and tilt bounds passed')

