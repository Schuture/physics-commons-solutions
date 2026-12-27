"""Arithmetic of the walk bound and tests of the transfer logarithm.
Run python3 log_transfer.py. The first section uses only integers and fractions.
"""
from math import comb,prod,factorial,exp,pi,tanh,atanh,sinh,cosh,log,sin,cos
from fractions import Fraction as Q
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from itertools import product

def exact():
    def F(n,j):
        if not 0<=j<=n:return 0
        return comb(n,j)**2*comb(2*j,j)
    def B(n,j):return j**3*(3*j-4*n)*F(n,j)
    r=lambda n:Q(4*n+1,4*n+5)
    t=lambda n:2*n+1+Q(1,6*n)
    u=[sum(F(n,j) for j in range(n+1)) for n in range(50)]
    for n in range(2,50):
        for j in range(n+1):
            assert n*n*(n*n*F(n,j)-(10*n*n-10*n+3)*F(n-1,j)+9*(n-1)**2*F(n-2,j))==B(n,j+1)-B(n,j)
        assert u[n]<=9*u[n-1]*r(n-1)
        assert (10*n*n+10*n+3-n*n/r(n-1))/(9*(n+1)**2)==r(n)-Q(2,(n+1)**2*(4*n+5)*(4*n-3))
        assert t(n)-1-r(n)*Q(2*n+1,2*n+2)*t(n+1)==(Q(10,n)+2-Q(3,n+1))/(12*(n+1)*(4*n+5))>0
    end=1+Q(1,6)+t(2)*Q(5,72)
    assert end==Q(1313,864)<Q(38,25)
    print('walk identities through n=49, integral bound',end)
    x=Q(63,25); A=Q(3,2); P=Q(25,8)
    assert x*Q(63,100)**2>1
    assert sum(A**i/factorial(i) for i in range(6))>Q(163,37)
    assert P**2/(2*A)>Q(13,4)
    assert sum(Q(3)**i/factorial(i) for i in range(9))*Q(5,4)>25
    assert 4*A*A*25/(P*(P*P+A*A)*624)<Q(1,100)
    assert (x*x-1/x**2)/4<Q(31,20)
    bound=Q(31,20)*Q(64,100)
    assert bound==Q(124,125)<1
    print('rational contraction bound',bound)

def check_transfer(n,b):
    dim=2**n; Id=np.eye(dim)
    states=np.array(list(product([1,-1],repeat=n)))
    gamma=atanh(exp(-2*b))
    X=[Id[np.arange(dim)^(1<<(n-1-i))] for i in range(n)]
    Z=[np.diag(s.astype(float)) for s in states.T]
    D=[z@y for z,y in zip(Z,Z[1:])]
    def expm(A,ts=1):
        w,U=np.linalg.eigh(A)
        return (U*np.exp(ts*w))@U.T
    def transfer(v):
        A=expm(sum(a*d for a,d in zip(v,D)),.5)
        T=A@expm(sum(X),gamma)@A
        t,U=np.linalg.eigh(T)
        return T,-(U*np.log(t))@U.T
    J=b*(1+.09*np.arange(n-1))/(1+.09*n)
    T,H=transfer(J); w,V=np.linalg.eigh(H)
    norm=lambda M:np.linalg.norm(M,ord=2)
    comm=lambda A,B:A@B-B@A
    Dlt=w[:,None]-w[None,:]
    alpha=lambda A,t:expm(H,-1j*t)@A@expm(H,1j*t)
    # H transfer derivative
    t=.00001
    f=lambda x: (1+x*x/12) if abs(x)<1.e-5 else .5*x/tanh(x/2)
    F=np.vectorize(f)(Dlt)
    for i,d in enumerate(D):
        v=np.eye(n-1)[i]
        num=(transfer(J+t*v)[1]-transfer(J-t*v)[1])/(2*t)
        direct=-(V@(F*(V.T@d@V))@V.T)
        assert norm(num-direct)<1.e-6
    # Two resolvents and rotation lemma
    O=lambda A: .5*(A-Z[0]@A@Z[0])
    hh=J[0]*Z[1]
    def G(A):
        u=dim//2
        swap=X[0]@A@X[0]
        S=np.sinh(hh.diagonal()[:,None]-hh.diagonal()[None,:])*swap
        return -.5*Z[0]@(S-O(S))
    for k in (-1.,0.,.6):
        R=np.tanh(.5*(k-Dlt))
        trans=lambda A:V@(R*(V.T@A@V))@V.T
        for B in (Z[-1],X[-1],Z[-1]@X[-1]):
            assert norm(O(trans(B)-trans(G(trans(B)))))<1.e-10
    for u in np.linspace(-1.2,1.2,33):
        for A in (Z[0],X[1],Z[0]@X[1]):
            lhs=norm(O(alpha(A,u)))
            assert lhs<=sin(min(2*gamma*abs(u),pi/2))+2.e-12
    # Interpolate to get additive site energies using quadrature
    U=np.polynomial.legendre.leggauss(25)
    h=[np.zeros_like(T) for d in D]
    for a,y in zip(*U):
        hh0=transfer(.5*(1+a)*J)[1]
        d,W=np.linalg.eigh(hh0)
        F=np.vectorize(f)(d[:,None]-d[None,:])
        for k,z in enumerate(D):
            h[k]-=.5*y*J[k]*(W@(F*(W.T@z@W))@W.T)
    e=[-gamma*X[i]+.5*sum(h[k] for k in (i-1,i) if 0<=k<n-1) for i in range(n)]
    assert norm(sum(e)-H)<1.e-11
    e=[a-Id*(V[:,0]@a@V[:,0]) for a in e]
    # spatial flux through each oriented cut of the transverse path
    B=lambda A:.5*(A@T+T@A)
    P=np.vectorize(lambda z: 1. if abs(z)<1.e-12 else 2*tanh(z/2)/z)(Dlt)
    ell=[np.zeros_like(T)]
    for k in range(n-1):
        flux=sum(comm(e[j],e[i]) for i in range(k+1) for j in range(k+1,n))
        ell.append(V@(P*(V.T@flux@V))@V.T)
    ell.append(np.zeros_like(T))
    for i in range(n):
        Dv=B(ell[i+1]-ell[i])
        assert norm(comm(T,e[i])+Dv)<1.e-10
        for A in (Z[0],Z[0]@Z[1]):
            div=T@A@B(e[i])-B(e[i])@A@T+.5*(T@A@Dv+Dv@A@T)
            assert norm(div-T@comm(A,e[i])@T)<1.e-8
    print('T path length %d beta %.4f, all transfer checks passed'%(n,b))
if __name__=='__main__':
    exact()
    for n in (3,4,5):check_transfer(n,.22 if n!=4 else .229)
