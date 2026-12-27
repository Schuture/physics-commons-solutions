#!/usr/bin/env python3
"""DOS comparison: exact scalar bounds and finite-dimensional diagnostics."""
from fractions import Fraction as Q
from math import factorial
import numpy as np
from scipy.linalg import eigh,eigvalsh,norm
from itertools import product
def arithmetic():
    P=Q(314,100);U=Q(22,7)
    assert sum(Q(2303,1000)**j/factorial(j) for j in range(13))>10
    F=1;V=8;d=Q(1,500);gamma=4*P*d;s=Q(3,4);B=F*V/(2*d);w=Q(16,25)
    beta=d/(F*V);tau=Q(1,10000)
    t0=1/(4*(B+1))
    h=min(tau/2,1/(8*(B+1)))
    assert beta==Q(1,4000) and h==Q(1,20000) and B==2000
    assert 1/(t0+h)>2*B+tau
    assert 1/(1-tau)<1+3*tau and tau<1/64
    ell=2**19
    # 2 pi sqrt 3 < 11
    assert (2*U)**2*3<121
    L=B*(11+1/(4*d))**2
    drop=3*U**2*L/(32*(ell+1)**2)
    assert Q(6,1000)/8-drop>4*tau
    print('Hessian, cutoff quadratic bound, remaining lower margin',L,
          float(drop),float(Q(6,1000)/8-drop))
    for A,k,r in [(1,ell,8192),(1,1,4096),(3,1,2048)]:
        q=(A-w)/4
        H=16+24/(P*q)
        D=108*(1+2*A*H)**3
        coat=D*1600
        assert 1600**4>=(8*B)**3
        x=1/(1+s*gamma*A)
        # Positive terms r+j <= r(1+j)
        z=Q(1,10**int(s*gamma*(A*r-w-q)/Q(2303,1000)))
        W=26*r*r*coat*z*(1+x)/(1-x)**3
        assert 32*(k**3*W)**2<tau/2
        print('A, ell, r, outer sum bound, Markov failure bound, collar exponent',
              A,k,r,float(W),float(32*(k**3*W)**2/tau),(k+2*r)**3-k**3)
    print('exact arithmetic tests passed')
def kernels():
    rng=np.random.default_rng(192)
    # Simple smooth convolution; finite twisted trigonometric transform
    # and moment inequality in each coordinate, then the product.
    err=0.
    for l in range(1,12):
        a=np.sqrt(2./(l+1))*np.sin(np.pi*np.arange(1,l+1)/(l+1))
        assert abs(norm(a)-1)<1.e-14
        d=4*np.sin(np.pi/(2*(l+1)))**2
        for n in (l+1,l+2,2*l+1):
            for th,center in rng.random((5,2)):
                grid=(np.arange(n)+th)/n
                z=(grid-center+.5)%1-.5
                alpha=abs(np.exp(-2j*np.pi*z[:,None]*np.arange(l))@a)**2/n
                assert abs(alpha.sum()-1)<1.e-13
                err=max(err,abs(alpha@(4*np.sin(np.pi*z)**2)-d))
                assert alpha@z**2<=np.pi**2/16/(l+1)**2+2.e-15
                # Hermitian multiplier with maximum at center
                y=1.5+.2*np.cos(2*np.pi*z)-.25*np.sin(2*np.pi*z)**2
                assert abs(1.7-alpha@y)<=(.7*(2*np.pi)**2/2)*np.pi**2/(16*(l+1)**2)+5.e-14
    assert err<5.e-14
    print('maximum discrete sine energy discrepancy',err)
    # Schur elimination and positive index crossing for a buffered block.
    worst=0.;good=0
    for _ in range(250):
        a,b,c=4,4,5
        n=a+b+c
        X=rng.normal(size=(n,n))
        K=(X+X.T)*.11
        K[:a,:a]+=2.*np.eye(a)
        K[:a,a+b:]*=.03
        K[a+b:,:a]*=.03
        K[a+b:,a+b:]+=1.2*np.eye(c)
        beta,mu=.02,.08
        B=np.diag(1./(beta*rng.random(b)))-K[a:a+b,a:a+b]
        g=np.r_[np.arange(a),np.arange(a+b,n)]
        Y=K[np.ix_(g,np.arange(a,a+b))]
        add=Y@np.linalg.solve(B,Y.T)
        assert eigvalsh(add)[0]>-1.e-12
        Z=K[np.ix_(g,g)]+add
        eta=1./rng.random(c)
        R=Z[:a,a:]@np.linalg.solve(np.diag(eta)-Z[a:,a:],Z[a:,:a])
        if norm(R)>mu:continue
        eff=Z[:a,:a]+R
        L=K.copy()
        L[a:,a:]-=np.diag(np.r_[np.diag(B)+np.diag(K[a:a+b,a:a+b]),eta])
        exact=L[:a,:a]-L[:a,a:]@np.linalg.solve(L[a:,a:],L[a:,:a])
        worst=max(worst,norm(eff-exact))
        if eigvalsh(K[:a,:a])[-1]<1+4*mu:continue
        delta=rng.random(a)*.02;delta[0]=0.
        def count(t):
            A=eff-np.diag(1/(t+delta))
            f=L.copy();f[:a,:a]-=np.diag(1/(t+delta))
            s=sum(eigvalsh(A)>0)
            assert sum(eigvalsh(f)>0)==s+sum(eigvalsh(L[a:,a:])>0)
            return s
        assert count(1-mu)>count(.04)
        good+=1
    print('maximum Schur identity error, crossing tests',worst,good)
    assert good>230 and worst<1.e-10
if __name__=='__main__':
    arithmetic()
    kernels()
